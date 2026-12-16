"""Strict BNGL <-> CRN provenance tracking and ``marpaia/crnt-lean`` integration.

This module provides:

1. **Bidirectional BNGL <-> CRN provenance** (:class:`CRNProvenance`) linking
   every BNGL model object (``MoleculeType``, ``Compartment``, ``SeedSpecies``,
   ``Parameter``, ``Function``, ``Observable``, ``ReactionRule``, ``Units``) to
   generated CRN elements (``CRNSpecies``, ``CRNComplex``, ``CRNReaction``),
   with strict referential-integrity validation and deterministic SHA-256
   digests.
2. **CRNT projection and soundness eligibility** (:class:`CRNTProjectionMap`,
   :class:`CRNTEligibility`) handling constant/clamped species (``$X``)
   projection and guarding dynamical CRNT verdicts against non-mass-action,
   delayed, event-bearing, or truncated/pruned networks.
3. **Path A — ``marpaia/crnt-lean`` Analyzer bridge (contract v19)**:
   ``NetworkData`` JSON export, ``lake exe analyze`` execution, strict
   contract validation, and back-mapping of ``acrSpecies`` and
   ``minimalSiphons`` indices to BNGL ``CRNSpecies`` and provenance.
4. **Path B — ``marpaia/crnt-lean`` Lean 4 certificate codegen**:
   emission of kernel-checkable Lean 4 certificate files with sanitized
   identifiers, BFS return-walk proofs for weakly reversible networks, and
   JSON provenance sidecars.
"""

from __future__ import annotations

from collections import Counter, deque
from dataclasses import dataclass
from fractions import Fraction
import hashlib
import json
import math
import os
from pathlib import Path
import re
import subprocess
import tempfile
from typing import TYPE_CHECKING, Any, Dict, List, Optional, Sequence, Set, Tuple, Union

if TYPE_CHECKING:
    from bionetgen.model import BioNetGenModel, CRNComplex, CRNReaction, CRNSpecies


CRN_PROVENANCE_VERSION = "1.0"
CRNT_LEAN_CONTRACT_VERSION = 20
CRNT_LEAN_SUPPORTED_CONTRACT_VERSIONS: Tuple[int, ...] = (19, 20)

_LEAN_KEYWORDS = frozenset(
    {
        "Prop",
        "Sort",
        "Type",
        "Nat",
        "Int",
        "Rat",
        "Real",
        "axiom",
        "by",
        "class",
        "def",
        "do",
        "else",
        "end",
        "example",
        "false",
        "fun",
        "if",
        "import",
        "in",
        "inductive",
        "instance",
        "let",
        "match",
        "namespace",
        "open",
        "return",
        "section",
        "structure",
        "then",
        "theorem",
        "true",
        "universe",
        "variable",
        "where",
        "with",
    }
)


class CRNProvenanceError(ValueError):
    """Raised when CRN <-> BNGL provenance fails referential or digest validation."""


class CRNTUnsupportedSemanticsError(ValueError):
    """Raised when a model violates CRNT soundness preconditions in strict mode."""


@dataclass(frozen=True)
class CRNRuleOrigin:
    """Link from a generated CRN reaction to one contributing BNGL reaction rule."""

    rule_index: Optional[int]
    rule_name: str
    rule_label: str
    direction: str
    is_bidirectional: bool
    raw_origin: str

    def to_dict(self) -> dict[str, Any]:
        return {
            "rule_index": self.rule_index,
            "rule_name": self.rule_name,
            "rule_label": self.rule_label,
            "direction": self.direction,
            "is_bidirectional": self.is_bidirectional,
            "raw_origin": self.raw_origin,
        }


@dataclass(frozen=True)
class CRNObservableLink:
    """Link from a generated CRN species to one matching BNGL observable."""

    observable_index: int
    name: str
    type: str
    weight: int

    def to_dict(self) -> dict[str, Any]:
        return {
            "observable_index": self.observable_index,
            "name": self.name,
            "type": self.type,
            "weight": self.weight,
        }


@dataclass(frozen=True)
class CRNSpeciesProvenance:
    """Full provenance record for one generated CRN species."""

    crn_id: str
    species_index: int
    canonical_name: str
    molecule_types: Tuple[Tuple[str, int], ...]
    molecule_type_indices: Tuple[int, ...]
    compartment: Optional[str]
    compartment_index: Optional[int]
    seed_species_index: Optional[int]
    initial_amount: float
    initial_amount_parameters: Tuple[str, ...]
    is_constant: bool
    observables: Tuple[CRNObservableLink, ...]
    complex_indices: Tuple[int, ...]
    reactant_reaction_indices: Tuple[int, ...]
    product_reaction_indices: Tuple[int, ...]

    def to_dict(self) -> dict[str, Any]:
        return {
            "crn_id": self.crn_id,
            "species_index": self.species_index,
            "canonical_name": self.canonical_name,
            "molecule_types": [
                {"name": name, "count": count} for name, count in self.molecule_types
            ],
            "molecule_type_indices": list(self.molecule_type_indices),
            "compartment": self.compartment,
            "compartment_index": self.compartment_index,
            "seed_species_index": self.seed_species_index,
            "initial_amount": self.initial_amount,
            "initial_amount_parameters": list(self.initial_amount_parameters),
            "is_constant": self.is_constant,
            "observables": [obs.to_dict() for obs in self.observables],
            "complex_indices": list(self.complex_indices),
            "reactant_reaction_indices": list(self.reactant_reaction_indices),
            "product_reaction_indices": list(self.product_reaction_indices),
        }


@dataclass(frozen=True)
class CRNComplexProvenance:
    """Full provenance record for one CRN reaction complex."""

    crn_id: str
    complex_index: int
    species_indices: Tuple[int, ...]
    species_multiplicities: Tuple[Tuple[int, int], ...]
    reactant_reaction_indices: Tuple[int, ...]
    product_reaction_indices: Tuple[int, ...]

    def to_dict(self) -> dict[str, Any]:
        return {
            "crn_id": self.crn_id,
            "complex_index": self.complex_index,
            "species_indices": list(self.species_indices),
            "species_multiplicities": [
                {"species_index": sp_idx, "multiplicity": mult}
                for sp_idx, mult in self.species_multiplicities
            ],
            "reactant_reaction_indices": list(self.reactant_reaction_indices),
            "product_reaction_indices": list(self.product_reaction_indices),
        }


@dataclass(frozen=True)
class CRNReactionProvenance:
    """Full provenance record for one generated CRN reaction."""

    crn_id: str
    reaction_index: int
    label: str
    origin_rules: Tuple[CRNRuleOrigin, ...]
    parameter_indices: Tuple[int, ...]
    parameter_names: Tuple[str, ...]
    function_indices: Tuple[int, ...]
    function_names: Tuple[str, ...]
    observable_indices: Tuple[int, ...]
    observable_names: Tuple[str, ...]
    compartments: Tuple[str, ...]
    volume_scale: float
    is_non_consuming: bool
    is_absolute_flux: bool
    is_total_rate: bool
    has_delay: bool

    def to_dict(self) -> dict[str, Any]:
        return {
            "crn_id": self.crn_id,
            "reaction_index": self.reaction_index,
            "label": self.label,
            "origin_rules": [origin.to_dict() for origin in self.origin_rules],
            "parameter_indices": list(self.parameter_indices),
            "parameter_names": list(self.parameter_names),
            "function_indices": list(self.function_indices),
            "function_names": list(self.function_names),
            "observable_indices": list(self.observable_indices),
            "observable_names": list(self.observable_names),
            "compartments": list(self.compartments),
            "volume_scale": self.volume_scale,
            "is_non_consuming": self.is_non_consuming,
            "is_absolute_flux": self.is_absolute_flux,
            "is_total_rate": self.is_total_rate,
            "has_delay": self.has_delay,
        }


def _canonical_json(obj: Any) -> str:
    return json.dumps(obj, sort_keys=True, separators=(",", ":"), ensure_ascii=True)


@dataclass(frozen=True)
class CRNProvenance:
    """Complete bidirectional BNGL <-> CRN provenance graph."""

    species: Tuple[CRNSpeciesProvenance, ...]
    complexes: Tuple[CRNComplexProvenance, ...]
    reactions: Tuple[CRNReactionProvenance, ...]
    molecule_type_to_species: Dict[str, Tuple[int, ...]]
    compartment_to_species: Dict[str, Tuple[int, ...]]
    compartment_to_reactions: Dict[str, Tuple[int, ...]]
    seed_species_to_species: Dict[int, int]
    rule_to_reactions: Dict[int, Tuple[int, ...]]
    parameter_to_reactions: Dict[int, Tuple[int, ...]]
    parameter_to_seed_species: Dict[int, Tuple[int, ...]]
    function_to_reactions: Dict[int, Tuple[int, ...]]
    observable_to_species: Dict[int, Tuple[Tuple[int, int], ...]]
    observable_to_reactions: Dict[int, Tuple[int, ...]]
    source_path: Optional[str]
    model_name: str
    generation_converged: bool
    generation_pruned_species: bool
    network_digest: str
    model_signature: str = ""

    def _compute_digest(self) -> str:
        """Compute deterministic SHA-256 digest over semantic CRN + provenance."""
        payload = {
            "provenance_version": CRN_PROVENANCE_VERSION,
            "model_signature": self.model_signature,
            "generation_converged": self.generation_converged,
            "generation_pruned_species": self.generation_pruned_species,
            "species": [sp.to_dict() for sp in self.species],
            "complexes": [c.to_dict() for c in self.complexes],
            "reactions": [r.to_dict() for r in self.reactions],
            "molecule_type_to_species": {
                k: list(v) for k, v in sorted(self.molecule_type_to_species.items())
            },
            "compartment_to_species": {
                k: list(v) for k, v in sorted(self.compartment_to_species.items())
            },
            "compartment_to_reactions": {
                k: list(v) for k, v in sorted(self.compartment_to_reactions.items())
            },
            "seed_species_to_species": {
                str(k): v for k, v in sorted(self.seed_species_to_species.items())
            },
            "rule_to_reactions": {
                str(k): list(v) for k, v in sorted(self.rule_to_reactions.items())
            },
            "parameter_to_reactions": {
                str(k): list(v) for k, v in sorted(self.parameter_to_reactions.items())
            },
            "parameter_to_seed_species": {
                str(k): list(v)
                for k, v in sorted(self.parameter_to_seed_species.items())
            },
            "function_to_reactions": {
                str(k): list(v) for k, v in sorted(self.function_to_reactions.items())
            },
            "observable_to_species": {
                str(k): [[sp_idx, w] for sp_idx, w in v]
                for k, v in sorted(self.observable_to_species.items())
            },
            "observable_to_reactions": {
                str(k): list(v) for k, v in sorted(self.observable_to_reactions.items())
            },
        }
        return hashlib.sha256(_canonical_json(payload).encode("utf-8")).hexdigest()

    def validate(self) -> None:
        """Strictly validate referential integrity, bijections, and SHA-256 digest."""
        num_species = len(self.species)
        num_complexes = len(self.complexes)
        num_reactions = len(self.reactions)

        # 1. Sequential indices and canonical CRN IDs
        for idx, sp in enumerate(self.species):
            if sp.species_index != idx:
                raise CRNProvenanceError(
                    f"species_index mismatch at position {idx}: got {sp.species_index}"
                )
            if sp.crn_id != f"S{idx}":
                raise CRNProvenanceError(
                    f"species crn_id mismatch at {idx}: expected S{idx}, got {sp.crn_id}"
                )

        for idx, comp in enumerate(self.complexes):
            if comp.complex_index != idx:
                raise CRNProvenanceError(
                    f"complex_index mismatch at position {idx}: got {comp.complex_index}"
                )
            if comp.crn_id != f"C{idx}":
                raise CRNProvenanceError(
                    f"complex crn_id mismatch at {idx}: expected C{idx}, got {comp.crn_id}"
                )
            counts = Counter(comp.species_indices)
            expected_mult = tuple(sorted(counts.items()))
            if comp.species_multiplicities != expected_mult:
                raise CRNProvenanceError(
                    f"complex C{idx} species_multiplicities mismatch"
                )
            for sp_idx in comp.species_indices:
                if sp_idx < 0 or sp_idx >= num_species:
                    raise CRNProvenanceError(
                        f"complex C{idx} references out-of-bounds species {sp_idx}"
                    )
                if idx not in self.species[sp_idx].complex_indices:
                    raise CRNProvenanceError(
                        f"complex C{idx} references S{sp_idx}, but S{sp_idx} lacks C{idx}"
                    )

        for idx, sp in enumerate(self.species):
            for c_idx in sp.complex_indices:
                if c_idx < 0 or c_idx >= num_complexes:
                    raise CRNProvenanceError(
                        f"species S{idx} references out-of-bounds complex {c_idx}"
                    )
                if idx not in self.complexes[c_idx].species_indices:
                    raise CRNProvenanceError(
                        f"species S{idx} references C{c_idx}, but C{c_idx} lacks S{idx}"
                    )
            for r_idx in sp.reactant_reaction_indices:
                if r_idx < 0 or r_idx >= num_reactions:
                    raise CRNProvenanceError(
                        f"species S{idx} references out-of-bounds reactant reaction {r_idx}"
                    )
            for r_idx in sp.product_reaction_indices:
                if r_idx < 0 or r_idx >= num_reactions:
                    raise CRNProvenanceError(
                        f"species S{idx} references out-of-bounds product reaction {r_idx}"
                    )

        for idx, rxn in enumerate(self.reactions):
            if rxn.reaction_index != idx:
                raise CRNProvenanceError(
                    f"reaction_index mismatch at position {idx}: got {rxn.reaction_index}"
                )
            if rxn.crn_id != f"R{idx}":
                raise CRNProvenanceError(
                    f"reaction crn_id mismatch at {idx}: expected R{idx}, got {rxn.crn_id}"
                )

        expected_sp_reactant_rxns: List[Set[int]] = [set() for _ in range(num_species)]
        expected_sp_product_rxns: List[Set[int]] = [set() for _ in range(num_species)]
        for idx, comp in enumerate(self.complexes):
            for r_idx in comp.reactant_reaction_indices:
                if r_idx < 0 or r_idx >= num_reactions:
                    raise CRNProvenanceError(
                        f"complex C{idx} references out-of-bounds reactant reaction {r_idx}"
                    )
                for sp_idx in comp.species_indices:
                    expected_sp_reactant_rxns[sp_idx].add(r_idx)
            for r_idx in comp.product_reaction_indices:
                if r_idx < 0 or r_idx >= num_reactions:
                    raise CRNProvenanceError(
                        f"complex C{idx} references out-of-bounds product reaction {r_idx}"
                    )
                for sp_idx in comp.species_indices:
                    expected_sp_product_rxns[sp_idx].add(r_idx)

        for idx, sp in enumerate(self.species):
            if set(sp.reactant_reaction_indices) != expected_sp_reactant_rxns[idx]:
                raise CRNProvenanceError(
                    f"species S{idx} reactant_reaction_indices disagrees with complex incidence"
                )
            if set(sp.product_reaction_indices) != expected_sp_product_rxns[idx]:
                raise CRNProvenanceError(
                    f"species S{idx} product_reaction_indices disagrees with complex incidence"
                )

        # 2. Reverse index exact reconstruction checks
        expected_mol_to_sp: Dict[str, List[int]] = {}
        expected_comp_to_sp: Dict[str, List[int]] = {}
        expected_obs_to_sp: Dict[int, List[Tuple[int, int]]] = {}
        for sp in self.species:
            for mol_name, count in sp.molecule_types:
                if count <= 0:
                    raise CRNProvenanceError(
                        f"species S{sp.species_index} has non-positive count for {mol_name}"
                    )
                expected_mol_to_sp.setdefault(mol_name, []).append(sp.species_index)
            if sp.compartment is not None:
                expected_comp_to_sp.setdefault(sp.compartment, []).append(
                    sp.species_index
                )
            for obs_link in sp.observables:
                expected_obs_to_sp.setdefault(obs_link.observable_index, []).append(
                    (sp.species_index, obs_link.weight)
                )

        if {k: tuple(v) for k, v in expected_mol_to_sp.items()} != {
            k: v for k, v in self.molecule_type_to_species.items() if v
        }:
            raise CRNProvenanceError(
                "molecule_type_to_species reverse index does not match species provenance"
            )
        if {k: tuple(v) for k, v in expected_comp_to_sp.items()} != {
            k: v for k, v in self.compartment_to_species.items() if v
        }:
            raise CRNProvenanceError(
                "compartment_to_species reverse index does not match species provenance"
            )
        if {k: tuple(v) for k, v in expected_obs_to_sp.items()} != {
            k: v for k, v in self.observable_to_species.items() if v
        }:
            raise CRNProvenanceError(
                "observable_to_species reverse index does not match species provenance"
            )

        # Seed species -> species consistency
        for seed_idx, sp_idx in self.seed_species_to_species.items():
            if sp_idx < 0 or sp_idx >= num_species:
                raise CRNProvenanceError(
                    f"seed_species_to_species[{seed_idx}] points to out-of-bounds S{sp_idx}"
                )
            if self.species[sp_idx].seed_species_index is None:
                raise CRNProvenanceError(
                    f"seed_species_to_species[{seed_idx}] -> S{sp_idx}, but S{sp_idx} has seed_species_index=None"
                )
        for sp in self.species:
            if sp.seed_species_index is not None:
                if (
                    self.seed_species_to_species.get(sp.seed_species_index)
                    != sp.species_index
                ):
                    raise CRNProvenanceError(
                        f"S{sp.species_index}.seed_species_index={sp.seed_species_index} missing from seed_species_to_species"
                    )

        expected_comp_to_rxn: Dict[str, List[int]] = {}
        expected_rule_to_rxn: Dict[int, List[int]] = {}
        expected_param_to_rxn: Dict[int, List[int]] = {}
        expected_func_to_rxn: Dict[int, List[int]] = {}
        expected_obs_to_rxn: Dict[int, List[int]] = {}
        for rxn in self.reactions:
            for cname in rxn.compartments:
                expected_comp_to_rxn.setdefault(cname, []).append(rxn.reaction_index)
            seen_rules: Set[int] = set()
            for origin in rxn.origin_rules:
                if (
                    origin.rule_index is not None
                    and origin.rule_index not in seen_rules
                ):
                    seen_rules.add(origin.rule_index)
                    expected_rule_to_rxn.setdefault(origin.rule_index, []).append(
                        rxn.reaction_index
                    )
            for p_idx in rxn.parameter_indices:
                expected_param_to_rxn.setdefault(p_idx, []).append(rxn.reaction_index)
            for f_idx in rxn.function_indices:
                expected_func_to_rxn.setdefault(f_idx, []).append(rxn.reaction_index)
            for o_idx in rxn.observable_indices:
                expected_obs_to_rxn.setdefault(o_idx, []).append(rxn.reaction_index)

        if {k: tuple(v) for k, v in expected_comp_to_rxn.items()} != {
            k: v for k, v in self.compartment_to_reactions.items() if v
        }:
            raise CRNProvenanceError(
                "compartment_to_reactions reverse index does not match reaction provenance"
            )
        if {k: tuple(v) for k, v in expected_rule_to_rxn.items()} != {
            k: v for k, v in self.rule_to_reactions.items() if v
        }:
            raise CRNProvenanceError(
                "rule_to_reactions reverse index does not match reaction origin_rules"
            )
        if {k: tuple(v) for k, v in expected_param_to_rxn.items()} != {
            k: v for k, v in self.parameter_to_reactions.items() if v
        }:
            raise CRNProvenanceError(
                "parameter_to_reactions reverse index does not match reaction provenance"
            )
        if {k: tuple(v) for k, v in expected_func_to_rxn.items()} != {
            k: v for k, v in self.function_to_reactions.items() if v
        }:
            raise CRNProvenanceError(
                "function_to_reactions reverse index does not match reaction provenance"
            )
        if {k: tuple(v) for k, v in expected_obs_to_rxn.items()} != {
            k: v for k, v in self.observable_to_reactions.items() if v
        }:
            raise CRNProvenanceError(
                "observable_to_reactions reverse index does not match reaction provenance"
            )

        # 3. Cryptographic digest verification
        expected_digest = self._compute_digest()
        if self.network_digest != expected_digest:
            raise CRNProvenanceError(
                f"CRN provenance digest mismatch: expected {expected_digest}, "
                f"got {self.network_digest}"
            )

    def to_dict(self) -> dict[str, Any]:
        return {
            "provenance_version": CRN_PROVENANCE_VERSION,
            "source_path": self.source_path,
            "model_name": self.model_name,
            "generation_converged": self.generation_converged,
            "generation_pruned_species": self.generation_pruned_species,
            "network_digest": self.network_digest,
            "molecule_type_to_species": {
                k: list(v) for k, v in sorted(self.molecule_type_to_species.items())
            },
            "compartment_to_species": {
                k: list(v) for k, v in sorted(self.compartment_to_species.items())
            },
            "compartment_to_reactions": {
                k: list(v) for k, v in sorted(self.compartment_to_reactions.items())
            },
            "seed_species_to_species": {
                str(k): v for k, v in sorted(self.seed_species_to_species.items())
            },
            "rule_to_reactions": {
                str(k): list(v) for k, v in sorted(self.rule_to_reactions.items())
            },
            "parameter_to_reactions": {
                str(k): list(v) for k, v in sorted(self.parameter_to_reactions.items())
            },
            "parameter_to_seed_species": {
                str(k): list(v)
                for k, v in sorted(self.parameter_to_seed_species.items())
            },
            "function_to_reactions": {
                str(k): list(v) for k, v in sorted(self.function_to_reactions.items())
            },
            "observable_to_species": {
                str(k): [{"species_index": sp_idx, "weight": w} for sp_idx, w in v]
                for k, v in sorted(self.observable_to_species.items())
            },
            "observable_to_reactions": {
                str(k): list(v) for k, v in sorted(self.observable_to_reactions.items())
            },
        }


def _extract_identifiers(text: str) -> Set[str]:
    return set(re.findall(r"[A-Za-z_][A-Za-z0-9_]*", text))


def _resolve_rule_origin(
    raw_origin: str,
    rules_by_key: Dict[str, Tuple[int, Any]],
) -> CRNRuleOrigin:
    direction = "forward"
    base_key = raw_origin
    if raw_origin not in rules_by_key and raw_origin.startswith("_reverse__"):
        direction = "reverse"
        base_key = raw_origin[len("_reverse__") :]

    entry = rules_by_key.get(base_key)
    if entry is not None:
        rule_idx, rule = entry
        default_key = f"R{rule_idx + 1}"
        rule_name = getattr(rule, "rule_name", "") or default_key
        rule_label = (getattr(rule, "label", "") or "").rstrip(":") or default_key
        is_bi = bool(getattr(rule, "is_bidirectional", False))
        return CRNRuleOrigin(
            rule_index=rule_idx,
            rule_name=rule_name,
            rule_label=rule_label,
            direction=direction,
            is_bidirectional=is_bi,
            raw_origin=raw_origin,
        )
    return CRNRuleOrigin(
        rule_index=None,
        rule_name=base_key,
        rule_label=base_key,
        direction=direction,
        is_bidirectional=(direction == "reverse"),
        raw_origin=raw_origin,
    )


def build_crn_provenance(
    model: "BioNetGenModel",
    network: Any,
    species: Sequence["CRNSpecies"],
    complexes: Sequence["CRNComplex"],
    reactions: Sequence["CRNReaction"],
    volume_scales: Optional[Sequence[float]] = None,
) -> CRNProvenance:
    """Construct and validate the full bidirectional BNGL <-> CRN provenance graph."""
    from bionetgen.model import _cpp

    num_species = len(species)
    num_complexes = len(complexes)

    # Model-level lookup tables
    mol_type_idx_by_name = {mt.name: i for i, mt in enumerate(model.molecule_types)}
    comp_idx_by_name = {c.name: i for i, c in enumerate(model.compartments)}
    param_idx_by_name = {p.name: i for i, p in enumerate(model.parameters)}
    func_idx_by_name = {f.name: i for i, f in enumerate(model.functions)}
    obs_idx_by_name = {o.name: i for i, o in enumerate(model.observables)}

    rules_by_key: Dict[str, Tuple[int, Any]] = {}
    for idx, rule in enumerate(model.reaction_rules):
        default_key = f"R{idx + 1}"
        rules_by_key[default_key] = (idx, rule)
        rname = getattr(rule, "rule_name", "")
        if rname:
            rules_by_key.setdefault(rname, (idx, rule))
        rlabel = (getattr(rule, "label", "") or "").rstrip(":")
        if rlabel:
            rules_by_key.setdefault(rlabel, (idx, rule))

    # Native C++ provenance properties on GeneratedNetwork
    raw_stoichs = getattr(network, "species_molecule_stoichiometry", None)
    raw_comps = getattr(network, "species_compartments", None)
    raw_const = getattr(network, "species_is_constant", None)
    raw_amounts = getattr(network, "species_initial_amounts", None)
    raw_seed_indices = getattr(network, "seed_species_indices", None)
    raw_origin_rules = getattr(network, "reaction_origin_rules", None)
    raw_rxn_flags = getattr(network, "reaction_flags", None)

    # Seed species -> generated species mapping
    seed_species_to_species: Dict[int, int] = {}
    first_seed_for_species: Dict[int, int] = {}
    all_seeds_for_species: Dict[int, List[int]] = {}
    parameter_to_seed_species_lists: Dict[int, List[int]] = {}
    seed_amount_params_by_seed: Dict[int, Tuple[str, ...]] = {}

    for seed_idx, seed in enumerate(model.seed_species):
        amt_expr = (
            seed.amount.to_string()
            if hasattr(seed.amount, "to_string")
            else str(seed.amount)
        )
        referenced = tuple(
            sorted(_extract_identifiers(amt_expr) & param_idx_by_name.keys())
        )
        seed_amount_params_by_seed[seed_idx] = referenced
        for pname in referenced:
            parameter_to_seed_species_lists.setdefault(
                param_idx_by_name[pname], []
            ).append(seed_idx)

    if raw_seed_indices is not None and len(raw_seed_indices) == len(
        model.seed_species
    ):
        for seed_idx, sp_idx in enumerate(raw_seed_indices):
            sp_i = int(sp_idx)
            seed_species_to_species[seed_idx] = sp_i
            first_seed_for_species.setdefault(sp_i, seed_idx)
            all_seeds_for_species.setdefault(sp_i, []).append(seed_idx)
    else:
        # Fallback if using a mock network without seed_species_indices
        for seed_idx in range(min(len(model.seed_species), num_species)):
            seed_species_to_species[seed_idx] = seed_idx
            first_seed_for_species.setdefault(seed_idx, seed_idx)
            all_seeds_for_species.setdefault(seed_idx, []).append(seed_idx)

    # Native C++ observable -> species weights
    species_obs_links: List[List[CRNObservableLink]] = [[] for _ in range(num_species)]
    observable_to_species: Dict[int, Tuple[Tuple[int, int], ...]] = {}
    if (
        _cpp is not None
        and hasattr(_cpp, "observable_species_weights")
        and model.observables
    ):
        obs_weights = _cpp.observable_species_weights(model._model, network)
        for obs_idx, (obs_name, obs_type, pairs) in enumerate(obs_weights):
            clean_pairs: List[Tuple[int, int]] = []
            for sp_idx, weight in pairs:
                sp_i = int(sp_idx)
                w_i = int(weight)
                clean_pairs.append((sp_i, w_i))
                species_obs_links[sp_i].append(
                    CRNObservableLink(
                        observable_index=obs_idx,
                        name=obs_name,
                        type=obs_type,
                        weight=w_i,
                    )
                )
            if clean_pairs:
                observable_to_species[obs_idx] = tuple(clean_pairs)

    # Complex incidence maps
    species_to_complexes: List[List[int]] = [[] for _ in range(num_species)]
    complex_reactant_rxns: List[List[int]] = [[] for _ in range(num_complexes)]
    complex_product_rxns: List[List[int]] = [[] for _ in range(num_complexes)]
    species_reactant_rxns: List[List[int]] = [[] for _ in range(num_species)]
    species_product_rxns: List[List[int]] = [[] for _ in range(num_species)]

    for c_idx, comp in enumerate(complexes):
        for sp_idx in sorted(set(comp.species)):
            species_to_complexes[sp_idx].append(c_idx)

    for r_idx, rxn in enumerate(reactions):
        if 0 <= rxn.reactant_complex < num_complexes:
            complex_reactant_rxns[rxn.reactant_complex].append(r_idx)
        if 0 <= rxn.product_complex < num_complexes:
            complex_product_rxns[rxn.product_complex].append(r_idx)
        for sp_idx in sorted(set(rxn.reactants)):
            species_reactant_rxns[sp_idx].append(r_idx)
        for sp_idx in sorted(set(rxn.products)):
            species_product_rxns[sp_idx].append(r_idx)

    # Build CRNSpeciesProvenance records
    species_provs: List[CRNSpeciesProvenance] = []
    mol_to_sp_lists: Dict[str, List[int]] = {}
    comp_to_sp_lists: Dict[str, List[int]] = {}
    species_comp_names: List[Optional[str]] = []

    for sp_idx, sp in enumerate(species):
        if raw_stoichs is not None and sp_idx < len(raw_stoichs):
            mol_pairs = tuple(
                sorted(
                    (str(k), int(v))
                    for k, v in raw_stoichs[sp_idx].items()
                    if int(v) > 0
                )
            )
        else:
            mol_pairs = ()
        mol_indices = tuple(
            sorted(
                mol_type_idx_by_name[name]
                for name, _ in mol_pairs
                if name in mol_type_idx_by_name
            )
        )
        for name, _ in mol_pairs:
            mol_to_sp_lists.setdefault(name, []).append(sp_idx)

        comp_raw = (
            raw_comps[sp_idx]
            if raw_comps is not None and sp_idx < len(raw_comps)
            else ""
        )
        comp_name = comp_raw if comp_raw else None
        species_comp_names.append(comp_name)
        comp_index = comp_idx_by_name.get(comp_name) if comp_name is not None else None
        if comp_name is not None:
            comp_to_sp_lists.setdefault(comp_name, []).append(sp_idx)

        is_const = (
            bool(raw_const[sp_idx])
            if raw_const is not None and sp_idx < len(raw_const)
            else bool(sp.is_constant)
        )
        init_amt = (
            float(raw_amounts[sp_idx])
            if raw_amounts is not None and sp_idx < len(raw_amounts)
            else 0.0
        )
        seed_idx = first_seed_for_species.get(sp_idx)
        merged_seed_indices = all_seeds_for_species.get(sp_idx, ())
        init_amt_params = tuple(
            sorted(
                {
                    pname
                    for s_idx in merged_seed_indices
                    for pname in seed_amount_params_by_seed.get(s_idx, ())
                }
            )
        )

        species_provs.append(
            CRNSpeciesProvenance(
                crn_id=f"S{sp_idx}",
                species_index=sp_idx,
                canonical_name=sp.name,
                molecule_types=mol_pairs,
                molecule_type_indices=mol_indices,
                compartment=comp_name,
                compartment_index=comp_index,
                seed_species_index=seed_idx,
                initial_amount=init_amt,
                initial_amount_parameters=init_amt_params,
                is_constant=is_const,
                observables=tuple(species_obs_links[sp_idx]),
                complex_indices=tuple(species_to_complexes[sp_idx]),
                reactant_reaction_indices=tuple(species_reactant_rxns[sp_idx]),
                product_reaction_indices=tuple(species_product_rxns[sp_idx]),
            )
        )

    # Build CRNComplexProvenance records
    complex_provs: List[CRNComplexProvenance] = []
    for c_idx, comp in enumerate(complexes):
        mult = tuple(sorted(Counter(comp.species).items()))
        complex_provs.append(
            CRNComplexProvenance(
                crn_id=f"C{c_idx}",
                complex_index=c_idx,
                species_indices=tuple(comp.species),
                species_multiplicities=mult,
                reactant_reaction_indices=tuple(complex_reactant_rxns[c_idx]),
                product_reaction_indices=tuple(complex_product_rxns[c_idx]),
            )
        )

    # Build CRNReactionProvenance records
    reaction_provs: List[CRNReactionProvenance] = []
    comp_to_rxn_lists: Dict[str, List[int]] = {}
    rule_to_rxn_lists: Dict[int, List[int]] = {}
    param_to_rxn_lists: Dict[int, List[int]] = {}
    func_to_rxn_lists: Dict[int, List[int]] = {}
    obs_to_rxn_lists: Dict[int, List[int]] = {}

    for r_idx, rxn in enumerate(reactions):
        if raw_origin_rules is not None and r_idx < len(raw_origin_rules):
            raw_origins = list(raw_origin_rules[r_idx])
        elif rxn.rate_law is not None and rxn.rate_law.rule_name:
            raw_origins = [rxn.rate_law.rule_name]
        else:
            raw_origins = []

        origin_objs = tuple(
            _resolve_rule_origin(raw_name, rules_by_key) for raw_name in raw_origins
        )
        seen_rule_indices: Set[int] = set()
        for origin in origin_objs:
            if (
                origin.rule_index is not None
                and origin.rule_index not in seen_rule_indices
            ):
                seen_rule_indices.add(origin.rule_index)
                rule_to_rxn_lists.setdefault(origin.rule_index, []).append(r_idx)

        param_names = rxn.rate_law.parameters if rxn.rate_law is not None else ()
        func_names = rxn.rate_law.functions if rxn.rate_law is not None else ()
        obs_names = rxn.rate_law.observables if rxn.rate_law is not None else ()

        param_indices = tuple(
            sorted(param_idx_by_name[n] for n in param_names if n in param_idx_by_name)
        )
        func_indices = tuple(
            sorted(func_idx_by_name[n] for n in func_names if n in func_idx_by_name)
        )
        obs_indices = tuple(
            sorted(obs_idx_by_name[n] for n in obs_names if n in obs_idx_by_name)
        )

        for p_idx in param_indices:
            param_to_rxn_lists.setdefault(p_idx, []).append(r_idx)
        for f_idx in func_indices:
            func_to_rxn_lists.setdefault(f_idx, []).append(r_idx)
        for o_idx in obs_indices:
            obs_to_rxn_lists.setdefault(o_idx, []).append(r_idx)

        rxn_comps = tuple(
            sorted(
                {
                    species_comp_names[sp_idx]
                    for sp_idx in (*rxn.reactants, *rxn.products)
                    if sp_idx < len(species_comp_names)
                    and species_comp_names[sp_idx] is not None
                }
            )
        )
        for cname in rxn_comps:
            comp_to_rxn_lists.setdefault(cname, []).append(r_idx)

        vol_scale = (
            float(volume_scales[r_idx])
            if volume_scales is not None and r_idx < len(volume_scales)
            else 1.0
        )
        if raw_rxn_flags is not None and r_idx < len(raw_rxn_flags):
            is_nc, is_af, is_tr, has_delay = (bool(x) for x in raw_rxn_flags[r_idx])
        else:
            is_nc = is_af = is_tr = has_delay = False

        reaction_provs.append(
            CRNReactionProvenance(
                crn_id=f"R{r_idx}",
                reaction_index=r_idx,
                label=rxn.label,
                origin_rules=origin_objs,
                parameter_indices=param_indices,
                parameter_names=tuple(param_names),
                function_indices=func_indices,
                function_names=tuple(func_names),
                observable_indices=obs_indices,
                observable_names=tuple(obs_names),
                compartments=rxn_comps,
                volume_scale=vol_scale,
                is_non_consuming=is_nc,
                is_absolute_flux=is_af,
                is_total_rate=is_tr,
                has_delay=has_delay,
            )
        )

    # Canonical semantic model signature (excludes source_path and model_name)
    model_sig_payload = {
        "units": {
            "substance": model._model.substance_units,
            "defaults": dict(model._model.unit_defaults),
            "definitions": list(model._model.unit_definitions),
        },
        "compartments": [
            [
                c.name,
                int(c.dimension),
                float(c.volume),
                c.parent or None,
                c.unit or None,
            ]
            for c in model.compartments
        ],
        "parameters": [
            [p.name, p.expression.to_string(), p.value, p.unit]
            for p in model.parameters
        ],
        "molecule_types": [
            [
                mt.name,
                [[comp.name, list(comp.allowed_states)] for comp in mt.components],
                bool(mt.is_population),
            ]
            for mt in model.molecule_types
        ],
        "seed_species": [
            [
                s.pattern,
                s.amount.to_string(),
                bool(s.is_constant),
                s.compartment,
                s.unit,
            ]
            for s in model.seed_species
        ],
        "observables": [[o.name, o.type, list(o.patterns)] for o in model.observables],
        "functions": [
            [f.name, list(f.args), f.expression.to_string()] for f in model.functions
        ],
        "reaction_rules": [
            [
                (r.label or "").rstrip(":"),
                getattr(r, "rule_name", ""),
                bool(r.is_bidirectional),
                list(r.reactant_patterns),
                list(r.product_patterns),
                list(r.rates),
                list(r.modifiers),
            ]
            for r in model.reaction_rules
        ],
        "reactions_rate_laws": [
            (
                [
                    r.rate_law.type,
                    r.rate_law.expression,
                    r.rate_law.factor,
                    list(r.rate_law.parameters),
                    list(r.rate_law.functions),
                    list(r.rate_law.observables),
                ]
                if r.rate_law is not None
                else None
            )
            for r in reactions
        ],
    }
    model_signature = hashlib.sha256(
        _canonical_json(model_sig_payload).encode("utf-8")
    ).hexdigest()

    prov = CRNProvenance(
        species=tuple(species_provs),
        complexes=tuple(complex_provs),
        reactions=tuple(reaction_provs),
        molecule_type_to_species={
            k: tuple(v) for k, v in sorted(mol_to_sp_lists.items())
        },
        compartment_to_species={
            k: tuple(v) for k, v in sorted(comp_to_sp_lists.items())
        },
        compartment_to_reactions={
            k: tuple(v) for k, v in sorted(comp_to_rxn_lists.items())
        },
        seed_species_to_species=seed_species_to_species,
        rule_to_reactions={k: tuple(v) for k, v in sorted(rule_to_rxn_lists.items())},
        parameter_to_reactions={
            k: tuple(v) for k, v in sorted(param_to_rxn_lists.items())
        },
        parameter_to_seed_species={
            k: tuple(v) for k, v in sorted(parameter_to_seed_species_lists.items())
        },
        function_to_reactions={
            k: tuple(v) for k, v in sorted(func_to_rxn_lists.items())
        },
        observable_to_species=observable_to_species,
        observable_to_reactions={
            k: tuple(v) for k, v in sorted(obs_to_rxn_lists.items())
        },
        source_path=model._source_path,
        model_name=model.name,
        generation_converged=bool(getattr(network, "generation_converged", True)),
        generation_pruned_species=bool(
            getattr(network, "generation_pruned_species", False)
        ),
        network_digest="",
        model_signature=model_signature,
    )
    digest = prov._compute_digest()
    prov = CRNProvenance(
        species=prov.species,
        complexes=prov.complexes,
        reactions=prov.reactions,
        molecule_type_to_species=prov.molecule_type_to_species,
        compartment_to_species=prov.compartment_to_species,
        compartment_to_reactions=prov.compartment_to_reactions,
        seed_species_to_species=prov.seed_species_to_species,
        rule_to_reactions=prov.rule_to_reactions,
        parameter_to_reactions=prov.parameter_to_reactions,
        parameter_to_seed_species=prov.parameter_to_seed_species,
        function_to_reactions=prov.function_to_reactions,
        observable_to_species=prov.observable_to_species,
        observable_to_reactions=prov.observable_to_reactions,
        source_path=prov.source_path,
        model_name=prov.model_name,
        generation_converged=prov.generation_converged,
        generation_pruned_species=prov.generation_pruned_species,
        network_digest=digest,
        model_signature=model_signature,
    )
    prov.validate()
    return prov


# ─── CRNT Projection & Eligibility ────────────────────────────────────────────


@dataclass(frozen=True)
class CRNTEligibility:
    """Soundness preconditions for dynamical CRNT theorems."""

    is_converged: bool
    is_pruned: bool
    all_mass_action: bool
    non_mass_action_reactions: Tuple[int, ...]
    has_delays: bool
    has_events: bool
    warnings: Tuple[str, ...]
    dynamical_claims_valid: bool
    delay_mass_action_eligible: bool = False
    all_positive_rates: bool = True
    non_positive_rate_reactions: Tuple[int, ...] = ()

    def to_dict(self) -> dict[str, Any]:
        return {
            "is_converged": self.is_converged,
            "is_pruned": self.is_pruned,
            "all_mass_action": self.all_mass_action,
            "non_mass_action_reactions": list(self.non_mass_action_reactions),
            "all_positive_rates": self.all_positive_rates,
            "non_positive_rate_reactions": list(self.non_positive_rate_reactions),
            "has_delays": self.has_delays,
            "has_events": self.has_events,
            "warnings": list(self.warnings),
            "dynamical_claims_valid": self.dynamical_claims_valid,
            "delay_mass_action_eligible": self.delay_mass_action_eligible,
        }


@dataclass(frozen=True)
class CRNTProjectionMap:
    """Exact bijection between ``crnt-lean`` carrier indices and BNG3 CRN indices."""

    include_constant_species: bool
    crnt_to_bngl_species: Tuple[int, ...]
    bngl_to_crnt_species: Dict[int, int]
    excluded_constant_species: Tuple[int, ...]
    crnt_to_bngl_reactions: Tuple[int, ...]

    def to_dict(self) -> dict[str, Any]:
        return {
            "include_constant_species": self.include_constant_species,
            "crnt_to_bngl_species": list(self.crnt_to_bngl_species),
            "bngl_to_crnt_species": {
                str(k): v for k, v in sorted(self.bngl_to_crnt_species.items())
            },
            "excluded_constant_species": list(self.excluded_constant_species),
            "crnt_to_bngl_reactions": list(self.crnt_to_bngl_reactions),
        }


@dataclass(frozen=True)
class CRNTLeanNetworkPayload:
    """``crnt-lean`` NetworkData JSON payload with projection and provenance."""

    network_data: dict[str, Any]
    projection: CRNTProjectionMap
    eligibility: CRNTEligibility
    provenance_digest: str

    def to_dict(self) -> dict[str, Any]:
        return {
            "network_data": self.network_data,
            "projection": self.projection.to_dict(),
            "eligibility": self.eligibility.to_dict(),
            "provenance_digest": self.provenance_digest,
        }


def _evaluate_mass_action_effective_rates(
    model: "BioNetGenModel",
    *,
    include_constant_species: bool = False,
) -> Optional[Tuple[List[float], List[float]]]:
    """Return ``(rate_constants, initial_state)`` from the compiled ODE network when available."""
    try:
        from bionetgen import _bionetgen_cpp as _cpp
    except Exception:
        return None
    if _cpp is None or not hasattr(_cpp, "jax_ode_flatten"):
        return None
    get_net = getattr(model, "_get_crn_network", None)
    if not callable(get_net):
        return None
    try:
        network = get_net()
    except Exception:
        return None
    alg_rules = list(getattr(model, "_algebraic_rules", None) or [])
    try:
        flat = _cpp.jax_ode_flatten(model._model, network, alg_rules)
    except TypeError:
        try:
            flat = _cpp.jax_ode_flatten(model._model, network)
        except Exception:
            return None
    except Exception:
        return None
    rate_constants = [float(v) for v in flat.get("rate_constants", ())]
    initial_state = [float(v) for v in flat.get("initial_state", ())]
    return rate_constants, initial_state


def compute_crnt_eligibility(
    model: "BioNetGenModel",
    *,
    include_constant_species: bool = False,
) -> CRNTEligibility:
    """Assess whether the generated network satisfies mass-action CRNT assumptions."""
    prov = model.crn_provenance
    species = getattr(model, "species", ())
    reactions = model.reactions
    non_ma: List[int] = []
    non_pos_rates: List[int] = []
    has_delays = False

    eval_rates = _evaluate_mass_action_effective_rates(
        model, include_constant_species=include_constant_species
    )
    rate_constants = eval_rates[0] if eval_rates is not None else None
    initial_state = eval_rates[1] if eval_rates is not None else None

    for rxn in reactions:
        rl_type = rxn.rate_law.type if rxn.rate_law is not None else "unknown"
        is_non_ma_flag = rxn.provenance is not None and (
            rxn.provenance.is_total_rate
            or rxn.provenance.is_absolute_flux
            or rxn.provenance.is_non_consuming
        )
        if rl_type != "mass_action" or is_non_ma_flag:
            non_ma.append(rxn.index)
        else:
            rate_ok = True
            if rate_constants is not None and rxn.index < len(rate_constants):
                k_eff = rate_constants[rxn.index]
                if not math.isfinite(k_eff) or k_eff <= 0.0:
                    rate_ok = False
            elif rxn.rate_law is not None and hasattr(rxn.rate_law, "factor"):
                factor = float(rxn.rate_law.factor)
                if not math.isfinite(factor) or factor <= 0.0:
                    rate_ok = False
            if rate_ok and not include_constant_species:
                prov_species = getattr(prov, "species", ())
                for sp_idx in getattr(rxn, "reactants", ()):
                    if sp_idx < len(species) and getattr(
                        species[sp_idx], "is_constant", False
                    ):
                        if initial_state is not None and sp_idx < len(initial_state):
                            init_val = initial_state[sp_idx]
                        elif sp_idx < len(prov_species):
                            init_val = float(prov_species[sp_idx].initial_amount)
                        else:
                            init_val = 1.0
                        if not math.isfinite(init_val) or init_val <= 0.0:
                            rate_ok = False
                            break
            if not rate_ok:
                non_pos_rates.append(rxn.index)
        if rxn.provenance is not None and rxn.provenance.has_delay:
            has_delays = True
    if not has_delays:
        has_delays = any(
            bool(getattr(rule, "has_delay", False)) for rule in model.reaction_rules
        )
    has_events = bool(getattr(model._model, "num_events", 0) > 0)
    has_algebraic_rules = bool(getattr(model, "_algebraic_rules", None))

    warnings: List[str] = []
    if not prov.generation_converged:
        warnings.append("network generation did not converge (truncated at max_iter)")
    if prov.generation_pruned_species:
        warnings.append(
            "network generation pruned candidate species (max_agg/max_stoich)"
        )
    if non_ma:
        warnings.append(f"{len(non_ma)} reaction(s) are not pure mass-action: {non_ma}")
    if non_pos_rates:
        warnings.append(
            f"{len(non_pos_rates)} reaction(s) have non-positive effective rate "
            f"constants: {non_pos_rates} (mass-action CRNT theorems require "
            f"strictly positive rates on every reaction)"
        )
    if has_delays:
        warnings.append("model contains delayed reactions")
    if has_events:
        warnings.append("model contains discrete events")
    if has_algebraic_rules:
        warnings.append("model contains algebraic rules (DAE)")

    valid = (
        prov.generation_converged
        and not prov.generation_pruned_species
        and not non_ma
        and not non_pos_rates
        and not has_delays
        and not has_events
        and not has_algebraic_rules
    )
    delay_ma_eligible = (
        prov.generation_converged
        and not prov.generation_pruned_species
        and not non_ma
        and not non_pos_rates
        and has_delays
        and not has_events
        and not has_algebraic_rules
    )
    return CRNTEligibility(
        is_converged=prov.generation_converged,
        is_pruned=prov.generation_pruned_species,
        all_mass_action=not non_ma,
        non_mass_action_reactions=tuple(non_ma),
        has_delays=has_delays,
        has_events=has_events,
        warnings=tuple(warnings),
        dynamical_claims_valid=valid,
        delay_mass_action_eligible=delay_ma_eligible,
        all_positive_rates=not non_pos_rates,
        non_positive_rate_reactions=tuple(non_pos_rates),
    )


def export_crnt_lean_network_data(
    model: "BioNetGenModel",
    *,
    include_constant_species: bool = False,
) -> CRNTLeanNetworkPayload:
    """Export a ``BioNetGenModel`` to ``marpaia/crnt-lean`` ``NetworkData`` JSON."""
    prov = model.crn_provenance
    species = model.species
    reactions = model.reactions

    crnt_to_bngl: List[int] = []
    excluded_const: List[int] = []
    for sp in species:
        if sp.is_constant and not include_constant_species:
            excluded_const.append(sp.index)
        else:
            crnt_to_bngl.append(sp.index)

    bngl_to_crnt = {
        bngl_idx: crnt_idx for crnt_idx, bngl_idx in enumerate(crnt_to_bngl)
    }
    num_crnt_species = len(crnt_to_bngl)

    nd_reactions: List[dict[str, List[int]]] = []
    for rxn in reactions:
        src = [0] * num_crnt_species
        tgt = [0] * num_crnt_species
        for sp_idx in rxn.reactants:
            mapped = bngl_to_crnt.get(sp_idx)
            if mapped is not None:
                src[mapped] += 1
        for sp_idx in rxn.products:
            mapped = bngl_to_crnt.get(sp_idx)
            if mapped is not None:
                tgt[mapped] += 1
        nd_reactions.append({"source": src, "target": tgt})

    projection = CRNTProjectionMap(
        include_constant_species=include_constant_species,
        crnt_to_bngl_species=tuple(crnt_to_bngl),
        bngl_to_crnt_species=bngl_to_crnt,
        excluded_constant_species=tuple(excluded_const),
        crnt_to_bngl_reactions=tuple(r.index for r in reactions),
    )
    eligibility = compute_crnt_eligibility(
        model, include_constant_species=include_constant_species
    )
    network_data = {
        "numSpecies": num_crnt_species,
        "reactions": nd_reactions,
    }
    return CRNTLeanNetworkPayload(
        network_data=network_data,
        projection=projection,
        eligibility=eligibility,
        provenance_digest=prov.network_digest,
    )


# ─── Path A: crnt-lean Analyzer Bridge (Contract v19) ─────────────────────────


@dataclass(frozen=True)
class CRNTAnalysisResult:
    """Typed wrapper for ``marpaia/crnt-lean`` Analysis v19 output + BNGL provenance."""

    version: int
    deficiency: int
    num_species: int
    num_complexes: int
    num_reactions: int
    num_linkage_classes: int
    num_strong_linkage_classes: int
    num_terminal_slc: int
    stoich_rank: int
    conservation_law_dim: int
    weakly_reversible: bool
    has_siphon: bool
    minimal_siphons: Tuple[Tuple[int, ...], ...]
    has_critical_siphon: bool
    persistence_structural: bool
    persistence_certified: bool
    persistence_single_linkage: bool
    deficiency_one_conditions: bool
    no_positive_periodic_orbit_certified: bool
    stoich_rank_two: bool
    acr_species: Tuple[int, ...]
    sr_sign_consistent: bool
    sr_p_matrix_point_indep: bool
    num_diagonal_drive_species: int
    gershgorin_stability_margin: Optional[float]
    gershgorin_col_stability_margin: Optional[float]
    hopf_boundary_margin: Optional[float]
    acr_bngl_species: Tuple["CRNSpecies", ...]
    minimal_siphon_bngl_species: Tuple[Tuple["CRNSpecies", ...], ...]
    projection: CRNTProjectionMap
    eligibility: CRNTEligibility
    dynamical_claims_valid: bool
    provenance_digest: str
    crnt_lean_revision: Optional[str]
    raw: dict[str, Any]
    unconditional_wr_persistence: Optional[bool] = None
    is_conservative: Optional[bool] = None
    one_terminal_slc_per_linkage_class: Optional[bool] = None
    deficiency_one_hypotheses: Optional[bool] = None

    def to_dict(self) -> dict[str, Any]:
        return {
            "version": self.version,
            "deficiency": self.deficiency,
            "num_species": self.num_species,
            "num_complexes": self.num_complexes,
            "num_reactions": self.num_reactions,
            "num_linkage_classes": self.num_linkage_classes,
            "num_strong_linkage_classes": self.num_strong_linkage_classes,
            "num_terminal_slc": self.num_terminal_slc,
            "stoich_rank": self.stoich_rank,
            "conservation_law_dim": self.conservation_law_dim,
            "weakly_reversible": self.weakly_reversible,
            "has_siphon": self.has_siphon,
            "minimal_siphons": [list(s) for s in self.minimal_siphons],
            "has_critical_siphon": self.has_critical_siphon,
            "persistence_structural": self.persistence_structural,
            "persistence_certified": self.persistence_certified,
            "persistence_single_linkage": self.persistence_single_linkage,
            "deficiency_one_conditions": self.deficiency_one_conditions,
            "no_positive_periodic_orbit_certified": self.no_positive_periodic_orbit_certified,
            "stoich_rank_two": self.stoich_rank_two,
            "acr_species": list(self.acr_species),
            "acr_bngl_species": [sp.name for sp in self.acr_bngl_species],
            "minimal_siphon_bngl_species": [
                [sp.name for sp in siphon]
                for siphon in self.minimal_siphon_bngl_species
            ],
            "sr_sign_consistent": self.sr_sign_consistent,
            "sr_p_matrix_point_indep": self.sr_p_matrix_point_indep,
            "num_diagonal_drive_species": self.num_diagonal_drive_species,
            "gershgorin_stability_margin": self.gershgorin_stability_margin,
            "gershgorin_col_stability_margin": self.gershgorin_col_stability_margin,
            "hopf_boundary_margin": self.hopf_boundary_margin,
            "unconditional_wr_persistence": self.unconditional_wr_persistence,
            "is_conservative": self.is_conservative,
            "one_terminal_slc_per_linkage_class": self.one_terminal_slc_per_linkage_class,
            "deficiency_one_hypotheses": self.deficiency_one_hypotheses,
            "dynamical_claims_valid": self.dynamical_claims_valid,
            "provenance_digest": self.provenance_digest,
            "crnt_lean_revision": self.crnt_lean_revision,
            "projection": self.projection.to_dict(),
            "eligibility": self.eligibility.to_dict(),
        }


def _optional_rational_float(val: Any, field_name: str) -> Optional[float]:
    """Parse a ``crnt-lean`` v19 rational margin (``[num, den]``, float, or ``None``)."""
    if val is None:
        return None
    if isinstance(val, (list, tuple)):
        if len(val) != 2:
            raise ValueError(
                f"crnt-lean Analysis {field_name} rational array must have length 2, "
                f"got {val!r}"
            )
        num, den = val
        if (
            isinstance(num, bool)
            or isinstance(den, bool)
            or not isinstance(num, int)
            or not isinstance(den, int)
        ):
            raise ValueError(
                f"crnt-lean Analysis {field_name} rational pair must contain ints, "
                f"got {val!r}"
            )
        if den == 0:
            raise ValueError(
                f"crnt-lean Analysis {field_name} rational has zero denominator: {val!r}"
            )
        try:
            out = float(Fraction(num, den))
        except OverflowError as exc:
            raise ValueError(
                f"crnt-lean Analysis {field_name} rational overflows float64: {val!r}"
            ) from exc
        if not math.isfinite(out):
            raise ValueError(
                f"crnt-lean Analysis {field_name} rational is non-finite: {val!r}"
            )
        return out
    if isinstance(val, (int, float)) and not isinstance(val, bool):
        try:
            out = float(val)
        except OverflowError as exc:
            raise ValueError(
                f"crnt-lean Analysis {field_name} value overflows float64: {val!r}"
            ) from exc
        if not math.isfinite(out):
            raise ValueError(
                f"crnt-lean Analysis {field_name} value is non-finite: {val!r}"
            )
        return out
    raise ValueError(
        f"crnt-lean Analysis {field_name} has invalid rational/float value: {val!r}"
    )


def _optional_strict_bool(raw_json: dict[str, Any], field_name: str) -> Optional[bool]:
    if field_name not in raw_json or raw_json[field_name] is None:
        return None
    val = raw_json[field_name]
    if not isinstance(val, bool):
        raise ValueError(
            f"crnt-lean Analysis {field_name} must be a boolean, got {val!r}"
        )
    return val


def parse_crnt_lean_analysis(
    raw_json: dict[str, Any],
    payload: CRNTLeanNetworkPayload,
    provenance: CRNProvenance,
    *,
    species: Optional[Sequence["CRNSpecies"]] = None,
    crnt_lean_revision: Optional[str] = None,
) -> CRNTAnalysisResult:
    """Validate a ``crnt-lean`` Analysis v19/v20 JSON payload and map indices to BNGL."""
    from bionetgen.model import CRNSpecies

    version = raw_json.get("version")
    if (
        isinstance(version, bool)
        or version not in CRNT_LEAN_SUPPORTED_CONTRACT_VERSIONS
    ):
        raise ValueError(
            f"Unsupported crnt-lean Analysis contract version {version!r}; "
            f"expected one of {CRNT_LEAN_SUPPORTED_CONTRACT_VERSIONS}"
        )

    expected_num_species = int(payload.network_data["numSpecies"])
    expected_num_reactions = len(payload.network_data["reactions"])
    actual_num_species = int(raw_json["numSpecies"])
    actual_num_reactions = int(raw_json["numReactions"])

    if actual_num_species != expected_num_species:
        raise ValueError(
            f"crnt-lean Analysis numSpecies mismatch: expected {expected_num_species}, "
            f"got {actual_num_species}"
        )
    if actual_num_reactions != expected_num_reactions:
        raise ValueError(
            f"crnt-lean Analysis numReactions mismatch: expected {expected_num_reactions}, "
            f"got {actual_num_reactions}"
        )

    if species is None:
        bngl_species_by_idx = {
            sp.species_index: CRNSpecies(
                index=sp.species_index,
                name=sp.canonical_name,
                is_constant=sp.is_constant,
                crn_id=sp.crn_id,
                provenance=sp,
            )
            for sp in provenance.species
        }
    else:
        bngl_species_by_idx = {sp.index: sp for sp in species}

    def _map_species_index(crnt_idx: int, field_name: str) -> CRNSpecies:
        if crnt_idx < 0 or crnt_idx >= actual_num_species:
            raise ValueError(
                f"crnt-lean Analysis {field_name} species index {crnt_idx} out of bounds "
                f"for numSpecies={actual_num_species}"
            )
        bngl_idx = payload.projection.crnt_to_bngl_species[crnt_idx]
        return bngl_species_by_idx[bngl_idx]

    acr_indices = tuple(int(i) for i in raw_json.get("acrSpecies", []))
    acr_bngl = tuple(_map_species_index(i, "acrSpecies") for i in acr_indices)

    raw_siphons = raw_json.get("minimalSiphons", [])
    siphon_indices = tuple(tuple(int(i) for i in s) for s in raw_siphons)
    siphon_bngl = tuple(
        tuple(_map_species_index(i, "minimalSiphons") for i in siphon)
        for siphon in siphon_indices
    )

    def _strict_bool(field_name: str, *, default: Optional[bool] = None) -> bool:
        if field_name not in raw_json:
            if default is not None:
                return default
            raise ValueError(
                f"crnt-lean Analysis missing required field {field_name!r}"
            )
        val = raw_json[field_name]
        if not isinstance(val, bool):
            raise ValueError(
                f"crnt-lean Analysis {field_name} must be a JSON boolean, got {val!r}"
            )
        return val

    has_included_constant_species = payload.projection.include_constant_species and any(
        bngl_species_by_idx[idx].is_constant
        for idx in payload.projection.crnt_to_bngl_species
        if idx in bngl_species_by_idx
    )
    dynamical_claims_valid = (
        payload.eligibility.dynamical_claims_valid and not has_included_constant_species
    )

    return CRNTAnalysisResult(
        version=int(version),
        deficiency=int(raw_json["deficiency"]),
        num_species=actual_num_species,
        num_complexes=int(raw_json["numComplexes"]),
        num_reactions=actual_num_reactions,
        num_linkage_classes=int(raw_json["numLinkageClasses"]),
        num_strong_linkage_classes=int(raw_json["numStrongLinkageClasses"]),
        num_terminal_slc=int(raw_json["numTerminalSLC"]),
        stoich_rank=int(raw_json["stoichRank"]),
        conservation_law_dim=int(raw_json["conservationLawDim"]),
        weakly_reversible=_strict_bool("weaklyReversible"),
        has_siphon=_strict_bool("hasSiphon"),
        minimal_siphons=siphon_indices,
        has_critical_siphon=_strict_bool("hasCriticalSiphon", default=False),
        persistence_structural=_strict_bool("persistenceStructural", default=False),
        persistence_certified=_strict_bool("persistenceCertified", default=False),
        persistence_single_linkage=_strict_bool(
            "persistenceSingleLinkage", default=False
        ),
        deficiency_one_conditions=_strict_bool(
            "deficiencyOneConditions", default=False
        ),
        no_positive_periodic_orbit_certified=_strict_bool(
            "noPositivePeriodicOrbitCertified", default=False
        ),
        stoich_rank_two=_strict_bool("stoichRankTwo", default=False),
        acr_species=acr_indices,
        sr_sign_consistent=_strict_bool("srSignConsistent", default=False),
        sr_p_matrix_point_indep=_strict_bool("srPMatrixPointIndep", default=False),
        num_diagonal_drive_species=int(raw_json.get("numDiagonalDriveSpecies", 0)),
        gershgorin_stability_margin=_optional_rational_float(
            raw_json.get("gershgorinStabilityMargin"), "gershgorinStabilityMargin"
        ),
        gershgorin_col_stability_margin=_optional_rational_float(
            raw_json.get("gershgorinColStabilityMargin"),
            "gershgorinColStabilityMargin",
        ),
        hopf_boundary_margin=_optional_rational_float(
            raw_json.get("hopfBoundaryMargin"), "hopfBoundaryMargin"
        ),
        acr_bngl_species=acr_bngl,
        minimal_siphon_bngl_species=siphon_bngl,
        projection=payload.projection,
        eligibility=payload.eligibility,
        dynamical_claims_valid=dynamical_claims_valid,
        provenance_digest=payload.provenance_digest,
        crnt_lean_revision=crnt_lean_revision,
        raw=dict(raw_json),
        unconditional_wr_persistence=(
            _optional_strict_bool(raw_json, "unconditionalWRPersistence")
            if int(version) >= 20
            else None
        ),
        is_conservative=(
            _optional_strict_bool(raw_json, "isConservative")
            if int(version) >= 20
            else None
        ),
        one_terminal_slc_per_linkage_class=(
            _optional_strict_bool(raw_json, "oneTerminalSLCPerLinkageClass")
            if int(version) >= 20
            else None
        ),
        deficiency_one_hypotheses=(
            _optional_strict_bool(raw_json, "deficiencyOneHypotheses")
            if int(version) >= 20
            else None
        ),
    )


def _git_head_revision(repo_root: Optional[Path]) -> Optional[str]:
    if repo_root is None or not repo_root.is_dir():
        return None
    try:
        proc = subprocess.run(
            ["git", "rev-parse", "HEAD"],
            cwd=repo_root,
            capture_output=True,
            text=True,
            check=True,
            timeout=5.0,
        )
        return proc.stdout.strip() or None
    except Exception:
        return None


def _resolve_crnt_lean_analyzer(
    crnt_lean_root: Optional[Union[str, Path]] = None,
    analyze_bin: Optional[Union[str, Path]] = None,
) -> Tuple[List[str], Optional[Path], Optional[str]]:
    """Locate the external ``marpaia/crnt-lean`` analyzer command."""
    if analyze_bin is not None:
        bin_path = Path(analyze_bin).resolve()
        if not bin_path.is_file():
            raise FileNotFoundError(f"crnt-lean analyze binary not found: {bin_path}")
        root = Path(crnt_lean_root).resolve() if crnt_lean_root is not None else None
        return [str(bin_path)], root, _git_head_revision(root)

    if crnt_lean_root is not None:
        root = Path(crnt_lean_root).resolve()
        if not root.is_dir():
            raise FileNotFoundError(f"crnt-lean root directory not found: {root}")
        built = root / ".lake" / "build" / "bin" / "analyze"
        cmd = [str(built)] if built.is_file() else ["lake", "exe", "analyze"]
        return cmd, root, _git_head_revision(root)

    env_bin = os.environ.get("BNG3_CRNT_LEAN_ANALYZE")
    if env_bin:
        bin_path = Path(env_bin).resolve()
        if not bin_path.is_file():
            raise FileNotFoundError(
                f"BNG3_CRNT_LEAN_ANALYZE binary not found: {bin_path}"
            )
        env_root_str = os.environ.get("BNG3_CRNT_LEAN_ROOT")
        root = Path(env_root_str).resolve() if env_root_str else None
        return [str(bin_path)], root, _git_head_revision(root)

    env_root = os.environ.get("BNG3_CRNT_LEAN_ROOT")
    if env_root:
        root = Path(env_root).resolve()
        if not root.is_dir():
            raise FileNotFoundError(f"BNG3_CRNT_LEAN_ROOT directory not found: {root}")
        built = root / ".lake" / "build" / "bin" / "analyze"
        cmd = [str(built)] if built.is_file() else ["lake", "exe", "analyze"]
        return cmd, root, _git_head_revision(root)

    raise RuntimeError(
        "marpaia/crnt-lean analyzer not configured; pass analyze_bin/crnt_lean_root "
        "or set BNG3_CRNT_LEAN_ANALYZE / BNG3_CRNT_LEAN_ROOT"
    )


def _check_crnt_eligibility_guards(
    model: "BioNetGenModel",
    elig: CRNTEligibility,
    *,
    allow_non_mass_action: bool,
    allow_incomplete: bool,
    allow_delays: bool,
) -> None:
    reactions = model.reactions
    if not allow_incomplete:
        if not elig.is_converged:
            raise CRNTUnsupportedSemanticsError(
                "CRNT analysis refused: network generation has not converged "
                "(pass allow_incomplete=True for structural-only analysis)"
            )
        if elig.is_pruned:
            raise CRNTUnsupportedSemanticsError(
                "CRNT analysis refused: network generation pruned species "
                "(pass allow_incomplete=True for structural-only analysis)"
            )

    if not allow_non_mass_action:
        if not elig.all_mass_action:
            details = ", ".join(
                f"R{idx} ({reactions[idx].rate_law.type if reactions[idx].rate_law else 'unknown'})"
                for idx in elig.non_mass_action_reactions
            )
            raise CRNTUnsupportedSemanticsError(
                f"CRNT analysis refused: non-mass-action kinetics detected on {details} "
                "(pass allow_non_mass_action=True for structural-only analysis)"
            )
        if not elig.all_positive_rates:
            details = ", ".join(f"R{idx}" for idx in elig.non_positive_rate_reactions)
            raise CRNTUnsupportedSemanticsError(
                f"CRNT analysis refused: non-positive effective rate constant(s) detected on {details} "
                "(mass-action CRNT theorems require strictly positive rates; "
                "pass allow_non_mass_action=True for structural-only analysis)"
            )
        if elig.has_delays and not allow_delays:
            raise CRNTUnsupportedSemanticsError(
                "CRNT analysis refused: delayed reactions require delay-mass-action semantics "
                "(pass allow_delays=True or allow_non_mass_action=True)"
            )
        if elig.has_events:
            raise CRNTUnsupportedSemanticsError(
                "CRNT analysis refused: discrete events violate autonomous mass-action CRNT "
                "(pass allow_non_mass_action=True for structural-only analysis)"
            )
        if getattr(model, "_algebraic_rules", None):
            raise CRNTUnsupportedSemanticsError(
                "CRNT analysis refused: algebraic rules (DAE) violate autonomous mass-action CRNT "
                "(pass allow_non_mass_action=True for structural-only analysis)"
            )


def analyze_with_crnt_lean(
    model: "BioNetGenModel",
    *,
    crnt_lean_root: Optional[Union[str, Path]] = None,
    analyze_bin: Optional[Union[str, Path]] = None,
    include_constant_species: bool = False,
    allow_non_mass_action: bool = False,
    allow_incomplete: bool = False,
    allow_delays: bool = False,
    timeout: float = 60.0,
) -> CRNTAnalysisResult:
    """Run ``marpaia/crnt-lean`` analyzer on ``model`` with strict soundness guards."""
    payload = export_crnt_lean_network_data(
        model, include_constant_species=include_constant_species
    )
    _check_crnt_eligibility_guards(
        model,
        payload.eligibility,
        allow_non_mass_action=allow_non_mass_action,
        allow_incomplete=allow_incomplete,
        allow_delays=allow_delays,
    )

    cmd, cwd, revision = _resolve_crnt_lean_analyzer(
        crnt_lean_root=crnt_lean_root, analyze_bin=analyze_bin
    )
    proc = subprocess.run(
        cmd,
        cwd=cwd,
        input=json.dumps(payload.network_data) + "\n",
        capture_output=True,
        text=True,
        timeout=timeout,
    )
    if proc.returncode != 0:
        raise RuntimeError(
            f"crnt-lean analyze failed (exit {proc.returncode}): {proc.stderr.strip()}"
        )
    raw = json.loads(proc.stdout)
    return parse_crnt_lean_analysis(
        raw,
        payload,
        model.crn_provenance,
        species=model.species,
        crnt_lean_revision=revision,
    )


def analyze_crnt_batch(
    models: Sequence["BioNetGenModel"],
    *,
    crnt_lean_root: Optional[Union[str, Path]] = None,
    analyze_bin: Optional[Union[str, Path]] = None,
    include_constant_species: bool = False,
    allow_non_mass_action: bool = False,
    allow_incomplete: bool = False,
    allow_delays: bool = False,
    timeout: float = 120.0,
) -> List[CRNTAnalysisResult]:
    """Run ``marpaia/crnt-lean`` analyzer in a single native batch call over ``models``."""
    if not models:
        return []
    payloads: List[CRNTLeanNetworkPayload] = []
    for model in models:
        payload = export_crnt_lean_network_data(
            model, include_constant_species=include_constant_species
        )
        _check_crnt_eligibility_guards(
            model,
            payload.eligibility,
            allow_non_mass_action=allow_non_mass_action,
            allow_incomplete=allow_incomplete,
            allow_delays=allow_delays,
        )
        payloads.append(payload)

    cmd, cwd, revision = _resolve_crnt_lean_analyzer(
        crnt_lean_root=crnt_lean_root, analyze_bin=analyze_bin
    )
    proc = subprocess.run(
        cmd,
        cwd=cwd,
        input=json.dumps([p.network_data for p in payloads]) + "\n",
        capture_output=True,
        text=True,
        timeout=timeout,
    )
    if proc.returncode != 0:
        raise RuntimeError(
            f"crnt-lean analyze batch failed (exit {proc.returncode}): {proc.stderr.strip()}"
        )
    raw_list = json.loads(proc.stdout)
    if not isinstance(raw_list, list) or len(raw_list) != len(models):
        raise ValueError(
            f"crnt-lean analyze batch returned {type(raw_list).__name__} of invalid length; "
            f"expected list of length {len(models)}"
        )
    return [
        parse_crnt_lean_analysis(
            raw_item,
            payload,
            model.crn_provenance,
            species=model.species,
            crnt_lean_revision=revision,
        )
        for model, payload, raw_item in zip(models, payloads, raw_list)
    ]


@dataclass(frozen=True)
class CRNTSimulationAdvisory:
    """Structural simulation and model-reduction advisory derived from CRNT analysis."""

    guaranteed_bounded_and_persistent: bool
    guaranteed_monostable_structural: bool
    multistationarity_screening_needed: bool
    non_oscillatory_certified: bool
    stochastic_to_ode_lna_candidates: Tuple[str, ...]
    low_copy_stochastic_species: Tuple[str, ...]
    recommended_backends: Tuple[str, ...]
    notes: Tuple[str, ...]

    def to_dict(self) -> dict[str, Any]:
        return {
            "guaranteed_bounded_and_persistent": self.guaranteed_bounded_and_persistent,
            "guaranteed_monostable_structural": self.guaranteed_monostable_structural,
            "multistationarity_screening_needed": self.multistationarity_screening_needed,
            "non_oscillatory_certified": self.non_oscillatory_certified,
            "stochastic_to_ode_lna_candidates": list(
                self.stochastic_to_ode_lna_candidates
            ),
            "low_copy_stochastic_species": list(self.low_copy_stochastic_species),
            "recommended_backends": list(self.recommended_backends),
            "notes": list(self.notes),
        }


def build_crnt_simulation_advisory(
    result: CRNTAnalysisResult,
    model: "BioNetGenModel",
    *,
    copy_number_threshold: float = 100.0,
) -> CRNTSimulationAdvisory:
    """Derive structural simulation and backend recommendations from CRNT invariants."""
    wr_persistent = (
        result.unconditional_wr_persistence
        if result.unconditional_wr_persistence is not None
        else result.weakly_reversible
    )
    bounded_and_persistent = bool(
        result.dynamical_claims_valid
        and (wr_persistent or result.persistence_certified)
    )
    prov_by_idx = {sp.species_index: sp for sp in model.crn_provenance.species}
    has_included_const = result.projection.include_constant_species and any(
        prov_by_idx[idx].is_constant
        for idx in result.projection.crnt_to_bngl_species
        if idx in prov_by_idx
    )
    monostable = bool(
        result.dynamical_claims_valid
        and not has_included_const
        and (
            (result.deficiency == 0 and result.weakly_reversible)
            or (result.sr_p_matrix_point_indep and result.conservation_law_dim == 0)
        )
    )
    multistationarity_needed = bool(
        (result.deficiency >= 1 or has_included_const) and not monostable
    )
    non_osc = bool(
        result.dynamical_claims_valid and result.no_positive_periodic_orbit_certified
    )

    high_copy: List[str] = []
    low_copy: List[str] = []
    for bngl_idx in result.projection.crnt_to_bngl_species:
        sp_prov = prov_by_idx.get(bngl_idx)
        if sp_prov is None:
            continue
        if sp_prov.initial_amount >= copy_number_threshold:
            high_copy.append(sp_prov.canonical_name)
        elif sp_prov.initial_amount > 0.0:
            low_copy.append(sp_prov.canonical_name)

    notes: List[str] = []
    if result.projection.include_constant_species and any(
        prov_by_idx[idx].is_constant
        for idx in result.projection.crnt_to_bngl_species
        if idx in prov_by_idx
    ):
        notes.append(
            "Constant/chemostatted species were retained in the closed-system CRN graph; "
            "dynamical claims do not certify the open chemostatted ODE dynamics."
        )
    if bounded_and_persistent:
        notes.append(
            "Unconditionally bounded and persistent for positive starts "
            "(for strictly positive bounded rates on all active reactions, "
            "including bounded time-varying rates)."
        )
    elif result.eligibility.non_positive_rate_reactions:
        notes.append(
            "Dynamical persistence and monostability claims withheld: "
            f"reaction(s) {list(result.eligibility.non_positive_rate_reactions)} "
            "have non-positive effective rate constants, so inactive edges cannot "
            "support weak-reversibility or persistence guarantees."
        )
    if monostable:
        notes.append(
            "Structurally monostable within each positive stoichiometric compatibility class."
        )
    elif multistationarity_needed or (
        not monostable
        and not result.dynamical_claims_valid
        and result.projection.include_constant_species
    ):
        notes.append(
            "Deficiency >= 1 or uncertified open-system projection; screen for multistationarity."
        )
    if non_osc:
        notes.append(
            "Positive periodic orbits are structurally excluded for all rate constants."
        )

    if high_copy and low_copy:
        backends: Tuple[str, ...] = ("hybrid", "pla", "ssa")
        notes.append(
            f"Mixed copy-number regime (threshold={copy_number_threshold:g}): "
            "high-copy species are ODE/LNA candidates while low-copy species require discrete SSA."
        )
    elif low_copy and not high_copy:
        backends = ("ssa", "nfsim")
        notes.append(
            f"Low-copy regime (all initialized species < {copy_number_threshold:g}): "
            "prefer discrete stochastic simulation."
        )
    elif not high_copy and not low_copy:
        backends = ("ssa", "ode")
        notes.append(
            "All projected species have zero initial copy number; copy-number regime "
            "cannot be assumed high-copy without inspecting steady-state counts."
        )
    else:
        backends = ("ode",)
        notes.append(
            "High-copy regime: deterministic ODE / Kurtz LNA approximation is appropriate."
        )

    return CRNTSimulationAdvisory(
        guaranteed_bounded_and_persistent=bounded_and_persistent,
        guaranteed_monostable_structural=monostable,
        multistationarity_screening_needed=multistationarity_needed,
        non_oscillatory_certified=non_osc,
        stochastic_to_ode_lna_candidates=tuple(high_copy),
        low_copy_stochastic_species=tuple(low_copy),
        recommended_backends=backends,
        notes=tuple(notes),
    )


# ─── Path B: crnt-lean Lean 4 Certificate Codegen ─────────────────────────────


def _sanitize_lean_ident(raw: str, prefix: str, used: Set[str]) -> str:
    cleaned = re.sub(r"[^A-Za-z0-9_]+", "_", raw).strip("_")
    cleaned = re.sub(r"_+", "_", cleaned)
    if not cleaned or cleaned[0].isdigit() or cleaned in _LEAN_KEYWORDS:
        cleaned = f"{prefix}_{cleaned}" if cleaned else prefix
    candidate = cleaned
    suffix = 1
    while candidate in used or candidate in _LEAN_KEYWORDS:
        candidate = f"{cleaned}_{suffix}"
        suffix += 1
    used.add(candidate)
    return candidate


def _find_shortest_complex_walk(
    num_complexes: int,
    edges: Sequence[Tuple[int, int]],
    start: int,
    target: int,
) -> Optional[Tuple[int, ...]]:
    """Find a shortest directed walk of complex indices after ``start`` ending at ``target``."""
    if start == target:
        return ()
    adj: Dict[int, List[int]] = {i: [] for i in range(num_complexes)}
    for u, v in edges:
        adj[u].append(v)
    visited: Set[int] = {start}
    queue: deque[Tuple[int, Tuple[int, ...]]] = deque([(start, ())])
    while queue:
        curr, path = queue.popleft()
        for nxt in adj[curr]:
            nxt_path = path + (nxt,)
            if nxt == target:
                return nxt_path
            if nxt not in visited:
                visited.add(nxt)
                queue.append((nxt, nxt_path))
    return None


@dataclass(frozen=True)
class CRNTLeanCertificate:
    """Generated Lean 4 certificate file and strict identifier provenance map."""

    lean_source: str
    namespace: str
    species_identifiers: Dict[int, str]
    complex_identifiers: Dict[int, str]
    reaction_identifiers: Dict[int, str]
    projection: CRNTProjectionMap
    eligibility: CRNTEligibility
    provenance_digest: str

    def sidecar_dict(self) -> dict[str, Any]:
        return {
            "provenance_version": CRN_PROVENANCE_VERSION,
            "namespace": self.namespace,
            "provenance_digest": self.provenance_digest,
            "species_identifiers": {
                str(k): v for k, v in sorted(self.species_identifiers.items())
            },
            "complex_identifiers": {
                str(k): v for k, v in sorted(self.complex_identifiers.items())
            },
            "reaction_identifiers": {
                str(k): v for k, v in sorted(self.reaction_identifiers.items())
            },
            "projection": self.projection.to_dict(),
            "eligibility": self.eligibility.to_dict(),
        }


def _format_lean_complex_expr(
    vec: Sequence[int],
    crnt_idx_to_ident: Sequence[str],
) -> str:
    """Format a ``Complex Species`` (``Species → ℕ``) matching ``crnt-lean``."""
    if not crnt_idx_to_ident or all(coeff <= 0 for coeff in vec):
        return "fun _ => 0"
    arms = " ".join(
        f"| .{crnt_idx_to_ident[crnt_idx]} => {int(coeff)}"
        for crnt_idx, coeff in enumerate(vec)
    )
    return f"fun s => match s with {arms}"


def generate_crnt_lean_certificate(
    model: "BioNetGenModel",
    *,
    namespace: str = "CRNT.Generated.BNG3",
    include_constant_species: bool = False,
    include_weak_reversibility_proof: bool = True,
    include_unconditional_persistence_proof: bool = True,
) -> CRNTLeanCertificate:
    """Emit a kernel-checkable ``marpaia/crnt-lean`` Lean 4 certificate."""
    payload = export_crnt_lean_network_data(
        model, include_constant_species=include_constant_species
    )
    prov = model.crn_provenance
    species = model.species
    reactions = model.reactions
    proj = payload.projection

    # 1. Sanitize Lean identifiers with strict 1-to-1 tracking
    used_sp: Set[str] = set()
    species_identifiers: Dict[int, str] = {}
    crnt_idx_to_sp_ident: List[str] = []
    for bngl_sp_idx in proj.crnt_to_bngl_species:
        sp = species[bngl_sp_idx]
        ident = _sanitize_lean_ident(sp.name, f"S{bngl_sp_idx}", used_sp)
        species_identifiers[bngl_sp_idx] = ident
        crnt_idx_to_sp_ident.append(ident)

    # Deduplicate projected complexes in encounter order
    complex_vec_to_idx: Dict[Tuple[int, ...], int] = {}
    complex_vecs: List[Tuple[int, ...]] = []
    edges: List[Tuple[int, int]] = []
    for rxn_data in payload.network_data["reactions"]:
        src = tuple(int(v) for v in rxn_data["source"])
        tgt = tuple(int(v) for v in rxn_data["target"])
        if src not in complex_vec_to_idx:
            complex_vec_to_idx[src] = len(complex_vecs)
            complex_vecs.append(src)
        if tgt not in complex_vec_to_idx:
            complex_vec_to_idx[tgt] = len(complex_vecs)
            complex_vecs.append(tgt)
        edges.append((complex_vec_to_idx[src], complex_vec_to_idx[tgt]))

    complex_identifiers: Dict[int, str] = {
        c_idx: f"c{c_idx}" for c_idx in range(len(complex_vecs))
    }

    used_rxn: Set[str] = set()
    reaction_identifiers: Dict[int, str] = {}
    for r_idx, rxn in enumerate(reactions):
        raw_name = (
            rxn.provenance.origin_rules[0].rule_label
            if rxn.provenance is not None and rxn.provenance.origin_rules
            else f"r{r_idx}"
        )
        if (
            rxn.provenance is not None
            and rxn.provenance.origin_rules
            and rxn.provenance.origin_rules[0].direction == "reverse"
        ):
            raw_name = f"{raw_name}_rev"
        ident = _sanitize_lean_ident(raw_name, f"r{r_idx}", used_rxn)
        reaction_identifiers[r_idx] = ident

    # Compute return walks (lists of intermediate complexes ending at source)
    return_walks: Optional[List[Tuple[int, ...]]] = None
    if include_weak_reversibility_proof and edges:
        walks: List[Tuple[int, ...]] = []
        all_reachable = True
        for u, v in edges:
            walk = _find_shortest_complex_walk(len(complex_vecs), edges, v, u)
            if walk is None:
                all_reachable = False
                break
            walks.append(walk)
        if all_reachable:
            return_walks = walks

    model_label = model.name or "(unnamed)"
    lines: List[str] = [
        "import CRNT",
        "",
        "set_option backward.isDefEq.respectTransparency false",
        "",
        "/-!",
        "Auto-generated by BNG3 for marpaia/crnt-lean.",
        f"Model: {model_label}",
        f"Provenance SHA-256: {prov.network_digest}",
        f"Dynamical claims valid: {payload.eligibility.dynamical_claims_valid}",
        "-/",
        "",
        f"namespace {namespace}",
        "",
        "open CRNT",
        "",
    ]
    if proj.crnt_to_bngl_species:
        lines.append("inductive Species where")
        for bngl_sp_idx in proj.crnt_to_bngl_species:
            sp = species[bngl_sp_idx]
            ident = species_identifiers[bngl_sp_idx]
            mol_desc = (
                ", ".join(f"{k}:{v}" for k, v in sp.provenance.molecule_types)
                if sp.provenance is not None
                else ""
            )
            lines.append(
                f"  /-- BNGL S{bngl_sp_idx}: `{sp.name}` (molecules: {mol_desc}) -/"
            )
            lines.append(f"  | {ident}")
        lines.append("  deriving DecidableEq, Fintype, Repr")
    else:
        lines.append("inductive Species : Type")
        lines.append("  deriving DecidableEq, Fintype, Repr")
    lines.append("")

    for c_idx, vec in enumerate(complex_vecs):
        c_ident = complex_identifiers[c_idx]
        expr = _format_lean_complex_expr(vec, crnt_idx_to_sp_ident)
        lines.append(f"def {c_ident} : Complex Species := {expr}")
    if complex_vecs:
        lines.append("")

    if reactions:
        lines.append("inductive Rxn where")
        for r_idx, rxn in enumerate(reactions):
            r_ident = reaction_identifiers[r_idx]
            origin_desc = (
                ", ".join(
                    f"{o.rule_label}({o.direction})"
                    for o in rxn.provenance.origin_rules
                )
                if rxn.provenance is not None and rxn.provenance.origin_rules
                else rxn.label
            )
            lines.append(
                f"  /-- BNGL R{r_idx}: `{rxn.label}` [rules: {origin_desc}] -/"
            )
            lines.append(f"  | {r_ident}")
        lines.append("  deriving DecidableEq, Fintype, Repr")
    else:
        lines.append("inductive Rxn : Type")
        lines.append("  deriving DecidableEq, Fintype, Repr")
    lines.append("")

    lines.append("def reaction : Rxn → Reaction Species")
    if edges:
        for r_idx, (src_c, tgt_c) in enumerate(edges):
            r_ident = reaction_identifiers[r_idx]
            lines.append(
                f"  | .{r_ident} => {{ source := {complex_identifiers[src_c]}, "
                f"target := {complex_identifiers[tgt_c]} }}"
            )
    else:
        lines.append("  | r => nomatch r")
    lines.append("")

    lines.append("def N : Network Species :=")
    lines.append(
        "  { R := Rxn, decEqR := inferInstance, fintypeR := inferInstance, "
        "reaction := reaction }"
    )
    lines.append("")

    lines.append(f"example : N.numComplexes = {len(complex_vecs)} := by decide")
    lines.append("")

    if return_walks is not None:
        lines.append("theorem weaklyReversible : N.WeaklyReversible := by")
        lines.append("  intro r")
        lines.append("  cases r with")
        for r_idx, walk in enumerate(return_walks):
            r_ident = reaction_identifiers[r_idx]
            src_c, tgt_c = edges[r_idx]
            walk_expr = ", ".join(complex_identifiers[c_idx] for c_idx in walk)
            lines.append(
                f"  | {r_ident} => exact N.reaches_of_walk "
                f"{complex_identifiers[tgt_c]} {complex_identifiers[src_c]} "
                f"[{walk_expr}] (by decide) (by decide)"
            )
        lines.append("")
        if include_unconditional_persistence_proof:
            lines.append("theorem structurallyPersistent : N.StructurallyPersistent :=")
            lines.append("  N.weaklyReversible_structurallyPersistent weaklyReversible")
            lines.append("")
            lines.append(
                "theorem persistenceConjectureStrong : N.PersistenceConjectureStrong :="
            )
            lines.append("  N.persistenceConjectureStrong_unconditional")
            lines.append("")
            lines.append(
                "theorem confinedVarKUniform {ρ : ℝ} (hρ : 0 < ρ) "
                "{x₀ : Concentration Species} (hx₀ : x₀.Positive) :"
            )
            lines.append("    ∃ η M : ℝ, 0 < η ∧ η ≤ M ∧")
            lines.append(
                "      ∀ (κ : ℝ → N.RateConstants) (γ : ℝ → Concentration Species),"
            )
            lines.append(
                "        (∀ t : ℝ, 0 ≤ t → ∀ r : N.R, ρ ≤ (κ t).k r ∧ (κ t).k r ≤ 1 / ρ) →"
            )
            lines.append("        γ 0 = x₀ →")
            lines.append(
                "        (∀ t : ℝ, 0 ≤ t → HasDerivAt γ (N.massActionVectorField (κ t) (γ t)) t) →"
            )
            lines.append(
                "        ∀ t : ℝ, 0 ≤ t → ∀ s : Species, η ≤ γ t s ∧ γ t s ≤ M :="
            )
            lines.append(
                "  N.weaklyReversible_confined_varK_uniform weaklyReversible hρ hx₀"
            )
            lines.append("")

    lines.append(f"end {namespace}")
    lines.append("")

    return CRNTLeanCertificate(
        lean_source="\n".join(lines),
        namespace=namespace,
        species_identifiers=species_identifiers,
        complex_identifiers=complex_identifiers,
        reaction_identifiers=reaction_identifiers,
        projection=proj,
        eligibility=payload.eligibility,
        provenance_digest=prov.network_digest,
    )


def verify_crnt_lean_certificate(
    certificate: CRNTLeanCertificate,
    *,
    crnt_lean_root: Optional[Union[str, Path]] = None,
    timeout: float = 120.0,
) -> subprocess.CompletedProcess:
    """Verify a generated Lean 4 certificate using ``lake env lean``."""
    root_val = crnt_lean_root or os.environ.get("BNG3_CRNT_LEAN_ROOT")
    if not root_val:
        raise RuntimeError(
            "crnt_lean_root not configured; pass crnt_lean_root or set BNG3_CRNT_LEAN_ROOT"
        )
    root = Path(root_val).resolve()
    if not root.is_dir():
        raise FileNotFoundError(f"crnt-lean root directory not found: {root}")

    with tempfile.TemporaryDirectory(prefix="bng3-crnt-cert-") as tmpdir:
        cert_path = Path(tmpdir) / "GeneratedCertificate.lean"
        cert_path.write_text(certificate.lean_source, encoding="utf-8")
        proc = subprocess.run(
            ["lake", "env", "lean", str(cert_path)],
            cwd=root,
            capture_output=True,
            text=True,
            timeout=timeout,
        )
    if proc.returncode != 0:
        raise RuntimeError(
            f"Lean kernel verification failed (exit {proc.returncode}):\n"
            f"{proc.stderr.strip() or proc.stdout.strip()}"
        )
    return proc

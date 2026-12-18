"""Core structural inference and species composition helpers backed by C++."""

from __future__ import annotations

import math
import re
from collections import OrderedDict
from dataclasses import dataclass
from typing import (
    Dict,
    Iterable,
    Iterator,
    List,
    Mapping,
    Optional,
    Sequence,
    Set,
    Tuple,
    Union,
)

from .structures import (
    Component,
    Molecule,
    Species,
    _molecule_from_dict,
    read_from_string_with_diagnostics,
)
from .types import (
    DEFAULT_NAMING_CONVENTIONS,
    NamingConventions,
    ReactionPattern,
    SBMLModel,
    SBMLReaction,
    SeedSpeciesEntry,
    SpeciesCompositionTable,
    _native_cpp,
    _sct_from_dict,
    _sync_sct_from_dict,
)

NamingPatternConfig = Union[NamingConventions, Mapping[Tuple[str, ...], str]]

SBO_ADDITIVE_MODIFICATIONS: Mapping[str, str] = OrderedDict(
    [
        ("SBO:0000216", "Phosphorylation"),
        ("SBO:0000217", "Glycosylation"),
        ("SBO:0000214", "Methylation"),
        ("SBO:0000215", "Acetylation"),
        ("SBO:0000224", "Ubiquitination"),
        ("SBO:0000233", "Hydroxylation"),
        ("SBO:0000218", "Palmitoylation"),
        ("SBO:0000219", "Myristoylation"),
        ("SBO:0000221", "Prenylation"),
        ("SBO:0000222", "Farnesylation"),
        ("SBO:0000223", "Geranylgeranylation"),
        ("SBO:0000656", "Activation"),
        ("SBO:0000665", "Inactivation"),
    ]
)

SBO_REMOVAL_MODIFICATIONS: Mapping[str, str] = OrderedDict(
    [
        ("SBO:0000330", "Dephosphorylation"),
    ]
)

MODIFICATION_SITES: Mapping[str, Tuple[str, str]] = OrderedDict(
    [
        ("Phosphorylation", ("phosphorylation", "P")),
        ("Double-Phosphorylation", ("phosphorylation", "PP")),
        ("Triple-Phosphorylation", ("phosphorylation", "PPP")),
        ("Dephosphorylation", ("phosphorylation", "0")),
        ("Ubiquitination", ("ubiquitination", "Ub")),
        ("Deubiquitination", ("ubiquitination", "0")),
        ("Acetylation", ("acetylation", "Ac")),
        ("Deacetylation", ("acetylation", "0")),
        ("Methylation", ("methylation", "Me")),
        ("Demethylation", ("methylation", "0")),
        ("Glycosylation", ("glycosylation", "Gly")),
        ("Hydroxylation", ("hydroxylation", "OH")),
        ("Palmitoylation", ("palmitoylation", "Pal")),
        ("Myristoylation", ("myristoylation", "Myr")),
        ("Prenylation", ("prenylation", "Pre")),
        ("Farnesylation", ("farnesylation", "Far")),
        ("Geranylgeranylation", ("geranylgeranylation", "Ger")),
        ("Activation", ("activation", "A")),
        ("Inactivation", ("inactivation", "I")),
        ("Binding", ("binding", "bound")),
        ("Localization", ("localization", "loc")),
        ("Dimerization", ("dimerization", "dim")),
        ("Trimerization", ("trimerization", "trim")),
    ]
)

COMPLEX_NAME_SEPARATORS: Tuple[str, ...] = (".", "-", "_", "!")


@dataclass(frozen=True)
class EditDistanceMatrixResult:
    """Reference-shaped result with a compatibility iterator for old callers."""

    matrix: List[List[int]]
    pairs: List[Tuple[str, str]]
    differences: List[List[str]]

    def __iter__(self) -> Iterator[object]:
        yield self.pairs
        yield self.differences


@dataclass(frozen=True)
class ModificationInference:
    """Named result returned by the Playground modification heuristic."""

    base: Optional[str]
    modification: Optional[str]
    confidence: float

    def __iter__(self) -> Iterator[object]:
        yield self.base
        yield self.modification
        yield self.confidence


def add_to_dependency_graph(
    dependency_graph: Dict[str, List[str]],
    label: str,
    value: Union[str, Sequence[str]],
) -> None:
    dependencies = dependency_graph.setdefault(label, [])
    values = [value] if isinstance(value, str) else value
    for dependency in values:
        if dependency and dependency not in dependencies:
            dependencies.append(dependency)


def levenshtein(left: str, right: str) -> int:
    return int(_native_cpp().levenshtein(str(left), str(right)))


def similarity(left: str, right: str) -> float:
    return float(_native_cpp().similarity(str(left), str(right)))


def longest_common_substring(left: str, right: str) -> str:
    return str(_native_cpp().longest_common_substring(str(left), str(right)))


def find_longest_substring(left: str, right: str) -> str:
    return str(_native_cpp().find_longest_substring(str(left), str(right)))


def get_differences(shorter: str, longer: str) -> List[str]:
    return [str(x) for x in _native_cpp().get_differences(str(shorter), str(longer))]


def define_edit_distance_matrix(
    species_names: Sequence[str], similarity_threshold: int = 4
) -> EditDistanceMatrixResult:
    raw = _native_cpp().define_edit_distance_matrix(
        [str(s) for s in species_names], int(similarity_threshold)
    )
    return EditDistanceMatrixResult(
        matrix=[[int(v) for v in row] for row in (raw.get("matrix") or [])],
        pairs=[(str(p[0]), str(p[1])) for p in (raw.get("pairs") or [])],
        differences=[[str(v) for v in row] for row in (raw.get("differences") or [])],
    )


def analyze_naming_conventions(
    species_names: Sequence[str],
    patterns: Optional[NamingPatternConfig] = None,
    similarity_threshold: int = 4,
) -> Dict[str, Any]:
    raw = _native_cpp().analyze_naming_conventions(
        [str(s) for s in species_names],
        patterns,
        int(similarity_threshold),
    )
    pair_cls = {
        str(k): [(str(a), str(b)) for a, b in v]
        for k, v in (raw.get("pair_classification") or {}).items()
    }
    from .helpers import logger

    pair_count = sum(len(v) for v in pair_cls.values())
    logger.info(
        "NAM001",
        f"Naming analysis: {pair_count} similar pairs, {len(pair_cls)} classifications",
    )
    return {
        "pair_classification": pair_cls,
        "pairClassification": pair_cls,
        "keys": [str(k) for k in (raw.get("keys") or [])],
        "patterns": {
            tuple(str(t) for t in k): str(v)
            for k, v in (raw.get("patterns") or {}).items()
        },
    }


def normalize_sbo_term(value: Optional[str]) -> Optional[str]:
    return _native_cpp().normalize_sbo_term(value)


def sbo_modification(sbo_term: Optional[str]) -> Optional[Tuple[str, str]]:
    res = _native_cpp().sbo_modification(sbo_term)
    if res is None:
        return None
    return (str(res[0]), str(res[1]))


def infer_modification(
    species_name: str,
    base_species: Sequence[str],
    patterns: Optional[NamingPatternConfig] = None,
) -> ModificationInference:
    raw = _native_cpp().infer_modification(
        str(species_name), [str(s) for s in base_species], patterns
    )
    return ModificationInference(
        base=raw.get("base"),
        modification=raw.get("modification"),
        confidence=float(raw.get("confidence", 0.0)),
    )


def classify_reaction(
    reaction: SBMLReaction, model: Optional[SBMLModel] = None
) -> ReactionPattern:
    raw = _native_cpp().classify_reaction(reaction, model)
    return ReactionPattern(
        type=str(raw.get("type", "unknown")),
        reactants=[str(x) for x in (raw.get("reactants") or [])],
        products=[str(x) for x in (raw.get("products") or [])],
        modifiers=[str(x) for x in (raw.get("modifiers") or [])],
        catalyst=raw.get("catalyst"),
    )


def analyze_reactions(model: SBMLModel) -> Dict[str, Any]:
    raw = _native_cpp().analyze_reactions(model)
    binding = {
        str(k): [str(x) for x in v]
        for k, v in (raw.get("binding_reactions") or {}).items()
    }
    modifications = {
        str(k): str(v) for k, v in (raw.get("modification_reactions") or {}).items()
    }
    from .helpers import logger

    logger.info(
        "RXN001",
        f"Reaction analysis: {len(binding)} binding, {len(modifications)} modification",
    )
    return {
        "binding_reactions": binding,
        "bindingReactions": binding,
        "modification_reactions": modifications,
        "modificationReactions": modifications,
        "dependencies": {
            str(k): {str(x) for x in v}
            for k, v in (raw.get("dependencies") or {}).items()
        },
        "patterns": {
            str(k): ReactionPattern(
                type=str(p.get("type", "unknown")),
                reactants=[str(x) for x in (p.get("reactants") or [])],
                products=[str(x) for x in (p.get("products") or [])],
                modifiers=[str(x) for x in (p.get("modifiers") or [])],
                catalyst=p.get("catalyst"),
            )
            for k, p in (raw.get("patterns") or {}).items()
        },
    }


def analyze_structural_topology(model: SBMLModel) -> Dict[str, Any]:
    raw = _native_cpp().analyze_structural_topology(model)
    return {
        "complexes": {
            str(k): [str(x) for x in v] for k, v in (raw.get("complexes") or {}).items()
        },
        "modifications": {
            str(k): dict(v) for k, v in (raw.get("modifications") or {}).items()
        },
        "unbindings": {
            str(k): [str(x) for x in v]
            for k, v in (raw.get("unbindings") or {}).items()
        },
        "rejected": {str(k): str(v) for k, v in (raw.get("rejected") or {}).items()},
    }


def _expanded_species(
    references: Iterable[Tuple[str, float]],
) -> Optional[List[str]]:
    result: List[str] = []
    for species, stoichiometry in references:
        if (
            not math.isfinite(stoichiometry)
            or stoichiometry <= 0
            or stoichiometry > 10000
        ):
            return None
        count = int(round(stoichiometry))
        if count <= 0 or abs(stoichiometry - count) > 1e-9:
            return None
        result.extend([species] * count)
    return result


def topological_sort(
    species_ids: Sequence[str], dependencies: Mapping[str, Set[str]]
) -> List[str]:
    raw = _native_cpp().topological_sort_species(
        [str(s) for s in species_ids],
        {str(k): list(v) for k, v in dependencies.items()},
    )
    if raw.get("cycle_warnings"):
        from .helpers import logger

        for w in raw.get("cycle_warnings") or []:
            logger.warning("DEP001", str(w))
    return [str(s) for s in (raw.get("sorted") or [])]


def compute_weights(
    species_ids: Sequence[str], dependencies: Mapping[str, Set[str]]
) -> Dict[str, int]:
    return {
        str(k): int(v)
        for k, v in _native_cpp()
        .compute_weights(
            [str(s) for s in species_ids],
            {str(k): list(v) for k, v in dependencies.items()},
        )
        .items()
    }


def _connect_unbound_molecules(structure: Species) -> None:
    has_bonds = bool(structure.bonds) or any(
        component.bonds
        for molecule in structure.molecules
        for component in molecule.components
    )
    if has_bonds or len(structure.molecules) < 2:
        return
    added = False
    for index, (left, right) in enumerate(
        zip(structure.molecules, structure.molecules[1:]), 1
    ):
        site = f"__link{index}"
        while left.contains(site) or right.contains(site):
            site = f"_{site}"
        left_component = Component(site, f"{left.idx}_{site}")
        right_component = Component(site, f"{right.idx}_{site}")
        left.add_component(left_component)
        right.add_component(right_component)
        bond = max(structure.get_bond_numbers() or [0]) + 1
        left_component.add_bond(bond)
        right_component.add_bond(bond)
        structure.bonds.append((left_component.idx, right_component.idx))
        added = True
    if added:
        structure.renumber_bonds()


_ORIG_CONNECT_UNBOUND_MOLECULES = _connect_unbound_molecules


def _strip_complex_suffix(name: str) -> str:
    return re.sub(
        r"\s+(?:complex|compound|assembly)$", "", str(name or ""), flags=re.IGNORECASE
    )


def _is_molecule_name(text: str) -> bool:
    return bool(re.fullmatch(r"[A-Za-z_][A-Za-z0-9_]*", str(text or "")))


def _explicit_pattern_structure(name: str) -> Tuple[Optional[Species], List[str]]:
    text = _strip_complex_suffix(re.sub(r"^@[^:]+::", "", str(name or "")))
    if not text:
        return None, []
    parsed, unparsed = read_from_string_with_diagnostics(text)
    if not parsed.molecules:
        return None, unparsed
    if len(parsed.molecules) >= 2:
        _connect_unbound_molecules(parsed)
        return parsed, unparsed
    if any(molecule.components for molecule in parsed.molecules):
        return parsed, unparsed
    return None, unparsed


def _name_complex_candidates(
    name: str,
    known_names: Mapping[str, str],
    require_known: bool = True,
) -> List[Tuple[str, List[str]]]:
    text = _strip_complex_suffix(str(name or "").strip())
    text = re.sub(r"@[A-Za-z_][A-Za-z0-9_]*$", "", text)
    if not text:
        return []
    candidates: List[Tuple[str, List[str]]] = []
    for separator in COMPLEX_NAME_SEPARATORS:
        if separator not in text:
            continue
        parts = [part for part in text.split(separator) if part]
        if len(parts) < 2:
            continue
        if not all(_is_molecule_name(part) for part in parts):
            continue
        if require_known and separator in "-_":
            if not all(part in known_names for part in parts):
                continue
        candidates.append((separator, parts))
    return candidates


def _strip_synthetic_links(structure: Species) -> None:
    removed_idxs: Set[str] = set()
    for molecule in structure.molecules:
        kept = []
        for comp in molecule.components:
            if re.fullmatch(r"_*__link\d+", comp.name):
                removed_idxs.add(comp.idx)
            else:
                kept.append(comp)
        molecule.components = kept
    if removed_idxs:
        structure.bonds = [
            b
            for b in structure.bonds
            if b[0] not in removed_idxs and b[1] not in removed_idxs
        ]
        structure.renumber_bonds()


def build_species_composition_table(
    model: SBMLModel,
    *,
    use_id: bool = False,
    use_annotations: bool = True,
    atomize: bool = False,
    naming_patterns: Optional[NamingPatternConfig] = None,
    naming_conventions: Optional[NamingConventions] = None,
    **_: object,
) -> SpeciesCompositionTable:
    nc = naming_conventions if naming_conventions is not None else naming_patterns
    res = _native_cpp().build_species_composition_table(
        model, bool(use_id), bool(use_annotations), bool(atomize), nc
    )
    sct = _sct_from_dict(res["sct"])
    if _connect_unbound_molecules is not _ORIG_CONNECT_UNBOUND_MOLECULES:
        for entry in sct.entries.values():
            has_synthetic = any(
                re.fullmatch(r"_*__link\d+", comp.name)
                for mol in entry.structure.molecules
                for comp in mol.components
            )
            if has_synthetic:
                _strip_synthetic_links(entry.structure)
                _connect_unbound_molecules(entry.structure)
    from .helpers import logger

    elemental_count = sum(1 for e in sct.entries.values() if e.is_elemental)
    logger.info(
        "SCT001",
        f"Built SCT: {len(sct.entries)} species ({elemental_count} elemental, {len(sct.entries) - elemental_count} complex)",
    )
    return sct


def disambiguate_colliding_species(
    sct: SpeciesCompositionTable, model: SBMLModel, atomize: bool = False
) -> int:
    res = _native_cpp().disambiguate_colliding_species(sct, model, bool(atomize))
    _sync_sct_from_dict(sct, res["sct"])
    return int(res.get("count", 0))


def get_molecule_types(
    sct: SpeciesCompositionTable,
    explicit_patterns: Optional[Sequence[str]] = None,
) -> List[Molecule]:
    ep = [str(p) for p in explicit_patterns] if explicit_patterns is not None else None
    raw = _native_cpp().get_molecule_types(sct, ep)
    return [_molecule_from_dict(m) for m in raw]


def reconcile_sct(
    sct: SpeciesCompositionTable,
    molecule_types: Sequence[Molecule],
    preserve_partial: bool = False,
) -> None:
    raw = _native_cpp().reconcile_sct(sct, list(molecule_types), bool(preserve_partial))
    _sync_sct_from_dict(sct, raw)


def get_seed_species(
    sct: SpeciesCompositionTable, model: SBMLModel
) -> List[SeedSpeciesEntry]:
    raw = _native_cpp().get_seed_species(sct, model)
    return [
        SeedSpeciesEntry(
            species=_molecule_list_to_species(item["species"]),
            concentration=str(item.get("concentration", "0")),
            compartment=str(item.get("compartment", "")),
            sbml_id=str(item.get("sbml_id", "")),
        )
        for item in raw
    ]


def _molecule_list_to_species(raw: Any) -> Species:
    from .structures import _species_from_dict

    return _species_from_dict(raw)


def structural_report(sct: SpeciesCompositionTable) -> Dict[str, Any]:
    return dict(_native_cpp().structural_report(sct))


addToDependencyGraph = add_to_dependency_graph
analyzeNamingConventions = analyze_naming_conventions
analyzeReactions = analyze_reactions
buildSpeciesCompositionTable = build_species_composition_table
classifyReaction = classify_reaction
defineEditDistanceMatrix = define_edit_distance_matrix
disambiguateCollidingSpecies = disambiguate_colliding_species
findLongestSubstring = find_longest_substring
getMoleculeTypes = get_molecule_types
getSeedSpecies = get_seed_species
reconcileSCT = reconcile_sct
topologicalSort = topological_sort


__all__ = [
    "EditDistanceMatrixResult",
    "ModificationInference",
    "SBO_ADDITIVE_MODIFICATIONS",
    "SBO_REMOVAL_MODIFICATIONS",
    "MODIFICATION_SITES",
    "addToDependencyGraph",
    "add_to_dependency_graph",
    "analyzeNamingConventions",
    "analyze_naming_conventions",
    "analyzeReactions",
    "analyze_reactions",
    "analyze_structural_topology",
    "buildSpeciesCompositionTable",
    "build_species_composition_table",
    "classifyReaction",
    "classify_reaction",
    "compute_weights",
    "defineEditDistanceMatrix",
    "define_edit_distance_matrix",
    "disambiguateCollidingSpecies",
    "disambiguate_colliding_species",
    "get_differences",
    "getMoleculeTypes",
    "findLongestSubstring",
    "find_longest_substring",
    "getSeedSpecies",
    "get_molecule_types",
    "get_seed_species",
    "infer_modification",
    "levenshtein",
    "normalize_sbo_term",
    "reconcile_sct",
    "reconcileSCT",
    "sbo_modification",
    "similarity",
    "structural_report",
    "topologicalSort",
    "topological_sort",
]

"""SBML Multi package extraction facade backed by C++."""

from __future__ import annotations

from dataclasses import dataclass, field
import json
from typing import Any, Dict, List, NamedTuple, Set, Tuple, Union
import xml.etree.ElementTree as ET

from .types import SBMLImportWarning, _native_cpp, coerce_import_warning

MULTI_V1_NAMESPACE = "http://www.sbml.org/sbml/level3/version1/multi/version1"


class MultiComplexPattern(NamedTuple):
    """Reference-shaped Multi complex record with legacy tuple behavior."""

    type_id: str
    pattern: str

    @property
    def typeId(self) -> str:
        return self.type_id


@dataclass
class MultiParseResult:
    present: bool = False
    deep: bool = False
    bngl_molecule_types: List[str] = field(default_factory=list)
    complex_patterns: List[MultiComplexPattern] = field(default_factory=list)
    seed_patterns: List[Tuple[str, str]] = field(default_factory=list)
    species_patterns: Dict[str, str] = field(default_factory=dict)
    species_pattern_variants: Dict[str, List[str]] = field(default_factory=dict)
    species_component_positions: Dict[str, List[Tuple[int, int]]] = field(
        default_factory=dict
    )
    species_variant_component_positions: Dict[str, List[List[Tuple[int, int]]]] = field(
        default_factory=dict
    )
    species_explicit_binding_positions: Dict[str, List[Tuple[int, int]]] = field(
        default_factory=dict
    )
    species_allowed_feature_states: Dict[str, Dict[Tuple[int, str], Set[str]]] = field(
        default_factory=dict
    )
    abstract_species_ids: Set[str] = field(default_factory=set)
    type_patterns: Dict[str, str] = field(default_factory=dict)
    component_aliases: Dict[str, Dict[str, List[Tuple[Any, ...]]]] = field(
        default_factory=dict
    )
    reaction_product_maps: Dict[str, Dict[str, List[Any]]] = field(default_factory=dict)
    compartment_references: Dict[str, Dict[str, str]] = field(default_factory=dict)
    binding_site_placements: Dict[str, Dict[str, Any]] = field(default_factory=dict)
    numeric_values: Dict[str, str] = field(default_factory=dict)
    species_ref_observables: Dict[Tuple[str, str], Tuple[str, str]] = field(
        default_factory=dict
    )
    feature_count_specs: Dict[Tuple[str, str, str], Dict[str, Any]] = field(
        default_factory=dict
    )
    anchor_links: Dict[str, List[str]] = field(default_factory=dict)
    executable: bool = False
    warnings: List[SBMLImportWarning] = field(default_factory=list)

    @property
    def bnglMoleculeTypes(self) -> List[str]:
        return self.bngl_molecule_types

    @bnglMoleculeTypes.setter
    def bnglMoleculeTypes(self, value: List[str]) -> None:
        self.bngl_molecule_types = value

    @property
    def complexPatterns(self) -> List[MultiComplexPattern]:
        return self.complex_patterns

    @complexPatterns.setter
    def complexPatterns(self, value: List[MultiComplexPattern]) -> None:
        self.complex_patterns = value

    @property
    def seedPatterns(self) -> List[Tuple[str, str]]:
        return self.seed_patterns

    @seedPatterns.setter
    def seedPatterns(self, value: List[Tuple[str, str]]) -> None:
        self.seed_patterns = value

    @property
    def speciesPatterns(self) -> Dict[str, str]:
        return self.species_patterns

    @speciesPatterns.setter
    def speciesPatterns(self, value: Dict[str, str]) -> None:
        self.species_patterns = value

    @property
    def typePatterns(self) -> Dict[str, str]:
        return self.type_patterns

    @typePatterns.setter
    def typePatterns(self, value: Dict[str, str]) -> None:
        self.type_patterns = value

    @property
    def componentAliases(self) -> Dict[str, Dict[str, List[Tuple[Any, ...]]]]:
        return self.component_aliases

    @componentAliases.setter
    def componentAliases(
        self, value: Dict[str, Dict[str, List[Tuple[Any, ...]]]]
    ) -> None:
        self.component_aliases = value

    @property
    def reactionProductMaps(self) -> Dict[str, Dict[str, List[Any]]]:
        return self.reaction_product_maps

    @reactionProductMaps.setter
    def reactionProductMaps(self, value: Dict[str, Dict[str, List[Any]]]) -> None:
        self.reaction_product_maps = value

    @property
    def compartmentReferences(self) -> Dict[str, Dict[str, str]]:
        return self.compartment_references

    @compartmentReferences.setter
    def compartmentReferences(self, value: Dict[str, Dict[str, str]]) -> None:
        self.compartment_references = value

    @property
    def numericValues(self) -> Dict[str, str]:
        return self.numeric_values

    @numericValues.setter
    def numericValues(self, value: Dict[str, str]) -> None:
        self.numeric_values = value


def _doc_to_xml(document: Union[str, Any]) -> str:
    if isinstance(document, bytes):
        return document.decode("utf-8", errors="replace")
    if isinstance(document, str):
        return document
    if ET.iselement(document):
        return ET.tostring(document, encoding="unicode")
    if hasattr(document, "getroot"):
        root = document.getroot()
        if ET.iselement(root):
            return ET.tostring(root, encoding="unicode")
    return str(document or "")


def has_multi_constructs(document: Union[str, Any]) -> bool:
    return bool(_native_cpp().has_multi_constructs(_doc_to_xml(document)))


def parse_multi_package(document: Union[str, Any]) -> MultiParseResult:
    raw = _native_cpp().parse_multi_package(_doc_to_xml(document))

    component_aliases: Dict[str, Dict[str, List[Tuple[Any, ...]]]] = {}
    for k, alias_map in (raw.get("component_aliases") or {}).items():
        component_aliases[str(k)] = {
            str(ak): [tuple(item) for item in av]
            for ak, av in (alias_map or {}).items()
        }

    binding_site_placements: Dict[str, Dict[str, Any]] = {}
    for k, inner in (raw.get("binding_site_placements") or {}).items():
        parsed_inner: Dict[str, Any] = {}
        for ik, iv in (inner or {}).items():
            if isinstance(iv, str):
                try:
                    parsed_inner[str(ik)] = json.loads(iv)
                except Exception:
                    parsed_inner[str(ik)] = iv
            else:
                parsed_inner[str(ik)] = iv
        binding_site_placements[str(k)] = parsed_inner

    feature_count_specs: Dict[Tuple[str, str, str], Dict[str, Any]] = {}
    for k, val in (raw.get("feature_count_specs") or {}).items():
        if isinstance(k, tuple) and len(k) == 3:
            feature_count_specs[(str(k[0]), str(k[1]), str(k[2]))] = dict(val)
        elif isinstance(k, tuple) and len(k) == 2 and isinstance(val, dict):
            if "feature_type" in val or "min" in val or "max" in val:
                feature_count_specs[
                    (str(k[0]), str(k[1]), str(val.get("feature_type", "")))
                ] = dict(val)
            else:
                for fk, fv in val.items():
                    feature_count_specs[(str(k[0]), str(k[1]), str(fk))] = (
                        dict(fv) if isinstance(fv, dict) else {"value": fv}
                    )

    return MultiParseResult(
        present=bool(raw.get("present", False)),
        deep=bool(raw.get("deep", False)),
        bngl_molecule_types=list(raw.get("bngl_molecule_types") or []),
        complex_patterns=[
            MultiComplexPattern(str(p[0]), str(p[1]))
            for p in (raw.get("complex_patterns") or [])
        ],
        seed_patterns=[
            (str(p[0]), str(p[1])) for p in (raw.get("seed_patterns") or [])
        ],
        species_patterns={
            str(k): str(v) for k, v in (raw.get("species_patterns") or {}).items()
        },
        species_pattern_variants={
            str(k): list(v)
            for k, v in (raw.get("species_pattern_variants") or {}).items()
        },
        species_component_positions={
            str(k): [(int(p[0]), int(p[1])) for p in v]
            for k, v in (raw.get("species_component_positions") or {}).items()
        },
        species_variant_component_positions={
            str(k): [[(int(p[0]), int(p[1])) for p in inner] for inner in v]
            for k, v in (raw.get("species_variant_component_positions") or {}).items()
        },
        species_explicit_binding_positions={
            str(k): [(int(p[0]), int(p[1])) for p in v]
            for k, v in (raw.get("species_explicit_binding_positions") or {}).items()
        },
        species_allowed_feature_states={
            str(k): {(int(ik[0]), str(ik[1])): set(iv) for ik, iv in v.items()}
            for k, v in (raw.get("species_allowed_feature_states") or {}).items()
        },
        abstract_species_ids=set(raw.get("abstract_species_ids") or []),
        type_patterns={
            str(k): str(v) for k, v in (raw.get("type_patterns") or {}).items()
        },
        component_aliases=component_aliases,
        reaction_product_maps=dict(raw.get("reaction_product_maps") or {}),
        compartment_references={
            str(k): dict(v)
            for k, v in (raw.get("compartment_references") or {}).items()
        },
        binding_site_placements=binding_site_placements,
        numeric_values={
            str(k): str(v) for k, v in (raw.get("numeric_values") or {}).items()
        },
        species_ref_observables={
            (str(k[0]), str(k[1])): (str(v[0]), str(v[1]))
            for k, v in (raw.get("species_ref_observables") or {}).items()
        },
        feature_count_specs=feature_count_specs,
        anchor_links={
            str(k): list(v) for k, v in (raw.get("anchor_links") or {}).items()
        },
        executable=bool(raw.get("executable", False)),
        warnings=[coerce_import_warning(w) for w in (raw.get("warnings") or [])],
    )


__all__ = [
    "MULTI_V1_NAMESPACE",
    "MultiComplexPattern",
    "MultiParseResult",
    "has_multi_constructs",
    "parse_multi_package",
]

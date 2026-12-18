"""Annotation parsing and lightweight MIRIAM helpers backed by C++."""

from __future__ import annotations

from collections import OrderedDict
from dataclasses import dataclass, field
from typing import Dict, Iterable, List, Mapping, Optional, Tuple

from .types import AnnotationInfo, SBMLModel, SBMLSpecies, _native_cpp

BIOLOGICAL_QUALIFIER_NAMES = {
    0: "BQB_IS",
    1: "BQB_HAS_PART",
    2: "BQB_IS_PART_OF",
    3: "BQB_IS_VERSION_OF",
    4: "BQB_HAS_VERSION",
    5: "BQB_IS_HOMOLOG_TO",
    6: "BQB_IS_DESCRIBED_BY",
    7: "BQB_IS_ENCODED_BY",
    8: "BQB_ENCODES",
    9: "BQB_OCCURS_IN",
    10: "BQB_HAS_PROPERTY",
    11: "BQB_IS_PROPERTY_OF",
    12: "BQB_HAS_TAXON",
    13: "BQB_UNKNOWN",
}

MODEL_QUALIFIER_NAMES = {
    0: "BQM_IS",
    1: "BQM_IS_DESCRIBED_BY",
    2: "BQM_IS_DERIVED_FROM",
    3: "BQM_IS_INSTANCE_OF",
    4: "BQM_HAS_INSTANCE",
    5: "BQM_UNKNOWN",
}


@dataclass(frozen=True)
class ParsedAnnotation:
    species_id: str
    species_name: str
    qualifier_type: str
    qualifier: str
    resources: List[str]
    database: str
    identifier: str


@dataclass
class AnnotationStats:
    total_species: int
    annotated_species: int
    annotation_count: int
    database_distribution: Dict[str, int] = field(default_factory=dict)
    qualifier_distribution: Dict[str, int] = field(default_factory=dict)
    coverage_percent: float = 0.0


def _parsed_from_dict(raw: Mapping[str, object]) -> ParsedAnnotation:
    return ParsedAnnotation(
        species_id=str(raw.get("species_id", "")),
        species_name=str(raw.get("species_name", "")),
        qualifier_type=str(raw.get("qualifier_type", "unknown")),
        qualifier=str(raw.get("qualifier", "")),
        resources=[str(r) for r in (raw.get("resources") or [])],  # type: ignore[union-attr]
        database=str(raw.get("database", "unknown")),
        identifier=str(raw.get("identifier", "")),
    )


def parse_resource_uri(uri: str) -> Tuple[str, str]:
    db, ident = _native_cpp().parse_resource_uri(str(uri or ""))
    return str(db), str(ident)


def parse_species_annotations(species: SBMLSpecies) -> List[ParsedAnnotation]:
    return [
        _parsed_from_dict(item)
        for item in _native_cpp().parse_species_annotations(species)
    ]


def get_all_annotations(model: SBMLModel) -> "OrderedDict[str, List[ParsedAnnotation]]":
    raw = _native_cpp().get_all_annotations(model)
    out: "OrderedDict[str, List[ParsedAnnotation]]" = OrderedDict()
    for sp_id, items in raw.items():
        out[str(sp_id)] = [_parsed_from_dict(item) for item in items]
    return out


def get_annotations_by_database(
    model: SBMLModel, database: str
) -> "OrderedDict[str, List[ParsedAnnotation]]":
    raw = _native_cpp().get_annotations_by_database(model, str(database))
    out: "OrderedDict[str, List[ParsedAnnotation]]" = OrderedDict()
    for sp_id, items in raw.items():
        out[str(sp_id)] = [_parsed_from_dict(item) for item in items]
    return out


def get_annotations_by_qualifier(
    model: SBMLModel, qualifier_type: str, qualifier: Optional[str] = None
) -> "OrderedDict[str, List[ParsedAnnotation]]":
    raw = _native_cpp().get_annotations_by_qualifier(
        model, str(qualifier_type), qualifier
    )
    out: "OrderedDict[str, List[ParsedAnnotation]]" = OrderedDict()
    for sp_id, items in raw.items():
        out[str(sp_id)] = [_parsed_from_dict(item) for item in items]
    return out


def get_annotations_by_qualifier_resources(
    annotations: Iterable[AnnotationInfo],
    qualifier: object,
    is_biological: bool = True,
) -> List[str]:
    if isinstance(qualifier, int):
        q_int = qualifier
    else:
        q_str = str(qualifier).strip()
        lookup = {
            **{v: k for k, v in BIOLOGICAL_QUALIFIER_NAMES.items()},
            **{v: k for k, v in MODEL_QUALIFIER_NAMES.items()},
        }
        q_int = lookup[q_str] if q_str in lookup else int(q_str)
    return list(
        _native_cpp().get_annotations_by_qualifier_resources(
            list(annotations), q_int, bool(is_biological)
        )
    )


def find_equivalent_species(model: SBMLModel) -> "OrderedDict[str, List[str]]":
    raw = _native_cpp().find_equivalent_species(model)
    return OrderedDict((str(k), [str(v) for v in vs]) for k, vs in raw.items())


def get_canonical_species(
    equivalence_map: Mapping[str, List[str]], model: SBMLModel
) -> Dict[str, str]:
    return {
        str(k): str(v)
        for k, v in _native_cpp()
        .get_canonical_species(dict(equivalence_map), model)
        .items()
    }


def build_rdf_database(
    model: SBMLModel, filter_string: Optional[str] = None
) -> Dict[str, List[str]]:
    return {
        str(k): [str(v) for v in vs]
        for k, vs in _native_cpp().build_rdf_database(model, filter_string).items()
    }


def get_equivalence(
    species_id: str, rdf_database: Mapping[str, List[str]]
) -> List[str]:
    return [
        str(v)
        for v in _native_cpp().get_equivalence(str(species_id), dict(rdf_database))
    ]


def compute_annotation_stats(model: SBMLModel) -> AnnotationStats:
    raw = _native_cpp().compute_annotation_stats(model)
    return AnnotationStats(
        total_species=int(raw.get("total_species", 0)),
        annotated_species=int(raw.get("annotated_species", 0)),
        annotation_count=int(raw.get("annotation_count", 0)),
        database_distribution={
            str(k): int(v) for k, v in (raw.get("database_distribution") or {}).items()
        },
        qualifier_distribution={
            str(k): int(v) for k, v in (raw.get("qualifier_distribution") or {}).items()
        },
        coverage_percent=float(raw.get("coverage_percent", 0.0)),
    )


def extract_uniprot_accessions(model: SBMLModel) -> Dict[str, List[str]]:
    return {
        str(k): [str(v) for v in vs]
        for k, vs in _native_cpp().extract_uniprot_accessions(model).items()
    }


def _ann_map_to_dicts(
    annotation_map: Mapping[str, List[ParsedAnnotation]],
) -> Dict[str, List[Dict[str, object]]]:
    return {
        str(sp_id): [
            {
                "species_id": a.species_id,
                "species_name": a.species_name,
                "qualifier_type": a.qualifier_type,
                "qualifier": a.qualifier,
                "resources": list(a.resources),
                "database": a.database,
                "identifier": a.identifier,
            }
            for a in items
        ]
        for sp_id, items in annotation_map.items()
    }


def annotations_to_yaml(
    model: SBMLModel, annotation_map: Mapping[str, List[ParsedAnnotation]]
) -> str:
    return str(
        _native_cpp().annotations_to_yaml(model, _ann_map_to_dicts(annotation_map))
    )


def annotations_to_json(
    model: SBMLModel, annotation_map: Mapping[str, List[ParsedAnnotation]]
) -> str:
    return str(
        _native_cpp().annotations_to_json(model, _ann_map_to_dicts(annotation_map))
    )


getAnnotationsByQualifier = get_annotations_by_qualifier_resources

__all__ = [
    "AnnotationStats",
    "BIOLOGICAL_QUALIFIER_NAMES",
    "MODEL_QUALIFIER_NAMES",
    "ParsedAnnotation",
    "annotations_to_json",
    "annotations_to_yaml",
    "build_rdf_database",
    "compute_annotation_stats",
    "extract_uniprot_accessions",
    "find_equivalent_species",
    "getAnnotationsByQualifier",
    "get_all_annotations",
    "get_annotations_by_database",
    "get_annotations_by_qualifier",
    "get_annotations_by_qualifier_resources",
    "get_canonical_species",
    "get_equivalence",
    "parse_resource_uri",
    "parse_species_annotations",
]

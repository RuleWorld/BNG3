"""Stage 2 differential tests: Python core/rulifier/bng_xml vs C++ _bionetgen_cpp.

Compares the Python reference Stage 2 modules:
  - ``bionetgen.atomizer.modern.core`` (``build_species_composition_table``,
    ``disambiguate_colliding_species``, ``get_molecule_types``, ``reconcile_sct``,
    ``get_seed_species``, ``structural_report``)
  - ``bionetgen.atomizer.modern.rulifier`` (``group_by_reaction_center``,
    ``build_state_transition_diagram``, ``collapse_redundant_rules``,
    ``find_redundant_rules``, ``extract_parameters``)
  - ``bionetgen.atomizer.modern.bng_xml`` (``convert_bng_xml_to_bngl``)

against the native C++ bindings on ``_bionetgen_cpp``:
  - ``_bionetgen_cpp.atomize_species_table(sbml_xml, use_id=..., use_annotations=..., atomize=..., naming_conventions=...)``
  - ``_bionetgen_cpp.rulify(rules, molecule_name=..., component_name=...)``
  - ``_bionetgen_cpp.convert_bng_xml_to_bngl(xml)``

When the Stage 2 C++ functions are not yet compiled in ``_bionetgen_cpp``, the
differential tests skip cleanly with ``pytest.skip``, while the Python baseline
sanity tests still run and verify every fixture and corpus.
"""

from __future__ import annotations

import dataclasses
import json
import os
import sys
import tarfile
from collections.abc import Mapping
from pathlib import Path
from typing import Any, Optional

import pytest

TESTS_PYTHON_DIR = Path(__file__).resolve().parent
REPO_ROOT = TESTS_PYTHON_DIR.parents[1]
if str(TESTS_PYTHON_DIR) not in sys.path:
    sys.path.insert(0, str(TESTS_PYTHON_DIR))

from atomizer_structural_harness import (  # noqa: E402
    GROUND_TRUTH_MODELS,
    _reaction_xml,
    build_sbml,
)
from bionetgen import _bionetgen_cpp  # noqa: E402
from bionetgen.atomizer.modern import (  # noqa: E402
    Action,
    Component,
    Molecule,
    NamingConventions,
    Rule,
    SBMLParser,
    Species,
    build_species_composition_table,
    build_state_transition_diagram,
    collapse_redundant_rules,
    convert_bng_xml_to_bngl,
    disambiguate_colliding_species,
    extract_parameters,
    find_redundant_rules,
    get_molecule_types,
    get_seed_species,
    group_by_reaction_center,
    reconcile_sct,
    structural_report,
)
from bionetgen.atomizer.modern.helpers import logger  # noqa: E402
from bionetgen.atomizer.modern.structures import read_from_string  # noqa: E402

BIOMODELS_DIR = Path(
    os.environ.get(
        "BNG3_BIOMODELS_DIR",
        "/Users/akutuva/Documents/BioNetGen/julesplayground/tests/fixtures/sbml",
    )
)
CURATED_BUNDLE_MANIFEST = (
    REPO_ROOT / "provenance" / "curated-biomodels-source-bundle.json"
)
CURATED_BUNDLE_TARBALL = (
    REPO_ROOT
    / "tests"
    / "fixtures"
    / "curated_biomodels"
    / "source-payloads-2026-09.tar.gz"
)

BNG_XML_FIXTURES = (
    REPO_ROOT / "tests" / "python" / "test" / "test.xml",
    REPO_ROOT
    / "tests"
    / "validation"
    / "Validate"
    / "DAT_validate"
    / "simple_system.xml",
    REPO_ROOT / "tests" / "validation" / "Validate" / "DAT_validate" / "ANx.xml",
    REPO_ROOT
    / "tests"
    / "validation"
    / "Validate"
    / "DAT_validate"
    / "test_compartment_XML.xml",
    REPO_ROOT
    / "tests"
    / "validation"
    / "Validate"
    / "DAT_validate"
    / "hybrid_test_hpp.xml",
    REPO_ROOT
    / "tests"
    / "validation"
    / "Validate"
    / "DAT_validate"
    / "test_setconc.xml",
    REPO_ROOT
    / "tests"
    / "validation"
    / "fixtures"
    / "nfsim"
    / "localfunc_totalrate.xml",
)


# ---------------------------------------------------------------------------
# C++ binding availability guards
# ---------------------------------------------------------------------------


def _require_cpp_atomize_species_table():
    fn = getattr(_bionetgen_cpp, "atomize_species_table", None)
    if fn is None:
        raise AssertionError(
            "_bionetgen_cpp.atomize_species_table is not yet compiled in _bionetgen_cpp"
        )
    return fn


def _require_cpp_rulify():
    fn = getattr(_bionetgen_cpp, "rulify", None)
    if fn is None:
        raise AssertionError(
            "_bionetgen_cpp.rulify is not yet compiled in _bionetgen_cpp"
        )
    return fn


def _require_cpp_convert_bng_xml():
    fn = getattr(_bionetgen_cpp, "convert_bng_xml_to_bngl", None)
    if fn is None:
        raise AssertionError(
            "_bionetgen_cpp.convert_bng_xml_to_bngl is not yet compiled in _bionetgen_cpp"
        )
    return fn


# ---------------------------------------------------------------------------
# Canonicalization helpers for Stage 2 species table / SCT differential tests
# ---------------------------------------------------------------------------


def _get_field(obj: Any, name: str, default: Any = None) -> Any:
    if isinstance(obj, Mapping):
        return obj.get(name, default)
    return getattr(obj, name, default)


def _normalize_alternative(alt: Any) -> dict[str, Any]:
    if isinstance(alt, Mapping):
        raw_json = alt.get("raw_json")
        if isinstance(raw_json, str) and raw_json.strip():
            parsed = json.loads(raw_json)
            if isinstance(parsed, dict):
                return _normalize_plain(parsed)
        return _normalize_plain(dict(alt))
    raw_json = getattr(alt, "raw_json", "")
    if isinstance(raw_json, str) and raw_json.strip():
        parsed = json.loads(raw_json)
        if isinstance(parsed, dict):
            return _normalize_plain(parsed)
    return _normalize_plain(
        dataclasses.asdict(alt) if dataclasses.is_dataclass(alt) else {}
    )


def _normalize_plain(value: Any) -> Any:
    if value is None or isinstance(value, (bool, int, float, str)):
        return value
    if isinstance(value, Mapping):
        return {str(k): _normalize_plain(v) for k, v in value.items()}
    if isinstance(value, (set, frozenset)):
        return sorted(_normalize_plain(v) for v in value)
    if isinstance(value, (list, tuple)):
        return [_normalize_plain(v) for v in value]
    if dataclasses.is_dataclass(value) and not isinstance(value, type):
        return _normalize_plain(dataclasses.asdict(value))
    return str(value)


def _normalize_structural_inference(inf: Any) -> Optional[dict[str, Any]]:
    if inf is None:
        return None
    return {
        "species_id": str(_get_field(inf, "species_id", "")),
        "name": str(_get_field(inf, "name", "")),
        "molecules": [str(m) for m in (_get_field(inf, "molecules", []) or [])],
        "sites": [str(s) for s in (_get_field(inf, "sites", []) or [])],
        "bonds": [[str(b[0]), str(b[1])] for b in (_get_field(inf, "bonds", []) or [])],
        "states": {
            str(k): str(v) for k, v in (_get_field(inf, "states", {}) or {}).items()
        },
        "confidence": str(_get_field(inf, "confidence", "elemental")),
        "reason": str(_get_field(inf, "reason", "")),
        "alternatives": [
            _normalize_alternative(alt)
            for alt in (_get_field(inf, "alternatives", []) or [])
        ],
        "is_elemental": bool(_get_field(inf, "is_elemental", True)),
    }


def _normalize_structural_report(report: Any) -> Optional[dict[str, Any]]:
    if report is None:
        return None
    raw_species = _get_field(report, "species", {}) or {}
    norm_species: dict[str, Any] = {}
    for sp_id, rec in raw_species.items():
        norm_species[str(sp_id)] = {
            "species": str(_get_field(rec, "species", sp_id)),
            "name": str(_get_field(rec, "name", "")),
            "molecules": [str(m) for m in (_get_field(rec, "molecules", []) or [])],
            "sites": [str(s) for s in (_get_field(rec, "sites", []) or [])],
            "bonds": [
                [str(b[0]), str(b[1])] for b in (_get_field(rec, "bonds", []) or [])
            ],
            "states": {
                str(k): str(v) for k, v in (_get_field(rec, "states", {}) or {}).items()
            },
            "confidence": str(_get_field(rec, "confidence", "elemental")),
            "reason": str(_get_field(rec, "reason", "")),
            "alternatives": [
                _normalize_alternative(alt)
                for alt in (_get_field(rec, "alternatives", []) or [])
            ],
        }
    raw_summary = _get_field(report, "summary", {}) or {}
    norm_summary = {
        "species_total": int(_get_field(raw_summary, "species_total", 0)),
        "structural_species": int(_get_field(raw_summary, "structural_species", 0)),
        "elemental_species": int(_get_field(raw_summary, "elemental_species", 0)),
        "confidence": {
            str(k): int(v)
            for k, v in (_get_field(raw_summary, "confidence", {}) or {}).items()
        },
        "uncertain_species": [
            str(s) for s in (_get_field(raw_summary, "uncertain_species", []) or [])
        ],
    }
    return {"species": norm_species, "summary": norm_summary}


def _normalize_sct(sct: Any) -> dict[str, Any]:
    raw_entries = _get_field(sct, "entries", {}) or {}
    entries: dict[str, Any] = {}
    for sp_id, entry in raw_entries.items():
        structure = _get_field(entry, "structure", "")
        entries[str(sp_id)] = {
            "structure": str(structure),
            "components": [str(c) for c in (_get_field(entry, "components", []) or [])],
            "sbml_id": str(_get_field(entry, "sbml_id", sp_id)),
            "is_elemental": bool(_get_field(entry, "is_elemental", True)),
            "modifications": {
                str(k): str(v)
                for k, v in (_get_field(entry, "modifications", {}) or {}).items()
            },
            "weight": int(_get_field(entry, "weight", 0)),
            "bonds": [
                [str(b[0]), str(b[1])] for b in (_get_field(entry, "bonds", []) or [])
            ],
            "inference": _normalize_structural_inference(
                _get_field(entry, "inference", None)
            ),
        }

    raw_deps = _get_field(sct, "dependencies", {}) or {}
    dependencies = {
        str(k): sorted(str(item) for item in v) for k, v in raw_deps.items()
    }
    raw_rdeps = _get_field(sct, "reverse_dependencies", {}) or {}
    reverse_dependencies = {
        str(k): sorted(str(item) for item in v) for k, v in raw_rdeps.items()
    }
    sorted_species = [str(s) for s in (_get_field(sct, "sorted_species", []) or [])]
    weights = [
        [str(item[0]), int(item[1])] for item in (_get_field(sct, "weights", []) or [])
    ]
    raw_inferences = _get_field(sct, "inferences", {}) or {}
    inferences = {
        str(k): _normalize_structural_inference(v) for k, v in raw_inferences.items()
    }
    return {
        "entries": entries,
        "dependencies": dependencies,
        "reverse_dependencies": reverse_dependencies,
        "sorted_species": sorted_species,
        "weights": weights,
        "inferences": inferences,
    }


def _py_atomize_species_table(
    sbml_xml: str,
    *,
    use_id: bool = False,
    use_annotations: bool = False,
    atomize: bool = False,
    naming_conventions: Optional[dict[str, Any]] = None,
    source_path: Optional[Path] = None,
) -> dict[str, Any]:
    nc_obj: Optional[NamingConventions] = None
    if naming_conventions is not None:
        raw_patterns = naming_conventions.get("patterns", {})
        if isinstance(raw_patterns, Mapping):
            patterns = {tuple(k): v for k, v in raw_patterns.items()}
        else:
            patterns = {tuple(k): v for k, v in raw_patterns}
        nc_obj = NamingConventions(
            modification_list=list(naming_conventions.get("modification_list", [])),
            reaction_site=list(naming_conventions.get("reaction_site", [])),
            reaction_state=list(naming_conventions.get("reaction_state", [])),
            definitions=list(naming_conventions.get("definitions", [])),
            patterns=patterns,
        )

    model = SBMLParser().parse(sbml_xml, source_path=source_path)
    sct = build_species_composition_table(
        model,
        use_id=use_id,
        use_annotations=use_annotations,
        atomize=atomize,
        naming_conventions=nc_obj,
    )
    disambiguate_colliding_species(sct, model, atomize=atomize)
    molecule_types = get_molecule_types(
        sct,
        model.multi_molecule_types if model.multi_executable else None,
    )
    reconcile_sct(
        sct,
        molecule_types,
        preserve_partial=model.multi_executable,
    )
    seed_species = get_seed_species(sct, model)
    report = structural_report(sct)

    return {
        "molecule_types": [mt.str2() for mt in molecule_types],
        "seed_species": [
            {
                "species": str(seed.species),
                "concentration": str(seed.concentration),
                "compartment": str(seed.compartment),
                "sbml_id": str(seed.sbml_id),
            }
            for seed in seed_species
        ],
        "sct": _normalize_sct(sct),
        "structural_inference": _normalize_structural_report(report),
    }


def _normalize_cpp_species_table(cpp_res: Any) -> dict[str, Any]:
    raw_mts = _get_field(cpp_res, "molecule_types", []) or []
    molecule_types = [str(m) for m in raw_mts]
    raw_seeds = _get_field(cpp_res, "seed_species", []) or []
    seed_species = [
        {
            "species": str(_get_field(seed, "species", "")),
            "concentration": str(_get_field(seed, "concentration", "")),
            "compartment": str(_get_field(seed, "compartment", "")),
            "sbml_id": str(_get_field(seed, "sbml_id", "")),
        }
        for seed in raw_seeds
    ]
    sct = _normalize_sct(_get_field(cpp_res, "sct", {}))
    raw_rep = _get_field(cpp_res, "structural_inference", None)
    report = _normalize_structural_report(raw_rep)
    return {
        "molecule_types": molecule_types,
        "seed_species": seed_species,
        "sct": sct,
        "structural_inference": report,
    }


def _call_cpp_atomize_species_table(
    cpp_fn: Any,
    sbml_xml: str,
    *,
    use_id: bool = False,
    use_annotations: bool = False,
    atomize: bool = False,
    naming_conventions: Optional[dict[str, Any]] = None,
) -> Any:
    if naming_conventions is not None:
        return cpp_fn(
            sbml_xml,
            use_id=use_id,
            use_annotations=use_annotations,
            atomize=atomize,
            naming_conventions=naming_conventions,
        )
    return cpp_fn(
        sbml_xml,
        use_id=use_id,
        use_annotations=use_annotations,
        atomize=atomize,
    )


def _assert_species_table_equal(
    py_dict: dict[str, Any],
    cpp_dict: dict[str, Any],
    *,
    atomize: bool,
    label: str,
) -> None:
    assert cpp_dict["molecule_types"] == py_dict["molecule_types"], (
        f"[{label}] molecule_types mismatch:\n"
        f"py ={py_dict['molecule_types']}\ncpp={cpp_dict['molecule_types']}"
    )
    assert (
        cpp_dict["seed_species"] == py_dict["seed_species"]
    ), f"[{label}] seed_species mismatch"

    py_sct = py_dict["sct"]
    cpp_sct = cpp_dict["sct"]
    assert (
        cpp_sct["sorted_species"] == py_sct["sorted_species"]
    ), f"[{label}] sct.sorted_species mismatch"
    assert cpp_sct["weights"] == py_sct["weights"], f"[{label}] sct.weights mismatch"
    assert (
        cpp_sct["dependencies"] == py_sct["dependencies"]
    ), f"[{label}] sct.dependencies mismatch"
    assert (
        cpp_sct["reverse_dependencies"] == py_sct["reverse_dependencies"]
    ), f"[{label}] sct.reverse_dependencies mismatch"
    assert list(cpp_sct["entries"].keys()) == list(
        py_sct["entries"].keys()
    ), f"[{label}] sct.entries key order mismatch"
    for sp_id in py_sct["entries"]:
        assert (
            cpp_sct["entries"][sp_id] == py_sct["entries"][sp_id]
        ), f"[{label}] sct.entries[{sp_id!r}] mismatch"
    assert (
        cpp_sct["inferences"] == py_sct["inferences"]
    ), f"[{label}] sct.inferences mismatch"

    if atomize:
        assert (
            cpp_dict["structural_inference"] == py_dict["structural_inference"]
        ), f"[{label}] structural_inference mismatch"
    else:
        # In flat mode, C++ may return None or an empty StructuralInferenceReport.
        if cpp_dict["structural_inference"] is not None:
            assert (
                cpp_dict["structural_inference"] == py_dict["structural_inference"]
            ), f"[{label}] flat-mode structural_inference mismatch"


def _compare_species_table(
    sbml_xml: str,
    *,
    use_id: bool = False,
    use_annotations: bool = False,
    atomize: bool = False,
    naming_conventions: Optional[dict[str, Any]] = None,
    source_path: Optional[Path] = None,
    label: str = "",
) -> None:
    cpp_fn = _require_cpp_atomize_species_table()

    py_error: Optional[Exception] = None
    try:
        py_res = _py_atomize_species_table(
            sbml_xml,
            use_id=use_id,
            use_annotations=use_annotations,
            atomize=atomize,
            naming_conventions=naming_conventions,
            source_path=source_path,
        )
    except Exception as exc:
        py_error = exc

    if py_error is not None:
        with pytest.raises(Exception):
            _call_cpp_atomize_species_table(
                cpp_fn,
                sbml_xml,
                use_id=use_id,
                use_annotations=use_annotations,
                atomize=atomize,
                naming_conventions=naming_conventions,
            )
        return

    cpp_raw = _call_cpp_atomize_species_table(
        cpp_fn,
        sbml_xml,
        use_id=use_id,
        use_annotations=use_annotations,
        atomize=atomize,
        naming_conventions=naming_conventions,
    )
    cpp_res = _normalize_cpp_species_table(cpp_raw)
    _assert_species_table_equal(py_res, cpp_res, atomize=atomize, label=label)


# ---------------------------------------------------------------------------
# Structural edge-case models (from test_atomizer_structural_inference.py)
# ---------------------------------------------------------------------------


def _compartment_topology_model(
    *,
    compartments,
    species_compartments,
    product_name="assembled",
    reactions=None,
    extra_species=(),
    prefix_species=(),
):
    import re

    sbml = build_sbml(
        "compartment_topology",
        [
            *prefix_species,
            ("A", "A", 4.0, None),
            ("B", "B", 4.0, None),
            ("AB", product_name, 0.0, None),
            *extra_species,
        ],
        (
            [_reaction_xml("bind", ["A", "B"], ["AB"], "kon", ["A", "B"])]
            if reactions is None
            else reactions
        ),
        [("kon", 0.5), ("koff", 0.2)],
    )
    compartment_entries = []
    for name, dimensions, outside in compartments:
        outside_attribute = f' outside="{outside}"' if outside else ""
        compartment_entries.append(
            f'<compartment id="{name}" size="1" spatialDimensions="{dimensions}" '
            f'constant="true"{outside_attribute}/>'
        )
    sbml = sbml.replace(
        '<compartment id="c" size="1" constant="true"/>',
        "\n".join(compartment_entries),
        1,
    )
    for species_id, compartment in species_compartments.items():
        sbml = re.sub(
            rf'(<species id="{re.escape(species_id)}"[^>]* compartment=")[^"]+',
            rf"\g<1>{compartment}",
            sbml,
            count=1,
        )
    return sbml


def _structural_edge_cases() -> list[tuple[str, str]]:
    cases: list[tuple[str, str]] = []

    cases.append(
        (
            "unparsable_name_fragment",
            build_sbml("fragment_model", [("X", "A(b1", 1.0, None)], []),
        )
    )
    cases.append(
        (
            "sbo_opaque_species_name",
            build_sbml(
                "sbo_opaque_model",
                [
                    ("A", "A", 10.0, None),
                    ("AP", "activated kinase", 0.0, "SBO:0000216"),
                ],
                [_reaction_xml("phos", ["A"], ["AP"], "kcat", ["A"])],
                [("kcat", 0.1)],
            ),
        )
    )
    cases.append(
        (
            "sbo_with_two_reactant_topology",
            build_sbml(
                "sbo_untopology_model",
                [
                    ("A", "A", 10.0, None),
                    ("B", "B", 4.0, None),
                    ("AP", "A-P", 0.0, "SBO:0000216"),
                ],
                [_reaction_xml("mix", ["A", "B"], ["AP"], "kon", ["A", "B"])],
                [("kon", 0.5)],
            ),
        )
    )
    cases.append(
        (
            "nonadjacent_compartment_topology",
            _compartment_topology_model(
                compartments=[("pm", 3, None), ("cyt", 3, None)],
                species_compartments={"A": "pm", "B": "cyt", "AB": "pm"},
            ),
        )
    )
    cases.append(
        (
            "adjacent_surface_compartment_fallback",
            _compartment_topology_model(
                compartments=[("outside", 3, None), ("membrane", 2, "outside")],
                species_compartments={
                    "A": "membrane",
                    "B": "outside",
                    "AB": "membrane",
                },
            ),
        )
    )
    cases.append(
        (
            "cross_compartment_use_flattens_complex",
            _compartment_topology_model(
                compartments=[("pm", 3, None), ("cyt", 3, None)],
                species_compartments={
                    "A": "pm",
                    "B": "pm",
                    "AB": "pm",
                    "C": "pm",
                    "D": "cyt",
                    "ABC": "pm",
                    "ABD": "pm",
                },
                extra_species=[
                    ("C", "C", 4.0, None),
                    ("D", "D", 4.0, None),
                    ("ABC", "final", 0.0, None),
                    ("ABD", "cross-compartment product", 0.0, None),
                ],
                reactions=[
                    _reaction_xml("bind", ["A", "B"], ["AB"], "kon", ["A", "B"]),
                    _reaction_xml("extend", ["AB", "C"], ["ABC"], "kon", ["AB", "C"]),
                    _reaction_xml("capture", ["AB", "D"], ["ABD"], "kon", ["AB", "D"]),
                ],
            ),
        )
    )
    cases.append(
        (
            "non_unit_stoichiometry_rejected",
            build_sbml(
                "stoichiometry_model",
                [
                    ("A", "A", 10.0, None),
                    ("B", "B", 5.0, None),
                    ("A2B", "dimer", 0.0, None),
                ],
                [
                    _reaction_xml(
                        "dimerize",
                        ["A", "B"],
                        ["A2B"],
                        "kon",
                        ["A", "B"],
                        stoichiometries={"A": 2},
                    )
                ],
                [("kon", 0.5)],
            ),
        )
    )
    cases.append(
        (
            "nested_complex_of_complex",
            build_sbml(
                "nested_model",
                [
                    ("A", "A", 6.0, None),
                    ("B", "B", 4.0, None),
                    ("C", "C", 2.0, None),
                    ("AB", "AB", 1.0, None),
                    ("ABC", "ABC", 0.0, None),
                ],
                [
                    _reaction_xml("ab", ["A", "B"], ["AB"], "kon", ["A", "B"]),
                    _reaction_xml("abc", ["AB", "C"], ["ABC"], "kon", ["AB", "C"]),
                ],
                [("kon", 0.5)],
            ),
        )
    )
    cases.append(
        (
            "substructure_overinstantiation_discriminator",
            build_sbml(
                "substructure_overinstantiation",
                [
                    ("X", "X", 10.0, None),
                    ("Xa", "Xa", 2.0, None),
                    ("IX", "IX", 1.0, None),
                    ("IXa", "IXa", 1.0, None),
                ],
                [_reaction_xml("consume", ["IX"], ["X"], "k")],
                [("k", 0.5)],
            ),
        )
    )
    cases.append(
        (
            "alternative_readings_explicit_vs_topology",
            build_sbml(
                "alternative_model",
                [
                    ("A", "A", 4.0, None),
                    ("B", "B", 4.0, None),
                    ("C", "C", 4.0, None),
                    ("AB", "A.B", 0.0, None),
                ],
                [_reaction_xml("bind", ["A", "C"], ["AB"], "kon", ["A", "C"])],
                [("kon", 0.5)],
            ),
        )
    )
    cases.append(
        (
            "colliding_written_names_C_and_M_C",
            build_sbml(
                "colliding_written_names",
                [("C", "C", 3.0, None), ("M_C", "M_C", 4.0, None)],
                [],
            ),
        )
    )
    cases.append(
        (
            "surface_2d_adjacent_3d_complex_compartment_inference",
            _compartment_topology_model(
                compartments=[("cyt", 3, None), ("pm", 2, "cyt")],
                species_compartments={"A": "pm", "B": "cyt", "AB": "pm"},
                product_name="A(b!1).B(b!1)",
                reactions=[],
            ),
        )
    )
    return cases


_STRUCTURAL_EDGE_CASES = _structural_edge_cases()


def _vendored_biomodels() -> list[Path]:
    if not BIOMODELS_DIR.is_dir():
        return []
    return sorted(BIOMODELS_DIR.glob("*.xml"))


def _curated_biomodels_records(
    *, max_bytes: Optional[int] = None
) -> list[dict[str, Any]]:
    if not CURATED_BUNDLE_MANIFEST.is_file() or not CURATED_BUNDLE_TARBALL.is_file():
        return []
    bundle = json.loads(CURATED_BUNDLE_MANIFEST.read_text(encoding="utf-8"))
    records = [
        rec
        for rec in bundle.get("records", [])
        if rec.get("payload_included")
        and rec.get("source_classification") == "sbml_xml"
    ]
    if max_bytes is not None:
        records = [rec for rec in records if int(rec.get("file_size", 0)) <= max_bytes]
    records.sort(key=lambda rec: str(rec["id"]))
    return records


def _curated_biomodels_sample(
    count: int = 50, max_bytes: int = 300_000
) -> list[dict[str, Any]]:
    records = _curated_biomodels_records(max_bytes=max_bytes)
    if not records:
        return []
    step = max(1, len(records) // count)
    return records[::step][:count]


# ---------------------------------------------------------------------------
# Stage 2 Differential Tests: atomize_species_table
# ---------------------------------------------------------------------------


@pytest.mark.parametrize("atomize", [False, True], ids=["flat", "atomized"])
@pytest.mark.parametrize("model", GROUND_TRUTH_MODELS, ids=lambda m: m.name)
def test_stage2_diff_ground_truth_models(model, atomize: bool) -> None:
    _compare_species_table(
        model.sbml,
        atomize=atomize,
        label=f"ground_truth/{model.name}/atomize={atomize}",
    )


@pytest.mark.parametrize("atomize", [False, True], ids=["flat", "atomized"])
@pytest.mark.parametrize(
    ("case_id", "sbml_xml"),
    _STRUCTURAL_EDGE_CASES,
    ids=[case_id for case_id, _ in _STRUCTURAL_EDGE_CASES],
)
def test_stage2_diff_structural_edge_cases(
    case_id: str, sbml_xml: str, atomize: bool
) -> None:
    _compare_species_table(
        sbml_xml,
        atomize=atomize,
        label=f"structural/{case_id}/atomize={atomize}",
    )


def test_stage2_diff_options_use_id_and_naming_conventions() -> None:
    sbml = build_sbml(
        "options_model",
        [("sp_A", "Alpha", 5.0, None), ("sp_AP", "Alpha_custom", 2.0, None)],
        [_reaction_xml("r1", ["sp_A"], ["sp_AP"], "k", ["sp_A"])],
        [("k", 0.2)],
    )
    custom_nc = {
        "modification_list": ["CustomMod"],
        "reaction_site": ["custom"],
        "reaction_state": ["C"],
        "definitions": [{"rsi": 0, "rst": 0}],
        "patterns": [(["+ _", "+ c", "+ u", "+ s", "+ t", "+ o", "+ m"], "CustomMod")],
    }
    _compare_species_table(sbml, use_id=True, atomize=True, label="use_id=True")
    _compare_species_table(
        sbml, use_annotations=True, atomize=True, label="use_annotations=True"
    )
    _compare_species_table(
        sbml,
        atomize=True,
        naming_conventions=custom_nc,
        label="custom_naming_conventions",
    )


@pytest.mark.parametrize("atomize", [False, True], ids=["flat", "atomized"])
@pytest.mark.parametrize(
    "biomodel_path",
    _vendored_biomodels(),
    ids=lambda p: p.name,
)
def test_stage2_diff_vendored_biomodels(biomodel_path: Path, atomize: bool) -> None:
    if not BIOMODELS_DIR.is_dir():
        return  # optional external corpus unavailable
    xml = biomodel_path.read_text(encoding="utf-8")
    _compare_species_table(
        xml,
        atomize=atomize,
        source_path=biomodel_path,
        label=f"{biomodel_path.name}/atomize={atomize}",
    )


def test_stage2_diff_curated_biomodels_sample() -> None:
    """Differential check across a deterministic 50-model curated BioModels sample."""
    _require_cpp_atomize_species_table()
    sample = _curated_biomodels_sample(count=50, max_bytes=300_000)
    if not sample:
        return  # optional external corpus unavailable

    logger.setQuietMode(True)
    try:
        with tarfile.open(CURATED_BUNDLE_TARBALL, "r:gz") as tf:
            members = {m.name: m for m in tf.getmembers()}
            for rec in sample:
                payload = tf.extractfile(members[rec["payload_path"]])
                assert payload is not None
                xml = payload.read().decode("utf-8", errors="replace")
                # Skip Stage 5 SBML Multi models in the Stage 2 diff gate.
                try:
                    parsed = SBMLParser().parse(xml)
                    if parsed.multi_executable or "multi" in parsed.declared_packages:
                        continue
                except Exception:
                    pass
                for atomize in (False, True):
                    _compare_species_table(
                        xml,
                        atomize=atomize,
                        label=f"curated/{rec['id']}/atomize={atomize}",
                    )
    finally:
        logger.setQuietMode(False)


def test_stage2_diff_curated_biomodels_full_corpus() -> None:
    """Full curated BioModels differential run (set BNG3_STAGE2_FULL_CORPUS=1)."""
    if os.environ.get("BNG3_STAGE2_FULL_CORPUS") != "1":
        return  # optional external corpus unavailable
    _require_cpp_atomize_species_table()
    records = _curated_biomodels_records()
    if not records:
        return  # optional external corpus unavailable

    logger.setQuietMode(True)
    try:
        with tarfile.open(CURATED_BUNDLE_TARBALL, "r:gz") as tf:
            members = {m.name: m for m in tf.getmembers()}
            for rec in records:
                payload = tf.extractfile(members[rec["payload_path"]])
                if payload is None:
                    continue
                xml = payload.read().decode("utf-8", errors="replace")
                try:
                    parsed = SBMLParser().parse(xml)
                    if parsed.multi_executable or "multi" in parsed.declared_packages:
                        continue
                except Exception:
                    pass
                for atomize in (False, True):
                    _compare_species_table(
                        xml,
                        atomize=atomize,
                        label=f"curated_full/{rec['id']}/atomize={atomize}",
                    )
    finally:
        logger.setQuietMode(False)


# ---------------------------------------------------------------------------
# Stage 2 Differential Tests: rulify
# ---------------------------------------------------------------------------


def _pattern(
    molecule_name: str,
    component_name: Optional[str] = None,
    component_idx: str = "",
    state: str = "",
) -> Species:
    species = Species()
    molecule = Molecule(molecule_name)
    if component_name is not None:
        component = Component(component_name, component_idx)
        if state:
            component.active_state = state
            component.states.append(state)
        molecule.components.append(component)
    species.molecules.append(molecule)
    return species


def _state_rule(
    label: str,
    molecule_name: str = "A",
    component_name: str = "b",
    component_idx: str = "b_site",
    from_state: str = "U",
    to_state: str = "P",
    context_state: Optional[str] = None,
    rates: tuple[str, ...] = (),
) -> Rule:
    rule = Rule(label)
    rule.add_reactant(
        _pattern(molecule_name, component_name, component_idx, from_state)
    )
    rule.add_product(_pattern(molecule_name, component_name, component_idx, to_state))
    if context_state is not None:
        rule.add_reactant(_pattern("Ctx", "site", "ctx", context_state))
        rule.add_product(_pattern("Ctx", "site", "ctx", context_state))
    for rate in rates:
        rule.add_rate(rate)
    action = Action()
    action.set_action("StateChange", component_idx)
    rule.add_action_list([action])
    return rule


def _make_bngl_rule(
    label: str,
    reactants: list[str],
    products: list[str],
    rates: list[str],
    actions: list[tuple[str, str, str]],
    *,
    bidirectional: bool = False,
) -> Rule:
    rule = Rule(label)
    for r in reactants:
        rule.add_reactant(read_from_string(r))
    for p in products:
        rule.add_product(read_from_string(p))
    for rt in rates:
        rule.add_rate(rt)
    rule.bidirectional = bidirectional
    for act, s1, s2 in actions:
        a = Action()
        a.set_action(act, s1, s2)
        rule.actions.append(a)
    return rule


def _rule_to_structured_dict(rule: Rule) -> dict[str, Any]:
    def _species_dict(sp: Species) -> dict[str, Any]:
        return {
            "molecules": [
                {
                    "name": mol.name,
                    "idx": mol.idx,
                    "compartment": mol.compartment,
                    "components": [
                        {
                            "name": comp.name,
                            "idx": comp.idx,
                            "active_state": comp.active_state,
                            "states": list(comp.states),
                            "bonds": [str(b) for b in comp.bonds],
                        }
                        for comp in mol.components
                    ],
                }
                for mol in sp.molecules
            ]
        }

    return {
        "label": rule.label,
        "reactants": [_species_dict(r) for r in rule.reactants],
        "products": [_species_dict(p) for p in rule.products],
        "rates": list(rule.rates),
        "bidirectional": bool(rule.bidirectional),
        "actions": [
            {"action": a.action, "site1": a.site1, "site2": a.site2}
            for a in rule.actions
        ],
    }


def _py_rulify(
    rules: list[Rule], molecule_name: str = "", component_name: str = ""
) -> dict[str, Any]:
    grouped = group_by_reaction_center(rules)
    redundant = find_redundant_rules(rules)
    collapsed = collapse_redundant_rules(rules)
    std = (
        build_state_transition_diagram(rules, molecule_name, component_name)
        if molecule_name and component_name
        else None
    )
    params = sorted(extract_parameters(rules))
    return {
        "rules": [str(r) for r in rules],
        "collapsed_rules": [str(r) for r in collapsed],
        "input_count": len(rules),
        "output_count": len(collapsed),
        "reaction_center_groups": {k: [str(r) for r in v] for k, v in grouped.items()},
        "redundant_rules": {k: [str(r) for r in v] for k, v in redundant.items()},
        "state_transition_diagram": (
            {
                "states": sorted(std.states),
                "initial_state": std.initial_state,
                "transitions": [
                    {
                        "from_state": t.from_state,
                        "to_state": t.to_state,
                        "molecule": t.molecule,
                        "component": t.component,
                        "rate": t.rate,
                        "rule": str(t.rule),
                    }
                    for t in std.transitions
                ],
            }
            if std is not None
            else {"states": [], "initial_state": "0", "transitions": []}
        ),
        "parameters": params,
    }


def _normalize_cpp_rulify(cpp_res: Any) -> dict[str, Any]:
    std = _get_field(cpp_res, "state_transition_diagram", {}) or {}
    return {
        "rules": [str(r) for r in (_get_field(cpp_res, "rules", []) or [])],
        "collapsed_rules": [
            str(r) for r in (_get_field(cpp_res, "collapsed_rules", []) or [])
        ],
        "input_count": int(_get_field(cpp_res, "input_count", 0)),
        "output_count": int(_get_field(cpp_res, "output_count", 0)),
        "reaction_center_groups": {
            str(k): [str(r) for r in v]
            for k, v in (
                _get_field(cpp_res, "reaction_center_groups", {}) or {}
            ).items()
        },
        "redundant_rules": {
            str(k): [str(r) for r in v]
            for k, v in (_get_field(cpp_res, "redundant_rules", {}) or {}).items()
        },
        "state_transition_diagram": {
            "states": sorted(str(s) for s in (_get_field(std, "states", []) or [])),
            "initial_state": str(_get_field(std, "initial_state", "0")),
            "transitions": [
                {
                    "from_state": str(_get_field(t, "from_state", "")),
                    "to_state": str(_get_field(t, "to_state", "")),
                    "molecule": str(_get_field(t, "molecule", "")),
                    "component": str(_get_field(t, "component", "")),
                    "rate": str(_get_field(t, "rate", "")),
                    "rule": str(_get_field(t, "rule", "")),
                }
                for t in (_get_field(std, "transitions", []) or [])
            ],
        },
        "parameters": sorted(
            str(p) for p in (_get_field(cpp_res, "parameters", []) or [])
        ),
    }


def _rulify_bngl_string_cases() -> list[tuple[str, list[Rule], str, str]]:
    """Cases representable directly as BNGL rule strings (component.idx == component.name)."""
    return [
        (
            "state_transition_and_params",
            [
                _make_bngl_rule(
                    "r1",
                    ["A(b~U)"],
                    ["A(b~P)"],
                    ["k1 * A + exp(B) + log(C)"],
                    [("StateChange", "b", "")],
                ),
                _make_bngl_rule(
                    "r2",
                    ["A(b~P)"],
                    ["A(b~0)"],
                    ["k2"],
                    [("StateChange", "b", "")],
                ),
            ],
            "A",
            "b",
        ),
        (
            "deterministic_fallback_without_0_or_U",
            [
                _make_bngl_rule(
                    "ordered_fallback",
                    ["A(b~B)"],
                    ["A(b~A)"],
                    ["1"],
                    [("StateChange", "b", "")],
                )
            ],
            "A",
            "b",
        ),
        (
            "redundant_same_context_collapse",
            [
                _make_bngl_rule(
                    "first",
                    ["A(b~U)", "Ctx(site~same)"],
                    ["A(b~P)", "Ctx(site~same)"],
                    ["k1"],
                    [("StateChange", "b", "")],
                ),
                _make_bngl_rule(
                    "second",
                    ["A(b~U)", "Ctx(site~same)"],
                    ["A(b~P)", "Ctx(site~same)"],
                    ["k1"],
                    [("StateChange", "b", "")],
                ),
            ],
            "A",
            "b",
        ),
        (
            "bystander_site_generalization",
            [
                _make_bngl_rule(
                    "r1",
                    ["A(b~0,c~X)"],
                    ["A(b~P,c~X)"],
                    ["k1"],
                    [("StateChange", "b", "")],
                ),
                _make_bngl_rule(
                    "r2",
                    ["A(b~0,c~Y)"],
                    ["A(b~P,c~Y)"],
                    ["k1"],
                    [("StateChange", "b", "")],
                ),
            ],
            "A",
            "b",
        ),
        (
            "different_contexts_not_redundant",
            [
                _make_bngl_rule(
                    "first",
                    ["A(b~U)", "Ctx(site~StateA)"],
                    ["A(b~P)", "Ctx(site~StateA)"],
                    ["k1"],
                    [("StateChange", "b", "")],
                ),
                _make_bngl_rule(
                    "second",
                    ["A(b~U)", "Ctx(site~StateB)"],
                    ["A(b~P)", "Ctx(site~StateB)"],
                    ["k1"],
                    [("StateChange", "b", "")],
                ),
            ],
            "A",
            "b",
        ),
        (
            "mixed_state_change_and_binding",
            [
                _make_bngl_rule(
                    "phos",
                    ["A(b~U)"],
                    ["A(b~P)"],
                    ["kcat"],
                    [("StateChange", "b", "")],
                ),
                _make_bngl_rule(
                    "bind",
                    ["A(x)", "B(y)"],
                    ["A(x!1).B(y!1)"],
                    ["kon"],
                    [("AddBond", "x", "y")],
                ),
            ],
            "A",
            "b",
        ),
    ]


def _rulify_structured_cases() -> list[tuple[str, list[Rule], str, str]]:
    """Cases with explicit Action/Component.idx matching test_modern_atomizer_rulifier.py."""
    first = _state_rule("first")
    second = _state_rule("second")
    different = _state_rule("different")
    different.actions[0].set_action("AddBond", "b_site", "other_site")

    default_rate = _state_rule("default-rate")
    ctx_same_1 = _state_rule("first", context_state="same")
    ctx_same_2 = _state_rule("second", context_state="same")
    ctx_a = _state_rule("first", context_state="StateA")
    ctx_b = _state_rule("second", context_state="StateB")

    return [
        ("group_center_separates_action", [first, second, different], "A", "b"),
        ("default_rate_fallback", [default_rate], "A", "b"),
        ("redundant_ctx_same", [ctx_same_1, ctx_same_2], "A", "b"),
        ("non_redundant_ctx_diff", [ctx_a, ctx_b], "A", "b"),
    ]


@pytest.mark.parametrize(
    ("case_id", "rules", "molecule_name", "component_name"),
    _rulify_bngl_string_cases(),
    ids=[c[0] for c in _rulify_bngl_string_cases()],
)
def test_stage2_diff_rulify_bngl_strings(
    case_id: str, rules: list[Rule], molecule_name: str, component_name: str
) -> None:
    cpp_rulify = _require_cpp_rulify()
    rules_bngl = [str(r) for r in rules]
    py_out = _py_rulify(rules, molecule_name, component_name)
    cpp_raw = cpp_rulify(
        rules_bngl, molecule_name=molecule_name, component_name=component_name
    )
    cpp_out = _normalize_cpp_rulify(cpp_raw)
    assert cpp_out == py_out, f"[{case_id}] rulify(rules_bngl) mismatch"


@pytest.mark.parametrize(
    ("case_id", "rules", "molecule_name", "component_name"),
    _rulify_structured_cases(),
    ids=[c[0] for c in _rulify_structured_cases()],
)
def test_stage2_diff_rulify_structured_rules(
    case_id: str, rules: list[Rule], molecule_name: str, component_name: str
) -> None:
    cpp_rulify = _require_cpp_rulify()
    structured = [_rule_to_structured_dict(r) for r in rules]
    py_out = _py_rulify(rules, molecule_name, component_name)
    cpp_raw = cpp_rulify(
        structured, molecule_name=molecule_name, component_name=component_name
    )
    cpp_out = _normalize_cpp_rulify(cpp_raw)
    assert cpp_out == py_out, f"[{case_id}] rulify(structured) mismatch"


# ---------------------------------------------------------------------------
# Stage 2 Differential Tests: convert_bng_xml_to_bngl
# ---------------------------------------------------------------------------


def _bng_xml_inline_cases() -> list[tuple[str, str]]:
    return [
        (
            "mm_scaling_with_NA",
            """<?xml version="1.0"?>
<sbml><model id="bng_xml_diagnostics">
  <ListOfParameters><Parameter id="NA" value="6.02e23"/></ListOfParameters>
  <ListOfReactionRules>
    <ReactionRule id="r">
      <ListOfReactantPatterns><ReactantPattern>
        <ListOfMolecules><Molecule name="A" compartment="cell">
          <ListOfComponents><Component name="x"/></ListOfComponents>
        </Molecule></ListOfMolecules>
      </ReactantPattern></ListOfReactantPatterns>
      <ListOfProductPatterns><ProductPattern>
        <ListOfMolecules><Molecule name="B" compartment="cell"/></ListOfMolecules>
      </ProductPattern></ListOfProductPatterns>
      <RateLaw type="MM"><ListOfRateConstants>
        <RateConstant value="vmax"/><RateConstant value="km"/>
      </ListOfRateConstants></RateLaw>
    </ReactionRule>
  </ListOfReactionRules>
</model></sbml>""",
        ),
        (
            "function_expression_precedence",
            """<?xml version="1.0"?>
<sbml><model id="bng_xml_function_precedence">
  <ListOfFunctions><Function id="rate">
    <math>math_expression</math>
    <Expression>source_expression</Expression>
  </Function></ListOfFunctions>
</model></sbml>""",
        ),
        (
            "first_compartmented_reactant_scaling",
            """<?xml version="1.0"?>
<sbml><model id="bng_xml_reactant_compartment">
  <ListOfParameters><Parameter id="NA" value="6.02e23"/></ListOfParameters>
  <ListOfReactionRules><ReactionRule id="r">
    <ListOfReactantPatterns><ReactantPattern>
      <ListOfMolecules>
        <Molecule name="A"><ListOfComponents><Component name="x"/></ListOfComponents></Molecule>
        <Molecule name="B" compartment="cell"><ListOfComponents><Component name="y"/></ListOfComponents></Molecule>
      </ListOfMolecules>
    </ReactantPattern></ListOfReactantPatterns>
    <ListOfProductPatterns><ProductPattern>
      <ListOfMolecules><Molecule name="C" compartment="cell"/></ListOfMolecules>
    </ProductPattern></ListOfProductPatterns>
    <RateLaw type="MM"><ListOfRateConstants>
      <RateConstant value="vmax"/><RateConstant value="km"/>
    </ListOfRateConstants></RateLaw>
  </ReactionRule></ListOfReactionRules>
</model></sbml>""",
        ),
        (
            "wildcard_bonds_and_observables",
            """<?xml version="1.0"?>
<sbml><model id="wildcards">
  <ListOfMoleculeTypes>
    <MoleculeType id="A"><ListOfComponentTypes>
      <ComponentType id="b"/>
      <ComponentType id="p"><ListOfAllowedStates><AllowedState id="0"/><AllowedState id="P"/></ListOfAllowedStates></ComponentType>
    </ListOfComponentTypes></MoleculeType>
  </ListOfMoleculeTypes>
  <ListOfObservables>
    <Observable id="O1" name="BoundA" type="Molecules">
      <Pattern><ListOfMolecules><Molecule name="A"><ListOfComponents>
        <Component name="b" numberOfBonds="+"/>
        <Component name="p" state="P" numberOfBonds="?"/>
      </ListOfComponents></Molecule></ListOfMolecules></Pattern>
    </Observable>
  </ListOfObservables>
</model></sbml>""",
        ),
    ]


@pytest.mark.parametrize(
    "xml_path",
    [p for p in BNG_XML_FIXTURES if p.is_file()],
    ids=lambda p: p.name,
)
def test_stage2_diff_convert_bng_xml_fixtures(xml_path: Path) -> None:
    cpp_convert = _require_cpp_convert_bng_xml()
    xml = xml_path.read_text(encoding="utf-8")
    py_bngl = convert_bng_xml_to_bngl(xml)
    cpp_bngl = cpp_convert(xml)
    assert cpp_bngl == py_bngl, f"BNG-XML conversion mismatch for {xml_path.name}"


@pytest.mark.parametrize(
    ("case_id", "xml"),
    _bng_xml_inline_cases(),
    ids=[c[0] for c in _bng_xml_inline_cases()],
)
def test_stage2_diff_convert_bng_xml_inline_cases(case_id: str, xml: str) -> None:
    cpp_convert = _require_cpp_convert_bng_xml()
    py_bngl = convert_bng_xml_to_bngl(xml)
    cpp_bngl = cpp_convert(xml)
    assert cpp_bngl == py_bngl, f"BNG-XML conversion mismatch for {case_id}"


def test_stage2_diff_convert_bng_xml_missing_model_error() -> None:
    xml = '<?xml version="1.0"?><sbml><other/></sbml>'
    with pytest.raises(ValueError, match="No <model>"):
        convert_bng_xml_to_bngl(xml)

    cpp_convert = _require_cpp_convert_bng_xml()
    with pytest.raises(Exception):
        cpp_convert(xml)


# ---------------------------------------------------------------------------
# Python baseline sanity tests (always run even before C++ Stage 2 lands)
# ---------------------------------------------------------------------------


def test_stage2_python_baseline_ground_truth_and_structural_cases() -> None:
    for gt in GROUND_TRUTH_MODELS:
        for atomize in (False, True):
            out = _py_atomize_species_table(gt.sbml, atomize=atomize)
            assert out["sct"]["sorted_species"], (gt.name, atomize)
            assert len(out["seed_species"]) == len(out["sct"]["entries"])
            if atomize:
                assert out["structural_inference"]["summary"]["species_total"] == len(
                    out["sct"]["entries"]
                )

    for case_id, sbml_xml in _STRUCTURAL_EDGE_CASES:
        for atomize in (False, True):
            out = _py_atomize_species_table(sbml_xml, atomize=atomize)
            assert out["molecule_types"], (case_id, atomize)


def test_stage2_python_baseline_vendored_biomodels_and_curated_sample() -> None:
    biomodels = _vendored_biomodels()
    if BIOMODELS_DIR.is_dir():
        assert (
            len(biomodels) == 25
        ), f"Expected 25 vendored BioModels, found {len(biomodels)}"

    logger.setQuietMode(True)
    try:
        for p in biomodels:
            xml = p.read_text(encoding="utf-8")
            for atomize in (False, True):
                out = _py_atomize_species_table(xml, atomize=atomize, source_path=p)
                assert len(out["sct"]["entries"]) == len(out["sct"]["sorted_species"])

        sample = _curated_biomodels_sample(count=50, max_bytes=300_000)
        assert len(sample) == 50
        with tarfile.open(CURATED_BUNDLE_TARBALL, "r:gz") as tf:
            members = {m.name: m for m in tf.getmembers()}
            for rec in sample:
                payload = tf.extractfile(members[rec["payload_path"]])
                assert payload is not None
                xml = payload.read().decode("utf-8", errors="replace")
                try:
                    for atomize in (False, True):
                        _py_atomize_species_table(xml, atomize=atomize)
                except ValueError:
                    # Expected for unsupported model classes such as SBML qual.
                    pass
    finally:
        logger.setQuietMode(False)


def test_stage2_python_baseline_rulifier_and_bng_xml() -> None:
    for case_id, rules, mol_name, comp_name in (
        _rulify_bngl_string_cases() + _rulify_structured_cases()
    ):
        out = _py_rulify(rules, mol_name, comp_name)
        assert out["input_count"] == len(rules), case_id
        assert out["output_count"] == len(out["collapsed_rules"]), case_id

    for xml_path in BNG_XML_FIXTURES:
        if xml_path.is_file():
            bngl = convert_bng_xml_to_bngl(xml_path.read_text(encoding="utf-8"))
            assert bngl, xml_path.name

    for case_id, xml in _bng_xml_inline_cases():
        bngl = convert_bng_xml_to_bngl(xml)
        assert bngl, case_id

"""Stage 5 differential tests: Python modern.Atomizer vs C++ _bionetgen_cpp.atomize_sbml.

Compares the Python reference Stage 5 pipelines (``Atomizer.atomize`` +
``modern.multi`` + ``modern.arrays`` + ``modern.fast_reactions`` +
``modern.parser``/``writer``) against ``_bionetgen_cpp.atomize_sbml(sbml_xml, options)``
across four domains:

1. **SBML L3 Multi** (``multi``):
   - Nested ``speciesType`` hierarchies (>2 levels), ``bindingSiteSpeciesType``,
     ``speciesFeatureType`` (``occur=1`` & ``occur>1``), ``possibleSpeciesFeatureValue``
     (including ``multi:numericValue``), ``compartmentType`` & locally scoped /
     nested ``compartmentReference``, ``speciesTypeComponentIndex``,
     ``inSpeciesTypeBond``, ``outwardBindingSite``,
     ``speciesTypeComponentMapInProduct``, ``subListOfSpeciesFeatures``
     (``and``, ``or``, ``not``), ``multi:intraSpeciesReaction``, MathML
     ``representationType="sum"|"numericValue"``, ``multi:speciesReference``
     sub-compartment observables & dynamic feature counts, fail-closed
     diagnostics, plus ``test_write_sbml_multi_sbml_sbmlmulti.xml`` and any
     Multi cases discovered in SSTS / curated BioModels.
2. **SBML L3 Arrays** (``arrays``):
   - 1D & 2D ``listOfDimensions`` / ``listOfIndices``, ``vector`` / ``selector`` /
     ``csymbol`` selector, bounded & vector ``sum`` / ``product``, ``piecewise``
     indices, arrayed events/rules/reactions/localParameters/speciesReferences,
     zero-size dimensions, unused package info warning, and fail-closed
     diagnostics including ``MAX_FLATTENED_ELEMENTS``.
3. **Fast Reactions QSSA** (``fast_reactions``):
   - Irreversible depletion, negative product-proportional completion,
     multi-species rate, non-unity stoichiometry, conversion factors,
     algebraic-rule-fixed constants, reversible linear balance, bimolecular
     association/dissociation/exchange equilibria, homodimer equilibrium,
     coupled reversible linear chains, delay history, time-varying rules/events,
     level-dependent diagnostics, and fail-closed refusals.
   - All 35 SSTS ``fast="true"`` semantic cases in ``/tmp/sbml-test-suite``
     with numerical ODE parity verification against ``-results.csv``, plus
     fast-reaction BioModels from ``curated-biomodels-source-bundle.json``.
4. **FBC Guard** (``fbc``):
   - Inline fractional-stoichiometry FBC guard from ``test_atomizer_fbc_guard.py``,
     SSTS FBC cases ``01191``, ``01195``, ``01628``, and curated FBC BioModels,
     verifying ``unsupported_packages == ["fbc"]``, ``has_lossy_warnings is True``,
     and fractional stoichiometry guard omission + diagnostic.

C++ Stage 5 differential tests gate cleanly on
``caps = _bionetgen_cpp.atomizer_capabilities()`` (checking ``caps.get("multi")``,
``caps.get("arrays")``, ``caps.get("fast_reactions")``), skipping cleanly until
Stage 5 enables them while the Python baseline tests always run.
"""

from __future__ import annotations

import json
import os
import tarfile
from collections.abc import Mapping
from pathlib import Path
from typing import Any, Optional

import pytest

from bionetgen import _bionetgen_cpp
from bionetgen.atomizer.modern import Atomizer, SBMLParser
from bionetgen.atomizer.modern.helpers import logger
from bionetgen.sbml import _native_algebraic_rules
from scripts.ci.validate_sbml_test_suite import (
    OfficialReferenceUnsupported,
    _case_files,
    _compare_case_to_reference,
    _event_translation_limitations,
    _read_reference_case,
)

TESTS_PYTHON_DIR = Path(__file__).resolve().parent
REPO_ROOT = TESTS_PYTHON_DIR.parents[1]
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
MULTI_VALIDATION_FIXTURE = (
    REPO_ROOT
    / "tests"
    / "validation"
    / "Validate"
    / "test_write_sbml_multi_sbml_sbmlmulti.xml"
)
SSTS_DIR = Path(os.environ.get("BNG3_SSTS_DIR", "/tmp/sbml-test-suite"))

CORE_L3V1_NS = "http://www.sbml.org/sbml/level3/version1/core"
CORE_L3V2_NS = "http://www.sbml.org/sbml/level3/version2/core"
MATHML_NS = "http://www.w3.org/1998/Math/MathML"
MULTI_NS = "http://www.sbml.org/sbml/level3/version1/multi/version1"
ARRAYS_NS = "http://www.sbml.org/sbml/level3/version1/arrays/version1"
FBC_NS = "http://www.sbml.org/sbml/level3/version1/fbc/version1"
TIME_CSYMBOL = (
    '<csymbol encoding="text" '
    'definitionURL="http://www.sbml.org/sbml/symbols/time">time</csymbol>'
)


# ---------------------------------------------------------------------------
# C++ Stage 5 capability gate & canonicalization helpers
# ---------------------------------------------------------------------------


def _get_field(obj: Any, name: str, default: Any = None) -> Any:
    if isinstance(obj, Mapping):
        return obj.get(name, default)
    return getattr(obj, name, default)


def _require_cpp_stage5(feature: str):
    """Gate C++ Stage 5 differential tests via ``atomizer_capabilities()``."""
    fn = getattr(_bionetgen_cpp, "atomize_sbml", None)
    if fn is None:
        raise AssertionError(
            "_bionetgen_cpp.atomize_sbml is not yet compiled in _bionetgen_cpp"
        )
    caps_fn = getattr(_bionetgen_cpp, "atomizer_capabilities", None)
    if caps_fn is None:
        raise AssertionError(
            f"_bionetgen_cpp.atomizer_capabilities is not yet exposed "
            f"(needed for Stage 5 {feature!r})"
        )
    caps = caps_fn()
    if feature == "fbc":
        ready = bool(
            _get_field(caps, "fbc", False)
            or _get_field(caps, "fast_reactions", False)
            or _get_field(caps, "multi", False)
            or _get_field(caps, "arrays", False)
        )
        if not ready:
            raise AssertionError(
                "_bionetgen_cpp.atomizer_capabilities() has no Stage 5 feature enabled "
                "(skipping FBC guard diff until Stage 5 lands)"
            )
    elif not bool(_get_field(caps, feature, False)):
        raise AssertionError(
            f"_bionetgen_cpp.atomizer_capabilities()[{feature!r}] is False "
            f"(C++ Stage 5 {feature} not yet enabled)"
        )
    return fn


def _normalize_pair_map(raw: Any) -> dict[str, str]:
    if raw is None:
        return {}
    if isinstance(raw, Mapping):
        return {str(k): str(v) for k, v in raw.items()}
    return {str(item[0]): str(item[1]) for item in raw}


def _normalize_pair_list(raw: Any) -> list[tuple[str, str]]:
    if not raw:
        return []
    return [(str(item[0]), str(item[1])) for item in raw]


def _normalize_import_warnings(raw: Any) -> list[dict[str, Any]]:
    if not raw:
        return []
    out: list[dict[str, Any]] = []
    for item in raw:
        out.append(
            {
                "category": str(_get_field(item, "category", "import")),
                "message": str(_get_field(item, "message", "")),
                "count": int(_get_field(item, "count", 1)),
                "severity": str(_get_field(item, "severity", "info")),
            }
        )
    return out


def _extract_unsupported_packages(warnings: list[dict[str, Any]]) -> list[str]:
    seen: list[str] = []
    for warning in warnings:
        category = str(warning.get("category", ""))
        severity = str(warning.get("severity", "")).lower()
        if category.startswith("package:") and severity == "dropped":
            pkg = category.split(":", 1)[1].strip().lower()
            if pkg and pkg not in seen:
                seen.append(pkg)
    return sorted(seen)


def _extract_multi_model_summary(model: Any) -> Optional[dict[str, Any]]:
    if model is None:
        return None
    sref_obs_raw = _get_field(model, "multi_species_ref_observables", {}) or {}
    sref_obs = {
        (str(k[0]), str(k[1])): (str(v[0]), str(v[1])) for k, v in sref_obs_raw.items()
    }
    comp_refs_raw = _get_field(model, "multi_compartment_references", {}) or {}
    comp_refs = {
        str(k): {str(ik): str(iv) for ik, iv in (v or {}).items()}
        for k, v in comp_refs_raw.items()
    }
    placements_raw = _get_field(model, "multi_binding_site_placements", {}) or {}
    placements = {
        str(k): {
            str(ik): (dict(iv) if isinstance(iv, Mapping) else str(iv))
            for ik, iv in (v or {}).items()
        }
        for k, v in placements_raw.items()
    }
    variants_raw = _get_field(model, "multi_species_pattern_variants", {}) or {}
    variants = {str(k): [str(x) for x in (v or [])] for k, v in variants_raw.items()}
    return {
        "multi_molecule_types": [
            str(x) for x in (_get_field(model, "multi_molecule_types", []) or [])
        ],
        "multi_complex_patterns": [
            str(x) for x in (_get_field(model, "multi_complex_patterns", []) or [])
        ],
        "multi_seed_patterns": [
            str(x) for x in (_get_field(model, "multi_seed_patterns", []) or [])
        ],
        "multi_species_patterns": _normalize_pair_map(
            _get_field(model, "multi_species_patterns", {})
        ),
        "multi_species_pattern_variants": variants,
        "multi_abstract_species_ids": sorted(
            str(x) for x in (_get_field(model, "multi_abstract_species_ids", ()) or ())
        ),
        "multi_type_patterns": _normalize_pair_map(
            _get_field(model, "multi_type_patterns", {})
        ),
        "multi_compartment_references": comp_refs,
        "multi_binding_site_placements": placements,
        "multi_numeric_values": _normalize_pair_map(
            _get_field(model, "multi_numeric_values", {})
        ),
        "multi_species_ref_observables": sref_obs,
        "multi_executable": bool(_get_field(model, "multi_executable", False)),
    }


def _py_atomize_sbml(
    sbml_xml: str,
    *,
    options: Optional[dict[str, Any]] = None,
    source_path: Optional[Path] = None,
) -> dict[str, Any]:
    opts = dict(options or {})
    native_dae = bool(opts.get("native_dae_runtime", False))
    atomizer = Atomizer(
        use_id=bool(opts.get("use_id", False)),
        annotation=bool(opts.get("annotation", False)),
        atomize=bool(opts.get("atomize", False)),
        quiet_mode=bool(opts.get("quiet_mode", True)),
        actions=str(opts.get("actions", "") or ""),
        t_end=opts.get("t_end", 10.0),
        n_steps=opts.get("n_steps", 100),
        replace_loc_params=bool(opts.get("replace_loc_params", True)),
        native_dae_runtime=native_dae,
    )
    if "naming_conventions" in opts and opts["naming_conventions"] is not None:
        atomizer.set_options({"naming_conventions": opts["naming_conventions"]})
    res = atomizer.atomize(sbml_xml, source_path=source_path)
    model = atomizer.get_model()

    import_warnings = (
        _normalize_import_warnings(getattr(model, "import_warnings", None))
        if model is not None
        else []
    )
    has_lossy = any(
        w["severity"].lower() in {"dropped", "approximated"} for w in import_warnings
    )
    unsupported_packages = _extract_unsupported_packages(import_warnings)

    algebraic_rules: list[tuple[str, str]] = []
    if (
        native_dae
        and model is not None
        and any(r.type == "algebraic" for r in model.rules)
    ):
        try:
            algebraic_rules = _normalize_pair_list(_native_algebraic_rules(model))
        except Exception:
            algebraic_rules = []

    fast_eq_rules = (
        _normalize_pair_list(getattr(model, "fast_equilibrium_rules", None))
        if model is not None
        else []
    )

    return {
        "success": bool(res.success),
        "bngl": str(res.bngl or ""),
        "error": str(res.error or ""),
        "observable_map": _normalize_pair_map(res.observable_map),
        "reaction_rate_functions": _normalize_pair_map(res.reaction_rate_functions),
        "import_warnings": import_warnings,
        "has_lossy_warnings": has_lossy,
        "unsupported_packages": unsupported_packages,
        "requires_ida": bool(algebraic_rules or fast_eq_rules),
        "algebraic_rules": algebraic_rules,
        "fast_equilibrium_rules": fast_eq_rules,
        "has_events": bool(model is not None and getattr(model, "events", None)),
        "multi_model": _extract_multi_model_summary(model),
    }


def _normalize_cpp_atomize_result(raw: Any) -> dict[str, Any]:
    import_warnings = _normalize_import_warnings(_get_field(raw, "import_warnings", []))
    unsupported_raw = _get_field(raw, "unsupported_packages", []) or []
    unsupported_packages = sorted(str(pkg).lower() for pkg in unsupported_raw)
    return {
        "success": bool(_get_field(raw, "success", False)),
        "bngl": str(_get_field(raw, "bngl", "") or ""),
        "error": str(_get_field(raw, "error", "") or ""),
        "observable_map": _normalize_pair_map(_get_field(raw, "observable_map", {})),
        "reaction_rate_functions": _normalize_pair_map(
            _get_field(raw, "reaction_rate_functions", {})
        ),
        "import_warnings": import_warnings,
        "has_lossy_warnings": bool(_get_field(raw, "has_lossy_warnings", False)),
        "unsupported_packages": unsupported_packages,
        "requires_ida": bool(_get_field(raw, "requires_ida", False)),
        "algebraic_rules": _normalize_pair_list(_get_field(raw, "algebraic_rules", [])),
        "fast_equilibrium_rules": _normalize_pair_list(
            _get_field(raw, "fast_equilibrium_rules", [])
        ),
        "has_events": bool(_get_field(raw, "has_events", False)),
        "multi_model": _extract_multi_model_summary(_get_field(raw, "model", None)),
    }


def _call_cpp_atomize_sbml(
    cpp_fn: Any,
    sbml_xml: str,
    *,
    options: Optional[dict[str, Any]] = None,
    source_path: Optional[Path] = None,
) -> Any:
    call_opts = dict(options or {})
    if source_path is not None and "source_path" not in call_opts:
        call_opts["source_path"] = str(source_path)
    if call_opts:
        return cpp_fn(sbml_xml, call_opts)
    return cpp_fn(sbml_xml)


def _assert_stage5_results_equal(
    py_res: dict[str, Any],
    cpp_res: dict[str, Any],
    *,
    label: str,
    check_multi_model: bool = False,
) -> None:
    assert cpp_res["success"] == py_res["success"], (
        f"[{label}] success mismatch: py={py_res['success']} ({py_res['error']}), "
        f"cpp={cpp_res['success']} ({cpp_res['error']})"
    )
    if py_res["success"]:
        assert cpp_res["bngl"] == py_res["bngl"], f"[{label}] bngl mismatch"
        assert (
            cpp_res["observable_map"] == py_res["observable_map"]
        ), f"[{label}] observable_map mismatch"
        assert (
            cpp_res["reaction_rate_functions"] == py_res["reaction_rate_functions"]
        ), f"[{label}] reaction_rate_functions mismatch"
        assert (
            cpp_res["algebraic_rules"] == py_res["algebraic_rules"]
        ), f"[{label}] algebraic_rules mismatch"
        assert (
            cpp_res["fast_equilibrium_rules"] == py_res["fast_equilibrium_rules"]
        ), f"[{label}] fast_equilibrium_rules mismatch"
        assert (
            cpp_res["import_warnings"] == py_res["import_warnings"]
        ), f"[{label}] import_warnings mismatch"
        assert (
            cpp_res["has_lossy_warnings"] == py_res["has_lossy_warnings"]
        ), f"[{label}] has_lossy_warnings mismatch"
        assert (
            cpp_res["unsupported_packages"] == py_res["unsupported_packages"]
        ), f"[{label}] unsupported_packages mismatch"
        assert (
            cpp_res["requires_ida"] == py_res["requires_ida"]
        ), f"[{label}] requires_ida mismatch"
        assert (
            cpp_res["has_events"] == py_res["has_events"]
        ), f"[{label}] has_events mismatch"
    else:
        assert cpp_res["error"], f"[{label}] failed C++ call produced empty error"

    if check_multi_model and py_res["multi_model"] is not None:
        assert (
            cpp_res["multi_model"] is not None
        ), f"[{label}] C++ result missing model dict for Multi verification"
        for key in (
            "multi_molecule_types",
            "multi_complex_patterns",
            "multi_seed_patterns",
            "multi_species_patterns",
            "multi_species_pattern_variants",
            "multi_abstract_species_ids",
            "multi_type_patterns",
            "multi_compartment_references",
            "multi_numeric_values",
            "multi_species_ref_observables",
            "multi_executable",
        ):
            assert (
                cpp_res["multi_model"][key] == py_res["multi_model"][key]
            ), f"[{label}] model.{key} mismatch"


def _compare_stage5_case(
    sbml_xml: str,
    *,
    feature: str,
    options: Optional[dict[str, Any]] = None,
    source_path: Optional[Path] = None,
    label: str = "",
    check_multi_model: bool = False,
) -> tuple[dict[str, Any], dict[str, Any]]:
    cpp_fn = _require_cpp_stage5(feature)
    py_res = _py_atomize_sbml(sbml_xml, options=options, source_path=source_path)
    cpp_raw = _call_cpp_atomize_sbml(
        cpp_fn, sbml_xml, options=options, source_path=source_path
    )
    cpp_res = _normalize_cpp_atomize_result(cpp_raw)
    _assert_stage5_results_equal(
        py_res, cpp_res, label=label, check_multi_model=check_multi_model
    )
    return py_res, cpp_res


# ---------------------------------------------------------------------------
# XML wrapping helpers
# ---------------------------------------------------------------------------


def _math(body: str) -> str:
    return f'<math xmlns="{MATHML_NS}">{body}</math>'


def _multi_doc(
    body: str,
    *,
    model_id: str = "multi_case",
    required: Optional[str] = "true",
    ns: str = MULTI_NS,
) -> str:
    req_attr = f' multi:required="{required}"' if required is not None else ""
    return (
        f'<?xml version="1.0" encoding="UTF-8"?>\n'
        f'<sbml xmlns="{CORE_L3V1_NS}" xmlns:multi="{ns}" '
        f'level="3" version="1"{req_attr}>\n'
        f'  <model id="{model_id}">\n{body}\n  </model>\n</sbml>'
    )


def _arrays_doc(
    body: str,
    *,
    arrays_decl: bool = True,
    arrays_version: int = 1,
    model_id: str = "arrays_case",
) -> str:
    decl = (
        f' xmlns:arrays="http://www.sbml.org/sbml/level3/version1/arrays/version{arrays_version}"'
        ' arrays:required="true"'
        if arrays_decl
        else ""
    )
    return (
        f'<?xml version="1.0" encoding="UTF-8"?>\n'
        f'<sbml xmlns="{CORE_L3V1_NS}"{decl} level="3" version="1">\n'
        f'  <model id="{model_id}">\n{body}\n  </model>\n</sbml>\n'
    )


def _fast_doc(
    body: str,
    *,
    level: int = 3,
    version: int = 1,
    model_id: str = "fast_case",
    conversion_factor: str = "",
) -> str:
    ns = (
        f"http://www.sbml.org/sbml/level{level}/version{version}/core"
        if level == 3
        else f"http://www.sbml.org/sbml/level2/version{version}"
    )
    cf = f' conversionFactor="{conversion_factor}"' if conversion_factor else ""
    time_attr = ' timeUnits="second"' if level == 3 else ""
    return (
        f'<?xml version="1.0" encoding="UTF-8"?>\n'
        f'<sbml xmlns="{ns}" level="{level}" version="{version}">\n'
        f'  <model id="{model_id}"{time_attr}{cf}>\n{body}\n  </model>\n</sbml>'
    )


# ---------------------------------------------------------------------------
# 1. SBML L3 Multi Cases
# ---------------------------------------------------------------------------


def _multi_cases() -> list[tuple[str, str, dict[str, Any]]]:
    """Representative SBML L3 Multi v1 cases (executable & fail-closed)."""
    cases: list[tuple[str, str, dict[str, Any]]] = []

    # 1. >2-level nested speciesType hierarchy with chained componentIndexes,
    #    inSpeciesTypeBonds, and speciesTypeComponentMapsInProduct
    cases.append(
        (
            "three_level_nested_hierarchy",
            _multi_doc(
                f"""
    <listOfCompartments>
      <compartment id="cell" size="1" spatialDimensions="3" constant="true" multi:isType="false"/>
    </listOfCompartments>
    <listOfSpecies>
      <species id="SubAB_u" compartment="cell" initialAmount="12"
               hasOnlySubstanceUnits="true" boundaryCondition="false" constant="false"
               multi:speciesType="SubABType">
        <multi:listOfSpeciesFeatures>
          <multi:speciesFeature multi:speciesFeatureType="stA" multi:component="mA" multi:occur="1">
            <multi:listOfSpeciesFeatureValues><multi:speciesFeatureValue multi:value="stA_u"/></multi:listOfSpeciesFeatureValues>
          </multi:speciesFeature>
        </multi:listOfSpeciesFeatures>
        <multi:listOfOutwardBindingSites>
          <multi:outwardBindingSite multi:component="subAB_out" multi:bindingStatus="unbound"/>
        </multi:listOfOutwardBindingSites>
      </species>
      <species id="SubAB_p" compartment="cell" initialAmount="0"
               hasOnlySubstanceUnits="true" boundaryCondition="false" constant="false"
               multi:speciesType="SubABType">
        <multi:listOfSpeciesFeatures>
          <multi:speciesFeature multi:speciesFeatureType="stA" multi:component="mA" multi:occur="1">
            <multi:listOfSpeciesFeatureValues><multi:speciesFeatureValue multi:value="stA_p"/></multi:listOfSpeciesFeatureValues>
          </multi:speciesFeature>
        </multi:listOfSpeciesFeatures>
        <multi:listOfOutwardBindingSites>
          <multi:outwardBindingSite multi:component="subAB_out" multi:bindingStatus="unbound"/>
        </multi:listOfOutwardBindingSites>
      </species>
      <species id="SubCD_free" compartment="cell" initialAmount="8"
               hasOnlySubstanceUnits="true" boundaryCondition="false" constant="false"
               multi:speciesType="SubCDType">
        <multi:listOfOutwardBindingSites>
          <multi:outwardBindingSite multi:component="subCD_in" multi:bindingStatus="unbound"/>
        </multi:listOfOutwardBindingSites>
      </species>
      <species id="Super_any" compartment="cell" initialAmount="0"
               hasOnlySubstanceUnits="true" boundaryCondition="false" constant="false"
               multi:speciesType="SuperType"/>
      <species id="Super_p" compartment="cell" initialAmount="0"
               hasOnlySubstanceUnits="true" boundaryCondition="false" constant="false"
               multi:speciesType="SuperType">
        <multi:listOfSpeciesFeatures>
          <multi:speciesFeature multi:speciesFeatureType="stA" multi:component="sup_mA" multi:occur="1">
            <multi:listOfSpeciesFeatureValues><multi:speciesFeatureValue multi:value="stA_p"/></multi:listOfSpeciesFeatureValues>
          </multi:speciesFeature>
        </multi:listOfSpeciesFeatures>
      </species>
      <species id="SubAB_any" compartment="cell" initialAmount="0"
               hasOnlySubstanceUnits="true" boundaryCondition="false" constant="false"
               multi:speciesType="SubABType">
        <multi:listOfOutwardBindingSites>
          <multi:outwardBindingSite multi:component="subAB_out" multi:bindingStatus="unbound"/>
        </multi:listOfOutwardBindingSites>
      </species>
    </listOfSpecies>
    <listOfParameters>
      <parameter id="k_phos" value="0.4" constant="true"/>
      <parameter id="k_bind" value="0.05" constant="true"/>
      <parameter id="k_unbind" value="0.2" constant="true"/>
    </listOfParameters>
    <listOfReactions>
      <reaction id="phos_free" reversible="false" fast="false">
        <listOfReactants><speciesReference id="r_pf" species="SubAB_u" stoichiometry="1" constant="true"/></listOfReactants>
        <listOfProducts><speciesReference id="p_pf" species="SubAB_p" stoichiometry="1" constant="true"/></listOfProducts>
        <kineticLaw>{_math("<apply><times/><ci>k_phos</ci><ci>SubAB_u</ci></apply>")}</kineticLaw>
      </reaction>
      <reaction id="bind_super" reversible="false" fast="false">
        <listOfReactants>
          <speciesReference id="r_ab" species="SubAB_any" stoichiometry="1" constant="true"/>
          <speciesReference id="r_cd" species="SubCD_free" stoichiometry="1" constant="true"/>
        </listOfReactants>
        <listOfProducts>
          <speciesReference id="p_sup" species="Super_any" stoichiometry="1" constant="true">
            <multi:listOfSpeciesTypeComponentMapsInProduct>
              <multi:speciesTypeComponentMapInProduct multi:reactant="r_ab" multi:reactantComponent="SubABType" multi:productComponent="sub1"/>
              <multi:speciesTypeComponentMapInProduct multi:reactant="r_cd" multi:reactantComponent="SubCDType" multi:productComponent="sub2"/>
            </multi:listOfSpeciesTypeComponentMapsInProduct>
          </speciesReference>
        </listOfProducts>
        <kineticLaw>{_math("<apply><times/><ci>k_bind</ci><ci>SubAB_any</ci><ci>SubCD_free</ci></apply>")}</kineticLaw>
      </reaction>
      <reaction id="unbind_p" reversible="false" fast="false">
        <listOfReactants><speciesReference id="r_ub" species="Super_p" stoichiometry="1" constant="true"/></listOfReactants>
        <listOfProducts>
          <speciesReference id="p_ab" species="SubAB_p" stoichiometry="1" constant="true"/>
          <speciesReference id="p_cd" species="SubCD_free" stoichiometry="1" constant="true"/>
        </listOfProducts>
        <kineticLaw>{_math("<apply><times/><ci>k_unbind</ci><ci>Super_p</ci></apply>")}</kineticLaw>
      </reaction>
    </listOfReactions>
    <multi:listOfSpeciesTypes>
      <multi:bindingSiteSpeciesType multi:id="bA" multi:name="s1"/>
      <multi:bindingSiteSpeciesType multi:id="bB1" multi:name="s2"/>
      <multi:bindingSiteSpeciesType multi:id="bB2" multi:name="s3"/>
      <multi:bindingSiteSpeciesType multi:id="bC1" multi:name="s4"/>
      <multi:bindingSiteSpeciesType multi:id="bC2" multi:name="s5"/>
      <multi:bindingSiteSpeciesType multi:id="bD" multi:name="s6"/>
      <multi:speciesType multi:id="AType" multi:name="A" multi:compartment="cell">
        <multi:listOfSpeciesFeatureTypes>
          <multi:speciesFeatureType multi:id="stA" multi:name="p" multi:occur="1">
            <multi:listOfPossibleSpeciesFeatureValues>
              <multi:possibleSpeciesFeatureValue multi:id="stA_u" multi:name="u"/>
              <multi:possibleSpeciesFeatureValue multi:id="stA_p" multi:name="p"/>
            </multi:listOfPossibleSpeciesFeatureValues>
          </multi:speciesFeatureType>
        </multi:listOfSpeciesFeatureTypes>
        <multi:listOfSpeciesTypeInstances><multi:speciesTypeInstance multi:id="a_s1" multi:speciesType="bA"/></multi:listOfSpeciesTypeInstances>
      </multi:speciesType>
      <multi:speciesType multi:id="BType" multi:name="B" multi:compartment="cell">
        <multi:listOfSpeciesTypeInstances>
          <multi:speciesTypeInstance multi:id="b_s2" multi:speciesType="bB1"/>
          <multi:speciesTypeInstance multi:id="b_s3" multi:speciesType="bB2"/>
        </multi:listOfSpeciesTypeInstances>
      </multi:speciesType>
      <multi:speciesType multi:id="CType" multi:name="C" multi:compartment="cell">
        <multi:listOfSpeciesTypeInstances>
          <multi:speciesTypeInstance multi:id="c_s4" multi:speciesType="bC1"/>
          <multi:speciesTypeInstance multi:id="c_s5" multi:speciesType="bC2"/>
        </multi:listOfSpeciesTypeInstances>
      </multi:speciesType>
      <multi:speciesType multi:id="DType" multi:name="D" multi:compartment="cell">
        <multi:listOfSpeciesTypeInstances><multi:speciesTypeInstance multi:id="d_s6" multi:speciesType="bD"/></multi:listOfSpeciesTypeInstances>
      </multi:speciesType>
      <multi:speciesType multi:id="SubABType" multi:name="SubAB" multi:compartment="cell">
        <multi:listOfSpeciesTypeInstances>
          <multi:speciesTypeInstance multi:id="mA" multi:speciesType="AType"/>
          <multi:speciesTypeInstance multi:id="mB" multi:speciesType="BType"/>
        </multi:listOfSpeciesTypeInstances>
        <multi:listOfSpeciesTypeComponentIndexes>
          <multi:speciesTypeComponentIndex multi:id="ab_s1" multi:component="a_s1" multi:identifyingParent="mA"/>
          <multi:speciesTypeComponentIndex multi:id="ab_s2" multi:component="b_s2" multi:identifyingParent="mB"/>
          <multi:speciesTypeComponentIndex multi:id="subAB_out" multi:component="b_s3" multi:identifyingParent="mB"/>
        </multi:listOfSpeciesTypeComponentIndexes>
        <multi:listOfInSpeciesTypeBonds><multi:inSpeciesTypeBond multi:bindingSite1="ab_s1" multi:bindingSite2="ab_s2"/></multi:listOfInSpeciesTypeBonds>
      </multi:speciesType>
      <multi:speciesType multi:id="SubCDType" multi:name="SubCD" multi:compartment="cell">
        <multi:listOfSpeciesTypeInstances>
          <multi:speciesTypeInstance multi:id="mC" multi:speciesType="CType"/>
          <multi:speciesTypeInstance multi:id="mD" multi:speciesType="DType"/>
        </multi:listOfSpeciesTypeInstances>
        <multi:listOfSpeciesTypeComponentIndexes>
          <multi:speciesTypeComponentIndex multi:id="subCD_in" multi:component="c_s4" multi:identifyingParent="mC"/>
          <multi:speciesTypeComponentIndex multi:id="cd_s5" multi:component="c_s5" multi:identifyingParent="mC"/>
          <multi:speciesTypeComponentIndex multi:id="cd_s6" multi:component="d_s6" multi:identifyingParent="mD"/>
        </multi:listOfSpeciesTypeComponentIndexes>
        <multi:listOfInSpeciesTypeBonds><multi:inSpeciesTypeBond multi:bindingSite1="cd_s5" multi:bindingSite2="cd_s6"/></multi:listOfInSpeciesTypeBonds>
      </multi:speciesType>
      <multi:speciesType multi:id="SuperType" multi:name="Super" multi:compartment="cell">
        <multi:listOfSpeciesTypeInstances>
          <multi:speciesTypeInstance multi:id="sub1" multi:speciesType="SubABType"/>
          <multi:speciesTypeInstance multi:id="sub2" multi:speciesType="SubCDType"/>
        </multi:listOfSpeciesTypeInstances>
        <multi:listOfSpeciesTypeComponentIndexes>
          <multi:speciesTypeComponentIndex multi:id="sup_mA" multi:component="mA" multi:identifyingParent="sub1"/>
          <multi:speciesTypeComponentIndex multi:id="sup_out" multi:component="subAB_out" multi:identifyingParent="sub1"/>
          <multi:speciesTypeComponentIndex multi:id="sup_in" multi:component="subCD_in" multi:identifyingParent="sub2"/>
        </multi:listOfSpeciesTypeComponentIndexes>
        <multi:listOfInSpeciesTypeBonds><multi:inSpeciesTypeBond multi:bindingSite1="sup_out" multi:bindingSite2="sup_in"/></multi:listOfInSpeciesTypeBonds>
      </multi:speciesType>
    </multi:listOfSpeciesTypes>""",
                model_id="three_level_hierarchy",
            ),
            {
                "expect_executable": True,
                "expect_substrings": ("L(l)" if False else "M_A(", "M_D("),
            },
        )
    )

    # 2. Binding site with >1 speciesFeatureTypes & componentMapInProduct
    cases.append(
        (
            "binding_site_multi_features_and_component_map",
            _multi_doc(
                f"""
    <listOfCompartments>
      <compartment id="cell" size="1" spatialDimensions="3" constant="true" multi:isType="false"/>
    </listOfCompartments>
    <listOfSpecies>
      <species id="A_u_m0" compartment="cell" initialAmount="10" hasOnlySubstanceUnits="true"
               boundaryCondition="false" constant="false" multi:speciesType="AType">
        <multi:listOfOutwardBindingSites><multi:outwardBindingSite multi:component="site" multi:bindingStatus="unbound"/></multi:listOfOutwardBindingSites>
        <multi:listOfSpeciesFeatures>
          <multi:speciesFeature multi:speciesFeatureType="phos" multi:component="site" multi:occur="1">
            <multi:listOfSpeciesFeatureValues><multi:speciesFeatureValue multi:value="pu"/></multi:listOfSpeciesFeatureValues>
          </multi:speciesFeature>
          <multi:speciesFeature multi:speciesFeatureType="meth" multi:component="site" multi:occur="1">
            <multi:listOfSpeciesFeatureValues><multi:speciesFeatureValue multi:value="m0"/></multi:listOfSpeciesFeatureValues>
          </multi:speciesFeature>
        </multi:listOfSpeciesFeatures>
      </species>
      <species id="A_u_m1" compartment="cell" initialAmount="5" hasOnlySubstanceUnits="true"
               boundaryCondition="false" constant="false" multi:speciesType="AType">
        <multi:listOfOutwardBindingSites><multi:outwardBindingSite multi:component="site" multi:bindingStatus="unbound"/></multi:listOfOutwardBindingSites>
        <multi:listOfSpeciesFeatures>
          <multi:speciesFeature multi:speciesFeatureType="phos" multi:component="site" multi:occur="1">
            <multi:listOfSpeciesFeatureValues><multi:speciesFeatureValue multi:value="pu"/></multi:listOfSpeciesFeatureValues>
          </multi:speciesFeature>
          <multi:speciesFeature multi:speciesFeatureType="meth" multi:component="site" multi:occur="1">
            <multi:listOfSpeciesFeatureValues><multi:speciesFeatureValue multi:value="m1"/></multi:listOfSpeciesFeatureValues>
          </multi:speciesFeature>
        </multi:listOfSpeciesFeatures>
      </species>
      <species id="A_u_any" compartment="cell" initialAmount="0" hasOnlySubstanceUnits="true"
               boundaryCondition="false" constant="false" multi:speciesType="AType">
        <multi:listOfOutwardBindingSites><multi:outwardBindingSite multi:component="site" multi:bindingStatus="unbound"/></multi:listOfOutwardBindingSites>
        <multi:listOfSpeciesFeatures>
          <multi:speciesFeature multi:speciesFeatureType="phos" multi:component="site" multi:occur="1">
            <multi:listOfSpeciesFeatureValues><multi:speciesFeatureValue multi:value="pu"/></multi:listOfSpeciesFeatureValues>
          </multi:speciesFeature>
        </multi:listOfSpeciesFeatures>
      </species>
      <species id="A_p_any" compartment="cell" initialAmount="0" hasOnlySubstanceUnits="true"
               boundaryCondition="false" constant="false" multi:speciesType="AType">
        <multi:listOfOutwardBindingSites><multi:outwardBindingSite multi:component="site" multi:bindingStatus="unbound"/></multi:listOfOutwardBindingSites>
        <multi:listOfSpeciesFeatures>
          <multi:speciesFeature multi:speciesFeatureType="phos" multi:component="site" multi:occur="1">
            <multi:listOfSpeciesFeatureValues><multi:speciesFeatureValue multi:value="pp"/></multi:listOfSpeciesFeatureValues>
          </multi:speciesFeature>
        </multi:listOfSpeciesFeatures>
      </species>
    </listOfSpecies>
    <listOfParameters><parameter id="k" value="0.35" constant="true"/></listOfParameters>
    <listOfReactions>
      <reaction id="phos_rxn" reversible="false" fast="false">
        <listOfReactants><speciesReference id="r1" species="A_u_any" stoichiometry="1" constant="true"/></listOfReactants>
        <listOfProducts>
          <speciesReference id="p1" species="A_p_any" stoichiometry="1" constant="true">
            <multi:listOfSpeciesTypeComponentMapsInProduct>
              <multi:speciesTypeComponentMapInProduct multi:reactant="r1" multi:reactantComponent="site" multi:productComponent="site"/>
            </multi:listOfSpeciesTypeComponentMapsInProduct>
          </speciesReference>
        </listOfProducts>
        <kineticLaw>{_math("<apply><times/><ci>k</ci><ci>A_u_any</ci></apply>")}</kineticLaw>
      </reaction>
    </listOfReactions>
    <multi:listOfSpeciesTypes>
      <multi:bindingSiteSpeciesType multi:id="siteType" multi:name="site">
        <multi:listOfSpeciesFeatureTypes>
          <multi:speciesFeatureType multi:id="phos" multi:name="p" multi:occur="1">
            <multi:listOfPossibleSpeciesFeatureValues>
              <multi:possibleSpeciesFeatureValue multi:id="pu" multi:name="u"/>
              <multi:possibleSpeciesFeatureValue multi:id="pp" multi:name="p"/>
            </multi:listOfPossibleSpeciesFeatureValues>
          </multi:speciesFeatureType>
          <multi:speciesFeatureType multi:id="meth" multi:name="m" multi:occur="1">
            <multi:listOfPossibleSpeciesFeatureValues>
              <multi:possibleSpeciesFeatureValue multi:id="m0" multi:name="0"/>
              <multi:possibleSpeciesFeatureValue multi:id="m1" multi:name="1"/>
            </multi:listOfPossibleSpeciesFeatureValues>
          </multi:speciesFeatureType>
        </multi:listOfSpeciesFeatureTypes>
      </multi:bindingSiteSpeciesType>
      <multi:speciesType multi:id="AType" multi:name="A" multi:compartment="cell">
        <multi:listOfSpeciesTypeInstances><multi:speciesTypeInstance multi:id="site" multi:speciesType="siteType"/></multi:listOfSpeciesTypeInstances>
      </multi:speciesType>
    </multi:listOfSpeciesTypes>""",
                model_id="bs_multi_feat",
            ),
            {"expect_executable": True, "expect_substrings": ("site__p", "site__m")},
        )
    )

    # 3. Binding site occur > 1 (repeated feature multiset symmetry)
    cases.append(
        (
            "binding_site_occur_gt_1",
            _multi_doc(
                f"""
    <listOfCompartments>
      <compartment id="cell" size="1" spatialDimensions="3" constant="true" multi:isType="false"/>
    </listOfCompartments>
    <listOfSpecies>
      <species id="A_uu" compartment="cell" initialAmount="10" hasOnlySubstanceUnits="true"
               boundaryCondition="false" constant="false" multi:speciesType="AType">
        <multi:listOfOutwardBindingSites><multi:outwardBindingSite multi:component="site" multi:bindingStatus="unbound"/></multi:listOfOutwardBindingSites>
        <multi:listOfSpeciesFeatures>
          <multi:speciesFeature multi:speciesFeatureType="phos" multi:component="site" multi:occur="2">
            <multi:listOfSpeciesFeatureValues><multi:speciesFeatureValue multi:value="pu"/></multi:listOfSpeciesFeatureValues>
          </multi:speciesFeature>
        </multi:listOfSpeciesFeatures>
      </species>
      <species id="A_has_u" compartment="cell" initialAmount="0" hasOnlySubstanceUnits="true"
               boundaryCondition="false" constant="false" multi:speciesType="AType">
        <multi:listOfOutwardBindingSites><multi:outwardBindingSite multi:component="site" multi:bindingStatus="unbound"/></multi:listOfOutwardBindingSites>
        <multi:listOfSpeciesFeatures>
          <multi:speciesFeature multi:speciesFeatureType="phos" multi:component="site" multi:occur="1">
            <multi:listOfSpeciesFeatureValues><multi:speciesFeatureValue multi:value="pu"/></multi:listOfSpeciesFeatureValues>
          </multi:speciesFeature>
        </multi:listOfSpeciesFeatures>
      </species>
      <species id="A_has_p" compartment="cell" initialAmount="0" hasOnlySubstanceUnits="true"
               boundaryCondition="false" constant="false" multi:speciesType="AType">
        <multi:listOfOutwardBindingSites><multi:outwardBindingSite multi:component="site" multi:bindingStatus="unbound"/></multi:listOfOutwardBindingSites>
        <multi:listOfSpeciesFeatures>
          <multi:speciesFeature multi:speciesFeatureType="phos" multi:component="site" multi:occur="1">
            <multi:listOfSpeciesFeatureValues><multi:speciesFeatureValue multi:value="pp"/></multi:listOfSpeciesFeatureValues>
          </multi:speciesFeature>
        </multi:listOfSpeciesFeatures>
      </species>
    </listOfSpecies>
    <listOfParameters><parameter id="k" value="0.4" constant="true"/></listOfParameters>
    <listOfReactions>
      <reaction id="phos1" reversible="false" fast="false">
        <listOfReactants><speciesReference id="r1" species="A_has_u" stoichiometry="1" constant="true"/></listOfReactants>
        <listOfProducts><speciesReference id="p1" species="A_has_p" stoichiometry="1" constant="true"/></listOfProducts>
        <kineticLaw>{_math("<apply><times/><ci>k</ci><ci>A_has_u</ci></apply>")}</kineticLaw>
      </reaction>
    </listOfReactions>
    <multi:listOfSpeciesTypes>
      <multi:bindingSiteSpeciesType multi:id="siteType" multi:name="site">
        <multi:listOfSpeciesFeatureTypes>
          <multi:speciesFeatureType multi:id="phos" multi:name="p" multi:occur="2">
            <multi:listOfPossibleSpeciesFeatureValues>
              <multi:possibleSpeciesFeatureValue multi:id="pu" multi:name="u"/>
              <multi:possibleSpeciesFeatureValue multi:id="pp" multi:name="p"/>
            </multi:listOfPossibleSpeciesFeatureValues>
          </multi:speciesFeatureType>
        </multi:listOfSpeciesFeatureTypes>
      </multi:bindingSiteSpeciesType>
      <multi:speciesType multi:id="AType" multi:name="A" multi:compartment="cell">
        <multi:listOfSpeciesTypeInstances><multi:speciesTypeInstance multi:id="site" multi:speciesType="siteType"/></multi:listOfSpeciesTypeInstances>
      </multi:speciesType>
    </multi:listOfSpeciesTypes>""",
                model_id="bs_occur2",
            ),
            {
                "expect_executable": True,
                "expect_substrings": ("M_A(site,site__p~u~0~p,site__p~u~0~p)",),
            },
        )
    )

    # 4. Proper-subset DNF + representationType="sum" + homodimerization
    cases.append(
        (
            "proper_subset_dnf_and_sum",
            _multi_doc(
                f"""
    <listOfCompartments>
      <compartment id="cell" size="1" spatialDimensions="3" constant="true" multi:isType="false"/>
    </listOfCompartments>
    <listOfSpecies>
      <species id="Au" compartment="cell" initialAmount="7" hasOnlySubstanceUnits="true" boundaryCondition="false" constant="false" multi:speciesType="AType">
        <multi:listOfSpeciesFeatures><multi:speciesFeature multi:speciesFeatureType="st" multi:occur="1"><multi:listOfSpeciesFeatureValues><multi:speciesFeatureValue multi:value="vu"/></multi:listOfSpeciesFeatureValues></multi:speciesFeature></multi:listOfSpeciesFeatures>
      </species>
      <species id="Ap" compartment="cell" initialAmount="3" hasOnlySubstanceUnits="true" boundaryCondition="false" constant="false" multi:speciesType="AType">
        <multi:listOfSpeciesFeatures><multi:speciesFeature multi:speciesFeatureType="st" multi:occur="1"><multi:listOfSpeciesFeatureValues><multi:speciesFeatureValue multi:value="vp"/></multi:listOfSpeciesFeatureValues></multi:speciesFeature></multi:listOfSpeciesFeatures>
      </species>
      <species id="Aq" compartment="cell" initialAmount="2" hasOnlySubstanceUnits="true" boundaryCondition="false" constant="false" multi:speciesType="AType">
        <multi:listOfSpeciesFeatures><multi:speciesFeature multi:speciesFeatureType="st" multi:occur="1"><multi:listOfSpeciesFeatureValues><multi:speciesFeatureValue multi:value="vq"/></multi:listOfSpeciesFeatureValues></multi:speciesFeature></multi:listOfSpeciesFeatures>
      </species>
      <species id="A_up" compartment="cell" initialAmount="0" hasOnlySubstanceUnits="true" boundaryCondition="false" constant="false" multi:speciesType="AType">
        <multi:listOfSpeciesFeatures>
          <multi:speciesFeature multi:speciesFeatureType="st" multi:occur="1">
            <multi:listOfSpeciesFeatureValues>
              <multi:speciesFeatureValue multi:value="vu"/>
              <multi:speciesFeatureValue multi:value="vp"/>
            </multi:listOfSpeciesFeatureValues>
          </multi:speciesFeature>
        </multi:listOfSpeciesFeatures>
      </species>
      <species id="D" compartment="cell" initialAmount="0" hasOnlySubstanceUnits="true" boundaryCondition="false" constant="false" multi:speciesType="DType"/>
    </listOfSpecies>
    <listOfParameters>
      <parameter id="k1" value="0.05" constant="true"/>
      <parameter id="k2" value="0.02" constant="true"/>
    </listOfParameters>
    <listOfReactions>
      <reaction id="to_q" reversible="false" fast="false">
        <listOfReactants><speciesReference species="A_up" stoichiometry="1" constant="true"/></listOfReactants>
        <listOfProducts><speciesReference species="Aq" stoichiometry="1" constant="true"/></listOfProducts>
        <kineticLaw>{_math('<apply><times/><ci>k1</ci><ci multi:representationType="sum">A_up</ci><ci>A_up</ci></apply>')}</kineticLaw>
      </reaction>
      <reaction id="dimerize" reversible="false" fast="false">
        <listOfReactants><speciesReference species="A_up" stoichiometry="2" constant="true"/></listOfReactants>
        <listOfProducts><speciesReference species="D" stoichiometry="1" constant="true"/></listOfProducts>
        <kineticLaw>{_math("<apply><times/><ci>k2</ci><ci>A_up</ci><ci>A_up</ci></apply>")}</kineticLaw>
      </reaction>
    </listOfReactions>
    <multi:listOfSpeciesTypes>
      <multi:speciesType multi:id="AType" multi:name="A" multi:compartment="cell">
        <multi:listOfSpeciesFeatureTypes>
          <multi:speciesFeatureType multi:id="st" multi:name="x" multi:occur="1">
            <multi:listOfPossibleSpeciesFeatureValues>
              <multi:possibleSpeciesFeatureValue multi:id="vu" multi:name="u"/>
              <multi:possibleSpeciesFeatureValue multi:id="vp" multi:name="p"/>
              <multi:possibleSpeciesFeatureValue multi:id="vq" multi:name="q"/>
            </multi:listOfPossibleSpeciesFeatureValues>
          </multi:speciesFeatureType>
        </multi:listOfSpeciesFeatureTypes>
      </multi:speciesType>
      <multi:speciesType multi:id="DType" multi:name="D" multi:compartment="cell"/>
    </multi:listOfSpeciesTypes>""",
                model_id="proper_subset_dnf",
            ),
            {"expect_executable": True, "expect_substrings": ("__multi_sum_A_up",)},
        )
    )

    # 5. subListOfSpeciesFeatures relation="or" and relation="not"
    for rel in ("or", "not"):
        cases.append(
            (
                f"sublist_{rel}",
                _multi_doc(
                    f"""
    <listOfCompartments><compartment id="cell" size="1" spatialDimensions="3" constant="true" multi:isType="false"/></listOfCompartments>
    <listOfSpecies>
      <species id="A00" compartment="cell" initialAmount="5" hasOnlySubstanceUnits="true" boundaryCondition="false" constant="false" multi:speciesType="AType">
        <multi:listOfSpeciesFeatures>
          <multi:speciesFeature multi:speciesFeatureType="fa" multi:occur="1"><multi:listOfSpeciesFeatureValues><multi:speciesFeatureValue multi:value="a_off"/></multi:listOfSpeciesFeatureValues></multi:speciesFeature>
          <multi:speciesFeature multi:speciesFeatureType="fb" multi:occur="1"><multi:listOfSpeciesFeatureValues><multi:speciesFeatureValue multi:value="b_off"/></multi:listOfSpeciesFeatureValues></multi:speciesFeature>
        </multi:listOfSpeciesFeatures>
      </species>
      <species id="A11" compartment="cell" initialAmount="6" hasOnlySubstanceUnits="true" boundaryCondition="false" constant="false" multi:speciesType="AType">
        <multi:listOfSpeciesFeatures>
          <multi:speciesFeature multi:speciesFeatureType="fa" multi:occur="1"><multi:listOfSpeciesFeatureValues><multi:speciesFeatureValue multi:value="a_on"/></multi:listOfSpeciesFeatureValues></multi:speciesFeature>
          <multi:speciesFeature multi:speciesFeatureType="fb" multi:occur="1"><multi:listOfSpeciesFeatureValues><multi:speciesFeatureValue multi:value="b_on"/></multi:listOfSpeciesFeatureValues></multi:speciesFeature>
        </multi:listOfSpeciesFeatures>
      </species>
      <species id="A_pat" compartment="cell" initialAmount="0" hasOnlySubstanceUnits="true" boundaryCondition="false" constant="false" multi:speciesType="AType">
        <multi:listOfSpeciesFeatures>
          <multi:subListOfSpeciesFeatures multi:relation="{rel}">
            <multi:speciesFeature multi:speciesFeatureType="fa" multi:occur="1"><multi:listOfSpeciesFeatureValues><multi:speciesFeatureValue multi:value="a_on"/></multi:listOfSpeciesFeatureValues></multi:speciesFeature>
            <multi:speciesFeature multi:speciesFeatureType="fb" multi:occur="1"><multi:listOfSpeciesFeatureValues><multi:speciesFeatureValue multi:value="b_on"/></multi:listOfSpeciesFeatureValues></multi:speciesFeature>
          </multi:subListOfSpeciesFeatures>
        </multi:listOfSpeciesFeatures>
      </species>
      <species id="Sink" compartment="cell" initialAmount="0" hasOnlySubstanceUnits="true" boundaryCondition="false" constant="false" multi:speciesType="SinkType"/>
    </listOfSpecies>
    <listOfParameters><parameter id="k" value="0.3" constant="true"/></listOfParameters>
    <listOfReactions>
      <reaction id="consume" reversible="false" fast="false">
        <listOfReactants><speciesReference species="A_pat" stoichiometry="1" constant="true"/></listOfReactants>
        <listOfProducts><speciesReference species="Sink" stoichiometry="1" constant="true"/></listOfProducts>
        <kineticLaw>{_math("<apply><times/><ci>k</ci><ci>A_pat</ci></apply>")}</kineticLaw>
      </reaction>
    </listOfReactions>
    <multi:listOfSpeciesTypes>
      <multi:speciesType multi:id="AType" multi:name="A" multi:compartment="cell">
        <multi:listOfSpeciesFeatureTypes>
          <multi:speciesFeatureType multi:id="fa" multi:name="a" multi:occur="1">
            <multi:listOfPossibleSpeciesFeatureValues>
              <multi:possibleSpeciesFeatureValue multi:id="a_off" multi:name="off"/>
              <multi:possibleSpeciesFeatureValue multi:id="a_on" multi:name="on"/>
            </multi:listOfPossibleSpeciesFeatureValues>
          </multi:speciesFeatureType>
          <multi:speciesFeatureType multi:id="fb" multi:name="b" multi:occur="1">
            <multi:listOfPossibleSpeciesFeatureValues>
              <multi:possibleSpeciesFeatureValue multi:id="b_off" multi:name="off"/>
              <multi:possibleSpeciesFeatureValue multi:id="b_on" multi:name="on"/>
            </multi:listOfPossibleSpeciesFeatureValues>
          </multi:speciesFeatureType>
        </multi:listOfSpeciesFeatureTypes>
      </multi:speciesType>
      <multi:speciesType multi:id="SinkType" multi:name="Sink" multi:compartment="cell"/>
    </multi:listOfSpeciesTypes>""",
                    model_id=f"sublist_{rel}",
                ),
                {
                    "expect_executable": True,
                    "expect_substrings": (
                        "M_A(a~off~0~on,b~off~0~on)",
                        "consume_dnf1:",
                    ),
                },
            )
        )

    # 6. 3-level compartmentType / compartmentReference hierarchy (unique vs ambiguous)
    def _three_level_comp_xml(extra_ref: str = "") -> str:
        return _multi_doc(
            f"""
    <listOfCompartments>
      <compartment id="ct_ec" spatialDimensions="3" constant="true" multi:isType="true">
        <multi:listOfCompartmentReferences><multi:compartmentReference multi:id="ref_pm" multi:compartment="ct_pm"/></multi:listOfCompartmentReferences>
      </compartment>
      <compartment id="ct_pm" spatialDimensions="2" constant="true" multi:isType="true">
        <multi:listOfCompartmentReferences><multi:compartmentReference multi:id="ref_cyto" multi:compartment="ct_cyto"/></multi:listOfCompartmentReferences>
      </compartment>
      <compartment id="ct_cyto" spatialDimensions="3" constant="true" multi:isType="true"/>
      <compartment id="ec1" size="1" spatialDimensions="3" constant="true" multi:isType="false" multi:compartmentType="ct_ec">
        <multi:listOfCompartmentReferences><multi:compartmentReference multi:id="ref_pm1" multi:compartment="pm1"/></multi:listOfCompartmentReferences>
      </compartment>
      <compartment id="pm1" size="1" spatialDimensions="2" constant="true" multi:isType="false" multi:compartmentType="ct_pm">
        <multi:listOfCompartmentReferences>
          <multi:compartmentReference multi:id="ref_cyto1" multi:compartment="cyto1"/>
          {extra_ref}
        </multi:listOfCompartmentReferences>
      </compartment>
      <compartment id="cyto1" size="1" spatialDimensions="3" constant="true" multi:isType="false" multi:compartmentType="ct_cyto"/>
      <compartment id="cyto2" size="1" spatialDimensions="3" constant="true" multi:isType="false" multi:compartmentType="ct_cyto"/>
    </listOfCompartments>
    <listOfSpecies>
      <species id="LRA_u" compartment="ec1" initialAmount="10" hasOnlySubstanceUnits="true" boundaryCondition="false" constant="false" multi:speciesType="LRAType">
        <multi:listOfSpeciesFeatures>
          <multi:speciesFeature multi:speciesFeatureType="act" multi:component="adp" multi:occur="1">
            <multi:listOfSpeciesFeatureValues><multi:speciesFeatureValue multi:value="a_off"/></multi:listOfSpeciesFeatureValues>
          </multi:speciesFeature>
        </multi:listOfSpeciesFeatures>
      </species>
      <species id="LRA_a" compartment="ec1" initialAmount="0" hasOnlySubstanceUnits="true" boundaryCondition="false" constant="false" multi:speciesType="LRAType">
        <multi:listOfSpeciesFeatures>
          <multi:speciesFeature multi:speciesFeatureType="act" multi:component="adp" multi:occur="1">
            <multi:listOfSpeciesFeatureValues><multi:speciesFeatureValue multi:value="a_on"/></multi:listOfSpeciesFeatureValues>
          </multi:speciesFeature>
        </multi:listOfSpeciesFeatures>
      </species>
    </listOfSpecies>
    <listOfParameters><parameter id="k" value="0.4" constant="true"/></listOfParameters>
    <listOfReactions>
      <reaction id="signal" reversible="false" fast="false">
        <listOfReactants><speciesReference species="LRA_u" stoichiometry="1" constant="true"/></listOfReactants>
        <listOfProducts><speciesReference species="LRA_a" stoichiometry="1" constant="true"/></listOfProducts>
        <kineticLaw>{_math("<apply><times/><ci>k</ci><ci>LRA_u</ci></apply>")}</kineticLaw>
      </reaction>
    </listOfReactions>
    <multi:listOfSpeciesTypes>
      <multi:bindingSiteSpeciesType multi:id="bL" multi:name="l" multi:compartment="ct_ec"/>
      <multi:bindingSiteSpeciesType multi:id="bR1" multi:name="r1" multi:compartment="ct_pm"/>
      <multi:bindingSiteSpeciesType multi:id="bR2" multi:name="r2" multi:compartment="ct_pm"/>
      <multi:bindingSiteSpeciesType multi:id="bA" multi:name="a" multi:compartment="ct_cyto"/>
      <multi:speciesType multi:id="LType" multi:name="L" multi:compartment="ct_ec">
        <multi:listOfSpeciesTypeInstances><multi:speciesTypeInstance multi:id="ls" multi:speciesType="bL"/></multi:listOfSpeciesTypeInstances>
      </multi:speciesType>
      <multi:speciesType multi:id="RType" multi:name="R" multi:compartment="ct_pm">
        <multi:listOfSpeciesTypeInstances>
          <multi:speciesTypeInstance multi:id="rs1" multi:speciesType="bR1"/>
          <multi:speciesTypeInstance multi:id="rs2" multi:speciesType="bR2"/>
        </multi:listOfSpeciesTypeInstances>
      </multi:speciesType>
      <multi:speciesType multi:id="AdpType" multi:name="Adp" multi:compartment="ct_cyto">
        <multi:listOfSpeciesFeatureTypes>
          <multi:speciesFeatureType multi:id="act" multi:name="act" multi:occur="1">
            <multi:listOfPossibleSpeciesFeatureValues>
              <multi:possibleSpeciesFeatureValue multi:id="a_off" multi:name="off"/>
              <multi:possibleSpeciesFeatureValue multi:id="a_on" multi:name="on"/>
            </multi:listOfPossibleSpeciesFeatureValues>
          </multi:speciesFeatureType>
        </multi:listOfSpeciesFeatureTypes>
        <multi:listOfSpeciesTypeInstances><multi:speciesTypeInstance multi:id="as" multi:speciesType="bA"/></multi:listOfSpeciesTypeInstances>
      </multi:speciesType>
      <multi:speciesType multi:id="RAType" multi:name="RA" multi:compartment="ct_pm">
        <multi:listOfSpeciesTypeInstances>
          <multi:speciesTypeInstance multi:id="rec" multi:speciesType="RType"/>
          <multi:speciesTypeInstance multi:id="adp" multi:speciesType="AdpType" multi:compartmentReference="ref_cyto"/>
        </multi:listOfSpeciesTypeInstances>
        <multi:listOfSpeciesTypeComponentIndexes>
          <multi:speciesTypeComponentIndex multi:id="ra_r1" multi:component="rs1" multi:identifyingParent="rec"/>
          <multi:speciesTypeComponentIndex multi:id="ra_r2" multi:component="rs2" multi:identifyingParent="rec"/>
          <multi:speciesTypeComponentIndex multi:id="ra_a" multi:component="as" multi:identifyingParent="adp"/>
        </multi:listOfSpeciesTypeComponentIndexes>
        <multi:listOfInSpeciesTypeBonds><multi:inSpeciesTypeBond multi:bindingSite1="ra_r2" multi:bindingSite2="ra_a"/></multi:listOfInSpeciesTypeBonds>
      </multi:speciesType>
      <multi:speciesType multi:id="LRAType" multi:name="LRA" multi:compartment="ct_ec">
        <multi:listOfSpeciesTypeInstances>
          <multi:speciesTypeInstance multi:id="lig" multi:speciesType="LType"/>
          <multi:speciesTypeInstance multi:id="ra" multi:speciesType="RAType" multi:compartmentReference="ref_pm"/>
        </multi:listOfSpeciesTypeInstances>
        <multi:listOfSpeciesTypeComponentIndexes>
          <multi:speciesTypeComponentIndex multi:id="lra_l" multi:component="ls" multi:identifyingParent="lig"/>
          <multi:speciesTypeComponentIndex multi:id="lra_r1" multi:component="ra_r1" multi:identifyingParent="ra"/>
        </multi:listOfSpeciesTypeComponentIndexes>
        <multi:listOfInSpeciesTypeBonds><multi:inSpeciesTypeBond multi:bindingSite1="lra_l" multi:bindingSite2="lra_r1"/></multi:listOfInSpeciesTypeBonds>
      </multi:speciesType>
    </multi:listOfSpeciesTypes>""",
            model_id="three_level_compartments",
        )

    cases.append(
        (
            "three_level_compartment_ref_unique",
            _three_level_comp_xml(),
            {
                "expect_executable": True,
                "expect_substrings": ("@ec1", "@pm1", "@cyto1"),
            },
        )
    )
    cases.append(
        (
            "three_level_compartment_ref_ambiguous_fail_closed",
            _three_level_comp_xml(
                '<multi:compartmentReference multi:id="ref_cyto2" multi:compartment="cyto2"/>'
            ),
            {"expect_executable": False, "expect_lossy": True},
        )
    )

    # 7. MathML multi:speciesReference sub-compartment + species_ref_observables
    cases.append(
        (
            "mathml_subcompartment_species_reference",
            _multi_doc(
                f"""
    <listOfCompartments>
      <compartment id="c1" size="1" spatialDimensions="3" constant="true" multi:isType="false">
        <multi:listOfCompartmentReferences><multi:compartmentReference multi:id="to_c2" multi:compartment="c2"/></multi:listOfCompartmentReferences>
      </compartment>
      <compartment id="c2" size="1" spatialDimensions="3" constant="true" multi:isType="false"/>
    </listOfCompartments>
    <listOfSpecies>
      <species id="A0" compartment="c1" initialAmount="10" hasOnlySubstanceUnits="true" boundaryCondition="false" constant="false" multi:speciesType="AType"/>
      <species id="A_c2" compartment="c2" initialAmount="2" hasOnlySubstanceUnits="true" boundaryCondition="false" constant="false" multi:speciesType="AType"/>
    </listOfSpecies>
    <listOfParameters>
      <parameter id="k_in" value="0.5" constant="true"/>
      <parameter id="k_back" value="0.2" constant="true"/>
    </listOfParameters>
    <listOfReactions>
      <reaction id="move_in" reversible="false" fast="false">
        <listOfReactants><speciesReference id="r1" species="A0" stoichiometry="1" constant="true"/></listOfReactants>
        <listOfProducts><speciesReference id="p1" species="A0" stoichiometry="1" constant="true" multi:compartmentReference="to_c2"/></listOfProducts>
        <kineticLaw>{_math("<apply><times/><ci>k_in</ci><ci>A0</ci></apply>")}</kineticLaw>
      </reaction>
      <reaction id="move_back" reversible="false" fast="false">
        <listOfReactants><speciesReference id="r2" species="A0" stoichiometry="1" constant="true" multi:compartmentReference="to_c2"/></listOfReactants>
        <listOfProducts><speciesReference id="p2" species="A0" stoichiometry="1" constant="true"/></listOfProducts>
        <kineticLaw>{_math('<apply><times/><ci>k_back</ci><ci multi:speciesReference="r2">A0</ci></apply>')}</kineticLaw>
      </reaction>
    </listOfReactions>
    <multi:listOfSpeciesTypes><multi:speciesType multi:id="AType" multi:name="A"/></multi:listOfSpeciesTypes>""",
                model_id="subcomp_sref_rate",
            ),
            {"expect_executable": True, "expect_substrings": ("@c2:M_A()",)},
        )
    )

    # 8. MathML representationType="sum" + representationType="numericValue"
    cases.append(
        (
            "mathml_sum_and_numeric_value",
            _multi_doc(
                f"""
    <listOfCompartments><compartment id="c" size="1" multi:isType="false"/></listOfCompartments>
    <listOfSpecies><species id="A0" compartment="c" initialAmount="0" hasOnlySubstanceUnits="true" multi:speciesType="AType"/></listOfSpecies>
    <listOfParameters><parameter id="p" value="2" constant="true"/></listOfParameters>
    <listOfReactions>
      <reaction id="r" reversible="false" fast="false">
        <listOfReactants><speciesReference id="r1" species="A0" stoichiometry="1" constant="true"/></listOfReactants>
        <listOfProducts><speciesReference id="p1" species="A0" stoichiometry="1" constant="true"/></listOfProducts>
        <kineticLaw>{_math('<apply><plus/><ci multi:representationType="sum">A0</ci><ci multi:representationType="numericValue" multi:speciesReference="r1">u</ci></apply>')}</kineticLaw>
      </reaction>
    </listOfReactions>
    <multi:listOfSpeciesTypes>
      <multi:speciesType multi:id="AType" multi:name="A">
        <multi:listOfSpeciesFeatureTypes>
          <multi:speciesFeatureType multi:id="state" multi:occur="1">
            <multi:listOfPossibleSpeciesFeatureValues>
              <multi:possibleSpeciesFeatureValue multi:id="u" multi:numericValue="p"/>
            </multi:listOfPossibleSpeciesFeatureValues>
          </multi:speciesFeatureType>
        </multi:listOfSpeciesFeatureTypes>
      </multi:speciesType>
    </multi:listOfSpeciesTypes>""",
                model_id="mathml_sum_numeric",
            ),
            {
                "expect_executable": True,
                "expect_substrings": (
                    "Molecules __multi_sum_A0",
                    "__multi_sum_A0 + p",
                ),
            },
        )
    )

    # 9. MathML dynamic speciesFeature count rate (<ci multi:speciesReference="r1">sf_p</ci>)
    cases.append(
        (
            "mathml_dynamic_species_feature_count",
            _multi_doc(
                f"""
    <listOfCompartments><compartment id="cell" size="1" spatialDimensions="3" constant="true" multi:isType="false"/></listOfCompartments>
    <listOfSpecies>
      <species id="A_pu" compartment="cell" initialAmount="6" hasOnlySubstanceUnits="true" boundaryCondition="false" constant="false" multi:speciesType="AType">
        <multi:listOfSpeciesFeatures>
          <multi:speciesFeature multi:speciesFeatureType="phos" multi:occur="1"><multi:listOfSpeciesFeatureValues><multi:speciesFeatureValue multi:value="pp"/></multi:listOfSpeciesFeatureValues></multi:speciesFeature>
          <multi:speciesFeature multi:speciesFeatureType="phos" multi:occur="1"><multi:listOfSpeciesFeatureValues><multi:speciesFeatureValue multi:value="pu"/></multi:listOfSpeciesFeatureValues></multi:speciesFeature>
        </multi:listOfSpeciesFeatures>
      </species>
      <species id="A_has_p" compartment="cell" initialAmount="0" hasOnlySubstanceUnits="true" boundaryCondition="false" constant="false" multi:speciesType="AType">
        <multi:listOfSpeciesFeatures>
          <multi:speciesFeature multi:id="sf_p" multi:speciesFeatureType="phos" multi:occur="1">
            <multi:listOfSpeciesFeatureValues><multi:speciesFeatureValue multi:value="pp"/></multi:listOfSpeciesFeatureValues>
          </multi:speciesFeature>
        </multi:listOfSpeciesFeatures>
      </species>
      <species id="Sink" compartment="cell" initialAmount="0" hasOnlySubstanceUnits="true" boundaryCondition="false" constant="false" multi:speciesType="SinkType"/>
    </listOfSpecies>
    <listOfParameters><parameter id="k" value="0.25" constant="true"/></listOfParameters>
    <listOfReactions>
      <reaction id="degrade_p" reversible="false" fast="false">
        <listOfReactants><speciesReference id="r1" species="A_has_p" stoichiometry="1" constant="true"/></listOfReactants>
        <listOfProducts><speciesReference species="Sink" stoichiometry="1" constant="true"/></listOfProducts>
        <kineticLaw>{_math('<apply><times/><ci>k</ci><ci multi:speciesReference="r1">sf_p</ci><ci>A_has_p</ci></apply>')}</kineticLaw>
      </reaction>
    </listOfReactions>
    <multi:listOfSpeciesTypes>
      <multi:speciesType multi:id="AType" multi:name="A" multi:compartment="cell">
        <multi:listOfSpeciesFeatureTypes>
          <multi:speciesFeatureType multi:id="phos" multi:name="p" multi:occur="2">
            <multi:listOfPossibleSpeciesFeatureValues>
              <multi:possibleSpeciesFeatureValue multi:id="pu" multi:name="u"/>
              <multi:possibleSpeciesFeatureValue multi:id="pp" multi:name="p"/>
            </multi:listOfPossibleSpeciesFeatureValues>
          </multi:speciesFeatureType>
        </multi:listOfSpeciesFeatureTypes>
      </multi:speciesType>
      <multi:speciesType multi:id="SinkType" multi:name="Sink" multi:compartment="cell"/>
    </multi:listOfSpeciesTypes>""",
                model_id="dynamic_feature_count",
            ),
            {"expect_executable": True},
        )
    )

    # 10. Intra-species reaction: valid association vs invalid 1-reactant fail-closed
    intra_valid = _multi_doc(
        """
    <listOfCompartments><compartment id="c" size="1" multi:isType="false"/></listOfCompartments>
    <listOfSpecies>
      <species id="A1" compartment="c" initialAmount="1" hasOnlySubstanceUnits="true" multi:speciesType="AType">
        <multi:listOfOutwardBindingSites><multi:outwardBindingSite multi:component="x" multi:bindingStatus="unbound"/></multi:listOfOutwardBindingSites>
      </species>
      <species id="A2" compartment="c" initialAmount="1" hasOnlySubstanceUnits="true" multi:speciesType="AType">
        <multi:listOfOutwardBindingSites><multi:outwardBindingSite multi:component="x" multi:bindingStatus="unbound"/></multi:listOfOutwardBindingSites>
      </species>
      <species id="AA" compartment="c" initialAmount="0" hasOnlySubstanceUnits="true" multi:speciesType="AAType"/>
    </listOfSpecies>
    <listOfReactions>
      <multi:intraSpeciesReaction id="associate" reversible="false" fast="false">
        <listOfReactants><speciesReference species="A1" stoichiometry="1" constant="true"/><speciesReference species="A2" stoichiometry="1" constant="true"/></listOfReactants>
        <listOfProducts><speciesReference species="AA" stoichiometry="1" constant="true"/></listOfProducts>
        <kineticLaw><math xmlns="http://www.w3.org/1998/Math/MathML"><cn>0.5</cn></math></kineticLaw>
      </multi:intraSpeciesReaction>
    </listOfReactions>
    <multi:listOfSpeciesTypes>
      <multi:bindingSiteSpeciesType multi:id="xType"/>
      <multi:speciesType multi:id="AType" multi:name="A">
        <multi:listOfSpeciesTypeInstances><multi:speciesTypeInstance multi:id="x" multi:speciesType="xType"/></multi:listOfSpeciesTypeInstances>
      </multi:speciesType>
      <multi:speciesType multi:id="AAType" multi:name="AA">
        <multi:listOfSpeciesTypeInstances>
          <multi:speciesTypeInstance multi:id="a1" multi:speciesType="AType"/>
          <multi:speciesTypeInstance multi:id="a2" multi:speciesType="AType"/>
        </multi:listOfSpeciesTypeInstances>
      </multi:speciesType>
    </multi:listOfSpeciesTypes>""",
        model_id="intra_valid",
    )
    intra_invalid = intra_valid.replace(
        '<speciesReference species="A1" stoichiometry="1" constant="true"/><speciesReference species="A2" stoichiometry="1" constant="true"/>',
        '<speciesReference species="A1" stoichiometry="1" constant="true"/>',
    )
    cases.append(
        ("intra_species_reaction_valid", intra_valid, {"expect_executable": True})
    )
    cases.append(
        (
            "intra_species_reaction_invalid_fail_closed",
            intra_invalid,
            {"expect_executable": False, "expect_lossy": True},
        )
    )

    # 11. Fail-closed Multi diagnostics
    cases.append(
        (
            "fail_closed_cyclic_species_type",
            _multi_doc(
                """
    <listOfSpecies><species id="s0" multi:speciesType="T1"/></listOfSpecies>
    <multi:listOfSpeciesTypes>
      <multi:speciesType multi:id="T1"><multi:listOfSpeciesTypeInstances><multi:speciesTypeInstance multi:id="i2" multi:speciesType="T2"/></multi:listOfSpeciesTypeInstances></multi:speciesType>
      <multi:speciesType multi:id="T2"><multi:listOfSpeciesTypeInstances><multi:speciesTypeInstance multi:id="i1" multi:speciesType="T1"/></multi:listOfSpeciesTypeInstances></multi:speciesType>
    </multi:listOfSpeciesTypes>""",
                model_id="cyclic",
            ),
            {"expect_executable": False, "expect_lossy": True},
        )
    )
    cases.append(
        (
            "fail_closed_positive_pool_disjunctive",
            _multi_doc(
                """
    <listOfCompartments><compartment id="c" size="1" spatialDimensions="3" constant="true" multi:isType="false"/></listOfCompartments>
    <listOfSpecies>
      <species id="A_up" compartment="c" initialAmount="5" hasOnlySubstanceUnits="true" boundaryCondition="false" constant="false" multi:speciesType="AType">
        <multi:listOfSpeciesFeatures>
          <multi:speciesFeature multi:speciesFeatureType="st" multi:occur="1">
            <multi:listOfSpeciesFeatureValues><multi:speciesFeatureValue multi:value="vu"/><multi:speciesFeatureValue multi:value="vp"/></multi:listOfSpeciesFeatureValues>
          </multi:speciesFeature>
        </multi:listOfSpeciesFeatures>
      </species>
    </listOfSpecies>
    <multi:listOfSpeciesTypes>
      <multi:speciesType multi:id="AType" multi:name="A" multi:compartment="c">
        <multi:listOfSpeciesFeatureTypes>
          <multi:speciesFeatureType multi:id="st" multi:occur="1">
            <multi:listOfPossibleSpeciesFeatureValues>
              <multi:possibleSpeciesFeatureValue multi:id="vu"/>
              <multi:possibleSpeciesFeatureValue multi:id="vp"/>
              <multi:possibleSpeciesFeatureValue multi:id="vq"/>
            </multi:listOfPossibleSpeciesFeatureValues>
          </multi:speciesFeatureType>
        </multi:listOfSpeciesFeatureTypes>
      </multi:speciesType>
    </multi:listOfSpeciesTypes>""",
                model_id="pos_disj",
            ),
            {"expect_executable": False, "expect_lossy": True},
        )
    )
    cases.append(
        (
            "fail_closed_unsatisfiable_not",
            _multi_doc(
                """
    <listOfCompartments><compartment id="c" size="1" spatialDimensions="3" constant="true" multi:isType="false"/></listOfCompartments>
    <listOfSpecies>
      <species id="A_empty" compartment="c" initialAmount="0" hasOnlySubstanceUnits="true" boundaryCondition="false" constant="false" multi:speciesType="AType">
        <multi:listOfSpeciesFeatures>
          <multi:subListOfSpeciesFeatures multi:relation="not">
            <multi:speciesFeature multi:speciesFeatureType="fa" multi:occur="1"><multi:listOfSpeciesFeatureValues><multi:speciesFeatureValue multi:value="a1"/></multi:listOfSpeciesFeatureValues></multi:speciesFeature>
            <multi:speciesFeature multi:speciesFeatureType="fb" multi:occur="1"><multi:listOfSpeciesFeatureValues><multi:speciesFeatureValue multi:value="b1"/></multi:listOfSpeciesFeatureValues></multi:speciesFeature>
          </multi:subListOfSpeciesFeatures>
        </multi:listOfSpeciesFeatures>
      </species>
    </listOfSpecies>
    <multi:listOfSpeciesTypes>
      <multi:speciesType multi:id="AType" multi:name="A" multi:compartment="c">
        <multi:listOfSpeciesFeatureTypes>
          <multi:speciesFeatureType multi:id="fa" multi:occur="1"><multi:listOfPossibleSpeciesFeatureValues><multi:possibleSpeciesFeatureValue multi:id="a1"/></multi:listOfPossibleSpeciesFeatureValues></multi:speciesFeatureType>
          <multi:speciesFeatureType multi:id="fb" multi:occur="1"><multi:listOfPossibleSpeciesFeatureValues><multi:possibleSpeciesFeatureValue multi:id="b1"/></multi:listOfPossibleSpeciesFeatureValues></multi:speciesFeatureType>
        </multi:listOfSpeciesFeatureTypes>
      </multi:speciesType>
    </multi:listOfSpeciesTypes>""",
                model_id="unsat",
            ),
            {"expect_executable": False, "expect_lossy": True},
        )
    )
    cases.append(
        (
            "fail_closed_self_referential_bond",
            _multi_doc(
                """
    <listOfSpecies><species id="A0" multi:speciesType="AType"/></listOfSpecies>
    <multi:listOfSpeciesTypes>
      <multi:bindingSiteSpeciesType multi:id="xType"/>
      <multi:speciesType multi:id="AType" multi:name="A">
        <multi:listOfSpeciesTypeInstances>
          <multi:speciesTypeInstance multi:id="x1" multi:speciesType="xType"/>
          <multi:speciesTypeInstance multi:id="x2" multi:speciesType="xType"/>
        </multi:listOfSpeciesTypeInstances>
        <multi:listOfInSpeciesTypeBonds><multi:inSpeciesTypeBond multi:bindingSite1="x1" multi:bindingSite2="x1"/></multi:listOfInSpeciesTypeBonds>
      </multi:speciesType>
    </multi:listOfSpeciesTypes>""",
                model_id="self_bond",
            ),
            {"expect_executable": False, "expect_lossy": True},
        )
    )
    cases.append(
        (
            "fail_closed_aliased_outward_site",
            _multi_doc(
                """
    <listOfSpecies>
      <species id="A0" initialAmount="0" multi:speciesType="AType">
        <multi:listOfOutwardBindingSites>
          <multi:outwardBindingSite multi:component="site" multi:bindingStatus="unbound"/>
          <multi:outwardBindingSite multi:component="siteIdx" multi:bindingStatus="bound"/>
        </multi:listOfOutwardBindingSites>
      </species>
    </listOfSpecies>
    <multi:listOfSpeciesTypes>
      <multi:bindingSiteSpeciesType multi:id="siteType" multi:name="site"/>
      <multi:speciesType multi:id="AType" multi:name="A">
        <multi:listOfSpeciesTypeInstances><multi:speciesTypeInstance multi:id="site" multi:speciesType="siteType"/></multi:listOfSpeciesTypeInstances>
        <multi:listOfSpeciesTypeComponentIndexes><multi:speciesTypeComponentIndex multi:id="siteIdx" multi:component="site"/></multi:listOfSpeciesTypeComponentIndexes>
      </multi:speciesType>
    </multi:listOfSpeciesTypes>""",
                model_id="aliased_outward",
            ),
            {"expect_executable": False, "expect_lossy": True},
        )
    )
    cases.append(
        (
            "fail_closed_unqualified_species_type",
            _multi_doc(
                """
    <listOfSpecies><species id="A" speciesType="AType"/></listOfSpecies>
    <multi:listOfSpeciesTypes>
      <multi:bindingSiteSpeciesType multi:id="xType" multi:name="x"/>
      <multi:speciesType multi:id="AType" multi:name="A">
        <multi:listOfSpeciesTypeInstances><multi:speciesTypeInstance multi:id="x" multi:speciesType="xType"/></multi:listOfSpeciesTypeInstances>
      </multi:speciesType>
    </multi:listOfSpeciesTypes>""",
                model_id="bad_ns",
            ),
            {"expect_executable": False, "expect_lossy": True},
        )
    )
    return cases


def _discover_external_multi_models() -> list[tuple[str, str, Optional[Path]]]:
    """Discover any Multi SBML models in SSTS or curated BioModels bundle."""
    found: list[tuple[str, str, Optional[Path]]] = []
    if SSTS_DIR.is_dir():
        for cat in ("semantic", "stochastic"):
            cat_dir = SSTS_DIR / cat
            if not cat_dir.is_dir():
                continue
            for p in sorted(cat_dir.iterdir()):
                if not p.is_dir():
                    continue
                for xml_path in sorted(p.glob("*.xml")):
                    txt = xml_path.read_text(encoding="utf-8", errors="ignore")
                    if "multi/version" in txt:
                        found.append((f"ssts/{cat}/{p.name}", txt, xml_path))
                        break
    if CURATED_BUNDLE_TARBALL.is_file() and CURATED_BUNDLE_MANIFEST.is_file():
        manifest = json.loads(CURATED_BUNDLE_MANIFEST.read_text(encoding="utf-8"))
        by_path = {
            r["payload_path"]: r["id"]
            for r in manifest.get("records", [])
            if r.get("payload_path")
        }
        with tarfile.open(CURATED_BUNDLE_TARBALL, "r:gz") as tf:
            for member in tf.getmembers():
                if not member.isfile():
                    continue
                f = tf.extractfile(member)
                if f is None:
                    continue
                txt = f.read().decode("utf-8", errors="ignore")
                if "multi/version" in txt:
                    mid = by_path.get(member.name, member.name)
                    found.append((f"biomodels/{mid}", txt, None))
    return found


# ---------------------------------------------------------------------------
# 2. SBML L3 Arrays Cases
# ---------------------------------------------------------------------------


def _arrays_cases() -> list[tuple[str, str, dict[str, Any]]]:
    """Representative SBML L3 Arrays v1 flattening & fail-closed cases."""
    cases: list[tuple[str, str, dict[str, Any]]] = []

    # 1. 1D arrayed compartments, species, params, vector init, selector reactions
    cases.append(
        (
            "1d_transport_chain",
            _arrays_doc(f"""
    <listOfCompartments>
      <compartment id="c" size="1" constant="true">
        <arrays:listOfDimensions><arrays:dimension arrays:id="d_c" arrays:size="N" arrays:arrayDimension="0"/></arrays:listOfDimensions>
      </compartment>
    </listOfCompartments>
    <listOfSpecies>
      <species id="S" compartment="c" initialAmount="0" hasOnlySubstanceUnits="true" boundaryCondition="false" constant="false">
        <arrays:listOfDimensions><arrays:dimension arrays:id="d_s" arrays:size="N" arrays:arrayDimension="0"/></arrays:listOfDimensions>
        <arrays:listOfIndices>
          <arrays:index arrays:referencedAttribute="compartment" arrays:arrayDimension="0">{_math("<ci>d_s</ci>")}</arrays:index>
        </arrays:listOfIndices>
      </species>
    </listOfSpecies>
    <listOfParameters>
      <parameter id="N" value="3" constant="true"/>
      <parameter id="M" value="2" constant="true"/>
      <parameter id="k" value="0" constant="true">
        <arrays:listOfDimensions><arrays:dimension arrays:id="d_k" arrays:size="M" arrays:arrayDimension="0"/></arrays:listOfDimensions>
      </parameter>
    </listOfParameters>
    <listOfInitialAssignments>
      <initialAssignment symbol="c">{_math("<vector><cn>1</cn><cn>2</cn><cn>4</cn></vector>")}</initialAssignment>
      <initialAssignment symbol="S">
        <arrays:listOfIndices><arrays:index arrays:referencedAttribute="symbol" arrays:arrayDimension="0">{_math('<cn type="integer">0</cn>')}</arrays:index></arrays:listOfIndices>
        {_math("<cn>10</cn>")}
      </initialAssignment>
      <initialAssignment symbol="k">{_math("<vector><cn>0.5</cn><cn>0.8</cn></vector>")}</initialAssignment>
    </listOfInitialAssignments>
    <listOfReactions>
      <reaction id="R" reversible="false" fast="false">
        <arrays:listOfDimensions><arrays:dimension arrays:id="i" arrays:size="M" arrays:arrayDimension="0"/></arrays:listOfDimensions>
        <listOfReactants>
          <speciesReference species="S" stoichiometry="1" constant="true">
            <arrays:listOfIndices><arrays:index arrays:referencedAttribute="species" arrays:arrayDimension="0">{_math("<ci>i</ci>")}</arrays:index></arrays:listOfIndices>
          </speciesReference>
        </listOfReactants>
        <listOfProducts>
          <speciesReference species="S" stoichiometry="1" constant="true">
            <arrays:listOfIndices><arrays:index arrays:referencedAttribute="species" arrays:arrayDimension="0">{_math('<apply><plus/><ci>i</ci><cn type="integer">1</cn></apply>')}</arrays:index></arrays:listOfIndices>
          </speciesReference>
        </listOfProducts>
        <kineticLaw>{_math("<apply><times/><apply><selector/><ci>k</ci><ci>i</ci></apply><apply><selector/><ci>S</ci><ci>i</ci></apply></apply>")}</kineticLaw>
      </reaction>
    </listOfReactions>"""),
            {
                "expect_success": True,
                "expect_substrings": ("M_S_0()", "M_S_1()", "M_S_2()"),
            },
        )
    )

    # 2. 2D grid, nested vectors, partial selector slice, rateRule
    cases.append(
        (
            "2d_grid_nested_vectors_and_rules",
            _arrays_doc(f"""
    <listOfCompartments><compartment id="cell" size="1" constant="true"/></listOfCompartments>
    <listOfSpecies>
      <species id="G" compartment="cell" initialAmount="0" hasOnlySubstanceUnits="true" boundaryCondition="false" constant="false">
        <arrays:listOfDimensions>
          <arrays:dimension arrays:id="r" arrays:size="NR" arrays:arrayDimension="0"/>
          <arrays:dimension arrays:id="c" arrays:size="NC" arrays:arrayDimension="1"/>
        </arrays:listOfDimensions>
      </species>
    </listOfSpecies>
    <listOfParameters>
      <parameter id="NR" value="2" constant="true"/>
      <parameter id="NC" value="2" constant="true"/>
      <parameter id="row0" value="0" constant="false">
        <arrays:listOfDimensions><arrays:dimension arrays:size="NC" arrays:arrayDimension="0"/></arrays:listOfDimensions>
      </parameter>
      <parameter id="p_rate" value="1" constant="false">
        <arrays:listOfDimensions><arrays:dimension arrays:id="dr" arrays:size="NR" arrays:arrayDimension="0"/></arrays:listOfDimensions>
      </parameter>
    </listOfParameters>
    <listOfInitialAssignments>
      <initialAssignment symbol="G">{_math("<vector><vector><cn>10</cn><cn>20</cn></vector><vector><cn>30</cn><cn>40</cn></vector></vector>")}</initialAssignment>
    </listOfInitialAssignments>
    <listOfRules>
      <assignmentRule variable="row0">{_math('<apply><selector/><ci>G</ci><cn type="integer">0</cn></apply>')}</assignmentRule>
      <rateRule variable="p_rate">
        <arrays:listOfDimensions><arrays:dimension arrays:id="ri" arrays:size="NR" arrays:arrayDimension="0"/></arrays:listOfDimensions>
        <arrays:listOfIndices><arrays:index arrays:referencedAttribute="variable" arrays:arrayDimension="0">{_math("<ci>ri</ci>")}</arrays:index></arrays:listOfIndices>
        {_math('<apply><plus/><apply><selector/><ci>G</ci><ci>ri</ci><cn type="integer">0</cn></apply><apply><selector/><apply><selector/><ci>G</ci><ci>ri</ci></apply><cn type="integer">1</cn></apply></apply>')}
      </rateRule>
    </listOfRules>
    <listOfReactions>
      <reaction id="decay" reversible="false" fast="false">
        <arrays:listOfDimensions>
          <arrays:dimension arrays:id="i" arrays:size="NR" arrays:arrayDimension="0"/>
          <arrays:dimension arrays:id="j" arrays:size="NC" arrays:arrayDimension="1"/>
        </arrays:listOfDimensions>
        <listOfReactants>
          <speciesReference species="G" stoichiometry="1" constant="true">
            <arrays:listOfIndices>
              <arrays:index arrays:referencedAttribute="species" arrays:arrayDimension="0">{_math("<ci>i</ci>")}</arrays:index>
              <arrays:index arrays:referencedAttribute="species" arrays:arrayDimension="1">{_math("<ci>j</ci>")}</arrays:index>
            </arrays:listOfIndices>
          </speciesReference>
        </listOfReactants>
        <kineticLaw>{_math("<apply><times/><apply><plus/><cn>0.1</cn><apply><times/><cn>0.05</cn><ci>i</ci></apply></apply><apply><selector/><ci>G</ci><ci>i</ci><ci>j</ci></apply></apply>")}</kineticLaw>
      </reaction>
    </listOfReactions>"""),
            {"expect_success": True, "expect_substrings": ("M_G_0_0()", "M_G_1_1()")},
        )
    )

    # 3. Arrayed events + vector eventAssignment
    cases.append(
        (
            "arrayed_events_and_vector_assignment",
            _arrays_doc(f"""
    <listOfCompartments><compartment id="c" size="1" constant="true"/></listOfCompartments>
    <listOfSpecies>
      <species id="X" compartment="c" initialAmount="10" hasOnlySubstanceUnits="true" boundaryCondition="false" constant="false">
        <arrays:listOfDimensions><arrays:dimension arrays:id="d_x" arrays:size="N" arrays:arrayDimension="0"/></arrays:listOfDimensions>
      </species>
    </listOfSpecies>
    <listOfParameters>
      <parameter id="N" value="2" constant="true"/>
      <parameter id="boost" value="0" constant="false">
        <arrays:listOfDimensions><arrays:dimension arrays:size="N" arrays:arrayDimension="0"/></arrays:listOfDimensions>
      </parameter>
    </listOfParameters>
    <listOfEvents>
      <event id="refill" useValuesFromTriggerTime="true">
        <arrays:listOfDimensions><arrays:dimension arrays:id="e" arrays:size="N" arrays:arrayDimension="0"/></arrays:listOfDimensions>
        <trigger initialValue="true" persistent="true">{_math("<apply><lt/><apply><selector/><ci>X</ci><ci>e</ci></apply><cn>6</cn></apply>")}</trigger>
        <listOfEventAssignments>
          <eventAssignment variable="X">
            <arrays:listOfIndices><arrays:index arrays:referencedAttribute="variable" arrays:arrayDimension="0">{_math("<ci>e</ci>")}</arrays:index></arrays:listOfIndices>
            {_math("<cn>12</cn>")}
          </eventAssignment>
        </listOfEventAssignments>
      </event>
      <event id="vec_set" useValuesFromTriggerTime="true">
        <trigger initialValue="true" persistent="true">{_math(f"<apply><geq/>{TIME_CSYMBOL}<cn>0.5</cn></apply>")}</trigger>
        <listOfEventAssignments>
          <eventAssignment variable="boost">{_math("<vector><cn>3</cn><cn>7</cn></vector>")}</eventAssignment>
        </listOfEventAssignments>
      </event>
    </listOfEvents>"""),
            {
                "expect_success": True,
                "expect_substrings": (
                    'setParameter("boost_0", "3")',
                    'setParameter("boost_1", "7")',
                ),
            },
        )
    )

    # 4. Inner speciesReference/modifier dimensions, localParams, sum & product
    cases.append(
        (
            "species_ref_dims_sum_product_local_params",
            _arrays_doc(f"""
    <listOfCompartments><compartment id="c" size="1" constant="true"/></listOfCompartments>
    <listOfSpecies>
      <species id="A" compartment="c" initialAmount="2" hasOnlySubstanceUnits="true" boundaryCondition="false" constant="false">
        <arrays:listOfDimensions><arrays:dimension arrays:size="N" arrays:arrayDimension="0"/></arrays:listOfDimensions>
      </species>
      <species id="P" compartment="c" initialAmount="0" hasOnlySubstanceUnits="true" boundaryCondition="false" constant="false"/>
    </listOfSpecies>
    <listOfParameters>
      <parameter id="N" value="3" constant="true"/>
      <parameter id="totA" value="0" constant="false"/>
      <parameter id="prodA" value="0" constant="false"/>
    </listOfParameters>
    <listOfRules>
      <assignmentRule variable="totA">{_math('<apply><sum/><bvar><ci>k</ci></bvar><lowlimit><cn type="integer">0</cn></lowlimit><uplimit><apply><minus/><ci>N</ci><cn type="integer">1</cn></apply></uplimit><apply><selector/><ci>A</ci><ci>k</ci></apply></apply>')}</assignmentRule>
      <assignmentRule variable="prodA">{_math("<apply><product/><ci>A</ci></apply>")}</assignmentRule>
    </listOfRules>
    <listOfReactions>
      <reaction id="combine" reversible="false" fast="false">
        <listOfReactants>
          <speciesReference species="A" stoichiometry="1" constant="true">
            <arrays:listOfDimensions><arrays:dimension arrays:id="idx" arrays:size="N" arrays:arrayDimension="0"/></arrays:listOfDimensions>
            <arrays:listOfIndices><arrays:index arrays:referencedAttribute="species" arrays:arrayDimension="0">{_math("<ci>idx</ci>")}</arrays:index></arrays:listOfIndices>
          </speciesReference>
        </listOfReactants>
        <listOfProducts><speciesReference species="P" stoichiometry="1" constant="true"/></listOfProducts>
        <listOfModifiers>
          <modifierSpeciesReference species="A">
            <arrays:listOfDimensions><arrays:dimension arrays:id="midx" arrays:size="N" arrays:arrayDimension="0"/></arrays:listOfDimensions>
            <arrays:listOfIndices><arrays:index arrays:referencedAttribute="species" arrays:arrayDimension="0">{_math("<ci>midx</ci>")}</arrays:index></arrays:listOfIndices>
          </modifierSpeciesReference>
        </listOfModifiers>
        <kineticLaw>
          {_math('<apply><times/><apply><selector/><ci>kloc</ci><cn type="integer">1</cn></apply><apply><sum/><ci>A</ci></apply></apply>')}
          <listOfLocalParameters>
            <localParameter id="kloc" value="0.25">
              <arrays:listOfDimensions><arrays:dimension arrays:size="N" arrays:arrayDimension="0"/></arrays:listOfDimensions>
            </localParameter>
          </listOfLocalParameters>
        </kineticLaw>
      </reaction>
    </listOfReactions>"""),
            {
                "expect_success": True,
                "expect_substrings": (
                    "Molecules totA @c:M_A_0() @c:M_A_1() @c:M_A_2()",
                    "prodA() = A_0 * A_1 * A_2",
                ),
            },
        )
    )

    # 5. Piecewise periodic index + csymbol selector + const array lookup
    cases.append(
        (
            "piecewise_csymbol_selector_and_const_lookup",
            _arrays_doc(f"""
    <listOfCompartments><compartment id="c" size="1" constant="true"/></listOfCompartments>
    <listOfSpecies>
      <species id="S" compartment="c" initialAmount="1" hasOnlySubstanceUnits="true" boundaryCondition="false" constant="false">
        <arrays:listOfDimensions><arrays:dimension arrays:size="N" arrays:arrayDimension="0"/></arrays:listOfDimensions>
      </species>
    </listOfSpecies>
    <listOfParameters>
      <parameter id="N" constant="true"/>
      <parameter id="perm" value="0" constant="true">
        <arrays:listOfDimensions><arrays:dimension arrays:size="N" arrays:arrayDimension="0"/></arrays:listOfDimensions>
      </parameter>
      <parameter id="out" value="0" constant="false">
        <arrays:listOfDimensions><arrays:dimension arrays:size="N" arrays:arrayDimension="0"/></arrays:listOfDimensions>
      </parameter>
    </listOfParameters>
    <listOfInitialAssignments>
      <initialAssignment symbol="N">{_math('<cn type="integer">3</cn>')}</initialAssignment>
      <initialAssignment symbol="perm">{_math('<vector><cn type="integer">2</cn><cn type="integer">0</cn><cn type="integer">1</cn></vector>')}</initialAssignment>
    </listOfInitialAssignments>
    <listOfRules>
      <assignmentRule variable="out">
        <arrays:listOfDimensions><arrays:dimension arrays:id="i" arrays:size="N" arrays:arrayDimension="0"/></arrays:listOfDimensions>
        <arrays:listOfIndices>
          <arrays:index arrays:referencedAttribute="variable" arrays:arrayDimension="0">{_math("<apply><selector/><ci>perm</ci><ci>i</ci></apply>")}</arrays:index>
        </arrays:listOfIndices>
        {_math('<apply><csymbol definitionURL="http://www.sbml.org/sbml/symbols/arrays/selector">selector</csymbol><ci>S</ci><piecewise><piece><cn type="integer">0</cn><apply><eq/><ci>i</ci><cn type="integer">2</cn></apply></piece><otherwise><apply><plus/><ci>i</ci><cn type="integer">1</cn></apply></otherwise></piecewise></apply>')}
      </assignmentRule>
    </listOfRules>"""),
            {
                "expect_success": True,
                "expect_substrings": (
                    "Molecules out_0 @c:M_S_2()",
                    "Molecules out_1 @c:M_S_0()",
                    "Molecules out_2 @c:M_S_1()",
                ),
            },
        )
    )

    # 6. Zero-size dimension and empty declared arrays package
    cases.append(
        (
            "zero_size_dimension",
            _arrays_doc(f"""
    <listOfCompartments><compartment id="c" size="1" constant="true"/></listOfCompartments>
    <listOfSpecies>
      <species id="Empty" compartment="c" initialAmount="1" hasOnlySubstanceUnits="true" boundaryCondition="false" constant="false">
        <arrays:listOfDimensions><arrays:dimension arrays:size="Z" arrays:arrayDimension="0"/></arrays:listOfDimensions>
      </species>
      <species id="Keep" compartment="c" initialAmount="3" hasOnlySubstanceUnits="true" boundaryCondition="false" constant="false"/>
    </listOfSpecies>
    <listOfParameters>
      <parameter id="Z" value="0" constant="true"/>
      <parameter id="s0" value="0" constant="false"/>
      <parameter id="p0" value="0" constant="false"/>
    </listOfParameters>
    <listOfRules>
      <assignmentRule variable="s0">{_math("<apply><sum/><ci>Empty</ci></apply>")}</assignmentRule>
      <assignmentRule variable="p0">{_math("<apply><product/><ci>Empty</ci></apply>")}</assignmentRule>
    </listOfRules>"""),
            {
                "expect_success": True,
                "expect_substrings": ("M_Keep()", "s0() = 0", "p0() = 1"),
            },
        )
    )
    cases.append(
        (
            "empty_declared_arrays_package",
            _arrays_doc("""
    <listOfCompartments><compartment id="c" size="1" constant="true"/></listOfCompartments>
    <listOfSpecies>
      <species id="A" compartment="c" initialAmount="1" hasOnlySubstanceUnits="true" boundaryCondition="false" constant="false"/>
    </listOfSpecies>"""),
            {"expect_success": True, "expect_substrings": ("M_A()",)},
        )
    )

    # 7. Fail-closed Arrays diagnostics
    fail_closed_specs = [
        (
            "fail_closed_non_constant_size",
            """
    <listOfCompartments><compartment id="c" size="1" constant="true"/></listOfCompartments>
    <listOfSpecies>
      <species id="S" compartment="c" initialAmount="1" hasOnlySubstanceUnits="true" constant="false">
        <arrays:listOfDimensions><arrays:dimension arrays:id="i" arrays:size="N" arrays:arrayDimension="0"/></arrays:listOfDimensions>
      </species>
    </listOfSpecies>
    <listOfParameters><parameter id="N" value="2" constant="false"/></listOfParameters>""",
            1,
        ),
        (
            "fail_closed_negative_size",
            """
    <listOfParameters>
      <parameter id="N" value="-2" constant="true"/>
      <parameter id="p" value="1" constant="true">
        <arrays:listOfDimensions><arrays:dimension arrays:size="N" arrays:arrayDimension="0"/></arrays:listOfDimensions>
      </parameter>
    </listOfParameters>""",
            1,
        ),
        (
            "fail_closed_dynamic_selector_index",
            f"""
    <listOfCompartments><compartment id="c" size="1" constant="true"/></listOfCompartments>
    <listOfSpecies>
      <species id="S" compartment="c" initialAmount="1" hasOnlySubstanceUnits="true" constant="false">
        <arrays:listOfDimensions><arrays:dimension arrays:size="N" arrays:arrayDimension="0"/></arrays:listOfDimensions>
      </species>
    </listOfSpecies>
    <listOfParameters>
      <parameter id="N" value="2" constant="true"/>
      <parameter id="dyn" value="0" constant="false"/>
      <parameter id="out" value="0" constant="false"/>
    </listOfParameters>
    <listOfRules>
      <assignmentRule variable="out">{_math("<apply><selector/><ci>S</ci><ci>dyn</ci></apply>")}</assignmentRule>
    </listOfRules>""",
            1,
        ),
        (
            "fail_closed_out_of_bounds_index",
            f"""
    <listOfCompartments><compartment id="c" size="1" constant="true"/></listOfCompartments>
    <listOfSpecies>
      <species id="S" compartment="c" initialAmount="1" hasOnlySubstanceUnits="true" constant="false">
        <arrays:listOfDimensions><arrays:dimension arrays:size="N" arrays:arrayDimension="0"/></arrays:listOfDimensions>
      </species>
    </listOfSpecies>
    <listOfParameters><parameter id="N" value="2" constant="true"/></listOfParameters>
    <listOfInitialAssignments>
      <initialAssignment symbol="S">
        <arrays:listOfIndices><arrays:index arrays:referencedAttribute="symbol" arrays:arrayDimension="0">{_math('<cn type="integer">2</cn>')}</arrays:index></arrays:listOfIndices>
        {_math("<cn>5</cn>")}
      </initialAssignment>
    </listOfInitialAssignments>""",
            1,
        ),
        (
            "fail_closed_jagged_vector",
            f"""
    <listOfCompartments><compartment id="c" size="1" constant="true"/></listOfCompartments>
    <listOfParameters>
      <parameter id="N" value="2" constant="true"/>
      <parameter id="M" value="2" constant="true"/>
      <parameter id="p" value="1" constant="true">
        <arrays:listOfDimensions>
          <arrays:dimension arrays:size="N" arrays:arrayDimension="0"/>
          <arrays:dimension arrays:size="M" arrays:arrayDimension="1"/>
        </arrays:listOfDimensions>
      </parameter>
    </listOfParameters>
    <listOfInitialAssignments>
      <initialAssignment symbol="p">{_math("<vector><vector><cn>1</cn><cn>2</cn></vector><vector><cn>3</cn></vector></vector>")}</initialAssignment>
    </listOfInitialAssignments>""",
            1,
        ),
        (
            "fail_closed_id_collision",
            """
    <listOfParameters>
      <parameter id="N" value="2" constant="true"/>
      <parameter id="p" value="1" constant="true">
        <arrays:listOfDimensions><arrays:dimension arrays:size="N" arrays:arrayDimension="0"/></arrays:listOfDimensions>
      </parameter>
      <parameter id="p_0" value="5" constant="true"/>
    </listOfParameters>""",
            1,
        ),
        (
            "fail_closed_unsupported_version2",
            """
    <listOfParameters>
      <parameter id="N" value="2" constant="true"/>
      <parameter id="p" value="1" constant="true">
        <arrays:listOfDimensions><arrays:dimension arrays:size="N" arrays:arrayDimension="0"/></arrays:listOfDimensions>
      </parameter>
    </listOfParameters>""",
            2,
        ),
        (
            "fail_closed_exceeds_max_flattened_elements",
            """
    <listOfParameters>
      <parameter id="N" value="1000000" constant="true"/>
      <parameter id="p" value="1" constant="true">
        <arrays:listOfDimensions><arrays:dimension arrays:size="N" arrays:arrayDimension="0"/></arrays:listOfDimensions>
      </parameter>
    </listOfParameters>""",
            1,
        ),
    ]
    for label, body, arr_ver in fail_closed_specs:
        cases.append(
            (
                label,
                _arrays_doc(body, arrays_version=arr_ver),
                {"expect_success": False},
            )
        )
    return cases


# ---------------------------------------------------------------------------
# 3. Fast Reactions QSSA Cases
# ---------------------------------------------------------------------------


def _fast_inline_cases() -> list[tuple[str, str, dict[str, Any]]]:
    """Representative inline fast-reaction QSSA cases (reduced & refused)."""
    cases: list[tuple[str, str, dict[str, Any]]] = []

    # 1. Irreversible depletion: A4 -> A2 fast
    cases.append(
        (
            "irreversible_depletion",
            _fast_doc(f"""
    <listOfCompartments><compartment id="C" size="1" constant="true"/></listOfCompartments>
    <listOfSpecies>
      <species id="A1" compartment="C" initialAmount="2" constant="false"/>
      <species id="A2" compartment="C" initialAmount="3" constant="false"/>
      <species id="A3" compartment="C" initialAmount="4" constant="false"/>
      <species id="A4" compartment="C" initialAmount="1" constant="false"/>
    </listOfSpecies>
    <listOfParameters><parameter id="Kf1" value="1" constant="true"/><parameter id="Kf" value="1" constant="true"/></listOfParameters>
    <listOfReactions>
      <reaction id="reaction1" reversible="false" fast="true">
        <listOfReactants><speciesReference species="A4" stoichiometry="1" constant="true"/></listOfReactants>
        <listOfProducts><speciesReference species="A2" stoichiometry="1" constant="true"/></listOfProducts>
        <kineticLaw>{_math("<apply><times/><ci>A4</ci><ci>C</ci><ci>Kf1</ci></apply>")}</kineticLaw>
      </reaction>
      <reaction id="reaction2" reversible="false" fast="false">
        <listOfReactants><speciesReference species="A1" stoichiometry="1" constant="true"/><speciesReference species="A2" stoichiometry="1" constant="true"/></listOfReactants>
        <listOfProducts><speciesReference species="A3" stoichiometry="1" constant="true"/></listOfProducts>
        <kineticLaw>{_math("<apply><times/><ci>A1</ci><ci>A2</ci><ci>C</ci><ci>Kf</ci></apply>")}</kineticLaw>
      </reaction>
    </listOfReactions>"""),
            {
                "expect_reduced": True,
                "absent_tokens": ("reaction1:",),
                "present_tokens": ("@C:M_A4() 0", "@C:M_A2() 4"),
            },
        )
    )

    # 2. Reversible linear balance: Kf1*A4 - Kr1*A2
    cases.append(
        (
            "reversible_linear_balance",
            _fast_doc(f"""
    <listOfCompartments><compartment id="C" size="1" constant="true"/></listOfCompartments>
    <listOfSpecies>
      <species id="A1" compartment="C" initialAmount="2" constant="false"/>
      <species id="A2" compartment="C" initialAmount="3" constant="false"/>
      <species id="A3" compartment="C" initialAmount="4" constant="false"/>
      <species id="A4" compartment="C" initialAmount="1" constant="false"/>
    </listOfSpecies>
    <listOfParameters>
      <parameter id="Kf1" value="1" constant="true"/><parameter id="Kr1" value="2" constant="true"/>
      <parameter id="Kf" value="1" constant="true"/><parameter id="Kr" value="2" constant="true"/>
    </listOfParameters>
    <listOfReactions>
      <reaction id="fasterReaction" reversible="true" fast="true">
        <listOfReactants><speciesReference species="A4" stoichiometry="1" constant="true"/></listOfReactants>
        <listOfProducts><speciesReference species="A2" stoichiometry="1" constant="true"/></listOfProducts>
        <kineticLaw>{_math("<apply><times/><apply><minus/><apply><times/><ci>Kf1</ci><ci>A4</ci></apply><apply><times/><ci>Kr1</ci><ci>A2</ci></apply></apply><ci>C</ci></apply>")}</kineticLaw>
      </reaction>
      <reaction id="slowerReaction1" reversible="true" fast="false">
        <listOfReactants><speciesReference species="A1" stoichiometry="1" constant="true"/><speciesReference species="A2" stoichiometry="1" constant="true"/></listOfReactants>
        <listOfProducts><speciesReference species="A3" stoichiometry="1" constant="true"/></listOfProducts>
        <kineticLaw>{_math("<apply><times/><apply><minus/><apply><times/><ci>Kf</ci><ci>A1</ci><ci>A2</ci></apply><apply><times/><ci>Kr</ci><ci>A3</ci></apply></apply><ci>C</ci></apply>")}</kineticLaw>
      </reaction>
    </listOfReactions>"""),
            {"expect_reduced": True, "absent_tokens": ("fasterReaction:",)},
        )
    )

    # 3. Bimolecular association A + B <-> C (conserved pools)
    cases.append(
        (
            "bimolecular_association_equilibrium",
            _fast_doc(f"""
    <listOfCompartments><compartment id="cell" size="1" constant="true"/></listOfCompartments>
    <listOfSpecies>
      <species id="A" compartment="cell" initialAmount="1" hasOnlySubstanceUnits="false" boundaryCondition="false" constant="false"/>
      <species id="B" compartment="cell" initialAmount="1" hasOnlySubstanceUnits="false" boundaryCondition="false" constant="false"/>
      <species id="C" compartment="cell" initialAmount="0" hasOnlySubstanceUnits="false" boundaryCondition="false" constant="false"/>
    </listOfSpecies>
    <listOfReactions>
      <reaction id="fast" reversible="true" fast="true">
        <listOfReactants><speciesReference species="A" stoichiometry="1" constant="true"/><speciesReference species="B" stoichiometry="1" constant="true"/></listOfReactants>
        <listOfProducts><speciesReference species="C" stoichiometry="1" constant="true"/></listOfProducts>
        <kineticLaw>{_math("<apply><minus/><apply><times/><ci>A</ci><ci>B</ci></apply><ci>C</ci></apply>")}</kineticLaw>
      </reaction>
      <reaction id="inflow" reversible="false" fast="false">
        <listOfProducts><speciesReference species="A" stoichiometry="1" constant="true"/></listOfProducts>
        <kineticLaw>{_math("<cn>1</cn>")}</kineticLaw>
      </reaction>
    </listOfReactions>"""),
            {
                "expect_reduced": True,
                "absent_tokens": ("  fast:",),
                "present_tokens": ("__fast_pool_a_fast", "__fast_pool_b_fast"),
            },
        )
    )

    # 4. Bimolecular dissociation C <-> A + B
    cases.append(
        (
            "bimolecular_dissociation_equilibrium",
            _fast_doc(f"""
    <listOfCompartments><compartment id="V" size="1" constant="true"/></listOfCompartments>
    <listOfSpecies>
      <species id="C" compartment="V" initialAmount="4" hasOnlySubstanceUnits="true" boundaryCondition="false" constant="false"/>
      <species id="A" compartment="V" initialAmount="1" hasOnlySubstanceUnits="true" boundaryCondition="false" constant="false"/>
      <species id="B" compartment="V" initialAmount="2" hasOnlySubstanceUnits="true" boundaryCondition="false" constant="false"/>
    </listOfSpecies>
    <listOfReactions>
      <reaction id="J_fast" reversible="true" fast="true">
        <listOfReactants><speciesReference species="C" stoichiometry="1" constant="true"/></listOfReactants>
        <listOfProducts><speciesReference species="A" stoichiometry="1" constant="true"/><speciesReference species="B" stoichiometry="1" constant="true"/></listOfProducts>
        <kineticLaw>{_math("<apply><minus/><apply><times/><cn>2</cn><ci>C</ci></apply><apply><times/><cn>1</cn><ci>A</ci><ci>B</ci></apply></apply>")}</kineticLaw>
      </reaction>
      <reaction id="J_slow" reversible="false" fast="false">
        <listOfProducts><speciesReference species="A" stoichiometry="1" constant="true"/></listOfProducts>
        <kineticLaw>{_math("<cn>1</cn>")}</kineticLaw>
      </reaction>
    </listOfReactions>"""),
            {
                "expect_reduced": True,
                "present_tokens": ("__fast_pool_a_J_fast", "__fast_pool_b_J_fast"),
            },
        )
    )

    # 5. Homodimerization 2A <-> C
    cases.append(
        (
            "homodimer_equilibrium",
            _fast_doc(f"""
    <listOfCompartments><compartment id="V" size="1" constant="true"/></listOfCompartments>
    <listOfSpecies>
      <species id="A" compartment="V" initialAmount="2" hasOnlySubstanceUnits="true" boundaryCondition="false" constant="false"/>
      <species id="C" compartment="V" initialAmount="3" hasOnlySubstanceUnits="true" boundaryCondition="false" constant="false"/>
    </listOfSpecies>
    <listOfReactions>
      <reaction id="J_fast" reversible="true" fast="true">
        <listOfReactants><speciesReference species="A" stoichiometry="2" constant="true"/></listOfReactants>
        <listOfProducts><speciesReference species="C" stoichiometry="1" constant="true"/></listOfProducts>
        <kineticLaw>{_math("<apply><minus/><apply><times/><cn>2</cn><apply><power/><ci>A</ci><cn>2</cn></apply></apply><apply><times/><cn>6</cn><ci>C</ci></apply></apply>")}</kineticLaw>
      </reaction>
      <reaction id="J_slow" reversible="false" fast="false">
        <listOfProducts><speciesReference species="A" stoichiometry="1" constant="true"/></listOfProducts>
        <kineticLaw>{_math("<cn>1</cn>")}</kineticLaw>
      </reaction>
    </listOfReactions>"""),
            {"expect_reduced": True, "present_tokens": ("__fast_pool_J_fast",)},
        )
    )

    # 6. Bimolecular exchange A + B <-> C + D
    cases.append(
        (
            "bimolecular_exchange_equilibrium",
            _fast_doc(f"""
    <listOfCompartments><compartment id="V" size="1" constant="true"/></listOfCompartments>
    <listOfSpecies>
      <species id="A" compartment="V" initialAmount="3" hasOnlySubstanceUnits="true" boundaryCondition="false" constant="false"/>
      <species id="B" compartment="V" initialAmount="2" hasOnlySubstanceUnits="true" boundaryCondition="false" constant="false"/>
      <species id="C" compartment="V" initialAmount="1" hasOnlySubstanceUnits="true" boundaryCondition="false" constant="false"/>
      <species id="D" compartment="V" initialAmount="1" hasOnlySubstanceUnits="true" boundaryCondition="false" constant="false"/>
    </listOfSpecies>
    <listOfReactions>
      <reaction id="J_ex" reversible="true" fast="true">
        <listOfReactants><speciesReference species="A" stoichiometry="1" constant="true"/><speciesReference species="B" stoichiometry="1" constant="true"/></listOfReactants>
        <listOfProducts><speciesReference species="C" stoichiometry="1" constant="true"/><speciesReference species="D" stoichiometry="1" constant="true"/></listOfProducts>
        <kineticLaw>{_math("<apply><minus/><apply><times/><cn>2</cn><ci>A</ci><ci>B</ci></apply><apply><times/><cn>1</cn><ci>C</ci><ci>D</ci></apply></apply>")}</kineticLaw>
      </reaction>
      <reaction id="J_in" reversible="false" fast="false">
        <listOfProducts><speciesReference species="A" stoichiometry="1" constant="true"/></listOfProducts>
        <kineticLaw>{_math("<cn>0.5</cn>")}</kineticLaw>
      </reaction>
    </listOfReactions>"""),
            {
                "expect_reduced": True,
                "present_tokens": (
                    "__fast_pool_p_J_ex",
                    "__fast_pool_q_J_ex",
                    "__fast_pool_r_J_ex",
                ),
            },
        )
    )

    # 7. Coupled reversible linear fast chain A <-> B <-> C
    cases.append(
        (
            "coupled_reversible_linear_chain",
            _fast_doc(f"""
    <listOfCompartments><compartment id="V" size="1" constant="true"/></listOfCompartments>
    <listOfSpecies>
      <species id="A" compartment="V" initialAmount="6" hasOnlySubstanceUnits="true" boundaryCondition="false" constant="false"/>
      <species id="B" compartment="V" initialAmount="2" hasOnlySubstanceUnits="true" boundaryCondition="false" constant="false"/>
      <species id="C" compartment="V" initialAmount="2" hasOnlySubstanceUnits="true" boundaryCondition="false" constant="false"/>
    </listOfSpecies>
    <listOfReactions>
      <reaction id="J1" reversible="true" fast="true">
        <listOfReactants><speciesReference species="A" stoichiometry="1" constant="true"/></listOfReactants>
        <listOfProducts><speciesReference species="B" stoichiometry="1" constant="true"/></listOfProducts>
        <kineticLaw>{_math("<apply><minus/><apply><times/><cn>2</cn><ci>A</ci></apply><apply><times/><cn>1</cn><ci>B</ci></apply></apply>")}</kineticLaw>
      </reaction>
      <reaction id="J2" reversible="true" fast="true">
        <listOfReactants><speciesReference species="B" stoichiometry="1" constant="true"/></listOfReactants>
        <listOfProducts><speciesReference species="C" stoichiometry="1" constant="true"/></listOfProducts>
        <kineticLaw>{_math("<apply><minus/><apply><times/><cn>3</cn><ci>B</ci></apply><apply><times/><cn>2</cn><ci>C</ci></apply></apply>")}</kineticLaw>
      </reaction>
      <reaction id="J_slow" reversible="false" fast="false">
        <listOfReactants><speciesReference species="C" stoichiometry="1" constant="true"/></listOfReactants>
        <kineticLaw>{_math("<apply><times/><cn>0.5</cn><ci>C</ci></apply>")}</kineticLaw>
      </reaction>
    </listOfReactions>"""),
            {"expect_reduced": True, "present_tokens": ("__fast_pool_J1",)},
        )
    )

    # 8. Time-varying sign switching rule + event sets balance constant + event changes stoichiometry
    cases.append(
        (
            "time_varying_sign_switching_rule",
            _fast_doc(f"""
    <listOfCompartments><compartment id="C" size="1" constant="true"/></listOfCompartments>
    <listOfSpecies>
      <species id="S1" compartment="C" initialAmount="1" hasOnlySubstanceUnits="false" boundaryCondition="false" constant="false"/>
      <species id="S2" compartment="C" initialAmount="0.5" hasOnlySubstanceUnits="false" boundaryCondition="false" constant="false"/>
      <species id="S3" compartment="C" initialAmount="0" hasOnlySubstanceUnits="false" boundaryCondition="false" constant="false"/>
    </listOfSpecies>
    <listOfParameters><parameter id="k" value="1" constant="false"/><parameter id="k2" value="0.3" constant="true"/><parameter id="k3" value="0.2" constant="true"/></listOfParameters>
    <listOfRules><assignmentRule variable="k">{_math(f"<apply><minus/><cn>1.2</cn>{TIME_CSYMBOL}</apply>")}</assignmentRule></listOfRules>
    <listOfReactions>
      <reaction id="fast" reversible="false" fast="true">
        <listOfReactants><speciesReference species="S1" stoichiometry="1" constant="true"/></listOfReactants>
        <listOfProducts><speciesReference species="S2" stoichiometry="1" constant="true"/></listOfProducts>
        <kineticLaw>{_math("<apply><times/><ci>k</ci><ci>S1</ci><ci>S2</ci><ci>C</ci></apply>")}</kineticLaw>
      </reaction>
      <reaction id="slow2" reversible="false" fast="false">
        <listOfReactants><speciesReference species="S2" stoichiometry="1" constant="true"/></listOfReactants>
        <listOfProducts><speciesReference species="S3" stoichiometry="1" constant="true"/></listOfProducts>
        <kineticLaw>{_math("<apply><times/><ci>k2</ci><ci>S2</ci><ci>C</ci></apply>")}</kineticLaw>
      </reaction>
      <reaction id="slow3" reversible="false" fast="false">
        <listOfReactants><speciesReference species="S3" stoichiometry="1" constant="true"/></listOfReactants>
        <listOfProducts><speciesReference species="S1" stoichiometry="1" constant="true"/></listOfProducts>
        <kineticLaw>{_math("<apply><times/><ci>k3</ci><ci>S3</ci><ci>C</ci></apply>")}</kineticLaw>
      </reaction>
    </listOfReactions>"""),
            {"expect_reduced": True, "absent_tokens": ("  fast:",)},
        )
    )
    cases.append(
        (
            "time_varying_event_sets_balance_constant",
            _fast_doc(f"""
    <listOfCompartments><compartment id="C" size="2" constant="true"/></listOfCompartments>
    <listOfSpecies>
      <species id="S1" compartment="C" initialAmount="1" hasOnlySubstanceUnits="false" boundaryCondition="false" constant="false"/>
      <species id="S2" compartment="C" initialAmount="3" hasOnlySubstanceUnits="false" boundaryCondition="false" constant="false"/>
      <species id="S3" compartment="C" initialAmount="0" hasOnlySubstanceUnits="false" boundaryCondition="false" constant="false"/>
    </listOfSpecies>
    <listOfParameters><parameter id="kf" value="1" constant="false"/><parameter id="kr" value="2" constant="true"/><parameter id="k2" value="0.5" constant="true"/></listOfParameters>
    <listOfReactions>
      <reaction id="fast" reversible="false" fast="true">
        <listOfReactants><speciesReference species="S1" stoichiometry="1" constant="true"/></listOfReactants>
        <listOfProducts><speciesReference species="S2" stoichiometry="1" constant="true"/></listOfProducts>
        <kineticLaw>{_math("<apply><times/><apply><minus/><apply><times/><ci>kf</ci><ci>S1</ci></apply><apply><times/><ci>kr</ci><ci>S2</ci></apply></apply><ci>C</ci></apply>")}</kineticLaw>
      </reaction>
      <reaction id="slow" reversible="false" fast="false">
        <listOfReactants><speciesReference species="S2" stoichiometry="1" constant="true"/></listOfReactants>
        <listOfProducts><speciesReference species="S3" stoichiometry="1" constant="true"/></listOfProducts>
        <kineticLaw>{_math("<apply><times/><ci>k2</ci><ci>S2</ci><ci>C</ci></apply>")}</kineticLaw>
      </reaction>
    </listOfReactions>
    <listOfEvents>
      <event id="E1" useValuesFromTriggerTime="true">
        <trigger initialValue="true" persistent="true">{_math(f"<apply><geq/>{TIME_CSYMBOL}<cn>1.75</cn></apply>")}</trigger>
        <listOfEventAssignments><eventAssignment variable="kf">{_math("<cn>4</cn>")}</eventAssignment></listOfEventAssignments>
      </event>
    </listOfEvents>"""),
            {
                "expect_reduced": True,
                "present_tokens": ('setParameter("kf", "4")', "__fast_pool_fast_amt"),
            },
        )
    )
    cases.append(
        (
            "time_varying_event_changes_stoichiometry",
            _fast_doc(f"""
    <listOfCompartments><compartment id="C" size="1" constant="true"/></listOfCompartments>
    <listOfSpecies>
      <species id="S1" compartment="C" initialAmount="1" hasOnlySubstanceUnits="false" boundaryCondition="false" constant="false"/>
      <species id="S2" compartment="C" initialAmount="0" hasOnlySubstanceUnits="false" boundaryCondition="false" constant="false"/>
      <species id="S3" compartment="C" initialAmount="0" hasOnlySubstanceUnits="false" boundaryCondition="false" constant="false"/>
    </listOfSpecies>
    <listOfParameters><parameter id="k" value="1" constant="true"/><parameter id="k2" value="0.4" constant="true"/><parameter id="k3" value="0.3" constant="true"/></listOfParameters>
    <listOfReactions>
      <reaction id="fast" reversible="false" fast="true">
        <listOfReactants><speciesReference species="S1" stoichiometry="1" constant="true"/></listOfReactants>
        <listOfProducts><speciesReference id="sr" species="S2" stoichiometry="2" constant="false"/></listOfProducts>
        <kineticLaw>{_math("<apply><times/><ci>k</ci><ci>S1</ci><ci>C</ci></apply>")}</kineticLaw>
      </reaction>
      <reaction id="slow2" reversible="false" fast="false">
        <listOfReactants><speciesReference species="S2" stoichiometry="1" constant="true"/></listOfReactants>
        <listOfProducts><speciesReference species="S3" stoichiometry="1" constant="true"/></listOfProducts>
        <kineticLaw>{_math("<apply><times/><ci>k2</ci><ci>S2</ci><ci>C</ci></apply>")}</kineticLaw>
      </reaction>
      <reaction id="slow3" reversible="false" fast="false">
        <listOfReactants><speciesReference species="S3" stoichiometry="1" constant="true"/></listOfReactants>
        <listOfProducts><speciesReference species="S1" stoichiometry="1" constant="true"/></listOfProducts>
        <kineticLaw>{_math("<apply><times/><ci>k3</ci><ci>S3</ci><ci>C</ci></apply>")}</kineticLaw>
      </reaction>
    </listOfReactions>
    <listOfEvents>
      <event id="E1" useValuesFromTriggerTime="true">
        <trigger initialValue="true" persistent="true">{_math(f"<apply><geq/>{TIME_CSYMBOL}<cn>1.25</cn></apply>")}</trigger>
        <listOfEventAssignments><eventAssignment variable="sr">{_math("<cn>1</cn>")}</eventAssignment></listOfEventAssignments>
      </event>
    </listOfEvents>"""),
            {"expect_reduced": True, "absent_tokens": ("  fast:",)},
        )
    )

    # 9. Delay history on fast species (SSTS 01539 style)
    cases.append(
        (
            "delay_history_fast_species",
            _fast_doc(f"""
    <listOfCompartments><compartment id="C" size="1" constant="true"/></listOfCompartments>
    <listOfSpecies>
      <species id="S1" compartment="C" initialAmount="2" constant="false"/>
      <species id="S2" compartment="C" initialAmount="3" constant="false"/>
    </listOfSpecies>
    <listOfParameters><parameter id="P1" value="0" constant="false"/></listOfParameters>
    <listOfReactions>
      <reaction id="J0" reversible="true" fast="true">
        <listOfReactants><speciesReference species="S1" stoichiometry="1" constant="true"/></listOfReactants>
        <listOfProducts><speciesReference species="S2" stoichiometry="1" constant="true"/></listOfProducts>
        <kineticLaw>{_math("<apply><times/><ci>S1</ci><cn>1</cn></apply>")}</kineticLaw>
      </reaction>
    </listOfReactions>
    <listOfRules>
      <assignmentRule variable="P1">{_math("<apply><delay/><ci>S1</ci><cn>1.5</cn></apply>")}</assignmentRule>
    </listOfRules>"""),
            {
                "expect_reduced": True,
                "present_tokens": ("P1() = if(time() <= 1.5, 2, (0))", "@C:M_S2() 5"),
            },
        )
    )

    # 10. Refused / approximated fast reactions (fail-closed diagnostics)
    cases.append(
        (
            "refused_unconverted_species_in_rate",
            _fast_doc(f"""
    <listOfCompartments><compartment id="C" size="1" constant="true"/></listOfCompartments>
    <listOfSpecies>
      <species id="A4" compartment="C" initialAmount="1" constant="false"/>
      <species id="A2" compartment="C" initialAmount="3" constant="false"/>
      <species id="A5" compartment="C" initialAmount="2" constant="false"/>
    </listOfSpecies>
    <listOfParameters><parameter id="Kf1" value="1" constant="true"/></listOfParameters>
    <listOfReactions>
      <reaction id="fasterReaction" reversible="true" fast="true">
        <listOfReactants><speciesReference species="A4" stoichiometry="1" constant="true"/></listOfReactants>
        <listOfProducts><speciesReference species="A2" stoichiometry="1" constant="true"/></listOfProducts>
        <kineticLaw>{_math("<apply><times/><ci>Kf1</ci><ci>A4</ci><ci>A5</ci></apply>")}</kineticLaw>
      </reaction>
    </listOfReactions>"""),
            {
                "expect_reduced": False,
                "expect_lossy": True,
                "present_tokens": ("fasterReaction:",),
            },
        )
    )
    cases.append(
        (
            "refused_coupled_nonlinear_fast",
            _fast_doc(f"""
    <listOfCompartments><compartment id="V" size="1" constant="true"/></listOfCompartments>
    <listOfSpecies>
      <species id="A" compartment="V" initialAmount="2" hasOnlySubstanceUnits="true" constant="false"/>
      <species id="B" compartment="V" initialAmount="2" hasOnlySubstanceUnits="true" constant="false"/>
      <species id="C" compartment="V" initialAmount="1" hasOnlySubstanceUnits="true" constant="false"/>
      <species id="D" compartment="V" initialAmount="2" hasOnlySubstanceUnits="true" constant="false"/>
      <species id="E" compartment="V" initialAmount="1" hasOnlySubstanceUnits="true" constant="false"/>
    </listOfSpecies>
    <listOfReactions>
      <reaction id="J1" reversible="true" fast="true">
        <listOfReactants><speciesReference species="A" stoichiometry="1" constant="true"/><speciesReference species="B" stoichiometry="1" constant="true"/></listOfReactants>
        <listOfProducts><speciesReference species="C" stoichiometry="1" constant="true"/></listOfProducts>
        <kineticLaw>{_math("<apply><minus/><apply><times/><ci>A</ci><ci>B</ci></apply><ci>C</ci></apply>")}</kineticLaw>
      </reaction>
      <reaction id="J2" reversible="true" fast="true">
        <listOfReactants><speciesReference species="C" stoichiometry="1" constant="true"/><speciesReference species="D" stoichiometry="1" constant="true"/></listOfReactants>
        <listOfProducts><speciesReference species="E" stoichiometry="1" constant="true"/></listOfProducts>
        <kineticLaw>{_math("<apply><minus/><apply><times/><ci>C</ci><ci>D</ci></apply><ci>E</ci></apply>")}</kineticLaw>
      </reaction>
    </listOfReactions>"""),
            {"expect_reduced": False, "expect_lossy": True},
        )
    )

    # 11. Level-dependent fast diagnostic citations (L3V2, L3V1, L2V1, L2V5)
    for lvl, ver, cite in (
        (3, 2, "SBML Level 3 Version 2 Core Sec. 4.11 removed the fast attribute"),
        (3, 1, "SBML Level 3 Version 1 Core Sec. 4.11"),
        (2, 1, "SBML Level 2 Sec. 4.9"),
        (2, 5, "SBML Level 2 Sec. 4.13"),
    ):
        cases.append(
            (
                f"citation_l{lvl}v{ver}",
                _fast_doc(
                    f"""
    <listOfCompartments><compartment id="c" size="1" constant="true"/></listOfCompartments>
    <listOfSpecies>
      <species id="S1" compartment="c" initialAmount="1" hasOnlySubstanceUnits="true" constant="false"/>
      <species id="S2" compartment="c" initialAmount="0" hasOnlySubstanceUnits="true" constant="false"/>
    </listOfSpecies>
    <listOfParameters><parameter id="k" value="1" constant="true"/></listOfParameters>
    <listOfReactions>
      <reaction id="R1" reversible="false" fast="true">
        <listOfReactants><speciesReference species="S1" stoichiometry="1" constant="true"/></listOfReactants>
        <listOfProducts><speciesReference species="S2" stoichiometry="1" constant="true"/></listOfProducts>
        <kineticLaw>{_math("<apply><times/><ci>k</ci><ci>S1</ci></apply>")}</kineticLaw>
      </reaction>
    </listOfReactions>""",
                    level=lvl,
                    version=ver,
                ),
                {"expect_reduced": True, "expect_citation": cite},
            )
        )
    return cases


def _ssts_fast_cases() -> list[dict[str, Any]]:
    if not SSTS_DIR.is_dir():
        return []
    all_sem = _case_files(SSTS_DIR, ["semantic"])
    return [
        c
        for c in all_sem
        if 'fast="true"' in Path(c["path"]).read_text(encoding="utf-8", errors="ignore")
    ]


_FAST_BIOMODEL_IDS = (
    "BIOMD0000000137",
    "BIOMD0000000424",
    "BIOMD0000000490",
    "BIOMD0000000512",
    "BIOMD0000000588",
)


def _fast_biomodel_cases() -> list[tuple[str, str]]:
    if not CURATED_BUNDLE_TARBALL.is_file() or not CURATED_BUNDLE_MANIFEST.is_file():
        return []
    manifest = json.loads(CURATED_BUNDLE_MANIFEST.read_text(encoding="utf-8"))
    by_id = {
        r["id"]: r["payload_path"]
        for r in manifest.get("records", [])
        if r.get("id") in _FAST_BIOMODEL_IDS and r.get("payload_path")
    }
    cases: list[tuple[str, str]] = []
    with tarfile.open(CURATED_BUNDLE_TARBALL, "r:gz") as tf:
        for mid in _FAST_BIOMODEL_IDS:
            pp = by_id.get(mid)
            if not pp:
                continue
            f = tf.extractfile(pp)
            if f is not None:
                cases.append((mid, f.read().decode("utf-8")))
    return cases


# ---------------------------------------------------------------------------
# 4. FBC Guard Cases
# ---------------------------------------------------------------------------


_FBC_FRACTIONAL_MODEL = f"""<sbml xmlns="{CORE_L3V2_NS}"
    xmlns:fbc="{FBC_NS}">
  <model id="fbc_fractional_stoichiometry">
    <listOfCompartments>
      <compartment id="C" size="1" constant="true"/>
    </listOfCompartments>
    <listOfSpecies>
      <species id="S1" compartment="C" initialAmount="1"
               hasOnlySubstanceUnits="true" constant="false"/>
      <species id="S2" compartment="C" initialAmount="0"
               hasOnlySubstanceUnits="true" constant="false"/>
    </listOfSpecies>
    <listOfReactions>
      <reaction id="J0" reversible="false">
        <listOfReactants>
          <speciesReference species="S1" stoichiometry="0.4" constant="true"/>
        </listOfReactants>
        <listOfProducts>
          <speciesReference species="S2" stoichiometry="1" constant="true"/>
        </listOfProducts>
        <kineticLaw>
          <math xmlns="{MATHML_NS}"><cn> 0.5 </cn></math>
        </kineticLaw>
      </reaction>
    </listOfReactions>
    <fbc:listOfFluxBounds>
      <fbc:fluxBound operation="lessEqual" value="10" reaction="J0"/>
    </fbc:listOfFluxBounds>
  </model>
</sbml>"""


def _ssts_fbc_cases() -> list[dict[str, Any]]:
    if not SSTS_DIR.is_dir():
        return []
    all_sem = _case_files(SSTS_DIR, ["semantic"])
    by_id = {c["id"]: c for c in all_sem}
    return [by_id[cid] for cid in ("01191", "01195", "01628") if cid in by_id]


# ---------------------------------------------------------------------------
# SSTS ODE parity verification helper for fast reactions
# ---------------------------------------------------------------------------


def _verify_ssts_fast_ode_parity(
    case: dict[str, Any],
    *,
    atomized_res: dict[str, Any],
    parsed: Any,
    work_dir: Path,
    label: str,
) -> str:
    try:
        ref = _read_reference_case(case)
    except OfficialReferenceUnsupported:
        return "unsupported"

    limitations = [
        *(
            [
                w["message"]
                for w in atomized_res["import_warnings"]
                if w["severity"] in {"dropped", "approximated"}
            ]
            if atomized_res.get("has_lossy_warnings")
            else []
        ),
        *_event_translation_limitations(atomized_res["bngl"]),
    ]
    if limitations:
        return "limitation"

    class _AtomizedShim:
        def __init__(self, res: dict[str, Any]):
            self.bngl = res["bngl"]
            self.observable_map = res["observable_map"]
            self.reaction_rate_functions = res["reaction_rate_functions"]

    cpp_model = _bionetgen_cpp.parse_string(atomized_res["bngl"])
    network = _bionetgen_cpp.generate_network(cpp_model, max_iter=100)
    comparison = _compare_case_to_reference(
        case,
        cpp_model,
        atomized_res["bngl"],
        parsed,
        _AtomizedShim(atomized_res),
        ref,
        _bionetgen_cpp,
        work_dir,
        network,
    )
    assert (
        comparison["status"] == "passed"
    ), f"[{label}] SSTS fast reaction ODE parity failed: {comparison}"
    return "passed"


# ---------------------------------------------------------------------------
# Stage 5 Differential Tests (C++ _bionetgen_cpp.atomize_sbml vs Python)
# ---------------------------------------------------------------------------

_MULTI_CASES = _multi_cases()
_EXTERNAL_MULTI_CASES = _discover_external_multi_models()
_ARRAYS_CASES = _arrays_cases()
_FAST_INLINE_CASES = _fast_inline_cases()
_SSTS_FAST_CASES = _ssts_fast_cases()
_FAST_BIOMODEL_CASES = _fast_biomodel_cases()
_SSTS_FBC_CASES = _ssts_fbc_cases()


@pytest.mark.parametrize(
    ("case_id", "sbml_xml", "_meta"),
    _MULTI_CASES,
    ids=[c[0] for c in _MULTI_CASES],
)
def test_stage5_diff_multi_inline_cases(
    case_id: str, sbml_xml: str, _meta: dict[str, Any]
) -> None:
    logger.setQuietMode(True)
    try:
        _compare_stage5_case(
            sbml_xml,
            feature="multi",
            options={"atomize": False},
            label=f"multi/{case_id}",
            check_multi_model=True,
        )
    finally:
        logger.setQuietMode(False)


def test_stage5_diff_multi_validation_fixture() -> None:
    if not MULTI_VALIDATION_FIXTURE.is_file():
        raise AssertionError(
            f"Multi validation fixture missing: {MULTI_VALIDATION_FIXTURE}"
        )
    xml = MULTI_VALIDATION_FIXTURE.read_text(encoding="utf-8")
    logger.setQuietMode(True)
    try:
        _compare_stage5_case(
            xml,
            feature="multi",
            options={"atomize": False},
            source_path=MULTI_VALIDATION_FIXTURE,
            label="multi/validation_sbmlmulti",
            check_multi_model=True,
        )
    finally:
        logger.setQuietMode(False)


def test_stage5_diff_multi_external_ssts_and_biomodels() -> None:
    _require_cpp_stage5("multi")
    if not _EXTERNAL_MULTI_CASES:
        return  # optional external corpus unavailable
    logger.setQuietMode(True)
    try:
        for label, xml, path in _EXTERNAL_MULTI_CASES:
            _compare_stage5_case(
                xml,
                feature="multi",
                options={"atomize": False},
                source_path=path,
                label=label,
                check_multi_model=True,
            )
    finally:
        logger.setQuietMode(False)


@pytest.mark.parametrize(
    ("case_id", "sbml_xml", "_meta"),
    _ARRAYS_CASES,
    ids=[c[0] for c in _ARRAYS_CASES],
)
def test_stage5_diff_arrays_inline_cases(
    case_id: str, sbml_xml: str, _meta: dict[str, Any]
) -> None:
    logger.setQuietMode(True)
    try:
        _compare_stage5_case(
            sbml_xml,
            feature="arrays",
            options={"atomize": False},
            label=f"arrays/{case_id}",
        )
    finally:
        logger.setQuietMode(False)


@pytest.mark.parametrize(
    ("case_id", "sbml_xml", "_meta"),
    _FAST_INLINE_CASES,
    ids=[c[0] for c in _FAST_INLINE_CASES],
)
def test_stage5_diff_fast_inline_cases(
    case_id: str, sbml_xml: str, _meta: dict[str, Any]
) -> None:
    logger.setQuietMode(True)
    try:
        _compare_stage5_case(
            sbml_xml,
            feature="fast_reactions",
            options={"atomize": False, "t_end": 3.0, "n_steps": 30},
            label=f"fast/{case_id}",
        )
    finally:
        logger.setQuietMode(False)


@pytest.mark.parametrize(
    "case",
    _SSTS_FAST_CASES,
    ids=lambda c: f"{c['category']}/{c['id']}-{c['version']}",
)
def test_stage5_diff_fast_ssts_and_ode_parity(
    case: dict[str, Any], tmp_path: Path
) -> None:
    if not SSTS_DIR.is_dir():
        return  # optional external corpus unavailable
    case_path = Path(case["path"])
    xml = case_path.read_text(encoding="utf-8")
    label = f"ssts_fast/{case['id']}-{case['version']}"

    logger.setQuietMode(True)
    try:
        parsed = SBMLParser().parse(xml, source_path=case_path)
        try:
            ref = _read_reference_case(case)
            t_end = ref["start"] + ref["duration"]
            n_steps = ref["steps"]
        except OfficialReferenceUnsupported:
            t_end = 10.0
            n_steps = 100

        _, cpp_res = _compare_stage5_case(
            xml,
            feature="fast_reactions",
            options={"atomize": False, "t_end": t_end, "n_steps": n_steps},
            source_path=case_path,
            label=label,
        )
        assert cpp_res["success"], f"[{label}] atomization failed: {cpp_res['error']}"
        status = _verify_ssts_fast_ode_parity(
            case,
            atomized_res=cpp_res,
            parsed=parsed,
            work_dir=tmp_path,
            label=label,
        )
        assert status == "passed"
    finally:
        logger.setQuietMode(False)


@pytest.mark.parametrize(
    ("model_id", "xml"),
    _FAST_BIOMODEL_CASES,
    ids=[c[0] for c in _FAST_BIOMODEL_CASES],
)
def test_stage5_diff_fast_biomodels(model_id: str, xml: str) -> None:
    logger.setQuietMode(True)
    try:
        _compare_stage5_case(
            xml,
            feature="fast_reactions",
            options={"atomize": False},
            label=f"fast_biomodel/{model_id}",
        )
    finally:
        logger.setQuietMode(False)


def test_stage5_diff_fbc_guard_and_ssts() -> None:
    logger.setQuietMode(True)
    try:
        _, cpp_inline = _compare_stage5_case(
            _FBC_FRACTIONAL_MODEL,
            feature="fbc",
            options={"atomize": False},
            label="fbc/inline_fractional",
        )
        assert cpp_inline["unsupported_packages"] == ["fbc"]
        assert cpp_inline["has_lossy_warnings"] is True
        assert "J0_consume_S1:" not in cpp_inline["bngl"]
        assert "J0_produce_S2:" not in cpp_inline["bngl"]

        for case in _SSTS_FBC_CASES:
            case_path = Path(case["path"])
            xml = case_path.read_text(encoding="utf-8")
            _, cpp_res = _compare_stage5_case(
                xml,
                feature="fbc",
                options={"atomize": False},
                source_path=case_path,
                label=f"fbc/ssts_{case['id']}",
            )
            assert cpp_res["unsupported_packages"] == ["fbc"]
            assert cpp_res["has_lossy_warnings"] is True

        biomd1046 = BIOMODELS_DIR / "BIOMD0000001046.xml"
        if biomd1046.is_file():
            _, cpp_bm = _compare_stage5_case(
                biomd1046.read_text(encoding="utf-8"),
                feature="fbc",
                options={"atomize": False},
                source_path=biomd1046,
                label="fbc/BIOMD0000001046",
            )
            assert cpp_bm["unsupported_packages"] == ["fbc"]
            assert cpp_bm["has_lossy_warnings"] is True
    finally:
        logger.setQuietMode(False)


# ---------------------------------------------------------------------------
# Python Baseline Tests (always run even before C++ Stage 5 lands)
# ---------------------------------------------------------------------------


def test_stage5_python_baseline_multi_cases() -> None:
    assert len(_MULTI_CASES) >= 18
    logger.setQuietMode(True)
    try:
        for case_id, xml, meta in _MULTI_CASES:
            res = _py_atomize_sbml(xml, options={"atomize": False})
            assert res["success"], (case_id, res["error"])
            mm = res["multi_model"]
            assert mm is not None, case_id
            assert mm["multi_executable"] is meta["expect_executable"], (
                case_id,
                res["import_warnings"],
            )
            if meta.get("expect_lossy"):
                assert res["has_lossy_warnings"] is True, (
                    case_id,
                    res["import_warnings"],
                )
            for tok in meta.get("expect_substrings", ()):
                assert tok in res["bngl"], (case_id, tok)
    finally:
        logger.setQuietMode(False)


def test_stage5_python_baseline_multi_validation_fixture() -> None:
    if not MULTI_VALIDATION_FIXTURE.is_file():
        raise AssertionError(
            f"Multi validation fixture missing: {MULTI_VALIDATION_FIXTURE}"
        )
    xml = MULTI_VALIDATION_FIXTURE.read_text(encoding="utf-8")
    logger.setQuietMode(True)
    try:
        res = _py_atomize_sbml(
            xml, options={"atomize": False}, source_path=MULTI_VALIDATION_FIXTURE
        )
        assert res["success"], res["error"]
        assert res["multi_model"]["multi_executable"] is True
        assert len(res["multi_model"]["multi_species_patterns"]) == 13
        assert "M_L(r,r,r)" in res["bngl"]
        assert "M_L(r,r,r!1).M_R(l!1,l!?)" in res["bngl"]
    finally:
        logger.setQuietMode(False)


def test_stage5_python_baseline_arrays_cases() -> None:
    assert len(_ARRAYS_CASES) >= 15
    logger.setQuietMode(True)
    try:
        for case_id, xml, meta in _ARRAYS_CASES:
            res = _py_atomize_sbml(xml, options={"atomize": False})
            if meta["expect_success"]:
                assert res["success"], (case_id, res["error"])
                assert res["bngl"], case_id
                for tok in meta.get("expect_substrings", ()):
                    assert tok in res["bngl"], (case_id, tok)
            else:
                assert not res["success"], (case_id, "expected fail-closed failure")
                assert res["error"], case_id
    finally:
        logger.setQuietMode(False)


def test_stage5_python_baseline_fast_inline_cases() -> None:
    assert len(_FAST_INLINE_CASES) >= 15
    logger.setQuietMode(True)
    try:
        for case_id, xml, meta in _FAST_INLINE_CASES:
            res = _py_atomize_sbml(
                xml, options={"atomize": False, "t_end": 3.0, "n_steps": 30}
            )
            assert res["success"], (case_id, res["error"])
            fast_ws = [
                w for w in res["import_warnings"] if w["category"] == "fastReaction"
            ]
            assert fast_ws, (case_id, res["import_warnings"])
            if meta.get("expect_reduced"):
                assert all(w["severity"] == "info" for w in fast_ws), (case_id, fast_ws)
            if meta.get("expect_lossy"):
                assert res["has_lossy_warnings"] is True, (case_id, fast_ws)
                assert any(w["severity"] == "approximated" for w in fast_ws), (
                    case_id,
                    fast_ws,
                )
            if "expect_citation" in meta:
                assert any(meta["expect_citation"] in w["message"] for w in fast_ws), (
                    case_id,
                    fast_ws,
                )
            for tok in meta.get("present_tokens", ()):
                assert tok in res["bngl"], (case_id, tok)
            for tok in meta.get("absent_tokens", ()):
                assert tok not in res["bngl"], (case_id, tok)
    finally:
        logger.setQuietMode(False)


def test_stage5_python_baseline_fast_ssts_and_ode_parity(tmp_path: Path) -> None:
    if not SSTS_DIR.is_dir():
        return  # optional external corpus unavailable
    assert len(_SSTS_FAST_CASES) == 35

    logger.setQuietMode(True)
    counts = {"passed": 0, "limitation": 0, "unsupported": 0}
    try:
        for case in _SSTS_FAST_CASES:
            case_path = Path(case["path"])
            xml = case_path.read_text(encoding="utf-8")
            parsed = SBMLParser().parse(xml, source_path=case_path)
            ref = _read_reference_case(case)
            py_res = _py_atomize_sbml(
                xml,
                options={
                    "atomize": False,
                    "t_end": ref["start"] + ref["duration"],
                    "n_steps": ref["steps"],
                },
                source_path=case_path,
            )
            assert py_res["success"], (case["id"], py_res["error"])
            status = _verify_ssts_fast_ode_parity(
                case,
                atomized_res=py_res,
                parsed=parsed,
                work_dir=tmp_path,
                label=f"py_ssts_fast/{case['id']}",
            )
            counts[status] += 1
    finally:
        logger.setQuietMode(False)

    assert counts["passed"] == 35, counts
    assert counts["limitation"] == 0, counts


def test_stage5_python_baseline_fast_biomodels() -> None:
    if not CURATED_BUNDLE_TARBALL.is_file():
        return  # optional external corpus unavailable
    assert len(_FAST_BIOMODEL_CASES) == len(_FAST_BIOMODEL_IDS)

    logger.setQuietMode(True)
    try:
        for model_id, xml in _FAST_BIOMODEL_CASES:
            res = _py_atomize_sbml(xml, options={"atomize": False})
            assert res["success"], (model_id, res["error"])
            assert res["bngl"], model_id
            assert any(
                w["category"] == "fastReaction" for w in res["import_warnings"]
            ), model_id
    finally:
        logger.setQuietMode(False)


def test_stage5_python_baseline_fbc_guard_and_ssts() -> None:
    logger.setQuietMode(True)
    try:
        inline_res = _py_atomize_sbml(_FBC_FRACTIONAL_MODEL, options={"atomize": False})
        assert inline_res["success"], inline_res["error"]
        assert inline_res["unsupported_packages"] == ["fbc"]
        assert inline_res["has_lossy_warnings"] is True
        assert "J0_consume_S1:" not in inline_res["bngl"]
        assert "J0_produce_S2:" not in inline_res["bngl"]
        assert any(
            w["category"] == "stoichiometry" and "FBC semantics" in w["message"]
            for w in inline_res["import_warnings"]
        ), inline_res["import_warnings"]

        if SSTS_DIR.is_dir():
            assert len(_SSTS_FBC_CASES) == 3
            for case in _SSTS_FBC_CASES:
                case_path = Path(case["path"])
                res = _py_atomize_sbml(
                    case_path.read_text(encoding="utf-8"),
                    options={"atomize": False},
                    source_path=case_path,
                )
                assert res["success"], (case["id"], res["error"])
                assert res["unsupported_packages"] == ["fbc"], case["id"]
                assert res["has_lossy_warnings"] is True, case["id"]

        biomd1046 = BIOMODELS_DIR / "BIOMD0000001046.xml"
        if biomd1046.is_file():
            res = _py_atomize_sbml(
                biomd1046.read_text(encoding="utf-8"),
                options={"atomize": False},
                source_path=biomd1046,
            )
            assert res["success"], res["error"]
            assert res["unsupported_packages"] == ["fbc"]
            assert res["has_lossy_warnings"] is True
    finally:
        logger.setQuietMode(False)

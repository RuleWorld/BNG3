"""Stage 3 differential tests: Python modern.Atomizer vs C++ _bionetgen_cpp.atomize_sbml.

Compares the Python reference Stage 3 pipeline (``Atomizer.atomize`` +
``modern.writer.generate_bngl`` + ``bionetgen.sbml._native_algebraic_rules``)
against the native C++ binding ``_bionetgen_cpp.atomize_sbml(sbml_xml, options)``
across:

1. Representative inline SBML models covering all Stage 3 core edge cases:
   - linear & nonlinear algebraic rules (``native_dae_runtime`` False vs True)
   - amount-based rates (unimolecular, bimolecular, zero-order TotalRate,
     multiplicative/divisive compartment factors, autocatalytic decay)
   - concentration-valued rate laws (unimolecular, bimolecular, mixed)
   - assigned, variable (rate-ruled), and fractional stoichiometry (with
     conversion factors and local parameter shadowing)
   - assignment rule targets (concentration function vs amount observable,
     rate-ruled compartment reference)
   - compartment initial assignments, compartment rule sizes, initial-assigned
     compartment rule references, and 60-digit precision scaling
   - spatial dimensions (>3 integer preserved, non-integer dropped)
   - initial value resolution order (assignment rule before initial assignment,
     chained initial assignments, parameter freezing, unresolved symbol)
   - function inlining & simultaneous argument binding (avoiding capture,
     strict BNGL keyword sanitization, ``replace_loc_params=False``)
   - reaction rate references (reaction IDs in rules / ``reaction_rate_functions``)
   - nonreactant species rates (state-dependent complete flux)
   - signed irreversible fluxes (negative flux side reversal & non-negative guard)
   - species rate rule compartments (product-rule ``V * dC/dt + C * dV/dt``)
   - reversible rate splitting (mixed TotalRate / elementary, outer compartment,
     denominator fallback)
   - unsupported packages (e.g., ``fbc`` -> ``unsupported_packages`` & ``has_lossy_warnings``)
2. All non-event semantic cases from the 128 PR SBML Test Suite feature-cover
   (comparing emitted BNGL/metadata AND verifying numerical ODE simulation
   parity against the official SSTS ``-results.csv``).
3. All non-event, non-Multi vendored BioModels (22/25) in both ``flat``
   (``atomize=False``) and ``atomized`` (``atomize=True``) modes.

When ``_bionetgen_cpp.atomize_sbml`` is not yet compiled in ``_bionetgen_cpp``,
the differential tests skip cleanly with ``pytest.skip`` while the Python
baseline tests run and verify every fixture and corpus.
"""

from __future__ import annotations

import math
import os
from collections.abc import Mapping
from pathlib import Path
from typing import Any, Optional

import pytest

from bionetgen import BioNetGenModel, _bionetgen_cpp
from bionetgen.atomizer.modern import Atomizer, SBMLParser
from bionetgen.atomizer.modern.helpers import logger
from bionetgen.atomizer.modern.types import standardize_name
from bionetgen.sbml import _native_algebraic_rules
from scripts.ci.ssts_selection import select_feature_cover
from scripts.ci.validate_sbml_test_suite import (
    OfficialReferenceUnsupported,
    _case_files,
    _compare_reference_series,
    _merge_generated_warnings,
    _read_reference_case,
    _reference_output_target,
    _simulation_limitations,
    _warning_limitations,
    _warnings,
    _with_reference_output_functions,
)

TESTS_PYTHON_DIR = Path(__file__).resolve().parent
MODELS_DIR = TESTS_PYTHON_DIR / "models"
BIOMODELS_DIR = Path(
    os.environ.get(
        "BNG3_BIOMODELS_DIR",
        "/Users/akutuva/Documents/BioNetGen/julesplayground/tests/fixtures/sbml",
    )
)
SSTS_DIR = Path(os.environ.get("BNG3_SSTS_DIR", "/tmp/sbml-test-suite"))

SBML_NS = "http://www.sbml.org/sbml/level3/version2/core"
MATHML_NS = "http://www.w3.org/1998/Math/MathML"


# ---------------------------------------------------------------------------
# C++ binding availability guard
# ---------------------------------------------------------------------------


def _require_cpp_atomize_sbml():
    fn = getattr(_bionetgen_cpp, "atomize_sbml", None)
    if fn is None:
        raise AssertionError(
            "_bionetgen_cpp.atomize_sbml is not yet compiled in _bionetgen_cpp"
        )
    return fn


# ---------------------------------------------------------------------------
# Canonicalization helpers for Stage 3 atomize_sbml comparison
# ---------------------------------------------------------------------------


def _get_field(obj: Any, name: str, default: Any = None) -> Any:
    if isinstance(obj, Mapping):
        return obj.get(name, default)
    return getattr(obj, name, default)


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
        "requires_ida": bool(
            getattr(res, "requires_ida", False) or algebraic_rules or fast_eq_rules
        ),
        "algebraic_rules": algebraic_rules,
        "fast_equilibrium_rules": fast_eq_rules,
        "has_events": bool(model is not None and getattr(model, "events", None)),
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


def _assert_stage3_results_equal(
    py_res: dict[str, Any], cpp_res: dict[str, Any], *, label: str
) -> None:
    assert cpp_res["success"] == py_res["success"], (
        f"[{label}] success mismatch: py={py_res['success']} ({py_res['error']}), "
        f"cpp={cpp_res['success']} ({cpp_res['error']})"
    )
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


def _compare_stage3_case(
    sbml_xml: str,
    *,
    options: Optional[dict[str, Any]] = None,
    source_path: Optional[Path] = None,
    label: str = "",
) -> tuple[dict[str, Any], dict[str, Any]]:
    cpp_fn = _require_cpp_atomize_sbml()
    py_res = _py_atomize_sbml(sbml_xml, options=options, source_path=source_path)
    cpp_raw = _call_cpp_atomize_sbml(
        cpp_fn, sbml_xml, options=options, source_path=source_path
    )
    cpp_res = _normalize_cpp_atomize_result(cpp_raw)
    _assert_stage3_results_equal(py_res, cpp_res, label=label)
    return py_res, cpp_res


# ---------------------------------------------------------------------------
# Stage 3 Core Inline Edge-Case Models
# ---------------------------------------------------------------------------


def _wrap_sbml(body: str, *, model_id: str = "stage3_case", extra: str = "") -> str:
    return (
        f'<?xml version="1.0" encoding="UTF-8"?>\n'
        f'<sbml xmlns="{SBML_NS}" {extra} level="3" version="2">'
        f'<model id="{model_id}">{body}</model></sbml>'
    )


def _stage3_inline_edge_cases() -> list[tuple[str, str, dict[str, Any]]]:
    cases: list[tuple[str, str, dict[str, Any]]] = []

    # 1. Algebraic rules: linear eliminated (species + user function), nonlinear DAE
    cases.append(
        (
            "algebraic_rule/linear_eliminated_parameter",
            _wrap_sbml(
                f"""<listOfParameters>
                  <parameter id="k1" value="1" constant="true"/>
                  <parameter id="k2" constant="false"/>
                </listOfParameters>
                <listOfRules><algebraicRule><math xmlns="{MATHML_NS}">
                  <apply><minus/><ci>k2</ci><cn>0.9</cn></apply>
                </math></algebraicRule></listOfRules>""",
                model_id="alg_linear_param",
            ),
            {"atomize": False},
        )
    )
    cases.append(
        (
            "algebraic_rule/linear_species_with_user_function",
            _wrap_sbml(
                f"""<listOfFunctionDefinitions>
                  <functionDefinition id="add"><math xmlns="{MATHML_NS}"><lambda>
                    <bvar><ci>x</ci></bvar><bvar><ci>y</ci></bvar>
                    <apply><plus/><ci>x</ci><ci>y</ci></apply>
                  </lambda></math></functionDefinition>
                </listOfFunctionDefinitions>
                <listOfCompartments><compartment id="C" size="1" constant="true"/></listOfCompartments>
                <listOfSpecies>
                  <species id="X0" compartment="C" initialAmount="1" hasOnlySubstanceUnits="false" constant="false"/>
                  <species id="T" compartment="C" initialAmount="0" hasOnlySubstanceUnits="false" constant="false"/>
                  <species id="S1" compartment="C" initialAmount="0" hasOnlySubstanceUnits="false" constant="false"/>
                </listOfSpecies>
                <listOfParameters><parameter id="k3" value="2.5" constant="true"/></listOfParameters>
                <listOfRules><algebraicRule><math xmlns="{MATHML_NS}">
                  <apply><plus/>
                    <apply><times/><ci>S1</ci><apply><ci>add</ci><cn>1</cn><ci>k3</ci></apply></apply>
                    <apply><times/><cn>-1</cn><ci>T</ci></apply>
                  </apply>
                </math></algebraicRule></listOfRules>
                <listOfReactions><reaction id="r1" reversible="false">
                  <listOfReactants><speciesReference species="X0" stoichiometry="1" constant="true"/></listOfReactants>
                  <listOfProducts><speciesReference species="T" stoichiometry="1" constant="true"/></listOfProducts>
                  <kineticLaw><math xmlns="{MATHML_NS}"><apply><times/><cn>0.1</cn><ci>X0</ci></apply></math></kineticLaw>
                </reaction></listOfReactions>""",
                model_id="alg_linear_species_func",
            ),
            {"atomize": False},
        )
    )
    nonlinear_dae_xml = _wrap_sbml(
        f"""<listOfCompartments><compartment id="C" size="1" constant="true"/></listOfCompartments>
        <listOfSpecies>
          <species id="X" compartment="C" initialAmount="1" hasOnlySubstanceUnits="true" constant="false"/>
          <species id="Z" compartment="C" initialAmount="1" hasOnlySubstanceUnits="true" constant="false"/>
        </listOfSpecies>
        <listOfParameters><parameter id="k" value="1" constant="true"/></listOfParameters>
        <listOfRules><algebraicRule><math xmlns="{MATHML_NS}">
          <apply><minus/><apply><power/><ci>Z</ci><cn>2</cn></apply><ci>X</ci></apply>
        </math></algebraicRule></listOfRules>
        <listOfReactions><reaction id="decay" reversible="false">
          <listOfReactants><speciesReference species="X" stoichiometry="1" constant="true"/></listOfReactants>
          <listOfModifiers><modifierSpeciesReference species="Z"/></listOfModifiers>
          <kineticLaw><math xmlns="{MATHML_NS}"><apply><times/><ci>k</ci><ci>Z</ci></apply></math></kineticLaw>
        </reaction></listOfReactions>""",
        model_id="index1_dae",
    )
    cases.append(
        (
            "algebraic_rule/nonlinear_dae_disabled",
            nonlinear_dae_xml,
            {"native_dae_runtime": False},
        )
    )
    cases.append(
        (
            "algebraic_rule/nonlinear_dae_enabled",
            nonlinear_dae_xml,
            {"native_dae_runtime": True},
        )
    )
    cases.append(
        (
            "algebraic_rule/coupled_parameters_dae",
            _wrap_sbml(
                f"""<listOfParameters>
                  <parameter id="T" value="2.5" constant="false"/>
                  <parameter id="x" value="2" constant="false"/>
                  <parameter id="y" value="0.5" constant="false"/>
                </listOfParameters>
                <listOfRules>
                  <rateRule variable="T"><math xmlns="{MATHML_NS}"><cn>1</cn></math></rateRule>
                  <algebraicRule><math xmlns="{MATHML_NS}">
                    <apply><minus/><apply><plus/><ci>x</ci><ci>y</ci></apply><ci>T</ci></apply>
                  </math></algebraicRule>
                  <algebraicRule><math xmlns="{MATHML_NS}">
                    <apply><minus/><apply><times/><ci>x</ci><ci>y</ci></apply><cn>1</cn></apply>
                  </math></algebraicRule>
                </listOfRules>""",
                model_id="coupled_param_dae",
            ),
            {"native_dae_runtime": True},
        )
    )

    # 2. Amount-based & concentration-valued rate laws
    cases.append(
        (
            "rates/amount_based_bimolecular_and_zero_order",
            _wrap_sbml(
                f"""<listOfCompartments><compartment id="C" size="10" constant="true"/></listOfCompartments>
                <listOfSpecies>
                  <species id="S1" compartment="C" initialAmount="1" hasOnlySubstanceUnits="true" constant="false"/>
                  <species id="S2" compartment="C" initialAmount="2" hasOnlySubstanceUnits="true" constant="false"/>
                  <species id="S3" compartment="C" initialAmount="0" hasOnlySubstanceUnits="true" constant="false"/>
                </listOfSpecies>
                <listOfParameters><parameter id="k1" value="1" constant="true"/></listOfParameters>
                <listOfReactions>
                  <reaction id="J_bi" reversible="false">
                    <listOfReactants>
                      <speciesReference species="S1" stoichiometry="1"/>
                      <speciesReference species="S2" stoichiometry="1"/>
                    </listOfReactants>
                    <listOfProducts><speciesReference species="S3" stoichiometry="1"/></listOfProducts>
                    <kineticLaw><math xmlns="{MATHML_NS}"><apply><times/><ci>k1</ci><ci>S1</ci><ci>S2</ci></apply></math></kineticLaw>
                  </reaction>
                  <reaction id="J_zero" reversible="false">
                    <listOfProducts><speciesReference species="S3" stoichiometry="1"/></listOfProducts>
                    <kineticLaw><math xmlns="{MATHML_NS}"><cn>1</cn></math></kineticLaw>
                  </reaction>
                  <reaction id="J_div" reversible="false">
                    <listOfReactants><speciesReference species="S1" stoichiometry="2"/></listOfReactants>
                    <listOfProducts><speciesReference species="S3" stoichiometry="1"/></listOfProducts>
                    <kineticLaw><math xmlns="{MATHML_NS}"><apply><divide/>
                      <apply><times/><ci>k1</ci><ci>S1</ci><ci>S1</ci></apply><ci>C</ci>
                    </apply></math></kineticLaw>
                  </reaction>
                  <reaction id="J_mul" reversible="false">
                    <listOfReactants><speciesReference species="S2" stoichiometry="2"/></listOfReactants>
                    <listOfProducts><speciesReference species="S3" stoichiometry="1"/></listOfProducts>
                    <kineticLaw><math xmlns="{MATHML_NS}"><apply><times/>
                      <ci>C</ci><ci>k1</ci><ci>S2</ci><ci>S2</ci>
                    </apply></math></kineticLaw>
                  </reaction>
                </listOfReactions>""",
                model_id="amount_rates",
            ),
            {"atomize": False},
        )
    )
    cases.append(
        (
            "rates/concentration_and_mixed_bimolecular",
            _wrap_sbml(
                f"""<listOfCompartments><compartment id="C" size="10" constant="true"/></listOfCompartments>
                <listOfSpecies>
                  <species id="S1" compartment="C" initialAmount="1" hasOnlySubstanceUnits="true" constant="false"/>
                  <species id="S2" compartment="C" initialAmount="2" hasOnlySubstanceUnits="false" constant="false"/>
                  <species id="S3" compartment="C" initialAmount="3" hasOnlySubstanceUnits="false" constant="false"/>
                  <species id="P" compartment="C" initialAmount="0" hasOnlySubstanceUnits="false" constant="false"/>
                </listOfSpecies>
                <listOfParameters><parameter id="k1" value="1" constant="true"/></listOfParameters>
                <listOfReactions>
                  <reaction id="J_conc_uni" reversible="false">
                    <listOfReactants><speciesReference species="S2" stoichiometry="1"/></listOfReactants>
                    <listOfProducts><speciesReference species="P" stoichiometry="1"/></listOfProducts>
                    <kineticLaw><math xmlns="{MATHML_NS}"><apply><times/><ci>k1</ci><ci>S2</ci></apply></math></kineticLaw>
                  </reaction>
                  <reaction id="J_conc_bi" reversible="false">
                    <listOfReactants>
                      <speciesReference species="S2" stoichiometry="1"/>
                      <speciesReference species="S3" stoichiometry="1"/>
                    </listOfReactants>
                    <listOfProducts><speciesReference species="P" stoichiometry="1"/></listOfProducts>
                    <kineticLaw><math xmlns="{MATHML_NS}"><apply><times/><ci>k1</ci><ci>S2</ci><ci>S3</ci></apply></math></kineticLaw>
                  </reaction>
                  <reaction id="J_mixed" reversible="false">
                    <listOfReactants>
                      <speciesReference species="S1" stoichiometry="1"/>
                      <speciesReference species="S2" stoichiometry="1"/>
                    </listOfReactants>
                    <listOfProducts><speciesReference species="P" stoichiometry="1"/></listOfProducts>
                    <kineticLaw><math xmlns="{MATHML_NS}"><apply><times/><ci>k1</ci><ci>S1</ci><ci>S2</ci></apply></math></kineticLaw>
                  </reaction>
                </listOfReactions>""",
                model_id="concentration_rates",
            ),
            {"atomize": False},
        )
    )

    # 3. Assigned, variable, and fractional stoichiometry + conversion factors
    cases.append(
        (
            "stoichiometry/assigned_folded_and_unresolvable",
            _wrap_sbml(
                f"""<listOfCompartments><compartment id="C" size="1" constant="true"/></listOfCompartments>
                <listOfSpecies>
                  <species id="S1" compartment="C" initialAmount="10" hasOnlySubstanceUnits="true" constant="false"/>
                  <species id="S2" compartment="C" initialAmount="10" hasOnlySubstanceUnits="true" constant="false"/>
                </listOfSpecies>
                <listOfReactions>
                  <reaction id="J_exp" reversible="false">
                    <listOfReactants><speciesReference id="sr1" species="S1" stoichiometry="1" constant="true"/></listOfReactants>
                    <kineticLaw><math xmlns="{MATHML_NS}"><cn>1</cn></math></kineticLaw>
                  </reaction>
                  <reaction id="J_unres" reversible="false">
                    <listOfReactants><speciesReference id="sr2" species="S2" stoichiometry="1" constant="true"/></listOfReactants>
                    <kineticLaw><math xmlns="{MATHML_NS}"><cn>1</cn></math></kineticLaw>
                  </reaction>
                </listOfReactions>
                <listOfInitialAssignments>
                  <initialAssignment symbol="sr1"><math xmlns="{MATHML_NS}"><apply><exp/><cn>2.7</cn></apply></math></initialAssignment>
                  <initialAssignment symbol="sr2"><math xmlns="{MATHML_NS}"><apply><abs/><ci>S1</ci></apply></math></initialAssignment>
                </listOfInitialAssignments>""",
                model_id="assigned_stoich",
            ),
            {"atomize": False},
        )
    )
    cases.append(
        (
            "stoichiometry/variable_rate_ruled_with_conversion_factors",
            _wrap_sbml(
                f"""<listOfCompartments><compartment id="C" size="1" constant="true"/></listOfCompartments>
                <listOfSpecies>
                  <species id="S1" compartment="C" initialAmount="2" hasOnlySubstanceUnits="false" constant="false" conversionFactor="s1_cf"/>
                  <species id="S2" compartment="C" initialAmount="3" hasOnlySubstanceUnits="false" constant="false"/>
                </listOfSpecies>
                <listOfParameters>
                  <parameter id="m_cf" value="3" constant="true"/>
                  <parameter id="s1_cf" value="5" constant="true"/>
                </listOfParameters>
                <listOfRules>
                  <rateRule variable="k0"><math xmlns="{MATHML_NS}"><cn>0.01</cn></math></rateRule>
                  <rateRule variable="S2_stoich"><math xmlns="{MATHML_NS}"><cn>0.01</cn></math></rateRule>
                </listOfRules>
                <listOfReactions>
                  <reaction id="J0" reversible="true" fast="false">
                    <listOfReactants><speciesReference id="k0" species="S1" stoichiometry="1" constant="false"/></listOfReactants>
                    <listOfProducts><speciesReference id="S2_stoich" species="S2" stoichiometry="1" constant="false"/></listOfProducts>
                    <kineticLaw>
                      <math xmlns="{MATHML_NS}"><apply><divide/><cn>1</cn><ci>k0</ci></apply></math>
                      <listOfLocalParameters><localParameter id="k0" value="3"/></listOfLocalParameters>
                    </kineticLaw>
                  </reaction>
                </listOfReactions>""",
                model_id="variable_stoich_cf",
                extra="",
            ).replace(
                '<model id="variable_stoich_cf">',
                '<model id="variable_stoich_cf" conversionFactor="m_cf">',
            ),
            {"atomize": False},
        )
    )
    cases.append(
        (
            "stoichiometry/fractional_stoichiometry_reaction",
            _wrap_sbml(
                f"""<listOfCompartments><compartment id="C" size="1" constant="true"/></listOfCompartments>
                <listOfSpecies>
                  <species id="S1" compartment="C" initialAmount="1" hasOnlySubstanceUnits="true" constant="false"/>
                  <species id="S2" compartment="C" initialAmount="0" hasOnlySubstanceUnits="true" constant="false"/>
                </listOfSpecies>
                <listOfReactions><reaction id="J0" reversible="false">
                  <listOfReactants><speciesReference species="S1" stoichiometry="0.4" constant="true"/></listOfReactants>
                  <listOfProducts><speciesReference species="S2" stoichiometry="0.4" constant="true"/></listOfProducts>
                  <kineticLaw><math xmlns="{MATHML_NS}"><cn>0.5</cn></math></kineticLaw>
                </reaction></listOfReactions>""",
                model_id="fractional_stoich",
            ),
            {"atomize": False},
        )
    )

    # 4. Assignment rule targets & compartment rules / initial assignments
    cases.append(
        (
            "rules/assignment_rule_targets_and_rate_ruled_compartment",
            _wrap_sbml(
                f"""<listOfCompartments><compartment id="C" size="0.5" constant="false"/></listOfCompartments>
                <listOfSpecies>
                  <species id="S1" compartment="C" initialAmount="3" hasOnlySubstanceUnits="false" constant="false"/>
                  <species id="S2" compartment="C" initialAmount="4" hasOnlySubstanceUnits="true" constant="false"/>
                </listOfSpecies>
                <listOfParameters>
                  <parameter id="x_conc" constant="false"/>
                  <parameter id="x_amt" constant="false"/>
                  <parameter id="x_div" constant="false"/>
                </listOfParameters>
                <listOfRules>
                  <rateRule variable="C"><math xmlns="{MATHML_NS}"><cn>0.2</cn></math></rateRule>
                  <assignmentRule variable="x_conc"><math xmlns="{MATHML_NS}"><ci>S1</ci></math></assignmentRule>
                  <assignmentRule variable="x_amt"><math xmlns="{MATHML_NS}"><ci>S2</ci></math></assignmentRule>
                  <assignmentRule variable="x_div"><math xmlns="{MATHML_NS}"><apply><divide/><ci>S2</ci><ci>C</ci></apply></math></assignmentRule>
                </listOfRules>""",
                model_id="assign_targets",
            ),
            {"atomize": False},
        )
    )
    cases.append(
        (
            "compartment/initial_assignment_and_rule_reference",
            _wrap_sbml(
                f"""<listOfCompartments>
                  <compartment id="Outer" size="4" constant="true" spatialDimensions="3"/>
                  <compartment id="Inner" size="1" constant="false" spatialDimensions="3"/>
                </listOfCompartments>
                <listOfSpecies>
                  <species id="A" compartment="Inner" initialConcentration="0.5" hasOnlySubstanceUnits="false" constant="false"/>
                  <species id="B" compartment="Inner" initialAmount="2" hasOnlySubstanceUnits="true" constant="false"/>
                </listOfSpecies>
                <listOfParameters><parameter id="MW" value="2" constant="true"/></listOfParameters>
                <listOfInitialAssignments>
                  <initialAssignment symbol="Inner"><math xmlns="{MATHML_NS}">
                    <apply><times/><cn>0.25</cn><ci>Outer</ci></apply>
                  </math></initialAssignment>
                </listOfInitialAssignments>
                <listOfRules>
                  <assignmentRule variable="A"><math xmlns="{MATHML_NS}">
                    <apply><times/><apply><divide/><ci>B</ci><ci>Inner</ci></apply><ci>MW</ci></apply>
                  </math></assignmentRule>
                </listOfRules>""",
                model_id="comp_ia_ref",
            ),
            {"atomize": False},
        )
    )
    cases.append(
        (
            "compartment/rule_size_at_t0",
            _wrap_sbml(
                f"""<listOfCompartments>
                  <compartment id="comp" spatialDimensions="3" size="5" constant="false"/>
                  <compartment id="comp2" spatialDimensions="3" size="2" constant="false"/>
                </listOfCompartments>
                <listOfSpecies>
                  <species id="S1" compartment="comp" initialAmount="1" hasOnlySubstanceUnits="false" constant="false"/>
                  <species id="S2" compartment="comp2" initialConcentration="3" hasOnlySubstanceUnits="false" constant="false"/>
                  <species id="S4" compartment="comp2" initialConcentration="2" hasOnlySubstanceUnits="true" constant="true"/>
                </listOfSpecies>
                <listOfParameters><parameter id="k4" value="1" constant="false"/></listOfParameters>
                <listOfRules>
                  <rateRule variable="comp"><math xmlns="{MATHML_NS}"><cn>1</cn></math></rateRule>
                  <assignmentRule variable="comp2"><math xmlns="{MATHML_NS}"><ci>k4</ci></math></assignmentRule>
                  <rateRule variable="k4"><math xmlns="{MATHML_NS}"><ci>time</ci></math></rateRule>
                </listOfRules>""",
                model_id="comp_rule_size",
            ),
            {"atomize": False},
        )
    )
    cases.append(
        (
            "compartment/spatial_dimensions_integer_7",
            _wrap_sbml(
                f"""<listOfCompartments><compartment id="C" spatialDimensions="7" size="4" constant="true"/></listOfCompartments>
                <listOfSpecies><species id="S1" compartment="C" initialAmount="2" hasOnlySubstanceUnits="true" constant="false"/></listOfSpecies>
                <listOfParameters><parameter id="k" value="0.5" constant="true"/></listOfParameters>
                <listOfReactions><reaction id="J0" reversible="false">
                  <listOfReactants><speciesReference species="S1" stoichiometry="1" constant="true"/></listOfReactants>
                  <kineticLaw><math xmlns="{MATHML_NS}"><apply><times/><ci>k</ci><ci>S1</ci></apply></math></kineticLaw>
                </reaction></listOfReactions>""",
                model_id="spatial_dim_7",
            ),
            {"atomize": False},
        )
    )
    cases.append(
        (
            "compartment/spatial_dimensions_noninteger_7_5_dropped",
            _wrap_sbml(
                f"""<listOfCompartments><compartment id="C" spatialDimensions="7.5" size="4" constant="true"/></listOfCompartments>
                <listOfSpecies><species id="S1" compartment="C" initialAmount="2" hasOnlySubstanceUnits="true" constant="false"/></listOfSpecies>
                <listOfParameters><parameter id="k" value="0.5" constant="true"/></listOfParameters>
                <listOfReactions><reaction id="J0" reversible="false">
                  <listOfReactants><speciesReference species="S1" stoichiometry="1" constant="true"/></listOfReactants>
                  <kineticLaw><math xmlns="{MATHML_NS}"><apply><times/><ci>k</ci><ci>S1</ci></apply></math></kineticLaw>
                </reaction></listOfReactions>""",
                model_id="spatial_dim_7_5",
            ),
            {"atomize": False},
        )
    )

    # 5. Initial value ordering & undefined parameter
    cases.append(
        (
            "initial_values/assignment_rule_and_chained_ia",
            _wrap_sbml(
                f"""<listOfCompartments><compartment id="C" size="1" constant="true"/></listOfCompartments>
                <listOfSpecies>
                  <species id="S1" compartment="C" hasOnlySubstanceUnits="false" constant="false"/>
                  <species id="S2" compartment="C" initialAmount="0.15" hasOnlySubstanceUnits="false" constant="false"/>
                  <species id="S3" compartment="C" hasOnlySubstanceUnits="true" constant="false"/>
                </listOfSpecies>
                <listOfParameters>
                  <parameter id="k1" constant="false"/>
                  <parameter id="flux" value="1" constant="true"/>
                  <parameter id="undef" constant="false"/>
                </listOfParameters>
                <listOfInitialAssignments>
                  <initialAssignment symbol="S1"><math xmlns="{MATHML_NS}">
                    <apply><times/><cn>0.133333333333333</cn><ci>k1</ci></apply>
                  </math></initialAssignment>
                  <initialAssignment symbol="flux"><math xmlns="{MATHML_NS}">
                    <apply><plus/><cn>2</cn><cn>3</cn></apply>
                  </math></initialAssignment>
                  <initialAssignment symbol="S3"><math xmlns="{MATHML_NS}">
                    <apply><times/><cn>2</cn><ci>undef</ci></apply>
                  </math></initialAssignment>
                </listOfInitialAssignments>
                <listOfRules>
                  <assignmentRule variable="k1"><math xmlns="{MATHML_NS}"><cn>0.75</cn></math></assignmentRule>
                </listOfRules>""",
                model_id="init_order",
            ),
            {"atomize": False},
        )
    )

    # 6. Function argument binding, sanitization, and replace_loc_params=False
    cases.append(
        (
            "functions/simultaneous_argument_binding_no_capture",
            _wrap_sbml(
                f"""<listOfFunctionDefinitions>
                  <functionDefinition id="my_piecewise"><math xmlns="{MATHML_NS}"><lambda>
                    <bvar><ci>x</ci></bvar><bvar><ci>y</ci></bvar><bvar><ci>z</ci></bvar>
                    <piecewise><piece><ci>x</ci><ci>y</ci></piece><otherwise><ci>z</ci></otherwise></piecewise>
                  </lambda></math></functionDefinition>
                  <functionDefinition id="my_gt"><math xmlns="{MATHML_NS}"><lambda>
                    <bvar><ci>x</ci></bvar><bvar><ci>y</ci></bvar>
                    <apply><gt/><ci>x</ci><ci>y</ci></apply>
                  </lambda></math></functionDefinition>
                </listOfFunctionDefinitions>
                <listOfParameters>
                  <parameter id="z" constant="false"/>
                  <parameter id="y" value="2" constant="false"/>
                  <parameter id="x" value="0" constant="false"/>
                </listOfParameters>
                <listOfRules>
                  <assignmentRule variable="z"><math xmlns="{MATHML_NS}">
                    <apply><ci>my_piecewise</ci>
                      <cn>2</cn>
                      <apply><ci>my_gt</ci><ci>y</ci><ci>x</ci></apply>
                      <cn>0</cn>
                    </apply>
                  </math></assignmentRule>
                  <rateRule variable="y"><math xmlns="{MATHML_NS}"><cn>-2</cn></math></rateRule>
                  <rateRule variable="x"><math xmlns="{MATHML_NS}"><cn>1</cn></math></rateRule>
                </listOfRules>""",
                model_id="fn_binding",
            ),
            {"atomize": False},
        )
    )
    cases.append(
        (
            "functions/preserve_local_params_false",
            _wrap_sbml(
                f"""<listOfCompartments><compartment id="cell" size="2" constant="true"/></listOfCompartments>
                <listOfSpecies>
                  <species id="A" compartment="cell" initialAmount="4" hasOnlySubstanceUnits="false" constant="false"/>
                  <species id="P" compartment="cell" initialAmount="0" hasOnlySubstanceUnits="false" constant="false"/>
                </listOfSpecies>
                <listOfReactions><reaction id="r" reversible="false">
                  <listOfReactants><speciesReference species="A" stoichiometry="1"/></listOfReactants>
                  <listOfProducts><speciesReference species="P" stoichiometry="1"/></listOfProducts>
                  <kineticLaw>
                    <math xmlns="{MATHML_NS}"><apply><times/><ci>local_rate</ci><ci>A</ci></apply></math>
                    <listOfLocalParameters><localParameter id="local_rate" value="7"/></listOfLocalParameters>
                  </kineticLaw>
                </reaction></listOfReactions>""",
                model_id="loc_params_false",
            ),
            {"atomize": False, "replace_loc_params": False},
        )
    )

    # 7. Reaction rate references in rules
    cases.append(
        (
            "reactions/reaction_rate_references_in_rule",
            _wrap_sbml(
                f"""<listOfCompartments><compartment id="C" size="1" constant="true"/></listOfCompartments>
                <listOfSpecies>
                  <species id="S" compartment="C" initialAmount="2" hasOnlySubstanceUnits="true" constant="false"/>
                  <species id="P" compartment="C" initialAmount="0" hasOnlySubstanceUnits="true" constant="false"/>
                </listOfSpecies>
                <listOfParameters>
                  <parameter id="k" value="0.5" constant="true"/>
                  <parameter id="total" value="0" constant="false"/>
                </listOfParameters>
                <listOfRules>
                  <assignmentRule variable="total"><math xmlns="{MATHML_NS}">
                    <apply><plus/><ci>rx0</ci><ci>rx1</ci><ci>rx2</ci></apply>
                  </math></assignmentRule>
                </listOfRules>
                <listOfReactions>
                  <reaction id="rx0" reversible="false">
                    <listOfReactants><speciesReference species="S" stoichiometry="1"/></listOfReactants>
                    <listOfProducts><speciesReference species="P" stoichiometry="1"/></listOfProducts>
                    <kineticLaw><math xmlns="{MATHML_NS}"><apply><times/><ci>k</ci><ci>S</ci></apply></math></kineticLaw>
                  </reaction>
                  <reaction id="rx1" reversible="false">
                    <listOfReactants><speciesReference species="S" stoichiometry="1"/></listOfReactants>
                    <listOfProducts><speciesReference species="P" stoichiometry="1"/></listOfProducts>
                    <kineticLaw><math xmlns="{MATHML_NS}"><apply><times/><ci>k</ci><ci>S</ci></apply></math></kineticLaw>
                  </reaction>
                  <reaction id="rx2" reversible="false">
                    <listOfReactants><speciesReference species="S" stoichiometry="1"/></listOfReactants>
                    <listOfProducts><speciesReference species="P" stoichiometry="1"/></listOfProducts>
                    <kineticLaw><math xmlns="{MATHML_NS}"><apply><times/><ci>k</ci><ci>S</ci></apply></math></kineticLaw>
                  </reaction>
                </listOfReactions>""",
                model_id="rxn_rate_refs",
            ),
            {"atomize": False},
        )
    )

    # 8. Signed irreversible flux & reversible rate splitting
    cases.append(
        (
            "rates/signed_irreversible_flux",
            _wrap_sbml(
                f"""<listOfCompartments><compartment id="C" size="1" constant="true"/></listOfCompartments>
                <listOfSpecies>
                  <species id="A" compartment="C" initialConcentration="1" hasOnlySubstanceUnits="false" constant="false"/>
                </listOfSpecies>
                <listOfReactions><reaction id="J0" reversible="false" fast="false">
                  <listOfReactants><speciesReference species="A" stoichiometry="2"/></listOfReactants>
                  <listOfProducts><speciesReference species="A" stoichiometry="-3"/></listOfProducts>
                  <kineticLaw><math xmlns="{MATHML_NS}"><cn type="integer">-1</cn></math></kineticLaw>
                </reaction></listOfReactions>""",
                model_id="signed_flux",
            ),
            {"atomize": False},
        )
    )
    cases.append(
        (
            "rates/reversible_mixed_totalrate_and_net_flux",
            _wrap_sbml(
                f"""<listOfCompartments><compartment id="cell" size="2" constant="true"/></listOfCompartments>
                <listOfSpecies>
                  <species id="A" compartment="cell" initialConcentration="3" hasOnlySubstanceUnits="false" constant="false"/>
                  <species id="P" compartment="cell" initialConcentration="1" hasOnlySubstanceUnits="false" constant="false"/>
                </listOfSpecies>
                <listOfParameters>
                  <parameter id="kf" value="1" constant="true"/>
                  <parameter id="kr" value="0.25" constant="true"/>
                  <parameter id="Km" value="2" constant="true"/>
                </listOfParameters>
                <listOfReactions>
                  <reaction id="r_mixed" reversible="true">
                    <listOfReactants><speciesReference species="A" stoichiometry="1"/></listOfReactants>
                    <listOfProducts><speciesReference species="P" stoichiometry="1"/></listOfProducts>
                    <kineticLaw><math xmlns="{MATHML_NS}">
                      <apply><minus/><apply><sin/><ci>A</ci></apply><apply><times/><ci>kr</ci><ci>P</ci></apply></apply>
                    </math></kineticLaw>
                  </reaction>
                  <reaction id="r_denom" reversible="true">
                    <listOfReactants><speciesReference species="A" stoichiometry="1"/></listOfReactants>
                    <listOfProducts><speciesReference species="P" stoichiometry="1"/></listOfProducts>
                    <kineticLaw><math xmlns="{MATHML_NS}">
                      <apply><minus/>
                        <apply><divide/><apply><times/><ci>kf</ci><ci>A</ci></apply><apply><plus/><ci>Km</ci><ci>A</ci></apply></apply>
                        <apply><times/><ci>kr</ci><ci>P</ci></apply>
                      </apply>
                    </math></kineticLaw>
                  </reaction>
                </listOfReactions>""",
                model_id="reversible_split",
            ),
            {"atomize": False},
        )
    )

    # 9. Species rate rule over rate-ruled compartment
    cases.append(
        (
            "rates/species_rate_rule_dynamic_compartment",
            _wrap_sbml(
                f"""<listOfCompartments><compartment id="C1" spatialDimensions="3" size="0.5" constant="false"/></listOfCompartments>
                <listOfSpecies>
                  <species id="S1" compartment="C1" initialConcentration="0" hasOnlySubstanceUnits="false" boundaryCondition="true" constant="false"/>
                </listOfSpecies>
                <listOfParameters><parameter id="x" constant="false"/></listOfParameters>
                <listOfRules>
                  <rateRule variable="S1"><math xmlns="{MATHML_NS}"><cn>0.4</cn></math></rateRule>
                  <rateRule variable="C1"><math xmlns="{MATHML_NS}"><cn>0.2</cn></math></rateRule>
                  <assignmentRule variable="x"><math xmlns="{MATHML_NS}"><ci>S1</ci></math></assignmentRule>
                </listOfRules>""",
                model_id="species_rr_comp",
            ),
            {"atomize": False},
        )
    )

    # 10. Unsupported package (fbc) + atomize=True structured model
    cases.append(
        (
            "packages/fbc_unsupported_package",
            """<?xml version="1.0" encoding="UTF-8"?>
<sbml xmlns="http://www.sbml.org/sbml/level3/version1/core"
      xmlns:fbc="http://www.sbml.org/sbml/level3/version1/fbc/version2"
      level="3" version="1" fbc:required="false">
  <model id="fbc_model" fbc:strict="true">
    <listOfCompartments><compartment id="c" size="1" constant="true"/></listOfCompartments>
    <listOfSpecies><species id="M_A" compartment="c" initialAmount="1" hasOnlySubstanceUnits="false" boundaryCondition="false" constant="false"/></listOfSpecies>
    <fbc:listOfObjectives fbc:activeObjective="obj">
      <fbc:objective fbc:id="obj" fbc:type="maximize"/>
    </fbc:listOfObjectives>
    <listOfReactions>
      <reaction id="R1" reversible="false" fast="false">
        <listOfReactants><speciesReference species="M_A" stoichiometry="1" constant="true"/></listOfReactants>
      </reaction>
    </listOfReactions>
  </model>
</sbml>""",
            {"atomize": False},
        )
    )
    cases.append(
        (
            "atomized/phosphorylation_and_binding",
            _wrap_sbml(
                f"""<listOfCompartments><compartment id="cell" size="1" constant="true"/></listOfCompartments>
                <listOfSpecies>
                  <species id="A" name="A" compartment="cell" initialAmount="100" hasOnlySubstanceUnits="true" constant="false"/>
                  <species id="AP" name="A_P" compartment="cell" initialAmount="0" hasOnlySubstanceUnits="true" constant="false"/>
                  <species id="B" name="B" compartment="cell" initialAmount="50" hasOnlySubstanceUnits="true" constant="false"/>
                  <species id="APB" name="A_P_B" compartment="cell" initialAmount="0" hasOnlySubstanceUnits="true" constant="false"/>
                </listOfSpecies>
                <listOfParameters>
                  <parameter id="kcat" value="0.2" constant="true"/>
                  <parameter id="kon" value="0.01" constant="true"/>
                </listOfParameters>
                <listOfReactions>
                  <reaction id="phos" reversible="false">
                    <listOfReactants><speciesReference species="A" stoichiometry="1"/></listOfReactants>
                    <listOfProducts><speciesReference species="AP" stoichiometry="1"/></listOfProducts>
                    <kineticLaw><math xmlns="{MATHML_NS}"><apply><times/><ci>kcat</ci><ci>A</ci></apply></math></kineticLaw>
                  </reaction>
                  <reaction id="bind" reversible="false">
                    <listOfReactants>
                      <speciesReference species="AP" stoichiometry="1"/>
                      <speciesReference species="B" stoichiometry="1"/>
                    </listOfReactants>
                    <listOfProducts><speciesReference species="APB" stoichiometry="1"/></listOfProducts>
                    <kineticLaw><math xmlns="{MATHML_NS}"><apply><times/><ci>kon</ci><ci>AP</ci><ci>B</ci></apply></math></kineticLaw>
                  </reaction>
                </listOfReactions>""",
                model_id="atomized_phos_bind",
            ),
            {"atomize": True},
        )
    )
    cases.append(
        (
            "options/strict_keyword_sanitization_and_use_id",
            _wrap_sbml(
                f"""<listOfFunctionDefinitions>
                  <functionDefinition id="function"><math xmlns="{MATHML_NS}"><lambda>
                    <bvar><ci>param</ci></bvar>
                    <apply><times/><ci>param</ci><cn>2</cn></apply>
                  </lambda></math></functionDefinition>
                </listOfFunctionDefinitions>
                <listOfCompartments><compartment id="c" size="1" constant="true"/></listOfCompartments>
                <listOfSpecies>
                  <species id="time" name="DisplayTime" compartment="c" initialAmount="2" hasOnlySubstanceUnits="true" constant="false"/>
                  <species id="t" name="DisplayT" compartment="c" initialAmount="3" hasOnlySubstanceUnits="true" constant="false"/>
                </listOfSpecies>
                <listOfParameters><parameter id="k" value="0.5" constant="true"/></listOfParameters>
                <listOfReactions><reaction id="r" reversible="false">
                  <listOfReactants><speciesReference species="time" stoichiometry="1"/></listOfReactants>
                  <listOfProducts><speciesReference species="t" stoichiometry="1"/></listOfProducts>
                  <kineticLaw><math xmlns="{MATHML_NS}"><apply><times/><apply><ci>function</ci><ci>k</ci></apply><ci>time</ci></apply></math></kineticLaw>
                </reaction></listOfReactions>""",
                model_id="strict_keywords",
            ),
            {"atomize": False, "use_id": True},
        )
    )
    return cases


def _stage3_fixture_cases() -> list[tuple[str, Path]]:
    candidates = [
        ("nonreactant_species_rate", MODELS_DIR / "nonreactant_species_rate.sbml"),
        (
            "scaled_compartment_3_92_picolitre",
            MODELS_DIR / "scaled_compartment_3_92_picolitre.sbml",
        ),
        ("mass_action_probe_order", MODELS_DIR / "mass_action_probe_order.sbml"),
    ]
    return [(name, path) for name, path in candidates if path.is_file()]


# ---------------------------------------------------------------------------
# Corpus discovery: SSTS 128 non-event & vendored BioModels (non-event, non-Multi)
# ---------------------------------------------------------------------------


def _ssts_128_non_event_cases() -> list[dict[str, Any]]:
    if not SSTS_DIR.is_dir():
        return []
    cases = _case_files(SSTS_DIR, ["semantic"])
    selected, _ = select_feature_cover(cases, 128)
    non_event: list[dict[str, Any]] = []
    logger.setQuietMode(True)
    try:
        parser = SBMLParser()
        for case in selected:
            xml = Path(case["path"]).read_text(encoding="utf-8")
            parsed = parser.parse(xml, source_path=Path(case["path"]))
            if not parsed.events:
                non_event.append(case)
    finally:
        logger.setQuietMode(False)
    return non_event


def _vendored_non_event_non_multi_biomodels() -> list[Path]:
    if not BIOMODELS_DIR.is_dir():
        return []
    selected: list[Path] = []
    logger.setQuietMode(True)
    try:
        parser = SBMLParser()
        for path in sorted(BIOMODELS_DIR.glob("*.xml")):
            xml = path.read_text(encoding="utf-8")
            parsed = parser.parse(xml, source_path=path)
            is_multi = bool(
                parsed.multi_executable or "multi" in parsed.declared_packages
            )
            if not parsed.events and not is_multi:
                selected.append(path)
    finally:
        logger.setQuietMode(False)
    return selected


# ---------------------------------------------------------------------------
# SSTS ODE numerical parity verification helper
# ---------------------------------------------------------------------------


def _verify_ssts_ode_parity(
    case: dict[str, Any],
    *,
    bngl: str,
    observable_map: dict[str, str],
    reaction_rate_functions: dict[str, str],
    import_warnings: list[dict[str, Any]],
    algebraic_rules: list[tuple[str, str]],
    fast_equilibrium_rules: list[tuple[str, str]],
    parsed: Any,
    label: str,
) -> Optional[dict[str, Any]]:
    try:
        ref = _read_reference_case(case)
    except OfficialReferenceUnsupported:
        return None

    source_warnings = _merge_generated_warnings(_warnings(parsed), import_warnings)
    limitations = [
        *_simulation_limitations(source_warnings),
        *_warning_limitations(source_warnings),
    ]
    if limitations:
        return None

    targets: dict[str, str] = {}
    unresolved: list[str] = []
    for variable in ref["variables"]:
        target = _reference_output_target(
            variable,
            ref,
            parsed,
            dict(observable_map),
            standardize_name,
            dict(reaction_rate_functions),
            bngl=bngl,
        )
        if target is None:
            unresolved.append(variable)
        else:
            targets[variable] = target
    assert not unresolved, f"[{label}] unresolved SSTS targets: {unresolved}"

    ref_bngl, aliases = _with_reference_output_functions(bngl, targets, str(case["id"]))
    combined_algebraic = list(algebraic_rules) + list(fast_equilibrium_rules)
    cpp_model = _bionetgen_cpp.parse_string(ref_bngl)
    sim = BioNetGenModel(cpp_model, algebraic_rules=combined_algebraic).simulate(
        method="ode",
        t_start=ref["start"],
        t_end=ref["start"] + ref["duration"],
        n_steps=0,
        sample_times=ref["times"].tolist(),
        rtol=1e-9,
        atol=1e-14,
    )
    actual = {var: sim.functions.get(alias) for var, alias in aliases.items()}
    comparison = _compare_reference_series(
        ref["expected"],
        actual,
        absolute=ref["absolute"],
        relative=ref["relative"],
        sample_times=ref["times"],
    )
    assert comparison["passed"], (
        f"[{label}] ODE parity failed for {comparison['failed_variables']}: "
        f"{ {k: comparison['variables'][k] for k in comparison['failed_variables'][:3]} }"
    )
    return comparison


# ---------------------------------------------------------------------------
# Stage 3 Differential Tests
# ---------------------------------------------------------------------------

_INLINE_CASES = _stage3_inline_edge_cases()
_FIXTURE_CASES = _stage3_fixture_cases()
_SSTS_NON_EVENT_CASES = _ssts_128_non_event_cases()
_BIOMODEL_PATHS = _vendored_non_event_non_multi_biomodels()


@pytest.mark.parametrize(
    ("case_id", "sbml_xml", "options"),
    _INLINE_CASES,
    ids=[c[0] for c in _INLINE_CASES],
)
def test_stage3_diff_inline_edge_cases(
    case_id: str, sbml_xml: str, options: dict[str, Any]
) -> None:
    logger.setQuietMode(True)
    try:
        _compare_stage3_case(sbml_xml, options=options, label=f"inline/{case_id}")
    finally:
        logger.setQuietMode(False)


@pytest.mark.parametrize(
    ("case_id", "fixture_path"),
    _FIXTURE_CASES,
    ids=[c[0] for c in _FIXTURE_CASES],
)
def test_stage3_diff_fixture_models(case_id: str, fixture_path: Path) -> None:
    xml = fixture_path.read_text(encoding="utf-8")
    logger.setQuietMode(True)
    try:
        _compare_stage3_case(
            xml,
            options={"atomize": False},
            source_path=fixture_path,
            label=f"fixture/{case_id}",
        )
    finally:
        logger.setQuietMode(False)


@pytest.mark.parametrize(
    "case",
    _SSTS_NON_EVENT_CASES,
    ids=lambda c: f"{c['category']}/{c['id']}-{c['version']}",
)
def test_stage3_diff_ssts_128_non_event_and_ode_parity(case: dict[str, Any]) -> None:
    if not SSTS_DIR.is_dir():
        return  # optional external corpus unavailable
    case_path = Path(case["path"])
    xml = case_path.read_text(encoding="utf-8")
    label = f"ssts/{case['id']}-{case['version']}"

    logger.setQuietMode(True)
    try:
        parsed = SBMLParser().parse(xml, source_path=case_path, native_dae_runtime=True)
        try:
            ref = _read_reference_case(case)
            t_end = ref["start"] + ref["duration"]
            n_steps = ref["steps"]
        except OfficialReferenceUnsupported:
            t_end = 10.0
            n_steps = 100

        options = {
            "atomize": False,
            "t_end": t_end,
            "n_steps": n_steps,
            "native_dae_runtime": True,
        }
        _, cpp_res = _compare_stage3_case(
            xml, options=options, source_path=case_path, label=label
        )
        assert cpp_res["success"], f"[{label}] atomization failed: {cpp_res['error']}"
        _verify_ssts_ode_parity(
            case,
            bngl=cpp_res["bngl"],
            observable_map=cpp_res["observable_map"],
            reaction_rate_functions=cpp_res["reaction_rate_functions"],
            import_warnings=cpp_res["import_warnings"],
            algebraic_rules=cpp_res["algebraic_rules"],
            fast_equilibrium_rules=cpp_res["fast_equilibrium_rules"],
            parsed=parsed,
            label=label,
        )
    finally:
        logger.setQuietMode(False)


@pytest.mark.parametrize("atomize", [False, True], ids=["flat", "atomized"])
@pytest.mark.parametrize(
    "biomodel_path",
    _BIOMODEL_PATHS,
    ids=lambda p: p.name,
)
def test_stage3_diff_vendored_biomodels(biomodel_path: Path, atomize: bool) -> None:
    if not BIOMODELS_DIR.is_dir():
        return  # optional external corpus unavailable
    xml = biomodel_path.read_text(encoding="utf-8")
    logger.setQuietMode(True)
    try:
        py_res, cpp_res = _compare_stage3_case(
            xml,
            options={"atomize": atomize},
            source_path=biomodel_path,
            label=f"biomodel/{biomodel_path.name}/atomize={atomize}",
        )
        assert py_res["success"] and cpp_res["success"]
    finally:
        logger.setQuietMode(False)


# ---------------------------------------------------------------------------
# Python Baseline Tests (always run even before C++ Stage 3 lands)
# ---------------------------------------------------------------------------


def test_stage3_python_baseline_inline_and_fixture_cases() -> None:
    logger.setQuietMode(True)
    try:
        for case_id, xml, options in _INLINE_CASES:
            res = _py_atomize_sbml(xml, options=options)
            assert res["success"], (case_id, res["error"])
            assert res["bngl"], case_id
            if (
                "nonlinear_dae_enabled" in case_id
                or "coupled_parameters_dae" in case_id
            ):
                assert res["requires_ida"] is True, case_id
                assert res["algebraic_rules"], case_id
                assert res["has_lossy_warnings"] is False, case_id
            elif "nonlinear_dae_disabled" in case_id:
                assert res["has_lossy_warnings"] is True, case_id
            elif "fbc" in case_id:
                assert res["unsupported_packages"] == ["fbc"], case_id
                assert res["has_lossy_warnings"] is True, case_id
            elif "reaction_rate_references" in case_id:
                assert set(res["reaction_rate_functions"]) == {"rx0", "rx1", "rx2"}

        for case_id, fixture_path in _FIXTURE_CASES:
            xml = fixture_path.read_text(encoding="utf-8")
            res = _py_atomize_sbml(
                xml, options={"atomize": False}, source_path=fixture_path
            )
            assert res["success"], (case_id, res["error"])
            assert res["bngl"], case_id
    finally:
        logger.setQuietMode(False)


def test_stage3_python_baseline_ssts_128_non_event_and_ode_parity() -> None:
    if not SSTS_DIR.is_dir():
        return  # optional external corpus unavailable
    assert len(_SSTS_NON_EVENT_CASES) == 118

    logger.setQuietMode(True)
    verified = 0
    try:
        for case in _SSTS_NON_EVENT_CASES:
            case_path = Path(case["path"])
            xml = case_path.read_text(encoding="utf-8")
            parsed = SBMLParser().parse(
                xml, source_path=case_path, native_dae_runtime=True
            )
            try:
                ref = _read_reference_case(case)
                t_end = ref["start"] + ref["duration"]
                n_steps = ref["steps"]
            except OfficialReferenceUnsupported:
                t_end = 10.0
                n_steps = 100

            py_res = _py_atomize_sbml(
                xml,
                options={
                    "atomize": False,
                    "t_end": t_end,
                    "n_steps": n_steps,
                    "native_dae_runtime": True,
                },
                source_path=case_path,
            )
            assert py_res["success"], (case["id"], py_res["error"])
            comp = _verify_ssts_ode_parity(
                case,
                bngl=py_res["bngl"],
                observable_map=py_res["observable_map"],
                reaction_rate_functions=py_res["reaction_rate_functions"],
                import_warnings=py_res["import_warnings"],
                algebraic_rules=py_res["algebraic_rules"],
                fast_equilibrium_rules=py_res["fast_equilibrium_rules"],
                parsed=parsed,
                label=f"py_ssts/{case['id']}",
            )
            if comp is not None:
                verified += 1
    finally:
        logger.setQuietMode(False)
    assert verified == 115


def test_stage3_python_baseline_vendored_biomodels() -> None:
    if not BIOMODELS_DIR.is_dir():
        return  # optional external corpus unavailable
    assert len(_BIOMODEL_PATHS) == 22

    logger.setQuietMode(True)
    try:
        for path in _BIOMODEL_PATHS:
            xml = path.read_text(encoding="utf-8")
            for atomize in (False, True):
                res = _py_atomize_sbml(
                    xml, options={"atomize": atomize}, source_path=path
                )
                assert res["success"], (path.name, atomize, res["error"])
                assert res["bngl"], (path.name, atomize)
    finally:
        logger.setQuietMode(False)

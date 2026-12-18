"""Stage 4 differential tests: Python modern.Atomizer vs C++ _bionetgen_cpp.atomize_sbml.

Compares the Python reference Stage 4 event & delay pipeline
(``Atomizer.atomize`` + ``modern.events`` + ``modern.writer``) against the
native C++ binding ``_bionetgen_cpp.atomize_sbml(sbml_xml, options)`` across:

1. Representative inline SBML models covering every Stage 4 construct:
   - Fixed-time scheduled lowering (``setParameter``, ``setVolume``,
     ``setConcentration``, ``simulate({continue=>1,...})``, strict vs non-strict
     time thresholds, zero-duration boundary phases, boundary species, rate-rule
     state targets)
   - State-triggered native ``begin bng3_events version 1`` lowering (coupled
     bimolecular, conjunctive, two-state, moving time threshold, piecewise
     assignment values, negated comparison complements, static vs dynamic
     compartments, rate-rule triggers, SSA execution, non-strict refusal,
     coincident scheduled/native fallback, and index-1 DAE events)
   - Constant-gated events, priorities (scheduled & native), persistence
     (``persistent="true"|"false"``), ``useValuesFromTriggerTime="true"|"false"``,
     and ``initialValue="true"|"false"``
   - ``delay()`` (constant event delays, bounded constant & dynamic horizon
     delays, pre-simulation ``initialAssignment`` history, dynamic ``delay()``
     retained for CVODE) and ``rateOf()`` (delayed ``rateOf()``, local-parameter
     shadowing)
   - Equality triggers (refused standalone & reversed, exact conjunction gate),
     periodic trigonometric triggers (oscillator lowering), sinusoidal & ``cosh``
     assignment rules, ``arccot`` folding, and recurring reset events
2. Issue 157 native dynamic-event & delay-history acceptance cases from
   ``tests/validation/integrated_boundaries.py`` (``SUPPORTED_EVENT_CASES`` +
   ``delay_state_history_a`` / ``delay_state_history_b``).
3. The 3 event-containing vendored BioModels (``BIOMD0000000001.xml``,
   ``BIOMD0000000081.xml``, ``BIOMD0000000956.xml``) in both ``flat``
   (``atomize=False``) and ``atomized`` (``atomize=True``) modes (including
   horizon sensitivity on ``BIOMD0000000001.xml``).
4. Event semantic SBML Test Suite (SSTS) cases from ``/tmp/sbml-test-suite``:
   - All 10 event cases in the 128 PR feature-cover
   - Representative event / delay / ``rateOf`` / priority / persistent /
     ``useValuesFromTriggerTime`` / ``initialValue`` / native-event SSTS cases
   Comparing emitted BNGL/metadata AND verifying numerical simulation parity
   against the official SSTS ``-results.csv``.

C++ Stage 4 differential tests gate on ``_bionetgen_cpp.atomize_sbml`` and
``_bionetgen_cpp.atomizer_capabilities()["events"]`` (skipping cleanly until
Stage 4 C++ event support is enabled), while the Python baseline tests always
run and verify every fixture and corpus.
"""

from __future__ import annotations

import os
from collections.abc import Mapping
from pathlib import Path
from typing import Any, Optional

import pytest

from bionetgen import _bionetgen_cpp
from bionetgen.atomizer.modern import Atomizer, SBMLParser
from bionetgen.atomizer.modern.helpers import logger
from bionetgen.atomizer.modern.types import standardize_name
from bionetgen.sbml import _native_algebraic_rules
from scripts.ci.ssts_selection import select_feature_cover
from scripts.ci.validate_sbml_test_suite import (
    OfficialReferenceUnsupported,
    _case_files,
    _compare_case_to_reference,
    _event_translation_limitations,
    _merge_generated_warnings,
    _read_reference_case,
    _simulation_limitations,
    _warning_limitations,
    _warnings,
)
from tests.validation import integrated_boundaries

TESTS_PYTHON_DIR = Path(__file__).resolve().parent
BIOMODELS_DIR = Path(
    os.environ.get(
        "BNG3_BIOMODELS_DIR",
        "/Users/akutuva/Documents/BioNetGen/julesplayground/tests/fixtures/sbml",
    )
)
SSTS_DIR = Path(os.environ.get("BNG3_SSTS_DIR", "/tmp/sbml-test-suite"))

SBML_NS = "http://www.sbml.org/sbml/level3/version2/core"
MATHML_NS = "http://www.w3.org/1998/Math/MathML"
TIME_CSYMBOL = (
    '<csymbol encoding="text" '
    'definitionURL="http://www.sbml.org/sbml/symbols/time">time</csymbol>'
)
DELAY_CSYMBOL = (
    '<csymbol encoding="text" '
    'definitionURL="http://www.sbml.org/sbml/symbols/delay">delay</csymbol>'
)
RATEOF_CSYMBOL = (
    '<csymbol encoding="text" '
    'definitionURL="http://www.sbml.org/sbml/symbols/rateOf">rateOf</csymbol>'
)
DISTRIB_NORMAL_CSYMBOL = (
    '<csymbol encoding="text" '
    'definitionURL="http://www.sbml.org/sbml/symbols/distrib/normal">normal</csymbol>'
)


# ---------------------------------------------------------------------------
# C++ Stage 4 availability guard
# ---------------------------------------------------------------------------


def _get_field(obj: Any, name: str, default: Any = None) -> Any:
    if isinstance(obj, Mapping):
        return obj.get(name, default)
    return getattr(obj, name, default)


def _require_cpp_stage4_atomize_sbml():
    fn = getattr(_bionetgen_cpp, "atomize_sbml", None)
    if fn is None:
        raise AssertionError(
            "_bionetgen_cpp.atomize_sbml is not yet compiled in _bionetgen_cpp"
        )
    caps_fn = getattr(_bionetgen_cpp, "atomizer_capabilities", None)
    if caps_fn is not None:
        caps = caps_fn()
        if not bool(_get_field(caps, "events", False)):
            raise AssertionError(
                "_bionetgen_cpp.atomizer_capabilities()['events'] is False "
                "(C++ Stage 4 event lowering not yet enabled)"
            )
    elif not getattr(_bionetgen_cpp, "stage4_events_ready", False):
        raise AssertionError(
            "_bionetgen_cpp does not yet expose Stage 4 atomizer_capabilities()['events']"
        )
    return fn


# ---------------------------------------------------------------------------
# Canonicalization & comparison helpers
# ---------------------------------------------------------------------------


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
        "requires_ida": bool(algebraic_rules or fast_eq_rules),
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


def _assert_stage4_results_equal(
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


def _compare_stage4_case(
    sbml_xml: str,
    *,
    options: Optional[dict[str, Any]] = None,
    source_path: Optional[Path] = None,
    label: str = "",
) -> tuple[dict[str, Any], dict[str, Any]]:
    cpp_fn = _require_cpp_stage4_atomize_sbml()
    py_res = _py_atomize_sbml(sbml_xml, options=options, source_path=source_path)
    cpp_raw = _call_cpp_atomize_sbml(
        cpp_fn, sbml_xml, options=options, source_path=source_path
    )
    cpp_res = _normalize_cpp_atomize_result(cpp_raw)
    _assert_stage4_results_equal(py_res, cpp_res, label=label)
    return py_res, cpp_res


# ---------------------------------------------------------------------------
# Inline SBML builders covering every Stage 4 construct
# ---------------------------------------------------------------------------


def _wrap_sbml(body: str, *, model_id: str = "stage4_case") -> str:
    return (
        f'<?xml version="1.0" encoding="UTF-8"?>\n'
        f'<sbml xmlns="{SBML_NS}" level="3" version="2">'
        f'<model id="{model_id}" timeUnits="second">{body}</model></sbml>'
    )


def _math(body: str) -> str:
    return f'<math xmlns="{MATHML_NS}">{body}</math>'


def _coupled_native_event_model(
    *,
    model_id: str = "native_event",
    delay: str = "",
    priority: str = "",
    persistent: str = "true",
    operator: str = "lt",
    threshold: str = "0.75",
    trigger_initial_value: str = "true",
    use_values_from_trigger_time: str = "true",
    assignment: str = (
        '<eventAssignment variable="S2">'
        f'<math xmlns="{MATHML_NS}"><cn>1</cn></math>'
        "</eventAssignment>"
    ),
    compartment_size: str = "1",
    substance_units: str = "true",
) -> str:
    delay_xml = f"<delay>{_math(delay)}</delay>" if delay else ""
    priority_xml = f"<priority>{_math(priority)}</priority>" if priority else ""
    return _wrap_sbml(
        f"""
        <listOfCompartments>
          <compartment id="C" size="{compartment_size}" constant="true"/>
        </listOfCompartments>
        <listOfSpecies>
          <species id="S1" compartment="C" initialAmount="1" hasOnlySubstanceUnits="{substance_units}" constant="false"/>
          <species id="S2" compartment="C" initialAmount="2" hasOnlySubstanceUnits="{substance_units}" constant="false"/>
          <species id="S3" compartment="C" initialAmount="1" hasOnlySubstanceUnits="{substance_units}" constant="false"/>
        </listOfSpecies>
        <listOfParameters>
          <parameter id="k1" value="0.75" constant="true"/>
          <parameter id="k2" value="0.25" constant="true"/>
        </listOfParameters>
        <listOfReactions>
          <reaction id="consume" reversible="false">
            <listOfReactants>
              <speciesReference species="S1" stoichiometry="1" constant="true"/>
              <speciesReference species="S2" stoichiometry="2" constant="true"/>
            </listOfReactants>
            <listOfProducts><speciesReference species="S3" stoichiometry="1" constant="true"/></listOfProducts>
            <kineticLaw>{_math("<apply><times/><ci>k1</ci><ci>S1</ci><ci>S2</ci></apply>")}</kineticLaw>
          </reaction>
          <reaction id="release" reversible="false">
            <listOfReactants><speciesReference species="S3" stoichiometry="1" constant="true"/></listOfReactants>
            <listOfProducts>
              <speciesReference species="S1" stoichiometry="1" constant="true"/>
              <speciesReference species="S2" stoichiometry="1" constant="true"/>
            </listOfProducts>
            <kineticLaw>{_math("<apply><times/><ci>k2</ci><ci>S3</ci></apply>")}</kineticLaw>
          </reaction>
        </listOfReactions>
        <listOfEvents>
          <event id="reset" useValuesFromTriggerTime="{use_values_from_trigger_time}">
            {priority_xml}
            <trigger initialValue="{trigger_initial_value}" persistent="{persistent}">
              {_math(f"<apply><{operator}/><ci>S1</ci><cn>{threshold}</cn></apply>")}
            </trigger>
            {delay_xml}
            <listOfEventAssignments>{assignment}</listOfEventAssignments>
          </event>
        </listOfEvents>
        """,
        model_id=model_id,
    )


def _stage4_inline_cases() -> list[tuple[str, str, dict[str, Any], tuple[str, ...]]]:
    """Return ``(case_id, sbml_xml, options, expected_bngl_substrings)`` tuples."""
    cases: list[tuple[str, str, dict[str, Any], tuple[str, ...]]] = []

    # 1. Fixed-time scheduled lowering: setParameter, setVolume, setConcentration, continue=>1
    cases.append(
        (
            "scheduled/set_parameter_and_continue",
            _wrap_sbml(
                f"""
                <listOfCompartments><compartment id="C" size="1" constant="true"/></listOfCompartments>
                <listOfSpecies>
                  <species id="S1" compartment="C" initialAmount="10" hasOnlySubstanceUnits="true" constant="false"/>
                  <species id="S2" compartment="C" initialAmount="0" hasOnlySubstanceUnits="true" constant="false"/>
                </listOfSpecies>
                <listOfParameters><parameter id="k" value="1" constant="false"/></listOfParameters>
                <listOfReactions>
                  <reaction id="r" reversible="false">
                    <listOfReactants><speciesReference species="S1" stoichiometry="1" constant="true"/></listOfReactants>
                    <listOfProducts><speciesReference species="S2" stoichiometry="1" constant="true"/></listOfProducts>
                    <kineticLaw>{_math("<apply><times/><ci>k</ci><ci>S1</ci></apply>")}</kineticLaw>
                  </reaction>
                </listOfReactions>
                <listOfEvents>
                  <event id="E_param" useValuesFromTriggerTime="true">
                    <trigger initialValue="true" persistent="true">
                      {_math(f"<apply><geq/>{TIME_CSYMBOL}<cn>0.5</cn></apply>")}
                    </trigger>
                    <listOfEventAssignments>
                      <eventAssignment variable="k">{_math("<cn>3</cn>")}</eventAssignment>
                    </listOfEventAssignments>
                  </event>
                </listOfEvents>
                """,
                model_id="sched_param",
            ),
            {"atomize": False, "t_end": 2.0, "n_steps": 4},
            ('setParameter("k", "3")', "continue=>1"),
        )
    )
    cases.append(
        (
            "scheduled/set_volume_and_concentration_rescale",
            _wrap_sbml(
                f"""
                <listOfCompartments><compartment id="C" size="2" constant="false"/></listOfCompartments>
                <listOfSpecies>
                  <species id="S1" compartment="C" initialConcentration="3" hasOnlySubstanceUnits="false" constant="false"/>
                </listOfSpecies>
                <listOfEvents>
                  <event id="E_vol" useValuesFromTriggerTime="true">
                    <trigger initialValue="true" persistent="true">
                      {_math(f"<apply><geq/>{TIME_CSYMBOL}<cn>1.0</cn></apply>")}
                    </trigger>
                    <listOfEventAssignments>
                      <eventAssignment variable="C">{_math("<cn>4</cn>")}</eventAssignment>
                    </listOfEventAssignments>
                  </event>
                </listOfEvents>
                """,
                model_id="sched_vol",
            ),
            {"atomize": False, "t_end": 2.0, "n_steps": 4},
            ("setVolume(", "continue=>1"),
        )
    )
    cases.append(
        (
            "scheduled/set_concentration_scaled_and_boundary",
            _wrap_sbml(
                f"""
                <listOfCompartments><compartment id="C" size="0.1" constant="true"/></listOfCompartments>
                <listOfSpecies>
                  <species id="S1" compartment="C" initialAmount="1" hasOnlySubstanceUnits="false" boundaryCondition="true" constant="false"/>
                  <species id="S2" compartment="C" initialAmount="2" hasOnlySubstanceUnits="false" boundaryCondition="false" constant="false"/>
                </listOfSpecies>
                <listOfEvents>
                  <event id="E_conc" useValuesFromTriggerTime="true">
                    <trigger initialValue="true" persistent="true">
                      {_math(f"<apply><geq/>{TIME_CSYMBOL}<cn>0.5</cn></apply>")}
                    </trigger>
                    <listOfEventAssignments>
                      <eventAssignment variable="S1">{_math("<cn>3</cn>")}</eventAssignment>
                      <eventAssignment variable="S2">{_math("<cn>1</cn>")}</eventAssignment>
                    </listOfEventAssignments>
                  </event>
                </listOfEvents>
                """,
                model_id="sched_conc_boundary",
            ),
            {"atomize": False, "t_end": 1.0, "n_steps": 2},
            (
                'setConcentration("@C:M_S1()", "0.3")',
                'setConcentration("@C:M_S2()", "0.1")',
                "continue=>1",
            ),
        )
    )
    cases.append(
        (
            "scheduled/strict_time_gt_zero_after_t0",
            _wrap_sbml(
                f"""
                <listOfCompartments><compartment id="C" size="1" constant="true"/></listOfCompartments>
                <listOfSpecies>
                  <species id="S" compartment="C" initialAmount="1" hasOnlySubstanceUnits="true" boundaryCondition="true" constant="false"/>
                </listOfSpecies>
                <listOfEvents>
                  <event id="E0" useValuesFromTriggerTime="true">
                    <trigger initialValue="true" persistent="true">
                      {_math(f"<apply><gt/>{TIME_CSYMBOL}<cn>0</cn></apply>")}
                    </trigger>
                    <listOfEventAssignments>
                      <eventAssignment variable="S">{_math("<cn>10</cn>")}</eventAssignment>
                    </listOfEventAssignments>
                  </event>
                </listOfEvents>
                """,
                model_id="strict_zero",
            ),
            {"atomize": False, "t_end": 1.0, "n_steps": 2},
            ('setConcentration("@C:M_S()", "10")',),
        )
    )
    cases.append(
        (
            "scheduled/arccot_folded_assignment",
            _wrap_sbml(
                f"""
                <listOfParameters><parameter id="P44" value="0" constant="false"/></listOfParameters>
                <listOfEvents>
                  <event id="E44" useValuesFromTriggerTime="true">
                    <trigger initialValue="false" persistent="true">
                      {_math(f"<apply><gt/>{TIME_CSYMBOL}<cn>1.5</cn></apply>")}
                    </trigger>
                    <listOfEventAssignments>
                      <eventAssignment variable="P44">{_math("<apply><arccot/><cn>-0.1</cn></apply>")}</eventAssignment>
                    </listOfEventAssignments>
                  </event>
                </listOfEvents>
                """,
                model_id="arccot_event",
            ),
            {"atomize": False, "t_end": 2.0, "n_steps": 4},
            ('setParameter("P44", "-1.4711276743',),
        )
    )
    cases.append(
        (
            "scheduled/recurring_reset_event",
            _wrap_sbml(
                f"""
                <listOfParameters>
                  <parameter id="Q" value="0" constant="false"/>
                  <parameter id="reset" value="0" constant="false"/>
                </listOfParameters>
                <listOfEvents>
                  <event id="Qinc" useValuesFromTriggerTime="true" priority="1">
                    <trigger initialValue="false" persistent="false">
                      {_math(f"<apply><geq/><apply><minus/>{TIME_CSYMBOL}<ci>reset</ci></apply><cn>0.2</cn></apply>")}
                    </trigger>
                    <listOfEventAssignments>
                      <eventAssignment variable="reset">{_math(TIME_CSYMBOL)}</eventAssignment>
                      <eventAssignment variable="Q">{_math("<apply><plus/><ci>Q</ci><cn>0.2</cn></apply>")}</eventAssignment>
                    </listOfEventAssignments>
                  </event>
                </listOfEvents>
                """,
                model_id="recurring_reset",
            ),
            {"atomize": False, "t_end": 1.0, "n_steps": 10},
            ('setParameter("Q", "0.2")', 'setParameter("Q", "1")'),
        )
    )

    # 2. Native bng3_events lowering & variants
    cases.append(
        (
            "native/coupled_state_trigger",
            _coupled_native_event_model(),
            {"atomize": False, "t_end": 3.0, "n_steps": 10},
            (
                "begin bng3_events version 1",
                "trigger: S1_amt < 0.75",
                "assignment: S2_amt = 1",
            ),
        )
    )
    cases.append(
        (
            "native/conjunctive_state_trigger_and_delay",
            _coupled_native_event_model(
                model_id="conjunctive_native",
                delay="<cn>1</cn>",
                assignment=(
                    '<eventAssignment variable="S1">'
                    f'{_math("<cn>1</cn>")}</eventAssignment>'
                ),
            ).replace(
                "<apply><lt/><ci>S1</ci><cn>0.75</cn></apply>",
                "<apply><and/><apply><lt/><ci>S1</ci><cn>0.5</cn></apply>"
                "<apply><lt/><ci>S2</ci><cn>1.5</cn></apply></apply>",
            ),
            {"atomize": False, "t_end": 3.0, "n_steps": 10},
            (
                "begin bng3_events version 1",
                "trigger: (S1_amt < 0.5) && (S2_amt < 1.5)",
                "delay: 1",
            ),
        )
    )
    cases.append(
        (
            "native/two_state_trigger_and_moving_threshold",
            _coupled_native_event_model(
                model_id="two_state_moving",
                assignment=(
                    '<eventAssignment variable="S1">'
                    f'{_math("<piecewise><piece><cn>1</cn><apply><gt/><ci>S2</ci><cn>0.5</cn></apply></piece><otherwise><cn>0</cn></otherwise></piecewise>")}'
                    "</eventAssignment>"
                ),
                compartment_size="2",
                substance_units="false",
            ).replace(
                "<apply><lt/><ci>S1</ci><cn>0.75</cn></apply>",
                f"<apply><gt/><ci>S1</ci><apply><plus/><apply><times/><cn>0.1</cn>{TIME_CSYMBOL}</apply><ci>S2</ci></apply></apply>",
            ),
            {"atomize": False, "t_end": 3.0, "n_steps": 6},
            (
                "begin bng3_events version 1",
                "trigger: S1_amt / 2 > 0.1 * time + S2_amt / 2",
                "if((S2_amt / 2 > 0.5), 1, 0)",
            ),
        )
    )
    cases.append(
        (
            "native/non_strict_time_trigger_and_negated_complement",
            _wrap_sbml(
                f"""
                <listOfCompartments><compartment id="C" size="1" constant="true"/></listOfCompartments>
                <listOfSpecies>
                  <species id="S1" compartment="C" initialAmount="1" hasOnlySubstanceUnits="false" constant="false"/>
                  <species id="S2" compartment="C" initialAmount="0" hasOnlySubstanceUnits="false" constant="false"/>
                </listOfSpecies>
                <listOfParameters><parameter id="p" value="1" constant="false"/></listOfParameters>
                <listOfReactions>
                  <reaction id="r" reversible="false">
                    <listOfReactants><speciesReference species="S1" stoichiometry="1" constant="true"/></listOfReactants>
                    <listOfProducts><speciesReference species="S2" stoichiometry="1" constant="true"/></listOfProducts>
                    <kineticLaw>{_math("<apply><times/><ci>p</ci><ci>S1</ci></apply>")}</kineticLaw>
                  </reaction>
                </listOfReactions>
                <listOfEvents>
                  <event id="E1" useValuesFromTriggerTime="true">
                    <trigger initialValue="true" persistent="true">
                      {_math(f"<apply><not/><apply><lt/>{TIME_CSYMBOL}<cn>1.5</cn></apply></apply>")}
                    </trigger>
                    <listOfEventAssignments>
                      <eventAssignment variable="p">{_math("<apply><times/><cn>2</cn><ci>S2</ci></apply>")}</eventAssignment>
                    </listOfEventAssignments>
                  </event>
                </listOfEvents>
                """,
                model_id="negated_native_time",
            ),
            {"atomize": False, "t_end": 3.0, "n_steps": 6},
            (
                "begin bng3_events version 1",
                "trigger: time >= 1.5",
                "assignment: p_amt = 2 * S2_amt",
            ),
        )
    )
    cases.append(
        (
            "native/dynamic_compartment_rate_rule_event",
            _wrap_sbml(
                f"""
                <listOfCompartments><compartment id="cell" size="2" constant="false"/></listOfCompartments>
                <listOfSpecies>
                  <species id="S" compartment="cell" initialConcentration="0" hasOnlySubstanceUnits="false" constant="false"/>
                </listOfSpecies>
                <listOfRules>
                  <rateRule variable="cell">{_math("<cn>0.1</cn>")}</rateRule>
                </listOfRules>
                <listOfReactions>
                  <reaction id="inflow" reversible="false">
                    <listOfProducts><speciesReference species="S" stoichiometry="1" constant="true"/></listOfProducts>
                    <kineticLaw>{_math("<ci>cell</ci>")}</kineticLaw>
                  </reaction>
                </listOfReactions>
                <listOfEvents>
                  <event id="pulse" useValuesFromTriggerTime="true">
                    <trigger initialValue="false" persistent="true">
                      {_math("<apply><gt/><ci>S</ci><cn>0.5</cn></apply>")}
                    </trigger>
                    <listOfEventAssignments>
                      <eventAssignment variable="S">
                        {_math("<apply><plus/><ci>S</ci><apply><divide/><cn>1</cn><ci>cell</ci></apply></apply>")}
                      </eventAssignment>
                    </listOfEventAssignments>
                  </event>
                </listOfEvents>
                """,
                model_id="dynamic_comp_native",
            ),
            {"atomize": False, "t_end": 2.0, "n_steps": 4},
            ("begin bng3_events version 1", "cell_amt"),
        )
    )
    cases.append(
        (
            "native/ssa_state_event_action",
            _coupled_native_event_model(model_id="ssa_native"),
            {
                "atomize": False,
                "t_end": 1.0,
                "n_steps": 10,
                "actions": 'simulate({method=>"ssa", t_end=>1, n_steps=>10})',
            },
            ("begin bng3_events version 1", 'method=>"ssa"'),
        )
    )
    cases.append(
        (
            "native/non_strict_state_trigger_refused",
            _coupled_native_event_model(model_id="leq_refused", operator="leq"),
            {"atomize": False, "t_end": 3.0, "n_steps": 10},
            ("# Events NOT simulated", "remain untranslated"),
        )
    )
    cases.append(
        (
            "native/distrib_normal_in_event_assignment",
            _coupled_native_event_model(
                model_id="distrib_event",
                assignment=(
                    '<eventAssignment variable="S2">'
                    f'{_math(f"<apply>{DISTRIB_NORMAL_CSYMBOL}<cn>0</cn><cn>1.5</cn></apply>")}'
                    "</eventAssignment>"
                ),
            ),
            {"atomize": False, "t_end": 2.0, "n_steps": 4},
            (
                "begin bng3_events version 1",
                "assignment: S2_amt = distrib_normal(0, 1.5)",
            ),
        )
    )
    cases.append(
        (
            "native/index1_dae_with_delayed_event",
            _wrap_sbml(
                f"""
                <listOfCompartments><compartment id="C" size="1" constant="true"/></listOfCompartments>
                <listOfSpecies>
                  <species id="X" compartment="C" initialAmount="1" hasOnlySubstanceUnits="true" constant="false"/>
                  <species id="Z" compartment="C" initialAmount="1" hasOnlySubstanceUnits="true" constant="false"/>
                </listOfSpecies>
                <listOfParameters><parameter id="k" value="1" constant="true"/></listOfParameters>
                <listOfRules>
                  <algebraicRule>{_math("<apply><minus/><apply><power/><ci>Z</ci><cn>2</cn></apply><ci>X</ci></apply>")}</algebraicRule>
                </listOfRules>
                <listOfReactions>
                  <reaction id="decay" reversible="false">
                    <listOfReactants><speciesReference species="X" stoichiometry="1" constant="true"/></listOfReactants>
                    <listOfModifiers><modifierSpeciesReference species="Z"/></listOfModifiers>
                    <kineticLaw>{_math("<apply><times/><ci>k</ci><ci>Z</ci></apply>")}</kineticLaw>
                  </reaction>
                </listOfReactions>
                <listOfEvents>
                  <event id="reset" useValuesFromTriggerTime="true">
                    <trigger initialValue="false" persistent="true">
                      {_math("<apply><gt/><ci>X</ci><cn>0</cn></apply>")}
                    </trigger>
                    <delay>{_math("<apply><times/><ci>X</ci><cn>0.1</cn></apply>")}</delay>
                    <listOfEventAssignments>
                      <eventAssignment variable="X">{_math("<cn>0.25</cn>")}</eventAssignment>
                    </listOfEventAssignments>
                  </event>
                </listOfEvents>
                """,
                model_id="dae_event",
            ),
            {"atomize": False, "t_end": 0.2, "n_steps": 2, "native_dae_runtime": True},
            ("begin bng3_events version 1", "__algebraic_residual_0()"),
        )
    )

    # 3. Constant-gated events, priorities, persistence, useValuesFromTriggerTime, initialValue
    cases.append(
        (
            "semantics/constant_gated_true_and_false_events",
            _wrap_sbml(
                f"""
                <listOfParameters>
                  <parameter id="gate_on" value="1" constant="true"/>
                  <parameter id="gate_off" value="0" constant="true"/>
                  <parameter id="p1" value="0" constant="false"/>
                  <parameter id="p2" value="0" constant="false"/>
                </listOfParameters>
                <listOfEvents>
                  <event id="E_on" useValuesFromTriggerTime="true">
                    <trigger initialValue="true" persistent="true">
                      {_math(f"<apply><and/><apply><gt/>{TIME_CSYMBOL}<cn>1</cn></apply><apply><eq/><ci>gate_on</ci><cn>1</cn></apply></apply>")}
                    </trigger>
                    <listOfEventAssignments>
                      <eventAssignment variable="p1">{_math("<cn>5</cn>")}</eventAssignment>
                    </listOfEventAssignments>
                  </event>
                  <event id="E_off" useValuesFromTriggerTime="true">
                    <trigger initialValue="true" persistent="true">
                      {_math(f"<apply><and/><apply><gt/>{TIME_CSYMBOL}<cn>1</cn></apply><apply><eq/><ci>gate_off</ci><cn>1</cn></apply></apply>")}
                    </trigger>
                    <listOfEventAssignments>
                      <eventAssignment variable="p2">{_math("<cn>9</cn>")}</eventAssignment>
                    </listOfEventAssignments>
                  </event>
                </listOfEvents>
                """,
                model_id="constant_gated",
            ),
            {"atomize": False, "t_end": 3.0, "n_steps": 6},
            ('setParameter("p1", "5")',),
        )
    )
    cases.append(
        (
            "semantics/priorities_native_simultaneous_events",
            _coupled_native_event_model(
                model_id="native_priorities",
                priority="<cn>7</cn>",
            ).replace(
                "</listOfEvents>",
                f"""
                <event id="second" useValuesFromTriggerTime="true">
                  <priority>{_math("<cn>3</cn>")}</priority>
                  <trigger initialValue="true" persistent="true">
                    {_math("<apply><lt/><ci>S1</ci><cn>0.75</cn></apply>")}
                  </trigger>
                  <listOfEventAssignments>
                    <eventAssignment variable="S3">{_math("<cn>3</cn>")}</eventAssignment>
                  </listOfEventAssignments>
                </event>
                </listOfEvents>
                """,
            ),
            {"atomize": False, "t_end": 3.0, "n_steps": 6},
            ("begin bng3_events version 1", "priority: 7", "priority: 3"),
        )
    )
    cases.append(
        (
            "semantics/non_persistent_delayed_native_event",
            _coupled_native_event_model(
                model_id="non_persistent",
                delay="<cn>0.5</cn>",
                persistent="false",
            ),
            {"atomize": False, "t_end": 2.0, "n_steps": 10},
            ("begin bng3_events version 1", "persistent: false", "delay: 0.5"),
        )
    )
    cases.append(
        (
            "semantics/use_values_from_trigger_time_false",
            _coupled_native_event_model(
                model_id="exec_time_values",
                delay="<cn>0.5</cn>",
                use_values_from_trigger_time="false",
                assignment=(
                    '<eventAssignment variable="S2">'
                    f'{_math("<ci>S1</ci>")}</eventAssignment>'
                ),
            ),
            {"atomize": False, "t_end": 2.0, "n_steps": 10},
            (
                "begin bng3_events version 1",
                "use_values_from_trigger_time: false",
                "assignment: S2_amt = S1_amt",
            ),
        )
    )
    cases.append(
        (
            "semantics/initial_value_true_vs_false",
            _wrap_sbml(
                f"""
                <listOfParameters>
                  <parameter id="a" value="0" constant="false"/>
                  <parameter id="b" value="0" constant="false"/>
                </listOfParameters>
                <listOfEvents>
                  <event id="E_init_true" useValuesFromTriggerTime="true">
                    <trigger initialValue="true" persistent="true">
                      {_math(f"<apply><geq/>{TIME_CSYMBOL}<cn>0</cn></apply>")}
                    </trigger>
                    <listOfEventAssignments>
                      <eventAssignment variable="a">{_math("<cn>7</cn>")}</eventAssignment>
                    </listOfEventAssignments>
                  </event>
                  <event id="E_init_false" useValuesFromTriggerTime="true">
                    <trigger initialValue="false" persistent="true">
                      {_math(f"<apply><geq/>{TIME_CSYMBOL}<cn>0</cn></apply>")}
                    </trigger>
                    <listOfEventAssignments>
                      <eventAssignment variable="b">{_math("<cn>8</cn>")}</eventAssignment>
                    </listOfEventAssignments>
                  </event>
                </listOfEvents>
                """,
                model_id="initial_value_edge",
            ),
            {"atomize": False, "t_end": 2.0, "n_steps": 4},
            ('setParameter("b", "8")',),
        )
    )

    # 4. delay() and rateOf()
    cases.append(
        (
            "delay/bounded_constant_and_dynamic_horizon_delay",
            _wrap_sbml(
                f"""
                <listOfParameters>
                  <parameter id="x" value="1" constant="false"/>
                  <parameter id="y" value="1" constant="false"/>
                  <parameter id="z" value="1" constant="false"/>
                </listOfParameters>
                <listOfRules>
                  <rateRule variable="x">{_math(TIME_CSYMBOL)}</rateRule>
                  <assignmentRule variable="y">
                    {_math(f"<apply>{DELAY_CSYMBOL}<ci>x</ci><cn>3</cn></apply>")}
                  </assignmentRule>
                  <assignmentRule variable="z">
                    {_math(f"<apply>{DELAY_CSYMBOL}<ci>y</ci><apply><divide/>{TIME_CSYMBOL}<cn>2</cn></apply></apply>")}
                  </assignmentRule>
                </listOfRules>
                """,
                model_id="bounded_delay",
            ),
            {"atomize": False, "t_end": 1.0, "n_steps": 4},
            ("y() = 1.0", "z() = 1.0"),
        )
    )
    cases.append(
        (
            "delay/initial_assignment_presimulation_history",
            _wrap_sbml(
                f"""
                <listOfParameters>
                  <parameter id="x" value="0" constant="false"/>
                  <parameter id="y" constant="false"/>
                </listOfParameters>
                <listOfInitialAssignments>
                  <initialAssignment symbol="x">
                    {_math(f"<apply><sin/><apply><times/><cn>10</cn>{TIME_CSYMBOL}</apply></apply>")}
                  </initialAssignment>
                </listOfInitialAssignments>
                <listOfRules>
                  <assignmentRule variable="y">
                    {_math(f"<apply><plus/><cn>2</cn><apply>{DELAY_CSYMBOL}<ci>x</ci><cn>0.5</cn></apply></apply>")}
                  </assignmentRule>
                </listOfRules>
                """,
                model_id="delay_ia_history",
            ),
            {"atomize": False, "t_end": 1.0, "n_steps": 10},
            ("sin((10 * (time() - 0.5)))", "time() < 0.5"),
        )
    )
    cases.append(
        (
            "delay/dynamic_delay_retained_for_cvode",
            _wrap_sbml(
                f"""
                <listOfParameters>
                  <parameter id="z" constant="false"/>
                  <parameter id="x" value="0" constant="false"/>
                  <parameter id="y" constant="false"/>
                </listOfParameters>
                <listOfRules>
                  <assignmentRule variable="z">
                    {_math(f"<apply>{DELAY_CSYMBOL}<ci>x</ci><cn>1</cn></apply>")}
                  </assignmentRule>
                  <rateRule variable="x">{_math("<cn>1</cn>")}</rateRule>
                  <assignmentRule variable="y">
                    {_math(f"<apply>{DELAY_CSYMBOL}<ci>x</ci><ci>z</ci></apply>")}
                  </assignmentRule>
                </listOfRules>
                """,
                model_id="dynamic_delay_cvode",
            ),
            {"atomize": False, "t_end": 5.0, "n_steps": 10},
            ("y() = delay(x_amt, z())",),
        )
    )
    cases.append(
        (
            "rateof/delayed_rate_of_species_and_local_param_shadow",
            _wrap_sbml(
                f"""
                <listOfCompartments><compartment id="C" size="1" constant="true"/></listOfCompartments>
                <listOfSpecies>
                  <species id="S1" compartment="C" initialConcentration="5" hasOnlySubstanceUnits="false" constant="false"/>
                </listOfSpecies>
                <listOfParameters>
                  <parameter id="k1" value="1" constant="false"/>
                  <parameter id="P1" constant="false"/>
                </listOfParameters>
                <listOfRules>
                  <rateRule variable="k1">{_math("<cn>2</cn>")}</rateRule>
                  <assignmentRule variable="P1">
                    {_math(f"<apply>{DELAY_CSYMBOL}<apply>{RATEOF_CSYMBOL}<ci>S1</ci></apply><cn>1</cn></apply>")}
                  </assignmentRule>
                </listOfRules>
                <listOfReactions>
                  <reaction id="J0" reversible="false">
                    <listOfReactants><speciesReference species="S1" stoichiometry="1" constant="true"/></listOfReactants>
                    <kineticLaw>
                      {_math(f"<apply><plus/><apply><times/><cn>0.1</cn><ci>S1</ci></apply><apply>{RATEOF_CSYMBOL}<ci>k1</ci></apply></apply>")}
                      <listOfLocalParameters><localParameter id="k1" value="3"/></listOfLocalParameters>
                    </kineticLaw>
                  </reaction>
                </listOfReactions>
                """,
                model_id="delayed_rateof",
            ),
            {"atomize": False, "t_end": 5.0, "n_steps": 10},
            ("if(time() < (1), 0,",),
        )
    )
    cases.append(
        (
            "delay/rate_ruled_parameter_delayed_event",
            _wrap_sbml(
                f"""
                <listOfParameters><parameter id="P1" value="10" constant="false"/></listOfParameters>
                <listOfRules>
                  <rateRule variable="P1">{_math("<cn>-1</cn>")}</rateRule>
                </listOfRules>
                <listOfEvents>
                  <event id="E0" useValuesFromTriggerTime="true">
                    <trigger initialValue="false" persistent="true">
                      {_math("<apply><leq/><ci>P1</ci><cn>8.9</cn></apply>")}
                    </trigger>
                    <delay>{_math("<cn>2</cn>")}</delay>
                    <listOfEventAssignments>
                      <eventAssignment variable="P1">{_math("<apply><plus/><ci>P1</ci><cn>3</cn></apply>")}</eventAssignment>
                    </listOfEventAssignments>
                  </event>
                </listOfEvents>
                """,
                model_id="rate_ruled_delay_event",
            ),
            {"atomize": False, "t_end": 10.0, "n_steps": 100},
            ('setConcentration("M___rate_rule_state__P1()", "11.9")',),
        )
    )

    # 5. Equality triggers, periodic trig triggers, sinusoidal/cosh assignment rules
    cases.append(
        (
            "triggers/equality_trigger_refused",
            _coupled_native_event_model(
                model_id="eq_refused",
                operator="eq",
                threshold="0.5",
            ),
            {"atomize": False, "t_end": 3.0, "n_steps": 6},
            ("# Events NOT simulated", "remain untranslated"),
        )
    )
    cases.append(
        (
            "triggers/equality_gate_inside_conjunction",
            _wrap_sbml(
                f"""
                <listOfCompartments><compartment id="C" size="1" constant="true"/></listOfCompartments>
                <listOfSpecies>
                  <species id="S1" compartment="C" initialAmount="1" hasOnlySubstanceUnits="false" constant="false"/>
                  <species id="S2" compartment="C" initialAmount="0" hasOnlySubstanceUnits="false" constant="false"/>
                </listOfSpecies>
                <listOfParameters>
                  <parameter id="p" value="1" constant="false"/>
                  <parameter id="g" value="1" constant="false"/>
                </listOfParameters>
                <listOfReactions>
                  <reaction id="r" reversible="false">
                    <listOfReactants><speciesReference species="S1" stoichiometry="1" constant="true"/></listOfReactants>
                    <listOfProducts><speciesReference species="S2" stoichiometry="1" constant="true"/></listOfProducts>
                    <kineticLaw>{_math("<apply><times/><ci>p</ci><ci>S1</ci><ci>S1</ci><ci>S2</ci></apply>")}</kineticLaw>
                  </reaction>
                </listOfReactions>
                <listOfEvents>
                  <event id="E1" useValuesFromTriggerTime="true">
                    <trigger initialValue="true" persistent="true">
                      {_math("<apply><and/><apply><lt/><ci>S1</ci><cn>0.5</cn></apply><apply><eq/><ci>g</ci><cn>1</cn></apply></apply>")}
                    </trigger>
                    <listOfEventAssignments>
                      <eventAssignment variable="S2">{_math("<cn>0</cn>")}</eventAssignment>
                    </listOfEventAssignments>
                  </event>
                  <event id="E2" useValuesFromTriggerTime="true">
                    <trigger initialValue="true" persistent="true">
                      {_math(f"<apply><geq/>{TIME_CSYMBOL}<cn>2</cn></apply>")}
                    </trigger>
                    <listOfEventAssignments>
                      <eventAssignment variable="g">{_math("<apply><minus/><ci>g</ci><cn>1</cn></apply>")}</eventAssignment>
                    </listOfEventAssignments>
                  </event>
                </listOfEvents>
                """,
                model_id="eq_conj_gate",
            ),
            {"atomize": False, "t_end": 3.0, "n_steps": 6},
            ("begin bng3_events version 1", "trigger: (S1_amt < 0.5) && (g_amt == 1)"),
        )
    )
    cases.append(
        (
            "triggers/periodic_trig_oscillator",
            _wrap_sbml(
                f"""
                <listOfParameters><parameter id="p" value="0" constant="false"/></listOfParameters>
                <listOfEvents>
                  <event id="E_trig" useValuesFromTriggerTime="true">
                    <trigger initialValue="false" persistent="true">
                      {_math(f"<apply><gt/><apply><sin/><apply><times/><cn>2</cn>{TIME_CSYMBOL}</apply></apply><cn>0.5</cn></apply>")}
                    </trigger>
                    <listOfEventAssignments>
                      <eventAssignment variable="p">{_math("<apply><plus/><ci>p</ci><cn>1</cn></apply>")}</eventAssignment>
                    </listOfEventAssignments>
                  </event>
                </listOfEvents>
                """,
                model_id="periodic_trig",
            ),
            {"atomize": False, "t_end": 10.0, "n_steps": 20},
            ("begin bng3_events version 1", "__trig_osc_0"),
        )
    )
    cases.append(
        (
            "triggers/sinusoidal_assignment_rule_delayed_event",
            _wrap_sbml(
                f"""
                <listOfCompartments><compartment id="c" size="1" constant="true"/></listOfCompartments>
                <listOfSpecies>
                  <species id="S1" compartment="c" initialConcentration="0" boundaryCondition="true" constant="false"/>
                  <species id="S2" compartment="c" initialConcentration="0" boundaryCondition="false" constant="false"/>
                </listOfSpecies>
                <listOfRules>
                  <assignmentRule variable="S1">
                    {_math(f"<piecewise><piece><apply><sin/><apply><times/>{TIME_CSYMBOL}<cn>10</cn></apply></apply><apply><lt/>{TIME_CSYMBOL}<cn>2</cn></apply></piece><otherwise><cn>1</cn></otherwise></piecewise>")}
                  </assignmentRule>
                </listOfRules>
                <listOfEvents>
                  <event id="increment" useValuesFromTriggerTime="false">
                    <trigger initialValue="true" persistent="true">
                      {_math("<apply><lt/><ci>S1</ci><cn>0</cn></apply>")}
                    </trigger>
                    <delay>{_math("<cn>2</cn>")}</delay>
                    <listOfEventAssignments>
                      <eventAssignment variable="S2">{_math("<apply><plus/><ci>S2</ci><cn>1</cn></apply>")}</eventAssignment>
                    </listOfEventAssignments>
                  </event>
                </listOfEvents>
                """,
                model_id="sinusoidal_event",
            ),
            {"atomize": False, "t_end": 5.0, "n_steps": 50},
            (
                'setConcentration("@c:M_S2()", "1")',
                'setConcentration("@c:M_S2()", "3")',
            ),
        )
    )
    cases.append(
        (
            "triggers/cosh_assignment_rule_window",
            _wrap_sbml(
                f"""
                <listOfCompartments><compartment id="c" size="1" constant="true"/></listOfCompartments>
                <listOfSpecies>
                  <species id="S1" compartment="c" initialAmount="1" hasOnlySubstanceUnits="true" constant="false"/>
                </listOfSpecies>
                <listOfParameters><parameter id="P1" constant="false"/></listOfParameters>
                <listOfRules>
                  <assignmentRule variable="P1">
                    {_math(f"<apply><cosh/>{TIME_CSYMBOL}</apply>")}
                  </assignmentRule>
                </listOfRules>
                <listOfEvents>
                  <event id="E_cosh" useValuesFromTriggerTime="true">
                    <trigger initialValue="true" persistent="true">
                      {_math(f"<apply><and/><apply><gt/><apply><cosh/>{TIME_CSYMBOL}</apply><cn>9</cn></apply><apply><lt/><apply><cosh/>{TIME_CSYMBOL}</apply><cn>11</cn></apply></apply>")}
                    </trigger>
                    <delay>{_math("<cn>1</cn>")}</delay>
                    <listOfEventAssignments>
                      <eventAssignment variable="S1">{_math("<cn>5</cn>")}</eventAssignment>
                    </listOfEventAssignments>
                  </event>
                </listOfEvents>
                """,
                model_id="cosh_window",
            ),
            {"atomize": False, "t_end": 5.0, "n_steps": 50},
            ('setConcentration("@c:M_S1()", "5")',),
        )
    )

    return cases


# ---------------------------------------------------------------------------
# Corpus discovery: Issue 157, vendored BioModels (3), and SSTS event cases
# ---------------------------------------------------------------------------


def _issue157_acceptance_cases() -> list[tuple[str, str, dict[str, Any]]]:
    """Build Issue 157 native dynamic-event & delay-history cases."""
    libsbml = pytest.importorskip("libsbml")
    out: list[tuple[str, str, dict[str, Any]]] = []
    for case in integrated_boundaries.SUPPORTED_EVENT_CASES:
        xml = integrated_boundaries._source(libsbml, case)
        out.append(
            (
                f"issue157/{case[0]}",
                xml,
                {"atomize": False, "t_end": 10.0, "n_steps": 100},
            )
        )
    for case in integrated_boundaries.CASES:
        if case[0] in {"delay_state_history_a", "delay_state_history_b"}:
            t_end = 1.0 if case[0] == "delay_state_history_a" else 10.0
            xml = integrated_boundaries._source(libsbml, case)
            out.append(
                (
                    f"issue157/{case[0]}",
                    xml,
                    {"atomize": False, "t_end": t_end, "n_steps": 100},
                )
            )
    return out


_EVENT_BIOMODEL_NAMES = (
    "BIOMD0000000001.xml",
    "BIOMD0000000081.xml",
    "BIOMD0000000956.xml",
)


def _vendored_event_biomodel_cases() -> list[tuple[str, Path, bool, float]]:
    if not BIOMODELS_DIR.is_dir():
        return []
    cases: list[tuple[str, Path, bool, float]] = []
    for name in _EVENT_BIOMODEL_NAMES:
        path = BIOMODELS_DIR / name
        if not path.is_file():
            continue
        horizons = (10.0, 1000.0) if name == "BIOMD0000000001.xml" else (10.0,)
        for atomize in (False, True):
            for t_end in horizons:
                cases.append(
                    (f"{name}/atomize={atomize}/t_end={t_end:g}", path, atomize, t_end)
                )
    return cases


_EXTRA_EVENT_SSTS_IDS = (
    # Scheduled concentration/boundary/delay/priority/persistent/useValues/initialValue
    "00369",
    "00375",
    "00405",
    "00406",
    "00928",
    "00930",
    "00931",
    "00932",
    "00934",
    "00935",
    "00936",
    "00938",
    "00940",
    "00941",
    "00942",
    "00943",
    "00952",
    "00953",
    "00962",
    "00963",
    "00967",
    "00978",
    "00980",
    "00995",
    "00996",
    "00997",
    "01142",
    "01248",
    "01249",
    "01325",
    "01400",
    "01401",
    "01403",
    "01406",
    "01409",
    "01530",
    # Native bng3_events lowering SSTS cases
    "00353",
    "00374",
    "00387",
    "00403",
    "00444",
    "00663",
    "01575",
)


def _ssts_stage4_cases() -> list[dict[str, Any]]:
    if not SSTS_DIR.is_dir():
        return []
    all_semantic = _case_files(SSTS_DIR, ["semantic"])
    selected_128, _ = select_feature_cover(all_semantic, 128)
    by_id = {c["id"]: c for c in all_semantic}

    ordered: list[dict[str, Any]] = []
    seen: set[str] = set()
    logger.setQuietMode(True)
    try:
        parser = SBMLParser()
        for case in selected_128:
            xml = Path(case["path"]).read_text(encoding="utf-8")
            parsed = parser.parse(xml, source_path=Path(case["path"]))
            if parsed.events:
                ordered.append(case)
                seen.add(case["id"])
    finally:
        logger.setQuietMode(False)

    for cid in _EXTRA_EVENT_SSTS_IDS:
        if cid in by_id and cid not in seen:
            ordered.append(by_id[cid])
            seen.add(cid)
    return ordered


def _verify_ssts_stage4_parity(
    case: dict[str, Any],
    *,
    atomized_res: dict[str, Any],
    parsed: Any,
    work_dir: Path,
    label: str,
) -> Optional[str]:
    try:
        ref = _read_reference_case(case)
    except OfficialReferenceUnsupported:
        return None

    source_warnings = _merge_generated_warnings(
        _warnings(parsed), atomized_res["import_warnings"]
    )
    limitations = [
        *_simulation_limitations(source_warnings),
        *_warning_limitations(source_warnings),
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
    assert comparison["status"] in {
        "passed",
        "unsupported",
    }, f"[{label}] SSTS numerical parity failed: {comparison}"
    return str(comparison["status"])


# ---------------------------------------------------------------------------
# Stage 4 Differential Tests (C++ _bionetgen_cpp.atomize_sbml vs Python)
# ---------------------------------------------------------------------------

_INLINE_CASES = _stage4_inline_cases()
_BIOMODEL_CASES = _vendored_event_biomodel_cases()
_SSTS_STAGE4_CASES = _ssts_stage4_cases()


@pytest.mark.parametrize(
    ("case_id", "sbml_xml", "options", "expected_tokens"),
    _INLINE_CASES,
    ids=[c[0] for c in _INLINE_CASES],
)
def test_stage4_diff_inline_cases(
    case_id: str,
    sbml_xml: str,
    options: dict[str, Any],
    expected_tokens: tuple[str, ...],
) -> None:
    logger.setQuietMode(True)
    try:
        py_res, cpp_res = _compare_stage4_case(
            sbml_xml, options=options, label=f"inline/{case_id}"
        )
        assert py_res["success"] and cpp_res["success"]
        for tok in expected_tokens:
            assert tok in cpp_res["bngl"], f"[{case_id}] missing expected {tok!r}"
    finally:
        logger.setQuietMode(False)


def test_stage4_diff_issue157_acceptance_cases() -> None:
    issue_cases = _issue157_acceptance_cases()
    logger.setQuietMode(True)
    try:
        for case_id, xml, options in issue_cases:
            py_res, cpp_res = _compare_stage4_case(xml, options=options, label=case_id)
            assert py_res["success"] and cpp_res["success"], case_id
    finally:
        logger.setQuietMode(False)


@pytest.mark.parametrize(
    ("label", "biomodel_path", "atomize", "t_end"),
    _BIOMODEL_CASES,
    ids=[c[0] for c in _BIOMODEL_CASES],
)
def test_stage4_diff_vendored_event_biomodels(
    label: str, biomodel_path: Path, atomize: bool, t_end: float
) -> None:
    if not BIOMODELS_DIR.is_dir():
        return  # optional external corpus unavailable
    xml = biomodel_path.read_text(encoding="utf-8")
    logger.setQuietMode(True)
    try:
        py_res, cpp_res = _compare_stage4_case(
            xml,
            options={"atomize": atomize, "t_end": t_end},
            source_path=biomodel_path,
            label=f"biomodel/{label}",
        )
        assert py_res["success"] and cpp_res["success"]
        assert cpp_res["has_events"] is True
    finally:
        logger.setQuietMode(False)


@pytest.mark.parametrize(
    "case",
    _SSTS_STAGE4_CASES,
    ids=lambda c: f"{c['category']}/{c['id']}-{c['version']}",
)
def test_stage4_diff_ssts_event_delay_and_simulation_parity(
    case: dict[str, Any], tmp_path: Path
) -> None:
    if not SSTS_DIR.is_dir():
        return  # optional external corpus unavailable
    case_path = Path(case["path"])
    xml = case_path.read_text(encoding="utf-8")
    label = f"ssts/{case['id']}-{case['version']}"

    logger.setQuietMode(True)
    try:
        parsed = SBMLParser().parse(
            xml, source_path=case_path, native_dae_runtime=False
        )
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
            "native_dae_runtime": False,
        }
        _, cpp_res = _compare_stage4_case(
            xml, options=options, source_path=case_path, label=label
        )
        assert cpp_res["success"], f"[{label}] atomization failed: {cpp_res['error']}"
        _verify_ssts_stage4_parity(
            case,
            atomized_res=cpp_res,
            parsed=parsed,
            work_dir=tmp_path,
            label=label,
        )
    finally:
        logger.setQuietMode(False)


# ---------------------------------------------------------------------------
# Python Baseline Tests (always run even before C++ Stage 4 lands)
# ---------------------------------------------------------------------------


def test_stage4_python_baseline_inline_cases() -> None:
    logger.setQuietMode(True)
    try:
        for case_id, xml, options, expected_tokens in _INLINE_CASES:
            res = _py_atomize_sbml(xml, options=options)
            assert res["success"], (case_id, res["error"])
            assert res["bngl"], case_id
            for tok in expected_tokens:
                assert (
                    tok in res["bngl"]
                ), f"[{case_id}] missing expected token {tok!r}\n{res['bngl']}"
            if case_id == "semantics/constant_gated_true_and_false_events":
                assert 'setParameter("p2", "9")' not in res["bngl"]
            elif case_id == "semantics/initial_value_true_vs_false":
                assert 'setParameter("a", "7")' not in res["bngl"]
    finally:
        logger.setQuietMode(False)


def test_stage4_python_baseline_issue157_acceptance_cases() -> None:
    issue_cases = _issue157_acceptance_cases()
    assert len(issue_cases) == 6
    logger.setQuietMode(True)
    try:
        for case_id, xml, options in issue_cases:
            res = _py_atomize_sbml(xml, options=options)
            assert res["success"], (case_id, res["error"])
            assert res["bngl"], case_id
            if "event_" in case_id:
                assert res["has_events"] is True, case_id
                assert "begin bng3_events version 1" in res["bngl"], case_id
                assert res["has_lossy_warnings"] is False, (
                    case_id,
                    res["import_warnings"],
                )
            elif case_id.endswith("delay_state_history_a"):
                assert "delay(" not in res["bngl"].lower(), (case_id, res["bngl"])
                assert res["has_lossy_warnings"] is False, (
                    case_id,
                    res["import_warnings"],
                )
            else:
                assert "delay(_c_A(), (time() / 2))" in res["bngl"], (
                    case_id,
                    res["bngl"],
                )
                assert res["has_lossy_warnings"] is False, (
                    case_id,
                    res["import_warnings"],
                )
    finally:
        logger.setQuietMode(False)


def test_stage4_python_baseline_vendored_event_biomodels() -> None:
    if not BIOMODELS_DIR.is_dir():
        return  # optional external corpus unavailable
    assert len(_BIOMODEL_CASES) == 8

    logger.setQuietMode(True)
    try:
        for label, path, atomize, t_end in _BIOMODEL_CASES:
            xml = path.read_text(encoding="utf-8")
            res = _py_atomize_sbml(
                xml, options={"atomize": atomize, "t_end": t_end}, source_path=path
            )
            assert res["success"], (label, res["error"])
            assert res["bngl"], label
            assert res["has_events"] is True, label
            if path.name == "BIOMD0000000001.xml" and t_end >= 1000.0:
                assert 'setParameter("kf_0", "0")' in res["bngl"], label
            elif path.name == "BIOMD0000000081.xml":
                assert 'setConcentration("@EX:M_oxoM_EX()", "10")' in res["bngl"], label
    finally:
        logger.setQuietMode(False)


def test_stage4_python_baseline_ssts_event_delay_and_simulation_parity(
    tmp_path: Path,
) -> None:
    if not SSTS_DIR.is_dir():
        return  # optional external corpus unavailable
    assert len(_SSTS_STAGE4_CASES) >= 50

    logger.setQuietMode(True)
    counts = {"passed": 0, "unsupported": 0, "limitation": 0}
    native_passed = 0
    try:
        for case in _SSTS_STAGE4_CASES:
            case_path = Path(case["path"])
            xml = case_path.read_text(encoding="utf-8")
            parsed = SBMLParser().parse(
                xml, source_path=case_path, native_dae_runtime=False
            )
            ref = _read_reference_case(case)
            py_res = _py_atomize_sbml(
                xml,
                options={
                    "atomize": False,
                    "t_end": ref["start"] + ref["duration"],
                    "n_steps": ref["steps"],
                    "native_dae_runtime": False,
                },
                source_path=case_path,
            )
            assert py_res["success"], (case["id"], py_res["error"])
            status = _verify_ssts_stage4_parity(
                case,
                atomized_res=py_res,
                parsed=parsed,
                work_dir=tmp_path,
                label=f"py_ssts/{case['id']}",
            )
            assert status is not None
            counts[status] += 1
            if status == "passed" and "begin bng3_events" in py_res["bngl"]:
                native_passed += 1
    finally:
        logger.setQuietMode(False)

    assert counts["passed"] >= 45, counts
    assert native_passed >= 7, native_passed

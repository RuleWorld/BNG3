"""Focused regression tests for the 2026-11-30 BNG3 audit findings."""

from __future__ import annotations

import math
import runpy
from pathlib import Path
from types import SimpleNamespace
from unittest.mock import patch

import numpy as np
import pytest

import bionetgen

BASE_BNGL = """begin model
begin parameters
  k 1
end parameters
begin molecule types
  A()
  B()
end molecule types
begin seed species
  A() 10
  B() 0
end seed species
begin observables
  Molecules X A()
  Molecules Y B()
end observables
begin reaction rules
  A() -> B() k
end reaction rules
end model
"""


def _libsbml_errors(xml_path: Path) -> list[tuple[int, str]]:
    libsbml = pytest.importorskip("libsbml")
    doc = libsbml.readSBML(str(xml_path))
    doc.checkConsistency()
    return [
        (doc.getError(i).getErrorId(), doc.getError(i).getMessage())
        for i in range(doc.getNumErrors())
        if doc.getError(i).getSeverity() >= 2
    ]


def _rr_simulate(xml_path: Path, start: float, end: float, points: int):
    roadrunner = pytest.importorskip("roadrunner")
    rr = roadrunner.RoadRunner(str(xml_path.resolve()))
    rr.integrator.setValue("relative_tolerance", 1e-10)
    rr.integrator.setValue("absolute_tolerance", 1e-12)
    return rr.simulate(start, end, points)


# ---------------------------------------------------------------------------
# 1. SBML Core export preserves DAE algebraic rules
# ---------------------------------------------------------------------------


def test_sbml_export_preserves_nonlinear_algebraic_rule_and_roundtrips(tmp_path: Path):
    libsbml = pytest.importorskip("libsbml")
    helper = runpy.run_path(
        str(Path(__file__).resolve().parent / "test_atomizer_dae_ida.py")
    )
    src = tmp_path / "dae_src.xml"
    src.write_text(helper["_dae_sbml"](), encoding="utf-8")

    model = bionetgen.from_sbml(str(src))
    native = model.simulate(t_end=0.5, n_steps=2)
    assert native.observables["X"][-1] == pytest.approx(0.5625, abs=1e-6)
    assert native.observables["Z"][-1] == pytest.approx(0.75, abs=1e-6)

    exported = tmp_path / "dae_exported.xml"
    model.write_sbml(str(exported))

    assert _libsbml_errors(exported) == []
    doc = libsbml.readSBML(str(exported))
    alg_rules = [r for r in doc.getModel().getListOfRules() if r.isAlgebraic()]
    assert len(alg_rules) == 1

    # Round-tripping the exported SBML back into BNG3 preserves the exact DAE solution.
    reimported = bionetgen.from_sbml(str(exported))
    res = reimported.simulate(t_end=0.5, n_steps=2)
    assert res.observables["S1"][-1] == pytest.approx(0.5625, abs=1e-6)
    assert res.observables["S2"][-1] == pytest.approx(0.75, abs=1e-6)


def test_sbml_export_preserves_coupled_and_concentration_algebraic_rules(
    tmp_path: Path,
):
    libsbml = pytest.importorskip("libsbml")
    roadrunner = pytest.importorskip("roadrunner")
    helper = runpy.run_path(
        str(Path(__file__).resolve().parent / "test_atomizer_dae_ida.py")
    )

    # 1. Basic nonlinear DAE: RoadRunner must not silently drop the constraint.
    basic_src = tmp_path / "basic.xml"
    basic_src.write_text(helper["_dae_sbml"](), encoding="utf-8")
    basic_model = bionetgen.from_sbml(str(basic_src))
    basic_out = tmp_path / "basic_out.xml"
    basic_model.write_sbml(str(basic_out))
    assert _libsbml_errors(basic_out) == []
    with pytest.raises(RuntimeError, match="algebraic"):
        roadrunner.RoadRunner(str(basic_out.resolve()))

    # 2. Concentration-valued nonlinear DAE in C = 2: round-trips with exact values.
    conc_src = tmp_path / "conc.xml"
    conc_src.write_text(helper["_concentration_dae_sbml"](), encoding="utf-8")
    conc_model = bionetgen.from_sbml(str(conc_src))
    conc_native = conc_model.simulate(t_end=0.5, n_steps=2)
    conc_out = tmp_path / "conc_out.xml"
    conc_model.write_sbml(str(conc_out))
    assert _libsbml_errors(conc_out) == []
    conc_doc = libsbml.readSBML(str(conc_out))
    assert sum(r.isAlgebraic() for r in conc_doc.getModel().getListOfRules()) == 1
    conc_re = bionetgen.from_sbml(str(conc_out)).simulate(t_end=0.5, n_steps=2)
    assert conc_re.observables["S1"][-1] == pytest.approx(
        float(conc_native.observables["X"][-1]), abs=1e-6
    )
    assert conc_re.observables["S2"][-1] == pytest.approx(
        float(conc_native.observables["Z"][-1]), abs=1e-6
    )

    # 3. Coupled 2-equation parameter DAE: preserves both algebraic rules on round-trip.
    coupled_src = tmp_path / "coupled.xml"
    coupled_src.write_text(helper["_coupled_parameter_dae_sbml"](), encoding="utf-8")
    coupled_model = bionetgen.from_sbml(str(coupled_src))
    coupled_native = coupled_model.simulate(t_end=2.0, n_steps=4)
    coupled_out = tmp_path / "coupled_out.xml"
    coupled_model.write_sbml(str(coupled_out))
    assert _libsbml_errors(coupled_out) == []
    coupled_doc = libsbml.readSBML(str(coupled_out))
    assert sum(r.isAlgebraic() for r in coupled_doc.getModel().getListOfRules()) == 2
    coupled_re = bionetgen.from_sbml(str(coupled_out)).simulate(t_end=2.0, n_steps=4)
    # T = 2.5 + 2.0 = 4.5; x + y = 4.5, x * y = 1.0
    total = 4.5
    expected_x = (total + math.sqrt(total * total - 4.0)) / 2.0
    expected_y = 1.0 / expected_x
    assert coupled_native.observables["x_amt"][-1] == pytest.approx(
        expected_x, abs=1e-6
    )
    assert coupled_re.observables["x_amt"][-1] == pytest.approx(expected_x, abs=1e-6)
    assert coupled_re.observables["y_amt"][-1] == pytest.approx(expected_y, abs=1e-6)


# ---------------------------------------------------------------------------
# 2. Named time-dependent parameter across SBML Core, Multi, Python, MATLAB, C++, MEX
# ---------------------------------------------------------------------------


def test_named_time_dependent_parameter_preserved_across_exports(tmp_path: Path):
    libsbml = pytest.importorskip("libsbml")
    pytest.importorskip("roadrunner")

    expected = 10.0 * math.exp(-1.5)
    bngl = BASE_BNGL.replace("  k 1", "  k time()+1")
    src = tmp_path / "named_time.bngl"
    src.write_text(
        bngl
        + "generate_network({overwrite=>1})\n"
        + f'writeCPYfile({{prefix=>"{(tmp_path / "gen_py").as_posix()}"}})\n'
        + f'writeMfile({{prefix=>"{(tmp_path / "gen_m").as_posix()}"}})\n'
        + f'writeCPPfile({{prefix=>"{(tmp_path / "gen_cpp").as_posix()}"}})\n',
        encoding="utf-8",
    )
    model = bionetgen.load(str(src))
    native = model.simulate(t_end=1.0, n_steps=4)
    assert native.observables["X"][-1] == pytest.approx(expected, rel=1e-6)

    # Core SBML export
    sbml_path = tmp_path / "named_time.xml"
    model.write_sbml(str(sbml_path))
    assert _libsbml_errors(sbml_path) == []
    doc = libsbml.readSBML(str(sbml_path))
    k_param = doc.getModel().getParameter("k")
    assert k_param is not None
    assert not k_param.getConstant()
    rr_out = _rr_simulate(sbml_path, 0.0, 1.0, 2)
    assert rr_out[-1, 1] == pytest.approx(expected, rel=1e-6)

    # SBML-Multi export
    multi_path = tmp_path / "named_time_multi.xml"
    model.sbml_multi(str(multi_path))
    assert _libsbml_errors(multi_path) == []
    multi_doc = libsbml.readSBML(str(multi_path))
    k_multi = multi_doc.getModel().getParameter("k")
    assert k_multi is not None
    assert not k_multi.getConstant()
    assert any(
        r.isAssignment() and r.getVariable() == "k"
        for r in multi_doc.getModel().getListOfRules()
    )

    # Generated Python, MATLAB, C++
    model.execute()
    py_mod = runpy.run_path(str(tmp_path / "gen_py_pyode.py"))
    _, _, py_obs = py_mod["simulate"](timepoints=[0.0, 1.0])
    assert py_obs[-1, 0] == pytest.approx(expected, rel=1e-6)

    matlab_text = (tmp_path / "gen_m.m").read_text(encoding="utf-8")
    assert "calc_expressions(parameters, t)" in matlab_text
    assert "expressions(1) = (t + 1);" in matlab_text

    cpp_text = (tmp_path / "gen_cpp_cvode.h").read_text(encoding="utf-8")
    assert "calc_time_expressions( expressions, time );" in cpp_text
    assert "NV_Ith_S(expressions,0) = (t + 1);" in cpp_text

    mex_text = bionetgen._bionetgen_cpp.io.write_mex_string(
        model._model, model._network
    )
    assert "calc_time_expressions(local_expressions, t);" in mex_text
    assert "expressions[0] = (t + 1);" in mex_text


# ---------------------------------------------------------------------------
# 3. Core SBML export preserves user events with __pw_bp_ prefix
# ---------------------------------------------------------------------------


@pytest.mark.parametrize("event_id", ["reset", "__pw_bp_reset", "__pw_bp_1"])
def test_sbml_export_preserves_user_events_with_pw_bp_prefix(
    tmp_path: Path, event_id: str
):
    libsbml = pytest.importorskip("libsbml")
    pytest.importorskip("roadrunner")

    event_block = f"""begin bng3_events version 1
  event "{event_id}"
    trigger: time >= 0.5
    initial_value: true
    persistent: true
    use_values_from_trigger_time: true
    assignment: X = 0
  end event
end bng3_events
"""
    src = tmp_path / f"{event_id}.bngl"
    src.write_text(
        BASE_BNGL.replace("end model", event_block + "end model"), encoding="utf-8"
    )
    model = bionetgen.load(str(src))
    native = model.simulate(t_end=1.0, n_steps=2)
    assert native.observables["X"][-1] == pytest.approx(0.0, abs=1e-9)

    sbml_path = tmp_path / f"{event_id}.xml"
    model.write_sbml(str(sbml_path))
    assert _libsbml_errors(sbml_path) == []
    doc = libsbml.readSBML(str(sbml_path))
    assert doc.getModel().getNumEvents() == 1

    rr_out = _rr_simulate(sbml_path, 0.0, 1.0, 3)
    assert rr_out[-1, 1] == pytest.approx(0.0, abs=1e-6)


def test_sbml_export_preserves_pw_discont_event_when_parameter_is_referenced(
    tmp_path: Path,
):
    libsbml = pytest.importorskip("libsbml")
    bngl = """begin model
begin parameters
  __pw_discont 0
end parameters
begin molecule types
  A()
end molecule types
begin seed species
  A() 0
end seed species
begin observables
  Molecules X A()
end observables
begin reaction rules
  0 -> A() __pw_discont
end reaction rules
begin bng3_events version 1
  event "__pw_bp_1"
    trigger: time >= 0.5
    initial_value: true
    persistent: true
    use_values_from_trigger_time: true
    assignment: __pw_discont = 4
  end event
end bng3_events
end model
"""
    src = tmp_path / "used_discont.bngl"
    src.write_text(bngl, encoding="utf-8")
    model = bionetgen.load(str(src))
    native = model.simulate(t_end=1.0, n_steps=2)
    assert native.observables["X"][-1] == pytest.approx(2.0, abs=1e-6)

    sbml_path = tmp_path / "used_discont.xml"
    model.write_sbml(str(sbml_path))
    assert _libsbml_errors(sbml_path) == []
    doc = libsbml.readSBML(str(sbml_path))
    assert doc.getModel().getNumEvents() == 1
    assert doc.getModel().getParameter("__pw_discont") is not None


# ---------------------------------------------------------------------------
# 4 & 5. SBML Multi synthesis volume scaling & compartment S1 ID collision
# ---------------------------------------------------------------------------


@pytest.mark.parametrize("comp_name,expected_id", [("cell", "cell"), ("S1", "comp_S1")])
def test_sbml_core_and_multi_synthesis_volume_and_compartment_id_collision(
    tmp_path: Path, comp_name: str, expected_id: str
):
    libsbml = pytest.importorskip("libsbml")
    pytest.importorskip("roadrunner")

    bngl = f"""begin model
begin parameters
  k 1
end parameters
begin compartments
  {comp_name} 3 5
end compartments
begin molecule types
  A()
  B()
end molecule types
begin seed species
  @{comp_name}:A() 10
  @{comp_name}:B() 0
end seed species
begin observables
  Molecules X A()
  Molecules Y B()
end observables
begin reaction rules
  0 -> @{comp_name}:B() k
end reaction rules
end model
"""
    src = tmp_path / f"synth_{comp_name}.bngl"
    src.write_text(bngl, encoding="utf-8")
    model = bionetgen.load(str(src))
    native = model.simulate(t_end=1.0, n_steps=2)
    assert native.observables["Y"][-1] == pytest.approx(5.0, abs=1e-6)

    # Core SBML
    core_path = tmp_path / f"core_{comp_name}.xml"
    model.write_sbml(str(core_path))
    assert _libsbml_errors(core_path) == []
    core_doc = libsbml.readSBML(str(core_path))
    assert core_doc.getModel().getCompartment(expected_id) is not None
    rr = pytest.importorskip("roadrunner").RoadRunner(str(core_path.resolve()))
    rr.integrator.setValue("relative_tolerance", 1e-10)
    rr.integrator.setValue("absolute_tolerance", 1e-12)
    rr_out = rr.simulate(0.0, 1.0, 3, selections=["time", "S2", "Y"])
    assert rr_out[-1, 1] == pytest.approx(5.0, abs=1e-6)
    assert rr_out[-1, 2] == pytest.approx(5.0, abs=1e-6)

    # SBML-Multi
    multi_path = tmp_path / f"multi_{comp_name}.xml"
    model.sbml_multi(str(multi_path))
    assert _libsbml_errors(multi_path) == []
    multi_doc = libsbml.readSBML(str(multi_path))
    assert multi_doc.getModel().getCompartment(expected_id) is not None
    formula = multi_doc.getModel().getReaction(0).getKineticLaw().getFormula()
    assert expected_id in formula
    assert "k" in formula
    assert "*" in formula


# ---------------------------------------------------------------------------
# 6 & 7. JAX ODE variadic min/max and BNGL rint half-integer rounding
# ---------------------------------------------------------------------------


@pytest.mark.parametrize(
    "expr,expected",
    [
        ("max(1,2,X)", 10.0),
        ("min(12,15,X)", 10.0),
        ("max(X)", 10.0),
        ("min(X)", 10.0),
        ("rint(X/4)", 3.0),
        ("rint(X/5)", 2.0),
        ("rint(3.5)", 4.0),
        ("rint(-1.5) + 5", 4.0),
    ],
)
def test_jax_ode_min_max_and_rint_match_native(
    tmp_path: Path, expr: str, expected: float
):
    pytest.importorskip("jax")
    from bionetgen.jax_ode import simulate_jax_ode

    bngl = BASE_BNGL.replace("A() -> B() k", f"0 -> B() {expr}")
    src = tmp_path / "jax_expr.bngl"
    src.write_text(bngl, encoding="utf-8")
    model = bionetgen.load(str(src))

    native_val = float(model.simulate(t_end=1.0, n_steps=2).observables["Y"][-1])
    jax_val = float(
        simulate_jax_ode(model, t_end=1.0, n_steps=16)["concentrations"][-1, 1]
    )
    assert native_val == pytest.approx(expected, abs=1e-6)
    assert jax_val == pytest.approx(expected, abs=1e-5)


# ---------------------------------------------------------------------------
# 8. JAX SSA fails closed on integer population overflow
# ---------------------------------------------------------------------------


def test_jax_ssa_rejects_int32_population_overflow(tmp_path: Path):
    jax = pytest.importorskip("jax")
    from bionetgen import jax_ssa

    # Control: small population increments accurately.
    ok_bngl = BASE_BNGL.replace("A() -> B() k", "0 -> A() 100")
    ok_src = tmp_path / "jax_ssa_ok.bngl"
    ok_src.write_text(ok_bngl, encoding="utf-8")
    ok_res = jax_ssa.simulate(
        bionetgen.load(str(ok_src)),
        batch_size=1,
        n_steps=1,
        t_end=1.0,
        base_seed=42,
        max_steps=1,
    )
    assert int(ok_res["event_counts"][0]) == 1
    assert int(ok_res["final_species"][0, 0]) == 11

    # Overflow boundary in x32 mode must fail closed rather than wrapping negative.
    max_i32 = 2147483647
    ov_bngl = BASE_BNGL.replace("A() 10", f"A() {max_i32}").replace(
        "A() -> B() k", "0 -> A() 100"
    )
    ov_src = tmp_path / "jax_ssa_ov.bngl"
    ov_src.write_text(ov_bngl, encoding="utf-8")
    ov_model = bionetgen.load(str(ov_src))
    if not jax.config.jax_enable_x64:
        with pytest.raises(OverflowError, match="overflowed integer precision"):
            jax_ssa.simulate(
                ov_model,
                batch_size=1,
                n_steps=1,
                t_end=1.0,
                base_seed=42,
                max_steps=1,
            )
    else:
        res = jax_ssa.simulate(
            ov_model,
            batch_size=1,
            n_steps=1,
            t_end=1.0,
            base_seed=42,
            max_steps=1,
        )
        assert int(res["final_species"][0, 0]) == max_i32 + int(res["event_counts"][0])


# ---------------------------------------------------------------------------
# 9. Serial parameter scan & sensitivity analysis preserve pending continuation
# ---------------------------------------------------------------------------


def test_serial_scan_and_sensitivity_preserve_ode_continuation(tmp_path: Path):
    src = tmp_path / "cont.bngl"
    src.write_text(BASE_BNGL, encoding="utf-8")
    expected = 10.0 * math.exp(-3.0)

    # Parameter scan before continuation
    m1 = bionetgen.load(str(src))
    m1.simulate(t_end=1.0, n_steps=1)
    m1.set_parameter("k", 2.0)
    scan_res = m1.parameter_scan("k", values=[3.0, 4.0], t_end=1.0, n_steps=1)
    assert len(scan_res.results) == 2
    cont1 = m1.simulate(t_start=1.0, t_end=2.0, n_steps=1, continue_simulation=True)
    assert cont1.observables["X"][-1] == pytest.approx(expected, rel=1e-6)

    # Sensitivity analysis before continuation
    m2 = bionetgen.load(str(src))
    m2.simulate(t_end=1.0, n_steps=1)
    m2.set_parameter("k", 2.0)
    sens_res = m2.sensitivity_analysis(parameters=["k"], t_end=1.0, n_steps=1)
    assert sens_res.matrix.shape == (1, 2)
    cont2 = m2.simulate(t_start=1.0, t_end=2.0, n_steps=1, continue_simulation=True)
    assert cont2.observables["X"][-1] == pytest.approx(expected, rel=1e-6)


# ---------------------------------------------------------------------------
# 10. CPU/GPU parity comparator fails closed on zero-variance mismatch and NaN
# ---------------------------------------------------------------------------


def test_gpu_cpu_parity_comparator_rejects_zero_variance_mismatch_and_nan(
    tmp_path: Path,
):
    import sys

    repo_root = str(Path(__file__).resolve().parents[2])
    if repo_root not in sys.path:
        sys.path.insert(0, repo_root)
    import scripts.ci.check_stochastic_consistency as gate

    xml_path = tmp_path / "00001-sbml-l3v2.xml"
    xml_path.write_text(
        """<?xml version="1.0" encoding="UTF-8"?>
<sbml xmlns="http://www.sbml.org/sbml/level3/version2/core" level="3" version="2">
  <model id="m">
    <listOfCompartments>
      <compartment id="vol" size="1" spatialDimensions="3" constant="true"/>
    </listOfCompartments>
    <listOfSpecies>
      <species id="A" compartment="vol" initialAmount="10"
               hasOnlySubstanceUnits="true" boundaryCondition="false" constant="false"/>
    </listOfSpecies>
    <listOfReactions>
      <reaction id="decay" reversible="false">
        <listOfReactants>
          <speciesReference species="A" stoichiometry="1" constant="true"/>
        </listOfReactants>
        <kineticLaw>
          <math xmlns="http://www.w3.org/1998/Math/MathML"><ci>A</ci></math>
        </kineticLaw>
      </reaction>
    </listOfReactions>
  </model>
</sbml>
""",
        encoding="utf-8",
    )
    (tmp_path / "00001-settings.txt").write_text(
        "start: 0\nduration: 1\nsteps: 1\n", encoding="utf-8"
    )
    opts = SimpleNamespace(
        backend="metal",
        batch_size=16,
        seed_base=42,
        cpu_threads=1,
        max_sim_steps=0,
        parity_z_limit=5.0,
    )

    def trace(end_val: float, sd_val: float) -> dict:
        return {
            "observable_names": ["A"],
            "observable_means": {"A": [10.0, end_val]},
            "observable_stds": {"A": [0.0, sd_val]},
            "time": [0.0, 1.0],
        }

    cpu_trace = trace(10.0, 0.0)
    cpp = bionetgen._bionetgen_cpp

    with (
        patch.object(gate, "_run_gpu_batch", return_value=trace(10.0, 0.0)),
        patch.object(gate, "_run_cpu_batch", return_value=cpu_trace),
    ):
        same = gate._gpu_cpu_agreement(
            {"path": str(xml_path), "id": "00001"}, cpp, opts
        )
    assert same["passed"] is True
    assert same["max_abs_z"] == 0.0

    with (
        patch.object(gate, "_run_gpu_batch", return_value=trace(80.0, 0.0)),
        patch.object(gate, "_run_cpu_batch", return_value=cpu_trace),
    ):
        wrong_frozen = gate._gpu_cpu_agreement(
            {"path": str(xml_path), "id": "00001"}, cpp, opts
        )
    assert wrong_frozen["passed"] is False
    assert math.isinf(wrong_frozen["max_abs_z"])

    with (
        patch.object(gate, "_run_gpu_batch", return_value=trace(float("nan"), 0.0)),
        patch.object(gate, "_run_cpu_batch", return_value=cpu_trace),
    ):
        nan_res = gate._gpu_cpu_agreement(
            {"path": str(xml_path), "id": "00001"}, cpp, opts
        )
    assert nan_res["passed"] is False
    assert math.isinf(nan_res["max_abs_z"])

    with (
        patch.object(gate, "_run_gpu_batch", return_value=trace(80.0, 1.0)),
        patch.object(gate, "_run_cpu_batch", return_value=cpu_trace),
    ):
        finite_var = gate._gpu_cpu_agreement(
            {"path": str(xml_path), "id": "00001"}, cpp, opts
        )
    assert finite_var["passed"] is False
    assert finite_var["max_abs_z"] == pytest.approx(280.0, rel=1e-9)

"""Regression tests for round-2 audit defects on main (2026-11-30).

Each test reproduces a defect found during adversarial audit against `eff9d6a6`
and checks exact semantics against analytic solutions or independent oracles
(libSBML, libRoadRunner, JAX x64, and physical Metal GPU when available).
"""

from __future__ import annotations

import math
import runpy
from pathlib import Path

import numpy as np
import pytest

import bionetgen
from bionetgen import _bionetgen_cpp as cpp
from tests.validation import compare

BASE_BNGL = """\
begin model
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


def _dae_sbml() -> str:
    return """\
<?xml version="1.0" encoding="UTF-8"?>
<sbml xmlns="http://www.sbml.org/sbml/level3/version2/core" level="3" version="2">
  <model id="dae_test" substanceUnits="item" timeUnits="second" extentUnits="item">
    <listOfCompartments>
      <compartment id="C" spatialDimensions="3" size="1" constant="true"/>
    </listOfCompartments>
    <listOfSpecies>
      <species id="X" compartment="C" initialAmount="1" hasOnlySubstanceUnits="true"
               boundaryCondition="false" constant="false"/>
      <species id="Z" compartment="C" initialAmount="1" hasOnlySubstanceUnits="true"
               boundaryCondition="false" constant="false"/>
    </listOfSpecies>
    <listOfParameters>
      <parameter id="k" value="1" constant="true"/>
    </listOfParameters>
    <listOfRules>
      <algebraicRule>
        <math xmlns="http://www.w3.org/1998/Math/MathML">
          <apply><minus/>
            <apply><power/><ci>Z</ci><cn>2</cn></apply>
            <ci>X</ci>
          </apply>
        </math>
      </algebraicRule>
    </listOfRules>
    <listOfReactions>
      <reaction id="decay" reversible="false">
        <listOfReactants>
          <speciesReference species="X" stoichiometry="1" constant="true"/>
        </listOfReactants>
        <kineticLaw>
          <math xmlns="http://www.w3.org/1998/Math/MathML">
            <apply><times/><ci>k</ci><ci>Z</ci></apply>
          </math>
        </kineticLaw>
      </reaction>
    </listOfReactions>
  </model>
</sbml>
"""


# --------------------------------------------------------------------------- #
# 1. Topology edits: no protocol duplication, proper camelCase actions
# --------------------------------------------------------------------------- #


def test_topology_edit_does_not_duplicate_protocol_actions(tmp_path):
    src = BASE_BNGL.replace(
        "end model",
        'begin protocol\n  simulate({method=>"ode",t_end=>1,n_steps=>2})\nend protocol\nend model',
    )
    path = tmp_path / "proto.bngl"
    path.write_text(src, encoding="utf-8")
    m = bionetgen.load(str(path))
    assert len(m._model.protocol_actions) == 1

    m.add_parameter("unused0", 17)
    assert len(m._model.protocol_actions) == 1

    m.add_parameter("unused1", 23)
    assert len(m._model.protocol_actions) == 1


@pytest.mark.parametrize("block", ["protocol", "actions"])
@pytest.mark.parametrize(
    "action_line",
    [
        'addConcentration("A()", 1)',
        'setConcentration("A()", 5)',
        'setParameter("k", 2)',
    ],
)
def test_topology_edit_preserves_camel_case_positional_actions(
    tmp_path, block, action_line
):
    if block == "protocol":
        src = BASE_BNGL.replace(
            "end model",
            f"begin protocol\n  {action_line}\nend protocol\nend model",
        )
    else:
        src = BASE_BNGL + f"begin actions\n  {action_line}\nend actions\n"
    path = tmp_path / f"{block}.bngl"
    path.write_text(src, encoding="utf-8")
    m = bionetgen.load(str(path))
    m.add_parameter("extra_p", 42)
    assert m.get_parameter("extra_p").value == pytest.approx(42.0)
    if block == "protocol":
        assert len(m._model.protocol_actions) == 1
    else:
        assert len(m.actions) == 1


# --------------------------------------------------------------------------- #
# 2. NetWriter preserves named time-dependent parameters
# --------------------------------------------------------------------------- #


def test_write_net_preserves_named_time_dependent_parameter(tmp_path):
    src = BASE_BNGL.replace("k 1", "k time()+1")
    bngl_path = tmp_path / "clock.bngl"
    bngl_path.write_text(src, encoding="utf-8")
    m = bionetgen.load(str(bngl_path))
    expected = 10.0 * math.exp(-1.5)
    assert float(
        m.simulate(t_end=1.0, n_steps=4).observables["X"][-1]
    ) == pytest.approx(expected, rel=1e-5)

    net_path = tmp_path / "clock.net"
    m.write_net(str(net_path))
    assert "time()" in net_path.read_text(encoding="utf-8")

    driver = tmp_path / "driver.bngl"
    driver.write_text(
        f'readFile({{file=>"{net_path.as_posix()}"}})\n'
        f'simulate({{method=>"ode",t_end=>1,n_steps=>4,prefix=>"clock_rt"}})\n',
        encoding="utf-8",
    )
    bionetgen.load(str(driver)).execute()
    gdat = np.loadtxt(tmp_path / "clock_rt.gdat")
    assert float(gdat[-1, 1]) == pytest.approx(expected, rel=1e-5)


# --------------------------------------------------------------------------- #
# 3. DAE algebraic rules: preserved in SBML-Multi, fail-closed on lossy exports
# --------------------------------------------------------------------------- #


def test_dae_algebraic_rules_preserved_in_sbml_multi_and_refused_in_lossy_exports(
    tmp_path,
):
    libsbml = pytest.importorskip("libsbml")
    dae_xml = tmp_path / "dae.xml"
    dae_xml.write_text(_dae_sbml(), encoding="utf-8")
    m = bionetgen.from_sbml(str(dae_xml))

    # Native IDA matches exact analytic solution X(0.5) = 0.5625, Z(0.5) = 0.75.
    res = m.simulate(t_end=0.5, n_steps=2)
    assert float(res.observables["X"][-1]) == pytest.approx(0.5625, rel=1e-5)
    assert float(res.observables["Z"][-1]) == pytest.approx(0.75, rel=1e-5)

    # SBML-Multi preserves algebraicRule and passes libSBML consistency check.
    multi_path = tmp_path / "dae_multi.xml"
    m.sbml_multi(str(multi_path))
    doc = libsbml.readSBML(str(multi_path))
    doc.checkConsistency()
    severe = [
        doc.getError(i).getErrorId()
        for i in range(doc.getNumErrors())
        if doc.getError(i).getSeverity() >= 2
    ]
    assert severe == []
    alg_rules = [r for r in doc.getModel().getListOfRules() if r.isAlgebraic()]
    assert len(alg_rules) == 1

    # Lossy exports that cannot represent algebraic rules fail closed.
    with pytest.raises(ValueError, match="algebraic rules"):
        m.save(str(tmp_path / "dae.bngl"))
    with pytest.raises(ValueError, match="algebraic rules"):
        m.to_bngl()
    with pytest.raises(ValueError, match="algebraic rules"):
        m.write_net(str(tmp_path / "dae.net"))
    with pytest.raises(ValueError, match="algebraic rules"):
        m.write_matlab(str(tmp_path / "dae.m"))
    with pytest.raises(ValueError, match="algebraic rules"):
        m.write_xml(str(tmp_path / "dae_bng.xml"))


# --------------------------------------------------------------------------- #
# 4. JAX ODE preserves compartment/unit seed scaling when parameters is passed
# --------------------------------------------------------------------------- #


def test_jax_ode_preserves_typed_unit_seed_scaling_with_parameters_dict(tmp_path):
    pytest.importorskip("jax")
    from bionetgen.jax_ode import simulate_jax_ode

    src = """\
setOption("NumberPerQuantityUnit", 6.02214076e23)
begin model
begin units
  substanceUnits = mol
  volumeUnits = L
  timeUnits = s
end units
begin parameters
  k 0 [s^-1]
  c0 0.5 [uM]
end parameters
begin compartments
  cell 3 2 [fL]
end compartments
begin molecule types
  A()
end molecule types
begin seed species
  @cell:A() c0 [uM]
end seed species
begin observables
  Molecules X A()
end observables
begin reaction rules
  @cell:A() -> 0 k
end reaction rules
end model
"""
    path = tmp_path / "typed_seed.bngl"
    path.write_text(src, encoding="utf-8")
    m = bionetgen.load(str(path))
    native_init = float(m.simulate(t_end=1.0, n_steps=1).concentrations[0, 0])
    # 0.5 uM * 2 fL * N_A = 1e-21 mol * 6.02214076e23 = 602.214076 molecules.
    assert native_init == pytest.approx(602.214076, rel=1e-6)

    for params, scale in [
        (None, 1.0),
        ({}, 1.0),
        ({"k": 0.0}, 1.0),
        ({"c0": 1.0}, 2.0),
    ]:
        out = simulate_jax_ode(m, t_end=1.0, n_steps=2, parameters=params)
        assert float(out["concentrations"][0, 0]) == pytest.approx(
            native_init * scale, rel=1e-5
        )


# --------------------------------------------------------------------------- #
# 5. SBML-Multi includes NumberPerQuantityUnit in bimolecular compartment rates
# --------------------------------------------------------------------------- #


@pytest.mark.parametrize("npq", [1, 5])
def test_sbml_multi_includes_number_per_quantity_unit_in_bimolecular_rates(
    tmp_path, npq
):
    libsbml = pytest.importorskip("libsbml")
    roadrunner = pytest.importorskip("roadrunner")

    src = f"""\
setOption("NumberPerQuantityUnit", {npq})
begin model
begin parameters
  k 1
end parameters
begin compartments
  cell 3 2
end compartments
begin molecule types
  A()
  B()
end molecule types
begin seed species
  @cell:A() 10
  @cell:B() 10
end seed species
begin observables
  Molecules X A()
end observables
begin reaction rules
  @cell:A() + @cell:B() -> 0 k
end reaction rules
end model
"""
    path = tmp_path / f"npq_{npq}.bngl"
    path.write_text(src, encoding="utf-8")
    m = bionetgen.load(str(path))
    expected = 10.0 / (1.0 + 10.0 / (npq * 2.0))
    assert float(
        m.simulate(t_end=1.0, n_steps=2).observables["X"][-1]
    ) == pytest.approx(expected, rel=1e-5)

    multi_path = tmp_path / f"npq_{npq}_multi.xml"
    m.sbml_multi(str(multi_path))
    doc = libsbml.readSBML(str(multi_path))
    doc.checkConsistency()
    severe = [
        doc.getError(i).getErrorId()
        for i in range(doc.getNumErrors())
        if doc.getError(i).getSeverity() >= 2
    ]
    assert severe == []

    doc.disablePackage(
        "http://www.sbml.org/sbml/level3/version1/multi/version1", "multi"
    )
    rr = roadrunner.RoadRunner(libsbml.writeSBMLToString(doc))
    rr.integrator.setValue("relative_tolerance", 1e-10)
    rr_out = rr.simulate(0.0, 1.0, 3, ["time", "X"])
    assert float(rr_out[-1, 1]) == pytest.approx(expected, rel=1e-5)


# --------------------------------------------------------------------------- #
# 6. Subnormal float32 rates fail closed on BatchSsa (Metal/GPU) and JAX SSA f32,
#    while JAX SSA with x64 preserves float64 rate constants
# --------------------------------------------------------------------------- #


def test_subnormal_float32_rate_fails_closed_in_jax_ssa_and_gpu(tmp_path):
    jax = pytest.importorskip("jax")
    from bionetgen import jax_ssa

    src = BASE_BNGL.replace("k 1", "k 1e-39").replace("A() 10", "A() 100000000")
    path = tmp_path / "subnormal.bngl"
    path.write_text(src, encoding="utf-8")
    m = bionetgen.load(str(path))

    # Default float32 JAX SSA fails closed instead of silently returning 0 events.
    with pytest.raises((RuntimeError, OverflowError), match="float32"):
        jax_ssa.simulate(m, batch_size=4, t_end=1e32, n_steps=2, base_seed=317)

    # With x64 enabled, float64 rates are preserved and produce expected ~10 events/run.
    with jax.enable_x64():
        out = jax_ssa.simulate(m, batch_size=16, t_end=1e32, n_steps=2, base_seed=317)
        assert int(np.sum(out["event_counts"])) > 0

    # If Metal GPU is available, metal batch SSA must also fail closed on subnormal f32.
    if cpp.default_gpu_backend() == "metal":
        with pytest.raises(RuntimeError, match="float32"):
            m.simulate_batch_ssa(
                backend="metal", batch_size=4, t_end=1e32, n_steps=2, base_seed=317
            )


# --------------------------------------------------------------------------- #
# 7. Parallel parameter_scan preserves generate_network({max_iter=>...})
# --------------------------------------------------------------------------- #


def test_parallel_parameter_scan_preserves_generate_network_max_iter(tmp_path):
    src = """\
begin model
begin parameters
  k 1
end parameters
begin molecule types
  A(s~a~b~c~d)
end molecule types
begin seed species
  A(s~a) 10
end seed species
begin observables
  Molecules Final A(s~d)
end observables
begin reaction rules
  A(s~a) -> A(s~b) k
  A(s~b) -> A(s~c) k
  A(s~c) -> A(s~d) k
end reaction rules
end model
generate_network({max_iter=>1, overwrite=>1})
"""
    path = tmp_path / "chain.bngl"
    path.write_text(src, encoding="utf-8")
    m = bionetgen.load(str(path))
    serial = m.parameter_scan("k", values=[1.0, 2.0], t_end=2.0, n_steps=2, parallel=0)
    parallel = m.parameter_scan(
        "k", values=[1.0, 2.0], t_end=2.0, n_steps=2, parallel=2
    )
    np.testing.assert_allclose(serial.final("Final"), [0.0, 0.0], atol=1e-12)
    np.testing.assert_allclose(parallel.final("Final"), [0.0, 0.0], atol=1e-12)


# --------------------------------------------------------------------------- #
# 8. writeCPYfile: parameter-dependent y0, solver options, and failure check
# --------------------------------------------------------------------------- #


def test_write_cpyfile_updates_parameter_dependent_initial_species(tmp_path):
    src = (
        BASE_BNGL.replace("k 1", "k 1\n  N 10").replace("A() 10", "A() N")
        + "generate_network({overwrite=>1})\n"
        + f'writeCPYfile({{prefix=>"{(tmp_path / "seed_py").as_posix()}"}})\n'
    )
    path = tmp_path / "seed_py.bngl"
    path.write_text(src, encoding="utf-8")
    m = bionetgen.load(str(path))
    m.execute()

    mod = runpy.run_path(str(tmp_path / "seed_py_pyode.py"))
    for n_val in (10.0, 25.0):
        pars = mod["default_parameters"].copy()
        pars[mod["param_names"].index("N")] = n_val
        _, _, obs = mod["simulate"](timepoints=[0.0, 1.0], parameters=pars)
        assert float(obs[0, 0]) == pytest.approx(n_val, rel=1e-9)
        assert float(obs[-1, 0]) == pytest.approx(n_val * math.exp(-1.0), rel=1e-5)


def test_write_cpyfile_honors_max_step_max_num_steps_and_stiff(tmp_path):
    pulse = BASE_BNGL.replace("A() -> B() k", "0 -> B() exp(0-((time()-0.51)/0.005)^2)")
    analytic = 0.005 * math.sqrt(math.pi)

    p_step = tmp_path / "pulse_step.bngl"
    p_step.write_text(
        pulse
        + "generate_network({overwrite=>1})\n"
        + f'writeCPYfile({{prefix=>"{(tmp_path / "pulse_step").as_posix()}",max_step=>0.001,max_num_steps=>5000}})\n',
        encoding="utf-8",
    )
    bionetgen.load(str(p_step)).execute()
    step_code = (tmp_path / "pulse_step_pyode.py").read_text(encoding="utf-8")
    assert "hmax=" in step_code
    assert "mxstep=5000" in step_code
    mod_step = runpy.run_path(str(tmp_path / "pulse_step_pyode.py"))
    _, _, obs_step = mod_step["simulate"](timepoints=[0.0, 1.0])
    assert float(obs_step[-1, 1]) == pytest.approx(analytic, rel=5e-3)

    p_nonstiff = tmp_path / "pulse_rk45.bngl"
    p_nonstiff.write_text(
        pulse
        + "generate_network({overwrite=>1})\n"
        + f'writeCPYfile({{prefix=>"{(tmp_path / "pulse_rk45").as_posix()}",stiff=>0,max_step=>0.001}})\n',
        encoding="utf-8",
    )
    bionetgen.load(str(p_nonstiff)).execute()
    rk_code = (tmp_path / "pulse_rk45_pyode.py").read_text(encoding="utf-8")
    assert "method='RK45'" in rk_code
    mod_rk = runpy.run_path(str(tmp_path / "pulse_rk45_pyode.py"))
    _, _, obs_rk = mod_rk["simulate"](timepoints=[0.0, 1.0])
    assert float(obs_rk[-1, 1]) == pytest.approx(analytic, rel=5e-3)


def test_write_cpyfile_raises_on_odeint_solver_failure(tmp_path):
    src = (
        BASE_BNGL.replace("A() -> B() k", "0 -> B() (1+0.5*sin(10000*time()))")
        + "generate_network({overwrite=>1})\n"
        + f'writeCPYfile({{prefix=>"{(tmp_path / "osc").as_posix()}"}})\n'
    )
    path = tmp_path / "osc.bngl"
    path.write_text(src, encoding="utf-8")
    bionetgen.load(str(path)).execute()
    mod = runpy.run_path(str(tmp_path / "osc_pyode.py"))
    with pytest.raises(RuntimeError, match="ODE integration failed"):
        mod["simulate"](timepoints=[0.0, 1.0])


# --------------------------------------------------------------------------- #
# 9. BatchSsa CPU fails closed when continuous event pushes species past int32
# --------------------------------------------------------------------------- #


@pytest.mark.parametrize("threads", [1, 2])
def test_cpu_batch_ssa_event_overflow_fails_closed_instead_of_clamping(
    tmp_path, threads
):
    event_block = """\
begin bng3_events version 1
  event "setB"
    trigger: time >= 0.5
    initial_value: true
    persistent: true
    use_values_from_trigger_time: true
    assignment: Y = 3000000000
  end event
end bng3_events
"""
    src = BASE_BNGL.replace("k 1", "k 0").replace(
        "end model", event_block + "end model"
    )
    path = tmp_path / "ev_overflow.bngl"
    path.write_text(src, encoding="utf-8")
    m = bionetgen.load(str(path))
    with pytest.raises(RuntimeError, match="int32 range"):
        m.simulate_batch_ssa(
            backend="cpu", batch_size=2, threads=threads, n_steps=2, t_end=1.0
        )


# --------------------------------------------------------------------------- #
# 10 & 11. Validation comparator: BNGL rint and stochastic ensemble time grids
# --------------------------------------------------------------------------- #


def test_compare_net_uses_bngl_half_up_rint(tmp_path):
    template = """\
begin parameters
  1 k RATE
end parameters
begin species
  1 A() 10
  2 B() 0
end species
begin reactions
  1 1 2 k
end reactions
"""
    for i, rate in enumerate(["rint(2.5)", "2", "3"]):
        (tmp_path / f"r{i}.net").write_text(
            template.replace("RATE", rate), encoding="utf-8"
        )
    nets = [compare.parse_net(tmp_path / f"r{i}.net") for i in range(3)]
    assert compare.compare_net(nets[0], nets[1]).ok is False
    assert compare.compare_net(nets[0], nets[2]).ok is True


def test_compare_stochastic_rejects_inconsistent_time_grid_within_ensemble():
    labels = ["time", "X"]
    ref = np.array([[0.0, 0.0], [1.0, 1.0], [2.0, 2.0]])
    skew = np.array([[0.0, 0.0], [10.0, 1.0], [20.0, 2.0]])
    diff = compare.compare_stochastic(
        [(ref, labels), (ref, labels)],
        [(ref, labels), (skew, labels)],
        columns="exact",
    )
    assert diff.ok is False
    assert "time grid" in diff.note

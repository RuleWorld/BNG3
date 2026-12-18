"""Regression tests for daily red-team pass 2026-12-18."""

import os
import tempfile

import numpy as np
import pytest

import bionetgen


def _load_bngl(tmp_path, name, content):
    path = tmp_path / name
    path.write_text(content, encoding="utf-8")
    return bionetgen.load(str(path)), path


def test_psa_delayed_completion_updates_downstream_propensities(tmp_path):
    """Delayed completions in PSA must recompute downstream reaction propensities.

    When A depletes before t=tau and B arrives via A -> B (delay=tau), B -> C
    must see the updated B population immediately instead of staying frozen at
    a stale zero propensity.
    """
    bngl = """
begin model
begin parameters
  k1 20.0
  k2 5.0
  tau 1.0
end parameters
begin molecule types
  A()
  B()
  C()
end molecule types
begin seed species
  A() 10
  B() 0
  C() 0
end seed species
begin observables
  Molecules A_obs A()
  Molecules B_obs B()
  Molecules C_obs C()
end observables
begin reaction rules
  A() -> B() k1 delay=tau
  B() -> C() k2
end reaction rules
end model
"""
    model, _ = _load_bngl(tmp_path, "psa_delay_cascade.bngl", bngl)
    res_ode = model.simulate(
        method="ode", t_end=4.0, n_steps=40, atol=1e-10, rtol=1e-10
    )
    res_psa = model.simulate(method="psa", t_end=4.0, n_steps=40, seed=42)

    # By t=4 (3 seconds after B arrives with rate k2=5), exp(-15) ~ 3e-7:
    # all 10 molecules must have converted to C in both ODE and PSA.
    assert float(res_ode.observables["C_obs"][-1]) == pytest.approx(10.0, abs=1e-4)
    assert float(res_psa.observables["A_obs"][-1]) == pytest.approx(0.0, abs=1e-9)
    assert float(res_psa.observables["B_obs"][-1]) == pytest.approx(0.0, abs=1e-9)
    assert float(res_psa.observables["C_obs"][-1]) == pytest.approx(10.0, abs=1e-9)


@pytest.mark.parametrize("method", ["pla", "psa"])
def test_pla_and_psa_preserve_delayed_completions_across_continue(tmp_path, method):
    """PLA and PSA must persist in-flight delayed completions across continue=>1.

    A -> B (k=1, delay=1) starting from A(0)=200 has ~79 molecules in-flight at
    t=0.5. Continuing from t=0.5 to t=10.0 must deliver all in-flight molecules
    so total mass A(10) + B(10) == 200 is conserved (matching ODE and SSA).
    """
    bngl = f"""
begin model
begin parameters
  k 1.0
  tau 1.0
end parameters
begin molecule types
  A()
  B()
end molecule types
begin seed species
  A() 200
  B() 0
end seed species
begin observables
  Molecules A_obs A()
  Molecules B_obs B()
end observables
begin reaction rules
  A() -> B() k delay=tau
end reaction rules
end model
begin actions
  simulate({{method=>"{method}",t_end=>0.5,n_steps=>5,seed=>42}})
  simulate({{method=>"{method}",t_end=>10.0,n_steps=>19,continue=>1,seed=>42}})
end actions
"""
    bngl_path = tmp_path / f"{method}_delay_continue.bngl"
    bngl_path.write_text(bngl, encoding="utf-8")
    res = bionetgen.run(str(bngl_path), out=str(tmp_path))[0]

    # At t=0.5, some A molecules have been consumed into the delay queue (B is still 0).
    assert float(res["A_obs"][5]) < 170.0
    assert float(res["B_obs"][5]) == pytest.approx(0.0, abs=1e-9)

    # By t=10.0, all A and all in-flight delayed completions have finished:
    # exact mass conservation requires A(10) + B(10) == 200.
    total_end = float(res["A_obs"][-1]) + float(res["B_obs"][-1])
    assert total_end == pytest.approx(200.0, abs=1e-6)
    assert float(res["B_obs"][-1]) > 195.0


def test_python_dde_export_emits_helpers_used_in_delay_expression(tmp_path):
    """writeCPYfile must emit helper defs needed by reaction delay= expressions."""
    bngl = """
begin model
begin parameters
  k 0.5
  t1 1.0
  t2 2.0
  flag 1
end parameters
begin molecule types
  A()
  B()
end molecule types
begin seed species
  A() 10.0
  B() 0.0
end seed species
begin observables
  Molecules A_obs A()
  Molecules B_obs B()
end observables
begin reaction rules
  A() -> B() k delay=if(flag, min(t1, t2), max(t1, t2))
end reaction rules
end model
begin actions
  generate_network({overwrite=>1})
  writeCPYfile({t_end=>4,n_steps=>40,atol=>1e-10,rtol=>1e-10})
end actions
"""
    bngl_path = tmp_path / "dde_delay_helper.bngl"
    bngl_path.write_text(bngl, encoding="utf-8")
    bionetgen.run(str(bngl_path), out=str(tmp_path))

    py_files = list(tmp_path.glob("*_pyode.py"))
    assert len(py_files) == 1
    py_code = py_files[0].read_text(encoding="utf-8")
    ns = {}
    exec(compile(py_code, str(py_files[0]), "exec"), ns)

    ts = np.linspace(0.0, 4.0, 41)
    _, _, obs_out = ns["simulate"](timepoints=ts)

    # Compare against independent native ODE DDE and analytical solution:
    # A(t) = 10*exp(-0.5*t); B(t) = 0 for t <= 1, 10*(1 - exp(-0.5*(t-1))) for t > 1.
    exact_b = np.where(ts <= 1.0, 0.0, 10.0 * (1.0 - np.exp(-0.5 * (ts - 1.0))))
    assert np.max(np.abs(obs_out[:, 1] - exact_b)) < 1e-4


@pytest.mark.parametrize("stiff", [1, 0])
def test_python_export_respects_tfun_step_discontinuity_knots(tmp_path, stiff):
    """writeCPYfile must split integration at time-indexed step TFUN knots.

    A narrow pulse of height 100 on [1.0, 1.05] over t_end=10 has exact integral
    5.0. Without step-knot splitting, adaptive ODE solvers step over the pulse
    and produce 0.0 instead of 5.0.
    """
    bngl = f"""
begin model
begin molecule types
  A()
end molecule types
begin seed species
  A() 0.0
end seed species
begin observables
  Molecules A_obs A()
end observables
begin functions
  src() = tfun([0.0, 1.0, 1.05, 10.0], [0.0, 100.0, 0.0, 0.0], time, method=>"step")
end functions
begin reaction rules
  0 -> A() src()
end reaction rules
end model
begin actions
  generate_network({{overwrite=>1}})
  writeCPYfile({{t_end=>10,n_steps=>10,stiff=>{stiff},atol=>1e-10,rtol=>1e-10}})
end actions
"""
    bngl_path = tmp_path / f"tfun_pulse_stiff{stiff}.bngl"
    bngl_path.write_text(bngl, encoding="utf-8")
    bionetgen.run(str(bngl_path), out=str(tmp_path))

    py_files = list(tmp_path.glob("*_pyode.py"))
    assert len(py_files) == 1
    py_code = py_files[0].read_text(encoding="utf-8")
    ns = {}
    exec(compile(py_code, str(py_files[0]), "exec"), ns)

    ts = np.linspace(0.0, 10.0, 11)
    _, _, obs_out = ns["simulate"](timepoints=ts)

    # Exact integral: 0 at t<=1, 5.0 for t>=2 (since pulse is [1.0, 1.05] with height 100).
    assert float(obs_out[0, 0]) == pytest.approx(0.0, abs=1e-9)
    assert float(obs_out[1, 0]) == pytest.approx(0.0, abs=1e-9)
    assert float(obs_out[2, 0]) == pytest.approx(5.0, abs=1e-4)
    assert float(obs_out[-1, 0]) == pytest.approx(5.0, abs=1e-4)


def test_jax_ode_resolves_relative_tfun_file_from_model_directory(tmp_path):
    """simulate_jax_ode must resolve relative TFUN paths against model.source_path."""
    jax = pytest.importorskip("jax")
    _ = jax
    from bionetgen.jax_ode import simulate_jax_ode

    (tmp_path / "pulse.tfun").write_text(
        "# time value\n0.0 0.0\n1.0 5.0\n2.0 0.0\n5.0 0.0\n",
        encoding="utf-8",
    )
    bngl = """
begin model
begin molecule types
  A()
end molecule types
begin seed species
  A() 0.0
end seed species
begin observables
  Molecules A_obs A()
end observables
begin functions
  src() = tfun('pulse.tfun', time, method=>"step")
end functions
begin reaction rules
  0 -> A() src()
end reaction rules
end model
"""
    model, _ = _load_bngl(tmp_path, "rel_tfun.bngl", bngl)
    res_nat = model.simulate(
        method="ode", t_end=4.0, n_steps=40, atol=1e-10, rtol=1e-10
    )
    res_jax = simulate_jax_ode(model, t_end=4.0, n_steps=40)

    nat_a = np.asarray(res_nat.observables["A_obs"], dtype=float)
    jax_a = np.asarray(res_jax["concentrations"][:, 0], dtype=float)
    assert np.max(np.abs(jax_a - nat_a)) < 1e-4
    assert float(jax_a[-1]) == pytest.approx(5.0, abs=1e-4)


def test_jax_ode_respects_step_tfun_discontinuity_knots_and_left_limit(tmp_path):
    """simulate_jax_ode must split RK4 steps at step-TFUN knots and use left-limits."""
    jax = pytest.importorskip("jax")
    import jax.numpy as jnp
    from bionetgen.jax_ode import simulate_jax_ode

    # Case 1: narrow pulse [1.0, 1.05] with height 100 over t_end=10, n_steps=10 -> exact 5.0
    bngl_pulse = """
begin model
begin parameters
  k 1.0
end parameters
begin molecule types
  A()
end molecule types
begin seed species
  A() 0.0
end seed species
begin observables
  Molecules A_obs A()
end observables
begin functions
  src() = tfun([0.0, 1.0, 1.05, 10.0], [0.0, 100.0, 0.0, 0.0], time, method=>"step")
end functions
begin reaction rules
  0 -> A() k*src()
end reaction rules
end model
"""
    model_pulse, _ = _load_bngl(tmp_path, "jax_pulse.bngl", bngl_pulse)
    res_pulse = simulate_jax_ode(model_pulse, t_end=10.0, n_steps=10)
    a_pulse = np.asarray(res_pulse["concentrations"][:, 0], dtype=float)
    assert float(a_pulse[0]) == pytest.approx(0.0, abs=1e-6)
    assert float(a_pulse[1]) == pytest.approx(0.0, abs=1e-6)
    assert float(a_pulse[2]) == pytest.approx(5.0, abs=1e-3)
    assert float(a_pulse[-1]) == pytest.approx(5.0, abs=1e-3)

    # Verify jax.jit + jax.grad compatibility wrt parameter k (dA(10)/dk == 5.0)
    def final_a(k_val):
        out = simulate_jax_ode(
            model_pulse,
            t_end=10.0,
            n_steps=10,
            parameters={"k": k_val},
            return_jax=True,
        )
        return out["concentrations"][-1, 0]

    grad_k = float(jax.jit(jax.grad(final_a))(jnp.asarray(1.0)))
    assert grad_k == pytest.approx(5.0, abs=1e-3)

    # Case 2: grid-aligned step jump at t=4.0: rate=3 on [0,4), rate=7 on [4,5] -> exact 19.0
    bngl_jump = """
begin model
begin molecule types
  A()
end molecule types
begin seed species
  A() 0.0
end seed species
begin observables
  Molecules A_obs A()
end observables
begin functions
  src() = tfun([2.0, 4.0], [3.0, 7.0], time, method=>"step")
end functions
begin reaction rules
  0 -> A() src()
end reaction rules
end model
"""
    model_jump, _ = _load_bngl(tmp_path, "jax_jump.bngl", bngl_jump)
    res_jump = simulate_jax_ode(model_jump, t_end=5.0, n_steps=50)
    a_jump = np.asarray(res_jump["concentrations"][:, 0], dtype=float)
    assert float(a_jump[40]) == pytest.approx(12.0, abs=1e-4)
    assert float(a_jump[-1]) == pytest.approx(19.0, abs=1e-4)

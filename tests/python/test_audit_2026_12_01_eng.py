"""Regression tests for Domain 3 (ENG-1 through ENG-9) of the 2026-12-01 audit.

Covers:
- ENG-1: CVODE and IDA root returns do not spuriously fire/double-fire unrelated
  events near their threshold.
- ENG-2: NFnext Metal/CUDA kernels never fire zero-propensity rules when `pick`
  underflows or flushes to zero, and Metal compiles NFnext shaders in safe math mode.
- ENG-3: MetalSsaBackend and NfnextMetalBackend release all MRR Obj-C/Metal objects
  so repeated GPU simulations keep a bounded memory footprint.
- ENG-4: OdeIntegrator::eventSideDerivative differentiates `time()` and arbitrary
  exponents (parameterized and variable) so impossible strict triggers do not fire.
- ENG-5: SSA does not double-fire events triggered via cascade from `initial_value:
  false` events at `t_start`.
- ENG-6: OdeIntegrator::correctAlgebraicState converges on strictly positive
  sub-micromolar algebraic rules (`sqrt`, `ln`) without exiting the real domain.
- ENG-7: OdeIntegrator::outputTimes pins the final timestamp to `t_end`, keeping
  `continue=>1` with explicit `t_start` working on large non-dyadic horizons.
- ENG-8: PlaSimulator and PsaSimulator populate `OdeResult::functions` consistently
  with OdeIntegrator.
- ENG-9: Interactive `--console` clears pre-existing file actions and recovers cleanly
  after failed commands without wedging the session.
"""

from __future__ import annotations

import gc
import os
from pathlib import Path
import subprocess
import sys

import numpy as np
import pytest

import bionetgen
import bionetgen._bionetgen_cpp as cpp


def _usable_metal_backend() -> bool:
    for entry in bionetgen.gpu_backend_capabilities():
        if entry.get("name") == "metal" and entry.get("available"):
            return True
    return False


def _find_bng_cpp() -> Path:
    env_bin = os.environ.get("BNG_CPP")
    if env_bin and Path(env_bin).exists():
        return Path(env_bin)
    ext_dir = Path(cpp.__file__).resolve().parent
    for name in ("bng_cpp", "bng_cpp.exe"):
        candidate = ext_dir / name
        if candidate.exists():
            return candidate
    repo_root = Path(__file__).resolve().parents[2]
    for name in ("bng_cpp", "bng_cpp.exe"):
        candidate = repo_root / "build" / "cpp" / name
        if candidate.exists():
            return candidate
    pytest.fail("bng_cpp executable not found via BNG_CPP, extension dir, or build/cpp")


# ---------------------------------------------------------------------------
# ENG-1: CVODE and IDA root returns near threshold
# ---------------------------------------------------------------------------


@pytest.mark.parametrize(
    ("initial_value", "assignment", "expected_z"),
    [
        ("true", "Z_obs = 1", 0.0),
        ("false", "Z_obs = Z_obs + 1", 1.0),
    ],
)
def test_eng1_cvode_unrelated_root_return_does_not_spuriously_fire(
    initial_value: str, assignment: str, expected_z: float
) -> None:
    bngl = f"""begin model
begin parameters
  k 1.0
end parameters
begin molecule types
  X()
  Y()
  Z()
end molecule types
begin seed species
  X() 5.0
  Y() 0.0
  Z() 0.0
end seed species
begin observables
  Molecules X_obs X()
  Molecules Y_obs Y()
  Molecules Z_obs Z()
end observables
begin reaction rules
  0 -> X() k
end reaction rules
begin bng3_events version 1
  event "ev1"
    trigger: time >= 1e-10
    initial_value: true
    persistent: true
    use_values_from_trigger_time: true
    assignment: Y_obs = 1
  end event
  event "ev2"
    trigger: X_obs >= 5.0
    initial_value: {initial_value}
    persistent: true
    use_values_from_trigger_time: true
    assignment: {assignment}
  end event
end bng3_events
end model"""
    model = cpp.parse_string(bngl)
    net = cpp.generate_network(model)
    res = cpp.simulate_ode(model, net, t_end=1.0, n_steps=4, rtol=1e-9, atol=1e-12)
    y_obs = np.asarray(res["observables"]["Y_obs"], dtype=float)
    z_obs = np.asarray(res["observables"]["Z_obs"], dtype=float)
    assert y_obs[0] == pytest.approx(0.0)
    assert y_obs[-1] == pytest.approx(1.0)
    np.testing.assert_allclose(z_obs, expected_z, atol=1e-12)


def test_eng1_cvode_simultaneous_genuine_crossings_still_both_fire() -> None:
    bngl = """begin model
begin parameters
  k 1.0
end parameters
begin molecule types
  X()
  Y()
  Z()
end molecule types
begin seed species
  X() 5.0
  Y() 0.0
  Z() 0.0
end seed species
begin observables
  Molecules X_obs X()
  Molecules Y_obs Y()
  Molecules Z_obs Z()
end observables
begin reaction rules
  0 -> X() k
end reaction rules
begin bng3_events version 1
  event "ev1"
    trigger: time >= 0.5
    initial_value: true
    persistent: true
    use_values_from_trigger_time: true
    assignment: Y_obs = Y_obs + 1
  end event
  event "ev2"
    trigger: X_obs >= 5.5
    initial_value: true
    persistent: true
    use_values_from_trigger_time: true
    assignment: Z_obs = Z_obs + 1
  end event
end bng3_events
end model"""
    model = cpp.parse_string(bngl)
    net = cpp.generate_network(model)
    res = cpp.simulate_ode(model, net, t_end=1.0, n_steps=4, rtol=1e-9, atol=1e-12)
    assert res["observables"]["Y_obs"][-1] == pytest.approx(1.0)
    assert res["observables"]["Z_obs"][-1] == pytest.approx(1.0)


@pytest.mark.parametrize(
    ("initial_value", "assignment", "expected_z"),
    [
        ("true", "Z_obs = 1", 0.0),
        ("false", "Z_obs = Z_obs + 1", 1.0),
    ],
)
def test_eng1_ida_dae_unrelated_root_return_does_not_spuriously_fire(
    initial_value: str, assignment: str, expected_z: float
) -> None:
    bngl = f"""begin model
begin parameters
  k 1.0
end parameters
begin molecule types
  X()
  Y()
  Z()
  W()
end molecule types
begin seed species
  X() 5.0
  Y() 0.0
  Z() 0.0
  W() 10.0
end seed species
begin observables
  Molecules X_obs X()
  Molecules Y_obs Y()
  Molecules Z_obs Z()
  Molecules W_obs W()
end observables
begin reaction rules
  0 -> X() k
end reaction rules
begin bng3_events version 1
  event "ev1"
    trigger: time >= 1e-10
    initial_value: true
    persistent: true
    use_values_from_trigger_time: true
    assignment: Y_obs = 1
  end event
  event "ev2"
    trigger: X_obs >= 5.0
    initial_value: {initial_value}
    persistent: true
    use_values_from_trigger_time: true
    assignment: {assignment}
  end event
end bng3_events
end model"""
    model = cpp.parse_string(bngl)
    net = cpp.generate_network(model)
    res = cpp.simulate_ode(
        model,
        net,
        t_end=1.0,
        n_steps=4,
        rtol=1e-9,
        atol=1e-12,
        algebraic_rules=[("W_obs", "W_obs - 2.0 * X_obs")],
    )
    y_obs = np.asarray(res["observables"]["Y_obs"], dtype=float)
    z_obs = np.asarray(res["observables"]["Z_obs"], dtype=float)
    x_obs = np.asarray(res["observables"]["X_obs"], dtype=float)
    w_obs = np.asarray(res["observables"]["W_obs"], dtype=float)
    assert y_obs[0] == pytest.approx(0.0)
    assert y_obs[-1] == pytest.approx(1.0)
    np.testing.assert_allclose(z_obs, expected_z, atol=1e-12)
    np.testing.assert_allclose(w_obs, 2.0 * x_obs, rtol=1e-6, atol=1e-9)


# ---------------------------------------------------------------------------
# ENG-2: NFnext Metal GPU kernels must never fire zero-propensity rules
# ---------------------------------------------------------------------------


def test_eng2_nfnext_metal_graph_never_fires_zero_propensity_rule() -> None:
    model = cpp.parse_string("""begin model
begin parameters
  k0 0.0
  k1 2e-38
end parameters
begin molecule types
  A(s~u~p, b)
  B(a)
end molecule types
begin seed species
  A(s~u, b) 1
  B(a) 1
end seed species
begin observables
  Molecules Ap A(s~p)
end observables
begin reaction rules
  A(s~u) -> A(s~p) k0
  A(b) + B(a) -> A(b!1).B(a!1) k1
end reaction rules
end model""")
    if not _usable_metal_backend():
        with pytest.raises(RuntimeError):
            cpp.simulate_nfnext_gpu(
                model,
                [0.0, 1e38],
                batch_size=16,
                seed=42,
                backend="metal",
                mode="graph",
            )
        return
    res = cpp.simulate_nfnext_gpu(
        model, [0.0, 1e38], batch_size=256, seed=42, backend="metal", mode="graph"
    )
    ap_final = np.asarray(res["observables"]["Ap"], dtype=float)[:, -1]
    assert int(np.sum(ap_final > 0.0)) == 0


def test_eng2_nfnext_metal_unary_never_fires_zero_propensity_rule() -> None:
    model = cpp.parse_string("""begin model
begin parameters
  k0 0.0
  k1 2e-38
end parameters
begin molecule types
  A(s~u~p~q)
end molecule types
begin seed species
  A(s~u) 1
end seed species
begin observables
  Molecules Ap A(s~p)
  Molecules Aq A(s~q)
end observables
begin reaction rules
  A(s~u) -> A(s~p) k0
  A(s~u) -> A(s~q) k1
end reaction rules
end model""")
    if not _usable_metal_backend():
        with pytest.raises(RuntimeError):
            cpp.simulate_nfnext_gpu(
                model,
                [0.0, float(2.0**120)],
                batch_size=16,
                seed=42,
                backend="metal",
                mode="unary",
            )
        return
    res = cpp.simulate_nfnext_gpu(
        model,
        [0.0, float(2.0**120)],
        batch_size=256,
        seed=42,
        backend="metal",
        mode="unary",
    )
    ap_final = np.asarray(res["observables"]["Ap"], dtype=float)[:, -1]
    assert int(np.sum(ap_final > 0.0)) == 0


# ---------------------------------------------------------------------------
# ENG-3: Metal MRR leak regression (bounded memory across repeated calls)
# ---------------------------------------------------------------------------


def test_eng3_metal_repeated_runs_keep_bounded_memory() -> None:
    graph_model = cpp.parse_string("""begin model
begin parameters
  k 1.0
end parameters
begin molecule types
  A(s~u~p, b)
  B(a)
end molecule types
begin seed species
  A(s~u, b) 30
  B(a) 30
end seed species
begin observables
  Molecules Au A(s~u)
  Molecules Ap A(s~p)
end observables
begin reaction rules
  A(s~u) -> A(s~p) k
  A(b) + B(a) -> A(b!1).B(a!1) k
end reaction rules
end model""")
    if sys.platform != "darwin" or not _usable_metal_backend():
        if not _usable_metal_backend():
            with pytest.raises(RuntimeError):
                cpp.simulate_nfnext_gpu(
                    graph_model, [0.0, 0.2], batch_size=16, seed=1, backend="metal"
                )
        return
    import resource

    ssa_model = cpp.parse_string("""begin model
begin parameters
  k 1.0
end parameters
begin molecule types
  A()
  B()
end molecule types
begin seed species
  A() 50
  B() 0
end seed species
begin observables
  Molecules A_obs A()
  Molecules B_obs B()
end observables
begin reaction rules
  A() -> B() k
end reaction rules
end model""")
    ssa_net = cpp.generate_network(ssa_model)

    # Warm up pipeline/buffers and establish steady-state peak RSS.
    for i in range(2):
        res = cpp.simulate_nfnext_gpu(
            graph_model,
            [0.0, 0.25, 0.5, 0.75, 1.0],
            batch_size=4000,
            seed=100 + i,
            backend="metal",
            mode="graph",
        )
        del res
        res_ssa = cpp.simulate_batch_ssa_gpu(
            ssa_model,
            ssa_net,
            batch_size=8000,
            t_end=1.0,
            n_steps=20,
            base_seed=200 + i,
            backend="metal",
        )
        del res_ssa
    gc.collect()
    rss_after_warmup = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss

    # Before the fix, 8 iterations leaked >150 MB of Metal buffers and RSS.
    for i in range(8):
        res = cpp.simulate_nfnext_gpu(
            graph_model,
            [0.0, 0.25, 0.5, 0.75, 1.0],
            batch_size=4000,
            seed=300 + i,
            backend="metal",
            mode="graph",
        )
        del res
        res_ssa = cpp.simulate_batch_ssa_gpu(
            ssa_model,
            ssa_net,
            batch_size=8000,
            t_end=1.0,
            n_steps=20,
            base_seed=400 + i,
            backend="metal",
        )
        del res_ssa
    gc.collect()
    rss_after_loop = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss

    # macOS reports ru_maxrss in bytes.
    rss_growth_mb = (rss_after_loop - rss_after_warmup) / (1024.0 * 1024.0)
    assert rss_growth_mb < 64.0, (
        f"Metal GPU repeated runs grew peak RSS by {rss_growth_mb:.1f} MB "
        "(expected flat steady-state memory after warm-up)"
    )


# ---------------------------------------------------------------------------
# ENG-4: eventSideDerivative for time() and non-literal exponents
# ---------------------------------------------------------------------------


@pytest.mark.parametrize(
    ("x0", "trigger", "expected_y"),
    [
        # X(t) = 0.5*t <= time() for all t >= 0: never fires
        ("0.0", "X_obs > time()", 0.0),
        # X(t) = 1 + 0.5*t <= (1 + time)^n (n = 2): never fires
        ("1.0", "X_obs > (1 + time)^n", 0.0),
        # Variable exponent: X(t) = 1 + 0.5*t <= 2^time (ln 2 > 0.5): never fires
        ("1.0", "X_obs > 2^time", 0.0),
        # Positive control: (1 + time)^n > X_obs (d((1+t)^2)/dt = 2 > 0.5) rises at t = 0+
        ("1.0", "(1 + time)^n > X_obs", 1.0),
    ],
)
def test_eng4_event_side_derivative_clock_and_exponents(
    x0: str, trigger: str, expected_y: float
) -> None:
    bngl = f"""begin model
begin parameters
  k 0.5
  n 2.0
end parameters
begin molecule types
  X()
  Y()
end molecule types
begin seed species
  X() {x0}
  Y() 0.0
end seed species
begin observables
  Molecules X_obs X()
  Molecules Y_obs Y()
end observables
begin reaction rules
  0 -> X() k
end reaction rules
begin bng3_events version 1
  event "test_ev"
    trigger: {trigger}
    initial_value: true
    persistent: true
    use_values_from_trigger_time: true
    assignment: Y_obs = 1
  end event
end bng3_events
end model"""
    model = cpp.parse_string(bngl)
    net = cpp.generate_network(model)
    res = cpp.simulate_ode(model, net, t_end=2.0, n_steps=4, rtol=1e-9, atol=1e-12)
    y_obs = np.asarray(res["observables"]["Y_obs"], dtype=float)
    assert y_obs[0] == pytest.approx(0.0)
    assert y_obs[-1] == pytest.approx(expected_y)


# ---------------------------------------------------------------------------
# ENG-5: SSA cascade from initial_value: false at t = t_start
# ---------------------------------------------------------------------------


def test_eng5_ssa_cascade_from_initial_value_false_does_not_double_fire() -> None:
    bngl = """begin model
begin parameters
  k 0.0
end parameters
begin molecule types
  X()
  Y()
end molecule types
begin seed species
  X() 0
  Y() 0
end seed species
begin observables
  Molecules X_obs X()
  Molecules Y_obs Y()
end observables
begin reaction rules
  X() -> X() k
end reaction rules
begin bng3_events version 1
  event "ev1"
    trigger: time >= 0
    initial_value: false
    persistent: true
    use_values_from_trigger_time: true
    assignment: X_obs = 10
  end event
  event "ev2"
    trigger: X_obs >= 10
    initial_value: true
    persistent: true
    use_values_from_trigger_time: true
    assignment: Y_obs = Y_obs + 1
  end event
end bng3_events
end model"""
    m_ode = cpp.parse_string(bngl)
    res_ode = cpp.simulate_ode(m_ode, cpp.generate_network(m_ode), t_end=1.0, n_steps=2)
    m_ssa = cpp.parse_string(bngl)
    res_ssa = cpp.simulate_ssa(
        m_ssa, cpp.generate_network(m_ssa), t_end=1.0, n_steps=2, seed=42
    )
    np.testing.assert_allclose(res_ode["observables"]["Y_obs"], [1.0, 1.0, 1.0])
    np.testing.assert_allclose(res_ssa["observables"]["Y_obs"], [1.0, 1.0, 1.0])


# ---------------------------------------------------------------------------
# ENG-6: Sub-micromolar positive algebraic states in correctAlgebraicState
# ---------------------------------------------------------------------------


@pytest.mark.parametrize(
    ("z0", "residual"),
    [
        ("2e-6", "sqrt(Z_obs) - X_obs"),
        ("0.0", "sqrt(Z_obs) - X_obs"),
        ("2e-6", "ln(Z_obs) - ln(X_obs * X_obs)"),
    ],
)
def test_eng6_algebraic_rule_sub_micromolar_positive_state_converges(
    z0: str, residual: str
) -> None:
    bngl = f"""begin model
begin parameters
  k 1e-3
end parameters
begin molecule types
  X()
  Z()
end molecule types
begin seed species
  X() 1e-3
  Z() {z0}
end seed species
begin observables
  Molecules X_obs X()
  Molecules Z_obs Z()
end observables
begin reaction rules
  0 -> X() k
end reaction rules
end model"""
    model = cpp.parse_string(bngl)
    net = cpp.generate_network(model)
    res = cpp.simulate_ode(
        model,
        net,
        t_end=1.0,
        n_steps=4,
        rtol=1e-9,
        atol=1e-12,
        algebraic_rules=[("Z_obs", residual)],
    )
    x_obs = np.asarray(res["observables"]["X_obs"], dtype=float)
    z_obs = np.asarray(res["observables"]["Z_obs"], dtype=float)
    assert np.all(np.isfinite(z_obs))
    np.testing.assert_allclose(z_obs, x_obs * x_obs, rtol=1e-5, atol=1e-11)


# ---------------------------------------------------------------------------
# ENG-7: outputTimes pins final timestamp to t_end for continue=>1
# ---------------------------------------------------------------------------


def test_eng7_output_times_pinned_to_t_end_and_continue_succeeds(
    tmp_path: Path,
) -> None:
    bngl = """begin model
begin parameters
  k 1e-6
end parameters
begin molecule types
  X()
end molecule types
begin seed species
  X() 0
end seed species
begin observables
  Molecules X_obs X()
end observables
begin reaction rules
  0 -> X() k
end reaction rules
end model
begin actions
  generate_network({overwrite=>1})
  simulate({method=>"ode", t_start=>0, t_end=>1e6, n_steps=>7})
  simulate({method=>"ode", t_start=>1e6, t_end=>2e6, n_steps=>7, continue=>1})
end actions"""
    model = cpp.parse_string(bngl)
    net = cpp.generate_network(model)
    phase1 = cpp.simulate_ode(model, net, t_start=0.0, t_end=1e6, n_steps=7)
    assert float(phase1["time"][-1]) == 1e6

    phase2 = cpp.simulate_ode(
        model,
        net,
        t_start=1e6,
        t_end=2e6,
        n_steps=7,
        continue_simulation=True,
    )
    assert float(phase2["time"][-1]) == 2e6
    assert float(phase2["observables"]["X_obs"][-1]) == pytest.approx(2.0, rel=1e-6)

    # Also verify full CLI action execution with continue=>1.
    bng_cpp = _find_bng_cpp()
    bngl_path = tmp_path / "repro_eng7.bngl"
    bngl_path.write_text(bngl, encoding="utf-8")
    proc = subprocess.run(
        [str(bng_cpp), str(bngl_path)],
        cwd=tmp_path,
        capture_output=True,
        text=True,
    )
    assert proc.returncode == 0, f"bng_cpp failed: {proc.stderr}"


# ---------------------------------------------------------------------------
# ENG-8: PlaSimulator and PsaSimulator populate OdeResult::functions
# ---------------------------------------------------------------------------


def test_eng8_pla_and_psa_populate_result_functions() -> None:
    bngl = """begin model
begin parameters
  k 1.0
end parameters
begin molecule types
  A()
  B()
end molecule types
begin seed species
  A() 100
  B() 0
end seed species
begin observables
  Molecules A_obs A()
  Molecules B_obs B()
end observables
begin functions
  _hidden() = 42.0
  ratio() = B_obs / (A_obs + B_obs)
  scaled_t() = k * time
end functions
begin reaction rules
  A() -> B() k
end reaction rules
end model"""
    model = cpp.parse_string(bngl)
    net = cpp.generate_network(model)

    res_pla = cpp.simulate_pla(model, net, t_end=1.0, n_steps=4, seed=42)
    res_psa = cpp.simulate_psa(model, net, t_end=1.0, n_steps=4, poplevel=10, seed=42)

    for label, res in (("pla", res_pla), ("psa", res_psa)):
        funcs = res.get("functions")
        assert funcs is not None, f"{label} did not populate result['functions']"
        assert "_hidden" not in funcs
        assert "ratio" in funcs
        assert "scaled_t" in funcs

        a_obs = np.asarray(res["observables"]["A_obs"], dtype=float)
        b_obs = np.asarray(res["observables"]["B_obs"], dtype=float)
        times = np.asarray(res["time"], dtype=float)
        np.testing.assert_allclose(
            funcs["ratio"], b_obs / (a_obs + b_obs), rtol=1e-12, atol=1e-12
        )
        np.testing.assert_allclose(funcs["scaled_t"], times, rtol=1e-12, atol=1e-12)

    # Also verify non-uniform sample_times populate functions identically.
    res_pla_st = cpp.simulate_pla(model, net, sample_times=[0.0, 0.25, 1.0], seed=42)
    res_psa_st = cpp.simulate_psa(
        model, net, sample_times=[0.0, 0.25, 1.0], poplevel=10, seed=42
    )
    for method, res_st in (("pla", res_pla_st), ("psa", res_psa_st)):
        funcs = res_st.get("functions")
        assert funcs is not None, f"{method} sample_times missing functions"
        assert len(funcs["ratio"]) == 3
        assert funcs["ratio"][0] == pytest.approx(0.0)
        np.testing.assert_allclose(funcs["scaled_t"], [0.0, 0.25, 1.0], atol=1e-12)


# ---------------------------------------------------------------------------
# ENG-9: Interactive --console isolates file actions and recovers after errors
# ---------------------------------------------------------------------------


def test_eng9_console_isolates_file_actions_and_recovers_after_error(
    tmp_path: Path,
) -> None:
    bngl = """begin model
begin parameters
  k 1.0
  secret 10.0
end parameters
begin molecule types
  A()
end molecule types
begin seed species
  A() 10
end seed species
begin reaction rules
  A() -> 0 k
end reaction rules
end model
begin actions
  setParameter("secret", 999)
end actions"""
    bng_cpp = _find_bng_cpp()
    bngl_path = tmp_path / "console_eng9.bngl"
    bngl_path.write_text(bngl, encoding="utf-8")

    commands = (
        'setParameter("k", 5)\n'
        "show parameters\n"
        'setParameter("bad", 1/0)\n'
        'setParameter("k", 3)\n'
        "show parameters\n"
        "quit\n"
    )
    proc = subprocess.run(
        [str(bng_cpp), "--console", str(bngl_path)],
        cwd=tmp_path,
        input=commands,
        capture_output=True,
        text=True,
    )
    assert proc.returncode == 0, f"console exited {proc.returncode}: {proc.stderr}"
    # File-level action must not have mutated `secret` to 999.
    assert "999" not in proc.stdout
    assert "secret = 10" in proc.stdout or "[= 10]" in proc.stdout
    # First setParameter worked, failed command reported error, and subsequent
    # valid command succeeded without re-running the failed action.
    assert "ERROR:" in proc.stderr
    assert proc.stderr.count("ERROR:") == 1
    assert "[= 5]" in proc.stdout
    assert "[= 3]" in proc.stdout

"""Regression tests for second-pass audit findings (PR 2: Solver & Stochastic Semantics).

Covers: D1, D2, D3, D4, D5, D6, D8, D10, D11, D12, D14, and native sensitivity precision.
"""

from __future__ import annotations

import math
import subprocess
from pathlib import Path

import numpy as np
import pytest

import bionetgen
from bionetgen.model import _cpp


def _bng3_bin() -> Path:
    root = Path(__file__).resolve().parents[2]
    for candidate in (
        root / "build" / "cpp" / "bng_cpp",
        root / "build" / "cpp" / "bng_cpp.exe",
        root / "build" / "cpp" / "Release" / "bng_cpp.exe",
        root / "build" / "bng_cpp",
    ):
        if candidate.is_file():
            return candidate
    raise AssertionError(f"bng_cpp CLI binary not found near {root / 'build'}")


def _run_cli(bngl_path: Path, cwd: Path) -> subprocess.CompletedProcess[str]:
    return subprocess.run(
        [str(_bng3_bin()), str(bngl_path)],
        cwd=str(cwd),
        capture_output=True,
        text=True,
        check=False,
    )


def _read_table(path: Path) -> tuple[list[str], list[list[float]]]:
    lines = [ln.strip() for ln in path.read_text().splitlines() if ln.strip()]
    headers = lines[0].lstrip("#").split()
    rows = [[float(x) for x in ln.split()] for ln in lines[1:]]
    return headers, rows


# ---------------------------------------------------------------------------
# D1: State-triggered ODE pulse must not disappear
# ---------------------------------------------------------------------------


@pytest.mark.parametrize("n_steps", [1, 1000])
def test_d1_state_triggered_ode_pulse_preserved(tmp_path: Path, n_steps: int):
    bngl = tmp_path / f"pulse_{n_steps}.bngl"
    bngl.write_text(f"""
begin model
begin molecule types
 X()
 Y()
end molecule types
begin seed species
 X() 0
 Y() 0
end seed species
begin observables
 Molecules Xn X()
 Molecules Yn Y()
end observables
begin functions
 pulse() = if((Yn>=0.501)&&(Yn<0.503),500,0)
end functions
begin reaction rules
 0 -> X() pulse()
 0 -> Y() 1
end reaction rules
end model
generate_network({{overwrite=>1}})
simulate({{method=>"ode",t_end=>2,n_steps=>{n_steps},rtol=>1e-9,atol=>1e-12}})
""")
    proc = _run_cli(bngl, tmp_path)
    assert proc.returncode == 0, proc.stderr
    headers, rows = _read_table(tmp_path / f"pulse_{n_steps}.gdat")
    xn = rows[-1][headers.index("Xn")]
    assert math.isclose(xn, 1.0, rel_tol=1e-3)


# ---------------------------------------------------------------------------
# D2: Equivalent max(...) clock predicate must not hide both pulse edges
# ---------------------------------------------------------------------------


def test_d2_max_clock_predicate_preserves_pulse(tmp_path: Path):
    bngl = tmp_path / "max_pulse.bngl"
    bngl.write_text("""
begin model
begin molecule types
 X()
end molecule types
begin seed species
 X() 0
end seed species
begin observables
 Molecules Xn X()
end observables
begin functions
 pulse() = if(max(0.501-time(),time()-0.503)<0,500,0)
end functions
begin reaction rules
 0 -> X() pulse()
end reaction rules
end model
generate_network({overwrite=>1})
simulate({method=>"ode",t_end=>2,n_steps=>1,rtol=>1e-9,atol=>1e-12})
""")
    proc = _run_cli(bngl, tmp_path)
    assert proc.returncode == 0, proc.stderr
    headers, rows = _read_table(tmp_path / "max_pulse.gdat")
    xn = rows[-1][headers.index("Xn")]
    assert math.isclose(xn, 1.0, rel_tol=1e-3)


# ---------------------------------------------------------------------------
# D3: NFcore finite-hazard pulse must not be missed on coarse output grids
# ---------------------------------------------------------------------------


@pytest.mark.parametrize("seed", [1, 16, 39])
def test_d3_nfcore_finite_hazard_pulse_coarse_grid(tmp_path: Path, seed: int):
    bngl = tmp_path / f"nf_pulse_{seed}.bngl"
    bngl.write_text(f"""
begin model
begin molecule types
 A()
end molecule types
begin seed species
 A() 60
end seed species
begin observables
 Molecules nA A()
end observables
begin functions
 k_pulse() = if((time()>=0.501)&&(time()<0.5011),1e6,0)
end functions
begin reaction rules
 A() -> 0 k_pulse()
end reaction rules
end model
simulate_nf({{t_end=>1,n_steps=>1,seed=>{seed},nf_engine=>"nfcore"}})
""")
    proc = _run_cli(bngl, tmp_path)
    assert proc.returncode == 0, proc.stderr
    headers, rows = _read_table(tmp_path / f"nf_pulse_{seed}.gdat")
    # Integrated hazard = 1e6 * 1e-4 = 100 -> expected survivors 60*exp(-100) ≈ 0
    assert rows[-1][headers.index("nA")] == 0.0


# ---------------------------------------------------------------------------
# D4: NF continuation must not drop nonduplicate first sample_times entry
# ---------------------------------------------------------------------------


def test_d4_nf_continuation_preserves_nonduplicate_sample_time(tmp_path: Path):
    bngl = tmp_path / "nf_cont.bngl"
    bngl.write_text("""
begin model
begin parameters
 k 1
end parameters
begin molecule types
 A()
end molecule types
begin seed species
 A() 20
end seed species
begin observables
 Molecules nA A()
end observables
begin reaction rules
 A() -> 0 k
end reaction rules
end model
simulate({method=>"nf",t_end=>1,n_steps=>1,seed=>7})
simulate({method=>"nf",t_start=>1,t_end=>2,sample_times=>[1.25,1.5,2],continue=>1,seed=>7})
""")
    proc = _run_cli(bngl, tmp_path)
    assert proc.returncode == 0, proc.stderr
    _, rows = _read_table(tmp_path / "nf_cont.gdat")
    times = [r[0] for r in rows]
    assert times == pytest.approx([0.0, 1.0, 1.25, 1.5, 2.0])


# ---------------------------------------------------------------------------
# D5: NFcore must reject unsupported stop_if instead of silently ignoring it
# ---------------------------------------------------------------------------


def test_d5_nfcore_rejects_stop_if(tmp_path: Path):
    bngl = tmp_path / "nf_stop.bngl"
    bngl.write_text("""
begin model
begin parameters
 k 10
end parameters
begin molecule types
 A()
end molecule types
begin seed species
 A() 60
end seed species
begin observables
 Molecules na A()
end observables
begin reaction rules
 A() -> 0 k
end reaction rules
end model
simulate_nf({t_end=>2,n_steps=>10,stop_if=>"na==60",nf_engine=>"nfcore"})
""")
    proc = _run_cli(bngl, tmp_path)
    assert proc.returncode != 0
    assert "stop_if" in (proc.stderr + proc.stdout)


# ---------------------------------------------------------------------------
# D6: Large absolute time must not alter NFcore stochastic kinetics
# ---------------------------------------------------------------------------


def test_d6_nfcore_large_absolute_time_preserves_kinetics(tmp_path: Path):
    dur = 2.0**-24
    rate = 2.0 / dur  # integrated hazard = 2 -> E[A] = 300*exp(-2) ≈ 40.60
    results_zero = []
    results_shift = []
    for seed in (1, 16, 39):
        for label, t0 in (("zero", 0.0), ("shift", 1e8)):
            t1 = t0 + dur
            bngl = tmp_path / f"nf_{label}_{seed}.bngl"
            bngl.write_text(f"""
begin model
begin parameters
 k {rate:.17g}
end parameters
begin molecule types
 A()
end molecule types
begin seed species
 A() 300
end seed species
begin observables
 Molecules nA A()
end observables
begin reaction rules
 A() -> 0 k
end reaction rules
end model
simulate_nf({{t_start=>{t0:.17g},t_end=>{t1:.17g},n_steps=>1,seed=>{seed},nf_engine=>"nfcore"}})
""")
            proc = _run_cli(bngl, tmp_path)
            assert proc.returncode == 0, proc.stderr
            headers, rows = _read_table(tmp_path / f"nf_{label}_{seed}.gdat")
            val = rows[-1][headers.index("nA")]
            if label == "zero":
                results_zero.append(val)
            else:
                results_shift.append(val)
    assert results_shift == results_zero


# ---------------------------------------------------------------------------
# D8: Nested / wrapped implicit MM / Hill macros vs explicit functional rates
# ---------------------------------------------------------------------------


def test_d8_nested_explicit_mm_and_hill_rate_laws(tmp_path: Path):
    def _run_rate(name: str, extra_fn: str, rate_expr: str) -> float:
        bngl = tmp_path / f"{name}.bngl"
        bngl.write_text(f"""
begin model
begin molecule types
 A()
 B()
end molecule types
begin seed species
 A() 60
end seed species
begin observables
 Molecules na A()
 Molecules nb B()
end observables
{extra_fn}
begin reaction rules
 A() -> B() {rate_expr}
end reaction rules
end model
generate_network({{overwrite=>1}})
simulate({{method=>"ode",t_end=>1,n_steps=>10,rtol=>1e-9,atol=>1e-12}})
""")
        proc = _run_cli(bngl, tmp_path)
        assert proc.returncode == 0, proc.stderr
        headers, rows = _read_table(tmp_path / f"{name}.gdat")
        return rows[-1][headers.index("nb")]

    # Implicit saturating macros consume the reactant even when scaled or wrapped.
    direct = _run_rate("direct", "", "MM(1,1,na)")
    imp_mm = _run_rate("imp_mm", "", "0.5*MM(2,1)")
    imp_hill = _run_rate("imp_hill", "", "Hill(1,1,1)")
    imp_hill_scaled = _run_rate("imp_hill_scaled", "", "0.5*Hill(2,1,1)")
    imp_hill_wrapped = _run_rate(
        "imp_hill_wrapped", "begin functions\n f() = Hill(1,1,1)\nend functions", "f()"
    )
    assert math.isclose(direct, 0.983473, rel_tol=1e-3)
    assert math.isclose(imp_mm, direct, rel_tol=1e-5)
    assert math.isclose(imp_hill, direct, rel_tol=1e-5)
    assert math.isclose(imp_hill_scaled, direct, rel_tol=1e-5)
    assert math.isclose(imp_hill_wrapped, direct, rel_tol=1e-5)

    # Explicit 3-arg MM / 4-arg Hill inside compound expressions or functions
    # act as mass-action rate constants (multiplied by reactant A), consistent
    # with exhaustion_switch (kmem*Hill(1,THETA,n,S)) and JAX MM rate laws.
    scaled_explicit = _run_rate("scaled_explicit", "", "0.5*MM(2,1,na)")
    wrapped_explicit = _run_rate(
        "wrapped_explicit",
        "begin functions\n f() = MM(1,1,na)\nend functions",
        "f()",
    )
    hill_scaled_explicit = _run_rate("hill_scaled_explicit", "", "0.5*Hill(2,1,1,na)")
    assert math.isclose(scaled_explicit, wrapped_explicit, rel_tol=1e-5)
    assert math.isclose(hill_scaled_explicit, wrapped_explicit, rel_tol=1e-5)
    assert wrapped_explicit > 30.0


# ---------------------------------------------------------------------------
# D10: JAX SSA 64-bit seed width and float32 waiting-time underflow guard
# ---------------------------------------------------------------------------


def test_d10_jax_ssa_seed_width_and_float32_underflow_guard():
    jax = pytest.importorskip("jax")
    from bionetgen import jax_ssa

    bngl = """
begin model
begin parameters
  k 1
end parameters
begin molecule types
  A()
end molecule types
begin seed species
  A() 0
end seed species
begin observables
  Molecules nA A()
end observables
begin reaction rules
  0 -> A() k
end reaction rules
end model
"""
    model = bionetgen.BioNetGenModel(_cpp.parse_string(bngl))
    model.generate_network()

    prev_x64 = jax.config.jax_enable_x64
    jax.config.update("jax_enable_x64", False)
    try:
        r1 = jax_ssa.simulate(model, batch_size=32, t_end=10.0, n_steps=5, base_seed=42)
        r2 = jax_ssa.simulate(
            model, batch_size=32, t_end=10.0, n_steps=5, base_seed=42 + (1 << 32)
        )
        assert not np.array_equal(r1["final_observables"], r2["final_observables"])
        # uint64-max seed must not raise
        r_max = jax_ssa.simulate(
            model, batch_size=4, t_end=1.0, n_steps=2, base_seed=(1 << 64) - 1
        )
        assert r_max["final_observables"].shape[0] == 4

        # Extreme rate/time scale underflowing float32 waiting times must raise OverflowError
        model_ext = bionetgen.BioNetGenModel(
            _cpp.parse_string(bngl.replace("k 1", "k 5e37"))
        )
        model_ext.generate_network()
        with pytest.raises(OverflowError):
            jax_ssa.simulate(
                model_ext, batch_size=8, t_end=2e-37, n_steps=1, base_seed=1
            )
    finally:
        jax.config.update("jax_enable_x64", prev_x64)


# ---------------------------------------------------------------------------
# D11: SSA continuation after early stop_if consumes hazard only through stop time
# ---------------------------------------------------------------------------


@pytest.mark.parametrize("seed", [1, 3])
def test_d11_ssa_continuation_after_early_stop_if(tmp_path: Path, seed: int):
    base_model = """
begin model
begin parameters
 k 1
end parameters
begin molecule types
 A()
end molecule types
begin seed species
 A() 1
end seed species
begin observables
 Molecules nA A()
end observables
begin reaction rules
 A() -> 0 k
end reaction rules
end model
generate_network({overwrite=>1})
"""
    b1 = tmp_path / f"stop_{seed}.bngl"
    b1.write_text(
        base_model
        + f'simulate({{method=>"ssa",t_end=>2,n_steps=>8,seed=>{seed},stop_if=>"time()>=0.25"}})\n'
        + f'simulate({{method=>"ssa",t_end=>5,n_steps=>19,continue=>1,seed=>{seed}}})\n'
    )
    b2 = tmp_path / f"direct_{seed}.bngl"
    b2.write_text(
        base_model
        + f'simulate({{method=>"ssa",t_end=>0.25,n_steps=>1,seed=>{seed}}})\n'
        + f'simulate({{method=>"ssa",t_end=>5,n_steps=>19,continue=>1,seed=>{seed}}})\n'
    )
    p1 = _run_cli(b1, tmp_path)
    p2 = _run_cli(b2, tmp_path)
    assert p1.returncode == 0, p1.stderr
    assert p2.returncode == 0, p2.stderr
    _, rows1 = _read_table(tmp_path / f"stop_{seed}.gdat")
    _, rows2 = _read_table(tmp_path / f"direct_{seed}.gdat")
    assert np.allclose(rows1, rows2)


# ---------------------------------------------------------------------------
# D12: Finite SSA early samples must not change when far-future horizon changes
# ---------------------------------------------------------------------------


def test_d12_finite_ssa_early_samples_invariant_to_far_horizon(tmp_path: Path):
    def _run_horizon(name: str, t_end: float) -> list[float]:
        bngl = tmp_path / f"{name}.bngl"
        bngl.write_text(f"""
begin model
begin parameters
 k 1000
end parameters
begin molecule types
 A()
end molecule types
begin seed species
 A() 60
end seed species
begin observables
 Molecules nA A()
end observables
begin reaction rules
 A() -> 0 k
end reaction rules
end model
generate_network({{overwrite=>1}})
simulate({{method=>"ssa",t_end=>{t_end},sample_times=>[0,0.001,0.01,{t_end}],seed=>16}})
""")
        proc = _run_cli(bngl, tmp_path)
        assert proc.returncode == 0, proc.stderr
        headers, rows = _read_table(tmp_path / f"{name}.gdat")
        idx = headers.index("nA")
        return [r[idx] for r in rows[:3]]

    early_1 = _run_horizon("h1", 1.0)
    early_12 = _run_horizon("h12", 1e12)
    assert early_12 == early_1
    assert early_1[2] < 5.0


# ---------------------------------------------------------------------------
# D14: JAX Hill value and first-order sensitivity must not silently collapse
# ---------------------------------------------------------------------------


def test_d14_jax_hill_value_and_sensitivity():
    jax = pytest.importorskip("jax")
    import jax.numpy as jnp
    from bionetgen.jax_ode import _eval_expr

    hill_node = {
        "kind": "builtin_call",
        "builtin": "hill",
        "arguments": [
            {"kind": "parameter_ref", "symbol": {"index": 1}},
            {"kind": "parameter_ref", "symbol": {"index": 0}},
            {"kind": "parameter_ref", "symbol": {"index": 2}},
            {"kind": "observable_ref", "symbol": {"index": 0}},
        ],
    }
    sat_node = {
        "kind": "builtin_call",
        "builtin": "sat",
        "arguments": [
            {"kind": "parameter_ref", "symbol": {"index": 1}},
            {"kind": "parameter_ref", "symbol": {"index": 0}},
            {"kind": "observable_ref", "symbol": {"index": 0}},
        ],
    }

    prev_x64 = jax.config.jax_enable_x64
    try:
        jax.config.update("jax_enable_x64", True)
        for k_val in (0.0, 1e-20):
            dh = jax.grad(
                lambda k: _eval_expr(
                    hill_node,
                    jnp.array(0.0, dtype=jnp.float64),
                    jnp.array([k, 1.0, 1.0], dtype=jnp.float64),
                    jnp.array([1.0], dtype=jnp.float64),
                    {},
                    {0: 0},
                    {},
                    jnp.float64,
                )
            )(jnp.array(k_val, dtype=jnp.float64))
            ds = jax.grad(
                lambda k: _eval_expr(
                    sat_node,
                    jnp.array(0.0, dtype=jnp.float64),
                    jnp.array([k, 1.0, 1.0], dtype=jnp.float64),
                    jnp.array([1.0], dtype=jnp.float64),
                    {},
                    {0: 0},
                    {},
                    jnp.float64,
                )
            )(jnp.array(k_val, dtype=jnp.float64))
            assert math.isclose(float(dh), -1.0, rel_tol=1e-6)
            assert math.isclose(float(dh), float(ds), rel_tol=1e-6)

        jax.config.update("jax_enable_x64", False)
        dh32 = jax.grad(
            lambda k: _eval_expr(
                hill_node,
                jnp.array(0.0, dtype=jnp.float32),
                jnp.array([k, 1.0, 1.0], dtype=jnp.float32),
                jnp.array([1.0], dtype=jnp.float32),
                {},
                {0: 0},
                {},
                jnp.float32,
            )
        )(jnp.array(1e-8, dtype=jnp.float32))
        assert math.isclose(float(dh32), -1.0, rel_tol=1e-4)

        val32 = _eval_expr(
            hill_node,
            jnp.array(0.0, dtype=jnp.float32),
            jnp.array([1.0, 1e20, 4.0], dtype=jnp.float32),
            jnp.array([1e-10], dtype=jnp.float32),
            {},
            {0: 0},
            {},
            jnp.float32,
        )
        assert math.isclose(float(val32), 1e-20, rel_tol=1e-3)
    finally:
        jax.config.update("jax_enable_x64", prev_x64)


# ---------------------------------------------------------------------------
# Secondary: Native sensitivity rejects catastrophic-cancellation tiny bumps
# ---------------------------------------------------------------------------


def test_native_sensitivity_rejects_tiny_cancellation_bump(tmp_path: Path):
    bngl = tmp_path / "sens.bngl"
    bngl.write_text("""
begin model
begin parameters
 k 1
end parameters
begin molecule types
 A()
end molecule types
begin seed species
 A() 1
end seed species
begin observables
 Molecules nA A()
end observables
begin reaction rules
 A() -> 0 k
end reaction rules
end model
generate_network({overwrite=>1})
LinearParameterSensitivity({method=>"ode",t_end=>1,n_steps=>10,bump=>1e-13})
""")
    proc = _run_cli(bngl, tmp_path)
    assert proc.returncode != 0
    assert "cancellation" in (proc.stderr + proc.stdout).lower()

"""Regression tests for math audit edge cases across engines, JAX, sensitivity, and writers."""

from __future__ import annotations

import math

import numpy as np
import pytest

import bionetgen
from bionetgen.sensitivity import sensitivity_analysis


def _load_bngl(bngl: str) -> bionetgen.BioNetGenModel:
    return bionetgen.BioNetGenModel(bionetgen._bionetgen_cpp.parse_string(bngl))


def _decay_model_bngl() -> str:
    return """
begin model
begin parameters
  k 0.5
end parameters
begin molecule types
  A()
end molecule types
begin seed species
  A() 100
end seed species
begin observables
  Molecules A_obs A()
end observables
begin reaction rules
  A() -> 0 k
end reaction rules
end model
"""


@pytest.mark.parametrize("method", ["ode", "ssa"])
def test_stop_if_nan_does_not_terminate_ode_ssa(method: str):
    """stop_if evaluating to NaN must be falsy (not trigger immediate stop)."""
    model = _load_bngl(_decay_model_bngl())
    kwargs = {"method": method, "t_end": 2.0, "n_steps": 10, "stop_if": "0/0"}
    if method == "ssa":
        kwargs["seed"] = 42
    result = model.simulate(**kwargs)
    assert len(result.time) == 11
    assert result.time[-1] == pytest.approx(2.0)


@pytest.mark.parametrize("method", ["pla", "psa"])
def test_stop_if_nan_does_not_terminate_pla_psa(method: str, tmp_path, monkeypatch):
    """PLA and PSA stop_if evaluating to NaN must be falsy and run to t_end."""
    bngl = (
        _decay_model_bngl()
        + "\ngenerate_network({overwrite=>1})\n"
        + f'simulate({{method=>"{method}",t_end=>2.0,n_steps=>10,seed=>42,stop_if=>"0/0"}})\n'
    )
    bngl_path = tmp_path / f"stop_if_{method}.bngl"
    bngl_path.write_text(bngl, encoding="utf-8")
    monkeypatch.chdir(tmp_path)
    model = bionetgen.load(bngl_path)
    model.execute()
    gdat = tmp_path / f"stop_if_{method}.gdat"
    assert gdat.exists()
    rows = [
        line.strip()
        for line in gdat.read_text(encoding="utf-8").splitlines()
        if line.strip() and not line.strip().startswith("#")
    ]
    assert len(rows) == 11
    final_time = float(rows[-1].split()[0])
    assert final_time == pytest.approx(2.0)


@pytest.mark.parametrize("method", ["ode", "pla", "psa"])
def test_uniform_output_grid_clamps_final_time_to_exact_t_end(method: str):
    """Final output grid point must equal exact t_end even when t_end / n_steps is non-dyadic."""
    model = _load_bngl(_decay_model_bngl())
    t_end = 0.3
    n_steps = 3
    kwargs = {"method": method, "t_end": t_end, "n_steps": n_steps}
    if method in ("pla", "psa"):
        kwargs["seed"] = 7
    result = model.simulate(**kwargs)
    assert result.time[-1] == t_end


def test_batch_ssa_unary_min_max_and_tight_binding_mm_negative_bhat():
    """Batch SSA supports unary min(x)/max(x) and 4-arg MM when Km + Et > St (bHat < 0)."""
    bngl = """
begin model
begin parameters
  kcat 2.0
  Km 50.0
  Et 30.0
end parameters
begin molecule types
  S()
  P()
end molecule types
begin seed species
  S() 10
  P() 0
end seed species
begin observables
  Molecules S_obs S()
  Molecules P_obs P()
end observables
begin functions
  f_rate() = min(max(MM(kcat, Km, S_obs, Et)))
end functions
begin reaction rules
  S() -> P() f_rate() TotalRate
end reaction rules
end model
"""
    model = _load_bngl(bngl)
    batch = model.simulate_batch_ssa(
        batch_size=4,
        t_end=0.3,
        n_steps=3,
        base_seed=123,
        backend="cpu",
    )
    p_means = np.asarray(batch["observable_means"]["P_obs"], dtype=float)
    s_means = np.asarray(batch["observable_means"]["S_obs"], dtype=float)
    times = np.asarray(batch["time"], dtype=float)
    assert np.all(np.isfinite(p_means))
    assert np.all(np.isfinite(s_means))
    assert times[-1] == pytest.approx(0.3)
    assert p_means[-1] > 0.0


def test_export_writers_sign_propagates_nan(tmp_path, monkeypatch):
    """Python, C++, MEX, and SBML writers must propagate NaN in sign(x)."""
    bngl = """
begin model
begin parameters
  k 1.0
end parameters
begin molecule types
  A()
end molecule types
begin seed species
  A() 10
end seed species
begin observables
  Molecules A_obs A()
end observables
begin functions
  f_sign() = sign(A_obs)
end functions
begin reaction rules
  A() -> 0 f_sign()
end reaction rules
end model
generate_network({overwrite=>1})
writeCPPfile({overwrite=>1})
writeCPYfile({overwrite=>1,t_start=>0,t_end=>1,n_steps=>5})
"""
    bngl_path = tmp_path / "sign_nan.bngl"
    bngl_path.write_text(bngl, encoding="utf-8")
    monkeypatch.chdir(tmp_path)
    model = bionetgen.load(bngl_path)
    model.execute()

    py_files = list(tmp_path.glob("*.py"))
    assert py_files, "writeCPYfile did not produce a Python file"
    py_src = py_files[0].read_text(encoding="utf-8")
    assert "math.isnan" in py_src
    # Execute generated Python code with NaN state and verify sign(NaN) propagates NaN into dxdt.
    ns: dict[str, object] = {}
    exec(py_src, ns)
    rhs_fn = ns.get("calc_derivs") or ns.get("rhs") or ns.get("ode_rhs")
    if callable(rhs_fn):
        dy = rhs_fn(0.0, [float("nan")])
        assert math.isnan(float(dy[0]))

    cpp_files = list(tmp_path.glob("*.cpp")) + list(tmp_path.glob("*.h"))
    assert cpp_files, "writeCPPfile did not produce C++ files"
    cpp_src = "\n".join(p.read_text(encoding="utf-8") for p in cpp_files)
    assert "isnan(" in cpp_src

    model.generate_network()
    mex_src = bionetgen._bionetgen_cpp.io.write_mex_string(model._model, model._network)
    assert "isnan(" in mex_src

    sbml_path = tmp_path / "sign_nan.xml"
    model.write_sbml(str(sbml_path))
    sbml_xml = sbml_path.read_text(encoding="utf-8")
    assert "<piecewise>" in sbml_xml
    assert "<eq/>" in sbml_xml


def test_sensitivity_rejects_non_finite_parameter_and_avoids_nominal_underflow():
    """sensitivity_analysis rejects inf/nan parameters and avoids nominal overflow/underflow."""
    bngl_tiny = """
begin model
begin parameters
  k 1e-305
end parameters
begin molecule types
  A()
end molecule types
begin seed species
  A() 100
end seed species
begin observables
  Molecules A_obs A()
end observables
begin reaction rules
  A() -> 0 k
end reaction rules
end model
"""
    model_tiny = _load_bngl(bngl_tiny)
    res = sensitivity_analysis(
        model_tiny, parameters=["k"], observables=["A_obs"], t_end=1.0, n_steps=5
    )
    assert np.isfinite(res.matrix[0, 0])

    bngl_inf = """
begin model
begin parameters
  k 1/0
end parameters
begin molecule types
  A()
end molecule types
begin seed species
  A() 100
end seed species
begin observables
  Molecules A_obs A()
end observables
begin reaction rules
  A() -> 0 k
end reaction rules
end model
"""
    model_inf = _load_bngl(bngl_inf)
    with pytest.raises(ValueError, match="finite numeric value"):
        sensitivity_analysis(
            model_inf, parameters=["k"], observables=["A_obs"], t_end=1.0, n_steps=5
        )


def test_jax_ode_nan_propagation_and_finite_hill_gradients():
    """JAX ODE math builtins propagate NaN and preserve finite gradients at extreme scales."""
    jax = pytest.importorskip("jax")
    jnp = pytest.importorskip("jax.numpy")
    jax.config.update("jax_enable_x64", True)

    from bionetgen import jax_ode

    # 1. Snapshot float64 evaluator: sign(NaN), min/max with NaN
    nan_node = {"kind": "number", "value": float("nan")}
    one_node = {"kind": "number", "value": 1.0}
    assert math.isnan(
        jax_ode._eval_snapshot_expr_f64(
            {"kind": "builtin_call", "builtin": "sign", "arguments": [nan_node]},
            {},
            {},
        )
    )
    assert math.isnan(
        jax_ode._eval_snapshot_expr_f64(
            {
                "kind": "builtin_call",
                "builtin": "min",
                "arguments": [one_node, nan_node],
            },
            {},
            {},
        )
    )
    assert math.isnan(
        jax_ode._eval_snapshot_expr_f64(
            {
                "kind": "builtin_call",
                "builtin": "max",
                "arguments": [one_node, nan_node],
            },
            {},
            {},
        )
    )

    # 2. _eval_sat_jax and _eval_mm_tight_binding NaN propagation
    nan64 = jnp.asarray(jnp.nan, dtype=jnp.float64)
    one64 = jnp.asarray(1.0, dtype=jnp.float64)
    ten64 = jnp.asarray(10.0, dtype=jnp.float64)
    assert bool(jnp.isnan(jax_ode._eval_sat_jax(ten64, nan64, one64, jnp.float64)))
    assert bool(jnp.isnan(jax_ode._eval_sat_jax(ten64, one64, nan64, jnp.float64)))
    assert bool(jnp.isnan(jax_ode._eval_sat_jax(nan64, one64, one64, jnp.float64)))
    assert bool(
        jnp.isnan(
            jax_ode._eval_mm_tight_binding(ten64, nan64, one64, one64, jnp.float64)
        )
    )
    assert bool(
        jnp.isnan(
            jax_ode._eval_mm_tight_binding(ten64, one64, nan64, one64, jnp.float64)
        )
    )
    assert bool(
        jnp.isnan(
            jax_ode._eval_mm_tight_binding(ten64, one64, one64, nan64, jnp.float64)
        )
    )

    # 3. Hill NaN propagation (including Kh=NaN and S=NaN) and extreme-scale finite gradients
    def eval_hill_expr(vmax, kh, n, s):
        node = {
            "kind": "builtin_call",
            "builtin": "hill",
            "arguments": [
                {"kind": "parameter_ref", "symbol": {"index": 0}},
                {"kind": "parameter_ref", "symbol": {"index": 1}},
                {"kind": "parameter_ref", "symbol": {"index": 2}},
                {"kind": "parameter_ref", "symbol": {"index": 3}},
            ],
        }
        params = jnp.stack([vmax, kh, n, s])
        return jax_ode._eval_expr(
            node,
            jnp.asarray(0.0, dtype=jnp.float64),
            params,
            jnp.zeros((0,), dtype=jnp.float64),
            {},
            {},
            {},
            jnp.float64,
        )

    assert bool(jnp.isnan(eval_hill_expr(ten64, nan64, jnp.asarray(2.0), one64)))
    assert bool(jnp.isnan(eval_hill_expr(ten64, one64, jnp.asarray(2.0), nan64)))
    assert bool(
        jnp.isnan(eval_hill_expr(nan64, one64, jnp.asarray(2.0), jnp.asarray(0.0)))
    )

    # Extreme scale: S=1e100, Kh=1.0, n=10.0 must have finite value AND finite gradients
    grads = jax.grad(eval_hill_expr, argnums=(0, 1, 2, 3))(
        ten64, one64, jnp.asarray(10.0), jnp.asarray(1e100)
    )
    assert all(bool(jnp.isfinite(g)) for g in grads)

    # 3-arg MM at Km=0 with NaN substrate must propagate NaN
    mm3_node = {
        "kind": "builtin_call",
        "builtin": "mm",
        "arguments": [
            {"kind": "parameter_ref", "symbol": {"index": 0}},
            {"kind": "parameter_ref", "symbol": {"index": 1}},
            {"kind": "parameter_ref", "symbol": {"index": 2}},
        ],
    }
    mm3_val = jax_ode._eval_expr(
        mm3_node,
        jnp.asarray(0.0, dtype=jnp.float64),
        jnp.stack([ten64, jnp.asarray(0.0, dtype=jnp.float64), nan64]),
        jnp.zeros((0,), dtype=jnp.float64),
        {},
        {},
        {},
        jnp.float64,
    )
    assert bool(jnp.isnan(mm3_val))

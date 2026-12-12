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


def test_jax_ode_snapshot_and_expr_edge_cases():
    """Verify JAX ODE snapshot & traced evaluators on IEEE div/pow, rem(x, inf), Sat(S<0), short-circuit."""
    jax = pytest.importorskip("jax")
    jnp = pytest.importorskip("jax.numpy")
    jax.config.update("jax_enable_x64", True)

    from bionetgen import jax_ode

    # 1. Snapshot f64: IEEE division by zero, real power (no complex), quotient overflow, short-circuit
    zero_node = {"kind": "number", "value": 0.0}
    one_node = {"kind": "number", "value": 1.0}
    neg_two_node = {"kind": "number", "value": -2.0}
    half_node = {"kind": "number", "value": 0.5}
    neg_one_node = {"kind": "number", "value": -1.0}
    undef_node = {
        "kind": "builtin_call",
        "builtin": "piecewise_undefined",
        "arguments": [],
    }

    assert math.isinf(
        jax_ode._eval_snapshot_expr_f64(
            {
                "kind": "binary",
                "operator": "divide",
                "arguments": [one_node, zero_node],
            },
            {},
            {},
        )
    )
    assert math.isnan(
        jax_ode._eval_snapshot_expr_f64(
            {
                "kind": "binary",
                "operator": "divide",
                "arguments": [zero_node, zero_node],
            },
            {},
            {},
        )
    )
    neg_sqrt = jax_ode._eval_snapshot_expr_f64(
        {"kind": "binary", "operator": "power", "arguments": [neg_two_node, half_node]},
        {},
        {},
    )
    assert isinstance(neg_sqrt, float) and math.isnan(neg_sqrt)
    assert math.isinf(
        jax_ode._eval_snapshot_expr_f64(
            {
                "kind": "binary",
                "operator": "power",
                "arguments": [zero_node, neg_one_node],
            },
            {},
            {},
        )
    )
    assert (
        jax_ode._eval_snapshot_expr_f64(
            {"kind": "binary", "operator": "and", "arguments": [zero_node, undef_node]},
            {},
            {},
        )
        == 0.0
    )
    assert (
        jax_ode._eval_snapshot_expr_f64(
            {"kind": "binary", "operator": "or", "arguments": [one_node, undef_node]},
            {},
            {},
        )
        == 1.0
    )
    assert math.isinf(
        jax_ode._eval_snapshot_expr_f64(
            {
                "kind": "builtin_call",
                "builtin": "quotient",
                "arguments": [
                    {"kind": "number", "value": 1e308},
                    {"kind": "number", "value": 1e-308},
                ],
            },
            {},
            {},
        )
    )

    # 2. Traced _eval_expr: rem(5.0, +inf) must return NaN (matching SBML L3V2 / C++)
    rem_node = {
        "kind": "builtin_call",
        "builtin": "rem",
        "arguments": [
            {"kind": "number", "value": 5.0},
            {"kind": "number", "value": float("inf")},
        ],
    }
    rem_val = jax_ode._eval_expr(
        rem_node,
        jnp.asarray(0.0, dtype=jnp.float64),
        jnp.zeros((0,), dtype=jnp.float64),
        jnp.zeros((0,), dtype=jnp.float64),
        {},
        {},
        {},
        jnp.float64,
    )
    assert bool(jnp.isnan(rem_val))

    # 3. _eval_sat_jax clamps S < 0 when Km >= 0, while preserving d/dS = Vmax/Km at S == 0
    zero64 = jnp.asarray(0.0, dtype=jnp.float64)
    two64 = jnp.asarray(2.0, dtype=jnp.float64)
    ten64 = jnp.asarray(10.0, dtype=jnp.float64)
    neg_one64 = jnp.asarray(-1.0, dtype=jnp.float64)
    assert float(jax_ode._eval_sat_jax(ten64, two64, neg_one64, jnp.float64)) == 0.0
    assert float(jax_ode._eval_sat_jax(ten64, zero64, neg_one64, jnp.float64)) == 0.0
    d_sat = jax.grad(lambda s: jax_ode._eval_sat_jax(ten64, two64, s, jnp.float64))(
        zero64
    )
    assert math.isclose(float(d_sat), 5.0, rel_tol=1e-12)


def test_atomizer_math_builtins_edge_cases():
    """Atomizer math_builtins handles 1-arg log, arccot(0), and overflowing quotient."""
    from bionetgen.atomizer.modern.math_builtins import (
        _quotient,
        evaluate_math_builtin,
    )

    log_val = evaluate_math_builtin("log", [math.e])
    assert log_val is not None and math.isclose(log_val, 1.0, rel_tol=1e-12)

    arccot_zero = evaluate_math_builtin("arccot", [0.0])
    assert arccot_zero is not None and math.isclose(
        arccot_zero, math.pi / 2.0, rel_tol=1e-12
    )

    assert math.isinf(_quotient([1e308, 1e-308]))
    assert math.isinf(_quotient([-1e308, 1e-308])) and _quotient([-1e308, 1e-308]) < 0.0


def test_python_export_writer_quotient_overflow_and_hill_negative_kh(tmp_path):
    """PythonExportWriter _bng_quotient handles overflow and _bng_hill avoids complex numbers."""
    bngl = """
begin model
begin parameters
  k 1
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
  q_fn() = quotient(A_obs, k)
  h_fn() = Hill(10, -2, 0.5, A_obs)
end functions
begin reaction rules
  A() -> 0 q_fn() + h_fn()
end reaction rules
end model
generate_network({overwrite=>1})
writeCPYfile({overwrite=>1})
"""
    bngl_path = tmp_path / "py_export_math.bngl"
    bngl_path.write_text(bngl, encoding="utf-8")
    bionetgen.load(str(bngl_path)).execute()
    py_code = (tmp_path / "py_export_math_pyode.py").read_text(encoding="utf-8")
    ns: dict = {}
    exec(compile(py_code, "<exported_python>", "exec"), ns)

    q_res = ns["_bng_quotient"](1e308, 1e-10)
    assert math.isinf(q_res) and q_res > 0.0
    q_neg = ns["_bng_quotient"](-1e308, 1e-10)
    assert math.isinf(q_neg) and q_neg < 0.0

    h_res = ns["_bng_hill"](10.0, -2.0, 0.5, 4.0)
    assert isinstance(h_res, float) and math.isnan(h_res)
    h_inf = ns["_bng_hill"](10.0, -2.0, float("inf"), 4.0)
    assert isinstance(h_inf, float) and math.isnan(h_inf)
    h_ninf = ns["_bng_hill"](10.0, -2.0, float("-inf"), 4.0)
    assert isinstance(h_ninf, float) and math.isnan(h_ninf)
    assert ns["_bng_hill"](10.0, -2.0, 2000.0, 4.0) == 10.0
    assert ns["_bng_hill"](10.0, -2.0, 2000.0, 1.0) == 0.0


def test_pla_and_psa_reject_nan_propensities():
    """PLA and PSA reject NaN rate propensities instead of silently clamping to zero."""
    pla_bngl = """
begin model
begin parameters
  k 0/0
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
begin reaction rules
  A() -> 0 k
end reaction rules
end model
"""
    pla_model = _load_bngl(pla_bngl)
    with pytest.raises(RuntimeError, match="non-finite"):
        pla_model.simulate(method="pla", t_end=1.0, n_steps=5)

    psa_hill_bngl = """
begin model
begin parameters
  vmax 0/0
  kh 2
  n 2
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
begin reaction rules
  A() -> 0 Hill(vmax, kh, n)
end reaction rules
end model
"""
    psa_model = _load_bngl(psa_hill_bngl)
    with pytest.raises(RuntimeError, match="non-finite"):
        psa_model.simulate(method="psa", t_end=1.0, n_steps=5)

    # PSA Sat and MM must reject NaN parameters even when substrate is zero or Km < 0.
    psa_sat_zero_bngl = """
begin model
begin parameters
  vmax 0/0
  km 2
end parameters
begin molecule types
  A()
end molecule types
begin seed species
  A() 0
end seed species
begin observables
  Molecules A_obs A()
end observables
begin reaction rules
  A() -> 0 Sat(vmax, km)
end reaction rules
end model
"""
    with pytest.raises(RuntimeError, match="non-finite"):
        _load_bngl(psa_sat_zero_bngl).simulate(method="psa", t_end=1.0, n_steps=5)

    psa_mm_neg_km_bngl = """
begin model
begin parameters
  kcat 0/0
  km -5
end parameters
begin molecule types
  A()
end molecule types
begin seed species
  A() 2
end seed species
begin observables
  Molecules A_obs A()
end observables
begin reaction rules
  A() -> 0 MM(kcat, km)
end reaction rules
end model
"""
    with pytest.raises(RuntimeError, match="non-finite"):
        _load_bngl(psa_mm_neg_km_bngl).simulate(method="psa", t_end=1.0, n_steps=5)


def test_jax_ode_snapshot_ieee_builtins_and_traced_short_circuit():
    """Snapshot evaluator follows IEEE-754 on domain/overflow/non-finite inputs and traced and/or works under jit/grad/vmap."""
    jax = pytest.importorskip("jax")
    jnp = pytest.importorskip("jax.numpy")
    jax.config.update("jax_enable_x64", True)

    from bionetgen import jax_ode

    def num(v: float) -> dict:
        return {"kind": "number", "value": v}

    def ev(node: dict) -> float:
        return jax_ode._eval_snapshot_expr_f64(node, {}, {})

    # IEEE-754 pow(NaN, 0) == 1.0 and pow(1.0, NaN) == 1.0
    assert (
        ev(
            {
                "kind": "binary",
                "operator": "power",
                "arguments": [num(math.nan), num(0.0)],
            }
        )
        == 1.0
    )
    assert (
        ev(
            {
                "kind": "binary",
                "operator": "power",
                "arguments": [num(1.0), num(math.nan)],
            }
        )
        == 1.0
    )

    # modulo with non-finite lhs
    assert math.isnan(
        ev(
            {
                "kind": "binary",
                "operator": "modulo",
                "arguments": [num(math.inf), num(2.0)],
            }
        )
    )

    # floor/ceil/rint on inf/nan
    assert math.isinf(
        ev({"kind": "builtin_call", "builtin": "floor", "arguments": [num(math.inf)]})
    )
    assert math.isnan(
        ev({"kind": "builtin_call", "builtin": "floor", "arguments": [num(math.nan)]})
    )
    assert math.isinf(
        ev({"kind": "builtin_call", "builtin": "ceil", "arguments": [num(-math.inf)]})
    )
    assert math.isinf(
        ev({"kind": "builtin_call", "builtin": "rint", "arguments": [num(math.inf)]})
    )

    # overflow & domain builtins
    assert math.isinf(
        ev({"kind": "builtin_call", "builtin": "exp", "arguments": [num(1000.0)]})
    )
    assert math.isinf(
        ev({"kind": "builtin_call", "builtin": "cosh", "arguments": [num(1000.0)]})
    )
    sinh_neg = ev(
        {"kind": "builtin_call", "builtin": "sinh", "arguments": [num(-1000.0)]}
    )
    assert math.isinf(sinh_neg) and sinh_neg < 0.0
    for log_fn in ("ln", "log10", "log2"):
        res0 = ev({"kind": "builtin_call", "builtin": log_fn, "arguments": [num(0.0)]})
        assert math.isinf(res0) and res0 < 0.0
        assert math.isnan(
            ev({"kind": "builtin_call", "builtin": log_fn, "arguments": [num(-1.0)]})
        )
    assert math.isnan(
        ev({"kind": "builtin_call", "builtin": "sqrt", "arguments": [num(-1.0)]})
    )
    for inv_fn, bad in (("acos", 2.0), ("asin", 2.0), ("acosh", 0.5), ("atanh", 2.0)):
        assert math.isnan(
            ev({"kind": "builtin_call", "builtin": inv_fn, "arguments": [num(bad)]})
        )
    assert math.isinf(
        ev({"kind": "builtin_call", "builtin": "atanh", "arguments": [num(1.0)]})
    )
    atanh_neg1 = ev(
        {"kind": "builtin_call", "builtin": "atanh", "arguments": [num(-1.0)]}
    )
    assert math.isinf(atanh_neg1) and atanh_neg1 < 0.0

    # Traced and/or under jit, grad, vmap
    and_node = {
        "kind": "binary",
        "operator": "and",
        "arguments": [
            {"kind": "parameter_ref", "symbol": {"index": 0}},
            {
                "kind": "builtin_call",
                "builtin": "ln",
                "arguments": [{"kind": "parameter_ref", "symbol": {"index": 0}}],
            },
        ],
    }

    def eval_and(x):
        return jax_ode._eval_expr(
            and_node,
            jnp.asarray(0.0, dtype=jnp.float64),
            jnp.array([x], dtype=jnp.float64),
            jnp.zeros((0,), dtype=jnp.float64),
            {},
            {},
            {},
            jnp.float64,
        )

    assert float(jax.jit(eval_and)(jnp.asarray(0.0, dtype=jnp.float64))) == 0.0
    assert float(jax.grad(eval_and)(jnp.asarray(0.0, dtype=jnp.float64))) == 0.0
    vmapped = jax.vmap(eval_and)(jnp.array([0.0, 2.0], dtype=jnp.float64))
    assert list(map(float, vmapped)) == [0.0, 1.0]


def test_export_writers_quotient_large_tie_correction(tmp_path, monkeypatch):
    """Python, C++, MEX, and MATLAB writers implement q > 2^53 tie-correction in quotient()."""
    from fractions import Fraction

    bngl = """
begin model
begin parameters
  k 3.0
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
  f_q() = quotient(A_obs, k)
end functions
begin reaction rules
  A() -> 0 f_q()
end reaction rules
end model
generate_network({overwrite=>1})
writeCPPfile({overwrite=>1})
writeCPYfile({overwrite=>1,t_start=>0,t_end=>1,n_steps=>5})
"""
    bngl_path = tmp_path / "quotient_tie.bngl"
    bngl_path.write_text(bngl, encoding="utf-8")
    monkeypatch.chdir(tmp_path)
    model = bionetgen.load(bngl_path)
    model.execute()

    # Python writer: inspect and execute _bng_quotient on tie-correction cases above 2^53.
    py_files = list(tmp_path.glob("*.py"))
    assert py_files, "writeCPYfile did not produce a Python file"
    py_src = py_files[0].read_text(encoding="utf-8")
    assert "math.frexp" in py_src
    assert "math.ldexp" in py_src

    ns: dict[str, object] = {}
    exec(py_src, ns)
    py_quotient = ns["_bng_quotient"]
    assert callable(py_quotient)

    # Exact (3 * 2^53 + 4) / 3 = 2^53 + 4/3 -> exact trunc = 2^53 + 1,
    # which rounds-to-nearest-even to 2^53 (while trunc(a / b) overshoots to 2^53 + 2).
    tie_cases = [
        (3.0 * (2**53) + 4.0, 3.0),
        (-(3.0 * (2**53) + 4.0), 3.0),
        (3.0 * (2**53) + 4.0, -3.0),
        (3.0 * (2**53) + 8.0, 3.0),
        (3.0 * (2**54) + 8.0, 3.0),
    ]
    for a, b in tie_cases:
        expected = float(math.trunc(Fraction(a) / Fraction(b)))
        got = py_quotient(a, b)
        assert got == expected, f"_bng_quotient({a!r}, {b!r}) = {got!r} != {expected!r}"

    # C++ writer
    cpp_files = list(tmp_path.glob("*.cpp")) + list(tmp_path.glob("*.h"))
    assert cpp_files, "writeCPPfile did not produce C++ files"
    cpp_src = "\n".join(p.read_text(encoding="utf-8") for p in cpp_files)
    assert "ilogb(q) - 52" in cpp_src
    assert "ldexp(divisor, shift)" in cpp_src

    # MEX writer
    model.generate_network()
    mex_src = bionetgen._bionetgen_cpp.io.write_mex_string(model._model, model._network)
    assert "ilogb(q) - 52" in mex_src
    assert "ldexp(divisor, shift)" in mex_src

    # MATLAB writer
    m_path = tmp_path / "quotient_tie.m"
    bionetgen._bionetgen_cpp.io.write_matlab(model._model, model._network, str(m_path))
    m_src = m_path.read_text(encoding="utf-8")
    assert "log2(q)" in m_src
    assert "pow2(divisor, shift)" in m_src


def test_batch_ssa_mm_km_zero_propagates_nan():
    """Batch SSA 3-arg and 4-arg MM with Km == 0 must fail closed on NaN instead of returning 0."""
    cpp = bionetgen._bionetgen_cpp
    gpu_backend = cpp.default_gpu_backend()
    backends = ["cpu"]
    if gpu_backend in {"metal", "cuda"}:
        backends.append(gpu_backend)

    # Runtime-evaluated NaN via sqrt(-1 - Z_obs) avoids compile-time constant folding.
    rate_exprs = [
        "MM(5.0, 0.0, sqrt(-1.0 - Z_obs))",
        "MM(sqrt(-1.0 - Z_obs), 0.0, Z_obs)",
        "MM(sqrt(-1.0 - Z_obs), -1.0, 1.0)",
        "MM(2.0, 0.0, sqrt(-1.0 - Z_obs), 5.0)",
        "MM(2.0, 0.0, 5.0, sqrt(-1.0 - Z_obs))",
        "MM(sqrt(-1.0 - Z_obs), 0.0, Z_obs, 5.0)",
        "MM(sqrt(-1.0 - Z_obs), 1.0, Z_obs, 5.0)",
    ]
    for rate_expr in rate_exprs:
        bngl = f"""
begin model
begin molecule types
  A()
  Z()
end molecule types
begin seed species
  A() 10
  Z() 0
end seed species
begin observables
  Molecules A_obs A()
  Molecules Z_obs Z()
end observables
begin functions
  f_mm() = {rate_expr}
end functions
begin reaction rules
  A() -> 0 f_mm()
end reaction rules
end model
"""
        model = _load_bngl(bngl)
        model.generate_network()
        for backend in backends:
            with pytest.raises(RuntimeError):
                if backend == "cpu":
                    cpp.simulate_batch_ssa_cpu(
                        model._model,
                        model._network,
                        batch_size=4,
                        t_end=0.5,
                        n_steps=2,
                        base_seed=11,
                        threads=1,
                    )
                else:
                    cpp.simulate_batch_ssa_gpu(
                        model._model,
                        model._network,
                        batch_size=4,
                        t_end=0.5,
                        n_steps=2,
                        base_seed=11,
                        backend=backend,
                    )


def test_metal_ssa_and_nfnext_negative_base_integer_power():
    """Batch SSA and NFnext Metal GPU handle negative bases with integer exponents (including > 2^24)."""
    cpp = bionetgen._bionetgen_cpp

    def _make_batch_bngl(rate_expr: str) -> str:
        return f"""
begin model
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
begin functions
  f_pow() = {rate_expr}
end functions
begin reaction rules
  A() -> B() f_pow()
end reaction rules
end model
"""

    # 1) Large even exponent > 2^63: 1 + (-1)^(2^70) must be 2.0 (expected B(0.5) ~= 31.6).
    # If (-1)^(2^70) regresses to -1 (from (long)(2^70) clamping to odd LONG_MAX),
    # the rate collapses to 0.0 and B(0.5) is strictly 0.0.
    large_exp_model = _load_bngl(_make_batch_bngl("1.0 + (0.0 * A_obs - 1.0)^(2^70)"))
    large_exp_model.generate_network()
    cpu_large = cpp.simulate_batch_ssa_cpu(
        large_exp_model._model,
        large_exp_model._network,
        batch_size=64,
        t_end=0.5,
        n_steps=2,
        base_seed=99,
        threads=1,
    )
    assert (
        20.0
        < float(np.asarray(cpu_large["observable_means"]["B_obs"], dtype=float)[-1])
        < 45.0
    )

    # 2) Small even and odd negative-base integer exponents: (-2)^2 + (-1)^3 = 3.0.
    # Expected B(0.5) = 50 * (1 - exp(-1.5)) ~= 38.8.
    small_exp_model = _load_bngl(
        _make_batch_bngl("(0.0 * A_obs - 2.0)^2 + (0.0 * A_obs - 1.0)^3")
    )
    small_exp_model.generate_network()
    cpu_small = cpp.simulate_batch_ssa_cpu(
        small_exp_model._model,
        small_exp_model._network,
        batch_size=64,
        t_end=0.5,
        n_steps=2,
        base_seed=99,
        threads=1,
    )
    assert (
        28.0
        < float(np.asarray(cpu_small["observable_means"]["B_obs"], dtype=float)[-1])
        < 48.0
    )

    metal_available = any(
        b["name"] == "metal" and b["compiled"] and b["available"]
        for b in bionetgen.gpu_backend_capabilities()
    )
    if not metal_available:
        return

    gpu_large = cpp.simulate_batch_ssa_gpu(
        large_exp_model._model,
        large_exp_model._network,
        batch_size=64,
        t_end=0.5,
        n_steps=2,
        base_seed=99,
        backend="metal",
    )
    assert (
        20.0
        < float(np.asarray(gpu_large["observable_means"]["B_obs"], dtype=float)[-1])
        < 45.0
    )

    gpu_small = cpp.simulate_batch_ssa_gpu(
        small_exp_model._model,
        small_exp_model._network,
        batch_size=64,
        t_end=0.5,
        n_steps=2,
        base_seed=99,
        backend="metal",
    )
    assert (
        28.0
        < float(np.asarray(gpu_small["observable_means"]["B_obs"], dtype=float)[-1])
        < 48.0
    )

    # 3) NFnext Metal graph VM: both 1 + (-1)^(2^70) == 2.0 and (-2)^2 + (-1)^3 == 3.0.
    def _make_nfnext_bngl(rate_expr: str) -> str:
        return f"""
begin model
begin molecule types
  A(x~u~p)
end molecule types
begin seed species
  A(x~u) 50
end seed species
begin observables
  Molecules U A(x~u)
  Molecules P A(x~p)
end observables
begin functions
  f_nfpow() = {rate_expr}
end functions
begin reaction rules
  A(x~u) -> A(x~p) f_nfpow()
end reaction rules
end model
"""

    nf_large = _load_bngl(_make_nfnext_bngl("1.0 + (0.0 * U - 1.0)^(2^70)"))
    nf_large_res = nf_large.simulate_nfnext_gpu(
        [0.0, 0.5],
        seed=99,
        batch_size=64,
        backend="metal",
        mode="graph",
    )
    p_large_mean = float(
        np.mean(np.asarray(nf_large_res.observables["P"], dtype=float)[:, -1])
    )
    assert 20.0 < p_large_mean < 45.0

    nf_small = _load_bngl(_make_nfnext_bngl("(0.0 * U - 2.0)^2 + (0.0 * U - 1.0)^3"))
    nf_small_res = nf_small.simulate_nfnext_gpu(
        [0.0, 0.5],
        seed=99,
        batch_size=64,
        backend="metal",
        mode="graph",
    )
    p_small_mean = float(
        np.mean(np.asarray(nf_small_res.observables["P"], dtype=float)[:, -1])
    )
    assert 28.0 < p_small_mean < 48.0

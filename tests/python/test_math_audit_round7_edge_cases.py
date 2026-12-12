"""Regression tests for Round 7 math & edge-case audit fixes."""

from __future__ import annotations

import math
import os
import sys

import pytest

if (
    sys.platform == "darwin"
    and "JAX_PLATFORMS" not in os.environ
    and "JAX_PLATFORM_NAME" not in os.environ
):
    os.environ["JAX_PLATFORMS"] = "cpu"

from bionetgen.atomizer.modern.fast_reactions import _solve_linear_system


def test_fast_reactions_solve_linear_system_row_equilibrated_small_rates():
    """Row equilibration allows solving small-rate Markov generators paired with sum(pi)=1."""
    # 2-state Markov chain: S1 <-> S2 with kf = 2e-16, kr = 1e-16.
    # Stationary distribution: pi_1 = 1/3, pi_2 = 2/3.
    matrix = [
        [-2e-16, 1e-16],
        [1.0, 1.0],
    ]
    rhs = [0.0, 1.0]
    sol = _solve_linear_system(matrix, rhs)
    assert sol is not None
    assert math.isclose(sol[0], 1.0 / 3.0, rel_tol=1e-12, abs_tol=1e-15)
    assert math.isclose(sol[1], 2.0 / 3.0, rel_tol=1e-12, abs_tol=1e-15)


def test_fast_reactions_solve_linear_system_rejects_nonfinite_and_singular():
    assert _solve_linear_system([[math.nan, 1.0], [1.0, 1.0]], [0.0, 1.0]) is None
    assert _solve_linear_system([[1.0, 1.0], [2.0, 2.0]], [1.0, 2.0]) is None
    assert _solve_linear_system([[0.0, 0.0], [1.0, 1.0]], [0.0, 1.0]) is None


def test_jax_ode_mm_tight_binding_negative_km_matches_cpp_semantics():
    """_eval_mm_tight_binding returns 0 when disc < 0 and avoids overflow for huge negative Km."""
    jax = pytest.importorskip("jax")
    jnp = jax.numpy
    from bionetgen.jax_ode import _eval_mm_tight_binding

    dtype = jnp.float64 if jax.config.jax_enable_x64 else jnp.float32

    # Km = -1.5, St = 1.0, Et = 1.0 => b = 1.5, disc = 2.25 - 6.0 = -3.75 < 0 => 0.0
    val_neg_disc = float(
        _eval_mm_tight_binding(
            jnp.asarray(2.0, dtype=dtype),
            jnp.asarray(-1.5, dtype=dtype),
            jnp.asarray(1.0, dtype=dtype),
            jnp.asarray(1.0, dtype=dtype),
            dtype,
        )
    )
    assert val_neg_disc == 0.0

    # Large negative Km must not overflow discriminant to +inf.
    huge_neg_km = -1e200 if dtype == jnp.float64 else -1e25
    val_huge_neg = float(
        _eval_mm_tight_binding(
            jnp.asarray(1.0, dtype=dtype),
            jnp.asarray(huge_neg_km, dtype=dtype),
            jnp.asarray(1.0, dtype=dtype),
            jnp.asarray(1.0, dtype=dtype),
            dtype,
        )
    )
    assert math.isfinite(val_huge_neg)
    assert val_huge_neg == 0.0


def test_jax_ode_hill_negative_kh_log_ratio_avoids_overflow():
    """JAX Hill with Kh < 0 evaluates integer exponents in log-ratio space without NaN."""
    jax = pytest.importorskip("jax")
    jnp = jax.numpy
    from bionetgen.jax_ode import _eval_expr

    dtype = jnp.float64 if jax.config.jax_enable_x64 else jnp.float32
    big_even = 200.0 if dtype == jnp.float64 else 30.0
    big_odd = 201.0 if dtype == jnp.float64 else 31.0

    def eval_hill(vmax, kh, n, s):
        node = {
            "kind": "builtin_call",
            "builtin": "hill",
            "arguments": [
                {"kind": "number", "value": vmax},
                {"kind": "number", "value": kh},
                {"kind": "number", "value": n},
                {"kind": "number", "value": s},
            ],
        }
        return float(
            _eval_expr(
                node,
                jnp.asarray(0.0, dtype=dtype),
                jnp.asarray([], dtype=dtype),
                jnp.asarray([], dtype=dtype),
                {},
                {},
                {},
                dtype,
            )
        )

    assert math.isclose(eval_hill(2.0, -10.0, big_even, 100.0), 2.0, rel_tol=1e-6)
    assert math.isclose(eval_hill(2.0, -10.0, big_odd, 100.0), 2.0, rel_tol=1e-6)
    assert eval_hill(2.0, -10.0, big_odd, 10.0) == 0.0
    assert math.isnan(eval_hill(2.0, -10.0, 2.5, 100.0))

    # Gradient on Kh > 0 branch must remain finite (no NaN leak from Kh < 0 branch).
    def pos_hill(kh_val):
        node = {
            "kind": "builtin_call",
            "builtin": "hill",
            "arguments": [
                {"kind": "number", "value": 2.0},
                {"kind": "parameter_ref", "symbol": {"index": 0}},
                {"kind": "number", "value": 2.0},
                {"kind": "number", "value": 3.0},
            ],
        }
        return _eval_expr(
            node,
            jnp.asarray(0.0, dtype=dtype),
            jnp.asarray([kh_val], dtype=dtype),
            jnp.asarray([], dtype=dtype),
            {},
            {},
            {},
            dtype,
        )

    grad_val = float(jax.grad(pos_hill)(jnp.asarray(2.0, dtype=dtype)))
    assert math.isfinite(grad_val)


def test_sensitivity_relative_central_difference_avoids_denom_and_diff_overflow():
    """Scale-invariant central sensitivity avoids denom underflow/overflow and diff overflow."""
    from bionetgen.sensitivity import _relative_central_sensitivity

    # 2 * delta * y0 = 2e-325 underflows to 0.0, yet sensitivity is 1e5.
    s_small = _relative_central_sensitivity(1.0, 1e-320, 2e-320, 0.0, 1e-5)
    assert math.isfinite(s_small)
    assert math.isclose(s_small, 1e5, rel_tol=1e-12)

    # 2 * delta * y0 = 1.8e308 overflows to +inf, yet relative sensitivity is finite.
    s_large = _relative_central_sensitivity(1.0, 1.5e308, 1.6e308, 1.4e308, 0.6)
    assert math.isfinite(s_large)
    assert math.isclose(s_large, (0.2 / 1.5) / 1.2, rel_tol=1e-12)

    # plus - minus = 2e308 overflows to +inf, yet (plus/y0 - minus/y0)/(2*delta) is finite.
    s_wide = _relative_central_sensitivity(1.0, 1e308, 1e308, -1e308, 0.5)
    assert math.isfinite(s_wide)
    assert math.isclose(s_wide, 2.0, rel_tol=1e-12)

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

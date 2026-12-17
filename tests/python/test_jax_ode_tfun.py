"""Regression tests for TFUN (table_function) support in the JAX ODE backend."""

from pathlib import Path

import numpy as np
import pytest

import bionetgen
from bionetgen.jax_ode import simulate_jax_ode

jax = pytest.importorskip("jax")
import jax.numpy as jnp


def test_jax_ode_inline_tfun_linear_matches_native_cvode_and_is_differentiable(
    tmp_path: Path,
) -> None:
    """Inline linear TFUN(time) in JAX ODE matches CVODE and supports jax.grad."""
    bngl = """begin model
begin parameters
  k_scale 1.0
end parameters
begin molecule types
  A()
  B()
end molecule types
begin seed species
  A() 100.0
  B() 0.0
end seed species
begin observables
  Molecules A_obs A()
  Molecules B_obs B()
end observables
begin functions
  drive() = k_scale * tfun([0.0, 1.0, 2.0], [0.2, 1.0, 0.4], time)
end functions
begin reaction rules
  A() -> B() drive()
end reaction rules
end model
"""
    model_path = tmp_path / "jax_tfun_linear.bngl"
    model_path.write_text(bngl, encoding="utf-8")

    model = bionetgen.load(str(model_path))
    cvode_res = model.simulate(
        method="ode", t_end=2.0, n_steps=20, rtol=1e-9, atol=1e-12
    )
    jax_res = simulate_jax_ode(model, t_end=2.0, n_steps=200)

    # Compare every 10th point (t = 0.0, 0.1, ..., 2.0)
    np.testing.assert_allclose(
        jax_res["concentrations"][::10, 0],
        cvode_res.observables["A_obs"],
        rtol=1e-3,
        atol=1e-3,
    )
    np.testing.assert_allclose(
        jax_res["concentrations"][::10, 1],
        cvode_res.observables["B_obs"],
        rtol=1e-3,
        atol=1e-3,
    )

    # Verify parameter gradient through JAX ODE with TFUN is finite and positive.
    def b_final(k_val):
        res = simulate_jax_ode(
            model,
            t_end=2.0,
            n_steps=100,
            parameters={"k_scale": k_val},
            return_jax=True,
        )
        return res["concentrations"][-1, 1]

    grad_k = jax.grad(b_final)(jnp.asarray(1.0))
    assert np.isfinite(float(grad_k))
    assert float(grad_k) > 0.0


def test_jax_ode_inline_tfun_step_matches_native_cvode(tmp_path: Path) -> None:
    """Inline step TFUN(observable) in JAX ODE matches native CVODE."""
    bngl = """begin model
begin parameters
  k0 0.5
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
begin functions
  step_rate() = k0 * tfun([0.0, 5.0, 10.0], [0.2, 1.0, 1.0], A_obs, method=>"step")
end functions
begin reaction rules
  A() -> B() step_rate()
end reaction rules
end model
"""
    model_path = tmp_path / "jax_tfun_step.bngl"
    model_path.write_text(bngl, encoding="utf-8")

    model = bionetgen.load(str(model_path))
    cvode_res = model.simulate(
        method="ode", t_end=3.0, n_steps=15, rtol=1e-8, atol=1e-10
    )
    jax_res = simulate_jax_ode(model, t_end=3.0, n_steps=300)

    np.testing.assert_allclose(
        jax_res["concentrations"][::20, 0],
        cvode_res.observables["A_obs"],
        rtol=2e-2,
        atol=5e-2,
    )

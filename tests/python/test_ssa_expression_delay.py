"""Regression tests for exact constant delay(expr, tau) support in SSA."""

from pathlib import Path

import numpy as np

import bionetgen


def test_ssa_expression_delay_ensemble_matches_delayed_ode(tmp_path: Path) -> None:
    """Linear delayed-production CTMC ensemble mean matches exact delayed ODE."""
    bngl = """begin model
begin parameters
  k1 1.0
  k2 1.0
  tau 0.5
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
  delayed_prod() = k2 * delay(A_obs, tau)
end functions
begin reaction rules
  A() -> 0 k1
  0 -> B() delayed_prod()
end reaction rules
end model
"""
    model_path = tmp_path / "ssa_expr_delay.bngl"
    model_path.write_text(bngl, encoding="utf-8")

    ode = bionetgen.load(str(model_path)).simulate(
        method="ode", t_end=2.0, n_steps=4, rtol=1e-9, atol=1e-12
    )

    n_runs = 200
    b_samples = []
    for i in range(n_runs):
        m = bionetgen.load(str(model_path))
        res = m.simulate(method="ssa", t_end=2.0, n_steps=4, seed=2000 + i)
        b_samples.append(res.observables["B_obs"])
    b_mean = np.mean(b_samples, axis=0)

    # For t <= tau=0.5, delay(A_obs, tau) == A(0) == 100, so E[B(0.5)] == 50.0.
    np.testing.assert_allclose(b_mean, ode.observables["B_obs"], atol=4.0, rtol=0.05)

    # Reproducibility check with identical seed
    r1 = bionetgen.load(str(model_path)).simulate(
        method="ssa", t_end=2.0, n_steps=4, seed=777
    )
    r2 = bionetgen.load(str(model_path)).simulate(
        method="ssa", t_end=2.0, n_steps=4, seed=777
    )
    np.testing.assert_array_equal(r1.observables["B_obs"], r2.observables["B_obs"])

"""Regression tests for mratio and factorial builtins in NFsim."""

from pathlib import Path

import numpy as np

import bionetgen


def test_nfsim_evaluates_mratio_and_factorial_global_functions(tmp_path: Path) -> None:
    """NFsim executes global functional rates containing mratio() and factorial()."""
    bngl = """begin model
begin parameters
  k_base 0.2
end parameters
begin molecule types
  A()
  B()
  C()
end molecule types
begin seed species
  A() 200
  B() 0
  C() 0
end seed species
begin observables
  Molecules A_obs A()
  Molecules B_obs B()
  Molecules C_obs C()
end observables
begin functions
  rate_mratio() = k_base * mratio(1.0, 2.0, 0.5)
  rate_fact() = k_base * factorial(3) / 10.0
end functions
begin reaction rules
  A() -> B() rate_mratio()
  A() -> C() rate_fact()
end reaction rules
end model
"""
    model_path = tmp_path / "nfsim_mratio_fact.bngl"
    model_path.write_text(bngl, encoding="utf-8")

    ode = bionetgen.load(str(model_path)).simulate(
        method="ode", t_end=1.0, n_steps=5, rtol=1e-8, atol=1e-10
    )

    n_runs = 40
    b_runs = []
    c_runs = []
    for i in range(n_runs):
        res = bionetgen.load(str(model_path)).simulate(
            method="nf", t_end=1.0, n_steps=5, seed=3000 + i
        )
        b_runs.append(res.observables["B_obs"][-1])
        c_runs.append(res.observables["C_obs"][-1])

    np.testing.assert_allclose(
        np.mean(b_runs), ode.observables["B_obs"][-1], atol=6.0, rtol=0.08
    )
    np.testing.assert_allclose(
        np.mean(c_runs), ode.observables["C_obs"][-1], atol=6.0, rtol=0.08
    )

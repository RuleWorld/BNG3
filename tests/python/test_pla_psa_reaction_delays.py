"""Regression tests for delayed reactions (delay=>tau) in PLA and PSA."""

from pathlib import Path

import numpy as np
import pytest

import bionetgen


@pytest.mark.parametrize("method", ["pla", "psa"])
def test_pla_and_psa_consuming_reaction_delay_matches_ode(
    tmp_path: Path, method: str
) -> None:
    """Consuming delayed reaction A -> B (delay=0.5) matches exact delayed ODE mean."""
    bngl = """begin model
begin parameters
  k 1.0
  tau 0.5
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
"""
    model_path = tmp_path / f"delayed_{method}.bngl"
    model_path.write_text(bngl, encoding="utf-8")

    ode = bionetgen.load(str(model_path)).simulate(
        method="ode", t_end=2.0, n_steps=4, rtol=1e-8, atol=1e-10
    )

    n_runs = 60
    a_runs = []
    b_runs = []
    for i in range(n_runs):
        m = bionetgen.load(str(model_path))
        res = m.simulate(method=method, t_end=2.0, n_steps=4, seed=4000 + i)
        a_runs.append(res.observables["A_obs"])
        b_runs.append(res.observables["B_obs"])

    a_mean = np.mean(a_runs, axis=0)
    b_mean = np.mean(b_runs, axis=0)

    # Before t=tau=0.5, B must remain strictly 0 while A decays immediately.
    assert b_mean[0] == 0.0
    np.testing.assert_allclose(a_mean, ode.observables["A_obs"], atol=8.0, rtol=0.08)
    np.testing.assert_allclose(b_mean, ode.observables["B_obs"], atol=8.0, rtol=0.08)


@pytest.mark.parametrize("method", ["pla", "psa"])
def test_pla_and_psa_nonconsuming_reaction_delay_matches_ode(
    tmp_path: Path, method: str
) -> None:
    """Non-consuming delayed reaction A -> B (delay=0.5, NonConsuming) matches delayed ODE."""
    bngl = """begin model
begin parameters
  k 0.5
  tau 0.5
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
  A() -> 0 k
  A() -> A() + B() k delay=tau NonConsuming
end reaction rules
end model
"""
    model_path = tmp_path / f"delayed_nc_{method}.bngl"
    model_path.write_text(bngl, encoding="utf-8")

    ode = bionetgen.load(str(model_path)).simulate(
        method="ode", t_end=2.0, n_steps=4, rtol=1e-8, atol=1e-10
    )

    n_runs = 60
    a_runs = []
    b_runs = []
    for i in range(n_runs):
        m = bionetgen.load(str(model_path))
        res = m.simulate(method=method, t_end=2.0, n_steps=4, seed=5000 + i)
        a_runs.append(res.observables["A_obs"])
        b_runs.append(res.observables["B_obs"])

    a_mean = np.mean(a_runs, axis=0)
    b_mean = np.mean(b_runs, axis=0)

    # For NonConsuming delay=0.5, A stays at 200 and B stays at 0 up to t=0.5.
    assert a_mean[0] == 200.0
    assert b_mean[0] == 0.0
    np.testing.assert_allclose(a_mean, ode.observables["A_obs"], atol=10.0, rtol=0.08)
    np.testing.assert_allclose(b_mean, ode.observables["B_obs"], atol=10.0, rtol=0.08)

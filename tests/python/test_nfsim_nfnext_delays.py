"""Rigorous TDD & adversarial test suite for expression delays (delay(expr, tau))
in NFsim (nfcore). Extended in PR 2 (delayed reaction completions) and PR 3 (NFnext parity).
"""

from __future__ import annotations

import numpy as np
import pytest

import bionetgen
from bionetgen import BioNetGenModel

cpp = bionetgen.model._cpp

BACKENDS = ("nfcore",)


def _load(bngl: str) -> BioNetGenModel:
    return BioNetGenModel(cpp.parse_string(bngl))


EXPR_DELAY_LINEAR = """
begin model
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


@pytest.mark.parametrize("method", BACKENDS)
def test_expr_delay_linear_ensemble_matches_dde_and_ssa(method: str) -> None:
    """Linear delayed-production ensemble mean matches native DDE and SSA."""
    ode = _load(EXPR_DELAY_LINEAR).simulate(
        method="ode", t_end=2.0, n_steps=4, rtol=1e-9, atol=1e-12
    )
    ssa_samples = [
        _load(EXPR_DELAY_LINEAR)
        .simulate(method="ssa", t_end=2.0, n_steps=4, seed=2000 + i)
        .observables["B_obs"]
        for i in range(150)
    ]
    ssa_mean = np.mean(ssa_samples, axis=0)

    n_runs = 200
    a_samples = []
    b_samples = []
    for i in range(n_runs):
        res = _load(EXPR_DELAY_LINEAR).simulate(
            method=method, t_end=2.0, n_steps=4, seed=3000 + i
        )
        a_samples.append(res.observables["A_obs"])
        b_samples.append(res.observables["B_obs"])

    a_mean = np.mean(a_samples, axis=0)
    b_mean = np.mean(b_samples, axis=0)
    b_se = np.std(b_samples, axis=0, ddof=1) / np.sqrt(n_runs)

    assert abs(b_mean[1] - 50.0) <= max(4.0 * b_se[1], 2.5)
    np.testing.assert_allclose(a_mean, ode.observables["A_obs"], atol=3.5, rtol=0.06)
    np.testing.assert_allclose(b_mean, ode.observables["B_obs"], atol=4.0, rtol=0.06)
    np.testing.assert_allclose(b_mean, ssa_mean, atol=5.0, rtol=0.07)


@pytest.mark.parametrize("method", BACKENDS)
def test_expr_delay_multiple_lags_and_direct_rate_matches_dde(method: str) -> None:
    """Direct rate expression with two distinct delay lags matches native DDE."""
    bngl = """
begin model
begin parameters
  k1 1.2
  k2 0.4
  tau1 0.3
  tau2 0.7
end parameters
begin molecule types
  A()
  B()
end molecule types
begin seed species
  A() 80
  B() 0
end seed species
begin observables
  Molecules A_obs A()
  Molecules B_obs B()
end observables
begin reaction rules
  A() -> 0 k1
  0 -> B() k2 * (delay(A_obs, tau1) + 2 * delay(A_obs, tau2))
end reaction rules
end model
"""
    ode = _load(bngl).simulate(
        method="ode", t_end=1.5, n_steps=6, rtol=1e-9, atol=1e-12
    )
    n_runs = 160
    b_samples = [
        _load(bngl)
        .simulate(method=method, t_end=1.5, n_steps=6, seed=4000 + i)
        .observables["B_obs"]
        for i in range(n_runs)
    ]
    b_mean = np.mean(b_samples, axis=0)
    np.testing.assert_allclose(b_mean, ode.observables["B_obs"], atol=5.0, rtol=0.07)


@pytest.mark.parametrize("method", BACKENDS)
def test_expr_delay_zero_lag_matches_instantaneous_ode(method: str) -> None:
    """delay(A_obs, 0) behaves identically to instantaneous A_obs."""
    bngl = """
begin model
begin parameters
  k1 1.0
  k2 1.0
end parameters
begin molecule types
  A()
  B()
end molecule types
begin seed species
  A() 80
  B() 0
end seed species
begin observables
  Molecules A_obs A()
  Molecules B_obs B()
end observables
begin reaction rules
  A() -> 0 k1
  0 -> B() k2 * delay(A_obs, 0)
end reaction rules
end model
"""
    ode = _load(bngl).simulate(
        method="ode", t_end=1.5, n_steps=3, rtol=1e-9, atol=1e-12
    )
    n_runs = 150
    b_samples = [
        _load(bngl)
        .simulate(method=method, t_end=1.5, n_steps=3, seed=4500 + i)
        .observables["B_obs"]
        for i in range(n_runs)
    ]
    b_mean = np.mean(b_samples, axis=0)
    np.testing.assert_allclose(b_mean, ode.observables["B_obs"], atol=4.0, rtol=0.07)


@pytest.mark.parametrize("method", BACKENDS)
def test_expr_delay_determinism_continuation_and_reset(method: str) -> None:
    """Fixed seed is deterministic; continuation preserves history across legs."""
    r1 = _load(EXPR_DELAY_LINEAR).simulate(
        method=method, t_end=2.0, n_steps=4, seed=777
    )
    r2 = _load(EXPR_DELAY_LINEAR).simulate(
        method=method, t_end=2.0, n_steps=4, seed=777
    )
    np.testing.assert_array_equal(r1.observables["A_obs"], r2.observables["A_obs"])
    np.testing.assert_array_equal(r1.observables["B_obs"], r2.observables["B_obs"])

    step_bngl = """
begin model
begin parameters
  k_decay 100.0
  k_prod 1.0
  tau 1.0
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
begin reaction rules
  A() -> 0 k_decay
  0 -> B() k_prod * delay(A_obs, tau)
end reaction rules
end model
"""
    b_leg1 = []
    b_leg2 = []
    for i in range(40):
        m = _load(step_bngl)
        leg1 = m.simulate(method=method, t_end=0.5, n_steps=2, seed=5000 + i)
        leg2 = m.simulate(
            method=method,
            t_start=0.5,
            t_end=1.5,
            n_steps=4,
            seed=5000 + i,
            continue_simulation=True,
        )
        b_leg1.append(leg1.observables["B_obs"][-1])
        b_leg2.append(leg2.observables["B_obs"][-1])

    assert 40.0 < float(np.mean(b_leg1)) < 60.0
    assert 85.0 < float(np.mean(b_leg2)) < 115.0

    m = _load(EXPR_DELAY_LINEAR)
    m.simulate(method=method, t_end=1.0, n_steps=2, seed=777)
    m.reset_simulation()
    after_reset = m.simulate(method=method, t_end=2.0, n_steps=4, seed=777)
    np.testing.assert_array_equal(
        after_reset.observables["B_obs"], r1.observables["B_obs"]
    )


@pytest.mark.parametrize("method", BACKENDS)
def test_expr_delay_fail_closed_guards(method: str) -> None:
    """State-dependent tau, negative tau, and local-function delay fail closed."""
    state_dep_tau = """
begin model
begin parameters
  k 1.0
end parameters
begin molecule types
  A()
  B()
end molecule types
begin seed species
  A() 10
end seed species
begin observables
  Molecules A_obs A()
  Molecules B_obs B()
end observables
begin reaction rules
  A() -> 0 k
  0 -> B() delay(A_obs, 0.1 + 0.01 * A_obs)
end reaction rules
end model
"""
    with pytest.raises(RuntimeError):
        _load(state_dep_tau).simulate(method=method, t_end=1.0, n_steps=2, seed=1)

    neg_tau = state_dep_tau.replace("0.1 + 0.01 * A_obs", "-0.5")
    with pytest.raises(RuntimeError):
        _load(neg_tau).simulate(method=method, t_end=1.0, n_steps=2, seed=1)

    local_func_delay = """
begin model
begin parameters
  k 1.0
  tau 0.5
end parameters
begin molecule types
  A(b)
  B()
end molecule types
begin seed species
  A(b) 10
end seed species
begin observables
  Molecules A_obs A()
  Molecules B_obs B()
end observables
begin functions
  f(x) = delay(A_obs(x), tau)
end functions
begin reaction rules
  %x:A(b) -> %x:A(b) + B() f(x)
end reaction rules
end model
"""
    with pytest.raises(RuntimeError):
        _load(local_func_delay).simulate(method=method, t_end=1.0, n_steps=2, seed=1)


@pytest.mark.parametrize("method", BACKENDS)
def test_adversarial_species_observable_and_nonlinear_if_delay_expr(
    method: str,
) -> None:
    """Species observable and discontinuous if() inside delay(expr, tau) match native DDE."""
    bngl = """
begin model
begin parameters
  k1 2.0
  k2 40.0
  tau 0.4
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
  Species A_sp A()
  Molecules B_obs B()
end observables
begin reaction rules
  A() -> 0 k1
  0 -> B() k2 * delay(if(A_sp > 50, 1, 0), tau)
end reaction rules
end model
"""
    ode = _load(bngl).simulate(method="ode", t_end=1.5, n_steps=5)
    n_runs = 120
    b_samples = [
        _load(bngl)
        .simulate(method=method, t_end=1.5, n_steps=5, seed=9500 + i)
        .observables["B_obs"]
        for i in range(n_runs)
    ]
    np.testing.assert_allclose(
        np.mean(b_samples, axis=0), ode.observables["B_obs"], atol=4.5, rtol=0.10
    )


@pytest.mark.parametrize("method", BACKENDS)
def test_delay_time_inside_expression_fails_closed(method: str) -> None:
    """time inside delay(expr, tau) fails closed consistently across NF backends."""
    bngl = """
begin model
begin parameters
  tau 0.5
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
  0 -> A() delay(time + 1.0, tau)
end reaction rules
end model
"""
    with pytest.raises(RuntimeError):
        _load(bngl).simulate(method=method, t_end=1.0, n_steps=2, seed=1)


@pytest.mark.parametrize("method", BACKENDS)
def test_delay_continuation_updates_inner_param_and_allows_helper_tau(
    method: str,
) -> None:
    """Continuation refreshes inner delay parameters and allows constant helper functions in tau."""
    bngl = """
begin model
begin parameters
  k_inner 0.0
  tau 0.5
end parameters
begin molecule types
  A()
  B()
end molecule types
begin seed species
  A() 10
  B() 0
end seed species
begin observables
  Molecules A_obs A()
  Molecules B_obs B()
end observables
begin functions
  tau_fn() = tau
  prod_rate() = delay(k_inner * A_obs, tau_fn())
end functions
begin reaction rules
  0 -> B() prod_rate()
end reaction rules
end model
"""
    m = _load(bngl)
    r1 = m.simulate(method=method, t_end=1.0, n_steps=2, seed=42)
    assert r1.observables["B_obs"][-1] == 0.0
    m.set_parameter("k_inner", 5.0)
    r2 = m.simulate(
        method=method,
        t_start=1.0,
        t_end=2.0,
        n_steps=2,
        seed=43,
        continue_simulation=True,
    )
    assert r2.observables["B_obs"][-1] > 0.0


@pytest.mark.parametrize("method", BACKENDS)
def test_delay_knot_fires_on_piecewise_constant_tfun_segment(
    method: str, tmp_path
) -> None:
    """Expression delay knots are honored during panelCap == inf piecewise-constant tfun segments."""
    tbl = tmp_path / "step_drive.tfun"
    tbl.write_text("# t v\n0.0 1.0\n5.0 1.0\n", encoding="utf-8")
    bngl = f"""
begin model
begin parameters
  k_deg 100.0
  k_prod 50.0
  tau 0.5
end parameters
begin molecule types
  A()
  B()
end molecule types
begin seed species
  A() 20
  B() 0
end seed species
begin observables
  Molecules A_obs A()
  Molecules B_obs B()
end observables
begin functions
  drive() = tfun("{tbl}", time, method=>"step")
  b_rate() = k_prod * drive() * delay(if(A_obs < 1, 1, 0), tau)
end functions
begin reaction rules
  A() -> 0 k_deg
  0 -> B() b_rate()
end reaction rules
end model
"""
    model_file = tmp_path / "step_delay.bngl"
    model_file.write_text(bngl, encoding="utf-8")
    res = bionetgen.load(str(model_file)).simulate(
        method=method, t_end=2.0, n_steps=4, seed=77
    )
    assert res.observables["A_obs"][-1] == 0.0
    assert res.observables["B_obs"][-1] > 0.0

"""Rigorous TDD & adversarial test suite for expression delays (delay(expr, tau))
in NFsim (nfcore). Extended in PR 2 (delayed reaction completions) and PR 3 (NFnext parity).
"""

from __future__ import annotations

import numpy as np
import pytest

import bionetgen
from bionetgen import BioNetGenModel

cpp = bionetgen.model._cpp

BACKENDS = ("nfcore", "nfnext")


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


# panelCap == inf piecewise-constant tfun segments are specific to NFcore's
# time-table scheduler (NFnext does not support tfun).
@pytest.mark.parametrize("method", ("nfcore",))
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
  drive() = tfun("{tbl.as_posix()}", time, method=>"step")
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


# =============================================================================
# Phase 2: Delayed Reaction Completion — delay=tau
# =============================================================================


@pytest.mark.parametrize("method", BACKENDS)
def test_delayed_rule_synthesis_poisson_law(method: str) -> None:
    """0 -> B() k delay=tau has B==0 for t<tau and B(t) ~ Poisson(k*(t-tau))."""
    bngl = """
begin model
begin parameters
  k 20.0
  tau 0.5
end parameters
begin molecule types
  B()
end molecule types
begin seed species
  B() 0
end seed species
begin observables
  Molecules B_obs B()
end observables
begin reaction rules
  0 -> B() k delay=tau
end reaction rules
end model
"""
    n_runs = 200
    samples = []
    for i in range(n_runs):
        res = _load(bngl).simulate(method=method, t_end=1.0, n_steps=4, seed=6000 + i)
        # t = [0.0, 0.25, 0.5, 0.75, 1.0] -> at t=0.0, 0.25 strictly zero
        assert res.observables["B_obs"][0] == 0.0
        assert res.observables["B_obs"][1] == 0.0
        samples.append(res.observables["B_obs"])

    arr = np.asarray(samples)
    # At t=0.75: Poisson(5.0); at t=1.0: Poisson(10.0)
    assert abs(float(np.mean(arr[:, 3])) - 5.0) < 0.7
    assert abs(float(np.mean(arr[:, 4])) - 10.0) < 1.0
    assert abs(float(np.var(arr[:, 4], ddof=1)) - 10.0) < 3.0


@pytest.mark.parametrize("method", BACKENDS)
def test_delayed_rule_consuming_degradation_immediate_removal(method: str) -> None:
    """A() -> 0 k delay=tau removes A immediately upon initiation."""
    bngl = """
begin model
begin parameters
  k 1.0
  tau 0.5
end parameters
begin molecule types
  A()
end molecule types
begin seed species
  A() 60
end seed species
begin observables
  Molecules A_obs A()
end observables
begin reaction rules
  A() -> 0 k delay=tau
end reaction rules
end model
"""
    n_runs = 150
    samples = [
        _load(bngl)
        .simulate(method=method, t_end=1.0, n_steps=4, seed=6500 + i)
        .observables["A_obs"]
        for i in range(n_runs)
    ]
    t = np.linspace(0.0, 1.0, 5)
    expected = 60.0 * np.exp(-1.0 * t)
    np.testing.assert_allclose(np.mean(samples, axis=0), expected, atol=2.0, rtol=0.06)


@pytest.mark.parametrize("method", BACKENDS)
def test_delayed_rule_consuming_unimolecular_binomial_law(method: str) -> None:
    """A() -> B() k delay=tau: B==0 for t<tau, in-flight sequestered, exact Binomial law."""
    bngl = """
begin model
begin parameters
  k 1.0
  tau 0.5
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
  A() -> B() k delay=tau
end reaction rules
end model
"""
    n_runs = 200
    a_samples = []
    b_samples = []
    for i in range(n_runs):
        res = _load(bngl).simulate(method=method, t_end=1.0, n_steps=5, seed=7000 + i)
        # t = [0.0, 0.2, 0.4, 0.6, 0.8, 1.0]
        assert res.observables["B_obs"][0] == 0.0
        assert res.observables["B_obs"][1] == 0.0
        assert res.observables["B_obs"][2] == 0.0
        # Mass cannot exceed A0 while in flight
        assert np.all(res.observables["A_obs"] + res.observables["B_obs"] <= 80.0)
        a_samples.append(res.observables["A_obs"])
        b_samples.append(res.observables["B_obs"])

    t = np.linspace(0.0, 1.0, 6)
    expected_a = 80.0 * np.exp(-t)
    expected_b = np.where(t > 0.5, 80.0 * (1.0 - np.exp(-(t - 0.5))), 0.0)
    np.testing.assert_allclose(
        np.mean(a_samples, axis=0), expected_a, atol=2.5, rtol=0.06
    )
    np.testing.assert_allclose(
        np.mean(b_samples, axis=0), expected_b, atol=2.5, rtol=0.06
    )

    # Late-time conservation check: with fast rate k=50, all 80 molecules finish by t=2.0
    fast_bngl = bngl.replace("k 1.0", "k 50.0")
    late = _load(fast_bngl).simulate(method=method, t_end=2.0, n_steps=4, seed=42)
    assert late.observables["A_obs"][-1] == 0.0
    assert late.observables["B_obs"][-1] == 80.0


@pytest.mark.parametrize("method", BACKENDS)
def test_delayed_rule_consuming_dimerization_matches_dde_and_ssa(method: str) -> None:
    """Bimolecular consuming dimerization A(b) + B(b) -> A(b!1).B(b!1) delay=tau."""
    bngl = """
begin model
begin parameters
  k 0.05
  tau 0.4
end parameters
begin molecule types
  A(b)
  B(b)
end molecule types
begin seed species
  A(b) 40
  B(b) 40
end seed species
begin observables
  Molecules A_free A(b)
  Molecules B_free B(b)
  Molecules AB_dimer A(b!1).B(b!1)
end observables
begin reaction rules
  A(b) + B(b) -> A(b!1).B(b!1) k delay=tau
end reaction rules
end model
"""
    # Use native delayed SSA as the independent master-equation oracle for
    # bimolecular consuming dimerization.
    ssa_a = []
    ssa_ab = []
    for i in range(160):
        res = _load(bngl).simulate(method="ssa", t_end=1.2, n_steps=6, seed=7100 + i)
        ssa_a.append(res.observables["A_free"])
        ssa_ab.append(res.observables["AB_dimer"])
    ssa_a_mean = np.mean(ssa_a, axis=0)
    ssa_ab_mean = np.mean(ssa_ab, axis=0)

    n_runs = 160
    a_samples = []
    ab_samples = []
    for i in range(n_runs):
        res = _load(bngl).simulate(method=method, t_end=1.2, n_steps=6, seed=7500 + i)
        # t = [0.0, 0.2, 0.4, 0.6, 0.8, 1.0, 1.2]
        assert res.observables["AB_dimer"][0] == 0.0
        assert res.observables["AB_dimer"][1] == 0.0
        a_samples.append(res.observables["A_free"])
        ab_samples.append(res.observables["AB_dimer"])

    np.testing.assert_allclose(
        np.mean(a_samples, axis=0), ssa_a_mean, atol=2.0, rtol=0.08
    )
    np.testing.assert_allclose(
        np.mean(ab_samples, axis=0), ssa_ab_mean, atol=2.0, rtol=0.08
    )


@pytest.mark.parametrize("method", BACKENDS)
def test_delayed_rule_nonconsuming_product_synthesis(method: str) -> None:
    """A() -> A() + B() k delay=tau NonConsuming keeps A constant, B ~ Poisson."""
    bngl = """
begin model
begin parameters
  k 1.0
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
begin reaction rules
  A() -> A() + B() k delay=tau NonConsuming
end reaction rules
end model
"""
    n_runs = 200
    b_samples = []
    for i in range(n_runs):
        res = _load(bngl).simulate(method=method, t_end=1.0, n_steps=5, seed=8000 + i)
        # A is never consumed
        np.testing.assert_array_equal(res.observables["A_obs"], np.full(6, 10.0))
        # B == 0 for t < tau (t = 0.0, 0.2, 0.4)
        assert res.observables["B_obs"][0] == 0.0
        assert res.observables["B_obs"][1] == 0.0
        assert res.observables["B_obs"][2] == 0.0
        b_samples.append(res.observables["B_obs"])

    arr = np.asarray(b_samples)
    # At t=0.8: Poisson(10 * 0.3 = 3.0); at t=1.0: Poisson(10 * 0.5 = 5.0)
    assert abs(float(np.mean(arr[:, 4])) - 3.0) < 0.5
    assert abs(float(np.mean(arr[:, 5])) - 5.0) < 0.7


@pytest.mark.parametrize("method", BACKENDS)
def test_delayed_rule_spectator_sites_and_complex_sequestering(method: str) -> None:
    """Consuming delay sequesters the whole complex and preserves spectator sites."""
    bngl = """
begin model
begin parameters
  k_delay 100.0
  k_comp 100.0
  tau 1.0
end parameters
begin molecule types
  A(b, s~0~1)
  C(b, tag~1~2~mut)
end molecule types
begin seed species
  A(b!1, s~0).C(b!1, tag~1) 5
  A(b!1, s~0).C(b!1, tag~2) 5
end seed species
begin observables
  Molecules A0 A(s~0)
  Molecules A1_tag1 A(b!1, s~1).C(b!1, tag~1)
  Molecules A1_tag2 A(b!1, s~1).C(b!1, tag~2)
  Molecules C_tag1 C(tag~1)
  Molecules C_tag2 C(tag~2)
  Molecules C_mut C(tag~mut)
end observables
begin reaction rules
  A(s~0) -> A(s~1) k_delay delay=tau
end reaction rules
end model
"""
    res = _load(bngl).simulate(method=method, t_end=2.0, n_steps=4, seed=99)
    # t = [0.0, 0.5, 1.0, 1.5, 2.0]
    # At t=0.5, all 10 A.C complexes have initiated and are sequestered:
    assert res.observables["A0"][1] == 0.0
    assert res.observables["C_tag1"][1] == 0.0
    assert res.observables["C_tag2"][1] == 0.0
    assert res.observables["A1_tag1"][1] == 0.0
    assert res.observables["A1_tag2"][1] == 0.0
    # At t=1.5 and t=2.0, all 10 complexes have completed with spectator tags & bonds intact!
    assert res.observables["A1_tag1"][-1] == 5.0
    assert res.observables["A1_tag2"][-1] == 5.0
    assert res.observables["C_tag1"][-1] == 5.0
    assert res.observables["C_tag2"][-1] == 5.0


@pytest.mark.parametrize("method", BACKENDS)
def test_delayed_rule_determinism_continuation_reset_and_changed_tau(
    method: str,
) -> None:
    """Determinism, continuation across in-flight completion, reset, and constant-tau guard."""
    bngl = """
begin model
begin parameters
  tau 2.0
  k 1000000.0
end parameters
begin molecule types
  A()
  B()
end molecule types
begin seed species
  A() 1
end seed species
begin observables
  Molecules A_count A()
  Molecules B_count B()
end observables
begin reaction rules
  A() -> B() k delay=tau
end reaction rules
end model
"""
    # Determinism
    r1 = _load(bngl).simulate(method=method, t_end=3.0, n_steps=6, seed=17)
    r2 = _load(bngl).simulate(method=method, t_end=3.0, n_steps=6, seed=17)
    np.testing.assert_array_equal(r1.observables["A_count"], r2.observables["A_count"])
    np.testing.assert_array_equal(r1.observables["B_count"], r2.observables["B_count"])
    assert r1.observables["B_count"][-1] == 1.0

    # Continuation carries in-flight completion across [0, 1] -> [1, 3]
    m = _load(bngl)
    leg1 = m.simulate(method=method, t_end=1.0, n_steps=2, seed=17)
    assert leg1.observables["A_count"][-1] == 0.0
    assert leg1.observables["B_count"][-1] == 0.0

    leg2 = m.simulate(
        method=method,
        t_start=1.0,
        t_end=3.0,
        n_steps=4,
        seed=17,
        continue_simulation=True,
    )
    assert leg2.observables["B_count"][-1] == 1.0

    # Reset cancels in-flight completion
    m2 = _load(bngl)
    m2.simulate(method=method, t_end=1.0, n_steps=2, seed=17)
    m2.reset_simulation()
    m2.set_parameter("tau", 100.0)
    after_reset = m2.simulate(method=method, t_end=3.0, n_steps=4, seed=17)
    assert after_reset.observables["B_count"][-1] == 0.0

    # Changing tau on continuation fails closed
    m3 = _load(bngl)
    m3.simulate(method=method, t_end=1.0, n_steps=2, seed=17)
    m3.set_parameter("tau", 5.0)
    with pytest.raises((RuntimeError, ValueError)):
        m3.simulate(
            method=method,
            t_start=1.0,
            t_end=3.0,
            n_steps=4,
            seed=17,
            continue_simulation=True,
        )


@pytest.mark.parametrize("method", BACKENDS)
def test_delayed_rule_fail_closed_guards(method: str) -> None:
    """State-dependent tau, negative tau, and reactant-mutating NonConsuming fail closed."""
    # Reactant-mutating NonConsuming (A -> B NonConsuming)
    mut_nc = """
begin model
begin parameters
  k 1.0
  tau 0.5
end parameters
begin molecule types
  A(s~0~1)
end molecule types
begin seed species
  A(s~0) 10
end seed species
begin observables
  Molecules A1 A(s~1)
end observables
begin reaction rules
  A(s~0) -> A(s~1) k delay=tau NonConsuming
end reaction rules
end model
"""
    with pytest.raises(RuntimeError):
        _load(mut_nc).simulate(method=method, t_end=1.0, n_steps=2, seed=1)

    # State-dependent rule delay
    state_dep = """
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
  A() -> B() k delay=0.1+0.01*A_obs
end reaction rules
end model
"""
    with pytest.raises(RuntimeError):
        _load(state_dep).simulate(method=method, t_end=1.0, n_steps=2, seed=1)

    # Negative rule delay
    neg = state_dep.replace("0.1+0.01*A_obs", "-0.5")
    with pytest.raises(RuntimeError):
        _load(neg).simulate(method=method, t_end=1.0, n_steps=2, seed=1)


# =============================================================================
# Phase 3: Combined expression delay + delayed reaction completion
# =============================================================================


@pytest.mark.parametrize("method", BACKENDS)
def test_combined_expr_delay_and_delayed_rule_matches_dde(method: str) -> None:
    """Model combining delay(expr, tau1) and delay=tau2 matches native DDE."""
    bngl = """
begin model
begin parameters
  k1 1.0
  k2 0.8
  tau1 0.4
  tau2 0.3
end parameters
begin molecule types
  A()
  B()
  C()
end molecule types
begin seed species
  A() 80
  B() 0
  C() 0
end seed species
begin observables
  Molecules A_obs A()
  Molecules B_obs B()
  Molecules C_obs C()
end observables
begin reaction rules
  A() -> B() k1 delay=tau2
  0 -> C() k2 * delay(B_obs, tau1)
end reaction rules
end model
"""
    ode = _load(bngl).simulate(
        method="ode", t_end=1.5, n_steps=5, rtol=1e-9, atol=1e-12
    )
    n_runs = 160
    b_samples = []
    c_samples = []
    for i in range(n_runs):
        res = _load(bngl).simulate(method=method, t_end=1.5, n_steps=5, seed=9000 + i)
        # B == 0 for t < 0.3, C == 0 for t < 0.3 + 0.4 = 0.7 (t=0.0, 0.3, 0.6)
        assert res.observables["C_obs"][0] == 0.0
        assert res.observables["C_obs"][1] == 0.0
        assert res.observables["C_obs"][2] == 0.0
        b_samples.append(res.observables["B_obs"])
        c_samples.append(res.observables["C_obs"])

    np.testing.assert_allclose(
        np.mean(b_samples, axis=0), ode.observables["B_obs"], atol=3.0, rtol=0.07
    )
    np.testing.assert_allclose(
        np.mean(c_samples, axis=0), ode.observables["C_obs"], atol=3.0, rtol=0.08
    )


# =============================================================================
# Phase 4: Adversarial Stress Tests (Network-Free, Edge Cases, & Invariants)
# =============================================================================


@pytest.mark.parametrize("method", BACKENDS)
def test_adversarial_zero_propensity_revival_by_completion_and_knot(
    method: str,
) -> None:
    """System hits a_tot == 0 twice and must be woken by both completion and delay knot.

    Timeline for A(0)=1, B(0)=0, C(0)=0:
      - t ~ 0.001: A() -> B() initiates (rate 1000, delay=0.2), sequestering A => a_tot == 0!
      - t ~ 0.201: Completion wakes system, B becomes 1, but delay(B_obs, 0.3) == 0 => a_tot == 0!
      - t ~ 0.501: Delay knot wakes system from a_tot == 0, turning rate to 100 => C grows rapidly!
    """
    bngl = """
begin model
begin parameters
  k_fast 1000.0
  k_c 100.0
  tau_rule 0.2
  tau_expr 0.3
end parameters
begin molecule types
  A()
  B()
  C()
end molecule types
begin seed species
  A() 1
  B() 0
  C() 0
end seed species
begin observables
  Molecules A_obs A()
  Molecules B_obs B()
  Molecules C_obs C()
end observables
begin reaction rules
  A() -> B() k_fast delay=tau_rule
  0 -> C() k_c * delay(B_obs, tau_expr)
end reaction rules
end model
"""
    res = _load(bngl).simulate(
        method=method,
        sample_times=[0.0, 0.1, 0.3, 0.45, 1.0],
        t_end=1.0,
        seed=1234,
    )
    # At t=0.1: A sequestered, B=0, C=0
    assert res.observables["A_obs"][1] == 0.0
    assert res.observables["B_obs"][1] == 0.0
    assert res.observables["C_obs"][1] == 0.0
    # At t=0.3 and t=0.45: B completed (B=1), but knot hasn't arrived yet (C=0)
    assert res.observables["B_obs"][2] == 1.0
    assert res.observables["C_obs"][2] == 0.0
    assert res.observables["C_obs"][3] == 0.0
    # At t=1.0: knot fired at ~0.501, C ~ Poisson(100 * 0.5 = 50)
    assert res.observables["C_obs"][4] > 20.0


@pytest.mark.parametrize("method", BACKENDS)
def test_adversarial_competing_reaction_blocked_while_complex_sequestered(
    method: str,
) -> None:
    """Competing immediate reaction on bystander C cannot fire while A.C is sequestered,
    and MUST fire once A.C unsequesters at t + tau."""
    bngl = """
begin model
begin parameters
  k_delay 1000.0
  k_comp 50.0
  tau 1.0
end parameters
begin molecule types
  A(b, s~0~1)
  C(b, tag~0~1)
end molecule types
begin seed species
  A(b!1, s~0).C(b!1, tag~0) 10
end seed species
begin observables
  Molecules A0 A(s~0)
  Molecules C0 C(tag~0)
  Molecules C1 C(tag~1)
  Molecules FinalComplex A(b!1, s~1).C(b!1, tag~1)
end observables
begin reaction rules
  A(s~0) -> A(s~1) k_delay delay=tau
  C(tag~0) -> C(tag~1) k_comp
end reaction rules
end model
"""
    res = _load(bngl).simulate(
        method=method,
        sample_times=[0.0, 0.5, 1.5],
        t_end=1.5,
        seed=42,
    )
    # At t=0.5: all 10 complexes are sequestered in flight -> invisible to observables & Rule 2
    assert res.observables["A0"][1] == 0.0
    assert res.observables["C0"][1] == 0.0
    assert res.observables["C1"][1] == 0.0
    # At t=1.5: all 10 complexes unsequestered around t~1.0 and Rule 2 (rate 50) converted C(tag~0)->C(tag~1)
    assert res.observables["FinalComplex"][2] == 10.0
    assert res.observables["C1"][2] == 10.0


@pytest.mark.parametrize("method", BACKENDS)
def test_adversarial_network_free_polymerization_with_delay(method: str) -> None:
    """True unbounded polymerization chain growth M(l,r) + M(l,r) -> M(l,r!1).M(l!1,r) delay=tau."""
    bngl = """
begin model
begin parameters
  k_poly 0.05
  tau 0.5
end parameters
begin molecule types
  M(l, r)
end molecule types
begin seed species
  M(l, r) 25
end seed species
begin observables
  Molecules M_tot M()
  Molecules Bonds M(r!1).M(l!1)
end observables
begin reaction rules
  M(r) + M(l) -> M(r!1).M(l!1) k_poly delay=tau
end reaction rules
end model
"""
    res = _load(bngl).simulate(
        method=method,
        sample_times=[0.0, 0.25, 0.49, 1.5],
        t_end=1.5,
        seed=314,
    )
    # No bonds can appear before t = tau = 0.5
    assert res.observables["Bonds"][0] == 0.0
    assert res.observables["Bonds"][1] == 0.0
    assert res.observables["Bonds"][2] == 0.0
    # Mass conservation: M_tot never exceeds 25 (in-flight complexes are sequestered)
    assert np.all(res.observables["M_tot"] <= 25.0)
    # By t=1.5, multiple bonds have completed
    assert res.observables["Bonds"][3] > 0.0


@pytest.mark.parametrize("method", BACKENDS)
def test_adversarial_nonconsuming_catalyst_deleted_while_product_in_flight(
    method: str,
) -> None:
    """NonConsuming synthesis A -> A + B delay=0.5 completes safely even after all A are deleted."""
    bngl = """
begin model
begin parameters
  k_synth 50.0
  k_deg 100.0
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
begin reaction rules
  A() -> A() + B() k_synth delay=tau NonConsuming
  A() -> 0 k_deg
end reaction rules
end model
"""
    res = _load(bngl).simulate(
        method=method,
        sample_times=[0.0, 0.2, 0.45, 1.0],
        t_end=1.0,
        seed=555,
    )
    # All A are dead by t=0.2, yet B==0 before t=0.5 and B>0 after t=0.5 with zero crash
    assert res.observables["A_obs"][1] == 0.0
    assert res.observables["B_obs"][1] == 0.0
    assert res.observables["B_obs"][2] == 0.0
    assert res.observables["B_obs"][3] > 0.0


@pytest.mark.parametrize("method", BACKENDS)
def test_adversarial_delayed_bond_dissociation_splits_complex(method: str) -> None:
    """Consuming delayed dissociation A(b!1).B(b!1) -> A(b) + B(b) delay=tau splits 1 complex into 2."""
    bngl = """
begin model
begin parameters
  k_off 100.0
  tau 0.5
end parameters
begin molecule types
  A(b)
  B(b)
end molecule types
begin seed species
  A(b!1).B(b!1) 15
end seed species
begin observables
  Species AB_sp A(b!1).B(b!1)
  Molecules A_free A(b)
  Molecules B_free B(b)
end observables
begin reaction rules
  A(b!1).B(b!1) -> A(b) + B(b) k_off delay=tau
end reaction rules
end model
"""
    res = _load(bngl).simulate(
        method=method,
        sample_times=[0.0, 0.25, 1.0],
        t_end=1.0,
        seed=88,
    )
    assert res.observables["AB_sp"][0] == 15.0
    # At t=0.25: all 15 dimers are sequestered -> AB_sp=0, A_free=0, B_free=0
    assert res.observables["AB_sp"][1] == 0.0
    assert res.observables["A_free"][1] == 0.0
    assert res.observables["B_free"][1] == 0.0
    # At t=1.0: all 15 dissociated into 15 free A and 15 free B
    assert res.observables["AB_sp"][2] == 0.0
    assert res.observables["A_free"][2] == 15.0
    assert res.observables["B_free"][2] == 15.0


@pytest.mark.parametrize("method", BACKENDS)
def test_adversarial_out_of_order_multi_rule_completion_queue(method: str) -> None:
    """Two delayed rules with tau_1=0.8 and tau_2=0.2 complete in strict min-heap order."""
    bngl = """
begin model
begin parameters
  k 1000.0
  tau1 0.8
  tau2 0.2
end parameters
begin molecule types
  A()
  B()
  C()
  D()
end molecule types
begin seed species
  A() 15
  C() 15
end seed species
begin observables
  Molecules B_obs B()
  Molecules D_obs D()
end observables
begin reaction rules
  A() -> B() k delay=tau1
  C() -> D() k delay=tau2
end reaction rules
end model
"""
    res = _load(bngl).simulate(
        method=method,
        sample_times=[0.0, 0.1, 0.5, 1.2],
        t_end=1.2,
        seed=101,
    )
    assert res.observables["B_obs"][1] == 0.0
    assert res.observables["D_obs"][1] == 0.0
    # At t=0.5: D has completed (tau2=0.2), B has NOT (tau1=0.8)
    assert res.observables["D_obs"][2] == 15.0
    assert res.observables["B_obs"][2] == 0.0
    # At t=1.2: both completed
    assert res.observables["D_obs"][3] == 15.0
    assert res.observables["B_obs"][3] == 15.0


@pytest.mark.parametrize("method", BACKENDS)
def test_adversarial_non_delay_param_change_on_continuation_allowed(
    method: str,
) -> None:
    """Changing a rate constant k (not tau) across continue_simulation=True succeeds
    and preserves in-flight completions."""
    bngl = """
begin model
begin parameters
  tau 1.0
  k 1000.0
end parameters
begin molecule types
  A()
  B()
end molecule types
begin seed species
  A() 5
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
    m = _load(bngl)
    leg1 = m.simulate(method=method, t_end=0.5, n_steps=2, seed=21)
    assert leg1.observables["A_obs"][-1] == 0.0
    assert leg1.observables["B_obs"][-1] == 0.0
    m.set_parameter("k", 2000.0)
    leg2 = m.simulate(
        method=method,
        t_start=0.5,
        t_end=1.5,
        n_steps=4,
        seed=21,
        continue_simulation=True,
    )
    assert leg2.observables["B_obs"][-1] == 5.0


@pytest.mark.parametrize("method", BACKENDS)
def test_adversarial_delete_molecules_partial_degradation_sequesters_survivor(
    method: str,
) -> None:
    """A() -> 0 k delay=tau DeleteMolecules on A(b!1).C(b!1) must sequester A.C until t+tau,
    NOT release free C(b) before t+tau!"""
    bngl = """
begin model
begin parameters
  k 1000.0
  tau 0.5
end parameters
begin molecule types
  A(b)
  C(b)
end molecule types
begin seed species
  A(b!1).C(b!1) 10
end seed species
begin observables
  Molecules A_obs A()
  Molecules C_free C(b)
  Molecules C_tot C()
end observables
begin reaction rules
  A() -> 0 k delay=tau DeleteMolecules
end reaction rules
end model
"""
    res = _load(bngl).simulate(
        method=method,
        sample_times=[0.0, 0.25, 1.0],
        t_end=1.0,
        seed=73,
    )
    # At t=0.25 (< tau): A.C is sequestered in flight -> free C(b) MUST be 0!
    assert res.observables["A_obs"][1] == 0.0
    assert res.observables["C_free"][1] == 0.0
    assert res.observables["C_tot"][1] == 0.0
    # At t=1.0 (> tau): A is deleted, all 10 free C(b) are released!
    assert res.observables["A_obs"][2] == 0.0
    assert res.observables["C_free"][2] == 10.0
    assert res.observables["C_tot"][2] == 10.0


@pytest.mark.parametrize("method", BACKENDS)
def test_adversarial_homodimerization_symmetry_with_delay(method: str) -> None:
    """Homodimerization A(b) + A(b) -> A(b!1).A(b!1) k delay=tau matches native delayed SSA."""
    bngl = """
begin model
begin parameters
  k 0.05
  tau 0.4
end parameters
begin molecule types
  A(b)
end molecule types
begin seed species
  A(b) 40
end seed species
begin observables
  Molecules A_free A(b)
  Species AA_dimer A(b!1).A(b!1)
end observables
begin reaction rules
  A(b) + A(b) -> A(b!1).A(b!1) k delay=tau
end reaction rules
end model
"""
    ssa_dimers = [
        _load(bngl)
        .simulate(method="ssa", t_end=1.2, n_steps=6, seed=8100 + i)
        .observables["AA_dimer"]
        for i in range(120)
    ]
    nf_dimers = []
    for i in range(120):
        res = _load(bngl).simulate(method=method, t_end=1.2, n_steps=6, seed=8500 + i)
        # Zero dimers before tau=0.4 (t=0.0, 0.2)
        assert res.observables["AA_dimer"][0] == 0.0
        assert res.observables["AA_dimer"][1] == 0.0
        nf_dimers.append(res.observables["AA_dimer"])
    np.testing.assert_allclose(
        np.mean(nf_dimers, axis=0), np.mean(ssa_dimers, axis=0), atol=1.8, rtol=0.10
    )


@pytest.mark.parametrize("method", BACKENDS)
def test_adversarial_large_time_origin_precision(method: str) -> None:
    """Large clock origin t_start=1e5 with small lag tau=0.25 preserves exact delay horizon."""
    bngl = """
begin model
begin parameters
  k 1000.0
  tau 0.25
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
begin reaction rules
  A() -> B() k delay=tau
end reaction rules
end model
"""
    t0 = 1e5
    res = _load(bngl).simulate(
        method=method,
        t_start=t0,
        t_end=t0 + 1.0,
        sample_times=[t0, t0 + 0.1, t0 + 0.5, t0 + 1.0],
        seed=404,
    )
    assert res.observables["A_obs"][1] == 0.0
    assert res.observables["B_obs"][1] == 0.0
    assert res.observables["B_obs"][2] == 10.0
    assert res.observables["B_obs"][3] == 10.0


@pytest.mark.parametrize("method", BACKENDS)
def test_delayed_rule_fixed_seed_species_replenished_on_initiation(
    method: str,
) -> None:
    """$A() -> B() k delay=tau replenishes fixed species $A on initiation rather than stalling."""
    bngl = """
begin model
begin parameters
  k 20.0
  tau 0.5
end parameters
begin molecule types
  A()
  B()
end molecule types
begin seed species
  $A() 1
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
    res = _load(bngl).simulate(method=method, t_end=2.0, n_steps=4, seed=101)
    assert np.all(res.observables["A_obs"] == 1.0)
    assert res.observables["B_obs"][0] == 0.0
    assert res.observables["B_obs"][-1] > 5.0


# panelCap == inf piecewise-constant tfun segments are specific to NFcore's
# time-table scheduler (NFnext does not support tfun).
@pytest.mark.parametrize("method", ("nfcore",))
def test_delayed_rule_with_piecewise_constant_tfun_completes(
    method: str, tmp_path
) -> None:
    """Delayed reaction completions fire cleanly during panelCap == inf piecewise-constant tfun segments."""
    tbl = tmp_path / "const_drive.tfun"
    tbl.write_text("# t v\n0.0 1.0\n5.0 1.0\n", encoding="utf-8")
    bngl = f"""
begin model
begin parameters
  k 100.0
  tau 0.4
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
  drive() = k * tfun("{tbl.as_posix()}", time, method=>"step")
end functions
begin reaction rules
  A() -> B() drive() delay=tau
end reaction rules
end model
"""
    model_file = tmp_path / "delayed_step_tfun.bngl"
    model_file.write_text(bngl, encoding="utf-8")
    res = bionetgen.load(str(model_file)).simulate(
        method=method, t_end=2.0, n_steps=4, seed=202
    )
    assert res.observables["A_obs"][-1] == 0.0
    assert res.observables["B_obs"][-1] == 10.0


@pytest.mark.parametrize("method", BACKENDS)
def test_delayed_rule_involving_population_species_fails_closed(method: str) -> None:
    """Delayed reaction rules involving population species fail closed."""
    bngl = """
begin model
begin parameters
  k 2.0
  tau 0.5
end parameters
begin molecule types
  A()
  B()
end molecule types
begin population types
  P()
end population types
begin seed species
  A() 10
  B() 0
  P() 10
end seed species
begin observables
  Molecules P_obs P()
  Molecules B_obs B()
end observables
begin population maps
  A() -> P() k
end population maps
begin reaction rules
  P() -> B() k delay=tau
end reaction rules
end model
"""
    with pytest.raises(RuntimeError, match="population"):
        _load(bngl).simulate(method=method, t_end=1.0, n_steps=2, seed=303)


def test_adversarial_nf_alias_matches_nfnext_identically() -> None:
    """method='nf' defaults to nfnext and produces bit-identical delayed trajectories."""
    r_nf = _load(EXPR_DELAY_LINEAR).simulate(method="nf", t_end=2.0, n_steps=4, seed=42)
    r_nfnext = _load(EXPR_DELAY_LINEAR).simulate(
        method="nfnext", t_end=2.0, n_steps=4, seed=42
    )
    np.testing.assert_array_equal(
        r_nf.observables["A_obs"], r_nfnext.observables["A_obs"]
    )
    np.testing.assert_array_equal(
        r_nf.observables["B_obs"], r_nfnext.observables["B_obs"]
    )


@pytest.mark.parametrize("method", BACKENDS)
def test_continuation_rejects_tau_changed_to_zero(method: str) -> None:
    """Changing tau from >0 to 0 on continue_simulation=True must fail closed."""
    bngl = """
begin model
begin parameters
  k 20.0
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
begin reaction rules
  A() -> B() k delay=tau
end reaction rules
end model
"""
    m = _load(bngl)
    m.simulate(method=method, t_end=0.2, n_steps=2, seed=501)
    m.set_parameter("tau", 0.0)
    with pytest.raises(RuntimeError):
        m.simulate(
            method=method,
            t_start=0.2,
            t_end=1.0,
            n_steps=2,
            seed=502,
            continue_simulation=True,
        )


@pytest.mark.parametrize("method", BACKENDS)
def test_delayed_complex_transport_moves_bound_bystander(method: str) -> None:
    """Delayed MoveConnected transport moves bound bystanders into the target compartment."""
    bngl = """
begin model
begin parameters
  k 100.0
  tau 0.3
end parameters
begin compartments
  C1 3 1.0
  C2 3 1.0
end compartments
begin molecule types
  A(b)
  B(a)
end molecule types
begin seed species
  @C1:A(b!1).B(a!1) 10
end seed species
begin observables
  Molecules B_C1 @C1:B()
  Molecules B_C2 @C2:B()
end observables
begin reaction rules
  @C1:A() -> @C2:A() k MoveConnected delay=tau
end reaction rules
end model
"""
    res = _load(bngl).simulate(method=method, t_end=1.5, n_steps=5, seed=601)
    assert res.observables["B_C1"][-1] == 0.0
    assert res.observables["B_C2"][-1] == 10.0


# Direct `population maps` execution is supported by NFnext (NFcore requires
# `generate_hybrid_model` first and rejects raw population maps).
@pytest.mark.parametrize("method", ("nfnext",))
def test_expression_delay_tracks_population_rule_updates(method: str) -> None:
    """delay(PopObs, tau) observes state changes produced by hybrid population rules."""
    bngl = """
begin model
begin parameters
  k_deg 50.0
  k_prod 40.0
  tau 0.4
end parameters
begin molecule types
  A()
  B()
end molecule types
begin population types
  P()
end population types
begin seed species
  A() 0
  B() 0
  P() 20
end seed species
begin observables
  Molecules P_obs P()
  Molecules B_obs B()
end observables
begin population maps
  A() -> P() k_deg
end population maps
begin reaction rules
  P() -> 0 k_deg
  0 -> B() k_prod * delay(if(P_obs < 1, 1, 0), tau)
end reaction rules
end model
"""
    res = _load(bngl).simulate(method=method, t_end=2.0, n_steps=4, seed=701)
    assert res.observables["P_obs"][-1] == 0.0
    assert res.observables["B_obs"][-1] > 0.0

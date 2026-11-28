"""Loop 3 regression tests for PLA, PSA, BatchSSA, and Metal/CUDA GPU backends.

Covers confirmed Loop 3 audit findings:
  - L3-05-01: PLA Anderson postleap bridge preserves unused remainders (unbiased mean & var)
  - L3-05-02: PSA 3-arg MM(Vmax, Km, S) checks reactant availability (exact mass conservation)
  - L3-05-03: GPU BatchSSA detects int32 overflow near INT32_MAX instead of wrapping negative
  - L3-05-04 / L3-01-09: PSA TotalRate omits 1/V compartment conversion (parity with ODE/SSA)
  - L3-05-05: GPU BatchSSA detects compile-time & runtime 2^24 crossings in functional rates
  - L3-05-06: BatchSSA CPU & GPU preserve full float64 precision on observable means/stds > 2^24
  - L3-05-07: PLA mixed ES + Poisson steps include esRxn in postleap check & preserve wait time
  - L3-05-08: PLA Deterministic regime uses continuous real firings (no rounding / Poisson drift)
  - L3-05-09: GPU BatchSSA clamps negative functional rates to 0.0 and rejects n_steps=0
  - L3-05-10 / L3-01-02: PSA 3-reactant MM(kcat, Km) sums Et = sum(reactants[1:]) (ODE/SSA parity)
  - L3-01-01: PLA & PSA do not shadow user-declared parameter or observable named `t`
"""

from __future__ import annotations

import math

import numpy as np
import pytest

from bionetgen import _bionetgen_cpp as cpp


def _usable_gpu_backend() -> str | None:
    backend = cpp.default_gpu_backend()
    return backend if backend in {"metal", "cuda"} else None


def _parse_and_gen(bngl: str):
    model = cpp.parse_string(bngl)
    net = cpp.generate_network(model)
    return model, net


def test_l3_05_01_pla_anderson_postleap_bridge_unbiased_poisson_and_langevin() -> None:
    """L3-05-01: PLA pre-eps/post-eps rollbacks preserve bridge remainders without bias."""
    # 1) Pure Poisson birth 0 -> A (k=100, A0=100, t=1.0): exact mean=200, var=100.
    birth_bngl = """begin model
begin parameters
  k 100
end parameters
begin molecule types
  A()
end molecule types
begin seed species
  A() 100
end seed species
begin observables
  Molecules A_tot A()
end observables
begin reaction rules
  0 -> A() k
end reaction rules
end model
"""
    model, net = _parse_and_gen(birth_bngl)
    n_traj = 400
    for cfg in (
        "fEuler|pre-eps:sb|eps=0.02,apx1=1,gg1=100",
        "fEuler|post-eps:sb|eps=0.02,apx1=1,gg1=100,p=0.5,q=1.5,w=0.75",
    ):
        vals = np.array(
            [
                float(
                    cpp.simulate_pla(
                        model, net, t_end=1.0, n_steps=5, config_str=cfg, seed=1000 + i
                    )["observables"]["A_tot"][-1]
                )
                for i in range(n_traj)
            ]
        )
        mean = float(np.mean(vals))
        var = float(np.var(vals, ddof=1))
        z = (mean - 200.0) / math.sqrt(100.0 / n_traj)
        assert abs(z) < 4.0, f"{cfg}: mean={mean:.2f} (exact 200.0, z={z:+.2f})"
        assert (
            72.0 < var < 132.0
        ), f"{cfg}: variance collapsed/inflated var={var:.2f} (exact 100.0)"

    # 2) Pure decay A -> B (k=1.0, A0=100, t=1.0): exact Binomial(100, e^-1).
    decay_bngl = """begin model
begin molecule types
  A()
  B()
end molecule types
begin seed species
  A() 100
  B() 0
end seed species
begin observables
  Molecules A_tot A()
  Molecules B_tot B()
end observables
begin reaction rules
  A() -> B() 1.0
end reaction rules
end model
"""
    m_dec, n_dec = _parse_and_gen(decay_bngl)
    p = math.exp(-1.0)
    exact_mean = 100.0 * p
    exact_var = 100.0 * p * (1.0 - p)
    for cfg in (
        "fEuler|pre-eps:sb|eps=0.03,apx1=1,gg1=100",
        "fEuler|post-eps:sb|eps=0.03,apx1=1,gg1=100",
    ):
        a_vals = []
        for i in range(n_traj):
            res = cpp.simulate_pla(
                m_dec, n_dec, t_end=1.0, n_steps=5, config_str=cfg, seed=2000 + i
            )
            a_end = float(res["observables"]["A_tot"][-1])
            b_end = float(res["observables"]["B_tot"][-1])
            assert abs((a_end + b_end) - 100.0) < 1e-9
            a_vals.append(a_end)
        mean = float(np.mean(a_vals))
        var = float(np.var(a_vals, ddof=1))
        z = (mean - exact_mean) / math.sqrt(exact_var / n_traj)
        assert (
            abs(z) < 4.0
        ), f"{cfg}: decay mean={mean:.3f} (exact {exact_mean:.3f}, z={z:+.2f})"
        assert 15.0 < var < 33.0, f"{cfg}: decay var={var:.3f} (exact {exact_var:.3f})"

    # 3) Pure Langevin birth 0 -> A (k=10000, A0=10000, t=1.0): exact mean=20000, var=10000.
    lang_bngl = """begin model
begin molecule types
  A()
end molecule types
begin seed species
  A() 10000
end seed species
begin observables
  Molecules A_tot A()
end observables
begin reaction rules
  0 -> A() 10000
end reaction rules
end model
"""
    m_l, n_l = _parse_and_gen(lang_bngl)
    for cfg in ("fEuler|pre-eps:sb|eps=0.03", "fEuler|post-eps:sb|eps=0.03"):
        vals = np.array(
            [
                float(
                    cpp.simulate_pla(
                        m_l, n_l, t_end=1.0, n_steps=2, config_str=cfg, seed=3000 + i
                    )["observables"]["A_tot"][-1]
                )
                for i in range(n_traj)
            ]
        )
        mean = float(np.mean(vals))
        var = float(np.var(vals, ddof=1))
        z = (mean - 20000.0) / math.sqrt(10000.0 / n_traj)
        assert (
            abs(z) < 4.0
        ), f"Langevin {cfg}: mean={mean:.2f} (exact 20000, z={z:+.2f})"
        assert 7200.0 < var < 13200.0, f"Langevin {cfg}: var={var:.1f} (exact 10000)"


def test_l3_05_07_pla_mixed_es_poisson_competing_reactant_unbiased() -> None:
    """L3-05-07: Mixed ES + Poisson competing for shared A does not drop slow ES channel."""
    bngl = """begin model
begin parameters
  k1 20.0
  k2 0.2
end parameters
begin molecule types
  A()
  B()
  C()
end molecule types
begin seed species
  A() 50
  B() 0
  C() 0
end seed species
begin observables
  Molecules A_tot A()
  Molecules B_tot B()
  Molecules C_tot C()
end observables
begin reaction rules
  A() -> B() k1
  A() -> C() k2
end reaction rules
end model
"""
    model, net = _parse_and_gen(bngl)
    p_c = 0.2 / 20.2
    exact_mean = 50.0 * p_c
    exact_var = 50.0 * p_c * (1.0 - p_c)
    n_traj = 600

    for cfg in (
        "fEuler|pre-neg:sb|eps=0.2,apx1=3,gg1=100",
        "fEuler|post-neg:sb|eps=0.2,apx1=3,gg1=100",
        "fEuler|pre-eps:sb|eps=0.2,apx1=3,gg1=100",
        "fEuler|post-eps:sb|eps=0.2,apx1=3,gg1=100",
    ):
        c_vals = []
        for i in range(n_traj):
            res = cpp.simulate_pla(
                model, net, t_end=1.0, n_steps=4, config_str=cfg, seed=4000 + i
            )
            a_end = float(res["observables"]["A_tot"][-1])
            b_end = float(res["observables"]["B_tot"][-1])
            c_end = float(res["observables"]["C_tot"][-1])
            assert abs((a_end + b_end + c_end) - 50.0) < 1e-9
            c_vals.append(c_end)
        mean = float(np.mean(c_vals))
        z = (mean - exact_mean) / math.sqrt(exact_var / n_traj)
        assert (
            abs(z) < 4.0
        ), f"{cfg}: C_mean={mean:.4f} vs exact {exact_mean:.4f} (z={z:+.2f})"


def test_l3_05_08_pla_deterministic_regime_continuous_no_rounding_or_poisson() -> None:
    """L3-05-08: PLA Deterministic regime uses exact real firings (mean), zero variance."""
    birth_bngl = """begin model
begin molecule types
  A()
end molecule types
begin seed species
  A() 100
end seed species
begin observables
  Molecules A_tot A()
end observables
begin reaction rules
  0 -> A() 100
end reaction rules
end model
"""
    model, net = _parse_and_gen(birth_bngl)
    for tau in (0.0149, 0.0049):
        cfg = f"fEuler|fixed:sb|tau={tau},apx1=0,gg1=0"
        vals = [
            float(
                cpp.simulate_pla(
                    model, net, t_end=1.0, n_steps=5, config_str=cfg, seed=500 + s
                )["observables"]["A_tot"][-1]
            )
            for s in range(10)
        ]
        assert np.allclose(vals, 200.0, atol=1e-9), f"tau={tau}: got {vals}"
        assert float(np.var(vals)) == pytest.approx(0.0, abs=1e-18)


def test_l3_05_02_psa_3arg_mm_conserves_mass() -> None:
    """L3-05-02: PSA 3-arg MM(Vmax, Km, S) stops firing when reactant reaches 0."""
    bngl = """begin model
begin parameters
  Vmax 50.0
  Km 5.0
  S_ext 10.0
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
  Molecules A_tot A()
  Molecules B_tot B()
end observables
begin reaction rules
  A() -> B() MM(Vmax, Km, S_ext)
end reaction rules
end model
"""
    model, net = _parse_and_gen(bngl)
    for poplevel in (0.0, 5.0):
        res = cpp.simulate_psa(
            model, net, t_end=2.0, n_steps=10, poplevel=poplevel, seed=42
        )
        a_arr = np.asarray(res["observables"]["A_tot"], dtype=float)
        b_arr = np.asarray(res["observables"]["B_tot"], dtype=float)
        np.testing.assert_allclose(a_arr + b_arr, 10.0, atol=1e-9)
        assert a_arr[-1] == pytest.approx(0.0, abs=1e-9)
        assert b_arr[-1] == pytest.approx(10.0, abs=1e-9)


def test_l3_05_04_psa_totalrate_compartment_parity_with_ode_and_ssa() -> None:
    """L3-05-04 / L3-01-09: PSA TotalRate omits 1/V scaling, matching ODE and Direct SSA."""
    elem_bngl = """begin model
begin parameters
  k 0.01
end parameters
begin compartments
  c 3 10
end compartments
begin molecule types
  A()
  B()
  C()
end molecule types
begin seed species
  A()@c 50
  B()@c 50
  C()@c 0
end seed species
begin observables
  Molecules C_tot C()
end observables
begin reaction rules
  A()@c + B()@c -> C()@c k TotalRate
end reaction rules
end model
"""
    model, net = _parse_and_gen(elem_bngl)
    ode_c = float(
        cpp.simulate_ode(model, net, t_end=1.0, n_steps=10)["observables"]["C_tot"][-1]
    )
    ssa_c = float(
        np.mean(
            [
                cpp.simulate_ssa(model, net, t_end=1.0, n_steps=10, seed=100 + i)[
                    "observables"
                ]["C_tot"][-1]
                for i in range(150)
            ]
        )
    )
    for poplevel in (0.0, 10.0):
        psa_c = float(
            np.mean(
                [
                    cpp.simulate_psa(
                        model,
                        net,
                        t_end=1.0,
                        n_steps=10,
                        poplevel=poplevel,
                        seed=100 + i,
                    )["observables"]["C_tot"][-1]
                    for i in range(150)
                ]
            )
        )
        assert (
            abs(psa_c - ode_c) < 1.5
        ), f"poplevel={poplevel}: PSA={psa_c:.3f} vs ODE={ode_c:.3f}"
        assert (
            abs(psa_c - ssa_c) < 1.5
        ), f"poplevel={poplevel}: PSA={psa_c:.3f} vs SSA={ssa_c:.3f}"

    sat_bngl = elem_bngl.replace("k 0.01", "k 20.0\n  K 10.0").replace(
        "k TotalRate", "Sat(k, K) TotalRate"
    )
    ms, ns = _parse_and_gen(sat_bngl)
    ode_s = float(
        cpp.simulate_ode(ms, ns, t_end=1.0, n_steps=10)["observables"]["C_tot"][-1]
    )
    psa_s = float(
        np.mean(
            [
                cpp.simulate_psa(
                    ms, ns, t_end=1.0, n_steps=10, poplevel=0.0, seed=200 + i
                )["observables"]["C_tot"][-1]
                for i in range(150)
            ]
        )
    )
    assert (
        abs(psa_s - ode_s) < 1.5
    ), f"Sat TotalRate: PSA={psa_s:.3f} vs ODE={ode_s:.3f}"


def test_l3_05_10_psa_3reactant_mm_sums_enzymes_matching_ode_and_ssa() -> None:
    """L3-05-10 / L3-01-02: PSA 3-reactant MM(kcat, Km) sums Et = E1 + E2, matching ODE/SSA."""
    bngl = """begin model
begin parameters
  kcat 0.05
  Km 20.0
end parameters
begin molecule types
  S()
  E1()
  E2()
  P()
end molecule types
begin seed species
  S() 200
  E1() 50
  E2() 40
  P() 0
end seed species
begin observables
  Molecules P_tot P()
end observables
begin reaction rules
  S() + E1() + E2() -> P() + E1() + E2() MM(kcat, Km)
end reaction rules
end model
"""
    model, net = _parse_and_gen(bngl)
    ode_p = float(
        cpp.simulate_ode(model, net, t_end=2.0, n_steps=10)["observables"]["P_tot"][-1]
    )
    ssa_p = float(
        np.mean(
            [
                cpp.simulate_ssa(model, net, t_end=2.0, n_steps=10, seed=300 + i)[
                    "observables"
                ]["P_tot"][-1]
                for i in range(150)
            ]
        )
    )
    for poplevel in (0.0, 10.0):
        psa_p = float(
            np.mean(
                [
                    cpp.simulate_psa(
                        model,
                        net,
                        t_end=2.0,
                        n_steps=10,
                        poplevel=poplevel,
                        seed=300 + i,
                    )["observables"]["P_tot"][-1]
                    for i in range(150)
                ]
            )
        )
        assert (
            abs(psa_p - ode_p) < 1.5
        ), f"poplevel={poplevel}: PSA={psa_p:.3f} vs ODE={ode_p:.3f}"
        assert (
            abs(psa_p - ssa_p) < 1.5
        ), f"poplevel={poplevel}: PSA={psa_p:.3f} vs SSA={ssa_p:.3f}"


def test_l3_01_01_pla_and_psa_do_not_shadow_user_symbol_t() -> None:
    """L3-01-01: User-declared parameter `t` and observable `t` work in PLA and PSA."""
    param_t_bngl = """begin model
begin parameters
  t 0.5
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
  Molecules B_tot B()
end observables
begin reaction rules
  A() -> B() t
end reaction rules
end model
"""
    m_p, n_p = _parse_and_gen(param_t_bngl)
    exact_b = 200.0 * (1.0 - math.exp(-0.5 * 2.0))
    psa_b = float(
        np.mean(
            [
                cpp.simulate_psa(
                    m_p, n_p, t_end=2.0, n_steps=5, poplevel=0.0, seed=10 + i
                )["observables"]["B_tot"][-1]
                for i in range(80)
            ]
        )
    )
    pla_b = float(
        np.mean(
            [
                cpp.simulate_pla(m_p, n_p, t_end=2.0, n_steps=5, seed=10 + i)[
                    "observables"
                ]["B_tot"][-1]
                for i in range(80)
            ]
        )
    )
    assert abs(psa_b - exact_b) < 6.0, f"PSA param t: {psa_b:.2f} vs {exact_b:.2f}"
    assert abs(pla_b - exact_b) < 6.0, f"PLA param t: {pla_b:.2f} vs {exact_b:.2f}"

    obs_t_bngl = """begin model
begin molecule types
  A()
  B()
end molecule types
begin seed species
  A() 200
  B() 0
end seed species
begin observables
  Molecules t A()
  Molecules B_tot B()
end observables
begin functions
  f_obs() = 0.002 * t
end functions
begin reaction rules
  A() -> B() f_obs()
end reaction rules
end model
"""
    m_o, n_o = _parse_and_gen(obs_t_bngl)
    ode_b = float(
        cpp.simulate_ode(m_o, n_o, t_end=2.0, n_steps=10)["observables"]["B_tot"][-1]
    )
    psa_ob = float(
        np.mean(
            [
                cpp.simulate_psa(
                    m_o, n_o, t_end=2.0, n_steps=5, poplevel=0.0, seed=50 + i
                )["observables"]["B_tot"][-1]
                for i in range(80)
            ]
        )
    )
    pla_ob = float(
        np.mean(
            [
                cpp.simulate_pla(m_o, n_o, t_end=2.0, n_steps=5, seed=50 + i)[
                    "observables"
                ]["B_tot"][-1]
                for i in range(80)
            ]
        )
    )
    assert abs(psa_ob - ode_b) < 6.0, f"PSA obs t: {psa_ob:.2f} vs {ode_b:.2f}"
    assert abs(pla_ob - ode_b) < 6.0, f"PLA obs t: {pla_ob:.2f} vs {ode_b:.2f}"


def test_l3_05_06_batch_ssa_cpu_and_gpu_float64_mass_conservation() -> None:
    """L3-05-06: BatchSSA CPU (single/multi-core) & GPU preserve float64 means/stds > 2^24."""
    bngl = """begin model
begin molecule types
  A()
  B()
end molecule types
begin seed species
  A() 100000000
  B() 0
end seed species
begin observables
  Molecules obsA A()
  Molecules obsB B()
end observables
begin reaction rules
  A() -> B() 3e-8
end reaction rules
end model
"""
    model, net = _parse_and_gen(bngl)

    for threads in (1, 2):
        cpu_res = cpp.simulate_batch_ssa_cpu(
            model,
            net,
            batch_size=200,
            t_end=1.0,
            n_steps=2,
            base_seed=42,
            threads=threads,
        )
        assert cpu_res["observable_means"]["obsA"].dtype == np.float64
        assert cpu_res["observable_stds"]["obsA"].dtype == np.float64
        total_mean = float(cpu_res["observable_means"]["obsA"][-1]) + float(
            cpu_res["observable_means"]["obsB"][-1]
        )
        assert abs(total_mean - 100_000_000.0) < 1e-6

    backend = _usable_gpu_backend()
    if backend is None:
        import bionetgen

        caps = bionetgen.gpu_backend_capabilities()
        assert all(not entry.get("available") for entry in caps)
        return

    gpu_res = cpp.simulate_batch_ssa_gpu(
        model, net, batch_size=200, t_end=1.0, n_steps=2, base_seed=42, backend=backend
    )
    assert gpu_res["observable_means"]["obsA"].dtype == np.float64
    assert gpu_res["observable_stds"]["obsA"].dtype == np.float64
    gpu_total = float(gpu_res["observable_means"]["obsA"][-1]) + float(
        gpu_res["observable_means"]["obsB"][-1]
    )
    assert abs(gpu_total - 100_000_000.0) < 1e-6


def test_l3_05_03_05_09_gpu_batch_ssa_overflow_precision_neg_rate_and_nsteps() -> None:
    """L3-05-03, L3-05-05, L3-05-09: int32 overflow, 2^24 runtime guard, negative rates, n_steps=0."""
    # Negative functional rate must clamp to 0.0 on CPU (and GPU when available)
    neg_bngl = """begin model
begin parameters
  k 1.0
end parameters
begin molecule types
  A()
  B()
  C()
end molecule types
begin seed species
  A() 10
  B() 0
  C() 0
end seed species
begin observables
  Molecules A_tot A()
  Molecules B_tot B()
  Molecules C_tot C()
end observables
begin functions
  f_neg() = k * (A_tot - 15)
end functions
begin reaction rules
  A() -> B() f_neg()
  A() -> C() 1.0
end reaction rules
end model
"""
    m_neg, n_neg = _parse_and_gen(neg_bngl)
    cpu_neg = cpp.simulate_batch_ssa_cpu(
        m_neg, n_neg, batch_size=200, t_end=1.0, n_steps=5, base_seed=42, threads=2
    )
    assert float(cpu_neg["observable_means"]["B_tot"][-1]) == 0.0
    assert (
        abs(
            float(cpu_neg["observable_means"]["C_tot"][-1])
            - 10.0 * (1.0 - math.exp(-1.0))
        )
        < 0.6
    )

    # CPU rejects n_steps=0 cleanly
    with pytest.raises(RuntimeError, match="n_steps must be positive"):
        cpp.simulate_batch_ssa_cpu(
            m_neg, n_neg, batch_size=8, t_end=1.0, n_steps=0, base_seed=42, threads=1
        )

    backend = _usable_gpu_backend()
    if backend is None:
        import bionetgen

        caps = bionetgen.gpu_backend_capabilities()
        assert all(not entry.get("available") for entry in caps)
        return

    # L3-05-09a: GPU clamps negative functional rate to 0.0 matching CPU
    gpu_neg = cpp.simulate_batch_ssa_gpu(
        m_neg,
        n_neg,
        batch_size=200,
        t_end=1.0,
        n_steps=5,
        base_seed=42,
        backend=backend,
    )
    assert float(gpu_neg["observable_means"]["B_tot"][-1]) == 0.0
    assert (
        abs(
            float(gpu_neg["observable_means"]["C_tot"][-1])
            - 10.0 * (1.0 - math.exp(-1.0))
        )
        < 0.6
    )

    # L3-05-09b: GPU rejects n_steps=0 consistently with CPU
    with pytest.raises(RuntimeError, match="n_steps must be positive"):
        cpp.simulate_batch_ssa_gpu(
            m_neg,
            n_neg,
            batch_size=8,
            t_end=1.0,
            n_steps=0,
            base_seed=42,
            backend=backend,
        )

    # L3-05-03: GPU detects int32 overflow near INT32_MAX instead of wrapping negative
    ovf_bngl = """begin model
begin molecule types
  A()
end molecule types
begin seed species
  A() 2147483640
end seed species
begin observables
  Molecules A_tot A()
end observables
begin reaction rules
  0 -> A() 50.0
end reaction rules
end model
"""
    m_ovf, n_ovf = _parse_and_gen(ovf_bngl)
    with pytest.raises(RuntimeError, match="int32|overflow"):
        cpp.simulate_batch_ssa_gpu(
            m_ovf,
            n_ovf,
            batch_size=32,
            t_end=1.0,
            n_steps=5,
            base_seed=42,
            backend=backend,
        )

    # L3-05-05a: Compile-time non-exact integer constant > 2^24 in functional VM fails closed
    const_2p24_bngl = """begin model
begin molecule types
  A()
  B()
end molecule types
begin seed species
  A() 16777216
  B() 0
end seed species
begin observables
  Molecules obsA A()
  Molecules obsB B()
end observables
begin functions
  f_step() = if(obsA == 16777217, 100.0, 0.0)
end functions
begin reaction rules
  0 -> A() 1.0
  0 -> B() f_step()
end reaction rules
end model
"""
    m_c24, n_c24 = _parse_and_gen(const_2p24_bngl)
    with pytest.raises(RuntimeError, match="2\\^24|CPU"):
        cpp.simulate_batch_ssa_gpu(
            m_c24,
            n_c24,
            batch_size=32,
            t_end=2.0,
            n_steps=5,
            base_seed=42,
            backend=backend,
        )

    # L3-05-05b: Runtime crossing of 2^24 (all constants & initial counts exact in float32)
    runtime_2p24_bngl = """begin model
begin molecule types
  A()
  B()
end molecule types
begin seed species
  A() 16777216
  B() 0
end seed species
begin observables
  Molecules obsA A()
  Molecules obsB B()
end observables
begin functions
  f_step() = if(obsA > 16777216, 100.0, 0.0)
end functions
begin reaction rules
  0 -> A() 5.0
  0 -> B() f_step()
end reaction rules
end model
"""
    m_r24, n_r24 = _parse_and_gen(runtime_2p24_bngl)
    with pytest.raises(RuntimeError, match="2\\^24|CPU"):
        cpp.simulate_batch_ssa_gpu(
            m_r24,
            n_r24,
            batch_size=32,
            t_end=2.0,
            n_steps=5,
            base_seed=42,
            backend=backend,
        )

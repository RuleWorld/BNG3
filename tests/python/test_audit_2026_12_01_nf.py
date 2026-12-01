"""Regression tests for 2026-12-01 adversarial sweep Domain 5 (NF-1 through NF-10)."""

from __future__ import annotations

import math

import numpy as np
import pytest

from bionetgen import _bionetgen_cpp as cpp


def _ode_final(bngl: str, obs: str, t_end: float) -> float:
    model = cpp.parse_string(bngl)
    net = cpp.generate_network(model)
    res = cpp.simulate_ode(model, net, t_end=t_end, n_steps=10)
    return float(res["observables"][obs][-1])


def _nf_ensemble(
    bngl: str, obs: str, t_end: float, n_runs: int = 80, seed_base: int = 1
) -> tuple[float, float]:
    model = cpp.parse_string(bngl)
    vals = np.asarray(
        [
            float(
                cpp.simulate_nf(model, t_end=t_end, n_steps=2, seed=seed_base + i)[
                    "observables"
                ][obs][-1]
            )
            for i in range(n_runs)
        ],
        dtype=float,
    )
    mean = float(vals.mean())
    se = float(vals.std(ddof=1) / math.sqrt(len(vals)))
    return mean, se


def _nfnext_ensemble(
    bngl: str, obs: str, t_end: float, n_runs: int = 80, seed_base: int = 1
) -> tuple[float, float]:
    model = cpp.parse_string(bngl)
    vals = np.asarray(
        [
            float(
                cpp.simulate_nfnext(
                    model, sample_times=[0.0, t_end], seed=seed_base + i
                )["observables"][obs][-1]
            )
            for i in range(n_runs)
        ],
        dtype=float,
    )
    mean = float(vals.mean())
    se = float(vals.std(ddof=1) / math.sqrt(len(vals)))
    return mean, se


def _assert_close(
    mean: float, se: float, expected: float, rel_tol: float = 0.06, z_max: float = 4.5
) -> None:
    tol = max(z_max * se, abs(expected) * rel_tol, 0.5)
    assert abs(mean - expected) <= tol, (
        f"mean={mean:.4f} (se={se:.4f}) diverged from expected={expected:.4f} "
        f"(diff={mean - expected:+.4f}, tol={tol:.4f})"
    )


def test_nf_1_fixed_species_replenish_and_suppress_species_observables() -> None:
    """NF-1: Fixed ($) seed species keep Species observables exact without underflow."""
    consume_bngl = """begin model
begin parameters
  k 1.0
end parameters
begin molecule types
  A(x)
  B(x)
end molecule types
begin seed species
  $A(x) 20
  B(x) 0
end seed species
begin observables
  Species A_spec A(x)
  Molecules A_mol A(x)
  Molecules B_mol B(x)
end observables
begin reaction rules
  A(x) -> B(x) k
end reaction rules
end model"""
    model = cpp.parse_string(consume_bngl)
    res = cpp.simulate_nf(model, t_end=2.0, n_steps=10, seed=1)
    assert all(val == 20.0 for val in res["observables"]["A_spec"])
    assert all(val == 20.0 for val in res["observables"]["A_mol"])
    assert res["observables"]["B_mol"][-1] > 0.0

    produce_bngl = """begin model
begin parameters
  k 15.0
end parameters
begin molecule types
  A(x)
end molecule types
begin seed species
  $A(x) 20
end seed species
begin observables
  Species A_spec A(x)
  Molecules A_mol A(x)
end observables
begin reaction rules
  0 -> A(x) k
end reaction rules
end model"""
    model_prod = cpp.parse_string(produce_bngl)
    res_prod = cpp.simulate_nf(model_prod, t_end=2.0, n_steps=10, seed=2)
    assert all(val == 20.0 for val in res_prod["observables"]["A_spec"])
    assert all(val == 20.0 for val in res_prod["observables"]["A_mol"])

    self_bonded_fixed_bngl = """begin model
begin molecule types
  A(x,y)
end molecule types
begin seed species
  $A(x!1,y!1) 10
end seed species
begin observables
  Species As A(x!1,y!1)
end observables
begin reaction rules
  A(x!1,y!1) -> 0 1.0
end reaction rules
end model"""
    model_bad = cpp.parse_string(self_bonded_fixed_bngl)
    with pytest.raises(RuntimeError):
        cpp.simulate_nf(model_bad, t_end=1.0, n_steps=2, seed=1, require_direct=True)


def test_nf_2_local_function_mixed_global_local_refresh() -> None:
    """NF-2: LocalFunction::refreshTypeIIValues refreshes all Type-I carrier molecules."""
    bngl = """begin model
begin parameters
  k0 0.01
end parameters
begin molecule types
  A(b,p~0~1)
  B(a)
  G(s~0~1)
end molecule types
begin seed species
  A(b!1,p~0).B(a!1) 40
  A(b,p~0) 40
  G(s~0) 100
end seed species
begin observables
  Molecules B_obs B()
  Molecules G1 G(s~1)
  Molecules A1_free A(b,p~1)
  Molecules A1_bound A(b!1,p~1).B(a!1)
end observables
begin functions
  mixed_rate(x) = k0 * (1 + G1) * (1 + 3 * B_obs(x))
end functions
begin reaction rules
  G(s~0) -> G(s~1) 2.0
  %x:A(p~0) -> %x:A(p~1) mixed_rate(x)
end reaction rules
end model"""
    ode_free = _ode_final(bngl, "A1_free", t_end=1.5)
    ode_bound = _ode_final(bngl, "A1_bound", t_end=1.5)
    nf_free_mean, nf_free_se = _nf_ensemble(bngl, "A1_free", t_end=1.5, n_runs=60)
    nf_bound_mean, nf_bound_se = _nf_ensemble(bngl, "A1_bound", t_end=1.5, n_runs=60)
    _assert_close(nf_free_mean, nf_free_se, ode_free)
    _assert_close(nf_bound_mean, nf_bound_se, ode_bound)


@pytest.mark.parametrize(
    "name,mt,seed,obs,rule",
    [
        (
            "SymRingClosure_DupSites",
            "A(b,b)",
            "A(b!1,b).A(b!1,b) 100",
            "Species Out A(b!1,b!2).A(b!1,b!2)",
            "A(b!1,b).A(b!1,b) -> A(b!1,b!2).A(b!1,b!2) 0.5",
        ),
        (
            "SymRingClosure_Distinct",
            "A(x,y)",
            "A(x!1,y).A(x!1,y) 100",
            "Species Out A(x!1,y!2).A(x!1,y!2)",
            "A(x!1,y).A(x!1,y) -> A(x!1,y!2).A(x!1,y!2) 0.5",
        ),
        (
            "SymDimerDoubleState",
            "A(b,p~0~1)",
            "A(b!1,p~0).A(b!1,p~0) 100",
            "Species Out A(b!1,p~1).A(b!1,p~1)",
            "A(b!1,p~0).A(b!1,p~0) -> A(b!1,p~1).A(b!1,p~1) 0.5",
        ),
        (
            "SymTrimer3Fold",
            "A(x,y,p~0~1)",
            "A(x!1,y!3,p~0).A(x!2,y!1,p~0).A(x!3,y!2,p~0) 100",
            "Species Out A(x!1,y!3,p~1).A(x!2,y!1,p~1).A(x!3,y!2,p~1)",
            "A(x!1,y!3,p~0).A(x!2,y!1,p~0).A(x!3,y!2,p~0) -> "
            "A(x!1,y!3,p~1).A(x!2,y!1,p~1).A(x!3,y!2,p~1) 0.5",
        ),
        (
            "SymDoubleUnbind_Dup",
            "A(b,b)",
            "A(b!1,b!2).A(b!1,b!2) 100",
            "Molecules Out A(b,b)",
            "A(b!1,b!2).A(b!1,b!2) -> A(b,b) + A(b,b) 0.5",
        ),
        (
            "SingleMolSymDoubleState",
            "A(p~0~1,p~0~1)",
            "A(p~0,p~0) 100",
            "Molecules Out A(p~1,p~1)",
            "A(p~0,p~0) -> A(p~1,p~1) 0.5",
        ),
        (
            "HomodimerSingleUnbind_NoDoubleDiv",
            "A(b)",
            "A(b!1).A(b!1) 100",
            "Molecules Out A(b)",
            "A(b!1).A(b!1) -> A(b) + A(b) 0.5",
        ),
    ],
)
def test_nf_3_within_pattern_symmetry_factors(
    name: str, mt: str, seed: str, obs: str, rule: str
) -> None:
    """NF-3: General within-pattern reaction-center symmetry factors in NFsim."""
    bngl = f"""begin model
begin molecule types
  {mt}
end molecule types
begin seed species
  {seed}
end seed species
begin observables
  {obs}
end observables
begin reaction rules
  {rule}
end reaction rules
end model"""
    ode = _ode_final(bngl, "Out", t_end=1.0)
    nf_mean, nf_se = _nf_ensemble(bngl, "Out", t_end=1.0, n_runs=80)
    _assert_close(nf_mean, nf_se, ode)


@pytest.mark.parametrize(
    "rule",
    [
        "PopA() + PopA() + B(p~0) -> B(p~1) k",
        "PopA() + PopA() + B(p~0) -> B(p~1) k exclude_products(1,C())",
    ],
)
def test_nf_4_nfnext_mixed_lumped_population_multi_identical(rule: str) -> None:
    """NF-4: NFnext mixed particle+population rules with >=2 identical populations."""
    bngl = f"""begin model
begin parameters
  k 0.001
  kmap 1000
end parameters
begin molecule types
  A()
  B(p~0~1)
  C()
end molecule types
begin population types
  PopA()
end population types
begin seed species
  A() 0
  PopA() 40
  B(p~0) 50
end seed species
begin observables
  Molecules B1 B(p~1)
end observables
begin population maps
  A() -> PopA() kmap
end population maps
begin reaction rules
  {rule}
end reaction rules
end model"""
    ode = _ode_final(bngl, "B1", t_end=1.0)
    nfn_mean, nfn_se = _nfnext_ensemble(bngl, "B1", t_end=1.0, n_runs=80)
    _assert_close(nfn_mean, nfn_se, ode)


@pytest.mark.parametrize(
    "rule",
    [
        "A(b!1).B(a!1) -> A(b!1).C(a!1) + B(a) k",
        "A(b!1).B(a!1) -> A(b!1).C(a!1) k DeleteMolecules",
    ],
)
def test_nf_5_nfsim_partner_replacement_rules(rule: str) -> None:
    """NF-5: Partner-replacement rules do not add unsatisfiable empty constraints."""
    bngl = f"""begin model
begin parameters
  k 1.0
end parameters
begin molecule types
  A(b)
  B(a)
  C(a)
end molecule types
begin seed species
  A(b!1).B(a!1) 100
end seed species
begin observables
  Molecules AC A(b!1).C(a!1)
end observables
begin reaction rules
  {rule}
end reaction rules
end model"""
    ode = _ode_final(bngl, "AC", t_end=2.0)
    nf_mean, nf_se = _nf_ensemble(bngl, "AC", t_end=2.0, n_runs=60)
    _assert_close(nf_mean, nf_se, ode)


def test_nf_6_nfsim_species_level_and_surface_transport() -> None:
    """NF-6: Species-level prefix transport and 2D-to-2D surface endocytosis in NFsim."""
    endo_bngl = """begin model
begin parameters
  kt 0.5
end parameters
begin compartments
  EC 3 10
  PM 2 2 EC
  CP 3 5 PM
  EM 2 1 CP
  EN 3 1 EM
end compartments
begin molecule types
  L(r)
  R(l)
end molecule types
begin seed species
  @PM:R(l!1)@PM.L(r!1)@EC 100
end seed species
begin observables
  Molecules LR_endo @EM:R(l!1)@EM.L(r!1)@EN
end observables
begin reaction rules
  @PM:R() -> @EM:R() kt
end reaction rules
end model"""
    ode_endo = _ode_final(endo_bngl, "LR_endo", t_end=2.0)
    nf_endo_mean, nf_endo_se = _nf_ensemble(endo_bngl, "LR_endo", t_end=2.0, n_runs=60)
    _assert_close(nf_endo_mean, nf_endo_se, ode_endo)

    vol_bngl = """begin model
begin parameters
  kt 0.5
end parameters
begin compartments
  EC 3 10
  PM 2 2 EC
  CP 3 5 PM
end compartments
begin molecule types
  A(b)
  B(a)
end molecule types
begin seed species
  @EC:A(b!1).B(a!1) 100
end seed species
begin observables
  Molecules AB_cp @CP:A(b!1).B(a!1)
end observables
begin reaction rules
  @EC:A() -> @CP:A() kt
end reaction rules
end model"""
    ode_vol = _ode_final(vol_bngl, "AB_cp", t_end=2.0)
    nf_vol_mean, nf_vol_se = _nf_ensemble(vol_bngl, "AB_cp", t_end=2.0, n_runs=60)
    _assert_close(nf_vol_mean, nf_vol_se, ode_vol)


def test_nf_7_nfsim_nonlinear_rates_exact_valid_matches() -> None:
    """NF-7: Nonlinear / TotalRate rules evaluate exact valid match counts without thinning."""
    for rate_law in ("Hill(5.0, 1.0, 2)", "Sat(5.0, 1.0)"):
        bngl = f"""begin model
begin molecule types
  A(x,y)
  B(x,y)
end molecule types
begin seed species
  A(x!1,y!2).B(x!1,y!2) 90
  A(x!1,y).B(x!1,y) 10
end seed species
begin observables
  Species FreeA A(x,y)
end observables
begin reaction rules
  A(x!1).B(x!1) -> A(x) + B(x) {rate_law}
end reaction rules
end model"""
        ode = _ode_final(bngl, "FreeA", t_end=1.0)
        nf_mean, nf_se = _nf_ensemble(bngl, "FreeA", t_end=1.0, n_runs=100)
        _assert_close(nf_mean, nf_se, ode)

    homodimer_n2 = """begin model
begin molecule types
  A(b)
end molecule types
begin seed species
  A(b) 2
end seed species
begin observables
  Species D A(b!1).A(b!1)
end observables
begin reaction rules
  A(b) + A(b) -> A(b!1).A(b!1) 1.0 TotalRate
end reaction rules
end model"""
    exact_n2 = 1.0 - math.exp(-1.0)
    n2_mean, n2_se = _nf_ensemble(homodimer_n2, "D", t_end=1.0, n_runs=300)
    _assert_close(n2_mean, n2_se, exact_n2, rel_tol=0.10, z_max=4.0)

    homodimer_n1 = homodimer_n2.replace("A(b) 2", "A(b) 1")
    res_n1 = cpp.simulate_nf(
        cpp.parse_string(homodimer_n1), t_end=1.0, n_steps=2, seed=1
    )
    assert res_n1["observables"]["D"][-1] == 0.0


def test_nf_8_nfnext_unmodified_context_molecules_and_bonds() -> None:
    """NF-8: Unmodified context molecules/bonds inside the same pattern do not multiply by N."""
    bonded_ctx = """begin model
begin molecule types
  A(b,b,p~0~1)
  B(a)
end molecule types
begin seed species
  A(b!1,b!2,p~0).B(a!1).B(a!2) 100
end seed species
begin observables
  Species Ap A(p~1)
end observables
begin reaction rules
  A(b!1,p~0).B(a!1) -> A(b!1,p~1).B(a!1) 0.5
end reaction rules
end model"""
    ode_bonded = _ode_final(bonded_ctx, "Ap", t_end=1.0)
    nfn_b_mean, nfn_b_se = _nfnext_ensemble(bonded_ctx, "Ap", t_end=1.0, n_runs=60)
    _assert_close(nfn_b_mean, nfn_b_se, ode_bonded)

    disjoint_ctx = """begin model
begin molecule types
  A(x,y,p~0~1)
  B(a)
end molecule types
begin seed species
  A(x!1,y!2,p~0).B(a!1).B(a!2) 100
end seed species
begin observables
  Species Ap A(p~1)
end observables
begin reaction rules
  A(p~0).B() -> A(p~1).B() 0.5
end reaction rules
end model"""
    ode_disj = _ode_final(disjoint_ctx, "Ap", t_end=1.0)
    nfn_d_mean, nfn_d_se = _nfnext_ensemble(disjoint_ctx, "Ap", t_end=1.0, n_runs=60)
    _assert_close(nfn_d_mean, nfn_d_se, ode_disj)

    modified_bond_ctrl = """begin model
begin molecule types
  A(b,b,p~0~1)
  B(a)
end molecule types
begin seed species
  A(b!1,b!2,p~0).B(a!1).B(a!2) 100
end seed species
begin observables
  Species Ap A(p~1)
end observables
begin reaction rules
  A(b!1,p~0).B(a!1) -> A(b,p~1) + B(a) 0.5
end reaction rules
end model"""
    ode_ctrl = _ode_final(modified_bond_ctrl, "Ap", t_end=1.0)
    nfn_c_mean, nfn_c_se = _nfnext_ensemble(
        modified_bond_ctrl, "Ap", t_end=1.0, n_runs=60
    )
    _assert_close(nfn_c_mean, nfn_c_se, ode_ctrl)


def test_nf_9_nfnext_population_threshold_refuses_compartments() -> None:
    """NF-9: NFnext population_threshold refuses compartmentalized models instead of teleporting."""
    bngl = """begin model
begin parameters
  k 0.5
  kmap 1000
end parameters
begin compartments
  C1 3 1
  M  2 1 C1
  C2 3 1 M
end compartments
begin molecule types
  A()
  B()
end molecule types
begin population types
  PopA()
end population types
begin seed species
  @C2:A() 50
  @C1:B() 0
  @C2:B() 0
end seed species
begin observables
  Molecules A_c1 @C1:A()
  Molecules B_c1 @C1:B()
end observables
begin population maps
  A() -> PopA() kmap
end population maps
begin reaction rules
  @C1:A() -> @C1:B() k
  @C2:A() -> @C2:B() k
end reaction rules
end model"""
    model = cpp.parse_string(bngl)
    with pytest.raises(RuntimeError, match="compartmentalized"):
        cpp.simulate_nfnext(
            model, sample_times=[0.0, 1.0, 2.0], seed=1, population_threshold=5
        )


def test_nf_10_nfsim_disconnected_molecules_observables() -> None:
    """NF-10: MoleculesObservable counts all distinct embeddings for disconnected patterns."""
    trimer_bngl = """begin model
begin molecule types
  A(x,y)
end molecule types
begin seed species
  A(x!1,y!2).A(x!2,y!3).A(x!3,y!1) 10
end seed species
begin observables
  Molecules A_pair A().A()
  Molecules A_triple A().A().A()
end observables
begin reaction rules
end reaction rules
end model"""
    m1 = cpp.parse_string(trimer_bngl)
    ode1 = cpp.simulate_ode(m1, cpp.generate_network(m1), t_end=1.0, n_steps=1)
    nf1 = cpp.simulate_nf(m1, t_end=1.0, n_steps=1, seed=1)
    assert nf1["observables"]["A_pair"][0] == ode1["observables"]["A_pair"][0] == 60.0
    assert (
        nf1["observables"]["A_triple"][0] == ode1["observables"]["A_triple"][0] == 60.0
    )

    star_bngl = """begin model
begin molecule types
  A(x,y)
  B(a)
end molecule types
begin seed species
  A(x!1,y!2).B(a!1).B(a!2) 10
end seed species
begin observables
  Molecules AB A().B()
end observables
begin reaction rules
end reaction rules
end model"""
    m2 = cpp.parse_string(star_bngl)
    ode2 = cpp.simulate_ode(m2, cpp.generate_network(m2), t_end=1.0, n_steps=1)
    nf2 = cpp.simulate_nf(m2, t_end=1.0, n_steps=1, seed=1)
    assert nf2["observables"]["AB"][0] == ode2["observables"]["AB"][0] == 20.0

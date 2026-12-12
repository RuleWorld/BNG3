"""Regression tests for Round 3 audit fixes in NFnext and embedded NFcore.

Covers all 7 verified Round 3 findings:
1. NF-NEW-1: NFnext coupled tuple canonicalization for identical multi-molecule
   interchangeable reactant patterns (`A.B + A.B`, `A.B + B.A`, `A.A + A.A`).
2. NF-NEW-2: NFcore `DORRxnClass` / `DOR2RxnClass` reject negative or non-finite
   local-function propensity factors and `ReactantTree::pickReactantFromValue`
   guards unassigned leaves instead of OOB SIGSEGV.
3. NF-NEW-3: NFnext `actionSymmetryKey` and `computeWithinPatternSymmetry` omit
   unswapped `molecule_type` on `Bind`/`Unbind` actions (2x rate fix on
   heterotypic symmetric binding/unbinding).
4. NF-NEW-4: NFcore `MoveConnected` uses bounded BFS stopping at explicit
   reactant molecules and compartment boundaries, and runs `MOVE` after
   `UNBINDING` and before `BINDING`.
5. NF-NEW-5: NFnext gates 2D->2D `buildSurfaceTransportMap` endocytosis remapping
   on `rule.species_level_transport`, rejecting invalid molecule-level
   `R()@PM -> R()@EM MoveConnected` while preserving species-level `@PM:R() -> @EM:R()`.
6. NF-NEW-6: Disconnected 2-molecule energy patterns (`A().B()`, `C().D()`) on
   Arrhenius binding/unbinding rules route through exact runtime evaluation in
   NFnext and fail closed cleanly in NFcore.
7. NF-NEW-7: NFcore molecule-scoped local functions with `CountUnique` symmetric
   multi-molecule `Molecules` observables divide by the root stabilizer
   automorphism count instead of the full pattern automorphism count.
"""

from __future__ import annotations

import math

import numpy as np
import pytest

import bionetgen._bionetgen_cpp as cpp


def _assert_ensemble_close(
    samples: list[float],
    expected: float,
    *,
    z_sigmas: float = 4.5,
    min_tol: float = 2.0,
    rel_tol: float = 0.05,
) -> None:
    arr = np.asarray(samples, dtype=float)
    mean = float(arr.mean())
    se = float(arr.std(ddof=1) / math.sqrt(len(arr))) if len(arr) > 1 else 0.0
    tol = max(min_tol, z_sigmas * se, rel_tol * abs(expected))
    assert abs(mean - expected) <= tol, (
        f"Ensemble mean {mean:.3f} (SE={se:.3f}, n={len(samples)}) "
        f"deviated from ODE expectation {expected:.3f} beyond tol={tol:.3f}"
    )


def _run_ode_final(source: str, obs_names: list[str], t_end: float) -> dict[str, float]:
    model = cpp.parse_string(source)
    net = cpp.generate_network(model)
    ode = cpp.simulate_ode(model, net, t_end=t_end, n_steps=4)["observables"]
    return {name: float(ode[name][-1]) for name in obs_names}


def _run_nfnext_ensemble(
    source: str,
    obs_names: list[str],
    t_end: float,
    *,
    n_runs: int = 30,
    seed_base: int = 1000,
) -> dict[str, list[float]]:
    model = cpp.parse_string(source)
    out: dict[str, list[float]] = {name: [] for name in obs_names}
    for i in range(n_runs):
        res = cpp.simulate_nfnext(model, [0.0, t_end], seed=seed_base + i)[
            "observables"
        ]
        for name in obs_names:
            out[name].append(float(res[name][-1]))
    return out


def _run_nfcore_ensemble(
    source: str,
    obs_names: list[str],
    t_end: float,
    *,
    n_runs: int = 30,
    seed_base: int = 2000,
    require_direct: bool = True,
) -> dict[str, list[float]]:
    model = cpp.parse_string(source)
    out: dict[str, list[float]] = {name: [] for name in obs_names}
    for i in range(n_runs):
        res = cpp.simulate_nf(
            model,
            t_end=t_end,
            n_steps=2,
            seed=seed_base + i,
            require_direct=require_direct,
        )["observables"]
        for name in obs_names:
            out[name].append(float(res[name][-1]))
    return out


def test_nf_new_1_coupled_interchangeable_multi_mol_patterns() -> None:
    """NF-NEW-1: NFnext canonicalizes identical multi-molecule patterns as coupled tuples."""
    # Case A: cross-unbinding of two identical A.B dimers. Previously scrambled
    # bonded partners across complexes and threw "particle not bound at specified site".
    cross_unbind = """begin model
begin parameters
  k 0.005
end parameters
begin molecule types
  A(b,c)
  B(a)
end molecule types
begin seed species
  A(b!1,c).B(a!1) 80
end seed species
begin observables
  Molecules AB A(b!1).B(a!1)
  Molecules AA A(c!1).A(c!1)
  Molecules Bfree B(a)
end observables
begin reaction rules
  R1: A(b!1,c).B(a!1) + A(b!1,c).B(a!1) -> A(b,c!1).A(b,c!1) + B(a) + B(a) k
end reaction rules
end model
"""
    ode_a = _run_ode_final(cross_unbind, ["AB", "AA", "Bfree"], t_end=2.0)
    nfn_a = _run_nfnext_ensemble(
        cross_unbind, ["AB", "AA", "Bfree"], t_end=2.0, n_runs=40, seed_base=1100
    )
    for obs in ("AB", "AA", "Bfree"):
        _assert_ensemble_close(nfn_a[obs], ode_a[obs], min_tol=2.5)

    # Case B: identical dimers written in opposite molecule order (A.B + B.A).
    reversed_order = """begin model
begin parameters
  k 0.005
end parameters
begin molecule types
  A(b,c)
  B(a)
end molecule types
begin seed species
  A(b!1,c).B(a!1) 80
end seed species
begin observables
  Molecules AB A(b!1).B(a!1)
  Molecules Bfree B(a)
end observables
begin reaction rules
  R1: A(b!1,c).B(a!1) + B(a!1).A(b!1,c) -> A(b,c!1).A(b,c!1) + B(a) + B(a) k
end reaction rules
end model
"""
    ode_b = _run_ode_final(reversed_order, ["AB", "Bfree"], t_end=2.0)
    nfn_b = _run_nfnext_ensemble(
        reversed_order, ["AB", "Bfree"], t_end=2.0, n_runs=40, seed_base=1200
    )
    for obs in ("AB", "Bfree"):
        _assert_ensemble_close(nfn_b[obs], ode_b[obs], min_tol=2.5)


def test_nf_new_2_nfcore_dor_negative_local_rate_rejected() -> None:
    """NF-NEW-2: NFcore rejects negative/non-finite local-function rates in DOR & DOR2 without crash."""
    dor1_neg = """begin model
begin parameters
  k0 1.0
end parameters
begin molecule types
  A(s~0~1,p~0~1)
end molecule types
begin seed species
  A(s~0,p~0) 40
  A(s~0,p~1) 40
end seed species
begin observables
  Molecules Ap A(p~1)
  Molecules A1 A(s~1)
end observables
begin functions
  f(x) = k0 * (1 - 2*Ap(x))
end functions
begin reaction rules
  %x::A(s~0) -> A(s~1) f(x)
end reaction rules
end model
"""
    m1 = cpp.parse_string(dor1_neg)
    with pytest.raises(ValueError, match="negative|non-finite"):
        cpp.simulate_nf(m1, t_end=1.0, n_steps=5, seed=1, require_direct=True)

    dor2_neg = """begin model
begin parameters
  k0 0.05
end parameters
begin molecule types
  A(b,p~0~1)
  B(a,q~0~1)
end molecule types
begin seed species
  A(b,p~0) 30
  A(b,p~1) 30
  B(a,q~0) 30
  B(a,q~1) 30
end seed species
begin observables
  Molecules Ap A(p~1)
  Molecules Bq B(q~1)
  Molecules AB A(b!1).B(a!1)
end observables
begin functions
  fa(x) = k0 * (1 + Ap(x))
  fb(y) = 1 - 2*Bq(y)
end functions
begin reaction rules
  %x::A(b) + %y::B(a) -> A(b!1).B(a!1) fa(x)*fb(y)
end reaction rules
end model
"""
    m2 = cpp.parse_string(dor2_neg)
    with pytest.raises(ValueError, match="negative|non-finite"):
        cpp.simulate_nf(m2, t_end=1.0, n_steps=5, seed=1, require_direct=True)


def test_nf_new_3_nfnext_heterotypic_symmetric_bind_unbind_rate() -> None:
    """NF-NEW-3: NFnext computes exact 1x rate on heterotypic symmetric cross-binding and ring-opening."""
    # Case A: bimolecular cross-binding of two identical A.B dimers into a symmetric 4-ring.
    cross_bind = """begin model
begin parameters
  k 0.005
end parameters
begin molecule types
  A(b,c)
  B(a,d)
end molecule types
begin seed species
  A(b!1,c).B(a!1,d) 100
end seed species
begin observables
  Molecules Dimer A(b!1,c).B(a!1,d)
  Molecules Ring A(b!1,c!3).B(a!1,d!4).A(b!2,c!4).B(a!2,d!3)
end observables
begin reaction rules
  R1: A(b!1,c).B(a!1,d) + A(b!1,c).B(a!1,d) -> A(b!1,c!3).B(a!1,d!4).A(b!2,c!4).B(a!2,d!3) k
end reaction rules
end model
"""
    ode_bind = _run_ode_final(cross_bind, ["Dimer"], t_end=2.0)
    nfn_bind = _run_nfnext_ensemble(
        cross_bind, ["Dimer"], t_end=2.0, n_runs=40, seed_base=1300
    )
    _assert_ensemble_close(nfn_bind["Dimer"], ode_bind["Dimer"], min_tol=2.5)

    # Case B: unimolecular symmetric unbinding of the 4-ring into two identical A.B dimers.
    ring_unbind = """begin model
begin parameters
  k 0.5
end parameters
begin molecule types
  A(b,c)
  B(a,d)
end molecule types
begin seed species
  A(b!1,c!3).B(a!1,d!4).A(b!2,c!4).B(a!2,d!3) 200
end seed species
begin observables
  Molecules Dimer A(b!1,c).B(a!1,d)
end observables
begin reaction rules
  R1: A(b!1,c!3).B(a!1,d!4).A(b!2,c!4).B(a!2,d!3) -> A(b!1,c).B(a!1,d) + A(b!2,c).B(a!2,d) k
end reaction rules
end model
"""
    ode_unb = _run_ode_final(ring_unbind, ["Dimer"], t_end=1.0)
    nfn_unb = _run_nfnext_ensemble(
        ring_unbind, ["Dimer"], t_end=1.0, n_runs=40, seed_base=1400
    )
    _assert_ensemble_close(nfn_unb["Dimer"], ode_unb["Dimer"], min_tol=4.0)


def test_nf_new_4_nfcore_move_connected_bounded_bfs_and_post_unbind() -> None:
    """NF-NEW-4: NFcore MoveConnected respects post-unbinding connectivity and compartment boundaries."""
    # Case A: unbind + MoveConnected in 3-compartment model. A and its cargo C move EC->CP,
    # while B and its cargo D remain in EC. Previously 100% rejected as null events.
    unbind_move = """begin model
begin compartments
  EC 3 1
  PM 2 0.1 EC
  CP 3 0.5 PM
end compartments
begin parameters
  k 1.0
end parameters
begin molecule types
  A(b,c)
  B(a,d)
  C(a)
  D(b)
end molecule types
begin seed species
  A(b!1,c!2)@EC.B(a!1,d!3)@EC.C(a!2)@EC.D(b!3)@EC 100
end seed species
begin observables
  Molecules A_CP A()@CP
  Molecules C_CP C()@CP
  Molecules B_EC B()@EC
  Molecules D_EC D()@EC
end observables
begin reaction rules
  R1: A(b!1)@EC.B(a!1)@EC -> A(b)@CP + B(a)@EC k MoveConnected
end reaction rules
end model
"""
    ode_u = _run_ode_final(unbind_move, ["A_CP", "C_CP", "B_EC", "D_EC"], t_end=1.0)
    nfc_u = _run_nfcore_ensemble(
        unbind_move,
        ["A_CP", "C_CP", "B_EC", "D_EC"],
        t_end=1.0,
        n_runs=40,
        seed_base=2100,
    )
    _assert_ensemble_close(nfc_u["A_CP"], ode_u["A_CP"], min_tol=3.0)
    _assert_ensemble_close(nfc_u["C_CP"], ode_u["C_CP"], min_tol=3.0)
    assert all(v == 100.0 for v in nfc_u["B_EC"])
    assert all(v == 100.0 for v in nfc_u["D_EC"])

    # Case B: transmembrane complex L@EC - R@PM - X@EC where L moves EC->CP with MoveConnected.
    # Bounded BFS must stop at R@PM and must NOT teleport X@EC to CP.
    cross_pm = """begin model
begin compartments
  EC 3 1
  PM 2 0.1 EC
  CP 3 0.5 PM
end compartments
begin parameters
  k 1.0
end parameters
begin molecule types
  L(r)
  R(l,x)
  X(r)
end molecule types
begin seed species
  L(r!1)@EC.R(l!1,x!2)@PM.X(r!2)@EC 100
end seed species
begin observables
  Molecules L_CP L()@CP
  Molecules R_PM R()@PM
  Molecules X_EC X()@EC
  Molecules X_CP X()@CP
end observables
begin reaction rules
  R1: L(r!1)@EC -> L(r!1)@CP k MoveConnected
end reaction rules
end model
"""
    ode_pm = _run_ode_final(cross_pm, ["L_CP", "R_PM", "X_EC", "X_CP"], t_end=1.0)
    nfc_pm = _run_nfcore_ensemble(
        cross_pm, ["L_CP", "R_PM", "X_EC", "X_CP"], t_end=1.0, n_runs=40, seed_base=2200
    )
    _assert_ensemble_close(nfc_pm["L_CP"], ode_pm["L_CP"], min_tol=3.0)
    assert all(v == 100.0 for v in nfc_pm["R_PM"])
    assert all(v == 100.0 for v in nfc_pm["X_EC"])
    assert all(v == 0.0 for v in nfc_pm["X_CP"])


def test_nf_new_5_nfnext_molecule_level_2d_to_2d_move_connected() -> None:
    """NF-NEW-5: Molecule-level R()@PM -> R()@EM MoveConnected must not trigger species-level endocytosis."""
    mol_level = """begin model
begin compartments
  EC 3 1
  PM 2 0.1 EC
  CP 3 0.5 PM
  EM 2 0.05 CP
  EN 3 0.2 EM
end compartments
begin parameters
  k 2.0
end parameters
begin molecule types
  R(l)
  L(r)
end molecule types
begin seed species
  L(r!1)@EC.R(l!1)@PM 50
end seed species
begin observables
  Molecules R_EM R()@EM
  Molecules L_EN L()@EN
  Molecules L_EC L()@EC
end observables
begin reaction rules
  R1: R()@PM -> R()@EM k MoveConnected
end reaction rules
end model
"""
    ode_m = _run_ode_final(mol_level, ["R_EM", "L_EN", "L_EC"], t_end=1.0)
    assert ode_m["R_EM"] == 0.0
    assert ode_m["L_EN"] == 0.0
    nfn_m = _run_nfnext_ensemble(
        mol_level, ["R_EM", "L_EN", "L_EC"], t_end=1.0, n_runs=10, seed_base=1500
    )
    assert all(v == 0.0 for v in nfn_m["R_EM"])
    assert all(v == 0.0 for v in nfn_m["L_EN"])
    assert all(v == 50.0 for v in nfn_m["L_EC"])

    # Species-level endocytosis (@PM:R() -> @EM:R()) must still transport L@EC -> L@EN.
    species_level = mol_level.replace(
        "R1: R()@PM -> R()@EM k MoveConnected",
        "R1: @PM:R() -> @EM:R() k",
    )
    ode_s = _run_ode_final(species_level, ["R_EM", "L_EN"], t_end=1.0)
    assert ode_s["R_EM"] > 35.0
    nfn_s = _run_nfnext_ensemble(
        species_level, ["R_EM", "L_EN"], t_end=1.0, n_runs=30, seed_base=1600
    )
    _assert_ensemble_close(nfn_s["R_EM"], ode_s["R_EM"], min_tol=3.0)
    _assert_ensemble_close(nfn_s["L_EN"], ode_s["L_EN"], min_tol=3.0)


def test_nf_new_6_disconnected_2mol_energy_pattern_binding() -> None:
    """NF-NEW-6: Disconnected 2-mol energy patterns use runtime Arrhenius in NFnext and fail closed in NFcore."""
    # Case A: direct A().B() energy pattern on A(b) + B(a) <-> A(b!1).B(a!1).
    direct_disconn = """begin model
begin parameters
  Gf 5.0
  Ea0 2.0
  phi 0.5
end parameters
begin molecule types
  A(b)
  B(a)
end molecule types
begin seed species
  A(b) 50
  B(a) 50
end seed species
begin observables
  Molecules AB A(b!1).B(a!1)
end observables
begin energy patterns
  A().B() Gf
end energy patterns
begin reaction rules
  A(b) + B(a) <-> A(b!1).B(a!1) Arrhenius(phi, Ea0)
end reaction rules
end model
"""
    ode_a = _run_ode_final(direct_disconn, ["AB"], t_end=2.0)
    # With Gf=5.0, equilibrium AB (~10.4) is far below the Gf=0 baseline (~43.2).
    assert ode_a["AB"] < 20.0
    nfn_a = _run_nfnext_ensemble(
        direct_disconn, ["AB"], t_end=2.0, n_runs=40, seed_base=1700
    )
    _assert_ensemble_close(nfn_a["AB"], ode_a["AB"], min_tol=2.5)

    # NFcore must fail closed rather than silently ignoring A().B().
    m_a = cpp.parse_string(direct_disconn)
    with pytest.raises(RuntimeError, match="disconnected"):
        cpp.simulate_nf(m_a, t_end=2.0, n_steps=2, seed=1, require_direct=True)

    # Case B: indirect cargo coupling C().D() when A-C binds B-D via A(b) + B(a).
    cargo_disconn = """begin model
begin parameters
  Gf 5.0
  Ea0 2.0
  phi 0.5
end parameters
begin molecule types
  A(b,c)
  B(a,d)
  C(a)
  D(b)
end molecule types
begin seed species
  A(b,c!1).C(a!1) 50
  B(a,d!1).D(b!1) 50
end seed species
begin observables
  Molecules AB A(b!1).B(a!1)
end observables
begin energy patterns
  C().D() Gf
end energy patterns
begin reaction rules
  A(b) + B(a) <-> A(b!1).B(a!1) Arrhenius(phi, Ea0)
end reaction rules
end model
"""
    ode_b = _run_ode_final(cargo_disconn, ["AB"], t_end=2.0)
    assert ode_b["AB"] < 20.0
    nfn_b = _run_nfnext_ensemble(
        cargo_disconn, ["AB"], t_end=2.0, n_runs=40, seed_base=1800
    )
    _assert_ensemble_close(nfn_b["AB"], ode_b["AB"], min_tol=2.5)

    m_b = cpp.parse_string(cargo_disconn)
    with pytest.raises(RuntimeError, match="disconnected"):
        cpp.simulate_nf(m_b, t_end=2.0, n_steps=2, seed=1, require_direct=True)


def test_nf_new_7_nfcore_count_unique_molecule_scoped_local_observable() -> None:
    """NF-NEW-7: NFcore molecule-scoped local functions divide by root stabilizer aut under CountUnique."""
    # Case A: symmetric dimer observable A(b!1).A(b!1) (aut=2, rootStabAut=1) under molecule scope.
    dimer_src = """setOption("MoleculesObservables","CountUnique")
begin model
begin parameters
  k0 1.0
end parameters
begin molecule types
  A(b,s~0~1)
end molecule types
begin seed species
  A(b!1,s~0).A(b!1,s~0) 100
end seed species
begin observables
  Molecules Dim A(b!1).A(b!1)
  Molecules A1 A(s~1)
end observables
begin functions
  f(x) = k0 * (1 + Dim(x))
end functions
begin reaction rules
  A(s~0)%x -> A(s~1) f(x)
end reaction rules
end model
"""
    ode_d = _run_ode_final(dimer_src, ["Dim", "A1"], t_end=0.5)
    nfc_d = _run_nfcore_ensemble(
        dimer_src, ["Dim", "A1"], t_end=0.5, n_runs=40, seed_base=2300
    )
    assert all(v == 100.0 for v in nfc_d["Dim"])
    _assert_ensemble_close(nfc_d["A1"], ode_d["A1"], min_tol=3.0)

    # Case B: symmetric linear trimer with duplicate b sites (middle A has Dim(x)=2, ends have Dim(x)=1).
    trimer_src = """setOption("MoleculesObservables","CountUnique")
begin model
begin parameters
  k0 1.0
end parameters
begin molecule types
  A(b,b,s~0~1)
end molecule types
begin seed species
  A(b!1,b!2,s~0).A(b!1,b,s~0).A(b!2,b,s~0) 100
end seed species
begin observables
  Molecules Dim A(b!1).A(b!1)
  Molecules A1 A(s~1)
end observables
begin functions
  f(x) = k0 * Dim(x)
end functions
begin reaction rules
  A(s~0)%x -> A(s~1) f(x)
end reaction rules
end model
"""
    ode_t = _run_ode_final(trimer_src, ["Dim", "A1"], t_end=0.3)
    nfc_t = _run_nfcore_ensemble(
        trimer_src, ["Dim", "A1"], t_end=0.3, n_runs=40, seed_base=2400
    )
    assert all(v == 200.0 for v in nfc_t["Dim"])
    _assert_ensemble_close(nfc_t["A1"], ode_t["A1"], min_tol=4.0)

    # Case C: single-molecule duplicate sites D(x~0,x~0) (aut=2, rootStabAut=2) must still divide by 2
    # so D00(x) = 1 and rate = k0 * (1 + 1) = 2.0 (expected S1(0.4) = 150 * (1 - exp(-0.8)) = 82.60,
    # distinct from CountAll where D00(x) = 2 would give 104.82).
    dupsite_src = """setOption("MoleculesObservables","CountUnique")
begin model
begin parameters
  k0 1.0
end parameters
begin molecule types
  D(x~0~1,x~0~1,s~0~1)
end molecule types
begin seed species
  D(x~0,x~0,s~0) 150
end seed species
begin observables
  Molecules D00 D(x~0,x~0)
  Molecules S1 D(s~1)
end observables
begin functions
  f(x) = k0 * (1 + D00(x))
end functions
begin reaction rules
  D(s~0)%x -> D(s~1) f(x)
end reaction rules
end model
"""
    expected_s1 = 150.0 * (1.0 - math.exp(-2.0 * 0.4))
    nfc_s = _run_nfcore_ensemble(
        dupsite_src, ["D00", "S1"], t_end=0.4, n_runs=40, seed_base=2500
    )
    nfn_s = _run_nfnext_ensemble(
        dupsite_src, ["D00", "S1"], t_end=0.4, n_runs=40, seed_base=2600
    )
    assert all(v == 150.0 for v in nfc_s["D00"])
    _assert_ensemble_close(nfc_s["S1"], expected_s1, min_tol=3.5)
    _assert_ensemble_close(nfn_s["S1"], expected_s1, min_tol=3.5)

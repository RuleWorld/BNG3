"""Round 2 regression tests for PSA, BatchSSA (CPU/GPU), and NFnext (CPU/GPU).

Covers:
  - R2-STOCH-01: PsaSimulator preserves 4th arg Et in 4-arg MM(kcat, Km, St, Et)
  - R2-STOCH-02: PsaSimulator handles Km == 0 tight-binding limit in 2-arg/4-arg MM
  - R2-STOCH-03: BatchVmCompiler handles Km == 0 tight-binding limit in 3-arg/4-arg MM on GPU
  - R2-STOCH-06: BatchVmCompiler rejects invalid 2-arg Sat(k0, K) inside functions on GPU
  - R2-NFNEXT-01: NfnextGpuBackend handles 3-copy/4-copy duplicate sites mixing modified & unmodified sites
  - R2-NFNEXT-02: NFnext CPU enforces contextCountsPerComplex for pure-context catalysts; GPU fails closed when complex catalyst exceeds GPU slice
  - R2-NFNEXT-03: NFnext CPU & GPU reject partial deletion without DeleteMolecules
  - R2-NFNEXT-04: NFnext cBNGL multi-molecule pattern compartment prefers 2D surface over front()
  - R2-CORE-10: NFnext handles @CP:R(l!1) -> @EC:R(l!1) MoveConnected and rejects invalid per-molecule MoveConnected
  - R2-CORE-11: NFnext runtime Arrhenius evaluation preserves exact Boltzmann equilibrium with fast local-neighborhood memoization
"""

from __future__ import annotations

import math
import os
import shutil
import subprocess
import time
from pathlib import Path

import numpy as np
import pytest

import bionetgen
import bionetgen._bionetgen_cpp as cpp


def _find_bng_cpp() -> Path:
    configured = os.environ.get("BNG_CPP")
    if configured:
        path = Path(configured)
        if path.is_file():
            return path
    repo_root = Path(__file__).resolve().parents[2]
    for rel in (
        "build/cpp/bng_cpp.exe",
        "build/cpp/bng_cpp",
        "build/bng_cpp.exe",
        "build/bng_cpp",
    ):
        candidate = repo_root / rel
        if candidate.is_file():
            return candidate
    found = shutil.which("bng_cpp")
    assert found is not None, "bng_cpp CLI binary not found"
    return Path(found)


def _usable_batch_gpu_backend() -> str | None:
    backend = cpp.default_gpu_backend()
    return backend if backend in {"metal", "cuda"} else None


def _usable_nfnext_gpu_backend() -> str | None:
    for entry in bionetgen.gpu_backend_capabilities():
        if entry.get("available") and "nfnext_graph_corpus" in entry.get(
            "implemented_routes", []
        ):
            return str(entry["name"])
    return None


def _assert_ensemble_close(
    vals: list[float] | np.ndarray,
    expected: float,
    *,
    z_max: float = 4.5,
    min_tol: float = 0.6,
) -> None:
    arr = np.asarray(vals, dtype=float)
    mean = float(arr.mean())
    se = float(arr.std(ddof=1) / math.sqrt(len(arr))) if len(arr) > 1 else 0.0
    tol = max(z_max * se, min_tol)
    assert (
        abs(mean - expected) <= tol
    ), f"mean={mean:.4f} +/- {se:.4f} disagrees with expected={expected:.4f} (tol={tol:.4f})"


def _read_gdat(path: Path) -> tuple[list[str], list[list[float]]]:
    headers: list[str] = []
    rows: list[list[float]] = []
    for raw in path.read_text(encoding="utf-8").splitlines():
        line = raw.strip()
        if not line:
            continue
        if line.startswith("#"):
            headers = line[1:].split()
            continue
        rows.append([float(tok) for tok in line.split()])
    return headers, rows


def test_r2_stoch_01_psa_4arg_mm_preserves_et() -> None:
    """R2-STOCH-01: PSA evaluates 4-arg MM(kcat, Km, St, Et) with self-consistent Et."""
    src = """begin model
begin parameters
  kcat 2.0
  Km 1.0
end parameters
begin molecule types
  S()
  E()
  P()
end molecule types
begin seed species
  S() 30
  E() 50
  P() 0
end seed species
begin observables
  Molecules S_obs S()
  Molecules E_obs E()
  Molecules P_obs P()
end observables
begin reaction rules
  0 -> P() MM(kcat, Km, S_obs, E_obs)
end reaction rules
end model
"""
    m = cpp.parse_string(src)
    net = cpp.generate_network(m)
    ode_val = float(
        cpp.simulate_ode(m, net, t_end=1.0, n_steps=4)["observables"]["P_obs"][-1]
    )
    psa_vals = [
        float(
            cpp.simulate_psa(m, net, t_end=1.0, n_steps=4, poplevel=5.0, seed=1 + i)[
                "observables"
            ]["P_obs"][-1]
        )
        for i in range(120)
    ]
    _assert_ensemble_close(psa_vals, ode_val, min_tol=3.0)


def test_r2_stoch_02_and_03_mm_km_zero_psa_and_batch_gpu() -> None:
    """R2-STOCH-02 & R2-STOCH-03: Km == 0 tight-binding MM works in PSA and BatchSSA GPU."""
    src_2arg = """begin model
begin parameters
  kcat 2.0
  Km 0.0
end parameters
begin molecule types
  S()
  E()
  P()
end molecule types
begin seed species
  S() 30
  E() 50
  P() 0
end seed species
begin observables
  Molecules P_obs P()
end observables
begin reaction rules
  S() + E() -> P() + E() MM(kcat, Km)
end reaction rules
end model
"""
    src_4arg = """begin model
begin parameters
  kcat 2.0
  Km 0.0
end parameters
begin molecule types
  S()
  E()
  P()
end molecule types
begin seed species
  S() 30
  E() 50
  P() 0
end seed species
begin observables
  Molecules S_obs S()
  Molecules E_obs E()
  Molecules P_obs P()
end observables
begin reaction rules
  0 -> P() MM(kcat, Km, S_obs, E_obs)
end reaction rules
end model
"""
    t_end = 0.5
    gpu_backend = _usable_batch_gpu_backend()
    for label, src in (("2arg", src_2arg), ("4arg", src_4arg)):
        m = cpp.parse_string(src)
        net = cpp.generate_network(m)
        ode_val = float(
            cpp.simulate_ode(m, net, t_end=t_end, n_steps=4)["observables"]["P_obs"][-1]
        )
        psa_vals = [
            float(
                cpp.simulate_psa(
                    m, net, t_end=t_end, n_steps=4, poplevel=5.0, seed=10 + i
                )["observables"]["P_obs"][-1]
            )
            for i in range(120)
        ]
        _assert_ensemble_close(psa_vals, ode_val, min_tol=1.5)

        bcpu = cpp.simulate_batch_ssa_cpu(
            m, net, batch_size=200, t_end=t_end, n_steps=4, base_seed=1
        )
        assert abs(float(bcpu["observable_means"]["P_obs"][-1]) - ode_val) < 1.5, label
        if gpu_backend is not None:
            bgpu = cpp.simulate_batch_ssa_gpu(
                m,
                net,
                batch_size=200,
                t_end=t_end,
                n_steps=4,
                base_seed=1,
                backend=gpu_backend,
            )
            assert (
                abs(float(bgpu["observable_means"]["P_obs"][-1]) - ode_val) < 1.5
            ), label


def test_r2_stoch_06_batch_gpu_rejects_2arg_sat_in_function() -> None:
    """R2-STOCH-06: BatchVmCompiler rejects invalid 2-arg Sat(k0, K) inside functions."""
    src = """begin model
begin molecule types
  A()
  B()
end molecule types
begin seed species
  A() 10
  B() 0
end seed species
begin observables
  Molecules B_obs B()
end observables
begin functions
  f_sat() = Sat(5.0, 2.0)
end functions
begin reaction rules
  0 -> B() f_sat()
end reaction rules
end model
"""
    m = cpp.parse_string(src)
    net = cpp.generate_network(m)
    with pytest.raises(RuntimeError):
        cpp.simulate_batch_ssa_cpu(
            m, net, batch_size=8, t_end=1.0, n_steps=2, base_seed=1
        )
    gpu_backend = _usable_batch_gpu_backend()
    if gpu_backend is not None:
        with pytest.raises(RuntimeError, match="Sat\\(\\) requires 3 arguments"):
            cpp.simulate_batch_ssa_gpu(
                m,
                net,
                batch_size=8,
                t_end=1.0,
                n_steps=2,
                base_seed=1,
                backend=gpu_backend,
            )


def test_r2_nfnext_01_gpu_3copy_4copy_duplicate_sites() -> None:
    """R2-NFNEXT-01: 3/4-copy duplicate sites mixing modified & unmodified sites match ODE on CPU and handle GPU cleanly."""
    partial_unmod_cases = [
        (
            "G1_3copy_1mod_1unmod",
            """begin model
begin parameters
  k 0.2
end parameters
begin molecule types
  A(b~0~1,b~0~1,b~0~1)
end molecule types
begin seed species
  A(b~0,b~0,b~0) 20
end seed species
begin observables
  Molecules A1 A(b~1)
end observables
begin reaction rules
  A(b~0,b~0) -> A(b~1,b~0) k
end reaction rules
end model""",
            "A1",
        ),
        (
            "G2_4copy_1mod_1unmod",
            """begin model
begin parameters
  k 0.2
end parameters
begin molecule types
  A(b~0~1,b~0~1,b~0~1,b~0~1)
end molecule types
begin seed species
  A(b~0,b~0,b~0,b~0) 20
end seed species
begin observables
  Molecules A1 A(b~1)
end observables
begin reaction rules
  A(b~0,b~0) -> A(b~1,b~0) k
end reaction rules
end model""",
            "A1",
        ),
        (
            "G3_4copy_2mod_1unmod",
            """begin model
begin parameters
  k 0.1
end parameters
begin molecule types
  A(b~0~1,b~0~1,b~0~1,b~0~1)
end molecule types
begin seed species
  A(b~0,b~0,b~0,b~0) 20
end seed species
begin observables
  Molecules A1 A(b~1)
end observables
begin reaction rules
  A(b~0,b~0,b~0) -> A(b~1,b~1,b~0) k
end reaction rules
end model""",
            "A1",
        ),
        (
            "G4_3copy_1bond_1free",
            """begin model
begin parameters
  k 0.5
end parameters
begin molecule types
  A(b,b,b)
  B(a)
  C()
end molecule types
begin seed species
  A(b!1,b,b).B(a!1) 20
end seed species
begin observables
  Molecules Ctot C()
end observables
begin reaction rules
  A(b!1,b).B(a!1) -> A(b!1,b).B(a!1) + C() k
end reaction rules
end model""",
            "Ctot",
        ),
        (
            "G5_3copy_deletemolecules_complex",
            """begin model
begin parameters
  k 0.5
end parameters
begin molecule types
  A(b,b,b)
  B(a)
end molecule types
begin seed species
  A(b!1,b,b).B(a!1) 20
end seed species
begin observables
  Molecules Bfree B(a)
end observables
begin reaction rules
  A(b!1,b).B(a!1) -> B(a) k DeleteMolecules
end reaction rules
end model""",
            "Bfree",
        ),
        (
            "G6_3copy_bind_unmod_free",
            """begin model
begin parameters
  kf 0.05
end parameters
begin molecule types
  A(b,b,b)
  B(a)
end molecule types
begin seed species
  A(b,b,b) 20
  B(a) 20
end seed species
begin observables
  Molecules AB A(b!1).B(a!1)
end observables
begin reaction rules
  A(b,b) + B(a) -> A(b!1,b).B(a!1) kf
end reaction rules
end model""",
            "AB",
        ),
    ]

    gpu_backend = _usable_nfnext_gpu_backend()
    for name, src, obs in partial_unmod_cases:
        m = cpp.parse_string(src)
        net = cpp.generate_network(m)
        ode_val = float(
            cpp.simulate_ode(m, net, t_end=1.0, n_steps=5)["observables"][obs][-1]
        )
        cpu_vals = [
            float(
                cpp.simulate_nfnext(m, [0.0, 1.0], seed=200 + i)["observables"][obs][-1]
            )
            for i in range(120)
        ]
        _assert_ensemble_close(cpu_vals, ode_val, min_tol=1.0)
        if gpu_backend is not None:
            with pytest.raises(RuntimeError, match="outside GPU graph kernel slice"):
                cpp.simulate_nfnext_gpu(
                    m,
                    sample_times=[0.0, 1.0],
                    seed=400,
                    batch_size=32,
                    backend=gpu_backend,
                    mode="graph",
                )

    # Full-constrained 3-copy rules (with 2 identically constrained unmodified sites) must run on BOTH CPU & GPU!
    # 1) Unimolecular state flip (compare against exact analytical Markov expectation 20*(1 - exp(-3*k*t)))
    full_3copy_src = """begin model
begin parameters
  k 0.2
end parameters
begin molecule types
  A(b~0~1,b~0~1,b~0~1)
end molecule types
begin seed species
  A(b~0,b~0,b~0) 20
end seed species
begin observables
  Molecules A1 A(b~1)
end observables
begin reaction rules
  A(b~0,b~0,b~0) -> A(b~1,b~0,b~0) k
end reaction rules
end model"""
    m_full = cpp.parse_string(full_3copy_src)
    analytic_full = 20.0 * (1.0 - math.exp(-3.0 * 0.2 * 1.0))
    cpu_full = [
        float(
            cpp.simulate_nfnext(m_full, [0.0, 1.0], seed=500 + i)["observables"]["A1"][
                -1
            ]
        )
        for i in range(120)
    ]
    _assert_ensemble_close(cpu_full, analytic_full, min_tol=1.0)
    if gpu_backend is not None:
        g_full = cpp.simulate_nfnext_gpu(
            m_full,
            sample_times=[0.0, 1.0],
            seed=501,
            batch_size=400,
            backend=gpu_backend,
            mode="graph",
        )
        _assert_ensemble_close(
            np.asarray(g_full["observables"]["A1"], dtype=float)[:, -1], analytic_full
        )

    # 2) Bimolecular 3-copy binding (ODE == CPU == GPU)
    full_3copy_bond_src = """begin model
begin parameters
  kf 0.05
end parameters
begin molecule types
  A(b~0~1,b~0~1,b~0~1)
  B(a)
end molecule types
begin seed species
  A(b~0,b~0,b~0) 20
  B(a) 20
end seed species
begin observables
  Molecules AB A(b!1).B(a!1)
end observables
begin reaction rules
  A(b~0,b~0,b~0) + B(a) -> A(b~0!1,b~0,b~0).B(a!1) kf
end reaction rules
end model"""
    m_full_b = cpp.parse_string(full_3copy_bond_src)
    net_full_b = cpp.generate_network(m_full_b)
    ode_full_b = float(
        cpp.simulate_ode(m_full_b, net_full_b, t_end=1.0, n_steps=5)["observables"][
            "AB"
        ][-1]
    )
    cpu_full_b = [
        float(
            cpp.simulate_nfnext(m_full_b, [0.0, 1.0], seed=520 + i)["observables"][
                "AB"
            ][-1]
        )
        for i in range(120)
    ]
    _assert_ensemble_close(cpu_full_b, ode_full_b, min_tol=1.0)
    if gpu_backend is not None:
        g_full_b = cpp.simulate_nfnext_gpu(
            m_full_b,
            sample_times=[0.0, 1.0],
            seed=521,
            batch_size=400,
            backend=gpu_backend,
            mode="graph",
        )
        _assert_ensemble_close(
            np.asarray(g_full_b["observables"]["AB"], dtype=float)[:, -1], ode_full_b
        )


def test_r2_nfnext_02_pure_context_catalyst_per_complex() -> None:
    """R2-NFNEXT-02: Pure-context catalysts count once per complex on CPU NFnext and fail closed on GPU."""
    cases = [
        (
            "C1_synth_B_dimer",
            """begin model
begin parameters
  k 0.5
end parameters
begin molecule types
  B(a,c)
  C()
end molecule types
begin seed species
  B(a,c!1).B(a,c!1) 10
end seed species
begin observables
  Molecules Ctot C()
end observables
begin reaction rules
  B(a) -> B(a) + C() k
end reaction rules
end model""",
            "Ctot",
        ),
        (
            "C2_state_change_B_dimer",
            """begin model
begin parameters
  k 0.05
end parameters
begin molecule types
  A(x~0~1)
  B(a,c)
end molecule types
begin seed species
  A(x~0) 20
  B(a,c!1).B(a,c!1) 10
end seed species
begin observables
  Molecules A1 A(x~1)
end observables
begin reaction rules
  A(x~0) + B(a) -> A(x~1) + B(a) k
end reaction rules
end model""",
            "A1",
        ),
        (
            "C3_destroy_other_B_dimer",
            """begin model
begin parameters
  k 0.05
end parameters
begin molecule types
  A(b)
  B(a,c)
end molecule types
begin seed species
  A(b) 20
  B(a,c!1).B(a,c!1) 10
end seed species
begin observables
  Molecules Atot A()
end observables
begin reaction rules
  A(b) + B(a) -> B(a) k
end reaction rules
end model""",
            "Atot",
        ),
        (
            "C4_BCB_trimer",
            """begin model
begin parameters
  k 0.05
end parameters
begin molecule types
  A(x~0~1)
  B(a,c)
  C(b,b)
end molecule types
begin seed species
  A(x~0) 20
  B(a,c!1).C(b!1,b!2).B(a,c!2) 10
end seed species
begin observables
  Molecules A1 A(x~1)
end observables
begin reaction rules
  A(x~0) + B(a) -> A(x~1) + B(a) k
end reaction rules
end model""",
            "A1",
        ),
    ]
    gpu_backend = _usable_nfnext_gpu_backend()
    for name, src, obs in cases:
        m = cpp.parse_string(src)
        net = cpp.generate_network(m)
        ode_val = float(
            cpp.simulate_ode(m, net, t_end=1.0, n_steps=5)["observables"][obs][-1]
        )
        cpu_vals = [
            float(
                cpp.simulate_nfnext(m, [0.0, 1.0], seed=600 + i)["observables"][obs][-1]
            )
            for i in range(160)
        ]
        _assert_ensemble_close(cpu_vals, ode_val, min_tol=1.0)
        if gpu_backend is not None:
            with pytest.raises(RuntimeError, match="outside GPU graph kernel slice"):
                cpp.simulate_nfnext_gpu(
                    m,
                    sample_times=[0.0, 1.0],
                    seed=650,
                    batch_size=32,
                    backend=gpu_backend,
                    mode="graph",
                )


def test_r2_nfnext_03_partial_deletion_without_deletemolecules_refused() -> None:
    """R2-NFNEXT-03: Partial pattern deletion without DeleteMolecules fails closed on CPU & GPU."""
    src = """begin model
begin parameters
  k 0.5
end parameters
begin molecule types
  A(b,c)
  B(a)
  C(a)
end molecule types
begin seed species
  A(b!1,c!2).B(a!1).C(a!2) 20
end seed species
begin observables
  Molecules Cfree C(a)
end observables
begin reaction rules
  A(b!1).B(a!1) -> B(a) k
end reaction rules
end model
"""
    m = cpp.parse_string(src)
    with pytest.raises(RuntimeError, match="DeleteMolecules"):
        cpp.simulate_nfnext(m, [0.0, 1.0], seed=1)
    gpu_backend = _usable_nfnext_gpu_backend()
    if gpu_backend is not None:
        with pytest.raises(RuntimeError, match="DeleteMolecules"):
            cpp.simulate_nfnext_gpu(
                m,
                sample_times=[0.0, 1.0],
                seed=1,
                batch_size=16,
                backend=gpu_backend,
                mode="graph",
            )


def test_r2_nfnext_04_cbngl_multimol_pattern_prefers_2d_compartment() -> None:
    """R2-NFNEXT-04: Multi-molecule reactant pattern without @COMP: prefix uses 2D surface volume."""
    src = """begin model
begin parameters
  kf 0.5
end parameters
begin compartments
  EC 3 10
  PM 2 2 EC
  CP 3 5 PM
end compartments
begin molecule types
  A(b)
  B(a,c)
  C(a)
end molecule types
begin seed species
  A(b!1)@EC.B(a!1,c)@PM 20
  C(a)@PM 20
end seed species
begin observables
  Molecules ABC B(c!1).C(a!1)
end observables
begin reaction rules
  A(b!1)@EC.B(a!1,c)@PM + C(a)@PM -> A(b!1)@EC.B(a!1,c!2)@PM.C(a!2)@PM kf
end reaction rules
end model
"""
    m = cpp.parse_string(src)
    net = cpp.generate_network(m)
    ode_val = float(
        cpp.simulate_ode(m, net, t_end=1.0, n_steps=5)["observables"]["ABC"][-1]
    )
    cpu_vals = [
        float(
            cpp.simulate_nfnext(m, [0.0, 1.0], seed=700 + i)["observables"]["ABC"][-1]
        )
        for i in range(160)
    ]
    _assert_ensemble_close(cpu_vals, ode_val, min_tol=1.0)


def test_r2_core_10_nfnext_move_connected_prefix_3d_and_invalid_surface() -> None:
    """R2-CORE-10: NFnext transports @CP:R(l!1) -> @EC:R(l!1) MoveConnected and rejects invalid R(l!1)@PM -> R(l!1)@EM MoveConnected."""
    pref_3d = """begin model
begin compartments
  EC 3 1
  PM 2 0.1 EC
  CP 3 0.5 PM
end compartments
begin molecule types
  R(l)
  L(r,k)
  K(l)
end molecule types
begin seed species
  @CP:R(l!1).L(r!1,k!2)@CP.K(l!2)@EC 100
end seed species
begin observables
  Molecules R_EC R()@EC
  Molecules L_EC L()@EC
  Molecules K_EC K()@EC
end observables
begin reaction rules
  R1: @CP:R(l!1) -> @EC:R(l!1) 1.0 MoveConnected
end reaction rules
end model
"""
    m1 = cpp.parse_string(pref_3d)
    net1 = cpp.generate_network(m1)
    ode1 = cpp.simulate_ode(m1, net1, t_end=1.0, n_steps=2)["observables"]
    nfn1 = [
        cpp.simulate_nfnext(m1, [0.0, 1.0], seed=800 + i)["observables"]
        for i in range(60)
    ]
    _assert_ensemble_close(
        [float(r["R_EC"][-1]) for r in nfn1], float(ode1["R_EC"][-1]), min_tol=3.0
    )
    _assert_ensemble_close(
        [float(r["L_EC"][-1]) for r in nfn1], float(ode1["L_EC"][-1]), min_tol=3.0
    )
    assert all(float(r["K_EC"][-1]) == 100.0 for r in nfn1)

    mb_invalid = """begin model
begin compartments
  EC 3 1
  PM 2 0.1 EC
  CP 3 0.5 PM
  EM 2 0.05 CP
end compartments
begin molecule types
  R(l)
  L(r,k)
  K(l)
end molecule types
begin seed species
  @PM:R(l!1).L(r!1,k!2)@EC.K(l!2)@PM 100
end seed species
begin observables
  Molecules R_EM R()@EM
  Molecules K_EM K()@EM
  Molecules L_EM L()@EM
  Molecules L_EC L()@EC
end observables
begin reaction rules
  R1: R(l!1)@PM -> R(l!1)@EM 1.0 MoveConnected
end reaction rules
end model
"""
    m2 = cpp.parse_string(mb_invalid)
    net2 = cpp.generate_network(m2)
    ode2 = cpp.simulate_ode(m2, net2, t_end=1.0, n_steps=2)["observables"]
    assert float(ode2["R_EM"][-1]) == 0.0
    nfn2 = cpp.simulate_nfnext(m2, [0.0, 1.0], seed=1)["observables"]
    assert float(nfn2["R_EM"][-1]) == 0.0
    assert float(nfn2["K_EM"][-1]) == 0.0
    assert float(nfn2["L_EM"][-1]) == 0.0
    assert float(nfn2["L_EC"][-1]) == 100.0


def test_r2_core_11_nfnext_runtime_arrhenius_fast_and_exact(tmp_path: Path) -> None:
    """R2-CORE-11: NFnext runtime Arrhenius preserves exact equilibrium without >500x slowdown."""
    bng_cpp = _find_bng_cpp()
    # 1. Performance + conservation check on 100 A(b,b) + 200 B(a)
    src_perf = """begin model
begin parameters
  phi 0.5
  Ea0 0.0
  G_b -1.2
  G_pair -0.5
end parameters
begin molecule types
  A(b,b)
  B(a)
end molecule types
begin seed species
  A(b,b) 100
  B(a) 200
end seed species
begin observables
  Molecules A2 A(b!+,b!+)
end observables
begin energy patterns
  A(b!1).B(a!1) G_b
  A(b!1,b!2).B(a!1).B(a!2) G_pair
end energy patterns
begin reaction rules
  R1: A(b) + B(a) <-> A(b!1).B(a!1) Arrhenius(phi, Ea0)
end reaction rules
end model
simulate({method=>"nfnext",t_end=>1.0,n_steps=>2,seed=>1,prefix=>"arrh_perf"})
"""
    bngl_path = tmp_path / "arrh_perf.bngl"
    bngl_path.write_text(src_perf, encoding="utf-8")
    env = dict(os.environ)
    env["BNG_NFSIM_GENERAL_ENERGY"] = "1"
    env["OMP_NUM_THREADS"] = "1"
    env["OPENBLAS_NUM_THREADS"] = "1"
    t0 = time.perf_counter()
    res = subprocess.run(
        [str(bng_cpp), str(bngl_path)],
        cwd=tmp_path,
        env=env,
        capture_output=True,
        text=True,
        timeout=10,
    )
    elapsed = time.perf_counter() - t0
    assert res.returncode == 0, res.stderr
    assert (
        elapsed < 8.0
    ), f"NFnext runtime Arrhenius took {elapsed:.3f}s (expected < 8.0s)"
    _, rows = _read_gdat(tmp_path / "arrh_perf.gdat")
    assert rows[-1][1] > 50.0

    # 2. Exact thermodynamic parity against ODE on cooperative 2-site binding
    src_eq = """begin model
begin parameters
  phi 0.3
  Ea0 0.2
  G_b -1.2
  G_pair -0.5
end parameters
begin molecule types
  A(b,b)
  B(a)
end molecule types
begin seed species
  A(b,b) 20
  B(a) 40
end seed species
begin observables
  Molecules A1 A(b!+,b)
  Molecules A2 A(b!+,b!+)
end observables
begin energy patterns
  A(b!1).B(a!1) G_b
  A(b!1,b!2).B(a!1).B(a!2) G_pair
end energy patterns
begin reaction rules
  R1: A(b) + B(a) <-> A(b!1).B(a!1) Arrhenius(phi, Ea0)
end reaction rules
end model
"""
    old_ge = os.environ.get("BNG_NFSIM_GENERAL_ENERGY")
    os.environ["BNG_NFSIM_GENERAL_ENERGY"] = "1"
    try:
        m = cpp.parse_string(src_eq)
        net = cpp.generate_network(m)
        ode_obs = cpp.simulate_ode(m, net, t_end=5.0, n_steps=10)["observables"]
        ode_a1 = float(ode_obs["A1"][-1])
        ode_a2 = float(ode_obs["A2"][-1])
        nfn_a1 = []
        nfn_a2 = []
        for i in range(60):
            r = cpp.simulate_nfnext(m, [0.0, 5.0], seed=900 + i)["observables"]
            nfn_a1.append(float(r["A1"][-1]))
            nfn_a2.append(float(r["A2"][-1]))
        _assert_ensemble_close(nfn_a1, ode_a1, min_tol=1.0)
        _assert_ensemble_close(nfn_a2, ode_a2, min_tol=1.0)
    finally:
        if old_ge is None:
            os.environ.pop("BNG_NFSIM_GENERAL_ENERGY", None)
        else:
            os.environ["BNG_NFSIM_GENERAL_ENERGY"] = old_ge

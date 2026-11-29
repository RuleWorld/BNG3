"""Round 3 regression tests for BatchSsa (CPU/GPU/JAX-flatten) and NFnext (CPU/GPU).

Covers:
  - R3-STOCH-01: BatchVmCompiler guards S <= 0 -> 0 in Hill(Vmax, Kh, n, S) for n = 0, < 0, > 0
  - R3-SEC-02: BatchSsa CPU/GPU/jax_ssa_flatten reject NaN, Inf, and negative initial populations
  - R3-NFNEXT-01: NfnextGpuBackend includes Bind actions on created product nodes in typeCanBeBound
  - R3-NFNEXT-02: NFnext preserves 2D prefix compartments (@PM:A()) on created product molecules
  - R3-NFNEXT-03: NFnext propagates surface_transports in passesProductFilters
  - R3-NFNEXT-04: NFnext evaluates reactant and product filters on population-only rules
  - R3-NFNEXT-05: NFnext canonicalizes interchangeable MatchOnce complex IDs in mixedLumped and per-pattern MatchOnce
"""

from __future__ import annotations

import math
import os
import shutil
import subprocess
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


def _make_hill_bngl(
    n_val: str, init_a: int, expr: str = "Hill(Vmax, Kh, n, ObsA)"
) -> str:
    return f"""begin model
begin parameters
  Vmax 10.0
  Kh 5.0
  n {n_val}
end parameters
begin molecule types
  A()
  B()
end molecule types
begin seed species
  A() {init_a}
  B() 1
end seed species
begin observables
  Molecules ObsA A()
end observables
begin functions
  fRate() = {expr}
end functions
begin reaction rules
  B() -> A() + B() fRate()
end reaction rules
end model
"""


def test_r3_stoch_01_batch_vm_hill_nonpositive_s() -> None:
    """R3-STOCH-01: Hill(Vmax, Kh, n, S) returns 0 for S <= 0 across CPU/GPU for n=0, <0, >0."""
    gpu_backend = _usable_batch_gpu_backend()

    cases = [
        ("n0_s0", "0.0", 0, "Hill(Vmax, Kh, n, ObsA)", 0.0),
        ("n_neg_s0", "-2.0", 0, "Hill(Vmax, Kh, n, ObsA)", 0.0),
        ("n_pos_s_neg", "2.0", 1, "Hill(Vmax, Kh, n, ObsA - 2)", 1.0),
    ]
    for label, n_val, init_a, expr, exact in cases:
        m = cpp.parse_string(_make_hill_bngl(n_val, init_a, expr))
        net = cpp.generate_network(m)
        ode_val = float(
            cpp.simulate_ode(m, net, t_end=3.0, n_steps=4)["observables"]["ObsA"][-1]
        )
        assert abs(ode_val - exact) < 1e-12, label
        cpu_res = cpp.simulate_batch_ssa_cpu(
            m, net, batch_size=200, t_end=3.0, n_steps=4, base_seed=1
        )
        assert float(cpu_res["observable_means"]["ObsA"][-1]) == exact, label
        if gpu_backend is not None:
            gpu_res = cpp.simulate_batch_ssa_gpu(
                m,
                net,
                batch_size=200,
                t_end=3.0,
                n_steps=4,
                base_seed=1,
                backend=gpu_backend,
            )
            assert float(gpu_res["observable_means"]["ObsA"][-1]) == exact, label

    # Positive substrate S > 0 still matches ODE/CPU on GPU.
    m_pos = cpp.parse_string(_make_hill_bngl("2.0", 5, "Hill(Vmax, Kh, n, ObsA)"))
    net_pos = cpp.generate_network(m_pos)
    ode_pos = float(
        cpp.simulate_ode(m_pos, net_pos, t_end=1.0, n_steps=4)["observables"]["ObsA"][
            -1
        ]
    )
    cpu_pos = cpp.simulate_batch_ssa_cpu(
        m_pos, net_pos, batch_size=400, t_end=1.0, n_steps=4, base_seed=7
    )
    assert abs(float(cpu_pos["observable_means"]["ObsA"][-1]) - ode_pos) < 0.8
    if gpu_backend is not None:
        gpu_pos = cpp.simulate_batch_ssa_gpu(
            m_pos,
            net_pos,
            batch_size=400,
            t_end=1.0,
            n_steps=4,
            base_seed=7,
            backend=gpu_backend,
        )
        assert abs(float(gpu_pos["observable_means"]["ObsA"][-1]) - ode_pos) < 0.8


@pytest.mark.parametrize("bad_amount", ["0/0", "1/0", "-1/0", "-5", "-0.5"])
def test_r3_sec_02_batch_ssa_rejects_invalid_initial_populations(
    bad_amount: str,
) -> None:
    """R3-SEC-02: BatchSsa CPU, GPU, and jax_ssa_flatten reject NaN, Inf, and negative seeds."""
    src = f"""begin model
begin parameters
  p {bad_amount}
end parameters
begin molecule types
  A()
end molecule types
begin seed species
  A() p
end seed species
begin observables
  Molecules A_obs A()
end observables
begin reaction rules
  0 -> A() 1.0
end reaction rules
end model
"""
    m = cpp.parse_string(src)
    net = cpp.generate_network(m)

    for threads in (1, 2):
        with pytest.raises(RuntimeError, match="finite and non-negative"):
            cpp.simulate_batch_ssa_cpu(
                m, net, batch_size=2, t_end=1.0, n_steps=2, threads=threads
            )

    with pytest.raises(RuntimeError, match="finite and non-negative"):
        cpp.jax_ssa_flatten(m, net)

    gpu_backend = _usable_batch_gpu_backend()
    if gpu_backend is not None:
        with pytest.raises(RuntimeError, match="finite and non-negative"):
            cpp.simulate_batch_ssa_gpu(
                m, net, batch_size=2, t_end=1.0, n_steps=2, backend=gpu_backend
            )


def test_r3_nfnext_01_gpu_created_dimer_catalyst(tmp_path: Path) -> None:
    """R3-NFNEXT-01: GPU graph backend accounts for Bind actions between created product nodes."""
    src = """begin model
begin molecule types
  C()
  E(a)
  S(y~0~1)
end molecule types
begin species
  C() 10
  S(y~0) 100
end species
begin observables
  Molecules S1 S(y~1)
  Molecules E_tot E()
end observables
begin reaction rules
  C() -> C() + E(a!1).E(a!1) 10.0
  E() + S(y~0) -> E() + S(y~1) 0.05
end reaction rules
end model
"""
    model_path = tmp_path / "r3_nfnext_01.bngl"
    model_path.write_text(src, encoding="utf-8")

    ode_res = bionetgen.load(model_path.as_posix()).simulate(
        method="ode", t_end=0.2, n_steps=10
    )
    ode_s1 = float(ode_res.observables["S1"][-1])

    cpu_vals = [
        float(
            bionetgen.load(model_path.as_posix())
            .simulate(method="nfnext", t_end=0.2, n_steps=10, seed=100 + i)
            .observables["S1"][-1]
        )
        for i in range(40)
    ]
    _assert_ensemble_close(cpu_vals, ode_s1, min_tol=2.0)

    gpu_backend = _usable_nfnext_gpu_backend()
    if gpu_backend is not None:
        sample_times = np.linspace(0.0, 0.2, 11).tolist()
        with pytest.raises(RuntimeError, match="pure-context complex catalyst"):
            bionetgen.load(model_path.as_posix()).simulate_nfnext_gpu(
                sample_times,
                seed=100,
                batch_size=16,
                backend=gpu_backend,
                mode="graph",
            )


def test_r3_nfnext_02_2d_prefix_compartment_created_products(tmp_path: Path) -> None:
    """R3-NFNEXT-02: 2D prefix compartments (@PM:A()) are preserved on created products."""
    src = """begin model
begin compartments
  EC 3 10
  PM 2 1 EC
  CP 3 5 PM
end compartments
begin molecule types
  A()
  B()
end molecule types
begin species
  B()@CP 10
end species
begin observables
  Molecules A_PM @PM:A()
  Molecules A_EC @EC:A()
  Molecules A_CP @CP:A()
end observables
begin reaction rules
  0 -> @PM:A() 1.0
  B()@CP -> B()@CP + @PM:A() 0.05
end reaction rules
end model
"""
    model_path = tmp_path / "r3_nfnext_02.bngl"
    model_path.write_text(src, encoding="utf-8")

    ode_res = bionetgen.load(model_path.as_posix()).simulate(
        method="ode", t_end=1.0, n_steps=10
    )
    ode_pm = float(ode_res.observables["A_PM"][-1])

    vals_pm: list[float] = []
    for i in range(40):
        res = bionetgen.load(model_path.as_posix()).simulate(
            method="nfnext", t_end=1.0, n_steps=10, seed=100 + i
        )
        assert float(res.observables["A_EC"][-1]) == 0.0
        assert float(res.observables["A_CP"][-1]) == 0.0
        vals_pm.append(float(res.observables["A_PM"][-1]))
    _assert_ensemble_close(vals_pm, ode_pm, min_tol=0.6)

    cli_bngl = tmp_path / "r3_nfnext_02_cli.bngl"
    cli_bngl.write_text(
        src
        + '\nsimulate({method=>"nfnext", t_end=>1.0, n_steps=>10, seed=>7, prefix=>"r3_nfn02"})\n',
        encoding="utf-8",
    )
    proc = subprocess.run(
        [
            _find_bng_cpp().as_posix(),
            "--outdir",
            tmp_path.as_posix(),
            cli_bngl.as_posix(),
        ],
        capture_output=True,
        text=True,
        check=False,
    )
    assert proc.returncode == 0, proc.stderr
    headers, rows = _read_gdat(tmp_path / "r3_nfn02.gdat")
    idx_pm = headers.index("A_PM")
    idx_ec = headers.index("A_EC")
    idx_cp = headers.index("A_CP")
    assert rows[-1][idx_pm] >= 0.0
    assert rows[-1][idx_ec] == 0.0
    assert rows[-1][idx_cp] == 0.0


def test_r3_nfnext_03_surface_transport_product_filters(tmp_path: Path) -> None:
    """R3-NFNEXT-03: passesProductFilters propagates surface_transports for bound cargo."""
    base = """begin model
begin compartments
  EC 3 10
  PM 2 1 EC
  CP 3 5 PM
  EM 2 0.5 CP
  EN 3 2 EM
end compartments
begin molecule types
  R(l)
  L(r)
end molecule types
begin species
  R(l!1)@PM.L(r!1)@EC 50
end species
begin observables
  Molecules R_EM R()@EM
  Molecules L_EN L()@EN
  Molecules L_EC L()@EC
end observables
begin reaction rules
  {rule}
end reaction rules
end model
"""
    inc_path = tmp_path / "r3_nfnext_03_inc.bngl"
    inc_path.write_text(
        base.format(rule="@PM:R() -> @EM:R() 1.0 include_products(1, L()@EN)"),
        encoding="utf-8",
    )
    ode_res = bionetgen.load(inc_path.as_posix()).simulate(
        method="ode", t_end=1.0, n_steps=10
    )
    ode_r_em = float(ode_res.observables["R_EM"][-1])
    ode_l_en = float(ode_res.observables["L_EN"][-1])
    ode_l_ec = float(ode_res.observables["L_EC"][-1])

    r_em_vals: list[float] = []
    l_en_vals: list[float] = []
    l_ec_vals: list[float] = []
    for i in range(40):
        res = bionetgen.load(inc_path.as_posix()).simulate(
            method="nfnext", t_end=1.0, n_steps=10, seed=200 + i
        )
        r_em_vals.append(float(res.observables["R_EM"][-1]))
        l_en_vals.append(float(res.observables["L_EN"][-1]))
        l_ec_vals.append(float(res.observables["L_EC"][-1]))
    _assert_ensemble_close(r_em_vals, ode_r_em, min_tol=2.0)
    _assert_ensemble_close(l_en_vals, ode_l_en, min_tol=2.0)
    _assert_ensemble_close(l_ec_vals, ode_l_ec, min_tol=2.0)

    exc_path = tmp_path / "r3_nfnext_03_exc.bngl"
    exc_path.write_text(
        base.format(rule="@PM:R() -> @EM:R() 1.0 exclude_products(1, L()@EN)"),
        encoding="utf-8",
    )
    exc_res = bionetgen.load(exc_path.as_posix()).simulate(
        method="nfnext", t_end=1.0, n_steps=10, seed=201
    )
    assert float(exc_res.observables["R_EM"][-1]) == 0.0
    assert float(exc_res.observables["L_EN"][-1]) == 0.0
    assert float(exc_res.observables["L_EC"][-1]) == 50.0


def test_r3_nfnext_04_population_only_rules_with_filters(tmp_path: Path) -> None:
    """R3-NFNEXT-04: Population-only rules evaluate reactant and product filters."""
    template = """begin model
begin molecule types
  A()
  P()
end molecule types
begin population types
  A_pop()
end population types
begin population maps
  A() -> A_pop() 0.0
end population maps
begin species
  A_pop() 20
end species
begin observables
  Molecules P_obs P()
  Molecules A_obs A_pop()
end observables
begin reaction rules
  {rule}
end reaction rules
end model
"""
    for idx, (rule_str, should_fire) in enumerate(
        [
            ("A_pop() -> P() 1.0 include_reactants(1, A_pop())", True),
            ("A_pop() -> P() 1.0 exclude_reactants(1, A_pop())", False),
            ("A_pop() -> P() 1.0 include_products(1, P())", True),
            ("A_pop() -> P() 1.0 exclude_products(1, P())", False),
        ]
    ):
        p = tmp_path / f"r3_nfnext_04_{idx}.bngl"
        p.write_text(template.format(rule=rule_str), encoding="utf-8")
        if should_fire:
            ode_res = bionetgen.load(p.as_posix()).simulate(
                method="ode", t_end=1.0, n_steps=10
            )
            ode_p = float(ode_res.observables["P_obs"][-1])
            vals = [
                float(
                    bionetgen.load(p.as_posix())
                    .simulate(method="nfnext", t_end=1.0, n_steps=10, seed=300 + i)
                    .observables["P_obs"][-1]
                )
                for i in range(40)
            ]
            _assert_ensemble_close(vals, ode_p, min_tol=1.5)
        else:
            res = bionetgen.load(p.as_posix()).simulate(
                method="nfnext", t_end=1.0, n_steps=10, seed=300
            )
            assert float(res.observables["P_obs"][-1]) == 0.0
            assert float(res.observables["A_obs"][-1]) == 20.0


def test_r3_nfnext_05_matchonce_interchangeable_complex_order(tmp_path: Path) -> None:
    """R3-NFNEXT-05: MatchOnce deduplicates interchangeable complex pairs in mixedLumped and per-pattern MatchOnce."""
    mixed_interleaved = """begin model
begin molecule types
  E(a,b~0~1,c)
  S(x~0~1)
  A()
end molecule types
begin population types
  P_pop()
end population types
begin population maps
  A() -> P_pop() 0.0
end population maps
begin species
  P_pop() 1
  E(a,b~0,c) 1
  E(a,b~1,c) 2
  E(a,b~0,c) 1
  S(x~0) 20
end species
begin observables
  Molecules S1 S(x~1)
end observables
begin reaction rules
  E(a,b~0,c) + E(a,b~0,c) -> E(a,b~0,c!1).E(a,b~0,c!1) 1e6
  E(a,b~1,c) + E(a,b~1,c) -> E(a,b~1,c!1).E(a,b~1,c!1) 1e6
  P_pop() + E(a) + E(a) + S(x~0) -> P_pop() + E(a) + E(a) + S(x~1) 0.1 MatchOnce
end reaction rules
end model
"""

    per_pattern_interleaved = """begin model
begin molecule types
  E(a,b~0~1,c)
  S(x~0~1)
end molecule types
begin species
  E(a,b~0,c) 1
  E(a,b~1,c) 2
  E(a,b~0,c) 1
  S(x~0) 20
end species
begin observables
  Molecules S1 S(x~1)
end observables
begin reaction rules
  E(a,b~0,c) + E(a,b~0,c) -> E(a,b~0,c!1).E(a,b~0,c!1) 1e6
  E(a,b~1,c) + E(a,b~1,c) -> E(a,b~1,c!1).E(a,b~1,c!1) 1e6
  E(a) + E(a) + S(x~0) -> E(a) + E(a) + S(x~1) 0.1
end reaction rules
end model
"""

    n_runs = 80
    for label, src in (
        ("mixedLumped_MatchOnce", mixed_interleaved),
        ("per_pattern_MatchOnce", per_pattern_interleaved),
    ):
        p = tmp_path / f"r3_nfnext_05_{label}.bngl"
        p.write_text(src, encoding="utf-8")
        ssa_vals = [
            float(
                bionetgen.load(p.as_posix())
                .simulate(method="ssa", t_end=1.0, n_steps=10, seed=500 + i)
                .observables["S1"][-1]
            )
            for i in range(n_runs)
        ]
        nfnext_vals = [
            float(
                bionetgen.load(p.as_posix())
                .simulate(method="nfnext", t_end=1.0, n_steps=10, seed=500 + i)
                .observables["S1"][-1]
            )
            for i in range(n_runs)
        ]
        ssa_mean = float(np.mean(ssa_vals))
        _assert_ensemble_close(nfnext_vals, ssa_mean, z_max=3.5, min_tol=0.5)

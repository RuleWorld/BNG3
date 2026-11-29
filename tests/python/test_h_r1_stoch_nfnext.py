"""Round 1 regression tests for PSA, PLA, BatchSSA (CPU/GPU), and NFnext (CPU/GPU).

Covers:
  - R1-STOCH-01: PsaSimulator 4-arg Hill(Vmax, Kh, n, S) and 0-reactant 4-arg Hill
  - R1-STOCH-02: PSA/PLA .net prefixed Sat/MM/Hill rate laws (e.g. 0.1*Sat k K)
  - R1-STOCH-03: PlaSimulator fractional reactant mass conservation across ES/clamping/continue
  - R1-STOCH-04: BatchSSA maxSimStepsSpecified preservation across CPU/Metal/CUDA
  - R1-STOCH-05: PlaSimulator/PsaSimulator relative tfun path resolution against sourceDir
  - R1-STOCH-06: PlaConfig::parse fail-closed validation on invalid tokens/keys/values
  - R1-NFNEXT-02: NfnextGpuBackend 2-component DestroyComplex duplicate-site multiplier
  - R1-NFNEXT-03: NFnext unmodified/partially-mentioned duplicate-site symmetry & GPU guard
  - R1-CORPUS-03: NFnext non-negative finite float seed rounding (and negative/Inf rejection)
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


def test_r1_stoch_01_psa_4arg_hill_and_zero_reactant_hill() -> None:
    """R1-STOCH-01: PSA evaluates 4-arg Hill(Vmax, Kh, n, S) using S and supports 0-reactant Hill."""
    # Case 1: S=0, B=100 => rate must be 0.0, not Hill(..., B).
    bngl_s0 = """begin model
begin parameters
  Vmax 50.0
  Kh 10.0
  n 2.0
end parameters
begin molecule types
  S()
  B()
  C()
end molecule types
begin seed species
  S() 0
  B() 100
  C() 0
end seed species
begin observables
  Molecules S_obs S()
  Molecules B_obs B()
  Molecules C_obs C()
end observables
begin reaction rules
  B() -> C() Hill(Vmax, Kh, n, S_obs)
end reaction rules
end model
"""
    m1 = cpp.parse_string(bngl_s0)
    net1 = cpp.generate_network(m1)
    r_psa = cpp.simulate_psa(m1, net1, t_end=2.0, n_steps=4, poplevel=10.0, seed=1)
    assert float(r_psa["observables"]["C_obs"][-1]) == 0.0
    assert float(r_psa["observables"]["B_obs"][-1]) == 100.0

    # Case 2: 0 -> C() Hill(Vmax, Kh, n, S_obs) with S=10 => rate = 50*100/(100+100) = 25.
    bngl_0rxn = """begin model
begin parameters
  Vmax 50.0
  Kh 10.0
  n 2.0
end parameters
begin molecule types
  S()
  C()
end molecule types
begin seed species
  S() 10
  C() 0
end seed species
begin observables
  Molecules S_obs S()
  Molecules C_obs C()
end observables
begin reaction rules
  0 -> C() Hill(Vmax, Kh, n, S_obs)
end reaction rules
end model
"""
    m2 = cpp.parse_string(bngl_0rxn)
    net2 = cpp.generate_network(m2)
    ode_c = float(
        cpp.simulate_ode(m2, net2, t_end=1.0, n_steps=4)["observables"]["C_obs"][-1]
    )
    psa_vals = [
        float(
            cpp.simulate_psa(
                m2, net2, t_end=1.0, n_steps=2, poplevel=10.0, seed=100 + i
            )["observables"]["C_obs"][-1]
        )
        for i in range(60)
    ]
    _assert_ensemble_close(psa_vals, ode_c, min_tol=3.0)


def test_r1_stoch_02_net_prefixed_sat_mm_hill_psa_and_pla(tmp_path: Path) -> None:
    """R1-STOCH-02: .net prefixed Sat/MM/Hill laws run accurately in PSA and fail closed in PLA."""
    bng_cpp = _find_bng_cpp()
    cases = [
        (
            "sat",
            "  k 1.0\n  K 5.0",
            "  A()@EC 100\n  B()@EC 100",
            "@EC:A() + @EC:B() -> @EC:C() Sat(k, K)",
        ),
        (
            "mm",
            "  kcat 2.0\n  Km 5.0",
            "  A()@EC 100\n  B()@EC 100",
            "@EC:A() + @EC:B() -> @EC:B() + @EC:C() MM(kcat, Km)",
        ),
        (
            "hill",
            "  Vmax 50.0\n  Kh 10.0\n  n 2.0",
            "  A()@EC 100",
            "@EC:A() + @EC:A() -> @EC:C() Hill(Vmax, Kh, n)",
        ),
    ]

    for tag, params_block, species_block, rule_line in cases:
        case_dir = tmp_path / tag
        case_dir.mkdir()
        gen_bngl = case_dir / "gen.bngl"
        gen_bngl.write_text(
            f"""begin model
begin parameters
{params_block}
end parameters
begin compartments
  EC 3 10
end compartments
begin molecule types
  A()
  B()
  C()
end molecule types
begin seed species
{species_block}
end seed species
begin observables
  Molecules Ctot C()
end observables
begin reaction rules
  {rule_line}
end reaction rules
end model
generate_network({{overwrite=>1}})
""",
            encoding="utf-8",
        )
        subprocess.run(
            [str(bng_cpp), str(gen_bngl)], cwd=case_dir, check=True, capture_output=True
        )
        net_path = (case_dir / "gen.net").as_posix()

        # Reference ODE from .net
        ode_bngl = case_dir / "run_ode.bngl"
        ode_bngl.write_text(
            f"""readFile({{file=>"{net_path}"}})
simulate({{method=>"ode",t_end=>2,n_steps=>2,prefix=>"out_ode"}})
""",
            encoding="utf-8",
        )
        subprocess.run(
            [str(bng_cpp), str(ode_bngl)], cwd=case_dir, check=True, capture_output=True
        )
        _, ode_rows = _read_gdat(case_dir / "out_ode.gdat")
        ode_final = ode_rows[-1][-1]
        assert ode_final > 10.0

        # PSA on .net must succeed and match ODE
        psa_bngl = case_dir / "run_psa.bngl"
        psa_bngl.write_text(
            f"""readFile({{file=>"{net_path}"}})
simulate({{method=>"psa",t_end=>2,n_steps=>2,poplevel=>5,seed=>1,prefix=>"out_psa"}})
""",
            encoding="utf-8",
        )
        res_psa = subprocess.run(
            [str(bng_cpp), str(psa_bngl)],
            cwd=case_dir,
            capture_output=True,
            text=True,
            timeout=30,
        )
        assert res_psa.returncode == 0, res_psa.stderr
        _, psa_rows = _read_gdat(case_dir / "out_psa.gdat")
        assert abs(psa_rows[-1][-1] - ode_final) < 10.0

        # PLA on .net must fail closed with explicit Sat/MM/Hill diagnostic
        pla_bngl = case_dir / "run_pla.bngl"
        pla_bngl.write_text(
            f"""readFile({{file=>"{net_path}"}})
simulate({{method=>"pla",t_end=>2,n_steps=>2,seed=>1,prefix=>"out_pla"}})
""",
            encoding="utf-8",
        )
        res_pla = subprocess.run(
            [str(bng_cpp), str(pla_bngl)],
            cwd=case_dir,
            capture_output=True,
            text=True,
            timeout=30,
        )
        assert res_pla.returncode != 0
        assert "Sat/MM/Hill" in (res_pla.stderr + res_pla.stdout)


def test_r1_stoch_03_pla_fractional_mass_conservation(tmp_path: Path) -> None:
    """R1-STOCH-03: PLA never creates mass when fractional populations reach ExactStochastic."""
    bng_cpp = _find_bng_cpp()

    # Case A: Fractional seed A=0.3 -> B
    m_frac = cpp.parse_string("""begin model
begin species
  A() 0.3
  B() 0
end species
begin observables
  Molecules OA A()
  Molecules OB B()
end observables
begin reaction rules
  A() -> B() 1.0
end reaction rules
end model
""")
    net_frac = cpp.generate_network(m_frac)
    res_a = cpp.simulate_pla(m_frac, net_frac, t_end=10.0, n_steps=5, seed=1)
    assert float(res_a["observables"]["OA"][-1]) + float(
        res_a["observables"]["OB"][-1]
    ) == pytest.approx(0.3, abs=1e-9)

    # Case B: Large integer A=100000 -> B decaying through Langevin -> Poisson -> ExactStochastic
    m_int = cpp.parse_string("""begin model
begin species
  A() 100000
  B() 0
end species
begin observables
  Molecules OA A()
  Molecules OB B()
end observables
begin reaction rules
  A() -> B() 1.0
end reaction rules
end model
""")
    net_int = cpp.generate_network(m_int)
    for seed in range(1, 12):
        r = cpp.simulate_pla(m_int, net_int, t_end=20.0, n_steps=20, seed=seed)
        tot = float(r["observables"]["OA"][-1]) + float(r["observables"]["OB"][-1])
        assert tot == pytest.approx(100000.0, abs=1e-7), f"seed={seed}: A+B={tot}"

    # Case C: ODE -> PLA with continue=>1
    cont_bngl = tmp_path / "cont.bngl"
    cont_bngl.write_text(
        """begin model
begin species
  A() 10
  B() 0
end species
begin observables
  Molecules OA A()
  Molecules OB B()
end observables
begin reaction rules
  A() -> B() 1.0
end reaction rules
end model
simulate({method=>"ode",t_end=>2.5,n_steps=>5,prefix=>"phase1"})
simulate({method=>"pla",t_end=>6.0,n_steps=>5,continue=>1,seed=>3,prefix=>"phase2"})
""",
        encoding="utf-8",
    )
    subprocess.run(
        [str(bng_cpp), str(cont_bngl)], cwd=tmp_path, check=True, capture_output=True
    )
    _, rows = _read_gdat(tmp_path / "phase2.gdat")
    assert rows[-1][1] + rows[-1][2] == pytest.approx(10.0, abs=1e-7)

    # Case D: Homodimer A + A -> B with A=1.5 cannot fire -2
    m_dim = cpp.parse_string("""begin model
begin species
  A() 1.5
  B() 0
end species
begin observables
  Molecules OA A()
  Molecules OB B()
end observables
begin reaction rules
  A() + A() -> B() 1.0
end reaction rules
end model
""")
    net_dim = cpp.generate_network(m_dim)
    res_d = cpp.simulate_pla(m_dim, net_dim, t_end=5.0, n_steps=5, seed=1)
    assert float(res_d["observables"]["OA"][-1]) + 2.0 * float(
        res_d["observables"]["OB"][-1]
    ) == pytest.approx(1.5, abs=1e-9)


def test_r1_stoch_04_batch_ssa_max_sim_steps_zero(tmp_path: Path) -> None:
    """R1-STOCH-04: CPU and GPU BatchSSA stop at 0 steps when max_sim_steps=>0."""
    bng_cpp = _find_bng_cpp()
    mol_block = "\n".join(f"  S{i}()" for i in range(56))
    seed_block = "\n".join(f"  S{i}() 100" for i in range(55)) + "\n  P0() 0"
    rxn_block = "  S0() -> P0() 1.0\n" + "\n".join(
        f"  S{i}() -> S{i+1}() 0.01" for i in range(1, 55)
    )
    bngl = tmp_path / "maxsteps0.bngl"
    bngl.write_text(
        f"""begin model
begin molecule types
  P0()
{mol_block}
end molecule types
begin seed species
{seed_block}
end seed species
begin observables
  Molecules P0_obs P0()
  Molecules S0_obs S0()
end observables
begin reaction rules
{rxn_block}
end reaction rules
end model
simulate({{method=>"ssa",t_end=>2.0,n_steps=>2,batch_size=>1000,batch_gpu=>0,max_sim_steps=>0,seed=>42,prefix=>"cpu"}})
resetConcentrations()
simulate({{method=>"ssa",t_end=>2.0,n_steps=>2,batch_size=>1000,batch_gpu=>1,max_sim_steps=>0,seed=>42,prefix=>"gpu"}})
""",
        encoding="utf-8",
    )
    res = subprocess.run(
        [str(bng_cpp), str(bngl)],
        cwd=tmp_path,
        capture_output=True,
        text=True,
        timeout=60,
    )
    assert res.returncode == 0, res.stderr
    assert "backend skipped" not in res.stderr
    for tag in ("cpu", "gpu"):
        _, rows = _read_gdat(tmp_path / f"{tag}.gdat")
        assert rows[-1][1] == pytest.approx(
            0.0, abs=1e-9
        ), f"{tag}: P0_obs={rows[-1][1]}"
        assert rows[-1][2] == pytest.approx(
            100.0, abs=1e-9
        ), f"{tag}: S0_obs={rows[-1][2]}"

    # Direct GPU binding check for finite max_sim_steps=1 (in Python bindings,
    # max_sim_steps=0 is the default sentinel meaning unlimited, whereas BNGL
    # max_sim_steps=>0 sets maxSimStepsSpecified=true).
    backend = _usable_batch_gpu_backend()
    if backend is not None:
        m = cpp.parse_string("""begin model
begin species
  A() 100
  B() 0
end species
begin observables
  Molecules Aobs A()
  Molecules Bobs B()
end observables
begin reaction rules
  A() -> B() 1.0
end reaction rules
end model
""")
        net = cpp.generate_network(m)
        gpu_res = cpp.simulate_batch_ssa_gpu(
            m,
            net,
            batch_size=64,
            t_end=2.0,
            n_steps=2,
            max_sim_steps=1,
            base_seed=7,
            backend=backend,
        )
        assert float(gpu_res["observable_means"]["Aobs"][-1]) == pytest.approx(99.0)
        assert float(gpu_res["observable_means"]["Bobs"][-1]) == pytest.approx(1.0)


def test_r1_stoch_05_pla_and_psa_resolve_relative_tfun_from_parent_cwd(
    tmp_path: Path,
) -> None:
    """R1-STOCH-05: PLA and PSA resolve relative tfun paths against model source directory."""
    bng_cpp = _find_bng_cpp()
    outer_dir = tmp_path / "outer"
    sub_dir = outer_dir / "subdir"
    sub_dir.mkdir(parents=True)
    (sub_dir / "rate.tfun").write_text("0 1.0\n10 2.0\n", encoding="utf-8")

    for method in ("pla", "psa"):
        extra = ",poplevel=>5" if method == "psa" else ""
        bngl_path = sub_dir / f"m_{method}.bngl"
        bngl_path.write_text(
            f"""begin model
begin species
  A() 40
  B() 0
end species
begin observables
  Species OA A()
  Species OB B()
end observables
begin reaction rules
  A() -> B() tfun("rate.tfun", OA)
end reaction rules
end model
simulate({{method=>"{method}",t_end=>1.0,n_steps=>2,seed=>1,prefix=>"out_{method}"{extra}}})
""",
            encoding="utf-8",
        )
        res = subprocess.run(
            [str(bng_cpp), str(bngl_path)],
            cwd=outer_dir,
            capture_output=True,
            text=True,
            timeout=30,
        )
        assert res.returncode == 0, f"{method}: {res.stderr}"
        _, rows = _read_gdat(sub_dir / f"out_{method}.gdat")
        assert rows[-1][1] + rows[-1][2] == pytest.approx(40.0, abs=1e-7)
        assert rows[-1][2] > 5.0


def test_r1_stoch_06_pla_config_fails_closed_on_invalid_tokens(tmp_path: Path) -> None:
    """R1-STOCH-06: PlaConfig::parse fails closed on invalid method, check/basis, keys, values."""
    bng_cpp = _find_bng_cpp()
    src = """begin model
begin species
  A() 100
  B() 0
end species
begin observables
  Species OA A()
end observables
begin reaction rules
  A() -> B() 1.0
end reaction rules
end model
"""
    m = cpp.parse_string(src)
    net = cpp.generate_network(m)

    # Valid configs including spaces around '=' and empty optional sections
    for valid_cfg in (
        "fEuler|pre-neg:sb|eps=0.05",
        "fEuler|pre-neg:sb|eps = 0.05",
        "||eps=0.05",
        "",
    ):
        res = cpp.simulate_pla(
            m, net, t_end=0.5, n_steps=2, config_str=valid_cfg, seed=1
        )
        assert len(res["time"]) == 3

    bad_configs = [
        "bogus_method|pre-neg:sb|eps=0.03",
        "fEuler|nonexistent_check:sb|eps=0.03",
        "fEuler|pre-neg:zz|eps=0.03",
        "fEuler|pre-neg:|eps=0.03",
        "fEuler|pre-neg:sb|eps=not_a_number",
        "fEuler|pre-neg:sb|eps=0.03abc",
        "fEuler|pre-neg:sb|unknown_param=99",
        "fEuler|pre-neg:sb|eps",
        "fEuler|pre-neg:sb|eps=0.03,",
        "fEuler|pre-neg:sb|eps=0.03|extra",
    ]
    for bad_cfg in bad_configs:
        with pytest.raises(RuntimeError):
            cpp.simulate_pla(m, net, t_end=0.5, n_steps=2, config_str=bad_cfg, seed=1)

    cli_bad = tmp_path / "bad_cfg.bngl"
    cli_bad.write_text(
        src
        + 'simulate({method=>"pla",t_end=>0.5,n_steps=>2,pla_config=>"bogus_method|pre-neg:sb|eps=0.03",seed=>1})\n',
        encoding="utf-8",
    )
    cli_res = subprocess.run(
        [str(bng_cpp), str(cli_bad)],
        cwd=tmp_path,
        capture_output=True,
        text=True,
        timeout=30,
    )
    assert cli_res.returncode != 0


def test_r1_nfnext_02_gpu_destroycomplex_2comp_duplicate_sites() -> None:
    """R1-NFNEXT-02: 2-component DestroyComplex with duplicate sites matches ODE/SSA on CPU & GPU."""
    cases = [
        """begin model
begin parameters
  k 0.05
end parameters
begin molecule types
  A(b,b)
  B(a)
end molecule types
begin seed species
  A(b,b) 20
  B(a) 20
end seed species
begin observables
  Molecules Atot A()
end observables
begin reaction rules
  A(b,b) + B(a) -> 0 k
end reaction rules
end model""",
        """begin model
begin parameters
  k 0.05
end parameters
begin molecule types
  A(b,b)
end molecule types
begin seed species
  A(b,b) 20
end seed species
begin observables
  Molecules Atot A()
end observables
begin reaction rules
  A(b,b) + A(b,b) -> 0 k
end reaction rules
end model""",
        """begin model
begin parameters
  k 0.05
end parameters
begin molecule types
  A(b,b)
  B(a)
end molecule types
begin seed species
  A(b,b) 20
  B(a) 20
end seed species
begin observables
  Molecules Atot A()
end observables
begin reaction rules
  A(b,b) + B(a) -> B(a) k
end reaction rules
end model""",
    ]
    gpu_backend = _usable_nfnext_gpu_backend()
    for src in cases:
        m = cpp.parse_string(src)
        net = cpp.generate_network(m)
        ode_val = float(
            cpp.simulate_ode(m, net, t_end=1.0, n_steps=5)["observables"]["Atot"][-1]
        )
        cpu_vals = [
            float(
                cpp.simulate_nfnext(m, [0.0, 1.0], seed=200 + i)["observables"]["Atot"][
                    -1
                ]
            )
            for i in range(120)
        ]
        _assert_ensemble_close(cpu_vals, ode_val)
        if gpu_backend is not None:
            g = cpp.simulate_nfnext_gpu(
                m,
                sample_times=[0.0, 1.0],
                seed=4000,
                batch_size=400,
                backend=gpu_backend,
                mode="graph",
            )
            gpu_vals = np.asarray(g["observables"]["Atot"], dtype=float)[:, -1]
            _assert_ensemble_close(gpu_vals, ode_val)


def test_r1_nfnext_03_duplicate_site_unmodified_catalyst_and_complex() -> None:
    """R1-NFNEXT-03: Unmodified/partially-mentioned duplicate sites match ODE/SSA on CPU and fail closed on GPU."""
    cases = [
        (
            "S1",
            """begin model
begin parameters
  k 0.5
end parameters
begin molecule types
  A()
  B(a,a)
end molecule types
begin seed species
  B(a,a) 20
end seed species
begin observables
  Molecules Atot A()
end observables
begin reaction rules
  B(a) -> B(a) + A() k
end reaction rules
end model""",
            "Atot",
        ),
        (
            "S2",
            """begin model
begin parameters
  k 0.05
end parameters
begin molecule types
  A(b)
  B(a,a)
end molecule types
begin seed species
  A(b) 20
  B(a,a) 20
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
            "S3",
            """begin model
begin parameters
  k 0.5
end parameters
begin molecule types
  A(c)
  B(c,a,a)
  C()
end molecule types
begin seed species
  A(c!1).B(c!1,a,a) 20
end seed species
begin observables
  Molecules Ctot C()
end observables
begin reaction rules
  A(c!1).B(c!1,a) -> A(c!1).B(c!1,a) + C() k
end reaction rules
end model""",
            "Ctot",
        ),
        (
            "S4a",
            """begin model
begin parameters
  k 0.5
end parameters
begin molecule types
  B(a~0~1,a~0~1)
  C()
end molecule types
begin seed species
  B(a~0,a~1) 20
end seed species
begin observables
  Molecules Ctot C()
end observables
begin reaction rules
  B(a~0) -> B(a~0) + C() k
end reaction rules
end model""",
            "Ctot",
        ),
        (
            "S4b",
            """begin model
begin parameters
  k 0.5
end parameters
begin molecule types
  B(a~0~1,a~0~1)
  C()
end molecule types
begin seed species
  B(a~0,a~0) 20
end seed species
begin observables
  Molecules Ctot C()
end observables
begin reaction rules
  B(a~0) -> B(a~0) + C() k
end reaction rules
end model""",
            "Ctot",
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
                cpp.simulate_nfnext(m, [0.0, 1.0], seed=500 + i)["observables"][obs][-1]
            )
            for i in range(160)
        ]
        _assert_ensemble_close(cpu_vals, ode_val)
        if gpu_backend is not None:
            with pytest.raises(RuntimeError, match="outside GPU graph kernel slice"):
                cpp.simulate_nfnext_gpu(
                    m,
                    sample_times=[0.0, 1.0],
                    seed=600,
                    batch_size=32,
                    backend=gpu_backend,
                    mode="graph",
                )

    # Identically constrained unmodified duplicate sites (B(a,a) -> B(a,a) + C()) work on BOTH CPU & GPU
    all_eq_src = """begin model
begin parameters
  k 0.5
end parameters
begin molecule types
  B(a,a)
  C()
end molecule types
begin seed species
  B(a,a) 20
end seed species
begin observables
  Molecules Ctot C()
end observables
begin reaction rules
  B(a,a) -> B(a,a) + C() k
end reaction rules
end model"""
    m_eq = cpp.parse_string(all_eq_src)
    net_eq = cpp.generate_network(m_eq)
    ode_eq = float(
        cpp.simulate_ode(m_eq, net_eq, t_end=1.0, n_steps=5)["observables"]["Ctot"][-1]
    )
    cpu_eq = [
        float(
            cpp.simulate_nfnext(m_eq, [0.0, 1.0], seed=900 + i)["observables"]["Ctot"][
                -1
            ]
        )
        for i in range(160)
    ]
    _assert_ensemble_close(cpu_eq, ode_eq)
    if gpu_backend is not None:
        g_eq = cpp.simulate_nfnext_gpu(
            m_eq,
            sample_times=[0.0, 1.0],
            seed=901,
            batch_size=400,
            backend=gpu_backend,
            mode="graph",
        )
        _assert_ensemble_close(
            np.asarray(g_eq["observables"]["Ctot"], dtype=float)[:, -1], ode_eq
        )

    # Disjoint fully-constrained unmodified duplicate sites (S(p~0,p~1) -> S(p~0,p~1) + C()) work on BOTH CPU & GPU
    full_diff_src = """begin model
begin parameters
  k 0.5
end parameters
begin molecule types
  S(p~0~1,p~0~1)
  C()
end molecule types
begin seed species
  S(p~0,p~1) 20
end seed species
begin observables
  Molecules Ctot C()
end observables
begin reaction rules
  S(p~0,p~1) -> S(p~0,p~1) + C() k
end reaction rules
end model"""
    m_fd = cpp.parse_string(full_diff_src)
    net_fd = cpp.generate_network(m_fd)
    ode_fd = float(
        cpp.simulate_ode(m_fd, net_fd, t_end=1.0, n_steps=5)["observables"]["Ctot"][-1]
    )
    cpu_fd = [
        float(
            cpp.simulate_nfnext(m_fd, [0.0, 1.0], seed=950 + i)["observables"]["Ctot"][
                -1
            ]
        )
        for i in range(160)
    ]
    _assert_ensemble_close(cpu_fd, ode_fd)
    if gpu_backend is not None:
        g_fd = cpp.simulate_nfnext_gpu(
            m_fd,
            sample_times=[0.0, 1.0],
            seed=951,
            batch_size=400,
            backend=gpu_backend,
            mode="graph",
        )
        _assert_ensemble_close(
            np.asarray(g_fd["observables"]["Ctot"], dtype=float)[:, -1], ode_fd
        )


def test_r1_corpus_03_nfnext_float_seed_rounding_and_guards(tmp_path: Path) -> None:
    """R1-CORPUS-03: NFnext rounds non-negative finite float seeds while rejecting negative/Inf/overflow."""
    bng_cpp = _find_bng_cpp()
    for raw_amt, expected_rounded in ((10.7, 11.0), (10.4, 10.0), (0.5, 1.0)):
        src = f"""begin model
begin molecule types
  A()
end molecule types
begin seed species
  A() {raw_amt}
end seed species
begin observables
  Molecules Atot A()
end observables
begin reaction rules
  A() -> 0 0.0
end reaction rules
end model
"""
        m = cpp.parse_string(src)
        res = cpp.simulate_nfnext(m, [0.0, 1.0], seed=1)
        assert float(res["observables"]["Atot"][0]) == expected_rounded
        assert float(res["observables"]["Atot"][-1]) == expected_rounded

    # CLI method=>"nf" path
    cli_bngl = tmp_path / "float_seed.bngl"
    cli_bngl.write_text(
        """begin model
begin molecule types
  A()
end molecule types
begin seed species
  A() 10.7
end seed species
begin observables
  Molecules Atot A()
end observables
begin reaction rules
  A() -> 0 0.1
end reaction rules
end model
simulate({method=>"nf",t_end=>1,n_steps=>2,seed=>1,prefix=>"float_out"})
""",
        encoding="utf-8",
    )
    cli_res = subprocess.run(
        [str(bng_cpp), str(cli_bngl)],
        cwd=tmp_path,
        capture_output=True,
        text=True,
        timeout=30,
    )
    assert cli_res.returncode == 0, cli_res.stderr
    _, rows = _read_gdat(tmp_path / "float_out.gdat")
    assert rows[0][1] == 11.0

    # Negative, non-finite, and overflowing seed amounts must still fail closed
    for bad_amt in ("-0.5", "1/0", "0/0", "1e30"):
        bad_m = cpp.parse_string(f"""begin model
begin molecule types
  A()
end molecule types
begin seed species
  A() {bad_amt}
end seed species
begin reaction rules
  A() -> 0 0.1
end reaction rules
end model
""")
        with pytest.raises(RuntimeError):
            cpp.simulate_nfnext(bad_m, [0.0, 1.0], seed=1)

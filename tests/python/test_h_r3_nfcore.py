"""Regression tests for Round 3 audit fixes in embedded NFcore / NFinput."""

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

REPO_ROOT = Path(__file__).resolve().parents[2]


def _require_bng_cpp() -> Path:
    configured = os.environ.get("BNG_CPP")
    if configured:
        path = Path(configured)
        if path.is_file():
            return path
        pytest.fail(f"BNG_CPP points to missing binary: {path}")
    for rel in (
        "build/cpp/bng_cpp.exe",
        "build/cpp/bng_cpp",
        "build/bng_cpp.exe",
        "build/bng_cpp",
    ):
        candidate = REPO_ROOT / rel
        if candidate.is_file():
            return candidate
    found = shutil.which("bng_cpp")
    if found is not None:
        return Path(found)
    pytest.fail(f"bng_cpp not found under {REPO_ROOT / 'build'}")


def _run_bng_cpp(
    bngl_source: str,
    tmp_path: Path,
    filename: str = "model.bngl",
    extra_env: dict[str, str] | None = None,
    extra_files: dict[str, str] | None = None,
) -> subprocess.CompletedProcess[str]:
    if extra_files:
        for name, content in extra_files.items():
            ep = tmp_path / name
            ep.write_text(content, encoding="utf-8")
            bngl_source = bngl_source.replace(f"__{name}__", ep.as_posix())
    bngl_path = tmp_path / filename
    bngl_path.write_text(bngl_source, encoding="utf-8")
    env = dict(os.environ)
    env.setdefault("OMP_NUM_THREADS", "1")
    env.setdefault("OPENBLAS_NUM_THREADS", "1")
    if extra_env:
        env.update(extra_env)
    return subprocess.run(
        [_require_bng_cpp().as_posix(), bngl_path.as_posix()],
        cwd=tmp_path.as_posix(),
        env=env,
        capture_output=True,
        text=True,
        timeout=60,
        check=False,
    )


def _parse_gdat(path: Path) -> dict[str, np.ndarray]:
    lines = [
        ln.strip() for ln in path.read_text(encoding="utf-8").splitlines() if ln.strip()
    ]
    header = lines[0].lstrip("#").split()
    rows = np.asarray(
        [[float(x) for x in ln.split()] for ln in lines[1:] if not ln.startswith("#")],
        dtype=float,
    )
    return {col: rows[:, idx] for idx, col in enumerate(header)}


def _run_ode_final(source: str, obs_names: list[str], t_end: float) -> dict[str, float]:
    model = bionetgen.BioNetGenModel(cpp.parse_string(source))
    res = model.simulate(
        method="ode", t_start=0.0, t_end=t_end, n_steps=20, rtol=1e-9, atol=1e-12
    )
    return {name: float(res.observables[name][-1]) for name in obs_names}


def _run_nfcore_ensemble(
    source: str,
    obs_names: list[str],
    t_end: float,
    n_steps: int = 5,
    n_runs: int = 20,
    seed_base: int = 1,
    require_direct: bool = True,
) -> dict[str, tuple[float, float]]:
    model = cpp.parse_string(source)
    samples: dict[str, list[float]] = {name: [] for name in obs_names}
    for i in range(n_runs):
        res = cpp.simulate_nf(
            model,
            t_end=t_end,
            n_steps=n_steps,
            seed=seed_base + i,
            require_direct=require_direct,
        )
        for name in obs_names:
            samples[name].append(float(res["observables"][name][-1]))
    out: dict[str, tuple[float, float]] = {}
    for name, vals in samples.items():
        arr = np.asarray(vals, dtype=float)
        mean = float(arr.mean())
        se = float(arr.std(ddof=1) / math.sqrt(len(arr))) if len(arr) > 1 else 0.0
        out[name] = (mean, se)
    return out


def _assert_close(
    mean: float, se: float, expected: float, rel_tol: float = 0.08, z_max: float = 4.5
) -> None:
    tol = max(z_max * se, abs(expected) * rel_tol, 0.5)
    assert abs(mean - expected) <= tol, (
        f"NFcore mean={mean:.4f} (se={se:.4f}) diverged from expected={expected:.4f} "
        f"(diff={mean - expected:+.4f}, tol={tol:.4f})"
    )


def test_r3_nfcore_01_energy_cleanup_no_double_free(tmp_path: Path) -> None:
    """R3-NFCORE-01: Error paths in NFinput_energy do not double-free TemplateMolecules."""
    sym3_src = """
begin model
begin molecule types
  A(b,b,b)
  B(x)
end molecule types
begin seed species
  A(b,b,b) 10
  B(x) 10
end seed species
begin observables
  Molecules AB A(b!1).B(x!1)
end observables
begin energy patterns
  A(b!+,b!+) -2.0
end energy patterns
begin reaction rules
  A(b) + B(x) <-> A(b!1).B(x!1) Arrhenius(0.5, 0.0)
end reaction rules
end model
simulate({method=>"nfcore", t_end=>0.2, n_steps=>2, seed=>1})
"""
    comp_src = """
begin model
begin compartments
  C1 3 1.0
end compartments
begin molecule types
  A(b)
  B(a)
end molecule types
begin seed species
  A(b)@C1 10
  B(a)@C1 10
end seed species
begin observables
  Molecules AB A(b!1).B(a!1)
end observables
begin energy patterns
  @C1:A(b!1).B(a!1) -2.0
end energy patterns
begin reaction rules
  A(b) + B(a) <-> A(b!1).B(a!1) Arrhenius(0.5, 0.0)
end reaction rules
end model
simulate({method=>"nfcore", t_end=>0.2, n_steps=>2, seed=>1})
"""
    dir_env = {"BNG_NFSIM_ALLOW_XML_FALLBACK": "0"}
    xml_env = {"BNG_NFSIM_FORCE_XML": "1", "BNG_NFSIM_ALLOW_XML_FALLBACK": "1"}

    for idx, (src, env) in enumerate(
        (
            (sym3_src, dir_env),
            (sym3_src, xml_env),
            (comp_src, dir_env),
            (comp_src, xml_env),
        )
    ):
        sub = tmp_path / f"case_{idx}"
        sub.mkdir()
        proc = _run_bng_cpp(src, sub, filename="case.bngl", extra_env=env)
        # Clean failure (rc > 0) or clean success (rc == 0) is acceptable;
        # negative signal (e.g. -6 SIGABRT double-free) is forbidden.
        assert proc.returncode >= 0, (
            f"case {idx} crashed with signal {proc.returncode}:\n"
            f"{proc.stdout}\n{proc.stderr}"
        )


def test_r3_nfcore_02_population_arrhenius_barrier(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    """R3-NFCORE-02: makePopulationArrheniusReaction applies BarrierPattern energies."""
    monkeypatch.setenv("BNG_NFSIM_GENERAL_ENERGY", "1")
    nf_src = """
begin model
begin parameters
  E_b -2.0
  Gb 8.0
end parameters
begin molecule types
  A(s~0~1)
  P_B() population
end molecule types
begin seed species
  A(s~0) 100
  P_B() 10
end seed species
begin observables
  Molecules A1 A(s~1)
end observables
begin energy patterns
  P_B() E_b
end energy patterns
begin barrier patterns
  A(s~0) -> A(s~1) Gb
end barrier patterns
begin reaction rules
  R1: A(s~0) + P_B() <-> A(s~1) + P_B() Arrhenius(0.5, 0.0)
end reaction rules
end model
"""
    ode_src = nf_src.replace("P_B() population", "P_B()")
    ode_val = _run_ode_final(ode_src, ["A1"], t_end=0.2)["A1"]
    ens = _run_nfcore_ensemble(
        nf_src,
        ["A1"],
        t_end=0.2,
        n_steps=5,
        n_runs=20,
        seed_base=1,
        require_direct=True,
    )
    _assert_close(ens["A1"][0], ens["A1"][1], ode_val, rel_tol=0.1, z_max=4.5)
    assert ens["A1"][0] < 1.0


def test_r3_nfcore_03_ep_explicit_mismatch_not_ambiguous() -> None:
    """R3-NFCORE-03: Explicit non-matching site constraints on particle reactants are 0-match, not ambiguous."""
    nf_src = """
begin model
begin parameters
  E_p 1.5
end parameters
begin molecule types
  A(s~0~1)
  P_B() population
end molecule types
begin seed species
  A(s~0) 20
  P_B() 10
end seed species
begin observables
  Molecules A1 A(s~1)
end observables
begin energy patterns
  A(s~1) E_p
end energy patterns
begin reaction rules
  R1: A(s~0) + P_B() <-> A(s~1) + P_B() Arrhenius(0.5, 0.0)
end reaction rules
end model
"""
    ode_src = nf_src.replace("P_B() population", "P_B()")
    ode_val = _run_ode_final(ode_src, ["A1"], t_end=0.2)["A1"]
    ens = _run_nfcore_ensemble(
        nf_src,
        ["A1"],
        t_end=0.2,
        n_steps=5,
        n_runs=20,
        seed_base=1,
        require_direct=True,
    )
    _assert_close(ens["A1"][0], ens["A1"][1], ode_val, rel_tol=0.1, z_max=4.5)


def test_r3_nfcore_04_composite_local_function_prefix_collision(
    tmp_path: Path,
) -> None:
    """R3-NFCORE-04: CompositeFunction enforces identifier boundaries on local-function calls."""
    model_src = """
begin model
begin molecule types
  A(s~0~1)
  B(y)
end molecule types
begin seed species
  A(s~0) 100
  B(y) 2
end seed species
begin observables
  Molecules A1 A(s~1)
  Molecules Btot B()
end observables
begin functions
  g(x) = 1.0 + Btot(x)
  g2(x) = 2.0 + Btot(x)
  f_sum(x) = g(x) + g2(x)
end functions
begin reaction rules
  %x::A(s~0) -> %x::A(s~1) f_sum(x)
end reaction rules
end model
"""
    ode_val = _run_ode_final(model_src, ["A1"], t_end=0.2)["A1"]
    ens_dir = _run_nfcore_ensemble(
        model_src,
        ["A1"],
        t_end=0.2,
        n_steps=5,
        n_runs=20,
        seed_base=1,
        require_direct=True,
    )
    _assert_close(ens_dir["A1"][0], ens_dir["A1"][1], ode_val, rel_tol=0.08, z_max=4.5)

    xml_bngl = (
        model_src + '\nsimulate({method=>"nfcore", t_end=>0.2, n_steps=>5, seed=>1})\n'
    )
    proc = _run_bng_cpp(
        xml_bngl,
        tmp_path,
        filename="lf_xml.bngl",
        extra_env={"BNG_NFSIM_FORCE_XML": "1", "BNG_NFSIM_ALLOW_XML_FALLBACK": "1"},
    )
    assert proc.returncode == 0, proc.stdout + proc.stderr
    gdat = _parse_gdat(tmp_path / "lf_xml.gdat")
    assert 20.0 <= float(gdat["A1"][-1]) <= 75.0


def test_r3_nfcore_05_xml_oneway_arrhenius_unbinding_driven_by(
    tmp_path: Path,
) -> None:
    """R3-NFCORE-05: XML one-way Arrhenius unbinding negates driven_by(W) matching direct and ODE."""
    base_src = """
begin model
begin parameters
  E_ab -2.0
  Eb 1.0
  W 1.5
end parameters
begin molecule types
  A(b)
  B(a)
end molecule types
begin seed species
  A(b!1).B(a!1) 200
end seed species
begin observables
  Molecules Afree A(b)
end observables
begin energy patterns
  A(b!1).B(a!1) E_ab
end energy patterns
begin barrier patterns
  A(b!1).B(a!1) -> A(b) + B(a) Eb
end barrier patterns
begin reaction rules
  A(b!1).B(a!1) -> A(b) + B(a) Arrhenius(0.3, 2.0) driven_by(W)
end reaction rules
end model
"""
    ode_env = {"BNG_NFSIM_GENERAL_ENERGY": "1"}
    ode_bngl = (
        base_src
        + '\ngenerate_network({overwrite=>1})\nsimulate({method=>"ode", t_end=>5.0, n_steps=>5})\n'
    )
    ode_dir = tmp_path / "ode"
    ode_dir.mkdir()
    proc_ode = _run_bng_cpp(ode_bngl, ode_dir, filename="ode.bngl", extra_env=ode_env)
    assert proc_ode.returncode == 0, proc_ode.stdout + proc_ode.stderr
    ode_val = float(_parse_gdat(ode_dir / "ode.gdat")["Afree"][-1])

    for mode, env in (
        ("dir", {"BNG_NFSIM_ALLOW_XML_FALLBACK": "0", "BNG_NFSIM_GENERAL_ENERGY": "1"}),
        (
            "xml",
            {
                "BNG_NFSIM_FORCE_XML": "1",
                "BNG_NFSIM_ALLOW_XML_FALLBACK": "1",
                "BNG_NFSIM_GENERAL_ENERGY": "1",
            },
        ),
    ):
        vals = []
        for seed in range(1, 21):
            sub = tmp_path / f"{mode}_{seed}"
            sub.mkdir()
            src = (
                base_src
                + f'\nsimulate({{method=>"nfcore", t_end=>5.0, n_steps=>5, seed=>{seed}}})\n'
            )
            proc = _run_bng_cpp(src, sub, filename="run.bngl", extra_env=env)
            assert proc.returncode == 0, proc.stdout + proc.stderr
            vals.append(float(_parse_gdat(sub / "run.gdat")["Afree"][-1]))
        arr = np.asarray(vals, dtype=float)
        mean = float(arr.mean())
        se = float(arr.std(ddof=1) / math.sqrt(len(arr)))
        _assert_close(mean, se, ode_val, rel_tol=0.08, z_max=4.5)


def test_r3_nfcore_06_species_prefix_compartment_observable(
    tmp_path: Path,
) -> None:
    """R3-NFCORE-06: @CP:B() checks species compartment while B()@CP checks molecule compartment."""
    base_src = """
begin model
begin compartments
  EC 3 10
  PM 2 10 EC
  CP 3 10 PM
end compartments
begin molecule types
  A(b)
  B(a)
end molecule types
begin seed species
  A(b!1)@PM.B(a!1)@CP 100
  @CP:B(a) 50
end seed species
begin observables
  Molecules B_sp_cp @CP:B()
  Molecules B_mol_cp B()@CP
  Species B_sp_only @CP:B()
  Molecules B_sp_pm @PM:B()
end observables
end model
"""
    ode_val = _run_ode_final(
        base_src, ["B_sp_cp", "B_mol_cp", "B_sp_only", "B_sp_pm"], t_end=0.1
    )
    assert ode_val["B_sp_cp"] == pytest.approx(50.0)
    assert ode_val["B_mol_cp"] == pytest.approx(150.0)
    assert ode_val["B_sp_only"] == pytest.approx(50.0)
    assert ode_val["B_sp_pm"] == pytest.approx(100.0)

    nf_bngl = (
        base_src + '\nsimulate({method=>"nfcore", t_end=>0.1, n_steps=>1, seed=>1})\n'
    )
    for mode, env in (
        ("dir", {"BNG_NFSIM_ALLOW_XML_FALLBACK": "0"}),
        ("xml", {"BNG_NFSIM_FORCE_XML": "1", "BNG_NFSIM_ALLOW_XML_FALLBACK": "1"}),
    ):
        sub = tmp_path / mode
        sub.mkdir()
        proc = _run_bng_cpp(nf_bngl, sub, filename="obs.bngl", extra_env=env)
        assert proc.returncode == 0, proc.stdout + proc.stderr
        gdat = _parse_gdat(sub / "obs.gdat")
        assert float(gdat["B_sp_cp"][-1]) == pytest.approx(50.0)
        assert float(gdat["B_mol_cp"][-1]) == pytest.approx(150.0)
        assert float(gdat["B_sp_only"][-1]) == pytest.approx(50.0)
        assert float(gdat["B_sp_pm"][-1]) == pytest.approx(100.0)


def test_r3_nfcore_07_move_connected_nonadjacent_blocked(tmp_path: Path) -> None:
    """R3-NFCORE-07: MoveConnected blocks non-adjacent compartment jumps matching ODE and NFnext."""
    base_src = """
begin model
begin compartments
  EC 3 10
  PM 2 10 EC
  CP 3 10 PM
  EM 2 10 CP
  EN 3 10 EM
end compartments
begin molecule types
  A(b)
  B(a,c)
  C(b)
end molecule types
begin seed species
  A(b!1)@PM.B(a!1,c!2)@CP.C(b!2)@CP 100
end seed species
begin observables
  Molecules B_cp B()@CP
  Molecules B_en B()@EN
  Molecules C_en C()@EN
end observables
begin reaction rules
  A(b!1)@PM.B(a!1)@CP -> A(b!1)@PM.B(a!1)@EN 1.0 MoveConnected
end reaction rules
end model
"""
    ode_val = _run_ode_final(base_src, ["B_cp", "B_en", "C_en"], t_end=0.5)
    assert ode_val["B_cp"] == pytest.approx(100.0)
    assert ode_val["B_en"] == pytest.approx(0.0)
    assert ode_val["C_en"] == pytest.approx(0.0)

    nf_bngl = (
        base_src + '\nsimulate({method=>"nfcore", t_end=>0.5, n_steps=>5, seed=>1})\n'
    )
    for mode, env in (
        ("dir", {"BNG_NFSIM_ALLOW_XML_FALLBACK": "0"}),
        ("xml", {"BNG_NFSIM_FORCE_XML": "1", "BNG_NFSIM_ALLOW_XML_FALLBACK": "1"}),
    ):
        sub = tmp_path / mode
        sub.mkdir()
        proc = _run_bng_cpp(nf_bngl, sub, filename="move.bngl", extra_env=env)
        assert proc.returncode == 0, proc.stdout + proc.stderr
        gdat = _parse_gdat(sub / "move.gdat")
        assert float(gdat["B_cp"][-1]) == pytest.approx(100.0)
        assert float(gdat["B_en"][-1]) == pytest.approx(0.0)
        assert float(gdat["C_en"][-1]) == pytest.approx(0.0)


def test_r3_nfcore_08_rnf_add_concentration_population(tmp_path: Path) -> None:
    """R3-NFCORE-08: RNF addConcentration increments singleton population molecule counts."""
    bngl_src = """
begin model
begin molecule types
  P() population
  A(s~0~1)
end molecule types
begin seed species
  P() 10
  A(s~0) 5
end seed species
begin observables
  Molecules P_obs P()
  Molecules A1 A(s~1)
end observables
begin reaction rules
  A(s~0) -> A(s~1) 0.1
end reaction rules
end model
simulate({method=>"nfcore", param=>"-rnf __model.rnf__"})
"""
    rnf_src = """begin
  sim 0.1 1
  addConcentration P() 50
  update
  sim 0.1 1
end
"""
    for mode, env in (
        ("dir", {"BNG_NFSIM_ALLOW_XML_FALLBACK": "0"}),
        ("xml", {"BNG_NFSIM_FORCE_XML": "1", "BNG_NFSIM_ALLOW_XML_FALLBACK": "1"}),
    ):
        sub = tmp_path / mode
        sub.mkdir()
        proc = _run_bng_cpp(
            bngl_src,
            sub,
            filename="pop.bngl",
            extra_env=env,
            extra_files={"model.rnf": rnf_src},
        )
        assert proc.returncode == 0, proc.stdout + proc.stderr
        gdat = _parse_gdat(sub / "pop.gdat")
        assert float(gdat["P_obs"][-1]) == pytest.approx(60.0)

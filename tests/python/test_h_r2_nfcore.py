"""Regression tests for Round 2 audit fixes in embedded NFcore / NFinput."""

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
) -> subprocess.CompletedProcess[str]:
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
    n_steps: int = 4,
    n_runs: int = 24,
    seed_base: int = 100,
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
    mean: float, se: float, expected: float, rel_tol: float = 0.06, z_max: float = 4.5
) -> None:
    tol = max(z_max * se, abs(expected) * rel_tol, 1.5)
    assert abs(mean - expected) <= tol, (
        f"NFcore mean={mean:.3f} (se={se:.3f}) diverged from expected={expected:.3f} "
        f"(diff={mean - expected:+.3f}, tol={tol:.3f})"
    )


def test_r2_nfcore_01_matchonce_symmetric_nonlinear(tmp_path: Path) -> None:
    """R2-NFCORE-01: countsOncePerComplex works with symmetric permutation siblings."""
    sat_src = """
begin model
begin parameters
  Vmax 200.0
  K 100.0
end parameters
begin molecule types
  A(b~0~P,b~0~P)
end molecule types
begin seed species
  A(b~0,b~0) 200
end seed species
begin observables
  Molecules A_up A(b~0,b~P)
  Species A_uu A(b~0,b~0)
end observables
begin reaction rules
  A(b~0,b~0) -> A(b~P,b~0) Sat(Vmax, K) MatchOnce
end reaction rules
end model
"""
    ode_sat = _run_ode_final(sat_src, ["A_up", "A_uu"], t_end=0.5)
    ens_sat = _run_nfcore_ensemble(sat_src, ["A_up", "A_uu"], t_end=0.5, n_runs=24)
    _assert_close(ens_sat["A_up"][0], ens_sat["A_up"][1], ode_sat["A_up"])
    _assert_close(ens_sat["A_uu"][0], ens_sat["A_uu"][1], ode_sat["A_uu"])

    hill_src = sat_src.replace("Sat(Vmax, K)", "Hill(Vmax, K, 2)")
    ode_hill = _run_ode_final(hill_src, ["A_up", "A_uu"], t_end=0.5)
    ens_hill = _run_nfcore_ensemble(hill_src, ["A_up", "A_uu"], t_end=0.5, n_runs=24)
    _assert_close(ens_hill["A_up"][0], ens_hill["A_up"][1], ode_hill["A_up"])
    _assert_close(ens_hill["A_uu"][0], ens_hill["A_uu"][1], ode_hill["A_uu"])

    func_src = """
begin model
begin parameters
  k0 1.5
  K 100.0
end parameters
begin molecule types
  A(b~0~P,b~0~P)
end molecule types
begin seed species
  A(b~0,b~0) 200
end seed species
begin observables
  Species A_has0 A(b~0)
  Molecules A_pp A(b~P,b~P)
end observables
begin functions
  rate_fn() = k0 / (1.0 + A_has0 / K)
end functions
begin reaction rules
  A(b~0) -> A(b~P) rate_fn() MatchOnce
end reaction rules
end model
"""
    ode_fn = _run_ode_final(func_src, ["A_pp", "A_has0"], t_end=0.5)
    ens_fn = _run_nfcore_ensemble(func_src, ["A_pp", "A_has0"], t_end=0.5, n_runs=24)
    _assert_close(ens_fn["A_pp"][0], ens_fn["A_pp"][1], ode_fn["A_pp"])

    mm_src = """
begin model
begin parameters
  kcat 5.0
  Km 50.0
end parameters
begin molecule types
  A(b~0~P,b~0~P)
  E(x)
end molecule types
begin seed species
  A(b~0,b~0) 150
  E(x) 25
end seed species
begin observables
  Molecules A_up A(b~0,b~P)
  Species A_uu A(b~0,b~0)
end observables
begin reaction rules
  A(b~0,b~0) + E(x) -> A(b~P,b~0) + E(x) MM(kcat, Km) MatchOnce
end reaction rules
end model
"""
    # Upstream NFsim contract: MM with multi-match complex MatchOnce fails closed.
    mm_bngl = (
        mm_src
        + '\nsimulate({method=>"nfcore",t_end=>0.8,n_steps=>4,prefix=>"mm_direct",seed=>7})\n'
    )
    proc_mm = _run_bng_cpp(mm_bngl, tmp_path, filename="mm_direct.bngl")
    assert proc_mm.returncode != 0
    assert "Michaelis-Menten" in (proc_mm.stderr + proc_mm.stdout)

    xml_bngl = (
        mm_src
        + '\nsimulate({method=>"nfcore",t_end=>0.8,n_steps=>4,prefix=>"mm_xml",seed=>7})\n'
    )
    proc_xml = _run_bng_cpp(
        xml_bngl,
        tmp_path,
        filename="mm_xml.bngl",
        extra_env={"BNG_NFSIM_FORCE_XML": "1", "BNG_NFSIM_ALLOW_XML_FALLBACK": "1"},
    )
    assert proc_xml.returncode != 0
    assert "Michaelis-Menten" in (proc_xml.stderr + proc_xml.stdout)


def test_r2_nfcore_02_arrhenius_state_change_center_bond_constraints(
    tmp_path: Path,
) -> None:
    """R2-NFCORE-02: Arrhenius state-change preserves requireEmpty/requireBound on center site."""
    src = """
begin model
begin parameters
  Ea_free 0.0
  Ea_bound 50.0
  E_p 0.0
end parameters
begin molecule types
  A(s~0~P)
  L(r)
end molecule types
begin seed species
  A(s~0) 200
  A(s~0!1).L(r!1) 200
end seed species
begin observables
  Molecules A_p_free A(s~P)
  Molecules A_p_bound A(s~P!+)
end observables
begin energy patterns
  A(s~P) E_p
end energy patterns
begin reaction rules
  A(s~0) -> A(s~P) Arrhenius(0.5, Ea_free)
  A(s~0!+) -> A(s~P!+) Arrhenius(0.5, Ea_bound)
end reaction rules
end model
"""
    ode = _run_ode_final(src, ["A_p_free", "A_p_bound"], t_end=0.5)
    ens = _run_nfcore_ensemble(src, ["A_p_free", "A_p_bound"], t_end=0.5, n_runs=20)
    _assert_close(ens["A_p_free"][0], ens["A_p_free"][1], ode["A_p_free"])
    assert ens["A_p_bound"][0] == 0.0

    proc_xml = _run_bng_cpp(
        src
        + '\nsimulate({method=>"nfcore",t_end=>0.5,n_steps=>2,prefix=>"arr_center_xml",seed=>3})\n',
        tmp_path,
        filename="arr_center_xml.bngl",
        extra_env={"BNG_NFSIM_FORCE_XML": "1", "BNG_NFSIM_ALLOW_XML_FALLBACK": "1"},
    )
    assert proc_xml.returncode == 0, proc_xml.stderr + proc_xml.stdout
    gdat = _parse_gdat(tmp_path / "arr_center_xml.gdat")
    assert gdat["A_p_bound"][-1] == 0.0
    assert gdat["A_p_free"][-1] > 40.0


def test_r2_nfcore_03_barrier_pattern_live_rnf_refresh(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """R2-NFCORE-03: BarrierPattern energy refreshes under RNF set + update (direct & XML)."""
    monkeypatch.setenv("BNG_NFSIM_GENERAL_ENERGY", "1")
    base_model = """
begin model
begin parameters
  phi 0.5
  Ea0 10.0
  Gb 10.0
  E_b 0.0
end parameters
begin molecule types
  A(s~u~p)
end molecule types
begin seed species
  A(s~u) 1000
end seed species
begin observables
  Molecules A_p A(s~p)
end observables
begin energy patterns
  A(s~p) E_b
end energy patterns
begin barrier patterns
  A(s~u) -> A(s~p) Gb
end barrier patterns
begin reaction rules
  A(s~u) <-> A(s~p) Arrhenius(phi, Ea0)
end reaction rules
end model
"""
    (tmp_path / "bar_rnf.rnf").write_text(
        "begin\n  sim 0.5 2\n  set Ea0 0.0\n  set Gb 0.0\n  update\n  sim 0.5 2\nend\n",
        encoding="utf-8",
    )
    for label, extra_env in (
        ("direct", {"BNG_NFSIM_GENERAL_ENERGY": "1"}),
        (
            "xml",
            {
                "BNG_NFSIM_GENERAL_ENERGY": "1",
                "BNG_NFSIM_FORCE_XML": "1",
                "BNG_NFSIM_ALLOW_XML_FALLBACK": "1",
            },
        ),
    ):
        rnf_bngl = (
            base_model
            + f'\nwriteXML({{file=>"bar_{label}.xml"}})\n'
            + f'simulate({{method=>"nfcore",param=>"-rnf bar_rnf.rnf",prefix=>"bar_{label}",seed=>11}})\n'
        )
        proc = _run_bng_cpp(
            rnf_bngl,
            tmp_path,
            filename=f"bar_{label}.bngl",
            extra_env=extra_env,
        )
        assert proc.returncode == 0, proc.stderr + proc.stdout
        gdat = _parse_gdat(tmp_path / f"bar_{label}.gdat")
        assert gdat["A_p"][2] < 5.0
        assert gdat["A_p"][-1] > 200.0


def test_r2_nfcore_04_dor_matchonce_and_dor2_reactant_count_dirty(
    tmp_path: Path,
) -> None:
    """R2-NFCORE-04: DORRxnClass honors MatchOnce; DOR2RxnClass refreshes reactantCountDirty."""
    dor_src = """
begin model
begin parameters
  k0 0.5
end parameters
begin molecule types
  A(b~0~P,b~0~P,t~0~1)
end molecule types
begin seed species
  A(b~0,b~0,t~1) 150
end seed species
begin observables
  Molecules obs_t A(t~1)
  Molecules A_pp A(b~P,b~P)
  Species A_has0 A(b~0)
end observables
begin functions
  f_dor(x) = k0 * (1.0 + obs_t(x))
end functions
begin reaction rules
  %x:A(b~0) -> %x:A(b~P) f_dor(x) MatchOnce
end reaction rules
end model
"""
    ode_dor = _run_ode_final(dor_src, ["A_pp", "A_has0"], t_end=0.5)
    ens_dor = _run_nfcore_ensemble(dor_src, ["A_pp", "A_has0"], t_end=0.5, n_runs=24)
    _assert_close(ens_dor["A_pp"][0], ens_dor["A_pp"][1], ode_dor["A_pp"])
    _assert_close(ens_dor["A_has0"][0], ens_dor["A_has0"][1], ode_dor["A_has0"])

    # Also test DOR with reactant_1() + MatchOnce (per-complex reactant count).
    dor_rc_src = """
begin model
begin parameters
  k0 0.01
end parameters
begin molecule types
  A(b~0~P,b~0~P,t~0~1)
end molecule types
begin seed species
  A(b~0,b~0,t~1) 150
end seed species
begin observables
  Molecules obs_t A(t~1)
  Molecules A_up A(b~0,b~P)
end observables
begin functions
  f_dor_rc(x) = k0 * reactant_1() * (1.0 + obs_t(x))
end functions
begin reaction rules
  %x:A(b~0,b~0) -> %x:A(b~P,b~0) f_dor_rc(x) MatchOnce
end reaction rules
end model
"""
    # Exact ODE: dN/dt = -N * (k0 * N * 2), N(0)=150, t=0.2 -> 150 / (1 + 150*2*0.01*0.2) = 150/1.6 = 93.75 -> A_up = 56.25.
    ens_dor_rc = _run_nfcore_ensemble(dor_rc_src, ["A_up"], t_end=0.2, n_runs=24)
    _assert_close(ens_dor_rc["A_up"][0], ens_dor_rc["A_up"][1], 56.25)

    dor2_src = """
begin model
begin parameters
  k_supply 5000.0
end parameters
begin molecule types
  C()
  A(s~0~P,m~0~1)
  B(s~0~P,n~0~1)
end molecule types
begin seed species
  C() 500
  A(s~0,m~1) 5
  B(s~0,n~1) 100
end seed species
begin observables
  Molecules obs_m A(m~1)
  Molecules obs_n B(n~1)
  Molecules B_p B(s~P)
end observables
begin functions
  g1(x) = 0.0002 * reactant_1() * obs_m(x)
  g2(y) = obs_n(y)
end functions
begin reaction rules
  C() -> A(s~0,m~1) k_supply
  %x:A(s~0) + %y:B(s~0) -> %x:A(s~P) + %y:B(s~P) g1(x) * g2(y)
end reaction rules
end model
"""
    # At t=0 without reactant_1() refresh, g1 stays 0.0002*5=0.001 (~0.25 reactions in 0.05s);
    # with reactantCountDirty refresh, A grows from 5 to ~115, driving >> 5 B_p reactions.
    ens_dor2 = _run_nfcore_ensemble(dor2_src, ["B_p"], t_end=0.05, n_runs=20)
    assert ens_dor2["B_p"][0] > 5.0


def test_r2_nfcore_05_count_unique_species_and_xml(tmp_path: Path) -> None:
    """R2-NFCORE-05: Species CountUnique short-circuits on first match and XML parses countUnique=1."""
    src = """
begin model
setOption("SpeciesObservables","CountUnique")
setOption("MoleculesObservables","CountUnique")
begin molecule types
  A(b)
  B(c)
end molecule types
begin seed species
  A(b!1).B(c!1) 10
  A(b!1).A(b!1) 7
end seed species
begin observables
  Species SpMix A==1, B==1
  Species SpFalseFirst A==2, B==1
  Molecules MolDimer A(b!1).A(b!1)
end observables
begin reaction rules
end reaction rules
end model
"""
    res_direct = cpp.simulate_nf(
        cpp.parse_string(src), t_end=0.1, n_steps=1, seed=1, require_direct=True
    )
    assert float(res_direct["observables"]["SpMix"][-1]) == 10.0
    assert float(res_direct["observables"]["SpFalseFirst"][-1]) == 7.0
    assert float(res_direct["observables"]["MolDimer"][-1]) == 7.0

    proc_xml = _run_bng_cpp(
        src
        + '\nsimulate({method=>"nfcore",t_end=>0.1,n_steps=>1,prefix=>"cu_xml",seed=>1})\n',
        tmp_path,
        filename="cu_xml.bngl",
        extra_env={"BNG_NFSIM_FORCE_XML": "1", "BNG_NFSIM_ALLOW_XML_FALLBACK": "1"},
    )
    assert proc_xml.returncode == 0, proc_xml.stderr + proc_xml.stdout
    gdat = _parse_gdat(tmp_path / "cu_xml.gdat")
    assert gdat["SpMix"][-1] == 10.0
    assert gdat["SpFalseFirst"][-1] == 7.0
    assert gdat["MolDimer"][-1] == 7.0


def test_r2_nfcore_06_composite_tfun_local_obs_and_two_arg_local(
    tmp_path: Path,
) -> None:
    """R2-NFCORE-06: CompositeFunction + local tfun(..., obs(x)) and 2-arg local functions."""
    tfun_src = """
begin model
begin molecule types
  A(s~u~p,k~0~1)
end molecule types
begin seed species
  A(s~u,k~1) 100
  A(s~u,k~0) 100
end seed species
begin observables
  Molecules obs_k A(k~1)
  Molecules A_p A(s~p)
end observables
begin functions
  g_bonus(x) = 0.5 + obs_k(x)
  f_tfun(x) = tfun([0, 1, 2], [0.5, 4.0, 4.0], obs_k(x)) + g_bonus(x)
end functions
begin reaction rules
  %x:A(s~u) -> %x:A(s~p) f_tfun(x)
end reaction rules
end model
"""
    expected_tfun = 100.0 * (1.0 - math.exp(-0.2 * (4.0 + 1.5))) + 100.0 * (
        1.0 - math.exp(-0.2 * (0.5 + 0.5))
    )
    ens_tfun = _run_nfcore_ensemble(tfun_src, ["A_p"], t_end=0.2, n_runs=24)
    _assert_close(ens_tfun["A_p"][0], ens_tfun["A_p"][1], expected_tfun)

    proc_tfun_xml = _run_bng_cpp(
        tfun_src
        + '\nsimulate({method=>"nfcore",t_end=>0.2,n_steps=>2,prefix=>"tfun_xml",seed=>5})\n',
        tmp_path,
        filename="tfun_xml.bngl",
        extra_env={"BNG_NFSIM_FORCE_XML": "1", "BNG_NFSIM_ALLOW_XML_FALLBACK": "1"},
    )
    assert proc_tfun_xml.returncode == 0, proc_tfun_xml.stderr + proc_tfun_xml.stdout
    gdat_tfun = _parse_gdat(tmp_path / "tfun_xml.gdat")
    assert gdat_tfun["A_p"][-1] > 40.0

    two_arg_src = """
begin model
begin molecule types
  A(b,k~0~1)
  B(b,s~0~P,m~0~1)
end molecule types
begin seed species
  A(b!1,k~1).B(b!1,s~0,m~1) 120
  A(b!1,k~0).B(b!1,s~0,m~0) 120
end seed species
begin observables
  Molecules ox A(k~1)
  Molecules oy B(m~1)
  Molecules B_p B(s~P)
end observables
begin functions
  f2(x, y) = 0.5 + 2.0 * ox(x) + 1.0 * oy(y)
end functions
begin reaction rules
  A(b!1)%x.B(b!1,s~0)%y -> A(b!1)%x.B(b!1,s~P)%y f2(x, y)
end reaction rules
end model
"""
    ode_two = _run_ode_final(two_arg_src, ["B_p"], t_end=0.2)
    ens_two = _run_nfcore_ensemble(two_arg_src, ["B_p"], t_end=0.2, n_runs=20)
    _assert_close(ens_two["B_p"][0], ens_two["B_p"][1], ode_two["B_p"])

    proc_two_xml = _run_bng_cpp(
        two_arg_src
        + '\nsimulate({method=>"nfcore",t_end=>0.2,n_steps=>2,prefix=>"two_xml",seed=>9})\n',
        tmp_path,
        filename="two_xml.bngl",
        extra_env={"BNG_NFSIM_FORCE_XML": "1", "BNG_NFSIM_ALLOW_XML_FALLBACK": "1"},
    )
    assert proc_two_xml.returncode == 0, proc_two_xml.stderr + proc_two_xml.stdout

    split_src = """
begin model
begin molecule types
  A(k~0~1)
  B(s~0~P,m~0~1)
end molecule types
begin seed species
  A(k~1) 20
  B(s~0,m~1) 20
end seed species
begin observables
  Molecules ox A(k~1)
  Molecules oy B(m~1)
end observables
begin functions
  f2(x, y) = ox(x) + oy(y)
end functions
begin reaction rules
  %x:A() + %y:B(s~0) -> %x:A() + %y:B(s~P) f2(x, y)
end reaction rules
end model
"""
    with pytest.raises(Exception):
        cpp.simulate_nf(
            cpp.parse_string(split_src),
            t_end=0.1,
            n_steps=1,
            seed=1,
            require_direct=True,
        )


def test_r2_nfcore_07_xml_arrhenius_wildcard_compartment_fail_closed(
    tmp_path: Path,
) -> None:
    """R2-NFCORE-07: XML Arrhenius binding rejects wildcard compartment on non-uniform sizes."""
    src = """
begin model
begin parameters
  Ea0 0.0
  E_ab 0.0
end parameters
begin compartments
  C1 3 1.0
  C2 3 5.0
end compartments
begin molecule types
  A(b)
  B(b)
end molecule types
begin seed species
  @C1:A(b) 50
  @C1:B(b) 50
  @C2:B(b) 50
end seed species
begin energy patterns
  A(b!1).B(b!1) E_ab
end energy patterns
begin reaction rules
  @C1:A(b) + B(b) -> @C1:A(b!1).B(b!1) Arrhenius(0.5, Ea0)
end reaction rules
end model
simulate({method=>"nfcore",t_end=>0.2,n_steps=>2,prefix=>"wc_xml",seed=>1})
"""
    proc = _run_bng_cpp(
        src,
        tmp_path,
        filename="wc_xml.bngl",
        extra_env={"BNG_NFSIM_FORCE_XML": "1", "BNG_NFSIM_ALLOW_XML_FALLBACK": "1"},
    )
    assert proc.returncode != 0


def test_r2_nfcore_08_move_connected_product_filter_shadow() -> None:
    """R2-NFCORE-08: MoveConnected shadow filter keeps explicit/cross-compartment cargo intact."""
    src = """
begin model
begin compartments
  EC 3 1.0
  PM 2 1.0 EC
  CP 3 1.0 PM
end compartments
begin molecule types
  R(l,c)
  L(r)
  Cargo(r)
end molecule types
begin seed species
  R(l!1,c!2)@CP.L(r!1)@EC.Cargo(r!2)@CP 100
end seed species
begin observables
  Molecules R_pm R()@PM
  Molecules L_ec L()@EC
  Molecules Cargo_cp Cargo()@CP
  Molecules Cargo_pm Cargo()@PM
end observables
begin reaction rules
  R(l!1,c!2)@CP.Cargo(r!2)@CP -> R(l!1,c!2)@PM.Cargo(r!2)@CP 5.0 MoveConnected exclude_products(1, @PM:Cargo())
end reaction rules
end model
"""
    res = cpp.simulate_nf(
        cpp.parse_string(src), t_end=0.5, n_steps=2, seed=4, require_direct=True
    )
    assert float(res["observables"]["R_pm"][-1]) > 50.0
    assert float(res["observables"]["L_ec"][-1]) == 100.0
    assert float(res["observables"]["Cargo_cp"][-1]) == 100.0
    assert float(res["observables"]["Cargo_pm"][-1]) == 0.0

    src_cross = """
begin model
begin compartments
  EC 3 1.0
  PM 2 1.0 EC
  CP 3 1.0 PM
end compartments
begin molecule types
  R(l,c)
  L(r)
  Cargo(r)
end molecule types
begin seed species
  R(l!1,c!2)@CP.L(r!1)@EC.Cargo(r!2)@CP 100
end seed species
begin observables
  Molecules R_pm R()@PM
  Molecules L_ec L()@EC
  Molecules Cargo_pm Cargo()@PM
end observables
begin reaction rules
  R(l!1)@CP.L(r!1)@EC -> R(l!1)@PM.L(r!1)@EC 5.0 MoveConnected exclude_products(1, @PM:L())
end reaction rules
end model
"""
    res_cross = cpp.simulate_nf(
        cpp.parse_string(src_cross), t_end=0.5, n_steps=2, seed=5, require_direct=True
    )
    assert float(res_cross["observables"]["R_pm"][-1]) > 50.0
    assert float(res_cross["observables"]["L_ec"][-1]) == 100.0
    assert float(res_cross["observables"]["Cargo_pm"][-1]) > 50.0


def test_r2_core_01_hybrid_population_mapped_arrhenius(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """R2-CORE-01: Population-mapped Arrhenius rules (with Energy/Barrier) run in NFsim."""
    monkeypatch.setenv("BNG_NFSIM_GENERAL_ENERGY", "1")
    src = """
begin model
begin parameters
  phi 0.5
  Ea0 2.0
  Gb 1.0
  E_ab -1.5
end parameters
begin molecule types
  A(b)
  B(b)
end molecule types
begin seed species
  A(b) 200
  B(b) 200
end seed species
begin observables
  Molecules AB A(b!1).B(b!1)
end observables
begin energy patterns
  A(b!1).B(b!1) E_ab
end energy patterns
begin barrier patterns
  A(b) + B(b) -> A(b!1).B(b!1) Gb
end barrier patterns
begin population maps
  A(b) -> P_A()
  B(b) -> P_B()
  A(b!1).B(b!1) -> P_AB()
end population maps
begin reaction rules
  A(b) + B(b) <-> A(b!1).B(b!1) Arrhenius(phi, Ea0)
end reaction rules
end model
"""
    ode = _run_ode_final(src, ["AB"], t_end=2.0)

    hpp_bngl = src + '\ngenerate_hybrid_model({prefix=>"h_arr",execute=>0,safe=>1})\n'
    proc = _run_bng_cpp(
        hpp_bngl,
        tmp_path,
        filename="gen_hpp.bngl",
        extra_env={"BNG_NFSIM_GENERAL_ENERGY": "1"},
    )
    assert proc.returncode == 0, proc.stderr + proc.stdout
    hpp_text = (tmp_path / "h_arr_hpp.bngl").read_text(encoding="utf-8")
    ens = _run_nfcore_ensemble(hpp_text, ["AB"], t_end=2.0, n_runs=20)
    _assert_close(ens["AB"][0], ens["AB"][1], ode["AB"])


def test_r2_core_03_symmetric_bivalent_cooperative_energy() -> None:
    """R2-CORE-03: Symmetric A(b,b) + cooperative EnergyPattern uses consistent branches."""
    src = """
begin model
begin parameters
  phi 0.5
  Ea0 4.0
  E_bind -1.0
  E_coop -2.0
end parameters
begin molecule types
  A(b,b)
  B(x)
end molecule types
begin seed species
  A(b,b) 100
  B(x) 200
end seed species
begin observables
  Molecules A_bound2 A(b!+,b!+)
  Molecules B_bound B(x!+)
end observables
begin energy patterns
  A(b!1).B(x!1) E_bind
  A(b!+,b!+) E_coop
end energy patterns
begin reaction rules
  A(b) + B(x) <-> A(b!1).B(x!1) Arrhenius(phi, Ea0)
end reaction rules
end model
"""
    ode = _run_ode_final(src, ["A_bound2", "B_bound"], t_end=15.0)
    ens = _run_nfcore_ensemble(src, ["A_bound2", "B_bound"], t_end=15.0, n_runs=24)
    _assert_close(ens["A_bound2"][0], ens["A_bound2"][1], ode["A_bound2"])
    _assert_close(ens["B_bound"][0], ens["B_bound"][1], ode["B_bound"])


def test_r2_fuzz_01_rnf_step_bounds(tmp_path: Path) -> None:
    """R2-FUZZ-01: RNF sim and eq reject negative or huge output step counts cleanly."""
    base = """
begin model
begin molecule types
  A()
end molecule types
begin seed species
  A() 10
end seed species
begin observables
  Molecules A_tot A()
end observables
begin reaction rules
end reaction rules
end model
"""
    for idx, rnf_cmd in enumerate(
        ("sim 1.0 10000001", "sim 1.0 -1", "eq 1.0 10000001", "eq 1.0 -5")
    ):
        (tmp_path / f"fuzz_{idx}.rnf").write_text(
            f"begin\n  {rnf_cmd}\nend\n", encoding="utf-8"
        )
        src = (
            base
            + f'\nwriteXML({{file=>"fuzz_{idx}.xml"}})\n'
            + f'simulate({{method=>"nfcore",param=>"-rnf fuzz_{idx}.rnf",prefix=>"fuzz_{idx}",seed=>1}})\n'
        )
        proc = _run_bng_cpp(src, tmp_path, filename=f"fuzz_{idx}.bngl")
        assert proc.returncode != 0, f"Expected error for RNF command '{rnf_cmd}'"

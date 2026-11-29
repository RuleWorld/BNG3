"""Regression tests for Round 1 Hydrogen audit fixes in embedded NFcore / NFinput."""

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
    mean: float, se: float, expected: float, rel_tol: float = 0.05, z_max: float = 4.5
) -> None:
    tol = max(z_max * se, abs(expected) * rel_tol, 1.0)
    assert abs(mean - expected) <= tol, (
        f"NFcore mean={mean:.3f} (se={se:.3f}) diverged from expected={expected:.3f} "
        f"(diff={mean - expected:+.3f}, tol={tol:.3f})"
    )


def test_r1_nfcore_01_compartment_seed_overrides(tmp_path: Path) -> None:
    """R1-NFCORE-01: Prior ODE network does not zero out compartmented seed species."""
    src = """
begin model
begin parameters
  V_ec 2.0
  V_cp 5.0
  k_synth 10.0
  k_move 1.0
  k_fix 1.0
end parameters
begin molecule types
  A(b)
  B(a)
  F(s~u~p)
end molecule types
begin compartments
  EC 3 V_ec
  PM 2 1.0 EC
  CP 3 V_cp PM
end compartments
begin seed species
  @EC:A(b!1).B(a!1) 100
  $@CP:F(s~u) 50
end seed species
begin observables
  Molecules A_cp @CP:A()
  Molecules A_tot A()
end observables
begin reaction rules
  0 -> @CP:A(b) k_synth
  @EC:A(b!1).B(a!1) -> @CP:A(b!1).B(a!1) k_move MoveConnected
  @CP:F(s~u) -> @CP:F(s~p) k_fix
end reaction rules
end model

simulate({method=>"ode",t_end=>0.2,n_steps=>1,prefix=>"dbg18_ode"})
resetConcentrations()
simulate({method=>"nfcore",t_end=>0.2,n_steps=>1,prefix=>"dbg18_nf",seed=>1})
"""
    proc = _run_bng_cpp(src, tmp_path, filename="repro18.bngl")
    assert proc.returncode == 0, proc.stderr + proc.stdout
    ode = _parse_gdat(tmp_path / "dbg18_ode.gdat")
    nf = _parse_gdat(tmp_path / "dbg18_nf.gdat")
    assert nf["A_tot"][0] == pytest.approx(100.0)
    assert nf["A_cp"][0] == pytest.approx(0.0)
    assert abs(nf["A_tot"][-1] - ode["A_tot"][-1]) < 20.0
    assert abs(nf["A_cp"][-1] - ode["A_cp"][-1]) < 20.0


def _rule_level_dimer_ap(rate_fn) -> float:
    """Integrate the exact rule-level per-complex dimer rate over [0, 0.2].

    For {MatchOnce}A(s~u) -> A(s~p) on A(b!1,s~u).A(b!1,s~u), species-expanded
    BNGL networks evaluate nonlinear laws separately on S1=A(u).A(u) and
    S2=A(p).A(u), whereas rule-based NFsim evaluates one rule rate over the
    total distinct reactive complex count X = S1 + S2.
    """
    s1, s2, s3 = 5000.0, 0.0, 0.0
    n_steps = 4000
    dt = 0.2 / n_steps

    def rhs(y1: float, y2: float) -> tuple[float, float, float]:
        tot = y1 + y2
        r = rate_fn(tot) if tot > 0.0 else 0.0
        r1 = r * (y1 / tot) if tot > 0.0 else 0.0
        r2 = r * (y2 / tot) if tot > 0.0 else 0.0
        return -r1, r1 - r2, r2

    for _ in range(n_steps):
        k1 = rhs(s1, s2)
        k2 = rhs(s1 + 0.5 * dt * k1[0], s2 + 0.5 * dt * k1[1])
        k3 = rhs(s1 + 0.5 * dt * k2[0], s2 + 0.5 * dt * k2[1])
        k4 = rhs(s1 + dt * k3[0], s2 + dt * k3[1])
        s1 += (dt / 6.0) * (k1[0] + 2.0 * k2[0] + 2.0 * k3[0] + k4[0])
        s2 += (dt / 6.0) * (k1[1] + 2.0 * k2[1] + 2.0 * k3[1] + k4[1])
        s3 += (dt / 6.0) * (k1[2] + 2.0 * k2[2] + 2.0 * k3[2] + k4[2])
    return s2 + 2.0 * s3


def test_r1_nfcore_02_nonlinear_matchonce_and_whole_deletion() -> None:
    """R1-NFCORE-02: Sat, Hill, and Functional rules count per complex under MatchOnce/whole-deletion."""
    src_sat_mo = """
begin model
begin parameters
  k0 5000.0
  K 5000.0
end parameters
begin molecule types
  A(b,s~u~p)
end molecule types
begin seed species
  A(b!1,s~u).A(b!1,s~u) 5000
end seed species
begin observables
  Molecules A_p A(s~p)
end observables
begin reaction rules
  {MatchOnce}A(s~u) -> A(s~p) Sat(k0,K)
end reaction rules
end model
"""
    expected_sat_mo = _rule_level_dimer_ap(lambda tot: 5000.0 * tot / (5000.0 + tot))
    ens_sat_mo = _run_nfcore_ensemble(src_sat_mo, ["A_p"], t_end=0.2, n_runs=24)
    _assert_close(*ens_sat_mo["A_p"], expected_sat_mo)

    src_sat_wd = """
begin model
begin parameters
  k0 5000.0
  K 5000.0
end parameters
begin molecule types
  A(b)
end molecule types
begin seed species
  A(b!1).A(b!1) 5000
end seed species
begin observables
  Molecules A_tot A()
end observables
begin reaction rules
  A(b!+) -> 0 Sat(k0,K)
end reaction rules
end model
"""
    ode_sat_wd = _run_ode_final(src_sat_wd, ["A_tot"], t_end=0.2)
    ens_sat_wd = _run_nfcore_ensemble(src_sat_wd, ["A_tot"], t_end=0.2, n_runs=24)
    _assert_close(*ens_sat_wd["A_tot"], ode_sat_wd["A_tot"])

    src_hill_mo = """
begin model
begin parameters
  k0 5000.0
  K 5000.0
end parameters
begin molecule types
  A(b,s~u~p)
end molecule types
begin seed species
  A(b!1,s~u).A(b!1,s~u) 5000
end seed species
begin observables
  Molecules A_p A(s~p)
end observables
begin reaction rules
  {MatchOnce}A(s~u) -> A(s~p) Hill(k0,K,2)
end reaction rules
end model
"""
    expected_hill_mo = _rule_level_dimer_ap(
        lambda tot: 5000.0 * (tot**2) / (5000.0**2 + tot**2)
    )
    ens_hill_mo = _run_nfcore_ensemble(src_hill_mo, ["A_p"], t_end=0.2, n_runs=24)
    _assert_close(*ens_hill_mo["A_p"], expected_hill_mo)

    src_func_mo = """
begin model
begin molecule types
  A(b,s~u~p)
end molecule types
begin seed species
  A(b!1,s~u).A(b!1,s~u) 5000
end seed species
begin observables
  Molecules A_p A(s~p)
end observables
begin functions
  f_sat() = 5000.0 / (5000.0 + reactant_1())
end functions
begin reaction rules
  {MatchOnce}A(s~u) -> A(s~p) f_sat()
end reaction rules
end model
"""
    ens_func_mo = _run_nfcore_ensemble(src_func_mo, ["A_p"], t_end=0.2, n_runs=24)
    _assert_close(*ens_func_mo["A_p"], expected_sat_mo)


def test_r1_nfcore_03_local_tfun_local_observable(tmp_path: Path) -> None:
    """R1-NFCORE-03: Local tfun(..., obs(x)) evaluates per-complex local observable cleanly."""
    src = """
begin model
begin parameters
  k 1.0
end parameters
begin molecule types
  A(b,s~u~p)
  B(a)
  C(s~u~p)
  D()
end molecule types
begin seed species
  A(b!1,s~u).B(a!1) 100
  A(b,s~u) 100
  C(s~u) 100
  D() 2
end seed species
begin observables
  Molecules B_obs B()
  Molecules D_obs D()
  Molecules A_p A(s~p)
  Molecules C_p C(s~p)
end observables
begin functions
  f_loc(x) = tfun([0.0, 1.0, 2.0], [0.5, 5.0, 10.0], B_obs(x))
  f_glob(x) = tfun([0.0, 1.0, 2.0], [0.5, 5.0, 10.0], D_obs())
end functions
begin reaction rules
  %x::A(s~u) -> %x::A(s~p) f_loc(x)
  %y::C(s~u) -> %y::C(s~p) f_glob(y)
end reaction rules
end model
"""
    expected_ap_05 = 100.0 * (1.0 - math.exp(-2.5)) + 100.0 * (1.0 - math.exp(-0.25))
    expected_cp_05 = 100.0 * (1.0 - math.exp(-5.0))
    ens = _run_nfcore_ensemble(
        src, ["A_p", "C_p"], t_end=0.5, n_steps=5, n_runs=30, require_direct=True
    )
    _assert_close(*ens["A_p"], expected_ap_05)
    _assert_close(*ens["C_p"], expected_cp_05)


def test_r1_nfcore_04_nested_local_composite_with_global_obs(tmp_path: Path) -> None:
    """R1-NFCORE-04: Nested local/composite functions mixing function calls and global observables."""
    src_nested = """
begin model
begin parameters
  k0 1.0
end parameters
begin molecule types
  A(b,s~u~p)
  B(a)
end molecule types
begin seed species
  A(b!1,s~u).B(a!1) 100
  B(a) 50
end seed species
begin observables
  Molecules B_in_comp A(b!1).B(a!1)
  Molecules B_tot B()
  Molecules A_p A(s~p)
end observables
begin functions
  g(x) = if(B_in_comp(x) > 0, 2.0, 0.5)
  h(x) = g(x) + 0.01 * B_tot()
end functions
begin reaction rules
  %x::A(s~u) -> %x::A(s~p) h(x)
end reaction rules
end model
"""
    ode_nested = _run_ode_final(src_nested, ["A_p"], t_end=1.0)
    ens_nested = _run_nfcore_ensemble(
        src_nested, ["A_p"], t_end=1.0, n_runs=24, require_direct=True
    )
    _assert_close(*ens_nested["A_p"], ode_nested["A_p"])

    src_comp_obs = """
begin model
begin molecule types
  A(x,y,s~u~p)
  B(z)
end molecule types
begin seed species
  A(x,y!1,s~u).B(z!1) 100
end seed species
begin observables
  Molecules B_obs B()
  Molecules A_p A(s~p)
end observables
begin functions
  g() = 2.0
  f(m) = g() + B_obs()
end functions
begin reaction rules
  %x::A(x,s~u) -> %x::A(x,s~p) 0.01*f(x)
end reaction rules
end model
"""
    ode_comp = _run_ode_final(src_comp_obs, ["A_p"], t_end=0.2)
    ens_comp = _run_nfcore_ensemble(
        src_comp_obs, ["A_p"], t_end=0.2, n_runs=24, require_direct=True
    )
    _assert_close(*ens_comp["A_p"], ode_comp["A_p"])

    # Also test XML fallback path for both models.
    proc_xml = _run_bng_cpp(
        src_nested
        + '\nsimulate({method=>"nfcore",t_end=>1,n_steps=>2,prefix=>"nested_xml",seed=>1})\n',
        tmp_path,
        filename="nested_xml.bngl",
        extra_env={"BNG_NFSIM_FORCE_XML": "1", "BNG_NFSIM_ALLOW_XML_FALLBACK": "1"},
    )
    assert proc_xml.returncode == 0, proc_xml.stderr + proc_xml.stdout
    gdat_xml = _parse_gdat(tmp_path / "nested_xml.gdat")
    assert abs(gdat_xml["A_p"][-1] - ode_nested["A_p"]) < 15.0


def test_r1_nfcore_05_reactant_count_in_local_fn_and_dor(tmp_path: Path) -> None:
    """R1-NFCORE-05: reactant_N() works inside local functions and uses per-complex counts in DOR."""
    src_inside = """
begin model
begin molecule types
  A(b,b)
  C(a)
  B(s~u~p)
end molecule types
begin seed species
  A(b!1,b!2).C(a!1).C(a!2) 10
  B(s~u) 100
end seed species
begin observables
  Molecules B_p B(s~p)
end observables
begin functions
  f(x) = 0.1 * reactant_1() * (1 + B_p(x))
end functions
begin reaction rules
  A(b!+) + %x::B(s~u) -> A(b!+) + %x::B(s~p) f(x)
end reaction rules
end model
"""
    # Finite-network ODE rejects reactant_1() without a scope argument, so
    # verify against an equivalent fixed-rate ODE reference model (10 complexes,
    # pure-context A(b!+) counted once per complex => 10 * 0.1 * 10 = 10.0/s per B(s~u))
    # and the exact analytic expectation at t=0.1 (strong sensitivity to 10 vs 20).
    src_inside_ode_ref = """
begin model
begin molecule types
  A(b,b)
  C(a)
  B(s~u~p)
end molecule types
begin seed species
  A(b!1,b!2).C(a!1).C(a!2) 10
  B(s~u) 100
end seed species
begin observables
  Molecules B_p B(s~p)
end observables
begin functions
  f_ref() = 0.1 * 10.0
end functions
begin reaction rules
  A(b!+) + B(s~u) -> A(b!+) + B(s~p) f_ref()
end reaction rules
end model
"""
    ode_inside = _run_ode_final(src_inside_ode_ref, ["B_p"], t_end=0.1)
    assert ode_inside["B_p"] == pytest.approx(100.0 * (1.0 - math.exp(-1.0)), rel=1e-6)
    ens_inside = _run_nfcore_ensemble(
        src_inside, ["B_p"], t_end=0.1, n_runs=24, require_direct=True
    )
    _assert_close(*ens_inside["B_p"], ode_inside["B_p"])

    proc_xml = _run_bng_cpp(
        src_inside
        + '\nsimulate({method=>"nfcore",t_end=>0.5,n_steps=>2,prefix=>"dor_xml",seed=>1})\n',
        tmp_path,
        filename="dor_xml.bngl",
        extra_env={"BNG_NFSIM_FORCE_XML": "1", "BNG_NFSIM_ALLOW_XML_FALLBACK": "1"},
    )
    assert proc_xml.returncode == 0, proc_xml.stderr + proc_xml.stdout

    src_complex = """
begin model
begin parameters
  k 0.01
end parameters
begin molecule types
  A(b,s~u~p)
  B(s~u~p)
end molecule types
begin seed species
  A(b!1,s~u).A(b!1,s~p) 10
  B(s~u) 1000
end seed species
begin observables
  Molecules B_p B(s~p)
end observables
begin functions
  f(x) = 1.0 + B_p(x)
end functions
begin reaction rules
  A(b!+) + %x::B(s~u) -> A(b!+) + %x::B(s~p) k*reactant_1()*f(x)
end reaction rules
end model
"""
    # Exact rate per B(s~u) is k * 10 * (1 + 0) = 0.1/s => 1000 * (1 - exp(-0.02))?
    # Wait: A(b!1,s~u).A(b!1,s~p) has 10 dimers; reactant_1() is 10 complexes, and
    # A(b!+) is pure context so rate is k * 10 * 10 * (1 + 0) = 1.0/s -> 1000*(1-exp(-0.2)) = 181.27!
    expected_bp = 1000.0 * (1.0 - math.exp(-0.2))
    ens_complex = _run_nfcore_ensemble(
        src_complex, ["B_p"], t_end=0.2, n_runs=30, require_direct=True
    )
    _assert_close(*ens_complex["B_p"], expected_bp)


def test_r1_nfcore_06_symmetric_reaction_center_sat_mm_hill() -> None:
    """R1-NFCORE-06: Symmetric reaction-center components support Sat, MM, and Hill in direct NFcore."""
    src_sat = """
begin model
begin parameters
  k0 10.0
  K 5.0
end parameters
begin molecule types
  A(b,b)
  B(a)
end molecule types
begin seed species
  A(b,b) 100
  B(a) 100
end seed species
begin observables
  Molecules AB A(b!1).B(a!1)
end observables
begin reaction rules
  A(b) + B(a) -> A(b!1).B(a!1) Sat(k0,K)
end reaction rules
end model
"""
    ode_sat = _run_ode_final(src_sat, ["AB"], t_end=0.2)
    ens_sat = _run_nfcore_ensemble(
        src_sat, ["AB"], t_end=0.2, n_runs=20, require_direct=True
    )
    _assert_close(*ens_sat["AB"], ode_sat["AB"])

    src_hill = src_sat.replace("Sat(k0,K)", "Hill(k0,K,2)")
    ode_hill = _run_ode_final(src_hill, ["AB"], t_end=0.2)
    ens_hill = _run_nfcore_ensemble(
        src_hill, ["AB"], t_end=0.2, n_runs=20, require_direct=True
    )
    _assert_close(*ens_hill["AB"], ode_hill["AB"])

    src_mm = src_sat.replace("Sat(k0,K)", "MM(k0,K)")
    model_mm = cpp.parse_string(src_mm)
    res_mm = cpp.simulate_nf(
        model_mm, t_end=0.2, n_steps=4, seed=1, require_direct=True
    )
    assert res_mm["observables"]["AB"][-1] > 0.0


def test_r1_nfcore_07_molecules_countunique_or_stoich() -> None:
    """R1-NFCORE-07: Failed quantifier on one OR term does not abort remaining CountUnique terms."""
    src = """
setOption("MoleculesObservables","CountUnique")
begin model
begin parameters
  k1 1.0
end parameters
begin molecule types
  A(b)
end molecule types
begin seed species
  A(b!1).A(b!1) 10
end seed species
begin observables
  Molecules obs_cu_quant A()==5 A(b!1).A(b!1)
end observables
begin reaction rules
  A(b!1).A(b!1) -> A(b!1).A(b!1) k1
end reaction rules
end model
"""
    model = cpp.parse_string(src)
    res = cpp.simulate_nf(model, t_end=0.1, n_steps=1, seed=1, require_direct=True)
    assert res["observables"]["obs_cu_quant"][0] == pytest.approx(10.0)
    assert res["observables"]["obs_cu_quant"][-1] == pytest.approx(10.0)


def test_r1_nfcore_08_xml_bng3expr_and_negative_ele_rate(tmp_path: Path) -> None:
    """R1-NFCORE-08: XML path honors bng3Expression on Sat/Hill/MM update and rejects negative Ele rates."""
    src_rnf = """
begin model
begin parameters
  k0 10.0
  K 5.0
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
begin reaction rules
  A(s~u) -> A(s~p) Sat(2*k0, K+1)
end reaction rules
end model

writeXML({file=>"repro24.xml"})
simulate({method=>"nfcore",param=>"-rnf repro24.rnf",prefix=>"rnf24",seed=>1})
"""
    (tmp_path / "repro24.rnf").write_text(
        "begin\n  sim 0.5 2\n  set k0 100.0\n  update\n  sim 0.5 2\nend\n",
        encoding="utf-8",
    )
    proc_xml = _run_bng_cpp(
        src_rnf,
        tmp_path,
        filename="repro24.bngl",
        extra_env={"BNG_NFSIM_FORCE_XML": "1", "BNG_NFSIM_ALLOW_XML_FALLBACK": "1"},
    )
    assert proc_xml.returncode == 0, proc_xml.stderr + proc_xml.stdout
    gdat = _parse_gdat(tmp_path / "rnf24.gdat")
    # At t=0.5, rate is ~20/s -> ~10 A_p; after set k0 100; update, rate is ~200/s -> ~110 A_p.
    assert (
        gdat["A_p"][-1] > 70.0
    ), f"Sat bng3Expression did not update under XML RNF: {gdat['A_p']}"

    src_hill_rnf = src_rnf.replace("Sat(2*k0, K+1)", "Hill(2*k0, K+1, 2)")
    src_hill_rnf = src_hill_rnf.replace("repro24", "repro24_hill").replace(
        "rnf24", "rnf24_hill"
    )
    (tmp_path / "repro24_hill.rnf").write_text(
        "begin\n  sim 0.5 2\n  set k0 100.0\n  update\n  sim 0.5 2\nend\n",
        encoding="utf-8",
    )
    proc_hill = _run_bng_cpp(
        src_hill_rnf,
        tmp_path,
        filename="repro24_hill.bngl",
        extra_env={"BNG_NFSIM_FORCE_XML": "1", "BNG_NFSIM_ALLOW_XML_FALLBACK": "1"},
    )
    assert proc_hill.returncode == 0, proc_hill.stderr + proc_hill.stdout
    gdat_hill = _parse_gdat(tmp_path / "rnf24_hill.gdat")
    assert (
        gdat_hill["A_p"][-1] > 70.0
    ), f"Hill bng3Expression did not update under XML RNF: {gdat_hill['A_p']}"

    src_neg = """
begin model
begin parameters
  k_neg -5.0
  k_pos 10.0
end parameters
begin molecule types
  A(s~u~p)
  B(s~u~p)
end molecule types
begin seed species
  A(s~u) 10
  B(s~u) 100
end seed species
begin observables
  Molecules A_p A(s~p)
  Molecules B_p B(s~p)
end observables
begin reaction rules
  R1: A(s~u) -> A(s~p) k_neg
  R2: B(s~u) -> B(s~p) k_pos
end reaction rules
end model

simulate({method=>"nfcore",t_end=>0.2,n_steps=>2,prefix=>"neg2_nf",seed=>1})
"""
    proc_neg_xml = _run_bng_cpp(
        src_neg,
        tmp_path,
        filename="neg2.bngl",
        extra_env={"BNG_NFSIM_ALLOW_XML_FALLBACK": "1"},
    )
    assert proc_neg_xml.returncode != 0

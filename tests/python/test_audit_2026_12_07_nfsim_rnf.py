"""Regression tests for 2026-12-07 NFsim/NFcore, NFnext, and RNF audit fixes."""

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
    n_runs: int = 16,
    seed_base: int = 1,
) -> dict[str, tuple[float, float]]:
    model = cpp.parse_string(source)
    samples: dict[str, list[float]] = {name: [] for name in obs_names}
    for i in range(n_runs):
        res = cpp.simulate_nf(model, t_end=t_end, n_steps=2, seed=seed_base + i)
        for name in obs_names:
            samples[name].append(float(res["observables"][name][-1]))
    out: dict[str, tuple[float, float]] = {}
    for name, vals in samples.items():
        arr = np.asarray(vals, dtype=float)
        mean = float(arr.mean())
        se = float(arr.std(ddof=1) / math.sqrt(len(arr))) if len(arr) > 1 else 0.0
        out[name] = (mean, se)
    return out


def _run_nfnext_ensemble(
    source: str,
    obs_names: list[str],
    t_end: float,
    n_runs: int = 16,
    seed_base: int = 1,
) -> dict[str, tuple[float, float]]:
    model = cpp.parse_string(source)
    samples: dict[str, list[float]] = {name: [] for name in obs_names}
    for i in range(n_runs):
        res = cpp.simulate_nfnext(model, [0.0, t_end], seed=seed_base + i)
        for name in obs_names:
            samples[name].append(float(res["observables"][name][-1]))
    out: dict[str, tuple[float, float]] = {}
    for name, vals in samples.items():
        arr = np.asarray(vals, dtype=float)
        mean = float(arr.mean())
        se = float(arr.std(ddof=1) / math.sqrt(len(arr))) if len(arr) > 1 else 0.0
        out[name] = (mean, se)
    return out


def _assert_close_ensemble(
    mean: float,
    se: float,
    expected: float,
    z_max: float = 4.5,
    min_tol: float = 1.5,
) -> None:
    tol = max(z_max * se, min_tol)
    assert abs(mean - expected) <= tol, (
        f"ensemble mean {mean:.3f} +/- {se:.3f} deviates from expected "
        f"{expected:.3f} (tol={tol:.3f})"
    )


def _run_bng_cpp_rnf(
    tmp_path: Path,
    model_text: str,
    rnf_text: str,
) -> subprocess.CompletedProcess[str]:
    bng_cpp = _require_bng_cpp()
    (tmp_path / "run.rnf").write_text(rnf_text, encoding="utf-8")
    bngl_path = tmp_path / "run.bngl"
    bngl_path.write_text(
        model_text
        + '\nbegin actions\n  simulate({method=>"nfcore", param=>"-rnf run.rnf"})\nend actions\n',
        encoding="utf-8",
    )
    return subprocess.run(
        [str(bng_cpp), str(bngl_path)],
        cwd=tmp_path,
        capture_output=True,
        text=True,
        timeout=30,
    )


def test_dor2_asymmetric_transform_count_executes_accurately() -> None:
    """DOR2RxnClass must initialize hasMatched2 using reactant 2's transform count."""
    source_r1_larger = """begin model
begin molecule types
  A(s~u~p,q~0~1,n~0~1,b)
  B(n~0~1,a)
end molecule types
begin observables
  Molecules na A(n~1)
  Molecules nb B(n~1)
  Molecules AB A(b!1).B(a!1)
end observables
begin functions
  f1(x) = (na(x) + 1.0) * 0.05
  f2(y) = (nb(y) + 1.0) * 0.05
end functions
begin seed species
  A(s~u,q~0,n~0,b) 100
  A(s~u,q~0,n~1,b) 100
  B(n~0,a) 100
  B(n~1,a) 100
end seed species
begin reaction rules
  R1: A(s~u,q~0,b)%x + B(a)%y -> A(s~p,q~1,b!1)%x.B(a!1)%y f1(x) * f2(y)
end reaction rules
end model
"""
    source_r2_larger = """begin model
begin molecule types
  A(n~0~1,b)
  B(s~u~p,q~0~1,n~0~1,a)
end molecule types
begin observables
  Molecules na A(n~1)
  Molecules nb B(n~1)
  Molecules AB A(b!1).B(a!1)
end observables
begin functions
  f1(x) = (na(x) + 1.0) * 0.05
  f2(y) = (nb(y) + 1.0) * 0.05
end functions
begin seed species
  A(n~0,b) 100
  A(n~1,b) 100
  B(s~u,q~0,n~0,a) 100
  B(s~u,q~0,n~1,a) 100
end seed species
begin reaction rules
  R1: A(b)%x + B(s~u,q~0,a)%y -> A(b!1)%x.B(s~p,q~1,a!1)%y f1(x) * f2(y)
end reaction rules
end model
"""
    for src in (source_r1_larger, source_r2_larger):
        ode = _run_ode_final(src, ["AB"], t_end=0.5)
        stats_nfcore = _run_nfcore_ensemble(
            src, ["AB"], t_end=0.5, n_runs=16, seed_base=1
        )
        _assert_close_ensemble(*stats_nfcore["AB"], expected=ode["AB"], min_tol=10.0)


def test_nfnext_per_pattern_match_once_prefix_honored() -> None:
    """NFnext must honor per-pattern {MatchOnce} prefixes (stripped from sourceText)."""
    source = """begin model
begin molecule types
  A(s~u~p,s~u~p)
  B(x,b)
end molecule types
begin seed species
  A(s~u,s~u) 1000
  B(x,b!1).B(x,b!1) 10
end seed species
begin observables
  Molecules Ap A(s~p)
end observables
begin reaction rules
  R1: {MatchOnce}A(s~u,s~u) + B(x) -> A(s~p,s~u) + B(x) 0.05
end reaction rules
end model
"""
    ode = _run_ode_final(source, ["Ap"], t_end=0.2)
    stats_nfnext = _run_nfnext_ensemble(
        source, ["Ap"], t_end=0.2, n_runs=16, seed_base=1
    )
    stats_nfcore = _run_nfcore_ensemble(
        source, ["Ap"], t_end=0.2, n_runs=16, seed_base=1
    )
    # Exact ODE ~95.16; ignoring {MatchOnce} on slot 0 gives 2x (~185.9).
    _assert_close_ensemble(*stats_nfnext["Ap"], expected=ode["Ap"], min_tol=8.0)
    _assert_close_ensemble(*stats_nfcore["Ap"], expected=ode["Ap"], min_tol=8.0)


def test_nfnext_asymmetric_match_once_cross_reactant_symmetry() -> None:
    """NFnext must retain cross-reactant symmetry factor when MatchOnce is asymmetric."""
    source = """begin model
begin molecule types
  A(x~u~p,b)
end molecule types
begin seed species
  A(x~u,b!1).A(x~u,b!1) 1000
end seed species
begin observables
  Molecules Xp A(x~p)
end observables
begin reaction rules
  R1: {MatchOnce}A(x~u) + A(x~u) -> A(x~p) + A(x~p) 0.0005
end reaction rules
end model
"""
    ode = _run_ode_final(source, ["Xp"], t_end=0.2)
    stats_nfnext = _run_nfnext_ensemble(
        source, ["Xp"], t_end=0.2, n_runs=16, seed_base=1
    )
    # Exact ODE ~189.53; missing 0.5 symmetry divisor gives 2x (~338).
    _assert_close_ensemble(*stats_nfnext["Xp"], expected=ode["Xp"], min_tol=12.0)


def test_nfcore_within_pattern_symmetry_per_pattern_match_once() -> None:
    """NFcore withinPatternSymmetryFactor must check MatchOnce per reactant pattern."""
    src_pat0_matchonce = """begin model
begin molecule types
  A(b,s~u~p)
  B(x,b)
end molecule types
begin seed species
  A(b!1,s~u).A(b!1,s~u) 1000
  B(x,b!1).B(x,b!1) 100
end seed species
begin observables
  Molecules Ap A(s~p)
end observables
begin reaction rules
  R1: {MatchOnce}A(b!1,s~u).A(b!1,s~u) + B(x) -> A(b!1,s~p).A(b!1,s~p) + B(x) 0.01
end reaction rules
end model
"""
    ode0 = _run_ode_final(src_pat0_matchonce, ["Ap"], t_end=0.2)
    stats0 = _run_nfcore_ensemble(
        src_pat0_matchonce, ["Ap"], t_end=0.2, n_runs=16, seed_base=1
    )
    # Exact ODE ~362.54; double-applying 0.5 symmetry gives 0.5x (~198).
    _assert_close_ensemble(*stats0["Ap"], expected=ode0["Ap"], min_tol=15.0)

    src_pat1_matchonce = """begin model
begin molecule types
  A(s~u~p)
  B(x~0~1,x~0~1)
end molecule types
begin seed species
  A(s~u) 1000
  B(x~0,x~0) 100
end seed species
begin observables
  Molecules Bp B(x~1)
end observables
begin reaction rules
  R1: A(s~u) + {MatchOnce}B(x~0,x~0) -> A(s~p) + B(x~1,x~1) 0.0005
end reaction rules
end model
"""
    ode1 = _run_ode_final(src_pat1_matchonce, ["Bp"], t_end=0.5)
    stats1 = _run_nfcore_ensemble(
        src_pat1_matchonce, ["Bp"], t_end=0.5, n_runs=20, seed_base=1
    )
    # Exact ODE ~43.79; double-applying 0.5 symmetry gives 0.5x (~25).
    _assert_close_ensemble(*stats1["Bp"], expected=ode1["Bp"], min_tol=5.0)

    src_pat0_sym_pat1_matchonce = """begin model
begin molecule types
  A(b,s~u~p)
  B(x~0~1,x~0~1)
end molecule types
begin seed species
  A(b!1,s~u).A(b!1,s~u) 1000
  B(x~0,x~0) 100
end seed species
begin observables
  Molecules Bp B(x~1)
end observables
begin reaction rules
  R1: A(b!1,s~u).A(b!1,s~u) + {MatchOnce}B(x~0,x~0) -> A(b!1,s~p).A(b!1,s~p) + B(x~1,x~1) 0.0005
end reaction rules
end model
"""
    ode2 = _run_ode_final(src_pat0_sym_pat1_matchonce, ["Bp"], t_end=0.5)
    stats2 = _run_nfcore_ensemble(
        src_pat0_sym_pat1_matchonce, ["Bp"], t_end=0.5, n_runs=20, seed_base=1
    )
    _assert_close_ensemble(*stats2["Bp"], expected=ode2["Bp"], min_tol=5.0)


def test_rnf_snapshot_preserves_population_molecule_counts(tmp_path: Path) -> None:
    """RNF saveConcentrations/resetConcentrations must save and restore population counts."""
    model = """begin model
begin parameters
  k 1.0
end parameters
begin molecule types
  A()
end molecule types
begin population types
  P_pop()
end population types
begin seed species
  A() 10
  P_pop() 200
end seed species
begin observables
  Molecules OA A()
  Molecules OP P_pop()
end observables
begin reaction rules
  R1: A() -> 0 k
  R2: P_pop() -> 0 k
end reaction rules
begin population maps
  A() -> P_pop() k
end population maps
end model
"""
    rnf = "-seed 1\nbegin\n  saveConcentrations\n  sim 2.0 1\n  resetConcentrations\n  sim 1e-6 1\nend\n"
    proc = _run_bng_cpp_rnf(tmp_path, model, rnf)
    assert proc.returncode == 0, proc.stderr
    arr = np.loadtxt(tmp_path / "run.gdat")
    assert arr[1, 2] < 100.0
    # After resetConcentrations, both particle A() (10) and population P_pop() (200) restore.
    assert arr[-1, 1] == pytest.approx(10.0)
    assert arr[-1, 2] == pytest.approx(200.0)


def test_nfcore_local_function_step_tfun_uses_exact_breakpoints() -> None:
    """LocalFunction using step TFUN(time()) must use breakpoint stepping, not Lobatto quadrature."""
    source = """begin model
begin molecule types
  A(s~u~p,n~0~1)
end molecule types
begin seed species
  A(s~u,n~0) 500
  A(s~u,n~1) 500
end seed species
begin observables
  Molecules nc A(n~1)
  Molecules Ap A(s~p)
end observables
begin functions
  f_step(x) = tfun([0.0, 0.25, 0.5], [0.0, 4.0, 4.0], time(), method=>"step") * (nc(x) + 1.0)
end functions
begin reaction rules
  R1: A(s~u)%x -> A(s~p)%x f_step(x)
end reaction rules
end model
"""
    model = cpp.parse_string(source)
    t0 = time.monotonic()
    res = cpp.simulate_nf(model, t_end=0.5, n_steps=2, seed=1)
    elapsed = time.monotonic() - t0
    assert elapsed < 3.0, f"step TFUN local function took too long ({elapsed:.2f}s)"
    ap_series = np.asarray(res["observables"]["Ap"], dtype=float)
    assert ap_series[0] == 0.0
    assert ap_series[1] == 0.0  # t=0.25: step was 0 on [0, 0.25)

    # Ensemble average on [0.25, 0.5]: rate=4 for n~0, rate=8 for n~1.
    expected = 500.0 * (1.0 - math.exp(-4.0 * 0.25)) + 500.0 * (
        1.0 - math.exp(-8.0 * 0.25)
    )
    stats = _run_nfcore_ensemble(source, ["Ap"], t_end=0.5, n_runs=16, seed_base=1)
    _assert_close_ensemble(*stats["Ap"], expected=expected, min_tol=15.0)


@pytest.mark.parametrize(
    ("rule", "rnf_update"),
    [
        ("A() + E() -> E() MM(kcat, Km)", "set kcat -5\n  update"),
        ("A() + E() -> E() MM(kcat, Km)", "set Km -5\n  update"),
        ("A() -> 0 Sat(kcat, Km)", "set kcat -5\n  update"),
        ("A() -> 0 Sat(kcat, Km)", "set Km -5\n  update"),
        ("A() -> 0 Hill(kcat, Km, 0.5)", "set kcat -5\n  update"),
        ("A() -> 0 Hill(kcat, Km, 0.5)", "set Km -5\n  update"),
        ("A() + E() -> E() MM(2*kcat, Km)", "set kcat -5\n  update"),
        ("A() -> 0 Sat(2*kcat, Km)", "set Km -5\n  update"),
        ("A() -> 0 Hill(2*kcat, Km, 0.5)", "set Km -5\n  update"),
    ],
)
def test_rnf_negative_saturating_parameter_updates_fail_closed(
    tmp_path: Path, rule: str, rnf_update: str
) -> None:
    """RNF update to negative MM/Sat/Hill constants must throw instead of corrupting a_tot."""
    model = f"""begin model
begin parameters
  kcat 1.0
  Km 10.0
end parameters
begin molecule types
  A()
  E()
end molecule types
begin seed species
  A() 100
  E() 10
end seed species
begin observables
  Molecules OA A()
end observables
begin reaction rules
  {rule}
end reaction rules
end model
"""
    rnf = f"-seed 1\nbegin\n  {rnf_update}\n  sim 1.0 1\nend\n"
    proc = _run_bng_cpp_rnf(tmp_path, model, rnf)
    assert proc.returncode != 0


def test_rnf_add_concentration_handles_spaces_in_pattern(tmp_path: Path) -> None:
    """RNF addConcentration must parse patterns containing internal spaces."""
    model = """begin model
begin molecule types
  A(b, s~0~1)
end molecule types
begin seed species
  A(b, s~0) 10
end seed species
begin observables
  Molecules OA0 A(b, s~0)
end observables
begin reaction rules
  A(b, s~0) -> A(b, s~1) 0.0
end reaction rules
end model
"""
    rnf = "-seed 1\nbegin\n  addConcentration A(b, s~0) 50\n  sim 1e-6 1\nend\n"
    proc = _run_bng_cpp_rnf(tmp_path, model, rnf)
    assert proc.returncode == 0, proc.stderr
    arr = np.loadtxt(tmp_path / "run.gdat")
    assert arr[-1, 1] == pytest.approx(60.0)

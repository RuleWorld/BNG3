"""Regression tests from daily red-team pass 2026-12-17."""

from __future__ import annotations

from pathlib import Path
import subprocess
import pytest

import bionetgen

_REPO_ROOT = Path(__file__).resolve().parents[2]
_BNG_CPP = _REPO_ROOT / "build" / "cpp" / "bng_cpp"


def _parse_gdat(path: Path) -> tuple[list[str], list[list[float]]]:
    lines = [
        ln.strip() for ln in path.read_text(encoding="utf-8").splitlines() if ln.strip()
    ]
    header = lines[0].lstrip("#").split()
    rows = [
        [float(tok) for tok in ln.split()] for ln in lines[1:] if not ln.startswith("#")
    ]
    return header, rows


def _run_bng_cpp(tmp_path: Path, bngl: str, name: str = "model.bngl") -> Path:
    bngl_path = tmp_path / name
    bngl_path.write_text(bngl, encoding="utf-8")
    proc = subprocess.run(
        [str(_BNG_CPP), name],
        cwd=str(tmp_path),
        capture_output=True,
        text=True,
        timeout=30,
    )
    assert proc.returncode == 0, f"bng_cpp failed: {proc.stderr}\n{proc.stdout}"
    return tmp_path / f"{bngl_path.stem}.gdat"


def _load_bngl(tmp_path: Path, name: str, text: str):
    path = tmp_path / name
    path.write_text(text, encoding="utf-8")
    return bionetgen.load(str(path))


def test_nfnext_wildcard_product_preserves_molecule_compartments(
    tmp_path: Path,
) -> None:
    """A(b)@PM + B(a) -> A(b!1)@PM.B(a!1) must not teleport B from EC/CP into PM."""
    bngl = """
begin model
begin parameters
  k 0.02
end parameters
begin compartments
  EC 3 10.0
  PM 2 2.0 EC
  CP 3 5.0 PM
end compartments
begin molecule types
  A(b)
  B(a)
end molecule types
begin seed species
  @PM:A(b) 400
  @EC:B(a) 400
  @PM:B(a) 400
  @CP:B(a) 400
end seed species
begin observables
  Molecules AB_pm A(b!1)@PM.B(a!1)@PM
  Molecules AB_ec_pm A(b!1)@PM.B(a!1)@EC
  Molecules AB_cp_pm A(b!1)@PM.B(a!1)@CP
  Molecules B_pm B()@PM
  Molecules B_ec B()@EC
  Molecules B_cp B()@CP
end observables
begin reaction rules
  A(b)@PM + B(a) -> A(b!1)@PM.B(a!1) k
end reaction rules
end model
"""
    model = _load_bngl(tmp_path, "hetero_wildcard.bngl", bngl)
    r_ode = model.simulate(method="ode", t_end=2.0, n_steps=10)
    r_nf = model.simulate(method="nfnext", t_end=2.0, n_steps=10, seed=42)

    # Exact compartment conservation: no rule transports B between EC, PM, and CP.
    assert float(r_nf.observables["B_pm"][-1]) == 400.0
    assert float(r_nf.observables["B_ec"][-1]) == 400.0
    assert float(r_nf.observables["B_cp"][-1]) == 400.0

    # Cross-compartment complexes must actually form in agreement with ODE.
    for obs in ("AB_pm", "AB_ec_pm", "AB_cp_pm"):
        ode_val = float(r_ode.observables[obs][-1])
        nf_val = float(r_nf.observables[obs][-1])
        assert (
            abs(nf_val - ode_val) / max(1.0, ode_val) < 0.20
        ), f"{obs}: NFnext={nf_val} vs ODE={ode_val}"


def test_nfnext_wildcard_reactant_matches_cross_compartment_complexes(
    tmp_path: Path,
) -> None:
    """A(b!1)@PM.B(a!1) -> A(b)@PM + B(a) must match B in EC and CP, not only PM."""
    bngl = """
begin model
begin parameters
  k 0.5
end parameters
begin compartments
  EC 3 10.0
  PM 2 2.0 EC
  CP 3 5.0 PM
end compartments
begin molecule types
  A(b)
  B(a)
end molecule types
begin seed species
  A(b!1)@PM.B(a!1)@EC 400
  A(b!1)@PM.B(a!1)@CP 400
end seed species
begin observables
  Molecules AB_pm_any A(b!1)@PM.B(a!1)
  Molecules B_ec_free B(a)@EC
  Molecules B_cp_free B(a)@CP
end observables
begin reaction rules
  A(b!1)@PM.B(a!1) -> A(b)@PM + B(a) k
end reaction rules
end model
"""
    model = _load_bngl(tmp_path, "dissoc_wildcard.bngl", bngl)
    r_ode = model.simulate(method="ode", t_end=2.0, n_steps=10)
    r_nf = model.simulate(method="nfnext", t_end=2.0, n_steps=10, seed=42)

    for obs in ("AB_pm_any", "B_ec_free", "B_cp_free"):
        ode_val = float(r_ode.observables[obs][-1])
        nf_val = float(r_nf.observables[obs][-1])
        assert (
            abs(nf_val - ode_val) / max(1.0, ode_val) < 0.15
        ), f"{obs}: NFnext={nf_val} vs ODE={ode_val}"


def test_save_concentrations_before_nf_does_not_break_nf_continue(
    tmp_path: Path,
) -> None:
    """saveConcentrations() before NFsim must not force ensureNetwork()/NFcore fallback."""
    bngl = """
begin model
begin parameters
  k 0.5
end parameters
begin molecule types
  A()
  B()
end molecule types
begin seed species
  A() 500
  B() 0
end seed species
begin observables
  Molecules OA A()
  Molecules OB B()
end observables
begin reaction rules
  A() -> B() k
end reaction rules
end model
saveConcentrations("init")
simulate({method=>"nf",t_end=>2,n_steps=>4,seed=>42})
simulate({method=>"nf",t_end=>4,n_steps=>4,seed=>42,continue=>1})
"""
    gdat = _run_bng_cpp(tmp_path, bngl)
    _, rows = _parse_gdat(gdat)
    assert len(rows) == 9
    assert [r[0] for r in rows] == pytest.approx([0.5 * i for i in range(9)])
    assert rows[-1][1] < rows[4][1]


def test_save_and_reset_concentrations_before_nf_restores_seed_without_netgen(
    tmp_path: Path,
) -> None:
    """saveConcentrations()/resetConcentrations() around NFsim restores seeds cleanly."""
    bngl = """
begin model
begin parameters
  k 0.5
end parameters
begin molecule types
  A()
  B()
end molecule types
begin seed species
  A() 500
  B() 0
end seed species
begin observables
  Molecules OA A()
  Molecules OB B()
end observables
begin reaction rules
  A() -> B() k
end reaction rules
end model
saveConcentrations("init")
simulate({method=>"nf",t_end=>2,n_steps=>4,seed=>42,prefix=>"p1"})
resetConcentrations("init")
simulate({method=>"nf",t_end=>2,n_steps=>4,seed=>42,prefix=>"p2"})
"""
    _run_bng_cpp(tmp_path, bngl)
    _, rows1 = _parse_gdat(tmp_path / "p1.gdat")
    _, rows2 = _parse_gdat(tmp_path / "p2.gdat")
    assert rows2[0][0] == pytest.approx(0.0)
    assert rows2[0][1] == pytest.approx(500.0)
    assert rows2[0][2] == pytest.approx(0.0)
    assert rows2[-1][1] == pytest.approx(rows1[-1][1])

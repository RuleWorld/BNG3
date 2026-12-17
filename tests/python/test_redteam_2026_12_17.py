"""Regression tests from daily red-team pass 2026-12-17."""

from __future__ import annotations

from pathlib import Path
import pytest

import bionetgen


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
        assert abs(nf_val - ode_val) / max(1.0, ode_val) < 0.20, (
            f"{obs}: NFnext={nf_val} vs ODE={ode_val}"
        )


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
        assert abs(nf_val - ode_val) / max(1.0, ode_val) < 0.15, (
            f"{obs}: NFnext={nf_val} vs ODE={ode_val}"
        )

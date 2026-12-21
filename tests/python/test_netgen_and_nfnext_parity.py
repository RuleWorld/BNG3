"""Regression tests for:
1. NetworkGenerator max_species / max_reactions bindings & action options
2. NFnext built-in Sat / MM / Hill rate laws (parity vs simulate_nf)
3. NFnext auto-headroom particle budget vs explicit cap enforcement
4. NFnext multi-compartment incremental fast paths (parity vs simulate_nf)
"""

from __future__ import annotations

import math
from pathlib import Path

import numpy as np
import pytest

import _bionetgen_cpp as cpp


def _parse_str(tmp_path: Path, name: str, bngl: str):
    p = tmp_path / name
    p.write_text(bngl, encoding="utf-8")
    return cpp.parse_file(str(p))


def test_netgen_max_species_and_max_reactions_kwargs(tmp_path: Path):
    bngl = """
begin model
begin parameters
  kp 1
  km 0.1
end parameters
begin molecule types
  L(r,r,r)
  R(l,l)
end molecule types
begin seed species
  L(r,r,r) 10
  R(l,l) 10
end seed species
begin reaction rules
  L(r) + R(l) <-> L(r!1).R(l!1) kp, km
end reaction rules
end model
"""
    model = _parse_str(tmp_path, "poly.bngl", bngl)
    with pytest.raises(RuntimeError, match="max_species budget"):
        cpp.generate_network(model, max_iter=100, max_species=10)
    with pytest.raises(RuntimeError, match="max_reactions budget"):
        cpp.generate_network(model, max_iter=100, max_reactions=10)


def test_netgen_max_species_from_action_option(tmp_path: Path):
    bngl = """
begin model
begin parameters
  kp 1
  km 0.1
end parameters
begin molecule types
  L(r,r,r)
  R(l,l)
end molecule types
begin seed species
  L(r,r,r) 10
  R(l,l) 10
end seed species
begin reaction rules
  L(r) + R(l) <-> L(r!1).R(l!1) kp, km
end reaction rules
end model
generate_network({overwrite=>1,max_iter=>100,max_species=>8})
"""
    model = _parse_str(tmp_path, "poly_act.bngl", bngl)
    with pytest.raises(RuntimeError, match="max_species budget"):
        cpp.generate_network(model)


@pytest.mark.parametrize(
    "rate_expr,rules_block",
    [
        ("MM(kcat,Km)", "S() + E() -> P() + E() MM(kcat,Km)"),
        ("Sat(kcat,Km)", "S() -> P() Sat(kcat,Km)"),
        ("Hill(kcat,Km,2)", "S() -> P() Hill(kcat,Km,2)"),
    ],
)
def test_nfnext_builtin_mm_sat_hill_parity(tmp_path: Path, rate_expr: str, rules_block: str):
    bngl = f"""
begin model
begin parameters
  kcat 2.0
  Km 25.0
end parameters
begin molecule types
  S()
  E()
  P()
end molecule types
begin seed species
  S() 100
  E() 50
  P() 0
end seed species
begin observables
  Molecules Pt P()
end observables
begin reaction rules
  {rules_block}
end reaction rules
end model
"""
    model = _parse_str(tmp_path, f"builtin_{rate_expr[:3]}.bngl", bngl)
    ts = np.linspace(0.0, 2.0, 11).tolist()
    nf_vals, nx_vals = [], []
    for seed in range(1, 21):
        r1 = cpp.simulate_nf(model, t_end=2.0, n_steps=10, seed=seed)
        r2 = cpp.simulate_nfnext(model, sample_times=ts, seed=seed)
        nf_vals.append(float(r1["observables"]["Pt"][-1]))
        nx_vals.append(float(r2["observables"]["Pt"][-1]))
    m1, se1 = float(np.mean(nf_vals)), float(np.std(nf_vals)) / math.sqrt(len(nf_vals))
    m2, se2 = float(np.mean(nx_vals)), float(np.std(nx_vals)) / math.sqrt(len(nx_vals))
    assert m2 > 0.0
    z = abs(m1 - m2) / max(math.hypot(se1, se2), 1e-6)
    assert z < 3.5, f"{rate_expr}: NFsim={m1:.2f}±{se1:.2f} vs NFnext={m2:.2f}±{se2:.2f} (z={z:.2f})"


def test_nfnext_particle_budget_auto_and_explicit_cap(tmp_path: Path):
    bngl = """
begin model
begin parameters
  k 0.1
end parameters
begin molecule types
  A(s~0~1)
end molecule types
begin seed species
  A(s~0) 50
end seed species
begin observables
  Molecules A1 A(s~1)
end observables
begin reaction rules
  A(s~0) -> A(s~1) k
end reaction rules
end model
"""
    model = _parse_str(tmp_path, "budget.bngl", bngl)
    # Explicit small cap must still fail closed
    with pytest.raises(RuntimeError, match="particle budget exceeded by seeds"):
        cpp.simulate_nfnext(model, sample_times=[0.0, 1.0], seed=1, max_particles=10)
    # Default auto budget (0) succeeds cleanly
    res = cpp.simulate_nfnext(model, sample_times=[0.0, 1.0], seed=1)
    assert res["observables"]["A1"][-1] >= 0.0


def test_nfnext_compartment_fast_path_parity(tmp_path: Path):
    bngl = """
begin model
begin compartments
  EC 3 10
  M  2 1 EC
  CP 3 5 M
end compartments
begin parameters
  kf 0.01
  kr 0.1
  kt 0.2
end parameters
begin molecule types
  L(r)
  R(l,s~u~p)
end molecule types
begin seed species
  @EC:L(r) 80
  @M:R(l,s~u) 60
end seed species
begin observables
  Molecules L_EC @EC:L()
  Molecules R_p  @M:R(s~p)
end observables
begin reaction rules
  @EC:L(r) + @M:R(l) <-> @M:L(r!1).R(l!1) kf, kr
  @M:L(r!1).R(l!1,s~u) -> @M:L(r!1).R(l!1,s~p) kt
end reaction rules
end model
"""
    model = _parse_str(tmp_path, "comp_fast.bngl", bngl)
    ts = np.linspace(0.0, 20.0, 11).tolist()
    nf_rp, nx_rp = [], []
    for seed in range(1, 16):
        r1 = cpp.simulate_nf(model, t_end=20.0, n_steps=10, seed=seed)
        r2 = cpp.simulate_nfnext(model, sample_times=ts, seed=seed)
        nf_rp.append(float(r1["observables"]["R_p"][-1]))
        nx_rp.append(float(r2["observables"]["R_p"][-1]))
    m1, se1 = float(np.mean(nf_rp)), float(np.std(nf_rp)) / math.sqrt(len(nf_rp))
    m2, se2 = float(np.mean(nx_rp)), float(np.std(nx_rp)) / math.sqrt(len(nx_rp))
    z = abs(m1 - m2) / max(math.hypot(se1, se2), 1e-6)
    assert z < 3.5, f"Compartment parity failed: NFsim={m1:.2f}±{se1:.2f} vs NFnext={m2:.2f}±{se2:.2f} (z={z:.2f})"

"""Regression tests for bidirectional cross-molecule %tag component state inheritance."""

from pathlib import Path

import numpy as np
import pytest

import bionetgen


def test_bidirectional_tag_state_transfer_preserves_isotopomer_states(
    tmp_path: Path,
) -> None:
    """Bidirectional rules with %tag component labels transfer states in both directions."""
    bngl = """begin model
begin parameters
  kf 2.0
  kb 1.0
end parameters
begin molecule types
  T3P(C1~0~1,C2~0~1,C3~0~1)
  P13G(C1~0~1,C2~0~1,C3~0~1)
end molecule types
begin seed species
  T3P(C1~1,C2~0,C3~0) 100
  P13G(C1~0,C2~1,C3~0) 50
end seed species
begin observables
  Molecules T3P_100 T3P(C1~1,C2~0,C3~0)
  Molecules T3P_001 T3P(C1~0,C2~0,C3~1)
  Molecules P13G_001 P13G(C1~0,C2~0,C3~1)
  Molecules P13G_010 P13G(C1~0,C2~1,C3~0)
  Molecules T3P_010 T3P(C1~0,C2~1,C3~0)
end observables
begin reaction rules
  # Cyclic carbon permutation: T3P(C1%1,C2%2,C3%3) <-> P13G(C1%2,C2%3,C3%1)
  R_cycle: T3P(C1%1,C2%2,C3%3) <-> P13G(C1%2,C2%3,C3%1) kf, kb
end reaction rules
end model
"""
    model_path = tmp_path / "isotopomer_bidir.bngl"
    model_path.write_text(bngl, encoding="utf-8")

    model = bionetgen.load(str(model_path))
    net = model.generate_network()
    # Two disjoint 2-species reversible pairs:
    # Pair 1: T3P(1,0,0) <-> P13G(0,0,1)
    # Pair 2: P13G(0,1,0) <-> T3P(0,0,1)
    assert net.num_species == 4
    assert net.num_reactions == 4

    res = model.simulate(method="ode", t_end=10.0, n_steps=20, rtol=1e-9, atol=1e-12)
    # At equilibrium (t=10 >> 1/(kf+kb)=1/3):
    # Pair 1 total = 100 -> T3P(1,0,0) = 100/3, P13G(0,0,1) = 200/3
    # Pair 2 total = 50  -> T3P(0,0,1) = 50/3,  P13G(0,1,0) = 100/3
    assert res.observables["T3P_100"][-1] == pytest.approx(100.0 / 3.0, rel=1e-4)
    assert res.observables["P13G_001"][-1] == pytest.approx(200.0 / 3.0, rel=1e-4)
    assert res.observables["T3P_001"][-1] == pytest.approx(50.0 / 3.0, rel=1e-4)
    assert res.observables["P13G_010"][-1] == pytest.approx(100.0 / 3.0, rel=1e-4)
    assert res.observables["T3P_010"][-1] == pytest.approx(0.0, abs=1e-12)


def test_bidirectional_untagged_synthesized_state_still_rejected(
    tmp_path: Path,
) -> None:
    """Bidirectional rule without %tag state inheritance still rejects unspecified states."""
    bngl = """begin model
begin molecule types
  A(c~0~1)
  B(c~0~1)
end molecule types
begin seed species
  A(c~0) 10
end seed species
begin reaction rules
  A(c) <-> B(c~0) 1.0, 1.0
end reaction rules
end model
"""
    model_path = tmp_path / "untagged_bidir.bngl"
    model_path.write_text(bngl, encoding="utf-8")

    with pytest.raises(RuntimeError, match="must specify a concrete state"):
        bionetgen.load(str(model_path))

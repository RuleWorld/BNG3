"""Regression tests for molecule-level bond wildcards (!+ and !?) in patterns."""

from pathlib import Path

import numpy as np
import pytest

import bionetgen


def test_molecule_level_bond_wildcard_enforces_bound_requirement(
    tmp_path: Path,
) -> None:
    """Mol(...)!+ matches only molecules with >=1 bond; Mol(...)!? matches any."""
    bngl = """begin model
begin parameters
  k 1.0
end parameters
begin molecule types
  A(x,y,s~0~1)
  B(a)
end molecule types
begin seed species
  A(x,y,s~0) 10
  A(x!1,y,s~0).B(a!1) 20
  A(x,y!1,s~0).B(a!1) 30
  A(x!1,y!2,s~0).B(a!1).B(a!2) 40
end seed species
begin observables
  Molecules A_bound_plus A(s~0)!+
  Molecules A_any_qmark A(s~0)!?
  Molecules A_s1_unbound A(x,y,s~1)
  Molecules A_s1_total A(s~1)
end observables
begin reaction rules
  R_plus: A(s~0)!+ -> A(s~1)!+ k
end reaction rules
end model
"""
    model_path = tmp_path / "mol_wildcard.bngl"
    model_path.write_text(bngl, encoding="utf-8")

    model = bionetgen.load(str(model_path))
    net = model.generate_network()
    # Unbound A(x,y,s~0) must NOT match A(s~0)!+; only the 3 bound species react.
    assert net.num_species == 7
    assert net.num_reactions == 3

    res = model.simulate(method="ode", t_end=5.0, n_steps=10, rtol=1e-9, atol=1e-12)
    # Initial observables: bound A(s~0) = 20 + 30 + 40 = 90; all A(s~0) = 100
    assert res.observables["A_bound_plus"][0] == pytest.approx(90.0)
    assert res.observables["A_any_qmark"][0] == pytest.approx(100.0)
    # Unbound A never transitions to s~1
    assert res.observables["A_s1_unbound"][-1] == pytest.approx(0.0, abs=1e-12)
    # Bound A transitions with first-order rate k=1.0
    expected_s1 = 90.0 * (1.0 - np.exp(-5.0))
    assert res.observables["A_s1_total"][-1] == pytest.approx(expected_s1, rel=1e-5)


def test_molecule_level_bond_wildcard_rejected_on_synthesized_molecule(
    tmp_path: Path,
) -> None:
    """Synthesizing a new molecule with !+ remains invalid."""
    bngl = """begin model
begin molecule types
  A(x)
end molecule types
begin seed species
  A(x) 10
end seed species
begin reaction rules
  0 -> A(x)!+ 1.0
end reaction rules
end model
"""
    model_path = tmp_path / "bad_synth_wc.bngl"
    model_path.write_text(bngl, encoding="utf-8")

    with pytest.raises(RuntimeError, match="cannot have molecule-level bond wildcard"):
        bionetgen.load(str(model_path))

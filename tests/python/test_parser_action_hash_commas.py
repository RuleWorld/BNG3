"""Regression tests for repeated (,,) and trailing (,) commas in BNGL action hashes."""

from pathlib import Path

import numpy as np
import pytest

import bionetgen


def test_action_hash_repeated_and_trailing_commas_execute(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """Perl-style repeated and trailing commas in action hashes parse and run."""
    bngl = """begin model
begin parameters
  k 0.5
end parameters
begin molecule types
  A()
end molecule types
begin seed species
  A() 100
end seed species
begin observables
  Molecules A_obs A()
end observables
begin reaction rules
  A() -> 0 k
end reaction rules
end model
begin actions
  generate_network({overwrite=>1,,max_stoich=>{A=>10,},})
  simulate({method=>"ode",suffix=>"ode",t_start=>0,t_end=>2,n_steps=>10,,print_functions=>1,})
end actions
"""
    model_path = tmp_path / "commas.bngl"
    model_path.write_text(bngl, encoding="utf-8")

    monkeypatch.chdir(tmp_path)
    model = bionetgen.load(str(model_path))
    model.execute()

    gdat = tmp_path / "commas_ode.gdat"
    assert gdat.exists()
    rows = [
        line.strip()
        for line in gdat.read_text(encoding="utf-8").splitlines()
        if line.strip() and not line.strip().startswith("#")
    ]
    final_val = float(rows[-1].split()[1])
    assert final_val == pytest.approx(100.0 * np.exp(-1.0), rel=1e-4)

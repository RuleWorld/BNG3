"""Regression tests for Issue #1130: BNG2 zero-argument param() call syntax."""

from pathlib import Path

import numpy as np
import pytest

import bionetgen


def test_zero_arg_parameter_call_in_rules_params_and_functions(tmp_path: Path) -> None:
    """Declared parameters may be referenced with empty parentheses param()."""
    bngl = """begin model
begin parameters
  k 1.5
  k_double k()*2
end parameters
begin molecule types
  A()
  B()
end molecule types
begin seed species
  A() 100
  B() 50
end seed species
begin observables
  Molecules A_obs A()
  Molecules B_obs B()
end observables
begin functions
  f_rate() = k_double() * 0.5
end functions
begin reaction rules
  A() -> 0 k()
  B() -> 0 f_rate()
end reaction rules
end model
"""
    model_path = tmp_path / "param_call.bngl"
    model_path.write_text(bngl, encoding="utf-8")

    model = bionetgen.load(str(model_path))
    net = model.generate_network()
    assert net.num_species == 2
    assert net.num_reactions == 2

    res = model.simulate(method="ode", t_end=1.0, n_steps=10, rtol=1e-9, atol=1e-12)
    assert res.observables["A_obs"][-1] == pytest.approx(100.0 * np.exp(-1.5), rel=1e-5)
    assert res.observables["B_obs"][-1] == pytest.approx(50.0 * np.exp(-1.5), rel=1e-5)


def test_nonzero_arg_parameter_call_is_still_rejected(tmp_path: Path) -> None:
    """Calling a declared parameter with arguments param(x) remains invalid."""
    bngl = """begin model
begin parameters
  k 1.5
end parameters
begin molecule types
  A()
end molecule types
begin seed species
  A() 10
end seed species
begin reaction rules
  A() -> 0 k(1)
end reaction rules
end model
"""
    model_path = tmp_path / "bad_param_call.bngl"
    model_path.write_text(bngl, encoding="utf-8")

    model = bionetgen.load(str(model_path))
    with pytest.raises(RuntimeError, match="unresolved expression symbol: k"):
        model.generate_network()

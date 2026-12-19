"""Regression tests from daily red-team pass 2026-12-19."""

from __future__ import annotations

import math

import pytest

import bionetgen
from bionetgen import identifiability, petab
from bionetgen.identifiability import (
    GLOBALLY_IDENTIFIABLE,
    NON_IDENTIFIABLE,
    UnsupportedModelError,
)


def _load_bngl(tmp_path, name: str, text: str):
    path = tmp_path / name
    path.write_text(text, encoding="utf-8")
    return bionetgen.load(str(path))


def test_identifiability_default_parameters_expands_derived_parameters(tmp_path):
    """RT-2026-12-19-01: Default parameters=None must expand derived BNGL parameters."""
    # Exact analytical solution: B(t) = 20*k1 * (1 - exp(-3*k1*t)).
    # Both initial slope (60*k1^2) and asymptote (20*k1) uniquely identify k1.
    bngl = """
begin model
begin parameters
  k1 0.5
  k2 3 * k1
  A0 20 * k1
end parameters
begin molecule types
  A()
  B()
end molecule types
begin seed species
  A() A0
end seed species
begin observables
  Molecules Btot B()
end observables
begin reaction rules
  A() -> B() k2
end reaction rules
end model
"""
    model = _load_bngl(tmp_path, "derived_ident.bngl", bngl)
    res = identifiability.structural_identifiability(model)

    assert res.parameter_names == ["k1"]
    assert res["k1"] == GLOBALLY_IDENTIFIABLE
    assert str(res.symbolic_odes.odes[0]) in {"-3*k1*x_0", "-3*x_0*k1"}
    x0 = res.symbolic_odes.states[0]
    assert str(res.symbolic_odes.initial_conditions[x0]) == "20*k1"


def test_identifiability_default_parameters_product_derived_volume_and_nonrational_guard(
    tmp_path,
):
    """RT-2026-12-19-01: Derived products, compartment volumes, and non-rational guards under parameters=None."""
    bngl_prod = """
begin model
begin parameters
  k1 0.2
  k2 0.5
  k_prod k1 * k2
end parameters
begin molecule types
  X()
end molecule types
begin seed species
  X() 100
end seed species
begin observables
  Molecules Xobs X()
end observables
begin reaction rules
  X() -> 0 k_prod
end reaction rules
end model
"""
    res_prod = identifiability.structural_identifiability(
        _load_bngl(tmp_path, "derived_prod.bngl", bngl_prod)
    )
    assert res_prod.parameter_names == ["k1", "k2"]
    assert res_prod["k1"] == NON_IDENTIFIABLE
    assert res_prod["k2"] == NON_IDENTIFIABLE
    assert any(str(c) in {"k1*k2", "k2*k1"} for c in res_prod.identifiable_combinations)

    bngl_vol = """
begin model
begin parameters
  V0 2.0
  V2 3 * V0
  kf 0.5
end parameters
begin compartments
  CP 3 V2
end compartments
begin molecule types
  A(b)
  B(a)
end molecule types
begin seed species
  A(b)@CP 10
  B(a)@CP 10
end seed species
begin observables
  Molecules AB A(b!1).B(a!1)
end observables
begin reaction rules
  A(b)@CP + B(a)@CP -> A(b!1)@CP.B(a!1)@CP kf
end reaction rules
end model
"""
    res_vol = identifiability.structural_identifiability(
        _load_bngl(tmp_path, "derived_vol.bngl", bngl_vol)
    )
    assert res_vol.parameter_names == ["V0", "kf"]
    assert res_vol["V0"] == NON_IDENTIFIABLE
    assert res_vol["kf"] == NON_IDENTIFIABLE
    assert res_vol.symbolic_odes.compartment_volumes["CP"].equals(
        3 * res_vol.symbolic_odes.parameters[0]
    )

    bngl_nonrat = """
begin model
begin parameters
  a 1.0
  k1 exp(a)
end parameters
begin molecule types
  A()
end molecule types
begin seed species
  A() 100
end seed species
begin observables
  Molecules Aobs A()
end observables
begin reaction rules
  A() -> 0 k1
end reaction rules
end model
"""
    with pytest.raises(UnsupportedModelError, match="exp"):
        identifiability.structural_identifiability(
            _load_bngl(tmp_path, "derived_nonrat.bngl", bngl_nonrat)
        )

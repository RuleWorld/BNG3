"""Live Julia oracle tests. Run this file explicitly with the oracle installed."""

import sympy as sp

import bionetgen
from bionetgen.identifiability import (
    LOCALLY_IDENTIFIABLE,
    NON_IDENTIFIABLE,
    structural_identifiability_ode,
)


class TestLiveStructuralIdentifiabilityJlParity:
    """Live classification parity against Julia StructuralIdentifiability.jl when installed."""

    def test_lotka_volterra_and_sign_symmetry_parity_with_julia(self):
        x1, x2, a, b, c, d, p = sp.symbols("x1 x2 a b c d p")
        nat_lv = structural_identifiability_ode(
            [x1, x2],
            [a * x1 - b * x1 * x2, -c * x2 + d * x1 * x2],
            {"y1": x1},
            [a, b, c, d],
            backend="native",
        )
        jl_lv = structural_identifiability_ode(
            [x1, x2],
            [a * x1 - b * x1 * x2, -c * x2 + d * x1 * x2],
            {"y1": x1},
            [a, b, c, d],
            backend="structural_identifiability_jl",
        )
        assert nat_lv.classifications == jl_lv.classifications

        nat_sq = structural_identifiability_ode(
            [x1],
            [-(p**2) * x1],
            {"y1": x1},
            [p],
            backend="native",
        )
        jl_sq = structural_identifiability_ode(
            [x1],
            [-(p**2) * x1],
            {"y1": x1},
            [p],
            backend="structural_identifiability_jl",
        )
        assert nat_sq.classifications == jl_sq.classifications
        assert jl_sq["p"] == LOCALLY_IDENTIFIABLE

    def test_bngl_compartmental_volume_parity_with_julia(self, tmp_path):
        bngl = """
begin model
begin parameters
  volC 2.5
  k1 0.3
  A0 100
  B0 50
end parameters
begin compartments
  CP 3 volC
end compartments
begin molecule types
  A()
  B()
  C()
end molecule types
begin seed species
  A()@CP A0
  B()@CP B0
end seed species
begin observables
  Molecules C_obs C()
end observables
begin reaction rules
  A()@CP + B()@CP -> C()@CP k1
end reaction rules
end model
"""
        path = tmp_path / "compartmental.bngl"
        path.write_text(bngl, encoding="utf-8")
        model = bionetgen.load(path)
        nat = model.structural_identifiability(
            outputs=["C_obs"], parameters=["k1", "volC"], backend="native"
        )
        jl = model.structural_identifiability(
            outputs=["C_obs"],
            parameters=["k1", "volC"],
            backend="structural_identifiability_jl",
        )
        assert nat.classifications == jl.classifications
        assert jl["k1"] == NON_IDENTIFIABLE
        assert jl["volC"] == NON_IDENTIFIABLE

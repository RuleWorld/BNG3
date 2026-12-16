"""Live Julia oracle tests. Run this file explicitly with the oracle installed."""

import sympy as sp

import bionetgen
from bionetgen.identifiability import (
    GLOBALLY_IDENTIFIABLE,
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
            outputs=["C_obs"],
            parameters=["k1", "volC"],
            known_initial_conditions=False,
            backend="native",
        )
        jl = model.structural_identifiability(
            outputs=["C_obs"],
            parameters=["k1", "volC"],
            known_initial_conditions=False,
            backend="structural_identifiability_jl",
        )
        assert nat.classifications == jl.classifications
        assert jl["k1"] == NON_IDENTIFIABLE
        assert jl["volC"] == NON_IDENTIFIABLE

    def test_bngl_parameter_named_x0_parity_with_julia(self, tmp_path):
        bngl = """
begin model
begin parameters
  x_0 0.5
end parameters
begin molecule types
  A()
end molecule types
begin seed species
  A() 10
end seed species
begin observables
  Molecules A_obs A()
end observables
begin reaction rules
  A() -> 0 x_0
end reaction rules
end model
"""
        path = tmp_path / "param_x0.bngl"
        path.write_text(bngl, encoding="utf-8")
        model = bionetgen.load(path)
        nat = model.structural_identifiability(
            outputs=["A_obs"], parameters=["x_0"], backend="native"
        )
        jl = model.structural_identifiability(
            outputs=["A_obs"],
            parameters=["x_0"],
            backend="structural_identifiability_jl",
        )
        assert nat.classifications == jl.classifications
        assert jl["x_0"] == GLOBALLY_IDENTIFIABLE

    def test_julia_skips_ic_only_parameters_in_funcs_to_check(self, tmp_path):
        bngl = """
begin model
begin parameters
  N 100
  kRT 0.2
  kTR 0.3
end parameters
begin molecule types
  A(s~R~T)
end molecule types
begin seed species
  A(s~R) N
end seed species
begin observables
  Molecules A_R A(s~R)
  Molecules A_T A(s~T)
end observables
begin reaction rules
  A(s~R) <-> A(s~T) kRT, kTR
end reaction rules
end model
"""
        path = tmp_path / "isomerization.bngl"
        path.write_text(bngl, encoding="utf-8")
        model = bionetgen.load(path)
        nat = model.structural_identifiability(
            outputs=["A_R", "A_T"],
            parameters=["N", "kRT", "kTR"],
            known_initial_conditions=False,
            backend="native",
        )
        jl = model.structural_identifiability(
            outputs=["A_R", "A_T"],
            parameters=["N", "kRT", "kTR"],
            known_initial_conditions=False,
            backend="structural_identifiability_jl",
        )
        assert nat.classifications == jl.classifications
        assert jl["N"] == NON_IDENTIFIABLE
        assert jl["kRT"] == GLOBALLY_IDENTIFIABLE
        assert jl["kTR"] == GLOBALLY_IDENTIFIABLE

    def test_biohydrogenation_rational_model_bounded_and_matches_local_identifiability(
        self,
    ):
        x4, x5, x6, x7, k5, k6, k7, k8, k9, k10 = sp.symbols(
            "x4 x5 x6 x7 k5 k6 k7 k8 k9 k10"
        )
        odes = [
            -k5 * x4 / (k6 + x4),
            k5 * x4 / (k6 + x4) - k7 * x5 / (k8 + x5 + x6),
            k7 * x5 / (k8 + x5 + x6) - k9 * x6 * (k10 - x6) / k10,
            k9 * x6 * (k10 - x6) / k10,
        ]
        nat = structural_identifiability_ode(
            [x4, x5, x6, x7],
            odes,
            {"y1": x4, "y2": x5},
            [k5, k6, k7, k8, k9, k10],
            backend="native",
        )
        jl = structural_identifiability_ode(
            [x4, x5, x6, x7],
            odes,
            {"y1": x4, "y2": x5},
            [k5, k6, k7, k8, k9, k10],
            backend="structural_identifiability_jl",
        )
        for p in ("k5", "k6", "k7", "k8", "k9", "k10"):
            assert (nat[p] == NON_IDENTIFIABLE) == (jl[p] == NON_IDENTIFIABLE)

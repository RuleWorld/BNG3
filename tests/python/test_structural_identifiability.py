"""Comprehensive tests for structural identifiability (SI) analysis in BNG3.

Covers:
- Classic ODE identifiability benchmarks inspired by StructuralIdentifiability.jl
  (1-compartment, 2-compartment linear, 3-compartment catenary, Lotka-Volterra,
  Goodwin oscillator, Michaelis-Menten, Hill, SIR, symmetric local-only models,
  quadratic parameter symmetry, conservation cancellations, known vs unknown ICs).
- End-to-end BNGL models (decay, parallel decay, synthesis-degradation,
  reversible binding, enzyme catalysis, phosphorylation cascade, constant species,
  unused parameters, parameter subset selection, observable:Name syntax).
- Compartmental BNGL models with symbolic volume preservation (volC,
  sa_PM * eff_width, 2D/3D cross-compartment anchoring, zero-order synthesis,
  unimolecular reactions, numerical parity of symbolic ODEs with BNG3 simulator).
- Explicit refusal on unsupported constructs (non-converged networks, non-rational
  transcendental/piecewise rates, non-integer exponents, time-dependent rates,
  delay rules, algebraic rules).
- Result container API, Julia StructuralIdentifiability.jl exporter & adapter,
  and exhaustive input validation.
"""

from __future__ import annotations

from pathlib import Path
import subprocess
import tempfile

import numpy as np
import pytest

pytest.importorskip("bionetgen._bionetgen_cpp")
sp = pytest.importorskip("sympy")

import bionetgen
from bionetgen.builder import ModelBuilder
from bionetgen.identifiability import (
    GLOBALLY_IDENTIFIABLE,
    LOCALLY_IDENTIFIABLE,
    NON_IDENTIFIABLE,
    StructuralIdentifiabilityResult,
    SymbolicODESystem,
    UnsupportedModelError,
    extract_symbolic_ode_system,
    structural_identifiability,
    structural_identifiability_ode,
)


def _load_bngl(text: str) -> bionetgen.BioNetGenModel:
    with tempfile.NamedTemporaryFile("w", suffix=".bngl", delete=False) as f:
        f.write(text)
        path = Path(f.name)
    try:
        return bionetgen.load(str(path))
    finally:
        path.unlink(missing_ok=True)


def _combination_equivalent_to(
    combinations, target_expr_str: str, param_names: list[str]
) -> bool:
    """Check whether any returned combination is algebraically functionally
    equivalent to target_expr (i.e. target is a function of the returned combinations,
    or matches up to nonzero scalar/power/reciprocal).
    """
    syms = {name: sp.Symbol(name) for name in param_names}
    target = sp.sympify(target_expr_str, locals=syms)
    if not combinations:
        return False
    # Jacobian rank test: target is algebraically dependent on combinations iff
    # rank(J([combos, target])) == rank(J(combos)) at a generic rational point.
    ordered_syms = [syms[n] for n in param_names]
    combo_exprs = [sp.sympify(c, locals=syms) for c in combinations]
    sub_vals = {s: sp.Rational(idx + 3, 7) for idx, s in enumerate(ordered_syms)}

    def _jac_rows(exprs):
        rows = []
        for expr in exprs:
            row = [sp.diff(expr, s).subs(sub_vals) for s in ordered_syms]
            rows.append(row)
        return sp.Matrix(rows)

    r_combos = _jac_rows(combo_exprs).rank()
    r_aug = _jac_rows(combo_exprs + [target]).rank()
    return r_aug == r_combos


# ===========================================================================
# A. Direct Symbolic ODE Benchmarks (from StructuralIdentifiability.jl)
# ===========================================================================


class TestODEBenchmarks:
    def test_one_compartment_linear_decay(self):
        x, a = sp.symbols("x a")
        res = structural_identifiability_ode(
            states=[x],
            odes=[-a * x],
            outputs={"y": x},
            parameters=[a],
            known_initial_conditions=False,
        )
        assert res[a.name] == GLOBALLY_IDENTIFIABLE
        assert res.globally_identifiable == ["a"]
        assert res.locally_identifiable == []
        assert res.non_identifiable == []

    def test_two_compartment_linear_unknown_ic(self):
        # StructuralIdentifiability.jl test_cases[1]
        x0, x1 = sp.symbols("x0 x1")
        a01, a21, a12 = sp.symbols("a01 a21 a12")
        res = structural_identifiability_ode(
            states=[x0, x1],
            odes=[-(a01 + a21) * x0 + a12 * x1, a21 * x0 - a12 * x1],
            outputs={"y": x0},
            parameters=[a01, a21, a12],
            known_initial_conditions=False,
        )
        assert res["a01"] == NON_IDENTIFIABLE
        assert res["a21"] == NON_IDENTIFIABLE
        assert res["a12"] == NON_IDENTIFIABLE
        assert _combination_equivalent_to(
            res.identifiable_combinations, "a01 * a12", ["a01", "a21", "a12"]
        )
        assert _combination_equivalent_to(
            res.identifiable_combinations, "a01 + a12 + a21", ["a01", "a21", "a12"]
        )

    def test_two_compartment_linear_known_ic_becomes_globally_identifiable(self):
        x0, x1 = sp.symbols("x0 x1")
        a01, a21, a12 = sp.symbols("a01 a21 a12")
        res = structural_identifiability_ode(
            states=[x0, x1],
            odes=[-(a01 + a21) * x0 + a12 * x1, a21 * x0 - a12 * x1],
            outputs={"y": x0},
            parameters=[a01, a21, a12],
            initial_conditions={x0: sp.Integer(100), x1: sp.Integer(0)},
            known_initial_conditions=True,
        )
        assert res["a01"] == GLOBALLY_IDENTIFIABLE
        assert res["a21"] == GLOBALLY_IDENTIFIABLE
        assert res["a12"] == GLOBALLY_IDENTIFIABLE

    def test_two_compartment_both_states_observed_globally_identifiable(self):
        x0, x1 = sp.symbols("x0 x1")
        a01, a21, a12 = sp.symbols("a01 a21 a12")
        res = structural_identifiability_ode(
            states=[x0, x1],
            odes=[-(a01 + a21) * x0 + a12 * x1, a21 * x0 - a12 * x1],
            outputs={"y0": x0, "y1": x1},
            parameters=[a01, a21, a12],
            known_initial_conditions=False,
        )
        assert res["a01"] == GLOBALLY_IDENTIFIABLE
        assert res["a21"] == GLOBALLY_IDENTIFIABLE
        assert res["a12"] == GLOBALLY_IDENTIFIABLE

    def test_conservation_cancellation_nonidentifiable(self):
        # StructuralIdentifiability.jl: x1' = a, x2' = -a, y = x1 + x2
        x1, x2, a = sp.symbols("x1 x2 a")
        res = structural_identifiability_ode(
            states=[x1, x2],
            odes=[a, -a],
            outputs={"y": x1 + x2},
            parameters=[a],
            known_initial_conditions=False,
        )
        assert res["a"] == NON_IDENTIFIABLE
        assert res.identifiable_combinations == []

    def test_lotka_volterra_unknown_vs_known_ic(self):
        # StructuralIdentifiability.jl Lotka-Volterra benchmark
        x0, x1 = sp.symbols("x0 x1")
        a, b, c, d = sp.symbols("a b c d")

        res_unk = structural_identifiability_ode(
            states=[x0, x1],
            odes=[a * x0 - b * x0 * x1, -c * x1 + d * x0 * x1],
            outputs={"y": x0},
            parameters=[a, b, c, d],
            known_initial_conditions=False,
        )
        assert res_unk["a"] == GLOBALLY_IDENTIFIABLE
        assert res_unk["b"] == NON_IDENTIFIABLE
        assert res_unk["c"] == GLOBALLY_IDENTIFIABLE
        assert res_unk["d"] == GLOBALLY_IDENTIFIABLE

        res_known = structural_identifiability_ode(
            states=[x0, x1],
            odes=[a * x0 - b * x0 * x1, -c * x1 + d * x0 * x1],
            outputs={"y": x0},
            parameters=[a, b, c, d],
            initial_conditions={x0: sp.Integer(10), x1: sp.Integer(5)},
            known_initial_conditions=True,
        )
        for p in ("a", "b", "c", "d"):
            assert res_known[p] == GLOBALLY_IDENTIFIABLE

    def test_michaelis_menten_scaled_output_identifiable_combinations(self):
        # StructuralIdentifiability.jl Example 4 (DOI: 10.1016/0005-1098(94)90029-9)
        x, V_m, k_m, k01, c = sp.symbols("x V_m k_m k01 c")
        res = structural_identifiability_ode(
            states=[x],
            odes=[(-V_m * x) / (k_m + x) + k01 * x],
            outputs={"y": c * x},
            parameters=[V_m, k_m, k01, c],
            known_initial_conditions=False,
        )
        assert res["k01"] == GLOBALLY_IDENTIFIABLE
        assert res["c"] == NON_IDENTIFIABLE
        assert res["V_m"] == NON_IDENTIFIABLE
        assert res["k_m"] == NON_IDENTIFIABLE
        assert _combination_equivalent_to(
            res.identifiable_combinations, "c * k_m", ["V_m", "k_m", "k01", "c"]
        )
        assert _combination_equivalent_to(
            res.identifiable_combinations, "V_m * c", ["V_m", "k_m", "k01", "c"]
        )

    def test_quadratic_parameter_locally_not_globally_identifiable(self):
        # x' = -b^2 * x, y = x => b is locally identifiable (+b and -b), not globally
        x, b = sp.symbols("x b")
        res = structural_identifiability_ode(
            states=[x],
            odes=[-(b**2) * x],
            outputs={"y": x},
            parameters=[b],
            initial_conditions={x: sp.Integer(10)},
            known_initial_conditions=True,
        )
        assert res["b"] == LOCALLY_IDENTIFIABLE
        assert _combination_equivalent_to(res.identifiable_combinations, "b**2", ["b"])

    def test_symmetric_swapping_locally_identifiable(self):
        # x1' = -a*x1, x2' = -b*x2, y = x1 + x2 (unknown IC)
        # Swapping (a, x1) <-> (b, x2) leaves y(t) identical -> a, b locally identifiable
        x1, x2, a, b = sp.symbols("x1 x2 a b")
        res = structural_identifiability_ode(
            states=[x1, x2],
            odes=[-a * x1, -b * x2],
            outputs={"y": x1 + x2},
            parameters=[a, b],
            known_initial_conditions=False,
        )
        assert res["a"] == LOCALLY_IDENTIFIABLE
        assert res["b"] == LOCALLY_IDENTIFIABLE
        assert _combination_equivalent_to(
            res.identifiable_combinations, "a + b", ["a", "b"]
        )
        assert _combination_equivalent_to(
            res.identifiable_combinations, "a * b", ["a", "b"]
        )

    def test_known_ic_quadratic_and_cancel_benchmark(self):
        # StructuralIdentifiability.jl test/bodies/known_ic.jl case 2:
        # x1' = a + x2 + x3, x2' = b^2 + c, x3' = -c, y = x1, known x2(0), x3(0)
        x1, x2, x3 = sp.symbols("x1 x2 x3")
        a, b, c = sp.symbols("a b c")
        res = structural_identifiability_ode(
            states=[x1, x2, x3],
            odes=[a + x2 + x3, b**2 + c, -c],
            outputs={"y": x1},
            parameters=[a, b, c],
            initial_conditions={
                x1: sp.Integer(1),
                x2: sp.Integer(2),
                x3: sp.Integer(3),
            },
            known_initial_conditions=True,
        )
        assert res["a"] == GLOBALLY_IDENTIFIABLE
        assert res["b"] == LOCALLY_IDENTIFIABLE
        assert res["c"] == NON_IDENTIFIABLE

    def test_nonlinear_quadratic_system_identifiable_combinations(self):
        # StructuralIdentifiability.jl: x1' = p1*x1^2 + p2*x1*x2, x2' = p3*x1^2 + p4*x1*x2, y = x1
        x1, x2 = sp.symbols("x1 x2")
        p1, p2, p3, p4 = sp.symbols("p1 p2 p3 p4")
        res = structural_identifiability_ode(
            states=[x1, x2],
            odes=[p1 * x1**2 + p2 * x1 * x2, p3 * x1**2 + p4 * x1 * x2],
            outputs={"y": x1},
            parameters=[p1, p2, p3, p4],
            known_initial_conditions=False,
        )
        for p in ("p1", "p2", "p3", "p4"):
            assert res[p] == NON_IDENTIFIABLE
        assert _combination_equivalent_to(
            res.identifiable_combinations, "p1 + p4", ["p1", "p2", "p3", "p4"]
        )

    def test_goodwin_oscillator_local_identifiability(self):
        # StructuralIdentifiability.jl Goodwin oscillator benchmark
        x1, x2, x3, x4 = sp.symbols("x1 x2 x3 x4")
        b, c, alpha, beta, gama, delta, sigma = sp.symbols(
            "b c alpha beta gama delta sigma"
        )
        res = structural_identifiability_ode(
            states=[x1, x2, x3, x4],
            odes=[
                -b * x1 + 1 / (c + x4),
                alpha * x1 - beta * x2,
                gama * x2 - delta * x3,
                sigma * x4 * (gama * x2 - delta * x3) / x3,
            ],
            outputs={"y": x1},
            parameters=[b, c, alpha, beta, gama, delta, sigma],
            known_initial_conditions=False,
        )
        # b, c, sigma are at least locally (in fact globally) identifiable;
        # alpha, gama are non-identifiable; beta, delta are locally identifiable.
        assert res["alpha"] == NON_IDENTIFIABLE
        assert res["gama"] == NON_IDENTIFIABLE
        assert res["b"] in (GLOBALLY_IDENTIFIABLE, LOCALLY_IDENTIFIABLE)
        assert res["c"] in (GLOBALLY_IDENTIFIABLE, LOCALLY_IDENTIFIABLE)
        assert res["sigma"] in (GLOBALLY_IDENTIFIABLE, LOCALLY_IDENTIFIABLE)
        assert res["beta"] in (GLOBALLY_IDENTIFIABLE, LOCALLY_IDENTIFIABLE)
        assert res["delta"] in (GLOBALLY_IDENTIFIABLE, LOCALLY_IDENTIFIABLE)


# ===========================================================================
# B. End-to-End BNGL Models (Non-Compartmental)
# ===========================================================================


class TestBNGLStructuralIdentifiability:
    def test_bngl_exponential_decay_globally_identifiable(self):
        b = ModelBuilder("DecaySI")
        b.add_parameter("k", 0.1)
        b.add_parameter("X0", 100.0)
        b.add_molecule_type("X()")
        b.add_seed_species("X()", "X0")
        b.add_observable("Molecules", "Xtot", "X()")
        b.add_rule("X() -> 0", "k")
        model = b.build()

        res = model.structural_identifiability(outputs=["Xtot"], parameters=["k"])
        assert isinstance(res, StructuralIdentifiabilityResult)
        assert res["k"] == GLOBALLY_IDENTIFIABLE

        res_both = model.structural_identifiability(
            outputs=["Xtot"], parameters=["k", "X0"]
        )
        assert res_both["k"] == GLOBALLY_IDENTIFIABLE
        assert res_both["X0"] == GLOBALLY_IDENTIFIABLE

    def test_bngl_synthesis_and_decay_globally_identifiable(self):
        b = ModelBuilder("SynDegSI")
        b.add_parameter("k_syn", 5.0)
        b.add_parameter("k_deg", 0.2)
        b.add_molecule_type("X()")
        b.add_seed_species("X()", 10.0)
        b.add_observable("Molecules", "Xtot", "X()")
        b.add_rule("0 -> X()", "k_syn")
        b.add_rule("X() -> 0", "k_deg")
        model = b.build()

        res = model.structural_identifiability(
            outputs=["Xtot"], parameters=["k_syn", "k_deg"]
        )
        assert res["k_syn"] == GLOBALLY_IDENTIFIABLE
        assert res["k_deg"] == GLOBALLY_IDENTIFIABLE

    def test_bngl_parallel_decay_nonidentifiable_with_sum_combination(self):
        b = ModelBuilder("ParallelDecaySI")
        b.add_parameter("k1", 0.1)
        b.add_parameter("k2", 0.2)
        b.add_molecule_type("X()")
        b.add_seed_species("X()", 100.0)
        b.add_observable("Molecules", "Xtot", "X()")
        b.add_rule("X() -> 0", "k1")
        b.add_rule("X() -> 0", "k2")
        model = b.build()

        res = model.structural_identifiability(
            outputs=["Xtot"], parameters=["k1", "k2"]
        )
        assert res["k1"] == NON_IDENTIFIABLE
        assert res["k2"] == NON_IDENTIFIABLE
        assert _combination_equivalent_to(
            res.identifiable_combinations, "k1 + k2", ["k1", "k2"]
        )

        # Fixing k2 makes k1 globally identifiable!
        res_subset = model.structural_identifiability(
            outputs=["Xtot"], parameters=["k1"]
        )
        assert res_subset["k1"] == GLOBALLY_IDENTIFIABLE

    def test_bngl_three_species_chain_symmetry_vs_two_outputs(self):
        # A -> B (k1), B -> C (k2), A(0)=100, B(0)=0, C(0)=0
        # Observing only C: C(t) is symmetric in (k1, k2) -> locally identifiable!
        # Observing A and C: k1, k2 both globally identifiable!
        b = ModelBuilder("ChainSI")
        b.add_parameter("k1", 0.3)
        b.add_parameter("k2", 0.7)
        b.add_molecule_type("A()")
        b.add_molecule_type("B()")
        b.add_molecule_type("C()")
        b.add_seed_species("A()", 100.0)
        b.add_observable("Molecules", "Aobs", "A()")
        b.add_observable("Molecules", "Cobs", "C()")
        b.add_rule("A() -> B()", "k1")
        b.add_rule("B() -> C()", "k2")
        model = b.build()

        res_c = model.structural_identifiability(
            outputs=["Cobs"], parameters=["k1", "k2"]
        )
        assert res_c["k1"] == LOCALLY_IDENTIFIABLE
        assert res_c["k2"] == LOCALLY_IDENTIFIABLE
        assert _combination_equivalent_to(
            res_c.identifiable_combinations, "k1 + k2", ["k1", "k2"]
        )
        assert _combination_equivalent_to(
            res_c.identifiable_combinations, "k1 * k2", ["k1", "k2"]
        )

        res_ac = model.structural_identifiability(
            outputs=["Aobs", "Cobs"], parameters=["k1", "k2"]
        )
        assert res_ac["k1"] == GLOBALLY_IDENTIFIABLE
        assert res_ac["k2"] == GLOBALLY_IDENTIFIABLE

    def test_bngl_reversible_binding_known_vs_unknown_initial_amounts(self):
        b = ModelBuilder("BindingSI")
        b.add_parameter("k_on", 0.01)
        b.add_parameter("k_off", 0.1)
        b.add_parameter("A0", 100.0)
        b.add_parameter("B0", 150.0)
        b.add_molecule_type("A(b)")
        b.add_molecule_type("B(a)")
        b.add_seed_species("A(b)", "A0")
        b.add_seed_species("B(a)", "B0")
        b.add_observable("Molecules", "AB", "A(b!1).B(a!1)")
        b.add_rule("A(b) + B(a) <-> A(b!1).B(a!1)", "k_on, k_off")
        model = b.build()

        res = model.structural_identifiability(
            outputs=["AB"], parameters=["k_on", "k_off"]
        )
        assert res["k_on"] == GLOBALLY_IDENTIFIABLE
        assert res["k_off"] == GLOBALLY_IDENTIFIABLE

        # When k_off is known and (k_on, A0, B0) are unknown, AB(t) is symmetric in (A0, B0):
        # k_on is globally identifiable; A0, B0 are locally identifiable!
        res_swap = model.structural_identifiability(
            outputs=["AB"], parameters=["k_on", "A0", "B0"]
        )
        assert res_swap["k_on"] == GLOBALLY_IDENTIFIABLE
        assert res_swap["A0"] == LOCALLY_IDENTIFIABLE
        assert res_swap["B0"] == LOCALLY_IDENTIFIABLE
        assert _combination_equivalent_to(
            res_swap.identifiable_combinations, "A0 + B0", ["k_on", "A0", "B0"]
        )
        assert _combination_equivalent_to(
            res_swap.identifiable_combinations, "A0 * B0", ["k_on", "A0", "B0"]
        )

        # When ALL FOUR (k_on, k_off, A0, B0) are unknown, the Riccati ODE
        # y' = k_on*y^2 - (k_on*(A0+B0) + k_off)*y + k_on*A0*B0 has only 3
        # identifiable coefficients => k_on is globally identifiable while
        # k_off, A0, B0 are non-identifiable, and A0*B0 is identifiable!
        res_all = model.structural_identifiability(
            outputs=["AB"], parameters=["k_on", "k_off", "A0", "B0"]
        )
        assert res_all["k_on"] == GLOBALLY_IDENTIFIABLE
        assert res_all["k_off"] == NON_IDENTIFIABLE
        assert res_all["A0"] == NON_IDENTIFIABLE
        assert res_all["B0"] == NON_IDENTIFIABLE
        assert _combination_equivalent_to(
            res_all.identifiable_combinations, "A0 * B0", ["k_on", "k_off", "A0", "B0"]
        )

    def test_bngl_enzyme_catalysis_mass_action(self):
        b = ModelBuilder("CatalysisSI")
        b.add_parameter("kf", 0.01)
        b.add_parameter("kr", 0.1)
        b.add_parameter("kcat", 0.5)
        b.add_parameter("E0", 20.0)
        b.add_parameter("S0", 100.0)
        b.add_molecule_type("E(b)")
        b.add_molecule_type("S(b)")
        b.add_molecule_type("P()")
        b.add_seed_species("E(b)", "E0")
        b.add_seed_species("S(b)", "S0")
        b.add_observable("Molecules", "Sfree", "S(b)")
        b.add_observable("Molecules", "Prod", "P()")
        b.add_rule("E(b) + S(b) <-> E(b!1).S(b!1)", "kf, kr")
        b.add_rule("E(b!1).S(b!1) -> E(b) + P()", "kcat")
        model = b.build()

        res = model.structural_identifiability(
            outputs=["Sfree", "Prod"], parameters=["kf", "kr", "kcat"]
        )
        assert res["kf"] == GLOBALLY_IDENTIFIABLE
        assert res["kr"] == GLOBALLY_IDENTIFIABLE
        assert res["kcat"] == GLOBALLY_IDENTIFIABLE

    def test_bngl_michaelis_menten_sat_and_hill_rational_rates(self):
        bngl_sat = """
begin model
begin parameters
    Vmax 5.0
    Km 10.0
    S0 50.0
end parameters
begin molecule types
    S()
    P()
end molecule types
begin seed species
    S() S0
end seed species
begin observables
    Molecules Sobs S()
    Molecules Pobs P()
end observables
begin reaction rules
    S() -> P() Sat(Vmax, Km)
end reaction rules
end model
"""
        model = _load_bngl(bngl_sat)
        res = model.structural_identifiability(
            outputs=["Sobs"], parameters=["Vmax", "Km"]
        )
        assert res["Vmax"] == GLOBALLY_IDENTIFIABLE
        assert res["Km"] == GLOBALLY_IDENTIFIABLE

        bngl_hill = """
begin model
begin parameters
    Vmax 5.0
    Kh 10.0
    S0 50.0
end parameters
begin molecule types
    S()
    P()
end molecule types
begin seed species
    S() S0
end seed species
begin observables
    Molecules Sobs S()
end observables
begin functions
    hill_rate() = Vmax * Sobs / (Kh^2 + Sobs^2)
end functions
begin reaction rules
    S() -> P() hill_rate()
end reaction rules
end model
"""
        model_h = _load_bngl(bngl_hill)
        res_h = model_h.structural_identifiability(
            outputs=["Sobs"], parameters=["Vmax", "Kh"]
        )
        assert res_h["Vmax"] == GLOBALLY_IDENTIFIABLE
        # Kh enters only as Kh^2 -> locally identifiable!
        assert res_h["Kh"] == LOCALLY_IDENTIFIABLE

    def test_bngl_sir_epidemic_model(self):
        b = ModelBuilder("SIR")
        b.add_parameter("beta", 0.002)
        b.add_parameter("gamma", 0.1)
        b.add_molecule_type("S()")
        b.add_molecule_type("I()")
        b.add_molecule_type("R()")
        b.add_seed_species("S()", 990.0)
        b.add_seed_species("I()", 10.0)
        b.add_observable("Molecules", "Iobs", "I()")
        b.add_rule("S() + I() -> I() + I()", "beta")
        b.add_rule("I() -> R()", "gamma")
        model = b.build()

        res = model.structural_identifiability(
            outputs=["Iobs"], parameters=["beta", "gamma"]
        )
        assert res["beta"] == GLOBALLY_IDENTIFIABLE
        assert res["gamma"] == GLOBALLY_IDENTIFIABLE

    def test_bngl_constant_species_and_unused_parameter(self):
        bngl = """
begin model
begin parameters
    k1 0.5
    k_unused 3.0
    A0 10.0
    B0 20.0
end parameters
begin molecule types
    A()
    B()
    C()
end molecule types
begin seed species
    $A() A0
    B() B0
end seed species
begin observables
    Molecules Bobs B()
    Molecules Cobs C()
end observables
begin reaction rules
    A() + B() -> A() + C() k1
end reaction rules
end model
"""
        model = _load_bngl(bngl)
        res = model.structural_identifiability(
            outputs=["Bobs"], parameters=["k1", "k_unused"]
        )
        assert res["k1"] == GLOBALLY_IDENTIFIABLE
        assert res["k_unused"] == NON_IDENTIFIABLE

        # If A0 is also unknown, only k1 * A0 is identifiable!
        res_scaled = model.structural_identifiability(
            outputs=["Bobs"], parameters=["k1", "A0"]
        )
        assert res_scaled["k1"] == NON_IDENTIFIABLE
        assert res_scaled["A0"] == NON_IDENTIFIABLE
        assert _combination_equivalent_to(
            res_scaled.identifiable_combinations, "k1 * A0", ["k1", "A0"]
        )

    def test_bngl_observable_prefix_syntax_and_default_parameters(self):
        b = ModelBuilder("PrefixSI")
        b.add_parameter("k1", 0.5)
        b.add_parameter("k2", 0.1)
        b.add_molecule_type("ERK(s~u~p)")
        b.add_seed_species("ERK(s~u)", 100.0)
        b.add_observable("Molecules", "pERK", "ERK(s~p)")
        b.add_rule("ERK(s~u) <-> ERK(s~p)", "k1, k2")
        model = b.build()

        # PyBioNetGen#115 style "observable:pERK" prefix works seamlessly
        res = model.structural_identifiability(outputs=["observable:pERK"])
        assert res["k1"] == GLOBALLY_IDENTIFIABLE
        assert res["k2"] == GLOBALLY_IDENTIFIABLE


# ===========================================================================
# C. Compartmental Models & Symbolic Volume Preservation (Issue #1099 Core!)
# ===========================================================================


class TestCompartmentalSymbolicVolumePreservation:
    def test_symbolic_ode_preserves_volC_symbolically_and_matches_simulator(self):
        bngl = """
begin model
begin parameters
    volC 2.5
    k1 0.5
    k2 0.1
    S0 100.0
    E0 50.0
end parameters
begin compartments
    CP 3 volC
end compartments
begin molecule types
    S(b)
    E(b)
end molecule types
begin seed species
    S(b)@CP S0
    E(b)@CP E0
end seed species
begin observables
    Molecules Sfree S(b)@CP
    Molecules Complex S(b!1).E(b!1)@CP
end observables
begin reaction rules
    S(b)@CP + E(b)@CP <-> S(b!1).E(b!1)@CP k1, k2
end reaction rules
end model
"""
        model = _load_bngl(bngl)
        sym_ode = extract_symbolic_ode_system(
            model, outputs=["Complex"], parameters=["k1", "k2", "volC"]
        )
        assert isinstance(sym_ode, SymbolicODESystem)
        # volC MUST appear symbolically in the ODEs (never folded into a float!)
        volC_sym = sp.Symbol("volC")
        assert any(volC_sym in ode.free_symbols for ode in sym_ode.odes)

        # Verify numerical RHS at nominal parameters matches BNG3's compiled rate/volume scaling
        sim = model.simulate(method="ode", t_end=0.001, n_steps=1)
        # d(Complex)/dt at t=0 should be (k1 / volC) * S0 * E0 = (0.5 / 2.5) * 100 * 50 = 1000
        expected_dcomplex_dt0 = (0.5 / 2.5) * 100.0 * 50.0
        subs_nominal = {
            **sym_ode.nominal_parameter_values,
            **{
                s: sym_ode.initial_conditions[s].subs(sym_ode.nominal_parameter_values)
                for s in sym_ode.states
            },
        }
        # Find the Complex species index (the one whose initial condition is 0)
        complex_idx = next(
            i
            for i, s in enumerate(sym_ode.states)
            if float(sym_ode.initial_conditions[s].subs(subs_nominal)) == 0.0
        )
        actual_dcomplex_dt0 = float(sym_ode.odes[complex_idx].subs(subs_nominal))
        assert actual_dcomplex_dt0 == pytest.approx(expected_dcomplex_dt0, rel=1e-9)
        assert sim.observables["Complex"][-1] > 0.0

    def test_compartment_volC_and_k1_nonidentifiable_ratio_identifiable(self):
        bngl = """
begin model
begin parameters
    volC 1e-12
    k1 0.5
    k2 0.1
    S0 100.0
    E0 50.0
end parameters
begin compartments
    CP 3 volC
end compartments
begin molecule types
    S(b)
    E(b)
end molecule types
begin seed species
    S(b)@CP S0
    E(b)@CP E0
end seed species
begin observables
    Molecules Complex S(b!1).E(b!1)@CP
end observables
begin reaction rules
    S(b)@CP + E(b)@CP <-> S(b!1).E(b!1)@CP k1, k2
end reaction rules
end model
"""
        model = _load_bngl(bngl)
        res = model.structural_identifiability(
            outputs=["Complex"], parameters=["k1", "k2", "volC"]
        )
        assert res["k2"] == GLOBALLY_IDENTIFIABLE
        assert res["k1"] == NON_IDENTIFIABLE
        assert res["volC"] == NON_IDENTIFIABLE
        assert _combination_equivalent_to(
            res.identifiable_combinations, "k1 / volC", ["k1", "k2", "volC"]
        )

    def test_compartment_volC_entering_initial_conditions_makes_both_identifiable(self):
        # Just like Models2/catalysis.bngl when conc_S_0 is known and S(0) = conc_S_0 * volC
        bngl = """
begin model
begin parameters
    volC 2.0
    conc_S_0 50.0
    k1 0.5
    k2 0.1
    E0 50.0
end parameters
begin compartments
    CP 3 volC
end compartments
begin molecule types
    S(b)
    E(b)
end molecule types
begin seed species
    S(b)@CP conc_S_0*volC
    E(b)@CP E0
end seed species
begin observables
    Molecules Sfree S(b)@CP
    Molecules Complex S(b!1).E(b!1)@CP
end observables
begin reaction rules
    S(b)@CP + E(b)@CP <-> S(b!1).E(b!1)@CP k1, k2
end reaction rules
end model
"""
        model = _load_bngl(bngl)
        res = model.structural_identifiability(
            outputs=["Sfree", "Complex"], parameters=["k1", "k2", "volC"]
        )
        assert res["volC"] == GLOBALLY_IDENTIFIABLE
        assert res["k1"] == GLOBALLY_IDENTIFIABLE
        assert res["k2"] == GLOBALLY_IDENTIFIABLE

    def test_cbngl_surface_volume_product_sa_PM_times_eff_width(self):
        # Exact motivating example from wshlavacek on RuleWorld/PyBioNetGen#115!
        # PM 2 sa_PM*eff_width EC with homodimerization L@PM + L@PM -> LL@PM
        bngl = """
begin model
begin parameters
    volEC 100.0
    sa_PM 10.0
    eff_width 0.01
    kp_LL 0.5
    km_LL 0.1
    L0 80.0
end parameters
begin compartments
    EC 3 volEC
    PM 2 sa_PM*eff_width EC
end compartments
begin molecule types
    L(d)
end molecule types
begin seed species
    L(d)@PM L0
end seed species
begin observables
    Molecules Dimers L(d!1).L(d!1)@PM
end observables
begin reaction rules
    L(d)@PM + L(d)@PM <-> L(d!1).L(d!1)@PM kp_LL, km_LL
end reaction rules
end model
"""
        model = _load_bngl(bngl)

        # Case 1: kp_LL known -> sa_PM and eff_width individually non-identifiable,
        # their product sa_PM * eff_width IS identifiable!
        res = model.structural_identifiability(
            outputs=["Dimers"], parameters=["sa_PM", "eff_width", "km_LL"]
        )
        assert res["km_LL"] == GLOBALLY_IDENTIFIABLE
        assert res["sa_PM"] == NON_IDENTIFIABLE
        assert res["eff_width"] == NON_IDENTIFIABLE
        assert _combination_equivalent_to(
            res.identifiable_combinations,
            "sa_PM * eff_width",
            ["sa_PM", "eff_width", "km_LL"],
        )

        # Case 2: kp_LL also unknown -> kp_LL / (sa_PM * eff_width) identifiable!
        res3 = model.structural_identifiability(
            outputs=["Dimers"], parameters=["kp_LL", "sa_PM", "eff_width"]
        )
        assert res3["kp_LL"] == NON_IDENTIFIABLE
        assert res3["sa_PM"] == NON_IDENTIFIABLE
        assert res3["eff_width"] == NON_IDENTIFIABLE
        assert _combination_equivalent_to(
            res3.identifiable_combinations,
            "kp_LL / (sa_PM * eff_width)",
            ["kp_LL", "sa_PM", "eff_width"],
        )

    def test_cross_compartment_2d_3d_anchoring_divides_by_3d_volume(self):
        # L@EC (3D) + R@PM (2D) -> LR@PM (2D): anchor is PM (2D), so scales by 1/volEC!
        bngl = """
begin model
begin parameters
    volEC 50.0
    volPM 2.0
    k_on 0.4
    k_off 0.1
    L0 100.0
    R0 40.0
end parameters
begin compartments
    EC 3 volEC
    PM 2 volPM EC
end compartments
begin molecule types
    L(r)
    R(l)
end molecule types
begin seed species
    L(r)@EC L0
    R(l)@PM R0
end seed species
begin observables
    Molecules Bound L(r!1)@EC.R(l!1)@PM
end observables
begin reaction rules
    L(r)@EC + R(l)@PM <-> L(r!1)@EC.R(l!1)@PM k_on, k_off
end reaction rules
end model
"""
        model = _load_bngl(bngl)
        sym_ode = extract_symbolic_ode_system(
            model, outputs=["Bound"], parameters=["k_on", "volEC", "volPM"]
        )
        assert any(sp.Symbol("volEC") in ode.free_symbols for ode in sym_ode.odes)
        assert not any(sp.Symbol("volPM") in ode.free_symbols for ode in sym_ode.odes)

        res = model.structural_identifiability(
            outputs=["Bound"], parameters=["k_on", "volEC", "volPM"]
        )
        assert res["volPM"] == NON_IDENTIFIABLE
        assert res["k_on"] == NON_IDENTIFIABLE
        assert res["volEC"] == NON_IDENTIFIABLE
        assert _combination_equivalent_to(
            res.identifiable_combinations, "k_on / volEC", ["k_on", "volEC", "volPM"]
        )

    def test_zero_order_synthesis_in_compartment_scales_by_volume(self):
        bngl = """
begin model
begin parameters
    volC 3.0
    k_syn 2.0
    k_deg 0.5
end parameters
begin compartments
    CP 3 volC
end compartments
begin molecule types
    X()
end molecule types
begin seed species
    X()@CP 10.0
end seed species
begin observables
    Molecules Xobs X()@CP
end observables
begin reaction rules
    0 -> X()@CP k_syn
    X()@CP -> 0 k_deg
end reaction rules
end model
"""
        model = _load_bngl(bngl)
        res = model.structural_identifiability(
            outputs=["Xobs"], parameters=["k_syn", "volC", "k_deg"]
        )
        assert res["k_deg"] == GLOBALLY_IDENTIFIABLE
        assert res["k_syn"] == NON_IDENTIFIABLE
        assert res["volC"] == NON_IDENTIFIABLE
        assert _combination_equivalent_to(
            res.identifiable_combinations, "k_syn * volC", ["k_syn", "volC", "k_deg"]
        )

    def test_unimolecular_compartment_reaction_independent_of_volume(self):
        bngl = """
begin model
begin parameters
    volC 5.0
    k 0.2
end parameters
begin compartments
    CP 3 volC
end compartments
begin molecule types
    X()
end molecule types
begin seed species
    X()@CP 100.0
end seed species
begin observables
    Molecules Xobs X()@CP
end observables
begin reaction rules
    X()@CP -> 0 k
end reaction rules
end model
"""
        model = _load_bngl(bngl)
        res = model.structural_identifiability(
            outputs=["Xobs"], parameters=["k", "volC"]
        )
        assert res["k"] == GLOBALLY_IDENTIFIABLE
        assert res["volC"] == NON_IDENTIFIABLE


# ===========================================================================
# D. Explicit Refusal on Unsupported Constructs
# ===========================================================================


class TestUnsupportedConstructRefusal:
    def test_refuses_non_converged_polymerization_network(self):
        bngl = """
begin model
begin parameters
    k_poly 0.1
end parameters
begin molecule types
    A(l,r)
end molecule types
begin seed species
    A(l,r) 100
end seed species
begin observables
    Molecules FreeL A(l)
end observables
begin reaction rules
    A(r) + A(l) -> A(r!1).A(l!1) k_poly
end reaction rules
end model
"""
        model = _load_bngl(bngl)
        with pytest.raises(UnsupportedModelError, match="converg"):
            model.structural_identifiability(
                outputs=["FreeL"], parameters=["k_poly"], max_iter=3
            )

    @pytest.mark.parametrize(
        "rate_expr",
        [
            "k * sin(Xobs)",
            "k * exp(-Xobs)",
            "k * log(Xobs + 1)",
            "if(Xobs > 50, k, 0.01)",
            "k * min(Xobs, 50)",
            "k * max(Xobs, 1)",
            "k * (Xobs ^ 0.5)",
        ],
    )
    def test_refuses_non_rational_rate_laws(self, rate_expr):
        bngl = f"""
begin model
begin parameters
    k 0.1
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
begin functions
    f_bad() = {rate_expr}
end functions
begin reaction rules
    X() -> 0 f_bad()
end reaction rules
end model
"""
        model = _load_bngl(bngl)
        with pytest.raises(
            UnsupportedModelError, match="rational|polynomial|non-rational|unsupported"
        ):
            model.structural_identifiability(outputs=["Xobs"], parameters=["k"])

    def test_refuses_time_dependent_rate_law(self):
        bngl = """
begin model
begin parameters
    k 0.1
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
begin functions
    f_time() = k * (1 + time)
end functions
begin reaction rules
    X() -> 0 f_time()
end reaction rules
end model
"""
        model = _load_bngl(bngl)
        with pytest.raises(UnsupportedModelError, match="time"):
            model.structural_identifiability(outputs=["Xobs"], parameters=["k"])


# ===========================================================================
# E. Result API, Julia Adapter, File Loading, Validation
# ===========================================================================


class TestSIResultAPIAndBackends:
    def test_result_helpers_dataframe_summary_and_julia_export(self):
        pd = pytest.importorskip("pandas")
        b = ModelBuilder("ExportSI")
        b.add_parameter("k1", 0.2)
        b.add_parameter("k2", 0.3)
        b.add_molecule_type("X()")
        b.add_seed_species("X()", 100.0)
        b.add_observable("Molecules", "Xtot", "X()")
        b.add_rule("X() -> 0", "k1")
        b.add_rule("X() -> 0", "k2")
        model = b.build()

        res = model.structural_identifiability(
            outputs=["Xtot"], parameters=["k1", "k2"]
        )
        df = res.to_dataframe()
        assert isinstance(df, pd.DataFrame)
        assert list(df["parameter"]) == ["k1", "k2"]
        assert set(df["classification"]) == {NON_IDENTIFIABLE}

        summary = res.summary()
        assert "k1" in summary and "k2" in summary and NON_IDENTIFIABLE in summary

        jl_code = res.to_structural_identifiability_jl()
        assert "@ODEmodel" in jl_code
        assert "assess_identifiability" in jl_code
        assert "k1" in jl_code and "k2" in jl_code

    def test_top_level_function_accepts_model_str_and_path(self, tmp_path):
        b = ModelBuilder("PathSI")
        b.add_parameter("k", 0.1)
        b.add_molecule_type("X()")
        b.add_seed_species("X()", 50.0)
        b.add_observable("Molecules", "Xtot", "X()")
        b.add_rule("X() -> 0", "k")
        model = b.build()
        bngl_path = tmp_path / "decay.bngl"
        model.write_bngl(str(bngl_path))

        r1 = structural_identifiability(model, outputs=["Xtot"], parameters=["k"])
        r2 = structural_identifiability(
            str(bngl_path), outputs=["Xtot"], parameters=["k"]
        )
        r3 = structural_identifiability(
            Path(bngl_path), outputs=["Xtot"], parameters=["k"]
        )
        assert r1["k"] == r2["k"] == r3["k"] == GLOBALLY_IDENTIFIABLE

    def test_julia_backend_missing_raises_clear_error(self, monkeypatch):
        monkeypatch.setattr("shutil.which", lambda name: None)
        b = ModelBuilder("JuliaMissing")
        b.add_parameter("k", 0.1)
        b.add_molecule_type("X()")
        b.add_seed_species("X()", 50.0)
        b.add_observable("Molecules", "Xtot", "X()")
        b.add_rule("X() -> 0", "k")
        model = b.build()

        with pytest.raises(RuntimeError, match="julia|StructuralIdentifiability"):
            model.structural_identifiability(
                outputs=["Xtot"],
                parameters=["k"],
                backend="structural_identifiability_jl",
            )

    def test_julia_backend_adapter_mocked_subprocess(self, monkeypatch):
        monkeypatch.setattr("shutil.which", lambda name: "/usr/local/bin/julia")

        def fake_run(cmd, capture_output=True, text=True, timeout=None, check=False):
            return subprocess.CompletedProcess(
                args=cmd,
                returncode=0,
                stdout='{"classifications": {"k": "globally_identifiable"}, "identifiable_combinations": ["k"]}\n',
                stderr="",
            )

        monkeypatch.setattr("subprocess.run", fake_run)
        b = ModelBuilder("JuliaMock")
        b.add_parameter("k", 0.1)
        b.add_molecule_type("X()")
        b.add_seed_species("X()", 50.0)
        b.add_observable("Molecules", "Xtot", "X()")
        b.add_rule("X() -> 0", "k")
        model = b.build()

        res = model.structural_identifiability(
            outputs=["Xtot"],
            parameters=["k"],
            backend="structural_identifiability_jl",
        )
        assert res.backend == "structural_identifiability_jl"
        assert res["k"] == GLOBALLY_IDENTIFIABLE

    def test_validation_rejects_invalid_inputs(self):
        b = ModelBuilder("InvalidSI")
        b.add_parameter("k", 0.1)
        b.add_molecule_type("X()")
        b.add_seed_species("X()", 50.0)
        b.add_observable("Molecules", "Xtot", "X()")
        b.add_rule("X() -> 0", "k")
        model = b.build()

        with pytest.raises(ValueError, match="output|observable"):
            model.structural_identifiability(outputs=[])
        with pytest.raises(ValueError, match="Unknown observable"):
            model.structural_identifiability(outputs=["MissingObs"])
        with pytest.raises(ValueError, match="Unknown parameter"):
            model.structural_identifiability(
                outputs=["Xtot"], parameters=["missing_param"]
            )
        with pytest.raises(ValueError, match="backend"):
            model.structural_identifiability(
                outputs=["Xtot"], parameters=["k"], backend="bogus"
            )


# ===========================================================================
# F. Extended Adversarial & Benchmark SI Tests
# ===========================================================================


class TestSIExtendedBenchmarksAndEdgeCases:
    def test_three_compartment_catenary_model_unknown_vs_full_obs(self):
        # StructuralIdentifiability.jl: x1 <-> x2 <-> x3
        x1, x2, x3 = sp.symbols("x1 x2 x3")
        a1, a2, b1, b2 = sp.symbols("a1 a2 b1 b2")
        odes = [
            -a1 * x1 + b1 * x2,
            -(a2 + b1) * x2 + a1 * x1 + b2 * x3,
            -b2 * x3 + a2 * x2,
        ]
        # Observing only x1 with unknown IC: none of a1, a2, b1, b2 individually identifiable
        res_1 = structural_identifiability_ode(
            states=[x1, x2, x3],
            odes=odes,
            outputs={"y1": x1},
            parameters=[a1, a2, b1, b2],
            known_initial_conditions=False,
        )
        for p in ("a1", "a2", "b1", "b2"):
            assert res_1[p] == NON_IDENTIFIABLE
        assert _combination_equivalent_to(
            res_1.identifiable_combinations,
            "a1 + a2 + b1 + b2",
            ["a1", "a2", "b1", "b2"],
        )

        # Observing all 3 states: all 4 parameters become globally identifiable!
        res_all = structural_identifiability_ode(
            states=[x1, x2, x3],
            odes=odes,
            outputs={"y1": x1, "y2": x2, "y3": x3},
            parameters=[a1, a2, b1, b2],
            known_initial_conditions=False,
        )
        for p in ("a1", "a2", "b1", "b2"):
            assert res_all[p] == GLOBALLY_IDENTIFIABLE

    def test_partial_known_initial_conditions_lotka_volterra(self):
        # StructuralIdentifiability.jl known_ic.jl case 1: knowing ONLY x2(0) makes all params identifiable
        x1, x2 = sp.symbols("x1 x2")
        a, b, c, d = sp.symbols("a b c d")
        res = structural_identifiability_ode(
            states=[x1, x2],
            odes=[a * x1 - b * x1 * x2, -c * x2 + d * x1 * x2],
            outputs={"y": x1},
            parameters=[a, b, c, d],
            initial_conditions={x2: sp.Integer(5)},
            known_initial_conditions=["x2"],
        )
        for p in ("a", "b", "c", "d"):
            assert res[p] == GLOBALLY_IDENTIFIABLE

    def test_bngl_homodimerization_statistical_factor_preserved(self):
        b = ModelBuilder("HomodimerSI")
        b.add_parameter("k_dim", 0.02)
        b.add_parameter("k_diss", 0.1)
        b.add_molecule_type("A(b)")
        b.add_seed_species("A(b)", 100.0)
        b.add_observable("Molecules", "Dimer", "A(b!1).A(b!1)")
        b.add_observable("Molecules", "Atot", "A()")
        b.add_rule("A(b) + A(b) <-> A(b!1).A(b!1)", "k_dim, k_diss")
        model = b.build()

        sym_ode = extract_symbolic_ode_system(
            model, outputs=["Dimer", "Atot"], parameters=["k_dim", "k_diss"]
        )
        # Atot = x_0 + 2*x_1 (Molecules observable counts 2 A molecules per dimer!)
        atot_expr = sym_ode.outputs["Atot"]
        coeffs = [atot_expr.coeff(s) for s in sym_ode.states]
        assert sorted(int(c) for c in coeffs) == [1, 2]

        # d(Dimer)/dt at t=0 should be 0.5 * k_dim * 100^2 = 100
        subs_nom = {
            **sym_ode.nominal_parameter_values,
            **{
                s: sym_ode.initial_conditions[s].subs(sym_ode.nominal_parameter_values)
                for s in sym_ode.states
            },
        }
        dimer_idx = next(
            i
            for i, s in enumerate(sym_ode.states)
            if float(sym_ode.initial_conditions[s].subs(subs_nom)) == 0.0
        )
        assert float(sym_ode.odes[dimer_idx].subs(subs_nom)) == pytest.approx(
            0.5 * 0.02 * 100.0**2, rel=1e-9
        )

        res = model.structural_identifiability(
            outputs=["Dimer"], parameters=["k_dim", "k_diss"]
        )
        assert res["k_dim"] == GLOBALLY_IDENTIFIABLE
        assert res["k_diss"] == GLOBALLY_IDENTIFIABLE

    def test_bngl_derived_parameter_expressions_preserve_target_dependencies(self):
        bngl = """
begin model
begin parameters
    k1 0.2
    k2 0.5
    k_prod k1*k2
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
        model = _load_bngl(bngl)
        res = model.structural_identifiability(
            outputs=["Xobs"], parameters=["k1", "k2"]
        )
        assert res["k1"] == NON_IDENTIFIABLE
        assert res["k2"] == NON_IDENTIFIABLE
        assert _combination_equivalent_to(
            res.identifiable_combinations, "k1 * k2", ["k1", "k2"]
        )

        # Fixing k2 makes k1 globally identifiable through derived k_prod = k1 * 0.5!
        res_single = model.structural_identifiability(
            outputs=["Xobs"], parameters=["k1"]
        )
        assert res_single["k1"] == GLOBALLY_IDENTIFIABLE

    def test_bngl_builtin_hill_integer_vs_noninteger_exponent(self):
        bngl_int = """
begin model
begin parameters
    Vmax 5.0
    Kh 10.0
end parameters
begin molecule types
    S()
    P()
end molecule types
begin seed species
    S() 50
end seed species
begin observables
    Molecules Sobs S()
end observables
begin reaction rules
    S() -> P() Hill(Vmax, Kh, 2)
end reaction rules
end model
"""
        m_int = _load_bngl(bngl_int)
        res = m_int.structural_identifiability(
            outputs=["Sobs"], parameters=["Vmax", "Kh"]
        )
        assert res["Vmax"] == GLOBALLY_IDENTIFIABLE
        assert res["Kh"] == LOCALLY_IDENTIFIABLE

        bngl_frac = bngl_int.replace("Hill(Vmax, Kh, 2)", "Hill(Vmax, Kh, 1.5)")
        m_frac = _load_bngl(bngl_frac)
        with pytest.raises(UnsupportedModelError, match="non-integer|rational"):
            m_frac.structural_identifiability(
                outputs=["Sobs"], parameters=["Vmax", "Kh"]
            )

    def test_three_compartment_cbngl_ec_pm_cp_mixed_reactions(self):
        bngl = """
begin model
begin parameters
    volEC 100.0
    sa_PM 10.0
    eff_width 0.01
    volCP 2.0
    k_bind 0.5
    k_unbind 0.1
    k_dim 0.3
end parameters
begin compartments
    EC 3 volEC
    PM 2 sa_PM*eff_width EC
    CP 3 volCP PM
end compartments
begin molecule types
    L(r)
    R(l,d)
    S(b)
end molecule types
begin seed species
    L(r)@EC 100
    R(l,d)@PM 50
    S(b)@CP 80
end seed species
begin observables
    Molecules BoundLR L(r!1)@EC.R(l!1,d)@PM
    Molecules DimerS S(b!1).S(b!1)@CP
end observables
begin reaction rules
    L(r)@EC + R(l,d)@PM <-> L(r!1)@EC.R(l!1,d)@PM k_bind, k_unbind
    S(b)@CP + S(b)@CP -> S(b!1).S(b!1)@CP k_dim
end reaction rules
end model
"""
        model = _load_bngl(bngl)
        res = model.structural_identifiability(
            outputs=["BoundLR", "DimerS"],
            parameters=["k_bind", "k_unbind", "volEC", "k_dim", "volCP", "sa_PM"],
        )
        assert res["k_unbind"] == GLOBALLY_IDENTIFIABLE
        assert res["sa_PM"] == NON_IDENTIFIABLE
        assert res["k_bind"] == NON_IDENTIFIABLE
        assert res["volEC"] == NON_IDENTIFIABLE
        assert res["k_dim"] == NON_IDENTIFIABLE
        assert res["volCP"] == NON_IDENTIFIABLE
        assert _combination_equivalent_to(
            res.identifiable_combinations,
            "k_bind / volEC",
            ["k_bind", "k_unbind", "volEC", "k_dim", "volCP", "sa_PM"],
        )
        assert _combination_equivalent_to(
            res.identifiable_combinations,
            "k_dim / volCP",
            ["k_bind", "k_unbind", "volEC", "k_dim", "volCP", "sa_PM"],
        )

    def test_structural_identifiability_ode_validation_and_nonrational_refusal(self):
        x, k = sp.symbols("x k")
        with pytest.raises(ValueError, match="output"):
            structural_identifiability_ode([x], [-k * x], {}, [k])
        with pytest.raises(ValueError, match="parameter"):
            structural_identifiability_ode([x], [-k * x], {"y": x}, [])
        with pytest.raises(ValueError, match="same length"):
            structural_identifiability_ode([x], [-k * x, -x], {"y": x}, [k])
        with pytest.raises(UnsupportedModelError, match="Non-rational"):
            structural_identifiability_ode([x], [-k * sp.sin(x)], {"y": x}, [k])
        with pytest.raises(UnsupportedModelError, match="Non-integer"):
            structural_identifiability_ode(
                [x], [-k * (x ** sp.Rational(1, 2))], {"y": x}, [k]
            )

    def test_top_level_bionetgen_si_exports(self):
        assert bionetgen.structural_identifiability is structural_identifiability
        assert (
            bionetgen.structural_identifiability_ode is structural_identifiability_ode
        )
        assert bionetgen.extract_symbolic_ode_system is extract_symbolic_ode_system
        assert (
            bionetgen.StructuralIdentifiabilityResult is StructuralIdentifiabilityResult
        )
        assert bionetgen.SymbolicODESystem is SymbolicODESystem
        assert bionetgen.UnsupportedModelError is UnsupportedModelError


class TestSIRegressionSemantics:
    """Regression tests for TotalRate, MM/Hill parity, non-rational derived params/seeds, and validation."""

    def test_refuses_non_rational_derived_parameter_depending_on_target(self):
        bngl = """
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
    Molecules A_obs A()
end observables
begin reaction rules
    A() -> 0 k1
end reaction rules
end model
"""
        model = _load_bngl(bngl)
        with pytest.raises(UnsupportedModelError, match="exp"):
            model.structural_identifiability(outputs=["A_obs"], parameters=["a"])

    def test_refuses_non_rational_seed_species_depending_on_target(self):
        bngl = """
begin model
begin parameters
    a 1.0
    k1 0.5
end parameters
begin molecule types
    A()
end molecule types
begin seed species
    A() exp(a)
end seed species
begin observables
    Molecules A_obs A()
end observables
begin reaction rules
    A() -> 0 k1
end reaction rules
end model
"""
        model = _load_bngl(bngl)
        with pytest.raises(UnsupportedModelError, match="exp"):
            model.structural_identifiability(outputs=["A_obs"], parameters=["a", "k1"])

    def test_total_rate_in_compartment_omits_volume_and_stat_keeps_reactants(self):
        bngl = """
begin model
begin parameters
    volC 2.5
    k1 0.3
end parameters
begin compartments
    CP 3 volC
end compartments
begin molecule types
    A()
    B()
end molecule types
begin seed species
    A()@CP 100
    B()@CP 50
end seed species
begin observables
    Molecules A_obs A()
end observables
begin reaction rules
    A()@CP + B()@CP -> 0 k1 TotalRate
end reaction rules
end model
"""
        model = _load_bngl(bngl)
        ode_sys = extract_symbolic_ode_system(
            model, outputs=["A_obs"], parameters=["k1", "volC"]
        )
        # Exact ODE is dA/dt = -k1 * A * B (NO 1/volC scaling under TotalRate!)
        subs = {
            ode_sys.states[0]: 100,
            ode_sys.states[1]: 50,
            sp.Symbol("k1"): sp.Rational(3, 10),
            sp.Symbol("volC"): sp.Rational(5, 2),
        }
        assert float(ode_sys.odes[0].subs(subs)) == pytest.approx(-1500.0, rel=1e-12)
        res = model.structural_identifiability(
            outputs=["A_obs"], parameters=["k1", "volC"]
        )
        assert res["k1"] == GLOBALLY_IDENTIFIABLE
        assert res["volC"] == NON_IDENTIFIABLE

    def test_refuses_two_reactant_mm_nonrational_sqrt_rate_law(self):
        bngl = """
begin model
begin parameters
    kcat 0.4
    Km 10.0
end parameters
begin molecule types
    E()
    S()
    P()
end molecule types
begin seed species
    E() 10
    S() 100
end seed species
begin observables
    Molecules P_obs P()
end observables
begin reaction rules
    E() + S() -> E() + P() MM(kcat, Km)
end reaction rules
end model
"""
        model = _load_bngl(bngl)
        with pytest.raises(UnsupportedModelError, match="MM"):
            model.structural_identifiability(
                outputs=["P_obs"], parameters=["kcat", "Km"]
            )

    def test_two_reactant_hill_includes_secondary_reactant_and_matches_simulator(self):
        bngl = """
begin model
begin parameters
    Vmax 5.0
    Kh 10.0
end parameters
begin molecule types
    E()
    S()
    P()
end molecule types
begin seed species
    E() 10
    S() 20
end seed species
begin observables
    Molecules P_obs P()
end observables
begin reaction rules
    S() + E() -> P() + E() Hill(Vmax, Kh, 2)
end reaction rules
end model
"""
        model = _load_bngl(bngl)
        ode_sys = extract_symbolic_ode_system(
            model, outputs=["P_obs"], parameters=["Vmax", "Kh"]
        )
        sim = model.simulate(method="ode", t_end=0.001, n_steps=1)
        dP_actual = float(sim.observables["P_obs"][-1]) / 0.001
        subs = {
            ode_sys.states[0]: 10,
            ode_sys.states[1]: 20,
            ode_sys.states[2]: 0,
            sp.Symbol("Vmax"): 5.0,
            sp.Symbol("Kh"): 10.0,
        }
        dP_sym = float(ode_sys.odes[2].subs(subs))
        assert dP_sym == pytest.approx(40.0, rel=1e-12)
        assert dP_actual == pytest.approx(dP_sym, rel=1e-2)
        res = model.structural_identifiability(
            outputs=["P_obs"], parameters=["Vmax", "Kh"]
        )
        assert res["Vmax"] == GLOBALLY_IDENTIFIABLE
        # Kh enters only as Kh**2 in Hill(Vmax, Kh, 2), so Kh is locally identifiable (+/- Kh)
        assert res["Kh"] == LOCALLY_IDENTIFIABLE
        assert _combination_equivalent_to(
            res.identifiable_combinations, "Kh**2", ["Vmax", "Kh"]
        )

    def test_duplicate_seed_species_summed_symbolically(self):
        bngl = """
begin model
begin parameters
    a0 10.0
    b0 20.0
    k1 0.5
end parameters
begin molecule types
    A()
    B()
end molecule types
begin seed species
    A() a0
    A() b0
    B() 5
end seed species
begin observables
    Molecules A_obs A()
    Molecules B_obs B()
end observables
begin reaction rules
    A() -> B() k1
end reaction rules
end model
"""
        model = _load_bngl(bngl)
        ode_sys = extract_symbolic_ode_system(
            model, outputs=["A_obs", "B_obs"], parameters=["a0", "b0", "k1"]
        )
        assert (
            sp.simplify(
                ode_sys.initial_conditions[ode_sys.states[0]]
                - (sp.Symbol("a0") + sp.Symbol("b0"))
            )
            == 0
        )
        assert ode_sys.initial_conditions[ode_sys.states[1]] == 5
        res = model.structural_identifiability(
            outputs=["A_obs"], parameters=["a0", "b0", "k1"]
        )
        assert res["k1"] == GLOBALLY_IDENTIFIABLE
        assert res["a0"] == NON_IDENTIFIABLE
        assert res["b0"] == NON_IDENTIFIABLE
        assert _combination_equivalent_to(
            res.identifiable_combinations, "a0 + b0", ["a0", "b0", "k1"]
        )

    def test_parameterized_user_defined_rational_function(self):
        bngl = """
begin model
begin parameters
    k1 0.5
    km 10.0
end parameters
begin molecule types
    A()
end molecule types
begin seed species
    A() 20
end seed species
begin observables
    Molecules A_obs A()
end observables
begin functions
    rate_fn(x) = k1 / (km + x)
end functions
begin reaction rules
    A() -> 0 rate_fn(A_obs)
end reaction rules
end model
"""
        model = _load_bngl(bngl)
        res = model.structural_identifiability(
            outputs=["A_obs"], parameters=["k1", "km"]
        )
        assert res["k1"] == GLOBALLY_IDENTIFIABLE
        assert res["km"] == GLOBALLY_IDENTIFIABLE

    def test_rejects_duplicate_parameters_and_unknown_known_ic_names(self):
        bngl = """
begin model
begin parameters
    k1 0.5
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
    A() -> 0 k1
end reaction rules
end model
"""
        model = _load_bngl(bngl)
        with pytest.raises(ValueError, match="Duplicate"):
            model.structural_identifiability(outputs=["A_obs"], parameters=["k1", "k1"])
        with pytest.raises(ValueError, match="Unknown state"):
            model.structural_identifiability(
                outputs=["A_obs"],
                parameters=["k1"],
                known_initial_conditions=["NoSuchSpecies"],
            )
        x, k = sp.symbols("x k")
        with pytest.raises(ValueError, match="Duplicate"):
            structural_identifiability_ode([x], [-k * x], {"y": x}, [k, k])

    def test_mixed_local_and_nonidentifiable_does_not_emit_bare_local_symbols(self):
        x1, x2 = sp.symbols("x1 x2")
        p, c1, c2 = sp.symbols("p c1 c2")
        res = structural_identifiability_ode(
            [x1, x2],
            [-(p**2) * x1 + c1 * x2, -c2 * x2],
            {"y": x1},
            [p, c1, c2],
            known_initial_conditions=False,
        )
        assert res["p"] == LOCALLY_IDENTIFIABLE
        assert res["c2"] == LOCALLY_IDENTIFIABLE
        assert res["c1"] == NON_IDENTIFIABLE
        assert p not in res.identifiable_combinations
        assert c2 not in res.identifiable_combinations

    def test_missing_sympy_reports_clear_import_error(self, monkeypatch):
        import bionetgen.identifiability as si_mod

        monkeypatch.setattr(si_mod, "sp", None)
        with pytest.raises(ImportError, match="SymPy"):
            si_mod.extract_symbolic_ode_system(None)
        with pytest.raises(ImportError, match="SymPy"):
            si_mod.structural_identifiability(None)
        with pytest.raises(ImportError, match="SymPy"):
            si_mod.structural_identifiability_ode([], [], {}, [])


class TestLiveStructuralIdentifiabilityJlParity:
    """Live classification parity against Julia StructuralIdentifiability.jl when installed."""

    @pytest.fixture(scope="class", autouse=True)
    def _require_julia_si(self):
        import shutil
        import subprocess

        julia = shutil.which("julia")
        if not julia:
            pytest.skip("Julia not found on PATH")
        probe = subprocess.run(
            [julia, "-e", "using StructuralIdentifiability"],
            capture_output=True,
            text=True,
            timeout=60,
            check=False,
        )
        if probe.returncode != 0:
            pytest.skip("StructuralIdentifiability.jl not installed in Julia")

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

    def test_bngl_compartmental_volume_parity_with_julia(self):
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
        model = _load_bngl(bngl)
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

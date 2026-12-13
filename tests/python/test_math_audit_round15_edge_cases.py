"""Regression tests for Round 15 math and edge-case audit (SI, GSA, CRNT)."""

from __future__ import annotations

import math
from types import SimpleNamespace
import warnings

import numpy as np
import pytest
import sympy as sp

import bionetgen
from bionetgen import _bionetgen_cpp as cpp
from bionetgen.crnt import (
    CRNTUnsupportedSemanticsError,
    _optional_rational_float,
    analyze_with_crnt_lean,
    compute_crnt_eligibility,
)
from bionetgen.gsa import (
    _native_sample_fast,
    _native_sample_morris,
    _transformed_to_physical,
    _unit_to_physical,
    global_sensitivity,
    global_sensitivity_callable,
)
from bionetgen.identifiability import (
    GLOBALLY_IDENTIFIABLE,
    LOCALLY_IDENTIFIABLE,
    SymbolicODESystem,
    UnsupportedModelError,
    _assess_global_identifiability,
    _assess_local_identifiability_modular,
    _eval_expr_mod_jet,
    _eval_expr_mod_scalar,
    extract_symbolic_ode_system,
    structural_identifiability,
    structural_identifiability_ode,
)


def _model_from_bngl(bngl: str) -> bionetgen.BioNetGenModel:
    return bionetgen.BioNetGenModel(cpp.parse_string(bngl))


# ---------------------------------------------------------------------------
# Structural Identifiability (SI) Regressions
# ---------------------------------------------------------------------------


class TestIdentifiabilityMathAuditRound15:
    def test_exchangeable_pair_emits_globally_invariant_combinations(self):
        """(a, b) <-> (b, a) must emit a+b and a*b, never non-invariant a**2 or b**2."""
        x1, x2, a, b = sp.symbols("x1 x2 a b")
        res = structural_identifiability_ode(
            [x1, x2],
            [-a * x1, -b * x2],
            {"y": x1 + x2},
            [a, b],
            initial_conditions={x1: 1, x2: 1},
            known_initial_conditions=True,
            backend="native",
        )
        assert res["a"] == LOCALLY_IDENTIFIABLE
        assert res["b"] == LOCALLY_IDENTIFIABLE
        assert res.global_check_status == "exact"
        assert len(res.identifiable_combinations) == 2
        # Every emitted combination must be invariant under swapping (a, b) -> (b, a)
        for combo in res.identifiable_combinations:
            swapped = combo.subs({a: b, b: a}, simultaneous=True)
            assert (
                sp.simplify(combo - swapped) == 0
            ), f"Non-invariant combination {combo!r} emitted for exchangeable (a, b)"

    def test_sign_symmetry_still_emits_square_combination(self):
        """k -> -k sign symmetry must still emit k**2 as globally identifiable."""
        x, k = sp.symbols("x k")
        res = structural_identifiability_ode(
            [x],
            [-(k**2) * x],
            {"y": x},
            [k],
            initial_conditions={x: 1},
            known_initial_conditions=True,
            backend="native",
        )
        assert res["k"] == LOCALLY_IDENTIFIABLE
        assert res.global_check_status == "exact"
        assert any(sp.simplify(c - k**2) == 0 for c in res.identifiable_combinations)

    def test_non_integer_constant_exponent_rejected_not_truncated(self):
        """Constant irrational power like sqrt(2) must raise UnsupportedModelError."""
        x, k = sp.symbols("x k")
        with pytest.raises(UnsupportedModelError, match="Non-integer exponent"):
            structural_identifiability_ode(
                [x],
                [-k * sp.sqrt(2) * x],
                {"y": x},
                [k],
                initial_conditions={x: 1},
                known_initial_conditions=True,
                backend="native",
            )
        with pytest.raises(UnsupportedModelError, match="Non-integer exponent"):
            _eval_expr_mod_scalar(sp.Integer(2) ** sp.Rational(1, 2), {}, 2147483647)
        with pytest.raises(UnsupportedModelError, match="Non-integer exponent"):
            _eval_expr_mod_jet(sp.Integer(2) ** sp.Rational(1, 2), {}, 3, 2147483647)

    def test_modular_prime_selection_prefers_maximum_rank(self, monkeypatch):
        """When prime 0 drops rank, _assess_local_identifiability_modular must pick prime 1."""
        import bionetgen.identifiability as si_mod

        x, k = sp.symbols("x k")
        # At prime=5, coefficient 5 vanishes mod 5 -> rank 0; at prime=7, rank 1.
        ode_sys = SymbolicODESystem(
            states=[x],
            state_names=["x"],
            odes=[-5 * k * x],
            outputs={"y": x},
            parameters=[k],
            parameter_names=["k"],
            initial_conditions={x: sp.Integer(1)},
            nominal_parameter_values={},
        )
        monkeypatch.setattr(si_mod, "_PRIMES", (5, 2147483647))
        merged, _, nullspace, _, prime_used, _ = _assess_local_identifiability_modular(
            ode_sys, []
        )
        assert merged["k"] is True
        assert prime_used == 2147483647
        assert nullspace == []

    def test_positive_dimensional_solution_does_not_falsely_claim_global(
        self, monkeypatch
    ):
        """Parametric solutions from sp.solve must mark inconclusive, never global."""
        x, a, b = sp.symbols("x a b")
        ode_sys = SymbolicODESystem(
            states=[x],
            state_names=["x"],
            odes=[-a * x],
            outputs={"y": x},
            parameters=[a],
            parameter_names=["a"],
            initial_conditions={x: sp.Integer(1)},
            nominal_parameter_values={},
        )
        # Simulate sp.solve returning a 0-D point AND a positive-dimensional branch
        monkeypatch.setattr(
            sp,
            "solve",
            lambda eqs, syms, dict=True: [{a: sp.Rational(3, 2)}, {a: a + 1}],
        )
        classifications, _, status, valid_sols = _assess_global_identifiability(
            ode_sys, [], {"a": True}, [], 1
        )
        assert status == "inconclusive"
        assert classifications["a"] == LOCALLY_IDENTIFIABLE
        assert valid_sols == []

    def test_missing_ground_truth_solution_marks_inconclusive(self, monkeypatch):
        """If sp.solve returns only a value != z_star, do not claim exact global."""
        x, a = sp.symbols("x a")
        ode_sys = SymbolicODESystem(
            states=[x],
            state_names=["x"],
            odes=[-a * x],
            outputs={"y": x},
            parameters=[a],
            parameter_names=["a"],
            initial_conditions={x: sp.Integer(1)},
            nominal_parameter_values={},
        )
        monkeypatch.setattr(
            sp, "solve", lambda eqs, syms, dict=True: [{a: sp.Integer(999999)}]
        )
        classifications, _, status, _ = _assess_global_identifiability(
            ode_sys, [], {"a": True}, [], 1
        )
        assert status == "inconclusive"
        assert classifications["a"] == LOCALLY_IDENTIFIABLE

    def test_initial_conditions_validation_in_ode_entry_point(self):
        """initial_conditions must reject unknown state symbols and non-rational exprs."""
        x, y_other, k = sp.symbols("x y_other k")
        with pytest.raises(ValueError, match="Unknown state symbol"):
            structural_identifiability_ode(
                [x],
                [-k * x],
                {"y": x},
                [k],
                initial_conditions={y_other: 1},
                known_initial_conditions=True,
                backend="native",
            )
        with pytest.raises(UnsupportedModelError):
            structural_identifiability_ode(
                [x],
                [-k * x],
                {"y": x},
                [k],
                initial_conditions={x: sp.sin(k)},
                known_initial_conditions=True,
                backend="native",
            )
        with pytest.raises(UnsupportedModelError):
            structural_identifiability_ode(
                [x],
                [-k * x],
                {"y": x},
                [k],
                initial_conditions={x: x + 1},
                known_initial_conditions=True,
                backend="native",
            )

    def test_julia_export_maps_bngl_species_names_in_known_ic(self):
        """known_initial_conditions=['A()'] must render known_ic=[x_0] in Julia."""
        bngl = """
begin model
begin parameters
  k 0.1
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
  A() -> 0 k
end reaction rules
end model
"""
        model = _model_from_bngl(bngl)
        res = structural_identifiability(model, known_initial_conditions=["A()"])
        jl = res.to_structural_identifiability_jl()
        assert "known_ic=[x_0]" in jl
        assert "known_ic=[A()]" not in jl
        assert res["k"] == GLOBALLY_IDENTIFIABLE

    def test_discrete_events_rejected_by_structural_identifiability(self):
        """Models with discrete events must raise UnsupportedModelError."""
        bngl = """
begin model
begin parameters
  k 0.1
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
  A() -> 0 k
end reaction rules
end model
"""
        model = _model_from_bngl(bngl)
        model._model = SimpleNamespace(num_events=1)
        with pytest.raises(UnsupportedModelError, match="Discrete events"):
            extract_symbolic_ode_system(model)


# ---------------------------------------------------------------------------
# Global Sensitivity Analysis (GSA) Regressions
# ---------------------------------------------------------------------------


class TestGSAMathAuditRound15:
    def test_dgsm_bootstrap_zero_variance_emits_no_divide_warning(self):
        """DGSM bootstrap with zero-variance resamples must not emit divide warnings."""
        with warnings.catch_warnings(record=True) as caught:
            warnings.simplefilter("always")
            res = global_sensitivity_callable(
                lambda X: X[:, 0],
                {"a": (0.0, 1.0)},
                method="dgsm",
                n_samples=2,
                num_resamples=50,
                seed=0,
                backend="native",
            )
        div_warnings = [w for w in caught if "divide by zero" in str(w.message).lower()]
        assert not div_warnings
        assert np.all(np.isfinite(res.dgsm))
        assert np.all(np.isfinite(res.dgsm_conf))

    @pytest.mark.parametrize("scale_factor", [1e200, 1e-200])
    def test_sobol_huge_and_tiny_outputs_no_overflow_or_underflow(
        self, scale_factor: float
    ):
        """Native Sobol must stay accurate on 1e200 and 1e-200 outputs without overflow."""
        with warnings.catch_warnings(record=True) as caught:
            warnings.simplefilter("always")
            res = global_sensitivity_callable(
                lambda X: scale_factor * (10.0 * X[:, 0] + X[:, 1]),
                {"a": (0.0, 1.0), "b": (0.0, 1.0)},
                method="sobol",
                n_samples=128,
                seed=0,
                backend="native",
            )
        overflow_warnings = [w for w in caught if "overflow" in str(w.message).lower()]
        assert not overflow_warnings
        assert res.S1 is not None and res.ST is not None
        # Analytical S1 = [100/101, 1/101] ≈ [0.9901, 0.0099]
        assert res.S1[0, 0, 0] > 0.9
        assert res.S1[0, 0, 1] < 0.05
        assert res.ST[0, 0, 0] > 0.9

    @pytest.mark.parametrize("scale_factor", [1e200, 1e-200])
    def test_fast_huge_and_tiny_outputs_no_overflow_or_underflow(
        self, scale_factor: float
    ):
        """Native FAST must stay accurate on 1e200 and 1e-200 outputs without NaN."""
        with warnings.catch_warnings(record=True) as caught:
            warnings.simplefilter("always")
            res = global_sensitivity_callable(
                lambda X: scale_factor * (10.0 * X[:, 0] + X[:, 1]),
                {"a": (0.0, 1.0), "b": (0.0, 1.0)},
                method="fast",
                n_samples=65,
                seed=0,
                backend="native",
            )
        overflow_warnings = [w for w in caught if "overflow" in str(w.message).lower()]
        assert not overflow_warnings
        assert np.all(np.isfinite(res.S1))
        assert np.all(np.isfinite(res.ST))
        assert res.S1[0, 0, 0] > 0.9
        assert res.S1[0, 0, 1] < 0.05

    def test_log_scale_and_unit_sampling_never_overshoot_bounds(self):
        """Log-scale mapping and Morris/FAST unit designs must stay strictly within bounds."""
        for lo, hi in [(0.01, 7.0), (0.001, 3.0), (0.3, 3.0), (0.7, 7.0)]:
            U = np.array([[0.0], [0.5], [1.0]])
            X = _unit_to_physical(U, ["a"], {"a": (lo, hi)}, {"a": "log"})
            assert np.all(X >= lo) and np.all(X <= hi)
            X_t = _transformed_to_physical(
                np.array([[math.log10(lo)], [math.log10(hi)]]),
                ["a"],
                {"a": "log"},
                {"a": (lo, hi)},
            )
            assert np.all(X_t >= lo) and np.all(X_t <= hi)

        rng = np.random.default_rng(0)
        for nl in (4, 6, 10, 14, 22):
            U_m, _, _ = _native_sample_morris(6, 30, nl, rng)
            assert np.all(U_m >= 0.0) and np.all(U_m <= 1.0)
        U_f, _, _ = _native_sample_fast(5, 65, 4, rng)
        assert np.all(U_f >= 0.0) and np.all(U_f <= 1.0)

    def test_validation_edges_log_precision_nan_times_and_s2_get(self):
        """Reject collapsed log bounds, NaN t_start/t_end, t_end<t_start, and 4D get('S2')."""
        # Subnormal pair where low < high but log10(low) == log10(high)
        lo = 1.0e-308
        hi = math.nextafter(lo, math.inf)
        if math.log10(lo) == math.log10(hi):
            with pytest.raises(ValueError, match="indistinguishable"):
                global_sensitivity_callable(
                    lambda X: X[:, 0],
                    {"a": (lo, hi)},
                    scale="log",
                    n_samples=4,
                    backend="native",
                )

        bngl = """
begin model
begin parameters
  k 0.1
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
  A() -> 0 k
end reaction rules
end model
"""
        model = _model_from_bngl(bngl)
        with pytest.raises(ValueError, match="t_start"):
            global_sensitivity(
                model, {"k": (0.05, 0.2)}, n_samples=4, t_start=float("nan")
            )
        with pytest.raises(ValueError, match="t_end"):
            global_sensitivity(
                model, {"k": (0.05, 0.2)}, n_samples=4, t_end=float("nan")
            )
        with pytest.raises(ValueError, match="t_end"):
            global_sensitivity(
                model, {"k": (0.05, 0.2)}, n_samples=4, t_start=10.0, t_end=5.0
            )

        res_s2 = global_sensitivity_callable(
            lambda X: X[:, 0] * X[:, 1],
            {"a": (0.0, 1.0), "b": (0.0, 1.0)},
            method="sobol",
            calc_second_order=True,
            n_samples=16,
            seed=0,
            backend="native",
        )
        with pytest.raises(ValueError, match="dimensions"):
            res_s2.get("y", metric="S2")


# ---------------------------------------------------------------------------
# CRNT Regressions
# ---------------------------------------------------------------------------


class TestCRNTMathAuditRound15:
    def test_optional_rational_float_handles_huge_exact_integers(self):
        """Exact Lean Rat pairs with >308-digit integers must not overflow float()."""
        val = _optional_rational_float([10**400, 3 * 10**400], "hopfBoundaryMargin")
        assert val == pytest.approx(1.0 / 3.0, rel=1e-15)

        with pytest.raises(ValueError, match="overflows"):
            _optional_rational_float([10**400, 1], "hopfBoundaryMargin")
        with pytest.raises(ValueError, match="non-finite"):
            _optional_rational_float(float("nan"), "hopfBoundaryMargin")
        with pytest.raises(ValueError, match="non-finite"):
            _optional_rational_float(float("inf"), "hopfBoundaryMargin")

    def test_crnt_eligibility_rejects_non_consuming_and_algebraic_rules(self):
        """Non-consuming reactions and algebraic-rule DAEs invalidate CRNT claims."""
        bngl = """
begin model
begin parameters
  k 0.1
end parameters
begin molecule types
  A()
  B()
end molecule types
begin seed species
  A() 10
  B() 0
end seed species
begin reaction rules
  A() -> B() k
end reaction rules
end model
"""
        model = _model_from_bngl(bngl)
        elig_clean = compute_crnt_eligibility(model)
        assert elig_clean.dynamical_claims_valid is True

        # Attach an algebraic rule (DAE) and verify eligibility + strict refusal
        model._algebraic_rules = ["A() + B() - 10"]
        elig_dae = compute_crnt_eligibility(model)
        assert elig_dae.dynamical_claims_valid is False
        assert any("algebraic" in w.lower() for w in elig_dae.warnings)
        with pytest.raises(CRNTUnsupportedSemanticsError, match="algebraic"):
            analyze_with_crnt_lean(model)

        # Synthetic non-consuming reaction provenance must also fail mass-action check
        fake_rxn = SimpleNamespace(
            index=0,
            rate_law=SimpleNamespace(type="mass_action"),
            provenance=SimpleNamespace(
                is_total_rate=False,
                is_absolute_flux=False,
                is_non_consuming=True,
                has_delay=False,
            ),
        )
        fake_model = SimpleNamespace(
            crn_provenance=SimpleNamespace(
                generation_converged=True,
                generation_pruned_species=False,
            ),
            reactions=[fake_rxn],
            reaction_rules=[],
            _model=SimpleNamespace(num_events=0),
            _algebraic_rules=[],
        )
        elig_nc = compute_crnt_eligibility(fake_model)
        assert elig_nc.all_mass_action is False
        assert elig_nc.non_mass_action_reactions == (0,)
        assert elig_nc.dynamical_claims_valid is False


class TestMathAuditRound15Followup:
    def test_sat_and_hill_preserve_authored_total_rate_stat_and_volume_scale(self):
        """Sat/Hill without TotalRate must keep stat*vol_scale; Sat with TotalRate must omit it."""
        bngl_sat = """
begin model
begin parameters
  Vmax 10.0
  Km 2.0
  V 5.0
end parameters
begin compartments
  c 3 V
end compartments
begin molecule types
  A(a)
  B(b)
  C()
end molecule types
begin seed species
  A(a)@c 10
  B(b)@c 5
end seed species
begin observables
  Molecules C_obs C()
end observables
begin reaction rules
  A(a)@c + B(b)@c -> C()@c Sat(Vmax, Km)
end reaction rules
end model
"""
        m_sat = _model_from_bngl(bngl_sat)
        ode_sat = extract_symbolic_ode_system(m_sat)
        res_sat = m_sat.simulate(method="ode", t_end=1e-5, n_steps=1)
        native_sat = (
            res_sat.observables["C_obs"][-1] - res_sat.observables["C_obs"][0]
        ) / 1e-5
        sym_sat = float(
            ode_sat.odes[2].subs(
                {
                    ode_sat.states[0]: 10,
                    ode_sat.states[1]: 5,
                    sp.Symbol("Vmax"): 10,
                    sp.Symbol("Km"): 2,
                    sp.Symbol("V"): 5,
                }
            )
        )
        assert math.isclose(sym_sat, native_sat, rel_tol=1e-3)
        assert sp.Symbol("V") in ode_sat.odes[2].free_symbols

        bngl_hill = """
begin model
begin parameters
  Vmax 10.0
  Kh 2.0
  V 5.0
end parameters
begin compartments
  c 3 V
end compartments
begin molecule types
  A(a)
  C()
end molecule types
begin seed species
  A(a)@c 10
end seed species
begin observables
  Molecules C_obs C()
end observables
begin reaction rules
  A(a)@c + A(a)@c -> C()@c Hill(Vmax, Kh, 2)
end reaction rules
end model
"""
        m_hill = _model_from_bngl(bngl_hill)
        ode_hill = extract_symbolic_ode_system(m_hill)
        res_hill = m_hill.simulate(method="ode", t_end=1e-5, n_steps=1)
        native_hill = (
            res_hill.observables["C_obs"][-1] - res_hill.observables["C_obs"][0]
        ) / 1e-5
        sym_hill = float(
            ode_hill.odes[1].subs(
                {
                    ode_hill.states[0]: 10,
                    sp.Symbol("Vmax"): 10,
                    sp.Symbol("Kh"): 2,
                    sp.Symbol("V"): 5,
                }
            )
        )
        assert math.isclose(sym_hill, native_hill, rel_tol=1e-3)
        assert sp.Symbol("V") in ode_hill.odes[1].free_symbols

        bngl_sat_tr = """
begin model
begin parameters
  Vmax 10.0
  Km 2.0
end parameters
begin molecule types
  A(a)
  C()
end molecule types
begin seed species
  A(a) 10
end seed species
begin observables
  Molecules C_obs C()
end observables
begin reaction rules
  A(a) + A(a) -> C() Sat(Vmax, Km) TotalRate
end reaction rules
end model
"""
        m_tr = _model_from_bngl(bngl_sat_tr)
        ode_tr = extract_symbolic_ode_system(m_tr)
        res_tr = m_tr.simulate(method="ode", t_end=1e-5, n_steps=1)
        native_tr = (
            res_tr.observables["C_obs"][-1] - res_tr.observables["C_obs"][0]
        ) / 1e-5
        sym_tr = float(
            ode_tr.odes[1].subs(
                {
                    ode_tr.states[0]: 10,
                    sp.Symbol("Vmax"): 10,
                    sp.Symbol("Km"): 2,
                }
            )
        )
        assert math.isclose(sym_tr, native_tr, rel_tol=1e-3)

    def test_sign_symmetric_non_identifiable_product_excludes_non_invariant_combo(self):
        """(c*d)^2 must not emit sign-flipping c*d either standalone or alongside a^2."""
        x, x1, x2, a, c, d = sp.symbols("x x1 x2 a c d")

        res_standalone = structural_identifiability_ode(
            [x],
            [-((c * d) ** 2) * x],
            {"y": x},
            [c, d],
            initial_conditions={x: 1},
            known_initial_conditions=True,
            backend="native",
        )
        assert len(res_standalone.identifiable_combinations) == 1
        for combo in res_standalone.identifiable_combinations:
            assert sp.simplify(combo - combo.subs(d, -d)) == 0

        res_mixed = structural_identifiability_ode(
            [x1, x2],
            [-(a**2) * x1, -((c * d) ** 2) * x2],
            {"y1": x1, "y2": x2},
            [a, c, d],
            initial_conditions={x1: 1, x2: 1},
            known_initial_conditions=True,
            backend="native",
        )
        assert len(res_mixed.identifiable_combinations) == 2
        for combo in res_mixed.identifiable_combinations:
            assert sp.simplify(combo - combo.subs(d, -d)) == 0
            assert sp.simplify(combo - combo.subs(a, -a)) == 0

    def test_dgsm_sobol_fast_scale_invariant_at_extreme_magnitudes(self):
        """DGSM at 1e200/1e-200/1e307 and Sobol/FAST at 1e307 must match 1e0 without warnings."""
        bounds = {"a": (0.0, 1.0), "b": (0.0, 1.0)}
        with warnings.catch_warnings(record=True) as rec:
            warnings.simplefilter("always")
            ref_dgsm = global_sensitivity_callable(
                lambda X: 2.0 * X[:, 0] + X[:, 1],
                bounds,
                method="dgsm",
                n_samples=64,
                backend="native",
                seed=42,
            )
            for scale in (1e200, 1e-200, 1e307):
                res_d = global_sensitivity_callable(
                    lambda X, s=scale: s * (2.0 * X[:, 0] + X[:, 1]),
                    bounds,
                    method="dgsm",
                    n_samples=64,
                    backend="native",
                    seed=42,
                )
                assert np.allclose(
                    res_d.indices["dgsm"], ref_dgsm.indices["dgsm"], rtol=1e-12
                )
                assert np.allclose(
                    res_d.indices["dgsm_conf"],
                    ref_dgsm.indices["dgsm_conf"],
                    rtol=1e-12,
                )

            ref_sobol = global_sensitivity_callable(
                lambda X: 2.0 * X[:, 0] + X[:, 1],
                bounds,
                method="sobol",
                n_samples=64,
                backend="native",
                seed=42,
            )
            res_s = global_sensitivity_callable(
                lambda X: 1e307 * (2.0 * X[:, 0] + X[:, 1]),
                bounds,
                method="sobol",
                n_samples=64,
                backend="native",
                seed=42,
            )
            assert np.allclose(res_s.indices["S1"], ref_sobol.indices["S1"], rtol=1e-12)
            assert np.allclose(res_s.indices["ST"], ref_sobol.indices["ST"], rtol=1e-12)

            ref_fast = global_sensitivity_callable(
                lambda X: 2.0 * X[:, 0] + X[:, 1],
                bounds,
                method="fast",
                n_samples=128,
                backend="native",
                seed=42,
            )
            res_f = global_sensitivity_callable(
                lambda X: 1e307 * (2.0 * X[:, 0] + X[:, 1]),
                bounds,
                method="fast",
                n_samples=128,
                backend="native",
                seed=42,
            )
            assert np.allclose(res_f.indices["S1"], ref_fast.indices["S1"], rtol=1e-12)
            assert np.allclose(res_f.indices["ST"], ref_fast.indices["ST"], rtol=1e-12)

        runtime_warns = [w for w in rec if issubclass(w.category, RuntimeWarning)]
        assert not runtime_warns, f"Unexpected RuntimeWarnings: {runtime_warns}"

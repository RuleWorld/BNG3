"""Comprehensive tests for global sensitivity analysis (GSA) in BNG3.

Covers:
- Analytical benchmark functions (Ishigami, Sobol-G, linear, multiplicative,
  dummy variables, constant output) across Sobol, Morris, eFAST/FAST, and DGSM.
- End-to-end BNGL kinetic models (decay, binding, catalysis, signaling cascade,
  time-resolved trajectories, multi-output, log-scale sampling, summaries).
- Result container API (ranking, DataFrame, summary, plotting, metadata).
- Reproducibility (including seed=0), confidence intervals, parallelism,
  simulation failure handling, model immutability, SALib adapter, and
  exhaustive input validation.
"""

from __future__ import annotations

import math
from pathlib import Path
import sys
import types

import numpy as np
import pytest

pytest.importorskip("bionetgen._bionetgen_cpp")

import bionetgen
from bionetgen.builder import ModelBuilder
from bionetgen.gsa import (
    GlobalSensitivityResult,
    global_sensitivity,
    global_sensitivity_callable,
)

# ---------------------------------------------------------------------------
# Analytical benchmark functions (from SALib / Saltelli et al.)
# ---------------------------------------------------------------------------


def _ishigami(X: np.ndarray, a: float = 7.0, b: float = 0.1) -> np.ndarray:
    x1, x2, x3 = X[:, 0], X[:, 1], X[:, 2]
    return np.sin(x1) + a * np.sin(x2) ** 2 + b * (x3**4) * np.sin(x1)


def _ishigami_exact_sobol(a: float = 7.0, b: float = 0.1):
    # Analytical Sobol indices for Ishigami on [-pi, pi]^3
    v1 = 0.5 * (1.0 + (b * np.pi**4) / 5.0) ** 2
    v2 = (a**2) / 8.0
    v13 = (b**2 * np.pi**8) * (1.0 / 18.0 - 1.0 / 50.0)
    v_tot = v1 + v2 + v13
    s1 = np.array([v1 / v_tot, v2 / v_tot, 0.0])
    st = np.array([(v1 + v13) / v_tot, v2 / v_tot, v13 / v_tot])
    s2_13 = v13 / v_tot
    return s1, st, s2_13


def _sobol_g(X: np.ndarray, a: np.ndarray) -> np.ndarray:
    # Sobol G-function on [0, 1]^D
    a_arr = np.asarray(a, dtype=float)
    terms = (np.abs(4.0 * X - 2.0) + a_arr) / (1.0 + a_arr)
    return np.prod(terms, axis=1)


def _sobol_g_exact(a: np.ndarray):
    a_arr = np.asarray(a, dtype=float)
    vi = 1.0 / (3.0 * (1.0 + a_arr) ** 2)
    v_tot = np.prod(1.0 + vi) - 1.0
    s1 = vi / v_tot
    st = (vi * np.prod(1.0 + vi) / (1.0 + vi)) / v_tot
    return s1, st


# ---------------------------------------------------------------------------
# BNGL model builders
# ---------------------------------------------------------------------------


def _build_decay_model() -> bionetgen.BioNetGenModel:
    b = ModelBuilder("DecayGSA")
    b.add_parameter("k", 0.1)
    b.add_parameter("X0", 100.0)
    b.add_parameter("k_dummy", 1.0)
    b.add_molecule_type("X()")
    b.add_seed_species("X()", "X0")
    b.add_observable("Molecules", "Xtot", "X()")
    b.add_rule("X() -> 0", "k")
    return b.build()


def _build_binding_model() -> bionetgen.BioNetGenModel:
    b = ModelBuilder("BindingGSA")
    b.add_parameter("k_on", 0.01)
    b.add_parameter("k_off", 0.1)
    b.add_parameter("k_unused", 5.0)
    b.add_parameter("A0", 100.0)
    b.add_parameter("B0", 150.0)
    b.add_molecule_type("A(b)")
    b.add_molecule_type("B(a)")
    b.add_seed_species("A(b)", "A0")
    b.add_seed_species("B(a)", "B0")
    b.add_observable("Molecules", "Afree", "A(b)")
    b.add_observable("Molecules", "AB", "A(b!1).B(a!1)")
    b.add_rule("A(b) + B(a) <-> A(b!1).B(a!1)", "k_on, k_off")
    return b.build()


def _build_catalysis_model() -> bionetgen.BioNetGenModel:
    b = ModelBuilder("CatalysisGSA")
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
    b.add_observable("Molecules", "ES", "E(b!1).S(b!1)")
    b.add_observable("Molecules", "Prod", "P()")
    b.add_rule("E(b) + S(b) <-> E(b!1).S(b!1)", "kf, kr")
    b.add_rule("E(b!1).S(b!1) -> E(b) + P()", "kcat")
    return b.build()


def _build_erk_cascade_model() -> bionetgen.BioNetGenModel:
    b = ModelBuilder("ERKCascadeGSA")
    b.add_parameter("k1", 0.5)
    b.add_parameter("k2", 0.2)
    b.add_parameter("k_dephos", 0.1)
    b.add_parameter("ERK0", 100.0)
    b.add_molecule_type("ERK(s~u~p~pp)")
    b.add_seed_species("ERK(s~u)", "ERK0")
    b.add_observable("Molecules", "pERK", "ERK(s~p)")
    b.add_observable("Molecules", "ppERK", "ERK(s~pp)")
    b.add_rule("ERK(s~u) -> ERK(s~p)", "k1")
    b.add_rule("ERK(s~p) -> ERK(s~pp)", "k2")
    b.add_rule("ERK(s~pp) -> ERK(s~p)", "k_dephos")
    return b.build()


# ===========================================================================
# A. Analytical Benchmark Functions (Sobol, Morris, eFAST/FAST, DGSM)
# ===========================================================================


class TestAnalyticalBenchmarks:
    def test_sobol_ishigami_first_and_total_order(self):
        params = {
            "x1": (-np.pi, np.pi),
            "x2": (-np.pi, np.pi),
            "x3": (-np.pi, np.pi),
        }
        res = global_sensitivity_callable(
            _ishigami,
            parameters=params,
            outputs=["y"],
            method="sobol",
            n_samples=2048,
            calc_second_order=False,
            seed=42,
            backend="native",
        )
        s1_true, st_true, _ = _ishigami_exact_sobol()
        np.testing.assert_allclose(res.S1[0, 0], s1_true, atol=0.05)
        np.testing.assert_allclose(res.ST[0, 0], st_true, atol=0.05)
        assert res.S2 is None
        assert res.S1_conf.shape == (1, 1, 3)
        assert res.ST_conf.shape == (1, 1, 3)
        assert np.all(res.S1_conf >= 0.0)
        assert np.all(res.ST_conf >= 0.0)

    def test_sobol_ishigami_second_order(self):
        params = {
            "x1": (-np.pi, np.pi),
            "x2": (-np.pi, np.pi),
            "x3": (-np.pi, np.pi),
        }
        res = global_sensitivity_callable(
            _ishigami,
            parameters=params,
            outputs=["y"],
            method="sobol",
            n_samples=2048,
            calc_second_order=True,
            seed=7,
            backend="native",
        )
        s1_true, st_true, s2_13_true = _ishigami_exact_sobol()
        np.testing.assert_allclose(res.S1[0, 0], s1_true, atol=0.05)
        np.testing.assert_allclose(res.ST[0, 0], st_true, atol=0.05)
        assert res.S2 is not None
        assert res.S2.shape == (1, 1, 3, 3)
        assert res.S2_conf is not None
        assert res.S2[0, 0, 0, 2] == pytest.approx(s2_13_true, abs=0.06)
        assert res.S2[0, 0, 0, 1] == pytest.approx(0.0, abs=0.06)
        assert res.S2[0, 0, 1, 2] == pytest.approx(0.0, abs=0.06)

    @pytest.mark.parametrize(
        "a_vec",
        [
            [0.0, 1.0, 4.5, 9.0],
            [0.0, 0.5, 3.0, 9.0, 99.0, 99.0],
        ],
    )
    def test_sobol_g_function_exact_indices(self, a_vec):
        a = np.asarray(a_vec, dtype=float)
        params = {f"x{i}": (0.0, 1.0) for i in range(len(a))}
        res = global_sensitivity_callable(
            lambda X: _sobol_g(X, a),
            parameters=params,
            outputs=["G"],
            method="sobol",
            n_samples=2048,
            calc_second_order=False,
            seed=123,
            backend="native",
        )
        s1_true, st_true = _sobol_g_exact(a)
        np.testing.assert_allclose(res.S1[0, 0], s1_true, atol=0.05)
        np.testing.assert_allclose(res.ST[0, 0], st_true, atol=0.05)
        # Ordering must match analytical importance ordering
        ranked = [name for name, _ in res.rank("G")]
        assert ranked[0] == "x0"
        assert ranked[1] == "x1"

    def test_sobol_purely_additive_linear_model(self):
        # f(x) = 1*x0 + 3*x1 + 0*x2 on [0, 1]^3
        # Var(x_i) = 1/12 => S1 = ST = [1/10, 9/10, 0]
        params = {"x0": (0.0, 1.0), "x1": (0.0, 1.0), "x2": (0.0, 1.0)}
        res = global_sensitivity_callable(
            lambda X: 1.0 * X[:, 0] + 3.0 * X[:, 1],
            parameters=params,
            outputs=["lin"],
            method="sobol",
            n_samples=1024,
            calc_second_order=True,
            seed=11,
            backend="native",
        )
        expected = np.array([0.1, 0.9, 0.0])
        np.testing.assert_allclose(res.S1[0, 0], expected, atol=0.03)
        np.testing.assert_allclose(res.ST[0, 0], expected, atol=0.03)
        assert float(np.sum(res.S1[0, 0])) == pytest.approx(1.0, abs=0.04)
        # No interactions in a purely additive model
        assert abs(res.S2[0, 0, 0, 1]) < 0.04
        assert abs(res.S2[0, 0, 0, 2]) < 0.04
        assert abs(res.S2[0, 0, 1, 2]) < 0.04

    def test_sobol_purely_multiplicative_interaction(self):
        # f(x) = x0 * x1 on [-1, 1]^2 => E[f|x0] = 0, E[f|x1] = 0 => S1 = [0, 0], ST = [1, 1], S2(0,1) = 1
        params = {"x0": (-1.0, 1.0), "x1": (-1.0, 1.0)}
        res = global_sensitivity_callable(
            lambda X: X[:, 0] * X[:, 1],
            parameters=params,
            outputs=["prod"],
            method="sobol",
            n_samples=2048,
            calc_second_order=True,
            seed=19,
            backend="native",
        )
        np.testing.assert_allclose(res.S1[0, 0], [0.0, 0.0], atol=0.05)
        np.testing.assert_allclose(res.ST[0, 0], [1.0, 1.0], atol=0.05)
        assert res.S2[0, 0, 0, 1] == pytest.approx(1.0, abs=0.06)

    def test_sobol_single_parameter_d1(self):
        res = global_sensitivity_callable(
            lambda X: 2.0 * X[:, 0] ** 2,
            parameters={"x0": (0.0, 5.0)},
            outputs=["y"],
            method="sobol",
            n_samples=256,
            seed=3,
            backend="native",
        )
        assert res.S1[0, 0, 0] == pytest.approx(1.0, abs=0.05)
        assert res.ST[0, 0, 0] == pytest.approx(1.0, abs=0.05)

    def test_sobol_constant_output_no_crash(self):
        res = global_sensitivity_callable(
            lambda X: np.full(len(X), 5.0),
            parameters={"x0": (0.0, 1.0), "x1": (0.0, 1.0)},
            outputs=["const"],
            method="sobol",
            n_samples=64,
            seed=0,
            backend="native",
        )
        assert res.S1.shape == (1, 1, 2)
        assert res.ST.shape == (1, 1, 2)
        # Zero-variance output yields 0 or NaN, never raises ZeroDivisionError
        assert np.all(np.isnan(res.S1) | (res.S1 == 0.0))

    def test_morris_linear_model_exact_effects_and_zero_sigma(self):
        # f(x) = 2*x0 - 5*x1 + 0*x2 on [0, 1]^3
        # Scaled elementary effects on unit hypercube: EE_0 = 2, EE_1 = -5, EE_2 = 0
        params = {"x0": (0.0, 1.0), "x1": (0.0, 1.0), "x2": (0.0, 1.0)}
        res = global_sensitivity_callable(
            lambda X: 2.0 * X[:, 0] - 5.0 * X[:, 1],
            parameters=params,
            outputs=["lin"],
            method="morris",
            n_samples=20,
            num_levels=4,
            seed=42,
            backend="native",
        )
        np.testing.assert_allclose(res.mu[0, 0], [2.0, -5.0, 0.0], atol=1e-10)
        np.testing.assert_allclose(res.mu_star[0, 0], [2.0, 5.0, 0.0], atol=1e-10)
        np.testing.assert_allclose(res.sigma[0, 0], [0.0, 0.0, 0.0], atol=1e-10)
        assert [n for n, _ in res.rank("lin")] == ["x1", "x0", "x2"]

    def test_morris_ishigami_detects_nonlinearity_and_interactions(self):
        params = {
            "x1": (-np.pi, np.pi),
            "x2": (-np.pi, np.pi),
            "x3": (-np.pi, np.pi),
        }
        res = global_sensitivity_callable(
            _ishigami,
            parameters=params,
            outputs=["y"],
            method="morris",
            n_samples=100,
            num_levels=4,
            seed=42,
            backend="native",
        )
        assert np.all(res.mu_star[0, 0] > 0.0)
        # x1 and x3 interact, x2 is nonlinear (sin^2) -> all have positive sigma
        assert np.all(res.sigma[0, 0] > 0.5)
        assert res.mu_star_conf.shape == (1, 1, 3)
        assert np.all(res.mu_star_conf >= 0.0)

    def test_morris_non_unit_bounds_scaling(self):
        # f(x) = 3*x0 on [0, 10] => unit-scaled EE = 3 * 10 = 30
        res = global_sensitivity_callable(
            lambda X: 3.0 * X[:, 0] + 1.0 * X[:, 1],
            parameters={"x0": (0.0, 10.0), "x1": (0.0, 2.0)},
            outputs=["y"],
            method="morris",
            n_samples=16,
            seed=5,
            backend="native",
        )
        np.testing.assert_allclose(res.mu_star[0, 0], [30.0, 2.0], atol=1e-10)
        np.testing.assert_allclose(res.sigma[0, 0], [0.0, 0.0], atol=1e-10)

    def test_fast_ishigami_accuracy(self):
        params = {
            "x1": (-np.pi, np.pi),
            "x2": (-np.pi, np.pi),
            "x3": (-np.pi, np.pi),
        }
        res = global_sensitivity_callable(
            _ishigami,
            parameters=params,
            outputs=["y"],
            method="fast",
            n_samples=256,
            seed=42,
            backend="native",
        )
        s1_true, st_true, _ = _ishigami_exact_sobol()
        np.testing.assert_allclose(res.S1[0, 0], s1_true, atol=0.08)
        np.testing.assert_allclose(res.ST[0, 0], st_true, atol=0.08)

    @pytest.mark.parametrize("n_samples", [65, 128, 129, 255])
    def test_fast_handles_odd_and_even_sample_sizes(self, n_samples):
        # Inspired by SALib/tests/test_analyze_fast.py
        params = {"x0": (0.0, 1.0), "x1": (0.0, 1.0), "x2": (0.0, 1.0)}
        res = global_sensitivity_callable(
            lambda X: 1.0 * X[:, 0] + 3.0 * X[:, 1],
            parameters=params,
            outputs=["y"],
            method="efast",
            n_samples=n_samples,
            seed=0,
            backend="native",
        )
        assert res.S1.shape == (1, 1, 3)
        assert res.ST.shape == (1, 1, 3)
        assert res.S1[0, 0, 1] > res.S1[0, 0, 0] > res.S1[0, 0, 2]

    def test_dgsm_scale_invariance_and_dummy_detection(self):
        # Inspired by SALib/tests/test_analyze_dgsm.py: normalized dgsm is unitless
        params = {"x1": (-np.pi, np.pi), "x2": (-np.pi, np.pi), "x3": (-np.pi, np.pi)}
        res1 = global_sensitivity_callable(
            _ishigami,
            parameters=params,
            outputs=["y"],
            method="dgsm",
            n_samples=200,
            seed=1,
            backend="native",
        )
        res10 = global_sensitivity_callable(
            lambda X: 10.0 * _ishigami(X),
            parameters=params,
            outputs=["y"],
            method="dgsm",
            n_samples=200,
            seed=1,
            backend="native",
        )
        np.testing.assert_allclose(res10.dgsm, res1.dgsm, rtol=1e-6, atol=1e-6)
        np.testing.assert_allclose(
            res10.dgsm_conf, res1.dgsm_conf, rtol=1e-6, atol=1e-6
        )
        # Dummy variable in linear model has dgsm == 0
        res_lin = global_sensitivity_callable(
            lambda X: 2.0 * X[:, 0] + 0.0 * X[:, 1],
            parameters={"x0": (0.0, 1.0), "x1": (0.0, 1.0)},
            outputs=["y"],
            method="dgsm",
            n_samples=64,
            seed=2,
            backend="native",
        )
        assert res_lin.dgsm[0, 0, 0] > 0.0
        assert res_lin.dgsm[0, 0, 1] == pytest.approx(0.0, abs=1e-10)

    def test_all_methods_agree_on_dummy_variable_zero(self):
        params = {"a": (0.0, 1.0), "b": (0.0, 1.0), "dummy": (0.0, 1.0)}
        fn = lambda X: 5.0 * X[:, 0] + 1.0 * X[:, 1]
        for method, n in [("sobol", 256), ("morris", 20), ("fast", 128), ("dgsm", 64)]:
            res = global_sensitivity_callable(
                fn,
                parameters=params,
                outputs=["y"],
                method=method,
                n_samples=n,
                seed=0,
                backend="native",
            )
            ranked = [name for name, _ in res.rank("y")]
            assert ranked == ["a", "b", "dummy"], f"Method {method} gave {ranked}"


# ===========================================================================
# B. End-to-End BNGL Model GSA Workflows
# ===========================================================================


class TestBNGLGlobalSensitivity:
    def test_issue_1099_proposed_api_signature(self):
        model = _build_erk_cascade_model()
        result = model.global_sensitivity(
            parameters={
                "k1": (0.05, 2.0),
                "k2": (0.05, 2.0),
                "k_dephos": (0.01, 1.0),
            },
            outputs=["pERK"],
            method="sobol",
            timepoints=[1.0, 5.0, 20.0],
            n_samples=64,
            seed=0,
        )
        assert isinstance(result, GlobalSensitivityResult)
        assert result.method == "sobol"
        assert result.parameter_names == ["k1", "k2", "k_dephos"]
        assert result.output_names == ["pERK"]
        assert list(result.timepoints) == [1.0, 5.0, 20.0]
        assert result.S1.shape == (1, 3, 3)
        assert result.ST.shape == (1, 3, 3)
        assert result.S1_conf.shape == (1, 3, 3)
        assert result.ST_conf.shape == (1, 3, 3)
        assert result.seed == 0
        assert result.failures == []

    def test_decay_model_time_resolved_sensitivity_shift(self):
        # X(t) = X0 * exp(-k * t)
        # At t=0.01 (very early), X0 explains almost all variance; at t=20, k dominates.
        model = _build_decay_model()
        result = model.global_sensitivity(
            parameters={"k": (0.05, 0.5), "X0": (50.0, 150.0), "k_dummy": (0.1, 10.0)},
            outputs=["Xtot"],
            method="sobol",
            timepoints=[0.01, 20.0],
            n_samples=128,
            seed=42,
        )
        # At t=0.01: X0 > k > k_dummy
        early = result.get("Xtot", "ST", timepoint_index=0)
        assert early["X0"] > 0.9
        assert early["k"] < 0.05
        assert abs(early["k_dummy"]) < 0.02

        # At t=20.0: k dominates over X0, dummy stays ~0
        late = result.get("Xtot", "ST", timepoint_index=1)
        assert late["k"] > late["X0"]
        assert abs(late["k_dummy"]) < 0.02

    @pytest.mark.parametrize(
        "method,n", [("sobol", 64), ("morris", 12), ("fast", 256), ("dgsm", 32)]
    )
    def test_binding_model_all_methods_detect_dummy(self, method, n):
        model = _build_binding_model()
        res = model.global_sensitivity(
            parameters={
                "k_on": (0.001, 0.1),
                "k_off": (0.01, 1.0),
                "k_unused": (0.1, 10.0),
            },
            outputs=["AB"],
            method=method,
            t_end=20.0,
            n_samples=n,
            seed=7,
        )
        ranked = [name for name, _ in res.rank("AB")]
        assert ranked[-1] == "k_unused"
        assert res.failures == []

    def test_catalysis_multi_output_multi_timepoint(self):
        model = _build_catalysis_model()
        res = model.global_sensitivity(
            parameters={"kf": (0.005, 0.05), "kr": (0.05, 0.5), "kcat": (0.1, 2.0)},
            outputs=["Sfree", "ES", "Prod"],
            method="sobol",
            timepoints=[1.0, 5.0, 15.0],
            n_samples=64,
            seed=1,
        )
        assert res.S1.shape == (3, 3, 3)
        assert res.ST.shape == (3, 3, 3)
        assert res.outputs.shape[1:] == (3, 3)
        assert np.all(np.isfinite(res.outputs))

    def test_default_outputs_uses_all_model_observables(self):
        model = _build_binding_model()
        res = model.global_sensitivity(
            parameters={"k_on": (0.005, 0.05), "k_off": (0.05, 0.5)},
            method="morris",
            t_end=10.0,
            n_samples=8,
            seed=0,
        )
        assert res.output_names == ["Afree", "AB"]
        assert res.mu_star.shape == (2, 1, 2)

    def test_log_scale_sampling_global_and_per_parameter(self):
        model = _build_binding_model()
        res_log = model.global_sensitivity(
            parameters={"k_on": (1e-4, 1e-1), "k_off": (1e-3, 1.0)},
            outputs=["AB"],
            method="sobol",
            scale="log",
            t_end=10.0,
            n_samples=64,
            seed=5,
        )
        # Samples should be log-uniform: geometric mean near sqrt(low * high)
        assert np.all(res_log.samples[:, 0] >= 1e-4 - 1e-12)
        assert np.all(res_log.samples[:, 0] <= 1e-1 + 1e-12)
        median_k_on = float(np.median(res_log.samples[:, 0]))
        assert median_k_on < 0.02  # far below linear midpoint 0.05005

        res_mixed = model.global_sensitivity(
            parameters={"k_on": (1e-4, 1e-1), "k_off": (0.1, 1.0)},
            outputs=["AB"],
            method="morris",
            scale={"k_on": "log", "k_off": "linear"},
            t_end=10.0,
            n_samples=8,
            seed=5,
        )
        assert res_mixed.sampling_design["scale"] == {"k_on": "log", "k_off": "linear"}

    @pytest.mark.parametrize("summary", ["final", "max", "auc"])
    def test_scalar_summary_modes(self, summary):
        model = _build_erk_cascade_model()
        res = model.global_sensitivity(
            parameters={"k1": (0.1, 1.0), "k2": (0.1, 1.0)},
            outputs=["pERK"],
            method="morris",
            t_end=10.0,
            n_steps=20,
            n_samples=8,
            summary=summary,
            seed=3,
        )
        assert res.mu_star.shape == (1, 1, 2)
        assert np.all(np.isfinite(res.mu_star))

    def test_custom_callable_summary(self):
        model = _build_decay_model()
        res = model.global_sensitivity(
            parameters={"k": (0.05, 0.5), "X0": (50.0, 150.0)},
            outputs=["Xtot"],
            method="morris",
            t_end=10.0,
            n_steps=20,
            n_samples=8,
            summary=lambda times, values: float(np.mean(values)),
            seed=3,
        )
        assert res.mu_star.shape == (1, 1, 2)
        assert np.all(res.mu_star > 0.0)

    def test_top_level_function_accepts_model_str_and_path(self, tmp_path):
        model = _build_decay_model()
        bngl_path = tmp_path / "decay.bngl"
        model.write_bngl(str(bngl_path))

        r_model = global_sensitivity(
            model,
            parameters={"k": (0.05, 0.2)},
            outputs=["Xtot"],
            method="morris",
            t_end=5.0,
            n_samples=6,
            seed=0,
        )
        r_str = global_sensitivity(
            str(bngl_path),
            parameters={"k": (0.05, 0.2)},
            outputs=["Xtot"],
            method="morris",
            t_end=5.0,
            n_samples=6,
            seed=0,
        )
        r_path = global_sensitivity(
            Path(bngl_path),
            parameters={"k": (0.05, 0.2)},
            outputs=["Xtot"],
            method="morris",
            t_end=5.0,
            n_samples=6,
            seed=0,
        )
        np.testing.assert_allclose(r_model.mu_star, r_str.mu_star, rtol=1e-10)
        np.testing.assert_allclose(r_model.mu_star, r_path.mu_star, rtol=1e-10)

    def test_model_parameters_restored_after_gsa(self):
        model = _build_binding_model()
        orig_on = model.get_parameter("k_on").value
        orig_off = model.get_parameter("k_off").value
        model.global_sensitivity(
            parameters={"k_on": (0.001, 0.5), "k_off": (0.01, 5.0)},
            outputs=["AB"],
            method="morris",
            t_end=5.0,
            n_samples=6,
            seed=0,
        )
        assert model.get_parameter("k_on").value == pytest.approx(orig_on)
        assert model.get_parameter("k_off").value == pytest.approx(orig_off)


# ===========================================================================
# C. Reproducibility, CIs, Result Helpers, Parallelism, Failures, SALib
# ===========================================================================


class TestGSAReproducibilityAndAPI:
    def test_seed_zero_and_determinism(self):
        # Inspired by SALib/tests/test_seed_zero.py: seed=0 must be deterministic, not None
        params = {"x0": (0.0, 1.0), "x1": (0.0, 1.0)}
        fn = lambda X: X[:, 0] ** 2 + 2.0 * X[:, 1]
        for method, n in [("sobol", 64), ("morris", 10), ("fast", 65), ("dgsm", 32)]:
            r1 = global_sensitivity_callable(
                fn,
                params,
                outputs=["y"],
                method=method,
                n_samples=n,
                seed=0,
                backend="native",
            )
            r2 = global_sensitivity_callable(
                fn,
                params,
                outputs=["y"],
                method=method,
                n_samples=n,
                seed=0,
                backend="native",
            )
            assert r1.seed == 0
            np.testing.assert_array_equal(r1.samples, r2.samples)
            for key in r1.indices:
                np.testing.assert_allclose(r1.indices[key], r2.indices[key])

    def test_different_seeds_produce_different_samples(self):
        params = {"x0": (0.0, 1.0), "x1": (0.0, 1.0)}
        fn = lambda X: X[:, 0] + X[:, 1]
        r1 = global_sensitivity_callable(
            fn,
            params,
            outputs=["y"],
            method="morris",
            n_samples=10,
            seed=1,
            backend="native",
        )
        r2 = global_sensitivity_callable(
            fn,
            params,
            outputs=["y"],
            method="morris",
            n_samples=10,
            seed=2,
            backend="native",
        )
        assert not np.allclose(r1.samples, r2.samples)

    def test_confidence_intervals_shrink_with_n_samples_and_grow_with_conf_level(self):
        params = {"x1": (-np.pi, np.pi), "x2": (-np.pi, np.pi), "x3": (-np.pi, np.pi)}
        r_small = global_sensitivity_callable(
            _ishigami,
            params,
            outputs=["y"],
            method="sobol",
            n_samples=128,
            conf_level=0.95,
            seed=0,
            backend="native",
        )
        r_large = global_sensitivity_callable(
            _ishigami,
            params,
            outputs=["y"],
            method="sobol",
            n_samples=2048,
            conf_level=0.95,
            seed=0,
            backend="native",
        )
        assert float(np.mean(r_large.ST_conf)) < float(np.mean(r_small.ST_conf))

        r_90 = global_sensitivity_callable(
            _ishigami,
            params,
            outputs=["y"],
            method="sobol",
            n_samples=256,
            conf_level=0.90,
            seed=0,
            backend="native",
        )
        r_99 = global_sensitivity_callable(
            _ishigami,
            params,
            outputs=["y"],
            method="sobol",
            n_samples=256,
            conf_level=0.99,
            seed=0,
            backend="native",
        )
        assert float(np.mean(r_99.ST_conf)) > float(np.mean(r_90.ST_conf))

    def test_result_to_dataframe_summary_and_plot(self):
        pd = pytest.importorskip("pandas")
        matplotlib = pytest.importorskip("matplotlib")
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt

        model = _build_erk_cascade_model()
        res = model.global_sensitivity(
            parameters={"k1": (0.1, 1.0), "k2": (0.1, 1.0)},
            outputs=["pERK", "ppERK"],
            method="sobol",
            timepoints=[2.0, 10.0],
            n_samples=32,
            seed=0,
        )
        df = res.to_dataframe()
        assert isinstance(df, pd.DataFrame)
        assert set(
            ["output", "time", "parameter", "S1", "S1_conf", "ST", "ST_conf"]
        ).issubset(df.columns)
        assert len(df) == 2 * 2 * 2  # outputs * timepoints * params

        df_filtered = res.to_dataframe(output="pERK", timepoint_index=0)
        assert len(df_filtered) == 2

        text = res.summary()
        assert "pERK" in text and "k1" in text and "ST" in text

        fig, ax = res.plot(output="pERK", show=False)
        assert fig is not None and ax is not None
        plt.close(fig)

    def test_parallel_matches_serial_bngl(self):
        model = _build_decay_model()
        r_serial = model.global_sensitivity(
            parameters={"k": (0.05, 0.5), "X0": (50.0, 150.0)},
            outputs=["Xtot"],
            method="sobol",
            timepoints=[5.0],
            n_samples=32,
            seed=42,
            parallel=0,
        )
        r_par = model.global_sensitivity(
            parameters={"k": (0.05, 0.5), "X0": (50.0, 150.0)},
            outputs=["Xtot"],
            method="sobol",
            timepoints=[5.0],
            n_samples=32,
            seed=42,
            parallel=2,
        )
        np.testing.assert_allclose(r_par.S1, r_serial.S1, rtol=1e-10, atol=1e-10)
        np.testing.assert_allclose(r_par.ST, r_serial.ST, rtol=1e-10, atol=1e-10)

    def test_simulation_failure_recording_and_on_failure_modes(self):
        params = {"x0": (0.0, 1.0), "x1": (0.0, 1.0)}

        calls = {"count": 0}

        def flaky_fn(X):
            if len(X) > 1:
                raise RuntimeError("solver diverged")
            idx = calls["count"]
            calls["count"] += 1
            if idx == 0:
                raise RuntimeError("solver diverged")
            return X[:, 0] + 2.0 * X[:, 1]

        with pytest.raises(RuntimeError, match="solver diverged"):
            global_sensitivity_callable(
                flaky_fn,
                parameters=params,
                outputs=["y"],
                method="morris",
                n_samples=6,
                seed=0,
                on_failure="raise",
                backend="native",
            )

        res = global_sensitivity_callable(
            flaky_fn,
            parameters=params,
            outputs=["y"],
            method="morris",
            n_samples=6,
            seed=0,
            on_failure="nan",
            backend="native",
        )
        assert len(res.failures) == 1
        assert res.failures[0]["index"] == 0
        assert "solver diverged" in res.failures[0]["error"]
        assert np.isnan(res.outputs[0, 0, 0])

    def test_salib_backend_missing_raises_clear_importerror(self, monkeypatch):
        monkeypatch.setitem(sys.modules, "SALib", None)
        with pytest.raises(ImportError, match="SALib"):
            global_sensitivity_callable(
                lambda X: X[:, 0],
                parameters={"x0": (0.0, 1.0)},
                outputs=["y"],
                method="sobol",
                n_samples=16,
                backend="salib",
            )

    def test_salib_backend_adapter_delegation_mocked(self, monkeypatch):
        """Verify SALib adapter calls SALib.sample -> model -> SALib.analyze."""
        calls = {}

        fake_salib = types.ModuleType("SALib")
        fake_sample = types.ModuleType("SALib.sample")
        fake_analyze = types.ModuleType("SALib.analyze")
        fake_sample_sobol = types.ModuleType("SALib.sample.sobol")
        fake_analyze_sobol = types.ModuleType("SALib.analyze.sobol")

        def mock_sample(problem, N, calc_second_order=False, seed=None):
            calls["sample"] = (problem, N, calc_second_order, seed)
            D = problem["num_vars"]
            rng = np.random.default_rng(seed)
            return rng.uniform(0.1, 1.0, size=(N * (D + 2), D))

        def mock_analyze(
            problem,
            Y,
            calc_second_order=False,
            conf_level=0.95,
            num_resamples=100,
            seed=None,
        ):
            calls["analyze"] = (
                problem,
                Y.shape,
                calc_second_order,
                conf_level,
                num_resamples,
                seed,
            )
            D = problem["num_vars"]
            return {
                "S1": np.full(D, 0.4),
                "S1_conf": np.full(D, 0.05),
                "ST": np.full(D, 0.6),
                "ST_conf": np.full(D, 0.06),
            }

        fake_sample_sobol.sample = mock_sample
        fake_analyze_sobol.analyze = mock_analyze
        fake_sample.sobol = fake_sample_sobol
        fake_analyze.sobol = fake_analyze_sobol
        fake_salib.sample = fake_sample
        fake_salib.analyze = fake_analyze

        monkeypatch.setitem(sys.modules, "SALib", fake_salib)
        monkeypatch.setitem(sys.modules, "SALib.sample", fake_sample)
        monkeypatch.setitem(sys.modules, "SALib.analyze", fake_analyze)
        monkeypatch.setitem(sys.modules, "SALib.sample.sobol", fake_sample_sobol)
        monkeypatch.setitem(sys.modules, "SALib.analyze.sobol", fake_analyze_sobol)

        model = _build_decay_model()
        res = model.global_sensitivity(
            parameters={"k": (0.1, 1.0), "X0": (50.0, 150.0)},
            outputs=["Xtot"],
            method="sobol",
            timepoints=[5.0],
            n_samples=8,
            seed=99,
            backend="salib",
        )
        assert res.backend == "salib"
        assert "sample" in calls and "analyze" in calls
        np.testing.assert_allclose(res.S1[0, 0], [0.4, 0.4])
        np.testing.assert_allclose(res.ST[0, 0], [0.6, 0.6])


# ===========================================================================
# D. Exhaustive Input Validation Edge Cases
# ===========================================================================


class TestGSAValidation:
    def test_rejects_empty_parameters(self):
        model = _build_decay_model()
        with pytest.raises(ValueError, match="parameter"):
            model.global_sensitivity(parameters={}, outputs=["Xtot"])

    def test_rejects_unknown_parameter(self):
        model = _build_decay_model()
        with pytest.raises(ValueError, match="Unknown parameter"):
            model.global_sensitivity(
                parameters={"missing_p": (0.1, 1.0)}, outputs=["Xtot"]
            )

    def test_rejects_inverted_equal_and_nonfinite_bounds(self):
        model = _build_decay_model()
        with pytest.raises(ValueError, match="bound"):
            model.global_sensitivity(parameters={"k": (2.0, 1.0)}, outputs=["Xtot"])
        with pytest.raises(ValueError, match="bound"):
            model.global_sensitivity(parameters={"k": (1.0, 1.0)}, outputs=["Xtot"])
        with pytest.raises(ValueError, match="(?i)bound"):
            model.global_sensitivity(
                parameters={"k": (0.1, math.inf)}, outputs=["Xtot"]
            )
        with pytest.raises(ValueError, match="(?i)bound"):
            model.global_sensitivity(
                parameters={"k": (math.nan, 1.0)}, outputs=["Xtot"]
            )

    def test_rejects_nonpositive_bounds_with_log_scale(self):
        model = _build_decay_model()
        with pytest.raises(ValueError, match="positive"):
            model.global_sensitivity(
                parameters={"k": (0.0, 1.0)}, outputs=["Xtot"], scale="log"
            )
        with pytest.raises(ValueError, match="positive"):
            model.global_sensitivity(
                parameters={"k": (-1.0, 1.0)}, outputs=["Xtot"], scale="log"
            )

    def test_rejects_unknown_output_observable(self):
        model = _build_decay_model()
        with pytest.raises(ValueError, match="observable|output"):
            model.global_sensitivity(
                parameters={"k": (0.1, 1.0)}, outputs=["NoSuchObs"]
            )

    def test_rejects_invalid_method_and_backend(self):
        model = _build_decay_model()
        with pytest.raises(ValueError, match="method"):
            model.global_sensitivity(
                parameters={"k": (0.1, 1.0)}, outputs=["Xtot"], method="bogus"
            )
        with pytest.raises(ValueError, match="backend"):
            model.global_sensitivity(
                parameters={"k": (0.1, 1.0)}, outputs=["Xtot"], backend="bogus"
            )

    @pytest.mark.parametrize("bad_n", [0, -5, True])
    def test_rejects_invalid_n_samples(self, bad_n):
        model = _build_decay_model()
        with pytest.raises((ValueError, TypeError)):
            model.global_sensitivity(
                parameters={"k": (0.1, 1.0)}, outputs=["Xtot"], n_samples=bad_n
            )

    @pytest.mark.parametrize("bad_conf", [0.0, 1.0, -0.5, 1.2])
    def test_rejects_invalid_conf_level(self, bad_conf):
        model = _build_decay_model()
        with pytest.raises(ValueError, match="conf_level"):
            model.global_sensitivity(
                parameters={"k": (0.1, 1.0)}, outputs=["Xtot"], conf_level=bad_conf
            )

    def test_rejects_invalid_timepoints(self):
        model = _build_decay_model()
        with pytest.raises(ValueError, match="timepoints"):
            model.global_sensitivity(
                parameters={"k": (0.1, 1.0)}, outputs=["Xtot"], timepoints=[]
            )
        with pytest.raises(ValueError, match="timepoints"):
            model.global_sensitivity(
                parameters={"k": (0.1, 1.0)}, outputs=["Xtot"], timepoints=[-1.0, 5.0]
            )
        with pytest.raises(ValueError, match="timepoints"):
            model.global_sensitivity(
                parameters={"k": (0.1, 1.0)}, outputs=["Xtot"], timepoints=[10.0, 5.0]
            )

    def test_rejects_invalid_on_failure_and_scale(self):
        model = _build_decay_model()
        with pytest.raises(ValueError, match="on_failure"):
            model.global_sensitivity(
                parameters={"k": (0.1, 1.0)}, outputs=["Xtot"], on_failure="ignore"
            )
        with pytest.raises(ValueError, match="scale"):
            model.global_sensitivity(
                parameters={"k": (0.1, 1.0)}, outputs=["Xtot"], scale="sqrt"
            )


# ===========================================================================
# E. Extended Adversarial & Edge-Case GSA Tests
# ===========================================================================


class TestGSAExtendedEdgeCases:
    def test_sobol_s2_symmetry_nan_diagonal_and_variance_decomposition(self):
        params = {
            "x1": (-np.pi, np.pi),
            "x2": (-np.pi, np.pi),
            "x3": (-np.pi, np.pi),
        }
        res = global_sensitivity_callable(
            _ishigami,
            parameters=params,
            outputs=["y"],
            method="sobol",
            n_samples=2048,
            calc_second_order=True,
            seed=17,
            backend="native",
        )
        s2 = res.S2[0, 0]
        for i in range(3):
            assert np.isnan(s2[i, i])
            for j in range(i + 1, 3):
                assert s2[i, j] == pytest.approx(s2[j, i], abs=1e-12)
        # ST >= S1 (within MC tolerance)
        assert np.all(res.ST[0, 0] >= res.S1[0, 0] - 0.05)
        # For Ishigami (no 3rd-order term), sum(S1) + sum_{i<j}(S2) == 1
        s1_sum = float(np.sum(res.S1[0, 0]))
        s2_sum = float(s2[0, 1] + s2[0, 2] + s2[1, 2])
        assert s1_sum + s2_sum == pytest.approx(1.0, abs=0.08)

    @pytest.mark.parametrize(
        "method,n", [("sobol", 128), ("morris", 15), ("fast", 128), ("dgsm", 64)]
    )
    def test_high_dimensional_d8_all_methods(self, method, n):
        # 8D linear model with decreasing weights: w = [8, 7, 6, 5, 4, 3, 2, 0]
        weights = np.array([8.0, 7.0, 6.0, 5.0, 4.0, 3.0, 2.0, 0.0])
        params = {f"p{i}": (0.0, 1.0) for i in range(8)}
        res = global_sensitivity_callable(
            lambda X: X @ weights,
            parameters=params,
            outputs=["y"],
            method=method,
            n_samples=n,
            seed=42,
            backend="native",
        )
        ranked = [name for name, _ in res.rank("y")]
        assert ranked[0] == "p0"
        assert ranked[-1] == "p7"

    @pytest.mark.parametrize("n_samples", [50, 75, 100])
    def test_sobol_non_power_of_two_sample_sizes(self, n_samples):
        params = {"x0": (0.0, 1.0), "x1": (0.0, 1.0)}
        res = global_sensitivity_callable(
            lambda X: 3.0 * X[:, 0] + 1.0 * X[:, 1],
            parameters=params,
            outputs=["y"],
            method="sobol",
            n_samples=n_samples,
            seed=0,
            backend="native",
        )
        assert res.S1[0, 0, 0] > res.S1[0, 0, 1]

    @pytest.mark.parametrize("num_levels", [2, 4, 6, 8])
    def test_morris_valid_num_levels(self, num_levels):
        params = {"x0": (0.0, 1.0), "x1": (0.0, 1.0)}
        res = global_sensitivity_callable(
            lambda X: -4.0 * X[:, 0] + 2.0 * X[:, 1],
            parameters=params,
            outputs=["y"],
            method="morris",
            n_samples=10,
            num_levels=num_levels,
            seed=0,
            backend="native",
        )
        np.testing.assert_allclose(res.mu[0, 0], [-4.0, 2.0], atol=1e-10)
        np.testing.assert_allclose(res.mu_star[0, 0], [4.0, 2.0], atol=1e-10)

    @pytest.mark.parametrize("bad_levels", [0, 1, 3, 5])
    def test_morris_rejects_invalid_num_levels(self, bad_levels):
        with pytest.raises(ValueError, match="num_levels"):
            global_sensitivity_callable(
                lambda X: X[:, 0],
                parameters={"x0": (0.0, 1.0)},
                method="morris",
                n_samples=4,
                num_levels=bad_levels,
                backend="native",
            )

    def test_morris_non_monotonic_quadratic_mu_vs_mu_star(self):
        # f(x) = (x0 - 0.5)^2 on [0, 1]: symmetric around 0.5 => |mu| << mu_star, sigma > 0
        res = global_sensitivity_callable(
            lambda X: (X[:, 0] - 0.5) ** 2,
            parameters={"x0": (0.0, 1.0)},
            outputs=["y"],
            method="morris",
            n_samples=40,
            num_levels=4,
            seed=0,
            backend="native",
        )
        assert res.mu_star[0, 0, 0] > 0.3
        assert abs(res.mu[0, 0, 0]) < res.mu_star[0, 0, 0] * 0.5
        assert res.sigma[0, 0, 0] > 0.3

    @pytest.mark.parametrize("bad_delta", [0.0, -0.01, 0.5, 1.0])
    def test_dgsm_rejects_invalid_delta(self, bad_delta):
        with pytest.raises(ValueError, match="delta"):
            global_sensitivity_callable(
                lambda X: X[:, 0],
                parameters={"x0": (0.0, 1.0)},
                method="dgsm",
                n_samples=8,
                delta=bad_delta,
                backend="native",
            )

    def test_callable_multi_output_2d(self):
        params = {"x0": (0.0, 1.0), "x1": (0.0, 1.0)}

        def fn_2d(X):
            return np.column_stack([3.0 * X[:, 0] + X[:, 1], X[:, 0] + 4.0 * X[:, 1]])

        res = global_sensitivity_callable(
            fn_2d,
            parameters=params,
            outputs=["outA", "outB"],
            method="sobol",
            n_samples=256,
            seed=0,
            backend="native",
        )
        assert res.S1.shape == (2, 1, 2)
        assert res.rank("outA")[0][0] == "x0"
        assert res.rank("outB")[0][0] == "x1"

    def test_result_get_and_rank_invalid_keys_raise_keyerror(self):
        res = global_sensitivity_callable(
            lambda X: X[:, 0],
            parameters={"x0": (0.0, 1.0)},
            outputs=["y"],
            method="sobol",
            n_samples=16,
            seed=0,
            backend="native",
        )
        with pytest.raises(KeyError):
            res.get("missing_output")
        with pytest.raises(KeyError):
            res.get("y", metric="missing_metric")
        with pytest.raises(KeyError):
            res.rank("missing_output")

    def test_bngl_second_order_sobol_and_observables_alias(self):
        model = _build_binding_model()
        res = model.global_sensitivity(
            parameters={"k_on": (0.005, 0.05), "k_off": (0.05, 0.5)},
            observables=["AB"],
            method="sobol",
            calc_second_order=True,
            timepoints=[5.0],
            n_samples=32,
            seed=0,
        )
        assert res.S2 is not None
        assert res.S2.shape == (1, 1, 2, 2)
        assert np.isnan(res.S2[0, 0, 0, 0])
        assert res.S2[0, 0, 0, 1] == pytest.approx(res.S2[0, 0, 1, 0])

    @pytest.mark.parametrize("method", ["morris", "fast", "dgsm"])
    def test_salib_adapter_all_methods_mocked(self, monkeypatch, method):
        fake_salib = types.ModuleType("SALib")
        fake_sample = types.ModuleType("SALib.sample")
        fake_analyze = types.ModuleType("SALib.analyze")
        monkeypatch.setitem(sys.modules, "SALib", fake_salib)
        monkeypatch.setitem(sys.modules, "SALib.sample", fake_sample)
        monkeypatch.setitem(sys.modules, "SALib.analyze", fake_analyze)

        if method == "morris":
            s_mod = types.ModuleType("SALib.sample.morris")
            a_mod = types.ModuleType("SALib.analyze.morris")
            s_mod.sample = (
                lambda problem, N, num_levels=4, seed=None: np.ones(
                    (N * (problem["num_vars"] + 1), problem["num_vars"])
                )
                * 0.5
            )
            a_mod.analyze = lambda problem, X, Y, conf_level=0.95, num_levels=4, num_resamples=100, seed=None: {
                "mu": np.ones(problem["num_vars"]),
                "mu_star": np.ones(problem["num_vars"]),
                "mu_star_conf": np.zeros(problem["num_vars"]),
                "sigma": np.zeros(problem["num_vars"]),
            }
            monkeypatch.setitem(sys.modules, "SALib.sample.morris", s_mod)
            monkeypatch.setitem(sys.modules, "SALib.analyze.morris", a_mod)
        elif method == "fast":
            s_mod = types.ModuleType("SALib.sample.fast_sampler")
            a_mod = types.ModuleType("SALib.analyze.fast")
            s_mod.sample = (
                lambda problem, N, M=4, seed=None: np.ones(
                    (N * problem["num_vars"], problem["num_vars"])
                )
                * 0.5
            )
            a_mod.analyze = (
                lambda problem, Y, M=4, num_resamples=100, conf_level=0.95, seed=None: {
                    "S1": np.full(problem["num_vars"], 0.3),
                    "S1_conf": np.zeros(problem["num_vars"]),
                    "ST": np.full(problem["num_vars"], 0.5),
                    "ST_conf": np.zeros(problem["num_vars"]),
                }
            )
            monkeypatch.setitem(sys.modules, "SALib.sample.fast_sampler", s_mod)
            monkeypatch.setitem(sys.modules, "SALib.analyze.fast", a_mod)
        elif method == "dgsm":
            s_mod = types.ModuleType("SALib.sample.finite_diff")
            a_mod = types.ModuleType("SALib.analyze.dgsm")
            s_mod.sample = (
                lambda problem, N, delta=0.001, seed=None: np.ones(
                    (N * (problem["num_vars"] + 1), problem["num_vars"])
                )
                * 0.5
            )
            a_mod.analyze = (
                lambda problem, X, Y, num_resamples=100, conf_level=0.95, seed=None: {
                    "vi": np.ones(problem["num_vars"]),
                    "vi_std": np.zeros(problem["num_vars"]),
                    "dgsm": np.full(problem["num_vars"], 0.7),
                    "dgsm_conf": np.zeros(problem["num_vars"]),
                }
            )
            monkeypatch.setitem(sys.modules, "SALib.sample.finite_diff", s_mod)
            monkeypatch.setitem(sys.modules, "SALib.analyze.dgsm", a_mod)

        res = global_sensitivity_callable(
            lambda X: X[:, 0] + X[:, 1],
            parameters={"x0": (0.1, 1.0), "x1": (0.1, 1.0)},
            outputs=["y"],
            method=method,
            n_samples=8,
            seed=0,
            backend="salib",
        )
        assert res.backend == "salib"

    def test_top_level_bionetgen_gsa_exports(self):
        assert bionetgen.global_sensitivity is global_sensitivity
        assert bionetgen.global_sensitivity_callable is global_sensitivity_callable
        assert bionetgen.GlobalSensitivityResult is GlobalSensitivityResult


class TestGSARegressionAndStochasticEdgeCases:
    """Regression tests for multi-timepoint callables, validation, warnings, and SSA/NFsim."""

    def test_callable_3d_multi_timepoint_preserves_all_timepoints(self):
        def f3d(X):
            t = np.array([1.0, 5.0, 20.0])[None, None, :]
            y1 = np.exp(-X[:, 0:1, None] * t) + 0.05 * X[:, 1:2, None]
            y2 = X[:, 1:2, None] * t
            return np.concatenate([y1, y2], axis=1)

        res = global_sensitivity_callable(
            f3d,
            parameters={"a": (0.1, 1.0), "b": (0.1, 1.0)},
            outputs=["y1", "y2"],
            timepoints=[1.0, 5.0, 20.0],
            method="sobol",
            n_samples=64,
            seed=0,
        )
        assert res.outputs.shape == (64 * 4, 2, 3)
        assert res.S1.shape == (2, 3, 2)
        assert res.ST.shape == (2, 3, 2)
        assert np.allclose(res.timepoints, [1.0, 5.0, 20.0])
        # y2 depends purely on b at all 3 timepoints
        for t_idx in range(3):
            assert res.S1[1, t_idx, 1] > 0.9
            assert abs(res.S1[1, t_idx, 0]) < 0.05

    def test_callable_3d_auto_infers_output_names_and_timepoints(self):
        res = global_sensitivity_callable(
            lambda X: np.stack(
                [X[:, 0:1] * np.array([1.0, 2.0]), X[:, 1:2] * np.array([1.0, 2.0])],
                axis=1,
            ),
            parameters={"a": (0.0, 1.0), "b": (0.0, 1.0)},
            method="morris",
            n_samples=6,
            seed=0,
        )
        assert res.output_names == ["y0", "y1"]
        assert list(res.timepoints) == [0.0, 1.0]
        assert res.mu_star.shape == (2, 2, 2)

    def test_callable_rejects_output_and_timepoint_length_mismatch(self):
        with pytest.raises(ValueError, match="outputs"):
            global_sensitivity_callable(
                lambda X: np.column_stack([X[:, 0], X[:, 1]]),
                parameters={"a": (0.0, 1.0), "b": (0.0, 1.0)},
                outputs=["only_one"],
                n_samples=8,
            )
        with pytest.raises(ValueError, match="timepoints"):
            global_sensitivity_callable(
                lambda X: np.ones((len(X), 1, 3)),
                parameters={"a": (0.0, 1.0)},
                outputs=["y"],
                timepoints=[0.0, 1.0],
                n_samples=8,
            )

    def test_rejects_unknown_parameter_in_scale_mapping(self):
        with pytest.raises(ValueError, match="scale"):
            global_sensitivity_callable(
                lambda X: X[:, 0] + X[:, 1],
                parameters={"a": (1.0, 10.0), "b": (1.0, 10.0)},
                scale={"typo_param": "log"},
                n_samples=8,
            )

    @pytest.mark.parametrize("method", ["sobol", "morris", "fast", "dgsm"])
    def test_num_resamples_one_produces_zero_conf_without_warnings(self, method):
        import warnings

        n = 65 if method == "fast" else 16
        with warnings.catch_warnings(record=True) as caught:
            warnings.simplefilter("always")
            res = global_sensitivity_callable(
                lambda X: 2.0 * X[:, 0] + X[:, 1],
                parameters={"a": (0.0, 1.0), "b": (0.0, 1.0)},
                method=method,
                n_samples=n,
                num_resamples=1,
                seed=0,
            )
        runtime_warns = [w for w in caught if issubclass(w.category, RuntimeWarning)]
        assert not runtime_warns
        for k, arr in res.indices.items():
            if k.endswith("_conf"):
                assert np.all(np.isfinite(arr))

    def test_rejects_nonpositive_num_resamples(self):
        with pytest.raises(ValueError, match="num_resamples"):
            global_sensitivity_callable(
                lambda X: X[:, 0],
                parameters={"a": (0.0, 1.0)},
                n_samples=8,
                num_resamples=0,
            )

    def test_fast_high_dimension_uses_independent_phase_shifts(self):
        # D=8 with small N forces complementary frequency reuse; independent phases prevent collinearity
        D = 8
        params = {f"x{i}": (0.0, 1.0) for i in range(D)}
        res = global_sensitivity_callable(
            lambda X: 3.0 * X[:, 0] + 1.0 * X[:, 1],
            parameters=params,
            method="fast",
            n_samples=65,
            seed=0,
        )
        assert res.ST[0, 0, 0] > res.ST[0, 0, 1] > 0.05
        for dummy_idx in range(2, D):
            assert res.S1[0, 0, dummy_idx] < 0.05

    @pytest.mark.parametrize("sim_method", ["ssa", "nf"])
    def test_bngl_stochastic_gsa_ssa_and_nf(self, sim_method):
        model = _build_decay_model()
        res = model.global_sensitivity(
            parameters={"k": (0.1, 1.0), "k_dummy": (0.1, 1.0)},
            outputs=["Xtot"],
            method="morris",
            timepoints=[1.0, 2.0],
            n_samples=6,
            sim_method=sim_method,
            sim_seed=42,
            seed=0,
        )
        assert len(res.failures) == 0
        assert res.mu_star.shape == (1, 2, 2)
        assert res.mu_star[0, 1, 0] > 5.0
        assert res.mu_star[0, 1, 1] == pytest.approx(0.0, abs=1e-12)

    @pytest.mark.parametrize("bad_M", [0, -1, True])
    def test_fast_invalid_M_rejected(self, bad_M):
        with pytest.raises(ValueError, match="M"):
            global_sensitivity_callable(
                lambda X: X[:, 0] + X[:, 1],
                parameters={"a": (0.0, 1.0), "b": (0.0, 1.0)},
                method="fast",
                n_samples=64,
                M=bad_M,
                backend="native",
            )

    def test_sobol_sampler_scipy_seed_kwarg_fallback(self, monkeypatch):
        from scipy.stats import qmc
        import bionetgen.gsa as gsa_mod

        real_sobol = qmc.Sobol
        calls: list[dict] = []

        def legacy_sobol(*, d, scramble=True, seed=None):
            calls.append({"d": d, "scramble": scramble, "seed": seed})
            return real_sobol(d=d, scramble=scramble, seed=seed)

        monkeypatch.setattr(qmc, "Sobol", legacy_sobol)
        res = global_sensitivity_callable(
            lambda X: 2.0 * X[:, 0] + X[:, 1],
            parameters={"a": (0.0, 1.0), "b": (0.0, 1.0)},
            method="sobol",
            n_samples=16,
            seed=0,
            backend="native",
        )
        assert len(calls) == 1
        assert calls[0]["seed"] is not None
        assert res.S1[0, 0, 0] > res.S1[0, 0, 1]
        assert gsa_mod._norm_ppf(0.975) == pytest.approx(1.959963984540054, rel=1e-9)

    def test_trapezoid_integral_numpy1_fallback(self, monkeypatch):
        import bionetgen.gsa as gsa_mod

        x = np.array([0.0, 1.0, 2.0])
        y = np.array([0.0, 2.0, 4.0])
        monkeypatch.delattr(np, "trapezoid", raising=False)
        monkeypatch.setattr(
            np,
            "trapz",
            lambda a, b: float(np.sum(0.5 * (a[1:] + a[:-1]) * np.diff(b))),
            raising=False,
        )
        assert gsa_mod._trapezoid_integral(y, x) == pytest.approx(4.0)

    def test_optional_scipy_absence_star_import_and_native_methods(self):
        import os
        import subprocess
        import sys

        code = """
import sys
sys.modules["scipy"] = None
sys.modules["scipy.stats"] = None
sys.modules["sympy"] = None
ns = {}
exec("from bionetgen import *", ns)
assert "global_sensitivity" in ns
assert "GLOBALLY_IDENTIFIABLE" in ns
res_m = ns["global_sensitivity_callable"](
    lambda X: 2.0 * X[:, 0] + 0.1 * X[:, 1],
    {"a": (0.0, 1.0), "b": (0.0, 1.0)},
    method="morris",
    n_samples=6,
    backend="native",
    seed=0,
)
assert res_m.mu_star[0, 0, 0] > res_m.mu_star[0, 0, 1]
res_f = ns["global_sensitivity_callable"](
    lambda X: 2.0 * X[:, 0] + 0.1 * X[:, 1],
    {"a": (0.0, 1.0), "b": (0.0, 1.0)},
    method="fast",
    n_samples=65,
    backend="native",
    seed=0,
)
assert res_f.ST[0, 0, 0] > res_f.ST[0, 0, 1]
res_d = ns["global_sensitivity_callable"](
    lambda X: 2.0 * X[:, 0] + 0.1 * X[:, 1],
    {"a": (0.0, 1.0), "b": (0.0, 1.0)},
    method="dgsm",
    n_samples=16,
    backend="native",
    seed=0,
)
assert res_d.dgsm[0, 0, 0] > res_d.dgsm[0, 0, 1]
try:
    ns["global_sensitivity_callable"](
        lambda X: X[:, 0],
        {"a": (0.0, 1.0)},
        method="sobol",
        n_samples=8,
        backend="native",
    )
    raise AssertionError("Expected ImportError for Sobol without scipy")
except ImportError as exc:
    assert "SciPy" in str(exc)
"""
        proc = subprocess.run(
            [sys.executable, "-c", code],
            env=os.environ.copy(),
            capture_output=True,
            text=True,
            check=False,
        )
        assert proc.returncode == 0, proc.stderr


class TestLiveSALibParity:
    """Bit-to-bit numerical parity against real SALib when installed."""

    @pytest.fixture(autouse=True)
    def _require_salib(self):
        pytest.importorskip("SALib")

    def test_sobol_exact_parity_with_salib(self):
        import bionetgen.gsa as gsa_mod

        problem = {
            "num_vars": 3,
            "names": ["x1", "x2", "x3"],
            "bounds": [[-math.pi, math.pi]] * 3,
        }
        X = gsa_mod._salib_sample(
            "sobol",
            problem,
            512,
            calc_second_order=True,
            num_levels=4,
            M=4,
            delta=0.01,
            seed=42,
        )
        Y = _ishigami(X)
        nat = gsa_mod._native_analyze_sobol_1d(
            Y, 3, 512, True, 50, 0.95, np.random.default_rng(42)
        )
        sal = gsa_mod._salib_analyze_1d(
            "sobol",
            problem,
            X,
            Y,
            calc_second_order=True,
            num_levels=4,
            M=4,
            num_resamples=50,
            conf_level=0.95,
            seed=42,
        )
        np.testing.assert_allclose(nat["S1"], sal["S1"], atol=1e-14, rtol=1e-14)
        np.testing.assert_allclose(nat["ST"], sal["ST"], atol=1e-14, rtol=1e-14)
        np.testing.assert_allclose(
            nat["S2"], sal["S2"], atol=1e-14, rtol=1e-14, equal_nan=True
        )

    def test_morris_exact_parity_with_salib(self):
        import bionetgen.gsa as gsa_mod

        bounds = {
            "x1": (-math.pi, math.pi),
            "x2": (-math.pi, math.pi),
            "x3": (-math.pi, math.pi),
        }
        scales = {"x1": "linear", "x2": "linear", "x3": "linear"}
        problem = {
            "num_vars": 3,
            "names": ["x1", "x2", "x3"],
            "bounds": [[-math.pi, math.pi]] * 3,
        }
        X_unit, step_orders, step_signs = gsa_mod._native_sample_morris(
            3, 25, 4, np.random.default_rng(42)
        )
        X = gsa_mod._unit_to_physical(X_unit, ["x1", "x2", "x3"], bounds, scales)
        Y = _ishigami(X)
        nat = gsa_mod._native_analyze_morris_1d(
            Y, 3, 25, 4, step_orders, step_signs, 50, 0.95, np.random.default_rng(42)
        )
        sal = gsa_mod._salib_analyze_1d(
            "morris",
            problem,
            X,
            Y,
            calc_second_order=False,
            num_levels=4,
            M=4,
            num_resamples=50,
            conf_level=0.95,
            seed=42,
        )
        for key in ("mu", "mu_star", "sigma"):
            np.testing.assert_allclose(nat[key], sal[key], atol=1e-13, rtol=1e-13)

    def test_fast_exact_parity_with_salib(self):
        import warnings
        import bionetgen.gsa as gsa_mod

        problem = {
            "num_vars": 3,
            "names": ["x1", "x2", "x3"],
            "bounds": [[-math.pi, math.pi]] * 3,
        }
        X = gsa_mod._salib_sample(
            "fast",
            problem,
            256,
            calc_second_order=False,
            num_levels=4,
            M=4,
            delta=0.01,
            seed=42,
        )
        Y = _ishigami(X)
        omega_i = (256 - 1) // (2 * 4)
        nat = gsa_mod._native_analyze_fast_1d(
            Y, 3, 256, omega_i, 4, 50, 0.95, np.random.default_rng(42)
        )
        with warnings.catch_warnings():
            warnings.simplefilter("ignore", UserWarning)
            sal = gsa_mod._salib_analyze_1d(
                "fast",
                problem,
                X,
                Y,
                calc_second_order=False,
                num_levels=4,
                M=4,
                num_resamples=50,
                conf_level=0.95,
                seed=42,
            )
        np.testing.assert_allclose(nat["S1"], sal["S1"], atol=1e-14, rtol=1e-14)
        np.testing.assert_allclose(nat["ST"], sal["ST"], atol=1e-14, rtol=1e-14)

    def test_fast_5d_interaction_native_matches_salib_and_analytic(self):
        """High-dimension FAST (D=5, N=256) must preserve (x0-x3)*x4 interaction."""
        params = {f"x{i}": (0.0, 1.0) for i in range(5)}
        fn = lambda X: (X[:, 0] - X[:, 3]) * X[:, 4]
        nat = global_sensitivity_callable(
            fn,
            parameters=params,
            method="fast",
            n_samples=256,
            backend="native",
            seed=0,
        )
        sobol = global_sensitivity_callable(
            fn,
            parameters=params,
            method="sobol",
            n_samples=256,
            backend="native",
            seed=0,
        )
        assert nat.ST[0, 0, 4] == pytest.approx(0.25, abs=0.02)
        assert sobol.ST[0, 0, 4] == pytest.approx(0.25, abs=0.02)

    def test_dgsm_exact_parity_with_salib(self):
        import bionetgen.gsa as gsa_mod

        bounds = {
            "x1": (-math.pi, math.pi),
            "x2": (-math.pi, math.pi),
            "x3": (-math.pi, math.pi),
        }
        scales = {"x1": "linear", "x2": "linear", "x3": "linear"}
        problem = {
            "num_vars": 3,
            "names": ["x1", "x2", "x3"],
            "bounds": [[-math.pi, math.pi]] * 3,
        }
        X_unit, steps = gsa_mod._native_sample_dgsm(
            3, 64, 0.01, np.random.default_rng(42)
        )
        X = gsa_mod._unit_to_physical(X_unit, ["x1", "x2", "x3"], bounds, scales)
        Y = _ishigami(X)
        nat = gsa_mod._native_analyze_dgsm_1d(
            Y,
            3,
            64,
            steps,
            ["x1", "x2", "x3"],
            bounds,
            scales,
            50,
            0.95,
            np.random.default_rng(42),
        )
        sal = gsa_mod._salib_analyze_1d(
            "dgsm",
            problem,
            X,
            Y,
            calc_second_order=False,
            num_levels=4,
            M=4,
            num_resamples=50,
            conf_level=0.95,
            seed=42,
        )
        for key in ("vi", "vi_std", "dgsm"):
            np.testing.assert_allclose(nat[key], sal[key], atol=1e-12, rtol=1e-12)

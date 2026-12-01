"""Regression tests for the 2026-12-01 adversarial correctness audit (A-G).

Covers:
  A. Compartment dynamic volume preservation in ``semantic_equal()``.
  B. Portable file-backed TFUN serialization in BNGIR v0.2.
  C. JAX ODE float32 RK4 clock precision guard and autonomous boundary.
  D. CPU-batch SSA fractional fixed-species terminal state preservation.
  E. 1D/2D parameter-scan DataFrame column-collision protection.
  F. 1D/2D parameter-scan ``at_time()`` per-trajectory time-support bounds.
  G. Stochastic-consistency harness observable coverage verification.
"""

from __future__ import annotations

from argparse import Namespace
from contextlib import contextmanager
import math
import os
from pathlib import Path
import sys
from unittest.mock import patch

import numpy as np
import pytest

import bionetgen as bng
from bionetgen.model import BioNetGenModel, _cpp


@contextmanager
def chdir(path: Path):
    prev = os.getcwd()
    os.chdir(path)
    try:
        yield
    finally:
        os.chdir(prev)


def _section(name: str, contents: str) -> str:
    return f"begin {name}\n{contents}\nend {name}\n" if contents else ""


def _bngl(
    *,
    parameters: str = "k 1\nj 1",
    compartments: str = "",
    types: str = "A()",
    seeds: str = "A() 10",
    observables: str = "Molecules Aobs A()",
    functions: str = "",
    rules: str = "A() -> 0 k",
) -> str:
    blocks = [
        ("parameters", parameters),
        ("compartments", compartments),
        ("molecule types", types),
        ("seed species", seeds),
        ("observables", observables),
        ("functions", functions),
        ("reaction rules", rules),
    ]
    return (
        "begin model\n" + "".join(_section(*block) for block in blocks) + "end model\n"
    )


def _load_inline(**kw) -> BioNetGenModel:
    return BioNetGenModel(_cpp.parse_string(_bngl(**kw)))


# ---------------------------------------------------------------------------
# A. Exact equality preserves compartment volume dynamics
# ---------------------------------------------------------------------------


class TestSemanticEqualCompartmentDynamics:
    def test_static_vs_growing_compartment_is_not_certified_equal(self):
        synthesis = dict(seeds="@c:A() 0", rules="0 -> @c:A() k")
        static = _load_inline(compartments="c 3 1", **synthesis)
        growing = _load_inline(compartments="c 3 1+time", **synthesis)
        same_static = _load_inline(compartments="c 3 2/2", **synthesis)

        # Positive control: equivalent constant expressions.
        assert bng.semantic_equal(static, same_static) is True

        # Analytic check: A(t)=t vs A(t)=t + t^2/2.
        times = np.linspace(0.0, 1.0, 5)
        np.testing.assert_allclose(
            static.simulate(backend="native", t_end=1, n_steps=4).observables["Aobs"],
            times,
            rtol=2e-6,
        )
        np.testing.assert_allclose(
            growing.simulate(backend="native", t_end=1, n_steps=4).observables["Aobs"],
            times + times**2 / 2.0,
            rtol=2e-6,
        )

        # Different volume histories must be decided False (verified witness).
        assert bng.semantic_equal(static, growing) is False

    def test_renamed_compartment_dynamic_vs_static_never_returns_true(self):
        left = _load_inline(
            compartments="c1 3 1", seeds="@c1:A() 0", rules="0 -> @c1:A() k"
        )
        right = _load_inline(
            compartments="c2 3 1+time", seeds="@c2:A() 0", rules="0 -> @c2:A() k"
        )
        try:
            res = bng.semantic_equal(left, right)
        except bng.EqualityUndecided:
            res = "undecided"
        assert res is not True

    def test_indirect_time_dependent_parameter_volume(self):
        left = _load_inline(
            parameters="k 1\nV 1",
            compartments="c 3 V",
            seeds="@c:A() 0",
            rules="0 -> @c:A() k",
        )
        right = _load_inline(
            parameters="k 1\nV 1+time",
            compartments="c 3 V",
            seeds="@c:A() 0",
            rules="0 -> @c:A() k",
        )
        assert bng.semantic_equal(left, right) is False

    def test_non_rational_dynamic_volume_stays_undecided(self):
        left = _load_inline(
            compartments="c 3 1", seeds="@c:A() 0", rules="0 -> @c:A() k"
        )
        right = _load_inline(
            compartments="c 3 1+sin(time)", seeds="@c:A() 0", rules="0 -> @c:A() k"
        )
        with pytest.raises(bng.EqualityUndecided):
            bng.semantic_equal(left, right)

    def test_positive_controls_equivalent_volumes_rule_splits_and_renaming(self):
        # Equivalent renamed constant compartments
        c1_static = _load_inline(
            compartments="c1 3 1", seeds="@c1:A() 0", rules="0 -> @c1:A() k"
        )
        c2_static = _load_inline(
            compartments="c2 3 2/2", seeds="@c2:A() 0", rules="0 -> @c2:A() k"
        )
        assert bng.semantic_equal(c1_static, c2_static) is True

        # Equivalent algebraic dynamic volumes (same name and renamed)
        dyn_a = _load_inline(
            compartments="c1 3 1+time", seeds="@c1:A() 0", rules="0 -> @c1:A() k"
        )
        dyn_b = _load_inline(
            compartments="c2 3 time+1", seeds="@c2:A() 0", rules="0 -> @c2:A() k"
        )
        assert bng.semantic_equal(dyn_a, dyn_b) is True

        # Rate-preserving rule split under dynamic compartment volume
        dyn_split = _load_inline(
            compartments="c1 3 1+time",
            seeds="@c1:A() 0",
            rules="0 -> @c1:A() k/2\n0 -> @c1:A() k/2",
        )
        assert bng.semantic_equal(dyn_a, dyn_split) is True

        # Molecule renaming with compartment
        mol_renamed = _load_inline(
            compartments="c1 3 1",
            types="X()",
            seeds="@c1:X() 0",
            observables="Molecules Aobs X()",
            rules="0 -> @c1:X() k",
        )
        assert bng.semantic_equal(c1_static, mol_renamed) is True


# ---------------------------------------------------------------------------
# B. File-backed TFUN portability across BNGIR v0.2 interchange
# ---------------------------------------------------------------------------


class TestTfunBngirPortability:
    def test_linear_file_tfun_survives_directory_change_and_shadowing(
        self, tmp_path: Path
    ):
        source = tmp_path / "source"
        consumer = tmp_path / "consumer"
        source.mkdir()
        consumer.mkdir()
        (source / "forcing.dat").write_text("0 1\n1 3\n", encoding="utf-8")
        bngl_path = source / "decay.bngl"
        bngl_path.write_text(
            _bngl(
                functions='f() = tfun("forcing.dat", time, method=>"linear")',
                rules="A() -> 0 f()",
            ),
            encoding="utf-8",
        )
        expected = 10.0 * math.exp(-2.0)

        with chdir(consumer):
            original = bng.load(bngl_path)
            np.testing.assert_allclose(
                original.simulate(backend="native", t_end=1, n_steps=4).observables[
                    "Aobs"
                ][-1],
                expected,
                rtol=2e-6,
            )
            doc = bng.to_bngir(original)
            restored = bng.from_bngir(doc)
            # Idempotent v0.2 re-export
            assert bng.to_bngir(restored) == doc

            # Empty consumer directory (no forcing.dat)
            empty_val = restored.simulate(
                backend="native", t_end=1, n_steps=4
            ).observables["Aobs"][-1]
            np.testing.assert_allclose(empty_val, expected, rtol=2e-6)

            # Shadowing forcing.dat in consumer directory must not alter trajectory
            (consumer / "forcing.dat").write_text("0 3\n1 5\n", encoding="utf-8")
            shadowed_val = (
                bng.from_bngir(doc)
                .simulate(backend="native", t_end=1, n_steps=4)
                .observables["Aobs"][-1]
            )
            np.testing.assert_allclose(shadowed_val, expected, rtol=2e-6)

    def test_step_file_tfun_preserves_interpolation_method(self, tmp_path: Path):
        source = tmp_path / "source"
        consumer = tmp_path / "consumer"
        source.mkdir()
        consumer.mkdir()
        # Step function: rate=1 on [0, 0.5), rate=3 on [0.5, 1] -> integral = 0.5*1 + 0.5*3 = 2
        (source / "step.dat").write_text("0 1\n0.5 3\n1 3\n", encoding="utf-8")
        bngl_path = source / "step_decay.bngl"
        bngl_path.write_text(
            _bngl(
                functions='f() = tfun("step.dat", time, method=>"step")',
                rules="A() -> 0 f()",
            ),
            encoding="utf-8",
        )
        expected_mid = 10.0 * math.exp(-0.5)
        expected_end = 10.0 * math.exp(-2.0)

        with chdir(consumer):
            original = bng.load(bngl_path)
            doc = bng.to_bngir(original)
            # Shadow with unrelated file in consumer dir
            (consumer / "step.dat").write_text("0 5\n1 5\n", encoding="utf-8")
            restored = bng.from_bngir(doc)
            res = restored.simulate(backend="native", t_end=1, n_steps=4)
            np.testing.assert_allclose(
                res.observables["Aobs"][2], expected_mid, rtol=2e-6
            )
            np.testing.assert_allclose(
                res.observables["Aobs"][-1], expected_end, rtol=2e-6
            )

    def test_missing_source_tfun_fails_at_export_even_if_cwd_has_same_name(
        self, tmp_path: Path
    ):
        source = tmp_path / "source"
        consumer = tmp_path / "consumer"
        source.mkdir()
        consumer.mkdir()
        bngl_path = source / "missing.bngl"
        bngl_path.write_text(
            _bngl(
                functions='f() = tfun("forcing.dat", time, method=>"linear")',
                rules="A() -> 0 f()",
            ),
            encoding="utf-8",
        )
        (consumer / "forcing.dat").write_text("0 3\n1 5\n", encoding="utf-8")

        with chdir(consumer):
            model = bng.load(bngl_path)
            with pytest.raises(ValueError, match="forcing\\.dat"):
                bng.to_bngir(model)


# ---------------------------------------------------------------------------
# C. JAX ODE honors the reported clock precision
# ---------------------------------------------------------------------------


class TestJaxOdeClockPrecision:
    def test_non_autonomous_large_origin_rejected_in_float32_and_exact_in_x64(self):
        jax = pytest.importorskip("jax")
        from bionetgen.jax_ode import simulate_jax_ode

        offsets = np.linspace(0.0, 1.0, 5)

        def solve(origin: int):
            model = _load_inline(
                parameters=f"origin {origin}",
                seeds="A() 0",
                rules="0 -> A() (time-origin)",
            )
            return simulate_jax_ode(model, t_start=origin, t_end=origin + 1, n_steps=4)

        origin = 2**24
        with jax.enable_x64():
            res64 = solve(origin)
            np.testing.assert_array_equal(res64["time"], origin + offsets)
            np.testing.assert_allclose(
                res64["concentrations"][:, 0], offsets**2 / 2.0, rtol=1e-6
            )

        with jax.enable_x64(False):
            # Small-origin float32 positive control
            res0 = solve(0)
            np.testing.assert_array_equal(res0["time"], offsets)
            np.testing.assert_allclose(
                res0["concentrations"][:, 0], offsets**2 / 2.0, rtol=1e-6
            )

            # Grid + midpoint + endpoint collapse at 2**24
            with pytest.raises(ValueError, match="clock precision"):
                solve(origin)

            # Midpoint-only collapse at 2**21 (float32 ULP=0.25, dt=0.25, mid=0.125)
            with pytest.raises(ValueError, match="midpoint"):
                solve(2**21)

    def test_autonomous_model_allowed_at_large_origin_in_float32(self):
        jax = pytest.importorskip("jax")
        from bionetgen.jax_ode import simulate_jax_ode

        origin = 2**24
        offsets = np.linspace(0.0, 1.0, 5)
        model = _load_inline(parameters="k 1", seeds="A() 0", rules="0 -> A() k")
        with jax.enable_x64(False):
            res = simulate_jax_ode(model, t_start=origin, t_end=origin + 1, n_steps=4)
        np.testing.assert_array_equal(res["time"], origin + offsets)
        np.testing.assert_allclose(res["concentrations"][:, 0], offsets, rtol=1e-6)


# ---------------------------------------------------------------------------
# D. CPU-batch SSA preserves fractional fixed species terminal state
# ---------------------------------------------------------------------------


class TestCpuBatchSsaFinalSpecies:
    @pytest.mark.parametrize("threads", [1, 2])
    def test_fractional_fixed_species_consistent_with_observable(self, threads: int):
        model = _load_inline(seeds="$A() 0.5", rules="")
        direct = model.simulate(
            backend="native", method="ssa", t_end=1, n_steps=4, seed=13
        )
        np.testing.assert_array_equal(direct.concentrations, 0.5)

        out = model.simulate_batch_ssa(
            batch_size=65,
            t_end=1,
            n_steps=2,
            backend="cpu",
            base_seed=13,
            threads=threads,
        )
        np.testing.assert_array_equal(out["event_counts"], 0)
        np.testing.assert_array_equal(out["final_observables"], 0.5)
        np.testing.assert_array_equal(out["final_species"], 0.5)

    @pytest.mark.parametrize("threads", [1, 2])
    def test_fractional_fixed_species_reporter_with_active_reaction(self, threads: int):
        model = _load_inline(
            parameters="k 1",
            types="R()\nS()\nP()",
            seeds="$R() 0.5\nS() 10\nP() 0",
            observables="Molecules Robs R()\nMolecules Sobs S()\nMolecules Pobs P()",
            rules="S() -> P() k",
        )
        direct = model.simulate(
            backend="native", method="ssa", t_end=1.0, n_steps=2, seed=13
        )
        np.testing.assert_array_equal(direct.observables["Robs"], 0.5)
        np.testing.assert_array_equal(direct.concentrations[:, 0], 0.5)

        out = model.simulate_batch_ssa(
            batch_size=16,
            t_end=1.0,
            n_steps=2,
            backend="cpu",
            base_seed=13,
            threads=threads,
        )
        assert int(np.sum(out["event_counts"])) > 0
        np.testing.assert_array_equal(
            out["final_species"], out["final_observables"].astype(np.float64)
        )
        np.testing.assert_array_equal(out["final_species"][:, 0], 0.5)
        np.testing.assert_array_equal(
            out["final_species"][:, 1] + out["final_species"][:, 2], 10.0
        )

    def test_integral_fixed_species_preserves_int32_dtype(self):
        model = _load_inline(seeds="$A() 2", rules="")
        out = model.simulate_batch_ssa(
            batch_size=4, t_end=1, n_steps=2, backend="cpu", base_seed=13, threads=1
        )
        assert out["final_species"].dtype == np.int32
        np.testing.assert_array_equal(out["final_species"], 2)


# ---------------------------------------------------------------------------
# E & F. Scan DataFrame column collision and at_time coverage
# ---------------------------------------------------------------------------


class TestScanDataFrameAndTimeRange:
    def test_dataframe_rejects_axis_observable_collisions_1d_and_2d(self):
        pytest.importorskip("pandas")
        opts = dict(t_end=1, n_steps=2, backend="native")

        # Unambiguous control preserves exact column names and order.
        clean = _load_inline().parameter_scan(parameter="k", values=[1, 2], **opts)
        df = clean.to_dataframe()
        assert list(df.columns) == ["k", "time", "Aobs"]
        np.testing.assert_allclose(df["k"], [1, 1, 1, 2, 2, 2])

        # 1D collision with parameter k
        col_k = _load_inline(observables="Molecules k A()")
        scan1 = col_k.parameter_scan(parameter="k", values=[1, 2], **opts)
        with pytest.raises(ValueError, match="collision.*'k'"):
            scan1.to_dataframe()

        # 2D collision with axis 1 (k)
        scan2_ax1 = col_k.parameter_scan_2d(
            parameter1="k", values1=[1, 2], parameter2="j", values2=[1, 3], **opts
        )
        with pytest.raises(ValueError, match="collision.*'k'"):
            scan2_ax1.to_dataframe()

        # 2D collision with axis 2 (j)
        col_j = _load_inline(observables="Molecules j A()")
        scan2_ax2 = col_j.parameter_scan_2d(
            parameter1="k", values1=[1, 2], parameter2="j", values2=[1, 3], **opts
        )
        with pytest.raises(ValueError, match="collision.*'j'"):
            scan2_ax2.to_dataframe()

        # Collision with reserved time column via direct ScanResult construction
        from bionetgen.scan import ScanResult

        synthetic = ScanResult(
            parameter_name="time",
            parameter_values=clean.parameter_values,
            results=clean.results,
            simulation_kwargs=clean.simulation_kwargs,
        )
        with pytest.raises(ValueError, match="collision.*'time'"):
            synthetic.to_dataframe()

    def test_at_time_enforces_per_trajectory_time_support(self):
        model = _load_inline()
        opts = dict(t_end=1, n_steps=2, backend="native")
        scan1 = model.parameter_scan(parameter="k", values=[1, 2], **opts)
        scan2 = model.parameter_scan_2d(
            parameter1="k", values1=[1, 2], parameter2="j", values2=[2], **opts
        )

        # Exact endpoints and interior points retain interpolation behavior
        np.testing.assert_allclose(scan1.at_time(0.0, "Aobs"), [10.0, 10.0], rtol=2e-6)
        np.testing.assert_allclose(
            scan1.at_time(0.5, "Aobs"),
            10.0 * np.exp(-0.5 * np.array([1.0, 2.0])),
            rtol=2e-6,
        )
        np.testing.assert_allclose(
            scan1.at_time(1.0, "Aobs"),
            10.0 * np.exp(-1.0 * np.array([1.0, 2.0])),
            rtol=2e-6,
        )

        # Out-of-support queries return NaN in both 1D and 2D
        for query in (-1.0, 2.0):
            assert np.isnan(scan1.at_time(query, "Aobs")).all()
            assert np.isnan(scan2.at_time(query, "Aobs")).all()

        # Partial sample grid: only [0.25, 0.75] is supported when t_end=0.75
        partial = model.parameter_scan(
            parameter="k",
            values=[1, 2],
            t_end=0.75,
            n_steps=2,
            sample_times=[0.25, 0.75],
            backend="native",
        )
        assert partial.results[0].time[0] == pytest.approx(0.25)
        assert partial.results[0].time[-1] == pytest.approx(0.75)
        assert np.isnan(partial.at_time(0.0, "Aobs")).all()
        assert np.isnan(partial.at_time(1.0, "Aobs")).all()
        assert np.isfinite(partial.at_time(0.5, "Aobs")).all()

        # Early stopping: slow trajectory covers t=0.6, fast trajectory stops earlier
        early = model.parameter_scan(
            parameter="k",
            values=[0.1, 10.0],
            t_end=1.0,
            n_steps=20,
            stop_if="Aobs < 5",
            backend="native",
        )
        assert early.results[0].time[-1] == pytest.approx(1.0)
        assert early.results[1].time[-1] < 0.5
        vals = early.at_time(0.6, "Aobs")
        assert np.isfinite(vals[0])
        assert np.isnan(vals[1])


# ---------------------------------------------------------------------------
# G. Stochastic consistency harness requires full observable coverage
# ---------------------------------------------------------------------------


class TestStochasticConsistencyCoverage:
    def test_missing_means_or_stds_produce_error_and_distinguish_mapped_vs_compared(
        self, tmp_path: Path
    ):
        libsbml = pytest.importorskip("libsbml")
        repo_root = str(Path(__file__).resolve().parents[2])
        if repo_root not in sys.path:
            sys.path.insert(0, repo_root)
        from scripts.ci import check_stochastic_consistency as gate

        doc = libsbml.SBMLDocument(3, 2)
        sbml_model = doc.createModel()
        sbml_model.setId("constant_control")
        comp = sbml_model.createCompartment()
        comp.setId("cell")
        comp.setSize(1)
        comp.setSpatialDimensions(3)
        comp.setConstant(True)
        for name, amount in (("A", 10), ("B", 20)):
            species = sbml_model.createSpecies()
            species.setId(name)
            species.setCompartment("cell")
            species.setInitialAmount(amount)
            species.setHasOnlySubstanceUnits(True)
            species.setBoundaryCondition(False)
            species.setConstant(False)
        doc.checkConsistency()
        assert not any(
            doc.getError(i).getSeverity() >= libsbml.LIBSBML_SEV_ERROR
            for i in range(doc.getNumErrors())
        )

        path = tmp_path / "10001-sbml-l3v2.xml"
        path.write_text(libsbml.writeSBMLToString(doc), encoding="utf-8")
        path.with_name("10001-settings.txt").write_text(
            "start: 0\nduration: 1\nsteps: 2\nvariables: A, B\n"
            "absolute: 1e-8\nrelative: 1e-8\namount: A, B\nconcentration:\n",
            encoding="utf-8",
        )
        path.with_name("10001-results.csv").write_text(
            "time,A,B\n0,10,20\n0.5,10,20\n1,10,20\n", encoding="utf-8"
        )
        options = Namespace(
            backend="none",
            seed_base=13,
            batch_size=8,
            gpu_reaction_threshold=999,
            gpu_species_threshold=999,
            cpu_fallback=True,
            max_sim_steps=1_000,
            cpu_threads=1,
            k_sigma=4,
            deterministic_atol=1e-8,
            deterministic_rtol=1e-8,
            min_systematic_points=2,
            hard_z_limit=10,
        )
        case = {"category": "semantic", "id": "10001", "version": "l3v2", "path": path}

        # Full-coverage positive control
        baseline = gate._sweep_case(case, _cpp, options)
        assert baseline["status"] == "consistent"
        assert baseline["reference"]["variables_mapped"] == ["A", "B"]
        assert baseline["reference"]["variables_compared"] == ["A", "B"]
        assert baseline["comparison"]["points"] == 6

        obs_for = {
            var: baseline["comparison"]["variables"][var]["observable"]
            for var in ("A", "B")
        }
        real_cpu = gate._run_cpu_batch

        # 1. Remove one of two variables (means and stds)
        def drop_a(*args, **kwargs):
            res = real_cpu(*args, **kwargs)
            for key in ("observable_means", "observable_stds"):
                res[key] = {k: v for k, v in res[key].items() if k != obs_for["A"]}
            return res

        with patch.object(gate, "_run_cpu_batch", drop_a):
            one_missing = gate._sweep_case(case, _cpp, options)
        assert one_missing["status"] == "error"
        assert "A" in one_missing["reason"]
        assert one_missing["reference"]["variables_mapped"] == ["A", "B"]
        assert one_missing["reference"]["variables_compared"] == ["B"]
        assert one_missing["comparison"]["missing_mean_variables"] == ["A"]
        assert one_missing["comparison"]["missing_std_variables"] == ["A"]
        assert one_missing["comparison"]["points"] == 3

        # 2. Remove all variables
        def drop_all(*args, **kwargs):
            res = real_cpu(*args, **kwargs)
            res["observable_means"] = {}
            res["observable_stds"] = {}
            return res

        with patch.object(gate, "_run_cpu_batch", drop_all):
            all_missing = gate._sweep_case(case, _cpp, options)
        assert all_missing["status"] == "error"
        assert "A" in all_missing["reason"] and "B" in all_missing["reason"]
        assert all_missing["reference"]["variables_mapped"] == ["A", "B"]
        assert all_missing["reference"]["variables_compared"] == []
        assert all_missing["comparison"]["points"] == 0

        # 3. Remove only one standard-deviation column
        def drop_b_std(*args, **kwargs):
            res = real_cpu(*args, **kwargs)
            res["observable_stds"] = {
                k: v for k, v in res["observable_stds"].items() if k != obs_for["B"]
            }
            return res

        with patch.object(gate, "_run_cpu_batch", drop_b_std):
            std_missing = gate._sweep_case(case, _cpp, options)
        assert std_missing["status"] == "error"
        assert "B" in std_missing["reason"]
        assert std_missing["reference"]["variables_mapped"] == ["A", "B"]
        assert std_missing["reference"]["variables_compared"] == ["A"]
        assert std_missing["comparison"]["missing_mean_variables"] == []
        assert std_missing["comparison"]["missing_std_variables"] == ["B"]

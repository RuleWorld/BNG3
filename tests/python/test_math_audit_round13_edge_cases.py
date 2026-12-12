"""Regression tests for Round 13 math and numerical edge-case audit."""

from __future__ import annotations

import math
from types import SimpleNamespace

import pytest

from bionetgen.atomizer.modern.core import _expanded_species
from bionetgen.atomizer.utils.util import NumericStringParser
from bionetgen.bngsim_backend import (
    _validate_runtime_options,
    simulate_via_python_bngsim,
)


class TestBngsimBackendValidation:
    """Validate non-finite and out-of-range numeric options in bngsim_backend."""

    def test_nan_and_negative_check_product_scale_rejected(self):
        for bad in (float("nan"), float("inf"), float("-inf"), -1.0):
            with pytest.raises(RuntimeError, match="check_product_scale"):
                _validate_runtime_options(
                    method="ode",
                    n_species=2,
                    stop_if="",
                    sparse=False,
                    check_product_scale=bad,
                    steady_state=False,
                    steady_state_tol=1e-6,
                    sample_times=[],
                    max_sim_steps=0,
                    output_step_interval=0,
                    batch_size=0,
                )

    def test_sample_times_nonfinite_and_decreasing_rejected(self):
        for bad_times in ([0.0, float("nan"), 1.0], [0.0, float("inf")], [1.0, 0.5]):
            with pytest.raises(RuntimeError, match="sample_times"):
                _validate_runtime_options(
                    method="ode",
                    n_species=2,
                    stop_if="",
                    sparse=False,
                    check_product_scale=0.0,
                    steady_state=False,
                    steady_state_tol=1e-6,
                    sample_times=bad_times,
                    max_sim_steps=0,
                    output_step_interval=0,
                    batch_size=0,
                )

    def test_simulate_via_python_bngsim_rejects_bad_numeric_options(self, monkeypatch):
        class _DummySim:
            def __init__(self, *args, **kwargs):
                pass

            def run(self, **kwargs):
                raise AssertionError("sim.run should not be called with invalid inputs")

        dummy_bngsim = SimpleNamespace(
            Model=SimpleNamespace(from_net=lambda path: object()),
            Simulator=_DummySim,
        )
        dummy_cpp = SimpleNamespace(io=SimpleNamespace(write_net=lambda m, n, p: None))
        monkeypatch.setattr(
            "bionetgen.bngsim_backend._import_python_bngsim", lambda: dummy_bngsim
        )
        monkeypatch.setattr("bionetgen.bngsim_backend._cpp_module", lambda: dummy_cpp)

        dummy_model = SimpleNamespace(options={}, observables=[])
        dummy_net = SimpleNamespace(num_species=2)

        base_kwargs = dict(
            method="ode",
            t_start=0.0,
            t_end=10.0,
            n_steps=10,
            rtol=1e-6,
            atol=1e-8,
            seed=0,
            max_step=0.0,
            steady_state=False,
            steady_state_tol=1e-6,
            stop_if="",
            sample_times=[],
            max_sim_steps=0,
            output_step_interval=0,
            sparse=False,
            check_product_scale=0.0,
            batch_size=0,
        )

        invalid_overrides = [
            ({"t_start": float("nan")}, "time span"),
            ({"t_end": float("inf")}, "time span"),
            ({"t_start": 5.0, "t_end": 2.0}, "time span"),
            ({"n_steps": -1}, "n_steps"),
            ({"n_steps": float("nan")}, "n_steps"),
            ({"n_steps": float("inf")}, "n_steps"),
            ({"n_steps": 10.5}, "n_steps"),
            ({"n_steps": True}, "n_steps"),
            ({"rtol": 0.0}, "rtol"),
            ({"rtol": float("nan")}, "rtol"),
            ({"atol": -1e-8}, "atol"),
            ({"atol": float("inf")}, "atol"),
            ({"max_step": float("nan")}, "max_step"),
            ({"max_step": -1.0}, "max_step"),
            ({"max_step": float("inf")}, "max_step"),
            ({"method": "ssa", "batch_size": -1}, "batch_size"),
            ({"method": "ssa", "max_sim_steps": -1}, "max_sim_steps"),
            ({"method": "ssa", "output_step_interval": -1}, "output_step_interval"),
        ]
        for overrides, pattern in invalid_overrides:
            kwargs = {**base_kwargs, **overrides}
            with pytest.raises(RuntimeError, match=pattern):
                simulate_via_python_bngsim(dummy_model, dummy_net, **kwargs)

    def test_sample_times_generator_is_not_exhausted(self, monkeypatch):
        captured: dict[str, object] = {}

        class _RecordingSim:
            def __init__(self, *args, **kwargs):
                pass

            def run(self, **kwargs):
                captured.update(kwargs)
                return SimpleNamespace(
                    time=[0.0, 0.5, 1.0],
                    species=[[1.0, 0.0], [0.5, 0.5], [0.0, 1.0]],
                    observables=None,
                    observable_names=[],
                )

        dummy_bngsim = SimpleNamespace(
            Model=SimpleNamespace(from_net=lambda path: object()),
            Simulator=_RecordingSim,
        )
        dummy_cpp = SimpleNamespace(io=SimpleNamespace(write_net=lambda m, n, p: None))
        monkeypatch.setattr(
            "bionetgen.bngsim_backend._import_python_bngsim", lambda: dummy_bngsim
        )
        monkeypatch.setattr("bionetgen.bngsim_backend._cpp_module", lambda: dummy_cpp)

        dummy_model = SimpleNamespace(options={}, observables=[])
        dummy_net = SimpleNamespace(num_species=2)

        res = simulate_via_python_bngsim(
            dummy_model,
            dummy_net,
            method="ode",
            t_start=0.0,
            t_end=1.0,
            n_steps=2,
            rtol=1e-6,
            atol=1e-8,
            seed=0,
            max_step=0.0,
            steady_state=False,
            steady_state_tol=1e-6,
            stop_if="",
            sample_times=(t for t in (0.0, 0.5, 1.0)),  # type: ignore[arg-type]
            max_sim_steps=0,
            output_step_interval=0,
            sparse=False,
            check_product_scale=0.0,
            batch_size=0,
        )
        assert captured["sample_times"] == [0.0, 0.5, 1.0]
        assert list(res["time"]) == [0.0, 0.5, 1.0]


class TestAtomizerExpandedSpecies:
    """Validate stoichiometry bounds in atomizer.modern.core._expanded_species."""

    def test_zero_negative_nonfinite_and_huge_stoichiometry_return_none(self):
        assert _expanded_species([("A", 0.0)]) is None
        assert _expanded_species([("A", -1.0)]) is None
        assert _expanded_species([("A", float("nan"))]) is None
        assert _expanded_species([("A", float("inf"))]) is None
        assert _expanded_species([("A", 1.5)]) is None
        assert _expanded_species([("A", 1e12)]) is None

    def test_valid_positive_integer_stoichiometry_expands(self):
        assert _expanded_species([("A", 2.0), ("B", 1.0)]) == ["A", "A", "B"]


class TestNumericStringParserPython3:
    """Validate sgn and trunc builtins in atomizer.utils.util.NumericStringParser."""

    def test_sgn_trunc_and_round_handle_finite_and_nonfinite(self):
        nsp = NumericStringParser()
        sgn = nsp.fn["sgn"]
        trunc = nsp.fn["trunc"]
        rnd = nsp.fn["round"]

        assert sgn(5.0) == 1
        assert sgn(-3.0) == -1
        assert sgn(0.0) == 0
        assert math.isnan(sgn(float("nan")))

        assert trunc(3.7) == 3
        assert trunc(-3.7) == -3
        assert math.isnan(trunc(float("nan")))
        assert math.isinf(trunc(float("inf")))

        assert rnd(3.7) == 4
        assert rnd(-3.7) == -4
        assert math.isnan(rnd(float("nan")))
        assert math.isinf(rnd(float("inf")))
        assert math.isinf(rnd(float("-inf")))

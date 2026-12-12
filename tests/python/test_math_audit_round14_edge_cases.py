"""Regression tests for Round 14 math and numerical edge-case audit."""

from __future__ import annotations

import math
import pytest

from bionetgen.atomizer.modern import Atomizer
from bionetgen.core.exc import BNGSimError
from bionetgen.core.tools.bngsim_backend_helper import (
    BackendHelperJob,
    _as_int,
    _as_number,
    direct_job_from_backend_job,
)

_MINIMAL_SBML = """<?xml version="1.0" encoding="UTF-8"?>
<sbml xmlns="http://www.sbml.org/sbml/level3/version1/core" level="3" version="1">
  <model id="m">
    <listOfCompartments>
      <compartment id="c" spatialDimensions="3" size="1" constant="true"/>
    </listOfCompartments>
    <listOfSpecies>
      <species id="A" compartment="c" initialAmount="10" hasOnlySubstanceUnits="true"
               boundaryCondition="false" constant="false"/>
    </listOfSpecies>
    <listOfReactions>
      <reaction id="r1" reversible="false" fast="false">
        <listOfReactants>
          <speciesReference species="A" stoichiometry="1" constant="true"/>
        </listOfReactants>
        <kineticLaw>
          <math xmlns="http://www.w3.org/1998/Math/MathML">
            <apply><times/><cn>0.1</cn><ci>A</ci></apply>
          </math>
        </kineticLaw>
      </reaction>
    </listOfReactions>
  </model>
</sbml>
"""


class TestModernAtomizerTimeOptions:
    """Validate t_end and n_steps parsing in modern Atomizer."""

    def test_zero_t_end_is_preserved_not_overwritten(self):
        assert Atomizer._parse_t_end_option(0) == 0.0
        assert Atomizer._parse_t_end_option(0.0) == 0.0
        assert Atomizer._parse_t_end_option(None) == 10.0
        assert math.isinf(Atomizer._parse_t_end_option(math.inf))

    def test_zero_n_steps_is_preserved_not_overwritten(self):
        assert Atomizer._parse_n_steps_option(0) == 0
        assert Atomizer._parse_n_steps_option(0.0) == 0
        assert Atomizer._parse_n_steps_option(None) == 100
        assert Atomizer._parse_n_steps_option(25) == 25
        # Exact Python integers > 2**53 must not lose precision via float().
        assert Atomizer._parse_n_steps_option(10**20 + 1) == 10**20 + 1

    @pytest.mark.parametrize(
        "bad_t_end", [float("nan"), -1.0, -math.inf, True, "abc", 10**400]
    )
    def test_invalid_t_end_rejected(self, bad_t_end):
        with pytest.raises(ValueError, match="t_end"):
            Atomizer._parse_t_end_option(bad_t_end)
        res = Atomizer(t_end=bad_t_end).atomize(_MINIMAL_SBML)
        assert not res.success
        assert "t_end" in (res.error or "")

    @pytest.mark.parametrize(
        "bad_n_steps", [float("nan"), float("inf"), -math.inf, -1, 1.5, True, "abc"]
    )
    def test_invalid_n_steps_rejected(self, bad_n_steps):
        with pytest.raises(ValueError, match="n_steps"):
            Atomizer._parse_n_steps_option(bad_n_steps)
        res = Atomizer(n_steps=bad_n_steps).atomize(_MINIMAL_SBML)
        assert not res.success
        assert "n_steps" in (res.error or "")

    def test_atomize_with_t_end_zero_succeeds(self):
        res = Atomizer(t_end=0.0, n_steps=0).atomize(_MINIMAL_SBML)
        assert res.success
        assert res.bngl


class TestBngsimBackendHelperValidation:
    """Validate numeric and time-grid guards in bngsim_backend_helper."""

    def test_as_number_and_as_int_handle_nonfinite_and_bool(self):
        for bad in (float("nan"), float("inf"), float("-inf"), "nan", "inf", True):
            assert _as_number(bad, -1.0) == -1.0
            assert _as_int(bad, -1) == -1
        assert _as_number(10**400, -1.0) == -1.0
        assert _as_int(10**20 + 1, -1) == 10**20 + 1
        assert _as_int(1.5, -1) == -1
        assert _as_int(3.0, -1) == 3
        assert _as_number(0.0, -1.0) == 0.0

    def _make_job(self, opts: dict, method: str = "ode") -> BackendHelperJob:
        return BackendHelperJob(
            artifact_path="/tmp/model.net",
            artifact_format="net",
            method=method,
            simulation_options=opts,
            output_dir="/tmp",
            output_root="model",
            backend_flags={},
        )

    @pytest.mark.parametrize(
        "opts",
        [
            {"t_start": float("nan"), "t_end": 10.0},
            {"t_start": 0.0, "t_end": float("inf")},
            {"t_start": 10.0, "t_end": 5.0},
            {"t_start": True, "t_end": 10.0},
            {"n_points": 0},
            {"n_points": -5},
            {"n_points": float("nan")},
            {"n_points": 2.5},
            {"n_steps": -1},
            {"n_steps": float("inf")},
            {"n_steps": 1.25},
            {"sample_times": [1.0, float("nan"), 3.0]},
            {"sample_times": [1.0, float("inf")]},
            {"sample_times": [1.0, None, 3.0]},
            {"sample_times": "123"},
            {"sample_times": 42},
            {"t_start": 10**400, "t_end": 10.0},
        ],
    )
    def test_direct_job_rejects_invalid_numeric_options(self, opts):
        with pytest.raises(BNGSimError):
            direct_job_from_backend_job(self._make_job(opts))

    def test_direct_job_rejects_nf_shift_overflow(self):
        with pytest.raises(BNGSimError, match="shifted t_end"):
            direct_job_from_backend_job(
                self._make_job({"t_start": -1e308, "t_end": 1e308}, method="nf")
            )

    def test_direct_job_accepts_zero_span_and_zero_steps(self):
        direct = direct_job_from_backend_job(
            self._make_job({"t_start": 0.0, "t_end": 0.0, "n_steps": 0})
        )
        assert direct.t_span == (0.0, 0.0)
        assert direct.n_points == 1

"""Round 8 math & numerical edge-case regression tests."""

from __future__ import annotations

import math
from decimal import Decimal
from pathlib import Path
from types import SimpleNamespace

import pytest

from bionetgen.atomizer.modern.units import (
    decimal_conversion_factor,
    unit_conversion_factor,
)
from bionetgen.atomizer.utils.math_utils import comb, factorial
from bionetgen.core.tools.bngsim_parameter_scan import (
    ScanRequest,
    _as_truthy,
    _round_half_up,
    detect_inprocess_scan,
    scan_values,
)


class TestAtomizerUnitConversionFactor:
    def test_cancelling_extreme_exponents_do_not_overflow(self):
        # (10^200)^2 * (10^-200)^2 = 1.0, whereas naive pow(10, 200)^2 overflows float.
        terms = [
            {"scale": 200, "exponent": 2, "multiplier": 1.0},
            {"scale": -200, "exponent": 2, "multiplier": 1.0},
        ]
        assert unit_conversion_factor(terms) == pytest.approx(1.0)

    def test_extreme_negative_scale_with_negative_exponent(self):
        # (10^-400)^-1 * (10^-300)^1 = 10^100; naive 10^-400 underflows to 0.0 then 0^-1 fails.
        terms = [
            {"scale": -400, "exponent": -1, "multiplier": 1.0},
            {"scale": -300, "exponent": 1, "multiplier": 1.0},
        ]
        assert unit_conversion_factor(terms) == pytest.approx(1e100)

    def test_zero_multiplier_positive_vs_zero_exponent(self):
        assert (
            unit_conversion_factor([{"scale": 0, "exponent": 2, "multiplier": 0.0}])
            == 0.0
        )
        assert (
            unit_conversion_factor([{"scale": 0, "exponent": 0, "multiplier": 0.0}])
            == 1.0
        )

    def test_exact_multipliers_have_zero_ulp_drift(self):
        for multiplier in (5.0, 60.0, 86400.0, 6.02214076e23):
            assert (
                unit_conversion_factor(
                    [{"scale": 0, "exponent": 1, "multiplier": multiplier}]
                )
                == multiplier
            )

    def test_decimal_conversion_factor_preserves_60_digit_precision_for_reciprocals(
        self,
    ):
        factor = decimal_conversion_factor(
            [{"scale": 0, "exponent": -1, "multiplier": 3.0}]
        )
        assert factor is not None
        assert isinstance(factor, Decimal)
        # 1/3 at 60-digit precision must have at least 55 significant digits of '3'.
        digits = str(factor).replace("0.", "").rstrip("0")
        assert len(digits) >= 55
        assert digits.startswith("3" * 55)


class TestBngsimParameterScanEdgeCases:
    @staticmethod
    def _make_actions(scan_args: dict[str, str]):
        return [
            SimpleNamespace(type="generate_network", args={}),
            SimpleNamespace(type="parameter_scan", args=scan_args),
        ]

    @staticmethod
    def _base_args() -> dict[str, str]:
        return {
            "parameter": '"k"',
            "par_min": "1",
            "par_max": "10",
            "n_scan_pts": "5",
            "t_end": "10",
            "n_steps": "10",
        }

    def test_detect_inprocess_scan_declines_nonfinite_and_overflow_options(self):
        for key, bad_val in [
            ("par_min", "nan"),
            ("par_max", "inf"),
            ("n_scan_pts", "inf"),
            ("n_scan_pts", "2.5"),
            ("t_start", "nan"),
            ("t_end", "inf"),
            ("n_steps", "nan"),
            ("atol", "-1e-6"),
            ("rtol", "0"),
            ("log_scale", "nan"),
        ]:
            args = self._base_args()
            args[key] = bad_val
            assert detect_inprocess_scan(self._make_actions(args)) is None

    def test_detect_inprocess_scan_preserves_exact_64bit_integer_seed(self):
        args = self._base_args()
        args["seed"] = (
            "9007199254740993"  # 2**53 + 1, not exactly representable in float64
        )
        req = detect_inprocess_scan(self._make_actions(args))
        assert req is not None
        assert req.seed == 9007199254740993

    def test_as_truthy_rejects_nan_and_inf(self):
        with pytest.raises(ValueError):
            _as_truthy("nan")
        with pytest.raises(ValueError):
            _as_truthy("inf")

    def test_scan_values_constant_grid_has_zero_ulp_drift(self):
        for log_scale in (False, True):
            req = ScanRequest(
                action="parameter_scan",
                parameter="k",
                par_min=0.3,
                par_max=0.3,
                n_scan_pts=7,
                log_scale=log_scale,
                method="ode",
                t_start=0.0,
                t_end=1.0,
                n_steps=10,
                suffix=None,
                prefix=None,
                reset_conc=True,
                seed=None,
                atol=None,
                rtol=None,
                print_cdat=True,
                print_functions=False,
            )
            vals = scan_values(req)
            assert vals == [0.3] * 7

    def test_round_half_up_ieee754_edge_cases(self):
        below_half = math.nextafter(0.5, 0.0)
        assert _round_half_up(below_half) == 0
        assert _round_half_up(0.5) == 1
        large_odd = float(2**52 + 1)
        assert _round_half_up(large_odd) == 2**52 + 1


class TestAtomizerMathUtils:
    def test_comb_large_exact_does_not_overflow_float(self):
        assert comb(200, 2, exact=True) == 19900
        assert isinstance(comb(200, 2, exact=True), int)
        assert comb(200, 2, exact=False) == 19900.0
        assert isinstance(comb(200, 2, exact=False), float)

    def test_comb_out_of_range_k_returns_zero(self):
        assert comb(5, 6, exact=True) == 0
        assert comb(5, -1, exact=True) == 0
        assert comb(5, 6, exact=False) == 0.0

    def test_factorial_rejects_negative_and_nonintegral(self):
        assert factorial(0) == 1
        assert factorial(5) == 120
        with pytest.raises(ValueError):
            factorial(-1)
        with pytest.raises(ValueError):
            factorial(2.5)
        with pytest.raises(ValueError):
            factorial(math.nan)


class TestActionDispatchEdgeCases:
    @staticmethod
    def _execute_bngl(tmp_path: Path, bngl: str) -> None:
        from bionetgen import _bionetgen_cpp as cpp

        model_path = tmp_path / "model.bngl"
        model_path.write_text(bngl, encoding="utf-8")
        model = cpp.parse_file(str(model_path))
        cpp.execute(model, str(model_path))

    def test_parameter_scan_constant_log_range_has_no_ulp_drift(self, tmp_path: Path):
        bngl = """
begin model
begin parameters
  k 0.3
end parameters
begin molecule types
  A()
end molecule types
begin seed species
  A() 10
end seed species
begin observables
  Molecules Atot A()
end observables
begin reaction rules
  A() -> 0 k
end reaction rules
end model
generate_network({overwrite=>1})
parameter_scan({method=>"ode",parameter=>"k",par_min=>0.3,par_max=>0.3,n_scan_pts=>5,log_scale=>1,t_end=>1,n_steps=>2})
"""
        self._execute_bngl(tmp_path, bngl)
        scan_files = list(tmp_path.glob("*.scan"))
        assert scan_files
        rows = [
            line.split()
            for line in scan_files[0].read_text(encoding="utf-8").splitlines()
            if line.strip() and not line.strip().startswith("#")
        ]
        assert len(rows) == 5
        for row in rows:
            assert float(row[0]) == 0.3

    def test_linear_parameter_sensitivity_rejects_unresolvable_bump_and_bad_atol(
        self, tmp_path: Path
    ):
        tiny_bump_bngl = """
begin model
begin parameters
  k 1.0
end parameters
begin molecule types
  A()
end molecule types
begin seed species
  A() 10
end seed species
begin observables
  Molecules Atot A()
end observables
begin reaction rules
  A() -> 0 k
end reaction rules
end model
generate_network({overwrite=>1})
LinearParameterSensitivity({t_end=>1,n_steps=>2,init_equil=>0,re_equil=>0,bump=>1e-18})
"""
        with pytest.raises(RuntimeError, match="unresolvable perturbation"):
            self._execute_bngl(tmp_path, tiny_bump_bngl)

        bad_atol_bngl = tiny_bump_bngl.replace("bump=>1e-18", "bump=>5,atol=>-1")
        with pytest.raises(RuntimeError, match="finite positive atol and rtol"):
            self._execute_bngl(tmp_path, bad_atol_bngl)

    def test_bifurcate_constant_log_range_has_no_ulp_drift(self, tmp_path: Path):
        bngl = """
begin model
begin parameters
  k 0.3
end parameters
begin molecule types
  A()
end molecule types
begin seed species
  A() 10
end seed species
begin observables
  Molecules Atot A()
end observables
begin reaction rules
  A() -> 0 k
end reaction rules
end model
generate_network({overwrite=>1})
bifurcate({method=>"ode",parameter=>"k",par_min=>0.3,par_max=>0.3,n_scan_pts=>5,log_scale=>1,t_end=>1,n_steps=>2})
"""
        self._execute_bngl(tmp_path, bngl)
        scan_files = sorted(tmp_path.glob("*.scan"))
        assert scan_files
        for scan_file in scan_files:
            rows = [
                line.split()
                for line in scan_file.read_text(encoding="utf-8").splitlines()
                if line.strip() and not line.strip().startswith("#")
            ]
            assert len(rows) == 5
            for row in rows:
                assert float(row[0]) == 0.3

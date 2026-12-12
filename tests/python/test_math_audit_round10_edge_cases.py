"""Regression tests for round-10 math and numerical edge-case audit fixes."""

from __future__ import annotations

import xml.etree.ElementTree as ET
from fractions import Fraction

import pytest

import bionetgen
from bionetgen import bngir


class TestSbmlMultiRepeatedSiteMultiplicity:
    """SbmlMultiWriter must preserve non-partial repeated-site multiplicity and guard overflow."""

    def test_partial_and_full_repeated_sites_multiplicity(self, tmp_path) -> None:
        bngl = """
begin model
begin parameters
  k 0.1
end parameters
begin molecule types
  M(s~u~p,s~u~p,r~a~b,r~a~b)
end molecule types
begin seed species
  M(s~p,s~u,r~a,r~a) 5
  M(s~p,s~p,r~a,r~a) 7
end seed species
begin observables
  Molecules ObsMixed M(s~p,r~a,r~a)
end observables
begin reaction rules
  M(s~u) -> M(s~p) k
end reaction rules
end model
"""
        model_path = tmp_path / "mixed_repeated.bngl"
        model_path.write_text(bngl, encoding="utf-8")
        model = bionetgen.load(model_path)
        sbml_xml = model.sbml_multi()
        root = ET.fromstring(sbml_xml)

        # Find the assignmentRule for ObsMixed and collect numeric <cn> weights.
        weights: list[int] = []
        for elem in root.iter():
            if (
                elem.tag.endswith("assignmentRule")
                and elem.attrib.get("variable") == "ObsMixed"
            ):
                for cn in elem.iter():
                    if cn.tag.endswith("cn") and cn.text:
                        weights.append(int(cn.text.strip()))
        # For M(s~p, r~a, r~a) on M(s~u~p,s~u~p,r~a~b,r~a~b):
        #   j=1 (at least 1 s~p, 2 r~a): weight = 2! (from r~a, r~a) * 1! * C(0,0) = 2
        #   j=2 (at least 2 s~p, 2 r~a): weight = 2! (from r~a, r~a) * 1! * C(1,0) = 2
        # Total for 5*M(1 s~p) + 7*M(2 s~p) = 2*(5+7) + 2*(7) = 24 + 14 = 38.
        assert weights == [2, 2]

        # Cross-check against native BNG3 network observable at t=0.
        sim = model.simulate(method="ode", t_end=0.0, n_steps=1)
        assert float(sim.observables["ObsMixed"][0]) == pytest.approx(38.0)

    def test_factorial_overflow_fails_closed(self, tmp_path) -> None:
        # 21 identical sites on one molecule: 21! overflows 64-bit size_t.
        sites = ",".join(["s~u~p"] * 21)
        pattern = ",".join(["s~p"] * 21)
        bngl = f"""
begin model
begin molecule types
  M({sites})
end molecule types
begin seed species
  M({pattern}) 1
end seed species
begin observables
  Molecules BigObs M({pattern})
end observables
end model
"""
        model_path = tmp_path / "overflow_sites.bngl"
        model_path.write_text(bngl, encoding="utf-8")
        model = bionetgen.load(model_path)
        with pytest.raises((ValueError, RuntimeError), match="overflowed"):
            model.sbml_multi()


class TestBngirTfunAndUnitEdgeCases:
    """bngir exact TFUN rate counterexamples and exact unit parser edge cases."""

    def test_tfun_rate_counterexample_detects_midpoint_disagreement(self) -> None:
        # 2 * linear([0, 2], [1, 3]) agrees with 1 * step([0, 2], [2, 6]) at knots 0 and 2,
        # but disagrees at midpoint t=1 (4 vs 2).
        left_rate = (
            "tfun",
            (
                ("time", "time"),
                "linear",
                ((Fraction(0), Fraction(1)), (Fraction(2), Fraction(3))),
            ),
            Fraction(2),
        )
        right_rate = (
            "tfun",
            (
                ("time", "time"),
                "step",
                ((Fraction(0), Fraction(2)), (Fraction(2), Fraction(6))),
            ),
            Fraction(1),
        )
        ce = bngir._tfun_rate_counterexample(left_rate, right_rate)
        assert ce is not None
        assert ce["counter"] == "time"
        assert Fraction(ce["point"]) == Fraction(1)
        assert Fraction(ce["left"]) == Fraction(4)
        assert Fraction(ce["right"]) == Fraction(2)

    def test_tfun_rate_counterexample_reports_actual_counter_name(self) -> None:
        left_rate = (
            "tfun",
            (
                ("obs", "ObsA"),
                "linear",
                ((Fraction(0), Fraction(1)), (Fraction(2), Fraction(3))),
            ),
            Fraction(2),
        )
        right_rate = ("poly_exp", ((0, Fraction(2)),))
        ce = bngir._tfun_rate_counterexample(left_rate, right_rate)
        assert ce is not None
        assert ce["counter"] == "ObsA"

    def test_tfun_counterexample_detects_straddling_zero_nonneg_midpoint(self) -> None:
        # Interval [-3, 1] straddles 0 on nonneg domain [0, inf):
        # 2 * linear([-3, 1], [0, 2]) agrees with 1 * step([-3, 1], [3, 4]) at t=0, 1, 2,
        # but disagrees on (0, 1) at t = 1/2 (7/2 vs 3).
        left_rate = (
            "tfun",
            (
                ("time", "time"),
                "linear",
                ((Fraction(-3), Fraction(0)), (Fraction(1), Fraction(2))),
            ),
            Fraction(2),
        )
        right_rate = (
            "tfun",
            (
                ("time", "time"),
                "step",
                ((Fraction(-3), Fraction(3)), (Fraction(1), Fraction(4))),
            ),
            Fraction(1),
        )
        ce = bngir._tfun_rate_counterexample(left_rate, right_rate)
        assert ce is not None
        assert ce["counter"] == "time"
        assert Fraction(ce["point"]) == Fraction(1, 2)
        assert Fraction(ce["left"]) == Fraction(7, 2)
        assert Fraction(ce["right"]) == Fraction(3)

        # Same bug in _tfun_counterexample (equal scale factors)
        ce_same = bngir._tfun_counterexample(
            (
                ("time", "time"),
                "linear",
                ((Fraction(-3), Fraction(0)), (Fraction(1), Fraction(4))),
            ),
            (
                ("time", "time"),
                "step",
                ((Fraction(-3), Fraction(3)), (Fraction(1), Fraction(4))),
            ),
        )
        assert ce_same is not None
        assert Fraction(ce_same["point"]) == Fraction(1, 2)
        assert Fraction(ce_same["left"]) == Fraction(7, 2)
        assert Fraction(ce_same["right"]) == Fraction(3)

    @pytest.mark.parametrize(
        "expr",
        [
            "True",
            "False",
            "second^True",
            "second^100000000",
            "1e500*second",
            "((2*second)^64)^64",
            "((second)^64)^5",
        ],
    )
    def test_parse_exact_unit_rejects_bool_nonfinite_and_huge_exponent(
        self, expr: str
    ) -> None:
        with pytest.raises(bngir.EqualityUndecided):
            bngir._parse_exact_unit(expr, bngir._BUILTIN_EXACT_UNITS)

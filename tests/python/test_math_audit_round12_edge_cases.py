"""Regression tests for Round 12 math audit edge-case fixes."""

from __future__ import annotations

import math
import re

import numpy as np
import pytest

import bionetgen
from bionetgen.display import (
    _axis_fraction,
    _axis_tick,
    _heatmap_svg,
    _line_chart_svg,
    _normalize_axis_bounds,
)


def test_display_normalize_axis_bounds_preserves_small_and_tight_ranges() -> None:
    """Small nanomolar and tight-oscillation ranges must not be collapsed by np.isclose."""
    lo, hi = _normalize_axis_bounds(1e-10, 2e-10)
    assert lo == 1e-10
    assert hi == 2e-10

    lo2, hi2 = _normalize_axis_bounds(100.0, 100.0005)
    assert lo2 == 100.0
    assert hi2 == 100.0005


def test_display_constant_large_value_does_not_divide_by_zero() -> None:
    """Constant series at 1e16 (where 1e16 + 1.0 == 1e16) must render valid SVG."""
    svg = _line_chart_svg(
        [1e16, 1e16],
        [[1e16, 1e16]],
        ["X"],
        title="LargeConst",
        x_label="t",
        y_label="y",
    )
    assert "<svg" in svg
    assert "nan" not in svg.lower()
    assert "inf" not in svg.lower()

    hsvg = _heatmap_svg(
        [[1e16, 1e16], [1e16, 1e16]],
        [1e16, 1e16],
        [1e16, 1e16],
        title="LargeHeat",
        x_label="x",
        y_label="y",
    )
    assert "<svg" in hsvg
    assert "nan" not in hsvg.lower()
    assert "inf" not in hsvg.lower()


def test_display_extreme_span_avoids_inf_and_nan() -> None:
    """Spans where hi - lo overflows float64 must still map to finite SVG coordinates."""
    lo, hi = -1e308, 1e308
    assert not math.isfinite(hi - lo)
    assert math.isclose(_axis_fraction(0.0, lo, hi), 0.5, rel_tol=1e-12)
    assert math.isclose(_axis_tick(lo, hi, 0.5), 0.0, abs_tol=1e-12)

    svg = _line_chart_svg(
        [lo, 0.0, hi],
        [[lo, 0.0, hi]],
        ["X"],
        title="Extreme",
        x_label="t",
        y_label="y",
    )
    assert "<svg" in svg
    assert "nan" not in svg.lower()
    assert "inf" not in svg.lower()

    hsvg = _heatmap_svg(
        [[lo, 0.0], [0.0, hi]],
        [lo, hi],
        [lo, hi],
        title="ExtremeHeat",
        x_label="x",
        y_label="y",
    )
    assert "<svg" in hsvg
    assert "nan" not in hsvg.lower()
    assert "inf" not in hsvg.lower()


def test_display_small_magnitude_line_chart_uses_full_plot_height() -> None:
    """Nanomolar trajectories (1e-10..2e-10) must span the full y-axis, not squash to 0."""
    svg = _line_chart_svg(
        [0.0, 1.0],
        [[1e-10, 2e-10]],
        ["nM"],
        title="Nanomolar",
        x_label="t",
        y_label="conc",
    )
    match = re.search(r'points="([^"]+)"', svg)
    assert match is not None
    pts = [tuple(map(float, pair.split(","))) for pair in match.group(1).split()]
    assert len(pts) == 2
    y0, y1 = pts[0][1], pts[1][1]
    assert abs(y0 - y1) > 200.0


@pytest.mark.parametrize("n_steps", [10000, 20000])
def test_nfsim_uniform_grid_no_ulp_stalling_or_drift(tmp_path, n_steps) -> None:
    """Sub-ULP steps must stay near the intended sampling phase."""
    bngl_path = tmp_path / "ulp_grid.bngl"
    bngl_path.write_text("""
begin model
begin parameters
    k 0.0
end parameters
begin molecule types
    A()
end molecule types
begin seed species
    A() 5
end seed species
begin observables
    Molecules A_tot A()
end observables
begin reaction rules
    A() -> 0 k
end reaction rules
end model
""")
    model = bionetgen.load(bngl_path)
    t_start = 1e8
    t_end = 1e8 + 1e-4
    # The two grids step by about 2/3 and 1/3 of a representable spacing.
    res = model.simulate(
        method="nfcore", t_start=t_start, t_end=t_end, n_steps=n_steps, seed=1
    )
    times = np.asarray(res.time, dtype=float)
    assert len(times) == n_steps + 1
    assert times[0] == t_start
    assert times[-1] == t_end
    assert np.all(np.diff(times) >= 0.0)
    # Interior midpoint must advance near the true midpoint rather than stalling at t_start.
    mid = times[n_steps // 2]
    expected_mid = t_start + 0.5 * (t_end - t_start)
    assert math.isclose(mid, expected_mid, rel_tol=0.0, abs_tol=1e-6)


def test_nfsim_seed_amount_nextafter_half_rounds_to_zero(tmp_path) -> None:
    """Seed amount strictly below 0.5 (nextafter(0.5, 0)) must round to 0, not 1."""
    below_half = repr(math.nextafter(0.5, 0.0))
    bngl_path = tmp_path / "seed_round.bngl"
    bngl_path.write_text(f"""
begin model
begin parameters
    a_below {below_half}
    a_half 0.5
end parameters
begin molecule types
    A()
    B()
end molecule types
begin seed species
    A() a_below
    B() a_half
end seed species
begin observables
    Molecules A_tot A()
    Molecules B_tot B()
end observables
begin reaction rules
    A() -> B() 0.0
end reaction rules
end model
""")
    model = bionetgen.load(bngl_path)
    res = model.simulate(method="nf", t_end=1.0, n_steps=1, seed=1)
    assert res.observables["A_tot"][0] == 0.0
    assert res.observables["B_tot"][0] == 1.0


def test_sbml2bngl_find_all_symbols_respects_word_boundaries() -> None:
    """Keyword/function rewrites must not corrupt floor(), band(), shift(), mass, or fast."""
    import libsbml

    from bionetgen.atomizer.sbml2bngl import SBML2BNGL

    doc = libsbml.SBMLDocument(3, 1)
    sbml_model = doc.createModel()
    converter = SBML2BNGL(sbml_model)

    ast_or_floor = libsbml.parseL3Formula("or(a, b) + floor(x)")
    form1, rep1 = converter.find_all_symbols(ast_or_floor, "R1")
    assert "sympyOr(" in form1
    assert "floor(" in form1
    assert "flosympyOr" not in form1
    assert rep1.get("or") == "sympyOr"

    ast_substrings = libsbml.parseL3Formula(
        "piecewise(1, and(gt(mass, fast), not(caspase)), 0) + band(x) + shift(y)"
    )
    form2, _ = converter.find_all_symbols(ast_substrings, "R2")
    assert "mass" in form2
    assert "fast" in form2
    assert "caspase" in form2
    assert "band(" in form2
    assert "shift(" in form2
    assert "sympyPiece(" in form2
    assert "sympyAnd(" in form2
    assert "sympyGT(" in form2
    assert "sympyNot(" in form2

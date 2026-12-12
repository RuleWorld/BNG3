"""Regression tests for round-11 math and edge-case audit fixes."""

from __future__ import annotations

import math

import pytest

import bionetgen
from bionetgen.atomizer.bngModel import Function as AtomizerFunction
from bionetgen.atomizer.writer.bnglWriter import bnglFunction


def _eval_bngl_expr(expr: str, tmp_path) -> float:
    """Evaluate a scalar BNGL expression via the native BNG3 engine."""
    bngl = f"""
begin model
begin parameters
  val {expr}
end parameters
begin molecule types
  A()
end molecule types
begin seed species
  A() 1
end seed species
begin observables
  Molecules A_tot A()
end observables
begin functions
  f_out() = val
end functions
begin reaction rules
  A() -> A() 0
end reaction rules
end model
"""
    model_path = tmp_path / "expr.bngl"
    model_path.write_text(bngl, encoding="utf-8")
    model = bionetgen.load(model_path)
    return float(model.get_parameter("val").value)


def test_bngl_writer_root_precedence_and_evaluation(tmp_path) -> None:
    """root(n, x) must parenthesize (1/(n)) so ^ does not bind tighter than /."""
    fn_sqrt = bnglFunction("root(2, 9)", "f()", [])
    expr_sqrt = fn_sqrt.split("=", 1)[1].strip()
    assert math.isclose(
        _eval_bngl_expr(expr_sqrt, tmp_path), 3.0, rel_tol=1e-12, abs_tol=1e-12
    )

    fn_cbrt = bnglFunction("root(3, 27)", "f()", [])
    expr_cbrt = fn_cbrt.split("=", 1)[1].strip()
    assert math.isclose(
        _eval_bngl_expr(expr_cbrt, tmp_path), 3.0, rel_tol=1e-12, abs_tol=1e-12
    )


@pytest.mark.parametrize(
    ("expr_in", "expected"),
    [
        ("ceil(2.0)", 2.0),
        ("ceil(2.1)", 3.0),
        ("ceil(-2.0)", -2.0),
        ("ceil(-2.1)", -2.0),
        ("ceil(0.0)", 0.0),
        ("floor(2.0)", 2.0),
        ("floor(2.9)", 2.0),
        ("floor(-2.0)", -2.0),
        ("floor(-2.1)", -3.0),
    ],
)
def test_bngl_writer_ceil_and_floor_exact_values(
    expr_in: str, expected: float, tmp_path
) -> None:
    """ceil() must not add +1 to exact integers and floor() must match math.floor."""
    fn_str = bnglFunction(expr_in, "f()", [])
    expr = fn_str.split("=", 1)[1].strip()
    assert _eval_bngl_expr(expr, tmp_path) == expected


@pytest.mark.parametrize(
    ("expr_in", "expected"),
    [
        ("root(2, 9)", 3.0),
        ("root(3, 27)", 3.0),
        ("ceil(2.0)", 2.0),
        ("ceil(2.1)", 3.0),
        ("ceil(-2.0)", -2.0),
        ("floor(2.9)", 2.0),
        ("floor(-2.1)", -3.0),
    ],
)
def test_bng_model_adjust_func_def_root_ceil_floor(
    expr_in: str, expected: float, tmp_path
) -> None:
    """bngModel.Function.adjust_func_def must preserve root/ceil/floor semantics."""
    expr = AtomizerFunction().adjust_func_def(expr_in)
    assert math.isclose(
        _eval_bngl_expr(expr, tmp_path), expected, rel_tol=1e-12, abs_tol=1e-12
    )


def test_latex_writer_scaled_compound_rate_parenthesization(tmp_path) -> None:
    """LatexWriter must parenthesize compound rates when scaled by symmetry factor != 1."""
    bngl = """
begin model
begin parameters
  k1 0.1
  k2 0.3
end parameters
begin molecule types
  A()
  B()
end molecule types
begin seed species
  A() 10
  B() 0
end seed species
begin observables
  Molecules A_obs A()
  Molecules B_obs B()
end observables
begin reaction rules
  R1: A() + A() -> B()  k1 + A_obs
end reaction rules
end model
"""
    src_path = tmp_path / "orig.bngl"
    src_path.write_text(bngl, encoding="utf-8")
    model = bionetgen.load(src_path)
    model.generate_network()

    tex_path = tmp_path / "orig.tex"
    model.write_latex(str(tex_path))
    tex = tex_path.read_text(encoding="utf-8")
    assert r"0.5 \cdot \text{(k1 + A\_obs())}" in tex

import pytest

pytest.importorskip("bionetgen._bionetgen_cpp")
pytest.importorskip("sympy")

from bionetgen.modelapi.sympy_odes import SympyOdes, export_sympy_odes


def test_export_sympy_odes_uses_modern_cpp_writer(tmp_path):
    bngl = tmp_path / "sympy_decay.bngl"
    bngl.write_text("""
begin model
begin parameters
    k 0.1
end parameters
begin molecule types
    X()
end molecule types
begin seed species
    X() 10
end seed species
begin observables
    Molecules Xtot X()
end observables
begin reaction rules
    X() -> 0 k
end reaction rules
end model
""")
    output_dir = tmp_path / "mex"

    result = export_sympy_odes(
        str(bngl), out_dir=str(output_dir), mex_suffix="sym", keep_files=True
    )

    assert isinstance(result, SympyOdes)
    assert result.source_path == str(output_dir / "sympy_decay_sym_mex.c")
    assert len(result.species) == 1
    assert len(result.params) == 1
    assert len(result.odes) == 1
    assert str(result.odes[0]) == "-p0*s0"


def test_ternary_inside_multi_arg_function_preserves_trailing_args():
    import sympy
    from bionetgen.modelapi.sympy_odes import (
        _math_local_dict,
        _normalize_expr,
        _safe_parse_mex_expr,
    )

    x, y, t = sympy.symbols("x y t")
    local = {"x": x, "y": y, **_math_local_dict(t)}

    expr_pow = _safe_parse_mex_expr(_normalize_expr("pow(x > 0 ? x : 1, 2)"), local)
    assert float(expr_pow.subs({x: 3})) == pytest.approx(9.0)
    assert float(expr_pow.subs({x: -2})) == pytest.approx(1.0)

    expr_max = _safe_parse_mex_expr(
        _normalize_expr("fmax(x > 0 ? x : 0, y > 0 ? y : 0)"), local
    )
    assert float(expr_max.subs({x: -5, y: 4})) == pytest.approx(4.0)
    assert float(expr_max.subs({x: 7, y: -1})) == pytest.approx(7.0)
    assert float(expr_max.subs({x: -2, y: -3})) == pytest.approx(0.0)


def test_boolean_comparison_with_one_and_zero():
    import sympy
    from bionetgen.modelapi.sympy_odes import (
        _math_local_dict,
        _normalize_expr,
        _safe_parse_mex_expr,
    )

    x, y, t = sympy.symbols("x y t")
    local = {"x": x, "y": y, **_math_local_dict(t)}

    expr_eq1 = _safe_parse_mex_expr(_normalize_expr("((x < y) == 1) ? 10 : 20"), local)
    assert float(expr_eq1.subs({x: 1, y: 5})) == pytest.approx(10.0)
    assert float(expr_eq1.subs({x: 5, y: 1})) == pytest.approx(20.0)

    expr_ne1 = _safe_parse_mex_expr(_normalize_expr("((x < y) != 1) ? 10 : 20"), local)
    assert float(expr_ne1.subs({x: 1, y: 5})) == pytest.approx(20.0)
    assert float(expr_ne1.subs({x: 5, y: 1})) == pytest.approx(10.0)


def test_unary_c_logical_not_and_numeric_symbol_conditions():
    import sympy
    from bionetgen.modelapi.sympy_odes import (
        _math_local_dict,
        _normalize_expr,
        _safe_parse_mex_expr,
    )

    x, y, t = sympy.symbols("x y t")
    local = {"x": x, "y": y, **_math_local_dict(t)}

    expr_not = _safe_parse_mex_expr(_normalize_expr("(!(x < y)) ? 10 : 20"), local)
    assert float(expr_not.subs({x: 1, y: 5})) == pytest.approx(20.0)
    assert float(expr_not.subs({x: 5, y: 1})) == pytest.approx(10.0)

    expr_not_eq0 = _safe_parse_mex_expr(
        _normalize_expr("((!(x < y)) == 0) ? 10 : 20"), local
    )
    assert float(expr_not_eq0.subs({x: 1, y: 5})) == pytest.approx(10.0)
    assert float(expr_not_eq0.subs({x: 5, y: 1})) == pytest.approx(20.0)

    expr_not_and = _safe_parse_mex_expr(_normalize_expr("(!x && y) ? 10 : 20"), local)
    assert float(expr_not_and.subs({x: 0, y: 3})) == pytest.approx(10.0)
    assert float(expr_not_and.subs({x: 2, y: 3})) == pytest.approx(20.0)
    assert float(expr_not_and.subs({x: 0, y: 0})) == pytest.approx(20.0)

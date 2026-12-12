"""Regression tests for Round 6 mathematical and numerical edge-case audit."""

from __future__ import annotations

import math
from pathlib import Path

import pytest

import bionetgen
from bionetgen import _bionetgen_cpp as cpp


def _eval_model_param(bngl: str, param_name: str = "out") -> float:
    model = cpp.parse_string(bngl)
    return float(model.get_parameter(param_name).value)


def test_expression_tfun_exact_knot_and_extreme_spans() -> None:
    """Expression.cpp interpolateTable must not overflow or produce 0*inf=NaN."""
    # Exact left knot with extreme opposite y values: ys[1] - ys[0] overflows to +inf,
    # so 0.0 * (+inf) previously produced NaN instead of -1e308.
    bngl_knot = """\
begin model
begin parameters
  x0 -1.0
  out tfun([-1.0, 1.0], [-1e308, 1e308], x0)
end parameters
begin molecule types
  A()
end molecule types
begin seed species
  A() 1
end seed species
begin reaction rules
  A() -> 0 1
end reaction rules
end model
"""
    val_knot = _eval_model_param(bngl_knot)
    assert math.isfinite(val_knot)
    assert val_knot == pytest.approx(-1e308, rel=1e-12)

    # Midpoint with extreme y span: ys[0] + 0.5 * (ys[1] - ys[0]) overflowed to +inf.
    bngl_mid_y = """\
begin model
begin parameters
  x0 0.0
  out tfun([-1.0, 1.0], [-1e308, 1e308], x0)
end parameters
begin molecule types
  A()
end molecule types
begin seed species
  A() 1
end seed species
begin reaction rules
  A() -> 0 1
end reaction rules
end model
"""
    val_mid_y = _eval_model_param(bngl_mid_y)
    assert math.isfinite(val_mid_y)
    assert val_mid_y == pytest.approx(0.0, abs=1e-12)

    # Wide x span: xs[1] - xs[0] = 2e308 overflows to +inf, previously giving fraction=0.0.
    bngl_wide_x = """\
begin model
begin parameters
  x0 0.0
  out tfun([-1e308, 1e308], [10.0, 30.0], x0)
end parameters
begin molecule types
  A()
end molecule types
begin seed species
  A() 1
end seed species
begin reaction rules
  A() -> 0 1
end reaction rules
end model
"""
    val_wide_x = _eval_model_param(bngl_wide_x)
    assert math.isfinite(val_wide_x)
    assert val_wide_x == pytest.approx(20.0, rel=1e-12)

    # Constant y segment must remain exact (no 1-ULP drift from (1-f)*y + f*y).
    bngl_const_y = """\
begin model
begin parameters
  x0 0.2
  out tfun([0.0, 1.0], [0.1, 0.1], x0)
end parameters
begin molecule types
  A()
end molecule types
begin seed species
  A() 1
end seed species
begin reaction rules
  A() -> 0 1
end reaction rules
end model
"""
    assert _eval_model_param(bngl_const_y) == 0.1


def test_expression_avg_overflow_safe() -> None:
    """Expression.cpp avg(...) must not overflow intermediate sum for finite inputs."""
    bngl = """\
begin model
begin parameters
  a 1e308
  b 1e308
  c -1e308
  m 1.7976931348623157e308
  out1 avg(a, b)
  out2 avg(a, b, c)
  out3 avg(1.0, 2.0, 3.0)
  out4 avg(m, m, m)
end parameters
begin molecule types
  A()
end molecule types
begin seed species
  A() 1
end seed species
begin reaction rules
  A() -> 0 1
end reaction rules
end model
"""
    model = cpp.parse_string(bngl)
    assert model.get_parameter("out1").value == pytest.approx(1e308, rel=1e-12)
    assert model.get_parameter("out2").value == pytest.approx(1e308 / 3.0, rel=1e-12)
    assert model.get_parameter("out3").value == pytest.approx(2.0, rel=1e-12)
    out4 = model.get_parameter("out4").value
    assert math.isfinite(out4)
    assert out4 == pytest.approx(1.7976931348623157e308, rel=1e-12)


def test_exported_tfun_helpers_overflow_safe(tmp_path: Path) -> None:
    """Python, C++, MEX, and MATLAB export writers must emit overflow-safe TFUN helpers."""
    bngl = """\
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
  Molecules A_obs A()
end observables
begin functions
  drive() = tfun([0.0, 1.0], [1.0, 2.0], time())
end functions
begin reaction rules
  A() -> 0 drive()
end reaction rules
end model
generate_network({overwrite=>1})
writeCPYfile({})
writeCppfile({})
writeMexfile({})
writeMfile({})
"""
    bngl_path = tmp_path / "tfun_export.bngl"
    bngl_path.write_text(bngl, encoding="utf-8")
    bionetgen.run(str(bngl_path), out=str(tmp_path), suppress=True)

    py_files = list(tmp_path.glob("*.py"))
    assert py_files, "Expected writePython to emit a .py file"
    py_src = py_files[0].read_text(encoding="utf-8")
    assert "def _bng_tfun(" in py_src
    # Execute the emitted _bng_tfun function directly and test all extreme cases.
    fn_start = py_src.index("def _bng_tfun(")
    fn_end = py_src.index("\n\n", fn_start)
    ns: dict[str, object] = {"math": math}
    exec(py_src[fn_start:fn_end], ns)
    bng_tfun = ns["_bng_tfun"]
    assert callable(bng_tfun)
    assert bng_tfun([-1.0, 1.0], [-1e308, 1e308], -1.0, False) == -1e308
    assert bng_tfun([-1.0, 1.0], [-1e308, 1e308], 0.0, False) == pytest.approx(
        0.0, abs=1e-12
    )
    assert bng_tfun([-1e308, 1e308], [10.0, 30.0], 0.0, False) == pytest.approx(
        20.0, rel=1e-12
    )
    assert math.isnan(bng_tfun([0.0, 1.0], [1.0, 2.0], float("nan"), False))
    assert bng_tfun([0.0, 1.0], [0.1, 0.1], 0.2, False) == 0.1

    cpp_files = list(tmp_path.glob("*.h")) + list(tmp_path.glob("*.cpp"))
    assert cpp_files, "Expected writeCppfile to emit a .h/.cpp file"
    cpp_src = cpp_files[0].read_text(encoding="utf-8")
    assert "x == xs[i] || ys[i] == ys[lo]" in cpp_src
    assert "(1.0 - alpha) * ys[i] + alpha * ys[lo]" in cpp_src

    mex_files = list(tmp_path.glob("*_mex*.c"))
    assert mex_files, "Expected writeMexfile to emit a *_mex*.c file"
    mex_src = mex_files[0].read_text(encoding="utf-8")
    assert "x == xs[i] || ys[i] == ys[lo]" in mex_src
    assert "(1.0 - alpha) * ys[i] + alpha * ys[lo]" in mex_src

    m_files = list(tmp_path.glob("*.m"))
    assert m_files, "Expected writeMfile to emit a .m file"
    matlab_src = m_files[0].read_text(encoding="utf-8")
    assert "x == xs(idx) || ys(idx) == ys(idx + 1)" in matlab_src
    assert "(1.0 - alpha) * ys(idx) + alpha * ys(idx + 1)" in matlab_src

"""Regression tests for round-11 math and edge-case audit fixes."""

from __future__ import annotations

import ctypes
import math
from types import SimpleNamespace

import numpy as np
import pytest

import bionetgen
from bionetgen.atomizer.bngModel import Function as AtomizerFunction
from bionetgen.atomizer.writer.bnglWriter import bnglFunction
from bionetgen.core.exc import BNGSimulatorError
from bionetgen.simulator.csimulator import CSimWrapper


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


def test_csim_wrapper_simulate_timepoint_grid_and_validation() -> None:
    """CSimWrapper.simulate must build an exact linspace grid and reject bad inputs."""
    captured: dict[str, object] = {}

    class _FakeLib:
        def simulate(self, ntpts, tpts_ptr, _ns, _sp, _np, _pp):
            arr = np.ctypeslib.as_array(
                ctypes.cast(tpts_ptr, ctypes.POINTER(ctypes.c_double)),
                shape=(ntpts,),
            ).copy()
            captured["timepoints"] = arr
            raise RuntimeError("sentinel stop after capturing timepoints")

    wrapper = CSimWrapper.__new__(CSimWrapper)
    wrapper.lib = _FakeLib()
    wrapper.return_struct = SimpleNamespace(from_address=lambda addr: addr)
    wrapper.num_spec_init = 1
    wrapper.num_params = 1
    wrapper.species_init = np.array([1.0], dtype=np.float64)
    wrapper.parameters = np.array([1.0], dtype=np.float64)

    with pytest.raises(RuntimeError, match="sentinel stop"):
        wrapper.simulate(t_start=0.0, t_end=1.0, n_steps=np.int64(10))

    tpts = captured["timepoints"]
    assert isinstance(tpts, np.ndarray)
    assert len(tpts) == 11
    np.testing.assert_allclose(tpts, np.linspace(0.0, 1.0, 11), rtol=0, atol=1e-15)

    for bad_kwargs in (
        {"t_start": 0.0, "t_end": 1.0, "n_steps": 0},
        {"t_start": 0.0, "t_end": 1.0, "n_steps": -5},
        {"t_start": 0.0, "t_end": 1.0, "n_steps": True},
        {"t_start": 2.0, "t_end": 1.0, "n_steps": 5},
        {"t_start": float("nan"), "t_end": 1.0, "n_steps": 5},
        {"t_start": 0.0, "t_end": float("inf"), "n_steps": 5},
        {"t_start": True, "t_end": 1.0, "n_steps": 5},
        {"t_start": 0.0, "t_end": "bad", "n_steps": 5},
    ):
        with pytest.raises(BNGSimulatorError):
            wrapper.simulate(**bad_kwargs)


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

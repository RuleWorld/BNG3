"""Regression tests for Round 16 math and numerical edge-case audit."""

from __future__ import annotations

import math
import re
from pathlib import Path

import numpy as np
import pytest

import bionetgen
from bionetgen import _bionetgen_cpp as cpp
from bionetgen.atomizer.modern import Atomizer
from bionetgen.sensitivity import _relative_central_sensitivity, sensitivity_analysis


def _parse_model(bngl: str) -> bionetgen.BioNetGenModel:
    return bionetgen.BioNetGenModel(cpp.parse_string(bngl))


class TestExactRintHalfUp:
    """Exact round-half-up without IEEE-754 double-rounding or odd-integer corruption."""

    def test_cpp_expression_and_compiled_rate_law_rint(self):
        half_minus_ulp = math.nextafter(0.5, 0.0)
        odd_big = float((1 << 52) + 1)
        neg_odd_big = -odd_big
        bngl = f"""begin model
begin parameters
  p_half_ulp rint({half_minus_ulp!r})
  p_odd_big rint({odd_big!r})
  p_neg_odd_big rint({neg_odd_big!r})
  p_pos_half rint(2.5)
  p_neg_half rint(-1.5)
  p_neg_zero_half rint(-0.5)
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
begin reaction rules
  A() -> 0 rint({half_minus_ulp!r}) + 1.0
end reaction rules
end model
"""
        model = _parse_model(bngl)
        assert model.get_parameter("p_half_ulp").value == 0.0
        assert model.get_parameter("p_odd_big").value == odd_big
        assert model.get_parameter("p_neg_odd_big").value == neg_odd_big
        assert model.get_parameter("p_pos_half").value == 3.0
        assert model.get_parameter("p_neg_half").value == -1.0
        assert model.get_parameter("p_neg_zero_half").value == 0.0
        # Reaction rate must be 0.0 + 1.0 = 1.0 (not 2.0 from double-rounded rint).
        res = model.simulate(method="ode", t_end=1.0, n_steps=10)
        assert res.observables["A_obs"][-1] == pytest.approx(
            10.0 * math.exp(-1.0), rel=1e-5
        )

    def test_python_export_writer_rint_and_nan_minmax_and_mm4_sat(self, tmp_path: Path):
        bngl = """begin model
begin parameters
  kcat 2.0
  Km 1.0
  Et 1.0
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
  f_rint(x) = rint(x)
  f_min(x, y) = min(x, y)
  f_max(x, y) = max(x, y)
  f_mm4(s) = MM(kcat, Km, s, Et)
  f_sat(s) = Sat(kcat, Km, s)
end functions
begin reaction rules
  A() -> 0 f_mm4(A_obs) + f_sat(A_obs) + f_rint(A_obs) + f_min(A_obs, 1.0) + f_max(A_obs, 1.0)
end reaction rules
end model
generate_network({overwrite=>1})
writeCPYfile()
"""
        bngl_path = tmp_path / "py_exp.bngl"
        bngl_path.write_text(bngl, encoding="utf-8")
        model = _parse_model(bngl)
        cpp.execute(model._model, str(bngl_path))
        py_files = list(tmp_path.glob("*.py"))
        assert py_files, f"Expected exported .py file in {tmp_path}"
        py_src = py_files[0].read_text(encoding="utf-8")
        assert "def _bng_rint(" in py_src
        assert "def _bng_mm4(" in py_src
        assert "def _bng_min(" in py_src
        assert "def _bng_max(" in py_src

        # Execute the generated helper definitions in an isolated namespace.
        ns: dict = {"math": math}
        for helper_name in (
            "_bng_sat",
            "_bng_mm4",
            "_bng_rint",
            "_bng_min",
            "_bng_max",
        ):
            match = re.search(rf"(def {helper_name}\(.*?\n(?:\s+.*\n)*)", py_src)
            assert match is not None, f"Missing helper {helper_name}"
            exec(match.group(1), ns)

        half_minus_ulp = math.nextafter(0.5, 0.0)
        odd_big = float((1 << 52) + 1)
        assert ns["_bng_rint"](half_minus_ulp) == 0.0
        assert ns["_bng_rint"](odd_big) == odd_big
        assert ns["_bng_rint"](-1.5) == -1.0
        assert math.isnan(ns["_bng_rint"](float("nan")))
        assert math.isinf(ns["_bng_rint"](float("inf")))

        assert math.isnan(ns["_bng_min"](1.0, float("nan")))
        assert math.isnan(ns["_bng_max"](1.0, float("nan")))
        assert ns["_bng_min"](2.0, -3.0, 5.0) == -3.0
        assert ns["_bng_max"](2.0, -3.0, 5.0) == 5.0

        # Scale-invariant Sat and MM4: zero-denom and 1e200/1e-200 overflow/underflow.
        assert ns["_bng_sat"](1.0, 1e308, 1e308) == pytest.approx(0.5, rel=1e-12)
        assert ns["_bng_sat"](1e200, 1e200, 1e200) == pytest.approx(0.5e200, rel=1e-12)
        assert ns["_bng_mm4"](2.0, 0.0, 0.0, 0.0) == 0.0
        expected_unit = 2.0 / (3.0 + math.sqrt(5.0))
        assert ns["_bng_mm4"](1.0, 1e200, 1e200, 1e200) == pytest.approx(
            expected_unit * 1e200, rel=1e-12
        )
        assert ns["_bng_mm4"](1.0, 1e-200, 1e-200, 1e-200) == pytest.approx(
            expected_unit * 1e-200, rel=1e-12
        )

    def test_cpp_mex_matlab_writers_and_sympy_odes_mm4_rint(self, tmp_path: Path):
        bngl = """begin model
begin parameters
  kcat 2.0
  Km 1.0
  Et 1.0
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
  f_mm4(s) = MM(kcat, Km, s, Et)
  f_rint(x) = rint(x)
  f_min(x, y) = min(x, y)
end functions
begin reaction rules
  A() -> 0 f_mm4(A_obs) + f_rint(A_obs) + f_min(A_obs, 1.0)
end reaction rules
end model
generate_network({overwrite=>1})
writeCPPfile()
"""
        bngl_path = tmp_path / "cpp_exp.bngl"
        bngl_path.write_text(bngl, encoding="utf-8")
        model = _parse_model(bngl)
        cpp.execute(model._model, str(bngl_path))
        cpp_files = list(tmp_path.glob("*.h")) + list(tmp_path.glob("*.cpp"))
        assert cpp_files, f"Expected exported C++ file in {tmp_path}"
        cpp_src = cpp_files[0].read_text(encoding="utf-8")
        net = model.generate_network()
        mex_src = cpp.io.write_mex_string(model._model, net)
        mat_path = tmp_path / "mat_exp.m"
        cpp.io.write_matlab(model._model, net, str(mat_path))
        mat_src = mat_path.read_text(encoding="utf-8")

        assert "bng_mm4(" in cpp_src
        assert "bng_rint(" in cpp_src
        assert "bng_min(" in cpp_src
        assert "bng_mm4(" in mex_src
        assert "bng_rint(" in mex_src
        assert "bng_min(" in mex_src
        assert "bng_mm4(" in mat_src

        # Ensure export_sympy_odes cleanly parses the updated MexWriter output.
        sympy = pytest.importorskip("sympy")
        from bionetgen.modelapi.sympy_odes import export_sympy_odes

        odes = export_sympy_odes(model, out_dir=str(tmp_path))
        assert len(odes.odes) == 1
        assert isinstance(odes.odes[0], sympy.Expr)


class TestInverseHyperbolicRateString:
    """CompiledRateLaw::evaluateRateString must support asinh, acosh, atanh."""

    def test_asinh_acosh_atanh_in_rate_expressions(self):
        bngl = """begin model
begin parameters
  x 0.5
  y 2.0
end parameters
begin molecule types
  A()
  B()
  C()
end molecule types
begin seed species
  A() 10
  B() 10
  C() 10
end seed species
begin observables
  Molecules A_obs A()
  Molecules B_obs B()
  Molecules C_obs C()
end observables
begin reaction rules
  A() -> 0 asinh(x)
  B() -> 0 acosh(y)
  C() -> 0 atanh(x)
end reaction rules
end model
"""
        model = _parse_model(bngl)
        res = model.simulate(method="ode", t_end=1.0, n_steps=10)
        assert res.observables["A_obs"][-1] == pytest.approx(
            10.0 * math.exp(-math.asinh(0.5)), rel=1e-5
        )
        assert res.observables["B_obs"][-1] == pytest.approx(
            10.0 * math.exp(-math.acosh(2.0)), rel=1e-5
        )
        assert res.observables["C_obs"][-1] == pytest.approx(
            10.0 * math.exp(-math.atanh(0.5)), rel=1e-5
        )


class TestShortHorizonExplicitIntegrators:
    """Euler and RK4 must integrate sub-1e-14 time intervals instead of skipping them."""

    @pytest.mark.parametrize("method", ["euler", "rk4"])
    def test_femtosecond_decay_is_integrated(self, method: str):
        bngl = """begin model
begin parameters
  k 1e15
end parameters
begin molecule types
  A()
  B()
end molecule types
begin seed species
  A() 100
  B() 0
end seed species
begin observables
  Molecules A_obs A()
  Molecules B_obs B()
end observables
begin reaction rules
  A() -> B() k
end reaction rules
end model
"""
        model = _parse_model(bngl)
        net = model.generate_network()
        res = cpp.simulate_ode(
            model._model, net, t_end=1e-15, n_steps=20, method=method
        )
        a_final = res["observables"]["A_obs"][-1]
        b_final = res["observables"]["B_obs"][-1]
        expected_a = 100.0 * math.exp(-1.0)
        tol = 0.05 if method == "euler" else 1e-5
        assert a_final < 50.0, f"{method} skipped short-horizon integration"
        assert a_final == pytest.approx(expected_a, rel=tol)
        assert b_final == pytest.approx(100.0 - expected_a, rel=tol)


class TestAtomizerFastExchangeZeroPoolGuard:
    """Bimolecular exchange fast reduction with K_eq == 1 must guard Q + R == 0."""

    def test_zero_initial_pools_keq_one_no_nan(self):
        sbml = """<?xml version="1.0" encoding="UTF-8"?>
<sbml xmlns="http://www.sbml.org/sbml/level3/version1/core" level="3" version="1">
  <model id="fast_exchange_zero">
    <listOfCompartments>
      <compartment id="c" spatialDimensions="3" size="1" constant="true"/>
    </listOfCompartments>
    <listOfSpecies>
      <species id="A" compartment="c" initialAmount="1" hasOnlySubstanceUnits="true"
               boundaryCondition="false" constant="false"/>
      <species id="B" compartment="c" initialAmount="1" hasOnlySubstanceUnits="true"
               boundaryCondition="false" constant="false"/>
      <species id="C" compartment="c" initialAmount="0" hasOnlySubstanceUnits="true"
               boundaryCondition="false" constant="false"/>
      <species id="D" compartment="c" initialAmount="0" hasOnlySubstanceUnits="true"
               boundaryCondition="false" constant="false"/>
    </listOfSpecies>
    <listOfReactions>
      <reaction id="r_fast" reversible="true" fast="true">
        <listOfReactants>
          <speciesReference species="A" stoichiometry="1" constant="true"/>
          <speciesReference species="B" stoichiometry="1" constant="true"/>
        </listOfReactants>
        <listOfProducts>
          <speciesReference species="C" stoichiometry="1" constant="true"/>
          <speciesReference species="D" stoichiometry="1" constant="true"/>
        </listOfProducts>
        <kineticLaw>
          <math xmlns="http://www.w3.org/1998/Math/MathML">
            <apply>
              <minus/>
              <apply><times/><ci>A</ci><ci>B</ci></apply>
              <apply><times/><ci>C</ci><ci>D</ci></apply>
            </apply>
          </math>
        </kineticLaw>
      </reaction>
      <reaction id="r_drain_a" reversible="false" fast="false">
        <listOfReactants>
          <speciesReference species="A" stoichiometry="1" constant="true"/>
        </listOfReactants>
        <kineticLaw>
          <math xmlns="http://www.w3.org/1998/Math/MathML">
            <apply><times/><cn>50</cn><ci>A</ci></apply>
          </math>
        </kineticLaw>
      </reaction>
      <reaction id="r_drain_b" reversible="false" fast="false">
        <listOfReactants>
          <speciesReference species="B" stoichiometry="1" constant="true"/>
        </listOfReactants>
        <kineticLaw>
          <math xmlns="http://www.w3.org/1998/Math/MathML">
            <apply><times/><cn>50</cn><ci>B</ci></apply>
          </math>
        </kineticLaw>
      </reaction>
      <reaction id="r_drain_c" reversible="false" fast="false">
        <listOfReactants>
          <speciesReference species="C" stoichiometry="1" constant="true"/>
        </listOfReactants>
        <kineticLaw>
          <math xmlns="http://www.w3.org/1998/Math/MathML">
            <apply><times/><cn>50</cn><ci>C</ci></apply>
          </math>
        </kineticLaw>
      </reaction>
      <reaction id="r_drain_d" reversible="false" fast="false">
        <listOfReactants>
          <speciesReference species="D" stoichiometry="1" constant="true"/>
        </listOfReactants>
        <kineticLaw>
          <math xmlns="http://www.w3.org/1998/Math/MathML">
            <apply><times/><cn>50</cn><ci>D</ci></apply>
          </math>
        </kineticLaw>
      </reaction>
    </listOfReactions>
  </model>
</sbml>
"""
        result = Atomizer().atomize(sbml)
        assert result.success, result.error
        assert ">0," in result.bngl.replace(" ", "")
        model = _parse_model(result.bngl)
        sim = model.simulate(method="ode", t_end=2.0, n_steps=20)
        for name in ("A", "B", "C", "D"):
            if name in sim.observables:
                vals = np.asarray(sim.observables[name], dtype=float)
                assert np.all(np.isfinite(vals))
                assert vals[-1] == pytest.approx(0.0, abs=1e-6)


class TestLocalSensitivityActualStep:
    """Local sensitivity must divide by the actual rounded parameter step."""

    def test_actual_step_eliminates_small_delta_rounding_bias(self):
        nominal = 1.0
        delta = 3e-16
        plus_p = nominal * (1.0 + delta)
        minus_p = nominal * (1.0 - delta)
        # For y(p) = p, exact log-sensitivity is 1.0.
        s = _relative_central_sensitivity(
            nominal,
            nominal,
            plus_p,
            minus_p,
            delta,
            plus_param=plus_p,
            minus_param=minus_p,
        )
        assert s == pytest.approx(1.0, rel=1e-12)

    def test_sensitivity_analysis_linear_observable_small_delta(self):
        bngl = """begin model
begin parameters
  k 1.0
end parameters
begin molecule types
  A()
end molecule types
begin seed species
  A() 0
end seed species
begin observables
  Molecules A_obs A()
end observables
begin reaction rules
  0 -> A() k
end reaction rules
end model
"""
        model = _parse_model(bngl)
        res = sensitivity_analysis(
            model,
            parameters=["k"],
            observables=["A_obs"],
            t_end=1.0,
            n_steps=2,
            delta=1e-6,
        )
        assert res.matrix[0, 0] == pytest.approx(1.0, rel=1e-5)


class TestJaxEdgeCases:
    """JAX exact rint and safe_pow AD at x=0, 0<y<1."""

    def test_jax_rint_and_safe_pow_jvp(self):
        jax = pytest.importorskip("jax")
        jnp = pytest.importorskip("jax.numpy")
        from bionetgen.jax_ode import _eval_snapshot_expr_f64, _safe_pow_jax

        # Snapshot f64 evaluator exact rint
        half_minus_ulp = math.nextafter(0.5, 0.0)
        odd_big = float((1 << 52) + 1)
        node_half = {
            "kind": "builtin_call",
            "builtin": "rint",
            "arguments": [{"kind": "number", "value": half_minus_ulp}],
        }
        node_odd = {
            "kind": "builtin_call",
            "builtin": "rint",
            "arguments": [{"kind": "number", "value": odd_big}],
        }
        assert _eval_snapshot_expr_f64(node_half, {}, {}) == 0.0
        assert _eval_snapshot_expr_f64(node_odd, {}, {}) == odd_big

        # Differentiating 0^y w.r.t. y at y = 0.5 must yield 0.0 (not NaN) in both
        # forward-mode (jacfwd) and reverse-mode (grad / jacrev), and reverse-mode
        # AD / Hessian / JIT must remain functional for general (x, y) inputs.
        grad_y_fwd = jax.jacfwd(lambda y: _safe_pow_jax(jnp.asarray(0.0), y))(
            jnp.asarray(0.5)
        )
        grad_y_rev = jax.grad(lambda y: _safe_pow_jax(jnp.asarray(0.0), y))(
            jnp.asarray(0.5)
        )
        assert float(grad_y_fwd) == 0.0
        assert float(grad_y_rev) == 0.0

        grad_x_rev = jax.grad(lambda x: _safe_pow_jax(x, jnp.asarray(0.5)))(
            jnp.asarray(2.0)
        )
        assert float(grad_x_rev) == pytest.approx(0.5 * (2.0**-0.5), rel=1e-6)

        grad_both = jax.jit(jax.grad(lambda xy: _safe_pow_jax(xy[0], xy[1])))(
            jnp.asarray([2.0, 0.5])
        )
        assert float(grad_both[0]) == pytest.approx(0.5 * (2.0**-0.5), rel=1e-6)
        assert float(grad_both[1]) == pytest.approx(
            (2.0**0.5) * math.log(2.0), rel=1e-6
        )

        hess = jax.hessian(lambda xy: _safe_pow_jax(xy[0], xy[1]))(
            jnp.asarray([2.0, 0.5])
        )
        assert np.all(np.isfinite(np.asarray(hess)))

        # Traced JAX rint in float32 must avoid 0.5 - 2^-25 double-rounding
        # and odd-integer corruption at 2^23 + 1.
        from bionetgen.jax_ode import _eval_expr

        f32_half_minus_ulp = np.nextafter(np.float32(0.5), np.float32(0.0))
        f32_odd_big = np.float32((1 << 23) + 1)
        expr_f32_half = {
            "kind": "builtin_call",
            "builtin": "rint",
            "arguments": [{"kind": "number", "value": float(f32_half_minus_ulp)}],
        }
        expr_f32_odd = {
            "kind": "builtin_call",
            "builtin": "rint",
            "arguments": [{"kind": "number", "value": float(f32_odd_big)}],
        }
        t0 = jnp.asarray(0.0, dtype=jnp.float32)
        val_half = _eval_expr(expr_f32_half, t0, {}, {}, {}, {}, {}, jnp.float32)
        val_odd = _eval_expr(expr_f32_odd, t0, {}, {}, {}, {}, {}, jnp.float32)
        assert float(val_half) == 0.0
        assert float(val_odd) == float(f32_odd_big)

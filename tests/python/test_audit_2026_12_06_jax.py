"""Focused regression tests for 2026-12-06 adversarial audit bugs in JAX ODE and JAX SSA."""

from __future__ import annotations

import math
import os
import subprocess
import sys

if (
    sys.platform == "darwin"
    and "JAX_PLATFORMS" not in os.environ
    and "JAX_PLATFORM_NAME" not in os.environ
):
    os.environ["JAX_PLATFORMS"] = "cpu"

import numpy as np
import pytest

jax = pytest.importorskip("jax")
jnp = pytest.importorskip("jax.numpy")
pytest.importorskip("jaxlib")

from bionetgen import _bionetgen_cpp as cpp  # noqa: E402
from bionetgen import jax_ode, jax_ssa  # noqa: E402

# ---------------------------------------------------------------------------
# A01-02: Relational & logical ops must return float dtype (1.0/0.0), not bool
# ---------------------------------------------------------------------------


@pytest.mark.parametrize(
    ("expr", "a0", "b0", "expected_rhs_b", "expected_b1"),
    [
        ("2 + ((A_obs > 0) + (B_obs > 0))", 1, 0, 3.0, 4.0),
        ("2 + ((A_obs > 0) + (B_obs > 0))", 1, 1, 4.0, 5.0),
        ("2 + ((A_obs > 0) - (B_obs > 0))", 1, 0, 3.0, 2.0),
        ("2 + ((A_obs > 0) - (B_obs > 0))", 1, 1, 2.0, 3.0),
        ("2 + (-(A_obs > 0))", 1, 0, 1.0, 1.0),
        ("2 + (-(!A_obs))", 1, 0, 2.0, 2.0),
        ("2 + (-((A_obs == 0) && (B_obs == 0)))", 1, 0, 2.0, 2.0),
        ("2 + (-((A_obs == 0) && (B_obs == 0)))", 0, 0, 1.0, 2.0),
        ("2 + (((A_obs >= 1) || (B_obs != 0)) + (A_obs <= 1))", 1, 0, 4.0, 4.0),
    ],
)
def test_a01_02_relational_logical_float_dtype_arithmetic(
    expr: str, a0: int, b0: int, expected_rhs_b: float, expected_b1: float
) -> None:
    bngl = f"""begin model
begin parameters
  k 1
end parameters
begin molecule types
  A()
  B()
end molecule types
begin seed species
  A() {a0}
  B() {b0}
end seed species
begin observables
  Molecules A_obs A()
  Molecules B_obs B()
end observables
begin functions
  f() = {expr}
end functions
begin reaction rules
  0 -> B() f()
end reaction rules
end model"""
    with jax.enable_x64(True):
        m = cpp.parse_string(bngl)
        net = cpp.generate_network(m)
        y0 = [float(a0), float(b0)]
        cpp_rhs = cpp._validation_ode_rhs(m, net, 0.0, y0)
        jax_rhs = np.asarray(jax_ode.compile_rhs(m)(0.0, jnp.asarray(y0)))
        assert float(cpp_rhs[1]) == pytest.approx(expected_rhs_b, rel=1e-12, abs=1e-12)
        assert float(jax_rhs[1]) == pytest.approx(expected_rhs_b, rel=1e-12, abs=1e-12)

        cpp_res = cpp.simulate_ode(m, net, t_end=1.0, n_steps=1, atol=1e-12, rtol=1e-10)
        jax_res = jax_ode.simulate_jax_ode(m, t_end=1.0, n_steps=200)
        assert float(cpp_res["concentrations"][-1, 1]) == pytest.approx(
            expected_b1, rel=1e-5, abs=1e-5
        )
        # RK4 on a t=0 discontinuity (B_obs==0 at t=0, >0 for t>0) has O(dt/6) ~ 8e-4 error at n_steps=200.
        assert float(jax_res["concentrations"][-1, 1]) == pytest.approx(
            expected_b1, rel=2e-3, abs=2e-3
        )


# ---------------------------------------------------------------------------
# A01-04: NaN truthiness in JAX ODE matches C++ Expression::isTruthy (falsy)
# ---------------------------------------------------------------------------


def test_a01_04_nan_truthiness_matches_cpp() -> None:
    bngl = """begin model
begin parameters
  k 1
end parameters
begin molecule types
  A()
  B1()
  B2()
  B3()
  B4()
  B5()
end molecule types
begin seed species
  A() 0
  B1() 0
  B2() 0
  B3() 0
  B4() 0
  B5() 0
end seed species
begin observables
  Molecules A_obs A()
end observables
begin functions
  f_nan_if()  = if((1e308*1e308 - 1e308*1e308) + A_obs, 10, 1)
  f_nan_not() = !((1e308*1e308 - 1e308*1e308) + A_obs)
  f_nan_and() = (((1e308*1e308 - 1e308*1e308) + A_obs) && 1)
  f_nan_or0() = (((1e308*1e308 - 1e308*1e308) + A_obs) || 0)
  f_nan_or1() = (((1e308*1e308 - 1e308*1e308) + A_obs) || 1)
end functions
begin reaction rules
  0 -> B1() f_nan_if()
  0 -> B2() f_nan_not()
  0 -> B3() f_nan_and()
  0 -> B4() f_nan_or0()
  0 -> B5() f_nan_or1()
end reaction rules
end model"""
    with jax.enable_x64(True):
        m = cpp.parse_string(bngl)
        net = cpp.generate_network(m)
        cpp_rhs = cpp._validation_ode_rhs(m, net, 0.0, [0.0] * 6)
        jax_rhs = np.asarray(jax_ode.compile_rhs(m)(0.0, jnp.zeros(6)))
        expected = np.array([0.0, 1.0, 1.0, 0.0, 0.0, 1.0])
        np.testing.assert_allclose(cpp_rhs, expected, atol=1e-12)
        np.testing.assert_allclose(jax_rhs, expected, atol=1e-12)

        # Also check _eval_snapshot_expr_f64 directly for NaN truthiness.
        nan_node = {"kind": "number", "value": float("nan")}
        one_node = {"kind": "number", "value": 1.0}
        ten_node = {"kind": "number", "value": 10.0}
        zero_node = {"kind": "number", "value": 0.0}
        assert (
            jax_ode._eval_snapshot_expr_f64(
                {"kind": "unary", "operator": "not", "arguments": [nan_node]}, {}, {}
            )
            == 1.0
        )
        assert (
            jax_ode._eval_snapshot_expr_f64(
                {
                    "kind": "binary",
                    "operator": "and",
                    "arguments": [nan_node, one_node],
                },
                {},
                {},
            )
            == 0.0
        )
        assert (
            jax_ode._eval_snapshot_expr_f64(
                {
                    "kind": "binary",
                    "operator": "or",
                    "arguments": [nan_node, zero_node],
                },
                {},
                {},
            )
            == 0.0
        )
        assert (
            jax_ode._eval_snapshot_expr_f64(
                {
                    "kind": "builtin_call",
                    "builtin": "if",
                    "arguments": [nan_node, ten_node, one_node],
                },
                {},
                {},
            )
            == 1.0
        )


# ---------------------------------------------------------------------------
# A14-01: time()-dependent parameters & positional override rejection
# ---------------------------------------------------------------------------


def test_a14_01_time_call_dependent_parameters_and_positional_guard() -> None:
    bngl = """begin model
begin parameters
  k0 0.5
  kdyn k0 * (1 + time())
end parameters
begin molecule types
  A()
  B()
end molecule types
begin seed species
  A() 10
  B() 0
end seed species
begin reaction rules
  A() -> B() kdyn
end reaction rules
end model"""
    with jax.enable_x64(True):
        m = cpp.parse_string(bngl)
        net = cpp.generate_network(m)
        analytic = 10.0 * math.exp(-2.0)
        cpp_a = float(
            cpp.simulate_ode(m, net, t_end=2.0, n_steps=200, atol=1e-12, rtol=1e-10)[
                "concentrations"
            ][-1, 0]
        )
        jax_a = float(
            jax_ode.simulate_jax_ode(m, t_end=2.0, n_steps=200)["concentrations"][-1, 0]
        )
        jax_a_ov = float(
            jax_ode.simulate_jax_ode(m, t_end=2.0, n_steps=200, parameters={"k0": 0.5})[
                "concentrations"
            ][-1, 0]
        )
        assert cpp_a == pytest.approx(analytic, rel=1e-6)
        assert jax_a == pytest.approx(analytic, rel=1e-6)
        assert jax_a_ov == pytest.approx(analytic, rel=1e-6)

        # Differentiability w.r.t. k0: A(2) = 10 * exp(-4 * k0), dA/dk0 = -40 * exp(-4 * k0)
        loss = lambda k0: jax_ode.simulate_jax_ode(
            m, t_end=2.0, n_steps=200, parameters={"k0": k0}, return_jax=True
        )["concentrations"][-1, 0]
        g = float(jax.grad(loss)(jnp.float64(0.5)))
        assert g == pytest.approx(-40.0 * math.exp(-2.0), rel=1e-5)

        # Positional array override must fail closed rather than silently freezing kdyn.
        with pytest.raises(ValueError, match="Positional 'parameters'"):
            jax_ode.simulate_jax_ode(
                m, t_end=2.0, n_steps=10, parameters=jnp.array([0.5, 0.5])
            )

    # Same positional-override guard for bare `time`.
    bngl_bare = bngl.replace("time()", "time")
    with jax.enable_x64(True):
        m_bare = cpp.parse_string(bngl_bare)
        with pytest.raises(ValueError, match="Positional 'parameters'"):
            jax_ode.compile_rhs(m_bare, parameters=jnp.array([0.5, 0.5]))


# ---------------------------------------------------------------------------
# A14-02: Composite rate expressions with implicit Sat/MM/Hill preserve scaling
# ---------------------------------------------------------------------------


@pytest.mark.parametrize(
    ("bngl", "t_end", "check_idx"),
    [
        (
            """begin model
begin parameters
  Vmax 10.0
  Km 5.0
  k0 0.5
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
  Molecules OA A()
end observables
begin functions
  f() = if(OA > 20, Sat(Vmax, Km), k0)
end functions
begin reaction rules
  A() -> B() f()
end reaction rules
end model""",
            1.0,
            0,
        ),
        (
            """begin model
begin parameters
  Vmax 10.0
  Km 5.0
  k0 0.5
end parameters
begin molecule types
  A()
  B()
end molecule types
begin seed species
  A() 10
  B() 0
end seed species
begin reaction rules
  A() -> B() Sat(Vmax, Km) + k0
end reaction rules
end model""",
            1.0,
            0,
        ),
        (
            """begin model
begin parameters
  Vmax 10.0
  Kh 5.0
  n 2.0
  k0 0.5
end parameters
begin molecule types
  A()
  B()
end molecule types
begin seed species
  A() 10
  B() 0
end seed species
begin reaction rules
  A() -> B() Hill(Vmax, Kh, n) + k0
end reaction rules
end model""",
            1.0,
            0,
        ),
        (
            """begin model
begin parameters
  kcat 2.0
  Km 5.0
  k0 0.5
end parameters
begin molecule types
  S()
  E()
  P()
end molecule types
begin seed species
  S() 10
  E() 3
  P() 0
end seed species
begin reaction rules
  S() + E() -> P() + E() MM(kcat, Km) + k0
end reaction rules
end model""",
            0.5,
            2,
        ),
        (
            """begin model
begin parameters
  Vmax 10.0
  Km 5.0
  k0 0.5
end parameters
begin molecule types
  A()
  B()
  C()
end molecule types
begin seed species
  A() 10
  B() 3
  C() 0
end seed species
begin functions
  f() = 2 * Sat(Vmax, Km) + k0
end functions
begin reaction rules
  A() + B() -> C() f()
end reaction rules
end model""",
            0.2,
            2,
        ),
    ],
)
def test_a14_02_composite_implicit_special_rate_laws(
    bngl: str, t_end: float, check_idx: int
) -> None:
    with jax.enable_x64(True):
        m = cpp.parse_string(bngl)
        net = cpp.generate_network(m)
        flat = cpp.jax_ode_flatten(m, net)
        y0 = list(map(float, flat["initial_state"]))
        cpp_rhs = cpp._validation_ode_rhs(m, net, 0.0, y0)
        jax_rhs = np.asarray(jax_ode.compile_rhs(m)(0.0, jnp.asarray(y0)))
        np.testing.assert_allclose(jax_rhs, cpp_rhs, rtol=1e-10, atol=1e-10)

        cpp_end = float(
            cpp.simulate_ode(m, net, t_end=t_end, n_steps=200, atol=1e-12, rtol=1e-10)[
                "concentrations"
            ][-1, check_idx]
        )
        jax_end = float(
            jax_ode.simulate_jax_ode(m, t_end=t_end, n_steps=400)["concentrations"][
                -1, check_idx
            ]
        )
        assert jax_end == pytest.approx(cpp_end, rel=1e-5, abs=1e-6)


# ---------------------------------------------------------------------------
# A14-03: Explicit 3-arg MM(Vmax, Km, S) and 4-arg Hill/MM on multi-reactants
# ---------------------------------------------------------------------------


@pytest.mark.parametrize(
    ("fn_block", "rule_rate"),
    [
        ("begin functions\n  f() = MM(Vmax, Km, OA)\nend functions", "f()"),
        ("", "MM(Vmax, Km, OA)"),
        ("begin functions\n  f() = Hill(Vmax, Km, 2.0, OA)\nend functions", "f()"),
        ("", "Hill(Vmax, Km, 2.0, OA)"),
        ("begin functions\n  f() = MM(Vmax, Km, OA, 2.0)\nend functions", "f()"),
        ("", "MM(Vmax, Km, OA, 2.0)"),
    ],
)
def test_a14_03_explicit_mm_and_hill_multi_reactant_parity(
    fn_block: str, rule_rate: str
) -> None:
    bngl = f"""begin model
begin parameters
  Vmax 10.0
  Km 5.0
end parameters
begin molecule types
  A()
  X()
  Y()
  Z()
end molecule types
begin seed species
  A() 8
  X() 4
  Y() 3
  Z() 0
end seed species
begin observables
  Molecules OA A()
end observables
{fn_block}
begin reaction rules
  X() + Y() -> Z() {rule_rate}
end reaction rules
end model"""
    with jax.enable_x64(True):
        m = cpp.parse_string(bngl)
        net = cpp.generate_network(m)
        y0 = [8.0, 4.0, 3.0, 0.0]
        cpp_rhs = cpp._validation_ode_rhs(m, net, 0.0, y0)
        jax_rhs = np.asarray(jax_ode.compile_rhs(m)(0.0, jnp.asarray(y0)))
        np.testing.assert_allclose(jax_rhs, cpp_rhs, rtol=1e-10, atol=1e-10)

        cpp_z = float(
            cpp.simulate_ode(m, net, t_end=0.01, n_steps=100, atol=1e-12, rtol=1e-10)[
                "concentrations"
            ][-1, 3]
        )
        jax_z = float(
            jax_ode.simulate_jax_ode(m, t_end=0.01, n_steps=100)["concentrations"][
                -1, 3
            ]
        )
        assert jax_z == pytest.approx(cpp_z, rel=1e-5, abs=1e-6)


# ---------------------------------------------------------------------------
# A14-04: jax.grad of Hill() does not leak NaN when S^n overflows dtype
# ---------------------------------------------------------------------------


@pytest.mark.parametrize(
    ("enable_x64", "n_val"),
    [
        (False, 20.0),
        (True, 160.0),
    ],
)
def test_a14_04_hill_grad_no_nan_when_sn_overflows(
    enable_x64: bool, n_val: float
) -> None:
    bngl = f"""begin model
begin parameters
  Vmax 10.0
  Kh 50.0
  n {n_val}
end parameters
begin molecule types
  A()
  B()
end molecule types
begin seed species
  A() 100.0
  B() 0.0
end seed species
begin reaction rules
  A() -> B() Hill(Vmax, Kh, n)
end reaction rules
end model"""
    with jax.enable_x64(enable_x64):
        dtype = jnp.float64 if enable_x64 else jnp.float32
        m = cpp.parse_string(bngl)
        loss_v = lambda v: jax_ode.simulate_jax_ode(
            m, 1.0, 50, parameters={"Vmax": v}, return_jax=True
        )["concentrations"][-1, 1]
        v0 = dtype(10.0)
        g_rev = float(jax.grad(loss_v)(v0))
        g_fwd = float(jax.jacfwd(loss_v)(v0))
        assert math.isfinite(g_rev)
        assert g_rev == pytest.approx(g_fwd, rel=1e-4)

        # Also verify RHS gradients w.r.t. Vmax, n, and S are all finite (and vmap-safe).
        rhs_n = lambda nv: jax_ode.compile_rhs(m, parameters={"n": nv})(
            0.0, jnp.asarray([100.0, 0.0], dtype=dtype)
        )[1]
        gn = float(jax.grad(rhs_n)(dtype(n_val)))
        assert math.isfinite(gn)

        g_vmap = np.asarray(
            jax.vmap(jax.grad(loss_v))(jnp.asarray([10.0, 12.0], dtype=dtype))
        )
        assert np.all(np.isfinite(g_vmap))


# ---------------------------------------------------------------------------
# A14-05: Unit-declared zero seeds & mixed-unit duplicate seeds
# ---------------------------------------------------------------------------


def test_a14_05_unit_zero_seeds_and_mixed_unit_duplicate_seeds() -> None:
    avo = 6.02214076e23
    expected_scale = 1e-15 * avo  # 1 M in 1 fL -> 6.02214076e8 items
    bngl_zero = f"""begin model
  setOption("units", "strict")
  setOption("NumberPerQuantityUnit", {avo!r})
  begin units
    timeUnits = second
    substanceUnits = item
    volumeUnits = fL
    unit per_s = second^-1
  end units
  begin parameters
    V 1.0 [fL]
    A0 1.0 [M]
    B0 0.0 [M]
    k 0.5 [per_s]
  end parameters
  begin compartments
    cell 3 V [fL]
  end compartments
  begin molecule types
    A()
    B()
  end molecule types
  begin seed species
    A()@cell A0 [M]
    B()@cell B0 [M]
  end seed species
  begin reaction rules
    A() -> B() k
  end reaction rules
end model"""
    with jax.enable_x64(True):
        m = cpp.parse_string(bngl_zero)
        res = jax_ode.simulate_jax_ode(m, 2.0, 100, parameters={"B0": 1.0})
        np.testing.assert_allclose(
            res["concentrations"][0], [expected_scale, expected_scale], rtol=1e-9
        )
        loss = lambda b0: jax_ode.simulate_jax_ode(
            m, 2.0, 100, parameters={"B0": b0}, return_jax=True
        )["concentrations"][-1, 1]
        grad_b0 = float(jax.grad(loss)(jnp.float64(0.0)))
        assert grad_b0 == pytest.approx(expected_scale, rel=1e-9)

        # Mixed-unit duplicate seeds on the same species.
        bngl_mixed = f"""begin model
  setOption("units", "strict")
  setOption("NumberPerQuantityUnit", {avo!r})
  begin units
    timeUnits = second
    substanceUnits = item
    volumeUnits = fL
    unit per_s = second^-1
  end units
  begin parameters
    V 1.0 [fL]
    a_molar 1.0 [M]
    a_items 100.0 [item]
    k 0.5 [per_s]
  end parameters
  begin compartments
    cell 3 V [fL]
  end compartments
  begin molecule types
    A()
  end molecule types
  begin seed species
    A()@cell a_molar [M]
    A()@cell a_items [item]
  end seed species
  begin reaction rules
    A() -> 0 k
  end reaction rules
end model"""
        m2 = cpp.parse_string(bngl_mixed)
        res2 = jax_ode.simulate_jax_ode(m2, 1.0, 20, parameters={"a_items": 200.0})
        assert float(res2["concentrations"][0, 0]) == pytest.approx(
            expected_scale + 200.0, rel=1e-12
        )
        init_from_items = lambda ai: jax_ode.simulate_jax_ode(
            m2, 1.0, 20, parameters={"a_items": ai}, return_jax=True
        )["concentrations"][0, 0]
        assert float(jax.grad(init_from_items)(jnp.float64(200.0))) == pytest.approx(
            1.0, rel=1e-12
        )
        init_from_vol = lambda v: jax_ode.simulate_jax_ode(
            m2, 1.0, 20, parameters={"V": v}, return_jax=True
        )["concentrations"][0, 0]
        assert float(jax.grad(init_from_vol)(jnp.float64(1.0))) == pytest.approx(
            expected_scale, rel=1e-9
        )


# ---------------------------------------------------------------------------
# A14-06: Smooth analytical gradients in Hill (n=0, S=0) and tight-binding MM
# ---------------------------------------------------------------------------


def test_a14_06_smooth_gradients_hill_and_mm_at_boundary() -> None:
    with jax.enable_x64(True):
        # 1. Hill at n = 0
        bngl_hn0 = """begin model
begin parameters
  Vmax 10.0
  Kh 5.0
  n 0.0
end parameters
begin molecule types
  A()
  B()
end molecule types
begin seed species
  A() 20
  B() 0
end seed species
begin reaction rules
  A() -> B() Hill(Vmax, Kh, n)
end reaction rules
end model"""
        m_hn0 = cpp.parse_string(bngl_hn0)
        rhs_n0 = lambda nv: jax_ode.compile_rhs(m_hn0, parameters={"n": nv})(
            0.0, jnp.asarray([10.0, 0.0])
        )[0]
        assert float(jax.grad(rhs_n0)(jnp.float64(0.0))) == pytest.approx(
            -10.0 / 4.0 * math.log(10.0 / 5.0), rel=1e-6
        )
        f_hn0 = lambda nv: jax_ode.simulate_jax_ode(
            m_hn0, 1.0, 100, parameters={"n": nv}, return_jax=True
        )["concentrations"][-1, 1]
        fd_hn0 = (
            float(f_hn0(jnp.float64(1e-6))) - float(f_hn0(jnp.float64(-1e-6)))
        ) / 2e-6
        assert float(jax.grad(f_hn0)(jnp.float64(0.0))) == pytest.approx(
            fd_hn0, rel=1e-5
        )
        assert float(jax.jacfwd(f_hn0)(jnp.float64(0.0))) == pytest.approx(
            fd_hn0, rel=1e-5
        )

        # Ensure d/dn at n = 1, S > 0 is still exact (not zeroed by n == 1 branch).
        fd_hn1 = (
            float(f_hn0(jnp.float64(1.0 + 1e-6)))
            - float(f_hn0(jnp.float64(1.0 - 1e-6)))
        ) / 2e-6
        assert float(jax.grad(f_hn0)(jnp.float64(1.0))) == pytest.approx(
            fd_hn1, rel=1e-5
        )

        # 2. Hill(n=1) at S0 = 0
        bngl_hs0 = """begin model
begin parameters
  S0 0.0
  Vmax 10.0
  Kh 5.0
  n 1.0
end parameters
begin molecule types
  S()
  P()
end molecule types
begin seed species
  S() S0
  P() 0
end seed species
begin reaction rules
  S() -> P() Hill(Vmax, Kh, n)
end reaction rules
end model"""
        m_hs0 = cpp.parse_string(bngl_hs0)
        f_hs0 = lambda s0: jax_ode.simulate_jax_ode(
            m_hs0, 1.0, 100, parameters={"S0": s0}, return_jax=True
        )["concentrations"][-1, 1]
        expected_hs0 = 1.0 - math.exp(-10.0 / 5.0)
        assert float(jax.grad(f_hs0)(jnp.float64(0.0))) == pytest.approx(
            expected_hs0, rel=1e-5
        )
        assert float(jax.jacfwd(f_hs0)(jnp.float64(0.0))) == pytest.approx(
            expected_hs0, rel=1e-5
        )

        # 3. Tight-binding MM at S0 = 0 and E0 = 0
        bngl_mm = """begin model
begin parameters
  S0 0.0
  E0 3.0
  kcat 2.0
  Km 5.0
end parameters
begin molecule types
  S()
  E()
  P()
end molecule types
begin seed species
  S() S0
  E() E0
  P() 0
end seed species
begin reaction rules
  S() + E() -> P() + E() MM(kcat, Km)
end reaction rules
end model"""
        m_mm = cpp.parse_string(bngl_mm)
        f_mm_s0 = lambda s0: jax_ode.simulate_jax_ode(
            m_mm, 1.0, 100, parameters={"S0": s0}, return_jax=True
        )["concentrations"][-1, 2]
        expected_mm = 1.0 - math.exp(-2.0 * 3.0 / (3.0 + 5.0))
        assert float(jax.grad(f_mm_s0)(jnp.float64(0.0))) == pytest.approx(
            expected_mm, rel=1e-5
        )
        assert float(jax.jacfwd(f_mm_s0)(jnp.float64(0.0))) == pytest.approx(
            expected_mm, rel=1e-5
        )

        rhs_mm_e0 = lambda e0: jax_ode.compile_rhs(m_mm)(
            0.0, jnp.asarray([4.0, e0, 0.0])
        )[2]
        assert float(jax.grad(rhs_mm_e0)(jnp.float64(0.0))) == pytest.approx(
            2.0 * 4.0 / (4.0 + 5.0), rel=1e-9
        )


# ---------------------------------------------------------------------------
# A14-07: jax.jacfwd on negative-base integer powers x^k
# ---------------------------------------------------------------------------


def test_a14_07_jacfwd_negative_base_integer_power() -> None:
    bngl = """begin model
begin parameters
  x -2.0
  k 3.0
end parameters
begin molecule types
  A()
  B()
end molecule types
begin seed species
  A() 10
  B() 0
end seed species
begin functions
  f() = (x^k + 10.0) * 0.1
end functions
begin reaction rules
  A() -> B() f()
end reaction rules
end model"""
    with jax.enable_x64(True):
        m = cpp.parse_string(bngl)
        loss = lambda xv: jax_ode.simulate_jax_ode(
            m, 1.0, 100, parameters={"x": xv}, return_jax=True
        )["concentrations"][-1, 0]
        expected = -12.0 * math.exp(-0.2)
        g_rev = float(jax.grad(loss)(jnp.float64(-2.0)))
        g_fwd = float(jax.jacfwd(loss)(jnp.float64(-2.0)))
        assert g_rev == pytest.approx(expected, rel=1e-5)
        assert g_fwd == pytest.approx(expected, rel=1e-5)

        # Positive base differentiates cleanly w.r.t. both x and k in forward & reverse mode.
        loss_k = lambda kv: jax_ode.simulate_jax_ode(
            m, 1.0, 100, parameters={"x": 2.0, "k": kv}, return_jax=True
        )["concentrations"][-1, 0]
        # A(1) = 10 * exp(-(2^k + 10)*0.1), dA/dk at k=3 = -10 * 0.8 * ln(2) * exp(-1.8)
        expected_dk = -8.0 * math.log(2.0) * math.exp(-1.8)
        assert float(jax.grad(loss_k)(jnp.float64(3.0))) == pytest.approx(
            expected_dk, rel=1e-5
        )
        assert float(jax.jacfwd(loss_k)(jnp.float64(3.0))) == pytest.approx(
            expected_dk, rel=1e-5
        )


# ---------------------------------------------------------------------------
# A14-08: jax_ssa.simulate works when `import jax` precedes `import jax_ssa`
# ---------------------------------------------------------------------------


def test_a14_08_jax_ssa_import_order_and_device_context(monkeypatch) -> None:
    # 1. Subprocess test matching the exact macOS import order (without JAX_PLATFORMS).
    env = dict(os.environ)
    env.pop("JAX_PLATFORMS", None)
    env.pop("JAX_PLATFORM_NAME", None)
    code = """
import jax
from bionetgen import _bionetgen_cpp as cpp
from bionetgen import jax_ssa
m = cpp.parse_string('''begin model
begin molecule types
  A()
  B()
end molecule types
begin seed species
  A() 10
  B() 0
end seed species
begin observables
  Molecules OA A()
end observables
begin reaction rules
  A() -> B() 1.0
end reaction rules
end model''')
r = jax_ssa.simulate(m, batch_size=8, t_end=1.0, n_steps=5)
assert r['batch_size'] == 8
assert r['observable_means']['OA'][0] == 10.0
"""
    proc = subprocess.run(
        [sys.executable, "-c", code],
        env=env,
        capture_output=True,
        text=True,
        check=False,
    )
    assert proc.returncode == 0, f"stderr:\n{proc.stderr}\nstdout:\n{proc.stdout}"

    # 2. Verify _execution_device_context is entered across the full simulate() body.
    entered = []
    orig_ctx = jax_ssa._execution_device_context

    def _spy_ctx():
        entered.append(True)
        return orig_ctx()

    monkeypatch.setattr(jax_ssa, "_execution_device_context", _spy_ctx)
    m = cpp.parse_string("""begin model
begin molecule types
  A()
  B()
end molecule types
begin seed species
  A() 5
  B() 0
end seed species
begin reaction rules
  A() -> B() 1.0
end reaction rules
end model""")
    res = jax_ssa.simulate(m, batch_size=4, t_end=1.0, n_steps=2)
    assert res["batch_size"] == 4
    # Called in _check_jax() and once for the full simulate() JAX body.
    assert len(entered) >= 2


# ---------------------------------------------------------------------------
# A14-09: JAX SSA float32 clock does not stagnate (t + tau == t)
# ---------------------------------------------------------------------------


def test_a14_09_jax_ssa_float32_no_clock_stagnation() -> None:
    bngl = """begin model
begin parameters
  k_trig 1e-6
  k_flip 500.0
  k_die  0.02
end parameters
begin molecule types
  S()
  X()
  Y()
  Z()
end molecule types
begin seed species
  S() 1
  X() 0
  Y() 0
  Z() 0
end seed species
begin observables
  Molecules OXY X(), Y()
  Molecules OZ Z()
end observables
begin reaction rules
  S() -> X() k_trig
  X() <-> Y() k_flip, k_flip
  X() -> Z() k_die
end reaction rules
end model"""
    m = cpp.parse_string(bngl)
    net = cpp.generate_network(m)
    analytic_integral = (1.0 - math.exp(-1.0)) * (2.0 / 0.02)  # 63.212...

    with jax.enable_x64(False):
        r32 = jax_ssa.simulate(
            m, net, batch_size=128, t_end=1e6, n_steps=2000, base_seed=42
        )
        integral_32 = float(np.sum(r32["observable_means"]["OXY"])) * 500.0
        # Before the fix, float32 stagnation biased this down to ~12.0 (>5x error).
        assert (
            abs(integral_32 - analytic_integral) / analytic_integral < 0.35
        ), f"float32 integral {integral_32:.2f} deviates from analytic {analytic_integral:.2f}"

        # Also check single-interval n_steps=1 (no grid resets) in float32:
        # E[Z(1e6)] = 1 - exp(-1) = 0.632 (clock stagnation would trap trajectories in X/Y or slow exits).
        r32_single = jax_ssa.simulate(
            m, net, batch_size=128, t_end=1e6, n_steps=1, base_seed=42
        )
        mean_z = float(r32_single["observable_means"]["OZ"][-1])
        expected_z = 1.0 - math.exp(-1.0)
        assert (
            abs(mean_z - expected_z) < 0.15
        ), f"float32 n_steps=1 mean OZ={mean_z:.3f} vs expected {expected_z:.3f}"


# ---------------------------------------------------------------------------
# A14-10: jax_ssa large max_steps (>= 2^31 in x32, >= 2^32 in x64)
# ---------------------------------------------------------------------------


def test_a14_10_jax_ssa_large_max_steps() -> None:
    m = cpp.parse_string("""begin model
begin molecule types
  A()
  B()
end molecule types
begin seed species
  A() 5
  B() 0
end seed species
begin observables
  Molecules OA A()
end observables
begin reaction rules
  A() -> B() 1.0
end reaction rules
end model""")
    net = cpp.generate_network(m)

    with jax.enable_x64(True):
        base64 = jax_ssa.simulate(
            m, net, batch_size=4, t_end=1.0, n_steps=2, base_seed=7, max_steps=0
        )
        assert base64["total_events"] > 0
        for big in (2**32, 2**33):
            res = jax_ssa.simulate(
                m, net, batch_size=4, t_end=1.0, n_steps=2, base_seed=7, max_steps=big
            )
            assert res["total_events"] == base64["total_events"]
            np.testing.assert_array_equal(res["final_species"], base64["final_species"])
        with pytest.raises(OverflowError, match="max_steps"):
            jax_ssa.simulate(
                m, net, batch_size=2, t_end=1.0, n_steps=2, max_steps=2**64
            )

    with jax.enable_x64(False):
        base32 = jax_ssa.simulate(
            m, net, batch_size=4, t_end=1.0, n_steps=2, base_seed=7, max_steps=0
        )
        assert base32["total_events"] > 0
        res31 = jax_ssa.simulate(
            m, net, batch_size=4, t_end=1.0, n_steps=2, base_seed=7, max_steps=2**31
        )
        assert res31["total_events"] == base32["total_events"]
        np.testing.assert_array_equal(res31["final_species"], base32["final_species"])

        with pytest.raises(OverflowError, match="max_steps"):
            jax_ssa.simulate(
                m, net, batch_size=2, t_end=1.0, n_steps=2, max_steps=2**32
            )


# ---------------------------------------------------------------------------
# A14-11: BNGL compartment volume expressions (if, log2) under parameters override
# ---------------------------------------------------------------------------


@pytest.mark.parametrize(
    ("vol_expr", "r_val", "expected_vol"),
    [
        ("if(r > 2, 10, 5)", 4.0, 10.0),
        ("if(r > 2, 10, 5)", 1.0, 5.0),
        ("log2(r)", 4.0, 2.0),
        ("log2(r)", 8.0, 3.0),
    ],
)
def test_a14_11_compartment_volume_bngl_expressions(
    vol_expr: str, r_val: float, expected_vol: float
) -> None:
    bngl = f"""begin model
begin parameters
  r 4.0
  k 1.0
end parameters
begin compartments
  CP 3 {vol_expr}
end compartments
begin molecule types
  A()
  B()
end molecule types
begin seed species
  @CP:A() 10
  @CP:B() 5
end seed species
begin reaction rules
  @CP:A() + @CP:B() -> @CP:B() k
end reaction rules
end model"""
    with jax.enable_x64(True):
        m = cpp.parse_string(bngl)
        rhs = jax_ode.compile_rhs(m, parameters={"r": r_val})
        deriv = np.asarray(rhs(0.0, jnp.asarray([10.0, 5.0])))
        # Rate = (k / V) * A * B = (1.0 / expected_vol) * 50
        np.testing.assert_allclose(deriv, [-50.0 / expected_vol, 0.0], rtol=1e-10)

        # Also check differentiability of log2(r) volume wrt r.
        if vol_expr == "log2(r)":
            f_rhs = lambda rv: jax_ode.compile_rhs(m, parameters={"r": rv})(
                0.0, jnp.asarray([10.0, 5.0])
            )[0]
            # d/dr (-50 / log2(r)) = 50 / (r * ln(2) * log2(r)^2)
            expected_grad = 50.0 / (r_val * math.log(2.0) * (expected_vol**2))
            assert float(jax.grad(f_rhs)(jnp.float64(r_val))) == pytest.approx(
                expected_grad, rel=1e-6
            )


# ---------------------------------------------------------------------------
# A14-12: rate_constants rejects combining with parameters and dynamic reactions
# ---------------------------------------------------------------------------


def test_a14_12_rate_constants_rejects_conflict_and_dynamic_reactions() -> None:
    m_static = cpp.parse_string("""begin model
begin parameters
  k 1.0
end parameters
begin molecule types
  A()
  B()
end molecule types
begin seed species
  A() 10
  B() 0
end seed species
begin reaction rules
  A() -> B() k
end reaction rules
end model""")

    with jax.enable_x64(True):
        with pytest.raises(ValueError, match="rate_constants.*parameters"):
            jax_ode.compile_rhs(
                m_static, rate_constants=jnp.array([5.0]), parameters={"k": 1.0}
            )
        with pytest.raises(ValueError, match="rate_constants.*parameters"):
            jax_ode.simulate_jax_ode(
                m_static,
                t_end=1.0,
                n_steps=10,
                rate_constants=jnp.array([5.0]),
                parameters={"k": 1.0},
            )

        # Mixed model: functional + static reactions must reject rate_constants override.
        m_mixed = cpp.parse_string("""begin model
begin parameters
  k2 0.5
end parameters
begin molecule types
  A()
  B()
  C()
end molecule types
begin seed species
  A() 10
  B() 5
  C() 0
end seed species
begin observables
  Molecules OA A()
end observables
begin functions
  f1() = 2.0 + 0.0 * OA
end functions
begin reaction rules
  A() -> B() f1()
  B() -> C() k2
end reaction rules
end model""")
        with pytest.raises(ValueError, match="rate_constants"):
            jax_ode.compile_rhs(m_mixed, rate_constants=jnp.array([99.0, 3.0]))

        # Dynamic time()-parameter reaction must also reject rate_constants override.
        m_dyn_param = cpp.parse_string("""begin model
begin parameters
  k0 0.5
  kdyn k0 * (1 + time())
end parameters
begin molecule types
  A()
  B()
end molecule types
begin seed species
  A() 10
  B() 0
end seed species
begin reaction rules
  A() -> B() kdyn
end reaction rules
end model""")
        with pytest.raises(ValueError, match="rate_constants"):
            jax_ode.compile_rhs(m_dyn_param, rate_constants=jnp.array([5.0]))

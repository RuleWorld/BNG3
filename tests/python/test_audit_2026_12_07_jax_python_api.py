"""Focused regression tests for 2026-12-07 audit findings in JAX ODE/SSA, BNGIR, and Python API."""

from __future__ import annotations

import json
import math
import os
import sys

if (
    sys.platform == "darwin"
    and "JAX_PLATFORMS" not in os.environ
    and "JAX_PLATFORM_NAME" not in os.environ
):
    os.environ["JAX_PLATFORMS"] = "cpu"

from click.testing import CliRunner
import numpy as np
import pytest

import bionetgen
from bionetgen import _bionetgen_cpp as cpp, bngir
from bionetgen.cli import main as cli_main
from bionetgen.core.notebook import BNGNotebook
from bionetgen.modelapi.sympy_odes import export_sympy_odes

# ---------------------------------------------------------------------------
# 1. JAX ODE unit-bearing compartment scaling under parameter overrides
# ---------------------------------------------------------------------------


def test_jax_ode_unit_bearing_compartment_parameter_override() -> None:
    jax = pytest.importorskip("jax")
    jnp = pytest.importorskip("jax.numpy")
    from bionetgen import jax_ode

    avo = 6.02214076e23
    bngl_bimol = f"""begin model
setOption("units", "strict")
setOption("NumberPerQuantityUnit", {avo!r})
begin units
  timeUnits = second
  substanceUnits = item
  volumeUnits = fL
  unit M_per_s = M^-1 * second^-1
end units
begin parameters
  V 2.0 [fL]
  k 1e6 [M_per_s]
end parameters
begin compartments
  cell 3 V [fL]
end compartments
begin molecule types
  A()
  B()
  C()
end molecule types
begin seed species
  @cell:A() 100 [item]
  @cell:B() 50 [item]
  @cell:C() 0 [item]
end seed species
begin reaction rules
  @cell:A() + @cell:B() -> @cell:C() k
end reaction rules
end model"""

    bngl_synth_conc = f"""begin model
setOption("units", "strict")
setOption("NumberPerQuantityUnit", {avo!r})
begin units
  timeUnits = second
  substanceUnits = item
  volumeUnits = fL
  unit M_per_s = M * second^-1
end units
begin parameters
  V 2.0 [fL]
  k 1e-9 [M_per_s]
end parameters
begin compartments
  cell 3 V [fL]
end compartments
begin molecule types
  A()
end molecule types
begin seed species
  @cell:A() 0 [item]
end seed species
begin reaction rules
  0 -> @cell:A() k
end reaction rules
end model"""

    bngl_synth_item = f"""begin model
setOption("units", "strict")
setOption("NumberPerQuantityUnit", {avo!r})
begin units
  timeUnits = second
  substanceUnits = item
  volumeUnits = fL
  unit item_per_s = item * second^-1
end units
begin parameters
  V 2.0 [fL]
  k 3.0 [item_per_s]
end parameters
begin compartments
  cell 3 V [fL]
end compartments
begin molecule types
  A()
end molecule types
begin seed species
  @cell:A() 0 [item]
end seed species
begin reaction rules
  0 -> @cell:A() k
end reaction rules
end model"""

    with jax.enable_x64(True):
        m_bi = cpp.parse_string(bngl_bimol)
        net_bi = cpp.generate_network(m_bi)
        y_bi = [100.0, 50.0, 0.0]
        cpp_bi_v2 = np.asarray(cpp._validation_ode_rhs(m_bi, net_bi, 0.0, y_bi))
        jax_bi_v2 = np.asarray(
            jax_ode.compile_rhs(m_bi, parameters={"V": 2.0})(0.0, jnp.asarray(y_bi))
        )
        np.testing.assert_allclose(jax_bi_v2, cpp_bi_v2, rtol=1e-12, atol=1e-12)

        m_bi4 = cpp.parse_string(bngl_bimol.replace("V 2.0 [fL]", "V 4.0 [fL]"))
        net_bi4 = cpp.generate_network(m_bi4)
        cpp_bi_v4 = np.asarray(cpp._validation_ode_rhs(m_bi4, net_bi4, 0.0, y_bi))
        jax_bi_v4 = np.asarray(
            jax_ode.compile_rhs(m_bi, parameters={"V": 4.0})(0.0, jnp.asarray(y_bi))
        )
        np.testing.assert_allclose(jax_bi_v4, cpp_bi_v4, rtol=1e-12, atol=1e-12)

        # Analytic derivative d(rate)/dV = -rate / V
        grad_bi_v = float(
            jax.grad(
                lambda v: jax_ode.compile_rhs(m_bi, parameters={"V": v})(
                    0.0, jnp.asarray(y_bi)
                )[2]
            )(jnp.float64(2.0))
        )
        assert grad_bi_v == pytest.approx(-cpp_bi_v2[2] / 2.0, rel=1e-10)

        m_sc = cpp.parse_string(bngl_synth_conc)
        net_sc = cpp.generate_network(m_sc)
        cpp_sc_v2 = np.asarray(cpp._validation_ode_rhs(m_sc, net_sc, 0.0, [0.0]))
        jax_sc_v2 = np.asarray(
            jax_ode.compile_rhs(m_sc, parameters={"V": 2.0})(0.0, jnp.asarray([0.0]))
        )
        np.testing.assert_allclose(jax_sc_v2, cpp_sc_v2, rtol=1e-12, atol=1e-12)

        jax_sc_v4 = np.asarray(
            jax_ode.compile_rhs(m_sc, parameters={"V": 4.0})(0.0, jnp.asarray([0.0]))
        )
        np.testing.assert_allclose(jax_sc_v4, 2.0 * cpp_sc_v2, rtol=1e-12, atol=1e-12)

        # Length-0 substance/time rate must remain invariant to compartment size changes.
        m_si = cpp.parse_string(bngl_synth_item)
        net_si = cpp.generate_network(m_si)
        cpp_si = np.asarray(cpp._validation_ode_rhs(m_si, net_si, 0.0, [0.0]))
        jax_si_v10 = np.asarray(
            jax_ode.compile_rhs(m_si, parameters={"V": 10.0})(0.0, jnp.asarray([0.0]))
        )
        np.testing.assert_allclose(jax_si_v10, cpp_si, rtol=1e-12, atol=1e-12)


# ---------------------------------------------------------------------------
# 2. Time-dependent and observable-dependent compartment volumes in JAX ODE
# ---------------------------------------------------------------------------


def test_jax_ode_dynamic_time_and_observable_compartment_volumes() -> None:
    jax = pytest.importorskip("jax")
    jnp = pytest.importorskip("jax.numpy")
    from bionetgen import jax_ode

    b_time = """begin model
begin parameters
  V0 2.0
  k 1.0
end parameters
begin compartments
  c1 3 V0*(1 + time())
end compartments
begin molecule types
  A()
  B()
  C()
end molecule types
begin seed species
  @c1:A() 10
  @c1:B() 5
  @c1:C() 0
end seed species
begin reaction rules
  @c1:A() + @c1:B() -> @c1:C() k
end reaction rules
end model"""

    b_param_dyn = """begin model
begin parameters
  V0 2.0
  Vdyn V0*(1 + 0.5*sin(time()))
  k 1.0
end parameters
begin compartments
  c1 3 Vdyn
end compartments
begin molecule types
  A()
  B()
  C()
end molecule types
begin seed species
  @c1:A() 10
  @c1:B() 5
  @c1:C() 0
end seed species
begin reaction rules
  @c1:A() + @c1:B() -> @c1:C() k
end reaction rules
end model"""

    with jax.enable_x64(True):
        m_t = cpp.parse_string(b_time)
        net_t = cpp.generate_network(m_t)
        y0 = [10.0, 5.0, 0.0]
        rhs_t = jax_ode.compile_rhs(m_t)
        rhs_t_ov = jax_ode.compile_rhs(m_t, parameters={"V0": 2.0})
        for tv in (0.0, 1.0, 3.0):
            cpp_v = np.asarray(cpp._validation_ode_rhs(m_t, net_t, tv, y0))
            np.testing.assert_allclose(
                np.asarray(rhs_t(tv, jnp.asarray(y0))), cpp_v, rtol=1e-12, atol=1e-12
            )
            np.testing.assert_allclose(
                np.asarray(rhs_t_ov(tv, jnp.asarray(y0))), cpp_v, rtol=1e-12, atol=1e-12
            )
        cpp_traj = cpp.simulate_ode(
            m_t, net_t, t_end=0.5, n_steps=100, atol=1e-12, rtol=1e-10
        )
        jax_traj = jax_ode.simulate_jax_ode(m_t, t_end=0.5, n_steps=200)
        np.testing.assert_allclose(
            jax_traj["concentrations"][-1],
            cpp_traj["concentrations"][-1],
            rtol=1e-5,
            atol=1e-6,
        )

        m_o = cpp.parse_string(b_param_dyn)
        net_o = cpp.generate_network(m_o)
        rhs_o = jax_ode.compile_rhs(m_o)
        rhs_o_ov = jax_ode.compile_rhs(m_o, parameters={"V0": 3.0})
        m_o3 = cpp.parse_string(b_param_dyn.replace("V0 2.0", "V0 3.0"))
        net_o3 = cpp.generate_network(m_o3)
        for tv in (0.0, 0.5, 1.2):
            cpp_o = np.asarray(cpp._validation_ode_rhs(m_o, net_o, tv, y0))
            np.testing.assert_allclose(
                np.asarray(rhs_o(tv, jnp.asarray(y0))), cpp_o, rtol=1e-12, atol=1e-12
            )
            cpp_o3 = np.asarray(cpp._validation_ode_rhs(m_o3, net_o3, tv, y0))
            np.testing.assert_allclose(
                np.asarray(rhs_o_ov(tv, jnp.asarray(y0))),
                cpp_o3,
                rtol=1e-12,
                atol=1e-12,
            )


# ---------------------------------------------------------------------------
# 3. Local functions and |local: bindings in JAX ODE
# ---------------------------------------------------------------------------


def test_jax_ode_local_functions_and_local_counts() -> None:
    jax = pytest.importorskip("jax")
    jnp = pytest.importorskip("jax.numpy")
    from bionetgen import jax_ode

    b_obs_local = """begin model
begin parameters
  k0 1.0
end parameters
begin molecule types
  A(s~u~p)
  B()
end molecule types
begin seed species
  A(s~u) 10
  B() 5
end seed species
begin observables
  Molecules OB B()
end observables
begin functions
  rate_fn(x) = k0 * (1 + OB)
end functions
begin reaction rules
  %x:A(s~u) -> %x:A(s~p) rate_fn(x)
end reaction rules
end model"""

    b_scoped_local = """begin model
begin parameters
  k0 2.0
end parameters
begin molecule types
  A(b,s~u~p)
  B(a)
end molecule types
begin seed species
  A(b!1,s~u).B(a!1) 10
  A(b,s~u) 4
end seed species
begin observables
  Molecules B_obs B()
end observables
begin functions
  cnt(x) = k0 * (1 + B_obs(x))
end functions
begin reaction rules
  %x:A(s~u) -> %x:A(s~p) cnt(x)
end reaction rules
end model"""

    with jax.enable_x64(True):
        m1 = cpp.parse_string(b_obs_local)
        net1 = cpp.generate_network(m1)
        y1 = [10.0, 5.0, 0.0]
        cpp_rhs1 = np.asarray(cpp._validation_ode_rhs(m1, net1, 0.0, y1))
        jax_rhs1 = np.asarray(jax_ode.compile_rhs(m1)(0.0, jnp.asarray(y1)))
        np.testing.assert_allclose(jax_rhs1, cpp_rhs1, rtol=1e-12, atol=1e-12)
        g1 = float(
            jax.grad(
                lambda k: jax_ode.compile_rhs(m1, parameters={"k0": k})(
                    0.0, jnp.asarray(y1)
                )[2]
            )(jnp.float64(1.0))
        )
        assert g1 == pytest.approx(60.0, rel=1e-12)

        m2 = cpp.parse_string(b_scoped_local)
        m2_5 = cpp.parse_string(b_scoped_local.replace("k0 2.0", "k0 5.0"))
        net2_5 = cpp.generate_network(m2_5)
        y2 = [10.0, 4.0, 0.0, 0.0]
        cpp_rhs2_5 = np.asarray(cpp._validation_ode_rhs(m2_5, net2_5, 0.0, y2))
        jax_rhs2_5 = np.asarray(
            jax_ode.compile_rhs(m2, parameters={"k0": 5.0})(0.0, jnp.asarray(y2))
        )
        np.testing.assert_allclose(jax_rhs2_5, cpp_rhs2_5, rtol=1e-12, atol=1e-12)


# ---------------------------------------------------------------------------
# 4. Logical XOR (^^) and 0-species models in JAX ODE & JAX SSA
# ---------------------------------------------------------------------------


def test_jax_ode_xor_operator_matches_cpp() -> None:
    jax = pytest.importorskip("jax")
    jnp = pytest.importorskip("jax.numpy")
    from bionetgen import jax_ode

    bngl = """begin model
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
  fxor() = (OA > 5) ^^ (OA > 20)
end functions
begin reaction rules
  0 -> B() fxor()
end reaction rules
end model"""

    with jax.enable_x64(True):
        m = cpp.parse_string(bngl)
        net = cpp.generate_network(m)
        rhs = jax_ode.compile_rhs(m)
        for a_val in (2.0, 10.0, 25.0):
            y = [a_val, 0.0]
            np.testing.assert_allclose(
                np.asarray(rhs(0.0, jnp.asarray(y))),
                cpp._validation_ode_rhs(m, net, 0.0, y),
                atol=1e-12,
            )


def test_jax_ode_and_jax_ssa_empty_species_model(tmp_path, monkeypatch) -> None:
    jax = pytest.importorskip("jax")
    jnp = pytest.importorskip("jax.numpy")
    from bionetgen import jax_ode, jax_ssa

    m = cpp.parse_string("""begin model
begin molecule types
end molecule types
begin seed species
end seed species
begin reaction rules
  0 -> 0 1.0
end reaction rules
end model""")

    with jax.enable_x64(True):
        rhs = jax_ode.compile_rhs(m)
        assert np.asarray(rhs(0.0, jnp.zeros((0,)))).shape == (0,)
        ode_res = jax_ode.simulate_jax_ode(m, t_end=1.0, n_steps=5)
        assert ode_res["concentrations"].shape == (6, 0)

        ssa_res = jax_ssa.simulate(m, batch_size=4, t_end=1.0, n_steps=5, base_seed=7)
        assert ssa_res["final_species"].shape == (4, 0)
        assert ssa_res["final_observables"].shape == (4, 0)

    # Empty-species reaction with file-backed tfun now succeeds in JAX ODE.
    (tmp_path / "tbl.dat").write_text("0 1\n1 2\n", encoding="utf-8")
    tfun_model = tmp_path / "tfun_empty.bngl"
    tfun_model.write_text(
        """begin model
begin molecule types
end molecule types
begin seed species
end seed species
begin functions
  f() = tfun("tbl.dat", time())
end functions
begin reaction rules
  0 -> 0 f()
end reaction rules
end model""",
        encoding="utf-8",
    )
    monkeypatch.chdir(tmp_path)
    m_tfun = cpp.parse_file(str(tfun_model))
    with jax.enable_x64(True):
        assert np.asarray(jax_ode.compile_rhs(m_tfun)(0.0, jnp.zeros((0,)))).shape == (
            0,
        )

    # Empty-species reaction with unsupported delay must still fail closed on compile_rhs.
    m_delay = cpp.parse_string(
        """begin model
begin molecule types
end molecule types
begin seed species
end seed species
begin functions
  f() = delay(1.0, 0.5)
end functions
begin reaction rules
  0 -> 0 f()
end reaction rules
end model"""
    )
    with pytest.raises(NotImplementedError, match="delay"):
        jax_ode.compile_rhs(m_delay)(0.0, jnp.zeros((0,)))


# ---------------------------------------------------------------------------
# 5. JAX SSA subnormal float32 step grid & base_seed validation
# ---------------------------------------------------------------------------


def test_jax_ssa_subnormal_float32_dt_and_base_seed_validation() -> None:
    jax = pytest.importorskip("jax")
    from bionetgen import jax_ssa

    m_fast = cpp.parse_string("""begin model
begin parameters
  k 1e35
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
begin reaction rules
  A() -> B() k
end reaction rules
end model""")

    with jax.enable_x64(False):
        with pytest.raises(OverflowError, match="float32"):
            jax_ssa.simulate(m_fast, batch_size=4, t_end=1e-37, n_steps=1000)

    with jax.enable_x64(True):
        res = jax_ssa.simulate(
            m_fast, batch_size=4, t_end=1e-35, n_steps=100, base_seed=11
        )
        assert res["total_events"] > 0

    m_simple = cpp.parse_string("""begin model
begin parameters
  k 1.0
end parameters
begin molecule types
  A()
end molecule types
begin seed species
  A() 5
end seed species
begin reaction rules
  A() -> 0 k
end reaction rules
end model""")

    for bad_seed in (True, 1.5):
        with pytest.raises(TypeError, match="base_seed"):
            jax_ssa.simulate(
                m_simple, batch_size=2, t_end=1.0, n_steps=2, base_seed=bad_seed
            )
    for bad_range_seed in (-1, 1 << 64):
        with pytest.raises(ValueError, match="base_seed"):
            jax_ssa.simulate(
                m_simple, batch_size=2, t_end=1.0, n_steps=2, base_seed=bad_range_seed
            )


# ---------------------------------------------------------------------------
# 6. BNGIR v0.2 operators (%, ^^), custom units, and security checks
# ---------------------------------------------------------------------------


def test_bngir_modulo_xor_and_custom_unit_definitions() -> None:
    for expr in ("OA % k", "(OA > 1) ^^ (OA > 10)"):
        m = bionetgen.BioNetGenModel(cpp.parse_string(f"""begin model
begin parameters
  k 3
end parameters
begin molecule types
  A()
end molecule types
begin seed species
  A() 7
end seed species
begin observables
  Molecules OA A()
end observables
begin functions
  f() = {expr}
end functions
begin reaction rules
  0 -> A() f()
end reaction rules
end model"""))
        ir = bngir.to_bngir(m, version="0.2")
        m_rt = bngir.from_bngir(ir)
        assert bngir.semantic_equal(m, m_rt, version="0.2")

    # Custom unit_definitions in begin units must resolve in semantic_equal.
    m_unit_1 = bionetgen.BioNetGenModel(cpp.parse_string("""begin model
setOption("units", "strict")
begin units
  timeUnits = second
  substanceUnits = item
  volumeUnits = fL
  unit um2 = um^2
  unit per_s = second^-1
end units
begin parameters
  Vec 10.0 [fL]
  Vpm 2.0 [um2]
  k 1.0 [per_s]
end parameters
begin compartments
  ec 3 Vec [fL]
  pm 2 Vpm ec [um2]
end compartments
begin molecule types
  A()
  B()
end molecule types
begin seed species
  @ec:A() 10 [item]
  @ec:B() 0 [item]
end seed species
begin reaction rules
  @ec:A() -> @ec:B() k
end reaction rules
end model"""))
    m_unit_rt = bngir.from_bngir(bngir.to_bngir(m_unit_1, version="0.2"))
    assert bngir.semantic_equal(m_unit_1, m_unit_rt, version="0.2")

    m_unit_diff = bionetgen.BioNetGenModel(cpp.parse_string("""begin model
setOption("units", "strict")
begin units
  timeUnits = second
  substanceUnits = item
  volumeUnits = fL
  unit um2 = um^2
  unit per_s = second^-1
end units
begin parameters
  Vec 10.0 [fL]
  Vpm 2.0 [um2]
  k 2.0 [per_s]
end parameters
begin compartments
  ec 3 Vec [fL]
  pm 2 Vpm ec [um2]
end compartments
begin molecule types
  A()
  B()
end molecule types
begin seed species
  @ec:A() 10 [item]
  @ec:B() 0 [item]
end seed species
begin reaction rules
  @ec:A() -> @ec:B() k
end reaction rules
end model"""))
    assert not bngir.semantic_equal(m_unit_1, m_unit_diff, version="0.2")


def test_bngir_security_positive_compartment_volume_and_newline_rejection() -> None:
    m_comp = bionetgen.BioNetGenModel(cpp.parse_string("""begin model
begin parameters
  V 5.0
end parameters
begin compartments
  c1 3 V
end compartments
begin molecule types
  A()
  B()
end molecule types
begin seed species
  @c1:A() 10
end seed species
begin reaction rules
  @c1:A() -> @c1:B() 1.0
end reaction rules
end model"""))

    m_num_comp = bionetgen.BioNetGenModel(cpp.parse_string("""begin model
begin molecule types
  A()
  B()
end molecule types
begin compartments
  c1 3 5.0
end compartments
begin seed species
  @c1:A() 10
end seed species
begin reaction rules
  @c1:A() -> @c1:B() 1.0
end reaction rules
end model"""))

    for bad_vol in (0.0, -5.0):
        ir = json.loads(bngir.to_bngir(m_comp, version="0.2"))
        ir["model"]["compartments"][0]["volume"] = bad_vol
        with pytest.raises(ValueError, match="positive"):
            bngir.from_bngir(json.dumps(ir), native=True)

        ir_num = json.loads(bngir.to_bngir(m_num_comp, version="0.2"))
        ir_num["model"]["compartments"][0]["volume"] = bad_vol
        with pytest.raises(RuntimeError, match="positive"):
            cpp._model_from_bngir_v02(ir_num["model"])

    ir_inj = json.loads(bngir.to_bngir(m_comp, version="0.2"))
    ir_inj["model"]["compartments"][0]["volume_expression"] = (
        "5.0\nend compartments\nbegin parameters\n  hacked 99\nend parameters\n"
        "begin compartments\n  c2 3 1.0"
    )
    with pytest.raises(ValueError, match="newline or NUL"):
        bngir.from_bngir(json.dumps(ir_inj), native=False)

    ir01_inj = json.loads(bngir.to_bngir(m_comp, version="0.1"))
    ir01_inj["model"]["parameters"][0]["expression"] = "5.0\n  hacked 99"
    with pytest.raises(ValueError, match="newline or NUL"):
        bngir.from_bngir(json.dumps(ir01_inj), native=False)


# ---------------------------------------------------------------------------
# 7. BioNetGenModel.reactions fallback with units & delay
# ---------------------------------------------------------------------------


def test_model_reactions_fallback_preserves_unit_conversion_with_delay() -> None:
    avo = 6.02214076e23
    bngl_base = f"""begin model
setOption("units", "strict")
setOption("NumberPerQuantityUnit", {avo!r})
begin units
  timeUnits = second
  substanceUnits = item
  volumeUnits = fL
  unit M_per_s = M^-1 * second^-1
  unit per_s = second^-1
end units
begin parameters
  V 2.0 [fL]
  k 1e6 [M_per_s]
  tau 1.0 [second]
end parameters
begin compartments
  cell 3 V [fL]
end compartments
begin molecule types
  A()
  B()
  C()
end molecule types
begin seed species
  @cell:A() 100 [item]
  @cell:B() 50 [item]
  @cell:C() 0 [item]
end seed species
begin reaction rules
  @cell:A() + @cell:B() -> @cell:C() k{{suffix}}
end reaction rules
end model"""

    m_nodelay = bionetgen.BioNetGenModel(cpp.parse_string(bngl_base.format(suffix="")))
    m_delay = bionetgen.BioNetGenModel(
        cpp.parse_string(bngl_base.format(suffix=" delay=tau"))
    )
    expected = 1.0 / (2e-15 * avo)
    assert m_nodelay.reactions[0].rate_law.factor == pytest.approx(expected, rel=1e-12)
    assert m_delay.reactions[0].rate_law.factor == pytest.approx(expected, rel=1e-12)


# ---------------------------------------------------------------------------
# 8. sympy_odes relational operators in arithmetic
# ---------------------------------------------------------------------------


@pytest.mark.parametrize(
    ("expr", "a_values"),
    [
        ("2 * (OA == 10)", (10.0, 5.0)),
        ("2 + (OA > 0)", (10.0, 0.0)),
        ("-(OA > 0)", (10.0, 0.0)),
        ("2 * ((OA > 0) == (OB > 0))", (10.0, 0.0)),
    ],
)
def test_sympy_odes_bare_relational_arithmetic_matches_cpp(
    tmp_path, expr: str, a_values: tuple[float, ...]
) -> None:
    sp = pytest.importorskip("sympy")

    p = tmp_path / "rel_arith.bngl"
    p.write_text(
        f"""begin model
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
  Molecules OB B()
end observables
begin functions
  f() = {expr}
end functions
begin reaction rules
  A() -> B() f()
end reaction rules
end model""",
        encoding="utf-8",
    )
    sym = export_sympy_odes(str(p))
    m = cpp.parse_file(str(p))
    net = cpp.generate_network(m)
    fn = sp.lambdify((sym.t, *sym.species), sym.odes, modules="numpy")
    for a0 in a_values:
        y = [a0, 3.0]
        cpp_rhs = cpp._validation_ode_rhs(m, net, 0.0, y)
        sym_rhs = [float(v) for v in fn(0.0, *y)]
        np.testing.assert_allclose(sym_rhs, cpp_rhs, rtol=1e-12, atol=1e-12)


# ---------------------------------------------------------------------------
# 9. CLI notebook and BNGNotebook single-pass INPUT_ARG replacement
# ---------------------------------------------------------------------------


def test_cli_and_bngnotebook_input_arg_in_path(tmp_path) -> None:
    arg_dir = tmp_path / "INPUT_ARG"
    arg_dir.mkdir()
    m_path = arg_dir / "model.bngl"
    m_path.write_text(
        "begin model\nbegin parameters\n  k 1\nend parameters\nend model\n",
        encoding="utf-8",
    )
    out_nb = tmp_path / "out.ipynb"
    res = CliRunner().invoke(
        cli_main, ["notebook", "-i", str(m_path), "-o", str(out_nb)]
    )
    assert res.exit_code == 0, res.output
    nb = json.loads(out_nb.read_text(encoding="utf-8"))
    resolved = str(m_path.resolve()).replace("\\", "/")
    assert (
        nb["cells"][2]["source"][0].strip() == f'model = bionetgen.load("{resolved}")'
    )

    tpl = tmp_path / "tpl.ipynb"
    tpl.write_text(
        json.dumps(
            {
                "cells": [
                    {
                        "cell_type": "code",
                        "source": ['m = bionetgen.load("INPUT_ARG")\n'],
                    }
                ]
            }
        ),
        encoding="utf-8",
    )
    nb_out = tmp_path / "direct.ipynb"
    BNGNotebook(str(tpl), INPUT_ARG=resolved).write(str(nb_out))
    direct_nb = json.loads(nb_out.read_text(encoding="utf-8"))
    assert (
        direct_nb["cells"][0]["source"][0].strip()
        == f'm = bionetgen.load("{resolved}")'
    )

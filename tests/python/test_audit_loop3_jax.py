"""Optional-JAX regression tests for Loop 3 audit bugs in JAX ODE."""

from __future__ import annotations

import math
import os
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
pytest.importorskip("jaxlib")

from bionetgen import _bionetgen_cpp as cpp
from bionetgen.jax_ode import simulate_jax_ode
from bionetgen.model import BioNetGenModel


def _load_bngl(source: str) -> BioNetGenModel:
    return BioNetGenModel(cpp.parse_string(source))


def test_l3_12_02_jax_ode_rule_label_collision_forward_and_grad() -> None:
    # Case A: unnamed dynamic rule 0 (canonical name R1) + rule 1 labeled R1:
    b_no_override = """
begin model
begin parameters
  k1 1.0
  k2 0.2
end parameters
begin molecule types
  A()
  B()
  C()
end molecule types
begin seed species
  A() 10
  B() 0
  C() 0
end seed species
begin observables
  Molecules A_obs A()
end observables
begin functions
  f1() = k1 * (1 + 0.01 * A_obs)
end functions
begin reaction rules
  A() -> B() f1()
  R1: B() -> C() k2
end reaction rules
end model
"""
    m1 = _load_bngl(b_no_override)
    n1 = m1.generate_network()
    y_cv1 = np.asarray(
        cpp.simulate_ode(m1._model, n1, t_end=1.0, n_steps=200, atol=1e-12, rtol=1e-10)[
            "concentrations"
        ]
    )[-1]
    y_jx1 = np.asarray(simulate_jax_ode(m1, t_end=1.0, n_steps=200)["concentrations"])[
        -1
    ]
    np.testing.assert_allclose(y_jx1, y_cv1, rtol=1e-4, atol=1e-5)

    # Case B: duplicate rule labels R1: with parameter overrides and jax.grad
    b_dup = """
begin model
begin parameters
  k1 0.3
  k2 0.7
end parameters
begin molecule types
  A()
  B()
  C()
end molecule types
begin seed species
  A() 10
  B() 0
  C() 0
end seed species
begin observables
  Molecules C_obs C()
end observables
begin reaction rules
  R1: A() -> B() k1
  R1: B() -> C() k2
end reaction rules
end model
"""
    m2 = _load_bngl(b_dup)
    m2_oracle = _load_bngl(b_dup)
    m2_oracle.set_parameter("k1", 1.0)
    m2_oracle.set_parameter("k2", 0.4)
    y_cv2 = np.asarray(
        cpp.simulate_ode(
            m2_oracle._model,
            m2_oracle.generate_network(),
            t_end=1.0,
            n_steps=200,
            atol=1e-12,
            rtol=1e-10,
        )["concentrations"]
    )[-1]
    y_jx2 = np.asarray(
        simulate_jax_ode(m2, t_end=1.0, n_steps=200, parameters={"k1": 1.0, "k2": 0.4})[
            "concentrations"
        ]
    )[-1]
    np.testing.assert_allclose(y_jx2, y_cv2, rtol=1e-4, atol=1e-5)

    def loss(k1_val):
        r = simulate_jax_ode(
            m2,
            t_end=1.0,
            n_steps=200,
            parameters={"k1": k1_val, "k2": 0.4},
            return_jax=True,
        )
        return jax.numpy.sum(r["concentrations"][-1] ** 2)

    g_jax = float(jax.grad(loss)(1.0))

    def oracle_loss(k1_val: float) -> float:
        mo = _load_bngl(b_dup)
        mo.set_parameter("k1", k1_val)
        mo.set_parameter("k2", 0.4)
        ro = cpp.simulate_ode(
            mo._model,
            mo.generate_network(),
            t_end=1.0,
            n_steps=200,
            atol=1e-12,
            rtol=1e-10,
        )
        return float(np.sum(np.asarray(ro["concentrations"])[-1] ** 2))

    eps = 1e-4
    g_fd = (oracle_loss(1.0 + eps) - oracle_loss(1.0 - eps)) / (2.0 * eps)
    assert math.isclose(g_jax, g_fd, rel_tol=1e-3)


def test_l3_12_09_jax_ode_rejects_unknown_parameter_keys() -> None:
    b = """
begin model
begin parameters
  k 0.5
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
end model
"""
    m = _load_bngl(b)
    with pytest.raises(ValueError, match="Unknown parameter name"):
        simulate_jax_ode(m, t_end=1.0, n_steps=20, parameters={"k_typo": 999.0})
    with pytest.raises(ValueError, match="Unknown parameter index"):
        simulate_jax_ode(m, t_end=1.0, n_steps=20, parameters={99: 1.0})


def test_l3_01_02_jax_ode_three_reactant_mm_sums_enzymes() -> None:
    b = """
begin model
begin parameters
  kcat 0.05
  Km 20.0
end parameters
begin molecule types
  S()
  E1()
  E2()
  P()
end molecule types
begin seed species
  S() 200
  E1() 50
  E2() 40
  P() 0
end seed species
begin observables
  Molecules P_tot P()
end observables
begin reaction rules
  S() + E1() + E2() -> P() + E1() + E2() MM(kcat, Km)
end reaction rules
end model
"""
    m = _load_bngl(b)
    ode_p = float(
        m.simulate(
            method="ode", t_end=2.0, n_steps=20, rtol=1e-9, atol=1e-12
        ).observables["P_tot"][-1]
    )
    jax_p = float(simulate_jax_ode(m, t_end=2.0, n_steps=400)["concentrations"][-1, 3])
    assert math.isclose(jax_p, ode_p, rel_tol=1e-4)

    g_kcat = float(
        jax.grad(
            lambda k: simulate_jax_ode(
                m,
                t_end=2.0,
                n_steps=400,
                parameters={"kcat": k},
                return_jax=True,
            )["concentrations"][-1, 3]
        )(0.05)
    )
    m_hi = _load_bngl(b)
    m_hi.set_parameter("kcat", 0.05 + 1e-4)
    m_lo = _load_bngl(b)
    m_lo.set_parameter("kcat", 0.05 - 1e-4)
    p_hi = float(
        m_hi.simulate(
            method="ode", t_end=2.0, n_steps=20, rtol=1e-9, atol=1e-12
        ).observables["P_tot"][-1]
    )
    p_lo = float(
        m_lo.simulate(
            method="ode", t_end=2.0, n_steps=20, rtol=1e-9, atol=1e-12
        ).observables["P_tot"][-1]
    )
    g_fd = (p_hi - p_lo) / 2e-4
    assert math.isclose(g_kcat, g_fd, rel_tol=1e-3)

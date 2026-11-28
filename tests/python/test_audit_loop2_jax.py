"""Optional-JAX regression tests for Loop 2 audit bugs in JAX ODE and JAX SSA."""

from __future__ import annotations

import math
import os
import sys
from pathlib import Path

if (
    sys.platform == "darwin"
    and "JAX_PLATFORMS" not in os.environ
    and "JAX_PLATFORM_NAME" not in os.environ
):
    os.environ["JAX_PLATFORMS"] = "cpu"

import pytest

jax = pytest.importorskip("jax")
pytest.importorskip("jaxlib")

import bionetgen
from bionetgen import jax_ssa
from bionetgen.jax_ode import simulate_jax_ode
from bionetgen.model import BioNetGenModel, _cpp


def _load_bngl(source: str) -> BioNetGenModel:
    return BioNetGenModel(_cpp.parse_string(source))


def _load_sbml_algebraic(tmp_path: Path) -> BioNetGenModel:
    sbml_alg = """<?xml version="1.0" encoding="UTF-8"?>
<sbml xmlns="http://www.sbml.org/sbml/level3/version2/core" level="3" version="2">
  <model id="alg_test">
    <listOfCompartments>
      <compartment id="C" spatialDimensions="3" size="1" constant="true"/>
    </listOfCompartments>
    <listOfSpecies>
      <species id="X" compartment="C" initialAmount="10" hasOnlySubstanceUnits="true" boundaryCondition="false" constant="false"/>
      <species id="Y" compartment="C" initialAmount="2" hasOnlySubstanceUnits="true" boundaryCondition="false" constant="false"/>
    </listOfSpecies>
    <listOfParameters>
      <parameter id="k" value="1" constant="true"/>
    </listOfParameters>
    <listOfRules>
      <algebraicRule>
        <math xmlns="http://www.w3.org/1998/Math/MathML">
          <apply><minus/>
            <apply><plus/><apply><power/><ci>Y</ci><cn>3</cn></apply><ci>Y</ci></apply>
            <ci>X</ci>
          </apply>
        </math>
      </algebraicRule>
    </listOfRules>
    <listOfReactions>
      <reaction id="r1" reversible="false">
        <listOfReactants><speciesReference species="X" stoichiometry="1" constant="true"/></listOfReactants>
        <kineticLaw>
          <math xmlns="http://www.w3.org/1998/Math/MathML">
            <apply><times/><ci>k</ci><ci>X</ci></apply>
          </math>
        </kineticLaw>
      </reaction>
    </listOfReactions>
  </model>
</sbml>
"""
    sbml_path = tmp_path / "alg_rule.xml"
    sbml_path.write_text(sbml_alg, encoding="utf-8")
    return bionetgen.from_sbml(str(sbml_path))


def test_l2_12_05_jax_ode_parameter_dependent_seed_amounts_and_grad() -> None:
    b_seed = """
begin model
begin parameters
  k 1.0
  A0 10.0
  B0 3*A0
end parameters
begin molecule types
  A()
  B()
end molecule types
begin seed species
  A() A0
  B() B0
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
    m = _load_bngl(b_seed)
    res = simulate_jax_ode(m, t_end=1.0, n_steps=200, parameters={"A0": 50.0})
    assert math.isclose(float(res["concentrations"][0, 0]), 50.0, rel_tol=1e-5)
    assert math.isclose(float(res["concentrations"][0, 1]), 150.0, rel_tol=1e-5)
    expected_a1 = 50.0 * math.exp(-1.0)
    expected_b1 = 150.0 + 50.0 * (1.0 - math.exp(-1.0))
    assert math.isclose(float(res["concentrations"][-1, 0]), expected_a1, rel_tol=1e-4)
    assert math.isclose(float(res["concentrations"][-1, 1]), expected_b1, rel_tol=1e-4)

    grad_a = float(
        jax.grad(
            lambda a0: simulate_jax_ode(
                m, t_end=1.0, n_steps=200, parameters={"A0": a0}, return_jax=True
            )["concentrations"][-1, 0]
        )(10.0)
    )
    grad_b = float(
        jax.grad(
            lambda a0: simulate_jax_ode(
                m, t_end=1.0, n_steps=200, parameters={"A0": a0}, return_jax=True
            )["concentrations"][-1, 1]
        )(10.0)
    )
    assert math.isclose(grad_a, math.exp(-1.0), rel_tol=1e-4)
    assert math.isclose(grad_b, 3.0 + (1.0 - math.exp(-1.0)), rel_tol=1e-4)


def test_l2_12_06_jax_ode_parameter_dependent_compartment_volume_and_grad() -> None:
    b_vol = """
begin model
begin parameters
  V 1.0
  k 1.0
end parameters
begin compartments
  C 3 V
end compartments
begin molecule types
  A()
  B()
end molecule types
begin seed species
  @C:A() 10
  @C:B() 10
end seed species
begin observables
  Molecules A_obs @C:A()
end observables
begin reaction rules
  @C:A() + @C:B() -> 0 k
end reaction rules
end model
"""
    mv = _load_bngl(b_vol)
    t_end = 0.5
    v_override = 10.0
    res_jax = simulate_jax_ode(
        mv, t_end=t_end, n_steps=400, parameters={"V": v_override}
    )
    a_jax = float(res_jax["concentrations"][-1, 0])
    a_exact = 10.0 / (1.0 + (1.0 / v_override) * 10.0 * t_end)
    assert math.isclose(a_jax, a_exact, rel_tol=1e-4)

    grad_v = float(
        jax.grad(
            lambda v: simulate_jax_ode(
                mv, t_end=t_end, n_steps=400, parameters={"V": v}, return_jax=True
            )["concentrations"][-1, 0]
        )(1.0)
    )
    expected_grad_v = (10.0**2 * 1.0 * t_end) / ((1.0 + 1.0 * 10.0 * t_end) ** 2)
    assert math.isclose(grad_v, expected_grad_v, rel_tol=1e-4)

    b_synth = """
begin model
begin parameters
  V 1.0
  k 2.0
end parameters
begin compartments
  C 3 V
end compartments
begin molecule types
  A()
end molecule types
begin seed species
  @C:A() 0
end seed species
begin observables
  Molecules A_obs @C:A()
end observables
begin reaction rules
  0 -> @C:A() k
end reaction rules
end model
"""
    ms = _load_bngl(b_synth)
    res_s = simulate_jax_ode(ms, t_end=1.0, n_steps=50, parameters={"V": 4.0})
    assert math.isclose(float(res_s["concentrations"][-1, 0]), 8.0, rel_tol=1e-6)
    grad_s = float(
        jax.grad(
            lambda v: simulate_jax_ode(
                ms, t_end=1.0, n_steps=50, parameters={"V": v}, return_jax=True
            )["concentrations"][-1, 0]
        )(4.0)
    )
    assert math.isclose(grad_s, 2.0, rel_tol=1e-6)


def test_l2_12_07_jax_ode_accepts_integer_initial_state() -> None:
    b = """
begin model
begin parameters
  k 1.0
end parameters
begin molecule types
  A()
  B()
end molecule types
begin seed species
  A() 10
end seed species
begin reaction rules
  A() -> B() k
end reaction rules
end model
"""
    m = _load_bngl(b)
    res = simulate_jax_ode(m, t_end=1.0, n_steps=100, initial_state=[10, 0])
    assert math.isclose(
        float(res["concentrations"][-1, 0]), 10.0 * math.exp(-1.0), rel_tol=1e-6
    )


def test_l2_12_08_jax_ssa_and_batch_ssa_fail_closed_on_algebraic_rules(
    tmp_path: Path,
) -> None:
    # Always verify algebraic-rule fail-closed behavior directly (no optional
    # python-libsbml required, so Optional JAX CPU CI executes the full check).
    bngl_alg = """
begin model
begin parameters
  k 1.0
end parameters
begin molecule types
  X()
  Y()
end molecule types
begin seed species
  X() 10
  Y() 2
end seed species
begin observables
  Species X_amt X()
  Species Y_amt Y()
end observables
begin reaction rules
  X() -> 0 k
end reaction rules
end model
"""
    m_direct = bionetgen.BioNetGenModel(
        bionetgen._bionetgen_cpp.parse_string(bngl_alg),
        algebraic_rules=[("Y_amt", "(Y_amt^3 + Y_amt) - X_amt")],
    )
    for model in (m_direct,):
        with pytest.raises(NotImplementedError, match="algebraic rules"):
            jax_ssa.simulate(model, batch_size=8, t_end=1.0, n_steps=5, base_seed=42)
        with pytest.raises(ValueError, match="algebraic rules"):
            model.simulate_batch_ssa(
                batch_size=8, t_end=1.0, n_steps=5, base_seed=42, backend="cpu"
            )

    try:
        __import__("libsbml")
    except ImportError:
        return

    m_alg = _load_sbml_algebraic(tmp_path)

    with pytest.raises(NotImplementedError, match="algebraic rules"):
        jax_ssa.simulate(m_alg, batch_size=8, t_end=1.0, n_steps=5, base_seed=42)

    with pytest.raises(ValueError, match="algebraic rules"):
        m_alg.simulate_batch_ssa(
            batch_size=8, t_end=1.0, n_steps=5, base_seed=42, backend="cpu"
        )

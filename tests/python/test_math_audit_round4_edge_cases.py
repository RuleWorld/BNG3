"""Regression tests for Round 4 mathematical & numerical edge-case audit."""

from __future__ import annotations

import xml.etree.ElementTree as ET

import numpy as np
import pytest

import bionetgen
from bionetgen import _bionetgen_cpp as cpp
from bionetgen.atomizer.modern.arrays import (
    ArraysFlatteningError,
    MATHML_NAMESPACE,
    _eval_static_value,
)


def _mathml(xml_fragment: str) -> ET.Element:
    return ET.fromstring(f'<math xmlns="{MATHML_NAMESPACE}">{xml_fragment}</math>')


def test_sbml_reader_unit_multiplier_scale_no_premature_underflow_and_strict_parse(
    tmp_path,
):
    sbml_ok = """<?xml version="1.0" encoding="UTF-8"?>
<sbml xmlns="http://www.sbml.org/sbml/level3/version2/core" level="3" version="2">
  <model id="unit_scale_ok">
    <listOfUnitDefinitions>
      <unitDefinition id="scaled_time">
        <listOfUnits>
          <unit kind="second" exponent="1" scale="-400" multiplier="1e200"/>
        </listOfUnits>
      </unitDefinition>
    </listOfUnitDefinitions>
    <listOfCompartments>
      <compartment id="c" spatialDimensions="3" size="1" constant="true"/>
    </listOfCompartments>
    <listOfSpecies>
      <species id="A" compartment="c" initialAmount="1" hasOnlySubstanceUnits="true"
               boundaryCondition="false" constant="false"/>
    </listOfSpecies>
  </model>
</sbml>
"""
    ok_path = tmp_path / "unit_ok.xml"
    ok_path.write_text(sbml_ok, encoding="utf-8")
    res_ok = cpp.io.read_sbml(str(ok_path))
    assert res_ok["success"] is True

    bad_path = tmp_path / "unit_bad.xml"
    bad_path.write_text(
        sbml_ok.replace('scale="-400"', 'scale="2.5"'), encoding="utf-8"
    )
    res_bad = cpp.io.read_sbml(str(bad_path))
    assert res_bad["success"] is False
    assert "multiplier/scale is invalid" in res_bad["error"]


def test_mdl_and_ssc_writers_reject_nonfinite_parameters(tmp_path):
    for action in ("writeMdl()", "writeSSC()"):
        bngl = f"""
begin model
begin parameters
  k 1/0
end parameters
begin molecule types
  A()
end molecule types
begin seed species
  A() 10
end seed species
begin reaction rules
  A() -> 0 1.0
end reaction rules
end model
generate_network({{overwrite=>1}})
{action}
"""
        bngl_path = tmp_path / f"nonfinite_{action[:-2]}.bngl"
        bngl_path.write_text(bngl, encoding="utf-8")
        with pytest.raises((RuntimeError, Exception), match="finite"):
            bionetgen.run(str(bngl_path), out=str(tmp_path), suppress=True)


def test_arrays_static_boolean_operators_short_circuit():
    # (0 != 0) and ((10 / 0) == 1) -> must short-circuit to False without div-by-zero
    and_expr = _mathml("""
        <apply>
          <and/>
          <apply><neq/><cn type="integer">0</cn><cn type="integer">0</cn></apply>
          <apply><eq/><apply><divide/><cn type="integer">10</cn><cn type="integer">0</cn></apply><cn type="integer">1</cn></apply>
        </apply>
        """)
    assert _eval_static_value(and_expr, {}, {}, {}, {}) is False

    # (1 == 1) or ((10 / 0) == 1) -> must short-circuit to True without div-by-zero
    or_expr = _mathml("""
        <apply>
          <or/>
          <apply><eq/><cn type="integer">1</cn><cn type="integer">1</cn></apply>
          <apply><eq/><apply><divide/><cn type="integer">10</cn><cn type="integer">0</cn></apply><cn type="integer">1</cn></apply>
        </apply>
        """)
    assert _eval_static_value(or_expr, {}, {}, {}, {}) is True

    # implies(false, (10 / 0) == 1) -> must short-circuit to True
    imp_expr = _mathml("""
        <apply>
          <implies/>
          <false/>
          <apply><eq/><apply><divide/><cn type="integer">10</cn><cn type="integer">0</cn></apply><cn type="integer">1</cn></apply>
        </apply>
        """)
    assert _eval_static_value(imp_expr, {}, {}, {}, {}) is True

    # Non-short-circuited div-by-zero still fails closed
    and_fail = _mathml("""
        <apply>
          <and/>
          <true/>
          <apply><eq/><apply><divide/><cn type="integer">10</cn><cn type="integer">0</cn></apply><cn type="integer">1</cn></apply>
        </apply>
        """)
    with pytest.raises(ArraysFlatteningError, match="Division by zero"):
        _eval_static_value(and_fail, {}, {}, {}, {})


def test_jax_ssa_rejects_bool_arguments_and_uses_float64_summary_stats(tmp_path):
    from bionetgen import jax_ssa

    if not jax_ssa._JAX_AVAILABLE:
        pytest.skip("JAX not installed")

    bngl_path = tmp_path / "jax_ssa_test.bngl"
    bngl_path.write_text(
        """
begin model
begin parameters
  k 0.5
end parameters
begin molecule types
  A()
end molecule types
begin seed species
  A() 100
end seed species
begin observables
  Molecules A_tot A()
end observables
begin reaction rules
  A() -> 0 k
end reaction rules
end model
""",
        encoding="utf-8",
    )
    model = bionetgen.load(str(bngl_path))
    with pytest.raises(TypeError, match="batch_size"):
        jax_ssa.simulate(model, batch_size=True, t_end=1.0, n_steps=2)
    with pytest.raises(TypeError, match="n_steps"):
        jax_ssa.simulate(model, batch_size=2, t_end=1.0, n_steps=True)
    with pytest.raises(TypeError, match="max_steps"):
        jax_ssa.simulate(model, batch_size=2, t_end=1.0, n_steps=2, max_steps=True)

    res = jax_ssa.simulate(model, batch_size=8, t_end=1.0, n_steps=4, base_seed=123)
    assert res["observable_means"]["A_tot"].dtype == np.float64
    assert res["observable_stds"]["A_tot"].dtype == np.float64
    assert isinstance(res["total_events"], int)

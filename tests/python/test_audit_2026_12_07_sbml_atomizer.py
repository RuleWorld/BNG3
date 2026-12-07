"""Regression tests for SBML/Atomizer semantic and precision defects (2026-12-07)."""

from __future__ import annotations

import math
from pathlib import Path

import pytest

import bionetgen
from bionetgen.atomizer.modern import Atomizer


def _run_bngl(
    bngl: str,
    tmp_path: Path,
    *,
    method: str = "ode",
    t_end: float = 2.0,
    n_steps: int = 20,
) -> tuple[list[str], list[dict[str, float]]]:
    if "begin actions" not in bngl:
        bngl += (
            "\nbegin actions\n"
            "  generate_network({overwrite=>1})\n"
            f'  simulate({{method=>"{method}", t_end=>{t_end}, '
            f"n_steps=>{n_steps}, seed=>1}})\n"
            "end actions\n"
        )
    bngl = bngl.replace(
        "simulate({",
        "simulate({print_functions=>1, atol=>1e-12, rtol=>1e-10, ",
    )
    model_path = tmp_path / "model.bngl"
    model_path.write_text(bngl, encoding="utf-8")
    bionetgen.load(str(model_path)).execute()
    lines = (tmp_path / "model.gdat").read_text(encoding="utf-8").splitlines()
    cols = lines[0].lstrip("#").split()
    rows = [
        dict(zip(cols, [float(val) for val in line.split()]))
        for line in lines[1:]
        if line.strip() and not line.startswith("#")
    ]
    return cols, rows


def test_local_parameter_shadows_global_display_alias(tmp_path: Path):
    """A reaction localParameter must shadow a global parameter's name/alias."""

    roadrunner = pytest.importorskip("roadrunner")
    xml = """<?xml version="1.0" encoding="UTF-8"?>
<sbml xmlns="http://www.sbml.org/sbml/level3/version2/core" level="3" version="2">
  <model id="local_shadow">
    <listOfCompartments><compartment id="c" size="1" constant="true"/></listOfCompartments>
    <listOfParameters><parameter id="k_g" name="k" value="100" constant="true"/></listOfParameters>
    <listOfSpecies>
      <species id="A" compartment="c" initialAmount="10" hasOnlySubstanceUnits="true"
               boundaryCondition="false" constant="false"/>
    </listOfSpecies>
    <listOfReactions>
      <reaction id="r1" reversible="false">
        <listOfReactants><speciesReference species="A" stoichiometry="1" constant="true"/></listOfReactants>
        <kineticLaw>
          <math xmlns="http://www.w3.org/1998/Math/MathML"><apply><times/><ci>k</ci><ci>A</ci></apply></math>
          <listOfLocalParameters><localParameter id="k" value="1"/></listOfLocalParameters>
        </kineticLaw>
      </reaction>
    </listOfReactions>
  </model>
</sbml>"""
    rr = roadrunner.RoadRunner(xml)
    rr_res = rr.simulate(0.0, 2.0, 21)
    expected = 10.0 * math.exp(-2.0)

    res = Atomizer(atomize=False, quiet_mode=True).atomize(xml)
    assert res.success, res.error
    _cols, rows = _run_bngl(res.bngl, tmp_path)

    assert math.isclose(rows[-1]["A"], expected, rel_tol=1e-6, abs_tol=1e-7)
    assert math.isclose(rows[-1]["A"], float(rr_res[-1][1]), rel_tol=1e-6, abs_tol=1e-7)


def test_zero_switch_fast_reaction_conserves_pool_with_slow_source_and_stoichiometry(
    tmp_path: Path,
):
    """_reduce_zero_switch preserves T = nu_P*n_R + nu_R*n_P across on/off toggles."""

    xml = """<?xml version="1.0" encoding="UTF-8"?>
<sbml xmlns="http://www.sbml.org/sbml/level3/version1/core" level="3" version="1">
  <model id="zs_nonunit_slow">
    <listOfCompartments><compartment id="c" size="1" constant="true"/></listOfCompartments>
    <listOfParameters><parameter id="k" value="0" constant="false"/></listOfParameters>
    <listOfSpecies>
      <species id="S1" compartment="c" initialAmount="0" hasOnlySubstanceUnits="true"
               boundaryCondition="false" constant="false"/>
      <species id="S2" compartment="c" initialAmount="1" hasOnlySubstanceUnits="true"
               boundaryCondition="false" constant="false"/>
    </listOfSpecies>
    <listOfReactions>
      <reaction id="rf" reversible="false" fast="true">
        <listOfReactants><speciesReference species="S1" stoichiometry="1" constant="true"/></listOfReactants>
        <listOfProducts><speciesReference species="S2" stoichiometry="2" constant="true"/></listOfProducts>
        <kineticLaw><math xmlns="http://www.w3.org/1998/Math/MathML"><apply><times/><ci>k</ci><ci>S1</ci></apply></math></kineticLaw>
      </reaction>
      <reaction id="slow_in" reversible="false" fast="false">
        <listOfProducts><speciesReference species="S1" stoichiometry="1" constant="true"/></listOfProducts>
        <kineticLaw><math xmlns="http://www.w3.org/1998/Math/MathML"><cn>1</cn></math></kineticLaw>
      </reaction>
    </listOfReactions>
    <listOfEvents>
      <event id="E0" useValuesFromTriggerTime="true">
        <trigger initialValue="false" persistent="true">
          <math xmlns="http://www.w3.org/1998/Math/MathML">
            <apply><geq/><csymbol definitionURL="http://www.sbml.org/sbml/symbols/time">time</csymbol><cn>0.5</cn></apply>
          </math>
        </trigger>
        <listOfEventAssignments>
          <eventAssignment variable="k"><math xmlns="http://www.w3.org/1998/Math/MathML"><cn>1</cn></math></eventAssignment>
        </listOfEventAssignments>
      </event>
      <event id="E1" useValuesFromTriggerTime="true">
        <trigger initialValue="false" persistent="true">
          <math xmlns="http://www.w3.org/1998/Math/MathML">
            <apply><geq/><csymbol definitionURL="http://www.sbml.org/sbml/symbols/time">time</csymbol><cn>1.5</cn></apply>
          </math>
        </trigger>
        <listOfEventAssignments>
          <eventAssignment variable="k"><math xmlns="http://www.w3.org/1998/Math/MathML"><cn>0</cn></math></eventAssignment>
        </listOfEventAssignments>
      </event>
    </listOfEvents>
  </model>
</sbml>"""
    res = Atomizer(atomize=False, quiet_mode=True, t_end=2.0, n_steps=20).atomize(xml)
    assert res.success, res.error
    cols, rows = _run_bngl(res.bngl, tmp_path)
    s2_col = "S2()" if "S2()" in cols else "S2"

    # Analytic trajectory:
    # [0, 0.5): k=0 => S1=t, S2=1.0
    # [0.5, 1.5): k=1 => S1=0, S2=1 + 2*t
    # [1.5, 2.0]: k=0 => S1=t - 1.5, S2=4.0
    by_time_last: dict[float, dict[str, float]] = {}
    for row in rows:
        by_time_last[round(row["time"], 9)] = row

    assert math.isclose(rows[0][s2_col], 1.0, abs_tol=1e-9)
    assert math.isclose(by_time_last[0.4]["S1"], 0.4, abs_tol=1e-9)
    assert math.isclose(by_time_last[0.4][s2_col], 1.0, abs_tol=1e-9)
    assert math.isclose(by_time_last[0.5]["S1"], 0.0, abs_tol=1e-9)
    assert math.isclose(by_time_last[0.5][s2_col], 2.0, abs_tol=1e-9)
    assert math.isclose(by_time_last[1.4]["S1"], 0.0, abs_tol=1e-9)
    assert math.isclose(by_time_last[1.4][s2_col], 3.8, abs_tol=1e-9)
    assert math.isclose(by_time_last[2.0]["S1"], 0.5, abs_tol=1e-9)
    assert math.isclose(by_time_last[2.0][s2_col], 4.0, abs_tol=1e-9)


def test_reversed_negative_constant_flux_preserves_precision(tmp_path: Path):
    """Constant negative fluxes reversed to forward reactions keep full precision."""

    roadrunner = pytest.importorskip("roadrunner")
    xml = """<?xml version="1.0" encoding="UTF-8"?>
<sbml xmlns="http://www.sbml.org/sbml/level3/version2/core" level="3" version="2">
  <model id="neg_flux_prec">
    <listOfCompartments><compartment id="c" size="1" constant="true"/></listOfCompartments>
    <listOfSpecies>
      <species id="A" compartment="c" initialAmount="10" hasOnlySubstanceUnits="true"
               boundaryCondition="false" constant="false"/>
      <species id="B" compartment="c" initialAmount="10" hasOnlySubstanceUnits="true"
               boundaryCondition="false" constant="false"/>
    </listOfSpecies>
    <listOfReactions>
      <reaction id="r1" reversible="false">
        <listOfReactants><speciesReference species="A" stoichiometry="1" constant="true"/></listOfReactants>
        <listOfProducts><speciesReference species="B" stoichiometry="1" constant="true"/></listOfProducts>
        <kineticLaw><math xmlns="http://www.w3.org/1998/Math/MathML"><cn>-1.00000123456789</cn></math></kineticLaw>
      </reaction>
    </listOfReactions>
  </model>
</sbml>"""
    rr = roadrunner.RoadRunner(xml)
    rr_res = rr.simulate(0.0, 2.0, 21)

    res = Atomizer(atomize=False, quiet_mode=True).atomize(xml)
    assert res.success, res.error
    _cols, rows = _run_bngl(res.bngl, tmp_path)

    expected_a = 10.0 + 2.0 * 1.00000123456789
    assert math.isclose(rows[-1]["A"], expected_a, rel_tol=1e-10, abs_tol=1e-10)
    assert math.isclose(rows[-1]["A"], float(rr_res[-1][1]), rel_tol=1e-9, abs_tol=1e-9)


def test_mixed_conversion_factors_skip_assignment_rule_species(tmp_path: Path):
    """Mixed conversionFactor decomposition must not emit phantom rules for rule-owned species."""

    roadrunner = pytest.importorskip("roadrunner")
    xml = """<?xml version="1.0" encoding="UTF-8"?>
<sbml xmlns="http://www.sbml.org/sbml/level3/version2/core" level="3" version="2">
  <model id="mixed_cf_rule">
    <listOfCompartments><compartment id="c" size="1" constant="true"/></listOfCompartments>
    <listOfParameters>
      <parameter id="cfA" value="2" constant="true"/>
      <parameter id="cfB" value="3" constant="true"/>
      <parameter id="cfC" value="5" constant="true"/>
    </listOfParameters>
    <listOfSpecies>
      <species id="A" compartment="c" initialAmount="10" hasOnlySubstanceUnits="true"
               boundaryCondition="false" constant="false" conversionFactor="cfA"/>
      <species id="B" compartment="c" initialAmount="0" hasOnlySubstanceUnits="true"
               boundaryCondition="false" constant="false" conversionFactor="cfB"/>
      <species id="C" compartment="c" initialAmount="1" hasOnlySubstanceUnits="true"
               boundaryCondition="false" constant="false" conversionFactor="cfC"/>
    </listOfSpecies>
    <listOfRules>
      <assignmentRule variable="C">
        <math xmlns="http://www.w3.org/1998/Math/MathML"><apply><plus/><ci>A</ci><cn>1</cn></apply></math>
      </assignmentRule>
    </listOfRules>
    <listOfReactions>
      <reaction id="r1" reversible="false">
        <listOfReactants><speciesReference species="A" stoichiometry="1" constant="true"/></listOfReactants>
        <listOfProducts>
          <speciesReference species="B" stoichiometry="1" constant="true"/>
          <speciesReference species="C" stoichiometry="1" constant="true"/>
        </listOfProducts>
        <kineticLaw><math xmlns="http://www.w3.org/1998/Math/MathML"><apply><times/><cn>0.5</cn><ci>A</ci></apply></math></kineticLaw>
      </reaction>
    </listOfReactions>
  </model>
</sbml>"""
    rr = roadrunner.RoadRunner(xml)
    rr_res = rr.simulate(0.0, 2.0, 21)

    res = Atomizer(atomize=False, quiet_mode=True).atomize(xml)
    assert res.success, res.error
    assert "r1_produce_C" not in res.bngl
    assert "r1_consume_C" not in res.bngl

    cols, rows = _run_bngl(res.bngl, tmp_path)
    c_col = "C()" if "C()" in cols else "C"
    assert math.isclose(rows[-1]["A"], float(rr_res[-1][1]), rel_tol=1e-4, abs_tol=1e-5)
    assert math.isclose(rows[-1]["B"], float(rr_res[-1][2]), rel_tol=1e-4, abs_tol=1e-5)
    assert math.isclose(
        rows[-1][c_col], float(rr_res[-1][3]), rel_tol=1e-4, abs_tol=1e-5
    )


def test_variable_stoichiometry_guards_both_signs_in_ode_and_ssa(tmp_path: Path):
    """Sign-flipping variable stoichiometry emits guarded produce/consume rules."""

    roadrunner = pytest.importorskip("roadrunner")
    xml = """<?xml version="1.0" encoding="UTF-8"?>
<sbml xmlns="http://www.sbml.org/sbml/level3/version2/core" level="3" version="2">
  <model id="var_stoich_signflip">
    <listOfCompartments><compartment id="c" size="1" constant="true"/></listOfCompartments>
    <listOfSpecies>
      <species id="A" compartment="c" initialAmount="10" hasOnlySubstanceUnits="true"
               boundaryCondition="false" constant="false"/>
      <species id="B" compartment="c" initialAmount="5" hasOnlySubstanceUnits="true"
               boundaryCondition="false" constant="false"/>
    </listOfSpecies>
    <listOfRules>
      <assignmentRule variable="sr_B">
        <math xmlns="http://www.w3.org/1998/Math/MathML">
          <apply><minus/><cn>1</cn><apply><divide/><apply><minus/><cn>10</cn><ci>A</ci></apply><cn>5</cn></apply></apply>
        </math>
      </assignmentRule>
    </listOfRules>
    <listOfReactions>
      <reaction id="r1" reversible="false">
        <listOfReactants><speciesReference species="A" stoichiometry="1" constant="true"/></listOfReactants>
        <listOfProducts><speciesReference id="sr_B" species="B" stoichiometry="1" constant="false"/></listOfProducts>
        <kineticLaw><math xmlns="http://www.w3.org/1998/Math/MathML"><apply><times/><cn>0.5</cn><ci>A</ci></apply></math></kineticLaw>
      </reaction>
    </listOfReactions>
  </model>
</sbml>"""
    rr = roadrunner.RoadRunner(xml)
    rr_res = rr.simulate(0.0, 4.0, 41)

    res = Atomizer(atomize=False, quiet_mode=True).atomize(xml)
    assert res.success, res.error
    assert "r1_produce_B" in res.bngl
    assert "r1_consume_B" in res.bngl

    ode_dir = tmp_path / "ode"
    ode_dir.mkdir()
    _cols, ode_rows = _run_bngl(res.bngl, ode_dir, method="ode", t_end=4.0, n_steps=40)
    assert math.isclose(
        ode_rows[-1]["B"], float(rr_res[-1][2]), rel_tol=1e-4, abs_tol=1e-5
    )

    ssa_dir = tmp_path / "ssa"
    ssa_dir.mkdir()
    _cols, ssa_rows = _run_bngl(res.bngl, ssa_dir, method="ssa", t_end=4.0, n_steps=40)
    assert ssa_rows[-1]["B"] < max(r["B"] for r in ssa_rows)


def test_arrays_flattens_function_definition_reductions_and_bvar_shadowing():
    """flatten_arrays_sbml flattens <sum> inside <functionDefinition> and shadows bvars."""

    xml = """<?xml version="1.0" encoding="UTF-8"?>
<sbml xmlns="http://www.sbml.org/sbml/level3/version1/core"
      xmlns:arrays="http://www.sbml.org/sbml/level3/version1/arrays/version1"
      level="3" version="1" arrays:required="true">
  <model id="arr_fn">
    <listOfFunctionDefinitions>
      <functionDefinition id="f">
        <math xmlns="http://www.w3.org/1998/Math/MathML">
          <lambda>
            <bvar><ci>N</ci></bvar>
            <apply><plus/><ci>N</ci><apply><sum/><ci>arr</ci></apply></apply>
          </lambda>
        </math>
      </functionDefinition>
    </listOfFunctionDefinitions>
    <listOfParameters>
      <parameter id="N" value="2" constant="true"/>
      <parameter id="arr" value="3" constant="true">
        <arrays:listOfDimensions><arrays:dimension arrays:size="N" arrays:arrayDimension="0"/></arrays:listOfDimensions>
      </parameter>
      <parameter id="y" value="0" constant="false"/>
    </listOfParameters>
    <listOfRules>
      <assignmentRule variable="y">
        <math xmlns="http://www.w3.org/1998/Math/MathML"><apply><ci>f</ci><cn>1</cn></apply></math>
      </assignmentRule>
    </listOfRules>
  </model>
</sbml>"""
    res = Atomizer(atomize=False, quiet_mode=True).atomize(xml)
    assert res.success, res.error
    assert "sum(" not in res.bngl
    assert "arr_0" in res.bngl and "arr_1" in res.bngl
    assert "y() = ((1) + (3 + 3))" in res.bngl or "y() = 7" in res.bngl


def test_atomizer_clears_logger_across_consecutive_calls():
    """Atomizer.atomize() must not leak prior calls' log entries into result.log."""

    fast_xml = """<?xml version="1.0" encoding="UTF-8"?>
<sbml xmlns="http://www.sbml.org/sbml/level3/version1/core" level="3" version="1">
  <model id="fast_first">
    <listOfCompartments><compartment id="c" size="1" constant="true"/></listOfCompartments>
    <listOfSpecies>
      <species id="S1" compartment="c" initialAmount="1" hasOnlySubstanceUnits="true"/>
      <species id="S2" compartment="c" initialAmount="0" hasOnlySubstanceUnits="true"/>
    </listOfSpecies>
    <listOfReactions>
      <reaction id="rf" reversible="false" fast="true">
        <listOfReactants><speciesReference species="S1" stoichiometry="1" constant="true"/></listOfReactants>
        <listOfProducts><speciesReference species="S2" stoichiometry="1" constant="true"/></listOfProducts>
        <kineticLaw><math xmlns="http://www.w3.org/1998/Math/MathML"><ci>S1</ci></math></kineticLaw>
      </reaction>
    </listOfReactions>
  </model>
</sbml>"""
    plain_xml = """<?xml version="1.0" encoding="UTF-8"?>
<sbml xmlns="http://www.sbml.org/sbml/level3/version2/core" level="3" version="2">
  <model id="plain_second">
    <listOfCompartments><compartment id="c" size="1" constant="true"/></listOfCompartments>
    <listOfSpecies>
      <species id="A" compartment="c" initialAmount="2" hasOnlySubstanceUnits="true"/>
    </listOfSpecies>
  </model>
</sbml>"""
    first = Atomizer(atomize=False, quiet_mode=True).atomize(fast_xml)
    assert any("[fastReaction]" in entry.message for entry in first.log)
    second = Atomizer(atomize=False, quiet_mode=True).atomize(plain_xml)
    assert second.success, second.error
    assert not any("[fastReaction]" in entry.message for entry in second.log)

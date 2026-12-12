"""Regression tests for Round 3 Python API, BNGIR, JAX ODE, GPU SSA fallback, and SBML/Multi Atomizer fixes."""

from __future__ import annotations

import math
from pathlib import Path

import numpy as np
import pytest
import roadrunner

import bionetgen
from bionetgen import _bionetgen_cpp as _cpp
from bionetgen.bngir import semantic_equal

MML_NS = "http://www.w3.org/1998/Math/MathML"
TIME_CSYMBOL = (
    '<csymbol definitionURL="http://www.sbml.org/sbml/symbols/time">time</csymbol>'
)
MULTI_NS = "http://www.sbml.org/sbml/level3/version1/multi/version1"
DISTRIB_NS = "http://www.sbml.org/sbml/level3/version1/distrib/version1"


def _sim_and_compare_rr(
    tmp_path: Path,
    name: str,
    body: str,
    *,
    t_end: float,
    n_steps: int,
    obs_key: str = "cnt",
    rr_col: str = "cnt",
    tol: float = 1e-6,
) -> tuple[float, float]:
    xml = f"""<?xml version="1.0" encoding="UTF-8"?>
<sbml xmlns="http://www.sbml.org/sbml/level3/version2/core" level="3" version="2">
  <model id="m">{body}</model>
</sbml>"""
    p = tmp_path / f"{name}.xml"
    p.write_text(xml, encoding="utf-8")
    rr = roadrunner.RoadRunner(p.as_posix())
    rr.integrator.setValue("relative_tolerance", 1e-10)
    rr.integrator.setValue("absolute_tolerance", 1e-12)
    rr.selections = ["time", rr_col]
    rres = rr.simulate(0.0, t_end, n_steps + 1)

    m = bionetgen.from_sbml(p.as_posix())
    bres = m.simulate("ode", t_end=t_end, n_steps=n_steps, atol=1e-10, rtol=1e-8)
    b_val = float(bres.observables[obs_key][-1])
    r_val = float(rres[rr_col][-1])
    assert abs(b_val - r_val) <= tol, f"{name}: BNG={b_val} vs RR={r_val}"
    return b_val, r_val


def test_r3_sbml_01_or_xor_leaf_latches_against_roadrunner(tmp_path: Path) -> None:
    # (a) Single-event or(x > 2, x > 4): must fire once, not re-trigger at x = 4.
    b_val, r_val = _sim_and_compare_rr(
        tmp_path,
        "or_retrigger",
        f"""
        <listOfParameters><parameter id="x" value="0" constant="false"/><parameter id="cnt" value="0" constant="false"/></listOfParameters>
        <listOfRules><rateRule variable="x"><math xmlns="{MML_NS}"><cn>2</cn></math></rateRule></listOfRules>
        <listOfEvents>
          <event id="ev" useValuesFromTriggerTime="true">
            <trigger initialValue="true" persistent="true">
              <math xmlns="{MML_NS}"><apply><or/><apply><gt/><ci>x</ci><cn>2</cn></apply><apply><gt/><ci>x</ci><cn>4</cn></apply></apply></math>
            </trigger>
            <listOfEventAssignments><eventAssignment variable="cnt"><math xmlns="{MML_NS}"><apply><plus/><ci>cnt</ci><cn>1</cn></apply></math></eventAssignment></listOfEventAssignments>
          </event>
        </listOfEvents>""",
        t_end=3.0,
        n_steps=60,
    )
    assert math.isclose(b_val, 1.0, abs_tol=1e-9)
    assert math.isclose(r_val, 1.0, abs_tol=1e-9)

    # (b) 3-arg xor(x > 0.5, x > 1.5, x > 2.5): parity fires at 0.5 and 2.5 -> 2.
    b_xor, r_xor = _sim_and_compare_rr(
        tmp_path,
        "xor_3args",
        f"""
        <listOfParameters><parameter id="x" value="0" constant="false"/><parameter id="cnt" value="0" constant="false"/></listOfParameters>
        <listOfRules><rateRule variable="x"><math xmlns="{MML_NS}"><cn>1</cn></math></rateRule></listOfRules>
        <listOfEvents>
          <event id="ev" useValuesFromTriggerTime="true">
            <trigger initialValue="true" persistent="true">
              <math xmlns="{MML_NS}"><apply><xor/><apply><gt/><ci>x</ci><cn>0.5</cn></apply><apply><gt/><ci>x</ci><cn>1.5</cn></apply><apply><gt/><ci>x</ci><cn>2.5</cn></apply></apply></math>
            </trigger>
            <listOfEventAssignments><eventAssignment variable="cnt"><math xmlns="{MML_NS}"><apply><plus/><ci>cnt</ci><cn>1</cn></apply></math></eventAssignment></listOfEventAssignments>
          </event>
        </listOfEvents>""",
        t_end=3.5,
        n_steps=70,
    )
    assert math.isclose(b_xor, 2.0, abs_tol=1e-9)
    assert math.isclose(r_xor, 2.0, abs_tol=1e-9)

    # (c) or(x > 5, y > 5) delayed=1.5, persistent=false: y > 5 sustains disjunction -> 1.
    b_np, r_np = _sim_and_compare_rr(
        tmp_path,
        "or_delay_nonpers_keep",
        f"""
        <listOfParameters><parameter id="x" value="0" constant="false"/><parameter id="y" value="0" constant="false"/><parameter id="cnt" value="0" constant="false"/></listOfParameters>
        <listOfRules>
          <rateRule variable="x"><math xmlns="{MML_NS}"><piecewise><piece><cn>10</cn><apply><lt/>{TIME_CSYMBOL}<cn>1</cn></apply></piece><piece><cn>-10</cn><apply><lt/>{TIME_CSYMBOL}<cn>2</cn></apply></piece><otherwise><cn>0</cn></otherwise></piecewise></math></rateRule>
          <rateRule variable="y"><math xmlns="{MML_NS}"><piecewise><piece><cn>0</cn><apply><lt/>{TIME_CSYMBOL}<cn>0.7</cn></apply></piece><piece><cn>10</cn><apply><lt/>{TIME_CSYMBOL}<cn>2</cn></apply></piece><otherwise><cn>0</cn></otherwise></piecewise></math></rateRule>
        </listOfRules>
        <listOfEvents>
          <event id="ev" useValuesFromTriggerTime="true">
            <trigger initialValue="true" persistent="false">
              <math xmlns="{MML_NS}"><apply><or/><apply><gt/><ci>x</ci><cn>5</cn></apply><apply><gt/><ci>y</ci><cn>5</cn></apply></apply></math>
            </trigger>
            <delay><math xmlns="{MML_NS}"><cn>1.5</cn></math></delay>
            <listOfEventAssignments><eventAssignment variable="cnt"><math xmlns="{MML_NS}"><apply><plus/><ci>cnt</ci><cn>1</cn></apply></math></eventAssignment></listOfEventAssignments>
          </event>
        </listOfEvents>""",
        t_end=5.0,
        n_steps=50,
    )
    assert math.isclose(b_np, 1.0, abs_tol=1e-9)
    assert math.isclose(r_np, 1.0, abs_tol=1e-9)

    # (c2) Control: when y stays 0, x dropping below 5 cancels pending non-persistent event -> 0.
    b_cancel, r_cancel = _sim_and_compare_rr(
        tmp_path,
        "or_delay_nonpers_cancel",
        f"""
        <listOfParameters><parameter id="x" value="0" constant="false"/><parameter id="y" value="0" constant="false"/><parameter id="cnt" value="0" constant="false"/></listOfParameters>
        <listOfRules>
          <rateRule variable="x"><math xmlns="{MML_NS}"><piecewise><piece><cn>10</cn><apply><lt/>{TIME_CSYMBOL}<cn>1</cn></apply></piece><piece><cn>-10</cn><apply><lt/>{TIME_CSYMBOL}<cn>2</cn></apply></piece><otherwise><cn>0</cn></otherwise></piecewise></math></rateRule>
          <rateRule variable="y"><math xmlns="{MML_NS}"><cn>0</cn></math></rateRule>
        </listOfRules>
        <listOfEvents>
          <event id="ev" useValuesFromTriggerTime="true">
            <trigger initialValue="true" persistent="false">
              <math xmlns="{MML_NS}"><apply><or/><apply><gt/><ci>x</ci><cn>5</cn></apply><apply><gt/><ci>y</ci><cn>5</cn></apply></apply></math>
            </trigger>
            <delay><math xmlns="{MML_NS}"><cn>1.5</cn></math></delay>
            <listOfEventAssignments><eventAssignment variable="cnt"><math xmlns="{MML_NS}"><apply><plus/><ci>cnt</ci><cn>1</cn></apply></math></eventAssignment></listOfEventAssignments>
          </event>
        </listOfEvents>""",
        t_end=5.0,
        n_steps=50,
    )
    assert math.isclose(b_cancel, 0.0, abs_tol=1e-9)
    assert math.isclose(r_cancel, 0.0, abs_tol=1e-9)

    # (d) or(x >= 5, y > 10) with x(0)=5, dx/dt=-1, initialValue=false: fires once at t=0.
    b_geq, r_geq = _sim_and_compare_rr(
        tmp_path,
        "or_geq_init_false",
        f"""
        <listOfParameters><parameter id="x" value="5" constant="false"/><parameter id="y" value="0" constant="false"/><parameter id="cnt" value="0" constant="false"/></listOfParameters>
        <listOfRules>
          <rateRule variable="x"><math xmlns="{MML_NS}"><cn>-1</cn></math></rateRule>
          <rateRule variable="y"><math xmlns="{MML_NS}"><cn>0</cn></math></rateRule>
        </listOfRules>
        <listOfEvents>
          <event id="ev" useValuesFromTriggerTime="true">
            <trigger initialValue="false" persistent="true">
              <math xmlns="{MML_NS}"><apply><or/><apply><geq/><ci>x</ci><cn>5</cn></apply><apply><gt/><ci>y</ci><cn>10</cn></apply></apply></math>
            </trigger>
            <listOfEventAssignments><eventAssignment variable="cnt"><math xmlns="{MML_NS}"><apply><plus/><ci>cnt</ci><cn>1</cn></apply></math></eventAssignment></listOfEventAssignments>
          </event>
        </listOfEvents>""",
        t_end=1.0,
        n_steps=10,
    )
    assert math.isclose(b_geq, 1.0, abs_tol=1e-9)
    assert math.isclose(r_geq, 1.0, abs_tol=1e-9)


def test_r3_sbml_02_assignment_rule_non_arithmetic_triggers(tmp_path: Path) -> None:
    for fn_tag in ("sin", "cos", "exp", "ln", "abs"):
        b_val, r_val = _sim_and_compare_rr(
            tmp_path,
            f"assign_trig_{fn_tag}",
            f"""
            <listOfParameters><parameter id="x" value="0" constant="false"/><parameter id="cnt" value="0" constant="false"/></listOfParameters>
            <listOfRules>
              <assignmentRule variable="x"><math xmlns="{MML_NS}"><apply><{fn_tag}/><apply><plus/>{TIME_CSYMBOL}<cn>1</cn></apply></apply></math></assignmentRule>
            </listOfRules>
            <listOfEvents>
              <event id="ev" useValuesFromTriggerTime="true">
                <trigger initialValue="false" persistent="true">
                  <math xmlns="{MML_NS}"><apply><gt/><ci>x</ci><cn>0.5</cn></apply></math>
                </trigger>
                <listOfEventAssignments><eventAssignment variable="cnt"><math xmlns="{MML_NS}"><apply><plus/><ci>cnt</ci><cn>1</cn></apply></math></eventAssignment></listOfEventAssignments>
              </event>
            </listOfEvents>""",
            t_end=3.0,
            n_steps=30,
        )
        assert math.isclose(b_val, 1.0, abs_tol=1e-9)
        assert math.isclose(r_val, 1.0, abs_tol=1e-9)

    # Verify ln(time + 1) > 0.5 crosses at t = exp(0.5) - 1 ≈ 0.6487 (not at t = 0).
    xml_ln = f"""<?xml version="1.0" encoding="UTF-8"?>
<sbml xmlns="http://www.sbml.org/sbml/level3/version2/core" level="3" version="2">
  <model id="m_ln">
    <listOfParameters><parameter id="x" value="0" constant="false"/><parameter id="cnt" value="0" constant="false"/></listOfParameters>
    <listOfRules>
      <assignmentRule variable="x"><math xmlns="{MML_NS}"><apply><ln/><apply><plus/>{TIME_CSYMBOL}<cn>1</cn></apply></apply></math></assignmentRule>
    </listOfRules>
    <listOfEvents>
      <event id="ev" useValuesFromTriggerTime="true">
        <trigger initialValue="false" persistent="true">
          <math xmlns="{MML_NS}"><apply><gt/><ci>x</ci><cn>0.5</cn></apply></math>
        </trigger>
        <listOfEventAssignments><eventAssignment variable="cnt"><math xmlns="{MML_NS}"><apply><plus/><ci>cnt</ci><cn>1</cn></apply></math></eventAssignment></listOfEventAssignments>
      </event>
    </listOfEvents>
  </model>
</sbml>"""
    p_ln = tmp_path / "ln_crossing.xml"
    p_ln.write_text(xml_ln, encoding="utf-8")
    m_ln = bionetgen.from_sbml(p_ln.as_posix())
    assert math.isclose(
        float(m_ln.simulate("ode", t_end=0.5, n_steps=10).observables["cnt"][-1]),
        0.0,
        abs_tol=1e-9,
    )
    assert math.isclose(
        float(m_ln.simulate("ode", t_end=1.0, n_steps=10).observables["cnt"][-1]),
        1.0,
        abs_tol=1e-9,
    )

    # Negative control: state-dependent sin(S1) trigger must fail closed at from_sbml,
    # never emitting invalid x() > 0.5 that crashes during simulate().
    xml_state_sin = f"""<?xml version="1.0" encoding="UTF-8"?>
<sbml xmlns="http://www.sbml.org/sbml/level3/version2/core" level="3" version="2">
  <model id="m_state_sin">
    <listOfCompartments><compartment id="c" spatialDimensions="3" size="1" constant="true"/></listOfCompartments>
    <listOfSpecies><species id="S1" compartment="c" initialAmount="0" hasOnlySubstanceUnits="true" boundaryCondition="false" constant="false"/></listOfSpecies>
    <listOfParameters><parameter id="x" value="0" constant="false"/><parameter id="cnt" value="0" constant="false"/></listOfParameters>
    <listOfRules>
      <rateRule variable="S1"><math xmlns="{MML_NS}"><cn>1</cn></math></rateRule>
      <assignmentRule variable="x"><math xmlns="{MML_NS}"><apply><sin/><ci>S1</ci></apply></math></assignmentRule>
    </listOfRules>
    <listOfEvents>
      <event id="ev" useValuesFromTriggerTime="true">
        <trigger initialValue="false" persistent="true">
          <math xmlns="{MML_NS}"><apply><gt/><ci>x</ci><cn>0.5</cn></apply></math>
        </trigger>
        <listOfEventAssignments><eventAssignment variable="cnt"><math xmlns="{MML_NS}"><apply><plus/><ci>cnt</ci><cn>1</cn></apply></math></eventAssignment></listOfEventAssignments>
      </event>
    </listOfEvents>
  </model>
</sbml>"""
    p_bad = tmp_path / "state_sin.xml"
    p_bad.write_text(xml_state_sin, encoding="utf-8")
    with pytest.raises(bionetgen.BioNetGenError):
        bionetgen.from_sbml(p_bad.as_posix())


@pytest.mark.parametrize(
    ("expression", "time_lower", "expected"),
    [
        ("gt(exp(plus(time, 1)), 0.5)", 0.0, True),
        ("gt(ln(plus(time, 1)), 0.5)", 10.0, True),
        ("gt(ln(plus(time, 1)), 0.5)", 0.0, None),
        ("lt(ln(plus(time, 1)), 4)", 10.0, None),
        ("lt(time, 3)", 10.0, False),
        ("gt(sin(time), 0.5)", 10.0, None),
        ("gt(abs(minus(time, 20)), 1)", 10.0, None),
        ("and(gt(time, 2), lt(divide(1, plus(time, 1)), 0.5))", 10.0, True),
    ],
)
def test_r3_sbml_02_pure_time_tail_truth_is_proven_or_unknown(
    expression: str, time_lower: float, expected
) -> None:
    from bionetgen.atomizer.modern.events import _pure_time_trigger_truth_on_tail

    truth = _pure_time_trigger_truth_on_tail(
        expression, lambda name: name == "time", lambda _name: None, time_lower
    )
    assert truth is expected


def test_r3_sbml_02_no_horizon_late_crossing_is_rejected_not_truncated(
    tmp_path: Path,
) -> None:
    """Without ``t_end`` a crossing past the default window is not baked in.

    ``ln(time + 1) > 4`` first holds at ``t = e**4 - 1`` (about 53.6).  With no
    horizon the import must refuse rather than drop the event; with an explicit
    horizon covering the crossing it must match libRoadRunner.
    """

    body = f"""
    <listOfParameters><parameter id="x" value="0" constant="false"/><parameter id="cnt" value="0" constant="false"/></listOfParameters>
    <listOfRules>
      <assignmentRule variable="x"><math xmlns="{MML_NS}"><apply><ln/><apply><plus/>{TIME_CSYMBOL}<cn>1</cn></apply></apply></math></assignmentRule>
    </listOfRules>
    <listOfEvents>
      <event id="ev" useValuesFromTriggerTime="true">
        <trigger initialValue="false" persistent="true">
          <math xmlns="{MML_NS}"><apply><gt/><ci>x</ci><cn>4</cn></apply></math>
        </trigger>
        <listOfEventAssignments><eventAssignment variable="cnt"><math xmlns="{MML_NS}"><apply><plus/><ci>cnt</ci><cn>1</cn></apply></math></eventAssignment></listOfEventAssignments>
      </event>
    </listOfEvents>"""
    path = tmp_path / "late_crossing.xml"
    path.write_text(
        f"""<?xml version="1.0" encoding="UTF-8"?>
<sbml xmlns="http://www.sbml.org/sbml/level3/version2/core" level="3" version="2">
  <model id="m">{body}</model>
</sbml>""",
        encoding="utf-8",
    )
    with pytest.raises(bionetgen.sbml.BioNetGenError, match="untranslated"):
        bionetgen.from_sbml(path.as_posix())

    rr = roadrunner.RoadRunner(path.as_posix())
    rr.selections = ["time", "cnt"]
    r_val = float(rr.simulate(0.0, 60.0, 61)["cnt"][-1])
    model = bionetgen.from_sbml(path.as_posix(), t_end=60.0)
    result = model.simulate("ode", t_end=60.0, n_steps=60, atol=1e-10, rtol=1e-8)
    b_val = float(result.observables["cnt"][-1])
    assert math.isclose(r_val, 1.0, abs_tol=1e-9)
    assert math.isclose(b_val, r_val, abs_tol=1e-9)


def test_r3_sbml_03_delayed_use_trigger_time_assignment_rule_compartment(
    tmp_path: Path,
) -> None:
    xml = f"""<?xml version="1.0" encoding="UTF-8"?>
<sbml xmlns="http://www.sbml.org/sbml/level3/version2/core" level="3" version="2">
  <model id="m" timeUnits="second" substanceUnits="mole" volumeUnits="litre" extentUnits="mole">
    <listOfCompartments>
      <compartment id="C" spatialDimensions="3" size="1" constant="false"/>
    </listOfCompartments>
    <listOfSpecies>
      <species id="S1" compartment="C" initialConcentration="2" hasOnlySubstanceUnits="false" boundaryCondition="false" constant="false"/>
    </listOfSpecies>
    <listOfRules>
      <assignmentRule variable="C"><math xmlns="{MML_NS}"><apply><plus/><cn>1</cn>{TIME_CSYMBOL}</apply></math></assignmentRule>
    </listOfRules>
    <listOfEvents>
      <event id="ev" useValuesFromTriggerTime="true">
        <trigger initialValue="true" persistent="true">
          <math xmlns="{MML_NS}"><apply><geq/>{TIME_CSYMBOL}<cn>1</cn></apply></math>
        </trigger>
        <delay><math xmlns="{MML_NS}"><cn>1</cn></math></delay>
        <listOfEventAssignments>
          <eventAssignment variable="S1"><math xmlns="{MML_NS}"><cn>5</cn></math></eventAssignment>
        </listOfEventAssignments>
      </event>
    </listOfEvents>
  </model>
</sbml>"""
    p = tmp_path / "delay_assign_comp.xml"
    p.write_text(xml, encoding="utf-8")
    rr = roadrunner.RoadRunner(p.as_posix())
    rr.selections = ["time", "S1", "C"]
    rres = rr.simulate(0.0, 3.0, 31)

    m = bionetgen.from_sbml(p.as_posix())
    res = m.simulate("ode", t_end=3.0, n_steps=30)
    assert math.isclose(
        float(res.observables["S1_amt"][-1]), float(rres["S1"][-1]), abs_tol=1e-6
    )
    assert math.isclose(float(res.observables["S1_amt"][-1]), 15.0, abs_tol=1e-6)
    assert math.isclose(
        float(res.functions["C"][-1]), float(rres["C"][-1]), abs_tol=1e-6
    )


def test_r3_sbml_04_distrib_ia_transitive_compartment_and_assignment_rule(
    tmp_path: Path,
) -> None:
    xml_comp = f"""<?xml version="1.0" encoding="UTF-8"?>
<sbml xmlns="http://www.sbml.org/sbml/level3/version2/core"
      xmlns:distrib="{DISTRIB_NS}"
      level="3" version="2" distrib:required="true">
  <model id="m">
    <listOfCompartments><compartment id="C" spatialDimensions="3" size="1" constant="false"/></listOfCompartments>
    <listOfSpecies><species id="S1" compartment="C" initialConcentration="0" hasOnlySubstanceUnits="false" boundaryCondition="false" constant="false"/></listOfSpecies>
    <listOfInitialAssignments>
      <initialAssignment symbol="C"><math xmlns="{MML_NS}"><apply><csymbol encoding="text" definitionURL="http://www.sbml.org/sbml/symbols/distrib/uniform">uniform</csymbol><cn>2</cn><cn>4</cn></apply></math></initialAssignment>
      <initialAssignment symbol="S1"><math xmlns="{MML_NS}"><cn>5</cn></math></initialAssignment>
    </listOfInitialAssignments>
  </model>
</sbml>"""
    p_comp = tmp_path / "distrib_comp.xml"
    p_comp.write_text(xml_comp, encoding="utf-8")
    m_comp = bionetgen.from_sbml(p_comp.as_posix())
    res_comp = m_comp.simulate("ode", t_end=1.0, n_steps=5, seed=7)
    c0 = float(res_comp.observables["C"][0])
    assert 2.0 <= c0 <= 4.0
    assert math.isclose(
        float(res_comp.observables["S1_amt"][0]), 5.0 * c0, rel_tol=1e-9
    )

    xml_ar = f"""<?xml version="1.0" encoding="UTF-8"?>
<sbml xmlns="http://www.sbml.org/sbml/level3/version2/core"
      xmlns:distrib="{DISTRIB_NS}"
      level="3" version="2" distrib:required="true">
  <model id="m">
    <listOfCompartments><compartment id="C" spatialDimensions="3" size="1" constant="true"/></listOfCompartments>
    <listOfSpecies><species id="S1" compartment="C" initialAmount="0" hasOnlySubstanceUnits="true" boundaryCondition="false" constant="false"/></listOfSpecies>
    <listOfParameters><parameter id="p" value="0" constant="true"/><parameter id="k" value="0" constant="false"/></listOfParameters>
    <listOfInitialAssignments>
      <initialAssignment symbol="p"><math xmlns="{MML_NS}"><apply><csymbol encoding="text" definitionURL="http://www.sbml.org/sbml/symbols/distrib/uniform">uniform</csymbol><cn>2</cn><cn>4</cn></apply></math></initialAssignment>
      <initialAssignment symbol="S1"><math xmlns="{MML_NS}"><apply><plus/><ci>k</ci><cn>1</cn></apply></math></initialAssignment>
    </listOfInitialAssignments>
    <listOfRules>
      <assignmentRule variable="k"><math xmlns="{MML_NS}"><apply><times/><cn>2</cn><ci>p</ci></apply></math></assignmentRule>
    </listOfRules>
  </model>
</sbml>"""
    p_ar = tmp_path / "distrib_ar.xml"
    p_ar.write_text(xml_ar, encoding="utf-8")
    m_ar = bionetgen.from_sbml(p_ar.as_posix())
    res_ar = m_ar.simulate("ode", t_end=1.0, n_steps=5, seed=7)
    k0 = float(res_ar.functions["k"][0])
    assert 4.0 <= k0 <= 8.0
    assert math.isclose(float(res_ar.observables["S1_amt"][0]), k0 + 1.0, rel_tol=1e-9)


def test_r3_sbml_05_multi_intra_species_1to2_dissociation(tmp_path: Path) -> None:
    xml = f"""<?xml version="1.0" encoding="UTF-8"?>
<sbml xmlns="http://www.sbml.org/sbml/level3/version1/core"
      xmlns:multi="{MULTI_NS}"
      level="3" version="1" multi:required="true">
  <model id="m">
    <listOfCompartments>
      <compartment id="C" spatialDimensions="3" size="2" constant="true" multi:isType="false"/>
    </listOfCompartments>
    <multi:listOfSpeciesTypes>
      <multi:bindingSiteSpeciesType multi:id="bs" multi:compartment="C"/>
      <multi:speciesType multi:id="stA" multi:compartment="C">
        <multi:listOfSpeciesTypeInstances>
          <multi:speciesTypeInstance multi:id="s1" multi:speciesType="bs"/>
        </multi:listOfSpeciesTypeInstances>
      </multi:speciesType>
      <multi:speciesType multi:id="stAA" multi:compartment="C">
        <multi:listOfSpeciesTypeInstances>
          <multi:speciesTypeInstance multi:id="a1" multi:speciesType="stA"/>
          <multi:speciesTypeInstance multi:id="a2" multi:speciesType="stA"/>
        </multi:listOfSpeciesTypeInstances>
        <multi:listOfSpeciesTypeComponentIndexes>
          <multi:speciesTypeComponentIndex multi:id="idx1" multi:component="s1" multi:identifyingParent="a1"/>
          <multi:speciesTypeComponentIndex multi:id="idx2" multi:component="s1" multi:identifyingParent="a2"/>
        </multi:listOfSpeciesTypeComponentIndexes>
        <multi:listOfInSpeciesTypeBonds>
          <multi:inSpeciesTypeBond multi:bindingSite1="idx1" multi:bindingSite2="idx2"/>
        </multi:listOfInSpeciesTypeBonds>
      </multi:speciesType>
    </multi:listOfSpeciesTypes>
    <listOfSpecies>
      <species id="A_free" compartment="C" initialAmount="0" hasOnlySubstanceUnits="true" boundaryCondition="false" constant="false" multi:speciesType="stA">
        <multi:listOfOutwardBindingSites>
          <multi:outwardBindingSite multi:component="s1" multi:bindingStatus="unbound"/>
        </multi:listOfOutwardBindingSites>
      </species>
      <species id="A_dimer" compartment="C" initialAmount="10" hasOnlySubstanceUnits="true" boundaryCondition="false" constant="false" multi:speciesType="stAA"/>
    </listOfSpecies>
    <listOfParameters><parameter id="k" value="0.5" constant="true"/></listOfParameters>
    <listOfReactions>
      <multi:intraSpeciesReaction id="r_dissoc" reversible="false" fast="false">
        <listOfReactants><speciesReference species="A_dimer" stoichiometry="1" constant="true"/></listOfReactants>
        <listOfProducts>
          <speciesReference species="A_free" stoichiometry="1" constant="true"/>
          <speciesReference species="A_free" stoichiometry="1" constant="true"/>
        </listOfProducts>
        <kineticLaw><math xmlns="{MML_NS}"><apply><times/><ci>k</ci><ci>A_dimer</ci></apply></math></kineticLaw>
      </multi:intraSpeciesReaction>
    </listOfReactions>
  </model>
</sbml>"""
    p = tmp_path / "intra_1to2.xml"
    p.write_text(xml, encoding="utf-8")
    bngl = bionetgen.sbml_to_bngl(p.as_posix(), atomize=True)
    assert "-> @C:M_stA(bs) + @C:M_stA(bs)" in bngl
    m = bionetgen.from_sbml(p.as_posix(), atomize=True)
    res = m.simulate("ode", t_end=2.0, n_steps=20)
    expected_dimer = 10.0 * math.exp(-0.5 * 2.0)
    expected_free = 2.0 * (10.0 - expected_dimer)
    assert math.isclose(
        float(res.observables["A_dimer_amt"][-1]), expected_dimer, rel_tol=1e-5
    )
    assert math.isclose(
        float(res.observables["A_free_amt"][-1]), expected_free, rel_tol=1e-5
    )


def test_r3_sbml_06_multi_outward_omitted_site_on_repeated_instance(
    tmp_path: Path,
) -> None:
    xml = f"""<?xml version="1.0" encoding="UTF-8"?>
<sbml xmlns="http://www.sbml.org/sbml/level3/version1/core"
      xmlns:multi="{MULTI_NS}"
      level="3" version="1" multi:required="true">
  <model id="m">
    <listOfCompartments>
      <compartment id="C" spatialDimensions="3" size="2" constant="true" multi:isType="false"/>
    </listOfCompartments>
    <multi:listOfSpeciesTypes>
      <multi:bindingSiteSpeciesType multi:id="bs" multi:compartment="C"/>
      <multi:speciesType multi:id="stA" multi:compartment="C">
        <multi:listOfSpeciesTypeInstances>
          <multi:speciesTypeInstance multi:id="s1" multi:speciesType="bs"/>
          <multi:speciesTypeInstance multi:id="s2" multi:speciesType="bs"/>
        </multi:listOfSpeciesTypeInstances>
      </multi:speciesType>
      <multi:speciesType multi:id="stAA" multi:compartment="C">
        <multi:listOfSpeciesTypeInstances>
          <multi:speciesTypeInstance multi:id="a1" multi:speciesType="stA"/>
          <multi:speciesTypeInstance multi:id="a2" multi:speciesType="stA"/>
        </multi:listOfSpeciesTypeInstances>
        <multi:listOfSpeciesTypeComponentIndexes>
          <multi:speciesTypeComponentIndex multi:id="idx1" multi:component="s1" multi:identifyingParent="a1"/>
          <multi:speciesTypeComponentIndex multi:id="idx2" multi:component="s1" multi:identifyingParent="a2"/>
          <multi:speciesTypeComponentIndex multi:id="idx3" multi:component="s2" multi:identifyingParent="a1"/>
        </multi:listOfSpeciesTypeComponentIndexes>
        <multi:listOfInSpeciesTypeBonds>
          <multi:inSpeciesTypeBond multi:bindingSite1="idx1" multi:bindingSite2="idx2"/>
        </multi:listOfInSpeciesTypeBonds>
      </multi:speciesType>
    </multi:listOfSpeciesTypes>
    <listOfSpecies>
      <species id="A_dimer_s2_unbound" compartment="C" initialAmount="0" hasOnlySubstanceUnits="true" boundaryCondition="false" constant="false" multi:speciesType="stAA">
        <multi:listOfOutwardBindingSites>
          <multi:outwardBindingSite multi:component="idx3" multi:bindingStatus="unbound"/>
        </multi:listOfOutwardBindingSites>
      </species>
      <species id="A_monomer" compartment="C" initialAmount="10" hasOnlySubstanceUnits="true" boundaryCondition="false" constant="false" multi:speciesType="stA">
        <multi:listOfOutwardBindingSites>
          <multi:outwardBindingSite multi:component="s1" multi:bindingStatus="unbound"/>
          <multi:outwardBindingSite multi:component="s2" multi:bindingStatus="unbound"/>
        </multi:listOfOutwardBindingSites>
      </species>
    </listOfSpecies>
    <listOfParameters><parameter id="kf" value="0.1" constant="true"/></listOfParameters>
    <listOfReactions>
      <reaction id="r_bind" reversible="false" fast="false">
        <listOfReactants>
          <speciesReference species="A_monomer" stoichiometry="1" constant="true"/>
          <speciesReference species="A_monomer" stoichiometry="1" constant="true"/>
        </listOfReactants>
        <listOfProducts>
          <speciesReference species="A_dimer_s2_unbound" stoichiometry="1" constant="true"/>
        </listOfProducts>
        <kineticLaw><math xmlns="{MML_NS}"><apply><times/><ci>kf</ci><ci>A_monomer</ci><ci>A_monomer</ci></apply></math></kineticLaw>
      </reaction>
    </listOfReactions>
  </model>
</sbml>"""
    p = tmp_path / "outward_omitted.xml"
    p.write_text(xml, encoding="utf-8")
    bngl = bionetgen.sbml_to_bngl(p.as_posix(), atomize=True)
    assert "M_stA(bs!1,bs!?)" in bngl or "M_stA(bs!1,bs)" in bngl
    m = bionetgen.from_sbml(p.as_posix(), atomize=True)
    m.generate_network()
    res = m.simulate("ode", t_end=1.0, n_steps=10)
    assert float(res.observables["A_dimer_s2_unbound_amt"][-1]) > 0.0


def test_r3_api_01_bngir_multibond_embeddings() -> None:
    m1_src = """begin model
begin parameters
  k 1
end parameters
begin molecule types
  A(x,y)
  B()
end molecule types
begin seed species
  A(x!1!2,y).A(x!1!2,y) 10
end seed species
begin observables
  Molecules Obs A(x!1!2,y).A(x!1!2,y)
end observables
begin reaction rules
  A(x!1!2,y).A(x!1!2,y) -> A(x!1!2,y).A(x!1!2,y) k
end reaction rules
end model"""
    m2_src = m1_src.replace("Molecules Obs A(x!1!2,y).A(x!1!2,y)", "Molecules Obs B()")
    m3_src = m1_src.replace(
        "Molecules Obs A(x!1!2,y).A(x!1!2,y)",
        "Molecules Obs A(y,x!2!1).A(y,x!2!1)",
    )

    m1 = bionetgen.BioNetGenModel(_cpp.parse_string(m1_src))
    m2 = bionetgen.BioNetGenModel(_cpp.parse_string(m2_src))
    m3 = bionetgen.BioNetGenModel(_cpp.parse_string(m3_src))

    assert semantic_equal(m1, m2, version="0.1") is False
    assert semantic_equal(m1, m2, version="0.2") is False
    assert semantic_equal(m1, m3, version="0.1") is True
    assert semantic_equal(m1, m3, version="0.2") is True


def test_r3_api_02_jax_ode_compound_and_function_special_rate_laws() -> None:
    pytest.importorskip("jax")
    from bionetgen.jax_ode import simulate_jax_ode

    for rate_expr in (
        "k1 * Sat(1.0, 2.0)",
        "2.0 * MM(1.0, 2.0)",
        "2.0 * Hill(1.0, 2.0, 2.0)",
        "f()",
    ):
        bngl = f"""begin model
begin parameters
  k1 0.5
end parameters
begin molecule types
  A()
end molecule types
begin seed species
  A() 10
end seed species
begin observables
  Molecules Aobs A()
end observables
begin functions
  f() = Sat(1.0, 2.0)
end functions
begin reaction rules
  A() -> 0 {rate_expr}
end reaction rules
end model"""
        m = bionetgen.BioNetGenModel(_cpp.parse_string(bngl))
        nat = np.asarray(
            m.simulate(method="ode", t_end=1.0, n_steps=10).concentrations[-1]
        )
        jax_res = simulate_jax_ode(m, t_end=1.0, n_steps=100)
        jax_final = np.asarray(jax_res["concentrations"][-1])
        assert np.allclose(
            jax_final, nat, rtol=1e-4, atol=1e-4
        ), f"{rate_expr}: jax={jax_final} vs native={nat}"


def test_r3_api_03_execute_in_memory_string_model(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    bngl = """begin model
begin molecule types
  A()
end molecule types
begin seed species
  A() 10
end seed species
begin observables
  Molecules Aobs A()
end observables
begin reaction rules
  A() -> 0 1
end reaction rules
end model
simulate({method=>"ode", t_end=>1, n_steps=>5})
"""
    monkeypatch.chdir(tmp_path)
    m = bionetgen.BioNetGenModel(_cpp.parse_string(bngl))
    m.execute()
    assert (tmp_path / "model.gdat").exists()


def test_r3_stoch_01_batch_ssa_auto_fallback_on_metal_runtime_error(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    bngl = """begin model
begin parameters
  Vmax 10.0
  Kh 5.0
  n -2.0
end parameters
begin molecule types
  A()
  B()
end molecule types
begin seed species
  A() 0
  B() 1
end seed species
begin observables
  Molecules ObsA A()
end observables
begin functions
  fRate() = Hill(Vmax, Kh, n, ObsA)
end functions
begin reaction rules
  B() -> A() + B() fRate()
end reaction rules
end model"""
    m = bionetgen.BioNetGenModel(_cpp.parse_string(bngl))
    m.generate_network()
    res_auto = m.simulate_batch_ssa(
        t_end=5.0, n_steps=5, batch_size=20, base_seed=1, backend="auto"
    )
    assert math.isclose(
        float(res_auto["observable_means"]["ObsA"][-1]), 0.0, abs_tol=1e-9
    )

    from bionetgen import model as model_mod

    called = {"gpu": 0, "cpu": 0}
    orig_cpu = model_mod._cpp.simulate_batch_ssa_cpu

    def fake_gpu(*args, **kwargs):
        called["gpu"] += 1
        raise RuntimeError(
            "Metal backend: invalid/non-finite functional rate in trajectory 0"
        )

    def wrapped_cpu(*args, **kwargs):
        called["cpu"] += 1
        return orig_cpu(*args, **kwargs)

    monkeypatch.setattr(model_mod._cpp, "default_gpu_backend", lambda: "metal")
    monkeypatch.setattr(model_mod._cpp, "simulate_batch_ssa_gpu", fake_gpu)
    monkeypatch.setattr(model_mod._cpp, "simulate_batch_ssa_cpu", wrapped_cpu)

    res_fallback = m.simulate_batch_ssa(
        t_end=5.0, n_steps=5, batch_size=4, base_seed=1, backend="auto"
    )
    assert called == {"gpu": 1, "cpu": 1}
    assert math.isclose(
        float(res_fallback["observable_means"]["ObsA"][-1]), 0.0, abs_tol=1e-9
    )
    with pytest.raises(RuntimeError, match="Metal backend: invalid/non-finite"):
        m.simulate_batch_ssa(
            t_end=5.0, n_steps=5, batch_size=4, base_seed=1, backend="metal"
        )


def test_sbml_writer_omits_internal_piecewise_breakpoint_hints(tmp_path: Path) -> None:
    """Synthetic __pw_bp_* events and __pw_discont parameter must not leak into exported SBML."""
    xml = f"""<?xml version="1.0" encoding="UTF-8"?>
<sbml xmlns="http://www.sbml.org/sbml/level3/version2/core" level="3" version="2">
  <model id="pw_roundtrip">
    <listOfCompartments><compartment id="c" spatialDimensions="3" size="1" constant="true"/></listOfCompartments>
    <listOfSpecies>
      <species id="X" compartment="c" initialAmount="0" hasOnlySubstanceUnits="true" boundaryCondition="false" constant="false"/>
    </listOfSpecies>
    <listOfRules>
      <rateRule variable="X">
        <math xmlns="{MML_NS}">
          <piecewise>
            <piece><cn>2</cn><apply><lt/><ci>X</ci><cn>3</cn></apply></piece>
            <otherwise><cn>0.5</cn></otherwise>
          </piecewise>
        </math>
      </rateRule>
    </listOfRules>
  </model>
</sbml>"""
    from bionetgen.atomizer.modern import sbml_to_bngl_flat

    res = sbml_to_bngl_flat(xml)
    assert "__pw_bp_" in res.bngl
    model = _cpp.parse_string(res.bngl)
    net = _cpp.generate_network(model)
    out = tmp_path / "exported.xml"
    _cpp.io.write_sbml(model, net, str(out))
    exported = out.read_text(encoding="utf-8")
    assert "__pw_bp_" not in exported
    assert "__pw_discont" not in exported
    # Round-tripping the exported SBML must not fail with duplicate __pw_bp_* IDs.
    res_rt = sbml_to_bngl_flat(exported)
    model_rt = _cpp.parse_string(res_rt.bngl)
    net_rt = _cpp.generate_network(model_rt)
    assert net_rt.num_species == net.num_species


def test_multi_molecule_homodimer_symmetry_matches_netgen() -> None:
    """Atomized 2*(A.B) -> A must not double-scale when only one reactant copy maps to product."""
    from bionetgen.atomizer.modern.structures import Component, Molecule, Species
    from bionetgen.atomizer.modern.writer import _bngl_reactant_symmetry_factorial

    ab = Species()
    m_a = Molecule("M_A")
    m_a.add_component(Component("b1", bonds=["1"]))
    m_b = Molecule("M_B")
    m_b.add_component(Component("b1", bonds=["1"]))
    ab.add_molecule(m_a)
    ab.add_molecule(m_b)

    a_only = Species()
    m_a_prod = Molecule("M_A")
    m_a_prod.add_component(Component("b1"))
    a_only.add_molecule(m_a_prod)

    # 2*(A.B) -> 1*A: one copy maps M_A to product, second copy is wholly deleted -> sym = 1.
    sym_asym = _bngl_reactant_symmetry_factorial(
        "AB", 2, {"A": 1}, {"AB": ab}, {"A": a_only}
    )
    assert sym_asym == 1

    # 2*(A.B) -> 0: both copies wholly deleted -> sym = 2! = 2.
    sym_del = _bngl_reactant_symmetry_factorial("AB", 2, {}, {"AB": ab}, {"A": a_only})
    assert sym_del == 2


def test_native_event_clock_call_observable_ref_and_point_equality_refusal(
    tmp_path: Path,
) -> None:
    """Verify time() & ObservableRef in expanded triggers succeed while point-equality triggers fail closed."""
    # (a) Assignment rule calling time() inside an event trigger.
    b_val, r_val = _sim_and_compare_rr(
        tmp_path,
        "assign_time_clock",
        f"""
        <listOfParameters>
          <parameter id="t0" value="0" constant="true"/>
          <parameter id="t1" value="1.5" constant="true"/>
          <parameter id="timevalue" value="0" constant="false"/>
          <parameter id="cnt" value="0" constant="false"/>
        </listOfParameters>
        <listOfRules>
          <assignmentRule variable="timevalue"><math xmlns="{MML_NS}"><apply><plus/>{TIME_CSYMBOL}<ci>t0</ci></apply></math></assignmentRule>
        </listOfRules>
        <listOfEvents>
          <event id="ev1" useValuesFromTriggerTime="true">
            <trigger initialValue="true" persistent="true">
              <math xmlns="{MML_NS}"><apply><geq/><ci>timevalue</ci><ci>t1</ci></apply></math>
            </trigger>
            <listOfEventAssignments><eventAssignment variable="cnt"><math xmlns="{MML_NS}"><apply><plus/><ci>cnt</ci><cn>5</cn></apply></math></eventAssignment></listOfEventAssignments>
          </event>
        </listOfEvents>""",
        t_end=3.0,
        n_steps=30,
    )
    assert math.isclose(b_val, 5.0, abs_tol=1e-9)
    assert math.isclose(r_val, 5.0, abs_tol=1e-9)

    # (b) Point-equality disjunction must fail closed as untranslated rather than truncating.
    from bionetgen.atomizer.modern import sbml_to_bngl_flat

    xml_eq = f"""<?xml version="1.0" encoding="UTF-8"?>
<sbml xmlns="http://www.sbml.org/sbml/level3/version2/core" level="3" version="2">
  <model id="point_eq">
    <listOfParameters><parameter id="u" value="0" constant="false"/></listOfParameters>
    <listOfEvents>
      <event id="ev_eq" useValuesFromTriggerTime="true">
        <trigger initialValue="true" persistent="true">
          <math xmlns="{MML_NS}">
            <apply><or/>
              <apply><eq/>{TIME_CSYMBOL}<cn>3</cn></apply>
              <apply><eq/>{TIME_CSYMBOL}<cn>15</cn></apply>
            </apply>
          </math>
        </trigger>
        <listOfEventAssignments><eventAssignment variable="u"><math xmlns="{MML_NS}"><apply><plus/><ci>u</ci><cn>1</cn></apply></math></eventAssignment></listOfEventAssignments>
      </event>
    </listOfEvents>
  </model>
</sbml>"""
    res_eq = sbml_to_bngl_flat(xml_eq)
    assert "begin bng3_events" not in res_eq.bngl
    assert "untranslated" in res_eq.bngl


def test_levenshtein_prefix_suffix_stripping_exact_and_fast() -> None:
    """Long names differing in a short interior/suffix marker must compute exact edit distance quickly."""
    import time
    from bionetgen.atomizer.modern.core import levenshtein

    prefix = "A_very_long_complex_name_" * 40
    suffix = "_tail_component" * 20
    s1 = prefix + "s101" + suffix
    s2 = prefix + "s107" + suffix
    t0 = time.perf_counter()
    assert levenshtein(s1, s2) == 1
    assert levenshtein("kitten", "sitting") == 3
    assert levenshtein("abc", "") == 3
    assert (time.perf_counter() - t0) < 0.2

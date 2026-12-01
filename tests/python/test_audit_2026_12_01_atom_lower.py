"""Regression tests for Domain 7 audit findings ATOM-LOWER-1 through ATOM-LOWER-11."""

from __future__ import annotations

import math
from pathlib import Path

import pytest

import bionetgen
from bionetgen.atomizer.modern.fast_reactions import lower_fast_reactions
from bionetgen.atomizer.modern.parser import SBMLParser

libsbml = pytest.importorskip("libsbml", exc_type=ImportError)
roadrunner = pytest.importorskip("roadrunner", exc_type=ImportError)


def _write_sbml(tmp_path: Path, name: str, xml: str) -> Path:
    path = tmp_path / name
    path.write_text(xml, encoding="utf-8")
    return path


def _doc_to_xml(doc) -> str:
    return libsbml.writeSBMLToString(doc)


# ---------------------------------------------------------------------------
# ATOM-LOWER-1: Species/parameters named T or t must not be hijacked as time
# ---------------------------------------------------------------------------


def test_atom_lower_1_species_T_in_event_assignment_and_trigger(tmp_path: Path):
    doc = libsbml.SBMLDocument(3, 2)
    m = doc.createModel()
    c = m.createCompartment()
    c.setId("C")
    c.setSize(1.0)
    c.setConstant(True)
    c.setSpatialDimensions(3)
    for sid, val in (("T", 100.0), ("D", 0.0), ("S1", 0.0), ("S2", 0.0)):
        s = m.createSpecies()
        s.setId(sid)
        s.setCompartment("C")
        s.setInitialConcentration(val)
        s.setHasOnlySubstanceUnits(False)
        s.setBoundaryCondition(False)
        s.setConstant(False)
    p = m.createParameter()
    p.setId("t")
    p.setValue(7.5)
    p.setConstant(True)
    r = m.createReaction()
    r.setId("r1")
    r.setReversible(False)
    ref_r = r.createReactant()
    ref_r.setSpecies("T")
    ref_r.setStoichiometry(1)
    ref_r.setConstant(True)
    ref_p = r.createProduct()
    ref_p.setSpecies("D")
    ref_p.setStoichiometry(1)
    ref_p.setConstant(True)
    r.createKineticLaw().setMath(libsbml.parseL3Formula("0.5 * T"))

    ev1 = m.createEvent()
    ev1.setId("e1")
    ev1.setUseValuesFromTriggerTime(True)
    tr1 = ev1.createTrigger()
    tr1.setInitialValue(True)
    tr1.setPersistent(True)
    tr1.setMath(libsbml.parseL3Formula("time >= 2"))
    ea1 = ev1.createEventAssignment()
    ea1.setVariable("S1")
    ea1.setMath(libsbml.parseL3Formula("T + 1"))
    ea1_t = ev1.createEventAssignment()
    ea1_t.setVariable("S2")
    ea1_t.setMath(libsbml.parseL3Formula("t + 2"))

    path = _write_sbml(tmp_path, "species_T.xml", _doc_to_xml(doc))
    rr = roadrunner.RoadRunner(str(path))
    rr_res = rr.simulate(0, 5, 51, selections=["time", "[S1]", "[S2]"])
    bng_res = bionetgen.from_sbml(str(path), t_end=5, n_steps=50).simulate(
        method="ode", t_end=5, n_steps=50, rtol=1e-8, atol=1e-10
    )
    assert math.isclose(
        float(bng_res.observables["S1_amt"][-1]), float(rr_res[-1, 1]), rel_tol=1e-4
    )
    assert math.isclose(
        float(bng_res.observables["S2_amt"][-1]), float(rr_res[-1, 2]), rel_tol=1e-6
    )


def test_atom_lower_1_species_T_in_trigger_inequality(tmp_path: Path):
    doc = libsbml.SBMLDocument(3, 2)
    m = doc.createModel()
    c = m.createCompartment()
    c.setId("C")
    c.setSize(1.0)
    c.setConstant(True)
    c.setSpatialDimensions(3)
    for sid, val in (("T", 100.0), ("D", 0.0), ("S1", 0.0)):
        s = m.createSpecies()
        s.setId(sid)
        s.setCompartment("C")
        s.setInitialConcentration(val)
        s.setHasOnlySubstanceUnits(False)
        s.setBoundaryCondition(False)
        s.setConstant(False)
    r = m.createReaction()
    r.setId("r1")
    r.setReversible(False)
    ref_r = r.createReactant()
    ref_r.setSpecies("T")
    ref_r.setStoichiometry(1)
    ref_r.setConstant(True)
    ref_p = r.createProduct()
    ref_p.setSpecies("D")
    ref_p.setStoichiometry(1)
    ref_p.setConstant(True)
    r.createKineticLaw().setMath(libsbml.parseL3Formula("0.5 * T"))

    ev = m.createEvent()
    ev.setId("e1")
    ev.setUseValuesFromTriggerTime(True)
    tr = ev.createTrigger()
    tr.setInitialValue(True)
    tr.setPersistent(True)
    tr.setMath(libsbml.parseL3Formula("2 * T <= 80"))
    ea = ev.createEventAssignment()
    ea.setVariable("S1")
    ea.setMath(libsbml.parseL3Formula("10"))

    path = _write_sbml(tmp_path, "trigger_T.xml", _doc_to_xml(doc))
    rr_end = float(
        roadrunner.RoadRunner(str(path)).simulate(
            0, 5, 51, selections=["time", "[S1]"]
        )[-1, 1]
    )
    bng_end = float(
        bionetgen.from_sbml(str(path), t_end=5, n_steps=50)
        .simulate(method="ode", t_end=5, n_steps=50)
        .observables["S1_amt"][-1]
    )
    assert math.isclose(bng_end, rr_end, rel_tol=1e-4)
    assert math.isclose(bng_end, 10.0, rel_tol=1e-4)


# ---------------------------------------------------------------------------
# ATOM-LOWER-2 & ATOM-LOWER-3: Subtraction double-negation & constant volume scaling
# ---------------------------------------------------------------------------


def _distrib_event_sbml(assign_math_xml: str, *, dynamic_comp: bool = False) -> str:
    comp_rule = (
        """
      <rateRule variable="C">
        <math xmlns="http://www.w3.org/1998/Math/MathML"><cn>0.5</cn></math>
      </rateRule>"""
        if dynamic_comp
        else ""
    )
    comp_const = "false" if dynamic_comp else "true"
    comp_size = "2.0" if dynamic_comp else "1.0"
    rules_block = f"<listOfRules>{comp_rule}</listOfRules>" if dynamic_comp else ""
    return f"""<?xml version="1.0" encoding="UTF-8"?>
<sbml xmlns="http://www.sbml.org/sbml/level3/version2/core"
      xmlns:distrib="http://www.sbml.org/sbml/level3/version1/distrib/version1"
      level="3" version="2" distrib:required="true">
  <model id="distrib_test">
    <listOfCompartments>
      <compartment id="C" spatialDimensions="3" size="{comp_size}" constant="{comp_const}"/>
    </listOfCompartments>
    <listOfSpecies>
      <species id="S1" compartment="C" initialConcentration="0"
               hasOnlySubstanceUnits="false" boundaryCondition="false" constant="false"/>
    </listOfSpecies>
    {rules_block}
    <listOfEvents>
      <event id="e1" useValuesFromTriggerTime="true">
        <trigger initialValue="true" persistent="true">
          <math xmlns="http://www.w3.org/1998/Math/MathML">
            <apply><geq/>
              <csymbol encoding="text" definitionURL="http://www.sbml.org/sbml/symbols/time">time</csymbol>
              <cn>2</cn>
            </apply>
          </math>
        </trigger>
        <listOfEventAssignments>
          <eventAssignment variable="S1">
            <math xmlns="http://www.w3.org/1998/Math/MathML">
              {assign_math_xml}
            </math>
          </eventAssignment>
        </listOfEventAssignments>
      </event>
    </listOfEvents>
  </model>
</sbml>"""


def test_atom_lower_2_no_double_negation_in_distrib_subtraction(tmp_path: Path):
    # 10 - normal(3, 1e-6) == 7.0
    xml_a = _distrib_event_sbml("""<apply><minus/>
             <cn>10</cn>
             <apply>
               <csymbol encoding="text" definitionURL="http://www.sbml.org/sbml/symbols/distrib/normal">normal</csymbol>
               <cn>3</cn><cn>1e-6</cn>
             </apply>
           </apply>""")
    path_a = _write_sbml(tmp_path, "distrib_sub_a.xml", xml_a)
    res_a = bionetgen.from_sbml(str(path_a), t_end=4, n_steps=40).simulate(
        method="ode", t_end=4, n_steps=40, seed=1
    )
    assert math.isclose(float(res_a.observables["S1_amt"][-1]), 7.0, abs_tol=1e-3)

    # normal(10, 1e-6) - 5 == 5.0
    xml_b = _distrib_event_sbml("""<apply><minus/>
             <apply>
               <csymbol encoding="text" definitionURL="http://www.sbml.org/sbml/symbols/distrib/normal">normal</csymbol>
               <cn>10</cn><cn>1e-6</cn>
             </apply>
             <cn>5</cn>
           </apply>""")
    path_b = _write_sbml(tmp_path, "distrib_sub_b.xml", xml_b)
    res_b = bionetgen.from_sbml(str(path_b), t_end=4, n_steps=40).simulate(
        method="ode", t_end=4, n_steps=40, seed=1
    )
    assert math.isclose(float(res_b.observables["S1_amt"][-1]), 5.0, abs_tol=1e-3)


def test_atom_lower_3_constant_term_scaled_by_dynamic_compartment_volume(
    tmp_path: Path,
):
    # C(0) = 2, dC/dt = 0.5 => C(2) = 3, C(4) = 4.
    # Event at t=2 sets [S1] = 10 + normal(1, 1e-6) = 11 => S1_amt = 11 * 3 = 33, [S1](4) = 8.25.
    xml = _distrib_event_sbml(
        """<apply><plus/>
             <cn>10</cn>
             <apply>
               <csymbol encoding="text" definitionURL="http://www.sbml.org/sbml/symbols/distrib/normal">normal</csymbol>
               <cn>1</cn><cn>1e-6</cn>
             </apply>
           </apply>""",
        dynamic_comp=True,
    )
    path = _write_sbml(tmp_path, "distrib_dyn_comp.xml", xml)
    res = bionetgen.from_sbml(str(path), t_end=4, n_steps=40).simulate(
        method="ode", t_end=4, n_steps=40, seed=1
    )
    s1_amt = float(res.observables["S1_amt"][-1])
    c_amt = float(res.observables["C_amt"][-1])
    assert math.isclose(s1_amt, 33.0, abs_tol=1e-2)
    assert math.isclose(s1_amt / c_amt, 8.25, abs_tol=1e-2)


# ---------------------------------------------------------------------------
# ATOM-LOWER-4: Delayed uvtt=true event assigning compartment + species conc
# ---------------------------------------------------------------------------


def test_atom_lower_4_delayed_uvtt_event_uses_pre_event_volume(tmp_path: Path):
    doc = libsbml.SBMLDocument(3, 2)
    m = doc.createModel()
    c = m.createCompartment()
    c.setId("C")
    c.setSize(2.0)
    c.setConstant(False)
    c.setSpatialDimensions(3)
    s = m.createSpecies()
    s.setId("S1")
    s.setCompartment("C")
    s.setInitialConcentration(0.0)
    s.setHasOnlySubstanceUnits(False)
    s.setBoundaryCondition(False)
    s.setConstant(False)

    ev = m.createEvent()
    ev.setId("e1")
    ev.setUseValuesFromTriggerTime(True)
    tr = ev.createTrigger()
    tr.setInitialValue(True)
    tr.setPersistent(True)
    tr.setMath(libsbml.parseL3Formula("time >= 1"))
    ev.createDelay().setMath(libsbml.parseL3Formula("1.0"))
    ea_c = ev.createEventAssignment()
    ea_c.setVariable("C")
    ea_c.setMath(libsbml.parseL3Formula("4"))
    ea_s = ev.createEventAssignment()
    ea_s.setVariable("S1")
    ea_s.setMath(libsbml.parseL3Formula("3"))

    path = _write_sbml(tmp_path, "delayed_uvtt_01779.xml", _doc_to_xml(doc))
    rr = roadrunner.RoadRunner(str(path))
    rr_res = rr.simulate(0, 4, 41, selections=["time", "C", "S1", "[S1]"])
    bng_res = bionetgen.from_sbml(str(path), t_end=4, n_steps=40).simulate(
        method="ode", t_end=4, n_steps=40
    )
    bng_c = float(bng_res.observables["C_amt"][-1])
    bng_s_amt = float(bng_res.observables["S1_amt"][-1])
    assert math.isclose(bng_c, float(rr_res[-1, 1]), rel_tol=1e-5)
    assert math.isclose(bng_s_amt, float(rr_res[-1, 2]), rel_tol=1e-5)
    assert math.isclose(bng_s_amt / bng_c, float(rr_res[-1, 3]), rel_tol=1e-5)
    assert math.isclose(bng_s_amt, 6.0, rel_tol=1e-5)


# ---------------------------------------------------------------------------
# ATOM-LOWER-5: persistent="false" time window with dynamic delay
# ---------------------------------------------------------------------------


@pytest.mark.parametrize("s1_init,expected_s2", [(4.0, 0.0), (1.0, 99.0)])
def test_atom_lower_5_nonpersistent_window_with_dynamic_delay(
    tmp_path: Path, s1_init: float, expected_s2: float
):
    doc = libsbml.SBMLDocument(3, 2)
    m = doc.createModel()
    c = m.createCompartment()
    c.setId("C")
    c.setSize(1.0)
    c.setConstant(True)
    c.setSpatialDimensions(3)
    for sid, val in (("S1", s1_init), ("S2", 0.0)):
        s = m.createSpecies()
        s.setId(sid)
        s.setCompartment("C")
        s.setInitialConcentration(val)
        s.setHasOnlySubstanceUnits(False)
        s.setBoundaryCondition(False)
        s.setConstant(False)

    ev = m.createEvent()
    ev.setId("e1")
    ev.setUseValuesFromTriggerTime(True)
    tr = ev.createTrigger()
    tr.setInitialValue(True)
    tr.setPersistent(False)
    tr.setMath(libsbml.parseL3Formula("(time >= 1) && (time <= 2)"))
    ev.createDelay().setMath(libsbml.parseL3Formula("0.5 * S1"))
    ea = ev.createEventAssignment()
    ea.setVariable("S2")
    ea.setMath(libsbml.parseL3Formula("99"))

    path = _write_sbml(tmp_path, f"window_dyn_delay_{s1_init}.xml", _doc_to_xml(doc))
    rr_end = float(
        roadrunner.RoadRunner(str(path)).simulate(
            0, 5, 51, selections=["time", "[S2]"]
        )[-1, 1]
    )
    bng_end = float(
        bionetgen.from_sbml(str(path), t_end=5, n_steps=50)
        .simulate(method="ode", t_end=5, n_steps=50)
        .observables["S2_amt"][-1]
    )
    assert math.isclose(rr_end, expected_s2, abs_tol=1e-4)
    assert math.isclose(bng_end, rr_end, abs_tol=1e-4)


# ---------------------------------------------------------------------------
# ATOM-LOWER-6: No silent t_end=10 horizon baking in from_sbml()
# ---------------------------------------------------------------------------


def test_atom_lower_6_delay_gt_10_not_baked_when_t_end_unspecified(tmp_path: Path):
    doc = libsbml.SBMLDocument(3, 2)
    m = doc.createModel()
    c = m.createCompartment()
    c.setId("C")
    c.setSize(1.0)
    c.setConstant(True)
    c.setSpatialDimensions(3)
    for sid, val in (("S1", 1.0), ("S2", 0.0)):
        s = m.createSpecies()
        s.setId(sid)
        s.setCompartment("C")
        s.setInitialConcentration(val)
        s.setHasOnlySubstanceUnits(False)
        s.setBoundaryCondition(False)
        s.setConstant(False)
    r1 = m.createReaction()
    r1.setId("r1")
    r1.setReversible(False)
    p1 = r1.createProduct()
    p1.setSpecies("S1")
    p1.setStoichiometry(1)
    p1.setConstant(True)
    r1.createKineticLaw().setMath(libsbml.parseL3Formula("1"))

    r2 = m.createReaction()
    r2.setId("r2")
    r2.setReversible(False)
    p2 = r2.createProduct()
    p2.setSpecies("S2")
    p2.setStoichiometry(1)
    p2.setConstant(True)
    r2.createKineticLaw().setMath(libsbml.parseL3Formula("delay(S1, 12)"))

    path = _write_sbml(tmp_path, "delay_12.xml", _doc_to_xml(doc))
    # Default from_sbml(path) without t_end, then simulate to t_end=20:
    # For t in [0, 12], delay(S1, 12) = 1 => integral = 12.
    # For t in [12, 20], S1(t-12) = 1 + (t-12) => integral = 8 + 32 = 40. Total = 52.0.
    model = bionetgen.from_sbml(str(path))
    res = model.simulate(method="ode", t_end=20, n_steps=200, rtol=1e-7, atol=1e-9)
    assert math.isclose(float(res.observables["S2_amt"][-1]), 52.0, rel_tol=1e-4)


def test_atom_lower_6_periodic_sin_trigger_beyond_t_10(tmp_path: Path):
    doc = libsbml.SBMLDocument(3, 2)
    m = doc.createModel()
    c = m.createCompartment()
    c.setId("C")
    c.setSize(1.0)
    c.setConstant(True)
    c.setSpatialDimensions(3)
    s = m.createSpecies()
    s.setId("S1")
    s.setCompartment("C")
    s.setInitialConcentration(0.0)
    s.setHasOnlySubstanceUnits(False)
    s.setBoundaryCondition(False)
    s.setConstant(False)

    ev = m.createEvent()
    ev.setId("e1")
    ev.setUseValuesFromTriggerTime(True)
    tr = ev.createTrigger()
    tr.setInitialValue(True)
    tr.setPersistent(True)
    tr.setMath(libsbml.parseL3Formula("sin(time) >= 0.5"))
    ea = ev.createEventAssignment()
    ea.setVariable("S1")
    ea.setMath(libsbml.parseL3Formula("S1 + 1"))

    path = _write_sbml(tmp_path, "periodic_sin.xml", _doc_to_xml(doc))
    rr_end = float(
        roadrunner.RoadRunner(str(path)).simulate(
            0, 20, 201, selections=["time", "[S1]"]
        )[-1, 1]
    )
    assert math.isclose(rr_end, 4.0, abs_tol=1e-6)

    # Works both with unspecified t_end and with explicit t_end=10 simulated to 20:
    res_default = bionetgen.from_sbml(str(path)).simulate(
        method="ode", t_end=20, n_steps=200
    )
    res_explicit = bionetgen.from_sbml(str(path), t_end=10).simulate(
        method="ode", t_end=20, n_steps=200
    )
    assert math.isclose(
        float(res_default.observables["S1_amt"][-1]), rr_end, abs_tol=1e-4
    )
    assert math.isclose(
        float(res_explicit.observables["S1_amt"][-1]), rr_end, abs_tol=1e-4
    )


# ---------------------------------------------------------------------------
# ATOM-LOWER-7: Pre-simulation history for time-dependent initialAssignments
# ---------------------------------------------------------------------------


def _make_time_ia_delay_model(delay_expr: str) -> str:
    doc = libsbml.SBMLDocument(3, 2)
    m = doc.createModel()
    c = m.createCompartment()
    c.setId("C")
    c.setSize(1.0)
    c.setConstant(True)
    c.setSpatialDimensions(3)
    s1 = m.createSpecies()
    s1.setId("S1")
    s1.setCompartment("C")
    s1.setInitialConcentration(1.0)
    s1.setHasOnlySubstanceUnits(False)
    s1.setBoundaryCondition(False)
    s1.setConstant(False)
    s2 = m.createSpecies()
    s2.setId("S2")
    s2.setCompartment("C")
    s2.setInitialConcentration(0.0)
    s2.setHasOnlySubstanceUnits(False)
    s2.setBoundaryCondition(False)
    s2.setConstant(False)
    p = m.createParameter()
    p.setId("p")
    p.setConstant(False)
    ia = m.createInitialAssignment()
    ia.setSymbol("p")
    ia.setMath(libsbml.parseL3Formula("time + 5"))
    r1 = m.createReaction()
    r1.setId("r1")
    r1.setReversible(False)
    ref_r = r1.createReactant()
    ref_r.setSpecies("S1")
    ref_r.setStoichiometry(1)
    ref_r.setConstant(True)
    r1.createKineticLaw().setMath(libsbml.parseL3Formula("0.1 * S1"))
    r2 = m.createReaction()
    r2.setId("r2")
    r2.setReversible(False)
    ref_p = r2.createProduct()
    ref_p.setSpecies("S2")
    ref_p.setStoichiometry(1)
    ref_p.setConstant(True)
    r2.createKineticLaw().setMath(libsbml.parseL3Formula(delay_expr))
    return _doc_to_xml(doc)


def test_atom_lower_7_bounded_delay_preserves_pre_simulation_ia_history(tmp_path: Path):
    # IA(p) = time + 5, r2 = delay(p, 12) + 20 on [0, 10]:
    # For t in [0, 10], t - 12 < 0 => p(t-12) = t - 7 => rate = t + 13.
    # Exact S2(10) = int_0^10 (t + 13) dt = 50 + 130 = 180.0.
    path = _write_sbml(
        tmp_path, "ia_delay_12.xml", _make_time_ia_delay_model("delay(p, 12) + 20")
    )
    for kwargs in ({}, {"t_end": 10}):
        res = bionetgen.from_sbml(str(path), **kwargs).simulate(
            method="ode", t_end=10, n_steps=100, rtol=1e-8, atol=1e-10
        )
        assert math.isclose(float(res.observables["S2_amt"][-1]), 180.0, rel_tol=1e-4)


def test_atom_lower_7_compound_delay_preserves_pre_simulation_ia_history(
    tmp_path: Path,
):
    # IA(p) = time + 5, S1(t) = exp(-0.1*t), r2 = delay(p + S1, 2) + 10 on [0, 10]:
    # t in [0, 2]: p(t-2) = t + 3, S1(t-2) = 1 => integrand = t + 14 => int = 30.
    # t in [2, 10]: p(t-2) = 5, S1(t-2) = exp(-0.1*(t-2)) => int = 120 + 10*(1 - exp(-0.8)).
    exact = 30.0 + 120.0 + 10.0 * (1.0 - math.exp(-0.8))
    path = _write_sbml(
        tmp_path,
        "ia_delay_compound.xml",
        _make_time_ia_delay_model("delay(p + S1, 2) + 10"),
    )
    for kwargs in ({}, {"t_end": 10}):
        res = bionetgen.from_sbml(str(path), **kwargs).simulate(
            method="ode", t_end=10, n_steps=100, rtol=1e-8, atol=1e-10
        )
        assert math.isclose(float(res.observables["S2_amt"][-1]), exact, rel_tol=1e-4)


# ---------------------------------------------------------------------------
# ATOM-LOWER-8: Synthetic <id>_amt observable collision handling
# ---------------------------------------------------------------------------


def test_atom_lower_8_species_plus_parameter_S1_amt(tmp_path: Path):
    doc = libsbml.SBMLDocument(3, 2)
    m = doc.createModel()
    c = m.createCompartment()
    c.setId("C")
    c.setSize(1.0)
    c.setConstant(True)
    c.setSpatialDimensions(3)
    for sid, val in (("S1", 2.0), ("D", 0.0)):
        s = m.createSpecies()
        s.setId(sid)
        s.setCompartment("C")
        s.setInitialConcentration(val)
        s.setHasOnlySubstanceUnits(False)
        s.setBoundaryCondition(False)
        s.setConstant(False)
    p = m.createParameter()
    p.setId("S1_amt")
    p.setValue(0.5)
    p.setConstant(True)
    r = m.createReaction()
    r.setId("r1")
    r.setReversible(False)
    ref_r = r.createReactant()
    ref_r.setSpecies("S1")
    ref_r.setStoichiometry(1)
    ref_r.setConstant(True)
    ref_p = r.createProduct()
    ref_p.setSpecies("D")
    ref_p.setStoichiometry(1)
    ref_p.setConstant(True)
    r.createKineticLaw().setMath(libsbml.parseL3Formula("S1_amt * S1"))

    path = _write_sbml(tmp_path, "collide_param_s1_amt.xml", _doc_to_xml(doc))
    rr_end = float(
        roadrunner.RoadRunner(str(path)).simulate(
            0, 3, 31, selections=["time", "[S1]"]
        )[-1, 1]
    )
    bng_res = bionetgen.from_sbml(str(path), t_end=3, n_steps=30).simulate(
        method="ode", t_end=3, n_steps=30, rtol=1e-8, atol=1e-10
    )
    assert math.isclose(float(bng_res.observables["S1"][-1]), rr_end, rel_tol=1e-4)


def test_atom_lower_8_rate_rule_param_p_plus_param_p_amt(tmp_path: Path):
    doc = libsbml.SBMLDocument(3, 2)
    m = doc.createModel()
    c = m.createCompartment()
    c.setId("C")
    c.setSize(1.0)
    c.setConstant(True)
    c.setSpatialDimensions(3)
    p = m.createParameter()
    p.setId("p")
    p.setValue(5.0)
    p.setConstant(False)
    p_amt = m.createParameter()
    p_amt.setId("p_amt")
    p_amt.setValue(0.5)
    p_amt.setConstant(True)
    rr_rule = m.createRateRule()
    rr_rule.setVariable("p")
    rr_rule.setMath(libsbml.parseL3Formula("-p_amt * p"))

    path = _write_sbml(tmp_path, "collide_rate_p_amt.xml", _doc_to_xml(doc))
    rr_end = float(
        roadrunner.RoadRunner(str(path)).simulate(0, 2, 21, selections=["time", "p"])[
            -1, 1
        ]
    )
    bng_res = bionetgen.from_sbml(str(path), t_end=2, n_steps=20).simulate(
        method="ode", t_end=2, n_steps=20, rtol=1e-8, atol=1e-10
    )
    assert math.isclose(float(bng_res.observables["p"][-1]), rr_end, rel_tol=1e-4)


def test_atom_lower_8_two_species_S1_and_S1_amt_event_targets_S1(tmp_path: Path):
    doc = libsbml.SBMLDocument(3, 2)
    m = doc.createModel()
    c = m.createCompartment()
    c.setId("C")
    c.setSize(1.0)
    c.setConstant(True)
    c.setSpatialDimensions(3)
    for sid, val in (("S1", 5.0), ("S1_amt", 2.0)):
        s = m.createSpecies()
        s.setId(sid)
        s.setCompartment("C")
        s.setInitialConcentration(val)
        s.setHasOnlySubstanceUnits(False)
        s.setBoundaryCondition(False)
        s.setConstant(False)

    ev = m.createEvent()
    ev.setId("e1")
    ev.setUseValuesFromTriggerTime(True)
    tr = ev.createTrigger()
    tr.setInitialValue(True)
    tr.setPersistent(True)
    tr.setMath(libsbml.parseL3Formula("time >= 1"))
    ea = ev.createEventAssignment()
    ea.setVariable("S1")
    ea.setMath(libsbml.parseL3Formula("99"))

    path = _write_sbml(tmp_path, "collide_two_species_s1_amt.xml", _doc_to_xml(doc))
    rr_res = roadrunner.RoadRunner(str(path)).simulate(
        0, 3, 31, selections=["time", "[S1]", "[S1_amt]"]
    )
    bng_res = bionetgen.from_sbml(str(path), t_end=3, n_steps=30).simulate(
        method="ode", t_end=3, n_steps=30
    )
    assert math.isclose(
        float(bng_res.observables["S1"][-1]), float(rr_res[-1, 1]), rel_tol=1e-5
    )
    assert math.isclose(
        float(bng_res.observables["S1_amt"][-1]), float(rr_res[-1, 2]), rel_tol=1e-5
    )


# ---------------------------------------------------------------------------
# ATOM-LOWER-9: All 5 semantic bugs in fast_reactions.py
# ---------------------------------------------------------------------------


def _fast_sbml(body: str, model_attrs: str = "") -> str:
    return (
        '<?xml version="1.0" encoding="UTF-8"?>\n'
        '<sbml xmlns="http://www.sbml.org/sbml/level3/version1/core" level="3" version="1">\n'
        f'<model id="fast_audit" {model_attrs}>\n'
        f"{body}\n"
        "</model></sbml>"
    )


def test_atom_lower_9_autocatalytic_zero_product_refused():
    xml = _fast_sbml("""
        <listOfCompartments><compartment id="C" size="1" spatialDimensions="3" constant="true"/></listOfCompartments>
        <listOfSpecies>
          <species id="R" compartment="C" initialAmount="10" hasOnlySubstanceUnits="true" boundaryCondition="false" constant="false"/>
          <species id="P" compartment="C" initialAmount="0" hasOnlySubstanceUnits="true" boundaryCondition="false" constant="false"/>
        </listOfSpecies>
        <listOfReactions>
          <reaction id="rf" reversible="false" fast="true">
            <listOfReactants><speciesReference species="R" stoichiometry="1" constant="true"/></listOfReactants>
            <listOfProducts><speciesReference species="P" stoichiometry="1" constant="true"/></listOfProducts>
            <kineticLaw><math xmlns="http://www.w3.org/1998/Math/MathML">
              <apply><times/><cn>1</cn><ci>R</ci><ci>P</ci></apply>
            </math></kineticLaw>
          </reaction>
        </listOfReactions>
        """)
    model = SBMLParser().parse(xml)
    outcomes = lower_fast_reactions(model)
    assert not outcomes["rf"].reduced
    assert float(model.species["R"].initial_amount) == 10.0
    assert float(model.species["P"].initial_amount) == 0.0


def test_atom_lower_9_balance_with_model_conversion_factor_refused():
    xml = _fast_sbml(
        """
        <listOfCompartments><compartment id="C" size="1" spatialDimensions="3" constant="true"/></listOfCompartments>
        <listOfParameters><parameter id="mcf" value="2" constant="true"/></listOfParameters>
        <listOfSpecies>
          <species id="A" compartment="C" initialAmount="2" hasOnlySubstanceUnits="true" boundaryCondition="false" constant="false"/>
          <species id="B" compartment="C" initialAmount="1" hasOnlySubstanceUnits="true" boundaryCondition="false" constant="false"/>
          <species id="D" compartment="C" initialAmount="0" hasOnlySubstanceUnits="true" boundaryCondition="false" constant="false"/>
        </listOfSpecies>
        <listOfReactions>
          <reaction id="rf" reversible="true" fast="true">
            <listOfReactants><speciesReference species="A" stoichiometry="1" constant="true"/></listOfReactants>
            <listOfProducts><speciesReference species="B" stoichiometry="1" constant="true"/></listOfProducts>
            <kineticLaw><math xmlns="http://www.w3.org/1998/Math/MathML">
              <apply><minus/><apply><times/><cn>2</cn><ci>A</ci></apply><ci>B</ci></apply>
            </math></kineticLaw>
          </reaction>
          <reaction id="rs" reversible="false" fast="false">
            <listOfReactants><speciesReference species="B" stoichiometry="1" constant="true"/></listOfReactants>
            <listOfProducts><speciesReference species="D" stoichiometry="1" constant="true"/></listOfProducts>
            <kineticLaw><math xmlns="http://www.w3.org/1998/Math/MathML">
              <apply><times/><cn>0.1</cn><ci>B</ci></apply>
            </math></kineticLaw>
          </reaction>
        </listOfReactions>
        """,
        model_attrs='conversionFactor="mcf"',
    )
    model = SBMLParser().parse(xml)
    outcomes = lower_fast_reactions(model)
    assert not outcomes["rf"].reduced
    assert "conversion factor" in outcomes["rf"].reason


def test_atom_lower_9_balance_with_slow_variable_stoichiometry_refused():
    xml = _fast_sbml("""
        <listOfCompartments><compartment id="C" size="1" spatialDimensions="3" constant="true"/></listOfCompartments>
        <listOfSpecies>
          <species id="A" compartment="C" initialAmount="2" hasOnlySubstanceUnits="true" boundaryCondition="false" constant="false"/>
          <species id="B" compartment="C" initialAmount="1" hasOnlySubstanceUnits="true" boundaryCondition="false" constant="false"/>
          <species id="D" compartment="C" initialAmount="0" hasOnlySubstanceUnits="true" boundaryCondition="false" constant="false"/>
        </listOfSpecies>
        <listOfReactions>
          <reaction id="rf" reversible="true" fast="true">
            <listOfReactants><speciesReference species="A" stoichiometry="1" constant="true"/></listOfReactants>
            <listOfProducts><speciesReference species="B" stoichiometry="1" constant="true"/></listOfProducts>
            <kineticLaw><math xmlns="http://www.w3.org/1998/Math/MathML">
              <apply><minus/><apply><times/><cn>2</cn><ci>A</ci></apply><ci>B</ci></apply>
            </math></kineticLaw>
          </reaction>
          <reaction id="rs" reversible="false" fast="false">
            <listOfReactants><speciesReference id="sr1" species="B" stoichiometry="1" constant="false"/></listOfReactants>
            <listOfProducts><speciesReference species="D" stoichiometry="1" constant="true"/></listOfProducts>
            <kineticLaw><math xmlns="http://www.w3.org/1998/Math/MathML">
              <apply><times/><cn>0.2</cn><ci>B</ci></apply>
            </math></kineticLaw>
          </reaction>
        </listOfReactions>
        <listOfEvents>
          <event id="e1" useValuesFromTriggerTime="true">
            <trigger initialValue="true" persistent="true">
              <math xmlns="http://www.w3.org/1998/Math/MathML">
                <apply><geq/><csymbol encoding="text" definitionURL="http://www.sbml.org/sbml/symbols/time">time</csymbol><cn>1</cn></apply>
              </math>
            </trigger>
            <listOfEventAssignments>
              <eventAssignment variable="sr1"><math xmlns="http://www.w3.org/1998/Math/MathML"><cn>3</cn></math></eventAssignment>
            </listOfEventAssignments>
          </event>
        </listOfEvents>
        """)
    model = SBMLParser().parse(xml)
    outcomes = lower_fast_reactions(model)
    assert not outcomes["rf"].reduced
    assert "variable stoichiometry" in outcomes["rf"].reason


def test_atom_lower_9_balance_with_unstable_repelling_sign_refused():
    xml = _fast_sbml("""
        <listOfCompartments><compartment id="C" size="1" spatialDimensions="3" constant="true"/></listOfCompartments>
        <listOfSpecies>
          <species id="A" compartment="C" initialAmount="2" hasOnlySubstanceUnits="true" boundaryCondition="false" constant="false"/>
          <species id="B" compartment="C" initialAmount="1" hasOnlySubstanceUnits="true" boundaryCondition="false" constant="false"/>
        </listOfSpecies>
        <listOfReactions>
          <reaction id="rf" reversible="true" fast="true">
            <listOfReactants><speciesReference species="A" stoichiometry="1" constant="true"/></listOfReactants>
            <listOfProducts><speciesReference species="B" stoichiometry="1" constant="true"/></listOfProducts>
            <kineticLaw><math xmlns="http://www.w3.org/1998/Math/MathML">
              <apply><minus/><ci>B</ci><apply><times/><cn>2</cn><ci>A</ci></apply></apply>
            </math></kineticLaw>
          </reaction>
        </listOfReactions>
        """)
    model = SBMLParser().parse(xml)
    outcomes = lower_fast_reactions(model)
    assert not outcomes["rf"].reduced
    assert "unstable" in outcomes["rf"].reason


def test_atom_lower_9_fast_reaction_referenced_by_id_refused():
    xml = _fast_sbml("""
        <listOfCompartments><compartment id="C" size="1" spatialDimensions="3" constant="true"/></listOfCompartments>
        <listOfParameters><parameter id="obs" value="0" constant="false"/></listOfParameters>
        <listOfSpecies>
          <species id="A" compartment="C" initialAmount="2" hasOnlySubstanceUnits="true" boundaryCondition="false" constant="false"/>
          <species id="B" compartment="C" initialAmount="1" hasOnlySubstanceUnits="true" boundaryCondition="false" constant="false"/>
        </listOfSpecies>
        <listOfRules>
          <assignmentRule variable="obs">
            <math xmlns="http://www.w3.org/1998/Math/MathML"><ci>rf</ci></math>
          </assignmentRule>
        </listOfRules>
        <listOfReactions>
          <reaction id="rf" reversible="true" fast="true">
            <listOfReactants><speciesReference species="A" stoichiometry="1" constant="true"/></listOfReactants>
            <listOfProducts><speciesReference species="B" stoichiometry="1" constant="true"/></listOfProducts>
            <kineticLaw><math xmlns="http://www.w3.org/1998/Math/MathML">
              <apply><minus/><apply><times/><cn>2</cn><ci>A</ci></apply><ci>B</ci></apply>
            </math></kineticLaw>
          </reaction>
        </listOfReactions>
        """)
    model = SBMLParser().parse(xml)
    outcomes = lower_fast_reactions(model)
    assert not outcomes["rf"].reduced
    assert "referenced by id" in outcomes["rf"].reason
    assert "rf" in model.reactions


# ---------------------------------------------------------------------------
# ATOM-LOWER-10: Formal parameter sharing name with MathML builtin
# ---------------------------------------------------------------------------


def test_atom_lower_10_formal_param_named_like_mathml_builtin(tmp_path: Path):
    xml = """<?xml version="1.0" encoding="UTF-8"?>
<sbml xmlns="http://www.sbml.org/sbml/level3/version2/core" level="3" version="2">
  <model id="fn_formal_builtin">
    <listOfFunctionDefinitions>
      <functionDefinition id="f">
        <math xmlns="http://www.w3.org/1998/Math/MathML">
          <lambda>
            <bvar><ci>exp</ci></bvar>
            <bvar><ci>x</ci></bvar>
            <apply><times/><ci>exp</ci><apply><exp/><ci>x</ci></apply></apply>
          </lambda>
        </math>
      </functionDefinition>
    </listOfFunctionDefinitions>
    <listOfCompartments>
      <compartment id="C" spatialDimensions="3" size="1" constant="true"/>
    </listOfCompartments>
    <listOfSpecies>
      <species id="S1" compartment="C" initialConcentration="1"
               hasOnlySubstanceUnits="false" boundaryCondition="false" constant="false"/>
    </listOfSpecies>
    <listOfReactions>
      <reaction id="r1" reversible="false">
        <listOfProducts>
          <speciesReference species="S1" stoichiometry="1" constant="true"/>
        </listOfProducts>
        <kineticLaw>
          <math xmlns="http://www.w3.org/1998/Math/MathML">
            <apply><ci>f</ci><cn>0.1</cn><apply><times/><cn>0.2</cn><ci>S1</ci></apply></apply>
          </math>
        </kineticLaw>
      </reaction>
    </listOfReactions>
  </model>
</sbml>"""
    path = _write_sbml(tmp_path, "fn_formal_exp.xml", xml)
    rr_end = float(
        roadrunner.RoadRunner(str(path)).simulate(
            0, 2, 21, selections=["time", "[S1]"]
        )[-1, 1]
    )
    bng_end = float(
        bionetgen.from_sbml(str(path), t_end=2, n_steps=20)
        .simulate(method="ode", t_end=2, n_steps=20, rtol=1e-8, atol=1e-10)
        .observables["S1_amt"][-1]
    )
    assert math.isclose(bng_end, rr_end, rel_tol=1e-4)


# ---------------------------------------------------------------------------
# ATOM-LOWER-11: from_sbml and sbml_to_bngl agree with RoadRunner on rate-rule
# concentration species across a discrete compartment volume event
# ---------------------------------------------------------------------------


def test_atom_lower_11_from_sbml_and_sbml_to_bngl_match_roadrunner(tmp_path: Path):
    xml = """<?xml version="1.0" encoding="UTF-8"?>
<sbml xmlns="http://www.sbml.org/sbml/level3/version2/core" level="3" version="2">
  <model id="discrete_vol_rate_rule">
    <listOfCompartments>
      <compartment id="C" spatialDimensions="3" size="2" constant="false"/>
    </listOfCompartments>
    <listOfSpecies>
      <species id="S1" compartment="C" initialConcentration="1"
               hasOnlySubstanceUnits="false" boundaryCondition="true" constant="false"/>
    </listOfSpecies>
    <listOfRules>
      <rateRule variable="S1">
        <math xmlns="http://www.w3.org/1998/Math/MathML"><cn>1</cn></math>
      </rateRule>
    </listOfRules>
    <listOfEvents>
      <event id="e1" useValuesFromTriggerTime="true">
        <trigger initialValue="true" persistent="true">
          <math xmlns="http://www.w3.org/1998/Math/MathML">
            <apply><geq/>
              <csymbol encoding="text" definitionURL="http://www.sbml.org/sbml/symbols/time">time</csymbol>
              <cn>2</cn>
            </apply>
          </math>
        </trigger>
        <listOfEventAssignments>
          <eventAssignment variable="C">
            <math xmlns="http://www.w3.org/1998/Math/MathML"><cn>4</cn></math>
          </eventAssignment>
        </listOfEventAssignments>
      </event>
    </listOfEvents>
  </model>
</sbml>"""
    path = _write_sbml(tmp_path, "discrete_vol_rr.xml", xml)
    rr_res = roadrunner.RoadRunner(str(path)).simulate(
        0, 5, 51, selections=["time", "C", "S1", "[S1]"]
    )
    rr_amt = float(rr_res[-1, 2])
    rr_conc = float(rr_res[-1, 3])
    assert math.isclose(rr_amt, 18.0, rel_tol=1e-5)
    assert math.isclose(rr_conc, 4.5, rel_tol=1e-5)

    # 1. from_sbml (native event path)
    native_res = bionetgen.from_sbml(str(path), t_end=5, n_steps=50).simulate(
        method="ode", t_end=5, n_steps=50
    )
    native_amt = float(native_res.observables["S1_amt"][-1])
    assert math.isclose(native_amt, rr_amt, rel_tol=1e-4)

    # 2. sbml_to_bngl (scheduled actions path)
    bngl_text = bionetgen.sbml_to_bngl(str(path), t_end=5, n_steps=50)
    assert 'setConcentration("@C:M_S1()"' not in bngl_text
    bngl_path = tmp_path / "scheduled.bngl"
    bngl_path.write_text(bngl_text, encoding="utf-8")
    bionetgen.load(str(bngl_path)).execute()
    gdat_lines = [
        line.strip()
        for line in (tmp_path / "scheduled.gdat")
        .read_text(encoding="utf-8")
        .splitlines()
        if line.strip()
    ]
    header = gdat_lines[0].lstrip("#").split()
    last_row = dict(zip(header, (float(tok) for tok in gdat_lines[-1].split())))
    assert math.isclose(last_row["S1_amt"], rr_amt, rel_tol=1e-4)
    assert math.isclose(last_row["S1_amt"], native_amt, rel_tol=1e-4)

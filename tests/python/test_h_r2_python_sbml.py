"""Regression tests for Round 2 Python API, BNGIR, GPU SSA fallback, and SBML Atomizer fixes."""

from __future__ import annotations

import math
from pathlib import Path

import pytest
import roadrunner

import bionetgen
from bionetgen.bngir import semantic_equal

MML_NS = "http://www.w3.org/1998/Math/MathML"
TIME_CSYMBOL = '<csymbol encoding="text" definitionURL="http://www.sbml.org/sbml/symbols/time">time</csymbol>'
DELAY_CSYMBOL = '<csymbol encoding="text" definitionURL="http://www.sbml.org/sbml/symbols/delay">delay</csymbol>'
DISTRIB_NS = "http://www.sbml.org/sbml/level3/version2/distrib/version1"
DYN_NS = "http://www.sbml.org/sbml/level3/version1/dyn/version1"


def _sim_and_compare_rr(
    tmp_path: Path,
    name: str,
    xml: str,
    *,
    t_end: float = 10.0,
    n_steps: int = 100,
    tol: float = 1e-3,
    atomize: bool = False,
) -> tuple[bionetgen.BioNetGenModel, object]:
    p = tmp_path / f"{name}.xml"
    p.write_text(xml, encoding="utf-8")
    m = bionetgen.from_sbml(str(p), atomize=atomize)
    m.generate_network()
    sim = m.simulate(method="ode", t_end=t_end, n_steps=n_steps)

    rr = roadrunner.RoadRunner(xml)
    cols = list(rr.model.getFloatingSpeciesIds()) + list(
        rr.model.getBoundarySpeciesIds()
    )
    rr.timeCourseSelections = ["time", *cols]
    rres = rr.simulate(0.0, t_end, n_steps + 1)

    for j, col in enumerate(cols, start=1):
        bng_key = col if col in sim.observables else f"{col}_amt"
        assert bng_key in sim.observables, f"{name}: missing {col}"
        bng_val = float(sim.observables[bng_key][-1])
        rr_val = float(rres[-1, j])
        assert (
            abs(bng_val - rr_val) <= tol
        ), f"{name} {col}: BNG3={bng_val} vs RoadRunner={rr_val}"
    return m, sim


def test_r2_sbml_01_or_trigger_simultaneous_handoff_and_delayed_nonpersistent(
    tmp_path: Path,
) -> None:
    # 1. Simultaneous crossing at t=2 must fire ONCE (not 0).
    xml_sim = f"""<?xml version="1.0" encoding="UTF-8"?>
<sbml xmlns="http://www.sbml.org/sbml/level3/version2/core" level="3" version="2">
  <model id="or_simultaneous">
    <listOfCompartments><compartment id="c" spatialDimensions="3" size="1" constant="true"/></listOfCompartments>
    <listOfSpecies>
      <species id="A" compartment="c" initialAmount="0" hasOnlySubstanceUnits="true" boundaryCondition="false" constant="false"/>
      <species id="B" compartment="c" initialAmount="0" hasOnlySubstanceUnits="true" boundaryCondition="false" constant="false"/>
      <species id="Count" compartment="c" initialAmount="0" hasOnlySubstanceUnits="true" boundaryCondition="false" constant="false"/>
    </listOfSpecies>
    <listOfRules>
      <rateRule variable="A"><math xmlns="{MML_NS}"><cn>1</cn></math></rateRule>
      <rateRule variable="B"><math xmlns="{MML_NS}"><cn>1</cn></math></rateRule>
    </listOfRules>
    <listOfEvents>
      <event id="e1" useValuesFromTriggerTime="true">
        <trigger initialValue="true" persistent="true">
          <math xmlns="{MML_NS}"><apply><or/><apply><geq/><ci>A</ci><cn>2</cn></apply><apply><geq/><ci>B</ci><cn>2</cn></apply></apply></math>
        </trigger>
        <listOfEventAssignments>
          <eventAssignment variable="Count"><math xmlns="{MML_NS}"><apply><plus/><ci>Count</ci><cn>1</cn></apply></math></eventAssignment>
        </listOfEventAssignments>
      </event>
    </listOfEvents>
  </model>
</sbml>"""
    _, sim_sim = _sim_and_compare_rr(tmp_path, "or_sim", xml_sim, tol=1e-6)
    assert math.isclose(float(sim_sim.observables["Count"][-1]), 1.0, abs_tol=1e-9)

    # 2. initialValue="false" handoff must fire ONCE at t=0 and NOT re-fire when B_1 drops.
    xml_handoff = f"""<?xml version="1.0" encoding="UTF-8"?>
<sbml xmlns="http://www.sbml.org/sbml/level3/version2/core" level="3" version="2">
  <model id="or_handoff">
    <listOfCompartments><compartment id="c" spatialDimensions="3" size="1" constant="true"/></listOfCompartments>
    <listOfSpecies>
      <species id="A" compartment="c" initialAmount="10" hasOnlySubstanceUnits="true" boundaryCondition="false" constant="false"/>
      <species id="B" compartment="c" initialAmount="0" hasOnlySubstanceUnits="true" boundaryCondition="false" constant="false"/>
      <species id="Count" compartment="c" initialAmount="0" hasOnlySubstanceUnits="true" boundaryCondition="false" constant="false"/>
    </listOfSpecies>
    <listOfRules>
      <rateRule variable="A"><math xmlns="{MML_NS}"><cn>-2</cn></math></rateRule>
      <rateRule variable="B"><math xmlns="{MML_NS}"><cn>2</cn></math></rateRule>
    </listOfRules>
    <listOfEvents>
      <event id="e1" useValuesFromTriggerTime="true">
        <trigger initialValue="false" persistent="true">
          <math xmlns="{MML_NS}"><apply><or/><apply><geq/><ci>A</ci><cn>1</cn></apply><apply><geq/><ci>B</ci><cn>1</cn></apply></apply></math>
        </trigger>
        <listOfEventAssignments>
          <eventAssignment variable="Count"><math xmlns="{MML_NS}"><apply><plus/><ci>Count</ci><cn>1</cn></apply></math></eventAssignment>
        </listOfEventAssignments>
      </event>
    </listOfEvents>
  </model>
</sbml>"""
    _, sim_ho = _sim_and_compare_rr(tmp_path, "or_handoff", xml_handoff, tol=1e-6)
    assert math.isclose(float(sim_ho.observables["Count"][-1]), 1.0, abs_tol=1e-9)

    # 3. Delay=0.2 + persistent="true" handoff must fire ONCE (no double-firing):
    # Branch 1 (2 <= A <= 2.8) holds on [1.0, 1.4], Branch 2 (B >= 2.4) rises at t=1.2
    # while Branch 1 is still active, handing off without re-firing when Branch 1 drops at 1.4.
    xml_delay_handoff = f"""<?xml version="1.0" encoding="UTF-8"?>
<sbml xmlns="http://www.sbml.org/sbml/level3/version2/core" level="3" version="2">
  <model id="or_delay_handoff">
    <listOfCompartments><compartment id="c" spatialDimensions="3" size="1" constant="true"/></listOfCompartments>
    <listOfSpecies>
      <species id="A" compartment="c" initialAmount="4.8" hasOnlySubstanceUnits="true" boundaryCondition="false" constant="false"/>
      <species id="B" compartment="c" initialAmount="0.0" hasOnlySubstanceUnits="true" boundaryCondition="false" constant="false"/>
      <species id="Count" compartment="c" initialAmount="0" hasOnlySubstanceUnits="true" boundaryCondition="false" constant="false"/>
    </listOfSpecies>
    <listOfRules>
      <rateRule variable="A"><math xmlns="{MML_NS}"><cn>-2</cn></math></rateRule>
      <rateRule variable="B"><math xmlns="{MML_NS}"><cn>2</cn></math></rateRule>
    </listOfRules>
    <listOfEvents>
      <event id="e1" useValuesFromTriggerTime="true">
        <trigger initialValue="true" persistent="true">
          <math xmlns="{MML_NS}"><apply><or/><apply><and/><apply><leq/><ci>A</ci><cn>2.8</cn></apply><apply><geq/><ci>A</ci><cn>2.0</cn></apply></apply><apply><geq/><ci>B</ci><cn>2.4</cn></apply></apply></math>
        </trigger>
        <delay><math xmlns="{MML_NS}"><cn>0.2</cn></math></delay>
        <listOfEventAssignments>
          <eventAssignment variable="Count"><math xmlns="{MML_NS}"><apply><plus/><ci>Count</ci><cn>1</cn></apply></math></eventAssignment>
        </listOfEventAssignments>
      </event>
    </listOfEvents>
  </model>
</sbml>"""
    p_dh = tmp_path / "or_delay_handoff.xml"
    p_dh.write_text(xml_delay_handoff, encoding="utf-8")
    m_dh = bionetgen.from_sbml(str(p_dh))
    m_dh.generate_network()
    sim_dh = m_dh.simulate(method="ode", t_end=10.0, n_steps=100)
    assert math.isclose(float(sim_dh.observables["Count"][-1]), 1.0, abs_tol=1e-9)

    # 4. Delay + persistent="false" must cancel pending trigger when disjunction drops before delay.
    xml_delay_np = f"""<?xml version="1.0" encoding="UTF-8"?>
<sbml xmlns="http://www.sbml.org/sbml/level3/version2/core" level="3" version="2">
  <model id="or_delay_nonpers">
    <listOfCompartments><compartment id="c" spatialDimensions="3" size="1" constant="true"/></listOfCompartments>
    <listOfSpecies>
      <species id="A" compartment="c" initialAmount="4.8" hasOnlySubstanceUnits="true" boundaryCondition="false" constant="false"/>
      <species id="B" compartment="c" initialAmount="0.0" hasOnlySubstanceUnits="true" boundaryCondition="false" constant="false"/>
      <species id="Count" compartment="c" initialAmount="0" hasOnlySubstanceUnits="true" boundaryCondition="false" constant="false"/>
    </listOfSpecies>
    <listOfRules>
      <rateRule variable="A"><math xmlns="{MML_NS}"><cn>-2</cn></math></rateRule>
      <rateRule variable="B"><math xmlns="{MML_NS}"><cn>2</cn></math></rateRule>
    </listOfRules>
    <listOfEvents>
      <event id="e1" useValuesFromTriggerTime="true">
        <trigger initialValue="true" persistent="false">
          <math xmlns="{MML_NS}"><apply><or/><apply><leq/><ci>A</ci><cn>2</cn></apply><apply><geq/><ci>B</ci><cn>10</cn></apply></apply></math>
        </trigger>
        <delay><math xmlns="{MML_NS}"><cn>0.5</cn></math></delay>
        <listOfEventAssignments>
          <eventAssignment variable="Count"><math xmlns="{MML_NS}"><apply><plus/><ci>Count</ci><cn>1</cn></apply></math></eventAssignment>
        </listOfEventAssignments>
      </event>
    </listOfEvents>
  </model>
</sbml>"""
    _, sim_np = _sim_and_compare_rr(
        tmp_path, "or_delay_nonpers", xml_delay_np, tol=1e-4
    )
    assert math.isclose(float(sim_np.observables["Count"][-1]), 1.0, abs_tol=1e-9)


def test_r2_sbml_02_distrib_ia_priority_order_species_and_bngl_export(
    tmp_path: Path,
) -> None:
    xml_dep = f"""<?xml version="1.0" encoding="UTF-8"?>
<sbml xmlns="http://www.sbml.org/sbml/level3/version2/core"
      xmlns:distrib="{DISTRIB_NS}"
      level="3" version="2" distrib:required="true">
  <model id="distrib_ia_dep">
    <listOfCompartments><compartment id="c" spatialDimensions="3" size="1" constant="true"/></listOfCompartments>
    <listOfSpecies>
      <species id="S" compartment="c" initialAmount="1" hasOnlySubstanceUnits="true" boundaryCondition="false" constant="false"/>
    </listOfSpecies>
    <listOfParameters>
      <parameter id="p_rand" value="0" constant="true"/>
      <parameter id="p_dep" value="0" constant="false"/>
      <parameter id="p_rate" value="0" constant="false"/>
    </listOfParameters>
    <listOfInitialAssignments>
      <initialAssignment symbol="p_rate"><math xmlns="{MML_NS}"><apply><times/><cn>2</cn><ci>p_rand</ci></apply></math></initialAssignment>
      <initialAssignment symbol="S"><math xmlns="{MML_NS}"><apply><plus/><ci>p_rand</ci><cn>10</cn></apply></math></initialAssignment>
      <initialAssignment symbol="p_rand"><math xmlns="{MML_NS}"><apply><csymbol encoding="text" definitionURL="http://www.sbml.org/sbml/symbols/distrib/normal">normal</csymbol><cn>5.0</cn><cn>1e-9</cn></apply></math></initialAssignment>
    </listOfInitialAssignments>
    <listOfRules>
      <assignmentRule variable="p_dep"><math xmlns="{MML_NS}"><apply><times/><cn>3</cn><ci>p_rand</ci></apply></math></assignmentRule>
      <rateRule variable="p_rate"><math xmlns="{MML_NS}"><cn>10</cn></math></rateRule>
    </listOfRules>
  </model>
</sbml>"""
    p_dep = tmp_path / "distrib_dep.xml"
    p_dep.write_text(xml_dep, encoding="utf-8")
    bngl_dep = bionetgen.sbml_to_bngl(str(p_dep))
    assert "begin bng3_events" in bngl_dep
    assert "__distrib_ia_" in bngl_dep
    assert "priority: 1000000000" in bngl_dep
    assert "priority: 999999999" in bngl_dep

    m_dep = bionetgen.from_sbml(str(p_dep))
    m_dep.generate_network()
    sim_dep = m_dep.simulate(method="ode", t_end=2.0, n_steps=20, seed=1)
    assert math.isclose(float(sim_dep.observables["p_rand"][-1]), 5.0, abs_tol=1e-4)
    assert math.isclose(float(sim_dep.observables["p_dep"][-1]), 15.0, abs_tol=1e-4)
    assert math.isclose(float(sim_dep.observables["S_amt"][-1]), 15.0, abs_tol=1e-4)
    assert math.isclose(
        float(sim_dep.observables["p_rate_amt"][-1]), 30.0, abs_tol=1e-4
    )

    xml_conc = f"""<?xml version="1.0" encoding="UTF-8"?>
<sbml xmlns="http://www.sbml.org/sbml/level3/version2/core"
      xmlns:distrib="{DISTRIB_NS}"
      level="3" version="2" distrib:required="true">
  <model id="distrib_ia_conc">
    <listOfCompartments><compartment id="c" spatialDimensions="3" size="2.0" constant="true"/></listOfCompartments>
    <listOfSpecies>
      <species id="S" compartment="c" initialConcentration="1" hasOnlySubstanceUnits="false" boundaryCondition="false" constant="false"/>
    </listOfSpecies>
    <listOfInitialAssignments>
      <initialAssignment symbol="S"><math xmlns="{MML_NS}"><apply><csymbol encoding="text" definitionURL="http://www.sbml.org/sbml/symbols/distrib/normal">normal</csymbol><cn>5.0</cn><cn>1e-9</cn></apply></math></initialAssignment>
    </listOfInitialAssignments>
  </model>
</sbml>"""
    p_conc = tmp_path / "distrib_conc.xml"
    p_conc.write_text(xml_conc, encoding="utf-8")
    m_conc = bionetgen.from_sbml(str(p_conc))
    m_conc.generate_network()
    sim_conc = m_conc.simulate(method="ode", t_end=1.0, n_steps=10, seed=1)
    assert math.isclose(float(sim_conc.observables["S_amt"][-1]), 10.0, abs_tol=1e-4)


def test_r2_sbml_03_piecewise_breakpoints_with_actions_and_state_roots(
    tmp_path: Path,
) -> None:
    xml_sched = f"""<?xml version="1.0" encoding="UTF-8"?>
<sbml xmlns="http://www.sbml.org/sbml/level3/version2/core" level="3" version="2">
  <model id="pw_pulse_sched">
    <listOfCompartments><compartment id="c" spatialDimensions="3" size="1" constant="true"/></listOfCompartments>
    <listOfSpecies>
      <species id="A" compartment="c" initialAmount="0" hasOnlySubstanceUnits="true" boundaryCondition="false" constant="false"/>
      <species id="B" compartment="c" initialAmount="0" hasOnlySubstanceUnits="true" boundaryCondition="false" constant="false"/>
    </listOfSpecies>
    <listOfRules>
      <rateRule variable="A">
        <math xmlns="{MML_NS}">
          <piecewise>
            <piece><cn>100</cn><apply><and/><apply><geq/>{TIME_CSYMBOL}<cn>2.37</cn></apply><apply><lt/>{TIME_CSYMBOL}<cn>2.38</cn></apply></apply></piece>
            <otherwise><cn>0</cn></otherwise>
          </piecewise>
        </math>
      </rateRule>
    </listOfRules>
    <listOfEvents>
      <event id="e1" useValuesFromTriggerTime="true">
        <trigger initialValue="true" persistent="true"><math xmlns="{MML_NS}"><apply><geq/>{TIME_CSYMBOL}<cn>5</cn></apply></math></trigger>
        <listOfEventAssignments><eventAssignment variable="B"><math xmlns="{MML_NS}"><cn>7</cn></math></eventAssignment></listOfEventAssignments>
      </event>
    </listOfEvents>
  </model>
</sbml>"""
    p_sched = tmp_path / "pw_sched.xml"
    p_sched.write_text(xml_sched, encoding="utf-8")
    bngl_sched = bionetgen.sbml_to_bngl(str(p_sched))
    assert "begin actions" in bngl_sched
    assert "__pw_bp_" in bngl_sched
    m_sched = bionetgen.from_sbml(str(p_sched))
    m_sched.generate_network()
    sim_sched = m_sched.simulate(method="ode", t_end=10.0, n_steps=100)
    assert math.isclose(float(sim_sched.observables["A_amt"][-1]), 1.0, abs_tol=1e-4)
    assert math.isclose(float(sim_sched.observables["B_amt"][-1]), 7.0, abs_tol=1e-6)

    xml_mixed = f"""<?xml version="1.0" encoding="UTF-8"?>
<sbml xmlns="http://www.sbml.org/sbml/level3/version2/core" level="3" version="2">
  <model id="piecewise_mixed">
    <listOfCompartments><compartment id="c" spatialDimensions="3" size="1" constant="true"/></listOfCompartments>
    <listOfSpecies>
      <species id="A" compartment="c" initialAmount="0" hasOnlySubstanceUnits="true" boundaryCondition="false" constant="false"/>
    </listOfSpecies>
    <listOfRules>
      <rateRule variable="A">
        <math xmlns="{MML_NS}">
          <piecewise>
            <piece><cn>2</cn><apply><and/><apply><geq/>{TIME_CSYMBOL}<cn>2</cn></apply><apply><lt/><ci>A</ci><cn>5</cn></apply></apply></piece>
            <piece><cn>0.5</cn><apply><geq/><ci>A</ci><cn>5</cn></apply></piece>
            <otherwise><cn>1</cn></otherwise>
          </piecewise>
        </math>
      </rateRule>
    </listOfRules>
  </model>
</sbml>"""
    _, sim_mix = _sim_and_compare_rr(tmp_path, "pw_mixed", xml_mixed, tol=1e-5)
    assert math.isclose(float(sim_mix.observables["A_amt"][-1]), 8.25, abs_tol=1e-4)


def test_r2_sbml_04_dynamic_conversion_factor_and_atomize_mixed(
    tmp_path: Path,
) -> None:
    xml_nonconst = f"""<?xml version="1.0" encoding="UTF-8"?>
<sbml xmlns="http://www.sbml.org/sbml/level3/version2/core" level="3" version="2">
  <model id="cf_nonconst" conversionFactor="cf_dyn">
    <listOfCompartments><compartment id="c" spatialDimensions="3" size="1" constant="true"/></listOfCompartments>
    <listOfSpecies>
      <species id="A" compartment="c" initialAmount="10" hasOnlySubstanceUnits="true" boundaryCondition="false" constant="false"/>
      <species id="B" compartment="c" initialAmount="0" hasOnlySubstanceUnits="true" boundaryCondition="false" constant="false"/>
    </listOfSpecies>
    <listOfParameters><parameter id="cf_dyn" value="1.0" constant="false"/></listOfParameters>
    <listOfReactions>
      <reaction id="r1" reversible="false">
        <listOfReactants><speciesReference species="A" stoichiometry="1" constant="true"/></listOfReactants>
        <listOfProducts><speciesReference species="B" stoichiometry="1" constant="true"/></listOfProducts>
        <kineticLaw><math xmlns="{MML_NS}"><apply><times/><cn>0.2</cn><ci>A</ci></apply></math></kineticLaw>
      </reaction>
    </listOfReactions>
    <listOfEvents>
      <event id="e1" useValuesFromTriggerTime="true">
        <trigger initialValue="true" persistent="true"><math xmlns="{MML_NS}"><apply><geq/>{TIME_CSYMBOL}<cn>2</cn></apply></math></trigger>
        <listOfEventAssignments><eventAssignment variable="cf_dyn"><math xmlns="{MML_NS}"><cn>2.0</cn></math></eventAssignment></listOfEventAssignments>
      </event>
    </listOfEvents>
  </model>
</sbml>"""
    _sim_and_compare_rr(tmp_path, "cf_nonconst", xml_nonconst, tol=1e-4)

    xml_mixed = f"""<?xml version="1.0" encoding="UTF-8"?>
<sbml xmlns="http://www.sbml.org/sbml/level3/version2/core" level="3" version="2">
  <model id="cf_dynamic_comp" conversionFactor="cf_model">
    <listOfCompartments><compartment id="c" spatialDimensions="3" size="2" constant="false"/></listOfCompartments>
    <listOfSpecies>
      <species id="A" compartment="c" initialConcentration="5" hasOnlySubstanceUnits="false" boundaryCondition="false" constant="false" conversionFactor="cf_A"/>
      <species id="B" compartment="c" initialConcentration="1" hasOnlySubstanceUnits="false" boundaryCondition="false" constant="false"/>
    </listOfSpecies>
    <listOfParameters>
      <parameter id="cf_model" value="2.0" constant="true"/>
      <parameter id="cf_A" value="0.5" constant="true"/>
      <parameter id="kf" value="0.3" constant="true"/>
      <parameter id="kr" value="0.1" constant="true"/>
    </listOfParameters>
    <listOfRules><rateRule variable="c"><math xmlns="{MML_NS}"><cn>0.1</cn></math></rateRule></listOfRules>
    <listOfReactions>
      <reaction id="r1" reversible="true">
        <listOfReactants><speciesReference species="A" stoichiometry="1" constant="true"/></listOfReactants>
        <listOfProducts><speciesReference species="B" stoichiometry="1" constant="true"/></listOfProducts>
        <kineticLaw><math xmlns="{MML_NS}"><apply><times/><ci>c</ci><apply><minus/><apply><times/><ci>kf</ci><ci>A</ci></apply><apply><times/><ci>kr</ci><ci>B</ci></apply></apply></apply></math></kineticLaw>
      </reaction>
    </listOfReactions>
  </model>
</sbml>"""
    _sim_and_compare_rr(tmp_path, "cf_dyn_a0", xml_mixed, tol=1e-4, atomize=False)
    _sim_and_compare_rr(tmp_path, "cf_dyn_a1", xml_mixed, tol=1e-4, atomize=True)


def test_r2_sbml_05_valid_one_to_one_multi_intra_species_reaction(
    tmp_path: Path,
) -> None:
    xml_valid_1to1 = f"""<?xml version="1.0" encoding="UTF-8"?>
<sbml xmlns="http://www.sbml.org/sbml/level3/version1/core"
      xmlns:multi="http://www.sbml.org/sbml/level3/version1/multi/version1"
      level="3" version="1" multi:required="true">
  <model id="intra_1to1_valid">
    <listOfCompartments>
      <compartment id="cell" spatialDimensions="3" size="1" constant="true" multi:isType="false"/>
    </listOfCompartments>
    <multi:listOfSpeciesTypes>
      <multi:speciesType multi:id="stA" multi:compartment="cell">
        <multi:listOfSpeciesFeatureTypes>
          <multi:speciesFeatureType multi:id="phos" multi:occur="1">
            <multi:listOfPossibleSpeciesFeatureValues>
              <multi:possibleSpeciesFeatureValue multi:id="U"/>
              <multi:possibleSpeciesFeatureValue multi:id="P"/>
            </multi:listOfPossibleSpeciesFeatureValues>
          </multi:speciesFeatureType>
        </multi:listOfSpeciesFeatureTypes>
      </multi:speciesType>
    </multi:listOfSpeciesTypes>
    <listOfSpecies>
      <species id="A_U" compartment="cell" initialAmount="10" hasOnlySubstanceUnits="true" boundaryCondition="false" constant="false" multi:speciesType="stA">
        <multi:listOfSpeciesFeatures>
          <multi:speciesFeature multi:speciesFeatureType="phos" multi:occur="1">
            <multi:listOfSpeciesFeatureValues>
              <multi:speciesFeatureValue multi:value="U"/>
            </multi:listOfSpeciesFeatureValues>
          </multi:speciesFeature>
        </multi:listOfSpeciesFeatures>
      </species>
      <species id="A_P" compartment="cell" initialAmount="0" hasOnlySubstanceUnits="true" boundaryCondition="false" constant="false" multi:speciesType="stA">
        <multi:listOfSpeciesFeatures>
          <multi:speciesFeature multi:speciesFeatureType="phos" multi:occur="1">
            <multi:listOfSpeciesFeatureValues>
              <multi:speciesFeatureValue multi:value="P"/>
            </multi:listOfSpeciesFeatureValues>
          </multi:speciesFeature>
        </multi:listOfSpeciesFeatures>
      </species>
    </listOfSpecies>
    <listOfParameters><parameter id="kf" value="0.5" constant="true"/></listOfParameters>
    <listOfReactions>
      <multi:intraSpeciesReaction id="phosphorylate" reversible="false">
        <listOfReactants><speciesReference species="A_U" stoichiometry="1" constant="true"/></listOfReactants>
        <listOfProducts><speciesReference species="A_P" stoichiometry="1" constant="true"/></listOfProducts>
        <kineticLaw><math xmlns="{MML_NS}"><apply><times/><ci>kf</ci><ci>A_U</ci></apply></math></kineticLaw>
      </multi:intraSpeciesReaction>
    </listOfReactions>
  </model>
</sbml>"""
    p = tmp_path / "intra_1to1.xml"
    p.write_text(xml_valid_1to1, encoding="utf-8")
    m = bionetgen.from_sbml(str(p), atomize=True)
    m.generate_network()
    sim = m.simulate(method="ode", t_end=10.0, n_steps=50)
    assert math.isclose(
        float(sim.observables["A_P_amt"][-1]),
        10.0 * (1.0 - math.exp(-5.0)),
        rel_tol=1e-4,
    )


def test_r2_sbml_06_algebraic_combo_comp_tcf_and_delay_event(
    tmp_path: Path,
) -> None:
    xml_alg = f"""<?xml version="1.0" encoding="UTF-8"?>
<sbml xmlns="http://www.sbml.org/sbml/level3/version2/core" level="3" version="2">
  <model id="alg_combo">
    <listOfCompartments><compartment id="c" spatialDimensions="3" size="1" constant="true"/></listOfCompartments>
    <listOfSpecies>
      <species id="A" compartment="c" initialAmount="8" hasOnlySubstanceUnits="true" boundaryCondition="false" constant="false"/>
      <species id="B" compartment="c" initialAmount="2" hasOnlySubstanceUnits="true" boundaryCondition="false" constant="false"/>
      <species id="D" compartment="c" initialAmount="0" hasOnlySubstanceUnits="true" boundaryCondition="false" constant="false"/>
    </listOfSpecies>
    <listOfParameters>
      <parameter id="tot" value="10" constant="false"/>
    </listOfParameters>
    <listOfRules>
      <rateRule variable="A"><math xmlns="{MML_NS}"><apply><times/><cn>-0.2</cn><ci>A</ci></apply></math></rateRule>
      <algebraicRule><math xmlns="{MML_NS}"><apply><minus/><apply><plus/><ci>A</ci><ci>B</ci></apply><ci>tot</ci></apply></math></algebraicRule>
    </listOfRules>
    <listOfEvents>
      <event id="e_tot" useValuesFromTriggerTime="true">
        <trigger initialValue="true" persistent="true"><math xmlns="{MML_NS}"><apply><geq/><ci>B</ci><cn>5</cn></apply></math></trigger>
        <listOfEventAssignments>
          <eventAssignment variable="tot"><math xmlns="{MML_NS}"><cn>20</cn></math></eventAssignment>
          <eventAssignment variable="D"><math xmlns="{MML_NS}"><ci>B</ci></math></eventAssignment>
        </listOfEventAssignments>
      </event>
    </listOfEvents>
  </model>
</sbml>"""
    p_alg = tmp_path / "alg_combo.xml"
    p_alg.write_text(xml_alg, encoding="utf-8")
    m_alg = bionetgen.from_sbml(str(p_alg))
    m_alg.generate_network()
    sim_alg = m_alg.simulate(method="ode", t_end=10.0, n_steps=100)
    assert math.isclose(
        float(sim_alg.observables["A_amt"][-1]), 8.0 * math.exp(-2.0), rel_tol=1e-5
    )
    assert math.isclose(float(sim_alg.observables["D_amt"][-1]), 5.0, abs_tol=1e-4)

    xml_tcf = f"""<?xml version="1.0" encoding="UTF-8"?>
<sbml xmlns="http://www.sbml.org/sbml/level3/version2/core" level="3" version="2">
  <model id="top_tcf">
    <listOfCompartments><compartment id="c" spatialDimensions="3" size="1" constant="true"/></listOfCompartments>
    <listOfSpecies>
      <species id="A" compartment="c" initialAmount="0" hasOnlySubstanceUnits="true" boundaryCondition="false" constant="false"/>
    </listOfSpecies>
    <listOfParameters>
      <parameter id="t_cf" value="0.5" constant="true"/>
      <parameter id="sub1__k" value="1" constant="false"/>
    </listOfParameters>
    <listOfRules>
      <rateRule variable="A">
        <math xmlns="{MML_NS}"><apply><divide/><apply><times/><ci>sub1__k</ci><apply><divide/>{TIME_CSYMBOL}<ci>t_cf</ci></apply></apply><ci>t_cf</ci></apply></math>
      </rateRule>
    </listOfRules>
    <listOfEvents>
      <event id="sub1__e_sub" useValuesFromTriggerTime="true">
        <trigger initialValue="true" persistent="true">
          <math xmlns="{MML_NS}"><apply><geq/><apply><divide/>{TIME_CSYMBOL}<ci>t_cf</ci></apply><cn>2</cn></apply></math>
        </trigger>
        <listOfEventAssignments><eventAssignment variable="sub1__k"><math xmlns="{MML_NS}"><cn>3</cn></math></eventAssignment></listOfEventAssignments>
      </event>
    </listOfEvents>
  </model>
</sbml>"""
    _sim_and_compare_rr(tmp_path, "comp_tcf", xml_tcf, tol=1e-4)

    xml_delay = f"""<?xml version="1.0" encoding="UTF-8"?>
<sbml xmlns="http://www.sbml.org/sbml/level3/version2/core" level="3" version="2">
  <model id="delay_in_event">
    <listOfCompartments><compartment id="c" spatialDimensions="3" size="1" constant="true"/></listOfCompartments>
    <listOfSpecies>
      <species id="A" compartment="c" initialAmount="1" hasOnlySubstanceUnits="true" boundaryCondition="false" constant="false"/>
      <species id="B" compartment="c" initialAmount="0" hasOnlySubstanceUnits="true" boundaryCondition="false" constant="false"/>
    </listOfSpecies>
    <listOfRules><rateRule variable="A"><math xmlns="{MML_NS}"><cn>1</cn></math></rateRule></listOfRules>
    <listOfEvents>
      <event id="e1" useValuesFromTriggerTime="true">
        <trigger initialValue="true" persistent="true"><math xmlns="{MML_NS}"><apply><geq/>{TIME_CSYMBOL}<cn>4</cn></apply></math></trigger>
        <listOfEventAssignments>
          <eventAssignment variable="B"><math xmlns="{MML_NS}"><apply>{DELAY_CSYMBOL}<ci>A</ci><cn>1.5</cn></apply></math></eventAssignment>
        </listOfEventAssignments>
      </event>
    </listOfEvents>
  </model>
</sbml>"""
    p_del = tmp_path / "delay_in_ev.xml"
    p_del.write_text(xml_delay, encoding="utf-8")
    m_del = bionetgen.from_sbml(str(p_del))
    m_del.generate_network()
    sim_del = m_del.simulate(method="ode", t_end=10.0, n_steps=100)
    assert math.isclose(float(sim_del.observables["B_amt"][-1]), 3.5, abs_tol=1e-5)


def test_r2_sbml_07_dyn_package_import_and_fail_closed_controls(
    tmp_path: Path,
) -> None:
    xml_dyn_ok = f"""<?xml version="1.0" encoding="UTF-8"?>
<sbml xmlns="http://www.sbml.org/sbml/level3/version1/core"
      xmlns:dyn="{DYN_NS}"
      level="3" version="1" dyn:required="true">
  <model id="dyn_comp">
    <listOfCompartments>
      <compartment id="c" spatialDimensions="3" size="1" constant="false" dyn:cboTerm="http://cbo.biocomplexity.indiana.edu/svn/cbo/trunk/CBO_1_0.owl#Cell"/>
    </listOfCompartments>
    <listOfSpecies>
      <species id="A" compartment="c" initialAmount="1" hasOnlySubstanceUnits="true" boundaryCondition="false" constant="false"/>
    </listOfSpecies>
    <listOfEvents>
      <event id="e_dyn" useValuesFromTriggerTime="true" dyn:cboTerm="http://cbo.biocomplexity.indiana.edu/svn/cbo/trunk/CBO_1_0.owl#CellGrowth">
        <trigger initialValue="true" persistent="true"><math xmlns="{MML_NS}"><apply><geq/>{TIME_CSYMBOL}<cn>2</cn></apply></math></trigger>
        <listOfEventAssignments><eventAssignment variable="c"><math xmlns="{MML_NS}"><cn>2</cn></math></eventAssignment></listOfEventAssignments>
        <dyn:listOfElements>
          <dyn:dynElement dyn:idRef="c" dyn:metaidRef=""/>
        </dyn:listOfElements>
      </event>
    </listOfEvents>
  </model>
</sbml>"""
    p_ok = tmp_path / "dyn_ok.xml"
    p_ok.write_text(xml_dyn_ok, encoding="utf-8")
    m_ok = bionetgen.from_sbml(str(p_ok))
    m_ok.generate_network()
    sim_ok = m_ok.simulate(method="ode", t_end=4.0, n_steps=20)
    assert math.isclose(float(sim_ok.observables["A_amt"][-1]), 1.0, abs_tol=1e-6)

    xml_dyn_spatial = f"""<?xml version="1.0" encoding="UTF-8"?>
<sbml xmlns="http://www.sbml.org/sbml/level3/version1/core"
      xmlns:dyn="{DYN_NS}"
      level="3" version="1" dyn:required="true">
  <model id="dyn_spatial">
    <listOfCompartments>
      <compartment id="c" spatialDimensions="3" size="1" constant="true">
        <dyn:listOfSpatialComponents>
          <dyn:spatialComponent dyn:spatialIndex="cartesianX" dyn:variable="x_pos"/>
        </dyn:listOfSpatialComponents>
      </compartment>
    </listOfCompartments>
    <listOfParameters><parameter id="x_pos" value="0" constant="false"/></listOfParameters>
    <listOfSpecies>
      <species id="A" compartment="c" initialAmount="1" hasOnlySubstanceUnits="true" boundaryCondition="false" constant="false"/>
    </listOfSpecies>
  </model>
</sbml>"""
    p_bad = tmp_path / "dyn_bad.xml"
    p_bad.write_text(xml_dyn_spatial, encoding="utf-8")
    with pytest.raises(bionetgen.BioNetGenError, match="package:dyn"):
        bionetgen.from_sbml(str(p_bad))


def test_r2_stoch_05_batch_ssa_auto_cpu_fallback(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    p = tmp_path / "time_ssa.bngl"
    p.write_text(
        """begin model
begin parameters
  k 1.0
end parameters
begin molecule types
  A()
end molecule types
begin seed species
  A() 50
end seed species
begin observables
  Molecules A_tot A()
end observables
begin reaction rules
  A() -> 0 k * (1 + 0.01 * A_tot)
end reaction rules
end model
""",
        encoding="utf-8",
    )
    m = bionetgen.load(str(p))
    m.generate_network()
    res = m.simulate_batch_ssa(batch_size=4, t_end=1.0, n_steps=10, backend="auto")
    assert len(res["observable_means"]["A_tot"]) == 11

    # Verify explicit GPU fallback path even if GPU runtime raises unavailable/unsupported error.
    from bionetgen import model as model_mod

    called = {"gpu": 0, "cpu": 0}
    orig_cpu = model_mod._cpp.simulate_batch_ssa_cpu

    def fake_gpu(*args, **kwargs):
        called["gpu"] += 1
        raise RuntimeError("Metal GPU backend failed; falling back to CPU")

    def wrapped_cpu(*args, **kwargs):
        called["cpu"] += 1
        return orig_cpu(*args, **kwargs)

    monkeypatch.setattr(model_mod._cpp, "default_gpu_backend", lambda: "metal")
    monkeypatch.setattr(model_mod._cpp, "simulate_batch_ssa_gpu", fake_gpu)
    monkeypatch.setattr(model_mod._cpp, "simulate_batch_ssa_cpu", wrapped_cpu)

    res_auto = m.simulate_batch_ssa(batch_size=2, t_end=1.0, n_steps=5, backend="auto")
    assert called == {"gpu": 1, "cpu": 1}
    assert len(res_auto["observable_means"]["A_tot"]) == 6
    with pytest.raises(RuntimeError, match="falling back to CPU"):
        m.simulate_batch_ssa(batch_size=2, t_end=1.0, n_steps=5, backend="metal")


def test_r2_api_01_bngir_equivalent_multippattern_observables(tmp_path: Path) -> None:
    p1 = tmp_path / "m1.bngl"
    p2 = tmp_path / "m2.bngl"
    p3 = tmp_path / "m3_extra_state.bngl"
    p4 = tmp_path / "m4_extra_state_wild.bngl"

    p1.write_text(
        """begin model
begin molecule types
  A(s~U~P)
end molecule types
begin seed species
  A(s~U) 10
end seed species
begin observables
  Molecules Atot A(s~U), A(s~P)
end observables
begin reaction rules
  A(s~U) -> A(s~P) 1
end reaction rules
end model
""",
        encoding="utf-8",
    )
    p2.write_text(
        p1.read_text(encoding="utf-8").replace("A(s~U), A(s~P)", "A()"),
        encoding="utf-8",
    )
    assert semantic_equal(bionetgen.load(str(p1)), bionetgen.load(str(p2))) is True

    # Negative control: reachable third state A(s~X) must NOT yield false positive.
    p3.write_text(
        """begin model
begin molecule types
  A(s~U~P~X)
end molecule types
begin seed species
  A(s~U) 10
end seed species
begin observables
  Molecules Atot A(s~U), A(s~P)
end observables
begin reaction rules
  A(s~U) -> A(s~P) 1
  A(s~P) -> A(s~X) 1
end reaction rules
end model
""",
        encoding="utf-8",
    )
    p4.write_text(
        p3.read_text(encoding="utf-8").replace("A(s~U), A(s~P)", "A()"),
        encoding="utf-8",
    )
    assert semantic_equal(bionetgen.load(str(p3)), bionetgen.load(str(p4))) is False


def test_r2_api_02_and_04_crn_compartments_and_seed_species_prefix(
    tmp_path: Path,
) -> None:
    p = tmp_path / "comp_crn.bngl"
    p.write_text(
        """begin model
begin compartments
  EC 3 10
  PM 2 1 EC
end compartments
begin molecule types
  A(r)
  R(a)
end molecule types
begin seed species
  @EC:A(r) 100
  @PM:R(a) 50
end seed species
begin reaction rules
  A(r)@EC + R(a)@PM <-> A(r!1)@PM.R(a!1)@PM 0.1, 0.2
end reaction rules
end model
""",
        encoding="utf-8",
    )
    m = bionetgen.load(str(p))
    crn = m.to_crn()
    assert "compartments" in crn
    assert [c["name"] for c in crn["compartments"]] == ["EC", "PM"]
    assert crn["compartments"][0]["volume"] == pytest.approx(10.0)
    assert crn["reactions"][0]["rate_law"]["factor"] == pytest.approx(0.1)

    m.set_seed_species_amount("@EC:A(r)", 25.0)
    assert math.isclose(float(m.seed_species[0].amount.to_string()), 25.0)
    m.move_species_to_compartment("@EC:A(r)", "PM")
    assert m.seed_species[0].compartment == "PM"
    m.remove_seed_species("@PM:A(r)")
    assert len(m.seed_species) == 1
    m.add_seed_species("@EC:A(r)", 12.0)
    assert len(m.seed_species) == 2
    assert m.seed_species[1].compartment == "EC"
    with pytest.raises(ValueError, match="conflicts"):
        m.set_seed_species_amount("@EC:A(r)", 5.0, compartment="PM")

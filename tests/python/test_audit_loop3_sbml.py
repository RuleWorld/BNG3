"""Loop 3 audit regression tests for SBML Atomizer Core, Multi, Comp, Events, and Delay.

Covers confirmed bugs:
- L3-09-01: Scheduled-action event lowering preserves compartment volume scaling for
  initialAssignment compartments and routes dynamically event-modified compartments
  to the native event runtime rather than silently scaling by 1.0.
- L3-09-02: Delayed ``useValuesFromTriggerTime="true"`` native events evaluate the
  assigned concentration RHS at trigger time and apply the compartment volume at
  execution time (SBML L3V2 Core Sec. 4.12.5).
- L3-09-03: Core SBML rate factorization applies the exact volume/symmetry divisor
  when stripping concentration reactant factors from higher-order or functional laws.
- L3-09-05: SBML-Multi DNF reactant expansion preserves spectator component states on
  products (both ``occur > 1`` partial subsets and ``subListOfSpeciesFeatures``
  ``or``/``not``), eliminating corrupt wildcard ``~?`` species.
- L3-09-06: SBML-Multi reversible rules with outer compartment factors
  ``C * (kf * R - kr * P)`` split cleanly into directional elementary rules, and
  unfactorable aggregate ``TotalRate`` laws on abstract Multi patterns fail closed.
- Hosted CI contracts: SSTS 00937 ``delay(sin(time), 1.5)`` and Issue-161 concrete
  repeated-feature naming.
"""

from __future__ import annotations

import math
from pathlib import Path

import libsbml
import numpy as np
import pytest
import roadrunner

import bionetgen
from bionetgen.atomizer.modern import Atomizer

MATHML_NS = "http://www.w3.org/1998/Math/MathML"
MULTI_NS = "http://www.sbml.org/sbml/level3/version1/multi/version1"
COMP_NS = "http://www.sbml.org/sbml/level3/version1/comp/version1"
TIME_CSYMBOL = (
    '<csymbol encoding="text" '
    'definitionURL="http://www.sbml.org/sbml/symbols/time">time</csymbol>'
)
DELAY_CSYMBOL = (
    '<csymbol encoding="text" '
    'definitionURL="http://www.sbml.org/sbml/symbols/delay">delay</csymbol>'
)


def _assert_valid_sbml(xml: str, allowed_errors: set[int] | None = None) -> None:
    doc = libsbml.readSBMLFromString(xml)
    assert doc.getNumErrors() == 0, doc.getErrorLog().toString()
    doc.checkConsistency()
    allowed = allowed_errors or set()
    errors = [
        (doc.getError(i).getErrorId(), doc.getError(i).getMessage())
        for i in range(doc.getNumErrors())
        if doc.getError(i).getSeverity() >= libsbml.LIBSBML_SEV_ERROR
        and doc.getError(i).getErrorId() not in allowed
    ]
    assert not errors, errors


# ---------------------------------------------------------------------------
# L3-09-01: Event lowering preserves compartment volume scaling
# ---------------------------------------------------------------------------


def test_l3_09_01_scheduled_event_initial_assignment_compartment_volume(tmp_path: Path):
    """Variant A: constant compartment with initialAssignment C=4 scales [A]=3 to amount=12."""

    xml = f"""<?xml version="1.0" encoding="UTF-8"?>
<sbml xmlns="http://www.sbml.org/sbml/level3/version2/core" level="3" version="2">
  <model id="m_ia">
    <listOfCompartments><compartment id="C" spatialDimensions="3" constant="true"/></listOfCompartments>
    <listOfSpecies>
      <species id="A" compartment="C" initialConcentration="5.0"
               hasOnlySubstanceUnits="false" boundaryCondition="false" constant="false"/>
    </listOfSpecies>
    <listOfInitialAssignments>
      <initialAssignment symbol="C"><math xmlns="{MATHML_NS}"><cn>4.0</cn></math></initialAssignment>
    </listOfInitialAssignments>
    <listOfReactions>
      <reaction id="r1" reversible="false">
        <listOfReactants><speciesReference species="A" stoichiometry="1" constant="true"/></listOfReactants>
        <kineticLaw><math xmlns="{MATHML_NS}"><apply><times/><ci>C</ci><cn>0.2</cn><ci>A</ci></apply></math></kineticLaw>
      </reaction>
    </listOfReactions>
    <listOfEvents>
      <event id="e1" useValuesFromTriggerTime="true">
        <trigger initialValue="true" persistent="true">
          <math xmlns="{MATHML_NS}"><apply><geq/>{TIME_CSYMBOL}<cn>2.0</cn></apply></math>
        </trigger>
        <listOfEventAssignments>
          <eventAssignment variable="A"><math xmlns="{MATHML_NS}"><cn>3.0</cn></math></eventAssignment>
        </listOfEventAssignments>
      </event>
    </listOfEvents>
  </model>
</sbml>"""
    _assert_valid_sbml(xml)
    xp = tmp_path / "m_ia.xml"
    xp.write_text(xml, encoding="utf-8")

    bngl = bionetgen.sbml_to_bngl(str(xp), t_end=5.0, n_steps=50)
    assert 'setConcentration("@C:M_A()", "12")' in bngl

    rr = roadrunner.RoadRunner(str(xp))
    rr.timeCourseSelections = ["time", "A", "[A]"]
    rr_res = rr.simulate(0.0, 5.0, 51)

    m = bionetgen.from_sbml(str(xp))
    res = m.simulate(method="ode", t_end=5.0, n_steps=50, rtol=1e-9, atol=1e-12)
    np.testing.assert_allclose(
        res.observables["A_amt"], rr_res[:, 1], rtol=1e-4, atol=1e-6
    )


def test_l3_09_01_two_events_changing_compartment_then_species(tmp_path: Path):
    """Variant B: Event 1 sets C=5 at t=1, Event 2 sets [A]=3 at t=2 -> amount=15."""

    xml = f"""<?xml version="1.0" encoding="UTF-8"?>
<sbml xmlns="http://www.sbml.org/sbml/level3/version2/core" level="3" version="2">
  <model id="m_2ev">
    <listOfCompartments><compartment id="C" spatialDimensions="3" size="2.0" constant="false"/></listOfCompartments>
    <listOfSpecies>
      <species id="A" compartment="C" initialConcentration="5.0"
               hasOnlySubstanceUnits="false" boundaryCondition="false" constant="false"/>
    </listOfSpecies>
    <listOfParameters><parameter id="k" value="0.2" constant="true"/></listOfParameters>
    <listOfReactions>
      <reaction id="r1" reversible="false">
        <listOfReactants><speciesReference species="A" stoichiometry="1" constant="true"/></listOfReactants>
        <kineticLaw><math xmlns="{MATHML_NS}"><apply><times/><ci>C</ci><ci>k</ci><ci>A</ci></apply></math></kineticLaw>
      </reaction>
    </listOfReactions>
    <listOfEvents>
      <event id="e1" useValuesFromTriggerTime="true">
        <trigger initialValue="true" persistent="true">
          <math xmlns="{MATHML_NS}"><apply><geq/>{TIME_CSYMBOL}<cn>1.0</cn></apply></math>
        </trigger>
        <listOfEventAssignments>
          <eventAssignment variable="C"><math xmlns="{MATHML_NS}"><cn>5.0</cn></math></eventAssignment>
        </listOfEventAssignments>
      </event>
      <event id="e2" useValuesFromTriggerTime="true">
        <trigger initialValue="true" persistent="true">
          <math xmlns="{MATHML_NS}"><apply><geq/>{TIME_CSYMBOL}<cn>2.0</cn></apply></math>
        </trigger>
        <listOfEventAssignments>
          <eventAssignment variable="A"><math xmlns="{MATHML_NS}"><cn>3.0</cn></math></eventAssignment>
        </listOfEventAssignments>
      </event>
    </listOfEvents>
  </model>
</sbml>"""
    _assert_valid_sbml(xml)
    xp = tmp_path / "m_2ev.xml"
    xp.write_text(xml, encoding="utf-8")

    bngl = bionetgen.sbml_to_bngl(str(xp), t_end=5.0, n_steps=50)
    assert 'setConcentration("@C:M_A()", "3")' not in bngl

    rr = roadrunner.RoadRunner(str(xp))
    rr.timeCourseSelections = ["time", "A", "C"]
    rr_res = rr.simulate(0.0, 5.0, 51)

    m = bionetgen.from_sbml(str(xp))
    res = m.simulate(method="ode", t_end=5.0, n_steps=50, rtol=1e-9, atol=1e-12)
    np.testing.assert_allclose(
        res.observables["A_amt"], rr_res[:, 1], rtol=1e-4, atol=1e-6
    )
    np.testing.assert_allclose(
        res.observables["C_amt"], rr_res[:, 2], rtol=1e-6, atol=1e-8
    )


# ---------------------------------------------------------------------------
# L3-09-02: Delayed useValuesFromTriggerTime="true" execution-time volume
# ---------------------------------------------------------------------------


def test_l3_09_02_delayed_trigger_time_event_scales_by_execution_time_volume(
    tmp_path: Path,
):
    """Delayed event with useValuesFromTriggerTime=true snapshots [A]+1 at t=1 and
    multiplies by C(3)=5 (not C(1)=2) when applying at t=3."""

    xml = f"""<?xml version="1.0" encoding="UTF-8"?>
<sbml xmlns="http://www.sbml.org/sbml/level3/version2/core" level="3" version="2">
  <model id="m_delayed_ev">
    <listOfCompartments><compartment id="C" spatialDimensions="3" size="2.0" constant="false"/></listOfCompartments>
    <listOfSpecies>
      <species id="A" compartment="C" initialConcentration="5.0"
               hasOnlySubstanceUnits="false" boundaryCondition="false" constant="false"/>
    </listOfSpecies>
    <listOfParameters><parameter id="k" value="0.2" constant="true"/></listOfParameters>
    <listOfReactions>
      <reaction id="r1" reversible="false">
        <listOfReactants><speciesReference species="A" stoichiometry="1" constant="true"/></listOfReactants>
        <kineticLaw><math xmlns="{MATHML_NS}"><apply><times/><ci>C</ci><ci>k</ci><ci>A</ci></apply></math></kineticLaw>
      </reaction>
    </listOfReactions>
    <listOfEvents>
      <event id="e_delayed" useValuesFromTriggerTime="true">
        <trigger initialValue="true" persistent="true">
          <math xmlns="{MATHML_NS}"><apply><geq/>{TIME_CSYMBOL}<cn>1.0</cn></apply></math>
        </trigger>
        <delay><math xmlns="{MATHML_NS}"><cn>2.0</cn></math></delay>
        <listOfEventAssignments>
          <eventAssignment variable="A">
            <math xmlns="{MATHML_NS}"><apply><plus/><ci>A</ci><cn>1.0</cn></apply></math>
          </eventAssignment>
        </listOfEventAssignments>
      </event>
      <event id="e_comp" useValuesFromTriggerTime="true">
        <trigger initialValue="true" persistent="true">
          <math xmlns="{MATHML_NS}"><apply><geq/>{TIME_CSYMBOL}<cn>2.0</cn></apply></math>
        </trigger>
        <listOfEventAssignments>
          <eventAssignment variable="C"><math xmlns="{MATHML_NS}"><cn>5.0</cn></math></eventAssignment>
        </listOfEventAssignments>
      </event>
    </listOfEvents>
  </model>
</sbml>"""
    _assert_valid_sbml(xml)
    xp = tmp_path / "m_delayed.xml"
    xp.write_text(xml, encoding="utf-8")

    rr = roadrunner.RoadRunner(str(xp))
    rr.timeCourseSelections = ["time", "[A]", "A", "C"]
    rr_res = rr.simulate(0.0, 5.0, 51)

    m = bionetgen.from_sbml(str(xp))
    res = m.simulate(method="ode", t_end=5.0, n_steps=50, rtol=1e-9, atol=1e-12)
    bng_amt = np.asarray(res.observables["A_amt"], dtype=float)
    bng_vol = np.asarray(res.observables["C_amt"], dtype=float)
    np.testing.assert_allclose(bng_amt, rr_res[:, 2], rtol=1e-4, atol=1e-6)
    np.testing.assert_allclose(bng_amt / bng_vol, rr_res[:, 1], rtol=1e-4, atol=1e-6)


def test_l3_09_02_delayed_trigger_time_event_with_rate_rule_compartment(
    tmp_path: Path,
):
    """Delayed useValuesFromTriggerTime=true event with dC/dt = 1.0 uses C(t_exec)."""

    xml = f"""<?xml version="1.0" encoding="UTF-8"?>
<sbml xmlns="http://www.sbml.org/sbml/level3/version2/core" level="3" version="2">
  <model id="m_delayed_rr">
    <listOfCompartments><compartment id="C" spatialDimensions="3" size="2.0" constant="false"/></listOfCompartments>
    <listOfSpecies>
      <species id="A" compartment="C" initialConcentration="5.0"
               hasOnlySubstanceUnits="false" boundaryCondition="false" constant="false"/>
    </listOfSpecies>
    <listOfParameters><parameter id="k" value="0.2" constant="true"/></listOfParameters>
    <listOfRules>
      <rateRule variable="C"><math xmlns="{MATHML_NS}"><cn>1.0</cn></math></rateRule>
    </listOfRules>
    <listOfReactions>
      <reaction id="r1" reversible="false">
        <listOfReactants><speciesReference species="A" stoichiometry="1" constant="true"/></listOfReactants>
        <kineticLaw><math xmlns="{MATHML_NS}"><apply><times/><ci>C</ci><ci>k</ci><ci>A</ci></apply></math></kineticLaw>
      </reaction>
    </listOfReactions>
    <listOfEvents>
      <event id="e_delayed" useValuesFromTriggerTime="true">
        <trigger initialValue="true" persistent="true">
          <math xmlns="{MATHML_NS}"><apply><geq/>{TIME_CSYMBOL}<cn>1.0</cn></apply></math>
        </trigger>
        <delay><math xmlns="{MATHML_NS}"><cn>2.0</cn></math></delay>
        <listOfEventAssignments>
          <eventAssignment variable="A">
            <math xmlns="{MATHML_NS}"><apply><plus/><ci>A</ci><cn>1.0</cn></apply></math>
          </eventAssignment>
        </listOfEventAssignments>
      </event>
    </listOfEvents>
  </model>
</sbml>"""
    _assert_valid_sbml(xml)
    xp = tmp_path / "m_delayed_rr.xml"
    xp.write_text(xml, encoding="utf-8")

    rr = roadrunner.RoadRunner(str(xp))
    rr.timeCourseSelections = ["time", "[A]", "A", "C"]
    rr_res = rr.simulate(0.0, 5.0, 51)

    m = bionetgen.from_sbml(str(xp))
    res = m.simulate(method="ode", t_end=5.0, n_steps=50, rtol=1e-9, atol=1e-12)
    bng_amt = np.asarray(res.observables["A_amt"], dtype=float)
    bng_vol = np.asarray(res.observables["C_amt"], dtype=float)
    np.testing.assert_allclose(bng_amt, rr_res[:, 2], rtol=1e-4, atol=1e-6)
    np.testing.assert_allclose(bng_amt / bng_vol, rr_res[:, 1], rtol=1e-4, atol=1e-6)


# ---------------------------------------------------------------------------
# L3-09-03: Rate factorization divides by compartment volume when stripping _c_A()
# ---------------------------------------------------------------------------


@pytest.mark.parametrize(
    "label, kl_xml",
    [
        ("C_k_A_A", "<apply><times/><ci>C</ci><ci>k</ci><ci>A</ci><ci>A</ci></apply>"),
        ("k_A_A", "<apply><times/><ci>k</ci><ci>A</ci><ci>A</ci></apply>"),
        (
            "C_k_A_exp",
            "<apply><times/><ci>C</ci><ci>k</ci><ci>A</ci>"
            "<apply><exp/><apply><times/><cn>-0.1</cn><ci>A</ci></apply></apply></apply>",
        ),
        (
            "k_A_sin",
            "<apply><times/><ci>k</ci><ci>A</ci><apply><sin/><ci>A</ci></apply></apply>",
        ),
    ],
)
def test_l3_09_03_rate_factorization_preserves_compartment_volume_scaling(
    tmp_path: Path, label: str, kl_xml: str
):
    """Stripping _c_A() from polynomial/functional laws in C=4 must match libRoadRunner."""

    xml = f"""<?xml version="1.0" encoding="UTF-8"?>
<sbml xmlns="http://www.sbml.org/sbml/level3/version2/core" level="3" version="2">
  <model id="m_{label}">
    <listOfCompartments><compartment id="C" spatialDimensions="3" size="4.0" constant="true"/></listOfCompartments>
    <listOfSpecies>
      <species id="A" compartment="C" initialConcentration="2.0"
               hasOnlySubstanceUnits="false" boundaryCondition="false" constant="false"/>
      <species id="B" compartment="C" initialConcentration="0.0"
               hasOnlySubstanceUnits="false" boundaryCondition="false" constant="false"/>
    </listOfSpecies>
    <listOfParameters><parameter id="k" value="0.2" constant="true"/></listOfParameters>
    <listOfReactions>
      <reaction id="r1" reversible="false">
        <listOfReactants><speciesReference species="A" stoichiometry="1" constant="true"/></listOfReactants>
        <listOfProducts><speciesReference species="B" stoichiometry="1" constant="true"/></listOfProducts>
        <kineticLaw><math xmlns="{MATHML_NS}">{kl_xml}</math></kineticLaw>
      </reaction>
    </listOfReactions>
  </model>
</sbml>"""
    _assert_valid_sbml(xml)
    xp = tmp_path / f"{label}.xml"
    xp.write_text(xml, encoding="utf-8")

    rr = roadrunner.RoadRunner(str(xp))
    rr.timeCourseSelections = ["time", "[A]", "[B]"]
    rr_res = rr.simulate(0.0, 3.0, 31)

    m = bionetgen.from_sbml(str(xp))
    res = m.simulate(method="ode", t_end=3.0, n_steps=30, rtol=1e-9, atol=1e-12)
    bng_a = np.asarray(res.observables["A"], dtype=float) / 4.0
    bng_b = np.asarray(res.observables["B"], dtype=float) / 4.0
    np.testing.assert_allclose(bng_a, rr_res[:, 1], rtol=1e-5, atol=1e-6)
    np.testing.assert_allclose(bng_b, rr_res[:, 2], rtol=1e-5, atol=1e-6)


def test_l3_09_03_three_level_nested_comp_with_nonunit_volume(tmp_path: Path):
    """3-level nested SBML comp model where parent replaces leaf compartment with size=4.0."""

    xml = f"""<?xml version="1.0" encoding="UTF-8"?>
<sbml xmlns="http://www.sbml.org/sbml/level3/version1/core"
      xmlns:comp="{COMP_NS}" level="3" version="1" comp:required="true">
  <model id="top">
    <listOfCompartments>
      <compartment id="C_top" spatialDimensions="3" size="4.0" constant="true">
        <comp:listOfReplacedElements>
          <comp:replacedElement comp:idRef="C_mid" comp:submodelRef="sub_mid"/>
        </comp:listOfReplacedElements>
      </compartment>
    </listOfCompartments>
    <comp:listOfSubmodels>
      <comp:submodel comp:id="sub_mid" comp:modelRef="mid_def"/>
    </comp:listOfSubmodels>
  </model>
  <comp:listOfModelDefinitions>
    <comp:modelDefinition id="mid_def">
      <listOfCompartments>
        <compartment id="C_mid" spatialDimensions="3" size="1.0" constant="true">
          <comp:listOfReplacedElements>
            <comp:replacedElement comp:idRef="C_leaf" comp:submodelRef="sub_leaf"/>
          </comp:listOfReplacedElements>
        </compartment>
      </listOfCompartments>
      <comp:listOfSubmodels>
        <comp:submodel comp:id="sub_leaf" comp:modelRef="leaf_def"/>
      </comp:listOfSubmodels>
    </comp:modelDefinition>
    <comp:modelDefinition id="leaf_def">
      <listOfCompartments>
        <compartment id="C_leaf" spatialDimensions="3" size="1.0" constant="true"/>
      </listOfCompartments>
      <listOfSpecies>
        <species id="A" compartment="C_leaf" initialConcentration="2.0"
                 hasOnlySubstanceUnits="false" boundaryCondition="false" constant="false"/>
        <species id="B" compartment="C_leaf" initialConcentration="0.0"
                 hasOnlySubstanceUnits="false" boundaryCondition="false" constant="false"/>
      </listOfSpecies>
      <listOfParameters><parameter id="k" value="0.2" constant="true"/></listOfParameters>
      <listOfReactions>
        <reaction id="r1" reversible="false" fast="false">
          <listOfReactants><speciesReference species="A" stoichiometry="1" constant="true"/></listOfReactants>
          <listOfProducts><speciesReference species="B" stoichiometry="1" constant="true"/></listOfProducts>
          <kineticLaw><math xmlns="{MATHML_NS}">
            <apply><times/><ci>C_leaf</ci><ci>k</ci><ci>A</ci><ci>A</ci></apply>
          </math></kineticLaw>
        </reaction>
      </listOfReactions>
    </comp:modelDefinition>
  </comp:listOfModelDefinitions>
</sbml>"""
    _assert_valid_sbml(xml)
    xp = tmp_path / "nested_comp.xml"
    xp.write_text(xml, encoding="utf-8")

    doc = libsbml.readSBMLFromString(xml)
    props = libsbml.ConversionProperties()
    props.addOption("flatten comp", True)
    props.addOption("leavePorts", False)
    assert doc.convert(props) == libsbml.LIBSBML_OPERATION_SUCCESS
    flat_xml = libsbml.writeSBMLToString(doc)

    rr = roadrunner.RoadRunner(flat_xml)
    rr.timeCourseSelections = ["time", "[sub_mid__sub_leaf__A]"]
    rr_res = rr.simulate(0.0, 3.0, 31)

    m = bionetgen.from_sbml(str(xp))
    res = m.simulate(method="ode", t_end=3.0, n_steps=30, rtol=1e-9, atol=1e-12)
    bng_a = np.asarray(res.observables["sub_mid__sub_leaf__A"], dtype=float) / 4.0
    t_grid = np.asarray(res.time, dtype=float)
    exact_a = 2.0 / (1.0 + 0.4 * t_grid)
    np.testing.assert_allclose(bng_a, rr_res[:, 1], rtol=1e-5, atol=1e-6)
    np.testing.assert_allclose(bng_a, exact_a, rtol=1e-5, atol=1e-6)


# ---------------------------------------------------------------------------
# L3-09-05: SBML-Multi DNF reactant expansion preserves spectator states
# ---------------------------------------------------------------------------


def test_l3_09_05_multi_occur2_partial_subset_preserves_spectators(tmp_path: Path):
    """occur=2 partial subset {u, p} -> pp emits no p~? wildcards and matches exact kinetics."""

    xml = f"""<?xml version="1.0" encoding="UTF-8"?>
<sbml xmlns="http://www.sbml.org/sbml/level3/version1/core"
      xmlns:multi="{MULTI_NS}" level="3" version="1" multi:required="true">
  <model id="m_occur2_sub">
    <multi:listOfSpeciesTypes>
      <multi:speciesType multi:id="st_A" multi:name="A">
        <multi:listOfSpeciesFeatureTypes>
          <multi:speciesFeatureType multi:id="sft_p" multi:name="p" multi:occur="2">
            <multi:listOfPossibleSpeciesFeatureValues>
              <multi:possibleSpeciesFeatureValue multi:id="v_u" multi:name="u"/>
              <multi:possibleSpeciesFeatureValue multi:id="v_p" multi:name="p"/>
              <multi:possibleSpeciesFeatureValue multi:id="v_pp" multi:name="pp"/>
            </multi:listOfPossibleSpeciesFeatureValues>
          </multi:speciesFeatureType>
        </multi:listOfSpeciesFeatureTypes>
      </multi:speciesType>
    </multi:listOfSpeciesTypes>
    <listOfCompartments><compartment id="C" spatialDimensions="3" size="1" constant="true" multi:isType="false"/></listOfCompartments>
    <listOfParameters><parameter id="k" value="0.5" constant="true"/></listOfParameters>
    <listOfSpecies>
      <species id="A_uu" compartment="C" initialAmount="10" hasOnlySubstanceUnits="true" constant="false" boundaryCondition="false" multi:speciesType="st_A">
        <multi:listOfSpeciesFeatures><multi:speciesFeature multi:speciesFeatureType="sft_p" multi:occur="2"><multi:listOfSpeciesFeatureValues><multi:speciesFeatureValue multi:value="v_u"/></multi:listOfSpeciesFeatureValues></multi:speciesFeature></multi:listOfSpeciesFeatures>
      </species>
      <species id="A_upp" compartment="C" initialAmount="0" hasOnlySubstanceUnits="true" constant="false" boundaryCondition="false" multi:speciesType="st_A">
        <multi:listOfSpeciesFeatures>
          <multi:speciesFeature multi:speciesFeatureType="sft_p" multi:occur="1"><multi:listOfSpeciesFeatureValues><multi:speciesFeatureValue multi:value="v_u"/></multi:listOfSpeciesFeatureValues></multi:speciesFeature>
          <multi:speciesFeature multi:speciesFeatureType="sft_p" multi:occur="1"><multi:listOfSpeciesFeatureValues><multi:speciesFeatureValue multi:value="v_pp"/></multi:listOfSpeciesFeatureValues></multi:speciesFeature>
        </multi:listOfSpeciesFeatures>
      </species>
      <species id="A_pppp" compartment="C" initialAmount="0" hasOnlySubstanceUnits="true" constant="false" boundaryCondition="false" multi:speciesType="st_A">
        <multi:listOfSpeciesFeatures><multi:speciesFeature multi:speciesFeatureType="sft_p" multi:occur="2"><multi:listOfSpeciesFeatureValues><multi:speciesFeatureValue multi:value="v_pp"/></multi:listOfSpeciesFeatureValues></multi:speciesFeature></multi:listOfSpeciesFeatures>
      </species>
      <species id="R_sub" compartment="C" initialAmount="0" hasOnlySubstanceUnits="true" constant="false" boundaryCondition="false" multi:speciesType="st_A">
        <multi:listOfSpeciesFeatures><multi:speciesFeature multi:speciesFeatureType="sft_p" multi:occur="1"><multi:listOfSpeciesFeatureValues><multi:speciesFeatureValue multi:value="v_u"/><multi:speciesFeatureValue multi:value="v_p"/></multi:listOfSpeciesFeatureValues></multi:speciesFeature></multi:listOfSpeciesFeatures>
      </species>
      <species id="P_pp" compartment="C" initialAmount="0" hasOnlySubstanceUnits="true" constant="false" boundaryCondition="false" multi:speciesType="st_A">
        <multi:listOfSpeciesFeatures><multi:speciesFeature multi:speciesFeatureType="sft_p" multi:occur="1"><multi:listOfSpeciesFeatureValues><multi:speciesFeatureValue multi:value="v_pp"/></multi:listOfSpeciesFeatureValues></multi:speciesFeature></multi:listOfSpeciesFeatures>
      </species>
    </listOfSpecies>
    <listOfReactions>
      <reaction id="r1" reversible="false" fast="false">
        <listOfReactants><speciesReference id="sr_r" species="R_sub" stoichiometry="1" constant="true"/></listOfReactants>
        <listOfProducts><speciesReference id="sr_p" species="P_pp" stoichiometry="1" constant="true"/></listOfProducts>
        <kineticLaw><math xmlns="{MATHML_NS}"><apply><times/><ci>k</ci><ci>R_sub</ci></apply></math></kineticLaw>
      </reaction>
    </listOfReactions>
  </model>
</sbml>"""
    _assert_valid_sbml(xml)
    xp = tmp_path / "occur2_sub.xml"
    xp.write_text(xml, encoding="utf-8")

    m = bionetgen.from_sbml(str(xp))
    m.generate_network()
    sp_names = [s.name for s in m.species]
    assert not any("p~?" in name for name in sp_names), sp_names

    res = m.simulate(method="ode", t_end=5.0, n_steps=50, rtol=1e-9, atol=1e-12)
    e = math.exp(-0.5 * 5.0)
    assert float(res.observables["A_uu"][-1]) == pytest.approx(10.0 * e * e, rel=1e-5)
    assert float(res.observables["A_upp"][-1]) == pytest.approx(
        20.0 * e * (1.0 - e), rel=1e-5
    )
    assert float(res.observables["A_pppp"][-1]) == pytest.approx(
        10.0 * (1.0 - e) ** 2, rel=1e-5
    )
    total = (
        float(res.observables["A_uu"][-1])
        + float(res.observables["A_upp"][-1])
        + float(res.observables["A_pppp"][-1])
    )
    assert total == pytest.approx(10.0, rel=1e-8)


def test_l3_09_05_multi_sublist_or_preserves_spectators_and_mass(tmp_path: Path):
    """subListOfSpeciesFeatures relation='or' (p=u OR q=off -> q=on) preserves p~u spectator."""

    xml = f"""<?xml version="1.0" encoding="UTF-8"?>
<sbml xmlns="http://www.sbml.org/sbml/level3/version1/core"
      xmlns:multi="{MULTI_NS}" level="3" version="1" multi:required="true">
  <model id="m_or">
    <multi:listOfSpeciesTypes>
      <multi:speciesType multi:id="st_A" multi:name="A">
        <multi:listOfSpeciesFeatureTypes>
          <multi:speciesFeatureType multi:id="sft_p" multi:name="p" multi:occur="1">
            <multi:listOfPossibleSpeciesFeatureValues>
              <multi:possibleSpeciesFeatureValue multi:id="v_u" multi:name="u"/>
              <multi:possibleSpeciesFeatureValue multi:id="v_p" multi:name="p"/>
            </multi:listOfPossibleSpeciesFeatureValues>
          </multi:speciesFeatureType>
          <multi:speciesFeatureType multi:id="sft_q" multi:name="q" multi:occur="1">
            <multi:listOfPossibleSpeciesFeatureValues>
              <multi:possibleSpeciesFeatureValue multi:id="q_off" multi:name="off"/>
              <multi:possibleSpeciesFeatureValue multi:id="q_on" multi:name="on"/>
            </multi:listOfPossibleSpeciesFeatureValues>
          </multi:speciesFeatureType>
        </multi:listOfSpeciesFeatureTypes>
      </multi:speciesType>
    </multi:listOfSpeciesTypes>
    <listOfCompartments><compartment id="C" spatialDimensions="3" size="1" constant="true" multi:isType="false"/></listOfCompartments>
    <listOfParameters><parameter id="k" value="0.5" constant="true"/></listOfParameters>
    <listOfSpecies>
      <species id="A_u_off" compartment="C" initialAmount="10" hasOnlySubstanceUnits="true" constant="false" boundaryCondition="false" multi:speciesType="st_A">
        <multi:listOfSpeciesFeatures>
          <multi:speciesFeature multi:speciesFeatureType="sft_p" multi:occur="1"><multi:listOfSpeciesFeatureValues><multi:speciesFeatureValue multi:value="v_u"/></multi:listOfSpeciesFeatureValues></multi:speciesFeature>
          <multi:speciesFeature multi:speciesFeatureType="sft_q" multi:occur="1"><multi:listOfSpeciesFeatureValues><multi:speciesFeatureValue multi:value="q_off"/></multi:listOfSpeciesFeatureValues></multi:speciesFeature>
        </multi:listOfSpeciesFeatures>
      </species>
      <species id="A_p_on" compartment="C" initialAmount="0" hasOnlySubstanceUnits="true" constant="false" boundaryCondition="false" multi:speciesType="st_A">
        <multi:listOfSpeciesFeatures>
          <multi:speciesFeature multi:speciesFeatureType="sft_p" multi:occur="1"><multi:listOfSpeciesFeatureValues><multi:speciesFeatureValue multi:value="v_p"/></multi:listOfSpeciesFeatureValues></multi:speciesFeature>
          <multi:speciesFeature multi:speciesFeatureType="sft_q" multi:occur="1"><multi:listOfSpeciesFeatureValues><multi:speciesFeatureValue multi:value="q_on"/></multi:listOfSpeciesFeatureValues></multi:speciesFeature>
        </multi:listOfSpeciesFeatures>
      </species>
      <species id="A_u_on" compartment="C" initialAmount="0" hasOnlySubstanceUnits="true" constant="false" boundaryCondition="false" multi:speciesType="st_A">
        <multi:listOfSpeciesFeatures>
          <multi:speciesFeature multi:speciesFeatureType="sft_p" multi:occur="1"><multi:listOfSpeciesFeatureValues><multi:speciesFeatureValue multi:value="v_u"/></multi:listOfSpeciesFeatureValues></multi:speciesFeature>
          <multi:speciesFeature multi:speciesFeatureType="sft_q" multi:occur="1"><multi:listOfSpeciesFeatureValues><multi:speciesFeatureValue multi:value="q_on"/></multi:listOfSpeciesFeatureValues></multi:speciesFeature>
        </multi:listOfSpeciesFeatures>
      </species>
      <species id="R_sub" compartment="C" initialAmount="0" hasOnlySubstanceUnits="true" constant="false" boundaryCondition="false" multi:speciesType="st_A">
        <multi:listOfSpeciesFeatures>
          <multi:subListOfSpeciesFeatures multi:relation="or">
            <multi:speciesFeature multi:speciesFeatureType="sft_p" multi:occur="1"><multi:listOfSpeciesFeatureValues><multi:speciesFeatureValue multi:value="v_u"/></multi:listOfSpeciesFeatureValues></multi:speciesFeature>
            <multi:speciesFeature multi:speciesFeatureType="sft_q" multi:occur="1"><multi:listOfSpeciesFeatureValues><multi:speciesFeatureValue multi:value="q_off"/></multi:listOfSpeciesFeatureValues></multi:speciesFeature>
          </multi:subListOfSpeciesFeatures>
        </multi:listOfSpeciesFeatures>
      </species>
      <species id="P_on" compartment="C" initialAmount="0" hasOnlySubstanceUnits="true" constant="false" boundaryCondition="false" multi:speciesType="st_A">
        <multi:listOfSpeciesFeatures>
          <multi:speciesFeature multi:speciesFeatureType="sft_q" multi:occur="1"><multi:listOfSpeciesFeatureValues><multi:speciesFeatureValue multi:value="q_on"/></multi:listOfSpeciesFeatureValues></multi:speciesFeature>
        </multi:listOfSpeciesFeatures>
      </species>
    </listOfSpecies>
    <listOfReactions>
      <reaction id="r1" reversible="false" fast="false">
        <listOfReactants><speciesReference id="sr_r" species="R_sub" stoichiometry="1" constant="true"/></listOfReactants>
        <listOfProducts><speciesReference id="sr_p" species="P_on" stoichiometry="1" constant="true"/></listOfProducts>
        <kineticLaw><math xmlns="{MATHML_NS}"><apply><times/><ci>k</ci><ci>R_sub</ci></apply></math></kineticLaw>
      </reaction>
    </listOfReactions>
  </model>
</sbml>"""
    _assert_valid_sbml(xml)
    xp = tmp_path / "sublist_or.xml"
    xp.write_text(xml, encoding="utf-8")

    m = bionetgen.from_sbml(str(xp))
    m.generate_network()
    sp_names = [s.name for s in m.species]
    assert not any("p~?" in name for name in sp_names), sp_names

    res = m.simulate(method="ode", t_end=5.0, n_steps=50, rtol=1e-9, atol=1e-12)
    exp_u_off = 10.0 * math.exp(-0.5 * 5.0)
    assert float(res.observables["A_p_on"][-1]) == pytest.approx(0.0, abs=1e-12)
    assert float(res.observables["A_u_off"][-1]) == pytest.approx(exp_u_off, rel=1e-5)
    assert float(res.observables["A_u_on"][-1]) == pytest.approx(
        10.0 - exp_u_off, rel=1e-5
    )


# ---------------------------------------------------------------------------
# L3-09-06: SBML-Multi reversible C*(kf*R - kr*P) & abstract TotalRate guard
# ---------------------------------------------------------------------------


def test_l3_09_06_multi_reversible_outer_compartment_factor_splits_cleanly(
    tmp_path: Path,
):
    """C * (kf * R_u - kr * P_p) splits into reversible elementary rule with non-negative states."""

    xml = f"""<?xml version="1.0" encoding="UTF-8"?>
<sbml xmlns="http://www.sbml.org/sbml/level3/version1/core"
      xmlns:multi="{MULTI_NS}" level="3" version="1" multi:required="true">
  <model id="m_1site">
    <multi:listOfSpeciesTypes>
      <multi:speciesType multi:id="st_A" multi:name="A">
        <multi:listOfSpeciesFeatureTypes>
          <multi:speciesFeatureType multi:id="sft_p" multi:name="p" multi:occur="1">
            <multi:listOfPossibleSpeciesFeatureValues>
              <multi:possibleSpeciesFeatureValue multi:id="v_u" multi:name="u"/>
              <multi:possibleSpeciesFeatureValue multi:id="v_p" multi:name="p"/>
            </multi:listOfPossibleSpeciesFeatureValues>
          </multi:speciesFeatureType>
          <multi:speciesFeatureType multi:id="sft_q" multi:name="q" multi:occur="1">
            <multi:listOfPossibleSpeciesFeatureValues>
              <multi:possibleSpeciesFeatureValue multi:id="q_0" multi:name="off"/>
              <multi:possibleSpeciesFeatureValue multi:id="q_1" multi:name="on"/>
            </multi:listOfPossibleSpeciesFeatureValues>
          </multi:speciesFeatureType>
        </multi:listOfSpeciesFeatureTypes>
      </multi:speciesType>
    </multi:listOfSpeciesTypes>
    <listOfCompartments><compartment id="C" spatialDimensions="3" size="4.0" constant="true" multi:isType="false"/></listOfCompartments>
    <listOfParameters><parameter id="kf" value="0.4" constant="true"/><parameter id="kr" value="0.2" constant="true"/></listOfParameters>
    <listOfSpecies>
      <species id="A_u_off" compartment="C" initialConcentration="5.0" hasOnlySubstanceUnits="false" constant="false" boundaryCondition="false" multi:speciesType="st_A">
        <multi:listOfSpeciesFeatures>
          <multi:speciesFeature multi:speciesFeatureType="sft_p" multi:occur="1"><multi:listOfSpeciesFeatureValues><multi:speciesFeatureValue multi:value="v_u"/></multi:listOfSpeciesFeatureValues></multi:speciesFeature>
          <multi:speciesFeature multi:speciesFeatureType="sft_q" multi:occur="1"><multi:listOfSpeciesFeatureValues><multi:speciesFeatureValue multi:value="q_0"/></multi:listOfSpeciesFeatureValues></multi:speciesFeature>
        </multi:listOfSpeciesFeatures>
      </species>
      <species id="A_u_on" compartment="C" initialConcentration="0.0" hasOnlySubstanceUnits="false" constant="false" boundaryCondition="false" multi:speciesType="st_A">
        <multi:listOfSpeciesFeatures>
          <multi:speciesFeature multi:speciesFeatureType="sft_p" multi:occur="1"><multi:listOfSpeciesFeatureValues><multi:speciesFeatureValue multi:value="v_u"/></multi:listOfSpeciesFeatureValues></multi:speciesFeature>
          <multi:speciesFeature multi:speciesFeatureType="sft_q" multi:occur="1"><multi:listOfSpeciesFeatureValues><multi:speciesFeatureValue multi:value="q_1"/></multi:listOfSpeciesFeatureValues></multi:speciesFeature>
        </multi:listOfSpeciesFeatures>
      </species>
      <species id="A_p_on" compartment="C" initialConcentration="0.0" hasOnlySubstanceUnits="false" constant="false" boundaryCondition="false" multi:speciesType="st_A">
        <multi:listOfSpeciesFeatures>
          <multi:speciesFeature multi:speciesFeatureType="sft_p" multi:occur="1"><multi:listOfSpeciesFeatureValues><multi:speciesFeatureValue multi:value="v_p"/></multi:listOfSpeciesFeatureValues></multi:speciesFeature>
          <multi:speciesFeature multi:speciesFeatureType="sft_q" multi:occur="1"><multi:listOfSpeciesFeatureValues><multi:speciesFeatureValue multi:value="q_1"/></multi:listOfSpeciesFeatureValues></multi:speciesFeature>
        </multi:listOfSpeciesFeatures>
      </species>
      <species id="R_u" compartment="C" initialConcentration="0.0" hasOnlySubstanceUnits="false" constant="false" boundaryCondition="false" multi:speciesType="st_A">
        <multi:listOfSpeciesFeatures><multi:speciesFeature multi:speciesFeatureType="sft_p" multi:occur="1"><multi:listOfSpeciesFeatureValues><multi:speciesFeatureValue multi:value="v_u"/></multi:listOfSpeciesFeatureValues></multi:speciesFeature></multi:listOfSpeciesFeatures>
      </species>
      <species id="P_p" compartment="C" initialConcentration="0.0" hasOnlySubstanceUnits="false" constant="false" boundaryCondition="false" multi:speciesType="st_A">
        <multi:listOfSpeciesFeatures><multi:speciesFeature multi:speciesFeatureType="sft_p" multi:occur="1"><multi:listOfSpeciesFeatureValues><multi:speciesFeatureValue multi:value="v_p"/></multi:listOfSpeciesFeatureValues></multi:speciesFeature></multi:listOfSpeciesFeatures>
      </species>
    </listOfSpecies>
    <listOfReactions>
      <reaction id="r1" reversible="true" fast="false">
        <listOfReactants><speciesReference id="sr_r" species="R_u" stoichiometry="1" constant="true"/></listOfReactants>
        <listOfProducts><speciesReference id="sr_p" species="P_p" stoichiometry="1" constant="true"/></listOfProducts>
        <kineticLaw><math xmlns="{MATHML_NS}">
          <apply><times/><ci>C</ci><apply><minus/><apply><times/><ci>kf</ci><ci>R_u</ci></apply><apply><times/><ci>kr</ci><ci>P_p</ci></apply></apply></apply>
        </math></kineticLaw>
      </reaction>
    </listOfReactions>
  </model>
</sbml>"""
    _assert_valid_sbml(xml)
    xp = tmp_path / "rev_multi.xml"
    xp.write_text(xml, encoding="utf-8")

    bngl = bionetgen.sbml_to_bngl(str(xp))
    rule_line = next(
        l.strip() for l in bngl.splitlines() if l.strip().startswith("r1:")
    )
    assert "<->" in rule_line
    assert "TotalRate" not in rule_line

    m = bionetgen.from_sbml(str(xp))
    res = m.simulate(method="ode", t_end=5.0, n_steps=50, rtol=1e-9, atol=1e-12)
    assert float(res.observables["A_u_on"][-1]) == pytest.approx(0.0, abs=1e-12)
    assert float(res.observables["A_p_on"][-1]) == pytest.approx(0.0, abs=1e-12)
    exp_u_off = 5.0 * (0.2 + 0.4 * math.exp(-0.6 * 5.0)) / 0.6
    assert float(res.observables["A_u_off"][-1]) / 4.0 == pytest.approx(
        exp_u_off, rel=1e-5
    )


def test_l3_09_06_multi_unfactorable_aggregate_totalrate_on_abstract_pattern_fails_closed(
    tmp_path: Path,
):
    """Unfactorable aggregate TotalRate law on an abstract Multi pattern must fail closed."""

    xml = f"""<?xml version="1.0" encoding="UTF-8"?>
<sbml xmlns="http://www.sbml.org/sbml/level3/version1/core"
      xmlns:multi="{MULTI_NS}" level="3" version="1" multi:required="true">
  <model id="m_abstract_tr">
    <multi:listOfSpeciesTypes>
      <multi:speciesType multi:id="st_A" multi:name="A">
        <multi:listOfSpeciesFeatureTypes>
          <multi:speciesFeatureType multi:id="sft_p" multi:name="p" multi:occur="1">
            <multi:listOfPossibleSpeciesFeatureValues>
              <multi:possibleSpeciesFeatureValue multi:id="v_u" multi:name="u"/>
              <multi:possibleSpeciesFeatureValue multi:id="v_p" multi:name="p"/>
            </multi:listOfPossibleSpeciesFeatureValues>
          </multi:speciesFeatureType>
          <multi:speciesFeatureType multi:id="sft_q" multi:name="q" multi:occur="1">
            <multi:listOfPossibleSpeciesFeatureValues>
              <multi:possibleSpeciesFeatureValue multi:id="q_0" multi:name="off"/>
              <multi:possibleSpeciesFeatureValue multi:id="q_1" multi:name="on"/>
            </multi:listOfPossibleSpeciesFeatureValues>
          </multi:speciesFeatureType>
        </multi:listOfSpeciesFeatureTypes>
      </multi:speciesType>
    </multi:listOfSpeciesTypes>
    <listOfCompartments><compartment id="C" spatialDimensions="3" size="1.0" constant="true" multi:isType="false"/></listOfCompartments>
    <listOfSpecies>
      <species id="A_u_off" compartment="C" initialAmount="5.0" hasOnlySubstanceUnits="true" constant="false" boundaryCondition="false" multi:speciesType="st_A">
        <multi:listOfSpeciesFeatures>
          <multi:speciesFeature multi:speciesFeatureType="sft_p" multi:occur="1"><multi:listOfSpeciesFeatureValues><multi:speciesFeatureValue multi:value="v_u"/></multi:listOfSpeciesFeatureValues></multi:speciesFeature>
          <multi:speciesFeature multi:speciesFeatureType="sft_q" multi:occur="1"><multi:listOfSpeciesFeatureValues><multi:speciesFeatureValue multi:value="q_0"/></multi:listOfSpeciesFeatureValues></multi:speciesFeature>
        </multi:listOfSpeciesFeatures>
      </species>
      <species id="R_u" compartment="C" initialAmount="0.0" hasOnlySubstanceUnits="true" constant="false" boundaryCondition="false" multi:speciesType="st_A">
        <multi:listOfSpeciesFeatures><multi:speciesFeature multi:speciesFeatureType="sft_p" multi:occur="1"><multi:listOfSpeciesFeatureValues><multi:speciesFeatureValue multi:value="v_u"/></multi:listOfSpeciesFeatureValues></multi:speciesFeature></multi:listOfSpeciesFeatures>
      </species>
      <species id="P_p" compartment="C" initialAmount="0.0" hasOnlySubstanceUnits="true" constant="false" boundaryCondition="false" multi:speciesType="st_A">
        <multi:listOfSpeciesFeatures><multi:speciesFeature multi:speciesFeatureType="sft_p" multi:occur="1"><multi:listOfSpeciesFeatureValues><multi:speciesFeatureValue multi:value="v_p"/></multi:listOfSpeciesFeatureValues></multi:speciesFeature></multi:listOfSpeciesFeatures>
      </species>
    </listOfSpecies>
    <listOfReactions>
      <reaction id="r1" reversible="false" fast="false">
        <listOfReactants><speciesReference id="sr_r" species="R_u" stoichiometry="1" constant="true"/></listOfReactants>
        <listOfProducts><speciesReference id="sr_p" species="P_p" stoichiometry="1" constant="true"/></listOfProducts>
        <kineticLaw><math xmlns="{MATHML_NS}">
          <apply><divide/><apply><plus/><cn>1.0</cn><ci>R_u</ci></apply><apply><plus/><cn>2.0</cn><ci>R_u</ci></apply></apply>
        </math></kineticLaw>
      </reaction>
    </listOfReactions>
  </model>
</sbml>"""
    _assert_valid_sbml(xml)
    xp = tmp_path / "abstract_tr.xml"
    xp.write_text(xml, encoding="utf-8")

    atomizer = Atomizer(atomize=False, quiet_mode=True)
    atomizer.atomize(xml)
    dropped = [
        w
        for w in atomizer.model.import_warnings
        if (w.get("severity") if isinstance(w, dict) else getattr(w, "severity", ""))
        == "dropped"
    ]
    assert dropped, "Expected fail-closed dropped warning for abstract Multi TotalRate"
    with pytest.raises(bionetgen.BioNetGenError):
        bionetgen.from_sbml(str(xp))


# ---------------------------------------------------------------------------
# Official SSTS 00937 contract: delay(sin(time), 1.5) == sin(time - 1.5)
# ---------------------------------------------------------------------------


def test_ssts_00937_delay_sin_time_matches_exact_analytic_solution(tmp_path: Path):
    """Official SSTS 00937 evaluates delay(sin(time), 1.5) at t - 1.5 even for t < 1.5."""

    xml = f"""<?xml version="1.0" encoding="UTF-8"?>
<sbml xmlns="http://www.sbml.org/sbml/level3/version2/core" level="3" version="2">
  <model id="ssts_00937">
    <listOfCompartments><compartment id="c" size="1" constant="true"/></listOfCompartments>
    <listOfSpecies>
      <species id="S1" compartment="c" initialAmount="1.0"
               hasOnlySubstanceUnits="true" boundaryCondition="false" constant="false"/>
    </listOfSpecies>
    <listOfParameters><parameter id="P1" constant="false"/></listOfParameters>
    <listOfRules>
      <assignmentRule variable="P1">
        <math xmlns="{MATHML_NS}">
          <apply>{DELAY_CSYMBOL}
            <apply><sin/>{TIME_CSYMBOL}</apply>
            <cn>1.5</cn>
          </apply>
        </math>
      </assignmentRule>
      <rateRule variable="S1">
        <math xmlns="{MATHML_NS}"><ci>P1</ci></math>
      </rateRule>
    </listOfRules>
  </model>
</sbml>"""
    _assert_valid_sbml(xml)
    xp = tmp_path / "ssts_00937.xml"
    xp.write_text(xml, encoding="utf-8")

    bngl = bionetgen.sbml_to_bngl(str(xp))
    assert "if(time" not in bngl

    # Official SSTS 00937 exact analytic solution:
    # P1(t) = sin(t - 1.5) (so P1(0) = -sin(1.5) = -0.997495),
    # S1(t) = 1.0 + integral_0^t sin(u - 1.5) du = 1.0 - cos(t - 1.5) + cos(-1.5).
    m = bionetgen.from_sbml(str(xp))
    res = m.simulate(method="ode", t_end=4.0, n_steps=40, rtol=1e-9, atol=1e-12)
    expected_s1 = [1.0 - math.cos(float(t) - 1.5) + math.cos(-1.5) for t in res.time]
    np.testing.assert_allclose(
        res.observables["S1_amt"], expected_s1, rtol=1e-5, atol=1e-6
    )

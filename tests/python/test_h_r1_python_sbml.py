"""Regression tests for Round 1 Python/SBML/BNGIR/API/JAX fixes (R1-SBML-01..07, R1-API-01..03, R1-IO-12)."""

from __future__ import annotations

import math
from pathlib import Path

import numpy as np
import pytest
import roadrunner

import bionetgen
from bionetgen.bngir import from_bngir, semantic_equal, to_bngir

MML_NS = "http://www.w3.org/1998/Math/MathML"
MULTI_NS = "http://www.sbml.org/sbml/level3/version1/multi/version1"
DISTRIB_NS = "http://www.sbml.org/sbml/level3/version1/distrib/version1"
TIME_CSYMBOL = '<csymbol encoding="text" definitionURL="http://www.sbml.org/sbml/symbols/time">time</csymbol>'


def _sim_and_compare_roadrunner(
    tmp_path: Path,
    name: str,
    xml: str,
    t_end: float = 5.0,
    n_steps: int = 50,
    tol: float = 1e-4,
) -> None:
    xml_path = tmp_path / f"{name}.xml"
    xml_path.write_text(xml, encoding="utf-8")
    model = bionetgen.from_sbml(str(xml_path))
    model.generate_network()
    sim = model.simulate(method="ode", t_end=t_end, n_steps=n_steps)

    rr = roadrunner.RoadRunner(xml)
    rr_res = rr.simulate(0, t_end, n_steps + 1)
    cols = rr.timeCourseSelections
    for col in cols:
        if col == "time":
            continue
        sp_id = col.strip("[]")
        obs_key = f"{sp_id}_amt" if f"{sp_id}_amt" in sim.observables else sp_id
        bval = float(sim.observables[obs_key][-1])
        rval = float(rr_res[-1, cols.index(col)])
        if col.startswith("["):
            comp_vol = float(rr.getValue(rr.model.getCompartmentIds()[0]))
            rval *= comp_vol
        assert abs(bval - rval) <= tol * max(
            1.0, abs(rval)
        ), f"{name} species {sp_id}: bng3={bval} vs roadrunner={rval}"


def test_r1_sbml_01_asymmetric_stoichiometry_and_homodimer_atomize(
    tmp_path: Path,
) -> None:
    xml_2a = f"""<?xml version="1.0" encoding="UTF-8"?>
<sbml xmlns="http://www.sbml.org/sbml/level3/version2/core" level="3" version="2">
  <model id="m_2a_ab">
    <listOfCompartments><compartment id="C" spatialDimensions="3" size="1.0" constant="true"/></listOfCompartments>
    <listOfSpecies>
      <species id="A" compartment="C" initialAmount="10.0" hasOnlySubstanceUnits="true" boundaryCondition="false" constant="false"/>
      <species id="B" compartment="C" initialAmount="0.0" hasOnlySubstanceUnits="true" boundaryCondition="false" constant="false"/>
    </listOfSpecies>
    <listOfParameters><parameter id="k" value="0.05" constant="true"/></listOfParameters>
    <listOfReactions>
      <reaction id="r1" reversible="false">
        <listOfReactants><speciesReference species="A" stoichiometry="2" constant="true"/></listOfReactants>
        <listOfProducts>
          <speciesReference species="A" stoichiometry="1" constant="true"/>
          <speciesReference species="B" stoichiometry="1" constant="true"/>
        </listOfProducts>
        <kineticLaw><math xmlns="{MML_NS}"><apply><times/><ci>k</ci><apply><power/><ci>A</ci><cn>2</cn></apply></apply></math></kineticLaw>
      </reaction>
    </listOfReactions>
  </model>
</sbml>"""
    _sim_and_compare_roadrunner(tmp_path, "2a_ab", xml_2a)

    xml_3a = f"""<?xml version="1.0" encoding="UTF-8"?>
<sbml xmlns="http://www.sbml.org/sbml/level3/version2/core" level="3" version="2">
  <model id="m_3a_a2b">
    <listOfCompartments><compartment id="C" spatialDimensions="3" size="1.0" constant="true"/></listOfCompartments>
    <listOfSpecies>
      <species id="A" compartment="C" initialAmount="10.0" hasOnlySubstanceUnits="true" boundaryCondition="false" constant="false"/>
      <species id="B" compartment="C" initialAmount="0.0" hasOnlySubstanceUnits="true" boundaryCondition="false" constant="false"/>
    </listOfSpecies>
    <listOfParameters><parameter id="k" value="0.005" constant="true"/></listOfParameters>
    <listOfReactions>
      <reaction id="r1" reversible="false">
        <listOfReactants><speciesReference species="A" stoichiometry="3" constant="true"/></listOfReactants>
        <listOfProducts>
          <speciesReference species="A" stoichiometry="1" constant="true"/>
          <speciesReference species="B" stoichiometry="2" constant="true"/>
        </listOfProducts>
        <kineticLaw><math xmlns="{MML_NS}"><apply><times/><ci>k</ci><apply><power/><ci>A</ci><cn>3</cn></apply></apply></math></kineticLaw>
      </reaction>
    </listOfReactions>
  </model>
</sbml>"""
    _sim_and_compare_roadrunner(tmp_path, "3a_a2b", xml_3a)

    xml_homodim = f"""<?xml version="1.0" encoding="UTF-8"?>
<sbml xmlns="http://www.sbml.org/sbml/level3/version2/core" level="3" version="2">
  <model id="m_homodim">
    <listOfCompartments><compartment id="C" spatialDimensions="3" size="1.0" constant="true"/></listOfCompartments>
    <listOfSpecies>
      <species id="A" compartment="C" initialAmount="10.0" hasOnlySubstanceUnits="true" boundaryCondition="false" constant="false"/>
      <species id="A_A" compartment="C" initialAmount="0.0" hasOnlySubstanceUnits="true" boundaryCondition="false" constant="false"/>
    </listOfSpecies>
    <listOfParameters><parameter id="k" value="0.05" constant="true"/></listOfParameters>
    <listOfReactions>
      <reaction id="r1" reversible="false">
        <listOfReactants><speciesReference species="A" stoichiometry="2" constant="true"/></listOfReactants>
        <listOfProducts><speciesReference species="A_A" stoichiometry="1" constant="true"/></listOfProducts>
        <kineticLaw><math xmlns="{MML_NS}"><apply><times/><ci>k</ci><apply><power/><ci>A</ci><cn>2</cn></apply></apply></math></kineticLaw>
      </reaction>
    </listOfReactions>
  </model>
</sbml>"""
    hom_path = tmp_path / "homodim.xml"
    hom_path.write_text(xml_homodim, encoding="utf-8")
    m_atom = bionetgen.from_sbml(str(hom_path), atomize=True)
    m_atom.generate_network()
    sim_atom = m_atom.simulate(method="ode", t_end=5.0, n_steps=50)
    rr_hom = roadrunner.RoadRunner(xml_homodim).simulate(0, 5.0, 51)
    assert math.isclose(
        float(sim_atom.observables["A_amt"][-1]),
        float(rr_hom[-1, 1]),
        rel_tol=1e-4,
        abs_tol=1e-6,
    )
    assert math.isclose(
        float(sim_atom.observables["A_A_amt"][-1]),
        float(rr_hom[-1, 2]),
        rel_tol=1e-4,
        abs_tol=1e-6,
    )


def test_r1_sbml_02_reaction_compartment_does_not_override_species_compartment(
    tmp_path: Path,
) -> None:
    xml = f"""<?xml version="1.0" encoding="UTF-8"?>
<sbml xmlns="http://www.sbml.org/sbml/level3/version2/core" level="3" version="2">
  <model id="rxn_comp_override">
    <listOfCompartments>
      <compartment id="C_in" spatialDimensions="3" size="2.0" constant="true"/>
      <compartment id="C_rxn" spatialDimensions="3" size="10.0" constant="true"/>
    </listOfCompartments>
    <listOfSpecies>
      <species id="A" compartment="C_in" initialConcentration="5.0" hasOnlySubstanceUnits="false" boundaryCondition="false" constant="false"/>
      <species id="B" compartment="C_in" initialConcentration="0.0" hasOnlySubstanceUnits="false" boundaryCondition="false" constant="false"/>
    </listOfSpecies>
    <listOfParameters><parameter id="k" value="0.5" constant="true"/></listOfParameters>
    <listOfReactions>
      <reaction id="r1" reversible="false" compartment="C_rxn">
        <listOfReactants><speciesReference species="A" stoichiometry="2" constant="true"/></listOfReactants>
        <listOfProducts><speciesReference species="B" stoichiometry="1" constant="true"/></listOfProducts>
        <kineticLaw><math xmlns="{MML_NS}"><apply><times/><ci>k</ci><apply><power/><ci>A</ci><cn>2</cn></apply></apply></math></kineticLaw>
      </reaction>
    </listOfReactions>
  </model>
</sbml>"""
    p = tmp_path / "rxn_comp.xml"
    p.write_text(xml, encoding="utf-8")
    m = bionetgen.from_sbml(str(p))
    m.generate_network()
    sim = m.simulate(method="ode", t_end=5.0, n_steps=50)
    rr_res = roadrunner.RoadRunner(xml).simulate(0, 5.0, 51)
    assert math.isclose(
        float(sim.observables["A_amt"][-1]),
        float(rr_res[-1, 1]) * 2.0,
        rel_tol=1e-4,
        abs_tol=1e-5,
    )
    assert math.isclose(
        float(sim.observables["B_amt"][-1]),
        float(rr_res[-1, 2]) * 2.0,
        rel_tol=1e-4,
        abs_tol=1e-5,
    )


def test_r1_sbml_03_piecewise_compound_time_discontinuity_breakpoints(
    tmp_path: Path,
) -> None:
    xml = f"""<?xml version="1.0" encoding="UTF-8"?>
<sbml xmlns="http://www.sbml.org/sbml/level3/version2/core" level="3" version="2">
  <model id="pw_compound">
    <listOfCompartments><compartment id="C" spatialDimensions="3" size="1.0" constant="true"/></listOfCompartments>
    <listOfSpecies>
      <species id="A" compartment="C" initialAmount="0.0" hasOnlySubstanceUnits="true" boundaryCondition="false" constant="false"/>
    </listOfSpecies>
    <listOfRules>
      <rateRule variable="A">
        <math xmlns="{MML_NS}">
          <piecewise>
            <piece>
              <cn>1.0</cn>
              <apply><and/>
                <apply><geq/>{TIME_CSYMBOL}<cn>1.0</cn></apply>
                <apply><lt/>{TIME_CSYMBOL}<cn>2.0</cn></apply>
              </apply>
            </piece>
            <otherwise><cn>0.0</cn></otherwise>
          </piecewise>
        </math>
      </rateRule>
    </listOfRules>
  </model>
</sbml>"""
    _sim_and_compare_roadrunner(tmp_path, "pw_compound", xml)


def test_r1_sbml_04_multi_intraspecies_reaction_semantics(tmp_path: Path) -> None:
    xml_unbound = f"""<?xml version="1.0" encoding="UTF-8"?>
<sbml xmlns="http://www.sbml.org/sbml/level3/version1/core"
      xmlns:multi="{MULTI_NS}" level="3" version="1" multi:required="true">
  <model id="intra_unbound">
    <multi:listOfSpeciesTypes>
      <multi:bindingSiteSpeciesType multi:id="bs_A"/>
      <multi:bindingSiteSpeciesType multi:id="bs_B"/>
      <multi:speciesType multi:id="st_A" multi:name="A" multi:compartment="C">
        <multi:listOfSpeciesTypeInstances><multi:speciesTypeInstance multi:id="iA" multi:speciesType="bs_A"/></multi:listOfSpeciesTypeInstances>
      </multi:speciesType>
      <multi:speciesType multi:id="st_B" multi:name="B" multi:compartment="C">
        <multi:listOfSpeciesTypeInstances><multi:speciesTypeInstance multi:id="iB" multi:speciesType="bs_B"/></multi:listOfSpeciesTypeInstances>
      </multi:speciesType>
      <multi:speciesType multi:id="st_AB" multi:name="AB" multi:compartment="C">
        <multi:listOfSpeciesTypeInstances>
          <multi:speciesTypeInstance multi:id="inst_A" multi:speciesType="st_A"/>
          <multi:speciesTypeInstance multi:id="inst_B" multi:speciesType="st_B"/>
        </multi:listOfSpeciesTypeInstances>
        <multi:listOfSpeciesTypeComponentIndexes>
          <multi:speciesTypeComponentIndex multi:id="idx_A" multi:component="iA" multi:identifyingParent="inst_A"/>
          <multi:speciesTypeComponentIndex multi:id="idx_B" multi:component="iB" multi:identifyingParent="inst_B"/>
        </multi:listOfSpeciesTypeComponentIndexes>
        <multi:listOfInSpeciesTypeBonds>
          <multi:inSpeciesTypeBond multi:bindingSite1="idx_A" multi:bindingSite2="idx_B"/>
        </multi:listOfInSpeciesTypeBonds>
      </multi:speciesType>
    </multi:listOfSpeciesTypes>
    <listOfCompartments><compartment id="C" spatialDimensions="3" size="1.0" constant="true" multi:isType="false"/></listOfCompartments>
    <listOfParameters><parameter id="k1" value="0.5" constant="true"/></listOfParameters>
    <listOfSpecies>
      <species id="A_f" compartment="C" initialAmount="10.0" hasOnlySubstanceUnits="true" constant="false" boundaryCondition="false" multi:speciesType="st_A">
        <multi:listOfOutwardBindingSites><multi:outwardBindingSite multi:component="iA" multi:bindingStatus="unbound"/></multi:listOfOutwardBindingSites>
      </species>
      <species id="B_f" compartment="C" initialAmount="10.0" hasOnlySubstanceUnits="true" constant="false" boundaryCondition="false" multi:speciesType="st_B">
        <multi:listOfOutwardBindingSites><multi:outwardBindingSite multi:component="iB" multi:bindingStatus="unbound"/></multi:listOfOutwardBindingSites>
      </species>
      <species id="AB_b" compartment="C" initialAmount="0.0" hasOnlySubstanceUnits="true" constant="false" boundaryCondition="false" multi:speciesType="st_AB"/>
    </listOfSpecies>
    <listOfReactions>
      <multi:intraSpeciesReaction id="r_intra" reversible="false" fast="false">
        <listOfReactants>
          <speciesReference id="sr_a" species="A_f" stoichiometry="1" constant="true"/>
          <speciesReference id="sr_b" species="B_f" stoichiometry="1" constant="true"/>
        </listOfReactants>
        <listOfProducts>
          <speciesReference id="sr_ab" species="AB_b" stoichiometry="1" constant="true">
            <multi:listOfSpeciesTypeComponentMapsInProduct>
              <multi:speciesTypeComponentMapInProduct multi:reactant="sr_a" multi:reactantComponent="st_A" multi:productComponent="inst_A"/>
              <multi:speciesTypeComponentMapInProduct multi:reactant="sr_b" multi:reactantComponent="st_B" multi:productComponent="inst_B"/>
            </multi:listOfSpeciesTypeComponentMapsInProduct>
          </speciesReference>
        </listOfProducts>
        <kineticLaw><math xmlns="{MML_NS}"><apply><times/><ci>k1</ci><ci>A_f</ci><ci>B_f</ci></apply></math></kineticLaw>
      </multi:intraSpeciesReaction>
    </listOfReactions>
  </model>
</sbml>"""
    p = tmp_path / "intra_unbound.xml"
    p.write_text(xml_unbound, encoding="utf-8")
    bngl = bionetgen.sbml_to_bngl(str(p))
    assert "@C:M_A(bs_A).M_B(bs_B) ->" in bngl
    m = bionetgen.from_sbml(str(p))
    m.generate_network()
    sim = m.simulate(method="ode", t_end=5.0, n_steps=20)
    assert float(sim.observables["AB_b"][-1]) == 0.0


def test_r1_sbml_05_multi_compartment_reference_3d_hierarchy_and_guard(
    tmp_path: Path,
) -> None:
    xml_3d_bond = f"""<?xml version="1.0" encoding="UTF-8"?>
<sbml xmlns="http://www.sbml.org/sbml/level3/version1/core"
      xmlns:multi="{MULTI_NS}" level="3" version="1" multi:required="true">
  <model id="multi_cref_3d">
    <multi:listOfSpeciesTypes>
      <multi:bindingSiteSpeciesType multi:id="bs_L"/>
      <multi:bindingSiteSpeciesType multi:id="bs_R"/>
      <multi:speciesType multi:id="st_L" multi:name="L" multi:compartment="C_nuc">
        <multi:listOfSpeciesTypeInstances><multi:speciesTypeInstance multi:id="inst_bsL" multi:speciesType="bs_L"/></multi:listOfSpeciesTypeInstances>
      </multi:speciesType>
      <multi:speciesType multi:id="st_R" multi:name="R" multi:compartment="C_cell">
        <multi:listOfSpeciesTypeInstances><multi:speciesTypeInstance multi:id="inst_bsR" multi:speciesType="bs_R"/></multi:listOfSpeciesTypeInstances>
      </multi:speciesType>
      <multi:speciesType multi:id="st_LR" multi:name="LR" multi:compartment="C_cell">
        <multi:listOfSpeciesTypeInstances>
          <multi:speciesTypeInstance multi:id="inst_L" multi:speciesType="st_L" multi:compartmentReference="cref_nuc"/>
          <multi:speciesTypeInstance multi:id="inst_R" multi:speciesType="st_R"/>
        </multi:listOfSpeciesTypeInstances>
        <multi:listOfSpeciesTypeComponentIndexes>
          <multi:speciesTypeComponentIndex multi:id="idx_L" multi:component="inst_bsL" multi:identifyingParent="inst_L"/>
          <multi:speciesTypeComponentIndex multi:id="idx_R" multi:component="inst_bsR" multi:identifyingParent="inst_R"/>
        </multi:listOfSpeciesTypeComponentIndexes>
        <multi:listOfInSpeciesTypeBonds>
          <multi:inSpeciesTypeBond multi:bindingSite1="idx_L" multi:bindingSite2="idx_R"/>
        </multi:listOfInSpeciesTypeBonds>
      </multi:speciesType>
    </multi:listOfSpeciesTypes>
    <listOfCompartments>
      <compartment id="C_cell" spatialDimensions="3" size="4.0" constant="true" multi:isType="false">
        <multi:listOfCompartmentReferences>
          <multi:compartmentReference multi:id="cref_nuc" multi:compartment="C_nuc"/>
        </multi:listOfCompartmentReferences>
      </compartment>
      <compartment id="C_nuc" spatialDimensions="3" size="1.0" constant="true" multi:isType="false" outside="C_cell"/>
    </listOfCompartments>
    <listOfParameters><parameter id="kf" value="0.5" constant="true"/></listOfParameters>
    <listOfSpecies>
      <species id="L_free" compartment="C_nuc" initialAmount="10.0" hasOnlySubstanceUnits="true" constant="false" boundaryCondition="false" multi:speciesType="st_L">
        <multi:listOfOutwardBindingSites><multi:outwardBindingSite multi:component="inst_bsL" multi:bindingStatus="unbound"/></multi:listOfOutwardBindingSites>
      </species>
      <species id="R_free" compartment="C_cell" initialAmount="5.0" hasOnlySubstanceUnits="true" constant="false" boundaryCondition="false" multi:speciesType="st_R">
        <multi:listOfOutwardBindingSites><multi:outwardBindingSite multi:component="inst_bsR" multi:bindingStatus="unbound"/></multi:listOfOutwardBindingSites>
      </species>
      <species id="LR_bound" compartment="C_cell" initialAmount="0.0" hasOnlySubstanceUnits="true" constant="false" boundaryCondition="false" multi:speciesType="st_LR"/>
    </listOfSpecies>
    <listOfReactions>
      <reaction id="r_bind" reversible="false" fast="false">
        <listOfReactants>
          <speciesReference id="sr_l" species="L_free" stoichiometry="1" constant="true"/>
          <speciesReference id="sr_r" species="R_free" stoichiometry="1" constant="true"/>
        </listOfReactants>
        <listOfProducts>
          <speciesReference id="sr_lr" species="LR_bound" stoichiometry="1" constant="true">
            <multi:listOfSpeciesTypeComponentMapsInProduct>
              <multi:speciesTypeComponentMapInProduct multi:reactant="sr_l" multi:reactantComponent="st_L" multi:productComponent="inst_L"/>
              <multi:speciesTypeComponentMapInProduct multi:reactant="sr_r" multi:reactantComponent="st_R" multi:productComponent="inst_R"/>
            </multi:listOfSpeciesTypeComponentMapsInProduct>
          </speciesReference>
        </listOfProducts>
        <kineticLaw><math xmlns="{MML_NS}"><apply><times/><ci>kf</ci><ci>L_free</ci><ci>R_free</ci></apply></math></kineticLaw>
      </reaction>
    </listOfReactions>
  </model>
</sbml>"""
    p = tmp_path / "cref_3d.xml"
    p.write_text(xml_3d_bond, encoding="utf-8")
    bngl_lossy = bionetgen.sbml_to_bngl(str(p), allow_lossy=True)
    assert "C_nuc 3 1 C_cell" in bngl_lossy
    assert "@C_cell:M_L(bs_L!1)@C_nuc.M_R(bs_R!1)" in bngl_lossy
    with pytest.raises(bionetgen.BioNetGenError, match=r"\[dropped\].*package:multi"):
        bionetgen.from_sbml(str(p))


def test_r1_sbml_06_multi_raterule_on_abstract_species_rejected(tmp_path: Path) -> None:
    xml = f"""<?xml version="1.0" encoding="UTF-8"?>
<sbml xmlns="http://www.sbml.org/sbml/level3/version1/core"
      xmlns:multi="{MULTI_NS}" level="3" version="1" multi:required="true">
  <model id="multi_rule_abs">
    <multi:listOfSpeciesTypes>
      <multi:speciesType multi:id="st_A" multi:name="A" multi:compartment="C">
        <multi:listOfSpeciesFeatureTypes>
          <multi:speciesFeatureType multi:id="ft_p" multi:name="p" multi:occur="1">
            <multi:listOfPossibleSpeciesFeatureValues>
              <multi:possibleSpeciesFeatureValue multi:id="val_u" multi:name="u"/>
              <multi:possibleSpeciesFeatureValue multi:id="val_p" multi:name="P"/>
            </multi:listOfPossibleSpeciesFeatureValues>
          </multi:speciesFeatureType>
        </multi:listOfSpeciesFeatureTypes>
      </multi:speciesType>
    </multi:listOfSpeciesTypes>
    <listOfCompartments><compartment id="C" spatialDimensions="3" size="1.0" constant="true" multi:isType="false"/></listOfCompartments>
    <listOfSpecies>
      <species id="A_u" compartment="C" initialAmount="10.0" hasOnlySubstanceUnits="true" constant="false" boundaryCondition="false" multi:speciesType="st_A">
        <multi:listOfSpeciesFeatures><multi:speciesFeature multi:speciesFeatureType="ft_p" multi:occur="1"><multi:listOfSpeciesFeatureValues><multi:speciesFeatureValue multi:value="val_u"/></multi:listOfSpeciesFeatureValues></multi:speciesFeature></multi:listOfSpeciesFeatures>
      </species>
      <species id="A_any" compartment="C" initialAmount="0.0" hasOnlySubstanceUnits="true" constant="false" boundaryCondition="false" multi:speciesType="st_A"/>
    </listOfSpecies>
    <listOfRules>
      <rateRule variable="A_any"><math xmlns="{MML_NS}"><cn>1.0</cn></math></rateRule>
    </listOfRules>
  </model>
</sbml>"""
    p = tmp_path / "rule_abs.xml"
    p.write_text(xml, encoding="utf-8")
    with pytest.raises(bionetgen.BioNetGenError, match=r"\[dropped\].*abstract"):
        bionetgen.from_sbml(str(p))


def test_r1_sbml_07_core_events_and_distrib_initial_assignment(tmp_path: Path) -> None:
    cases = {
        "ev_trig_or": (
            f"""<?xml version="1.0" encoding="UTF-8"?>
<sbml xmlns="http://www.sbml.org/sbml/level3/version2/core" level="3" version="2">
  <model id="ev_trig_or">
    <listOfCompartments><compartment id="C" spatialDimensions="3" size="1.0" constant="true"/></listOfCompartments>
    <listOfSpecies>
      <species id="A" compartment="C" initialAmount="10.0" hasOnlySubstanceUnits="true" boundaryCondition="false" constant="false"/>
      <species id="B" compartment="C" initialAmount="0.0" hasOnlySubstanceUnits="true" boundaryCondition="false" constant="false"/>
    </listOfSpecies>
    <listOfParameters><parameter id="k" value="0.5" constant="true"/></listOfParameters>
    <listOfReactions>
      <reaction id="r1" reversible="false">
        <listOfReactants><speciesReference species="A" stoichiometry="1" constant="true"/></listOfReactants>
        <listOfProducts><speciesReference species="B" stoichiometry="1" constant="true"/></listOfProducts>
        <kineticLaw><math xmlns="{MML_NS}"><apply><times/><ci>k</ci><ci>A</ci></apply></math></kineticLaw>
      </reaction>
    </listOfReactions>
    <listOfEvents>
      <event id="e1" useValuesFromTriggerTime="true">
        <trigger initialValue="true" persistent="true"><math xmlns="{MML_NS}"><apply><or/><apply><lt/><ci>A</ci><cn>5.0</cn></apply><apply><gt/><ci>B</ci><cn>8.0</cn></apply></apply></math></trigger>
        <listOfEventAssignments><eventAssignment variable="A"><math xmlns="{MML_NS}"><cn>20.0</cn></math></eventAssignment></listOfEventAssignments>
      </event>
    </listOfEvents>
  </model>
</sbml>""",
            5.0,
            50,
        ),
        "ev_state_leq": (
            f"""<?xml version="1.0" encoding="UTF-8"?>
<sbml xmlns="http://www.sbml.org/sbml/level3/version2/core" level="3" version="2">
  <model id="ev_state_leq">
    <listOfCompartments><compartment id="C" spatialDimensions="3" size="1.0" constant="true"/></listOfCompartments>
    <listOfSpecies>
      <species id="A" compartment="C" initialAmount="1.0" hasOnlySubstanceUnits="true" boundaryCondition="false" constant="false"/>
      <species id="B" compartment="C" initialAmount="0.0" hasOnlySubstanceUnits="true" boundaryCondition="false" constant="false"/>
    </listOfSpecies>
    <listOfRules>
      <rateRule variable="A">
        <math xmlns="{MML_NS}"><piecewise><piece><cn>2.0</cn><apply><lt/>{TIME_CSYMBOL}<cn>1.5</cn></apply></piece><otherwise><cn>-2.0</cn></otherwise></piecewise></math>
      </rateRule>
    </listOfRules>
    <listOfEvents>
      <event id="e_np" useValuesFromTriggerTime="true">
        <trigger initialValue="true" persistent="false"><math xmlns="{MML_NS}"><apply><geq/><ci>A</ci><cn>3.0</cn></apply></math></trigger>
        <delay><math xmlns="{MML_NS}"><cn>1.5</cn></math></delay>
        <listOfEventAssignments><eventAssignment variable="B"><math xmlns="{MML_NS}"><cn>99.0</cn></math></eventAssignment></listOfEventAssignments>
      </event>
    </listOfEvents>
  </model>
</sbml>""",
            4.0,
            40,
        ),
        "ev_sr_stoich": (
            f"""<?xml version="1.0" encoding="UTF-8"?>
<sbml xmlns="http://www.sbml.org/sbml/level3/version2/core" level="3" version="2">
  <model id="ev_sr_stoich">
    <listOfCompartments><compartment id="C" spatialDimensions="3" size="1.0" constant="true"/></listOfCompartments>
    <listOfSpecies>
      <species id="A" compartment="C" initialAmount="10.0" hasOnlySubstanceUnits="true" boundaryCondition="false" constant="false"/>
      <species id="B" compartment="C" initialAmount="0.0" hasOnlySubstanceUnits="true" boundaryCondition="false" constant="false"/>
    </listOfSpecies>
    <listOfParameters><parameter id="k" value="0.5" constant="true"/></listOfParameters>
    <listOfReactions>
      <reaction id="r1" reversible="false">
        <listOfReactants><speciesReference species="A" stoichiometry="1" constant="true"/></listOfReactants>
        <listOfProducts><speciesReference id="sr_p" species="B" stoichiometry="1.0" constant="false"/></listOfProducts>
        <kineticLaw><math xmlns="{MML_NS}"><apply><times/><ci>k</ci><ci>A</ci></apply></math></kineticLaw>
      </reaction>
    </listOfReactions>
    <listOfEvents>
      <event id="e1" useValuesFromTriggerTime="true">
        <trigger initialValue="true" persistent="true"><math xmlns="{MML_NS}"><apply><geq/>{TIME_CSYMBOL}<cn>1.0</cn></apply></math></trigger>
        <listOfEventAssignments><eventAssignment variable="sr_p"><math xmlns="{MML_NS}"><cn>3.0</cn></math></eventAssignment></listOfEventAssignments>
      </event>
    </listOfEvents>
  </model>
</sbml>""",
            5.0,
            50,
        ),
        "ev_bc_species": (
            f"""<?xml version="1.0" encoding="UTF-8"?>
<sbml xmlns="http://www.sbml.org/sbml/level3/version2/core" level="3" version="2">
  <model id="ev_bc_species">
    <listOfCompartments><compartment id="C" spatialDimensions="3" size="1.0" constant="true"/></listOfCompartments>
    <listOfSpecies>
      <species id="A" compartment="C" initialAmount="1.0" hasOnlySubstanceUnits="true" boundaryCondition="true" constant="false"/>
      <species id="B" compartment="C" initialAmount="0.0" hasOnlySubstanceUnits="true" boundaryCondition="false" constant="false"/>
    </listOfSpecies>
    <listOfParameters><parameter id="k" value="0.5" constant="true"/></listOfParameters>
    <listOfReactions>
      <reaction id="r1" reversible="false">
        <listOfReactants><speciesReference species="A" stoichiometry="1" constant="true"/></listOfReactants>
        <listOfProducts><speciesReference species="B" stoichiometry="1" constant="true"/></listOfProducts>
        <kineticLaw><math xmlns="{MML_NS}"><apply><times/><ci>k</ci><ci>A</ci></apply></math></kineticLaw>
      </reaction>
    </listOfReactions>
    <listOfEvents>
      <event id="e1" useValuesFromTriggerTime="true">
        <trigger initialValue="true" persistent="true"><math xmlns="{MML_NS}"><apply><geq/>{TIME_CSYMBOL}<cn>1.0</cn></apply></math></trigger>
        <listOfEventAssignments><eventAssignment variable="A"><math xmlns="{MML_NS}"><cn>10.0</cn></math></eventAssignment></listOfEventAssignments>
      </event>
    </listOfEvents>
  </model>
</sbml>""",
            5.0,
            50,
        ),
        "ar_comp_ev": (
            f"""<?xml version="1.0" encoding="UTF-8"?>
<sbml xmlns="http://www.sbml.org/sbml/level3/version2/core" level="3" version="2">
  <model id="ar_comp_ev">
    <listOfCompartments><compartment id="C" spatialDimensions="3" size="2.0" constant="false"/></listOfCompartments>
    <listOfSpecies><species id="A" compartment="C" initialConcentration="5.0" hasOnlySubstanceUnits="false" boundaryCondition="false" constant="false"/></listOfSpecies>
    <listOfRules><assignmentRule variable="C"><math xmlns="{MML_NS}"><apply><plus/><cn>2.0</cn>{TIME_CSYMBOL}</apply></math></assignmentRule></listOfRules>
    <listOfEvents>
      <event id="e1" useValuesFromTriggerTime="true">
        <trigger initialValue="true" persistent="true"><math xmlns="{MML_NS}"><apply><geq/>{TIME_CSYMBOL}<cn>2.0</cn></apply></math></trigger>
        <listOfEventAssignments><eventAssignment variable="A"><math xmlns="{MML_NS}"><cn>3.0</cn></math></eventAssignment></listOfEventAssignments>
      </event>
    </listOfEvents>
  </model>
</sbml>""",
            5.0,
            50,
        ),
    }

    for name, (xml, t_end, n_steps) in cases.items():
        if name == "ar_comp_ev":
            p = tmp_path / f"{name}.xml"
            p.write_text(xml, encoding="utf-8")
            m = bionetgen.from_sbml(str(p))
            m.generate_network()
            sim = m.simulate(method="ode", t_end=t_end, n_steps=n_steps)
            rr = roadrunner.RoadRunner(xml)
            rr.timeCourseSelections = ["time", "[A]", "C"]
            rres = rr.simulate(0, t_end, n_steps + 1)
            rr_amt = float(rres[-1, 1]) * float(rres[-1, 2])
            assert abs(float(sim.observables["A_amt"][-1]) - rr_amt) <= 1e-4
        else:
            _sim_and_compare_roadrunner(
                tmp_path, name, xml, t_end=t_end, n_steps=n_steps
            )

    xml_distrib_ia = f"""<?xml version="1.0" encoding="UTF-8"?>
<sbml xmlns="http://www.sbml.org/sbml/level3/version2/core" xmlns:distrib="{DISTRIB_NS}" level="3" version="2" distrib:required="true">
  <model id="distrib_ia">
    <listOfCompartments><compartment id="C" spatialDimensions="3" size="1.0" constant="true"/></listOfCompartments>
    <listOfSpecies>
      <species id="A" compartment="C" initialAmount="10.0" hasOnlySubstanceUnits="true" boundaryCondition="false" constant="false"/>
      <species id="B" compartment="C" initialAmount="0.0" hasOnlySubstanceUnits="true" boundaryCondition="false" constant="false"/>
    </listOfSpecies>
    <listOfParameters><parameter id="k" value="0.5" constant="true"/></listOfParameters>
    <listOfInitialAssignments>
      <initialAssignment symbol="k"><math xmlns="{MML_NS}"><apply><csymbol encoding="text" definitionURL="http://www.sbml.org/sbml/symbols/distrib/normal">normal</csymbol><cn>0.5</cn><cn>0.1</cn></apply></math></initialAssignment>
    </listOfInitialAssignments>
    <listOfReactions>
      <reaction id="r1" reversible="false">
        <listOfReactants><speciesReference species="A" stoichiometry="1" constant="true"/></listOfReactants>
        <listOfProducts><speciesReference species="B" stoichiometry="1" constant="true"/></listOfProducts>
        <kineticLaw><math xmlns="{MML_NS}"><apply><times/><ci>k</ci><ci>A</ci></apply></math></kineticLaw>
      </reaction>
    </listOfReactions>
  </model>
</sbml>"""
    p_ia = tmp_path / "distrib_ia.xml"
    p_ia.write_text(xml_distrib_ia, encoding="utf-8")
    m_ia = bionetgen.from_sbml(str(p_ia))
    m_ia.generate_network()
    sim1 = m_ia.simulate(method="ode", t_end=2.0, n_steps=20, seed=1)
    sim1_repeat = m_ia.simulate(method="ode", t_end=2.0, n_steps=20, seed=1)
    sim2 = m_ia.simulate(method="ode", t_end=2.0, n_steps=20, seed=2)
    a1 = float(sim1.observables["A"][-1])
    assert math.isclose(a1, float(sim1_repeat.observables["A"][-1]), rel_tol=1e-12)
    assert abs(a1 - float(sim2.observables["A"][-1])) > 1e-3


def test_r1_api_01_bngir_tfun_file_content_comparison(tmp_path: Path) -> None:
    d1 = tmp_path / "d1"
    d2 = tmp_path / "d2"
    d3 = tmp_path / "d3"
    d1.mkdir()
    d2.mkdir()
    d3.mkdir()
    (d1 / "rate.tfun").write_text("# t r\n0 1\n10 1\n", encoding="utf-8")
    (d2 / "rate.tfun").write_text("# t r\n0 100\n10 100\n", encoding="utf-8")
    (d3 / "rate.tfun").write_text("# t r\n0 1\n10 1\n", encoding="utf-8")

    bngl = """begin model
begin molecule types
  A()
  B()
end molecule types
begin seed species
  A() 10
end seed species
begin observables
  Molecules A_tot A()
  Molecules B_tot B()
end observables
begin functions
  f() = tfun("rate.tfun")
end functions
begin reaction rules
  A() -> B() f()
end reaction rules
end model
"""
    for d in (d1, d2, d3):
        (d / "m.bngl").write_text(bngl, encoding="utf-8")

    m1 = bionetgen.load(str(d1 / "m.bngl"))
    m2 = bionetgen.load(str(d2 / "m.bngl"))
    m3 = bionetgen.load(str(d3 / "m.bngl"))
    assert semantic_equal(m1, m2) is False
    assert semantic_equal(m1, m3) is True


def test_r1_io_12_bngir_numeric_states_and_local_fn_semantic_equal(
    tmp_path: Path,
) -> None:
    bngl_numeric = """begin model
begin molecule types
  A(s~0~1)
end molecule types
begin seed species
  A(s~0) 10
end seed species
begin observables
  Molecules A1 A(s~1)
end observables
begin reaction rules
  A(s~0) -> A(s~1) 0.1
end reaction rules
end model
"""
    p_num = tmp_path / "num.bngl"
    p_num.write_text(bngl_numeric, encoding="utf-8")
    m_num = bionetgen.load(str(p_num))
    ir = to_bngir(m_num)
    m_back = from_bngir(ir, native=True)
    assert to_bngir(m_back) == ir
    assert semantic_equal(m_num, m_back) is True

    bngl_local_1 = """begin model
begin molecule types
  A(s~0~1)
end molecule types
begin seed species
  A(s~0) 5
end seed species
begin observables
  Molecules A1 A(s~1)
end observables
begin functions
  f(x) = 2
end functions
begin reaction rules
  %x: A(s~0) -> A(s~1) f(x)
end reaction rules
end model
"""
    bngl_local_2 = bngl_local_1.replace("f(x) = 2", "f(x) = 5")
    p1 = tmp_path / "l1.bngl"
    p2 = tmp_path / "l2.bngl"
    p1.write_text(bngl_local_1, encoding="utf-8")
    p2.write_text(bngl_local_2, encoding="utf-8")
    ml1 = bionetgen.load(str(p1))
    ml1b = bionetgen.load(str(p1))
    ml2 = bionetgen.load(str(p2))
    assert semantic_equal(ml1, ml1b) is True
    assert semantic_equal(ml1, ml2) is False


def test_r1_api_02_model_name_and_actions_preserved_across_topology_edits(
    tmp_path: Path,
) -> None:
    bngl = """setModelName("my_custom_model")
begin model
begin parameters
  k 1.0
end parameters
begin molecule types
  A()
end molecule types
begin seed species
  A() 10
end seed species
begin reaction rules
  A() -> 0 k
end reaction rules
end model
simulate({method=>"ode",t_end=>5,n_steps=>20})
"""
    p = tmp_path / "named.bngl"
    p.write_text(bngl, encoding="utf-8")
    m = bionetgen.load(str(p))
    assert m.name == "my_custom_model"
    assert len(m.actions) == 1
    m.add_parameter("k2", 2.0)
    assert m.name == "my_custom_model"
    assert len(m.actions) == 1
    out_bngl = m.to_bngl()
    assert 'setModelName("my_custom_model")' in out_bngl


def test_r1_api_03_jax_ode_after_jax_import(tmp_path: Path) -> None:
    pytest.importorskip("jax")
    from bionetgen.jax_ode import simulate_jax_ode

    p = tmp_path / "decay.bngl"
    p.write_text(
        """begin model
begin parameters
  k 0.1
end parameters
begin molecule types
  A()
end molecule types
begin seed species
  A() 10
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
    m = bionetgen.load(str(p))
    m.generate_network()
    res = simulate_jax_ode(m, 1.0, n_steps=100)
    assert math.isclose(
        float(res["concentrations"][-1, 0]),
        10.0 * math.exp(-0.1),
        rel_tol=1e-4,
        abs_tol=1e-4,
    )

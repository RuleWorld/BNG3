"""Regression tests for the 2026-12-06 adversarial audit atomizer/SBML fixes."""

from __future__ import annotations

import math
from pathlib import Path

import pytest

import bionetgen
from bionetgen.atomizer.modern import Atomizer

CORE_L3V2 = "http://www.sbml.org/sbml/level3/version2/core"
CORE_L3V1 = "http://www.sbml.org/sbml/level3/version1/core"
MULTI_NS = "http://www.sbml.org/sbml/level3/version1/multi/version1"
COMP_NS = "http://www.sbml.org/sbml/level3/version1/comp/version1"
MML_NS = "http://www.w3.org/1998/Math/MathML"


# ---------------------------------------------------------------------------
# A17-03: BNGL action injection via untrusted SBML <model name> and comments
# ---------------------------------------------------------------------------


def test_a17_03_sbml_model_name_cannot_inject_bngl_actions(tmp_path: Path) -> None:
    sbml = f"""<?xml version="1.0" encoding="UTF-8"?>
<sbml xmlns="{CORE_L3V2}" level="3" version="2">
  <model id="m1" name="m1&#10;setModelName(&quot;INJECTED_FROM_SBML&quot;)&#10;writeFile({{format=&gt;&quot;bngl&quot;,prefix=&gt;&quot;injected_action_ran&quot;,overwrite=&gt;1}})&#13;&#10;#">
    <listOfCompartments>
      <compartment id="c1" spatialDimensions="3" size="1" constant="true"/>
    </listOfCompartments>
    <listOfSpecies>
      <species id="S1" name="S1" compartment="c1" initialAmount="10"
               hasOnlySubstanceUnits="true" boundaryCondition="false" constant="false"/>
    </listOfSpecies>
    <listOfParameters>
      <parameter id="k1" name="k1" value="1" constant="true"/>
    </listOfParameters>
    <listOfReactions>
      <reaction id="R1" reversible="false">
        <listOfReactants>
          <speciesReference species="S1" stoichiometry="1" constant="true"/>
        </listOfReactants>
        <kineticLaw>
          <math xmlns="{MML_NS}">
            <apply><times/><ci>k1</ci><ci>S1</ci></apply>
          </math>
        </kineticLaw>
      </reaction>
    </listOfReactions>
  </model>
</sbml>"""
    path = tmp_path / "evil_model.xml"
    path.write_text(sbml, encoding="utf-8")

    bngl = bionetgen.sbml_to_bngl(path.as_posix())
    for line in bngl.splitlines():
        stripped = line.lstrip()
        if not stripped.startswith("#"):
            assert "setModelName" not in line
            assert "writeFile" not in line
            assert "INJECTED_FROM_SBML" not in line

    model = bionetgen.from_sbml(path.as_posix())
    assert model.name != "INJECTED_FROM_SBML"
    assert not any(
        action.name.lower() in {"setmodelname", "writefile"} for action in model.actions
    )
    res = model.simulate(method="ode", t_end=1.0, n_steps=10)
    assert math.isclose(
        float(res.observables["S1"][-1]), 10.0 * math.exp(-1.0), rel_tol=1e-4
    )


def test_a17_03_event_name_and_notes_cannot_break_out_of_comments(
    tmp_path: Path,
) -> None:
    sbml = f"""<?xml version="1.0" encoding="UTF-8"?>
<sbml xmlns="{CORE_L3V2}" level="3" version="2">
  <model id="m_ev_inject">
    <listOfCompartments>
      <compartment id="c1" spatialDimensions="3" size="1" constant="true"/>
    </listOfCompartments>
    <listOfSpecies>
      <species id="S1" compartment="c1" initialAmount="1"
               hasOnlySubstanceUnits="true" boundaryCondition="false" constant="false"/>
    </listOfSpecies>
    <listOfEvents>
      <event name="ev&#10;writeFile({{prefix=&gt;&quot;pwn&quot;}})&#10;#" useValuesFromTriggerTime="true">
        <trigger initialValue="true" persistent="false">
          <math xmlns="{MML_NS}">
            <apply><gt/><ci>S1</ci><cn>5</cn></apply>
          </math>
        </trigger>
        <delay>
          <math xmlns="{MML_NS}"><ci>S1</ci></math>
        </delay>
        <listOfEventAssignments>
          <eventAssignment variable="S1">
            <math xmlns="{MML_NS}"><cn>2</cn></math>
          </eventAssignment>
        </listOfEventAssignments>
      </event>
    </listOfEvents>
  </model>
</sbml>"""
    path = tmp_path / "evil_event.xml"
    path.write_text(sbml, encoding="utf-8")

    bngl = bionetgen.sbml_to_bngl(path.as_posix(), allow_lossy=True)
    for line in bngl.splitlines():
        if not line.lstrip().startswith("#"):
            assert "writeFile" not in line


# ---------------------------------------------------------------------------
# A12-01: Unit scaling when dynamic stoichiometry starts at net 0
# ---------------------------------------------------------------------------


def test_a12_01_unit_scaling_dynamic_stoichiometry_starting_at_zero_assignment_rule(
    tmp_path: Path,
) -> None:
    sbml = f"""<?xml version="1.0" encoding="UTF-8"?>
<sbml xmlns="{CORE_L3V2}" level="3" version="2">
  <model id="m_ua2" substanceUnits="mmole" timeUnits="second" volumeUnits="litre" extentUnits="mmole">
    <listOfUnitDefinitions>
      <unitDefinition id="mmole">
        <listOfUnits>
          <unit kind="mole" exponent="1" scale="-3" multiplier="1"/>
        </listOfUnits>
      </unitDefinition>
    </listOfUnitDefinitions>
    <listOfCompartments>
      <compartment id="C" spatialDimensions="3" size="1.0" units="litre" constant="true"/>
    </listOfCompartments>
    <listOfSpecies>
      <species id="A" compartment="C" initialAmount="10.0" substanceUnits="mmole"
               hasOnlySubstanceUnits="true" boundaryCondition="false" constant="false"/>
    </listOfSpecies>
    <listOfRules>
      <assignmentRule variable="sr_A">
        <math xmlns="{MML_NS}">
          <csymbol encoding="text" definitionURL="http://www.sbml.org/sbml/symbols/time">time</csymbol>
        </math>
      </assignmentRule>
    </listOfRules>
    <listOfReactions>
      <reaction id="r1" reversible="false">
        <listOfProducts>
          <speciesReference id="sr_A" species="A" stoichiometry="0" constant="false"/>
        </listOfProducts>
        <kineticLaw><math xmlns="{MML_NS}"><cn>1.0</cn></math></kineticLaw>
      </reaction>
    </listOfReactions>
  </model>
</sbml>"""
    path = tmp_path / "a12_01_rule.xml"
    path.write_text(sbml, encoding="utf-8")
    m = bionetgen.from_sbml(path.as_posix())
    res = m.simulate(method="ode", t_end=2.0, n_steps=20)
    # A(0) = 10 mmole = 0.010 mole; dA/dt = t * 1 mmole/s => A(2) = 12 mmole = 0.012 mole
    assert math.isclose(float(res.observables["A"][0]), 0.010, rel_tol=1e-6)
    assert math.isclose(float(res.observables["A"][-1]), 0.012, rel_tol=1e-4)


def test_a12_01_unit_scaling_dynamic_stoichiometry_starting_at_zero_event(
    tmp_path: Path,
) -> None:
    sbml = f"""<?xml version="1.0" encoding="UTF-8"?>
<sbml xmlns="{CORE_L3V2}" level="3" version="2">
  <model id="m_ua2_ev" substanceUnits="mmole" timeUnits="second" volumeUnits="litre" extentUnits="mmole">
    <listOfUnitDefinitions>
      <unitDefinition id="mmole">
        <listOfUnits>
          <unit kind="mole" exponent="1" scale="-3" multiplier="1"/>
        </listOfUnits>
      </unitDefinition>
    </listOfUnitDefinitions>
    <listOfCompartments>
      <compartment id="C" spatialDimensions="3" size="1.0" units="litre" constant="true"/>
    </listOfCompartments>
    <listOfSpecies>
      <species id="A" compartment="C" initialAmount="10.0" substanceUnits="mmole"
               hasOnlySubstanceUnits="true" boundaryCondition="false" constant="false"/>
    </listOfSpecies>
    <listOfEvents>
      <event id="e1" useValuesFromTriggerTime="true">
        <trigger initialValue="true" persistent="true">
          <math xmlns="{MML_NS}">
            <apply><geq/><csymbol encoding="text" definitionURL="http://www.sbml.org/sbml/symbols/time">time</csymbol><cn>0.5</cn></apply>
          </math>
        </trigger>
        <listOfEventAssignments>
          <eventAssignment variable="sr_A">
            <math xmlns="{MML_NS}"><cn>2.0</cn></math>
          </eventAssignment>
        </listOfEventAssignments>
      </event>
    </listOfEvents>
    <listOfReactions>
      <reaction id="r1" reversible="false">
        <listOfProducts>
          <speciesReference id="sr_A" species="A" stoichiometry="0" constant="false"/>
        </listOfProducts>
        <kineticLaw><math xmlns="{MML_NS}"><cn>1.0</cn></math></kineticLaw>
      </reaction>
    </listOfReactions>
  </model>
</sbml>"""
    path = tmp_path / "a12_01_event.xml"
    path.write_text(sbml, encoding="utf-8")
    m = bionetgen.from_sbml(path.as_posix())
    res = m.simulate(method="ode", t_end=2.0, n_steps=20)
    # sr_A = 2 for t in [0.5, 2.0] => +3 mmole => A(2) = 13 mmole = 0.013 mole
    assert math.isclose(float(res.observables["A"][-1]), 0.013, rel_tol=1e-4)


# ---------------------------------------------------------------------------
# A12-02 & A13-04: Real SBML species named 'EmptySet' preserved in reactions
# ---------------------------------------------------------------------------


def test_a12_02_a13_04_declared_emptyset_species_participates_in_reactions(
    tmp_path: Path,
) -> None:
    sbml = f"""<?xml version="1.0" encoding="UTF-8"?>
<sbml xmlns="{CORE_L3V2}" level="3" version="2">
  <model id="m_emptyset">
    <listOfCompartments>
      <compartment id="C" spatialDimensions="3" size="1.0" constant="true"/>
    </listOfCompartments>
    <listOfSpecies>
      <species id="EmptySet" compartment="C" initialAmount="10.0"
               hasOnlySubstanceUnits="true" boundaryCondition="false" constant="false"/>
      <species id="B" compartment="C" initialAmount="0.0"
               hasOnlySubstanceUnits="true" boundaryCondition="false" constant="false"/>
    </listOfSpecies>
    <listOfReactions>
      <reaction id="r1" reversible="false">
        <listOfReactants>
          <speciesReference species="EmptySet" stoichiometry="1" constant="true"/>
        </listOfReactants>
        <listOfProducts>
          <speciesReference species="B" stoichiometry="1" constant="true"/>
        </listOfProducts>
        <kineticLaw>
          <math xmlns="{MML_NS}">
            <apply><times/><cn>0.5</cn><ci>EmptySet</ci></apply>
          </math>
        </kineticLaw>
      </reaction>
    </listOfReactions>
  </model>
</sbml>"""
    path = tmp_path / "emptyset_species.xml"
    path.write_text(sbml, encoding="utf-8")
    m = bionetgen.from_sbml(path.as_posix())
    res = m.simulate(method="ode", t_end=3.0, n_steps=30, atol=1e-12, rtol=1e-10)
    es_end = float(res.observables["EmptySet"][-1])
    b_end = float(res.observables["B"][-1])
    expected_es = 10.0 * math.exp(-1.5)
    expected_b = 10.0 - expected_es
    assert math.isclose(es_end, expected_es, rel_tol=1e-5)
    assert math.isclose(b_end, expected_b, rel_tol=1e-5)
    assert math.isclose(es_end + b_end, 10.0, rel_tol=1e-6)


# ---------------------------------------------------------------------------
# A12-03 & A13-06: MathML builtin calls not clobbered by parameter/species names
# ---------------------------------------------------------------------------


def test_a12_03_parameter_named_like_mathml_builtin_preserves_builtin_calls(
    tmp_path: Path,
) -> None:
    sbml = f"""<?xml version="1.0" encoding="UTF-8"?>
<sbml xmlns="{CORE_L3V2}" level="3" version="2">
  <model id="m_fn_sin">
    <listOfCompartments>
      <compartment id="C" spatialDimensions="3" size="1.0" constant="true"/>
    </listOfCompartments>
    <listOfSpecies>
      <species id="Out" compartment="C" initialAmount="0.0"
               hasOnlySubstanceUnits="true" boundaryCondition="false" constant="false"/>
    </listOfSpecies>
    <listOfParameters>
      <parameter id="sin" value="5.0" constant="true"/>
    </listOfParameters>
    <listOfReactions>
      <reaction id="r1" reversible="false">
        <listOfProducts>
          <speciesReference species="Out" stoichiometry="1" constant="true"/>
        </listOfProducts>
        <kineticLaw>
          <math xmlns="{MML_NS}">
            <apply><plus/><ci>sin</ci><apply><sin/><cn>0.5</cn></apply></apply>
          </math>
        </kineticLaw>
      </reaction>
    </listOfReactions>
  </model>
</sbml>"""
    path = tmp_path / "param_sin.xml"
    path.write_text(sbml, encoding="utf-8")
    m = bionetgen.from_sbml(path.as_posix())
    res = m.simulate(method="ode", t_end=1.0, n_steps=10)
    assert math.isclose(
        float(res.observables["Out"][-1]), 5.0 + math.sin(0.5), rel_tol=1e-5
    )


def test_a12_03_species_named_sin_calling_sin_of_sin(tmp_path: Path) -> None:
    sbml = f"""<?xml version="1.0" encoding="UTF-8"?>
<sbml xmlns="{CORE_L3V2}" level="3" version="2">
  <model id="m_sp_sin">
    <listOfCompartments>
      <compartment id="C" spatialDimensions="3" size="1.0" constant="true"/>
    </listOfCompartments>
    <listOfSpecies>
      <species id="sin" compartment="C" initialAmount="0.5"
               hasOnlySubstanceUnits="true" boundaryCondition="true" constant="false"/>
      <species id="Out" compartment="C" initialAmount="0.0"
               hasOnlySubstanceUnits="true" boundaryCondition="false" constant="false"/>
    </listOfSpecies>
    <listOfReactions>
      <reaction id="r1" reversible="false">
        <listOfProducts>
          <speciesReference species="Out" stoichiometry="1" constant="true"/>
        </listOfProducts>
        <kineticLaw>
          <math xmlns="{MML_NS}">
            <apply><sin/><ci>sin</ci></apply>
          </math>
        </kineticLaw>
      </reaction>
    </listOfReactions>
  </model>
</sbml>"""
    path = tmp_path / "species_sin.xml"
    path.write_text(sbml, encoding="utf-8")
    m = bionetgen.from_sbml(path.as_posix())
    res = m.simulate(method="ode", t_end=1.0, n_steps=10)
    assert math.isclose(float(res.observables["Out"][-1]), math.sin(0.5), rel_tol=1e-5)


def test_a13_06_param_display_name_and_unit_scaled_exp_do_not_clobber_exp_call(
    tmp_path: Path,
) -> None:
    sbml_name = f"""<?xml version="1.0" encoding="UTF-8"?>
<sbml xmlns="{CORE_L3V1}" level="3" version="1">
  <model id="m_param_name">
    <listOfCompartments>
      <compartment id="C" spatialDimensions="3" size="1.0" constant="true"/>
    </listOfCompartments>
    <listOfSpecies>
      <species id="A" compartment="C" initialAmount="10.0"
               hasOnlySubstanceUnits="true" boundaryCondition="false" constant="false"/>
      <species id="B" compartment="C" initialAmount="0.0"
               hasOnlySubstanceUnits="true" boundaryCondition="false" constant="false"/>
    </listOfSpecies>
    <listOfParameters>
      <parameter id="k_exp" name="exp" value="0.5" constant="true"/>
    </listOfParameters>
    <listOfReactions>
      <reaction id="r1" reversible="false">
        <listOfReactants><speciesReference species="A" stoichiometry="1" constant="true"/></listOfReactants>
        <listOfProducts><speciesReference species="B" stoichiometry="1" constant="true"/></listOfProducts>
        <kineticLaw>
          <math xmlns="{MML_NS}">
            <apply><times/><ci>k_exp</ci><apply><exp/><cn>-0.2</cn></apply><ci>A</ci></apply>
          </math>
        </kineticLaw>
      </reaction>
    </listOfReactions>
  </model>
</sbml>"""
    p1 = tmp_path / "param_name_exp.xml"
    p1.write_text(sbml_name, encoding="utf-8")
    m1 = bionetgen.from_sbml(p1.as_posix())
    r1 = m1.simulate(method="ode", t_end=2.0, n_steps=20)
    expected_a1 = 10.0 * math.exp(-0.5 * math.exp(-0.2) * 2.0)
    assert math.isclose(float(r1.observables["A"][-1]), expected_a1, rel_tol=1e-4)

    sbml_units = f"""<?xml version="1.0" encoding="UTF-8"?>
<sbml xmlns="{CORE_L3V1}" level="3" version="1">
  <model id="m_unit_exp" substanceUnits="mmol" timeUnits="second" volumeUnits="litre" extentUnits="mmol">
    <listOfUnitDefinitions>
      <unitDefinition id="mmol">
        <listOfUnits><unit kind="mole" exponent="1" scale="-3" multiplier="1"/></listOfUnits>
      </unitDefinition>
    </listOfUnitDefinitions>
    <listOfCompartments>
      <compartment id="C" spatialDimensions="3" size="1.0" units="litre" constant="true"/>
    </listOfCompartments>
    <listOfSpecies>
      <species id="A" compartment="C" initialAmount="10.0" substanceUnits="mmol"
               hasOnlySubstanceUnits="true" boundaryCondition="false" constant="false"/>
      <species id="B" compartment="C" initialAmount="0.0" substanceUnits="mmol"
               hasOnlySubstanceUnits="true" boundaryCondition="false" constant="false"/>
    </listOfSpecies>
    <listOfParameters>
      <parameter id="exp" value="0.5" units="mmol" constant="true"/>
    </listOfParameters>
    <listOfReactions>
      <reaction id="r1" reversible="false">
        <listOfReactants><speciesReference species="A" stoichiometry="1" constant="true"/></listOfReactants>
        <listOfProducts><speciesReference species="B" stoichiometry="1" constant="true"/></listOfProducts>
        <kineticLaw>
          <math xmlns="{MML_NS}">
            <apply><times/><ci>exp</ci><apply><exp/><cn>-0.1</cn></apply><ci>A</ci></apply>
          </math>
        </kineticLaw>
      </reaction>
    </listOfReactions>
  </model>
</sbml>"""
    p2 = tmp_path / "unit_exp.xml"
    p2.write_text(sbml_units, encoding="utf-8")
    m2 = bionetgen.from_sbml(p2.as_posix())
    r2 = m2.simulate(method="ode", t_end=2.0, n_steps=20)
    k_eff = 0.5 * math.exp(-0.1)
    expected_a2 = 0.010 * math.exp(-k_eff * 2.0)
    assert math.isclose(float(r2.observables["A"][-1]), expected_a2, rel_tol=1e-4)


# ---------------------------------------------------------------------------
# A12-04: algebraicRule targeting boundaryCondition='true' species
# ---------------------------------------------------------------------------


def test_a12_04_algebraic_rule_boundary_condition_species(tmp_path: Path) -> None:
    sbml = f"""<?xml version="1.0" encoding="UTF-8"?>
<sbml xmlns="{CORE_L3V2}" level="3" version="2">
  <model id="m_alg_rxn">
    <listOfCompartments>
      <compartment id="C" spatialDimensions="3" size="2.5" constant="true"/>
    </listOfCompartments>
    <listOfSpecies>
      <species id="A" compartment="C" initialConcentration="4.0"
               hasOnlySubstanceUnits="false" boundaryCondition="false" constant="false"/>
      <species id="X" compartment="C" initialConcentration="2.0"
               hasOnlySubstanceUnits="false" boundaryCondition="true" constant="false"/>
      <species id="P" compartment="C" initialAmount="0.0"
               hasOnlySubstanceUnits="true" boundaryCondition="false" constant="false"/>
    </listOfSpecies>
    <listOfRules>
      <algebraicRule>
        <math xmlns="{MML_NS}">
          <apply><minus/><apply><times/><ci>X</ci><ci>X</ci></apply><ci>A</ci></apply>
        </math>
      </algebraicRule>
    </listOfRules>
    <listOfReactions>
      <reaction id="r1" reversible="false">
        <listOfReactants><speciesReference species="A" stoichiometry="1" constant="true"/></listOfReactants>
        <kineticLaw>
          <math xmlns="{MML_NS}"><apply><times/><cn>0.5</cn><ci>A</ci></apply></math>
        </kineticLaw>
      </reaction>
      <reaction id="r2" reversible="false">
        <listOfReactants><speciesReference species="X" stoichiometry="1" constant="true"/></listOfReactants>
        <listOfProducts><speciesReference species="P" stoichiometry="1" constant="true"/></listOfProducts>
        <kineticLaw>
          <math xmlns="{MML_NS}"><ci>X</ci></math>
        </kineticLaw>
      </reaction>
    </listOfReactions>
  </model>
</sbml>"""
    path = tmp_path / "alg_boundary.xml"
    path.write_text(sbml, encoding="utf-8")
    m = bionetgen.from_sbml(path.as_posix())
    res = m.simulate(method="ode", t_end=2.0, n_steps=20, atol=1e-10, rtol=1e-8)
    # V=2.5, A_conc(t) = 4*exp(-0.2*t), X_conc(t) = 2*exp(-0.1*t),
    # X_amt(2) = 2.5 * 2 * exp(-0.2) = 4.0936538, P(2) = integral_0^2 2*exp(-0.1*t) dt = 20*(1 - exp(-0.2)) = 3.6253849
    assert math.isclose(
        float(res.observables["X"][-1]), 5.0 * math.exp(-0.2), rel_tol=1e-4
    )
    assert math.isclose(
        float(res.observables["P"][-1]), 20.0 * (1.0 - math.exp(-0.2)), rel_tol=1e-4
    )


# ---------------------------------------------------------------------------
# A13-01: Large-model flat fast path disabled for SBML Multi models
# ---------------------------------------------------------------------------


def test_a13_01_large_flat_fast_path_disabled_for_sbml_multi(tmp_path: Path) -> None:
    multi_xml = f"""<?xml version="1.0" encoding="UTF-8"?>
<sbml xmlns="{CORE_L3V1}" xmlns:multi="{MULTI_NS}" level="3" version="1" multi:required="true">
  <model id="large_multi">
    <listOfCompartments>
      <compartment id="c1" spatialDimensions="3" size="1" constant="true" multi:isType="false"/>
    </listOfCompartments>
    <multi:listOfSpeciesTypes>
      <multi:speciesType multi:id="st_P" multi:name="P">
        <multi:listOfSpeciesFeatureTypes>
          <multi:speciesFeatureType multi:id="s" multi:name="s" multi:occur="2">
            <multi:listOfPossibleSpeciesFeatureValues>
              <multi:possibleSpeciesFeatureValue multi:id="u" multi:name="u"/>
              <multi:possibleSpeciesFeatureValue multi:id="p" multi:name="p"/>
            </multi:listOfPossibleSpeciesFeatureValues>
          </multi:speciesFeatureType>
        </multi:listOfSpeciesFeatureTypes>
      </multi:speciesType>
    </multi:listOfSpeciesTypes>
    <listOfSpecies>
      <species id="P_uu" compartment="c1" initialAmount="100" hasOnlySubstanceUnits="true" boundaryCondition="false" constant="false" multi:speciesType="st_P">
        <multi:listOfSpeciesFeatures>
          <multi:speciesFeature multi:speciesFeatureType="s" multi:occur="2"><multi:listOfSpeciesFeatureValues><multi:speciesFeatureValue multi:value="u"/></multi:listOfSpeciesFeatureValues></multi:speciesFeature>
        </multi:listOfSpeciesFeatures>
      </species>
      <species id="P_has_u" compartment="c1" initialAmount="0" hasOnlySubstanceUnits="true" boundaryCondition="false" constant="false" multi:speciesType="st_P">
        <multi:listOfSpeciesFeatures>
          <multi:speciesFeature multi:speciesFeatureType="s" multi:occur="1"><multi:listOfSpeciesFeatureValues><multi:speciesFeatureValue multi:value="u"/></multi:listOfSpeciesFeatureValues></multi:speciesFeature>
        </multi:listOfSpeciesFeatures>
      </species>
      <species id="P_has_p" compartment="c1" initialAmount="0" hasOnlySubstanceUnits="true" boundaryCondition="false" constant="false" multi:speciesType="st_P">
        <multi:listOfSpeciesFeatures>
          <multi:speciesFeature multi:speciesFeatureType="s" multi:occur="1"><multi:listOfSpeciesFeatureValues><multi:speciesFeatureValue multi:value="p"/></multi:listOfSpeciesFeatureValues></multi:speciesFeature>
        </multi:listOfSpeciesFeatures>
      </species>
      <species id="P_pp" compartment="c1" initialAmount="0" hasOnlySubstanceUnits="true" boundaryCondition="false" constant="false" multi:speciesType="st_P">
        <multi:listOfSpeciesFeatures>
          <multi:speciesFeature multi:speciesFeatureType="s" multi:occur="2"><multi:listOfSpeciesFeatureValues><multi:speciesFeatureValue multi:value="p"/></multi:listOfSpeciesFeatureValues></multi:speciesFeature>
        </multi:listOfSpeciesFeatures>
      </species>
    </listOfSpecies>
    <listOfParameters><parameter id="k" value="0.4" constant="true"/></listOfParameters>
    <listOfReactions>
      <reaction id="r_phos" reversible="false" fast="false">
        <listOfReactants><speciesReference species="P_has_u" stoichiometry="1" constant="true"/></listOfReactants>
        <listOfProducts><speciesReference species="P_has_p" stoichiometry="1" constant="true"/></listOfProducts>
        <kineticLaw><math xmlns="{MML_NS}"><apply><times/><ci>k</ci><ci>P_has_u</ci></apply></math></kineticLaw>
      </reaction>
    </listOfReactions>
  </model>
</sbml>"""
    # Pad above the 5,000,000-character large flat fast path threshold.
    padded = multi_xml.replace(
        "</model>", "<!-- " + ("X" * 5_000_100) + " -->\n</model>"
    )
    path = tmp_path / "big_multi.xml"
    path.write_text(padded, encoding="utf-8")

    m = bionetgen.from_sbml(path.as_posix())
    res = m.simulate(method="ode", t_end=5.0, n_steps=50, atol=1e-12, rtol=1e-10)
    # Two independent sites phosphorylating at rate k=0.4:
    # P_uu(t) = 100 * exp(-2*k*t) = 100 * exp(-4) = 1.831564
    # P_pp(t) = 100 * (1 - exp(-k*t))^2 = 100 * (1 - exp(-2))^2 = 74.764507
    assert math.isclose(
        float(res.observables["P_uu_amt"][-1]), 100.0 * math.exp(-4.0), rel_tol=1e-5
    )
    assert math.isclose(
        float(res.observables["P_pp_amt"][-1]),
        100.0 * (1.0 - math.exp(-2.0)) ** 2,
        rel_tol=1e-5,
    )


# ---------------------------------------------------------------------------
# A13-02 & A13-05: SBML Multi intraSpeciesReaction reversible, DNF, and commas
# ---------------------------------------------------------------------------


def _tethered_intra_sbml(*, reversible_1to2: bool, comma_in_rate: bool = False) -> str:
    if reversible_1to2:
        reactants = (
            '<speciesReference species="AB_b_bound" stoichiometry="1" constant="true"/>'
        )
        products = (
            '<speciesReference species="A_b_free" stoichiometry="1" constant="true"/>'
            '<speciesReference species="B_b_free" stoichiometry="1" constant="true"/>'
        )
        math_expr = (
            "<apply><minus/>"
            "<apply><times/><ci>k_open</ci><ci>AB_b_bound</ci></apply>"
            "<apply><times/><ci>k_close</ci><ci>A_b_free</ci><ci>B_b_free</ci></apply>"
            "</apply>"
        )
    else:
        reactants = (
            '<speciesReference species="A_b_free" stoichiometry="1" constant="true"/>'
            '<speciesReference species="B_b_free" stoichiometry="1" constant="true"/>'
        )
        products = (
            '<speciesReference species="AB_b_bound" stoichiometry="1" constant="true"/>'
        )
        k_expr = (
            "<apply><min/><ci>k_close</ci><cn>1.0</cn></apply>"
            if comma_in_rate
            else "<ci>k_close</ci>"
        )
        math_expr = (
            "<apply><minus/>"
            f"<apply><times/>{k_expr}<ci>A_b_free</ci><ci>B_b_free</ci></apply>"
            "<apply><times/><ci>k_open</ci><ci>AB_b_bound</ci></apply>"
            "</apply>"
        )
    return f"""<?xml version="1.0" encoding="UTF-8"?>
<sbml xmlns="{CORE_L3V1}" xmlns:multi="{MULTI_NS}" level="3" version="1" multi:required="true">
  <model id="rev_intra_vol">
    <listOfCompartments>
      <compartment id="c1" spatialDimensions="3" size="4.0" constant="true" multi:isType="false"/>
    </listOfCompartments>
    <multi:listOfSpeciesTypes>
      <multi:bindingSiteSpeciesType multi:id="bs_b" multi:name="b"/>
      <multi:bindingSiteSpeciesType multi:id="bs_c" multi:name="c"/>
      <multi:speciesType multi:id="st_A" multi:name="A">
        <multi:listOfSpeciesTypeInstances>
          <multi:speciesTypeInstance multi:id="ab" multi:name="b" multi:speciesType="bs_b"/>
          <multi:speciesTypeInstance multi:id="ac" multi:name="c" multi:speciesType="bs_c"/>
        </multi:listOfSpeciesTypeInstances>
      </multi:speciesType>
      <multi:speciesType multi:id="st_B" multi:name="B">
        <multi:listOfSpeciesTypeInstances>
          <multi:speciesTypeInstance multi:id="bb" multi:name="b" multi:speciesType="bs_b"/>
          <multi:speciesTypeInstance multi:id="bc" multi:name="c" multi:speciesType="bs_c"/>
        </multi:listOfSpeciesTypeInstances>
      </multi:speciesType>
      <multi:speciesType multi:id="st_AB_c" multi:name="AB_c">
        <multi:listOfSpeciesTypeInstances>
          <multi:speciesTypeInstance multi:id="iA" multi:speciesType="st_A"/>
          <multi:speciesTypeInstance multi:id="iB" multi:speciesType="st_B"/>
        </multi:listOfSpeciesTypeInstances>
        <multi:listOfSpeciesTypeComponentIndexes>
          <multi:speciesTypeComponentIndex multi:id="ci_ac" multi:component="ac" multi:identifyingParent="iA"/>
          <multi:speciesTypeComponentIndex multi:id="ci_bc" multi:component="bc" multi:identifyingParent="iB"/>
          <multi:speciesTypeComponentIndex multi:id="ci_ab" multi:component="ab" multi:identifyingParent="iA"/>
          <multi:speciesTypeComponentIndex multi:id="ci_bb" multi:component="bb" multi:identifyingParent="iB"/>
        </multi:listOfSpeciesTypeComponentIndexes>
        <multi:listOfInSpeciesTypeBonds>
          <multi:inSpeciesTypeBond multi:bindingSite1="ci_ac" multi:bindingSite2="ci_bc"/>
        </multi:listOfInSpeciesTypeBonds>
      </multi:speciesType>
      <multi:speciesType multi:id="st_AB_b" multi:name="AB_b">
        <multi:listOfSpeciesTypeInstances>
          <multi:speciesTypeInstance multi:id="iA2" multi:speciesType="st_A"/>
          <multi:speciesTypeInstance multi:id="iB2" multi:speciesType="st_B"/>
        </multi:listOfSpeciesTypeInstances>
        <multi:listOfSpeciesTypeComponentIndexes>
          <multi:speciesTypeComponentIndex multi:id="ci_ab2" multi:component="ab" multi:identifyingParent="iA2"/>
          <multi:speciesTypeComponentIndex multi:id="ci_bb2" multi:component="bb" multi:identifyingParent="iB2"/>
        </multi:listOfSpeciesTypeComponentIndexes>
        <multi:listOfInSpeciesTypeBonds>
          <multi:inSpeciesTypeBond multi:bindingSite1="ci_ab2" multi:bindingSite2="ci_bb2"/>
        </multi:listOfInSpeciesTypeBonds>
      </multi:speciesType>
    </multi:listOfSpeciesTypes>
    <listOfSpecies>
      <species id="AB_tethered" compartment="c1" initialAmount="5" hasOnlySubstanceUnits="true" boundaryCondition="false" constant="false" multi:speciesType="st_AB_c">
        <multi:listOfOutwardBindingSites>
          <multi:outwardBindingSite multi:component="ci_ab" multi:bindingStatus="unbound"/>
          <multi:outwardBindingSite multi:component="ci_bb" multi:bindingStatus="unbound"/>
        </multi:listOfOutwardBindingSites>
      </species>
      <species id="A_b_free" compartment="c1" initialAmount="0" hasOnlySubstanceUnits="true" boundaryCondition="false" constant="false" multi:speciesType="st_A">
        <multi:listOfOutwardBindingSites><multi:outwardBindingSite multi:component="ab" multi:bindingStatus="unbound"/></multi:listOfOutwardBindingSites>
      </species>
      <species id="B_b_free" compartment="c1" initialAmount="0" hasOnlySubstanceUnits="true" boundaryCondition="false" constant="false" multi:speciesType="st_B">
        <multi:listOfOutwardBindingSites><multi:outwardBindingSite multi:component="bb" multi:bindingStatus="unbound"/></multi:listOfOutwardBindingSites>
      </species>
      <species id="AB_b_bound" compartment="c1" initialAmount="0" hasOnlySubstanceUnits="true" boundaryCondition="false" constant="false" multi:speciesType="st_AB_b"/>
    </listOfSpecies>
    <listOfParameters>
      <parameter id="k_open" value="0.2" constant="true"/>
      <parameter id="k_close" value="0.5" constant="true"/>
    </listOfParameters>
    <listOfReactions>
      <multi:intraSpeciesReaction id="r_rev_intra" reversible="true" fast="false">
        <listOfReactants>{reactants}</listOfReactants>
        <listOfProducts>{products}</listOfProducts>
        <kineticLaw><math xmlns="{MML_NS}">{math_expr}</math></kineticLaw>
      </multi:intraSpeciesReaction>
    </listOfReactions>
  </model>
</sbml>"""


def test_a13_02_reversible_intra_species_tethered_bond_breaking_and_volume(
    tmp_path: Path,
) -> None:
    path = tmp_path / "rev_intra_1to2.xml"
    path.write_text(_tethered_intra_sbml(reversible_1to2=True), encoding="utf-8")
    m = bionetgen.from_sbml(path.as_posix())
    res = m.simulate(method="ode", t_end=10.0, n_steps=20, atol=1e-12, rtol=1e-10)
    exp_abt = (5.0 / 3.5) + (5.0 - 5.0 / 3.5) * math.exp(-0.7 * 10.0)
    exp_abb = 5.0 - exp_abt
    assert math.isclose(
        float(res.observables["AB_tethered_amt"][-1]), exp_abt, rel_tol=1e-5
    )
    assert math.isclose(
        float(res.observables["AB_b_bound_amt"][-1]), exp_abb, rel_tol=1e-5
    )


def test_a13_02_dnf_intra_species_volume_scaling(tmp_path: Path) -> None:
    sbml = f"""<?xml version="1.0" encoding="UTF-8"?>
<sbml xmlns="{CORE_L3V1}" xmlns:multi="{MULTI_NS}" level="3" version="1" multi:required="true">
  <model id="dnf_intra_vol">
    <listOfCompartments><compartment id="c1" spatialDimensions="3" size="4.0" constant="true" multi:isType="false"/></listOfCompartments>
    <multi:listOfSpeciesTypes>
      <multi:bindingSiteSpeciesType multi:id="bs_b" multi:name="b"/>
      <multi:bindingSiteSpeciesType multi:id="bs_c" multi:name="c"/>
      <multi:speciesType multi:id="st_A" multi:name="A">
        <multi:listOfSpeciesTypeInstances>
          <multi:speciesTypeInstance multi:id="ab" multi:name="b" multi:speciesType="bs_b"/>
          <multi:speciesTypeInstance multi:id="ac" multi:name="c" multi:speciesType="bs_c"/>
        </multi:listOfSpeciesTypeInstances>
        <multi:listOfSpeciesFeatureTypes>
          <multi:speciesFeatureType multi:id="s" multi:name="s" multi:occur="1">
            <multi:listOfPossibleSpeciesFeatureValues>
              <multi:possibleSpeciesFeatureValue multi:id="s0" multi:name="s0"/>
              <multi:possibleSpeciesFeatureValue multi:id="s1" multi:name="s1"/>
              <multi:possibleSpeciesFeatureValue multi:id="s2" multi:name="s2"/>
            </multi:listOfPossibleSpeciesFeatureValues>
          </multi:speciesFeatureType>
        </multi:listOfSpeciesFeatureTypes>
      </multi:speciesType>
      <multi:speciesType multi:id="st_B" multi:name="B">
        <multi:listOfSpeciesTypeInstances>
          <multi:speciesTypeInstance multi:id="bb" multi:name="b" multi:speciesType="bs_b"/>
          <multi:speciesTypeInstance multi:id="bc" multi:name="c" multi:speciesType="bs_c"/>
        </multi:listOfSpeciesTypeInstances>
      </multi:speciesType>
      <multi:speciesType multi:id="st_AB_c" multi:name="AB_c">
        <multi:listOfSpeciesTypeInstances>
          <multi:speciesTypeInstance multi:id="iA" multi:speciesType="st_A"/>
          <multi:speciesTypeInstance multi:id="iB" multi:speciesType="st_B"/>
        </multi:listOfSpeciesTypeInstances>
        <multi:listOfSpeciesTypeComponentIndexes>
          <multi:speciesTypeComponentIndex multi:id="ci_ac" multi:component="ac" multi:identifyingParent="iA"/>
          <multi:speciesTypeComponentIndex multi:id="ci_bc" multi:component="bc" multi:identifyingParent="iB"/>
          <multi:speciesTypeComponentIndex multi:id="ci_ab" multi:component="ab" multi:identifyingParent="iA"/>
          <multi:speciesTypeComponentIndex multi:id="ci_bb" multi:component="bb" multi:identifyingParent="iB"/>
        </multi:listOfSpeciesTypeComponentIndexes>
        <multi:listOfInSpeciesTypeBonds>
          <multi:inSpeciesTypeBond multi:bindingSite1="ci_ac" multi:bindingSite2="ci_bc"/>
        </multi:listOfInSpeciesTypeBonds>
      </multi:speciesType>
      <multi:speciesType multi:id="st_AB_b" multi:name="AB_b">
        <multi:listOfSpeciesTypeInstances>
          <multi:speciesTypeInstance multi:id="iA2" multi:speciesType="st_A"/>
          <multi:speciesTypeInstance multi:id="iB2" multi:speciesType="st_B"/>
        </multi:listOfSpeciesTypeInstances>
        <multi:listOfSpeciesTypeComponentIndexes>
          <multi:speciesTypeComponentIndex multi:id="ci_ab2" multi:component="ab" multi:identifyingParent="iA2"/>
          <multi:speciesTypeComponentIndex multi:id="ci_bb2" multi:component="bb" multi:identifyingParent="iB2"/>
          <multi:speciesTypeComponentIndex multi:id="ci_ac2" multi:component="ac" multi:identifyingParent="iA2"/>
          <multi:speciesTypeComponentIndex multi:id="ci_bc2" multi:component="bc" multi:identifyingParent="iB2"/>
        </multi:listOfSpeciesTypeComponentIndexes>
        <multi:listOfInSpeciesTypeBonds>
          <multi:inSpeciesTypeBond multi:bindingSite1="ci_ab2" multi:bindingSite2="ci_bb2"/>
        </multi:listOfInSpeciesTypeBonds>
      </multi:speciesType>
    </multi:listOfSpeciesTypes>
    <listOfSpecies>
      <species id="AB_teth_s1" compartment="c1" initialAmount="5" hasOnlySubstanceUnits="true" boundaryCondition="false" constant="false" multi:speciesType="st_AB_c">
        <multi:listOfOutwardBindingSites>
          <multi:outwardBindingSite multi:component="ci_ab" multi:bindingStatus="unbound"/>
          <multi:outwardBindingSite multi:component="ci_bb" multi:bindingStatus="unbound"/>
        </multi:listOfOutwardBindingSites>
        <multi:listOfSpeciesFeatures>
          <multi:speciesFeature multi:speciesFeatureType="s" multi:component="iA" multi:occur="1"><multi:listOfSpeciesFeatureValues><multi:speciesFeatureValue multi:value="s1"/></multi:listOfSpeciesFeatureValues></multi:speciesFeature>
        </multi:listOfSpeciesFeatures>
      </species>
      <species id="A_or_free" compartment="c1" initialAmount="0" hasOnlySubstanceUnits="true" boundaryCondition="false" constant="false" multi:speciesType="st_A">
        <multi:listOfOutwardBindingSites><multi:outwardBindingSite multi:component="ab" multi:bindingStatus="unbound"/><multi:outwardBindingSite multi:component="ac" multi:bindingStatus="bound"/></multi:listOfOutwardBindingSites>
        <multi:listOfSpeciesFeatures>
          <multi:subListOfSpeciesFeatures multi:relation="or">
            <multi:speciesFeature multi:speciesFeatureType="s" multi:occur="1"><multi:listOfSpeciesFeatureValues><multi:speciesFeatureValue multi:value="s1"/></multi:listOfSpeciesFeatureValues></multi:speciesFeature>
            <multi:speciesFeature multi:speciesFeatureType="s" multi:occur="1"><multi:listOfSpeciesFeatureValues><multi:speciesFeatureValue multi:value="s2"/></multi:listOfSpeciesFeatureValues></multi:speciesFeature>
          </multi:subListOfSpeciesFeatures>
        </multi:listOfSpeciesFeatures>
      </species>
      <species id="B_free" compartment="c1" initialAmount="0" hasOnlySubstanceUnits="true" boundaryCondition="false" constant="false" multi:speciesType="st_B">
        <multi:listOfOutwardBindingSites><multi:outwardBindingSite multi:component="bb" multi:bindingStatus="unbound"/><multi:outwardBindingSite multi:component="bc" multi:bindingStatus="bound"/></multi:listOfOutwardBindingSites>
      </species>
      <species id="AB_closed" compartment="c1" initialAmount="0" hasOnlySubstanceUnits="true" boundaryCondition="false" constant="false" multi:speciesType="st_AB_b">
        <multi:listOfOutwardBindingSites>
          <multi:outwardBindingSite multi:component="ci_ac2" multi:bindingStatus="bound"/>
          <multi:outwardBindingSite multi:component="ci_bc2" multi:bindingStatus="bound"/>
        </multi:listOfOutwardBindingSites>
        <multi:listOfSpeciesFeatures>
          <multi:speciesFeature multi:speciesFeatureType="s" multi:component="iA2" multi:occur="1"><multi:listOfSpeciesFeatureValues><multi:speciesFeatureValue multi:value="s0"/></multi:listOfSpeciesFeatureValues></multi:speciesFeature>
        </multi:listOfSpeciesFeatures>
      </species>
    </listOfSpecies>
    <listOfParameters><parameter id="k" value="0.5" constant="true"/></listOfParameters>
    <listOfReactions>
      <multi:intraSpeciesReaction id="r_intra_or" reversible="false" fast="false">
        <listOfReactants>
          <speciesReference species="A_or_free" stoichiometry="1" constant="true"/>
          <speciesReference species="B_free" stoichiometry="1" constant="true"/>
        </listOfReactants>
        <listOfProducts><speciesReference species="AB_closed" stoichiometry="1" constant="true"/></listOfProducts>
        <kineticLaw><math xmlns="{MML_NS}"><apply><times/><ci>k</ci><ci>A_or_free</ci><ci>B_free</ci></apply></math></kineticLaw>
      </multi:intraSpeciesReaction>
    </listOfReactions>
  </model>
</sbml>"""
    path = tmp_path / "dnf_intra.xml"
    path.write_text(sbml, encoding="utf-8")
    m = bionetgen.from_sbml(path.as_posix())
    res = m.simulate(method="ode", t_end=2.0, n_steps=20, atol=1e-12, rtol=1e-10)
    assert math.isclose(
        float(res.observables["AB_teth_s1_amt"][-1]), 5.0 * math.exp(-1.0), rel_tol=1e-5
    )


def test_a13_05_reversible_intra_species_comma_in_rate_law(tmp_path: Path) -> None:
    path = tmp_path / "rev_intra_comma.xml"
    path.write_text(
        _tethered_intra_sbml(reversible_1to2=False, comma_in_rate=True),
        encoding="utf-8",
    )
    m = bionetgen.from_sbml(path.as_posix())
    res = m.simulate(method="ode", t_end=10.0, n_steps=20, atol=1e-12, rtol=1e-10)
    exp_abt = (5.0 / 3.5) + (5.0 - 5.0 / 3.5) * math.exp(-0.7 * 10.0)
    assert math.isclose(
        float(res.observables["AB_tethered_amt"][-1]), exp_abt, rel_tol=1e-5
    )


# ---------------------------------------------------------------------------
# A13-03: speciesTypeComponentMapInProduct state-swap in symmetric dimer
# ---------------------------------------------------------------------------


def test_a13_03_component_map_symmetric_dimer_state_swap(tmp_path: Path) -> None:
    sbml = f"""<?xml version="1.0" encoding="UTF-8"?>
<sbml xmlns="{CORE_L3V1}" xmlns:multi="{MULTI_NS}" level="3" version="1" multi:required="true">
  <model id="multi_cmap">
    <listOfCompartments><compartment id="c1" spatialDimensions="3" size="1" constant="true" multi:isType="false"/></listOfCompartments>
    <multi:listOfSpeciesTypes>
      <multi:bindingSiteSpeciesType multi:id="bs_b" multi:name="b"/>
      <multi:speciesType multi:id="st_A" multi:name="A">
        <multi:listOfSpeciesTypeInstances>
          <multi:speciesTypeInstance multi:id="b" multi:name="b" multi:speciesType="bs_b"/>
        </multi:listOfSpeciesTypeInstances>
        <multi:listOfSpeciesFeatureTypes>
          <multi:speciesFeatureType multi:id="s" multi:name="s" multi:occur="1">
            <multi:listOfPossibleSpeciesFeatureValues>
              <multi:possibleSpeciesFeatureValue multi:id="u" multi:name="u"/>
              <multi:possibleSpeciesFeatureValue multi:id="p" multi:name="p"/>
            </multi:listOfPossibleSpeciesFeatureValues>
          </multi:speciesFeatureType>
          <multi:speciesFeatureType multi:id="tag" multi:name="tag" multi:occur="1">
            <multi:listOfPossibleSpeciesFeatureValues>
              <multi:possibleSpeciesFeatureValue multi:id="t0" multi:name="t0"/>
              <multi:possibleSpeciesFeatureValue multi:id="t1" multi:name="t1"/>
            </multi:listOfPossibleSpeciesFeatureValues>
          </multi:speciesFeatureType>
        </multi:listOfSpeciesFeatureTypes>
      </multi:speciesType>
      <multi:speciesType multi:id="st_AA" multi:name="AA">
        <multi:listOfSpeciesTypeInstances>
          <multi:speciesTypeInstance multi:id="a1" multi:speciesType="st_A"/>
          <multi:speciesTypeInstance multi:id="a2" multi:speciesType="st_A"/>
        </multi:listOfSpeciesTypeInstances>
        <multi:listOfSpeciesTypeComponentIndexes>
          <multi:speciesTypeComponentIndex multi:id="a1_b" multi:component="b" multi:identifyingParent="a1"/>
          <multi:speciesTypeComponentIndex multi:id="a2_b" multi:component="b" multi:identifyingParent="a2"/>
        </multi:listOfSpeciesTypeComponentIndexes>
        <multi:listOfInSpeciesTypeBonds>
          <multi:inSpeciesTypeBond multi:bindingSite1="a1_b" multi:bindingSite2="a2_b"/>
        </multi:listOfInSpeciesTypeBonds>
      </multi:speciesType>
    </multi:listOfSpeciesTypes>
    <listOfSpecies>
      <species id="D_seed" compartment="c1" initialAmount="10" hasOnlySubstanceUnits="true" boundaryCondition="false" constant="false" multi:speciesType="st_AA">
        <multi:listOfSpeciesFeatures>
          <multi:speciesFeature multi:speciesFeatureType="s" multi:component="a1" multi:occur="1"><multi:listOfSpeciesFeatureValues><multi:speciesFeatureValue multi:value="u"/></multi:listOfSpeciesFeatureValues></multi:speciesFeature>
          <multi:speciesFeature multi:speciesFeatureType="tag" multi:component="a1" multi:occur="1"><multi:listOfSpeciesFeatureValues><multi:speciesFeatureValue multi:value="t0"/></multi:listOfSpeciesFeatureValues></multi:speciesFeature>
          <multi:speciesFeature multi:speciesFeatureType="s" multi:component="a2" multi:occur="1"><multi:listOfSpeciesFeatureValues><multi:speciesFeatureValue multi:value="p"/></multi:listOfSpeciesFeatureValues></multi:speciesFeature>
          <multi:speciesFeature multi:speciesFeatureType="tag" multi:component="a2" multi:occur="1"><multi:listOfSpeciesFeatureValues><multi:speciesFeatureValue multi:value="t1"/></multi:listOfSpeciesFeatureValues></multi:speciesFeature>
        </multi:listOfSpeciesFeatures>
      </species>
      <species id="D_up" compartment="c1" initialAmount="0" hasOnlySubstanceUnits="true" boundaryCondition="false" constant="false" multi:speciesType="st_AA">
        <multi:listOfSpeciesFeatures>
          <multi:speciesFeature multi:speciesFeatureType="s" multi:component="a1" multi:occur="1"><multi:listOfSpeciesFeatureValues><multi:speciesFeatureValue multi:value="u"/></multi:listOfSpeciesFeatureValues></multi:speciesFeature>
          <multi:speciesFeature multi:speciesFeatureType="s" multi:component="a2" multi:occur="1"><multi:listOfSpeciesFeatureValues><multi:speciesFeatureValue multi:value="p"/></multi:listOfSpeciesFeatureValues></multi:speciesFeature>
        </multi:listOfSpeciesFeatures>
      </species>
      <species id="D_pu" compartment="c1" initialAmount="0" hasOnlySubstanceUnits="true" boundaryCondition="false" constant="false" multi:speciesType="st_AA">
        <multi:listOfSpeciesFeatures>
          <multi:speciesFeature multi:speciesFeatureType="s" multi:component="a1" multi:occur="1"><multi:listOfSpeciesFeatureValues><multi:speciesFeatureValue multi:value="p"/></multi:listOfSpeciesFeatureValues></multi:speciesFeature>
          <multi:speciesFeature multi:speciesFeatureType="s" multi:component="a2" multi:occur="1"><multi:listOfSpeciesFeatureValues><multi:speciesFeatureValue multi:value="u"/></multi:listOfSpeciesFeatureValues></multi:speciesFeature>
        </multi:listOfSpeciesFeatures>
      </species>
      <species id="D_flipped" compartment="c1" initialAmount="0" hasOnlySubstanceUnits="true" boundaryCondition="false" constant="false" multi:speciesType="st_AA">
        <multi:listOfSpeciesFeatures>
          <multi:speciesFeature multi:speciesFeatureType="s" multi:component="a1" multi:occur="1"><multi:listOfSpeciesFeatureValues><multi:speciesFeatureValue multi:value="p"/></multi:listOfSpeciesFeatureValues></multi:speciesFeature>
          <multi:speciesFeature multi:speciesFeatureType="tag" multi:component="a1" multi:occur="1"><multi:listOfSpeciesFeatureValues><multi:speciesFeatureValue multi:value="t0"/></multi:listOfSpeciesFeatureValues></multi:speciesFeature>
          <multi:speciesFeature multi:speciesFeatureType="s" multi:component="a2" multi:occur="1"><multi:listOfSpeciesFeatureValues><multi:speciesFeatureValue multi:value="u"/></multi:listOfSpeciesFeatureValues></multi:speciesFeature>
          <multi:speciesFeature multi:speciesFeatureType="tag" multi:component="a2" multi:occur="1"><multi:listOfSpeciesFeatureValues><multi:speciesFeatureValue multi:value="t1"/></multi:listOfSpeciesFeatureValues></multi:speciesFeature>
        </multi:listOfSpeciesFeatures>
      </species>
    </listOfSpecies>
    <listOfReactions>
      <reaction id="r_flip" reversible="false" fast="false">
        <listOfReactants>
          <speciesReference id="sr1" species="D_up" stoichiometry="1" constant="true"/>
        </listOfReactants>
        <listOfProducts>
          <speciesReference id="sp1" species="D_pu" stoichiometry="1" constant="true">
            <multi:listOfSpeciesTypeComponentMapsInProduct>
              <multi:speciesTypeComponentMapInProduct multi:reactant="sr1" multi:reactantComponent="a1" multi:productComponent="a1"/>
              <multi:speciesTypeComponentMapInProduct multi:reactant="sr1" multi:reactantComponent="a2" multi:productComponent="a2"/>
            </multi:listOfSpeciesTypeComponentMapsInProduct>
          </speciesReference>
        </listOfProducts>
        <kineticLaw><math xmlns="{MML_NS}"><apply><times/><cn>0.5</cn><ci>D_up</ci></apply></math></kineticLaw>
      </reaction>
    </listOfReactions>
  </model>
</sbml>"""
    path = tmp_path / "cmap_swap.xml"
    path.write_text(sbml, encoding="utf-8")
    m = bionetgen.from_sbml(path.as_posix())
    res = m.simulate(method="ode", t_end=3.0, n_steps=30, atol=1e-12, rtol=1e-10)
    assert math.isclose(
        float(res.observables["D_seed_amt"][-1]),
        5.0 + 5.0 * math.exp(-3.0),
        rel_tol=1e-5,
    )
    assert math.isclose(
        float(res.observables["D_flipped_amt"][-1]),
        5.0 - 5.0 * math.exp(-3.0),
        rel_tol=1e-5,
    )


def test_a13_03_component_map_swap_with_unspecified_binding_site_fails_closed(
    tmp_path: Path,
) -> None:
    sbml = f"""<?xml version="1.0" encoding="UTF-8"?>
<sbml xmlns="{CORE_L3V1}" xmlns:multi="{MULTI_NS}" level="3" version="1" multi:required="true">
  <model id="multi_cmap_unbind">
    <listOfCompartments><compartment id="c1" spatialDimensions="3" size="1" constant="true" multi:isType="false"/></listOfCompartments>
    <multi:listOfSpeciesTypes>
      <multi:bindingSiteSpeciesType multi:id="bs_b" multi:name="b"/>
      <multi:bindingSiteSpeciesType multi:id="bs_c" multi:name="c"/>
      <multi:speciesType multi:id="st_A" multi:name="A">
        <multi:listOfSpeciesTypeInstances>
          <multi:speciesTypeInstance multi:id="b" multi:name="b" multi:speciesType="bs_b"/>
          <multi:speciesTypeInstance multi:id="c" multi:name="c" multi:speciesType="bs_c"/>
        </multi:listOfSpeciesTypeInstances>
        <multi:listOfSpeciesFeatureTypes>
          <multi:speciesFeatureType multi:id="s" multi:name="s" multi:occur="1">
            <multi:listOfPossibleSpeciesFeatureValues>
              <multi:possibleSpeciesFeatureValue multi:id="u" multi:name="u"/>
              <multi:possibleSpeciesFeatureValue multi:id="p" multi:name="p"/>
            </multi:listOfPossibleSpeciesFeatureValues>
          </multi:speciesFeatureType>
        </multi:listOfSpeciesFeatureTypes>
      </multi:speciesType>
      <multi:speciesType multi:id="st_AA" multi:name="AA">
        <multi:listOfSpeciesTypeInstances>
          <multi:speciesTypeInstance multi:id="a1" multi:speciesType="st_A"/>
          <multi:speciesTypeInstance multi:id="a2" multi:speciesType="st_A"/>
        </multi:listOfSpeciesTypeInstances>
        <multi:listOfSpeciesTypeComponentIndexes>
          <multi:speciesTypeComponentIndex multi:id="a1_b" multi:component="b" multi:identifyingParent="a1"/>
          <multi:speciesTypeComponentIndex multi:id="a2_b" multi:component="b" multi:identifyingParent="a2"/>
        </multi:listOfSpeciesTypeComponentIndexes>
        <multi:listOfInSpeciesTypeBonds>
          <multi:inSpeciesTypeBond multi:bindingSite1="a1_b" multi:bindingSite2="a2_b"/>
        </multi:listOfInSpeciesTypeBonds>
      </multi:speciesType>
    </multi:listOfSpeciesTypes>
    <listOfSpecies>
      <species id="D_up" compartment="c1" initialAmount="0" hasOnlySubstanceUnits="true" boundaryCondition="false" constant="false" multi:speciesType="st_AA">
        <multi:listOfSpeciesFeatures>
          <multi:speciesFeature multi:speciesFeatureType="s" multi:component="a1" multi:occur="1"><multi:listOfSpeciesFeatureValues><multi:speciesFeatureValue multi:value="u"/></multi:listOfSpeciesFeatureValues></multi:speciesFeature>
          <multi:speciesFeature multi:speciesFeatureType="s" multi:component="a2" multi:occur="1"><multi:listOfSpeciesFeatureValues><multi:speciesFeatureValue multi:value="p"/></multi:listOfSpeciesFeatureValues></multi:speciesFeature>
        </multi:listOfSpeciesFeatures>
      </species>
      <species id="D_pu" compartment="c1" initialAmount="0" hasOnlySubstanceUnits="true" boundaryCondition="false" constant="false" multi:speciesType="st_AA">
        <multi:listOfSpeciesFeatures>
          <multi:speciesFeature multi:speciesFeatureType="s" multi:component="a1" multi:occur="1"><multi:listOfSpeciesFeatureValues><multi:speciesFeatureValue multi:value="p"/></multi:listOfSpeciesFeatureValues></multi:speciesFeature>
          <multi:speciesFeature multi:speciesFeatureType="s" multi:component="a2" multi:occur="1"><multi:listOfSpeciesFeatureValues><multi:speciesFeatureValue multi:value="u"/></multi:listOfSpeciesFeatureValues></multi:speciesFeature>
        </multi:listOfSpeciesFeatures>
      </species>
    </listOfSpecies>
    <listOfReactions>
      <reaction id="r_flip" reversible="false" fast="false">
        <listOfReactants><speciesReference id="sr1" species="D_up" stoichiometry="1" constant="true"/></listOfReactants>
        <listOfProducts>
          <speciesReference id="sp1" species="D_pu" stoichiometry="1" constant="true">
            <multi:listOfSpeciesTypeComponentMapsInProduct>
              <multi:speciesTypeComponentMapInProduct multi:reactant="sr1" multi:reactantComponent="a1" multi:productComponent="a1"/>
              <multi:speciesTypeComponentMapInProduct multi:reactant="sr1" multi:reactantComponent="a2" multi:productComponent="a2"/>
            </multi:listOfSpeciesTypeComponentMapsInProduct>
          </speciesReference>
        </listOfProducts>
        <kineticLaw><math xmlns="{MML_NS}"><apply><times/><cn>0.5</cn><ci>D_up</ci></apply></math></kineticLaw>
      </reaction>
    </listOfReactions>
  </model>
</sbml>"""
    path = tmp_path / "cmap_swap_failclosed.xml"
    path.write_text(sbml, encoding="utf-8")
    with pytest.raises(bionetgen.BioNetGenError):
        bionetgen.from_sbml(path.as_posix())


# ---------------------------------------------------------------------------
# A13-07: External SBML comp <comp:deletion> with comp:id attribute
# ---------------------------------------------------------------------------


def test_a13_07_external_comp_deletion_with_comp_id_flattens(tmp_path: Path) -> None:
    sub_xml = f"""<?xml version="1.0" encoding="UTF-8"?>
<sbml xmlns="{CORE_L3V1}" level="3" version="1">
  <model id="sub_m">
    <listOfCompartments><compartment id="c1" spatialDimensions="3" size="1" constant="true"/></listOfCompartments>
    <listOfSpecies>
      <species id="A" compartment="c1" initialAmount="10" hasOnlySubstanceUnits="true" boundaryCondition="false" constant="false"/>
      <species id="B" compartment="c1" initialAmount="0" hasOnlySubstanceUnits="true" boundaryCondition="false" constant="false"/>
    </listOfSpecies>
    <listOfReactions>
      <reaction id="r1" reversible="false">
        <listOfReactants><speciesReference species="A" stoichiometry="1" constant="true"/></listOfReactants>
        <listOfProducts><speciesReference species="B" stoichiometry="1" constant="true"/></listOfProducts>
        <kineticLaw><math xmlns="{MML_NS}"><apply><times/><cn>0.3</cn><ci>A</ci></apply></math></kineticLaw>
      </reaction>
      <reaction id="r2" reversible="false">
        <listOfReactants><speciesReference species="A" stoichiometry="1" constant="true"/></listOfReactants>
        <listOfProducts><speciesReference species="B" stoichiometry="1" constant="true"/></listOfProducts>
        <kineticLaw><math xmlns="{MML_NS}"><apply><times/><cn>0.7</cn><ci>A</ci></apply></math></kineticLaw>
      </reaction>
    </listOfReactions>
  </model>
</sbml>"""
    main_xml = f"""<?xml version="1.0" encoding="UTF-8"?>
<sbml xmlns="{CORE_L3V1}" xmlns:comp="{COMP_NS}" level="3" version="1" comp:required="true">
  <model id="main_m">
    <comp:listOfSubmodels>
      <comp:submodel comp:id="sub1" comp:modelRef="ext_def">
        <comp:listOfDeletions>
          <comp:deletion comp:id="del_r2" comp:name="delete r2" comp:idRef="r2"/>
        </comp:listOfDeletions>
      </comp:submodel>
    </comp:listOfSubmodels>
  </model>
  <comp:listOfExternalModelDefinitions>
    <comp:externalModelDefinition comp:id="ext_def" comp:source="ext_del_sub.xml" comp:modelRef="sub_m"/>
  </comp:listOfExternalModelDefinitions>
</sbml>"""
    (tmp_path / "ext_del_sub.xml").write_text(sub_xml, encoding="utf-8")
    main_path = tmp_path / "ext_del_main.xml"
    main_path.write_text(main_xml, encoding="utf-8")

    m = bionetgen.from_sbml(main_path.as_posix())
    res = m.simulate(method="ode", t_end=2.0, n_steps=20)
    # Only r1 (rate 0.3) remains after r2 is deleted
    assert math.isclose(
        float(res.observables["sub1__A_amt"][-1]), 10.0 * math.exp(-0.6), rel_tol=1e-4
    )


# ---------------------------------------------------------------------------
# A13-08: _is_strict_time_trigger handles commas inside piecewise/min/max
# ---------------------------------------------------------------------------


def test_a13_08_strict_time_trigger_with_piecewise_shifts_scheduled_action(
    tmp_path: Path,
) -> None:
    sbml = f"""<?xml version="1.0" encoding="UTF-8"?>
<sbml xmlns="{CORE_L3V2}" level="3" version="2">
  <model id="strict_pw">
    <listOfCompartments><compartment id="c1" spatialDimensions="3" size="1" constant="true"/></listOfCompartments>
    <listOfSpecies>
      <species id="A" compartment="c1" initialAmount="1" hasOnlySubstanceUnits="true" boundaryCondition="false" constant="false"/>
    </listOfSpecies>
    <listOfEvents>
      <event id="e1" useValuesFromTriggerTime="true">
        <trigger initialValue="true" persistent="true">
          <math xmlns="{MML_NS}">
            <apply><gt/>
              <csymbol encoding="text" definitionURL="http://www.sbml.org/sbml/symbols/time">time</csymbol>
              <piecewise>
                <piece><cn>2</cn><apply><gt/><cn>1</cn><cn>0</cn></apply></piece>
                <otherwise><cn>3</cn></otherwise>
              </piecewise>
            </apply>
          </math>
        </trigger>
        <listOfEventAssignments>
          <eventAssignment variable="A"><math xmlns="{MML_NS}"><cn>10</cn></math></eventAssignment>
        </listOfEventAssignments>
      </event>
    </listOfEvents>
  </model>
</sbml>"""
    path = tmp_path / "strict_pw.xml"
    path.write_text(sbml, encoding="utf-8")
    bngl = bionetgen.sbml_to_bngl(path.as_posix(), t_end=4, n_steps=4)
    assert "2.000000002" in bngl


# ---------------------------------------------------------------------------
# A13-09: Cascading parameter events in sbml_to_bngl() & min/max in events
# ---------------------------------------------------------------------------


def test_a13_09_cascading_parameter_events_in_default_sbml_to_bngl(
    tmp_path: Path,
) -> None:
    sbml = f"""<?xml version="1.0" encoding="UTF-8"?>
<sbml xmlns="{CORE_L3V1}" level="3" version="1">
  <model id="ev_cascade">
    <listOfCompartments><compartment id="c1" spatialDimensions="3" size="1" constant="true"/></listOfCompartments>
    <listOfSpecies>
      <species id="A" compartment="c1" initialAmount="1" hasOnlySubstanceUnits="true" boundaryCondition="false" constant="false"/>
      <species id="B" compartment="c1" initialAmount="0" hasOnlySubstanceUnits="true" boundaryCondition="false" constant="false"/>
    </listOfSpecies>
    <listOfParameters><parameter id="flag" value="0" constant="false"/></listOfParameters>
    <listOfEvents>
      <event id="e1" useValuesFromTriggerTime="true">
        <trigger initialValue="true" persistent="true">
          <math xmlns="{MML_NS}"><apply><geq/><csymbol encoding="text" definitionURL="http://www.sbml.org/sbml/symbols/time">time</csymbol><cn>1.0</cn></apply></math>
        </trigger>
        <listOfEventAssignments>
          <eventAssignment variable="A"><math xmlns="{MML_NS}"><cn>7</cn></math></eventAssignment>
          <eventAssignment variable="flag"><math xmlns="{MML_NS}"><cn>1</cn></math></eventAssignment>
        </listOfEventAssignments>
      </event>
      <event id="e2" useValuesFromTriggerTime="true">
        <trigger initialValue="true" persistent="true">
          <math xmlns="{MML_NS}"><apply><geq/><ci>flag</ci><cn>0.5</cn></apply></math>
        </trigger>
        <listOfEventAssignments>
          <eventAssignment variable="B"><math xmlns="{MML_NS}"><apply><times/><cn>2</cn><ci>A</ci></apply></math></eventAssignment>
        </listOfEventAssignments>
      </event>
    </listOfEvents>
  </model>
</sbml>"""
    path = tmp_path / "ev_cascade.xml"
    path.write_text(sbml, encoding="utf-8")
    bngl = bionetgen.sbml_to_bngl(path.as_posix())
    assert "begin bng3_events version 1" in bngl
    bngl_path = tmp_path / "ev_cascade.bngl"
    bngl_path.write_text(bngl, encoding="utf-8")
    res = bionetgen.run(bngl_path.as_posix(), "ode", 2.0, 20)
    assert math.isclose(float(res.observables["A"][-1]), 7.0, rel_tol=1e-4)
    assert math.isclose(float(res.observables["B"][-1]), 14.0, rel_tol=1e-4)


def test_a13_09_min_max_in_event_assignment_and_trigger(tmp_path: Path) -> None:
    sbml_assign = f"""<?xml version="1.0" encoding="UTF-8"?>
<sbml xmlns="{CORE_L3V2}" level="3" version="2">
  <model id="ev_min_max">
    <listOfCompartments><compartment id="c1" spatialDimensions="3" size="1" constant="true"/></listOfCompartments>
    <listOfSpecies>
      <species id="A" compartment="c1" initialAmount="1" hasOnlySubstanceUnits="true" boundaryCondition="false" constant="false"/>
      <species id="B" compartment="c1" initialAmount="5" hasOnlySubstanceUnits="true" boundaryCondition="false" constant="false"/>
      <species id="C" compartment="c1" initialAmount="2" hasOnlySubstanceUnits="true" boundaryCondition="false" constant="false"/>
    </listOfSpecies>
    <listOfEvents>
      <event id="e1" useValuesFromTriggerTime="true">
        <trigger initialValue="true" persistent="true">
          <math xmlns="{MML_NS}"><apply><geq/><csymbol encoding="text" definitionURL="http://www.sbml.org/sbml/symbols/time">time</csymbol><cn>1.0</cn></apply></math>
        </trigger>
        <listOfEventAssignments>
          <eventAssignment variable="A">
            <math xmlns="{MML_NS}"><apply><min/><ci>B</ci><cn>3.0</cn></apply></math>
          </eventAssignment>
          <eventAssignment variable="C">
            <math xmlns="{MML_NS}"><apply><max/><ci>A</ci><cn>4.0</cn><ci>B</ci></apply></math>
          </eventAssignment>
        </listOfEventAssignments>
      </event>
    </listOfEvents>
  </model>
</sbml>"""
    p1 = tmp_path / "ev_min_max_assign.xml"
    p1.write_text(sbml_assign, encoding="utf-8")
    m1 = bionetgen.from_sbml(p1.as_posix())
    r1 = m1.simulate(method="ode", t_end=2.0, n_steps=20)
    assert math.isclose(float(r1.observables["A"][-1]), 3.0, rel_tol=1e-4)
    assert math.isclose(float(r1.observables["C"][-1]), 5.0, rel_tol=1e-4)

    sbml_trig = f"""<?xml version="1.0" encoding="UTF-8"?>
<sbml xmlns="{CORE_L3V2}" level="3" version="2">
  <model id="strict_time_min">
    <listOfCompartments><compartment id="c1" spatialDimensions="3" size="1" constant="true"/></listOfCompartments>
    <listOfSpecies>
      <species id="A" compartment="c1" initialAmount="1" hasOnlySubstanceUnits="true" boundaryCondition="false" constant="false"/>
    </listOfSpecies>
    <listOfEvents>
      <event id="e1" useValuesFromTriggerTime="true">
        <trigger initialValue="true" persistent="true">
          <math xmlns="{MML_NS}">
            <apply><gt/><csymbol encoding="text" definitionURL="http://www.sbml.org/sbml/symbols/time">time</csymbol><apply><min/><cn>2</cn><cn>3</cn></apply></apply>
          </math>
        </trigger>
        <listOfEventAssignments>
          <eventAssignment variable="A"><math xmlns="{MML_NS}"><cn>10</cn></math></eventAssignment>
        </listOfEventAssignments>
      </event>
    </listOfEvents>
  </model>
</sbml>"""
    p2 = tmp_path / "ev_min_trigger.xml"
    p2.write_text(sbml_trig, encoding="utf-8")
    bngl2 = bionetgen.sbml_to_bngl(p2.as_posix(), t_end=4, n_steps=4)
    assert "2.000000002" in bngl2
    m2 = bionetgen.from_sbml(p2.as_posix())
    r2 = m2.simulate(method="ode", t_end=4.0, n_steps=4)
    assert math.isclose(float(r2.observables["A"][1]), 1.0, rel_tol=1e-4)
    assert math.isclose(float(r2.observables["A"][-1]), 10.0, rel_tol=1e-4)

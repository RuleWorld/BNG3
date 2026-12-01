"""Regression tests for Round-3 ATOM-PARSE audit fixes (ATOM-PARSE-NEW-2..7)."""

from __future__ import annotations

import math
from pathlib import Path

import pytest

import bionetgen
from bionetgen.atomizer.modern import (
    Action,
    Rule,
    analyze_rate_law,
    collapse_redundant_rules,
    find_redundant_rules,
    parse_multi_package,
)
from bionetgen.atomizer.modern.arrays import ArraysFlatteningError, flatten_arrays_sbml
from bionetgen.atomizer.modern.structures import read_from_string

roadrunner = pytest.importorskip("roadrunner")


def _write(tmp_path: Path, name: str, xml: str) -> Path:
    path = tmp_path / name
    path.write_text(xml, encoding="utf-8")
    return path


# ---------------------------------------------------------------------------
# ATOM-PARSE-NEW-2: apply_unit_scaling with __SBML_MULTI_*__ MathML tokens
# ---------------------------------------------------------------------------


def test_multi_sum_representation_with_non_si_substance_units(tmp_path: Path) -> None:
    """multi:representationType='sum' must invert substance scaling under units.py."""
    sbml = """<?xml version="1.0" encoding="UTF-8"?>
<sbml xmlns="http://www.sbml.org/sbml/level3/version1/core"
      xmlns:multi="http://www.sbml.org/sbml/level3/version1/multi/version1"
      level="3" version="1" multi:required="true">
  <model id="m_multi_sum" substanceUnits="mmole" volumeUnits="litre"
         timeUnits="second" extentUnits="mmole">
    <listOfUnitDefinitions>
      <unitDefinition id="mmole">
        <listOfUnits><unit kind="mole" exponent="1" scale="-3" multiplier="1"/></listOfUnits>
      </unitDefinition>
      <unitDefinition id="per_s">
        <listOfUnits><unit kind="second" exponent="-1" scale="0" multiplier="1"/></listOfUnits>
      </unitDefinition>
    </listOfUnitDefinitions>
    <listOfCompartments>
      <compartment id="c" spatialDimensions="3" size="1" constant="true" multi:isType="false"/>
    </listOfCompartments>
    <multi:listOfSpeciesTypes>
      <multi:speciesType multi:id="stA" multi:compartment="c">
        <multi:listOfSpeciesFeatureTypes>
          <multi:speciesFeatureType multi:id="state" multi:occur="1">
            <multi:listOfPossibleSpeciesFeatureValues>
              <multi:possibleSpeciesFeatureValue multi:id="v_u"/>
              <multi:possibleSpeciesFeatureValue multi:id="v_p"/>
            </multi:listOfPossibleSpeciesFeatureValues>
          </multi:speciesFeatureType>
        </multi:listOfSpeciesFeatureTypes>
      </multi:speciesType>
    </multi:listOfSpeciesTypes>
    <listOfSpecies>
      <species id="Au" compartment="c" initialAmount="10" hasOnlySubstanceUnits="true"
               boundaryCondition="false" constant="false" multi:speciesType="stA">
        <multi:listOfSpeciesFeatures>
          <multi:speciesFeature multi:speciesFeatureType="state" multi:occur="1">
            <multi:listOfSpeciesFeatureValues><multi:speciesFeatureValue multi:value="v_u"/></multi:listOfSpeciesFeatureValues>
          </multi:speciesFeature>
        </multi:listOfSpeciesFeatures>
      </species>
      <species id="Ap" compartment="c" initialAmount="0" hasOnlySubstanceUnits="true"
               boundaryCondition="false" constant="false" multi:speciesType="stA">
        <multi:listOfSpeciesFeatures>
          <multi:speciesFeature multi:speciesFeatureType="state" multi:occur="1">
            <multi:listOfSpeciesFeatureValues><multi:speciesFeatureValue multi:value="v_p"/></multi:listOfSpeciesFeatureValues>
          </multi:speciesFeature>
        </multi:listOfSpeciesFeatures>
      </species>
    </listOfSpecies>
    <listOfParameters>
      <parameter id="k" value="0.5" units="per_s" constant="true"/>
    </listOfParameters>
    <listOfReactions>
      <reaction id="R1" reversible="false" fast="false">
        <listOfReactants><speciesReference id="sr_u" species="Au" stoichiometry="1" constant="true"/></listOfReactants>
        <listOfProducts><speciesReference id="sr_p" species="Ap" stoichiometry="1" constant="true"/></listOfProducts>
        <kineticLaw>
          <math xmlns="http://www.w3.org/1998/Math/MathML">
            <apply><times/><ci>k</ci><ci multi:representationType="sum">Au</ci></apply>
          </math>
        </kineticLaw>
      </reaction>
    </listOfReactions>
  </model>
</sbml>"""
    path = _write(tmp_path, "multi_sum_units.xml", sbml)
    model = bionetgen.from_sbml(str(path))
    df = model.simulate(t_end=2.0, n_steps=4, method="ode").to_dataframe()
    expected_au = 0.01 * math.exp(-0.5 * 2.0)
    expected_ap = 0.01 - expected_au
    assert float(df["Au"].iloc[-1]) == pytest.approx(expected_au, rel=1e-4)
    assert float(df["Ap"].iloc[-1]) == pytest.approx(expected_ap, rel=1e-4)


def test_multi_numeric_value_and_sum_with_scaled_parameter_units(
    tmp_path: Path,
) -> None:
    """multi:representationType='numericValue' must invert scaled parameter units."""
    sbml = """<?xml version="1.0" encoding="UTF-8"?>
<sbml xmlns="http://www.sbml.org/sbml/level3/version1/core"
      xmlns:multi="http://www.sbml.org/sbml/level3/version1/multi/version1"
      level="3" version="1" multi:required="true">
  <model id="m_multi_num" substanceUnits="mmole" volumeUnits="litre"
         timeUnits="minute" extentUnits="mmole">
    <listOfUnitDefinitions>
      <unitDefinition id="mmole">
        <listOfUnits><unit kind="mole" exponent="1" scale="-3" multiplier="1"/></listOfUnits>
      </unitDefinition>
      <unitDefinition id="minute">
        <listOfUnits><unit kind="second" exponent="1" scale="0" multiplier="60"/></listOfUnits>
      </unitDefinition>
      <unitDefinition id="per_min">
        <listOfUnits><unit kind="second" exponent="-1" scale="0" multiplier="60"/></listOfUnits>
      </unitDefinition>
    </listOfUnitDefinitions>
    <listOfCompartments>
      <compartment id="c" spatialDimensions="3" size="1" constant="true" multi:isType="false"/>
    </listOfCompartments>
    <multi:listOfSpeciesTypes>
      <multi:speciesType multi:id="stA" multi:compartment="c">
        <multi:listOfSpeciesFeatureTypes>
          <multi:speciesFeatureType multi:id="state" multi:occur="1">
            <multi:listOfPossibleSpeciesFeatureValues>
              <multi:possibleSpeciesFeatureValue multi:id="v_u" multi:numericValue="p_u"/>
              <multi:possibleSpeciesFeatureValue multi:id="v_p" multi:numericValue="p_p"/>
            </multi:listOfPossibleSpeciesFeatureValues>
          </multi:speciesFeatureType>
        </multi:listOfSpeciesFeatureTypes>
      </multi:speciesType>
    </multi:listOfSpeciesTypes>
    <listOfSpecies>
      <species id="Au" compartment="c" initialAmount="10" hasOnlySubstanceUnits="true"
               boundaryCondition="false" constant="false" multi:speciesType="stA">
        <multi:listOfSpeciesFeatures>
          <multi:speciesFeature multi:speciesFeatureType="state" multi:occur="1">
            <multi:listOfSpeciesFeatureValues><multi:speciesFeatureValue multi:value="v_u"/></multi:listOfSpeciesFeatureValues>
          </multi:speciesFeature>
        </multi:listOfSpeciesFeatures>
      </species>
      <species id="Ap" compartment="c" initialAmount="0" hasOnlySubstanceUnits="true"
               boundaryCondition="false" constant="false" multi:speciesType="stA">
        <multi:listOfSpeciesFeatures>
          <multi:speciesFeature multi:speciesFeatureType="state" multi:occur="1">
            <multi:listOfSpeciesFeatureValues><multi:speciesFeatureValue multi:value="v_p"/></multi:listOfSpeciesFeatureValues>
          </multi:speciesFeature>
        </multi:listOfSpeciesFeatures>
      </species>
    </listOfSpecies>
    <listOfParameters>
      <parameter id="p_u" value="0.5" units="per_min" constant="true"/>
      <parameter id="p_p" value="1.0" units="per_min" constant="true"/>
    </listOfParameters>
    <listOfReactions>
      <reaction id="R1" reversible="false" fast="false">
        <listOfReactants><speciesReference id="sr_u" species="Au" stoichiometry="1" constant="true"/></listOfReactants>
        <listOfProducts><speciesReference id="sr_p" species="Ap" stoichiometry="1" constant="true"/></listOfProducts>
        <kineticLaw>
          <math xmlns="http://www.w3.org/1998/Math/MathML">
            <apply>
              <times/>
              <ci multi:representationType="numericValue" multi:speciesReference="sr_u">v_u</ci>
              <ci multi:representationType="sum">Au</ci>
            </apply>
          </math>
        </kineticLaw>
      </reaction>
    </listOfReactions>
  </model>
</sbml>"""
    path = _write(tmp_path, "multi_num_units.xml", sbml)
    model = bionetgen.from_sbml(str(path))
    df = model.simulate(t_end=2.0, n_steps=4, method="ode").to_dataframe()
    expected_au = 0.01 * math.exp(-0.5 * 2.0)
    expected_ap = 0.01 - expected_au
    assert float(df["Au"].iloc[-1]) == pytest.approx(expected_au, rel=1e-4)
    assert float(df["Ap"].iloc[-1]) == pytest.approx(expected_ap, rel=1e-4)


# ---------------------------------------------------------------------------
# ATOM-PARSE-NEW-3: rateOf() expanded before apply_unit_scaling
# ---------------------------------------------------------------------------


def test_rate_of_with_scaled_substance_units_matches_roadrunner(
    tmp_path: Path,
) -> None:
    """rateOf(A) with substanceUnits='mmole' must expand cleanly and match RoadRunner."""
    sbml = """<?xml version="1.0" encoding="UTF-8"?>
<sbml xmlns="http://www.sbml.org/sbml/level3/version2/core" level="3" version="2">
  <model id="m_rateof_mmole" substanceUnits="mmole" volumeUnits="litre">
    <listOfUnitDefinitions>
      <unitDefinition id="mmole">
        <listOfUnits><unit kind="mole" exponent="1" scale="-3" multiplier="1"/></listOfUnits>
      </unitDefinition>
    </listOfUnitDefinitions>
    <listOfCompartments>
      <compartment id="c" spatialDimensions="3" size="1" constant="true"/>
    </listOfCompartments>
    <listOfSpecies>
      <species id="A" compartment="c" initialAmount="10" hasOnlySubstanceUnits="true"
               boundaryCondition="false" constant="false"/>
    </listOfSpecies>
    <listOfParameters>
      <parameter id="k" value="0.5" constant="true"/>
      <parameter id="v" value="0" constant="false"/>
      <parameter id="acc" value="0" constant="false"/>
    </listOfParameters>
    <listOfRules>
      <assignmentRule variable="v">
        <math xmlns="http://www.w3.org/1998/Math/MathML">
          <apply>
            <csymbol encoding="text" definitionURL="http://www.sbml.org/sbml/symbols/rateOf">rateOf</csymbol>
            <ci>A</ci>
          </apply>
        </math>
      </assignmentRule>
      <rateRule variable="acc">
        <math xmlns="http://www.w3.org/1998/Math/MathML"><ci>v</ci></math>
      </rateRule>
    </listOfRules>
    <listOfReactions>
      <reaction id="R1" reversible="false">
        <listOfReactants><speciesReference species="A" stoichiometry="1" constant="true"/></listOfReactants>
        <kineticLaw>
          <math xmlns="http://www.w3.org/1998/Math/MathML">
            <apply><times/><ci>k</ci><ci>A</ci></apply>
          </math>
        </kineticLaw>
      </reaction>
    </listOfReactions>
  </model>
</sbml>"""
    rr = roadrunner.RoadRunner(sbml)
    rr.timeCourseSelections = ["time", "A", "v", "acc"]
    rr_res = rr.simulate(0, 2, 5)

    path = _write(tmp_path, "rateof_mmole.xml", sbml)
    model = bionetgen.from_sbml(str(path))
    df = model.simulate(t_end=2.0, n_steps=4, method="ode").to_dataframe()
    # A is scaled to SI moles (1e-3 * mmole), while dimensionless acc integrates
    # source-coordinate v = dA_mmole/dt = A_mmole(2) - A_mmole(0).
    assert float(df["A"].iloc[-1]) == pytest.approx(
        float(rr_res[-1, 1]) * 1e-3, rel=1e-4
    )
    assert float(df["acc_amt"].iloc[-1]) == pytest.approx(
        float(rr_res[-1, 3]), rel=1e-4
    )


def test_rate_of_on_rate_rule_parameter_with_scaled_units(tmp_path: Path) -> None:
    """rateOf(p) on a rateRule-driven scaled parameter must also expand cleanly."""
    sbml = """<?xml version="1.0" encoding="UTF-8"?>
<sbml xmlns="http://www.sbml.org/sbml/level3/version2/core" level="3" version="2">
  <model id="m_rateof_rr" substanceUnits="mmole" volumeUnits="litre">
    <listOfUnitDefinitions>
      <unitDefinition id="mmole">
        <listOfUnits><unit kind="mole" exponent="1" scale="-3" multiplier="1"/></listOfUnits>
      </unitDefinition>
    </listOfUnitDefinitions>
    <listOfCompartments>
      <compartment id="c" spatialDimensions="3" size="1" constant="true"/>
    </listOfCompartments>
    <listOfSpecies>
      <species id="S" compartment="c" initialAmount="1" hasOnlySubstanceUnits="true"
               boundaryCondition="false" constant="false"/>
    </listOfSpecies>
    <listOfParameters>
      <parameter id="p" value="2" units="mmole" constant="false"/>
      <parameter id="q" value="0" constant="false"/>
    </listOfParameters>
    <listOfRules>
      <rateRule variable="p">
        <math xmlns="http://www.w3.org/1998/Math/MathML">
          <apply><times/><cn>3</cn><ci>p</ci></apply>
        </math>
      </rateRule>
      <rateRule variable="q">
        <math xmlns="http://www.w3.org/1998/Math/MathML">
          <apply>
            <csymbol encoding="text" definitionURL="http://www.sbml.org/sbml/symbols/rateOf">rateOf</csymbol>
            <ci>p</ci>
          </apply>
        </math>
      </rateRule>
    </listOfRules>
  </model>
</sbml>"""
    rr = roadrunner.RoadRunner(sbml)
    rr.timeCourseSelections = ["time", "p", "q"]
    rr_res = rr.simulate(0, 1, 5)

    path = _write(tmp_path, "rateof_rr_scaled.xml", sbml)
    model = bionetgen.from_sbml(str(path))
    df = model.simulate(t_end=1.0, n_steps=4, method="ode").to_dataframe()
    assert float(df["p_amt"].iloc[-1]) == pytest.approx(
        float(rr_res[-1, 1]) * 1e-3, rel=1e-4
    )
    assert float(df["q_amt"].iloc[-1]) == pytest.approx(float(rr_res[-1, 2]), rel=1e-4)


# ---------------------------------------------------------------------------
# ATOM-PARSE-NEW-4: arrays partial-indexed initialAssignment on const_arrays
# ---------------------------------------------------------------------------


def test_arrays_partial_indexed_initial_assignment_updates_const_arrays(
    tmp_path: Path,
) -> None:
    """Row-wise initialAssignment on a 2D constant array must not use stale value=0."""
    sbml = """<?xml version="1.0" encoding="UTF-8"?>
<sbml xmlns="http://www.sbml.org/sbml/level3/version2/core"
      xmlns:arrays="http://www.sbml.org/sbml/level3/version1/arrays/version1"
      level="3" version="2" arrays:required="true">
  <model id="m_arr2d">
    <listOfCompartments>
      <compartment id="c" spatialDimensions="3" size="1" constant="true"/>
    </listOfCompartments>
    <listOfSpecies>
      <species id="S" compartment="c" initialAmount="1" hasOnlySubstanceUnits="true"
               boundaryCondition="false" constant="false">
        <arrays:listOfDimensions>
          <arrays:dimension arrays:id="d0" arrays:size="N" arrays:arrayDimension="0"/>
        </arrays:listOfDimensions>
      </species>
    </listOfSpecies>
    <listOfParameters>
      <parameter id="N" value="2" constant="true"/>
      <parameter id="M" value="0" constant="true">
        <arrays:listOfDimensions>
          <arrays:dimension arrays:id="r" arrays:size="N" arrays:arrayDimension="0"/>
          <arrays:dimension arrays:id="col" arrays:size="N" arrays:arrayDimension="1"/>
        </arrays:listOfDimensions>
      </parameter>
      <parameter id="out" value="0" constant="false"/>
    </listOfParameters>
    <listOfInitialAssignments>
      <initialAssignment symbol="S">
        <math xmlns="http://www.w3.org/1998/Math/MathML">
          <vector><cn>10</cn><cn>99</cn></vector>
        </math>
      </initialAssignment>
      <initialAssignment symbol="M">
        <arrays:listOfDimensions>
          <arrays:dimension arrays:id="i" arrays:size="N" arrays:arrayDimension="0"/>
        </arrays:listOfDimensions>
        <arrays:listOfIndices>
          <arrays:index arrays:referencedAttribute="symbol" arrays:arrayDimension="0">
            <math xmlns="http://www.w3.org/1998/Math/MathML"><ci>i</ci></math>
          </arrays:index>
        </arrays:listOfIndices>
        <math xmlns="http://www.w3.org/1998/Math/MathML">
          <vector><cn>1</cn><cn>0</cn></vector>
        </math>
      </initialAssignment>
    </listOfInitialAssignments>
    <listOfRules>
      <rateRule variable="out">
        <math xmlns="http://www.w3.org/1998/Math/MathML">
          <apply>
            <selector/>
            <ci>S</ci>
            <apply>
              <selector/>
              <ci>M</ci>
              <cn type="integer">0</cn>
              <cn type="integer">0</cn>
            </apply>
          </apply>
        </math>
      </rateRule>
    </listOfRules>
  </model>
</sbml>"""
    path = _write(tmp_path, "arr2d_partial.xml", sbml)
    model = bionetgen.from_sbml(str(path))
    df = model.simulate(t_end=1.0, n_steps=2, method="ode").to_dataframe()
    assert float(df["out_amt"].iloc[-1]) == pytest.approx(99.0, rel=1e-5)


def test_arrays_partial_indexed_nonconstant_initial_assignment_invalidates_stale_default() -> (
    None
):
    """Non-static slice initialAssignment must invalidate stale default instead of selecting index 0."""
    sbml = """<?xml version="1.0" encoding="UTF-8"?>
<sbml xmlns="http://www.sbml.org/sbml/level3/version2/core"
      xmlns:arrays="http://www.sbml.org/sbml/level3/version1/arrays/version1"
      level="3" version="2" arrays:required="true">
  <model id="m_arr2d_nonstatic">
    <listOfCompartments>
      <compartment id="c" spatialDimensions="3" size="1" constant="true"/>
    </listOfCompartments>
    <listOfSpecies>
      <species id="S" compartment="c" initialAmount="1" hasOnlySubstanceUnits="true"
               boundaryCondition="false" constant="false">
        <arrays:listOfDimensions>
          <arrays:dimension arrays:id="d0" arrays:size="N" arrays:arrayDimension="0"/>
        </arrays:listOfDimensions>
      </species>
    </listOfSpecies>
    <listOfParameters>
      <parameter id="N" value="2" constant="true"/>
      <parameter id="M" value="0" constant="true">
        <arrays:listOfDimensions>
          <arrays:dimension arrays:id="r" arrays:size="N" arrays:arrayDimension="0"/>
          <arrays:dimension arrays:id="col" arrays:size="N" arrays:arrayDimension="1"/>
        </arrays:listOfDimensions>
      </parameter>
      <parameter id="out" value="0" constant="false"/>
    </listOfParameters>
    <listOfInitialAssignments>
      <initialAssignment symbol="M">
        <arrays:listOfDimensions>
          <arrays:dimension arrays:id="i" arrays:size="N" arrays:arrayDimension="0"/>
        </arrays:listOfDimensions>
        <arrays:listOfIndices>
          <arrays:index arrays:referencedAttribute="symbol" arrays:arrayDimension="0">
            <math xmlns="http://www.w3.org/1998/Math/MathML"><ci>i</ci></math>
          </arrays:index>
        </arrays:listOfIndices>
        <math xmlns="http://www.w3.org/1998/Math/MathML">
          <vector><apply><selector/><ci>S</ci><ci>i</ci></apply><cn>0</cn></vector>
        </math>
      </initialAssignment>
    </listOfInitialAssignments>
    <listOfRules>
      <assignmentRule variable="out">
        <math xmlns="http://www.w3.org/1998/Math/MathML">
          <apply>
            <selector/>
            <ci>S</ci>
            <apply><selector/><ci>M</ci><cn type="integer">0</cn><cn type="integer">0</cn></apply>
          </apply>
        </math>
      </assignmentRule>
    </listOfRules>
  </model>
</sbml>"""
    with pytest.raises(ArraysFlatteningError):
        flatten_arrays_sbml(sbml)


# ---------------------------------------------------------------------------
# ATOM-PARSE-NEW-5: 1-to-1 Multi intraSpeciesReaction changing speciesType
# ---------------------------------------------------------------------------


def test_multi_intraspecies_reaction_ring_closure_between_distinct_species_types(
    tmp_path: Path,
) -> None:
    """1-to-1 intraSpeciesReaction forming an intramolecular bond across two speciesTypes."""
    sbml = """<?xml version="1.0" encoding="UTF-8"?>
<sbml xmlns="http://www.sbml.org/sbml/level3/version1/core"
      xmlns:multi="http://www.sbml.org/sbml/level3/version1/multi/version1"
      level="3" version="1" multi:required="true">
  <model id="m_intra_ring">
    <listOfCompartments>
      <compartment id="c" spatialDimensions="3" size="1" constant="true" multi:isType="false"/>
    </listOfCompartments>
    <multi:listOfSpeciesTypes>
      <multi:bindingSiteSpeciesType multi:id="bs1"/>
      <multi:bindingSiteSpeciesType multi:id="bs2"/>
      <multi:speciesType multi:id="stA" multi:compartment="c">
        <multi:listOfSpeciesTypeInstances>
          <multi:speciesTypeInstance multi:id="a1" multi:speciesType="bs1"/>
          <multi:speciesTypeInstance multi:id="a2" multi:speciesType="bs2"/>
        </multi:listOfSpeciesTypeInstances>
      </multi:speciesType>
      <multi:speciesType multi:id="stB" multi:compartment="c">
        <multi:listOfSpeciesTypeInstances>
          <multi:speciesTypeInstance multi:id="b1" multi:speciesType="bs1"/>
          <multi:speciesTypeInstance multi:id="b2" multi:speciesType="bs2"/>
        </multi:listOfSpeciesTypeInstances>
      </multi:speciesType>
      <multi:speciesType multi:id="stOpen" multi:compartment="c">
        <multi:listOfSpeciesTypeInstances>
          <multi:speciesTypeInstance multi:id="instA" multi:speciesType="stA"/>
          <multi:speciesTypeInstance multi:id="instB" multi:speciesType="stB"/>
        </multi:listOfSpeciesTypeInstances>
        <multi:listOfSpeciesTypeComponentIndexes>
          <multi:speciesTypeComponentIndex multi:id="idx_a1" multi:component="a1" multi:identifyingParent="instA"/>
          <multi:speciesTypeComponentIndex multi:id="idx_a2" multi:component="a2" multi:identifyingParent="instA"/>
          <multi:speciesTypeComponentIndex multi:id="idx_b1" multi:component="b1" multi:identifyingParent="instB"/>
          <multi:speciesTypeComponentIndex multi:id="idx_b2" multi:component="b2" multi:identifyingParent="instB"/>
        </multi:listOfSpeciesTypeComponentIndexes>
        <multi:listOfInSpeciesTypeBonds>
          <multi:inSpeciesTypeBond multi:bindingSite1="idx_a1" multi:bindingSite2="idx_b1"/>
        </multi:listOfInSpeciesTypeBonds>
      </multi:speciesType>
      <multi:speciesType multi:id="stClosed" multi:compartment="c">
        <multi:listOfSpeciesTypeInstances>
          <multi:speciesTypeInstance multi:id="instA_c" multi:speciesType="stA"/>
          <multi:speciesTypeInstance multi:id="instB_c" multi:speciesType="stB"/>
        </multi:listOfSpeciesTypeInstances>
        <multi:listOfSpeciesTypeComponentIndexes>
          <multi:speciesTypeComponentIndex multi:id="idx_a1_c" multi:component="a1" multi:identifyingParent="instA_c"/>
          <multi:speciesTypeComponentIndex multi:id="idx_a2_c" multi:component="a2" multi:identifyingParent="instA_c"/>
          <multi:speciesTypeComponentIndex multi:id="idx_b1_c" multi:component="b1" multi:identifyingParent="instB_c"/>
          <multi:speciesTypeComponentIndex multi:id="idx_b2_c" multi:component="b2" multi:identifyingParent="instB_c"/>
        </multi:listOfSpeciesTypeComponentIndexes>
        <multi:listOfInSpeciesTypeBonds>
          <multi:inSpeciesTypeBond multi:bindingSite1="idx_a1_c" multi:bindingSite2="idx_b1_c"/>
          <multi:inSpeciesTypeBond multi:bindingSite1="idx_a2_c" multi:bindingSite2="idx_b2_c"/>
        </multi:listOfInSpeciesTypeBonds>
      </multi:speciesType>
    </multi:listOfSpeciesTypes>
    <listOfSpecies>
      <species id="S_open" compartment="c" initialAmount="10" hasOnlySubstanceUnits="true"
               boundaryCondition="false" constant="false" multi:speciesType="stOpen">
        <multi:listOfOutwardBindingSites>
          <multi:outwardBindingSite multi:component="idx_a2" multi:bindingStatus="unbound"/>
          <multi:outwardBindingSite multi:component="idx_b2" multi:bindingStatus="unbound"/>
        </multi:listOfOutwardBindingSites>
      </species>
      <species id="S_closed" compartment="c" initialAmount="0" hasOnlySubstanceUnits="true"
               boundaryCondition="false" constant="false" multi:speciesType="stClosed"/>
    </listOfSpecies>
    <listOfReactions>
      <multi:intraSpeciesReaction id="R_close" reversible="false" fast="false">
        <listOfReactants>
          <speciesReference id="sr_open" species="S_open" stoichiometry="1" constant="true"/>
        </listOfReactants>
        <listOfProducts>
          <speciesReference id="sr_closed" species="S_closed" stoichiometry="1" constant="true">
            <multi:listOfSpeciesTypeComponentMapsInProduct>
              <multi:speciesTypeComponentMapInProduct multi:reactant="sr_open" multi:reactantComponent="instA" multi:productComponent="instA_c"/>
              <multi:speciesTypeComponentMapInProduct multi:reactant="sr_open" multi:reactantComponent="instB" multi:productComponent="instB_c"/>
            </multi:listOfSpeciesTypeComponentMapsInProduct>
          </speciesReference>
        </listOfProducts>
        <kineticLaw>
          <math xmlns="http://www.w3.org/1998/Math/MathML"><apply><times/><cn>0.5</cn><ci>S_open</ci></apply></math>
        </kineticLaw>
      </multi:intraSpeciesReaction>
    </listOfReactions>
  </model>
</sbml>"""
    parsed = parse_multi_package(sbml)
    assert parsed.executable is True
    path = _write(tmp_path, "multi_intra_ring.xml", sbml)
    model = bionetgen.from_sbml(str(path))
    df = model.simulate(t_end=2.0, n_steps=4, method="ode").to_dataframe()
    expected_open = 10.0 * math.exp(-0.5 * 2.0)
    assert float(df["S_open"].iloc[-1]) == pytest.approx(expected_open, rel=1e-4)
    assert float(df["S_closed"].iloc[-1]) == pytest.approx(
        10.0 - expected_open, rel=1e-4
    )


# ---------------------------------------------------------------------------
# ATOM-PARSE-NEW-6: M_-prefixed molecule type collision under atomize=True
# ---------------------------------------------------------------------------


@pytest.mark.parametrize("second_comp", ["c1", "c2"])
def test_atomize_disambiguates_m_prefixed_molecule_type_collision(
    tmp_path: Path, second_comp: str
) -> None:
    """Species C/C_p and M_C must not emit duplicate molecule type M_C under atomize=True."""
    sbml = f"""<?xml version="1.0" encoding="UTF-8"?>
<sbml xmlns="http://www.sbml.org/sbml/level3/version2/core" level="3" version="2">
  <model id="mc_collision">
    <listOfCompartments>
      <compartment id="c1" spatialDimensions="3" size="1" constant="true"/>
      <compartment id="c2" spatialDimensions="3" size="1" constant="true"/>
    </listOfCompartments>
    <listOfSpecies>
      <species id="C" compartment="c1" initialAmount="10" hasOnlySubstanceUnits="true"
               boundaryCondition="false" constant="false"/>
      <species id="C_p" compartment="c1" initialAmount="0" hasOnlySubstanceUnits="true"
               boundaryCondition="false" constant="false"/>
      <species id="M_C" compartment="{second_comp}" initialAmount="5" hasOnlySubstanceUnits="true"
               boundaryCondition="false" constant="false"/>
    </listOfSpecies>
    <listOfReactions>
      <reaction id="R1" reversible="false">
        <listOfReactants><speciesReference species="C" stoichiometry="1" constant="true"/></listOfReactants>
        <listOfProducts><speciesReference species="C_p" stoichiometry="1" constant="true"/></listOfProducts>
        <kineticLaw><math xmlns="http://www.w3.org/1998/Math/MathML"><apply><times/><cn>0.5</cn><ci>C</ci></apply></math></kineticLaw>
      </reaction>
      <reaction id="R2" reversible="false">
        <listOfReactants><speciesReference species="M_C" stoichiometry="1" constant="true"/></listOfReactants>
        <kineticLaw><math xmlns="http://www.w3.org/1998/Math/MathML"><apply><times/><cn>0.2</cn><ci>M_C</ci></apply></math></kineticLaw>
      </reaction>
    </listOfReactions>
  </model>
</sbml>"""
    rr = roadrunner.RoadRunner(sbml)
    rr.timeCourseSelections = ["time", "C", "C_p", "M_C"]
    rr_res = rr.simulate(0, 2, 5)

    path = _write(tmp_path, f"mc_{second_comp}.xml", sbml)
    model = bionetgen.from_sbml(str(path), atomize=True)
    df = model.simulate(t_end=2.0, n_steps=4, method="ode").to_dataframe()
    assert float(df["C"].iloc[-1]) == pytest.approx(float(rr_res[-1, 1]), rel=1e-4)
    assert float(df["C_p"].iloc[-1]) == pytest.approx(float(rr_res[-1, 2]), rel=1e-4)
    assert float(df["M_C"].iloc[-1]) == pytest.approx(float(rr_res[-1, 3]), rel=1e-4)


# ---------------------------------------------------------------------------
# ATOM-PARSE-NEW-7: modern/rulifier.py analyze_rate_law & collapse_redundant_rules
# ---------------------------------------------------------------------------


def test_rulifier_analyze_rate_law_preserves_digit_one() -> None:
    """analyze_rate_law must not strip literal '1' characters from rate constants."""
    assert analyze_rate_law("k1 * A", ["A"]) == {
        "order": 1,
        "mass_action": True,
        "rate_constant": "k1",
    }
    assert analyze_rate_law("0.15 * A", ["A"]) == {
        "order": 1,
        "mass_action": True,
        "rate_constant": "0.15",
    }
    assert analyze_rate_law("10 * A * B", ["A", "B"]) == {
        "order": 2,
        "mass_action": True,
        "rate_constant": "10",
    }
    assert analyze_rate_law("1e-3 * A", ["A"]) == {
        "order": 1,
        "mass_action": True,
        "rate_constant": "1e-3",
    }
    assert analyze_rate_law("k123 * A", ["A"]) == {
        "order": 1,
        "mass_action": True,
        "rate_constant": "k123",
    }
    assert analyze_rate_law("A * B", ["A", "B"]) == {
        "order": 2,
        "mass_action": True,
        "rate_constant": "1",
    }


def test_rulifier_collapse_redundant_rules_preserves_opposite_and_distinct_rate_rules() -> (
    None
):
    """Opposite-direction rules and distinct-rate rules must never be collapsed."""
    a_fwd = Action()
    a_fwd.set_action("StateChange", "0")
    r_fwd = Rule("Phos")
    r_fwd.add_reactant(read_from_string("A(s~u)"))
    r_fwd.add_product(read_from_string("A(s~p)"))
    r_fwd.add_rate("k_phos")
    r_fwd.actions = [a_fwd]

    a_rev = Action()
    a_rev.set_action("StateChange", "0")
    r_rev = Rule("Dephos")
    r_rev.add_reactant(read_from_string("A(s~p)"))
    r_rev.add_product(read_from_string("A(s~u)"))
    r_rev.add_rate("k_dephos")
    r_rev.actions = [a_rev]

    assert find_redundant_rules([r_fwd, r_rev]) == {}
    out_opp = collapse_redundant_rules([r_fwd, r_rev])
    assert len(out_opp) == 2
    assert {r.label for r in out_opp} == {"Phos", "Dephos"}

    # Even with identical rates, opposite state transitions must stay distinct.
    r_rev_same = Rule("DephosSame")
    r_rev_same.add_reactant(read_from_string("A(s~p)"))
    r_rev_same.add_product(read_from_string("A(s~u)"))
    r_rev_same.add_rate("k_phos")
    r_rev_same.actions = [a_rev]
    assert find_redundant_rules([r_fwd, r_rev_same]) == {}

    # Same direction, different rates must not be collapsed.
    r_fast = Rule("Fast")
    r_fast.add_reactant(read_from_string("A(s~u,x~a)"))
    r_fast.add_product(read_from_string("A(s~p,x~a)"))
    r_fast.add_rate("k_fast")
    r_fast.actions = [a_fwd]

    r_slow = Rule("Slow")
    r_slow.add_reactant(read_from_string("A(s~u,x~b)"))
    r_slow.add_product(read_from_string("A(s~p,x~b)"))
    r_slow.add_rate("k_slow")
    r_slow.actions = [a_fwd]

    assert find_redundant_rules([r_fast, r_slow]) == {}
    out_rates = collapse_redundant_rules([r_fast, r_slow])
    assert len(out_rates) == 2
    assert {r.rates[0] for r in out_rates} == {"k_fast", "k_slow"}

    # Same direction AND same rate across context states still collapses safely
    # while keeping reacting site states intact.
    r_same_rate = Rule("SameRate")
    r_same_rate.add_reactant(read_from_string("A(s~u,x~b)"))
    r_same_rate.add_product(read_from_string("A(s~p,x~b)"))
    r_same_rate.add_rate("k_fast")
    r_same_rate.actions = [a_fwd]

    out_merged = collapse_redundant_rules([r_fast, r_same_rate])
    assert len(out_merged) == 1
    assert str(out_merged[0].reactants[0]) == "A(s~u)"
    assert str(out_merged[0].products[0]) == "A(s~p)"
    assert out_merged[0].rates == ["k_fast"]

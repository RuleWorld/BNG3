"""Regression tests for Domain 6 (ATOM-PARSE-1 through ATOM-PARSE-10)."""

from __future__ import annotations

import io
import math
import zipfile
from decimal import Decimal

import pytest

import bionetgen
from bionetgen.atomizer.modern import (
    Atomizer,
    SBMLParser,
    extract_sbml_from_combine_archive,
    parse_multi_package,
)
from bionetgen.atomizer.modern.arrays import flatten_arrays_sbml
from bionetgen.atomizer.modern.types import SBMLSpecies
from bionetgen.atomizer.modern.units import (
    decimal_conversion_factor,
    unit_conversion_factor,
)


def _run_bngl_ode(bngl: str, tmp_path) -> object:
    path = tmp_path / "model.bngl"
    path.write_text(bngl, encoding="utf-8")
    return bionetgen.run(str(path), out=str(tmp_path), suppress=True)[0]


# ---------------------------------------------------------------------------
# ATOM-PARSE-1: fractional SBML L3 unit exponents
# ---------------------------------------------------------------------------


def test_atom_parse_1_decimal_conversion_factor_rejects_fractional_exponents():
    frac_terms = [{"kind": "litre", "scale": -3, "exponent": 0.5, "multiplier": 1.0}]
    assert decimal_conversion_factor(frac_terms) is None
    assert math.isclose(
        unit_conversion_factor(frac_terms), math.sqrt(1e-3), rel_tol=1e-12
    )

    neg_frac_terms = [
        {"kind": "litre", "scale": -3, "exponent": -0.5, "multiplier": 1.0}
    ]
    assert decimal_conversion_factor(neg_frac_terms) is None

    int_terms = [{"kind": "litre", "scale": -3, "exponent": 2.0, "multiplier": 1.0}]
    assert decimal_conversion_factor(int_terms) == Decimal("1e-6")


def test_atom_parse_1_fractional_unit_exponent_simulation_matches_analytic(tmp_path):
    sbml = """<?xml version="1.0" encoding="UTF-8"?>
<sbml xmlns="http://www.sbml.org/sbml/level3/version2/core" level="3" version="2">
  <model id="frac_unit" substanceUnits="mole" volumeUnits="litre" timeUnits="second">
    <listOfUnitDefinitions>
      <unitDefinition id="sqrt_mL">
        <listOfUnits>
          <unit kind="litre" exponent="0.5" scale="-3" multiplier="1"/>
        </listOfUnits>
      </unitDefinition>
    </listOfUnitDefinitions>
    <listOfCompartments>
      <compartment id="C" spatialDimensions="3" size="1" units="litre" constant="true"/>
    </listOfCompartments>
    <listOfSpecies>
      <species id="A" compartment="C" initialConcentration="10"
               hasOnlySubstanceUnits="false" boundaryCondition="false" constant="false"/>
    </listOfSpecies>
    <listOfParameters>
      <parameter id="k" value="2" units="sqrt_mL" constant="true"/>
    </listOfParameters>
    <listOfReactions>
      <reaction id="R1" reversible="false">
        <listOfReactants>
          <speciesReference species="A" stoichiometry="1" constant="true"/>
        </listOfReactants>
        <kineticLaw>
          <math xmlns="http://www.w3.org/1998/Math/MathML">
            <apply><times/><ci>k</ci><ci>A</ci></apply>
          </math>
        </kineticLaw>
      </reaction>
    </listOfReactions>
  </model>
</sbml>"""
    res = Atomizer(
        {
            "actions": 'generate_network({overwrite=>1})\nsimulate({method=>"ode",t_end=>1,n_steps=>10})'
        }
    ).atomize(sbml)
    assert res.success, res.error
    gdat = _run_bngl_ode(res.bngl, tmp_path)
    expected = 10.0 * math.exp(-2.0)
    assert math.isclose(float(gdat["A"][-1]), expected, rel_tol=1e-4)


# ---------------------------------------------------------------------------
# ATOM-PARSE-2: keyword-standardized parameter IDs in units.py & parser.py
# ---------------------------------------------------------------------------


def test_atom_parse_2_keyword_param_initial_assignment_and_units(tmp_path):
    sbml = """<?xml version="1.0" encoding="UTF-8"?>
<sbml xmlns="http://www.sbml.org/sbml/level3/version2/core" level="3" version="2">
  <model id="kw_units" substanceUnits="mole" volumeUnits="litre" timeUnits="second">
    <listOfUnitDefinitions>
      <unitDefinition id="mmol">
        <listOfUnits>
          <unit kind="mole" exponent="1" scale="-3" multiplier="1"/>
        </listOfUnits>
      </unitDefinition>
    </listOfUnitDefinitions>
    <listOfCompartments>
      <compartment id="C" spatialDimensions="3" size="1" units="litre" constant="true"/>
    </listOfCompartments>
    <listOfSpecies>
      <species id="A" compartment="C" initialConcentration="10"
               hasOnlySubstanceUnits="false" boundaryCondition="false" constant="false"/>
    </listOfSpecies>
    <listOfParameters>
      <parameter id="sum" units="mmol" constant="true"/>
    </listOfParameters>
    <listOfInitialAssignments>
      <initialAssignment symbol="sum">
        <math xmlns="http://www.w3.org/1998/Math/MathML"><cn>2</cn></math>
      </initialAssignment>
    </listOfInitialAssignments>
    <listOfReactions>
      <reaction id="R1" reversible="false">
        <listOfReactants>
          <speciesReference species="A" stoichiometry="1" constant="true"/>
        </listOfReactants>
        <kineticLaw>
          <math xmlns="http://www.w3.org/1998/Math/MathML">
            <apply><times/><ci>sum</ci><ci>A</ci></apply>
          </math>
        </kineticLaw>
      </reaction>
    </listOfReactions>
  </model>
</sbml>"""
    model = SBMLParser().parse(sbml)
    # Initial assignment should be folded into sum_id and unit-scaled by 1e-3.
    assert math.isclose(model.parameters["sum_id"].value, 0.002, rel_tol=1e-12)
    assert not model.initial_assignments

    res = Atomizer(
        {
            "actions": 'generate_network({overwrite=>1})\nsimulate({method=>"ode",t_end=>1,n_steps=>10})'
        }
    ).atomize(sbml)
    assert res.success, res.error
    gdat = _run_bngl_ode(res.bngl, tmp_path)
    expected = 10.0 * math.exp(-2.0)
    assert math.isclose(float(gdat["A"][-1]), expected, rel_tol=1e-4)


def test_atom_parse_2_keyword_param_event_assignment_unit_scaling():
    sbml = """<?xml version="1.0" encoding="UTF-8"?>
<sbml xmlns="http://www.sbml.org/sbml/level3/version2/core" level="3" version="2">
  <model id="kw_ev_units" substanceUnits="mole" volumeUnits="litre" timeUnits="second">
    <listOfUnitDefinitions>
      <unitDefinition id="mmol">
        <listOfUnits>
          <unit kind="mole" exponent="1" scale="-3" multiplier="1"/>
        </listOfUnits>
      </unitDefinition>
    </listOfUnitDefinitions>
    <listOfCompartments>
      <compartment id="C" spatialDimensions="3" size="1" units="litre" constant="true"/>
    </listOfCompartments>
    <listOfSpecies>
      <species id="A" compartment="C" initialConcentration="10"
               hasOnlySubstanceUnits="false" boundaryCondition="false" constant="false"/>
    </listOfSpecies>
    <listOfParameters>
      <parameter id="sum" value="1" units="mmol" constant="false"/>
    </listOfParameters>
    <listOfEvents>
      <event id="E1" useValuesFromTriggerTime="true">
        <trigger initialValue="true" persistent="true">
          <math xmlns="http://www.w3.org/1998/Math/MathML">
            <apply><geq/><csymbol encoding="text" definitionURL="http://www.sbml.org/sbml/symbols/time">time</csymbol><cn>0.5</cn></apply>
          </math>
        </trigger>
        <listOfEventAssignments>
          <eventAssignment variable="sum">
            <math xmlns="http://www.w3.org/1998/Math/MathML"><cn>2</cn></math>
          </eventAssignment>
        </listOfEventAssignments>
      </event>
    </listOfEvents>
    <listOfReactions>
      <reaction id="R1" reversible="false">
        <listOfReactants>
          <speciesReference species="A" stoichiometry="1" constant="true"/>
        </listOfReactants>
        <kineticLaw>
          <math xmlns="http://www.w3.org/1998/Math/MathML">
            <apply><times/><ci>sum</ci><ci>A</ci></apply>
          </math>
        </kineticLaw>
      </reaction>
    </listOfReactions>
  </model>
</sbml>"""
    model = SBMLParser().parse(sbml)
    ev_math = model.events[0].assignments[0].math
    assert "0.001" in ev_math


def test_atom_parse_2_keyword_param_stoichiometry_folding_and_assignment_rule():
    sbml = """<?xml version="1.0" encoding="UTF-8"?>
<sbml xmlns="http://www.sbml.org/sbml/level3/version2/core" level="3" version="2">
  <model id="kw_stoich">
    <listOfCompartments>
      <compartment id="C" spatialDimensions="3" size="1" constant="true"/>
    </listOfCompartments>
    <listOfSpecies>
      <species id="A" compartment="C" initialAmount="10"
               hasOnlySubstanceUnits="true" boundaryCondition="false" constant="false"/>
      <species id="B" compartment="C" initialAmount="0"
               hasOnlySubstanceUnits="true" boundaryCondition="false" constant="false"/>
    </listOfSpecies>
    <listOfParameters>
      <parameter id="sum" value="1" constant="true"/>
      <parameter id="max" value="0" constant="true"/>
    </listOfParameters>
    <listOfInitialAssignments>
      <initialAssignment symbol="sum">
        <math xmlns="http://www.w3.org/1998/Math/MathML"><cn>3</cn></math>
      </initialAssignment>
      <initialAssignment symbol="srB">
        <math xmlns="http://www.w3.org/1998/Math/MathML"><ci>sum</ci></math>
      </initialAssignment>
    </listOfInitialAssignments>
    <listOfRules>
      <assignmentRule variable="max">
        <math xmlns="http://www.w3.org/1998/Math/MathML">
          <apply><plus/><ci>sum</ci><cn>4</cn></apply>
        </math>
      </assignmentRule>
    </listOfRules>
    <listOfReactions>
      <reaction id="R1" reversible="false">
        <listOfReactants>
          <speciesReference species="A" stoichiometry="1" constant="true"/>
        </listOfReactants>
        <listOfProducts>
          <speciesReference id="srB" species="B" stoichiometry="1" constant="true"/>
        </listOfProducts>
        <kineticLaw>
          <math xmlns="http://www.w3.org/1998/Math/MathML">
            <apply><times/><cn>0.5</cn><ci>A</ci></apply>
          </math>
        </kineticLaw>
      </reaction>
    </listOfReactions>
  </model>
</sbml>"""
    model = SBMLParser().parse(sbml)
    assert math.isclose(model.reactions["R1"].products[0].stoichiometry, 3.0)
    assert math.isclose(model.parameters["sum_id"].value, 3.0)
    assert math.isclose(model.parameters["max_id"].value, 7.0)
    assert not model.rules


def test_atom_parse_2_rate_of_with_keyword_conversion_factor(tmp_path):
    sbml = """<?xml version="1.0" encoding="UTF-8"?>
<sbml xmlns="http://www.sbml.org/sbml/level3/version2/core" level="3" version="2">
  <model id="kw_rateof" conversionFactor="sum">
    <listOfCompartments>
      <compartment id="C" spatialDimensions="3" size="1" constant="true"/>
    </listOfCompartments>
    <listOfSpecies>
      <species id="A" compartment="C" initialAmount="10"
               hasOnlySubstanceUnits="true" boundaryCondition="false" constant="false"/>
    </listOfSpecies>
    <listOfParameters>
      <parameter id="sum" value="2" constant="true"/>
      <parameter id="r" value="0" constant="false"/>
    </listOfParameters>
    <listOfRules>
      <assignmentRule variable="r">
        <math xmlns="http://www.w3.org/1998/Math/MathML">
          <apply>
            <csymbol encoding="text" definitionURL="http://www.sbml.org/sbml/symbols/rateOf">rateOf</csymbol>
            <ci>A</ci>
          </apply>
        </math>
      </assignmentRule>
    </listOfRules>
    <listOfReactions>
      <reaction id="R1" reversible="false">
        <listOfReactants>
          <speciesReference species="A" stoichiometry="1" constant="true"/>
        </listOfReactants>
        <kineticLaw>
          <math xmlns="http://www.w3.org/1998/Math/MathML">
            <apply><times/><cn>0.5</cn><ci>A</ci></apply>
          </math>
        </kineticLaw>
      </reaction>
    </listOfReactions>
  </model>
</sbml>"""
    model = SBMLParser().parse(sbml)
    assert "rateOf" not in model.rules[0].math

    res = Atomizer(
        {
            "actions": 'generate_network({overwrite=>1})\nsimulate({method=>"ode",t_end=>1,n_steps=>10})'
        }
    ).atomize(sbml)
    assert res.success, res.error
    gdat = _run_bngl_ode(res.bngl, tmp_path)
    # dA/dt = -2 * (0.5 * A) = -A => A(1) = 10 * exp(-1)
    assert math.isclose(float(gdat["A"][-1]), 10.0 * math.exp(-1.0), rel_tol=1e-4)


# ---------------------------------------------------------------------------
# ATOM-PARSE-3: large-model flat fast path preserves IAs and negative initials
# ---------------------------------------------------------------------------


def test_atom_parse_3_large_fastpath_preserves_initial_assignments_and_negatives():
    rxns = "\n".join(
        f'<reaction id="R{i}" reversible="false">'
        f'<listOfReactants><speciesReference species="D" stoichiometry="1" constant="true"/></listOfReactants>'
        f'<kineticLaw><math xmlns="http://www.w3.org/1998/Math/MathML"><cn>0</cn></math></kineticLaw>'
        f"</reaction>"
        for i in range(800)
    )
    sbml = f"""<?xml version="1.0" encoding="UTF-8"?>
<sbml xmlns="http://www.sbml.org/sbml/level3/version2/core" level="3" version="2">
  <model id="large_fastpath">
    <listOfCompartments>
      <compartment id="C" spatialDimensions="3" size="2" constant="true"/>
    </listOfCompartments>
    <listOfSpecies>
      <species id="A" compartment="C" initialAmount="1"
               hasOnlySubstanceUnits="true" boundaryCondition="false" constant="false"/>
      <species id="NegAmt" compartment="C" initialAmount="-5"
               hasOnlySubstanceUnits="true" boundaryCondition="false" constant="false"/>
      <species id="NegConc" compartment="C" initialConcentration="-3"
               hasOnlySubstanceUnits="false" boundaryCondition="false" constant="false"/>
      <species id="D" compartment="C" initialAmount="1"
               hasOnlySubstanceUnits="true" boundaryCondition="false" constant="false"/>
    </listOfSpecies>
    <listOfInitialAssignments>
      <initialAssignment symbol="A">
        <math xmlns="http://www.w3.org/1998/Math/MathML"><cn>42</cn></math>
      </initialAssignment>
    </listOfInitialAssignments>
    <listOfReactions>{rxns}</listOfReactions>
  </model>
</sbml>"""
    res = Atomizer(atomize=False, quiet_mode=True).atomize(sbml)
    assert res.success, res.error
    seed_block = res.bngl.split("begin seed species", 1)[1].split(
        "end seed species", 1
    )[0]
    seed_lines = {
        line.strip().split()[0]: " ".join(line.strip().split()[1:])
        for line in seed_block.splitlines()
        if line.strip() and not line.strip().startswith("#")
    }
    assert "42" in seed_lines["@C:M_A()"]
    assert "-5" in seed_lines["@C:M_NegAmt()"]
    # initialConcentration=-3 in compartment size=2 -> initial amount -6
    assert "-6" in seed_lines["@C:M_NegConc()"]

    # Direct check on _initial_amount_expression helper as well.
    neg_amt = SBMLSpecies(
        id="N1",
        name="N1",
        compartment="C",
        initial_amount=-7.5,
        initial_amount_set=True,
    )
    assert Atomizer._initial_amount_expression(neg_amt) == "-7.5"
    neg_conc = SBMLSpecies(
        id="N2",
        name="N2",
        compartment="C",
        initial_concentration=-2.0,
        initial_concentration_set=True,
    )
    assert Atomizer._initial_amount_expression(neg_conc).startswith("(-2 * ")


# ---------------------------------------------------------------------------
# ATOM-PARSE-4: parameter display name aliases do not hijack exact SBML SIds
# ---------------------------------------------------------------------------


def test_atom_parse_4_local_and_global_display_names_never_hijack_sids(tmp_path):
    sbml = """<?xml version="1.0" encoding="UTF-8"?>
<sbml xmlns="http://www.sbml.org/sbml/level3/version2/core" level="3" version="2">
  <model id="alias_hijack">
    <listOfFunctionDefinitions>
      <functionDefinition id="rate_fn">
        <math xmlns="http://www.w3.org/1998/Math/MathML">
          <lambda>
            <bvar><ci>x</ci></bvar>
            <apply><times/><cn>0.5</cn><ci>x</ci></apply>
          </lambda>
        </math>
      </functionDefinition>
    </listOfFunctionDefinitions>
    <listOfCompartments>
      <compartment id="C" spatialDimensions="3" size="1" constant="true"/>
    </listOfCompartments>
    <listOfSpecies>
      <species id="A" compartment="C" initialAmount="10"
               hasOnlySubstanceUnits="true" boundaryCondition="false" constant="false"/>
      <species id="B" compartment="C" initialAmount="0"
               hasOnlySubstanceUnits="true" boundaryCondition="false" constant="false"/>
    </listOfSpecies>
    <listOfParameters>
      <parameter id="p_fn" name="rate_fn" value="99" constant="true"/>
      <parameter id="p_rxn" name="R1" value="99" constant="true"/>
      <parameter id="p_sr" name="sr1" value="99" constant="true"/>
      <parameter id="k_glob" value="2" constant="true"/>
      <parameter id="k_shadow" value="100" constant="true"/>
      <parameter id="obs_rxn" value="0" constant="false"/>
      <parameter id="obs_sr" value="0" constant="false"/>
    </listOfParameters>
    <listOfRules>
      <assignmentRule variable="obs_rxn">
        <math xmlns="http://www.w3.org/1998/Math/MathML"><ci>R1</ci></math>
      </assignmentRule>
      <assignmentRule variable="obs_sr">
        <math xmlns="http://www.w3.org/1998/Math/MathML"><ci>sr1</ci></math>
      </assignmentRule>
    </listOfRules>
    <listOfReactions>
      <reaction id="R1" reversible="false">
        <listOfReactants>
          <speciesReference id="sr1" species="A" stoichiometry="1" constant="true"/>
        </listOfReactants>
        <listOfProducts>
          <speciesReference species="B" stoichiometry="1" constant="true"/>
        </listOfProducts>
        <kineticLaw>
          <math xmlns="http://www.w3.org/1998/Math/MathML">
            <apply><times/><ci>k1</ci><ci>A</ci></apply>
          </math>
          <listOfLocalParameters>
            <localParameter id="k1" name="A" value="0.5"/>
          </listOfLocalParameters>
        </kineticLaw>
      </reaction>
      <reaction id="R2" reversible="false">
        <listOfReactants>
          <speciesReference species="B" stoichiometry="1" constant="true"/>
        </listOfReactants>
        <kineticLaw>
          <math xmlns="http://www.w3.org/1998/Math/MathML">
            <apply><plus/>
              <apply><ci>rate_fn</ci><ci>B</ci></apply>
              <apply><times/><ci>k2</ci><ci>k_glob</ci><ci>k_shadow</ci></apply>
            </apply>
          </math>
          <listOfLocalParameters>
            <localParameter id="k2" name="k_glob" value="0"/>
            <localParameter id="k_shadow" value="0"/>
          </listOfLocalParameters>
        </kineticLaw>
      </reaction>
    </listOfReactions>
  </model>
</sbml>"""
    model = SBMLParser().parse(sbml)
    assert model.reactions["R1"].kinetic_law.math == "k1 * A"
    assert "rate_fn(B)" in model.reactions["R2"].kinetic_law.math
    assert "k2 * k_glob * k_shadow" in model.reactions["R2"].kinetic_law.math
    rule_by_var = {r.variable: r.math for r in model.rules}
    assert rule_by_var["obs_rxn"] == "R1"
    assert rule_by_var["obs_sr"] == "sr1"

    # End-to-end simulation check for R1: A(1) = 10 * exp(-0.5)
    res = Atomizer(
        {
            "actions": 'generate_network({overwrite=>1})\nsimulate({method=>"ode",t_end=>1,n_steps=>10})'
        }
    ).atomize(sbml)
    assert res.success, res.error
    gdat = _run_bngl_ode(res.bngl, tmp_path)
    assert math.isclose(float(gdat["A"][-1]), 10.0 * math.exp(-0.5), rel_tol=1e-4)


# ---------------------------------------------------------------------------
# ATOM-PARSE-5: nested non-recursive calls f(f(x)) in static eval & algebraic
# ---------------------------------------------------------------------------


def test_atom_parse_5_nested_non_recursive_function_calls():
    sbml = """<?xml version="1.0" encoding="UTF-8"?>
<sbml xmlns="http://www.sbml.org/sbml/level3/version2/core" level="3" version="2">
  <model id="nested_fn">
    <listOfFunctionDefinitions>
      <functionDefinition id="inc">
        <math xmlns="http://www.w3.org/1998/Math/MathML">
          <lambda>
            <bvar><ci>x</ci></bvar>
            <apply><plus/><ci>x</ci><cn>1</cn></apply>
          </lambda>
        </math>
      </functionDefinition>
      <functionDefinition id="self_rec">
        <math xmlns="http://www.w3.org/1998/Math/MathML">
          <lambda>
            <bvar><ci>x</ci></bvar>
            <apply><plus/><apply><ci>self_rec</ci><ci>x</ci></apply><cn>1</cn></apply>
          </lambda>
        </math>
      </functionDefinition>
    </listOfFunctionDefinitions>
    <listOfCompartments>
      <compartment id="C" spatialDimensions="3" size="1" constant="true"/>
    </listOfCompartments>
    <listOfSpecies>
      <species id="A" compartment="C" initialAmount="10"
               hasOnlySubstanceUnits="true" boundaryCondition="false" constant="false"/>
      <species id="B" compartment="C" initialAmount="0"
               hasOnlySubstanceUnits="true" boundaryCondition="false" constant="false"/>
    </listOfSpecies>
    <listOfParameters>
      <parameter id="p" constant="false"/>
      <parameter id="bad_rec" value="5" constant="true"/>
    </listOfParameters>
    <listOfInitialAssignments>
      <initialAssignment symbol="srB">
        <math xmlns="http://www.w3.org/1998/Math/MathML">
          <apply><ci>inc</ci><apply><ci>inc</ci><cn>1</cn></apply></apply>
        </math>
      </initialAssignment>
      <initialAssignment symbol="C">
        <math xmlns="http://www.w3.org/1998/Math/MathML">
          <apply><ci>inc</ci><apply><ci>inc</ci><cn>2</cn></apply></apply>
        </math>
      </initialAssignment>
      <initialAssignment symbol="bad_rec">
        <math xmlns="http://www.w3.org/1998/Math/MathML">
          <apply><ci>self_rec</ci><cn>1</cn></apply>
        </math>
      </initialAssignment>
    </listOfInitialAssignments>
    <listOfRules>
      <algebraicRule>
        <math xmlns="http://www.w3.org/1998/Math/MathML">
          <apply><minus/>
            <apply><ci>inc</ci><apply><ci>inc</ci><ci>p</ci></apply></apply>
            <ci>A</ci>
          </apply>
        </math>
      </algebraicRule>
    </listOfRules>
    <listOfReactions>
      <reaction id="R1" reversible="false">
        <listOfReactants>
          <speciesReference species="A" stoichiometry="1" constant="true"/>
        </listOfReactants>
        <listOfProducts>
          <speciesReference id="srB" species="B" stoichiometry="1" constant="true"/>
        </listOfProducts>
        <kineticLaw>
          <math xmlns="http://www.w3.org/1998/Math/MathML">
            <apply><times/><cn>0.5</cn><ci>A</ci></apply>
          </math>
        </kineticLaw>
      </reaction>
    </listOfReactions>
  </model>
</sbml>"""
    model = SBMLParser().parse(sbml)
    assert math.isclose(model.reactions["R1"].products[0].stoichiometry, 3.0)
    assert math.isclose(model.compartments["C"].size, 4.0)
    # Algebraic rule inc(inc(p)) - A = 0 should lower to assignmentRule p = A - 2
    assert any(r.type == "assignment" and r.variable == "p" for r in model.rules)
    assert not any(r.type == "algebraic" for r in model.rules)
    # True self-recursion must NOT fold (still present as un-folded IA)
    assert any(ia.symbol == "bad_rec" for ia in model.initial_assignments)


# ---------------------------------------------------------------------------
# ATOM-PARSE-6: non-finite SBML attributes preserved so parser guards fire
# ---------------------------------------------------------------------------


def test_atom_parse_6_nonfinite_attributes_preserved_and_guards_fire():
    sbml = """<?xml version="1.0" encoding="UTF-8"?>
<sbml xmlns="http://www.sbml.org/sbml/level3/version2/core" level="3" version="2">
  <model id="nonfinite_attrs">
    <listOfCompartments>
      <compartment id="C_bad" spatialDimensions="NaN" size="NaN" constant="true"/>
      <compartment id="C_ok" constant="true"/>
    </listOfCompartments>
    <listOfSpecies>
      <species id="A" compartment="C_ok" initialConcentration="INF"
               hasOnlySubstanceUnits="false" boundaryCondition="false" constant="false"/>
      <species id="B" compartment="C_ok" initialAmount="-INF"
               hasOnlySubstanceUnits="true" boundaryCondition="false" constant="false"/>
      <species id="D" compartment="C_ok"
               hasOnlySubstanceUnits="true" boundaryCondition="false" constant="false"/>
    </listOfSpecies>
    <listOfReactions>
      <reaction id="R1" reversible="false">
        <listOfReactants>
          <speciesReference species="A" stoichiometry="INF" constant="true"/>
        </listOfReactants>
        <listOfProducts>
          <speciesReference species="D" constant="true"/>
        </listOfProducts>
        <kineticLaw>
          <math xmlns="http://www.w3.org/1998/Math/MathML">
            <apply><times/><ci>k_nan</ci><ci>k_default</ci></apply>
          </math>
          <listOfLocalParameters>
            <localParameter id="k_nan" value="NaN"/>
            <localParameter id="k_default"/>
          </listOfLocalParameters>
        </kineticLaw>
      </reaction>
    </listOfReactions>
  </model>
</sbml>"""
    model = SBMLParser().parse(sbml)

    assert math.isnan(model.compartments["C_bad"].spatial_dimensions)
    assert math.isnan(model.compartments["C_bad"].size)
    assert model.compartments["C_ok"].spatial_dimensions == 3
    assert model.compartments["C_ok"].size == 1

    assert math.isinf(model.species["A"].initial_concentration)
    assert model.species["A"].initial_concentration > 0
    assert math.isinf(model.species["B"].initial_amount)
    assert model.species["B"].initial_amount < 0
    assert model.species["D"].initial_amount == 0

    assert math.isinf(model.reactions["R1"].reactants[0].stoichiometry)
    assert model.reactions["R1"].products[0].stoichiometry == 1

    locals_by_id = {
        lp.id: lp.value for lp in model.reactions["R1"].kinetic_law.local_parameters
    }
    assert math.isnan(locals_by_id["k_nan"])
    assert locals_by_id["k_default"] == 0

    dropped_categories = {
        w.category for w in model.import_warnings if w.severity == "dropped"
    }
    assert "compartment" in dropped_categories
    assert "stoichiometry" in dropped_categories


# ---------------------------------------------------------------------------
# ATOM-PARSE-7: SBML L3V2 Core + Multi v1 accepted
# ---------------------------------------------------------------------------


def test_atom_parse_7_multi_accepts_l3v2_core_namespace():
    xml = """<?xml version="1.0" encoding="UTF-8"?>
<sbml xmlns="http://www.sbml.org/sbml/level3/version2/core" level="3" version="2"
      xmlns:multi="http://www.sbml.org/sbml/level3/version1/multi/version1"
      multi:required="true">
  <model id="l3v2_multi">
    <listOfCompartments>
      <compartment id="c" spatialDimensions="3" size="1" constant="true" multi:isType="false"/>
    </listOfCompartments>
    <listOfSpecies>
      <species id="A0" compartment="c" initialAmount="10"
               hasOnlySubstanceUnits="true" boundaryCondition="false" constant="false"
               multi:speciesType="AType">
        <multi:listOfOutwardBindingSites>
          <multi:outwardBindingSite multi:component="b" multi:bindingStatus="unbound"/>
        </multi:listOfOutwardBindingSites>
      </species>
    </listOfSpecies>
    <listOfInitialAssignments>
      <initialAssignment symbol="A0">
        <math xmlns="http://www.w3.org/1998/Math/MathML"><cn>15</cn></math>
      </initialAssignment>
    </listOfInitialAssignments>
    <multi:listOfSpeciesTypes>
      <multi:bindingSiteSpeciesType multi:id="bType"/>
      <multi:speciesType multi:id="AType" multi:name="A">
        <notes><body xmlns="http://www.w3.org/1999/xhtml">note</body></notes>
        <multi:listOfSpeciesTypeInstances>
          <multi:speciesTypeInstance multi:id="b" multi:speciesType="bType"/>
        </multi:listOfSpeciesTypeInstances>
      </multi:speciesType>
    </multi:listOfSpeciesTypes>
  </model>
</sbml>"""
    result = parse_multi_package(xml)
    assert result.present is True
    assert result.executable is True, [w.message for w in result.warnings]
    assert result.type_patterns["AType"] == "A(bType)"


# ---------------------------------------------------------------------------
# ATOM-PARSE-8: Multi validator accepts 3 valid SBML Multi constructs
# ---------------------------------------------------------------------------


def test_atom_parse_8_unqualified_sbase_attrs_on_multi_elements():
    xml = """<?xml version="1.0" encoding="UTF-8"?>
<sbml xmlns="http://www.sbml.org/sbml/level3/version1/core" level="3" version="1"
      xmlns:multi="http://www.sbml.org/sbml/level3/version1/multi/version1"
      multi:required="true">
  <model id="sbase_attrs">
    <listOfCompartments>
      <compartment id="c" spatialDimensions="3" size="1" constant="true" multi:isType="false"/>
    </listOfCompartments>
    <listOfSpecies>
      <species id="A0" compartment="c" initialAmount="5"
               hasOnlySubstanceUnits="true" boundaryCondition="false" constant="false"
               multi:speciesType="AType">
        <multi:listOfSpeciesFeatures>
          <multi:speciesFeature multi:speciesFeatureType="p" multi:occur="1">
            <multi:listOfSpeciesFeatureValues>
              <multi:speciesFeatureValue multi:value="u"/>
            </multi:listOfSpeciesFeatureValues>
          </multi:speciesFeature>
        </multi:listOfSpeciesFeatures>
      </species>
    </listOfSpecies>
    <multi:listOfSpeciesTypes metaid="meta_list">
      <multi:speciesType multi:id="AType" multi:name="A" metaid="meta_A" sboTerm="SBO:0000252">
        <multi:listOfSpeciesFeatureTypes>
          <multi:speciesFeatureType multi:id="p" multi:occur="1" metaid="meta_p" sboTerm="SBO:0000245">
            <multi:listOfPossibleSpeciesFeatureValues>
              <multi:possibleSpeciesFeatureValue multi:id="u" multi:name="u" metaid="meta_u"/>
            </multi:listOfPossibleSpeciesFeatureValues>
          </multi:speciesFeatureType>
        </multi:listOfSpeciesFeatureTypes>
      </multi:speciesType>
    </multi:listOfSpeciesTypes>
  </model>
</sbml>"""
    result = parse_multi_package(xml)
    assert result.executable is True, [w.message for w in result.warnings]


def test_atom_parse_8_sublist_and_with_occur_1_is_valid_and_or_with_occur_2_rejected():
    def make_xml(relation: str, occur: int) -> str:
        return f"""<?xml version="1.0" encoding="UTF-8"?>
<sbml xmlns="http://www.sbml.org/sbml/level3/version1/core" level="3" version="1"
      xmlns:multi="http://www.sbml.org/sbml/level3/version1/multi/version1"
      multi:required="true">
  <model id="sublist_21215">
    <listOfCompartments>
      <compartment id="c" spatialDimensions="3" size="1" constant="true" multi:isType="false"/>
    </listOfCompartments>
    <listOfSpecies>
      <species id="A0" compartment="c" initialAmount="0"
               hasOnlySubstanceUnits="true" boundaryCondition="false" constant="false"
               multi:speciesType="AType">
        <multi:listOfSpeciesFeatures>
          <multi:subListOfSpeciesFeatures multi:relation="{relation}">
            <multi:speciesFeature multi:speciesFeatureType="a" multi:occur="1">
              <multi:listOfSpeciesFeatureValues>
                <multi:speciesFeatureValue multi:value="a_on"/>
              </multi:listOfSpeciesFeatureValues>
            </multi:speciesFeature>
            <multi:speciesFeature multi:speciesFeatureType="b" multi:occur="1">
              <multi:listOfSpeciesFeatureValues>
                <multi:speciesFeatureValue multi:value="b_on"/>
              </multi:listOfSpeciesFeatureValues>
            </multi:speciesFeature>
          </multi:subListOfSpeciesFeatures>
        </multi:listOfSpeciesFeatures>
      </species>
    </listOfSpecies>
    <multi:listOfSpeciesTypes>
      <multi:speciesType multi:id="AType" multi:name="A">
        <multi:listOfSpeciesFeatureTypes>
          <multi:speciesFeatureType multi:id="a" multi:name="a" multi:occur="{occur}">
            <multi:listOfPossibleSpeciesFeatureValues>
              <multi:possibleSpeciesFeatureValue multi:id="a_on" multi:name="on"/>
            </multi:listOfPossibleSpeciesFeatureValues>
          </multi:speciesFeatureType>
          <multi:speciesFeatureType multi:id="b" multi:name="b" multi:occur="1">
            <multi:listOfPossibleSpeciesFeatureValues>
              <multi:possibleSpeciesFeatureValue multi:id="b_on" multi:name="on"/>
            </multi:listOfPossibleSpeciesFeatureValues>
          </multi:speciesFeatureType>
        </multi:listOfSpeciesFeatureTypes>
      </multi:speciesType>
    </multi:listOfSpeciesTypes>
  </model>
</sbml>"""

    and_occur1 = parse_multi_package(make_xml("and", 1))
    assert and_occur1.executable is True, [w.message for w in and_occur1.warnings]
    assert and_occur1.species_patterns["A0"] == "A(a~on,b~on)@c"

    or_occur2 = parse_multi_package(make_xml("or", 2))
    assert or_occur2.executable is False
    assert any("occur>1" in w.message for w in or_occur2.warnings)


def test_atom_parse_8_intramolecular_same_type_bond_allowed_but_self_bond_rejected():
    def make_xml(site2: str) -> str:
        return f"""<?xml version="1.0" encoding="UTF-8"?>
<sbml xmlns="http://www.sbml.org/sbml/level3/version1/core" level="3" version="1"
      xmlns:multi="http://www.sbml.org/sbml/level3/version1/multi/version1"
      multi:required="true">
  <model id="disulfide">
    <listOfCompartments>
      <compartment id="c" spatialDimensions="3" size="1" constant="true" multi:isType="false"/>
    </listOfCompartments>
    <listOfSpecies>
      <species id="A0" compartment="c" initialAmount="1"
               hasOnlySubstanceUnits="true" boundaryCondition="false" constant="false"
               multi:speciesType="AType"/>
    </listOfSpecies>
    <multi:listOfSpeciesTypes>
      <multi:bindingSiteSpeciesType multi:id="Cys"/>
      <multi:speciesType multi:id="AType" multi:name="A">
        <multi:listOfSpeciesTypeInstances>
          <multi:speciesTypeInstance multi:id="c1" multi:speciesType="Cys"/>
          <multi:speciesTypeInstance multi:id="c2" multi:speciesType="Cys"/>
        </multi:listOfSpeciesTypeInstances>
        <multi:listOfInSpeciesTypeBonds>
          <multi:inSpeciesTypeBond multi:bindingSite1="c1" multi:bindingSite2="{site2}"/>
        </multi:listOfInSpeciesTypeBonds>
      </multi:speciesType>
    </multi:listOfSpeciesTypes>
  </model>
</sbml>"""

    valid_disulfide = parse_multi_package(make_xml("c2"))
    assert valid_disulfide.executable is True, [
        w.message for w in valid_disulfide.warnings
    ]
    assert valid_disulfide.type_patterns["AType"] == "A(Cys!1,Cys!1)"

    invalid_self_bond = parse_multi_package(make_xml("c1"))
    assert invalid_self_bond.executable is False


# ---------------------------------------------------------------------------
# ATOM-PARSE-9: SBML arrays flattener respects localParameter shadowing
# ---------------------------------------------------------------------------


def test_atom_parse_9_arrays_flattener_respects_local_parameter_shadowing():
    sbml = """<?xml version="1.0" encoding="UTF-8"?>
<sbml xmlns="http://www.sbml.org/sbml/level3/version1/core" level="3" version="1"
      xmlns:arrays="http://www.sbml.org/sbml/level3/version1/arrays/version1"
      arrays:required="true">
  <model id="arrays_local_shadow">
    <listOfCompartments>
      <compartment id="C" spatialDimensions="3" size="1" constant="true"/>
    </listOfCompartments>
    <listOfSpecies>
      <species id="A" compartment="C" initialAmount="10"
               hasOnlySubstanceUnits="true" boundaryCondition="false" constant="false"/>
    </listOfSpecies>
    <listOfParameters>
      <parameter id="n" value="2" constant="true"/>
      <parameter id="k" value="0" constant="true"/>
      <parameter id="rate" value="1" constant="true">
        <arrays:listOfDimensions>
          <arrays:dimension arrays:id="d0" arrays:size="n" arrays:arrayDimension="0"/>
        </arrays:listOfDimensions>
      </parameter>
    </listOfParameters>
    <listOfReactions>
      <reaction id="R_shadow" reversible="false">
        <listOfReactants>
          <speciesReference species="A" stoichiometry="1" constant="true"/>
        </listOfReactants>
        <kineticLaw>
          <math xmlns="http://www.w3.org/1998/Math/MathML">
            <apply>
              <times/>
              <apply><selector/><ci>rate</ci><ci>k</ci></apply>
              <ci>A</ci>
            </apply>
          </math>
          <listOfLocalParameters>
            <localParameter id="k" value="1"/>
          </listOfLocalParameters>
        </kineticLaw>
      </reaction>
      <reaction id="R_global" reversible="false">
        <listOfReactants>
          <speciesReference species="A" stoichiometry="1" constant="true"/>
        </listOfReactants>
        <kineticLaw>
          <math xmlns="http://www.w3.org/1998/Math/MathML">
            <apply>
              <times/>
              <apply><selector/><ci>rate</ci><ci>k</ci></apply>
              <ci>A</ci>
            </apply>
          </math>
        </kineticLaw>
      </reaction>
    </listOfReactions>
  </model>
</sbml>"""
    flattened = flatten_arrays_sbml(sbml)
    model = SBMLParser().parse(flattened)
    assert "rate_1" in model.reactions["R_shadow"].kinetic_law.math
    assert "rate_0" not in model.reactions["R_shadow"].kinetic_law.math
    assert "rate_0" in model.reactions["R_global"].kinetic_law.math


# ---------------------------------------------------------------------------
# ATOM-PARSE-10: COMBINE/OMEX archive prioritizes master="true"
# ---------------------------------------------------------------------------


def _make_omex(manifest_xml: str, files: dict[str, str]) -> bytes:
    buf = io.BytesIO()
    with zipfile.ZipFile(buf, "w") as zf:
        zf.writestr("manifest.xml", manifest_xml)
        for name, content in files.items():
            zf.writestr(name, content)
    return buf.getvalue()


def test_atom_parse_10_combine_archive_prioritizes_master_true():
    sub_sbml = (
        '<sbml xmlns="http://www.sbml.org/sbml/level3/version2/core" level="3" version="2">'
        '<model id="sub_model"/></sbml>'
    )
    main_sbml = (
        '<sbml xmlns="http://www.sbml.org/sbml/level3/version2/core" level="3" version="2">'
        '<model id="main_model"/></sbml>'
    )
    manifest = """<?xml version="1.0" encoding="UTF-8"?>
<omexManifest xmlns="http://identifiers.org/combine.specifications/omex-manifest">
  <content location="." format="http://identifiers.org/combine.specifications/omex"/>
  <content location="./sub.xml" format="http://identifiers.org/combine.specifications/sbml" master="false"/>
  <content location="./main.xml" format="http://identifiers.org/combine.specifications/sbml" master="true"/>
</omexManifest>"""
    archive_bytes = _make_omex(manifest, {"sub.xml": sub_sbml, "main.xml": main_sbml})
    extraction = extract_sbml_from_combine_archive(archive_bytes)
    assert extraction.member == "main.xml"
    assert 'id="main_model"' in extraction.sbml


def test_atom_parse_10_combine_archive_preserves_order_without_master():
    first_sbml = (
        '<sbml xmlns="http://www.sbml.org/sbml/level3/version2/core" level="3" version="2">'
        '<model id="first_model"/></sbml>'
    )
    second_sbml = (
        '<sbml xmlns="http://www.sbml.org/sbml/level3/version2/core" level="3" version="2">'
        '<model id="second_model"/></sbml>'
    )
    manifest = """<?xml version="1.0" encoding="UTF-8"?>
<omexManifest xmlns="http://identifiers.org/combine.specifications/omex-manifest">
  <content location="./first.xml" format="http://identifiers.org/combine.specifications/sbml" master="false"/>
  <content location="./second.xml" format="http://identifiers.org/combine.specifications/sbml" master="false"/>
</omexManifest>"""
    archive_bytes = _make_omex(
        manifest, {"first.xml": first_sbml, "second.xml": second_sbml}
    )
    extraction = extract_sbml_from_combine_archive(archive_bytes)
    assert extraction.member == "first.xml"

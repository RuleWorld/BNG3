"""Regression tests for Round 3 adversarial audit findings in modern atomizer lowering.

Covers:
- ATOM-LOWER-NEW-1: cross-compartment reaction conversionFactor preservation
- ATOM-LOWER-NEW-2: passive-dilution time-varying species & static compartment initialAssignment
- ATOM-LOWER-NEW-3: protected MathML builtin/case-variant SBML identifiers
- ATOM-LOWER-NEW-4: amount-scaled hysteresis in disjunctive event falling edges
- ATOM-LOWER-NEW-5: synthetic _c_<species> helper collision with user parameters/assignmentRules
- ATOM-LOWER-NEW-6: algebraicRule-governed conversionFactor symbol resolution
- ATOM-LOWER-NEW-7: species initialAssignment functionDefinition expansion & reaction-ID inlining
- ATOM-PARSE-NEW-1: SBML Level 3 Core 2D compartment bimolecular reactions
"""

from __future__ import annotations

import math
from pathlib import Path

import numpy as np
import pytest

import bionetgen

libsbml = pytest.importorskip("libsbml")
roadrunner = pytest.importorskip("roadrunner")


def _write_sbml(tmp_path: Path, name: str, xml: str) -> str:
    path = tmp_path / f"{name}.xml"
    path.write_text(xml, encoding="utf-8")
    return str(path)


def test_cross_compartment_reaction_preserves_conversion_factor(tmp_path: Path) -> None:
    """ATOM-LOWER-NEW-1: multi-compartment reactant rules must apply conversionFactor."""
    xml = """<?xml version="1.0" encoding="UTF-8"?>
<sbml xmlns="http://www.sbml.org/sbml/level3/version1/core" level="3" version="1">
  <model id="cross_comp_cf" conversionFactor="cf">
    <listOfCompartments>
      <compartment id="c1" size="1" constant="true"/>
      <compartment id="c2" size="2" constant="true"/>
    </listOfCompartments>
    <listOfSpecies>
      <species id="A" compartment="c1" initialAmount="10" hasOnlySubstanceUnits="true" boundaryCondition="false" constant="false"/>
      <species id="B" compartment="c2" initialAmount="10" hasOnlySubstanceUnits="true" boundaryCondition="false" constant="false"/>
      <species id="P" compartment="c1" initialAmount="0" hasOnlySubstanceUnits="true" boundaryCondition="false" constant="false"/>
    </listOfSpecies>
    <listOfParameters>
      <parameter id="cf" value="5" constant="true"/>
      <parameter id="k" value="0.01" constant="true"/>
    </listOfParameters>
    <listOfReactions>
      <reaction id="R1" reversible="false" fast="false">
        <listOfReactants>
          <speciesReference species="A" stoichiometry="1" constant="true"/>
          <speciesReference species="B" stoichiometry="1" constant="true"/>
        </listOfReactants>
        <listOfProducts>
          <speciesReference species="P" stoichiometry="1" constant="true"/>
        </listOfProducts>
        <kineticLaw>
          <math xmlns="http://www.w3.org/1998/Math/MathML">
            <apply><times/><ci>k</ci><ci>A</ci><ci>B</ci></apply>
          </math>
        </kineticLaw>
      </reaction>
    </listOfReactions>
  </model>
</sbml>"""
    path = _write_sbml(tmp_path, "cross_comp_cf", xml)
    rr = roadrunner.RoadRunner(path)
    rr_res = rr.simulate(0, 5.0, 51, ["time", "A", "B", "P"])

    model = bionetgen.from_sbml(path)
    bng_res = model.simulate(method="ode", t_end=5.0, n_steps=50)

    np.testing.assert_allclose(
        bng_res.observables["A"], rr_res[:, 1], rtol=1e-3, atol=1e-4
    )
    np.testing.assert_allclose(
        bng_res.observables["B"], rr_res[:, 2], rtol=1e-3, atol=1e-4
    )
    np.testing.assert_allclose(
        bng_res.observables["P"], rr_res[:, 3], rtol=1e-3, atol=1e-4
    )


def test_compartment_initial_assignment_passive_dilution_stays_constant(
    tmp_path: Path,
) -> None:
    """ATOM-LOWER-NEW-2a: constant compartment IA reading passively diluting species stays frozen at t=0."""
    xml = """<?xml version="1.0" encoding="UTF-8"?>
<sbml xmlns="http://www.sbml.org/sbml/level3/version1/core" level="3" version="1">
  <model id="comp_ia_passive_dilution">
    <listOfCompartments>
      <compartment id="c1" size="1" constant="false"/>
      <compartment id="c2" size="1" constant="true"/>
    </listOfCompartments>
    <listOfSpecies>
      <species id="S1" compartment="c1" initialConcentration="10" hasOnlySubstanceUnits="false" boundaryCondition="false" constant="false"/>
      <species id="S2" compartment="c2" initialConcentration="2" hasOnlySubstanceUnits="false" boundaryCondition="false" constant="false"/>
      <species id="S3" compartment="c1" initialAmount="0" hasOnlySubstanceUnits="true" boundaryCondition="false" constant="false"/>
    </listOfSpecies>
    <listOfInitialAssignments>
      <initialAssignment symbol="c2">
        <math xmlns="http://www.w3.org/1998/Math/MathML"><ci>S1</ci></math>
      </initialAssignment>
    </listOfInitialAssignments>
    <listOfRules>
      <rateRule variable="c1"><math xmlns="http://www.w3.org/1998/Math/MathML"><cn>1</cn></math></rateRule>
      <rateRule variable="S3"><math xmlns="http://www.w3.org/1998/Math/MathML"><ci>S2</ci></math></rateRule>
    </listOfRules>
  </model>
</sbml>"""
    path = _write_sbml(tmp_path, "comp_ia_passive_dilution", xml)
    rr = roadrunner.RoadRunner(path)
    rr_res = rr.simulate(0, 4.0, 41, ["time", "c1", "S3"])

    model = bionetgen.from_sbml(path)
    bng_res = model.simulate(method="ode", t_end=4.0, n_steps=40)

    np.testing.assert_allclose(
        bng_res.observables["c1_amt"], rr_res[:, 1], rtol=1e-4, atol=1e-5
    )
    np.testing.assert_allclose(
        bng_res.observables["S3"], rr_res[:, 2], rtol=1e-4, atol=1e-5
    )


def test_constant_compartment_literal_initial_assignment_allows_conc_rate_rule(
    tmp_path: Path,
) -> None:
    """ATOM-LOWER-NEW-2b: static compartment initialAssignment must not trip dynamic assignmentRule guard."""
    xml = """<?xml version="1.0" encoding="UTF-8"?>
<sbml xmlns="http://www.sbml.org/sbml/level3/version1/core" level="3" version="1">
  <model id="ia_const_comp_conc_rr">
    <listOfCompartments><compartment id="c" size="1" constant="true"/></listOfCompartments>
    <listOfSpecies>
      <species id="S1" compartment="c" initialConcentration="2" hasOnlySubstanceUnits="false" boundaryCondition="false" constant="false"/>
    </listOfSpecies>
    <listOfInitialAssignments>
      <initialAssignment symbol="c"><math xmlns="http://www.w3.org/1998/Math/MathML"><cn>5</cn></math></initialAssignment>
    </listOfInitialAssignments>
    <listOfRules>
      <rateRule variable="S1"><math xmlns="http://www.w3.org/1998/Math/MathML"><cn>1</cn></math></rateRule>
    </listOfRules>
  </model>
</sbml>"""
    path = _write_sbml(tmp_path, "ia_const_comp_conc_rr", xml)
    rr = roadrunner.RoadRunner(path)
    rr_res = rr.simulate(0, 4.0, 41, ["time", "S1", "[S1]"])

    model = bionetgen.from_sbml(path)
    bng_res = model.simulate(method="ode", t_end=4.0, n_steps=40)

    np.testing.assert_allclose(
        bng_res.observables["S1"], rr_res[:, 1], rtol=1e-4, atol=1e-5
    )
    np.testing.assert_allclose(
        np.asarray(bng_res.observables["S1"]) / 5.0, rr_res[:, 2], rtol=1e-4, atol=1e-5
    )


@pytest.mark.parametrize(
    "ident",
    [
        "pi",
        "true",
        "false",
        "True",
        "TRUE",
        "False",
        "FALSE",
        "ExponentialE",
        "EXPONENTIALE",
    ],
)
def test_math_builtin_and_case_variant_species_in_reversible_reaction(
    tmp_path: Path, ident: str
) -> None:
    """ATOM-LOWER-NEW-3a: SBML species named pi/true/false/TRUE/ExponentialE are not overwritten."""
    xml = f"""<?xml version="1.0" encoding="UTF-8"?>
<sbml xmlns="http://www.sbml.org/sbml/level3/version1/core" level="3" version="1">
  <model id="rev_reserved_{ident}">
    <listOfCompartments><compartment id="c" size="1" constant="true"/></listOfCompartments>
    <listOfSpecies>
      <species id="{ident}" compartment="c" initialAmount="10" hasOnlySubstanceUnits="true" boundaryCondition="false" constant="false"/>
      <species id="B" compartment="c" initialAmount="0" hasOnlySubstanceUnits="true" boundaryCondition="false" constant="false"/>
    </listOfSpecies>
    <listOfReactions>
      <reaction id="R1" reversible="true" fast="false">
        <listOfReactants><speciesReference species="{ident}" stoichiometry="1" constant="true"/></listOfReactants>
        <listOfProducts><speciesReference species="B" stoichiometry="1" constant="true"/></listOfProducts>
        <kineticLaw>
          <math xmlns="http://www.w3.org/1998/Math/MathML">
            <apply><minus/>
              <apply><times/><cn>0.3</cn><ci>{ident}</ci></apply>
              <apply><times/><cn>0.1</cn><ci>B</ci></apply>
            </apply>
          </math>
        </kineticLaw>
      </reaction>
    </listOfReactions>
  </model>
</sbml>"""
    path = _write_sbml(tmp_path, f"rev_sp_{ident}", xml)
    rr = roadrunner.RoadRunner(path)
    rr_res = rr.simulate(0, 5.0, 51, ["time", "B"])

    model = bionetgen.from_sbml(path)
    bng_res = model.simulate(method="ode", t_end=5.0, n_steps=50)

    np.testing.assert_allclose(
        bng_res.observables["B"], rr_res[:, 1], rtol=1e-3, atol=1e-4
    )


@pytest.mark.parametrize("ident", ["TRUE", "FALSE", "True", "False", "ExponentialE"])
def test_case_variant_math_builtin_parameters_in_rate_rule_and_reversible_reaction(
    tmp_path: Path, ident: str
) -> None:
    """ATOM-LOWER-NEW-3b: case-variant parameters TRUE/FALSE/ExponentialE keep their declared value."""
    xml = f"""<?xml version="1.0" encoding="UTF-8"?>
<sbml xmlns="http://www.sbml.org/sbml/level3/version1/core" level="3" version="1">
  <model id="param_reserved_{ident}">
    <listOfCompartments><compartment id="c" size="1" constant="true"/></listOfCompartments>
    <listOfSpecies>
      <species id="A" compartment="c" initialAmount="10" hasOnlySubstanceUnits="true" boundaryCondition="false" constant="false"/>
      <species id="B" compartment="c" initialAmount="0" hasOnlySubstanceUnits="true" boundaryCondition="false" constant="false"/>
      <species id="S" compartment="c" initialAmount="0" hasOnlySubstanceUnits="true" boundaryCondition="false" constant="false"/>
    </listOfSpecies>
    <listOfParameters>
      <parameter id="{ident}" value="0.3" constant="true"/>
      <parameter id="kr" value="0.1" constant="true"/>
    </listOfParameters>
    <listOfRules>
      <rateRule variable="S"><math xmlns="http://www.w3.org/1998/Math/MathML"><ci>{ident}</ci></math></rateRule>
    </listOfRules>
    <listOfReactions>
      <reaction id="R1" reversible="true" fast="false">
        <listOfReactants><speciesReference species="A" stoichiometry="1" constant="true"/></listOfReactants>
        <listOfProducts><speciesReference species="B" stoichiometry="1" constant="true"/></listOfProducts>
        <kineticLaw>
          <math xmlns="http://www.w3.org/1998/Math/MathML">
            <apply><minus/>
              <apply><times/><ci>{ident}</ci><ci>A</ci></apply>
              <apply><times/><ci>kr</ci><ci>B</ci></apply>
            </apply>
          </math>
        </kineticLaw>
      </reaction>
    </listOfReactions>
  </model>
</sbml>"""
    path = _write_sbml(tmp_path, f"param_{ident}", xml)
    rr = roadrunner.RoadRunner(path)
    rr_res = rr.simulate(0, 5.0, 51, ["time", "A", "S"])

    model = bionetgen.from_sbml(path)
    bng_res = model.simulate(method="ode", t_end=5.0, n_steps=50)

    np.testing.assert_allclose(
        bng_res.observables["A"], rr_res[:, 1], rtol=1e-3, atol=1e-4
    )
    np.testing.assert_allclose(
        bng_res.observables["S"], rr_res[:, 2], rtol=1e-3, atol=1e-4
    )


def test_disjunctive_trigger_fall_hysteresis_scales_for_small_compartment(
    tmp_path: Path,
) -> None:
    """ATOM-LOWER-NEW-4: OR trigger fall latch must not jam in cell-scale (1e-12) compartments."""
    xml = """<?xml version="1.0" encoding="UTF-8"?>
<sbml xmlns="http://www.sbml.org/sbml/level3/version1/core" level="3" version="1">
  <model id="or_small_vol">
    <listOfCompartments><compartment id="c" size="1e-12" constant="true"/></listOfCompartments>
    <listOfSpecies>
      <species id="S1" compartment="c" initialConcentration="2" hasOnlySubstanceUnits="false" boundaryCondition="false" constant="false"/>
      <species id="S2" compartment="c" initialConcentration="0" hasOnlySubstanceUnits="false" boundaryCondition="false" constant="false"/>
      <species id="cnt" compartment="c" initialAmount="0" hasOnlySubstanceUnits="true" boundaryCondition="false" constant="false"/>
    </listOfSpecies>
    <listOfRules>
      <rateRule variable="S1"><math xmlns="http://www.w3.org/1998/Math/MathML"><cn>-1</cn></math></rateRule>
    </listOfRules>
    <listOfEvents>
      <event id="E_pulse" useValuesFromTriggerTime="true">
        <trigger initialValue="true" persistent="true">
          <math xmlns="http://www.w3.org/1998/Math/MathML"><apply><geq/><csymbol encoding="text" definitionURL="http://www.sbml.org/sbml/symbols/time">time</csymbol><cn>2</cn></apply></math>
        </trigger>
        <listOfEventAssignments>
          <eventAssignment variable="S1"><math xmlns="http://www.w3.org/1998/Math/MathML"><cn>3</cn></math></eventAssignment>
        </listOfEventAssignments>
      </event>
      <event id="E_or" useValuesFromTriggerTime="true">
        <trigger initialValue="true" persistent="true">
          <math xmlns="http://www.w3.org/1998/Math/MathML">
            <apply><or/>
              <apply><gt/><ci>S1</ci><cn>1</cn></apply>
              <apply><gt/><ci>S2</ci><cn>1</cn></apply>
            </apply>
          </math>
        </trigger>
        <listOfEventAssignments>
          <eventAssignment variable="cnt"><math xmlns="http://www.w3.org/1998/Math/MathML"><apply><plus/><ci>cnt</ci><cn>1</cn></apply></math></eventAssignment>
        </listOfEventAssignments>
      </event>
    </listOfEvents>
  </model>
</sbml>"""
    path = _write_sbml(tmp_path, "or_small_vol", xml)
    rr = roadrunner.RoadRunner(path)
    rr_res = rr.simulate(0, 3.0, 31, ["time", "cnt"])

    model = bionetgen.from_sbml(path)
    bng_res = model.simulate(method="ode", t_end=3.0, n_steps=30)

    assert rr_res[-1, 1] == pytest.approx(1.0)
    assert bng_res.observables["cnt"][-1] == pytest.approx(1.0)


def test_concentration_helper_collision_with_parameter_and_assignment_rule(
    tmp_path: Path,
) -> None:
    """ATOM-LOWER-NEW-5: user parameter or assignmentRule named _c_<species> must not collide."""
    xml_param = """<?xml version="1.0" encoding="UTF-8"?>
<sbml xmlns="http://www.sbml.org/sbml/level3/version1/core" level="3" version="1">
  <model id="col_c_S1_rxn">
    <listOfCompartments><compartment id="c" size="2" constant="true"/></listOfCompartments>
    <listOfSpecies>
      <species id="S1" compartment="c" initialConcentration="3" hasOnlySubstanceUnits="false" boundaryCondition="false" constant="false"/>
      <species id="S2" compartment="c" initialAmount="0" hasOnlySubstanceUnits="true" boundaryCondition="false" constant="false"/>
    </listOfSpecies>
    <listOfParameters><parameter id="_c_S1" value="100" constant="true"/></listOfParameters>
    <listOfReactions>
      <reaction id="R1" reversible="false" fast="false">
        <listOfProducts><speciesReference species="S2" stoichiometry="1" constant="true"/></listOfProducts>
        <kineticLaw><math xmlns="http://www.w3.org/1998/Math/MathML"><apply><plus/><ci>_c_S1</ci><ci>S1</ci></apply></math></kineticLaw>
      </reaction>
    </listOfReactions>
  </model>
</sbml>"""
    xml_ar = """<?xml version="1.0" encoding="UTF-8"?>
<sbml xmlns="http://www.sbml.org/sbml/level3/version1/core" level="3" version="1">
  <model id="col_c_S1_ar">
    <listOfCompartments><compartment id="c" size="2" constant="true"/></listOfCompartments>
    <listOfSpecies>
      <species id="S1" compartment="c" initialConcentration="3" hasOnlySubstanceUnits="false" boundaryCondition="false" constant="false"/>
      <species id="S2" compartment="c" initialAmount="0" hasOnlySubstanceUnits="true" boundaryCondition="false" constant="false"/>
    </listOfSpecies>
    <listOfParameters><parameter id="_c_S1" value="100" constant="false"/></listOfParameters>
    <listOfRules>
      <assignmentRule variable="_c_S1"><math xmlns="http://www.w3.org/1998/Math/MathML"><apply><plus/><cn>100</cn><ci>S2</ci></apply></math></assignmentRule>
      <rateRule variable="S2"><math xmlns="http://www.w3.org/1998/Math/MathML"><apply><plus/><ci>_c_S1</ci><ci>S1</ci></apply></math></rateRule>
    </listOfRules>
  </model>
</sbml>"""
    for name, xml in [("col_param", xml_param), ("col_ar", xml_ar)]:
        path = _write_sbml(tmp_path, name, xml)
        rr = roadrunner.RoadRunner(path)
        rr_res = rr.simulate(0, 2.0, 21, ["time", "S2"])

        model = bionetgen.from_sbml(path)
        bng_res = model.simulate(method="ode", t_end=2.0, n_steps=20)
        np.testing.assert_allclose(
            bng_res.observables["S2"], rr_res[:, 1], rtol=1e-3, atol=1e-4
        )


def test_algebraic_rule_conversion_factor_uses_state_observable(tmp_path: Path) -> None:
    """ATOM-LOWER-NEW-6: algebraicRule-governed conversionFactor emits cf_amt and matches exact DAE."""
    xml = """<?xml version="1.0" encoding="UTF-8"?>
<sbml xmlns="http://www.sbml.org/sbml/level3/version1/core" level="3" version="1">
  <model id="cf_alg" conversionFactor="cf">
    <listOfCompartments><compartment id="c" size="1" constant="true"/></listOfCompartments>
    <listOfSpecies>
      <species id="S1" compartment="c" initialAmount="10" hasOnlySubstanceUnits="true" boundaryCondition="false" constant="false"/>
      <species id="S2" compartment="c" initialAmount="0" hasOnlySubstanceUnits="true" boundaryCondition="false" constant="false"/>
    </listOfSpecies>
    <listOfParameters><parameter id="cf" value="3" constant="false"/></listOfParameters>
    <listOfRules>
      <algebraicRule>
        <math xmlns="http://www.w3.org/1998/Math/MathML">
          <apply><minus/><apply><times/><ci>cf</ci><ci>cf</ci></apply><apply><plus/><cn>1</cn><ci>S1</ci></apply></apply>
        </math>
      </algebraicRule>
    </listOfRules>
    <listOfReactions>
      <reaction id="R1" reversible="false" fast="false">
        <listOfReactants><speciesReference species="S1" stoichiometry="1" constant="true"/></listOfReactants>
        <listOfProducts><speciesReference species="S2" stoichiometry="1" constant="true"/></listOfProducts>
        <kineticLaw><math xmlns="http://www.w3.org/1998/Math/MathML"><cn>0.5</cn></math></kineticLaw>
      </reaction>
    </listOfReactions>
  </model>
</sbml>"""
    path = _write_sbml(tmp_path, "cf_alg", xml)
    model = bionetgen.from_sbml(path)
    res = model.simulate(method="ode", t_end=4.0, n_steps=40)
    t = np.asarray(res.time)

    # Exact solution: cf = sqrt(1 + S1), dS1/dt = -0.5 * cf => d(cf)/dt = -0.25
    cf_expected = np.sqrt(11.0) - 0.25 * t
    s1_expected = cf_expected**2 - 1.0
    s2_expected = 10.0 - s1_expected

    np.testing.assert_allclose(
        res.observables["cf_amt"], cf_expected, rtol=1e-3, atol=1e-4
    )
    np.testing.assert_allclose(res.observables["S1"], s1_expected, rtol=1e-3, atol=1e-4)
    np.testing.assert_allclose(res.observables["S2"], s2_expected, rtol=1e-3, atol=1e-4)


def test_species_initial_assignment_expands_function_definition_and_reaction_id(
    tmp_path: Path,
) -> None:
    """ATOM-LOWER-NEW-7: species initialAssignments inline functionDefinitions and reaction IDs."""
    xml_fn = """<?xml version="1.0" encoding="UTF-8"?>
<sbml xmlns="http://www.sbml.org/sbml/level3/version1/core" level="3" version="1">
  <model id="ia_param_funcdef">
    <listOfFunctionDefinitions>
      <functionDefinition id="add_mul">
        <math xmlns="http://www.w3.org/1998/Math/MathML">
          <lambda><bvar><ci>a</ci></bvar><bvar><ci>b</ci></bvar>
            <apply><plus/><apply><times/><cn>2</cn><ci>a</ci></apply><ci>b</ci></apply>
          </lambda>
        </math>
      </functionDefinition>
    </listOfFunctionDefinitions>
    <listOfCompartments><compartment id="c" size="2" constant="true"/></listOfCompartments>
    <listOfSpecies>
      <species id="S1" compartment="c" initialConcentration="3" hasOnlySubstanceUnits="false" boundaryCondition="false" constant="false"/>
      <species id="S2" compartment="c" initialConcentration="0" hasOnlySubstanceUnits="false" boundaryCondition="false" constant="false"/>
    </listOfSpecies>
    <listOfInitialAssignments>
      <initialAssignment symbol="S2">
        <math xmlns="http://www.w3.org/1998/Math/MathML">
          <apply><ci>add_mul</ci><ci>S1</ci><cn>4</cn></apply>
        </math>
      </initialAssignment>
    </listOfInitialAssignments>
  </model>
</sbml>"""
    path_fn = _write_sbml(tmp_path, "ia_fn", xml_fn)
    rr_fn = roadrunner.RoadRunner(path_fn).simulate(0, 1.0, 11, ["time", "S2", "[S2]"])
    bng_fn = bionetgen.from_sbml(path_fn).simulate(method="ode", t_end=1.0, n_steps=10)
    np.testing.assert_allclose(
        bng_fn.observables["S2"], rr_fn[:, 1], rtol=1e-5, atol=1e-6
    )
    np.testing.assert_allclose(
        np.asarray(bng_fn.observables["S2"]) / 2.0, rr_fn[:, 2], rtol=1e-5, atol=1e-6
    )

    xml_rxn = """<?xml version="1.0" encoding="UTF-8"?>
<sbml xmlns="http://www.sbml.org/sbml/level3/version1/core" level="3" version="1">
  <model id="ia_rxn_id">
    <listOfCompartments><compartment id="c" size="1" constant="true"/></listOfCompartments>
    <listOfSpecies>
      <species id="S1" compartment="c" initialAmount="10" hasOnlySubstanceUnits="true" boundaryCondition="false" constant="false"/>
      <species id="S2" compartment="c" initialAmount="0" hasOnlySubstanceUnits="true" boundaryCondition="false" constant="false"/>
    </listOfSpecies>
    <listOfInitialAssignments>
      <initialAssignment symbol="S2"><math xmlns="http://www.w3.org/1998/Math/MathML"><apply><times/><cn>3</cn><ci>R1</ci></apply></math></initialAssignment>
    </listOfInitialAssignments>
    <listOfReactions>
      <reaction id="R1" reversible="false" fast="false">
        <listOfReactants><speciesReference species="S1" stoichiometry="1" constant="true"/></listOfReactants>
        <kineticLaw><math xmlns="http://www.w3.org/1998/Math/MathML"><apply><times/><cn>0.5</cn><ci>S1</ci></apply></math></kineticLaw>
      </reaction>
    </listOfReactions>
  </model>
</sbml>"""
    path_rxn = _write_sbml(tmp_path, "ia_rxn", xml_rxn)
    rr_rxn = roadrunner.RoadRunner(path_rxn).simulate(0, 2.0, 21, ["time", "S1", "S2"])
    bng_rxn = bionetgen.from_sbml(path_rxn).simulate(
        method="ode", t_end=2.0, n_steps=20
    )
    np.testing.assert_allclose(
        bng_rxn.observables["S1"], rr_rxn[:, 1], rtol=1e-4, atol=1e-5
    )
    np.testing.assert_allclose(
        bng_rxn.observables["S2"], rr_rxn[:, 2], rtol=1e-4, atol=1e-5
    )


def test_sbml_l3_2d_compartment_bimolecular_reactions_generate_and_match_roadrunner(
    tmp_path: Path,
) -> None:
    """ATOM-PARSE-NEW-1: L3 Core 2D compartments without outside must not drop bimolecular reactions."""
    # Case 1: 3D + 2D -> 2D (amount species)
    xml_3d_2d = """<?xml version="1.0" encoding="UTF-8"?>
<sbml xmlns="http://www.sbml.org/sbml/level3/version2/core" level="3" version="2">
  <model id="dim2_bimol">
    <listOfCompartments>
      <compartment id="ext" spatialDimensions="3" size="5" constant="true"/>
      <compartment id="mem" spatialDimensions="2" size="2" constant="true"/>
    </listOfCompartments>
    <listOfSpecies>
      <species id="L" compartment="ext" initialAmount="20" hasOnlySubstanceUnits="true" boundaryCondition="false" constant="false"/>
      <species id="R" compartment="mem" initialAmount="10" hasOnlySubstanceUnits="true" boundaryCondition="false" constant="false"/>
      <species id="LR" compartment="mem" initialAmount="0" hasOnlySubstanceUnits="true" boundaryCondition="false" constant="false"/>
    </listOfSpecies>
    <listOfReactions>
      <reaction id="R1" reversible="false">
        <listOfReactants>
          <speciesReference species="L" stoichiometry="1" constant="true"/>
          <speciesReference species="R" stoichiometry="1" constant="true"/>
        </listOfReactants>
        <listOfProducts>
          <speciesReference species="LR" stoichiometry="1" constant="true"/>
        </listOfProducts>
        <kineticLaw><math xmlns="http://www.w3.org/1998/Math/MathML"><apply><times/><cn>0.05</cn><ci>L</ci><ci>R</ci></apply></math></kineticLaw>
      </reaction>
    </listOfReactions>
  </model>
</sbml>"""
    path1 = _write_sbml(tmp_path, "dim2_3d_2d", xml_3d_2d)
    rr1 = roadrunner.RoadRunner(path1).simulate(0, 5.0, 51, ["time", "L", "R", "LR"])
    m1 = bionetgen.from_sbml(path1)
    r1 = m1.simulate(method="ode", t_end=5.0, n_steps=50)
    np.testing.assert_allclose(r1.observables["L"], rr1[:, 1], rtol=1e-3, atol=1e-4)
    np.testing.assert_allclose(r1.observables["R"], rr1[:, 2], rtol=1e-3, atol=1e-4)
    np.testing.assert_allclose(r1.observables["LR"], rr1[:, 3], rtol=1e-3, atol=1e-4)

    # Case 2: 2D + 2D -> 2D across two disconnected 2D compartments with concentration species
    xml_2d_2d = """<?xml version="1.0" encoding="UTF-8"?>
<sbml xmlns="http://www.sbml.org/sbml/level3/version2/core" level="3" version="2">
  <model id="dim2_2d_2d">
    <listOfCompartments>
      <compartment id="m1" spatialDimensions="2" size="2" constant="true"/>
      <compartment id="m2" spatialDimensions="2" size="4" constant="true"/>
    </listOfCompartments>
    <listOfSpecies>
      <species id="A" compartment="m1" initialConcentration="5" hasOnlySubstanceUnits="false" boundaryCondition="false" constant="false"/>
      <species id="B" compartment="m2" initialConcentration="3" hasOnlySubstanceUnits="false" boundaryCondition="false" constant="false"/>
      <species id="AB" compartment="m2" initialConcentration="0" hasOnlySubstanceUnits="false" boundaryCondition="false" constant="false"/>
    </listOfSpecies>
    <listOfReactions>
      <reaction id="R1" reversible="false">
        <listOfReactants>
          <speciesReference species="A" stoichiometry="1" constant="true"/>
          <speciesReference species="B" stoichiometry="1" constant="true"/>
        </listOfReactants>
        <listOfProducts>
          <speciesReference species="AB" stoichiometry="1" constant="true"/>
        </listOfProducts>
        <kineticLaw><math xmlns="http://www.w3.org/1998/Math/MathML"><apply><times/><cn>0.2</cn><ci>A</ci><ci>B</ci><ci>m2</ci></apply></math></kineticLaw>
      </reaction>
    </listOfReactions>
  </model>
</sbml>"""
    path2 = _write_sbml(tmp_path, "dim2_2d_2d", xml_2d_2d)
    rr2 = roadrunner.RoadRunner(path2).simulate(0, 5.0, 51, ["time", "A", "B", "AB"])
    m2 = bionetgen.from_sbml(path2)
    r2 = m2.simulate(method="ode", t_end=5.0, n_steps=50)
    np.testing.assert_allclose(r2.observables["A"], rr2[:, 1], rtol=1e-3, atol=1e-4)
    np.testing.assert_allclose(r2.observables["B"], rr2[:, 2], rtol=1e-3, atol=1e-4)
    np.testing.assert_allclose(r2.observables["AB"], rr2[:, 3], rtol=1e-3, atol=1e-4)

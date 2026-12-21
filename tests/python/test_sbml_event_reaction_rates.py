"""SBML reaction identifiers in event math denote instantaneous kinetic laws."""

import math

import numpy as np
import pytest

from bionetgen.atomizer.modern import Atomizer
from bionetgen.model import load


@pytest.mark.parametrize(
    "lhs, threshold, rhs, delay, capture",
    [
        ("J", 1, "<cn>0.5</cn>", 0, True),
        ("A", 2, "<ci>J</ci>", 0, True),
        ("A", 2, "<ci>J</ci>", 0.3, True),
        ("A", 2, "<ci>J</ci>", 0.3, False),
    ],
)
def test_event_reads_reaction_rate(tmp_path, lhs, threshold, rhs, delay, capture):
    # The local k shadows the global k. J = A/2 reaches 1 when A reaches 2.
    lag = (
        f'<delay><math xmlns="http://www.w3.org/1998/Math/MathML"><cn>{delay}</cn></math></delay>'
        if delay
        else ""
    )
    xml = f"""<sbml xmlns="http://www.sbml.org/sbml/level3/version2/core" level="3" version="2">
      <model id="decay">
        <listOfCompartments><compartment id="V" size="1" constant="true"/></listOfCompartments>
        <listOfSpecies><species id="A" compartment="V" initialAmount="4"
          hasOnlySubstanceUnits="true" boundaryCondition="false" constant="false"/></listOfSpecies>
        <listOfParameters>
          <parameter id="k" value="3" constant="true"/>
          <parameter id="J_rate" value="9" constant="true"/>
        </listOfParameters>
        <listOfReactions><reaction id="J" reversible="false">
          <listOfReactants><speciesReference species="A" stoichiometry="1" constant="true"/></listOfReactants>
          <kineticLaw><math xmlns="http://www.w3.org/1998/Math/MathML">
            <apply><times/><ci>k</ci><ci>A</ci></apply></math>
            <listOfLocalParameters><localParameter id="k" value="0.5"/></listOfLocalParameters>
          </kineticLaw>
        </reaction></listOfReactions>
        <listOfEvents><event id="reset" useValuesFromTriggerTime="{str(capture).lower()}">
          <trigger persistent="true" initialValue="true">
            <math xmlns="http://www.w3.org/1998/Math/MathML">
              <apply><lt/><ci>{lhs}</ci><cn>{threshold}</cn></apply>
            </math>
          </trigger>{lag}
          <listOfEventAssignments><eventAssignment variable="A">
            <math xmlns="http://www.w3.org/1998/Math/MathML">{rhs}</math>
          </eventAssignment></listOfEventAssignments>
        </event></listOfEvents>
      </model>
    </sbml>"""
    result = Atomizer(atomize=False, quiet_mode=True).atomize(xml)
    assert result.success, result.error
    path = tmp_path / "decay.bngl"
    path.write_text(result.bngl)
    actual = load(str(path)).simulate(
        method="ode", t_end=3, n_steps=60, rtol=1e-10, atol=1e-13
    )
    times = np.linspace(0, 3, 61)
    execution = 2 * math.log(2) + delay
    reset = 0.5 if lhs == "J" else math.exp(-0.5 * (0 if capture else delay))
    expected = np.where(
        times < execution,
        4 * np.exp(-0.5 * times),
        reset * np.exp(-0.5 * (times - execution)),
    )
    np.testing.assert_allclose(
        actual.observables["A_amt"], expected, rtol=1e-7, atol=1e-9
    )

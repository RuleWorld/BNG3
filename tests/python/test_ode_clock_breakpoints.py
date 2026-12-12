"""An analytic short pulse must not disappear between adaptive solver steps."""

from __future__ import annotations

from pathlib import Path

import pytest

import bionetgen

BNGL = """begin model
begin parameters
 on 0.501
 off 0.503
end parameters
begin molecule types
 X()
end molecule types
begin seed species
 X() 0
end seed species
begin observables
 Molecules Xn X()
end observables
begin functions
 lower(x) = x >= on
 pulse() = if(CONDITION, 500, 0)
end functions
begin reaction rules
 0 -> X() pulse()
end reaction rules
end model
"""

TIME = """<csymbol encoding="text"
  definitionURL="http://www.sbml.org/sbml/symbols/time">time</csymbol>"""

SBML = f"""<sbml xmlns="http://www.sbml.org/sbml/level3/version2/core"
  level="3" version="2">
  <model id="short_pulse">
    <listOfCompartments>
      <compartment id="V" size="2" spatialDimensions="3" constant="true"/>
    </listOfCompartments>
    <listOfSpecies>
      <species id="X" compartment="V" initialAmount="0"
        hasOnlySubstanceUnits="true" boundaryCondition="false" constant="false"/>
    </listOfSpecies>
    <listOfParameters>
      <parameter id="on" value="0.501" constant="true"/>
      <parameter id="off" value="0.503" constant="true"/>
    </listOfParameters>
    <listOfReactions>
      <reaction id="r" reversible="false">
        <listOfProducts>
          <speciesReference species="X" stoichiometry="1" constant="true"/>
        </listOfProducts>
        <kineticLaw>
          <math xmlns="http://www.w3.org/1998/Math/MathML">
            <piecewise>
              <piece>
                <cn>500</cn>
                <apply><and/>
                  <apply><geq/>{TIME}<ci>on</ci></apply>
                  <apply><lt/>{TIME}<ci>off</ci></apply>
                </apply>
              </piece>
              <otherwise><cn>0</cn></otherwise>
            </piecewise>
          </math>
        </kineticLaw>
      </reaction>
    </listOfReactions>
  </model>
</sbml>
"""


def _endpoint(model, observable: str, n_steps: int = 10) -> float:
    result = model.simulate(
        method="ode", t_end=2, n_steps=n_steps, rtol=1e-9, atol=1e-12
    )
    return float(result.observables[observable][-1])


@pytest.mark.parametrize(
    "condition",
    [
        "(time() >= on) && (time() < off)",
        "((time() - 0.5) >= (on - 0.5)) && ((time() - 0.5) < (off - 0.5))",
        "lower(time()) && (off > time())",
        "(2 * time() > 2 * on) && ((time() + 1) <= (off + 1))",
    ],
)
@pytest.mark.parametrize("n_steps", [1, 100])
def test_clock_conditional_pulse_is_not_skipped(
    tmp_path: Path, condition: str, n_steps: int
) -> None:
    path = tmp_path / "pulse.bngl"
    path.write_text(BNGL.replace("CONDITION", condition), encoding="utf-8")
    assert _endpoint(bionetgen.load(path), "Xn", n_steps) == pytest.approx(1, abs=1e-6)


def test_imported_clock_breakpoints_follow_parameter_edits(tmp_path: Path) -> None:
    path = tmp_path / "pulse.xml"
    path.write_text(SBML, encoding="utf-8")
    model = bionetgen.from_sbml(str(path))
    assert _endpoint(model, "X_amt") == pytest.approx(1, abs=1e-6)
    model.set_parameter("on", 0.721)
    model.set_parameter("off", 0.723)
    assert _endpoint(model, "X_amt") == pytest.approx(1, abs=1e-6)


def test_imported_clock_breakpoints_use_affine_comparison(tmp_path: Path) -> None:
    shifted = f"<apply><minus/>{TIME}<cn>0.5</cn></apply>"
    source = (
        SBML.replace(TIME, shifted)
        .replace("<ci>on</ci>", "<cn>0.001</cn>")
        .replace("<ci>off</ci>", "<cn>0.003</cn>")
    )
    path = tmp_path / "shifted.xml"
    path.write_text(source, encoding="utf-8")
    assert _endpoint(bionetgen.from_sbml(str(path)), "X_amt") == pytest.approx(
        1, abs=1e-6
    )


def test_imported_clock_breakpoints_use_assignment_rules(tmp_path: Path) -> None:
    math = 'xmlns="http://www.w3.org/1998/Math/MathML"'
    rules = f"""<listOfRules>
      <assignmentRule variable="on"><math {math}><cn>.501</cn></math></assignmentRule>
      <assignmentRule variable="off"><math {math}><cn>.503</cn></math></assignmentRule>
    </listOfRules>"""
    source = (
        SBML.replace('value="0.501" constant="true"', 'value="0.3" constant="false"')
        .replace('value="0.503" constant="true"', 'value="0.4" constant="false"')
        .replace("<listOfReactions>", rules + "<listOfReactions>")
    )
    path = tmp_path / "assigned.xml"
    path.write_text(source, encoding="utf-8")
    assert _endpoint(bionetgen.from_sbml(str(path)), "X_amt") == pytest.approx(
        1, abs=1e-6
    )


def test_continue_at_strict_pulse_onset(tmp_path: Path) -> None:
    condition = "(time() > on) && (time() < off)"
    path = tmp_path / "strict.bngl"
    path.write_text(BNGL.replace("CONDITION", condition), encoding="utf-8")
    model = bionetgen.load(path)
    first = model.simulate(t_end=0.501, n_steps=1, rtol=1e-9, atol=1e-12)
    assert first.observables["Xn"][-1] == pytest.approx(0, abs=1e-8)
    second = model.simulate(
        t_start=0.501,
        t_end=2,
        n_steps=1,
        rtol=1e-9,
        atol=1e-12,
        continue_simulation=True,
    )
    assert second.observables["Xn"][-1] == pytest.approx(1, abs=1e-6)


def test_dae_solver_schedules_affine_clock_breakpoints() -> None:
    from bionetgen import _bionetgen_cpp as cpp

    source = (
        BNGL.replace("CONDITION", "(time() > on) && (time() < off)")
        .replace(" X()\nend molecule types", " X()\n Z()\nend molecule types")
        .replace(" X() 0\nend seed species", " X() 0\n Z() 0\nend seed species")
        .replace(" Molecules Xn X()", " Molecules Xn X()\n Molecules Zn Z()")
    )
    native = cpp.parse_string(source)
    network = cpp.generate_network(native)
    result = cpp.simulate_ode(
        native,
        network,
        algebraic_rules=[("Zn", "Zn - 2 * Xn")],
        t_end=2,
        n_steps=1,
        rtol=1e-9,
        atol=1e-12,
    )
    assert result["observables"]["Xn"][-1] == pytest.approx(1, abs=1e-6)
    assert result["observables"]["Zn"][-1] == pytest.approx(2, abs=1e-6)

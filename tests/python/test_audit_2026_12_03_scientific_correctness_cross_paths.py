"""Regression tests for the 2026-12-03 cross-paths scientific correctness audit (CR-01..CR-08)."""

from __future__ import annotations

import math
import os
from pathlib import Path
import shutil
import subprocess

import bionetgen
from bionetgen import _bionetgen_cpp as cpp
from bionetgen.atomizer.modern.math_builtins import (
    evaluate_math_builtin,
    evaluate_real_root,
)
import numpy as np
import pytest

BASE = """begin model
begin molecule types
  X()
  Z()
end molecule types
begin seed species
  X() 0
  Z() 2
end seed species
begin observables
  Molecules N X()
  Molecules Zn Z()
end observables
{body}
end model
"""

CLOCK = (
    '<csymbol encoding="text" '
    'definitionURL="http://www.sbml.org/sbml/symbols/time">clock</csymbol>'
)


def _native(source: str):
    model = cpp.parse_string(source)
    return model, cpp.generate_network(model)


def _find_native_cli() -> Path | None:
    env_cli = os.environ.get("BNG3_NATIVE_CLI")
    if env_cli and Path(env_cli).is_file():
        return Path(env_cli).resolve()
    repo_root = Path(__file__).resolve().parents[2]
    for candidate in (
        repo_root / "build" / "cpp" / "bng_cpp",
        repo_root / "build" / "cpp" / "bng_cpp.exe",
        repo_root / "build" / "cpp" / "Release" / "bng_cpp.exe",
    ):
        if candidate.is_file():
            return candidate
    found = shutil.which("bng_cpp")
    if found:
        return Path(found).resolve()
    return None


def _run_cli(path: Path, expect_success: bool = True) -> subprocess.CompletedProcess:
    cli = _find_native_cli()
    assert cli is not None, "bng_cpp CLI executable not found"
    result = subprocess.run(
        [str(cli), path.name],
        cwd=path.parent,
        capture_output=True,
        text=True,
        timeout=30,
    )
    if expect_success:
        assert result.returncode == 0, result.stdout + result.stderr
    return result


def _validate_sbml_if_libsbml_available(xml: str) -> None:
    try:
        import libsbml  # type: ignore
    except ImportError:
        return
    document = libsbml.readSBMLFromString(xml)
    document.checkConsistency()
    errors = [
        document.getError(i).getMessage()
        for i in range(document.getNumErrors())
        if document.getError(i).getSeverity() >= libsbml.LIBSBML_SEV_ERROR
    ]
    assert not errors, errors


def _write_sbml(tmp_path: Path, xml: str, filename: str = "model.xml") -> Path:
    _validate_sbml_if_libsbml_available(xml)
    path = tmp_path / filename
    path.write_text(xml, encoding="utf-8")
    return path


def _sbml_birth_xml(
    mathml: str,
    declarations: str = "",
    reference: str | None = None,
    extra_species: str = "",
    initial_x: float = 0.0,
    reactants_xml: str = "",
    products_xml: str | None = None,
    modifiers_xml: str = "",
    local_params_xml: str = "",
) -> str:
    reference = reference or 'species="X" stoichiometry="1" constant="true"'
    if products_xml is None:
        products_xml = (
            f"<listOfProducts><speciesReference {reference}/></listOfProducts>"
        )
    return f"""<?xml version="1.0" encoding="UTF-8"?>
<sbml xmlns="http://www.sbml.org/sbml/level3/version2/core" level="3" version="2">
 <model id="birth_model">
  <listOfCompartments>
   <compartment id="cell" size="1" spatialDimensions="3" constant="true"/>
  </listOfCompartments>
  <listOfSpecies>
   <species id="X" compartment="cell" initialAmount="{initial_x}" hasOnlySubstanceUnits="true"
            boundaryCondition="false" constant="false"/>
   {extra_species}
  </listOfSpecies>
  {declarations}
  <listOfReactions>
   <reaction id="birth" reversible="false">
    {reactants_xml}
    {products_xml}
    {modifiers_xml}
    <kineticLaw>
     <math xmlns="http://www.w3.org/1998/Math/MathML">{mathml}</math>
     {local_params_xml}
    </kineticLaw>
   </reaction>
  </listOfReactions>
 </model>
</sbml>
"""


def _run_sbml_samples(
    path: Path, consumer: str, species_col: int = 1, species_obs: str = "X_amt"
):
    if consumer == "atomizer":
        return (
            bionetgen.from_sbml(str(path))
            .simulate(t_end=1, n_steps=1, rtol=1e-10, atol=1e-12)
            .observables[species_obs]
        )
    driver = path.with_name("driver.bngl")
    driver.write_text(
        f'readFile({{file=>"{path.name}"}})\n'
        'simulate({method=>"ode",t_end=>1,n_steps=>1,rtol=>1e-10,atol=>1e-12})\n',
        encoding="utf-8",
    )
    _run_cli(driver)
    data = np.loadtxt(driver.with_suffix(".cdat"))
    return data[:, species_col]


# ---------------------------------------------------------------------------
# CR-01: Dynamic assignment-controlled stoichiometry in native SBML import
# ---------------------------------------------------------------------------


@pytest.mark.parametrize("consumer", ["native", "atomizer"])
@pytest.mark.parametrize(
    "dynamic", [False, True], ids=["static-control", "dynamic-product"]
)
def test_cr01_product_species_reference_assignment_stoichiometry(
    tmp_path, consumer, dynamic
):
    if dynamic:
        declarations = f"""
<listOfRules><assignmentRule variable="nu">
 <math xmlns="http://www.w3.org/1998/Math/MathML"><apply><plus/><cn>2</cn>{CLOCK}</apply></math>
</assignmentRule></listOfRules>"""
        reference = 'id="nu" species="X" stoichiometry="1" constant="false"'
        expected = 2.5  # integral of 2 + t over [0, 1]
    else:
        declarations = ""
        reference = 'id="nu" species="X" stoichiometry="2" constant="true"'
        expected = 2.0
    path = _write_sbml(tmp_path, _sbml_birth_xml("<cn>1</cn>", declarations, reference))
    actual = float(_run_sbml_samples(path, consumer)[-1])
    assert actual == pytest.approx(expected, rel=2e-7)


@pytest.mark.parametrize("consumer", ["native", "atomizer"])
def test_cr01_reactant_species_reference_assignment_stoichiometry(tmp_path, consumer):
    declarations = f"""
<listOfRules><assignmentRule variable="nu">
 <math xmlns="http://www.w3.org/1998/Math/MathML"><apply><plus/><cn>2</cn>{CLOCK}</apply></math>
</assignmentRule></listOfRules>"""
    xml = _sbml_birth_xml(
        "<cn>1</cn>",
        declarations=declarations,
        initial_x=10.0,
        reactants_xml=(
            '<listOfReactants><speciesReference id="nu" species="X" '
            'stoichiometry="1" constant="false"/></listOfReactants>'
        ),
        products_xml="",
    )
    path = _write_sbml(tmp_path, xml)
    # X(1) = 10 - integral_0^1 (2 + t) dt = 7.5
    actual = float(_run_sbml_samples(path, consumer)[-1])
    assert actual == pytest.approx(7.5, rel=2e-7)


# ---------------------------------------------------------------------------
# CR-02: Hybrid generation preserves stoichiometric Species observables
# ---------------------------------------------------------------------------

HPP_MODEL = """begin model
{option}
begin molecule types
  A()
  B()
  C()
  D()
end molecule types
begin seed species
  A() 5
  B() 3
  C() 2
end seed species
begin observables
  Species LacksA A()==0
  Species HasA A()==1
  Molecules AmountA A()
end observables
begin reaction rules
  C() -> D() 1
end reaction rules
{mapping}
end model
"""


@pytest.mark.parametrize("method", ["ode", "nfcore", "nfnext"])
@pytest.mark.parametrize(
    "target,unique",
    [("", False), ("B", False), ("B", True), ("A", False), ("A", True)],
    ids=["unmapped-control", "map-B", "map-B-unique", "map-A", "map-A-unique"],
)
def test_cr02_hpp_observables_preserve_physical_species(
    tmp_path, method, target, unique
):
    option = 'setOption("SpeciesObservables","CountUnique")' if unique else ""
    mapping = (
        f"begin population maps\n  {target}() -> Pop() 1000\nend population maps"
        if target
        else ""
    )
    path = tmp_path / "population.bngl"
    path.write_text(
        HPP_MODEL.format(option=option, mapping=mapping)
        + ("\ngenerate_hybrid_model({overwrite=>1})\n" if target else ""),
        encoding="utf-8",
    )
    if target:
        bionetgen.load(str(path)).execute()
        path = path.with_name("population_hpp.bngl")
    result = bionetgen.load(str(path)).simulate(
        method=method, t_end=1, n_steps=1, seed=42
    )
    observations = np.array(
        [result.observables[k] for k in ("LacksA", "HasA", "AmountA")]
    )
    np.testing.assert_allclose(observations, np.full((3, 2), 5.0), rtol=0, atol=1e-10)


@pytest.mark.parametrize("method", ["ode", "nfcore", "nfnext"])
@pytest.mark.parametrize("unique", [False, True], ids=["CountAll", "CountUnique"])
def test_cr02_mixed_particle_and_population_state_preserves_observables(
    tmp_path, method, unique
):
    option = 'setOption("SpeciesObservables","CountUnique")' if unique else ""
    # Hybrid model containing both particle A() (2 copies) and population proxy Pop() (3 copies)
    # plus particles B() (3 copies) and C() (2 copies), with slow mapping A() -> Pop().
    source = f"""begin model
{option}
begin molecule types
  A()
  B()
  C()
  Pop() population
end molecule types
begin seed species
  A() 2
  Pop() 3
  B() 3
  C() 2
end seed species
begin observables
  Species LacksA A()==0
  Species HasA A()==1 Pop()
  Molecules AmountA A() Pop()
end observables
begin reaction rules
  _MapA: A() -> Pop() 0.5
end reaction rules
end model
"""
    path = tmp_path / "mixed_hpp.bngl"
    path.write_text(source, encoding="utf-8")
    result = bionetgen.load(str(path)).simulate(
        method=method, t_end=1, n_steps=2, seed=7
    )
    for key in ("LacksA", "HasA", "AmountA"):
        np.testing.assert_allclose(
            result.observables[key], np.full(3, 5.0), rtol=0, atol=1e-10
        )


# ---------------------------------------------------------------------------
# CR-03: Distinct event deadlines must not collapse into priority ties
# ---------------------------------------------------------------------------


def _event_block(name: str, delay: float, priority: int, assignment: str) -> str:
    return f""" event "{name}"
 trigger: time >= 0
 initial_value: false
 persistent: true
 use_values_from_trigger_time: false
 delay: {delay}
 priority: {priority}
 assignment: N = {assignment}
 end event
"""


@pytest.mark.parametrize("solver", ["cvode", "ida"])
@pytest.mark.parametrize(
    "delay,expected",
    [(0.0, [21, 21]), (5e-13, [1, 12]), (2e-12, [1, 12])],
    ids=["exact-tie-control", "short-delay", "longer-delay-control"],
)
def test_cr03_priority_only_orders_simultaneous_events(solver, delay, expected):
    events = _event_block("first", 0, 1, "10*N+1") + _event_block(
        "second", delay, 2, "10*N+2"
    )
    model, network = _native(
        BASE.format(body=f"begin bng3_events version 1\n{events}end bng3_events")
    )
    options = {"algebraic_rules": [("Zn", "Zn - 2")]} if solver == "ida" else {}
    result = cpp.simulate_ode(
        model, network, t_end=1, n_steps=1, rtol=1e-10, atol=1e-12, **options
    )
    np.testing.assert_array_equal(result["observables"]["N"], expected)


@pytest.mark.parametrize("solver", ["cvode", "ida"])
def test_cr03_distinct_positive_delayed_deadlines_preserve_chronology(solver):
    events = _event_block("earlier", 1e-13, 1, "10*N+1") + _event_block(
        "later", 5e-13, 2, "10*N+2"
    )
    model, network = _native(
        BASE.format(body=f"begin bng3_events version 1\n{events}end bng3_events")
    )
    options = {"algebraic_rules": [("Zn", "Zn - 2")]} if solver == "ida" else {}
    result = cpp.simulate_ode(
        model,
        network,
        t_end=1,
        sample_times=[0.0, 3e-13, 1.0],
        rtol=1e-10,
        atol=1e-12,
        **options,
    )
    np.testing.assert_array_equal(result["observables"]["N"], [0.0, 1.0, 12.0])


# ---------------------------------------------------------------------------
# CR-04: PLA clock-origin invariance in exact-stochastic and leap paths
# ---------------------------------------------------------------------------


@pytest.mark.parametrize(
    "origin", [0.0, 1e16], ids=["zero-origin-control", "shifted-origin"]
)
def test_cr04_exact_pla_birth_is_poisson_at_either_clock_origin(origin):
    model, network = _native(
        BASE.format(body="begin reaction rules\n  0 -> X() 2\nend reaction rules")
    )
    counts = np.array(
        [
            cpp.simulate_pla(
                model,
                network,
                t_start=origin,
                t_end=origin + 2.0,
                n_steps=1,
                seed=seed,
                config_str="fEuler|pre-eps:sb|apx1=10,gg1=100",
            )["observables"]["N"][-1]
            for seed in range(1, 513)
        ]
    )
    high = int(np.count_nonzero(counts >= 12))
    assert high < 9


def test_cr04_pla_leap_path_invariant_under_clock_origin_shift():
    model, network = _native(
        BASE.format(body="begin reaction rules\n  0 -> X() 200\nend reaction rules")
    )
    ref = cpp.simulate_pla(
        model,
        network,
        t_start=0.0,
        t_end=2.0,
        n_steps=4,
        seed=123,
        config_str="fEuler|fixed|tau=0.05,apx1=1,gg1=1",
    )["observables"]["N"]
    shifted = cpp.simulate_pla(
        model,
        network,
        t_start=1e16,
        t_end=1e16 + 2.0,
        n_steps=4,
        seed=123,
        config_str="fEuler|fixed|tau=0.05,apx1=1,gg1=1",
    )["observables"]["N"]
    np.testing.assert_array_equal(shifted, ref)


# ---------------------------------------------------------------------------
# CR-05: Continuation preserves explicit small parameter and species edits
# ---------------------------------------------------------------------------


@pytest.mark.parametrize(
    "replacement,expected",
    [(None, 1.5), (5e-13, 1.0), (0.0, 0.5), (2e-12, 2.5)],
    ids=[
        "no-edit-control",
        "small-edit",
        "restore-original-value",
        "larger-edit-control",
    ],
)
def test_cr05_continue_respects_parameter_replacement_after_event(
    replacement, expected
):
    source = BASE.format(body="""begin reaction rules
  0 -> X() p*1e12
end reaction rules
begin bng3_events version 1
 event "replace_p"
 trigger: time >= 0.5
 initial_value: true
 persistent: true
 use_values_from_trigger_time: false
 assignment: p = 1e-12
 end event
end bng3_events""").replace(
        "begin model", "begin model\nbegin parameters\n  p 0\nend parameters"
    )
    model, network = _native(source)
    start = cpp.simulate_ode(model, network, t_end=1, n_steps=2, rtol=1e-10, atol=1e-12)
    assert start["observables"]["N"][-1] == pytest.approx(0.5, rel=2e-7)
    if replacement is not None:
        model.set_parameter("p", replacement)
    end = cpp.simulate_ode(
        model,
        network,
        t_start=1,
        t_end=2,
        n_steps=2,
        continue_simulation=True,
        rtol=1e-10,
        atol=1e-12,
    )
    assert end["observables"]["N"][-1] == pytest.approx(expected, rel=2e-7)


@pytest.mark.parametrize(
    "amount", [5e-13, 2e-12], ids=["small-edit", "larger-edit-control"]
)
def test_cr05_continue_preserves_explicit_small_concentration_cli(tmp_path, amount):
    path = tmp_path / "concentration.bngl"
    path.write_text(
        BASE.format(body="") + f"""
begin actions
  simulate({{method=>"ode",t_end=>1,n_steps=>1,suffix=>"first"}})
  setConcentration("X()", {amount})
  simulate({{method=>"ode",continue=>1,t_start=>1,t_end=>2,n_steps=>1,suffix=>"second"}})
end actions
""",
        encoding="utf-8",
    )
    _run_cli(path)
    end = np.loadtxt(path.with_name("concentration_second.gdat"))
    actual = float(end[-1, 1] if end.ndim == 2 else end[1])
    assert actual == pytest.approx(amount, rel=1e-8, abs=0)


def test_cr05_one_species_edit_preserves_untouched_species_trajectory(tmp_path):
    path = tmp_path / "multispecies.bngl"
    path.write_text(
        """begin model
begin molecule types
  X()
  Y()
end molecule types
begin seed species
  X() 0
  Y() 10
end seed species
begin observables
  Molecules Xobs X()
  Molecules Yobs Y()
end observables
begin reaction rules
  Y() -> 0 1
end reaction rules
end model
begin actions
  generate_network({overwrite=>1})
  simulate({method=>"ode",t_end=>1,n_steps=>1,rtol=>1e-10,atol=>1e-12,suffix=>"first"})
  setConcentration("X()", 5e-13)
  simulate({method=>"ode",continue=>1,t_start=>1,t_end=>2,n_steps=>1,rtol=>1e-10,atol=>1e-12,suffix=>"second"})
end actions
""",
        encoding="utf-8",
    )
    bionetgen.load(str(path)).execute()
    seg1 = np.loadtxt(path.with_name("multispecies_first.gdat"))
    seg2 = np.loadtxt(path.with_name("multispecies_second.gdat"))
    seg1_last = seg1[-1] if seg1.ndim == 2 else seg1
    seg2_last = seg2[-1] if seg2.ndim == 2 else seg2
    assert float(seg1_last[2]) == pytest.approx(10.0 * math.exp(-1.0), rel=1e-7)
    assert float(seg2_last[1]) == pytest.approx(5e-13, rel=1e-8, abs=0)
    assert float(seg2_last[2]) == pytest.approx(10.0 * math.exp(-2.0), rel=1e-7)


# ---------------------------------------------------------------------------
# CR-06: SBML user identifier named 'time' stays distinct from simulation clock
# ---------------------------------------------------------------------------


@pytest.mark.parametrize("consumer", ["native", "atomizer"])
@pytest.mark.parametrize(
    "parameter", ["time", "p"], ids=["collision", "renamed-control"]
)
def test_cr06_sbml_global_parameter_time_distinct_from_clock(
    tmp_path, consumer, parameter
):
    declarations = (
        f'<listOfParameters><parameter id="{parameter}" value="3" constant="true"/>'
        "</listOfParameters>"
    )
    path = _write_sbml(
        tmp_path,
        _sbml_birth_xml(
            f"<apply><plus/><ci>{parameter}</ci>{CLOCK}</apply>", declarations
        ),
    )
    actual = float(_run_sbml_samples(path, consumer)[-1])
    assert actual == pytest.approx(3.5, rel=2e-7)


@pytest.mark.parametrize("consumer", ["native", "atomizer"])
@pytest.mark.parametrize(
    "parameter", ["time", "p"], ids=["local-collision", "local-control"]
)
def test_cr06_sbml_local_parameter_time_distinct_from_clock(
    tmp_path, consumer, parameter
):
    local_params = (
        f'<listOfLocalParameters><localParameter id="{parameter}" value="3"/>'
        "</listOfLocalParameters>"
    )
    path = _write_sbml(
        tmp_path,
        _sbml_birth_xml(
            f"<apply><plus/><ci>{parameter}</ci>{CLOCK}</apply>",
            local_params_xml=local_params,
        ),
    )
    actual = float(_run_sbml_samples(path, consumer)[-1])
    assert actual == pytest.approx(3.5, rel=2e-7)


@pytest.mark.parametrize("consumer", ["native", "atomizer"])
@pytest.mark.parametrize(
    "sp_id", ["time", "Sref"], ids=["species-collision", "species-control"]
)
def test_cr06_sbml_species_time_distinct_from_clock(tmp_path, consumer, sp_id):
    extra_species = (
        f'<species id="{sp_id}" compartment="cell" initialAmount="3" '
        'hasOnlySubstanceUnits="true" boundaryCondition="true" constant="true"/>'
    )
    modifiers_xml = f'<listOfModifiers><modifierSpeciesReference species="{sp_id}"/></listOfModifiers>'
    path = _write_sbml(
        tmp_path,
        _sbml_birth_xml(
            f"<apply><plus/><ci>{sp_id}</ci>{CLOCK}</apply>",
            extra_species=extra_species,
            modifiers_xml=modifiers_xml,
        ),
    )
    actual = float(_run_sbml_samples(path, consumer)[-1])
    assert actual == pytest.approx(3.5, rel=2e-7)


# ---------------------------------------------------------------------------
# CR-07: Real odd roots of negative radicands across native and Atomizer
# ---------------------------------------------------------------------------


@pytest.mark.parametrize("consumer", ["native", "atomizer"])
@pytest.mark.parametrize(
    "sign", [-1, 1], ids=["negative-root", "positive-root-control"]
)
def test_cr07_constant_odd_root_preserves_kinetic_law_branch(tmp_path, consumer, sign):
    root = (
        f'<apply><root/><degree><cn type="integer">3</cn></degree>'
        f'<cn type="integer">{sign * 8}</cn></apply>'
    )
    law = f"""<piecewise>
 <piece><cn>5</cn><apply><lt/>{root}<cn type="integer">-1</cn></apply></piece>
 <otherwise><cn>1</cn></otherwise>
</piecewise>"""
    path = _write_sbml(tmp_path, _sbml_birth_xml(law))
    expected = 5.0 if sign < 0 else 1.0
    actual = float(_run_sbml_samples(path, consumer)[-1])
    assert actual == pytest.approx(expected, rel=2e-7)


@pytest.mark.parametrize("consumer", ["native", "atomizer"])
def test_cr07_state_dependent_negative_odd_root_matches_analytic_integral(
    tmp_path, consumer
):
    # Y(t) = t (from 0 -> Y at rate 1), dX/dt = -root(3, -(Y + 1)) = (t + 1)^(1/3).
    # Exact integral over [0, 1]: (3/4) * (2^(4/3) - 1).
    xml = """<?xml version="1.0" encoding="UTF-8"?>
<sbml xmlns="http://www.sbml.org/sbml/level3/version2/core" level="3" version="2">
 <model id="state_odd_root">
  <listOfCompartments>
   <compartment id="cell" size="1" spatialDimensions="3" constant="true"/>
  </listOfCompartments>
  <listOfSpecies>
   <species id="X" compartment="cell" initialAmount="0" hasOnlySubstanceUnits="true"
            boundaryCondition="false" constant="false"/>
   <species id="Y" compartment="cell" initialAmount="0" hasOnlySubstanceUnits="true"
            boundaryCondition="false" constant="false"/>
  </listOfSpecies>
  <listOfReactions>
   <reaction id="drive_y" reversible="false">
    <listOfProducts><speciesReference species="Y" stoichiometry="1" constant="true"/></listOfProducts>
    <kineticLaw><math xmlns="http://www.w3.org/1998/Math/MathML"><cn>1</cn></math></kineticLaw>
   </reaction>
   <reaction id="drive_x" reversible="false">
    <listOfProducts><speciesReference species="X" stoichiometry="1" constant="true"/></listOfProducts>
    <listOfModifiers><modifierSpeciesReference species="Y"/></listOfModifiers>
    <kineticLaw><math xmlns="http://www.w3.org/1998/Math/MathML">
     <apply><minus/>
      <apply><root/><degree><cn type="integer">3</cn></degree>
       <apply><minus/><apply><plus/><ci>Y</ci><cn>1</cn></apply></apply>
      </apply>
     </apply>
    </math></kineticLaw>
   </reaction>
  </listOfReactions>
 </model>
</sbml>
"""
    path = _write_sbml(tmp_path, xml)
    expected = 0.75 * (2.0 ** (4.0 / 3.0) - 1.0)
    actual = float(_run_sbml_samples(path, consumer)[-1])
    assert actual == pytest.approx(expected, rel=2e-6)


def test_cr07_even_degree_negative_radicand_diagnosed(tmp_path):
    assert evaluate_real_root(3.0, -8.0) == pytest.approx(-2.0)
    assert math.isnan(evaluate_real_root(2.0, -4.0))
    assert math.isnan(evaluate_real_root(4.0, -16.0))
    assert evaluate_math_builtin("root", [3.0, -8.0]) == pytest.approx(-2.0)
    assert evaluate_math_builtin("root", [2.0, -4.0]) is None
    assert evaluate_math_builtin("root", [4.0, -16.0]) is None

    bad_law = (
        '<apply><root/><degree><cn type="integer">4</cn></degree>'
        '<cn type="integer">-16</cn></apply>'
    )
    path = _write_sbml(tmp_path, _sbml_birth_xml(bad_law))
    with pytest.raises(Exception):
        bionetgen.from_sbml(str(path)).simulate(t_end=1, n_steps=1)

    driver = path.with_name("driver_even_neg.bngl")
    driver.write_text(
        f'readFile({{file=>"{path.name}"}})\n'
        'simulate({method=>"ode",t_end=>1,n_steps=>1})\n',
        encoding="utf-8",
    )
    proc = _run_cli(driver, expect_success=False)
    assert proc.returncode != 0


# ---------------------------------------------------------------------------
# CR-08: Fast reactions on native SBML import (irreversible, reversible, reject)
# ---------------------------------------------------------------------------


@pytest.mark.parametrize("consumer", ["native", "atomizer"])
@pytest.mark.parametrize("fast", ["false", "true"], ids=["slow-control", "fast"])
def test_cr08_sbml_fast_flag_projects_irreversible_reaction(tmp_path, consumer, fast):
    xml = f"""<?xml version="1.0" encoding="UTF-8"?>
<sbml xmlns="http://www.sbml.org/sbml/level3/version1/core" level="3" version="1">
 <model id="fast_irrev">
  <listOfCompartments>
   <compartment id="cell" size="1" spatialDimensions="3" constant="true"/>
  </listOfCompartments>
  <listOfSpecies>
   <species id="X" compartment="cell" initialAmount="0" hasOnlySubstanceUnits="true"
            boundaryCondition="false" constant="false"/>
   <species id="A" compartment="cell" initialAmount="10" hasOnlySubstanceUnits="true"
            boundaryCondition="false" constant="false"/>
  </listOfSpecies>
  <listOfReactions>
   <reaction id="r1" reversible="false" fast="{fast}">
    <listOfReactants><speciesReference species="A" stoichiometry="1" constant="true"/></listOfReactants>
    <listOfProducts><speciesReference species="X" stoichiometry="1" constant="true"/></listOfProducts>
    <kineticLaw><math xmlns="http://www.w3.org/1998/Math/MathML"><ci>A</ci></math></kineticLaw>
   </reaction>
  </listOfReactions>
 </model>
</sbml>
"""
    path = _write_sbml(tmp_path, xml)
    expected_x = [10.0, 10.0] if fast == "true" else [0.0, -10.0 * math.expm1(-1.0)]
    expected_a = [0.0, 0.0] if fast == "true" else [10.0, 10.0 * math.exp(-1.0)]
    actual_x = _run_sbml_samples(path, consumer, species_col=1, species_obs="X_amt")
    actual_a = _run_sbml_samples(path, consumer, species_col=2, species_obs="A_amt")
    np.testing.assert_allclose(actual_x, expected_x, rtol=2e-7, atol=1e-10)
    np.testing.assert_allclose(actual_a, expected_a, rtol=2e-7, atol=1e-10)
    np.testing.assert_allclose(actual_a + actual_x, [10.0, 10.0], rtol=2e-7, atol=1e-10)


@pytest.mark.parametrize("consumer", ["native", "atomizer"])
def test_cr08_reversible_fast_subsystem_coupled_to_slow_source(tmp_path, consumer):
    # Fast reversible A <-> B with rate 2*A - 3*B (equilibrium 2*A = 3*B -> A = 0.6*W, B = 0.4*W),
    # initial A=10, B=0 -> W(0)=10 -> A(0+)=6, B(0+)=4.
    # Slow source S -> A at constant rate 5 (S starts at 20, decays to 15) -> W(1)=15 -> A(1)=9, B(1)=6.
    xml = """<?xml version="1.0" encoding="UTF-8"?>
<sbml xmlns="http://www.sbml.org/sbml/level3/version1/core" level="3" version="1">
 <model id="fast_rev_slow_source">
  <listOfCompartments>
   <compartment id="cell" size="1" spatialDimensions="3" constant="true"/>
  </listOfCompartments>
  <listOfSpecies>
   <species id="A" compartment="cell" initialAmount="10" hasOnlySubstanceUnits="true"
            boundaryCondition="false" constant="false"/>
   <species id="B" compartment="cell" initialAmount="0" hasOnlySubstanceUnits="true"
            boundaryCondition="false" constant="false"/>
   <species id="S" compartment="cell" initialAmount="20" hasOnlySubstanceUnits="true"
            boundaryCondition="false" constant="false"/>
  </listOfSpecies>
  <listOfReactions>
   <reaction id="r_fast" reversible="true" fast="true">
    <listOfReactants><speciesReference species="A" stoichiometry="1" constant="true"/></listOfReactants>
    <listOfProducts><speciesReference species="B" stoichiometry="1" constant="true"/></listOfProducts>
    <kineticLaw><math xmlns="http://www.w3.org/1998/Math/MathML">
     <apply><minus/>
      <apply><times/><cn>2</cn><ci>A</ci></apply>
      <apply><times/><cn>3</cn><ci>B</ci></apply>
     </apply>
    </math></kineticLaw>
   </reaction>
   <reaction id="r_slow_src" reversible="false" fast="false">
    <listOfReactants><speciesReference species="S" stoichiometry="1" constant="true"/></listOfReactants>
    <listOfProducts><speciesReference species="A" stoichiometry="1" constant="true"/></listOfProducts>
    <kineticLaw><math xmlns="http://www.w3.org/1998/Math/MathML">
     <apply><times/><cn>0.5</cn><ci>S</ci></apply>
    </math></kineticLaw>
   </reaction>
  </listOfReactions>
 </model>
</sbml>
"""
    path = _write_sbml(tmp_path, xml)
    # S(t) = 20 * exp(-0.5*t), W(t) = 10 + 20 * (1 - exp(-0.5*t)) = 30 - 20 * exp(-0.5*t)
    w1 = 30.0 - 20.0 * math.exp(-0.5)
    actual_a = _run_sbml_samples(path, consumer, species_col=1, species_obs="A_amt")
    actual_b = _run_sbml_samples(path, consumer, species_col=2, species_obs="B_amt")
    actual_s = _run_sbml_samples(path, consumer, species_col=3, species_obs="S_amt")
    np.testing.assert_allclose(actual_a, [6.0, 0.6 * w1], rtol=2e-7, atol=1e-10)
    np.testing.assert_allclose(actual_b, [4.0, 0.4 * w1], rtol=2e-7, atol=1e-10)
    np.testing.assert_allclose(2.0 * actual_a - 3.0 * actual_b, [0.0, 0.0], atol=1e-9)
    np.testing.assert_allclose(
        actual_a + actual_b + actual_s, [30.0, 30.0], rtol=2e-7, atol=1e-10
    )


def test_cr08_native_sbml_rejects_unsupported_nonlinear_fast_reaction(tmp_path):
    xml = """<?xml version="1.0" encoding="UTF-8"?>
<sbml xmlns="http://www.sbml.org/sbml/level3/version1/core" level="3" version="1">
 <model id="fast_nonlinear">
  <listOfCompartments>
   <compartment id="cell" size="1" spatialDimensions="3" constant="true"/>
  </listOfCompartments>
  <listOfSpecies>
   <species id="A" compartment="cell" initialAmount="10" hasOnlySubstanceUnits="true"
            boundaryCondition="false" constant="false"/>
   <species id="X" compartment="cell" initialAmount="0" hasOnlySubstanceUnits="true"
            boundaryCondition="false" constant="false"/>
  </listOfSpecies>
  <listOfReactions>
   <reaction id="r_fast_nl" reversible="false" fast="true">
    <listOfReactants><speciesReference species="A" stoichiometry="1" constant="true"/></listOfReactants>
    <listOfProducts><speciesReference species="X" stoichiometry="1" constant="true"/></listOfProducts>
    <kineticLaw><math xmlns="http://www.w3.org/1998/Math/MathML">
     <apply><plus/><apply><times/><ci>A</ci><ci>A</ci></apply><cn>1</cn></apply>
    </math></kineticLaw>
   </reaction>
  </listOfReactions>
 </model>
</sbml>
"""
    path = _write_sbml(tmp_path, xml)
    parsed = cpp.io.read_sbml(str(path))
    assert not parsed["success"]
    assert "fast reaction" in parsed["error"].lower()

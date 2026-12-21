"""Regression tests for the 2026-12-20 daily adversarial red-team pass."""

from __future__ import annotations

import math
import shutil
import subprocess
import sys
from pathlib import Path

import pytest

REPO_ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(REPO_ROOT / "python"))

import bionetgen  # noqa: E402


def _bng_cpp_binary() -> Path:
    candidates = [
        REPO_ROOT / "build" / "cpp" / "bng_cpp",
        REPO_ROOT / "build" / "cpp" / "Release" / "bng_cpp.exe",
        REPO_ROOT / "build" / "cpp" / "bng_cpp.exe",
        REPO_ROOT / "build" / "Release" / "cpp" / "bng_cpp.exe",
    ]
    for path in candidates:
        if path.exists():
            return path
    found = shutil.which("bng_cpp")
    if found:
        return Path(found)
    raise FileNotFoundError(
        "bng_cpp binary not built in any expected build/cpp location"
    )


def _parse_gdat(path: Path) -> tuple[list[str], list[list[float]]]:
    lines = [
        line.strip()
        for line in path.read_text(encoding="utf-8").splitlines()
        if line.strip()
    ]
    header = lines[0].lstrip("#").split()
    rows = [
        [float(x) for x in line.split()]
        for line in lines[1:]
        if not line.startswith("#")
    ]
    return header, rows


def _run_atomized_sbml(
    tmp_path: Path, sbml_xml: str, t_end: float = 2.0, n_steps: int = 20
):
    sbml_path = tmp_path / "model.xml"
    sbml_path.write_text(sbml_xml, encoding="utf-8")
    bngl = bionetgen.sbml_to_bngl(str(sbml_path))
    bngl_path = tmp_path / "atomized.bngl"
    if "simulate(" not in bngl:
        bngl_run = (
            bngl
            + f"\ngenerate_network({{overwrite=>1}})\n"
            + f'simulate({{method=>"ode",t_end=>{t_end},n_steps=>{n_steps},rtol=>1e-10,atol=>1e-12}})\n'
        )
    else:
        bngl_run = bngl
    bngl_path.write_text(bngl_run, encoding="utf-8")
    proc = subprocess.run(
        [str(_bng_cpp_binary()), str(bngl_path), "--outdir", str(tmp_path)],
        capture_output=True,
        text=True,
        timeout=30,
    )
    assert (
        proc.returncode == 0
    ), f"bng_cpp failed:\n{proc.stderr}\n{proc.stdout}\n{bngl}"
    gdats = sorted(tmp_path.glob("*.gdat"))
    assert gdats, f"No .gdat produced for:\n{bngl}"
    header, rows = _parse_gdat(gdats[-1])
    return bngl, header, rows


def test_sbml_cascading_t0_event_into_state_event(tmp_path: Path):
    """RT-2026-12-20-01: E1 firing at t=0 (initialValue=false) must cascade into E2 (S2 > 5)."""
    sbml_xml = """<?xml version="1.0" encoding="UTF-8"?>
<sbml xmlns="http://www.sbml.org/sbml/level3/version2/core" level="3" version="2">
  <model id="cascade_t0">
    <listOfCompartments>
      <compartment id="c" spatialDimensions="3" size="1" constant="true"/>
    </listOfCompartments>
    <listOfSpecies>
      <species id="S1" compartment="c" initialAmount="10" hasOnlySubstanceUnits="true" boundaryCondition="false" constant="false"/>
      <species id="S2" compartment="c" initialAmount="0" hasOnlySubstanceUnits="true" boundaryCondition="false" constant="false"/>
      <species id="S3" compartment="c" initialAmount="0" hasOnlySubstanceUnits="true" boundaryCondition="false" constant="false"/>
    </listOfSpecies>
    <listOfReactions>
      <reaction id="R1" reversible="false">
        <listOfReactants><speciesReference species="S1" stoichiometry="1" constant="true"/></listOfReactants>
        <kineticLaw><math xmlns="http://www.w3.org/1998/Math/MathML"><apply><times/><cn>0.5</cn><ci>S1</ci></apply></math></kineticLaw>
      </reaction>
    </listOfReactions>
    <listOfEvents>
      <event id="E1" useValuesFromTriggerTime="true">
        <trigger initialValue="false" persistent="true">
          <math xmlns="http://www.w3.org/1998/Math/MathML"><apply><gt/><ci>S1</ci><cn>5</cn></apply></math>
        </trigger>
        <listOfEventAssignments>
          <eventAssignment variable="S2"><math xmlns="http://www.w3.org/1998/Math/MathML"><cn>10</cn></math></eventAssignment>
        </listOfEventAssignments>
      </event>
      <event id="E2" useValuesFromTriggerTime="true">
        <trigger initialValue="true" persistent="true">
          <math xmlns="http://www.w3.org/1998/Math/MathML"><apply><gt/><ci>S2</ci><cn>5</cn></apply></math>
        </trigger>
        <listOfEventAssignments>
          <eventAssignment variable="S3"><math xmlns="http://www.w3.org/1998/Math/MathML"><cn>42</cn></math></eventAssignment>
        </listOfEventAssignments>
      </event>
    </listOfEvents>
  </model>
</sbml>
"""
    _bngl, header, rows = _run_atomized_sbml(tmp_path, sbml_xml, t_end=2.0, n_steps=20)
    idx2 = min(range(len(rows)), key=lambda i: abs(rows[i][0] - 2.0))
    row = dict(zip(header, rows[idx2]))
    assert math.isclose(row["S1"], 10.0 * math.exp(-1.0), rel_tol=1e-4)
    assert math.isclose(row["S2"], 10.0, abs_tol=1e-6)
    assert math.isclose(row["S3"], 42.0, abs_tol=1e-6)


def test_sbml_mixed_time_and_state_event_priority_ordering(tmp_path: Path):
    """RT-2026-12-20-01: State event (priority 10) must execute before simultaneous time event (priority 1)."""
    # At t = 1.0, S1 = 10 * exp(-0.5) = 6.065306597126334.
    # E_state (priority 10) executes first: S2 = 1 * 3 = 3.
    # E_time  (priority 1)  executes second: S2 = 10.
    # Final S2 must be 10 (not 30 from reversed ordering).
    sbml_xml = """<?xml version="1.0" encoding="UTF-8"?>
<sbml xmlns="http://www.sbml.org/sbml/level3/version2/core" level="3" version="2">
  <model id="mixed_prio">
    <listOfCompartments>
      <compartment id="c" spatialDimensions="3" size="1" constant="true"/>
    </listOfCompartments>
    <listOfSpecies>
      <species id="S1" compartment="c" initialAmount="10" hasOnlySubstanceUnits="true" boundaryCondition="false" constant="false"/>
      <species id="S2" compartment="c" initialAmount="1" hasOnlySubstanceUnits="true" boundaryCondition="false" constant="false"/>
    </listOfSpecies>
    <listOfReactions>
      <reaction id="R1" reversible="false">
        <listOfReactants><speciesReference species="S1" stoichiometry="1" constant="true"/></listOfReactants>
        <kineticLaw><math xmlns="http://www.w3.org/1998/Math/MathML"><apply><times/><cn>0.5</cn><ci>S1</ci></apply></math></kineticLaw>
      </reaction>
    </listOfReactions>
    <listOfEvents>
      <event id="E_time" useValuesFromTriggerTime="true">
        <trigger initialValue="true" persistent="true">
          <math xmlns="http://www.w3.org/1998/Math/MathML"><apply><geq/><csymbol encoding="text" definitionURL="http://www.sbml.org/sbml/symbols/time">time</csymbol><cn>1.0</cn></apply></math>
        </trigger>
        <priority><math xmlns="http://www.w3.org/1998/Math/MathML"><cn>1</cn></math></priority>
        <listOfEventAssignments>
          <eventAssignment variable="S2"><math xmlns="http://www.w3.org/1998/Math/MathML"><cn>10</cn></math></eventAssignment>
        </listOfEventAssignments>
      </event>
      <event id="E_state" useValuesFromTriggerTime="false">
        <trigger initialValue="true" persistent="true">
          <math xmlns="http://www.w3.org/1998/Math/MathML"><apply><lt/><ci>S1</ci><cn>6.065306597126334</cn></apply></math>
        </trigger>
        <priority><math xmlns="http://www.w3.org/1998/Math/MathML"><cn>10</cn></math></priority>
        <listOfEventAssignments>
          <eventAssignment variable="S2"><math xmlns="http://www.w3.org/1998/Math/MathML"><apply><times/><ci>S2</ci><cn>3</cn></apply></math></eventAssignment>
        </listOfEventAssignments>
      </event>
    </listOfEvents>
  </model>
</sbml>
"""
    _bngl, header, rows = _run_atomized_sbml(tmp_path, sbml_xml, t_end=2.0, n_steps=20)
    idx2 = min(range(len(rows)), key=lambda i: abs(rows[i][0] - 2.0))
    row = dict(zip(header, rows[idx2]))
    assert math.isclose(row["S1"], 10.0 * math.exp(-1.0), rel_tol=1e-4)
    assert math.isclose(row["S2"], 10.0, abs_tol=1e-6)


@pytest.mark.parametrize(
    ("use_trigger_values", "expected_t1", "expected_t2"),
    [
        ("false", 13.0, 26.0),
        ("true", 11.0, 22.0),
    ],
)
def test_sbml_simultaneous_fixed_time_events_eval_at_exec_time(
    tmp_path: Path,
    use_trigger_values: str,
    expected_t1: float,
    expected_t2: float,
):
    """RT-2026-12-20-02: Lower-priority simultaneous event with useValuesFromTriggerTime=false
    must read the post-assignment value produced by higher-priority events at the same instant,
    and subsequent events must observe that updated value."""
    sbml_xml = f"""<?xml version="1.0" encoding="UTF-8"?>
<sbml xmlns="http://www.sbml.org/sbml/level3/version2/core" level="3" version="2">
  <model id="sim_exec_{use_trigger_values}">
    <listOfCompartments>
      <compartment id="c" spatialDimensions="3" size="1" constant="true"/>
    </listOfCompartments>
    <listOfSpecies>
      <species id="S1" compartment="c" initialAmount="1" hasOnlySubstanceUnits="true" boundaryCondition="false" constant="false"/>
    </listOfSpecies>
    <listOfEvents>
      <event id="E_low" useValuesFromTriggerTime="{use_trigger_values}">
        <trigger initialValue="true" persistent="true">
          <math xmlns="http://www.w3.org/1998/Math/MathML"><apply><geq/><csymbol encoding="text" definitionURL="http://www.sbml.org/sbml/symbols/time">time</csymbol><cn>1.0</cn></apply></math>
        </trigger>
        <priority><math xmlns="http://www.w3.org/1998/Math/MathML"><cn>1</cn></math></priority>
        <listOfEventAssignments>
          <eventAssignment variable="S1"><math xmlns="http://www.w3.org/1998/Math/MathML"><apply><plus/><ci>S1</ci><cn>10</cn></apply></math></eventAssignment>
        </listOfEventAssignments>
      </event>
      <event id="E_high" useValuesFromTriggerTime="{use_trigger_values}">
        <trigger initialValue="true" persistent="true">
          <math xmlns="http://www.w3.org/1998/Math/MathML"><apply><geq/><csymbol encoding="text" definitionURL="http://www.sbml.org/sbml/symbols/time">time</csymbol><cn>1.0</cn></apply></math>
        </trigger>
        <priority><math xmlns="http://www.w3.org/1998/Math/MathML"><cn>10</cn></math></priority>
        <listOfEventAssignments>
          <eventAssignment variable="S1"><math xmlns="http://www.w3.org/1998/Math/MathML"><apply><times/><ci>S1</ci><cn>3</cn></apply></math></eventAssignment>
        </listOfEventAssignments>
      </event>
      <event id="E_later" useValuesFromTriggerTime="false">
        <trigger initialValue="true" persistent="true">
          <math xmlns="http://www.w3.org/1998/Math/MathML"><apply><geq/><csymbol encoding="text" definitionURL="http://www.sbml.org/sbml/symbols/time">time</csymbol><cn>2.0</cn></apply></math>
        </trigger>
        <listOfEventAssignments>
          <eventAssignment variable="S1"><math xmlns="http://www.w3.org/1998/Math/MathML"><apply><times/><ci>S1</ci><cn>2</cn></apply></math></eventAssignment>
        </listOfEventAssignments>
      </event>
    </listOfEvents>
  </model>
</sbml>
"""
    _bngl, header, rows = _run_atomized_sbml(tmp_path, sbml_xml, t_end=3.0, n_steps=30)
    idx15 = min(range(len(rows)), key=lambda i: abs(rows[i][0] - 1.5))
    idx30 = min(range(len(rows)), key=lambda i: abs(rows[i][0] - 3.0))
    row15 = dict(zip(header, rows[idx15]))
    row30 = dict(zip(header, rows[idx30]))
    assert math.isclose(row15["S1"], expected_t1, abs_tol=1e-6)
    assert math.isclose(row30["S1"], expected_t2, abs_tol=1e-6)


def _run_bngl(
    tmp_path: Path, bngl: str, name: str = "model"
) -> tuple[list[str], list[list[float]]]:
    bngl_path = tmp_path / f"{name}.bngl"
    bngl_path.write_text(bngl, encoding="utf-8")
    proc = subprocess.run(
        [str(_bng_cpp_binary()), str(bngl_path), "--outdir", str(tmp_path)],
        capture_output=True,
        text=True,
        timeout=30,
    )
    assert proc.returncode == 0, f"bng_cpp failed:\n{proc.stderr}\n{proc.stdout}"
    return _parse_gdat(tmp_path / f"{name}.gdat")


@pytest.mark.parametrize(
    "mol_name",
    ["min", "max", "if", "sin", "time", "ode", "type", "complex", "end", "tfun"],
)
def test_parser_accepts_bng2_keyword_molecule_names(tmp_path: Path, mol_name: str):
    """RT-2026-12-20-03: BNG2-valid molecule names colliding with lexer keywords must parse and simulate."""
    bngl = f"""begin model
begin parameters
  k 0.5
end parameters
begin molecule types
  {mol_name}(a)
end molecule types
begin seed species
  {mol_name}(a) 10
end seed species
begin observables
  Molecules O1 {mol_name}(a)
end observables
begin reaction rules
  {mol_name}(a) -> 0 k
end reaction rules
end model
generate_network({{overwrite=>1}})
simulate({{method=>"ode",t_end=>2,n_steps=>10,rtol=>1e-10,atol=>1e-12}})
"""
    header, rows = _run_bngl(tmp_path, bngl, name=f"mol_{mol_name}")
    row = dict(zip(header, rows[-1]))
    assert math.isclose(row["O1"], 10.0 * math.exp(-1.0), rel_tol=1e-5)


@pytest.mark.parametrize(
    "comp_name",
    ["min", "max", "time", "type", "model", "species", "rules", "end", "ode", "delay"],
)
def test_parser_accepts_bng2_keyword_compartment_names(tmp_path: Path, comp_name: str):
    """RT-2026-12-20-03: BNG2-valid compartment names colliding with lexer keywords must parse and simulate."""
    bngl = f"""begin model
begin parameters
  k 0.5
end parameters
begin compartments
  {comp_name} 3 2
end compartments
begin molecule types
  A(b)
  B(a)
end molecule types
begin seed species
  @{comp_name}:A(b) 10
  @{comp_name}:B(a) 10
end seed species
begin observables
  Molecules Afree @{comp_name}:A(b)
end observables
begin reaction rules
  @{comp_name}:A(b) + @{comp_name}:B(a) -> @{comp_name}:A(b!1).B(a!1) k
end reaction rules
end model
generate_network({{overwrite=>1}})
simulate({{method=>"ode",t_end=>2,n_steps=>10,rtol=>1e-10,atol=>1e-12}})
"""
    header, rows = _run_bngl(tmp_path, bngl, name=f"comp_{comp_name}")
    row = dict(zip(header, rows[-1]))
    # dA/dt = -(k/V) A^2 = -0.25 A^2 => A(t) = 1 / (1/10 + 0.25*t) = 1 / 0.6 at t=2
    assert math.isclose(row["Afree"], 1.0 / 0.6, rel_tol=1e-5)


@pytest.mark.parametrize(
    "obs_name",
    ["min", "max", "time", "type", "model", "species", "rules", "end", "ode", "delay"],
)
def test_parser_accepts_bng2_keyword_observable_names(tmp_path: Path, obs_name: str):
    """RT-2026-12-20-03: BNG2-valid observable names colliding with lexer keywords must parse and simulate."""
    bngl = f"""begin model
begin parameters
  k 0.5
end parameters
begin molecule types
  A()
end molecule types
begin seed species
  A() 10
end seed species
begin observables
  Molecules {obs_name} A()
end observables
begin reaction rules
  A() -> 0 k
end reaction rules
end model
generate_network({{overwrite=>1}})
simulate({{method=>"ode",t_end=>2,n_steps=>10,rtol=>1e-10,atol=>1e-12}})
"""
    header, rows = _run_bngl(tmp_path, bngl, name=f"obs_{obs_name}")
    row = dict(zip(header, rows[-1]))
    assert math.isclose(row[obs_name], 10.0 * math.exp(-1.0), rel_tol=1e-5)


def test_parser_keyword_observable_in_function_and_rule(tmp_path: Path):
    """RT-2026-12-20-03: Keyword-named observable referenced in a function and rate expression."""
    bngl = """begin model
begin parameters
  k0 0.25
end parameters
begin molecule types
  min(a)
  B()
end molecule types
begin seed species
  min(a) 4
  B() 0
end seed species
begin observables
  Molecules ode min(a)
  Molecules Btot B()
end observables
begin functions
  rate() = k0 * ode
end functions
begin reaction rules
  0 -> B() rate()
end reaction rules
end model
generate_network({overwrite=>1})
simulate({method=>"ode",t_end=>2,n_steps=>10,rtol=>1e-10,atol=>1e-12})
"""
    header, rows = _run_bngl(tmp_path, bngl, name="kw_obs_in_func")
    row = dict(zip(header, rows[-1]))
    # rate() = 0.25 * 4 = 1.0 => B(2) = 2.0
    assert math.isclose(row["ode"], 4.0, rel_tol=1e-6)
    assert math.isclose(row["Btot"], 2.0, rel_tol=1e-6)


def test_parser_keyword_parent_compartment_and_set_concentration(tmp_path: Path):
    """RT-2026-12-20-03: Keyword-named parent compartment, suffix syntax, and setConcentration."""
    bngl = """begin model
begin parameters
  k 0.5
end parameters
begin compartments
  min 3 2
  pm 2 1 min
  max 3 4 pm
end compartments
begin molecule types
  type(a)
end molecule types
begin seed species
  type(a)@min 10
end seed species
begin observables
  Molecules T_min @min:type(a)
  Molecules T_max @max:type(a)
end observables
begin reaction rules
  type(a)@min -> type(a)@max k
end reaction rules
end model
generate_network({overwrite=>1})
setConcentration("@min:type(a)", 20)
simulate({method=>"ode",t_end=>2,n_steps=>10,rtol=>1e-10,atol=>1e-12})
"""
    header, rows = _run_bngl(tmp_path, bngl, name="kw_parent_comp")
    row = dict(zip(header, rows[-1]))
    assert math.isclose(row["T_min"], 20.0 * math.exp(-1.0), rel_tol=1e-5)
    assert math.isclose(row["T_max"], 20.0 * (1.0 - math.exp(-1.0)), rel_tol=1e-5)


def test_parser_structural_keyword_param_with_observables(tmp_path: Path):
    """RT-2026-12-20-04: Parameters named Species/Molecules must coexist with observable types."""
    bngl = """begin model
begin parameters
  Species 0.5
  Molecules 0.2
end parameters
begin molecule types
  A()
end molecule types
begin seed species
  A() 10
end seed species
begin observables
  Species Aspec A()
  Molecules Amol A()
end observables
begin reaction rules
  A() -> 0 Species + Molecules
end reaction rules
end model
generate_network({overwrite=>1})
simulate({method=>"ode",t_end=>2,n_steps=>10,rtol=>1e-10,atol=>1e-12})
"""
    header, rows = _run_bngl(tmp_path, bngl, name="param_species_molecules")
    row = dict(zip(header, rows[-1]))
    expected = 10.0 * math.exp(-0.7 * 2.0)
    assert math.isclose(row["Aspec"], expected, rel_tol=1e-5)
    assert math.isclose(row["Amol"], expected, rel_tol=1e-5)


def test_parser_rule_modifier_keyword_param_with_modifier(tmp_path: Path):
    """RT-2026-12-20-04: Parameter named DeleteMolecules/TotalRate/MoveConnected must coexist with rule modifiers."""
    bngl = """begin model
begin parameters
  DeleteMolecules 0.5
  TotalRate 0.25
  MoveConnected 0.1
end parameters
begin molecule types
  A(b)
  B(a)
  C()
end molecule types
begin seed species
  A(b!1).B(a!1) 10
  C() 4
end seed species
begin observables
  Molecules Atot A()
  Molecules Btot B()
  Molecules Ctot C()
end observables
begin reaction rules
  A(b!1).B(a!1) -> B(a) DeleteMolecules DeleteMolecules
  C() -> 0 TotalRate + MoveConnected TotalRate
end reaction rules
end model
generate_network({overwrite=>1})
simulate({method=>"ode",t_end=>2,n_steps=>10,rtol=>1e-10,atol=>1e-12})
"""
    header, rows = _run_bngl(tmp_path, bngl, name="param_rule_modifiers")
    row = dict(zip(header, rows[-1]))
    # A(b!1).B(a!1) -> B(a) with DeleteMolecules deletes A at rate 0.5 * [AB]
    # (without the DeleteMolecules modifier, molecule deletion would be suppressed).
    assert math.isclose(row["Atot"], 10.0 * math.exp(-1.0), rel_tol=1e-5)
    assert math.isclose(row["Btot"], 10.0, rel_tol=1e-6)
    # C() -> 0 with rate (TotalRate + MoveConnected) = 0.35 matches BNG2 ODE: 4 * exp(-0.7)
    assert math.isclose(row["Ctot"], 4.0 * math.exp(-0.7), rel_tol=1e-5)


@pytest.mark.parametrize(
    "param_name",
    [
        "Sat",
        "Hill",
        "Arrhenius",
        "MatchOnce",
        "simulate",
        "setParameter",
        "include_reactants",
    ],
)
def test_parser_rate_law_and_action_keyword_params(tmp_path: Path, param_name: str):
    """RT-2026-12-20-04: BNG2-valid parameter names colliding with rate-law/action/modifier keywords."""
    bngl = f"""begin model
begin parameters
  {param_name} 0.5
end parameters
begin molecule types
  A()
end molecule types
begin seed species
  A() 10
end seed species
begin observables
  Molecules Atot A()
end observables
begin reaction rules
  A() -> 0 {param_name}
end reaction rules
end model
generate_network({{overwrite=>1}})
simulate({{method=>"ode",t_end=>2,n_steps=>10,rtol=>1e-10,atol=>1e-12}})
"""
    header, rows = _run_bngl(tmp_path, bngl, name=f"param_{param_name}")
    row = dict(zip(header, rows[-1]))
    assert math.isclose(row["Atot"], 10.0 * math.exp(-1.0), rel_tol=1e-5)

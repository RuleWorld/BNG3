"""Round 3 adversarial fix regression tests for cpp/io writers and readers."""

from __future__ import annotations

import os
import shutil
import subprocess
import sys
import xml.etree.ElementTree as ET
from pathlib import Path

import libsbml
import numpy as np
import pytest
import roadrunner

import bionetgen
import bionetgen._bionetgen_cpp as cpp

REPO_ROOT = Path(__file__).resolve().parents[2]


def _require_bng_cpp() -> Path:
    configured = os.environ.get("BNG_CPP")
    if configured:
        path = Path(configured)
        if path.is_file():
            return path
        pytest.fail(f"BNG_CPP points to missing binary: {path}")
    for rel in (
        "build/cpp/bng_cpp.exe",
        "build/cpp/bng_cpp",
        "build/bng_cpp.exe",
        "build/bng_cpp",
    ):
        candidate = REPO_ROOT / rel
        if candidate.is_file():
            return candidate
    found = shutil.which("bng_cpp")
    if found is not None:
        return Path(found)
    pytest.fail(f"bng_cpp not found under {REPO_ROOT / 'build'}")


def _run_cli(
    tmp_path: Path,
    name: str,
    source: str,
    extra_env: dict[str, str] | None = None,
) -> subprocess.CompletedProcess[str]:
    bng_cpp = _require_bng_cpp()
    bngl = tmp_path / name
    bngl.write_text(source, encoding="utf-8")
    env = dict(os.environ, OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1")
    if extra_env:
        env.update(extra_env)
    return subprocess.run(
        [str(bng_cpp), bngl.as_posix()],
        cwd=str(tmp_path),
        env=env,
        capture_output=True,
        text=True,
    )


def _read_table(path: Path) -> dict[str, np.ndarray]:
    lines = [
        line.strip()
        for line in path.read_text(encoding="utf-8").splitlines()
        if line.strip()
    ]
    header = next(line for line in lines if line.startswith("#"))
    cols = [c for c in header.lstrip("#").split() if c]
    rows = np.loadtxt([line for line in lines if not line.startswith("#")], ndmin=2)
    return {col: rows[:, idx] for idx, col in enumerate(cols)}


def _libsbml_errors(xml_text: str) -> list[tuple[int, str]]:
    doc = libsbml.readSBMLFromString(xml_text)
    doc.checkConsistency()
    return [
        (doc.getError(i).getErrorId(), doc.getError(i).getShortMessage())
        for i in range(doc.getNumErrors())
        if doc.getError(i).getSeverity() >= libsbml.LIBSBML_SEV_ERROR
    ]


def _simulate_roadrunner(
    xml_text: str, t_end: float, n_steps: int, selections: list[str]
) -> dict[str, np.ndarray]:
    if "xmlns:multi=" in xml_text:
        doc = libsbml.readSBMLFromString(xml_text)
        doc.disablePackage(
            "http://www.sbml.org/sbml/level3/version1/multi/version1", "multi"
        )
        xml_text = libsbml.writeSBMLToString(doc)
    rr = roadrunner.RoadRunner(xml_text)
    rr.integrator.setValue("relative_tolerance", 1e-10)
    rr.integrator.setValue("absolute_tolerance", 1e-12)
    rr.timeCourseSelections = selections
    arr = rr.simulate(0.0, t_end, n_steps + 1)
    return {
        col: np.asarray(arr[:, idx], dtype=float) for idx, col in enumerate(selections)
    }


def test_r3_io_01_mm4_preserves_et(tmp_path: Path):
    """R3-IO-01: 4-arg MM(kcat, Km, St, Et) preserves Et across SBML, Multi, Python, C++, MEX, MATLAB."""
    bngl = """begin model
begin parameters
  kcat 2.0
  Km 5.0
end parameters
begin molecule types
  S()
  E()
  P()
end molecule types
begin seed species
  S() 20
  E() 4
  P() 0
end seed species
begin observables
  Molecules S_obs S()
  Molecules E_obs E()
  Molecules P_obs P()
end observables
begin reaction rules
  S() -> P() MM(kcat, Km, S_obs, E_obs)
end reaction rules
end model
generate_network({overwrite=>1})
writeSBML()
writeSBMLMulti()
writeCPYfile()
writeCppfile()
writeMEXfile()
writeMfile()
simulate({method=>"ode",t_end=>10,n_steps=>10})
"""
    proc = _run_cli(tmp_path, "mm4.bngl", bngl)
    assert proc.returncode == 0, proc.stderr + proc.stdout

    bng_obs = _read_table(tmp_path / "mm4.gdat")
    sbml_xml = (tmp_path / "mm4_sbml.xml").read_text(encoding="utf-8")
    multi_xml = (tmp_path / "mm4_sbml_multi.xml").read_text(encoding="utf-8")
    assert _libsbml_errors(sbml_xml) == []
    assert _libsbml_errors(multi_xml) == []

    rr_sbml = _simulate_roadrunner(sbml_xml, 10.0, 10, ["time", "S_obs", "P_obs"])
    rr_multi = _simulate_roadrunner(multi_xml, 10.0, 10, ["time", "S_obs", "P_obs"])
    assert np.allclose(rr_sbml["S_obs"], bng_obs["S_obs"], rtol=1e-4, atol=1e-6)
    assert np.allclose(rr_multi["S_obs"], bng_obs["S_obs"], rtol=1e-4, atol=1e-6)
    assert np.allclose(rr_sbml["P_obs"], bng_obs["P_obs"], rtol=1e-4, atol=1e-6)

    py_proc = subprocess.run(
        [sys.executable, (tmp_path / "mm4_pyode.py").as_posix(), "10", "10"],
        cwd=str(tmp_path),
        capture_output=True,
        text=True,
    )
    assert py_proc.returncode == 0, py_proc.stderr + py_proc.stdout
    py_obs = _read_table(tmp_path / "mm4.gdat")
    assert np.allclose(py_obs["S_obs"], bng_obs["S_obs"], rtol=1e-4, atol=1e-6)

    cvode_src = (tmp_path / "mm4_cvode.h").read_text(encoding="utf-8")
    mex_src = (tmp_path / "mm4_mex.c").read_text(encoding="utf-8")
    matlab_src = (tmp_path / "mm4.m").read_text(encoding="utf-8")
    assert "sqrt(" in cvode_src
    assert "sqrt(" in mex_src
    assert "sqrt(" in matlab_src


@pytest.mark.parametrize("n_val", ["0.0", "-0.5"])
def test_r3_io_02_hill_nonpositive_n_guard(tmp_path: Path, n_val: str):
    """R3-IO-02: Hill(Vmax, Kh, n<=0) preserves S>0 and smooth barrier across SBML, Multi, Python."""
    bngl = f"""begin model
begin parameters
  Vmax 2.0
  Kh 1.0
  n {n_val}
end parameters
begin molecule types
  S()
  P()
end molecule types
begin seed species
  S() 1.0
  P() 0.0
end seed species
begin observables
  Molecules S_obs S()
  Molecules P_obs P()
end observables
begin reaction rules
  S() -> P() Hill(Vmax, Kh, n)
end reaction rules
end model
generate_network({{overwrite=>1}})
writeSBML()
writeSBMLMulti()
writeCPYfile({{atol=>1e-12,rtol=>1e-10}})
simulate({{method=>"ode",t_end=>10,n_steps=>20,atol=>1e-12,rtol=>1e-10}})
"""
    proc = _run_cli(tmp_path, "hill.bngl", bngl)
    assert proc.returncode == 0, proc.stderr + proc.stdout
    bng_obs = _read_table(tmp_path / "hill.gdat")
    assert np.all(bng_obs["S_obs"] >= -1e-6)

    sbml_xml = (tmp_path / "hill_sbml.xml").read_text(encoding="utf-8")
    multi_xml = (tmp_path / "hill_sbml_multi.xml").read_text(encoding="utf-8")
    assert _libsbml_errors(sbml_xml) == []
    assert _libsbml_errors(multi_xml) == []

    rr_sbml = _simulate_roadrunner(sbml_xml, 10.0, 20, ["time", "S_obs", "P_obs"])
    rr_multi = _simulate_roadrunner(multi_xml, 10.0, 20, ["time", "S_obs", "P_obs"])
    assert np.all(rr_sbml["S_obs"] >= -1e-6)
    assert np.all(rr_multi["S_obs"] >= -1e-6)
    assert np.allclose(rr_sbml["S_obs"], bng_obs["S_obs"], rtol=1e-3, atol=1e-4)
    assert np.allclose(rr_multi["S_obs"], bng_obs["S_obs"], rtol=1e-3, atol=1e-4)

    py_proc = subprocess.run(
        [sys.executable, (tmp_path / "hill_pyode.py").as_posix(), "10", "20"],
        cwd=str(tmp_path),
        capture_output=True,
        text=True,
    )
    assert py_proc.returncode == 0, py_proc.stderr + py_proc.stdout
    py_obs = _read_table(tmp_path / "hill.gdat")
    assert np.all(py_obs["S_obs"] >= -1e-6)
    assert np.allclose(py_obs["S_obs"], bng_obs["S_obs"], rtol=1e-3, atol=1e-4)


def test_r3_io_03_dynamic_compartment_volume(tmp_path: Path):
    """R3-IO-03: Time-varying compartment volumes export dynamically to SBML, Multi, and .net."""
    bngl = """begin model
begin parameters
  v0 1.0
  k_syn 0.5
  k_bind 0.1
end parameters
begin compartments
  EC 3 v0*(1+0.5*time)
end compartments
begin molecule types
  A()
  B()
  C()
end molecule types
begin seed species
  @EC:A() 2.0
  @EC:B() 2.0
  @EC:C() 0.0
end seed species
begin observables
  Molecules A_obs A()
  Molecules B_obs B()
  Molecules C_obs C()
end observables
begin reaction rules
  @EC:A() + @EC:B() -> @EC:C() k_bind
  @EC:C() -> @EC:A() k_syn
end reaction rules
end model
generate_network({overwrite=>1})
writeSBML()
writeSBMLMulti()
simulate({method=>"ode",t_end=>5,n_steps=>10})
"""
    proc = _run_cli(tmp_path, "tcomp.bngl", bngl)
    assert proc.returncode == 0, proc.stderr + proc.stdout
    bng_obs = _read_table(tmp_path / "tcomp.gdat")

    sbml_xml = (tmp_path / "tcomp_sbml.xml").read_text(encoding="utf-8")
    multi_xml = (tmp_path / "tcomp_sbml_multi.xml").read_text(encoding="utf-8")
    assert _libsbml_errors(sbml_xml) == []
    assert _libsbml_errors(multi_xml) == []

    sbml_root = ET.fromstring(sbml_xml)
    sbml_comp = sbml_root.find(
        ".//{http://www.sbml.org/sbml/level3/version2/core}compartment[@id='EC']"
    )
    if sbml_comp is None:
        sbml_comp = sbml_root.find(
            ".//{http://www.sbml.org/sbml/level2/version3}compartment[@id='EC']"
        )
    assert sbml_comp is not None and sbml_comp.attrib.get("constant") == "false"

    rr_sbml = _simulate_roadrunner(
        sbml_xml, 5.0, 10, ["time", "A_obs", "B_obs", "C_obs"]
    )
    rr_multi = _simulate_roadrunner(
        multi_xml, 5.0, 10, ["time", "A_obs", "B_obs", "C_obs"]
    )
    assert np.allclose(rr_sbml["A_obs"], bng_obs["A_obs"], rtol=1e-4, atol=1e-6)
    assert np.allclose(rr_multi["A_obs"], bng_obs["A_obs"], rtol=1e-4, atol=1e-6)
    assert np.allclose(rr_sbml["C_obs"], bng_obs["C_obs"], rtol=1e-4, atol=1e-6)

    net_path = tmp_path / "tcomp.net"
    net_driver = f"""readFile({{file=>"{net_path.as_posix()}"}})
simulate({{method=>"ode",t_end=>5,n_steps=>10}})
"""
    net_proc = _run_cli(tmp_path, "net_rt.bngl", net_driver)
    assert net_proc.returncode == 0, net_proc.stderr + net_proc.stdout
    rt_obs = _read_table(tmp_path / "net_rt.gdat")
    assert np.allclose(rt_obs["A_obs"], bng_obs["A_obs"], rtol=1e-4, atol=1e-6)
    assert np.allclose(rt_obs["C_obs"], bng_obs["C_obs"], rtol=1e-4, atol=1e-6)


def test_r3_io_04_sbml_event_semantics_fail_closed(tmp_path: Path):
    """R3-IO-04: L2 SBML export fails closed when event attributes cannot be preserved, and L3 preserves them."""
    bngl_template = """begin model
begin parameters
  k1 0.5
  x 1.0
end parameters
begin molecule types
  A()
  B()
end molecule types
begin seed species
  A() 10
  B() 0
end seed species
begin observables
  Molecules A_obs A()
  Molecules B_obs B()
end observables
begin reaction rules
  A() -> B() k1
end reaction rules
begin bng3_events version 1
{events}
end bng3_events
end model
{actions}
"""
    # initial_value=false with trigger true at t=0 cannot be preserved in L2
    p_init_false = _run_cli(
        tmp_path,
        "ev_init.bngl",
        bngl_template.format(
            events="""  event "e1"
    trigger: A_obs > 5
    initial_value: false
    persistent: true
    use_values_from_trigger_time: true
    assignment: x = 99
  end event""",
            actions="writeSBML({level=>2})",
        ),
    )
    assert p_init_false.returncode != 0

    # persistent=false cannot be preserved in L2
    p_nonpersist = _run_cli(
        tmp_path,
        "ev_np.bngl",
        bngl_template.format(
            events="""  event "e2"
    trigger: A_obs <= 8
    initial_value: true
    persistent: false
    use_values_from_trigger_time: true
    delay: 1.0
    assignment: k1 = A_obs
  end event""",
            actions="writeSBML({level=>2})",
        ),
    )
    assert p_nonpersist.returncode != 0

    # use_values_from_trigger_time=false requires L2V4+ or L3 (fails in L2V3 default)
    p_l2v3_uv = _run_cli(
        tmp_path,
        "ev_uv_l2v3.bngl",
        bngl_template.format(
            events="""  event "e3"
    trigger: time >= 1.0
    initial_value: true
    persistent: true
    use_values_from_trigger_time: false
    delay: 1.5
    assignment: k1 = A_obs
  end event""",
            actions="writeSBML({level=>2})",
        ),
    )
    assert p_l2v3_uv.returncode != 0

    # trigger known false at t=0 with persistent=true & useValuesFromTriggerTime=true remains valid in L2V3
    p_valid_l2 = _run_cli(
        tmp_path,
        "ev_valid_l2.bngl",
        bngl_template.format(
            events="""  event "e4"
    trigger: time >= 1.0
    initial_value: false
    persistent: true
    use_values_from_trigger_time: true
    assignment: x = 5
  end event""",
            actions="writeSBML({level=>2})",
        ),
    )
    assert p_valid_l2.returncode == 0, p_valid_l2.stderr + p_valid_l2.stdout

    # L3 export preserves full semantics cleanly and matches BNG3 ODE
    p_l3 = _run_cli(
        tmp_path,
        "ev_l3.bngl",
        bngl_template.format(
            events="""  event "ev_init_false"
    trigger: A_obs > 5
    initial_value: false
    persistent: true
    use_values_from_trigger_time: true
    assignment: x = 99
  end event""",
            actions='writeSBML({level=>3})\nsimulate({method=>"ode",t_end=>2,n_steps=>10})',
        ),
    )
    assert p_l3.returncode == 0, p_l3.stderr + p_l3.stdout
    l3_xml = (tmp_path / "ev_l3_sbml.xml").read_text(encoding="utf-8")
    assert _libsbml_errors(l3_xml) == []
    rr = _simulate_roadrunner(l3_xml, 2.0, 10, ["time", "A_obs", "x"])
    bng_obs = _read_table(tmp_path / "ev_l3.gdat")
    assert abs(float(rr["x"][-1]) - 99.0) < 1e-6
    assert np.allclose(rr["A_obs"], bng_obs["A_obs"], rtol=1e-4, atol=1e-6)


def test_r3_io_05_multi_intramolecular_bond(tmp_path: Path):
    """R3-IO-05: SbmlMultiWriter emits <multi:inSpeciesTypeBond> for 1-molecule intramolecular bonds."""
    bngl = """begin model
begin parameters
  k1 0.5
end parameters
begin molecule types
  A(b, b)
end molecule types
begin seed species
  A(b, b) 10
end seed species
begin observables
  Molecules A_loop A(b!1, b!1)
end observables
begin reaction rules
  A(b, b) -> A(b!1, b!1) k1
end reaction rules
end model
generate_network({overwrite=>1})
writeSBMLMulti()
simulate({method=>"ode",t_end=>2,n_steps=>10})
"""
    proc = _run_cli(tmp_path, "intra.bngl", bngl)
    assert proc.returncode == 0, proc.stderr + proc.stdout
    multi_path = tmp_path / "intra_sbml_multi.xml"
    multi_xml = multi_path.read_text(encoding="utf-8")
    assert "<multi:inSpeciesTypeBond " in multi_xml
    assert _libsbml_errors(multi_xml) == []

    bng_obs = _read_table(tmp_path / "intra.gdat")
    rt_model = bionetgen.from_sbml(multi_path.as_posix())
    rt_res = rt_model.simulate(method="ode", t_end=2.0, n_steps=10)
    assert np.allclose(
        rt_res.observables["A_loop"], bng_obs["A_loop"], rtol=1e-4, atol=1e-6
    )


def test_r3_io_06_multi_zero_order_compartment_volume(tmp_path: Path):
    """R3-IO-06: SbmlMultiWriter multiplies zero-order synthesis kineticLaw by product compartment volume."""
    bngl = """begin model
begin parameters
  k_syn 1.5
end parameters
begin compartments
  EC 3 2.0
end compartments
begin molecule types
  A()
end molecule types
begin seed species
  @EC:A() 1.0
end seed species
begin observables
  Molecules A_obs A()
end observables
begin reaction rules
  0 -> @EC:A() k_syn
end reaction rules
end model
generate_network({overwrite=>1})
writeSBMLMulti()
simulate({method=>"ode",t_end=>5,n_steps=>10})
"""
    proc = _run_cli(tmp_path, "zcomp.bngl", bngl)
    assert proc.returncode == 0, proc.stderr + proc.stdout
    multi_path = tmp_path / "zcomp_sbml_multi.xml"
    multi_xml = multi_path.read_text(encoding="utf-8")
    assert _libsbml_errors(multi_xml) == []
    assert "<ci>EC</ci>" in multi_xml
    assert "<ci> k_syn </ci>" in multi_xml

    bng_obs = _read_table(tmp_path / "zcomp.gdat")
    assert abs(float(bng_obs["A_obs"][-1]) - 16.0) < 1e-6
    rt_res = bionetgen.from_sbml(multi_path.as_posix()).simulate(
        method="ode", t_end=5.0, n_steps=10
    )
    assert np.allclose(
        rt_res.observables["A_obs"], bng_obs["A_obs"], rtol=1e-4, atol=1e-6
    )


def test_r3_io_07_multi_non_ground_species_obs_fail_closed(tmp_path: Path):
    """R3-IO-07: SbmlMultiWriter fails closed on non-ground Species observables while keeping ground ones working."""
    bad_bngl = """begin model
begin parameters
  k1 0.1
end parameters
begin molecule types
  A(a)
end molecule types
begin seed species
  A(a) 10
end seed species
begin observables
  Species A_sp A()
end observables
begin reaction rules
  A(a) + A(a) -> A(a!1).A(a!1) k1
end reaction rules
end model
writeSBMLMulti()
"""
    proc_bad = _run_cli(tmp_path, "ng_sp.bngl", bad_bngl)
    assert proc_bad.returncode != 0

    bad_bound_bngl = bad_bngl.replace("Species A_sp A()", "Species A_sp A(a!+)")
    proc_bad_bound = _run_cli(tmp_path, "ng_bound.bngl", bad_bound_bngl)
    assert proc_bad_bound.returncode != 0

    good_bngl = """begin model
begin parameters
  k1 0.1
end parameters
begin molecule types
  A(a)
end molecule types
begin seed species
  A(a) 10
end seed species
begin observables
  Species A_dimer A(a!1).A(a!1)
end observables
begin reaction rules
  A(a) + A(a) -> A(a!1).A(a!1) k1
end reaction rules
end model
writeSBMLMulti()
"""
    proc_good = _run_cli(tmp_path, "g_sp.bngl", good_bngl)
    assert proc_good.returncode == 0, proc_good.stderr + proc_good.stdout


def test_r3_io_08_multi_tfun_in_parameterized_function(tmp_path: Path):
    """R3-IO-08: SbmlMultiWriter passes time into parameterized function <bvar> when used in tfun()."""
    bngl = """begin model
begin parameters
  k1 1.0
end parameters
begin molecule types
  A()
  B()
end molecule types
begin seed species
  A() 10
  B() 0
end seed species
begin observables
  Molecules A_obs A()
  Molecules B_obs B()
end observables
begin functions
  f_tf(x) = x * tfun([0, 2], [1.0, 2.0], time)
end functions
begin reaction rules
  A() -> B() f_tf(k1)
end reaction rules
end model
writeSBMLMulti()
simulate({method=>"ode",t_end=>2,n_steps=>10})
"""
    proc = _run_cli(tmp_path, "mtfun.bngl", bngl)
    assert proc.returncode == 0, proc.stderr + proc.stdout
    multi_xml = (tmp_path / "mtfun_sbml_multi.xml").read_text(encoding="utf-8")
    assert _libsbml_errors(multi_xml) == []

    rr = _simulate_roadrunner(multi_xml, 2.0, 10, ["time", "A_obs", "B_obs"])
    bng_obs = _read_table(tmp_path / "mtfun.gdat")
    assert np.allclose(rr["A_obs"], bng_obs["A_obs"], rtol=1e-4, atol=1e-6)
    assert np.allclose(rr["B_obs"], bng_obs["B_obs"], rtol=1e-4, atol=1e-6)


@pytest.mark.parametrize(
    "case_name,xml_body,obs_cols,atomize",
    [
        (
            "a_assignRule_conc_V2",
            """<?xml version="1.0" encoding="UTF-8"?>
<sbml xmlns="http://www.sbml.org/sbml/level3/version2/core" level="3" version="2">
  <model id="m">
    <listOfCompartments><compartment id="C" spatialDimensions="3" size="2" constant="true"/></listOfCompartments>
    <listOfSpecies>
      <species id="S1" compartment="C" initialConcentration="5" hasOnlySubstanceUnits="false" boundaryCondition="false" constant="false"/>
      <species id="S2" compartment="C" initialConcentration="0" hasOnlySubstanceUnits="false" boundaryCondition="false" constant="false"/>
    </listOfSpecies>
    <listOfParameters><parameter id="k_eff" value="0" constant="false"/></listOfParameters>
    <listOfRules>
      <assignmentRule variable="k_eff"><math xmlns="http://www.w3.org/1998/Math/MathML"><apply><times/><cn>2</cn><apply><plus/><ci>S1</ci><cn>1</cn></apply></apply></math></assignmentRule>
    </listOfRules>
    <listOfReactions>
      <reaction id="r1" reversible="false">
        <listOfReactants><speciesReference species="S1" stoichiometry="1" constant="true"/></listOfReactants>
        <listOfProducts><speciesReference species="S2" stoichiometry="1" constant="true"/></listOfProducts>
        <kineticLaw><math xmlns="http://www.w3.org/1998/Math/MathML"><apply><times/><ci>k_eff</ci><ci>S1</ci><ci>C</ci></apply></math></kineticLaw>
      </reaction>
    </listOfReactions>
  </model>
</sbml>""",
            ["S1", "S2"],
            False,
        ),
        (
            "b_linear_assignRule_shadow",
            """<?xml version="1.0" encoding="UTF-8"?>
<sbml xmlns="http://www.sbml.org/sbml/level3/version2/core" level="3" version="2">
  <model id="m">
    <listOfCompartments><compartment id="C" spatialDimensions="3" size="2" constant="true"/></listOfCompartments>
    <listOfSpecies>
      <species id="S1" compartment="C" initialConcentration="5" hasOnlySubstanceUnits="false" boundaryCondition="false" constant="false"/>
      <species id="S2" compartment="C" initialConcentration="1" hasOnlySubstanceUnits="false" boundaryCondition="false" constant="false"/>
      <species id="S3" compartment="C" initialConcentration="0" hasOnlySubstanceUnits="false" boundaryCondition="false" constant="false"/>
    </listOfSpecies>
    <listOfParameters><parameter id="Stot" value="0" constant="false"/></listOfParameters>
    <listOfRules>
      <assignmentRule variable="Stot"><math xmlns="http://www.w3.org/1998/Math/MathML"><apply><plus/><ci>S1</ci><ci>S2</ci></apply></math></assignmentRule>
    </listOfRules>
    <listOfReactions>
      <reaction id="r1" reversible="false">
        <listOfReactants><speciesReference species="S1" stoichiometry="1" constant="true"/></listOfReactants>
        <listOfProducts><speciesReference species="S3" stoichiometry="1" constant="true"/></listOfProducts>
        <kineticLaw><math xmlns="http://www.w3.org/1998/Math/MathML"><apply><times/><ci>Stot</ci><ci>S1</ci><ci>C</ci></apply></math></kineticLaw>
      </reaction>
    </listOfReactions>
  </model>
</sbml>""",
            ["S1", "S2", "S3"],
            False,
        ),
        (
            "c_boundary_assignRule",
            """<?xml version="1.0" encoding="UTF-8"?>
<sbml xmlns="http://www.sbml.org/sbml/level3/version2/core" level="3" version="2">
  <model id="m">
    <listOfCompartments><compartment id="C" spatialDimensions="3" size="1" constant="true"/></listOfCompartments>
    <listOfSpecies>
      <species id="S1" compartment="C" initialConcentration="0" hasOnlySubstanceUnits="false" boundaryCondition="true" constant="false"/>
      <species id="S2" compartment="C" initialConcentration="0" hasOnlySubstanceUnits="false" boundaryCondition="false" constant="false"/>
    </listOfSpecies>
    <listOfRules>
      <assignmentRule variable="S1"><math xmlns="http://www.w3.org/1998/Math/MathML"><apply><plus/><cn>2</cn><csymbol definitionURL="http://www.sbml.org/sbml/symbols/time">time</csymbol></apply></math></assignmentRule>
    </listOfRules>
    <listOfReactions>
      <reaction id="r1" reversible="false">
        <listOfReactants><speciesReference species="S1" stoichiometry="1" constant="true"/></listOfReactants>
        <listOfProducts><speciesReference species="S2" stoichiometry="1" constant="true"/></listOfProducts>
        <kineticLaw><math xmlns="http://www.w3.org/1998/Math/MathML"><apply><times/><cn>1</cn><ci>S1</ci></apply></math></kineticLaw>
      </reaction>
    </listOfReactions>
  </model>
</sbml>""",
            ["S2"],
            False,
        ),
        (
            "d_atomize_V2_initConc",
            """<?xml version="1.0" encoding="UTF-8"?>
<sbml xmlns="http://www.sbml.org/sbml/level3/version2/core" level="3" version="2">
  <model id="m">
    <listOfCompartments><compartment id="C" spatialDimensions="3" size="2" constant="true"/></listOfCompartments>
    <listOfSpecies>
      <species id="S1" name="A" compartment="C" initialConcentration="5" hasOnlySubstanceUnits="false" boundaryCondition="false" constant="false"/>
      <species id="S2" name="B" compartment="C" initialConcentration="0" hasOnlySubstanceUnits="false" boundaryCondition="false" constant="false"/>
    </listOfSpecies>
    <listOfParameters><parameter id="k" value="0.5" constant="true"/></listOfParameters>
    <listOfReactions>
      <reaction id="r1" reversible="false">
        <listOfReactants><speciesReference species="S1" stoichiometry="1" constant="true"/></listOfReactants>
        <listOfProducts><speciesReference species="S2" stoichiometry="1" constant="true"/></listOfProducts>
        <kineticLaw><math xmlns="http://www.w3.org/1998/Math/MathML"><apply><times/><ci>k</ci><ci>S1</ci></apply></math></kineticLaw>
      </reaction>
    </listOfReactions>
  </model>
</sbml>""",
            ["S1", "S2"],
            True,
        ),
    ],
)
def test_r3_io_09_sbml_reader_fixes(
    tmp_path: Path, case_name: str, xml_body: str, obs_cols: list[str], atomize: bool
):
    """R3-SBML-07: Native C++ SbmlReader handles conc divisors, shadowed groups, boundary rules, and atomize volumes."""
    xml_path = tmp_path / f"{case_name}.xml"
    xml_path.write_text(xml_body, encoding="utf-8")
    all_species = ["S1", "S2"] + (["S3"] if "S3" in xml_body else [])
    rr = _simulate_roadrunner(xml_body, 2.0, 20, ["time"] + all_species)
    atom_arg = ", atomize=>1" if atomize else ""
    driver = f"""begin actions
  readFile({{file=>"{xml_path.as_posix()}"{atom_arg}}})
  simulate({{method=>"ode",t_end=>2.0,n_steps=>20,atol=>1e-10,rtol=>1e-8}})
end actions
"""
    proc = _run_cli(tmp_path, f"run_{case_name}.bngl", driver)
    assert proc.returncode == 0, proc.stderr + proc.stdout
    cdat_rows = np.loadtxt(tmp_path / f"run_{case_name}.cdat", ndmin=2)
    for sp_id in obs_cols:
        col_idx = int(sp_id[1:])
        assert np.allclose(cdat_rows[:, col_idx], rr[sp_id], rtol=1e-4, atol=1e-6)


def test_r3_io_10_xmlwriter_param_global_function():
    """R3-IO-10: XmlWriter allows parameterized global functions called with global parameters (and mixed scopes)."""
    bngl = """begin model
begin parameters
  k1 0.5
  k2 0.2
end parameters
begin molecule types
  A(s~0~1)
end molecule types
begin seed species
  A(s~0) 100
end seed species
begin observables
  Molecules A1 A(s~1)
end observables
begin functions
  rate_fn(a, b) = a + b * A1
end functions
begin reaction rules
  R1: A(s~0) -> A(s~1) rate_fn(k1, k2)
end reaction rules
end model
"""
    m = cpp.parse_string(bngl)
    xml_text = cpp.io.write_xml_string(m)
    root = ET.fromstring(xml_text)
    ns = {"sbml": "http://www.sbml.org/sbml/level3"}
    fn_node = root.find(".//sbml:Function[@id='__bng3_reaction_rate_RR1']", ns)
    assert fn_node is not None
    expr_node = fn_node.find("sbml:Expression", ns)
    assert (
        expr_node is not None
        and "k1" in (expr_node.text or "")
        and "k2" in (expr_node.text or "")
    )


def test_r3_io_11_sbml_writer_step_tfun_duplicate_x(tmp_path: Path):
    """R3-IO-11: SbmlWriter accepts duplicate x-values in step tfun tables."""
    bngl = """begin model
begin molecule types
  A()
end molecule types
begin seed species
  A() 0
end seed species
begin observables
  Molecules A_obs A()
end observables
begin reaction rules
  0 -> A() tfun([0, 1, 1, 2], [1, 1, 5, 5], time, method=>"step")
end reaction rules
end model
writeSBML()
simulate({method=>"ode",t_end=>2,n_steps=>20})
"""
    proc = _run_cli(tmp_path, "tfun_step.bngl", bngl)
    assert proc.returncode == 0, proc.stderr + proc.stdout
    sbml_xml = (tmp_path / "tfun_step_sbml.xml").read_text(encoding="utf-8")
    assert _libsbml_errors(sbml_xml) == []
    rr = _simulate_roadrunner(sbml_xml, 2.0, 20, ["time", "A_obs"])
    bng_obs = _read_table(tmp_path / "tfun_step.gdat")
    assert np.allclose(rr["A_obs"], bng_obs["A_obs"], rtol=1e-3, atol=1e-4)


def test_r3_io_12_matlab_rem_and_floor(tmp_path: Path):
    """R3-IO-12: MatlabWriter lowers BNGL % to rem() and rint(x) to floor((x) + 0.5)."""
    bngl = """begin model
begin parameters
  k_mod (-7) % 3
  k_rint rint(-0.5)
end parameters
begin molecule types
  A()
end molecule types
begin seed species
  A() 10
end seed species
begin observables
  Molecules A_obs A()
end observables
begin functions
  f_mod(x) = x % 3
  f_rint(x) = rint(x)
end functions
begin reaction rules
  A() -> 0 1.0 + f_mod(-A_obs) + f_rint(-0.5 * A_obs)
end reaction rules
end model
generate_network({overwrite=>1})
writeMfile()
"""
    proc = _run_cli(tmp_path, "mat_ops.bngl", bngl)
    assert proc.returncode == 0, proc.stderr + proc.stdout
    matlab_src = (tmp_path / "mat_ops.m").read_text(encoding="utf-8")
    assert "rem(" in matlab_src
    assert "mod(" not in matlab_src
    assert "floor((" in matlab_src
    assert "+ 0.5)" in matlab_src
    assert "round(" not in matlab_src


def test_r3_core_05_unit_aware_2d_and_compartmentless(tmp_path: Path):
    """R3-CORE-05: NetWriter handles 2D bimolecular um2/(item*s) and compartmentless/2D [s^-1] rates."""
    bngl_2d = """begin model
  setOption("units", "strict")
  setOption("NumberPerQuantityUnit", 6.02214076e23)
  begin units
    unit um2 = um^2
    unit k2d = um2 / (item * second)
  end units
  begin parameters
    A_pm 10.0 [um2]
    k_on 0.1 [k2d]
    R0 100 [item]
    L0 100 [item]
  end parameters
  begin compartments
    PM 2 A_pm [um2]
  end compartments
  begin molecule types
    R(l)
    L(r)
  end molecule types
  begin seed species
    @PM:R(l) R0
    @PM:L(r) L0
  end seed species
  begin observables
    Molecules Complex R(l!1).L(r!1)
  end observables
  begin reaction rules
    @PM:R(l) + @PM:L(r) -> @PM:R(l!1).L(r!1) k_on
  end reaction rules
end model
generate_network({overwrite=>1})
writeSBML()
simulate({method=>"ode",t_end=>2,n_steps=>10})
"""
    proc_2d = _run_cli(tmp_path, "u2d.bngl", bngl_2d)
    assert proc_2d.returncode == 0, proc_2d.stderr + proc_2d.stdout
    net_2d = (tmp_path / "u2d.net").read_text(encoding="utf-8")
    assert "*k_on" in net_2d
    rxn_coeff = next(
        line.split()[3].split("*")[0] for line in net_2d.splitlines() if "*k_on" in line
    )
    assert float(rxn_coeff) == pytest.approx(0.1, rel=1e-12)

    bngl_2d_unimol = """begin model
  setOption("units", "strict")
  begin units
    unit um2 = um^2
  end units
  begin parameters
    A_pm 10.0 [um2]
    k 1 [s^-1]
  end parameters
  begin compartments
    PM 2 A_pm [um2]
  end compartments
  begin molecule types
    A(b~0~1)
  end molecule types
  begin seed species
    @PM:A(b~0) 100 [item]
  end seed species
  begin reaction rules
    @PM:A(b~0) -> @PM:A(b~1) k
  end reaction rules
end model
generate_network({overwrite=>1})
simulate({method=>"ode",t_end=>2,n_steps=>10})
"""
    proc_2d_uni = _run_cli(tmp_path, "u2d_uni.bngl", bngl_2d_unimol)
    assert proc_2d_uni.returncode == 0, proc_2d_uni.stderr + proc_2d_uni.stdout

    bngl_nocomp = """begin model
  setOption("units", "strict")
  begin parameters
    k 1 [s^-1]
  end parameters
  begin molecule types
    A(b~0~1)
  end molecule types
  begin seed species
    A(b~0) 100 [item]
  end seed species
  begin reaction rules
    A(b~0) -> A(b~1) k
  end reaction rules
end model
generate_network({overwrite=>1})
simulate({method=>"ode",t_end=>2,n_steps=>10})
"""
    proc_nocomp = _run_cli(tmp_path, "unocomp.bngl", bngl_nocomp)
    assert proc_nocomp.returncode == 0, proc_nocomp.stderr + proc_nocomp.stdout

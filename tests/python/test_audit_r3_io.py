"""Regression tests for Round 3 adversarial IO audit findings (IO-NEW-1..IO-NEW-8)."""

from __future__ import annotations

import os
import shutil
import subprocess
import xml.etree.ElementTree as ET
from pathlib import Path

import libsbml
import numpy as np
import pytest
import roadrunner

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
) -> subprocess.CompletedProcess[str]:
    bng_cpp = _require_bng_cpp()
    bngl = tmp_path / name
    bngl.write_text(source, encoding="utf-8")
    env = dict(os.environ, OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1")
    return subprocess.run(
        [str(bng_cpp), bngl.as_posix()],
        cwd=str(tmp_path),
        env=env,
        capture_output=True,
        text=True,
    )


def _sbml_errors(xml_text: str) -> list[str]:
    doc = libsbml.readSBMLFromString(xml_text)
    doc.checkConsistency()
    errors = []
    for idx in range(doc.getNumErrors()):
        err = doc.getError(idx)
        if err.isError() or err.isFatal():
            errors.append(f"[{err.getErrorId()}] {err.getMessage().strip()}")
    return errors


def _simulate_roadrunner(
    sbml_xml: str, t_end: float, n_steps: int, selections: list[str]
) -> dict[str, np.ndarray]:
    rr = roadrunner.RoadRunner(sbml_xml)
    rr.integrator.absolute_tolerance = 1e-12
    rr.integrator.relative_tolerance = 1e-10
    result = rr.simulate(0.0, t_end, n_steps + 1, selections=selections)
    return {
        col: np.asarray(result[:, i], dtype=float) for i, col in enumerate(selections)
    }


def _parse_gdat(path: Path) -> dict[str, np.ndarray]:
    lines = path.read_text(encoding="utf-8").splitlines()
    header = lines[0].lstrip("#").split()
    data = np.loadtxt(path, ndmin=2)
    return {name: data[:, idx] for idx, name in enumerate(header)}


# ---------------------------------------------------------------------------
# IO-NEW-1: XmlWriter time-dependent parameters
# ---------------------------------------------------------------------------
def test_io_new_1_xml_writer_time_dependent_parameters():
    """IO-NEW-1: XmlWriter preserves time-dependent parameters instead of zeroing or folding at t=0."""
    bngl = """begin model
begin parameters
  k_t 1 + 2*time
  k_dep 3*k_t
  k_tf tfun([0, 1, 2], [1, 5, 1], time)
end parameters
begin molecule types
  A(s~0~1)
  B()
end molecule types
begin seed species
  A(s~0) 100
end seed species
begin observables
  Molecules ObsA A(s~0)
end observables
begin functions
  f_loc(x) = k_t * ObsA(x)
end functions
begin reaction rules
  R_bare: A(s~0) -> B() k_t
  R_trans: A(s~0) -> B() k_dep
  R_comp: A(s~0) -> B() k_t + 1
  R_tf: A(s~0) -> B() 0.1 * k_tf
  R_loc: A(s~0)%x -> A(s~1)%x f_loc(x)
end reaction rules
end model
"""
    model = cpp.parse_string(bngl)
    xml_text = cpp.io.write_xml_string(model)
    root = ET.fromstring(xml_text)
    ns = {"s": "http://www.sbml.org/sbml/level3"}

    # Parameters report true t=0 values rather than stale 0
    params = {
        p.attrib["id"]: float(p.attrib["value"])
        for p in root.findall(".//s:ListOfParameters/s:Parameter", ns)
    }
    assert params["k_t"] == pytest.approx(1.0)
    assert params["k_dep"] == pytest.approx(3.0)
    assert params["k_tf"] == pytest.approx(1.0)

    # All 5 rules must use Function rate laws (never Ele with k_t or folded constants)
    rules = {
        r.attrib["name"]: r.find("s:RateLaw", ns)
        for r in root.findall(".//s:ListOfReactionRules/s:ReactionRule", ns)
    }
    for rule_name in ("R_bare", "R_trans", "R_comp", "R_tf", "R_loc"):
        rl = rules[rule_name]
        assert rl is not None
        assert (
            rl.attrib["type"] == "Function"
        ), f"{rule_name} should use Function RateLaw"

    # Generated and declared functions must expand time-dependent params into Time references
    funcs = {
        f.attrib["id"]: f for f in root.findall(".//s:ListOfFunctions/s:Function", ns)
    }
    for rule_name in ("R_bare", "R_trans", "R_comp", "R_tf"):
        fn_name = rules[rule_name].attrib["name"]
        fn_elem = funcs[fn_name]
        refs = {
            (ref.attrib["name"], ref.attrib["type"])
            for ref in fn_elem.findall("s:ListOfReferences/s:Reference", ns)
        }
        assert ("time", "Time") in refs, f"{rule_name} function missing Time reference"
        for timed_param in ("k_t", "k_dep", "k_tf"):
            assert (timed_param, "Constant") not in refs

    # TFUN-backed time-dependent parameter must emit a TFUN function element
    tf_fn_elem = funcs[rules["R_tf"].attrib["name"]]
    assert tf_fn_elem.attrib.get("type") == "TFUN"
    assert tf_fn_elem.attrib.get("ctrName") == "time"

    # Local function referencing k_t must also expand k_t into a Time reference
    loc_fn = funcs["f_loc"]
    loc_refs = {
        (ref.attrib["name"], ref.attrib["type"])
        for ref in loc_fn.findall("s:ListOfReferences/s:Reference", ns)
    }
    assert ("time", "Time") in loc_refs
    assert ("k_t", "Constant") not in loc_refs


# ---------------------------------------------------------------------------
# IO-NEW-2: XmlWriter rejects unit-aware models
# ---------------------------------------------------------------------------
def test_io_new_2_xml_writer_rejects_units():
    """IO-NEW-2: XmlWriter::write fails closed on unit-aware models while keeping structural export."""
    bngl_units = """begin model
begin parameters
  k1 30 [minute^-1]
end parameters
begin compartments
  C 3 1e-12 [L]
end compartments
begin molecule types
  A()
  B()
end molecule types
begin seed species
  @C:A() 1.0 [uM]
end seed species
begin reaction rules
  A() -> B() k1
end reaction rules
end model
"""
    model = cpp.parse_string(bngl_units)
    with pytest.raises(RuntimeError, match="(?i)unit"):
        cpp.io.write_xml_string(model)

    # Structural XML export remains available for non-executing inspection
    structural_xml = cpp.io.write_xml_string_structural(model)
    assert "<ListOfParameters>" in structural_xml


# ---------------------------------------------------------------------------
# IO-NEW-3: XmlWriter rejects non-static Sat/MM/Hill rate arguments
# ---------------------------------------------------------------------------
@pytest.mark.parametrize(
    "rate_expr",
    [
        "Sat(kcat + ObsA, Km)",
        "MM(kcat * (1 + time), Km)",
        "Hill(kcat, Km + ObsA, 2)",
        "Sat(k_t, Km)",
    ],
)
def test_io_new_3_xml_writer_rejects_non_static_sat_mm_hill(rate_expr: str):
    """IO-NEW-3: XmlWriter fails closed on non-static Sat/MM/Hill rate law arguments."""
    bngl = f"""begin model
begin parameters
  kcat 2.0
  Km 10.0
  k_t 1 + time
end parameters
begin molecule types
  A()
  B()
  E()
end molecule types
begin seed species
  A() 50
  E() 5
end seed species
begin observables
  Molecules ObsA A()
end observables
begin reaction rules
  R1: A() + E() -> B() + E() {rate_expr}
end reaction rules
end model
"""
    model = cpp.parse_string(bngl)
    with pytest.raises(RuntimeError, match="(?i)non-static"):
        cpp.io.write_xml_string(model)


def test_io_new_3_xml_writer_allows_static_sat_mm_hill():
    """IO-NEW-3 positive control: statically evaluable Sat/MM/Hill expressions still export cleanly."""
    bngl = """begin model
begin parameters
  kcat 2.0
  Km 10.0
end parameters
begin molecule types
  A()
  B()
  E()
end molecule types
begin seed species
  A() 50
  E() 5
end seed species
begin reaction rules
  R_sat: A() -> B() Sat(2*kcat, Km/2)
  R_mm: A() + E() -> B() + E() MM(2*kcat, Km)
  R_hill: A() -> B() Hill(2*kcat, Km, 2)
end reaction rules
end model
"""
    model = cpp.parse_string(bngl)
    xml_text = cpp.io.write_xml_string(model)
    root = ET.fromstring(xml_text)
    ns = {"s": "http://www.sbml.org/sbml/level3"}
    types = [
        rl.attrib["type"]
        for rl in root.findall(".//s:ListOfReactionRules/s:ReactionRule/s:RateLaw", ns)
    ]
    assert types == ["Sat", "MM", "Hill"]


# ---------------------------------------------------------------------------
# IO-NEW-4: SbmlMultiWriter rejects unsupported BNGL rule modifiers
# ---------------------------------------------------------------------------
@pytest.mark.parametrize(
    "rule_line",
    [
        "A(b) -> 0 k1 DeleteMolecules",
        "A(b)@EC -> A(b)@CP k1 MoveConnected",
        "A(b) -> B() k1 MatchOnce",
        "A(b) -> 0 k1 exclude_reactants(1,B())",
        "A(b) -> 0 k1 include_reactants(1,B())",
        "A(b) -> A(b) k1 exclude_products(1,B())",
        "A(b) -> A(b) k1 include_products(1,B())",
    ],
)
def test_io_new_4_sbml_multi_rejects_unsupported_rule_modifiers(rule_line: str):
    """IO-NEW-4: SbmlMultiWriter fails closed on non-TotalRate BNGL rule modifiers."""
    bngl = f"""begin model
begin parameters
  k1 0.5
end parameters
begin compartments
  EC 3 1
  PM 2 1 EC
  CP 3 1 PM
end compartments
begin molecule types
  A(b)
  B()
end molecule types
begin seed species
  @EC:A(b) 10
  @EC:B() 5
end seed species
begin reaction rules
  {rule_line}
end reaction rules
end model
"""
    model = cpp.parse_string(bngl)
    with pytest.raises(ValueError, match="(?i)modifier"):
        cpp.viz.write_sbml_multi(model)


# ---------------------------------------------------------------------------
# IO-NEW-5: SbmlMultiWriter rejects local-function scope labels & scoped obs
# ---------------------------------------------------------------------------
@pytest.mark.parametrize(
    "bngl",
    [
        """begin model
begin parameters
  k 0.5
end parameters
begin molecule types
  A(s~0~1)
end molecule types
begin seed species
  A(s~0) 10
end seed species
begin observables
  Molecules ObsA A(s~0)
end observables
begin functions
  f(x) = k * ObsA(x)
end functions
begin reaction rules
  A(s~0)%x -> A(s~1)%x f(x)
end reaction rules
end model
""",
        """begin model
begin parameters
  k 0.5
end parameters
begin molecule types
  A(s~0~1)
end molecule types
begin seed species
  A(s~0) 10
end seed species
begin observables
  Molecules ObsA A(s~0)
end observables
begin functions
  f(x) = k * ObsA(x)
end functions
begin reaction rules
  %x:A(s~0) -> %x:A(s~1) f(x)
end reaction rules
end model
""",
        """begin model
begin parameters
  k 0.5
end parameters
begin molecule types
  A(s~0~1)
end molecule types
begin seed species
  A(s~0) 10
end seed species
begin observables
  Molecules ObsA A(s~0)
end observables
begin functions
  f(x) = k * ObsA(x)
end functions
begin reaction rules
  A(s~0%x) -> A(s~1%x) f(x)
end reaction rules
end model
""",
        """begin model
begin parameters
  k 0.5
end parameters
begin molecule types
  A(s~0~1)
end molecule types
begin seed species
  A(s~0) 10
end seed species
begin observables
  Molecules ObsA A(s~0)
end observables
begin functions
  f(x) = k * ObsA(x)
end functions
begin reaction rules
  A(s~0) -> A(s~1) k
end reaction rules
end model
""",
    ],
)
def test_io_new_5_sbml_multi_rejects_local_function_scopes(bngl: str):
    """IO-NEW-5: SbmlMultiWriter fails closed on local-function scope labels and scoped observables."""
    model = cpp.parse_string(bngl)
    with pytest.raises(ValueError, match="(?i)local"):
        cpp.viz.write_sbml_multi(model)


def test_io_new_5_sbml_multi_allows_ordinary_parameterized_function():
    """IO-NEW-5 positive control: ordinary parameterized math functions still export valid SBML-Multi."""
    bngl = """begin model
begin parameters
  k 0.5
end parameters
begin molecule types
  A(s~0~1)
end molecule types
begin seed species
  A(s~0) 10
end seed species
begin functions
  scale(x) = 2 * x
end functions
begin reaction rules
  A(s~0) -> A(s~1) scale(k)
end reaction rules
end model
"""
    model = cpp.parse_string(bngl)
    sbml_xml = cpp.viz.write_sbml_multi(model)
    assert _sbml_errors(sbml_xml) == []


# ---------------------------------------------------------------------------
# IO-NEW-6: SbmlReader resolves MathML <csymbol> via definitionURL
# ---------------------------------------------------------------------------
@pytest.mark.parametrize(
    ("case_name", "extra_params", "kinetic_math"),
    [
        (
            "renamed_time",
            "",
            """<apply><times/>
                 <apply><plus/><cn>1</cn>
                   <csymbol encoding="text" definitionURL="http://www.sbml.org/sbml/symbols/time">T_sim</csymbol>
                 </apply>
                 <ci>S1</ci>
               </apply>""",
        ),
        (
            "empty_time",
            "",
            """<apply><times/>
                 <apply><plus/><cn>1</cn>
                   <csymbol encoding="text" definitionURL="http://www.sbml.org/sbml/symbols/time"/>
                 </apply>
                 <ci>S1</ci>
               </apply>""",
        ),
        (
            "shadowed_t_param",
            '<parameter id="t" value="100" constant="true"/>',
            """<apply><times/>
                 <apply><plus/><cn>1</cn>
                   <csymbol encoding="text" definitionURL="http://www.sbml.org/sbml/symbols/time">t</csymbol>
                 </apply>
                 <ci>S1</ci>
               </apply>""",
        ),
        (
            "avogadro_csymbol",
            "",
            """<apply><times/>
                 <cn type="e-notation">1<sep/>-24</cn>
                 <csymbol encoding="text" definitionURL="http://www.sbml.org/sbml/symbols/avogadro">N_A</csymbol>
                 <ci>S1</ci>
               </apply>""",
        ),
    ],
)
def test_io_new_6_sbml_reader_csymbol_definition_url(
    tmp_path: Path, case_name: str, extra_params: str, kinetic_math: str
):
    """IO-NEW-6: SbmlReader resolves time and avogadro csymbols by definitionURL, matching RoadRunner."""
    params_block = (
        f"<listOfParameters>{extra_params}</listOfParameters>" if extra_params else ""
    )
    sbml_xml = f"""<?xml version="1.0" encoding="UTF-8"?>
<sbml xmlns="http://www.sbml.org/sbml/level3/version1/core" level="3" version="1">
  <model id="csym_{case_name}">
    <listOfCompartments>
      <compartment id="C" spatialDimensions="3" size="1" constant="true"/>
    </listOfCompartments>
    <listOfSpecies>
      <species id="S1" compartment="C" initialAmount="10" hasOnlySubstanceUnits="true" boundaryCondition="false" constant="false"/>
      <species id="S2" compartment="C" initialAmount="0" hasOnlySubstanceUnits="true" boundaryCondition="false" constant="false"/>
    </listOfSpecies>
    {params_block}
    <listOfReactions>
      <reaction id="r1" reversible="false" fast="false">
        <listOfReactants><speciesReference species="S1" stoichiometry="1" constant="true"/></listOfReactants>
        <listOfProducts><speciesReference species="S2" stoichiometry="1" constant="true"/></listOfProducts>
        <kineticLaw>
          <math xmlns="http://www.w3.org/1998/Math/MathML">
            {kinetic_math}
          </math>
        </kineticLaw>
      </reaction>
    </listOfReactions>
  </model>
</sbml>
"""
    xml_path = tmp_path / f"{case_name}.xml"
    xml_path.write_text(sbml_xml, encoding="utf-8")

    rr = _simulate_roadrunner(sbml_xml, 1.0, 20, ["time", "S1", "S2"])
    driver = f"""begin actions
  readFile({{file=>"{xml_path.as_posix()}"}})
  simulate({{method=>"ode",t_end=>1.0,n_steps=>20,atol=>1e-10,rtol=>1e-8}})
end actions
"""
    proc = _run_cli(tmp_path, f"run_{case_name}.bngl", driver)
    assert proc.returncode == 0, proc.stderr + proc.stdout
    cdat = np.loadtxt(tmp_path / f"run_{case_name}.cdat", ndmin=2)
    assert np.allclose(cdat[:, 1], rr["S1"], rtol=1e-4, atol=1e-6)
    assert np.allclose(cdat[:, 2], rr["S2"], rtol=1e-4, atol=1e-6)


def test_io_new_6_sbml_reader_rejects_unknown_csymbol(tmp_path: Path):
    """IO-NEW-6: SbmlReader fails closed on unknown MathML csymbol definitionURLs."""
    sbml_xml = """<?xml version="1.0" encoding="UTF-8"?>
<sbml xmlns="http://www.sbml.org/sbml/level3/version1/core" level="3" version="1">
  <model id="bad_csym">
    <listOfCompartments>
      <compartment id="C" spatialDimensions="3" size="1" constant="true"/>
    </listOfCompartments>
    <listOfSpecies>
      <species id="S1" compartment="C" initialAmount="10" hasOnlySubstanceUnits="true" boundaryCondition="false" constant="false"/>
    </listOfSpecies>
    <listOfReactions>
      <reaction id="r1" reversible="false" fast="false">
        <listOfReactants><speciesReference species="S1" stoichiometry="1" constant="true"/></listOfReactants>
        <kineticLaw>
          <math xmlns="http://www.w3.org/1998/Math/MathML">
            <csymbol encoding="text" definitionURL="http://example.org/unknown">mystery</csymbol>
          </math>
        </kineticLaw>
      </reaction>
    </listOfReactions>
  </model>
</sbml>
"""
    xml_path = tmp_path / "bad_csym.xml"
    xml_path.write_text(sbml_xml, encoding="utf-8")
    res = cpp.io.read_sbml(str(xml_path))
    assert not res["success"]
    assert "csymbol" in res["error"].lower()


# ---------------------------------------------------------------------------
# IO-NEW-7: SbmlWriter rejects events assigning to constant ($) species
# ---------------------------------------------------------------------------
def test_io_new_7_sbml_writer_rejects_event_on_constant_species(tmp_path: Path):
    """IO-NEW-7: SbmlWriter fails closed when bng3_events assigns to a constant ($) species."""
    bngl_const = """begin model
begin parameters
  k 0.5
end parameters
begin molecule types
  A()
  B()
end molecule types
begin seed species
  $A() 10
  B() 0
end seed species
begin observables
  Molecules A_obs A()
  Molecules B_obs B()
end observables
begin reaction rules
  A() -> B() k
end reaction rules
begin bng3_events version 1
  event "ev1"
    trigger: time >= 1
    initial_value: false
    persistent: true
    use_values_from_trigger_time: true
    assignment: A_obs = 20
  end event
end bng3_events
end model
"""
    model = cpp.parse_string(bngl_const)
    net = cpp.generate_network(model)
    with pytest.raises(RuntimeError, match="(?i)constant species"):
        cpp.io.write_sbml(model, net, str(tmp_path / "const_ev.xml"))

    # Positive control: non-constant species event exports valid SBML
    bngl_nonconst = bngl_const.replace("$A() 10", "A() 10")
    model_ok = cpp.parse_string(bngl_nonconst)
    net_ok = cpp.generate_network(model_ok)
    ok_path = tmp_path / "nonconst_ev.xml"
    cpp.io.write_sbml(model_ok, net_ok, str(ok_path))
    assert _sbml_errors(ok_path.read_text(encoding="utf-8")) == []


# ---------------------------------------------------------------------------
# IO-NEW-8: NetReader handles TFUN parameters & time-dependent compartments
# ---------------------------------------------------------------------------
def test_io_new_8_net_reader_tfun_and_time_dependent_compartment(tmp_path: Path):
    """IO-NEW-8: NetReader parses TFUN parameter expressions and time-dependent compartment volumes."""
    source = """begin model
begin parameters
  V_t 1 + time
  k_tf tfun([0, 1, 2], [0.02, 0.08, 0.02], time)
end parameters
begin compartments
  C 3 V_t
end compartments
begin molecule types
  A()
  B()
end molecule types
begin seed species
  @C:A() 50
  @C:B() 0
end seed species
begin observables
  Molecules ObsA A()
  Molecules ObsB B()
end observables
begin reaction rules
  A() + A() -> B() k_tf
end reaction rules
end model
begin actions
  generate_network({overwrite=>1})
  writeNetwork({overwrite=>1})
  simulate({method=>"ode",t_end=>2.0,n_steps=>20,atol=>1e-10,rtol=>1e-8})
end actions
"""
    proc_direct = _run_cli(tmp_path, "direct.bngl", source)
    assert proc_direct.returncode == 0, proc_direct.stderr + proc_direct.stdout
    net_path = tmp_path / "direct.net"
    assert net_path.is_file()

    reload_driver = f"""begin actions
  readFile({{file=>"{net_path.as_posix()}"}})
  simulate({{method=>"ode",t_end=>2.0,n_steps=>20,atol=>1e-10,rtol=>1e-8}})
end actions
"""
    proc_reload = _run_cli(tmp_path, "reload.bngl", reload_driver)
    assert proc_reload.returncode == 0, proc_reload.stderr + proc_reload.stdout

    direct_gdat = _parse_gdat(tmp_path / "direct.gdat")
    reload_gdat = _parse_gdat(tmp_path / "reload.gdat")
    assert np.allclose(reload_gdat["ObsA"], direct_gdat["ObsA"], rtol=1e-4, atol=1e-6)
    assert np.allclose(reload_gdat["ObsB"], direct_gdat["ObsB"], rtol=1e-4, atol=1e-6)

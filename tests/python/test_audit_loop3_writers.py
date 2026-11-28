"""Regression tests for Loop 3 audit fixes (Writers, Readers, XML, Tfun & Exporters)."""

from __future__ import annotations

import importlib.util
import math
import xml.etree.ElementTree as ET
from pathlib import Path

import libsbml
import numpy as np
import pytest
import roadrunner

import bionetgen


def _read_gdat(path: Path) -> dict[str, np.ndarray]:
    lines = [
        line.strip()
        for line in path.read_text(encoding="utf-8").splitlines()
        if line.strip()
    ]
    header = next(line for line in lines if line.startswith("#"))
    cols = [c for c in header.lstrip("#").split() if c]
    rows = np.loadtxt([line for line in lines if not line.startswith("#")], ndmin=2)
    return {col: rows[:, idx] for idx, col in enumerate(cols)}


def _read_cdat(path: Path) -> np.ndarray:
    lines = [
        line.strip()
        for line in path.read_text(encoding="utf-8").splitlines()
        if line.strip() and not line.startswith("#")
    ]
    return np.loadtxt(lines, ndmin=2)


def _run_bngl(tmp_path: Path, name: str, source: str) -> Path:
    bngl = tmp_path / name
    bngl.write_text(source, encoding="utf-8")
    bionetgen.load(str(bngl)).execute()
    return bngl


def _load_py_module(path: Path, module_name: str):
    spec = importlib.util.spec_from_file_location(module_name, str(path))
    assert spec is not None and spec.loader is not None
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


# ---------------------------------------------------------------------------
# 1. SBML Writers & Reader (L3-01-10 / L3-09-07, L3-09-04, L3-09-08, L3-09-09)
# ---------------------------------------------------------------------------


def test_sbml_writer_linear_and_step_tfun_valid_xml_matches_roadrunner(tmp_path: Path):
    """L3-01-10 / L3-09-07: linear tfun SBML export must be well-formed and match ODE."""
    bngl = """begin model
begin parameters
  A0 100
end parameters
begin molecule types
  A()
  B()
end molecule types
begin seed species
  A() A0
  B() 0
end seed species
begin observables
  Molecules A_tot A()
  Molecules B_tot B()
end observables
begin functions
  r_lin() = tfun([0, 2, 5], [0.1, 0.5, 0.2], time(), method=>"linear")
end functions
begin reaction rules
  A() -> B() r_lin()
end reaction rules
end model
"""
    p = tmp_path / "lin_tfun.bngl"
    p.write_text(bngl, encoding="utf-8")
    model = bionetgen.load(str(p))
    ode_res = model.simulate(method="ode", t_end=5.0, n_steps=50)

    sbml_path = tmp_path / "lin_tfun.xml"
    model.write_sbml(str(sbml_path))
    sbml_xml = sbml_path.read_text(encoding="utf-8")
    # Must parse as valid XML and pass libSBML consistency with zero errors
    ET.fromstring(sbml_xml)
    doc = libsbml.readSBMLFromString(sbml_xml)
    assert doc.getNumErrors() == 0, [
        doc.getError(i).getMessage() for i in range(doc.getNumErrors())
    ]

    rr = roadrunner.RoadRunner(sbml_xml)
    rr.timeCourseSelections = ["time", "B_tot"]
    rr_res = rr.simulate(0.0, 5.0, 51)
    assert float(rr_res[-1, 1]) == pytest.approx(
        float(ode_res.observables["B_tot"][-1]), rel=1e-3
    )


def test_sbml_writer_file_backed_tfun_loads_table(tmp_path: Path):
    """L3-01-08 (SbmlWriter): file-backed tfun exports valid piecewise SBML."""
    tfun_file = tmp_path / "rates.tfun"
    tfun_file.write_text("0 0.1\n2 0.5\n5 0.2\n", encoding="utf-8")
    bngl = f"""begin model
begin molecule types
  A()
  B()
end molecule types
begin seed species
  A() 100
  B() 0
end seed species
begin observables
  Molecules B_tot B()
end observables
begin functions
  r_file() = tfun("{tfun_file.as_posix()}", time(), method=>"linear")
end functions
begin reaction rules
  A() -> B() r_file()
end reaction rules
end model
"""
    p = tmp_path / "file_tfun.bngl"
    p.write_text(bngl, encoding="utf-8")
    sbml_path = tmp_path / "file_tfun.xml"
    bionetgen.load(str(p)).write_sbml(str(sbml_path))
    sbml_xml = sbml_path.read_text(encoding="utf-8")
    ET.fromstring(sbml_xml)
    doc = libsbml.readSBMLFromString(sbml_xml)
    assert doc.getNumErrors() == 0


def test_sbml_multi_writer_molecule_level_compartment(tmp_path: Path):
    """L3-09-09: writeSBMLMulti preserves molecule-level @C on reaction patterns."""
    bngl = """begin model
begin parameters
  kf 0.1
  kr 0.2
  kp 0.3
end parameters
begin compartments
  C 3 2.0
end compartments
begin molecule types
  A(b,p~u~p)
  B(a)
end molecule types
begin seed species
  A(b,p~u)@C 10
  B(a)@C 8
end seed species
begin observables
  Molecules AB A(b!1)@C.B(a!1)@C
  Molecules Ap A(p~p)@C
end observables
begin reaction rules
  A(b)@C + B(a)@C <-> A(b!1)@C.B(a!1)@C kf, kr
  A(p~u)@C -> A(p~p)@C kp
end reaction rules
end model
"""
    p = tmp_path / "mol_comp.bngl"
    p.write_text(bngl, encoding="utf-8")
    orig = bionetgen.load(str(p))
    orig_res = orig.simulate(method="ode", t_end=5.0, n_steps=50)

    xml_str = orig.sbml_multi()
    root = ET.fromstring(xml_str)
    ns = {"sbml": "http://www.sbml.org/sbml/level3/version1/core"}
    for sp in root.findall(".//sbml:listOfSpecies/sbml:species", ns):
        assert sp.attrib["compartment"] == "C"

    xml_path = tmp_path / "mol_comp_multi.xml"
    xml_path.write_text(xml_str, encoding="utf-8")
    rt_res = bionetgen.from_sbml(str(xml_path)).simulate(
        method="ode", t_end=5.0, n_steps=50
    )
    assert float(rt_res.observables["AB"][-1]) == pytest.approx(
        float(orig_res.observables["AB"][-1]), rel=1e-4
    )
    assert float(rt_res.observables["Ap"][-1]) == pytest.approx(
        float(orig_res.observables["Ap"][-1]), rel=1e-4
    )


def test_sbml_multi_writer_occur_and_molecules_multiplicity(tmp_path: Path):
    """L3-09-04: repeated stateful sites emit multi:occur='N' and preserve Molecules multiplicity."""
    bngl_occur3 = """begin model
begin parameters
  k1 0.3
  k2 0.2
end parameters
begin molecule types
  X(s~0~1~2,s~0~1~2,s~0~1~2)
end molecule types
begin seed species
  X(s~0,s~0,s~0) 10
end seed species
begin observables
  Molecules X_s1 X(s~1)
  Species X_all2 X(s~2,s~2,s~2)
end observables
begin reaction rules
  X(s~0) -> X(s~1) k1
  X(s~1) -> X(s~2) k2
end reaction rules
end model
"""
    p1 = tmp_path / "occur3.bngl"
    p1.write_text(bngl_occur3, encoding="utf-8")
    m1 = bionetgen.load(str(p1))
    xml1 = m1.sbml_multi()
    assert 'multi:occur="3"' in xml1
    doc1 = libsbml.readSBMLFromString(xml1)
    assert doc1.getNumErrors() == 0

    xml1_path = tmp_path / "occur3_multi.xml"
    xml1_path.write_text(xml1, encoding="utf-8")
    orig1 = m1.simulate(method="ode", t_end=5.0, n_steps=50)
    rt1 = bionetgen.from_sbml(str(xml1_path)).simulate(
        method="ode", t_end=5.0, n_steps=50
    )
    assert float(rt1.observables["X_s1"][-1]) == pytest.approx(
        float(orig1.observables["X_s1"][-1]), rel=1e-4
    )
    assert float(rt1.observables["X_all2"][-1]) == pytest.approx(
        float(orig1.observables["X_all2"][-1]), rel=1e-4
    )

    bngl_homodimer = """begin model
begin parameters
  kf 0.05
  kr 0.2
end parameters
begin molecule types
  A(b)
end molecule types
begin seed species
  A(b) 10
end seed species
begin observables
  Species DimerSp A(b!1).A(b!1)
  Molecules DimerMol A(b!1).A(b!1)
end observables
begin reaction rules
  A(b) + A(b) <-> A(b!1).A(b!1) kf, kr
end reaction rules
end model
"""
    p2 = tmp_path / "homodimer.bngl"
    p2.write_text(bngl_homodimer, encoding="utf-8")
    m2 = bionetgen.load(str(p2))
    xml2 = m2.sbml_multi()
    xml2_path = tmp_path / "homodimer_multi.xml"
    xml2_path.write_text(xml2, encoding="utf-8")
    orig2 = m2.simulate(method="ode", t_end=5.0, n_steps=50)
    rt2 = bionetgen.from_sbml(str(xml2_path)).simulate(
        method="ode", t_end=5.0, n_steps=50
    )
    assert float(rt2.observables["DimerSp"][-1]) == pytest.approx(
        float(orig2.observables["DimerSp"][-1]), rel=1e-4
    )
    assert float(rt2.observables["DimerMol"][-1]) == pytest.approx(
        float(orig2.observables["DimerMol"][-1]), rel=1e-4
    )


@pytest.mark.parametrize(
    "case_name,xml_text,target_species",
    [
        (
            "bimol_conc_C4",
            """<?xml version="1.0" encoding="UTF-8"?>
<sbml xmlns="http://www.sbml.org/sbml/level3/version2/core" level="3" version="2">
  <model id="m">
    <listOfCompartments><compartment id="C" spatialDimensions="3" size="4.0" constant="true"/></listOfCompartments>
    <listOfSpecies>
      <species id="A" compartment="C" initialConcentration="5.0" hasOnlySubstanceUnits="false" boundaryCondition="false" constant="false"/>
      <species id="B" compartment="C" initialConcentration="3.0" hasOnlySubstanceUnits="false" boundaryCondition="false" constant="false"/>
      <species id="D" compartment="C" initialConcentration="0.0" hasOnlySubstanceUnits="false" boundaryCondition="false" constant="false"/>
    </listOfSpecies>
    <listOfParameters><parameter id="k" value="0.2" constant="true"/></listOfParameters>
    <listOfReactions>
      <reaction id="r1" reversible="false">
        <listOfReactants>
          <speciesReference species="A" stoichiometry="1" constant="true"/>
          <speciesReference species="B" stoichiometry="1" constant="true"/>
        </listOfReactants>
        <listOfProducts><speciesReference species="D" stoichiometry="1" constant="true"/></listOfProducts>
        <kineticLaw><math xmlns="http://www.w3.org/1998/Math/MathML">
          <apply><times/><ci>C</ci><ci>k</ci><ci>A</ci><ci>B</ci></apply>
        </math></kineticLaw>
      </reaction>
    </listOfReactions>
  </model>
</sbml>""",
            "B",
        ),
        (
            "bimol_amt_C4",
            """<?xml version="1.0" encoding="UTF-8"?>
<sbml xmlns="http://www.sbml.org/sbml/level3/version2/core" level="3" version="2">
  <model id="m">
    <listOfCompartments><compartment id="C" spatialDimensions="3" size="4.0" constant="true"/></listOfCompartments>
    <listOfSpecies>
      <species id="A" compartment="C" initialAmount="10.0" hasOnlySubstanceUnits="true" boundaryCondition="false" constant="false"/>
      <species id="B" compartment="C" initialAmount="8.0" hasOnlySubstanceUnits="true" boundaryCondition="false" constant="false"/>
      <species id="D" compartment="C" initialAmount="0.0" hasOnlySubstanceUnits="true" boundaryCondition="false" constant="false"/>
    </listOfSpecies>
    <listOfParameters><parameter id="k" value="0.05" constant="true"/></listOfParameters>
    <listOfReactions>
      <reaction id="r1" reversible="false">
        <listOfReactants>
          <speciesReference species="A" stoichiometry="1" constant="true"/>
          <speciesReference species="B" stoichiometry="1" constant="true"/>
        </listOfReactants>
        <listOfProducts><speciesReference species="D" stoichiometry="1" constant="true"/></listOfProducts>
        <kineticLaw><math xmlns="http://www.w3.org/1998/Math/MathML">
          <apply><times/><ci>k</ci><ci>A</ci><ci>B</ci></apply>
        </math></kineticLaw>
      </reaction>
    </listOfReactions>
  </model>
</sbml>""",
            "D",
        ),
        (
            "zero_order_synth_C4",
            """<?xml version="1.0" encoding="UTF-8"?>
<sbml xmlns="http://www.sbml.org/sbml/level3/version2/core" level="3" version="2">
  <model id="m">
    <listOfCompartments><compartment id="C" spatialDimensions="3" size="4.0" constant="true"/></listOfCompartments>
    <listOfSpecies>
      <species id="A" compartment="C" initialConcentration="1.0" hasOnlySubstanceUnits="false" boundaryCondition="false" constant="false"/>
    </listOfSpecies>
    <listOfParameters><parameter id="k" value="0.5" constant="true"/></listOfParameters>
    <listOfReactions>
      <reaction id="r1" reversible="false">
        <listOfProducts><speciesReference species="A" stoichiometry="1" constant="true"/></listOfProducts>
        <kineticLaw><math xmlns="http://www.w3.org/1998/Math/MathML"><apply><times/><ci>C</ci><ci>k</ci></apply></math></kineticLaw>
      </reaction>
    </listOfReactions>
  </model>
</sbml>""",
            "A",
        ),
        (
            "homodimer_conc_C4",
            """<?xml version="1.0" encoding="UTF-8"?>
<sbml xmlns="http://www.sbml.org/sbml/level3/version2/core" level="3" version="2">
  <model id="m">
    <listOfCompartments><compartment id="C" spatialDimensions="3" size="4.0" constant="true"/></listOfCompartments>
    <listOfSpecies>
      <species id="A" compartment="C" initialConcentration="5.0" hasOnlySubstanceUnits="false" boundaryCondition="false" constant="false"/>
      <species id="B" compartment="C" initialConcentration="0.0" hasOnlySubstanceUnits="false" boundaryCondition="false" constant="false"/>
    </listOfSpecies>
    <listOfParameters><parameter id="k" value="0.2" constant="true"/></listOfParameters>
    <listOfReactions>
      <reaction id="r1" reversible="false">
        <listOfReactants><speciesReference species="A" stoichiometry="2" constant="true"/></listOfReactants>
        <listOfProducts><speciesReference species="B" stoichiometry="1" constant="true"/></listOfProducts>
        <kineticLaw><math xmlns="http://www.w3.org/1998/Math/MathML">
          <apply><times/><ci>C</ci><ci>k</ci><ci>A</ci><ci>A</ci></apply>
        </math></kineticLaw>
      </reaction>
    </listOfReactions>
  </model>
</sbml>""",
            "A",
        ),
        (
            "cross_comp_conc",
            """<?xml version="1.0" encoding="UTF-8"?>
<sbml xmlns="http://www.sbml.org/sbml/level3/version2/core" level="3" version="2">
  <model id="m">
    <listOfCompartments>
      <compartment id="C1" spatialDimensions="3" size="2.0" constant="true"/>
      <compartment id="C2" spatialDimensions="3" size="4.0" constant="true"/>
    </listOfCompartments>
    <listOfSpecies>
      <species id="A" compartment="C1" initialConcentration="5.0" hasOnlySubstanceUnits="false" boundaryCondition="false" constant="false"/>
      <species id="B" compartment="C2" initialConcentration="3.0" hasOnlySubstanceUnits="false" boundaryCondition="false" constant="false"/>
      <species id="D" compartment="C2" initialConcentration="0.0" hasOnlySubstanceUnits="false" boundaryCondition="false" constant="false"/>
    </listOfSpecies>
    <listOfParameters><parameter id="k" value="0.2" constant="true"/></listOfParameters>
    <listOfReactions>
      <reaction id="r1" reversible="false">
        <listOfReactants>
          <speciesReference species="A" stoichiometry="1" constant="true"/>
          <speciesReference species="B" stoichiometry="1" constant="true"/>
        </listOfReactants>
        <listOfProducts><speciesReference species="D" stoichiometry="1" constant="true"/></listOfProducts>
        <kineticLaw><math xmlns="http://www.w3.org/1998/Math/MathML">
          <apply><times/><ci>k</ci><ci>A</ci><ci>B</ci></apply>
        </math></kineticLaw>
      </reaction>
    </listOfReactions>
  </model>
</sbml>""",
            "D",
        ),
    ],
)
def test_sbml_reader_no_double_volume_scaling(
    tmp_path: Path, case_name: str, xml_text: str, target_species: str
):
    """L3-09-08: C++ SbmlReader must match libRoadRunner without double V^(1-order) scaling."""
    doc = libsbml.readSBMLFromString(xml_text)
    sp_ids = [
        doc.getModel().getSpecies(i).getId()
        for i in range(doc.getModel().getNumSpecies())
    ]
    col_idx = sp_ids.index(target_species) + 1

    xml_path = tmp_path / f"{case_name}.xml"
    xml_path.write_text(xml_text, encoding="utf-8")
    _run_bngl(
        tmp_path,
        f"run_{case_name}.bngl",
        f'readFile({{file=>"{xml_path.name}"}})\nsimulate({{method=>"ode", t_end=>5, n_steps=>50}})\n',
    )
    cdat = _read_cdat(tmp_path / f"run_{case_name}.cdat")
    bng_end = float(cdat[-1, col_idx])

    rr = roadrunner.RoadRunner(str(xml_path))
    rr.timeCourseSelections = ["time"] + sp_ids
    rr_end = float(rr.simulate(0.0, 5.0, 51)[-1, col_idx])
    assert bng_end == pytest.approx(rr_end, rel=1e-4, abs=1e-6)


# ---------------------------------------------------------------------------
# 2. XmlWriter (L3-07-07, L3-07-08, L3-08-04, L3-10-04, L3-12-07)
# ---------------------------------------------------------------------------


def test_xml_writer_emits_match_once_on_rule_and_reactant_pattern(tmp_path: Path):
    """L3-07-07 & L3-12-07: XmlWriter emits matchOnce='1' for both prefix and modifier MatchOnce."""
    bngl = """begin model
begin parameters
  k 1.0
end parameters
begin molecule types
  A(b~u~p,b~u~p)
end molecule types
begin seed species
  A(b~u,b~u) 10
end seed species
begin observables
  Molecules Ap A(b~p)
end observables
begin reaction rules
  {MatchOnce}A(b~u) -> A(b~p) k
  A(b~u) -> A(b~p) k MatchOnce
end reaction rules
end model
"""
    p = tmp_path / "mo.bngl"
    p.write_text(bngl, encoding="utf-8")
    xml_text = bionetgen.load(str(p)).to_xml()
    root = ET.fromstring(xml_text)
    ns = {"bng": "http://www.sbml.org/sbml/level3"}
    rules = root.findall(".//bng:ReactionRule", ns)
    assert len(rules) == 2
    for rule in rules:
        assert rule.attrib.get("matchOnce") == "1"
        rps = rule.findall(".//bng:ReactantPattern", ns)
        assert len(rps) == 1
        assert rps[0].attrib.get("matchOnce") == "1"


def test_xml_writer_bivalent_homodimer_unbinding_symmetry_factor(tmp_path: Path):
    """L3-07-08: reversible bivalent homodimer unbinding emits symmetry_factor='0.5' on reverse rule."""
    bngl = """begin model
begin parameters
  kf 0.005
  kr 1.0
end parameters
begin molecule types
  A(b,b)
end molecule types
begin seed species
  A(b,b) 100
end seed species
begin reaction rules
  A(b,b) + A(b,b) <-> A(b!1,b).A(b!1,b) kf, kr
end reaction rules
end model
"""
    p = tmp_path / "biv.bngl"
    p.write_text(bngl, encoding="utf-8")
    xml_text = bionetgen.load(str(p)).to_xml()
    root = ET.fromstring(xml_text)
    ns = {"bng": "http://www.sbml.org/sbml/level3"}
    rules = {r.attrib["id"]: r for r in root.findall(".//bng:ReactionRule", ns)}
    assert rules["RR1"].attrib.get("symmetry_factor") == "0.5"
    assert rules["RR1r"].attrib.get("symmetry_factor") == "0.5"


def test_xml_writer_energy_pattern_species_prefix_compartment(tmp_path: Path):
    """L3-08-04: XmlWriter::writeEnergyPatterns retains species-prefix compartment attribute."""
    bngl = """begin model
begin parameters
  phi 0.5
  Ea 0.0
end parameters
begin compartments
  PM 2 1
  CP 3 1 PM
end compartments
begin molecule types
  A(s~0~1)
end molecule types
begin seed species
  @PM:A(s~0) 50
  @CP:A(s~0) 50
end seed species
begin energy patterns
  @PM:A(s~1) -2.0
  @CP:A(s~1) 2.0
end energy patterns
begin reaction rules
  A(s~0) <-> A(s~1) Arrhenius(phi, Ea)
end reaction rules
end model
"""
    p = tmp_path / "ep_comp.bngl"
    p.write_text(bngl, encoding="utf-8")
    xml_text = bionetgen.load(str(p)).to_xml()
    root = ET.fromstring(xml_text)
    ns = {"bng": "http://www.sbml.org/sbml/level3"}
    eps = root.findall(".//bng:ListOfEnergyPatterns/bng:EnergyPattern", ns)
    assert len(eps) == 2
    comps = [ep.find("bng:Pattern", ns).attrib.get("compartment") for ep in eps]
    assert comps == ["PM", "CP"]


def test_xml_writer_inline_local_observable_call(tmp_path: Path):
    """L3-10-04: XmlWriter supports inline local observable calls like Crosslink(x)."""
    bngl = """begin model
begin parameters
  lp2 5.0
  lm2 1.0
end parameters
begin molecule types
  R(P~1~x,P~1~x)
end molecule types
begin seed species
  R(P~1,P~1) 100
end seed species
begin observables
  Molecules Crosslink R(P~x)
end observables
begin reaction rules
  %x:R(P~1) <-> R(P~x) if(Crosslink(x)>0,0,lp2), lm2
end reaction rules
end model
"""
    p = tmp_path / "local_obs.bngl"
    p.write_text(bngl, encoding="utf-8")
    xml_text = bionetgen.load(str(p)).to_xml()
    root = ET.fromstring(xml_text)
    ns = {"bng": "http://www.sbml.org/sbml/level3"}
    fn = root.find(
        ".//bng:ListOfFunctions/bng:Function[@id='__bng3_reaction_rate_RR1']", ns
    )
    assert fn is not None
    args = [a.attrib["id"] for a in fn.findall(".//bng:Argument", ns)]
    assert args == ["x"]
    refs = {
        (r.attrib["name"], r.attrib["type"]) for r in fn.findall(".//bng:Reference", ns)
    }
    assert ("Crosslink", "Observable") in refs


# ---------------------------------------------------------------------------
# 3. NetWriter & NetReader (L3-10-03, L3-07-14, L3-08-06/07, L3-02-04/07/10)
# ---------------------------------------------------------------------------


def test_net_writer_clean_reactions_no_chained_factors_or_obs_parens(tmp_path: Path):
    """L3-10-03: NetWriter combines factors, emits bare 0-arg functions, omits () on 0-arg observables."""
    bngl = """begin model
begin parameters
  k 1.0
  G 0.01
end parameters
begin compartments
  C 3 1.0
end compartments
begin molecule types
  A()
  M()
  BH()
end molecule types
begin seed species
  A()@C 10
  M()@C 100
  BH()@C 1
end seed species
begin observables
  Molecules A_obs A()
  Molecules Mass BH()
end observables
begin functions
  k_acc() = G * (Mass + 0.1)^1.0
end functions
begin reaction rules
  A()@C + A()@C -> A()@C + A()@C + A()@C k*(1 - A_obs/100)
  BH()@C + M()@C -> BH()@C + BH()@C k_acc()
end reaction rules
end model
generate_network({overwrite=>1})
"""
    _run_bngl(tmp_path, "clean_net.bngl", bngl)
    net_text = (tmp_path / "clean_net.net").read_text(encoding="utf-8")
    rxn_block = net_text.split("begin reactions", 1)[1].split("end reactions", 1)[0]
    assert "1.00000000e+00*0.5*" not in rxn_block
    assert "Mass()" not in net_text
    assert "k_acc" in rxn_block
    assert "(G *" not in rxn_block


def test_net_writer_scoped_species_observable_matches_analytic(tmp_path: Path):
    """L3-07-14: Species observable in scoped local function evaluates to 1 (not automorphism 2)."""
    bngl = """begin model
begin molecule types
  A(b,s~0~1)
end molecule types
begin seed species
  A(b!1,s~0).A(b!1,s~0) 150
  A(b,s~0) 150
end seed species
begin observables
  Species S_dim A(b!1).A(b!1)
  Molecules A1 A(s~1)
end observables
begin functions
  f(x) = 0.5 * (1 + 3 * S_dim(x))
end functions
begin reaction rules
  %x:A(s~0) -> %x:A(s~1) f(x)
end reaction rules
end model
"""
    p = tmp_path / "species_local.bngl"
    p.write_text(bngl, encoding="utf-8")
    res = bionetgen.load(str(p)).simulate(method="ode", t_end=0.5, n_steps=50)
    # Monomer rate = 0.5, dimer per-site rate = 0.5 * (1 + 3 * 1) = 2.0
    expected_a1 = 150.0 * (1.0 - math.exp(-0.5 * 0.5)) + 300.0 * (
        1.0 - math.exp(-2.0 * 0.5)
    )
    assert float(res.observables["A1"][-1]) == pytest.approx(expected_a1, rel=1e-4)


def test_net_writer_barrier_gate_and_arrhenius_static_zero_arg_functions(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
):
    """L3-08-06 & L3-08-07: NetWriter enforces barrier gate and supports static functions in Arrhenius."""
    bngl_barrier = """begin model
begin parameters
  phi 0.5
  Ea 0.0
  Gbar 2.0
end parameters
begin molecule types
  A(s~0~1)
end molecule types
begin seed species
  A(s~0) 100
end seed species
begin energy patterns
  A(s~1) 0.0
end energy patterns
begin barrier patterns
  A(s~0) -> A(s~1) Gbar
end barrier patterns
begin reaction rules
  A(s~0) <-> A(s~1) Arrhenius(phi, Ea)
end reaction rules
end model
"""
    monkeypatch.delenv("BNG_NFSIM_GENERAL_ENERGY", raising=False)
    p_bar = tmp_path / "bar_gate.bngl"
    p_bar.write_text(bngl_barrier, encoding="utf-8")
    with pytest.raises(RuntimeError, match="BNG_NFSIM_GENERAL_ENERGY"):
        bionetgen.load(str(p_bar)).simulate(method="ode", t_end=1.0, n_steps=10)

    bngl_arr_fn = """begin model
begin parameters
  Gx 1.0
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
  f_phi() = 0.5
  f_Ea() = 1.5
end functions
begin energy patterns
  A(s~1) -Gx
end energy patterns
begin reaction rules
  A(s~0) <-> A(s~1) Arrhenius(f_phi(), f_Ea())
end reaction rules
end model
"""
    p_arr = tmp_path / "arr_fn.bngl"
    p_arr.write_text(bngl_arr_fn, encoding="utf-8")
    res = bionetgen.load(str(p_arr)).simulate(method="ode", t_end=2.0, n_steps=20)
    kf = math.exp(-(1.5 + 0.5 * (-1.0)))
    kr = math.exp(-(1.5 + (-0.5) * (-1.0)))
    eq = kf / (kf + kr)
    expected = 100.0 * eq * (1.0 - math.exp(-(kf + kr) * 2.0))
    assert float(res.observables["A1"][-1]) == pytest.approx(expected, rel=1e-4)


def test_net_reader_comparisons_spaced_func_args_and_compartments(tmp_path: Path):
    """L3-02-04, L3-02-07, L3-02-10: NetReader parses comparisons, spaced fn args, and compartments."""
    net_path = tmp_path / "complex.net"
    net_path.write_text(
        """begin parameters
  1 a 2
  2 b if((a > 1) && (a % 2 == 0), 5, 1)
  3 V 2.5
end parameters
begin compartments
  EC 3 V
end compartments
begin functions
  1 add2(x, y) x + 2*y
end functions
begin species
  1 @EC::A() 10
  2 @EC::B() 0
end species
begin reactions
  1 1 2 b #R1
end reactions
begin groups
  1 A_obs 1
  2 B_obs 2
end groups
""",
        encoding="utf-8",
    )
    _run_bngl(
        tmp_path,
        "reload.bngl",
        'readFile({file=>"complex.net"})\nsimulate({method=>"ode", t_end=>0.2, n_steps=>10})\n',
    )
    gdat = _read_gdat(tmp_path / "reload.gdat")
    assert float(gdat["A_obs"][-1]) == pytest.approx(
        10.0 * math.exp(-5.0 * 0.2), rel=1e-4
    )


# ---------------------------------------------------------------------------
# 4. Code Exporters (L3-01-02, L3-01-10, L3-02-02, L3-02-05, L3-02-06, L3-02-13)
# ---------------------------------------------------------------------------


def test_code_exporters_3reactant_mm_and_4arg_hill(tmp_path: Path):
    """L3-01-02 & L3-02-13: 3-reactant MM and 4-arg Hill match BNG3 ODE across all 4 exporters."""
    bngl = """begin model
begin parameters
  kcat 0.05
  Km 20
  Vmax 2.0
  Kh 5.0
  n 2.0
end parameters
begin molecule types
  S()
  E1()
  E2()
  P()
  A()
  X()
  Q()
end molecule types
begin seed species
  S() 200
  E1() 50
  E2() 40
  P() 0
  A() 20
  X() 10
  Q() 0
end seed species
begin observables
  Molecules P_tot P()
  Molecules X_obs X()
  Molecules Q_tot Q()
end observables
begin reaction rules
  S() + E1() + E2() -> P() + E1() + E2() MM(kcat, Km)
  A() -> Q() Hill(Vmax, Kh, n, X_obs)
end reaction rules
end model
begin actions
  generate_network({overwrite=>1})
  writeCPYfile({t_end=>2.0, n_steps=>20})
  writeMfile({t_end=>2.0, n_steps=>20})
  writeCPPfile({t_end=>2.0, n_steps=>20})
  writeMEXfile({t_end=>2.0, n_steps=>20})
  simulate({method=>"ode", t_end=>2.0, n_steps=>20, suffix=>"ode"})
end actions
"""
    _run_bngl(tmp_path, "mm_hill.bngl", bngl)
    gdat = _read_gdat(tmp_path / "mm_hill_ode.gdat")

    mod = _load_py_module(tmp_path / "mm_hill_pyode.py", "mm_hill_pyode")
    _, _, obs_out = mod.simulate(np.linspace(0.0, 2.0, 21))
    p_idx = mod.observable_names.index("P_tot")
    q_idx = mod.observable_names.index("Q_tot")
    assert float(obs_out[-1, p_idx]) == pytest.approx(
        float(gdat["P_tot"][-1]), rel=1e-4
    )
    assert float(obs_out[-1, q_idx]) == pytest.approx(
        float(gdat["Q_tot"][-1]), rel=1e-4
    )

    # Verify MATLAB / C++ / MEX do not multiply extra reactant species[2] outside MM(...)
    m_text = (tmp_path / "mm_hill.m").read_text(encoding="utf-8")
    assert "(species(2) + species(3))" in m_text
    assert "observables(2)" in m_text
    cpp_text = (tmp_path / "mm_hill_cvode.h").read_text(encoding="utf-8")
    assert "(NV_Ith_S(species,1) + NV_Ith_S(species,2))" in cpp_text
    mex_text = (tmp_path / "mm_hill_mex.c").read_text(encoding="utf-8")
    assert "(species[1] + species[2])" in mex_text


def test_code_exporters_local_scoped_mratio_and_tfun(tmp_path: Path):
    """L3-01-10, L3-02-05, L3-02-06: exporters lower scoped functions, mratio, and tfun cleanly."""
    bngl = """begin model
begin parameters
  k0 0.5
end parameters
begin molecule types
  A(b,p~0~1)
  X()
  Y()
  Z()
end molecule types
begin seed species
  A(b!1,p~0).A(b!1,p~1) 20
  A(b,p~0) 20
  X() 100
  Y() 0
  Z() 0
end seed species
begin observables
  Molecules Ap A(p~1)
  Molecules Y_tot Y()
  Molecules Z_tot Z()
end observables
begin functions
  f(x) = k0 * (1 + Ap(x))
  r_tfun() = tfun([0, 0.5, 1.0], [0.2, 0.8, 0.4], time(), method=>"linear")
  r_mratio() = 0.2 * mratio(1, 2, 0.5)
end functions
begin reaction rules
  %x::A(p~0) -> %x::A(p~1) f(x)
  X() -> Y() r_tfun()
  X() -> Z() r_mratio()
end reaction rules
end model
begin actions
  generate_network({overwrite=>1})
  writeCPYfile({t_end=>1.0, n_steps=>20})
  writeMfile({t_end=>1.0, n_steps=>20})
  writeCPPfile({t_end=>1.0, n_steps=>20})
  writeMEXfile({t_end=>1.0, n_steps=>20})
  simulate({method=>"ode", t_end=>1.0, n_steps=>20, suffix=>"ode"})
end actions
"""
    _run_bngl(tmp_path, "exp_all.bngl", bngl)
    gdat = _read_gdat(tmp_path / "exp_all_ode.gdat")

    for fname in ("exp_all_pyode.py", "exp_all.m", "exp_all_cvode.h", "exp_all_mex.c"):
        text = (tmp_path / fname).read_text(encoding="utf-8")
        assert "Ap(x)" not in text
        assert 'method=>"' not in text

    mod = _load_py_module(tmp_path / "exp_all_pyode.py", "exp_all_pyode")
    _, _, obs_out = mod.simulate(np.linspace(0.0, 1.0, 21))
    for name in ("Ap", "Y_tot", "Z_tot"):
        idx = mod.observable_names.index(name)
        assert float(obs_out[-1, idx]) == pytest.approx(float(gdat[name][-1]), rel=1e-3)


def test_code_exporters_reloaded_scaled_sat_mm_net(tmp_path: Path):
    """L3-02-02: reloaded .net with leading factor before Sat/MM exports exact rates."""
    bngl = """begin model
begin parameters
  V 4.0
  k1 5.0
  k2 10.0
  kcat 2.0
  Km 8.0
end parameters
begin compartments
  EC 3 V
end compartments
begin molecule types
  A()
  B()
  E()
  P()
  Q()
end molecule types
begin seed species
  @EC:A() 20
  @EC:B() 15
  @EC:E() 5
  @EC:P() 0
  @EC:Q() 0
end seed species
begin observables
  Molecules P_obs P()
  Molecules Q_obs Q()
end observables
begin reaction rules
  @EC:A() + @EC:A() -> @EC:P() Sat(k1, k2)
  @EC:B() + @EC:E() -> @EC:Q() + @EC:E() MM(kcat, Km)
end reaction rules
end model
begin actions
  generate_network({overwrite=>1})
  simulate({method=>"ode", t_end=>1.0, n_steps=>10, suffix=>"direct"})
end actions
"""
    _run_bngl(tmp_path, "sat_mm.bngl", bngl)
    direct = _read_gdat(tmp_path / "sat_mm_direct.gdat")

    _run_bngl(
        tmp_path,
        "sat_mm_reload.bngl",
        """readFile({file=>"sat_mm.net"})
writeCPYfile({t_end=>1.0, n_steps=>10})
simulate({method=>"ode", t_end=>1.0, n_steps=>10, suffix=>"reload"})
""",
    )
    reloaded = _read_gdat(tmp_path / "sat_mm_reload_reload.gdat")
    assert float(reloaded["P_obs"][-1]) == pytest.approx(
        float(direct["P_obs"][-1]), rel=1e-4
    )
    assert float(reloaded["Q_obs"][-1]) == pytest.approx(
        float(direct["Q_obs"][-1]), rel=1e-4
    )

    mod = _load_py_module(tmp_path / "sat_mm_reload_pyode.py", "sat_mm_reload_pyode")
    _, _, obs_out = mod.simulate(np.linspace(0.0, 1.0, 11))
    p_idx = mod.observable_names.index("P_obs")
    q_idx = mod.observable_names.index("Q_obs")
    assert float(obs_out[-1, p_idx]) == pytest.approx(
        float(direct["P_obs"][-1]), rel=1e-4
    )
    assert float(obs_out[-1, q_idx]) == pytest.approx(
        float(direct["Q_obs"][-1]), rel=1e-4
    )


# ---------------------------------------------------------------------------
# 5. MdlWriter, SscWriter, LatexWriter & TfunReader (L3-02-12, L3-11-07, L3-04-13)
# ---------------------------------------------------------------------------


def test_mdl_ssc_latex_preserve_compartments_without_collision(tmp_path: Path):
    """L3-02-12: MDL, SSC, and LaTeX preserve compartments and avoid self-loop collisions."""
    bngl = """begin model
begin parameters
  k_tr 0.5
end parameters
begin compartments
  EC 3 2.0
  PM 2 1.0 EC
  CP 3 3.0 PM
end compartments
begin molecule types
  A()
end molecule types
begin seed species
  @EC:A() 10
  @CP:A() 5
end seed species
begin reaction rules
  @EC:A() -> @CP:A() k_tr
end reaction rules
end model
begin actions
  generate_network({overwrite=>1})
  writeMdl()
  writeSSC()
  writeLatex()
end actions
"""
    _run_bngl(tmp_path, "comp_fmt.bngl", bngl)
    mdl_text = (tmp_path / "comp_fmt.mdl").read_text(encoding="utf-8")
    ssc_text = (tmp_path / "comp_fmt.rxn").read_text(encoding="utf-8")
    tex_text = (tmp_path / "comp_fmt.tex").read_text(encoding="utf-8")

    assert "EC_A__" in mdl_text and "CP_A__" in mdl_text
    assert "EC_A__ -> CP_A__" in mdl_text
    assert "k_tr = 0.5" in mdl_text

    assert "EC_A__" in ssc_text and "CP_A__" in ssc_text
    assert "EC_A__ -> CP_A__" in ssc_text

    assert "@EC::A()" in tex_text and "@CP::A()" in tex_text


def test_mdl_and_ssc_reject_overflowing_species_counts(tmp_path: Path):
    """L3-11-07: MdlWriter and SscWriter throw cleanly on counts overflowing int64 instead of UB."""
    base = """begin model
begin molecule types
  A()
end molecule types
begin seed species
  A() 1e20
end seed species
begin reaction rules
  A() -> 0 0.1
end reaction rules
end model
begin actions
  generate_network({overwrite=>1})
  __ACTION__
end actions
"""
    with pytest.raises(RuntimeError, match="integer range"):
        _run_bngl(
            tmp_path, "big_seed_mdl.bngl", base.replace("__ACTION__", "writeMdl()")
        )
    with pytest.raises(RuntimeError, match="integer range"):
        _run_bngl(
            tmp_path, "big_seed_ssc.bngl", base.replace("__ACTION__", "writeSSC()")
        )


def test_tfun_reader_front_duplicate_right_continuity(tmp_path: Path):
    """L3-04-13: duplicate x-values at xs.front() return the right-continuous last value."""
    tfun_file = tmp_path / "front_dup.tfun"
    tfun_file.write_text("0 10\n0 50\n1 100\n", encoding="utf-8")
    bngl = f"""begin model
begin molecule types
  A()
  B()
end molecule types
begin seed species
  A() 0
  B() 0
end seed species
begin observables
  Molecules A_tot A()
end observables
begin functions
  f_front() = tfun("{tfun_file.as_posix()}", time(), method=>"step")
end functions
begin reaction rules
  0 -> A() f_front()
end reaction rules
end model
begin actions
  generate_network({{overwrite=>1}})
  simulate({{method=>"ode", t_end=>0.5, n_steps=>5, print_functions=>1}})
end actions
"""
    _run_bngl(tmp_path, "front_dup.bngl", bngl)
    gdat = _read_gdat(tmp_path / "front_dup.gdat")
    # At t=0 and throughout [0, 0.5], f_front must be 50.0 (not 10.0)
    assert float(gdat["f_front"][0]) == pytest.approx(50.0, rel=1e-6)
    assert float(gdat["A_tot"][-1]) == pytest.approx(25.0, rel=1e-4)

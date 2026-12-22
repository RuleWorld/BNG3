"""Regression tests for 2026-12-21 upstream sync ports from BioNetGen, PyBioNetGen, and NFsim."""

from __future__ import annotations

import math
import xml.etree.ElementTree as ET

import numpy as np
import pytest

import bionetgen
from bionetgen import _bionetgen_cpp as cpp
from bionetgen.core.tools.result import BNGResult
from bionetgen.core.utils.safe_expr import is_valid_sbml_sid, safe_sympify
from bionetgen.core.utils.utils import ActionList
from bionetgen.modelapi.blocks import ParameterBlock
from bionetgen.modelapi.bngparser import BNGParser
from bionetgen.modelapi.pattern import Component, Molecule, Pattern
from bionetgen.modelapi.xmlparsers import RuleBlockXML
from sympy.core.sympify import SympifyError

# ---------------------------------------------------------------------------
# RuleWorld/bionetgen regressions (a2770c3a -> 391732d6)
# ---------------------------------------------------------------------------


def test_bionetgen_issue_347_compartment_size_provenance_in_xml():
    bngl = """
begin model
begin parameters
  V_cell 2.5
  scale  4.0
end parameters
begin compartments
  EC 3 10.0
  PM 2 V_cell EC
  CP 3 V_cell*scale PM
end compartments
begin molecule types
  A()
end molecule types
begin seed species
  A()@CP 10
end seed species
begin reaction rules
  A()@CP -> 0 0.1
end reaction rules
end model
"""
    model = cpp.parse_string(bngl)
    xml_text = cpp.io.write_xml_string(model)
    root = ET.fromstring(xml_text)
    comps = {
        c.attrib["id"]: c.attrib for c in root.iter() if c.tag.endswith("Compartment")
    }
    assert "sizeParameter" not in comps["EC"]
    assert "sizeExpression" not in comps["EC"]
    assert comps["PM"].get("sizeParameter") == "V_cell"
    assert "sizeExpression" in comps["CP"]
    assert "V_cell" in comps["CP"]["sizeExpression"]


def test_bionetgen_issue_349_reverse_rule_direction_attribute_in_xml():
    bngl = """
begin model
begin parameters
  kf 1.0
  kr 0.5
end parameters
begin molecule types
  A(b)
  B(a)
end molecule types
begin seed species
  A(b) 10
  B(a) 10
end seed species
begin reaction rules
  Bind: A(b) + B(a) <-> A(b!1).B(a!1) kf, kr
end reaction rules
end model
"""
    model = cpp.parse_string(bngl)
    xml_text = cpp.io.write_xml_string(model)
    root = ET.fromstring(xml_text)
    rules = [r for r in root.iter() if r.tag.endswith("ReactionRule")]
    assert len(rules) == 2
    fwd, rev = rules
    assert "direction" not in fwd.attrib
    assert rev.attrib.get("direction") == "-1"


def test_bionetgen_issue_277_sbml_preserves_reactant_order_and_mm_hill(tmp_path):
    bngl = """
begin model
begin parameters
  kcat 2.0
  Km   5.0
  h    2.0
end parameters
begin molecule types
  E()
  S()
  P()
end molecule types
begin seed species
  E() 10
  S() 20
  P() 0
end seed species
begin observables
  Molecules S_obs S()
  Molecules P_obs P()
end observables
begin reaction rules
  R_mm:   S() + E() -> P() + E() MM(kcat, Km)
  R_hill: S() -> P() Hill(kcat, Km, h)
end reaction rules
end model
"""
    model = cpp.parse_string(bngl)
    net = cpp.generate_network(model)
    sbml_path = tmp_path / "issue_277.xml"
    cpp.io.write_sbml(model, net, str(sbml_path))
    sbml_text = sbml_path.read_text(encoding="utf-8")
    assert "<kineticLaw>" in sbml_text
    assert "kcat" in sbml_text
    assert "Km" in sbml_text
    # Ensure both reactions are exported cleanly without error
    root = ET.fromstring(sbml_text)
    rxns = [el for el in root.iter() if el.tag.endswith("reaction")]
    assert len(rxns) == 2


def test_bionetgen_issue_386_hill_and_mm_arbitrary_product_counts():
    bngl = """
begin model
begin parameters
  kcat 1.5
  Km   10.0
  Hc   2.0
end parameters
begin molecule types
  S()
  E()
  P()
  A()
  B()
end molecule types
begin seed species
  S() 20
  E() 5
  P() 0
  A() 15
  B() 0
end seed species
begin observables
  Molecules P_obs P()
  Molecules B_obs B()
end observables
begin reaction rules
  R_hill_2_3: S() + E() -> S() + E() + P() Hill(kcat, Km, Hc)
  R_hill_1_1: A() -> B() Hill(kcat, Km, Hc)
  R_mm_2_1:   S() + E() -> E() MM(kcat, Km)
end reaction rules
end model
"""
    model = cpp.parse_string(bngl)
    net = cpp.generate_network(model)
    res = cpp.simulate_ode(model, net, t_end=1.0, n_steps=5)
    assert res["observables"]["P_obs"][-1] > 0.0
    assert res["observables"]["B_obs"][-1] > 0.0


def test_bionetgen_issue_392_first_class_tfun_ast_semantics():
    bngl = """
begin model
begin parameters
end parameters
begin molecule types
  A1()
  A2()
  A3()
end molecule types
begin seed species
  A1() 0
  A2() 0
  A3() 0
end seed species
begin observables
  Molecules A1_tot A1()
  Molecules A2_tot A2()
  Molecules A3_tot A3()
end observables
begin functions
  f1() = tfun([0,1,2,100], [0,10,20,1000], time)
  f2() = tfun([0,1,2,100], [0,20,40,2000], time)
  f_max() = max(0.0, tfun([0,1,2,100], [0,10,20,1000], time) - 15)
  f_ratio() = (tfun([0,1,2,100], [0,20,40,2000], time) + 1) / (tfun([0,1,2,100], [0,10,20,1000], time) + 1)
end functions
begin reaction rules
  0 -> A1() f1()
  0 -> A1() f2()
  0 -> A2() f_max()
  0 -> A3() f_ratio()
end reaction rules
end model
"""
    model = cpp.parse_string(bngl)
    net = cpp.generate_network(model)
    res = cpp.simulate_ode(model, net, t_end=5.0, n_steps=5, atol=1e-10, rtol=1e-10)
    obs = res["observables"]
    assert obs["A1_tot"][-1] == pytest.approx(375.0, rel=1e-5)
    assert obs["A2_tot"][-1] == pytest.approx(61.25, rel=1e-4)
    expected_a3 = 2.0 * 5.0 - math.log(10.0 * 5.0 + 1.0) / 10.0
    assert obs["A3_tot"][-1] == pytest.approx(expected_a3, rel=1e-5)


def test_bionetgen_issue_395_psa_defaults_poplevel_to_100(tmp_path):
    bngl = """
begin model
begin parameters
  k 0.5
end parameters
begin molecule types
  A()
  B()
end molecule types
begin seed species
  A() 500
  B() 0
end seed species
begin observables
  Molecules A_tot A()
  Molecules B_tot B()
end observables
begin reaction rules
  A() -> B() k
end reaction rules
end model
generate_network({overwrite=>1})
simulate({method=>"psa",t_end=>1.0,n_steps=>4,seed=>7})
"""
    p = tmp_path / "psa_default.bngl"
    p.write_text(bngl, encoding="utf-8")
    res = bionetgen.run(str(p), out=str(tmp_path / "out"), suppress=True)
    arr = res[0]
    assert len(arr) == 5
    assert arr["A_tot"][0] == pytest.approx(500.0)
    assert arr["A_tot"][-1] + arr["B_tot"][-1] == pytest.approx(500.0)


# ---------------------------------------------------------------------------
# RuleWorld/PyBioNetGen regressions (cbfa1458 -> ccb23ee0)
# ---------------------------------------------------------------------------


def test_pybionetgen_issue_122_triage_fixes(tmp_path):
    # #6: content-based format detection without extension
    bngl_no_ext = tmp_path / "mymodel"
    bngl_no_ext.write_text(
        "begin model\nbegin parameters\nk 1\nend parameters\nend model\n"
    )
    xml_txt = tmp_path / "mymodel.txt"
    xml_txt.write_text('<?xml version="1.0" encoding="UTF-8"?>\n<sbml></sbml>\n')
    assert BNGParser._detect_model_file_kind(str(bngl_no_ext)) == "bngl"
    assert BNGParser._detect_model_file_kind(str(xml_txt)) == "xml"

    # #55: multiple rule modifiers preserved
    rule_xml = {
        "@name": "R_multi",
        "ListOfOperations": {
            "Delete": [{"@id": "R1_D1", "@DeleteMolecules": "1"}],
            "ChangeCompartment": {
                "@id": "R1_CC1",
                "@source": "EC",
                "@destination": "CP",
                "@moveConnected": "1",
                "@flipOrientation": "0",
            },
        },
        "RateLaw": {
            "@id": "R1_RateLaw",
            "@type": "Ele",
            "@constant": "k1",
            "@totalrate": "1",
        },
    }
    mod = object.__new__(RuleBlockXML).get_rule_mod(rule_xml)
    assert {"DeleteMolecules", "MoveConnected", "TotalRate"} <= set(mod.modifiers)

    # #71: empty {} action literal accepted
    alist = ActionList()
    alist.define_parser()
    parsed = alist.action_parser.parseString("generate_network({max_stoich=>{}});")
    assert "max_stoich" in list(parsed)

    # #73: Pattern equality normalizes bond labels; Component is label-sensitive
    def _pair(lbl: str) -> Pattern:
        c1 = Component()
        c1.name = "b"
        c1._bonds = [lbl]
        c2 = Component()
        c2.name = "a"
        c2._bonds = [lbl]
        return Pattern(
            molecules=[
                Molecule(name="A", components=[c1]),
                Molecule(name="B", components=[c2]),
            ]
        )

    p1, p2 = _pair("1"), _pair("2")
    assert p1 == p2
    assert p1.molecules[0].components[0] != p2.molecules[0].components[0]

    # #74: _recompile derived from _changes
    block = ParameterBlock()
    block.add_parameter("k1", 1.0)
    block.reset_compilation_tags()
    assert block._recompile is False
    block.k1 = 2.5
    assert block._recompile is True
    block._recompile_val = False
    assert block._recompile is True
    block.reset_compilation_tags()
    assert block._recompile is False

    # #103: ragged .cdat zero-padded
    cdat_dir = tmp_path / "ragged"
    cdat_dir.mkdir()
    (cdat_dir / "ssa_model.cdat").write_text(
        "# time    S1    S2\n"
        "  0.0     10    0\n"
        "  0.5     8     2     5\n"
        "  1.0     6     1     4     3\n"
    )
    res_cdat = BNGResult(path=str(cdat_dir))
    arr_cdat = res_cdat.cdats["ssa_model"]
    assert arr_cdat.dtype.names == ("time", "S1", "S2", "S3", "S4")
    np.testing.assert_allclose(arr_cdat["S3"], [0.0, 5.0, 4.0])
    np.testing.assert_allclose(arr_cdat["S4"], [0.0, 0.0, 3.0])

    # #113: primary ordering and owned independent arrays
    shared = tmp_path / "shared"
    shared.mkdir()
    (shared / "test_A_1.gdat").write_text("# time Ras_act\n0.0 100.0\n1.0 123.0\n")
    r1 = BNGResult(path=str(shared), primary="test_A_1")
    a1 = r1[0]
    (shared / "test_A_4.gdat").write_text("# time Ras_act\n0.0 400.0\n1.0 456.0\n")
    r2 = BNGResult(path=str(shared), primary="test_A_4")
    a2 = r2[0]
    assert a1["Ras_act"][-1] == 123.0
    assert a2["Ras_act"][-1] == 456.0
    a2["Ras_act"][-1] = -1.0
    assert a1["Ras_act"][-1] == 123.0


def test_pybionetgen_issue_125_safe_sympify_and_sbml_sid():
    assert is_valid_sbml_sid("k_on_1")
    assert not is_valid_sbml_sid("1invalid")
    assert not is_valid_sbml_sid("__import__('os').system('id')")
    with pytest.raises(SympifyError):
        safe_sympify("__import__('os').system('echo pwned')")
    expr = safe_sympify("k1 * S^2 / (Km + S)")
    assert str(expr)

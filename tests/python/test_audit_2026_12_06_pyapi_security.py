"""Focused regression tests for the 2026-12-06 Python API & security audit."""

from __future__ import annotations

import ast
import json
import math
import sys
from pathlib import Path

import numpy as np
import pytest
from click.testing import CliRunner

import bionetgen
from bionetgen import _bionetgen_cpp as _cpp
from bionetgen import bngir
from bionetgen.cli import main as cli_main
from bionetgen.compat._native_process import _read_sim_result, _write_sim_result
from bionetgen.core.notebook import BNGNotebook
from bionetgen.core.tools.cli import BNGCLI
from bionetgen.core.tools.plot import BNGPlotter
from bionetgen.core.tools.result import BNGResult
from bionetgen.core.tools.visualize import BNGVisualize
from bionetgen.model import BioNetGenModel
from bionetgen.modelapi.sympy_odes import (
    export_sympy_odes,
    extract_odes_from_mexfile,
)
from bionetgen.network.network import Network
from bionetgen.sensitivity import SensitivityResult

# ---------------------------------------------------------------------------
# A17-01: Safe AST-validated SymPy expression parsing in sympy_odes.py
# ---------------------------------------------------------------------------


def test_a17_01_extract_odes_rejects_arbitrary_python_eval(tmp_path):
    sp = pytest.importorskip("sympy")
    from sympy.core.sympify import SympifyError

    mex_c = tmp_path / "malicious_mex.c"
    mex_c.write_text(
        'static const char *species_names[] = {"A"};\n'
        'static const char *param_names[] = {"k1"};\n'
        "void rhs() {\n"
        '  ydot[0] = len("EVAL_CONFIRMED_12345") + ord("A");\n'
        "}\n",
        encoding="utf-8",
    )
    with pytest.raises(SympifyError, match="Disallowed"):
        extract_odes_from_mexfile(str(mex_c))

    # Also test attribute access, __import__, and cpp-mex code paths
    cpp_mex = tmp_path / "malicious_cpp_mex.c"
    cpp_mex.write_text(
        "#define N_SPECIES 1\n"
        "#define N_PARAMETERS 1\n"
        "#define N_EXPRESSIONS 1\n"
        "#define N_OBSERVABLES 0\n"
        "#define N_RATELAWS 1\n"
        "void calc_expressions() {\n"
        "  expressions[0] = parameters[0];\n"
        "}\n"
        "void calc_observables() {\n"
        "}\n"
        "void calc_ratelaws() {\n"
        "  ratelaws[0] = len(dir()) * species[0];\n"
        "}\n"
        "void calc_species_deriv() {\n"
        "  dydt[0] = -ratelaws[0];\n"
        "}\n",
        encoding="utf-8",
    )
    with pytest.raises(SympifyError, match="Disallowed"):
        extract_odes_from_mexfile(str(cpp_mex))

    # Valid mathematical expression still parses cleanly
    valid_mex = tmp_path / "valid_mex.c"
    valid_mex.write_text(
        'static const char *species_names[] = {"A"};\n'
        'static const char *param_names[] = {"k1"};\n'
        "void rhs() {\n"
        "  ydot[0] = -p[0] * y[0] + sin(t);\n"
        "}\n",
        encoding="utf-8",
    )
    res = extract_odes_from_mexfile(str(valid_mex))
    assert res.odes[0] == -sp.Symbol("k1") * sp.Symbol("A") + sp.sin(sp.Symbol("t"))


# ---------------------------------------------------------------------------
# A01-09: sympy_odes fmod uses truncating remainder (C fmod) not Euclidean Mod
# ---------------------------------------------------------------------------


def test_a01_09_sympy_odes_fmod_truncating_semantics(tmp_path):
    pytest.importorskip("sympy")
    bngl = tmp_path / "mod_neg.bngl"
    bngl.write_text(
        """begin model
begin parameters
  k 3
end parameters
begin molecule types
  A()
  B()
end molecule types
begin seed species
  A() 7
  B() 0
end seed species
begin observables
  Molecules A_obs A()
  Molecules B_obs B()
end observables
begin functions
  f() = (-A_obs) % k
end functions
begin reaction rules
  0 -> B() f()
end reaction rules
end model
""",
        encoding="utf-8",
    )
    m = bionetgen.load(str(bngl))
    ode_res = m.simulate(method="ode", t_end=1.0, n_steps=2)
    sym = export_sympy_odes(str(bngl))
    deriv_b = sym.odes[1].subs({sym.species[0]: 7, sym.params[0]: 3})
    assert float(deriv_b) == pytest.approx(-1.0)
    assert float(ode_res.observables["B_obs"][-1]) == pytest.approx(-1.0)


# ---------------------------------------------------------------------------
# A17-04: BNGL action injection blocked in bngir.from_bngir()
# ---------------------------------------------------------------------------


def test_a17_04_bngir_from_bngir_blocks_action_injection():
    base = (
        "begin model\n"
        "begin parameters\n  k1 1\nend parameters\n"
        "begin molecule types\n  A()\n  B()\nend molecule types\n"
        "begin seed species\n  A() 10\nend seed species\n"
        "begin reaction rules\n  R1: A() -> B() k1\nend reaction rules\n"
        "end model\n"
    )
    m = BioNetGenModel(_cpp.parse_string(base))
    ir = json.loads(bngir.to_bngir(m))
    ir["model"]["metadata"]["name"] = (
        "m1\")\nwriteFile({format=>'bngl',prefix=>'bngir_injected',overwrite=>1})\n"
        "setModelName('m2') #"
    )
    with pytest.raises(ValueError, match="newline|quote|Unexpected action"):
        bngir.from_bngir(json.dumps(ir))

    # Also test native=True rejects newlines in metadata
    with pytest.raises(ValueError, match="newline"):
        bngir.from_bngir(json.dumps(ir), native=True)

    # Single-quote safe fallback when only double quotes appear without newlines
    ir_dq = json.loads(bngir.to_bngir(m))
    ir_dq["model"]["metadata"]["version"] = '2.9.0"safe'
    restored = bngir.from_bngir(json.dumps(ir_dq))
    assert len(restored.actions) == 0


# ---------------------------------------------------------------------------
# A17-09: Path traversal blocked in BNGCLI, BNGVisualize, BNGParser.parse_xml
# ---------------------------------------------------------------------------


def test_a17_09_bngcli_and_visualize_confine_xml_model_id(tmp_path):
    escaped_dir = tmp_path / "escaped_dir"
    escaped_dir.mkdir()
    intended_out = tmp_path / "nested" / "intended_out"
    intended_viz = tmp_path / "nested" / "intended_viz"

    abs_target = str(escaped_dir / "escaped_from_xml")
    xml_abs = tmp_path / "untrusted_abs.xml"
    xml_abs.write_text(
        f"""<?xml version="1.0" encoding="UTF-8"?>
<sbml xmlns="http://www.sbml.org/sbml/level3" level="3" version="1">
  <model id="{abs_target}">
    <ListOfParameters>
      <Parameter id="k1" type="Constant" value="1" expr="1"/>
    </ListOfParameters>
    <ListOfMoleculeTypes>
      <MoleculeType id="A"><ListOfComponentTypes/></MoleculeType>
    </ListOfMoleculeTypes>
    <ListOfCompartments/>
    <ListOfSpecies>
      <Species id="S1" concentration="10" name="A()">
        <ListOfMolecules><Molecule id="S1_M1" name="A"/></ListOfMolecules>
      </Species>
    </ListOfSpecies>
    <ListOfReactionRules>
      <ReactionRule id="RR1" name="R1">
        <ListOfReactantPatterns>
          <ReactantPattern id="RR1_RP1">
            <ListOfMolecules><Molecule id="RR1_RP1_M1" name="A"/></ListOfMolecules>
          </ReactantPattern>
        </ListOfReactantPatterns>
        <ListOfProductPatterns/>
        <RateLaw id="RR1_RateLaw" type="Ele" totalrate="0">
          <ListOfRateConstants><RateConstant value="k1"/></ListOfRateConstants>
        </RateLaw>
        <Map><MapItem sourceID="RR1_RP1_M1"/></Map>
        <ListOfOperations><Delete id="RR1_RP1" DeleteMolecules="0"/></ListOfOperations>
      </ReactionRule>
    </ListOfReactionRules>
    <ListOfObservables/>
    <ListOfFunctions/>
  </model>
</sbml>
""",
        encoding="utf-8",
    )

    bm = bionetgen.bngmodel(str(xml_abs))
    assert bm.model_name == "escaped_from_xml"
    assert "/" not in bm.model_name

    # Even if caller mutates model_name to traverse, BNGCLI must confine output
    bm.model_name = "../escaped_relative"
    BNGCLI(bm, str(intended_out), None, suppress=True).run()
    assert not list(escaped_dir.iterdir())
    assert not (tmp_path / "nested" / "escaped_relative.bngl").exists()
    assert (intended_out / "escaped_relative.bngl").exists()

    BNGVisualize(
        str(xml_abs), output=str(intended_viz), vtype="contactmap", suppress=True
    ).run()
    assert not list(escaped_dir.iterdir())
    assert any(intended_viz.glob("*contactmap*"))


# ---------------------------------------------------------------------------
# A17-10: Path traversal confined in _export_modern_sympy_odes()
# ---------------------------------------------------------------------------


def test_a17_10_export_sympy_odes_confines_model_name(tmp_path):
    pytest.importorskip("sympy")
    bngl = (
        'setModelName("../escaped_sympy")\n'
        "begin model\n"
        "begin parameters\n  k1 0.5\nend parameters\n"
        "begin molecule types\n  A()\nend molecule types\n"
        "begin seed species\n  A() 10\nend seed species\n"
        "begin reaction rules\n  A() -> 0 k1\nend reaction rules\n"
        "end model\n"
    )
    m = BioNetGenModel(_cpp.parse_string(bngl))
    out_dir = tmp_path / "nested" / "sympy_out"
    res = export_sympy_odes(
        m, out_dir=str(out_dir), mex_suffix="../bad", keep_files=True
    )
    written = Path(res.source_path).resolve()
    assert written.is_relative_to(out_dir.resolve())
    assert not (tmp_path / "nested" / "escaped_sympy_mex_mex.c").exists()


# ---------------------------------------------------------------------------
# A17-11 & A15-11: BNGNotebook.write() and CLI notebook -i prevent injection
# ---------------------------------------------------------------------------


def test_a17_11_bngnotebook_prevents_code_and_json_injection_and_regex_crash(tmp_path):
    tpl = Path(bionetgen.__file__).resolve().parent / "assets" / "bionetgen-temp.ipynb"
    out1 = tmp_path / "nb_inject.ipynb"
    payload = 'model.bngl\\"); INJECTED_VAR = 1337 #'
    BNGNotebook(str(tpl), INPUT_ARG=payload).write(str(out1))
    data1 = json.loads(out1.read_text(encoding="utf-8"))
    code_line = data1["cells"][2]["source"][0]
    tree = ast.parse(code_line)
    assert len(tree.body) == 1
    assert isinstance(tree.body[0], ast.Assign)
    assert isinstance(tree.body[0].value, ast.Call)
    assert len(tree.body[0].value.args) == 1
    assert isinstance(tree.body[0].value.args[0], ast.Constant)
    assert tree.body[0].value.args[0].value == payload

    # Windows-style backslash path must not raise re.error
    out2 = tmp_path / "nb_win.ipynb"
    win_path = r"C:\models\1_test.bngl"
    BNGNotebook(str(tpl), INPUT_ARG=win_path).write(str(out2))
    data2 = json.loads(out2.read_text(encoding="utf-8"))
    tree2 = ast.parse(data2["cells"][2]["source"][0])
    assert tree2.body[0].value.args[0].value == win_path


def test_a15_11_cli_notebook_handles_quotes_in_path(tmp_path):
    filename = "my'model.bngl" if sys.platform == "win32" else 'my"model.bngl'
    model_path = tmp_path / filename
    model_path.write_text(
        "begin model\nbegin parameters\n  k 1\nend parameters\nend model\n",
        encoding="utf-8",
    )
    out_nb = tmp_path / "weird.ipynb"
    runner = CliRunner()
    res = runner.invoke(
        cli_main, ["notebook", "-i", str(model_path), "-o", str(out_nb)]
    )
    assert res.exit_code == 0, res.output
    nb_data = json.loads(out_nb.read_text(encoding="utf-8"))
    code_line = nb_data["cells"][2]["source"][0]
    tree = ast.parse(code_line)
    assert len(tree.body) == 1
    assert tree.body[0].value.args[0].value == str(model_path.resolve()).replace(
        "\\", "/"
    )


# ---------------------------------------------------------------------------
# A09-03 & A09-09: bngir.semantic_equal physical units & identifier safety
# ---------------------------------------------------------------------------


def test_a09_03_semantic_equal_respects_physical_units():
    def mk_rate(unit: str, val: float) -> BioNetGenModel:
        txt = f"""begin model
  setOption("units", "strict")
  begin parameters
    k = {val} [{unit}]
  end parameters
  begin molecule types
    A()
    B()
  end molecule types
  begin seed species
    A() 100 [molecule]
    B() 0 [molecule]
  end seed species
  begin observables
    Molecules B_obs B()
  end observables
  begin reaction rules
    A() -> B() k
  end reaction rules
end model"""
        return BioNetGenModel(_cpp.parse_string(txt))

    assert bngir.semantic_equal(mk_rate("1/min", 1), mk_rate("1/s", 1)) is False
    assert bngir.semantic_equal(mk_rate("1/min", 60), mk_rate("1/s", 1)) is True

    def mk_seed(unit: str, val: float) -> BioNetGenModel:
        txt = f"""begin model
  setOption("units", "strict")
  setOption("NumberPerQuantityUnit", "6.02214076e23")
  begin parameters
    k = 1 [1/s]
  end parameters
  begin compartments
    cell 3 1 [fL]
  end compartments
  begin molecule types
    A()
    B()
  end molecule types
  begin seed species
    A()@cell {val} [{unit}]
    B()@cell 0 [molecule]
  end seed species
  begin observables
    Molecules B_obs B()
  end observables
  begin reaction rules
    A()@cell -> B()@cell k
  end reaction rules
end model"""
        return BioNetGenModel(_cpp.parse_string(txt))

    assert bngir.semantic_equal(mk_seed("uM", 1), mk_seed("nM", 1)) is False
    assert bngir.semantic_equal(mk_seed("uM", 1), mk_seed("nM", 1000)) is True


def test_a09_09_semantic_equal_does_not_reject_unknown_substring_param():
    def mk(pname: str) -> BioNetGenModel:
        txt = f"""begin model
  begin parameters
    {pname} 1.0
  end parameters
  begin molecule types
    A()
    B()
  end molecule types
  begin seed species
    A() 100
  end seed species
  begin observables
    Molecules B_obs B()
  end observables
  begin functions
    f() = {pname}
  end functions
  begin reaction rules
    A() -> B() f()
  end reaction rules
end model"""
        return BioNetGenModel(_cpp.parse_string(txt))

    assert bngir.semantic_equal(mk("unknown_rate"), mk("k")) is True
    assert bngir.semantic_equal(mk("undecided_k"), mk("k")) is True


# ---------------------------------------------------------------------------
# A13-10: Legacy SBML atomizer backend unit consistency
# ---------------------------------------------------------------------------


def test_a13_10_legacy_sbml_atomizer_matches_exact_bimolecular_ode(tmp_path):
    pytest.importorskip("libsbml")
    sbml_path = tmp_path / "bimol.xml"
    sbml_path.write_text(
        """<?xml version="1.0" encoding="UTF-8"?>
<sbml xmlns="http://www.sbml.org/sbml/level3/version1/core" level="3" version="1">
  <model id="bimol">
    <listOfCompartments>
      <compartment id="c1" spatialDimensions="3" size="2.5" constant="true"/>
    </listOfCompartments>
    <listOfSpecies>
      <species id="A" compartment="c1" initialConcentration="4" hasOnlySubstanceUnits="false" boundaryCondition="false" constant="false"/>
      <species id="B" compartment="c1" initialConcentration="3" hasOnlySubstanceUnits="false" boundaryCondition="false" constant="false"/>
      <species id="AB" compartment="c1" initialConcentration="0" hasOnlySubstanceUnits="false" boundaryCondition="false" constant="false"/>
    </listOfSpecies>
    <listOfParameters>
      <parameter id="kf" value="0.2" constant="true"/>
      <parameter id="kr" value="0.1" constant="true"/>
    </listOfParameters>
    <listOfReactions>
      <reaction id="r1" reversible="true" fast="false">
        <listOfReactants>
          <speciesReference species="A" stoichiometry="1" constant="true"/>
          <speciesReference species="B" stoichiometry="1" constant="true"/>
        </listOfReactants>
        <listOfProducts>
          <speciesReference species="AB" stoichiometry="1" constant="true"/>
        </listOfProducts>
        <kineticLaw>
          <math xmlns="http://www.w3.org/1998/Math/MathML">
            <apply>
              <times/>
              <ci>c1</ci>
              <apply>
                <minus/>
                <apply><times/><ci>kf</ci><ci>A</ci><ci>B</ci></apply>
                <apply><times/><ci>kr</ci><ci>AB</ci></apply>
              </apply>
            </apply>
          </math>
        </kineticLaw>
      </reaction>
    </listOfReactions>
  </model>
</sbml>
""",
        encoding="utf-8",
    )
    bm_legacy = bionetgen.from_sbml(str(sbml_path), atomizer_backend="legacy")
    bm_modern = bionetgen.from_sbml(str(sbml_path), atomizer_backend="modern")
    r_leg = bm_legacy.simulate(method="ode", t_end=5.0, n_steps=50)
    r_mod = bm_modern.simulate(method="ode", t_end=5.0, n_steps=50)
    assert float(r_leg.observables["A"][-1]) == pytest.approx(
        float(r_mod.observables["A_amt"][-1]), rel=1e-4
    )
    assert float(r_leg.observables["AB"][-1]) == pytest.approx(
        float(r_mod.observables["AB_amt"][-1]), rel=1e-4
    )


# ---------------------------------------------------------------------------
# A15-01: bngmodel preserves symbolic seeds, compartments, and rule rates
# ---------------------------------------------------------------------------


def test_a15_01_bngmodel_preserves_symbolic_expressions_on_parameter_edit(tmp_path):
    bngl_path = tmp_path / "sym_links.bngl"
    bngl_path.write_text(
        """begin model
begin parameters
  k 0.5
  k2 0.2
  A0 100
  V_cyt 2.0
end parameters
begin compartments
  cyt 3 V_cyt
end compartments
begin molecule types
  A()
  B()
end molecule types
begin seed species
  @cyt:A() A0
  @cyt:B() 2*A0
end seed species
begin observables
  Molecules A_tot A()
  Molecules B_tot B()
end observables
begin reaction rules
  R1: @cyt:A() -> 0 2*k
  R2: @cyt:B() -> 0 2*k+k2
end reaction rules
end model
""",
        encoding="utf-8",
    )
    bm = bionetgen.bngmodel(str(bngl_path))
    bm.parameters["A0"] = 500
    bm.parameters["V_cyt"] = 10.0
    bm.parameters["k"] = 2.0
    rendered = str(bm)
    assert "cyt 3 V_cyt" in rendered
    assert "A0" in rendered
    assert "(2*A0)" in rendered or "2*A0" in rendered
    assert "(2*k)" in rendered or "2*k" in rendered

    r_bm = bionetgen.run(bm, "ode", 1.0, 5)
    m_mod = bionetgen.load(str(bngl_path))
    m_mod.set_parameter("A0", 500)
    m_mod.set_parameter("V_cyt", 10.0)
    m_mod.set_parameter("k", 2.0)
    r_mod = m_mod.simulate(method="ode", t_end=1.0, n_steps=5)

    assert float(r_bm.observables["A_tot"][0]) == pytest.approx(500.0)
    assert float(r_bm.observables["B_tot"][0]) == pytest.approx(1000.0)
    assert float(r_bm.observables["A_tot"][-1]) == pytest.approx(
        float(r_mod.observables["A_tot"][-1]), rel=1e-5
    )
    assert float(r_bm.observables["B_tot"][-1]) == pytest.approx(
        float(r_mod.observables["B_tot"][-1]), rel=1e-5
    )


# ---------------------------------------------------------------------------
# A15-02: bngmodel preserves save/resetConcentrations & save/resetParameters
# ---------------------------------------------------------------------------


def test_a15_02_bngmodel_preserves_save_reset_actions(tmp_path):
    p = tmp_path / "save_reset.bngl"
    p.write_text(
        """begin model
begin parameters
  k 0.5
end parameters
begin molecule types
  A()
end molecule types
begin seed species
  A() 100
end seed species
begin observables
  Molecules A_tot A()
end observables
begin reaction rules
  R1: A() -> 0 k
end reaction rules
end model
generate_network({overwrite=>1})
saveParameters()
saveConcentrations()
simulate({method=>"ode",t_end=>1.0,n_steps=>4})
resetConcentrations()
resetParameters()
saveConcentrations("init")
resetConcentrations("init")
""",
        encoding="utf-8",
    )
    bm = bionetgen.bngmodel(str(p))
    rendered = str(bm)
    assert "saveParameters()" in rendered
    assert "saveConcentrations()" in rendered
    assert "resetConcentrations()" in rendered
    assert "resetParameters()" in rendered
    assert 'saveConcentrations("init")' in rendered
    assert 'resetConcentrations("init")' in rendered
    assert "([])" not in rendered

    res = bionetgen.run(bm, "ode", 1.0, 4)
    assert len(res.time) == 5


# ---------------------------------------------------------------------------
# A15-03: add_seed_species('$@ec:B()', ..., compartment='cyt') conflict check
# ---------------------------------------------------------------------------


def test_a15_03_add_seed_species_constant_compartment_conflict(tmp_path):
    p = tmp_path / "comp.bngl"
    p.write_text(
        """begin model
begin compartments
  ec 3 10
  cyt 3 2 ec
end compartments
begin molecule types
  B()
end molecule types
begin seed species
  @cyt:B() 1
end seed species
begin observables
  Molecules B_cyt @cyt:B()
  Molecules B_ec @ec:B()
end observables
begin reaction rules
end reaction rules
end model
""",
        encoding="utf-8",
    )
    m = bionetgen.load(str(p))
    with pytest.raises(ValueError, match="conflicts with compartment"):
        m.add_seed_species("$@ec:B()", 50, compartment="cyt")

    # Matching compartment succeeds and stays consistent in memory and to_bngl()
    m.add_seed_species("$@ec:B()", 50, compartment="ec")
    r = m.simulate(method="ode", t_end=1.0, n_steps=2)
    assert float(r.observables["B_ec"][0]) == pytest.approx(50.0)
    assert float(r.observables["B_cyt"][0]) == pytest.approx(1.0)
    reloaded = BioNetGenModel(_cpp.parse_string(m.to_bngl()))
    r2 = reloaded.simulate(method="ode", t_end=1.0, n_steps=2)
    assert float(r2.observables["B_ec"][0]) == pytest.approx(50.0)
    assert float(r2.observables["B_cyt"][0]) == pytest.approx(1.0)


# ---------------------------------------------------------------------------
# A15-04 & A15-12: BNGResult 1-row files, direct .cdat, duplicate extensions
# ---------------------------------------------------------------------------


def test_a15_04_and_a15_12_bngresult_single_row_cdat_and_dup_ext(tmp_path):
    one_row = tmp_path / "one_row.gdat"
    one_row.write_text("# time A_tot\n0.0 100.0\n", encoding="utf-8")
    br = BNGResult(path=str(one_row))
    assert br.gdat.ndim == 1
    assert br.gdat.shape == (1,)
    assert len(br.gdat) == 1
    assert float(br.gdat["A_tot"][0]) == pytest.approx(100.0)

    # Plotting a single-row gdat must not crash
    pytest.importorskip("matplotlib")
    out_png = tmp_path / "one_row.png"
    BNGPlotter(str(one_row), str(out_png)).plot()
    assert out_png.exists()

    # Direct .cdat goes into cdats/cnames
    direct_cdat = tmp_path / "direct_test.cdat"
    direct_cdat.write_text("# time S1\n0.0 100.0\n1.0 60.65\n", encoding="utf-8")
    br_c = BNGResult(path=str(direct_cdat))
    assert list(br_c.cdats.keys()) == ["direct_test"]
    assert list(br_c.gdats.keys()) == []
    assert float(br_c.cdat["S1"][0]) == pytest.approx(100.0)

    # Duplicate extension substring only strips trailing suffix
    dup_dir = tmp_path / "dup_ext"
    dup_dir.mkdir()
    (dup_dir / "model.gdat.run1.gdat").write_text(
        "# time A\n0 1\n1 2\n", encoding="utf-8"
    )
    br_dup = BNGResult(path=str(dup_dir))
    assert list(br_dup.gnames.keys()) == ["model.gdat.run1"]


# ---------------------------------------------------------------------------
# A15-05 & A15-06: sensitivity_analysis delta, steady_state, inputs, to_dataframe
# ---------------------------------------------------------------------------


def test_a15_05_and_a15_06_sensitivity_analysis_fixes(tmp_path):
    decay = tmp_path / "decay.bngl"
    decay.write_text(
        """begin model
begin parameters
  k1 0.5
  k2 2*k1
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
begin reaction rules
  R1: A() -> B() k2
end reaction rules
end model
""",
        encoding="utf-8",
    )
    m = bionetgen.load(str(decay))

    # delta >= 1.0 must be rejected
    with pytest.raises(ValueError, match="delta"):
        bionetgen.sensitivity_analysis(
            m, parameters=["k1"], delta=1.5, t_end=1.0, n_steps=5
        )
    with pytest.raises(ValueError, match="delta"):
        bionetgen.sensitivity_analysis(
            m, parameters=["k1"], delta=1.0, t_end=1.0, n_steps=5
        )

    # steady_state=True must not flip sign due to mismatched stopping times
    s_ss = bionetgen.sensitivity_analysis(
        m,
        parameters=["k1", "A0"],
        observables=["A_tot", "B_tot"],
        t_end=100.0,
        n_steps=100,
        steady_state=True,
        steady_state_tol=1e-6,
    )
    assert s_ss.matrix[0, 0] < 0.0  # S(A_tot, k1) strictly negative!
    assert s_ss.matrix[1, 0] == pytest.approx(1.0, rel=1e-3)

    # Empty parameters/observables must raise ValueError
    with pytest.raises(ValueError, match="At least one parameter"):
        bionetgen.sensitivity_analysis(m, parameters=[], t_end=1.0, n_steps=5)
    with pytest.raises(ValueError, match="At least one observable"):
        bionetgen.sensitivity_analysis(m, observables=[], t_end=1.0, n_steps=5)

    # Bare string parameters/observables must raise TypeError (not split characters)
    with pytest.raises(TypeError, match="not a string"):
        bionetgen.sensitivity_analysis(m, parameters="k1", t_end=1.0, n_steps=5)
    with pytest.raises(TypeError, match="not a string"):
        bionetgen.sensitivity_analysis(m, observables="A_tot", t_end=1.0, n_steps=5)

    # to_dataframe() rejects column collision with 'parameter' clearly
    pytest.importorskip("pandas")
    base_res = m.simulate(method="ode", t_end=1.0, n_steps=2)
    sr = SensitivityResult(["k1"], ["parameter"], np.array([[-1.0]]), base_res)
    with pytest.raises(ValueError, match="Column name collision"):
        sr.to_dataframe()


# ---------------------------------------------------------------------------
# A15-07 & NFN-BUG-12: t_start == t_end and t_start < 0 across all engines
# ---------------------------------------------------------------------------


def test_a15_07_and_nfn_bug_12_zero_duration_and_negative_t_start(tmp_path):
    p = tmp_path / "simple.bngl"
    p.write_text(
        """begin model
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
  Molecules Atot A()
end observables
begin reaction rules
  A() -> 0 k
end reaction rules
end model
""",
        encoding="utf-8",
    )
    m = bionetgen.load(str(p))

    # Zero-duration t_start == t_end must produce identical length across all engines
    for meth in ("ode", "ssa", "nf", "nfnext", "nfcore", "pla", "psa"):
        r = m.simulate(method=meth, t_start=5.0, t_end=5.0, n_steps=5, seed=42)
        assert len(r.time) == 6, f"{meth} returned {len(r.time)} points"
        np.testing.assert_allclose(r.time, np.full(6, 5.0))
        np.testing.assert_allclose(r.observables["Atot"], np.full(6, 10.0))

    # NFN-BUG-12: negative t_start in nfnext matches CLI & ODE/SSA
    r_neg = m.simulate(method="nfnext", t_start=-2.0, t_end=2.0, n_steps=4, seed=1)
    np.testing.assert_allclose(r_neg.time, [-2.0, -1.0, 0.0, 1.0, 2.0])
    assert float(r_neg.observables["Atot"][0]) == pytest.approx(10.0)


# ---------------------------------------------------------------------------
# A15-08: bngmodel attribute edits keep block objects and set recompile=True
# ---------------------------------------------------------------------------


def test_a15_08_bngmodel_attribute_edits_preserve_objects_and_recompile(tmp_path):
    p = tmp_path / "attr_edit.bngl"
    p.write_text(
        """begin model
begin parameters
  k1 1.0
end parameters
begin molecule types
  A()
end molecule types
begin seed species
  A() 10
end seed species
begin functions
  f_rate() = k1
end functions
begin reaction rules
  R1: A() -> 0 f_rate()
end reaction rules
end model
""",
        encoding="utf-8",
    )
    bm = bionetgen.bngmodel(str(p))
    assert bm.recompile is False
    bm.parameters.k1 = 9.0
    assert bm.parameters.k1.value == 9.0
    assert bm.recompile is True

    bm2 = bionetgen.bngmodel(str(p))
    assert bm2.recompile is False
    bm2.functions.f_rate = "2 * k1"
    assert bm2.functions.f_rate.expr == "2 * k1"
    assert bm2.recompile is True


# ---------------------------------------------------------------------------
# A15-09: _repr_html_() handles NaN gracefully in ScanResult2D / ScanResult
# ---------------------------------------------------------------------------


def test_a15_09_repr_html_handles_nan_without_crashing(tmp_path):
    p = tmp_path / "decay.bngl"
    p.write_text(
        """begin model
begin parameters
  k1 0.5
  A0 100
end parameters
begin molecule types
  A()
end molecule types
begin seed species
  A() A0
end seed species
begin observables
  Molecules A_tot A()
end observables
begin reaction rules
  A() -> 0 k1
end reaction rules
end model
""",
        encoding="utf-8",
    )
    m = bionetgen.load(str(p))
    s2d = bionetgen.parameter_scan_2d(
        m, "k1", [0.1, 0.5], "A0", [10.0, 100.0], t_end=1.0, n_steps=5
    )
    s2d.results[0][0].observables["A_tot"] = (
        s2d.results[0][0].observables["A_tot"].copy()
    )
    s2d.results[0][0].observables["A_tot"][-1] = np.nan
    html_2d = s2d._repr_html_()
    assert "data:image/svg+xml;base64," in html_2d

    s1d = bionetgen.parameter_scan(
        m, "k1", values=[0.1, 0.5, 1.0], t_end=1.0, n_steps=5
    )
    s1d.results[1].observables["A_tot"] = s1d.results[1].observables["A_tot"].copy()
    s1d.results[1].observables["A_tot"][-1] = np.nan
    html_1d = s1d._repr_html_()
    import base64, re

    m_svg = re.search(r"data:image/svg\+xml;base64,([A-Za-z0-9+/=]+)", html_1d)
    assert m_svg is not None
    svg_text = base64.b64decode(m_svg.group(1)).decode("utf-8")
    assert "nan" not in svg_text.lower()


# ---------------------------------------------------------------------------
# A15-10 & A15-14: CLI check comments, scan/sensitivity methods, visualize
# sbml_multi suffix, sys.tracebacklimit preservation, parent dir creation
# ---------------------------------------------------------------------------


def test_a15_10_cli_check_ignores_commented_molecule_types(tmp_path):
    p = tmp_path / "comment_mt.bngl"
    p.write_text(
        "# begin molecule types\n"
        "# Fake()\n"
        "# end molecule types\n"
        "begin model\n"
        "begin parameters\n  k 0.5\nend parameters\n"
        "begin seed species\n  A() 100\nend seed species\n"
        "begin observables\n  Molecules A_tot A()\nend observables\n"
        "begin reaction rules\n  R1: A() -> 0 k\nend reaction rules\n"
        "end model\n",
        encoding="utf-8",
    )
    runner = CliRunner()
    res = runner.invoke(cli_main, ["check", str(p)])
    assert res.exit_code == 0, res.output


def test_a15_14_cli_inconsistencies_fixed(tmp_path):
    p = tmp_path / "simple.bngl"
    p.write_text(
        """begin model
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
  Molecules A_tot A()
end observables
begin reaction rules
  R1: A() -> 0 k
end reaction rules
end model
""",
        encoding="utf-8",
    )
    runner = CliRunner()

    # 1. scan and sensitivity accept nfnext, nfcore, and uppercase methods
    res_scan = runner.invoke(
        cli_main,
        [
            "scan",
            str(p),
            "--parameter",
            "k",
            "--min",
            "0.1",
            "--max",
            "1.0",
            "--n-points",
            "2",
            "--method",
            "nfnext",
            "--t-end",
            "1.0",
            "--n-steps",
            "2",
        ],
    )
    assert res_scan.exit_code == 0, res_scan.output

    res_scan_upper = runner.invoke(
        cli_main,
        [
            "scan",
            str(p),
            "--parameter",
            "k",
            "--min",
            "0.1",
            "--max",
            "1.0",
            "--n-points",
            "2",
            "--method",
            "ODE",
            "--t-end",
            "1.0",
            "--n-steps",
            "2",
        ],
    )
    assert res_scan_upper.exit_code == 0, res_scan_upper.output

    res_sens = runner.invoke(
        cli_main,
        [
            "sensitivity",
            str(p),
            "--method",
            "nfnext",
            "--t-end",
            "1.0",
            "--n-steps",
            "2",
        ],
    )
    assert res_sens.exit_code == 0, res_sens.output

    # 2. visualize --type sbml_multi -o <dir> writes sbml_multi.xml
    viz_dir = tmp_path / "viz_sbml_dir"
    res_viz = runner.invoke(
        cli_main, ["visualize", str(p), "--type", "sbml_multi", "-o", str(viz_dir)]
    )
    assert res_viz.exit_code == 0, res_viz.output
    assert (viz_dir / "sbml_multi.xml").exists()
    assert not (viz_dir / "sbml_multi.graphml").exists()

    # 3. run does not permanently mutate sys.tracebacklimit
    sentinel = object()
    before = getattr(sys, "tracebacklimit", sentinel)
    nested_tsv = tmp_path / "new_parent" / "out.tsv"
    res_run = runner.invoke(
        cli_main, ["run", str(p), "-t", "1", "-n", "2", "-o", str(nested_tsv)]
    )
    assert res_run.exit_code == 0, res_run.output
    assert getattr(sys, "tracebacklimit", sentinel) is before
    assert nested_tsv.exists()

    # 4. export creates missing parent directories
    nested_sbml = tmp_path / "new_exp_parent" / "out.sbml"
    res_exp = runner.invoke(
        cli_main, ["export", str(p), "-f", "sbml", "-o", str(nested_sbml)]
    )
    assert res_exp.exit_code == 0, res_exp.output
    assert nested_sbml.exists()


# ---------------------------------------------------------------------------
# A15-13: compat._native_process preserves batch_size and batch_std_devs
# ---------------------------------------------------------------------------


def test_a15_13_native_process_preserves_batch_metadata(tmp_path):
    p = tmp_path / "decay.bngl"
    p.write_text(
        """begin model
begin parameters
  k1 0.5
end parameters
begin molecule types
  A()
  B()
end molecule types
begin seed species
  A() 50
  B() 0
end seed species
begin observables
  Molecules A_tot A()
  Molecules B_tot B()
end observables
begin reaction rules
  A() -> B() k1
end reaction rules
end model
""",
        encoding="utf-8",
    )
    m = bionetgen.load(str(p))
    r = m.simulate(method="ssa", t_end=1.0, n_steps=5, seed=42, batch_size=20)
    npz_path = tmp_path / "batch_transport.npz"
    _write_sim_result(npz_path, r)
    rt = _read_sim_result(npz_path)
    assert rt.batch_size == 20
    assert set(rt.batch_std_devs.keys()) == set(r.batch_std_devs.keys())
    for key in r.batch_std_devs:
        np.testing.assert_allclose(rt.batch_std_devs[key], r.batch_std_devs[key])


# ---------------------------------------------------------------------------
# A15-15: Network preserves .net functions/compartments, set_parameter rejects
# NaN/Inf, add_molecule_type accepts paren-free molecule types
# ---------------------------------------------------------------------------


def test_a15_15_network_functions_set_parameter_finite_and_paren_free_moltype(tmp_path):
    p = tmp_path / "fn_model.bngl"
    p.write_text(
        """begin model
begin parameters
  k 0.5
end parameters
begin compartments
  cyt 3 2
end compartments
begin molecule types
  A()
end molecule types
begin seed species
  @cyt:A() 10
end seed species
begin observables
  Molecules A_tot A()
end observables
begin functions
  f() = 2*k + A_tot
end functions
begin reaction rules
  R1: @cyt:A() -> 0 f()
end reaction rules
end model
""",
        encoding="utf-8",
    )
    m = bionetgen.load(str(p))
    net = m.generate_network()
    net_path = tmp_path / "fn_model.net"
    _cpp.io.write_net(m._model, net, str(net_path))
    net_obj = Network(str(net_path))
    rendered_net = str(net_obj)
    assert "begin functions" in rendered_net
    assert "f()" in rendered_net
    assert "begin compartments" in rendered_net

    # set_parameter rejects NaN and Inf
    with pytest.raises(ValueError, match="finite"):
        m.set_parameter("k", float("nan"))
    with pytest.raises(ValueError, match="finite"):
        m.set_parameter("k", float("inf"))
    with pytest.raises(ValueError, match="finite"):
        m.set_parameter("k", float("-inf"))

    # add_molecule_type accepts paren-free molecule types
    m.add_molecule_type("B")
    assert any(mt.name == "B" for mt in m.molecule_types)
    assert math.isfinite(m.get_parameter("k").value)

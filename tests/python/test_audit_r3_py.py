"""Regression tests for Round 3 Python API / modelapi / CLI / compat audit fixes (PY-NEW-1..10)."""

from __future__ import annotations

import json
import subprocess
from pathlib import Path

import pytest
from click.testing import CliRunner

import bionetgen
from bionetgen import _bionetgen_cpp as cpp
from bionetgen.cli import main as cli_main
from bionetgen.compat.runner import run as compat_run
from bionetgen.modelapi.model import bngmodel
from bionetgen.modelapi.pattern_reader import BNGPatternReader
from bionetgen.modelapi.sympy_odes import export_sympy_odes


def _load_bngl(source: str) -> bionetgen.BioNetGenModel:
    return bionetgen.BioNetGenModel(cpp.parse_string(source))


# ---------------------------------------------------------------------------
# PY-NEW-1: execute_native timeout cleanup must not delete unrelated .gdat
# ---------------------------------------------------------------------------
def test_py_new_1_timeout_preserves_preexisting_gdat(tmp_path):
    unrelated = tmp_path / "unrelated_existing.gdat"
    unrelated.write_text("# time X\n0 42\n", encoding="utf-8")

    slow = tmp_path / "slow.bngl"
    slow.write_text(
        """
begin model
begin parameters
  k 1e7
end parameters
begin molecule types
  A()
  B()
end molecule types
begin seed species
  A() 100000
  B() 100000
end seed species
begin observables
  Molecules A_obs A()
end observables
begin reaction rules
  A() <-> B() k, k
end reaction rules
end model
generate_network({overwrite=>1})
simulate({method=>"ssa",t_end=>100,n_steps=>100})
""",
        encoding="utf-8",
    )

    with pytest.raises(subprocess.TimeoutExpired):
        compat_run(str(slow), out=str(tmp_path), timeout=0.05, suppress=True)

    assert unrelated.is_file()
    assert unrelated.read_text(encoding="utf-8") == "# time X\n0 42\n"


# ---------------------------------------------------------------------------
# PY-NEW-2: export_sympy_odes fails closed on SBML algebraic rules
# ---------------------------------------------------------------------------
def test_py_new_2_export_sympy_odes_rejects_algebraic_rules(tmp_path):
    sbml_path = tmp_path / "nonlinear_alg.xml"
    sbml_path.write_text(
        """<?xml version="1.0" encoding="UTF-8"?>
<sbml xmlns="http://www.sbml.org/sbml/level3/version2/core" level="3" version="2">
  <model id="alg_test">
    <listOfCompartments>
      <compartment id="c" spatialDimensions="3" size="1" constant="true"/>
    </listOfCompartments>
    <listOfSpecies>
      <species id="A" compartment="c" initialAmount="10" hasOnlySubstanceUnits="true" boundaryCondition="false" constant="false"/>
      <species id="B" compartment="c" initialAmount="2" hasOnlySubstanceUnits="true" boundaryCondition="false" constant="false"/>
    </listOfSpecies>
    <listOfParameters>
      <parameter id="k" value="0.5" constant="true"/>
    </listOfParameters>
    <listOfRules>
      <algebraicRule>
        <math xmlns="http://www.w3.org/1998/Math/MathML">
          <apply><minus/>
            <apply><plus/>
              <apply><power/><ci>B</ci><cn>3</cn></apply>
              <ci>B</ci>
            </apply>
            <ci>A</ci>
          </apply>
        </math>
      </algebraicRule>
    </listOfRules>
    <listOfReactions>
      <reaction id="r1" reversible="false">
        <listOfReactants><speciesReference species="A" stoichiometry="1" constant="true"/></listOfReactants>
        <kineticLaw>
          <math xmlns="http://www.w3.org/1998/Math/MathML">
            <apply><times/><ci>k</ci><ci>A</ci></apply>
          </math>
        </kineticLaw>
      </reaction>
    </listOfReactions>
  </model>
</sbml>
""",
        encoding="utf-8",
    )
    model = bionetgen.from_sbml(str(sbml_path))
    assert model._algebraic_rules

    with pytest.raises(ValueError, match="algebraic rules"):
        export_sympy_odes(model)


# ---------------------------------------------------------------------------
# PY-NEW-3: BioNetGenModel.add_function must not corrupt expressions starting
#           with "<name> "
# ---------------------------------------------------------------------------
def test_py_new_3_add_function_expression_starting_with_name():
    base_bngl = """
begin model
begin parameters
  k 0.5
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
end observables
begin reaction rules
  R1: A() -> B() k
end reaction rules
end model
"""
    m1 = _load_bngl(base_bngl)
    m1.add_function("k + A_obs", name="k")
    fn = next(f for f in m1.functions if f.name == "k")
    expr_str = fn.expression.to_string().replace(" ", "")
    assert "k+" in expr_str and "A_obs" in expr_str

    m2 = _load_bngl(base_bngl)
    m2.add_function("A_obs * 2", name="A_obs")
    fn2 = next(f for f in m2.functions if f.name == "A_obs")
    assert "A_obs" in fn2.expression.to_string() and "2" in fn2.expression.to_string()

    # Existing full-header form with "=" still works.
    m3 = _load_bngl(base_bngl)
    m3.add_function("scale(x) = x * k", name="scale")
    fn3 = next(f for f in m3.functions if f.name == "scale")
    assert list(fn3.args) == ["x"]


# ---------------------------------------------------------------------------
# PY-NEW-4: bngmodel preserves delay=... and NonConsuming on serialization
# ---------------------------------------------------------------------------
def test_py_new_4_bngmodel_preserves_delay_and_nonconsuming(tmp_path):
    bngl = """
begin model
begin parameters
  k 1.0
  tau 0.5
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
  Molecules B_obs B()
end observables
begin reaction rules
  R1: A() -> A() + B() k delay=tau NonConsuming
end reaction rules
end model
"""
    # On-disk BNGL
    fpath = tmp_path / "delayed.bngl"
    fpath.write_text(bngl, encoding="utf-8")
    bm_file = bngmodel(str(fpath))
    text_file = str(bm_file)
    assert "delay=tau" in text_file
    assert "NonConsuming" in text_file

    # Inline BNGL string
    bm_inline = bngmodel(bngl)
    text_inline = str(bm_inline)
    assert "delay=tau" in text_inline
    assert "NonConsuming" in text_inline

    # Re-parsing the serialized BNGL preserves native delay semantics.
    reparsed = cpp.parse_string(text_inline)
    assert reparsed.reaction_rules[0].has_delay is True
    assert reparsed.reaction_rules[0].delay_expression == "tau"
    assert reparsed.reaction_rules[0].is_non_consuming is True


# ---------------------------------------------------------------------------
# PY-NEW-5: BioNetGenModel.reactions / to_crn fallback must not multiply
#           0th-order synthesis by NumberPerQuantityUnit
# ---------------------------------------------------------------------------
def test_py_new_5_reactions_fallback_synthesis_npq_factor():
    template = """
begin model
  setOption("NumberPerQuantityUnit", 10.0)
begin parameters
  V 2.0
  ksyn 1.0
  kbimol 1.0
  tau 0.5
end parameters
begin compartments
  c 3 V
end compartments
begin molecule types
  A()
  B()
end molecule types
begin seed species
  @c:A() 5.0
  @c:B() 0.0
end seed species
begin reaction rules
  R_syn: 0 -> @c:A() ksyn{suffix}
  R_bimol: @c:A() + @c:A() -> @c:B() kbimol
end reaction rules
end model
"""
    m_nodel = _load_bngl(template.format(suffix=""))
    m_del = _load_bngl(template.format(suffix=" delay=tau"))

    syn_nodel = next(r for r in m_nodel.reactions if len(r.reactants) == 0)
    syn_del = next(r for r in m_del.reactions if len(r.reactants) == 0)
    assert syn_nodel.rate_law.factor == pytest.approx(2.0)
    assert syn_del.rate_law.factor == pytest.approx(2.0)

    # Bimolecular encounter scaling still uses V * NumberPerQuantityUnit.
    bi_nodel = next(r for r in m_nodel.reactions if len(r.reactants) == 2)
    bi_del = next(r for r in m_del.reactions if len(r.reactants) == 2)
    assert bi_del.rate_law.factor == pytest.approx(bi_nodel.rate_law.factor)


# ---------------------------------------------------------------------------
# PY-NEW-6: CompartmentBlock.__setattr__ updates size (not name) for strings
# ---------------------------------------------------------------------------
def test_py_new_6_compartment_block_setattr_sets_size_not_name():
    bm = bngmodel("""
begin model
begin parameters
  V_cell 2.0
end parameters
begin compartments
  c 3 1.0
end compartments
begin molecule types
  A()
end molecule types
begin seed species
  @c:A() 10
end seed species
end model
""")
    bm.reset_compilation_tags()
    bm.compartments.c = "V_cell"

    assert bm.compartments["c"].name == "c"
    assert bm.compartments["c"].size == "V_cell"
    assert bm.compartments.c is bm.compartments["c"]
    assert bm.compartments._recompile is True
    assert "c 3 V_cell" in str(bm.compartments)

    # Round-trip parses cleanly with the symbolic volume expression.
    parsed = cpp.parse_string(str(bm))
    assert parsed.compartments[0].name == "c"
    assert parsed.compartments[0].volume == pytest.approx(2.0)


# ---------------------------------------------------------------------------
# PY-NEW-7: MoleculeTypeBlockXML preserves population="1"
# ---------------------------------------------------------------------------
def test_py_new_7_bngmodel_preserves_population_molecule_type():
    bm = bngmodel("""
begin model
begin molecule types
  A()
  PopA() population
end molecule types
begin seed species
  A() 10
end seed species
end model
""")
    assert bm.molecule_types["A"].population is False
    assert bm.molecule_types["PopA"].population is True
    assert "PopA() population" in str(bm.molecule_types)

    parsed = cpp.parse_string(str(bm))
    by_name = {mt.name: mt.is_population for mt in parsed.molecule_types}
    assert by_name["A"] is False
    assert by_name["PopA"] is True


# ---------------------------------------------------------------------------
# PY-NEW-8: BioNetGenModel.remove_reaction_rule accepts rule.label and
#           unlabeled rule.rule_name
# ---------------------------------------------------------------------------
def test_py_new_8_remove_reaction_rule_label_colon_and_unlabeled_name():
    bngl = """
begin model
begin parameters
  k1 0.5
  k2 0.3
end parameters
begin molecule types
  A()
  B()
  C()
end molecule types
begin seed species
  A() 10
end seed species
begin reaction rules
  R1: A() -> B() k1
  A() -> C() k2
end reaction rules
end model
"""
    m1 = _load_bngl(bngl)
    m1.remove_reaction_rule(m1.reaction_rules[0].label)  # "R1:"
    assert len(m1.reaction_rules) == 1
    assert "C()" in m1.reaction_rules[0].product_patterns[0]

    m2 = _load_bngl(bngl)
    m2.remove_reaction_rule(m2.reaction_rules[1].rule_name)  # "R2"
    assert len(m2.reaction_rules) == 1
    assert m2.reaction_rules[0].label.rstrip(":") == "R1"


# ---------------------------------------------------------------------------
# PY-NEW-9: BNGPatternReader supports multi-bond, multi-state, leading "_",
#           and explicit unbound "!-"
# ---------------------------------------------------------------------------
@pytest.mark.parametrize(
    "pattern_str,expected_bonds,expected_states,expected_state",
    [
        ("A(b!1!2).B(a!1).B(a!2)", ["1", "2"], [], None),
        ("A(p~0~1)", [], ["0", "1"], None),
        ("_A(_b~_0)", [], [], "_0"),
        ("A(b!-)", ["-"], [], None),
    ],
)
def test_py_new_9_pattern_reader_valid_bngl_patterns(
    pattern_str, expected_bonds, expected_states, expected_state
):
    pat = BNGPatternReader(pattern_str).pattern
    comp0 = pat.molecules[0].components[0]
    assert comp0.bonds == expected_bonds
    assert comp0.states == expected_states
    assert comp0.state == expected_state
    assert str(pat) == pattern_str


# ---------------------------------------------------------------------------
# PY-NEW-10: bionetgen atomize --write-scts places JSON in output dir and
#            creates missing parent directories
# ---------------------------------------------------------------------------
def test_py_new_10_atomize_write_scts_output_dir_and_missing_parent(tmp_path):
    sbml_path = tmp_path / "simple.xml"
    sbml_path.write_text(
        """<?xml version="1.0" encoding="UTF-8"?>
<sbml xmlns="http://www.sbml.org/sbml/level3/version2/core" level="3" version="2">
  <model id="simple">
    <listOfCompartments><compartment id="c" spatialDimensions="3" size="1" constant="true"/></listOfCompartments>
    <listOfSpecies><species id="A" compartment="c" initialAmount="10" hasOnlySubstanceUnits="true" boundaryCondition="false" constant="false"/></listOfSpecies>
  </model>
</sbml>
""",
        encoding="utf-8",
    )
    runner = CliRunner()

    # Case 1: --output is an existing directory -> SCT JSON must be INSIDE out_dir
    out_dir = tmp_path / "out_dir"
    out_dir.mkdir()
    res1 = runner.invoke(
        cli_main, ["atomize", "-i", str(sbml_path), "-o", str(out_dir), "--write-scts"]
    )
    assert res1.exit_code == 0, res1.output
    assert (out_dir / "simple.bngl").is_file()
    assert (out_dir / "simple_scts.json").is_file()
    assert not (tmp_path / "simple_scts.json").exists()
    assert "01_binding_sct" in json.loads((out_dir / "simple_scts.json").read_text())

    # Case 2: --output is inside a non-existent subdirectory -> parent is created
    nested_out = tmp_path / "nested_new_dir" / "custom.bngl"
    res2 = runner.invoke(
        cli_main,
        ["atomize", "-i", str(sbml_path), "-o", str(nested_out), "--write-scts"],
    )
    assert res2.exit_code == 0, res2.output
    assert nested_out.is_file()
    assert (nested_out.parent / "simple_scts.json").is_file()

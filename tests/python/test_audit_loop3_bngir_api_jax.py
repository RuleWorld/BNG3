"""Regression tests for Loop 3 audit bugs in BNGIR, CLI, SymPy ODEs, and modelapi."""

from __future__ import annotations

import json
import math
from pathlib import Path

import sympy as sp
from click.testing import CliRunner

import bionetgen
from bionetgen import export_sympy_odes
from bionetgen.bngir import (
    _parse_graph_pattern,
    from_bngir,
    semantic_equal,
    to_bngir,
)
from bionetgen.cli import main as cli_main
from bionetgen.core.utils.utils import _StdlibActionParser
from bionetgen.model import BioNetGenModel, _cpp


def _load_bngl(source: str) -> BioNetGenModel:
    return BioNetGenModel(_cpp.parse_string(source))


def test_l3_12_01_bngir_multicomp_zeroth_order_synthesis_not_falsely_equal() -> None:
    model_a = """
begin model
begin parameters
  k 1.0
end parameters
begin compartments
  C1 3 2.0
  C2 3 3.0
end compartments
begin molecule types
  A()
  B()
end molecule types
begin seed species
  @C1:A() 0
  @C2:B() 0
end seed species
begin observables
  Molecules A_obs A()
  Molecules B_obs B()
end observables
begin reaction rules
  0 -> @C1:A() + @C2:B() k
end reaction rules
end model
"""
    model_b = model_a.replace("k 1.0", "k 2.0").replace("C1 3 2.0", "C1 3 1.0")
    ma = _load_bngl(model_a)
    mb = _load_bngl(model_b)

    ra = float(
        ma.simulate(method="ode", t_end=1.0, n_steps=10).observables["A_obs"][-1]
    )
    rb = float(
        mb.simulate(method="ode", t_end=1.0, n_steps=10).observables["A_obs"][-1]
    )
    assert math.isclose(ra, 1.0, rel_tol=1e-6)
    assert math.isclose(rb, 2.0, rel_tol=1e-6)
    assert semantic_equal(ma, mb, version="0.1") is False
    assert semantic_equal(ma, mb, version="0.2") is False

    # Same-compartment 0th-order synthesis DOES scale by compartment volume V_C1
    same_a = model_a.replace("@C2:B()", "@C1:B()")
    same_b = same_a.replace("k 1.0", "k 2.0").replace("C1 3 2.0", "C1 3 1.0")
    assert semantic_equal(_load_bngl(same_a), _load_bngl(same_b), version="0.1") is True
    assert semantic_equal(_load_bngl(same_a), _load_bngl(same_b), version="0.2") is True


def test_l3_10_05_bngir_roundtrip_bare_numeric_labels_and_mixed_compartments() -> None:
    b_labels = """
begin model
begin parameters
  k1 0.5
  k2 0.2
end parameters
begin molecule types
  A()
  B()
end molecule types
begin seed species
  A() 10
end seed species
begin observables
  Molecules B_obs B()
end observables
begin reaction rules
  1 A() -> B() k1
  2: B() -> A() k2
  R3: A() -> 0 k2
end reaction rules
end model
"""
    m1 = _load_bngl(b_labels)
    for version in ("0.1", "0.2"):
        ir1 = to_bngir(m1, version=version)
        m1_rt = from_bngir(ir1)
        ir2 = to_bngir(m1_rt, version=version)
        labels1 = [r["label"] for r in json.loads(ir1)["model"]["rules"]]
        labels2 = [r["label"] for r in json.loads(ir2)["model"]["rules"]]
        assert labels1 == ["1", "2:", "R3:"]
        assert labels2 == labels1
        assert semantic_equal(m1, m1_rt, version=version) is True

    b_mixed_comp = """
begin model
begin parameters
  k 1.0
end parameters
begin compartments
  CYT 3 1.0
  O1M 2 0.01 CYT
  O1V 3 0.133 O1M
end compartments
begin molecule types
  A(t,b)
  B(a)
  T1(a)
end molecule types
begin seed species
  A(t,b)@CYT 100
  B(a)@O1V 50
  T1(a)@O1M 50
end seed species
begin observables
  Molecules A_O1 @O1V:A(t,b)
end observables
begin reaction rules
  A(t!1,b)@CYT.T1(a!1) -> A(t,b)@O1V + T1(a) k
  A(t!2,b!1)@O1V.B(a!1)@O1V.T1(a!2) -> T1(a) + A(t,b!1)@CYT.B(a!1)@CYT k
end reaction rules
end model
"""
    m2 = _load_bngl(b_mixed_comp)
    ir_a = to_bngir(m2, version="0.2")
    m2_rt = from_bngir(ir_a)
    ir_b = to_bngir(m2_rt, version="0.2")
    ja, jb = json.loads(ir_a), json.loads(ir_b)
    for r1, r2 in zip(ja["model"]["rules"], jb["model"]["rules"]):
        for p1, p2 in zip(r1["forward"]["reactants"], r2["forward"]["reactants"]):
            assert p1["compartment_prefix"] is False
            assert p2["compartment_prefix"] == p1["compartment_prefix"]
    assert semantic_equal(m2, m2_rt, version="0.2") is True


def test_l3_12_05_bngir_v02_supports_delay_builtin() -> None:
    b = """
begin model
begin parameters
  k 0.5
  tau 0.2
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
  A() -> B() k
  0 -> B() k*delay(A_obs, tau)
end reaction rules
end model
"""
    m = _load_bngl(b)
    ir = to_bngir(m, version="0.2")
    m_rt = from_bngir(ir)
    y_orig = float(
        m.simulate(method="ode", t_end=1.0, n_steps=20).observables["B_obs"][-1]
    )
    y_rt = float(
        m_rt.simulate(method="ode", t_end=1.0, n_steps=20).observables["B_obs"][-1]
    )
    assert math.isclose(y_orig, y_rt, rel_tol=1e-12)
    assert semantic_equal(m, m_rt, version="0.2") is True


def test_l3_12_09_bngir_parse_graph_pattern_dollar_before_compartment() -> None:
    g1 = _parse_graph_pattern("$@EC:A()")
    g2 = _parse_graph_pattern("@EC:$A()")
    assert g1 is not None and g2 is not None
    assert g1["constant"] is True
    assert g1["species_comp"] == "EC"
    assert g1["molecules"][0]["type"] == "A"
    assert g1 == g2


def test_l3_12_03_and_l3_12_04_cli_atomize_modern_default_and_input_file(
    tmp_path: Path,
) -> None:
    b = """
begin model
begin parameters
  k1 0.5
  k2 0.2
  A0 10.0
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
  Molecules A_obs A()
  Molecules B_obs B()
end observables
begin reaction rules
  A() <-> B() k1, k2
end reaction rules
end model
"""
    sbml_path = tmp_path / "reversible.sbml.xml"
    out_file = tmp_path / "out.bngl"
    out_dir = tmp_path / "out_dir"
    out_dir.mkdir()
    _load_bngl(b).write_sbml(str(sbml_path))

    runner = CliRunner()
    r1 = runner.invoke(cli_main, ["atomize", "-i", str(sbml_path), "-o", str(out_file)])
    assert r1.exit_code == 0, r1.output
    assert "begin model" in out_file.read_text(encoding="utf-8")

    r2 = runner.invoke(cli_main, ["atomize", "--input-file", str(sbml_path)])
    assert r2.exit_code == 0, (r2.output, r2.exception)
    assert sbml_path.with_suffix(".bngl").exists()

    r3 = runner.invoke(
        cli_main, ["atomize", "--input-file", str(sbml_path), "-o", str(out_dir)]
    )
    assert r3.exit_code == 0, (r3.output, r3.exception)
    assert (out_dir / (sbml_path.stem + ".bngl")).exists()


def test_l3_12_06_export_sympy_odes_ternary_if_and_log2() -> None:
    b = """
begin model
begin parameters
  k1 1.0
  k2 3.0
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
begin functions
  rf() = if(A_obs > 5, k1, if(A_obs > 2, k2, log2(A_obs + 2)))
end functions
begin reaction rules
  A() -> B() rf()
end reaction rules
end model
"""
    so = export_sympy_odes(_load_bngl(b))
    assert not any(
        str(fn).startswith("log2(") for ode in so.odes for fn in ode.atoms(sp.Function)
    )
    base = {so.t: 0.0, so.species[1]: 0.0, so.params[0]: 1.0, so.params[1]: 3.0}
    # Branch 1: A_obs = 10 > 5 -> k1 * A = 10.0
    assert math.isclose(
        float(so.odes[1].subs({**base, so.species[0]: 10.0}).evalf()),
        10.0,
        rel_tol=1e-12,
    )
    # Branch 2: A_obs = 3 in (2, 5] -> k2 * A = 9.0
    assert math.isclose(
        float(so.odes[1].subs({**base, so.species[0]: 3.0}).evalf()),
        9.0,
        rel_tol=1e-12,
    )
    # Branch 3: A_obs = 2 <= 2 -> log2(4) * 2 = 4.0
    assert math.isclose(
        float(so.odes[1].subs({**base, so.species[0]: 2.0}).evalf()),
        2.0 * math.log2(4.0),
        rel_tol=1e-12,
    )


def test_l3_12_08_bngmodel_scoped_fn_inline_tfun_and_combined_rule_mods(
    tmp_path: Path,
) -> None:
    # 1. Scoped local function %x: preserves (x) argument
    b_scoped = """
begin model
begin parameters
  k 0.5
end parameters
begin molecule types
  A(b,s~u~p)
  B(a)
end molecule types
begin seed species
  A(b,s~u) 10
  A(b!1,s~u).B(a!1) 10
end seed species
begin observables
  Molecules B_bound B(a!+)
  Molecules Ap A(s~p)
end observables
begin functions
  f(x) = k * (1 + B_bound(x))
end functions
begin reaction rules
  %x:A(s~u) -> %x:A(s~p) f(x)
end reaction rules
end model
"""
    p_sc = tmp_path / "scoped.bngl"
    p_sc.write_text(b_scoped, encoding="utf-8")
    rt_sc = str(bionetgen.bngmodel(str(p_sc)))
    o1 = _load_bngl(b_scoped).simulate(method="ode", t_end=1.0, n_steps=10)
    o2 = _load_bngl(rt_sc).simulate(method="ode", t_end=1.0, n_steps=10)
    assert math.isclose(
        float(o1.observables["Ap"][-1]), float(o2.observables["Ap"][-1]), rel_tol=1e-6
    )

    # 2. Inline tfun reconstructs tfun(...) without __TFUN_VAL__
    b_tfun = """
begin model
begin parameters
  k 1.0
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
begin functions
  pulse() = tfun([0, 0.5, 1.0], [0.1, 2.0, 0.5], time(), method=>"step")
end functions
begin reaction rules
  A() -> B() k * pulse()
end reaction rules
end model
"""
    p_tf = tmp_path / "tfun.bngl"
    p_tf.write_text(b_tfun, encoding="utf-8")
    rt_tf = str(bionetgen.bngmodel(str(p_tf)))
    assert "__TFUN_VAL__" not in rt_tf
    assert "tfun(" in rt_tf
    t1 = _load_bngl(b_tfun).simulate(method="ode", t_end=1.0, n_steps=10)
    t2 = _load_bngl(rt_tf).simulate(method="ode", t_end=1.0, n_steps=10)
    assert math.isclose(
        float(t1.observables["B_obs"][-1]),
        float(t2.observables["B_obs"][-1]),
        rel_tol=1e-6,
    )

    # 3. DeleteMolecules + MoveConnected preserves both modifiers
    b_mods = """
begin model
begin parameters
  k 1.0
end parameters
begin compartments
  EC 3 1
  PM 2 1 EC
  CP 3 1 PM
end compartments
begin molecule types
  A(b)
  B(a)
  C()
end molecule types
begin seed species
  @EC:A(b!1).B(a!1) 10
  @EC:C() 10
end seed species
begin observables
  Molecules B_CP @CP:B()
end observables
begin reaction rules
  @EC:A() + @EC:C() -> @CP:A() k DeleteMolecules MoveConnected
end reaction rules
end model
"""
    p_mods = tmp_path / "mods.bngl"
    p_mods.write_text(b_mods, encoding="utf-8")
    rt_mods = str(bionetgen.bngmodel(str(p_mods)))
    assert "DeleteMolecules" in rt_mods
    assert "MoveConnected" in rt_mods
    c1 = _load_bngl(b_mods).simulate(method="ode", t_end=1.0, n_steps=10)
    c2 = _load_bngl(rt_mods).simulate(method="ode", t_end=1.0, n_steps=10)
    assert math.isclose(
        float(c1.observables["B_CP"][-1]),
        float(c2.observables["B_CP"][-1]),
        rel_tol=1e-6,
    )


def test_l3_10_11_bngmodel_action_parser_hash_unquoted_suffix_and_tolerances(
    tmp_path: Path,
) -> None:
    b = """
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
end seed species
begin observables
  Molecules A_obs A()
end observables
begin reaction rules
  A() -> B() k
end reaction rules
end model
generate_network({overwrite=>1, max_stoich=>{A=>2, B=>5}})
simulate_ode({suffix=>ode, t_end=>10, n_steps=>10})
simulate_nf({suffix=>nf, t_end=>10, n_steps=>10})
simulate({method=>"ode", t_end=>10, n_steps=>10, abstol=>1e-8, reltol=>1e-8})
"""
    p = tmp_path / "actions.bngl"
    p.write_text(b, encoding="utf-8")
    bm = bionetgen.bngmodel(str(p))
    assert len(bm.actions) == 4
    assert bm.actions[0].args["max_stoich"] == "{A=>2,B=>5}"
    assert bm.actions[1].args["suffix"] == "ode"
    assert bm.actions[2].args["suffix"] == "nf"
    assert bm.actions[3].args["abstol"] == "1e-8"
    assert bm.actions[3].args["reltol"] == "1e-8"

    # Also verify stdlib fallback parser handles the exact same constructs
    stdlib_parser = _StdlibActionParser()
    toks_dict = stdlib_parser.parseString(
        "generate_network({overwrite=>1,max_stoich=>{A=>2,B=>5}})"
    )
    assert "A" in toks_dict and "2" in toks_dict
    toks_suffix = stdlib_parser.parseString("simulate_ode({suffix=>ode,t_end=>10})")
    assert "ode" in toks_suffix

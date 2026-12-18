"""Focused regression tests for 2026-12-01 Domain 4 (IO-1 through IO-11) audit fixes.

Covers verified defects across:
- IO-1:  SbmlReader.cpp (<times/> parenthesization & nested times reactant stripping)
- IO-2:  PythonExportWriter, MatlabWriter, MexWriter, CppExportWriter (dynamic compartment volumes)
- IO-3:  bind_model.cpp (use-after-free in Model.reaction_rules and Model.barrier_patterns)
- IO-4:  MdlWriter, SscWriter, NetWriter (time-dependent params & dynamic compartment volumes)
- IO-5:  SbmlWriter.cpp (effectiveRateExpr & bare time/TIME csymbol in rateLawToMathML)
- IO-6:  SbmlWriter.cpp (unified SBML ID allocation avoiding "default" & param_S1 collisions)
- IO-7:  NetWriter.cpp (Sat/MM/Hill compound arguments .net round-trip & balanced-paren parsing)
- IO-8:  PythonExportWriter, CppExportWriter, MexWriter (factorial lowering)
- IO-9:  NetReader.cpp (compartment volume expressions containing spaces + optional parent)
- IO-10: SbmlMultiWriter.cpp (compartments in knownGlobals for parameterized function <bvar>s)
- IO-11: CppExportWriter.cpp (const char* check_flag, *errflag logging, early return on bad sizes)
"""

from __future__ import annotations

import gc
import importlib.util
import math
import re
import shutil
import subprocess
import xml.etree.ElementTree as ET
from pathlib import Path

import numpy as np
import pytest

from bionetgen import _bionetgen_cpp as cpp


def _read_last_dat_row(path: Path) -> list[float]:
    lines = [
        line.strip()
        for line in path.read_text(encoding="utf-8").splitlines()
        if line.strip() and not line.strip().startswith("#")
    ]
    assert lines, f"No data rows in {path}"
    return [float(tok) for tok in lines[-1].split()]


def _libsbml_errors(xml_path: Path) -> list[tuple[int, str]]:
    libsbml = pytest.importorskip("libsbml")
    doc = libsbml.readSBMLFromFile(str(xml_path))
    doc.checkConsistency()
    return [
        (doc.getError(i).getErrorId(), doc.getError(i).getShortMessage())
        for i in range(doc.getNumErrors())
        if doc.getError(i).getSeverity() >= libsbml.LIBSBML_SEV_ERROR
    ]


# ---------------------------------------------------------------------------
# IO-1: SbmlReader::mathExpression <times/> parenthesization
# ---------------------------------------------------------------------------


def test_io_1_sbml_reader_times_parenthesization_and_nested_times(
    tmp_path: Path,
) -> None:
    """IO-1: <times/> inside <divide/> and <power/> must preserve operator precedence."""
    bngl = """begin model
begin parameters
  k 10.0
  a 2.0
  b 5.0
end parameters
begin molecule types
  A()
  B()
end molecule types
begin seed species
  A() 100
  B() 100
end seed species
begin observables
  Molecules A_tot A()
  Molecules B_tot B()
end observables
begin functions
  rate_div() = k / (a * b)
  rate_pow() = ((a * 0.25) ^ 2)
end functions
begin reaction rules
  A() -> 0 rate_div()
  B() -> 0 rate_pow()
end reaction rules
end model
"""
    model = cpp.parse_string(bngl)
    net = cpp.generate_network(model)
    sbml_path = tmp_path / "prec.xml"
    cpp.io.write_sbml(model, net, str(sbml_path))

    driver = cpp.parse_string(
        f'readFile({{file=>"{sbml_path}"}})\n'
        "generate_network({overwrite=>1})\n"
        'simulate({method=>"ode",t_end=>1.0,n_steps=>10,prefix=>"prec_out"})\n'
    )
    cpp.execute(driver, str(tmp_path / "run.bngl"))
    last = _read_last_dat_row(tmp_path / "prec_out.gdat")
    # rate_div = 10 / (2 * 5) = 1.0 => A(1) = 100 * exp(-1.0)
    # rate_pow = (2 * 0.25)^2 = 0.25 => B(1) = 100 * exp(-0.25)
    assert math.isclose(last[1], 100.0 * math.exp(-1.0), rel_tol=1e-4)
    assert math.isclose(last[2], 100.0 * math.exp(-0.25), rel_tol=1e-4)

    # Nested <times/> in kineticLaw must still strip mass-action reactants cleanly.
    nested_sbml = """<?xml version="1.0" encoding="UTF-8"?>
<sbml xmlns="http://www.sbml.org/sbml/level2/version4" level="2" version="4">
  <model id="nested_times">
    <listOfCompartments>
      <compartment id="c" size="1"/>
    </listOfCompartments>
    <listOfSpecies>
      <species id="S1" compartment="c" initialAmount="10"/>
      <species id="S2" compartment="c" initialAmount="5"/>
    </listOfSpecies>
    <listOfParameters>
      <parameter id="k" value="0.1"/>
    </listOfParameters>
    <listOfReactions>
      <reaction id="R1" reversible="false">
        <listOfReactants>
          <speciesReference species="S1" stoichiometry="1"/>
          <speciesReference species="S2" stoichiometry="1"/>
        </listOfReactants>
        <kineticLaw>
          <math xmlns="http://www.w3.org/1998/Math/MathML">
            <apply>
              <times/>
              <apply><times/><ci> k </ci><ci> S1 </ci></apply>
              <ci> S2 </ci>
            </apply>
          </math>
        </kineticLaw>
      </reaction>
    </listOfReactions>
  </model>
</sbml>
"""
    nested_path = tmp_path / "nested_times.xml"
    nested_path.write_text(nested_sbml, encoding="utf-8")
    parsed = cpp.io.read_sbml(str(nested_path))
    assert parsed["success"], parsed["error"]


# ---------------------------------------------------------------------------
# IO-2: Dynamic compartment volumes in all 4 ODE code-export writers
# ---------------------------------------------------------------------------


def test_io_2_code_export_writers_dynamic_compartment_volumes(tmp_path: Path) -> None:
    """IO-2: Python, MATLAB, MEX, and C++ ODE exporters preserve dynamic V(t) scaling."""
    bngl = """begin model
begin parameters
  k 0.5
  ks 0.2
end parameters
begin compartments
  C 3 1.0 + 2.0 * time
end compartments
begin molecule types
  A(b)
  B()
end molecule types
begin seed species
  @C:A(b) 20
  @C:B() 0
end seed species
begin observables
  Molecules FreeA A(b)
  Molecules Btot B()
end observables
begin reaction rules
  @C:A(b) + @C:A(b) -> @C:A(b!1).A(b!1) k
  0 -> @C:B() ks
end reaction rules
end model
generate_network({overwrite=>1})
writeCPYfile()
writeMfile()
writeMexfile()
writeCPPfile()
"""
    model = cpp.parse_string(bngl)
    net = cpp.generate_network(model)
    native = cpp.simulate_ode(model, net, t_end=5.0, n_steps=50)
    cpp.execute(model, str(tmp_path / "dyn.bngl"))

    # Analytical at t=5:
    # A(5) = 1 / (1/20 + 0.25 * ln(11))
    # B(5) = integral_0^5 ks * (1 + 2t) dt = 0.2 * (5 + 25) = 6.0
    expected_a = 1.0 / (1.0 / 20.0 + 0.25 * math.log(11.0))
    expected_b = 6.0
    assert math.isclose(native["observables"]["FreeA"][-1], expected_a, rel_tol=1e-4)
    assert math.isclose(native["observables"]["Btot"][-1], expected_b, rel_tol=1e-4)

    # 1) Python export: execute and verify exact trajectory agreement
    py_path = tmp_path / "dyn_pyode.py"
    spec = importlib.util.spec_from_file_location("dyn_pyode_io2", py_path)
    assert spec is not None and spec.loader is not None
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    _, _, obs = mod.simulate(np.linspace(0.0, 5.0, 51))
    assert math.isclose(obs[-1, 0], expected_a, rel_tol=1e-4)
    assert math.isclose(obs[-1, 1], expected_b, rel_tol=1e-4)

    # 2) MATLAB, MEX, C++ exports all include dynamic time-dependent compartment factors
    for suffix, rxn0_pat, rxn1_pat in (
        (".m", r"ratelaws\(1\).*\b2\s*\*\s*t\b", r"ratelaws\(2\).*\b2\s*\*\s*t\b"),
        ("_mex.c", r"ratelaws\[0\].*\b2\s*\*\s*t\b", r"ratelaws\[1\].*\b2\s*\*\s*t\b"),
        (
            "_cvode.h",
            r"NV_Ith_S\(ratelaws,0\).*\b2\s*\*\s*t\b",
            r"NV_Ith_S\(ratelaws,1\).*\b2\s*\*\s*t\b",
        ),
    ):
        matches = list(tmp_path.glob(f"*{suffix}"))
        assert matches, f"Missing exported file matching *{suffix}"
        text = matches[0].read_text(encoding="utf-8")
        assert re.search(rxn0_pat, text), f"Missing dynamic 1/V(t) in {matches[0].name}"
        assert re.search(rxn1_pat, text), f"Missing dynamic V(t) in {matches[0].name}"


# ---------------------------------------------------------------------------
# IO-3: Use-after-free in bind_model (reaction_rules & barrier_patterns)
# ---------------------------------------------------------------------------


def test_io_3_bind_model_no_use_after_free_across_readfile(tmp_path: Path) -> None:
    """IO-3: ReactionRule and BarrierPattern handles must own their data across readFile()."""
    other = tmp_path / "other.bngl"
    other.write_text(
        """begin model
begin parameters
  k 1.0
  Ea 2.0
end parameters
begin molecule types
  X(s~0~1)
  Y()
end molecule types
begin seed species
  X(s~0) 10
end seed species
begin barrier patterns
  OtherBar: X(s~0) -> X(s~1) Ea
end barrier patterns
begin reaction rules
  R1: X(s~0) -> X(s~1) k
  R2: X(s~1) -> Y() k
  R3: Y() -> 0 k
  R4: 0 -> X(s~0) k
end reaction rules
end model
""",
        encoding="utf-8",
    )

    m = cpp.parse_string(f"""begin model
begin parameters
  k 1.0
  Eb 3.5
end parameters
begin molecule types
  A(s~0~1)
  B()
end molecule types
begin seed species
  A(s~0) 10
end seed species
begin barrier patterns
  OrigBar: A(s~0) -> A(s~1) Eb
end barrier patterns
begin reaction rules
  OrigRule: A(s~0) -> B() k
end reaction rules
end model
readFile({{file=>"{other}"}})
""")

    r0 = m.reaction_rules[0]
    bp0 = m.barrier_patterns[0]
    tr0 = bp0.transition

    # Mutates m in-place by replacing reactionRules_ and barrierPatterns_ vectors
    cpp.execute(m, str(tmp_path / "main.bngl"))

    # Original snapshots must remain valid and intact (no UAF/garbage/ValueError)
    assert r0.rule_name == "R1"
    assert r0.label.rstrip(":") == "OrigRule"
    assert r0.reactant_patterns == ["A(s~0)"]
    assert r0.product_patterns == ["B()"]
    assert r0.rates == ["k"]
    assert "OrigRule" in repr(r0)

    assert bp0.label == "OrigBar"
    assert bp0.has_expression is True
    assert bp0.expression == "Eb"
    assert tr0.reactant_patterns == ["A(s~0)"]
    assert tr0.product_patterns == ["A(s~1)"]

    # Must remain valid even after the Model itself is garbage-collected
    del m
    gc.collect()
    assert r0.rule_name == "R1"
    assert r0.label.rstrip(":") == "OrigRule"
    assert bp0.label == "OrigBar"
    assert tr0.product_patterns == ["A(s~1)"]


# ---------------------------------------------------------------------------
# IO-4: MdlWriter, SscWriter, lowerParticleReaction reject time params & dynamic V(t)
# ---------------------------------------------------------------------------


def test_io_4_mdl_and_ssc_reject_time_params_and_dynamic_compartments(
    tmp_path: Path,
) -> None:
    """IO-4: MCell MDL and SSC exporters must reject time-dependent params and dynamic V(t)."""
    bngl_time_param = """begin model
begin parameters
  k_time 1.0 + time
end parameters
begin molecule types
  A()
  B()
end molecule types
begin seed species
  A() 100
end seed species
begin reaction rules
  A() -> B() k_time
end reaction rules
end model
"""
    for action in ("writeMdl()", "writeSSC()"):
        driver = cpp.parse_string(
            bngl_time_param + f"\ngenerate_network({{overwrite=>1}})\n{action}\n"
        )
        with pytest.raises(RuntimeError):
            cpp.execute(driver, str(tmp_path / "t.bngl"))

    # Transitive time-dependent parameter referenced by a reaction
    bngl_trans = """begin model
begin parameters
  k_t 1.0 + time
  k_dep 2.0 * k_t
end parameters
begin molecule types
  A()
  B()
end molecule types
begin seed species
  A() 100
end seed species
begin reaction rules
  A() -> B() k_dep
end reaction rules
end model
"""
    for action in ("writeMdl()", "writeSSC()"):
        driver = cpp.parse_string(
            bngl_trans + f"\ngenerate_network({{overwrite=>1}})\n{action}\n"
        )
        with pytest.raises(RuntimeError):
            cpp.execute(driver, str(tmp_path / "trans.bngl"))

    # Dynamic compartment volume with purely static parameter
    bngl_dyn_comp = """begin model
begin parameters
  k_static 6.0
end parameters
begin compartments
  C 3 1.0 + 2.0 * time
end compartments
begin molecule types
  A(b)
end molecule types
begin seed species
  @C:A(b) 100
end seed species
begin reaction rules
  @C:A(b) + @C:A(b) -> @C:A(b!1).A(b!1) k_static
end reaction rules
end model
"""
    for action in ("writeMdl()", "writeSSC()"):
        driver = cpp.parse_string(
            bngl_dyn_comp + f"\ngenerate_network({{overwrite=>1}})\n{action}\n"
        )
        with pytest.raises(RuntimeError, match="dynamic compartment"):
            cpp.execute(driver, str(tmp_path / "dyn.bngl"))

    # writeSSCcfg action also rejects time-dependent parameters
    cfg_driver = cpp.parse_string(bngl_time_param + "\nwriteSSCcfg()\n")
    with pytest.raises(RuntimeError):
        cpp.execute(cfg_driver, str(tmp_path / "cfg_fail.bngl"))


# ---------------------------------------------------------------------------
# IO-5: SbmlWriter::rateLawToMathML effectiveRateExpr & bare time
# ---------------------------------------------------------------------------


def test_io_5_sbml_writer_effective_rate_expr_and_bare_time(tmp_path: Path) -> None:
    """IO-5: Bare time rates emit SBML time csymbol; parsed .net compound rates emit MathML."""
    # 1) Bare time and zero-order bare time
    bngl_time = """begin model
begin molecule types
  A()
  B()
end molecule types
begin seed species
  A() 100
  B() 0
end seed species
begin observables
  Molecules Atot A()
end observables
begin reaction rules
  A() -> B() time
  0 -> B() time
end reaction rules
end model
"""
    m = cpp.parse_string(bngl_time)
    p = tmp_path / "bare_time.xml"
    cpp.io.write_sbml(m, cpp.generate_network(m), str(p))
    xml_text = p.read_text(encoding="utf-8")
    assert "http://www.sbml.org/sbml/symbols/time" in xml_text
    assert "<ci> time </ci>" not in xml_text
    assert _libsbml_errors(p) == []

    # Optional RoadRunner simulation check: dA/dt = -t * A => A(1) = 100 * exp(-0.5)
    try:
        import roadrunner  # type: ignore
    except ImportError:
        roadrunner = None
    if roadrunner is not None:
        rr = roadrunner.RoadRunner(str(p))
        sim = rr.simulate(0.0, 1.0, 11)
        assert math.isclose(sim[-1, 1], 100.0 * math.exp(-0.5), rel_tol=1e-4)

    # 2) Compound rate imported from .net (where rateExpr is nullopt and effectiveRateExpr parses k1+k2)
    net_path = tmp_path / "compound.net"
    net_path.write_text(
        """begin parameters
  1 k1 0.3
  2 k2 0.7
end parameters
begin species
  1 A() 100
  2 B() 0
end species
begin reactions
  1 1 2 k1+k2
end reactions
begin groups
  1 Atot 1
end groups
""",
        encoding="utf-8",
    )
    sbml_out = tmp_path / "compound_sbml.xml"
    driver = cpp.parse_string(
        f'readFile({{file=>"{net_path}"}})\n' 'writeSBML({prefix=>"compound"})\n'
    )
    cpp.execute(driver, str(tmp_path / "run_compound.bngl"))
    comp_xml = sbml_out.read_text(encoding="utf-8")
    assert "<ci> k1_k2 </ci>" not in comp_xml
    assert "<plus/>" in comp_xml
    assert "<ci> k1 </ci>" in comp_xml
    assert "<ci> k2 </ci>" in comp_xml
    assert _libsbml_errors(sbml_out) == []


# ---------------------------------------------------------------------------
# IO-6: SbmlWriter unified ID allocation ("default", param_S1, func_S1)
# ---------------------------------------------------------------------------


def test_io_6_sbml_writer_unified_id_allocation(tmp_path: Path) -> None:
    """IO-6: Observables colliding with 'default' or renamed param_S1/func_S1 get unique SBML IDs."""
    cases = {
        "obs_default": """begin model
begin molecule types
  A()
end molecule types
begin seed species
  A() 10
end seed species
begin observables
  Molecules default A()
end observables
end model
""",
        "obs_param_S1": """begin model
begin parameters
  S1 1.0
end parameters
begin molecule types
  A()
  B()
end molecule types
begin seed species
  A() 10
end seed species
begin observables
  Molecules param_S1 A()
end observables
begin reaction rules
  A() -> B() S1
end reaction rules
end model
""",
        "obs_func_S1": """begin model
begin molecule types
  A()
  B()
end molecule types
begin seed species
  A() 10
end seed species
begin observables
  Molecules func_S1 A()
end observables
begin functions
  S1() = 1.0
end functions
begin reaction rules
  A() -> B() S1()
end reaction rules
end model
""",
    }

    for name, bngl in cases.items():
        m = cpp.parse_string(bngl)
        out_path = tmp_path / f"{name}.xml"
        cpp.io.write_sbml(m, cpp.generate_network(m), str(out_path))
        assert _libsbml_errors(out_path) == [], f"libSBML errors for {name}"
        root = ET.parse(out_path).getroot()
        ids = [
            el.attrib["id"]
            for el in root.iter()
            if "id" in el.attrib
            and el.tag.rsplit("}", 1)[-1]
            in {
                "compartment",
                "species",
                "parameter",
                "reaction",
                "event",
                "functionDefinition",
            }
        ]
        assert len(ids) == len(set(ids)), f"Duplicate SBML IDs in {name}: {ids}"


# ---------------------------------------------------------------------------
# IO-7: NetWriter Sat/MM/Hill compound arguments .net round-trip
# ---------------------------------------------------------------------------


def test_io_7_net_writer_sat_mm_hill_compound_args_roundtrip(tmp_path: Path) -> None:
    """IO-7: Sat/MM/Hill with compound arguments compact cleanly and round-trip via .net."""
    bngl = """begin model
begin parameters
  k1 1.0
  k2 0.5
  K1 2.0
  K2 3.0
end parameters
begin molecule types
  A()
  B()
  C()
end molecule types
begin seed species
  A() 100
  B() 50
  C() 0
end seed species
begin observables
  Molecules Atot A()
  Molecules Btot B()
  Molecules Ctot C()
end observables
begin reaction rules
  A() -> C() Sat(k1, K1 + K2)
  B() -> C() Hill(k1 + k2, K1 + K2, 1 + 1)
end reaction rules
end model
"""
    model = cpp.parse_string(bngl)
    net = cpp.generate_network(model)
    direct = cpp.simulate_ode(model, net, t_end=1.0, n_steps=10)

    net_path = tmp_path / "sat_compound.net"
    cpp.io.write_net(model, net, str(net_path))
    net_text = net_path.read_text(encoding="utf-8")
    assert "(K1+K2)" in net_text

    driver = cpp.parse_string(
        f'readFile({{file=>"{net_path}"}})\n'
        'simulate({method=>"ode",t_end=>1.0,n_steps=>10,prefix=>"sat_rt"})\n'
    )
    cpp.execute(driver, str(tmp_path / "run_sat.bngl"))
    last = _read_last_dat_row(tmp_path / "sat_rt.gdat")
    assert math.isclose(last[1], direct["observables"]["Atot"][-1], rel_tol=1e-4)
    assert math.isclose(last[2], direct["observables"]["Btot"][-1], rel_tol=1e-4)
    assert math.isclose(last[3], direct["observables"]["Ctot"][-1], rel_tol=1e-4)

    # Also verify hand-written .net with uncompacted whitespace inside Sat(...) arguments
    hand_net = tmp_path / "hand_sat.net"
    hand_net.write_text(
        """begin parameters
  1 k1 1.0
  2 k2 0.5
  3 K1 2.0
  4 K2 3.0
end parameters
begin species
  1 A() 100
  2 C() 0
end species
begin reactions
  1 1 2 Sat (k1 + k2) (K1 + K2)
end reactions
begin groups
  1 Atot 1
end groups
""",
        encoding="utf-8",
    )
    hand_driver = cpp.parse_string(
        f'readFile({{file=>"{hand_net}"}})\n'
        'simulate({method=>"ode",t_end=>1.0,n_steps=>10,prefix=>"hand_sat_rt"})\n'
    )
    cpp.execute(hand_driver, str(tmp_path / "run_hand_sat.bngl"))
    hand_last = _read_last_dat_row(tmp_path / "hand_sat_rt.gdat")
    assert 0.0 < hand_last[1] < 100.0


# ---------------------------------------------------------------------------
# IO-8: factorial() lowering in PythonExportWriter, CppExportWriter, MexWriter
# ---------------------------------------------------------------------------


def test_io_8_code_export_writers_factorial_lowering(tmp_path: Path) -> None:
    """IO-8: factorial() lowers to math.gamma((x)+1.0) in Python and tgamma((x)+1.0) in C/C++."""
    bngl = """begin model
begin parameters
  k 0.1
  n 4
end parameters
begin molecule types
  A()
  B()
end molecule types
begin seed species
  A() 100
  B() 0
end seed species
begin observables
  Molecules Aobs A()
  Molecules Bobs B()
end observables
begin functions
  f_const() = k * factorial(3)
  f_dyn() = 0.01 * factorial(n) * (1.0 + Aobs / 100.0)
end functions
begin reaction rules
  A() -> B() f_const()
  B() -> 0 f_dyn()
end reaction rules
end model
generate_network({overwrite=>1})
writeCPYfile()
writeCPPfile()
writeMexfile()
"""
    model = cpp.parse_string(bngl)
    net = cpp.generate_network(model)
    native = cpp.simulate_ode(model, net, t_end=1.0, n_steps=10)
    cpp.execute(model, str(tmp_path / "fac.bngl"))

    # Python export: executes cleanly and matches native ODE
    py_path = tmp_path / "fac_pyode.py"
    py_text = py_path.read_text(encoding="utf-8")
    assert "math.gamma(" in py_text
    assert "factorial(" not in py_text
    spec = importlib.util.spec_from_file_location("fac_pyode_io8", py_path)
    assert spec is not None and spec.loader is not None
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    _, _, obs = mod.simulate(np.linspace(0.0, 1.0, 11))
    assert math.isclose(obs[-1, 0], native["observables"]["Aobs"][-1], rel_tol=1e-4)
    assert math.isclose(obs[-1, 1], native["observables"]["Bobs"][-1], rel_tol=1e-4)

    # C++ and MEX exports: emit tgamma((...) + 1.0), never bare factorial(...)
    cpp_text = (tmp_path / "fac_cvode.h").read_text(encoding="utf-8")
    mex_text = (tmp_path / "fac_mex.c").read_text(encoding="utf-8")
    assert "tgamma(" in cpp_text
    assert "factorial(" not in cpp_text
    assert "tgamma(" in mex_text
    assert "factorial(" not in mex_text


# ---------------------------------------------------------------------------
# IO-9: NetReader::parse compartment volume expressions with spaces
# ---------------------------------------------------------------------------


def test_io_9_net_reader_compartment_volume_expressions_with_spaces(
    tmp_path: Path,
) -> None:
    """IO-9: .net compartment declarations with spaced volume expressions parse accurately."""
    net_path = tmp_path / "comp.net"
    net_path.write_text(
        """begin parameters
  1 V0 2.0
end parameters
begin compartments
  1 C 3 2 * V0
  2 PM 2 0.5 * V0 C
  3 CP 3 (1 + 3) * V0 PM
end compartments
begin species
  1 @C:A() 10
end species
""",
        encoding="utf-8",
    )
    driver = cpp.parse_string(
        f'readFile({{file=>"{net_path}"}})\n' 'writeModel({prefix=>"comp_out"})\n'
    )
    cpp.execute(driver, str(tmp_path / "comp_driver.bngl"))
    out_bngl = (tmp_path / "comp_out.bngl").read_text(encoding="utf-8")
    reparsed = cpp.parse_string(out_bngl)
    comps = {c.name: c for c in reparsed.compartments}
    assert set(comps) == {"C", "PM", "CP"}
    assert math.isclose(comps["C"].volume, 4.0, rel_tol=1e-12)
    assert comps["C"].parent == ""
    assert math.isclose(comps["PM"].volume, 1.0, rel_tol=1e-12)
    assert comps["PM"].parent == "C"
    assert math.isclose(comps["CP"].volume, 8.0, rel_tol=1e-12)
    assert comps["CP"].parent == "PM"


# ---------------------------------------------------------------------------
# IO-10: SbmlMultiWriter parameterized function compartment <bvar>s
# ---------------------------------------------------------------------------


def test_io_10_sbml_multi_writer_parameterized_func_compartment_bvar(
    tmp_path: Path,
) -> None:
    """IO-10: Parameterized functions referencing compartments emit matching <bvar>s."""
    bngl = """begin model
begin parameters
  k 1.0
end parameters
begin compartments
  C 3 2.0
end compartments
begin molecule types
  A()
  B()
end molecule types
begin seed species
  @C:A() 10
end seed species
begin functions
  scale(x) = x / C
  r() = scale(k)
end functions
begin reaction rules
  @C:A() -> @C:B() r()
end reaction rules
end model
writeSBMLMulti()
"""
    cpp.execute(cpp.parse_string(bngl), str(tmp_path / "multi_comp.bngl"))
    xml_files = list(tmp_path.glob("*.xml"))
    assert xml_files, "Expected writeSBMLMulti() to emit an XML file"
    xml_text = xml_files[0].read_text(encoding="utf-8")
    assert "<bvar><ci> C </ci></bvar>" in xml_text
    assert _libsbml_errors(xml_files[0]) == []


# ---------------------------------------------------------------------------
# IO-11: CppExportWriter strict C++17 conformance & dimension bounds checks
# ---------------------------------------------------------------------------


def test_io_11_cpp_export_writer_strict_cpp17_and_bounds_checks(tmp_path: Path) -> None:
    """IO-11: CppExportWriter uses const char*, logs *errflag, and returns on bad vector sizes."""
    bngl = """begin model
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
  Molecules Atot A()
end observables
begin reaction rules
  A() -> B() k
end reaction rules
end model
generate_network({overwrite=>1})
writeCPPfile()
"""
    cpp.execute(cpp.parse_string(bngl), str(tmp_path / "strict_cpp.bngl"))
    hdr = tmp_path / "strict_cpp_cvode.h"
    text = hdr.read_text(encoding="utf-8")

    # 1) const char* parameter for C++11+ conformance
    assert "int check_flag(void *flagvalue, const char *funcname, int opt)" in text
    assert "int check_flag(void *flagvalue, char *funcname, int opt)" not in text

    # 2) Log dereferenced *errflag, not pointer address errflag
    assert "<< *errflag <<" in text
    assert "<< errflag <<" not in text

    # 3) Early returns on all three dimension checks
    assert re.search(
        r"if\s*\(\s*\(timepoints\.size\(\)\s*<\s*2\)\s*\)\s*\{[^}]*return\s+Result\s*\{1",
        text,
    )
    assert re.search(
        r"if\s*\(\s*\(species_init\.size\(\)\s*!=\s*__N_SPECIES__\)\s*\)\s*\{[^}]*return\s+Result\s*\{1",
        text,
    )
    assert re.search(
        r"if\s*\(\s*\(parameters\.size\(\)\s*!=\s*__N_PARAMETERS__\)\s*\)\s*\{[^}]*return\s+Result\s*\{1",
        text,
    )

    # 4) Verify strict ISO C++17 syntax check if clang++ is available
    clang = shutil.which("clang++")
    if clang is not None:
        mock_inc = tmp_path / "mock_sundials"
        for rel, content in {
            "cvode/cvode.h": """#pragma once
typedef double sunrealtype;
typedef int SUNErrCode;
typedef void* SUNContext;
typedef void* SUNMatrix;
typedef void* SUNLinearSolver;
typedef void* SUNNonlinearSolver;
typedef double* N_Vector;
#define SUN_COMM_NULL 0
#define SUN_SUCCESS 0
#define CV_BDF 2
#define CV_ADAMS 1
#define CV_NORMAL 1
#define SUN_PREC_NONE 0
#define NV_Ith_S(v, i) ((v)[i])
inline int SUNContext_Create(int, SUNContext*) { return 0; }
inline void SUNContext_Free(SUNContext*) {}
inline N_Vector N_VNew_Serial(long, SUNContext) { return nullptr; }
inline void N_VDestroy(N_Vector) {}
inline SUNMatrix SUNDenseMatrix(long, long, SUNContext) { return nullptr; }
inline void SUNMatDestroy(SUNMatrix) {}
inline SUNLinearSolver SUNLinSol_Dense(N_Vector, SUNMatrix, SUNContext) { return nullptr; }
inline SUNLinearSolver SUNLinSol_SPGMR(N_Vector, int, int, SUNContext) { return nullptr; }
inline void SUNLinSolFree(SUNLinearSolver) {}
inline SUNNonlinearSolver SUNNonlinSol_FixedPoint(N_Vector, int, SUNContext) { return nullptr; }
inline void SUNNonlinSolFree(SUNNonlinearSolver) {}
inline void* CVodeCreate(int, SUNContext) { return nullptr; }
inline void CVodeFree(void**) {}
inline int CVodeInit(void*, int (*)(sunrealtype, N_Vector, N_Vector, void*), sunrealtype, N_Vector) { return 0; }
inline int CVodeSStolerances(void*, sunrealtype, sunrealtype) { return 0; }
inline int CVodeSetUserData(void*, void*) { return 0; }
inline int CVodeSetLinearSolver(void*, SUNLinearSolver, SUNMatrix) { return 0; }
inline int CVodeSetNonlinearSolver(void*, SUNNonlinearSolver) { return 0; }
inline int CVodeSetMaxNumSteps(void*, long) { return 0; }
inline int CVodeSetMaxErrTestFails(void*, int) { return 0; }
inline int CVodeSetMaxConvFails(void*, int) { return 0; }
inline int CVodeSetMaxStep(void*, sunrealtype) { return 0; }
inline int CVode(void*, sunrealtype, N_Vector, sunrealtype*, int) { return 0; }
""",
            "nvector/nvector_serial.h": "#pragma once\n",
            "sundials/sundials_iterative.h": "#pragma once\n",
            "sundials/sundials_linearsolver.h": "#pragma once\n",
            "sunmatrix/sunmatrix_dense.h": "#pragma once\n",
            "sunlinsol/sunlinsol_dense.h": "#pragma once\n",
            "sunlinsol/sunlinsol_spgmr.h": "#pragma once\n",
            "sunnonlinsol/sunnonlinsol_fixedpoint.h": "#pragma once\n",
        }.items():
            f = mock_inc / rel
            f.parent.mkdir(parents=True, exist_ok=True)
            f.write_text(content, encoding="utf-8")

        driver_cpp = tmp_path / "check_strict.cpp"
        driver_cpp.write_text(f'#include "{hdr.name}"\n', encoding="utf-8")
        proc = subprocess.run(
            [
                clang,
                "-std=c++17",
                "-pedantic-errors",
                "-fsyntax-only",
                f"-I{tmp_path}",
                f"-I{mock_inc}",
                str(driver_cpp),
            ],
            capture_output=True,
            text=True,
            check=False,
        )
        assert proc.returncode == 0, f"Strict C++17 check failed:\n{proc.stderr}"

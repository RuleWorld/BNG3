"""Regression tests for 2026-12-07 parser, expression, AST, and writer audit fixes."""

from __future__ import annotations

import math
import os
import subprocess
import xml.etree.ElementTree as ET
from pathlib import Path

import pytest

import bionetgen
from bionetgen import _bionetgen_cpp as cpp


def _bng_cpp_path() -> Path:
    configured = os.environ.get("BNG_CPP")
    if configured:
        binary = Path(configured)
        assert binary.is_file(), f"BNG_CPP does not point to a binary: {binary}"
        return binary.resolve()

    repo_root = Path(__file__).resolve().parents[2]
    for directory in (
        Path(cpp.__file__).resolve().parent,
        repo_root / "build" / "cpp",
        repo_root / "build" / "cpp" / "Release",
    ):
        for name in ("bng_cpp", "bng_cpp.exe"):
            candidate = directory / name
            if candidate.is_file():
                return candidate
    pytest.fail(
        "bng_cpp executable not found beside the extension, in build/cpp, or via BNG_CPP"
    )


def _run_bng_cpp(
    tmp_path: Path, name: str, source: str, extra_env: dict[str, str] | None = None
) -> subprocess.CompletedProcess[str]:
    bngl = tmp_path / name
    bngl.write_text(source, encoding="utf-8")
    env = dict(os.environ)
    if extra_env:
        env.update(extra_env)
    return subprocess.run(
        [str(_bng_cpp_path()), str(bngl)],
        cwd=str(tmp_path),
        env=env,
        capture_output=True,
        text=True,
        check=False,
    )


def _read_gdat(path: Path) -> tuple[list[str], list[list[float]]]:
    headers: list[str] = []
    rows: list[list[float]] = []
    for raw in path.read_text(encoding="utf-8").splitlines():
        line = raw.strip()
        if not line:
            continue
        if line.startswith("#"):
            headers = line[1:].split()
            continue
        rows.append([float(tok) for tok in line.split()])
    return headers, rows


def test_net_writer_time_dependent_param_in_compound_rate_roundtrips(
    tmp_path: Path,
) -> None:
    """BUG-01: k * p_dyn (with p_dyn = time + 1) must emit _rateLaw1() in .net, not freeze to 0."""
    model_bngl = """begin model
begin parameters
  k 1.0
  p_dyn time + 1
end parameters
begin molecule types
  A()
end molecule types
begin seed species
  A() 100
end seed species
begin observables
  Molecules Atot A()
end observables
begin reaction rules
  A() -> 0 k * p_dyn
end reaction rules
end model
generate_network({overwrite=>1})
simulate({method=>"ode",t_end=>1.0,n_steps=>4})
"""
    proc_direct = _run_bng_cpp(tmp_path, "direct.bngl", model_bngl)
    assert proc_direct.returncode == 0, proc_direct.stderr + proc_direct.stdout

    net_text = (tmp_path / "direct.net").read_text(encoding="utf-8")
    assert "begin functions" in net_text
    assert "_rateLaw1()" in net_text
    assert "rateLaw1 0" not in net_text

    # Reload .net and simulate: exact analytic solution A(1) = 100 * exp(-1.5)
    proc_net = _run_bng_cpp(
        tmp_path,
        "reload.bngl",
        'readFile({file=>"direct.net"})\nsimulate({method=>"ode",t_end=>1.0,n_steps=>4})\n',
    )
    assert proc_net.returncode == 0, proc_net.stderr + proc_net.stdout
    h_direct, r_direct = _read_gdat(tmp_path / "direct.gdat")
    h_net, r_net = _read_gdat(tmp_path / "reload.gdat")
    expected = 100.0 * math.exp(-1.5)
    assert r_direct[-1][h_direct.index("Atot")] == pytest.approx(expected, rel=1e-4)
    assert r_net[-1][h_net.index("Atot")] == pytest.approx(expected, rel=1e-4)


def test_net_writer_observable_substring_does_not_misclassify_constant_rate(
    tmp_path: Path,
) -> None:
    """BUG-02a: Observable 'A' must not match parameter 'kA' via substring .find()."""
    bngl = """begin model
begin parameters
  kA 2.0
end parameters
begin molecule types
  A()
  B()
end molecule types
begin seed species
  A() 10
  B() 10
end seed species
begin observables
  Molecules A A()
end observables
begin reaction rules
  B() -> 0 2 * kA
end reaction rules
end model
generate_network({overwrite=>1})
"""
    proc = _run_bng_cpp(tmp_path, "obs_sub.bngl", bngl)
    assert proc.returncode == 0, proc.stderr + proc.stdout
    net_text = (tmp_path / "obs_sub.net").read_text(encoding="utf-8")
    assert "begin functions" not in net_text
    assert "rateLaw1 4" in net_text


def test_net_writer_preserves_quoted_tfun_paths_and_time_unit_scaling(
    tmp_path: Path,
) -> None:
    """BUG-01b/BUG-02b: compactExpression keeps spaces in quoted tfun paths; NetReader handles '#' inside quotes; scaled timeUnits scales tfun counter."""
    # 1. Quoted path containing space and '#' survives writeNetwork -> readFile -> simulate
    tfun_file = tmp_path / "my #1 data.tfun"
    tfun_file.write_text("0 1\n1 3\n", encoding="utf-8")
    bngl = """begin model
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
  Molecules Atot A()
end observables
begin reaction rules
  A() -> 0 k * tfun('my #1 data.tfun', time)
end reaction rules
end model
generate_network({overwrite=>1})
simulate({method=>"ode",t_end=>1.0,n_steps=>4})
"""
    proc1 = _run_bng_cpp(tmp_path, "tfun_space.bngl", bngl)
    assert proc1.returncode == 0, proc1.stderr + proc1.stdout
    net_text = (tmp_path / "tfun_space.net").read_text(encoding="utf-8")
    assert "'my #1 data.tfun'" in net_text

    proc2 = _run_bng_cpp(
        tmp_path,
        "tfun_reload.bngl",
        'readFile({file=>"tfun_space.net"})\nsimulate({method=>"ode",t_end=>1.0,n_steps=>4})\n',
    )
    assert proc2.returncode == 0, proc2.stderr + proc2.stdout
    # Integral of 0.5 * (1 + 2t) from 0 to 1 is 1.0 -> A(1) = 100 * exp(-1)
    h1, r1 = _read_gdat(tmp_path / "tfun_space.gdat")
    h2, r2 = _read_gdat(tmp_path / "tfun_reload.gdat")
    expected = 100.0 * math.exp(-1.0)
    assert r1[-1][h1.index("Atot")] == pytest.approx(expected, rel=1e-4)
    assert r2[-1][h2.index("Atot")] == pytest.approx(expected, rel=1e-4)

    # 2. Scaled timeUnits (minute) scales time inside inline tfun counter in .net
    scaled_bngl = """begin model
setOption("units", "permissive")
begin units
  timeUnits minute
end units
begin parameters
  k 1 [minute^-1]
end parameters
begin molecule types
  A()
end molecule types
begin seed species
  A() 100 [item]
end seed species
begin observables
  Molecules Atot A()
end observables
begin reaction rules
  A() -> 0 k * tfun([0, 1], [1, 3], time)
end reaction rules
end model
generate_network({overwrite=>1})
"""
    proc3 = _run_bng_cpp(tmp_path, "tfun_min.bngl", scaled_bngl)
    assert proc3.returncode == 0, proc3.stderr + proc3.stdout
    min_net = (tmp_path / "tfun_min.net").read_text(encoding="utf-8")
    assert "(time/60)" in min_net


def test_net_writer_scoped_local_function_lexical_scoping_and_nan(
    tmp_path: Path,
) -> None:
    """BUG-02c: Scoped finite-network evaluation uses lexical scoping, NaN-consistent if(), and rint/sign builtins."""
    bngl = """begin model
begin parameters
  x 10.0
  k0 1.0
end parameters
begin molecule types
  A(s~0~1)
  B(s~0~1)
end molecule types
begin seed species
  A(s~0) 100
  B(s~0) 100
end seed species
begin observables
  Molecules A0 A(s~0)
  Molecules B0 B(s~0)
end observables
begin functions
  helper(y) = x + y
  f_lex(x) = helper(A0(x)) + sign(3.5) + rint(0.5)
  f_nan(z) = if(0/0, 999.0, k0 + B0(z))
end functions
begin reaction rules
  %x:A(s~0) -> %x:A(s~1) 0.01 * f_lex(x)
  %z:B(s~0) -> %z:B(s~1) 0.01 * f_nan(z)
end reaction rules
end model
generate_network({overwrite=>1})
simulate({method=>"ode",t_end=>1.0,n_steps=>4})
"""
    proc = _run_bng_cpp(tmp_path, "scoped_lex.bngl", bngl)
    assert proc.returncode == 0, proc.stderr + proc.stdout
    net_text = (tmp_path / "scoped_lex.net").read_text(encoding="utf-8")
    # f_lex(A): global x=10 + A0(x)=1 + sign(3.5)=1 + rint(0.5)=1 => 13 -> rate = 0.13
    # f_nan(B): if(NaN, 999, 1 + B0(z)=2) => 2 -> rate = 0.02
    assert "0.13" in net_text
    assert "0.02" in net_text
    headers, rows = _read_gdat(tmp_path / "scoped_lex.gdat")
    assert rows[-1][headers.index("A0")] == pytest.approx(
        100.0 * math.exp(-0.13), rel=1e-4
    )
    assert rows[-1][headers.index("B0")] == pytest.approx(
        100.0 * math.exp(-0.02), rel=1e-4
    )


def test_bngl_writer_evaluate_expressions_preserves_time_dependent_params_and_compartments(
    tmp_path: Path,
) -> None:
    """BUG-01c: writeModel({evaluate_expressions=>1}) must not freeze time-dependent params/compartments to 0."""
    bngl = """begin model
begin parameters
  k0 2.0
  k_static 3 * k0
  k_dyn time + 1
  V_dyn 2 + 0.5 * time
end parameters
begin compartments
  cell 3 V_dyn
end compartments
begin molecule types
  A()
end molecule types
begin seed species
  @cell:A() 10
end seed species
end model
writeModel({prefix=>"eval", evaluate_expressions=>1, overwrite=>1})
"""
    proc = _run_bng_cpp(tmp_path, "eval_src.bngl", bngl)
    assert proc.returncode == 0, proc.stderr + proc.stdout
    emitted = (tmp_path / "eval.bngl").read_text(encoding="utf-8")
    assert "k_static 6" in emitted
    assert "k_dyn (time + 1)" in emitted
    assert "V_dyn" in emitted
    assert "k_dyn 0" not in emitted


def test_parser_matchonce_aligned_with_barrier_patterns(tmp_path: Path) -> None:
    """BUG-04a: {MatchOnce} rule indexing must not shift when begin barrier patterns precedes begin reaction rules."""
    bngl = """begin model
begin parameters
  phi 0.5
  Ea  0.0
  Gbar 0.0
  k1 1.0
  k2 1.0
end parameters
begin molecule types
  E(s~0~1)
  A(b~0~1,b~0~1)
  P()
end molecule types
begin seed species
  E(s~0) 10
  A(b~0,b~0) 100
  P() 0
end seed species
begin observables
  Molecules Ptot P()
end observables
begin energy patterns
  E(s~1) 0.0
end energy patterns
begin barrier patterns
  E(s~0) -> E(s~1) Gbar
end barrier patterns
begin reaction rules
  R_thermo: E(s~0) <-> E(s~1) Arrhenius(phi, Ea)
  R_matchonce: {MatchOnce}A(b~0) -> A(b~1) + P() k2
end reaction rules
end model
simulate({method=>"ode",t_end=>0.5,n_steps=>5})
"""
    model = cpp.parse_string(bngl)
    assert len(model.reaction_rules) == 2
    emitted = cpp.io.write_bngl_string(model)
    assert "{MatchOnce}A(b~0)" in emitted
    assert "{MatchOnce}E(s~0)" not in emitted

    proc = _run_bng_cpp(
        tmp_path,
        "barrier_mo.bngl",
        bngl,
        extra_env={"BNG_NFSIM_GENERAL_ENERGY": "1"},
    )
    assert proc.returncode == 0, proc.stderr + proc.stdout
    headers, rows = _read_gdat(tmp_path / "barrier_mo.gdat")
    # Under {MatchOnce}, A(b~0,b~0) -> A(b~1,b~0)+P (rate 1.0) -> A(b~1,b~1)+P (rate 1.0):
    # P(t) = 100 * (2 - (2 + t)*exp(-t)), so P(0.5) = 100 * (2 - 2.5*exp(-0.5)) ~= 48.367335
    # (vs 78.693868 without {MatchOnce}).
    expected_p = 100.0 * (2.0 - 2.5 * math.exp(-0.5))
    assert rows[-1][headers.index("Ptot")] == pytest.approx(expected_p, rel=1e-4)


def test_parser_keyword_params_and_function_formal_args_and_quoted_hash(
    tmp_path: Path,
) -> None:
    """BUG-04b: `version` parameter, `f(seed)` formal arg, `end` parameter, and quoted '#' labels all parse cleanly."""
    bngl = """version("2.2.6")
begin model
begin parameters
  version 2.0
  types 3.0
  end 1.0 # trailing comment
end parameters
begin molecule types
  A()
end molecule types
begin seed species
  A() 100
end seed species
begin observables
  Molecules Atot A()
end observables
begin functions
  rate_fn(seed) = seed * types + end
end functions
begin reaction rules
  "rule #1": A() -> 0 0.1 * rate_fn(version)
end reaction rules
end model
simulate({method=>"ssa",t_end=>0.5,n_steps=>2,seed=>7})
"""
    model = cpp.parse_string(bngl)
    assert model.version == "2.2.6"
    assert model.get_parameter("version").value == pytest.approx(2.0)
    assert model.get_parameter("types").value == pytest.approx(3.0)
    assert model.get_parameter("end").value == pytest.approx(1.0)
    assert model.functions[0].args == ["seed"]

    # Deterministic ODE verifies exact arithmetic rate: 0.1 * (2*3 + 1) = 0.7
    net = cpp.generate_network(model)
    res = cpp.simulate_ode(model, net, t_end=1.0, n_steps=5)
    assert float(res["observables"]["Atot"][-1]) == pytest.approx(
        100.0 * math.exp(-0.7), rel=1e-4
    )

    # SSA simulate({seed=>7}) also executes cleanly without keyword mangling colliding with action option `seed`
    proc = _run_bng_cpp(tmp_path, "kw_ssa.bngl", bngl)
    assert proc.returncode == 0, proc.stderr + proc.stdout


def test_expression_user_sign_and_xml_named_bond_roundtrip(tmp_path: Path) -> None:
    """BUG-03 & BUG-05: user sign() agrees across ODE/.net/NFsim; XmlWriter named bonds/unbound dots execute in NFsim."""
    bngl_sign = """begin model
begin parameters
  k 0.05
end parameters
begin molecule types
  A()
end molecule types
begin seed species
  A() 100
end seed species
begin observables
  Molecules Atot A()
end observables
begin functions
  sign(x) = x + 10
  eff_rate() = k * sign(2)
end functions
begin reaction rules
  A() -> 0 eff_rate()
end reaction rules
end model
generate_network({overwrite=>1})
"""
    proc = _run_bng_cpp(tmp_path, "user_sign.bngl", bngl_sign)
    assert proc.returncode == 0, proc.stderr + proc.stdout
    net = cpp.generate_network(cpp.parse_string(bngl_sign))
    res_ode = cpp.simulate_ode(cpp.parse_string(bngl_sign), net, t_end=0.5, n_steps=5)
    # eff_rate() = 0.05 * (2 + 10) = 0.6 -> A(0.5) = 100 * exp(-0.3)
    assert float(res_ode["observables"]["Atot"][-1]) == pytest.approx(
        100.0 * math.exp(-0.3), rel=1e-4
    )

    # Reload .net and verify user sign(2) is preserved (not hijacked by builtin sign)
    proc_net = _run_bng_cpp(
        tmp_path,
        "user_sign_net.bngl",
        'readFile({file=>"user_sign.net"})\nsimulate({method=>"ode",t_end=>0.5,n_steps=>5})\n',
    )
    assert proc_net.returncode == 0, proc_net.stderr + proc_net.stdout
    h_net, r_net = _read_gdat(tmp_path / "user_sign_net.gdat")
    assert r_net[-1][h_net.index("Atot")] == pytest.approx(
        100.0 * math.exp(-0.3), rel=1e-4
    )

    # XmlWriter named bond !x, unbound dot A(b.), @EC:%x: scope, and _pi() execute cleanly
    bngl_xml = """begin model
begin parameters
  k 1.0
end parameters
begin compartments
  EC 3 1.0
end compartments
begin molecule types
  A(b,s~u~p)
  B(a)
end molecule types
begin seed species
  @EC:A(b!x,s~u).B(a!x) 500
end seed species
begin observables
  Molecules Afree @EC:A(b.)
end observables
begin functions
  f(x) = k * (_pi() / _pi())
end functions
begin reaction rules
  @EC:%x:A(b!x,s~u).B(a!x) -> @EC:A(b.,s~p) + @EC:B(a.) f(x)
end reaction rules
end model
"""
    m_xml = bionetgen.BioNetGenModel(cpp.parse_string(bngl_xml))
    xml_text = m_xml.to_xml()
    root = ET.fromstring(xml_text)
    ns = {"bng": "http://www.sbml.org/sbml/level3"}
    assert (
        len(
            root.findall(
                ".//bng:ListOfSpecies/bng:Species/bng:ListOfBonds/bng:Bond", ns
            )
        )
        == 1
    )
    assert "_pi()" not in xml_text
    sim_res = m_xml.simulate(method="nf", t_end=0.5, n_steps=5, seed=1)
    assert float(sim_res.observables["Afree"][-1]) > 100.0
    with pytest.MonkeyPatch.context() as mp:
        mp.setenv("BNG_NFSIM_FORCE_XML", "1")
        mp.setenv("BNG_NFSIM_ALLOW_XML_FALLBACK", "1")
        xml_sim_res = m_xml.simulate(method="nf", t_end=0.5, n_steps=5, seed=1)
    assert float(xml_sim_res.observables["Afree"][-1]) > 100.0


def test_refine_rule_preserves_absolute_flux_across_hybrid_expansion(
    tmp_path: Path,
) -> None:
    """BUG-06: RefineRule preserves BNG3AbsoluteFluxRules across bidirectional split and DeleteMolecules rebuilds."""
    bngl = """setOption("BNG3AbsoluteFluxRules", "R1")
begin model
begin parameters
  kf 2.0
  kr 1.0
end parameters
begin molecule types
  A(b,s~0~1)
  B(a)
  PopB() population
end molecule types
begin population maps
  B(a) -> PopB() 10
end population maps
begin seed species
  A(b,s~0) 10
  B(a) 10
end seed species
begin reaction rules
  R1: A(b,s~0) + B(a) <-> A(b!1,s~1).B(a!1) kf, kr TotalRate
end reaction rules
end model
generate_hybrid_model({overwrite=>1})
"""
    model = cpp.parse_string(bngl)
    assert model.options.get("BNG3AbsoluteFluxRules") == "R1"
    proc = _run_bng_cpp(tmp_path, "hyb_abs.bngl", bngl)
    assert proc.returncode == 0, proc.stderr + proc.stdout
    hpp_text = (tmp_path / "hyb_abs_hpp.bngl").read_text(encoding="utf-8")
    assert "BNG3AbsoluteFluxRules" in hpp_text
    hpp_model = cpp.parse_string(hpp_text)
    assert len(hpp_model.reaction_rules) >= 2
    assert "BNG3AbsoluteFluxRules" in cpp.io.write_bngl_string(hpp_model)
    hpp_net = cpp.generate_network(hpp_model)
    assert len(hpp_net.reaction_rules) >= 2


def test_bngl_writer_protocol_quoting_and_empty_args() -> None:
    """BnglWriter::writeProtocol emits valid empty-arg calls, quotes bare keyword strings, and blocks action injection."""
    bngl = """begin model
begin parameters
  k 1.0
end parameters
begin molecule types
  A()
  B()
end molecule types
begin seed species
  A() 10
end seed species
begin reaction rules
  A() -> B() k
end reaction rules
begin protocol
  saveConcentrations()
  simulate({method=>ode,t_end=>0.5,n_steps=>2})
end protocol
end model
"""
    model = cpp.parse_string(bngl)
    emitted = cpp.io.write_bngl_string(model)
    assert "saveConcentrations()" in emitted
    assert "saveConcentrations({})" not in emitted
    assert 'method=>"ode"' in emitted
    reparsed = cpp.parse_string(emitted)
    assert len(reparsed.protocol_actions) == 2

    # Untrusted protocol action argument containing newline must be rejected
    import json
    from bionetgen import bngir

    ir = json.loads(bngir.to_bngir(bionetgen.BioNetGenModel(model)))
    ir["protocol"]["actions"][1]["arguments"][
        "prefix"
    ] = 'p\nend protocol\nend model\nwriteFile({prefix=>"pwn"})\n'
    with pytest.raises((ValueError, RuntimeError), match="newline"):
        restored = bngir.from_bngir(json.dumps(ir), native=False)
        restored.to_bngl()


def test_net_writer_bidirectional_sat_derives_compound_reverse_rate(
    tmp_path: Path,
) -> None:
    """Sat(...) forward rate with compound reverse rate k1 + k2 must emit a derived rateLaw parameter instead of bare inline k1+k2."""
    bngl = """begin model
begin parameters
  V 1.0
  K 10.0
  k1 0.5
  k2 0.25
end parameters
begin molecule types
  A(s~0~1)
end molecule types
begin seed species
  A(s~0) 100
end seed species
begin observables
  Molecules A0 A(s~0)
end observables
begin reaction rules
  A(s~0) <-> A(s~1) Sat(V, K), k1 + k2
end reaction rules
end model
generate_network({overwrite=>1})
"""
    proc = _run_bng_cpp(tmp_path, "sat_rev.bngl", bngl)
    assert proc.returncode == 0, proc.stderr + proc.stdout
    net_text = (tmp_path / "sat_rev.net").read_text(encoding="utf-8")
    assert "rateLaw1" in net_text
    assert "2 2 1 rateLaw1" in net_text
    assert "k1+k2" not in net_text.split("begin reactions", 1)[1]

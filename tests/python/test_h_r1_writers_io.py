"""Round 1 adversarial fix regression tests for cpp/io writers and readers."""

from __future__ import annotations

import importlib.util
import math
import os
import re
import shutil
import subprocess
import sys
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
    tmp_path: Path, name: str, source: str, extra_env: dict[str, str] | None = None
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


def _libsbml_errors(xml_text: str) -> list[tuple[int, str]]:
    doc = libsbml.readSBMLFromString(xml_text)
    doc.checkConsistency()
    return [
        (doc.getError(i).getErrorId(), doc.getError(i).getShortMessage())
        for i in range(doc.getNumErrors())
        if doc.getError(i).getSeverity() >= libsbml.LIBSBML_SEV_ERROR
    ]


def test_r1_io_01_sbml_multi_obsref_preserves_extra_globals(tmp_path: Path):
    bngl = """begin model
begin parameters
  k 1.5
end parameters
begin molecule types
  A(s~0~1)
  B(a)
end molecule types
begin seed species
  A(s~1) 10
  B(a) 5
end seed species
begin observables
  Molecules Ap A(s~1)
end observables
begin functions
  f_rate(x) = k * x
end functions
begin reaction rules
  R1: A(s~1) + B(a) -> A(s~0) + B(a) f_rate(Ap)
end reaction rules
end model
"""
    model = cpp.parse_string(bngl)
    xml = cpp.viz.write_sbml_multi(model)
    assert _libsbml_errors(xml) == []

    root = ET.fromstring(xml)
    ns = {"m": "http://www.sbml.org/sbml/level3/version1/core"}
    fdefs = root.findall(".//m:functionDefinition", ns)
    assert len(fdefs) == 1
    bvars = [
        (bvar.text or "").strip()
        for bvar in fdefs[0].findall(
            ".//{http://www.w3.org/1998/Math/MathML}bvar/{http://www.w3.org/1998/Math/MathML}ci"
        )
    ]
    assert bvars == ["x", "k"]

    kl_cis = [
        (ci.text or "").strip()
        for ci in root.findall(
            ".//m:reaction/m:kineticLaw//{http://www.w3.org/1998/Math/MathML}ci", ns
        )
    ]
    assert "f_rate" in kl_cis
    assert "Ap" in kl_cis
    assert "k" in kl_cis


def test_r1_io_06_sbml_multi_disambiguates_observable_id_collisions():
    bngl = """begin model
begin parameters
  V 2.0
  k 0.5
end parameters
begin compartments
  C1 3 V
end compartments
begin molecule types
  A(b)
end molecule types
begin seed species
  @C1:A(b) 10
end seed species
begin observables
  Molecules C1 A(b)
  Molecules k A(b)
end observables
begin reaction rules
  R1: A(b)@C1 -> 0 k
end reaction rules
end model
"""
    model = cpp.parse_string(bngl)
    xml = cpp.viz.write_sbml_multi(model)
    assert _libsbml_errors(xml) == []

    root = ET.fromstring(xml)
    ns = {"c": "http://www.sbml.org/sbml/level3/version1/core"}
    param_ids = [
        p.attrib["id"] for p in root.findall(".//c:listOfParameters/c:parameter", ns)
    ]
    rule_vars = [
        r.attrib["variable"]
        for r in root.findall(".//c:listOfRules/c:assignmentRule", ns)
    ]
    assert len(param_ids) >= 1
    assert len(param_ids) == len(set(param_ids))
    assert "C1" not in param_ids
    assert set(rule_vars).issubset(set(param_ids))


def test_r1_io_02_compound_sat_mm_hill_export_executes(tmp_path: Path):
    bngl = """begin model
begin parameters
  k1 2.0
  k2 0.5
  k3 5.0
  k4 0.3
  k5 4.0
end parameters
begin molecule types
  A(b)
  B(c)
  C(d)
end molecule types
begin seed species
  A(b) 10
  B(c) 8
  C(d) 6
end seed species
begin observables
  Molecules Atot A(b)
  Molecules Btot B(c)
  Molecules Ctot C(d)
end observables
begin reaction rules
  R1: A(b) -> 0 k1*Sat(k2, k3)
  R2: B(c) -> 0 k1*MM(k4, k5)
  R3: C(d) -> 0 k1 + Hill(k2, k3, 2)
end reaction rules
end model
begin actions
  generate_network({overwrite=>1})
  writeCPYfile({prefix=>"comp_sat", suffix=>""})
  writeCPPfile({prefix=>"comp_sat", suffix=>""})
  writeMfile({prefix=>"comp_sat", suffix=>""})
  writeMexfile({prefix=>"comp_sat", suffix=>""})
end actions
"""
    proc = _run_cli(tmp_path, "comp_sat.bngl", bngl)
    assert proc.returncode == 0, proc.stderr

    for fname in (
        "comp_sat_pyode.py",
        "comp_sat_cvode.h",
        "comp_sat.m",
        "comp_sat_mex.c",
    ):
        text = (tmp_path / fname).read_text(encoding="utf-8")
        assert "Sat(" not in text, fname
        assert "MM(" not in text, fname
        assert "Hill(" not in text, fname

    py_path = tmp_path / "comp_sat_pyode.py"
    spec = importlib.util.spec_from_file_location("comp_sat_pyode_mod", str(py_path))
    assert spec is not None and spec.loader is not None
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)

    t_grid = np.linspace(0.0, 5.0, 51)
    _, _, obs_out = mod.simulate(t_grid)

    # Independent RK4 oracle for:
    #   dA/dt = -k1 * k2 * A / (k3 + A)
    #   dB/dt = -k1 * k4 * B / (k5 + B)
    #   dC/dt = -(k1 * C + k2 * C^2 / (k3^2 + C^2))
    def rk4(rhs, y0: float, t_end: float, n_sub: int = 2000) -> float:
        h = t_end / n_sub
        y = y0
        for _ in range(n_sub):
            k_a = rhs(y)
            k_b = rhs(y + 0.5 * h * k_a)
            k_c = rhs(y + 0.5 * h * k_b)
            k_d = rhs(y + h * k_c)
            y += (h / 6.0) * (k_a + 2.0 * k_b + 2.0 * k_c + k_d)
        return y

    expected_a = rk4(lambda a: -(2.0 * 0.5 * a / (5.0 + a)), 10.0, 5.0)
    expected_b = rk4(lambda b: -(2.0 * 0.3 * b / (4.0 + b)), 8.0, 5.0)
    expected_c = rk4(lambda c: -(2.0 * c + 0.5 * (c**2) / (5.0**2 + c**2)), 6.0, 5.0)

    assert float(obs_out[-1, 0]) == pytest.approx(expected_a, rel=1e-4, abs=1e-5)
    assert float(obs_out[-1, 1]) == pytest.approx(expected_b, rel=1e-4, abs=1e-5)
    assert float(obs_out[-1, 2]) == pytest.approx(expected_c, rel=1e-4, abs=1e-5)


def test_r1_io_03_bngl_writer_barrier_empty_sides_roundtrip():
    bngl = """begin model
begin parameters
  Eb 0.5
  phi 0.5
  Ea0 1.0
end parameters
begin molecule types
  A()
end molecule types
begin seed species
  A() 10
end seed species
begin barrier patterns
  B1: 0 -> A() Eb
  B2: A() -> 0 Eb
end barrier patterns
begin reaction rules
  R1: 0 -> A() Arrhenius(phi, Ea0)
  R2: A() -> 0 Arrhenius(phi, Ea0)
end reaction rules
end model
"""
    model = cpp.parse_string(bngl)
    emitted = cpp.io.write_bngl_string(model)
    assert "B1: 0 -> A()" in emitted
    assert "B2: A() -> 0" in emitted
    reparsed = cpp.parse_string(emitted)
    assert reparsed is not None


def test_r1_io_05_bngl_writer_preserves_species_compartment_prefix_with_molecule_at():
    bngl = """begin model
begin parameters
  k 0.5
end parameters
begin compartments
  EC 3 1.0
  PM 2 1.0 EC
end compartments
begin molecule types
  L(r)
  R(l)
end molecule types
begin seed species
  @PM:L(r!1)@EC.R(l!1)@EC 10
end seed species
begin observables
  Molecules Complex_PM @PM:L(r!1).R(l!1)
end observables
begin reaction rules
  @PM:L(r!1)@EC.R(l!1)@EC -> 0 k
end reaction rules
end model
"""
    model = cpp.parse_string(bngl)
    net = cpp.generate_network(model)
    orig_sim = cpp.simulate_ode(model, net, t_end=2.0, n_steps=4)

    emitted = cpp.io.write_bngl_string(model)
    assert "@PM:L(r!1)@EC.R(l!1)@EC 10" in emitted

    rt_model = cpp.parse_string(emitted)
    rt_net = cpp.generate_network(rt_model)
    rt_sim = cpp.simulate_ode(rt_model, rt_net, t_end=2.0, n_steps=4)
    np.testing.assert_allclose(
        rt_sim["observables"]["Complex_PM"],
        orig_sim["observables"]["Complex_PM"],
        rtol=1e-12,
        atol=1e-12,
    )


def test_r1_io_04_sbml_totalrate_roundtrip_matches_ode(tmp_path: Path):
    bngl = """begin model
begin parameters
  k 0.5
end parameters
begin molecule types
  A(b)
end molecule types
begin seed species
  A(b) 10
end seed species
begin observables
  Molecules Atot A(b)
end observables
begin reaction rules
  R1: A(b) -> 0 k TotalRate
end reaction rules
end model
"""
    model = cpp.parse_string(bngl)
    net = cpp.generate_network(model)
    orig = cpp.simulate_ode(model, net, t_end=2.0, n_steps=10)

    sbml_path = tmp_path / "tr.xml"
    cpp.io.write_sbml(model, net, str(sbml_path))
    assert _libsbml_errors(sbml_path.read_text(encoding="utf-8")) == []

    rt_bngl = (
        f'readFile({{file=>"{sbml_path.name}"}})\n'
        'simulate({method=>"ode", t_end=>2, n_steps=>10, prefix=>"tr_rt"})\n'
    )
    proc = _run_cli(tmp_path, "rt.bngl", rt_bngl)
    assert proc.returncode == 0, proc.stderr

    rt_gdat = _read_gdat(tmp_path / "tr_rt.gdat")
    np.testing.assert_allclose(
        rt_gdat["Atot"],
        orig["observables"]["Atot"],
        rtol=1e-6,
        atol=1e-7,
    )


def test_r1_io_07_mdl_ssc_preserve_fixed_species_and_reject_unsupported(tmp_path: Path):
    # 1. Fixed species constancy is preserved for mass-action parameter reactions
    fixed_bngl = """begin model
begin parameters
  k 0.5
end parameters
begin molecule types
  A()
  B()
  Sink()
end molecule types
begin seed species
  $A() 10
  B() 5
  $Sink() 0
end seed species
begin reaction rules
  R1: A() + B() -> B() + B() k
  R2: B() -> Sink() k
  R3: A() -> 0 k
end reaction rules
end model
begin actions
  generate_network({overwrite=>1})
  writeMDL({prefix=>"fixed_ok", suffix=>""})
  writeSSC({prefix=>"fixed_ok", suffix=>""})
end actions
"""
    proc_ok = _run_cli(tmp_path, "fixed_ok.bngl", fixed_bngl)
    assert proc_ok.returncode == 0, proc_ok.stderr
    mdl_text = (tmp_path / "fixed_ok.mdl").read_text(encoding="utf-8")
    ssc_text = (tmp_path / "fixed_ok.rxn").read_text(encoding="utf-8")
    assert "B__ -> B__ + B__ [5]" in mdl_text
    assert "B__ -> NULL [k]" in mdl_text
    assert "A__ -> NULL" not in mdl_text
    assert "B__ -> B__ + B__, 5;" in ssc_text
    assert "B__ -> 0, k;" in ssc_text
    assert "A__ -> 0" not in ssc_text

    # 2. TotalRate fails closed explicitly
    tr_bngl = """begin model
begin parameters
  k 0.5
end parameters
begin molecule types
  A()
end molecule types
begin seed species
  A() 10
end seed species
begin reaction rules
  R1: A() -> 0 k TotalRate
end reaction rules
end model
begin actions
  generate_network({overwrite=>1})
  __ACTION__
end actions
"""
    for action in ("writeMDL({})", "writeSSC({})"):
        proc_tr = _run_cli(
            tmp_path, f"tr_{action[:8]}.bngl", tr_bngl.replace("__ACTION__", action)
        )
        assert proc_tr.returncode != 0
        assert "TotalRate" in (proc_tr.stderr + proc_tr.stdout)

    # 3. Observable-dependent rate fails closed explicitly
    obs_bngl = """begin model
begin molecule types
  A()
  B()
end molecule types
begin seed species
  A() 10
  B() 5
end seed species
begin observables
  Molecules Atot A()
end observables
begin reaction rules
  R2: B() -> 0 0.1*Atot()
end reaction rules
end model
begin actions
  generate_network({overwrite=>1})
  __ACTION__
end actions
"""
    for action in ("writeMDL({})", "writeSSC({})"):
        proc_obs = _run_cli(
            tmp_path, f"obs_{action[:8]}.bngl", obs_bngl.replace("__ACTION__", action)
        )
        assert proc_obs.returncode != 0
        assert "observable" in (proc_obs.stderr + proc_obs.stdout).lower()


def test_r1_io_08_netwriter_preserves_tiny_positive_factors(tmp_path: Path):
    bngl_units = """setOption("NumberPerQuantityUnit", 6.022e23)
begin model
begin units
  substanceUnits = mole
  volumeUnits = L
  timeUnits = s
  unit k_u = L/(mole*s)
end units
begin parameters
  k 0.5 [k_u]
  V 2.0 [L]
end parameters
begin compartments
  EC 3 V [L]
end compartments
begin molecule types
  A(b)
  B(a)
end molecule types
begin seed species
  @EC:A(b) 10 [mole]
  @EC:B(a) 10 [mole]
end seed species
begin observables
  Molecules AB A(b!1).B(a!1)
end observables
begin reaction rules
  R1: A(b)@EC + B(a)@EC -> A(b!1)@EC.B(a!1)@EC k
end reaction rules
end model
begin actions
  generate_network({overwrite=>1})
  writeNetwork({prefix=>"units_rt", overwrite=>1})
  simulate({method=>"ode", t_end=>2, n_steps=>10, prefix=>"units_orig"})
end actions
"""
    proc = _run_cli(tmp_path, "units_orig.bngl", bngl_units)
    assert proc.returncode == 0, proc.stderr

    net_text = (tmp_path / "units_rt.net").read_text(encoding="utf-8")
    r1_line = next(line for line in net_text.splitlines() if "#R1" in line)
    assert re.search(r"(?:^|\s)0\*k(?:\s|$)", r1_line) is None
    assert "e-25*k" in r1_line

    proc_rt = _run_cli(
        tmp_path,
        "units_rtsim.bngl",
        'readFile({file=>"units_rt.net"})\nsimulate({method=>"ode", t_end=>2, n_steps=>10, prefix=>"units_rtsim"})\n',
    )
    assert proc_rt.returncode == 0, proc_rt.stderr
    orig_gdat = _read_gdat(tmp_path / "units_orig.gdat")
    rt_gdat = _read_gdat(tmp_path / "units_rtsim.gdat")
    np.testing.assert_allclose(rt_gdat["AB"], orig_gdat["AB"], rtol=1e-9, atol=1e-6)

    # Also verify large compartment V = 2e9 without begin units
    bngl_bigv = """begin model
begin parameters
  V 2e9
  k 0.5
end parameters
begin compartments
  EC 3 V
end compartments
begin molecule types
  A(b)
  B(a)
end molecule types
begin seed species
  @EC:A(b) 1e9
  @EC:B(a) 1e9
end seed species
begin observables
  Molecules AB A(b!1).B(a!1)
end observables
begin reaction rules
  R1: A(b)@EC + B(a)@EC -> A(b!1)@EC.B(a!1)@EC k
end reaction rules
end model
begin actions
  generate_network({overwrite=>1})
  writeNetwork({prefix=>"bigv_rt", overwrite=>1})
  simulate({method=>"ode", t_end=>2, n_steps=>10, prefix=>"bigv_orig"})
end actions
"""
    proc_bv = _run_cli(tmp_path, "bigv.bngl", bngl_bigv)
    assert proc_bv.returncode == 0, proc_bv.stderr
    bv_net = (tmp_path / "bigv_rt.net").read_text(encoding="utf-8")
    bv_r1 = next(line for line in bv_net.splitlines() if "#R1" in line)
    assert re.search(r"(?:^|\s)0\*k(?:\s|$)", bv_r1) is None
    assert "e-10*k" in bv_r1

    proc_bv_rt = _run_cli(
        tmp_path,
        "bigv_rtsim.bngl",
        'readFile({file=>"bigv_rt.net"})\nsimulate({method=>"ode", t_end=>2, n_steps=>10, prefix=>"bigv_rtsim"})\n',
    )
    assert proc_bv_rt.returncode == 0, proc_bv_rt.stderr
    bv_orig = _read_gdat(tmp_path / "bigv_orig.gdat")
    bv_rt = _read_gdat(tmp_path / "bigv_rtsim.gdat")
    np.testing.assert_allclose(bv_rt["AB"], bv_orig["AB"], rtol=1e-9, atol=1e-6)


def test_r1_io_09_sbml_reader_no_double_compartment_scaling_with_parameter_units(
    tmp_path: Path,
):
    bngl = """setOption("NumberPerQuantityUnit", 6.022e23)
begin model
begin units
  substanceUnits = mole
  volumeUnits = L
  timeUnits = s
  unit k_u = L/(mole*s)
end units
begin parameters
  k 0.5 [k_u]
  V 2.0 [L]
end parameters
begin compartments
  EC 3 V [L]
end compartments
begin molecule types
  A(b)
  B(a)
end molecule types
begin seed species
  @EC:A(b) 10 [mole]
  @EC:B(a) 10 [mole]
end seed species
begin observables
  Molecules AB A(b!1).B(a!1)
end observables
begin reaction rules
  R1: A(b)@EC + B(a)@EC -> A(b!1)@EC.B(a!1)@EC k
end reaction rules
end model
begin actions
  generate_network({overwrite=>1})
  writeSBML({prefix=>"u_sbml"})
  simulate({method=>"ode", t_end=>2, n_steps=>10, prefix=>"u_orig"})
end actions
"""
    proc = _run_cli(tmp_path, "u_orig.bngl", bngl)
    assert proc.returncode == 0, proc.stderr

    sbml_xml = (tmp_path / "u_sbml_sbml.xml").read_text(encoding="utf-8")
    rr = roadrunner.RoadRunner(sbml_xml)
    rr_res = rr.simulate(0.0, 2.0, 11, ["time", "AB"])

    proc_rt = _run_cli(
        tmp_path,
        "u_rt.bngl",
        'readFile({file=>"u_sbml_sbml.xml"})\nsimulate({method=>"ode", t_end=>2, n_steps=>10, prefix=>"u_rt"})\n',
    )
    assert proc_rt.returncode == 0, proc_rt.stderr

    orig_gdat = _read_gdat(tmp_path / "u_orig.gdat")
    rt_gdat = _read_gdat(tmp_path / "u_rt.gdat")
    np.testing.assert_allclose(rt_gdat["AB"], orig_gdat["AB"], rtol=1e-6, atol=1e-6)
    np.testing.assert_allclose(rt_gdat["AB"], rr_res[:, 1], rtol=1e-5, atol=1e-5)


def test_r1_io_10_sbml_writer_rejects_unsupported_level1(tmp_path: Path):
    bngl = """begin model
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
begin actions
  generate_network({overwrite=>1})
  writeSBML({level=>1})
end actions
"""
    proc = _run_cli(tmp_path, "lvl1.bngl", bngl)
    assert proc.returncode != 0
    assert "level 2 or 3" in (proc.stderr + proc.stdout).lower()

    model = cpp.parse_string(bngl.split("begin actions")[0])
    net = cpp.generate_network(model)
    with pytest.raises(ValueError, match="level 2 or 3"):
        cpp.io.write_sbml(model, net, str(tmp_path / "lvl1.xml"), level=1)


def test_r1_io_13_sbml_reader_strips_power_reactant_factors(tmp_path: Path):
    sbml_xml = """<?xml version="1.0" encoding="UTF-8"?>
<sbml xmlns="http://www.sbml.org/sbml/level3/version2/core" level="3" version="2">
  <model id="pow2" substanceUnits="item" timeUnits="second" volumeUnits="litre" extentUnits="item">
    <listOfCompartments>
      <compartment id="C" spatialDimensions="3" size="2.0" constant="true"/>
    </listOfCompartments>
    <listOfSpecies>
      <species id="A" compartment="C" initialConcentration="5.0" hasOnlySubstanceUnits="false" boundaryCondition="false" constant="false"/>
      <species id="B" compartment="C" initialConcentration="0.0" hasOnlySubstanceUnits="false" boundaryCondition="false" constant="false"/>
    </listOfSpecies>
    <listOfParameters>
      <parameter id="kf" value="0.2" constant="true"/>
    </listOfParameters>
    <listOfReactions>
      <reaction id="r1" reversible="false">
        <listOfReactants>
          <speciesReference species="A" stoichiometry="2" constant="true"/>
        </listOfReactants>
        <listOfProducts>
          <speciesReference species="B" stoichiometry="1" constant="true"/>
        </listOfProducts>
        <kineticLaw>
          <math xmlns="http://www.w3.org/1998/Math/MathML">
            <apply><times/><ci>C</ci><ci>kf</ci><apply><power/><ci>A</ci><cn>2</cn></apply></apply>
          </math>
        </kineticLaw>
      </reaction>
    </listOfReactions>
  </model>
</sbml>
"""
    xml_path = tmp_path / "pow2.xml"
    xml_path.write_text(sbml_xml, encoding="utf-8")

    parsed = cpp.io.read_sbml(str(xml_path))
    assert parsed["success"], parsed["error"]

    rr = roadrunner.RoadRunner(sbml_xml)
    rr_res = rr.simulate(0.0, 2.0, 11, ["time", "A", "B"])

    proc = _run_cli(
        tmp_path,
        "pow2_sim.bngl",
        'readFile({file=>"pow2.xml"})\nsimulate({method=>"ode", t_end=>2, n_steps=>10, prefix=>"pow2_sim"})\n',
    )
    assert proc.returncode == 0, proc.stderr

    # Load cdat to verify species trajectories match RoadRunner
    cdat_rows = np.loadtxt(
        [
            line
            for line in (tmp_path / "pow2_sim.cdat")
            .read_text(encoding="utf-8")
            .splitlines()
            if line.strip() and not line.startswith("#")
        ],
        ndmin=2,
    )
    np.testing.assert_allclose(cdat_rows[:, 1], rr_res[:, 1], rtol=1e-4, atol=1e-5)
    np.testing.assert_allclose(cdat_rows[:, 2], rr_res[:, 2], rtol=1e-4, atol=1e-5)


def test_r1_core_01_02_05_netwriter_arrhenius_prefactor_and_dynamic_energy(
    tmp_path: Path,
):
    # 1. Compound prefactor * Arrhenius with energy patterns
    pref_bngl = """begin model
begin parameters
  phi 0.5
  Ea0 1.0
  GfDimer -2.0
end parameters
begin molecule types
  A(b)
end molecule types
begin seed species
  A(b) 10
end seed species
begin observables
  Molecules Dimer A(b!1).A(b!1)
end observables
begin energy patterns
  A(b!1).A(b!1) GfDimer
end energy patterns
begin reaction rules
  R1: A(b) + A(b) -> A(b!1).A(b!1) 0.5*Arrhenius(phi, Ea0)
end reaction rules
end model
begin actions
  generate_network({overwrite=>1})
  writeNetwork({prefix=>"pref_arr", overwrite=>1})
  simulate({method=>"ode", t_end=>1.0, n_steps=>4, prefix=>"pref_arr"})
end actions
"""
    proc_pref = _run_cli(tmp_path, "pref_arr.bngl", pref_bngl)
    assert proc_pref.returncode == 0, proc_pref.stderr

    net_text = (tmp_path / "pref_arr.net").read_text(encoding="utf-8")
    assert "R1Rate_1" in net_text
    # Rate = 0.5 * exp(-(1.0 + 0.5 * (-2.0))) = 0.5 * exp(0) = 0.5
    assert "R1Rate_1 0.5" in net_text

    # Compare against equivalent elementary rate 0.5 (homodimer stat factor 0.5 -> 0.25*A^2)
    ref_bngl = """begin model
begin molecule types
  A(b)
end molecule types
begin seed species
  A(b) 10
end seed species
begin observables
  Molecules Dimer A(b!1).A(b!1)
end observables
begin reaction rules
  R1: A(b) + A(b) -> A(b!1).A(b!1) 0.5
end reaction rules
end model
begin actions
  generate_network({overwrite=>1})
  simulate({method=>"ode", t_end=>1.0, n_steps=>4, prefix=>"pref_ref"})
end actions
"""
    proc_ref = _run_cli(tmp_path, "pref_ref.bngl", ref_bngl)
    assert proc_ref.returncode == 0, proc_ref.stderr
    np.testing.assert_allclose(
        _read_gdat(tmp_path / "pref_arr.gdat")["Dimer"],
        _read_gdat(tmp_path / "pref_ref.gdat")["Dimer"],
        rtol=1e-9,
        atol=1e-10,
    )

    # 2. Dynamic time-dependent energy pattern in NetWriter + ODE + .net round-trip
    dyn_bngl = """begin model
begin parameters
  phi 0.5
  Ea0 1.0
end parameters
begin molecule types
  A(b)
  B(a)
end molecule types
begin seed species
  A(b) 10
  B(a) 10
end seed species
begin observables
  Molecules AB A(b!1).B(a!1)
end observables
begin energy patterns
  A(b!1).B(a!1) -2.0 + 0.0*time
end energy patterns
begin reaction rules
  R1: A(b) + B(a) <-> A(b!1).B(a!1) Arrhenius(phi, Ea0)
end reaction rules
end model
begin actions
  generate_network({overwrite=>1})
  writeNetwork({prefix=>"dyn_arr", overwrite=>1})
  simulate({method=>"ode", t_end=>1.0, n_steps=>4, prefix=>"dyn_arr"})
end actions
"""
    proc_dyn = _run_cli(tmp_path, "dyn_arr.bngl", dyn_bngl)
    assert proc_dyn.returncode == 0, proc_dyn.stderr
    dyn_net = (tmp_path / "dyn_arr.net").read_text(encoding="utf-8")
    assert "R1Rate_1()" in dyn_net
    assert "R1rRate_1()" in dyn_net

    proc_dyn_rt = _run_cli(
        tmp_path,
        "dyn_rt.bngl",
        'readFile({file=>"dyn_arr.net"})\nsimulate({method=>"ode", t_end=>1.0, n_steps=>4, prefix=>"dyn_rt"})\n',
    )
    assert proc_dyn_rt.returncode == 0, proc_dyn_rt.stderr

    # Must match static -2.0 energy pattern identically
    static_bngl = dyn_bngl.replace("-2.0 + 0.0*time", "-2.0").replace(
        "dyn_arr", "dyn_static"
    )
    proc_stat = _run_cli(tmp_path, "dyn_static.bngl", static_bngl)
    assert proc_stat.returncode == 0, proc_stat.stderr
    static_ab = _read_gdat(tmp_path / "dyn_static.gdat")["AB"]
    np.testing.assert_allclose(
        _read_gdat(tmp_path / "dyn_arr.gdat")["AB"], static_ab, rtol=1e-9, atol=1e-9
    )
    np.testing.assert_allclose(
        _read_gdat(tmp_path / "dyn_rt.gdat")["AB"], static_ab, rtol=1e-9, atol=1e-9
    )


def test_r1_nfcore_04_xml_writer_aliases_global_obs_in_local_composite_and_tfun_args():
    bngl_nested = """begin model
begin parameters
  k0 1.0
end parameters
begin molecule types
  A(b,s~u~p)
  B(a)
end molecule types
begin seed species
  A(b!1,s~u).B(a!1) 100
  B(a) 50
end seed species
begin observables
  Molecules B_in_comp A(b!1).B(a!1)
  Molecules B_tot B()
  Molecules A_p A(s~p)
end observables
begin functions
  g(x) = if(B_in_comp(x) > 0, 2.0, 0.5)
  h(x) = g(x) + 0.01 * B_tot()
end functions
begin reaction rules
  %x::A(s~u) -> %x::A(s~p) h(x)
end reaction rules
end model
"""
    model = cpp.parse_string(bngl_nested)
    xml = cpp.io.write_xml_string(model)
    root = ET.fromstring(xml)
    ns = {"x": "http://www.sbml.org/sbml/level3"}
    funcs = {
        fn.attrib["id"]: fn
        for fn in root.findall(".//x:ListOfFunctions/x:Function", ns)
    }
    assert "h" in funcs
    h_refs = {
        ref.attrib["name"]: ref.attrib["type"]
        for ref in funcs["h"].findall("./x:ListOfReferences/x:Reference", ns)
    }
    # B_tot must be aliased through a zero-arg GlobalFunction, not referenced directly as Observable
    assert "B_tot" not in h_refs
    alias_names = [
        name for name, typ in h_refs.items() if typ == "Function" and name != "g"
    ]
    assert len(alias_names) == 1
    alias_id = alias_names[0]
    assert alias_id in funcs
    assert (
        funcs[alias_id].findtext("x:Expression", namespaces=ns) or ""
    ).strip() == "B_tot"
    assert alias_id in (funcs["h"].findtext("x:Expression", namespaces=ns) or "")

    # Also verify XmlWriter preserves scoped observable args in tfun ctrName
    bngl_tfun = """begin model
begin molecule types
  A(b,s~u~p)
  B(a)
end molecule types
begin seed species
  A(b!1,s~u).B(a!1) 100
end seed species
begin observables
  Molecules B_obs A(b!1).B(a!1)
end observables
begin functions
  f_loc(x) = tfun([0, 1, 2], [0.5, 5, 10], B_obs(x))
end functions
begin reaction rules
  %x::A(s~u) -> %x::A(s~p) f_loc(x)
end reaction rules
end model
"""
    tfun_xml = cpp.io.write_xml_string(cpp.parse_string(bngl_tfun))
    tfun_root = ET.fromstring(tfun_xml)
    f_loc = next(
        fn
        for fn in tfun_root.findall(".//x:ListOfFunctions/x:Function", ns)
        if fn.attrib.get("id") == "f_loc"
    )
    assert f_loc.attrib.get("ctrName") == "B_obs(x)"

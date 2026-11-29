"""Round 2 adversarial fix regression tests for cpp/io writers and readers."""

from __future__ import annotations

import math
import os
import shutil
import subprocess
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
    extra_args: list[str] | None = None,
) -> subprocess.CompletedProcess[str]:
    bng_cpp = _require_bng_cpp()
    bngl = tmp_path / name
    bngl.write_text(source, encoding="utf-8")
    env = dict(os.environ, OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1")
    if extra_env:
        env.update(extra_env)
    cmd = [str(bng_cpp)]
    if extra_args:
        cmd.extend(extra_args)
    cmd.append(bngl.as_posix())
    return subprocess.run(
        cmd,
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


def _simulate_roadrunner(
    xml_text: str, t_end: float, n_steps: int, selections: list[str] | None = None
) -> dict[str, np.ndarray]:
    rr = roadrunner.RoadRunner(xml_text)
    if selections:
        rr.timeCourseSelections = ["time", *selections]
    res = rr.simulate(0.0, t_end, n_steps + 1)
    colnames = list(res.colnames)
    return {
        name: np.asarray(res[:, idx], dtype=float) for idx, name in enumerate(colnames)
    }


def test_r2_io_01_compound_sat_mm_hill_net_and_sbml(tmp_path: Path):
    """R2-IO-01: Compound/scaled implicit Sat/MM/Hill match across ODE, .net round-trip, SBML, and SBML-Multi."""
    sat_bngl = """begin model
begin parameters
  k1 2.0
  K1 5.0
  kbase 0.05
  kscale 0.5
end parameters
begin molecule types
  X()
  P()
end molecule types
begin seed species
  X() 15
  P() 0
end seed species
begin observables
  Molecules Xo X()
  Molecules Po P()
end observables
begin reaction rules
  X() -> P() kscale*Sat(k1, K1) + kbase
end reaction rules
end model
generate_network({overwrite=>1})
writeNetwork({prefix=>"sat_net", overwrite=>1})
writeSBML({prefix=>"sat_sbml", suffix=>""})
writeSBMLMulti({prefix=>"sat_multi", suffix=>""})
simulate({method=>"ode", t_end=>2.0, n_steps=>10, prefix=>"sat_ode"})
"""
    proc = _run_cli(tmp_path, "sat_model.bngl", sat_bngl)
    assert proc.returncode == 0, proc.stderr
    ode_gdat = _read_gdat(tmp_path / "sat_ode.gdat")

    rt_proc = _run_cli(
        tmp_path,
        "sat_rt.bngl",
        'readFile({file=>"sat_net.net"})\nsimulate({method=>"ode", t_end=>2.0, n_steps=>10, prefix=>"sat_rt"})\n',
    )
    assert rt_proc.returncode == 0, rt_proc.stderr
    rt_gdat = _read_gdat(tmp_path / "sat_rt.gdat")
    np.testing.assert_allclose(rt_gdat["Xo"], ode_gdat["Xo"], rtol=1e-7, atol=1e-9)
    np.testing.assert_allclose(rt_gdat["Po"], ode_gdat["Po"], rtol=1e-7, atol=1e-9)

    sbml_xml = (tmp_path / "sat_sbml.xml").read_text(encoding="utf-8")
    assert _libsbml_errors(sbml_xml) == []
    rr_res = _simulate_roadrunner(sbml_xml, 2.0, 10, ["Xo", "Po"])
    np.testing.assert_allclose(rr_res["Xo"], ode_gdat["Xo"], rtol=1e-5, atol=1e-7)
    np.testing.assert_allclose(rr_res["Po"], ode_gdat["Po"], rtol=1e-5, atol=1e-7)

    multi_xml = (tmp_path / "sat_multi.xml").read_text(encoding="utf-8")
    assert _libsbml_errors(multi_xml) == []
    multi_rt = bionetgen.from_sbml((tmp_path / "sat_multi.xml").as_posix()).simulate(
        method="ode", t_end=2.0, n_steps=10
    )
    np.testing.assert_allclose(
        multi_rt.observables["Xo"], ode_gdat["Xo"], rtol=1e-6, atol=1e-8
    )

    mm_hill_bngl = """begin model
begin parameters
  kcat 2.0
  Km 5.0
  Vmax 1.5
  Kh 4.0
  nh 2.0
  k0 0.05
end parameters
begin molecule types
  S()
  E()
  P()
  H()
  Q()
end molecule types
begin seed species
  S() 12
  E() 4
  P() 0
  H() 10
  Q() 0
end seed species
begin observables
  Molecules So S()
  Molecules Ho H()
end observables
begin reaction rules
  S() + E() -> P() + E() 0.5*MM(kcat, Km) + k0
  H() -> Q() 0.5*Hill(Vmax, Kh, nh) + k0
end reaction rules
end model
generate_network({overwrite=>1})
writeNetwork({prefix=>"mm_hill_net", overwrite=>1})
writeSBML({prefix=>"mm_hill_sbml", suffix=>""})
writeSBMLMulti({prefix=>"mm_hill_multi", suffix=>""})
simulate({method=>"ode", t_end=>2.0, n_steps=>10, prefix=>"mm_hill_ode"})
"""
    proc2 = _run_cli(tmp_path, "mm_hill.bngl", mm_hill_bngl)
    assert proc2.returncode == 0, proc2.stderr
    ode2 = _read_gdat(tmp_path / "mm_hill_ode.gdat")

    rt_proc2 = _run_cli(
        tmp_path,
        "mm_hill_rt.bngl",
        'readFile({file=>"mm_hill_net.net"})\nsimulate({method=>"ode", t_end=>2.0, n_steps=>10, prefix=>"mm_hill_rt"})\n',
    )
    assert rt_proc2.returncode == 0, rt_proc2.stderr
    rt2 = _read_gdat(tmp_path / "mm_hill_rt.gdat")
    np.testing.assert_allclose(rt2["So"], ode2["So"], rtol=1e-7, atol=1e-9)
    np.testing.assert_allclose(rt2["Ho"], ode2["Ho"], rtol=1e-7, atol=1e-9)

    sbml2 = (tmp_path / "mm_hill_sbml.xml").read_text(encoding="utf-8")
    assert _libsbml_errors(sbml2) == []
    rr2 = _simulate_roadrunner(sbml2, 2.0, 10, ["So", "Ho"])
    np.testing.assert_allclose(rr2["So"], ode2["So"], rtol=1e-5, atol=1e-7)
    np.testing.assert_allclose(rr2["Ho"], ode2["Ho"], rtol=1e-5, atol=1e-7)

    multi2 = (tmp_path / "mm_hill_multi.xml").read_text(encoding="utf-8")
    assert _libsbml_errors(multi2) == []
    multi2_rt = bionetgen.from_sbml(
        (tmp_path / "mm_hill_multi.xml").as_posix()
    ).simulate(method="ode", t_end=2.0, n_steps=10)
    np.testing.assert_allclose(
        multi2_rt.observables["So"], ode2["So"], rtol=1e-6, atol=1e-8
    )
    np.testing.assert_allclose(
        multi2_rt.observables["Ho"], ode2["Ho"], rtol=1e-6, atol=1e-8
    )


def test_r2_io_02_sbml_unitless_roundtrip_ode(tmp_path: Path):
    """R2-IO-02: writeSBML() -> readFile(.xml) -> simulate(ode) succeeds for unitless compartmentless and 3D/2D models."""
    for level in (2, 3):
        comp_less = f"""begin model
begin parameters
  k1 0.01
  k2 0.1
end parameters
begin molecule types
  A(b)
end molecule types
begin seed species
  A(b) 30
end seed species
begin observables
  Molecules A_mono A(b)
  Molecules A_dim A(b!1).A(b!1)
end observables
begin reaction rules
  A(b) + A(b) <-> A(b!1).A(b!1) k1, k2
end reaction rules
end model
generate_network({{overwrite=>1}})
writeSBML({{level=>{level}, prefix=>"cl_l{level}", suffix=>""}})
simulate({{method=>"ode", t_end=>2.0, n_steps=>10, prefix=>"cl_l{level}_ode"}})
"""
        p1 = _run_cli(tmp_path, f"cl_l{level}.bngl", comp_less)
        assert p1.returncode == 0, p1.stderr
        rt1 = _run_cli(
            tmp_path,
            f"cl_l{level}_rt.bngl",
            f'readFile({{file=>"cl_l{level}.xml"}})\nsimulate({{method=>"ode", t_end=>2.0, n_steps=>10, prefix=>"cl_l{level}_rt"}})\n',
        )
        assert rt1.returncode == 0, rt1.stderr
        orig_g = _read_gdat(tmp_path / f"cl_l{level}_ode.gdat")
        rt_g = _read_gdat(tmp_path / f"cl_l{level}_rt.gdat")
        np.testing.assert_allclose(
            rt_g["A_mono"], orig_g["A_mono"], rtol=1e-7, atol=1e-9
        )
        np.testing.assert_allclose(rt_g["A_dim"], orig_g["A_dim"], rtol=1e-7, atol=1e-9)

        comp_3d2d = f"""begin model
begin parameters
  kf 0.2
  kr 0.1
  Vec 2.5
  Vpm 0.5
end parameters
begin compartments
  EC 3 Vec
  PM 2 Vpm EC
end compartments
begin molecule types
  L(r)
  R(l)
end molecule types
begin seed species
  L(r)@EC 20
  R(l)@PM 10
end seed species
begin observables
  Molecules LR L(r!1)@EC.R(l!1)@PM
end observables
begin reaction rules
  L(r)@EC + R(l)@PM <-> L(r!1)@EC.R(l!1)@PM kf, kr
end reaction rules
end model
generate_network({{overwrite=>1}})
writeSBML({{level=>{level}, prefix=>"c32_l{level}", suffix=>""}})
simulate({{method=>"ode", t_end=>2.0, n_steps=>10, prefix=>"c32_l{level}_ode"}})
"""
        p2 = _run_cli(tmp_path, f"c32_l{level}.bngl", comp_3d2d)
        assert p2.returncode == 0, p2.stderr
        rt2 = _run_cli(
            tmp_path,
            f"c32_l{level}_rt.bngl",
            f'readFile({{file=>"c32_l{level}.xml"}})\nsimulate({{method=>"ode", t_end=>2.0, n_steps=>10, prefix=>"c32_l{level}_rt"}})\n',
        )
        assert rt2.returncode == 0, rt2.stderr
        orig_g2 = _read_gdat(tmp_path / f"c32_l{level}_ode.gdat")
        rt_g2 = _read_gdat(tmp_path / f"c32_l{level}_rt.gdat")
        np.testing.assert_allclose(rt_g2["LR"], orig_g2["LR"], rtol=1e-7, atol=1e-9)


def test_r2_io_03_sbml_multi_preserves_distinct_compartment_seeds(tmp_path: Path):
    """R2-IO-03: SbmlMultiWriter keeps @EC:A(b) and @CP:A(b) as separate species."""
    bngl = """begin model
begin parameters
  k 0.2
  Vec 2.0
  Vcp 1.0
end parameters
begin compartments
  EC 3 Vec
  CP 3 Vcp EC
end compartments
begin molecule types
  A(b)
end molecule types
begin seed species
  @EC:A(b) 10
  @CP:A(b) 20
end seed species
begin observables
  Molecules A_ec @EC:A(b)
  Molecules A_cp @CP:A(b)
end observables
begin reaction rules
  A(b)@EC -> 0 k
end reaction rules
end model
"""
    model = cpp.parse_string(bngl)
    net = cpp.generate_network(model)
    orig = cpp.simulate_ode(model, net, t_end=2.0, n_steps=10)

    xml_str = cpp.viz.write_sbml_multi(model)
    assert _libsbml_errors(xml_str) == []

    xml_path = tmp_path / "multi_seeds.xml"
    xml_path.write_text(xml_str, encoding="utf-8")
    rt = bionetgen.from_sbml(xml_path.as_posix()).simulate(
        method="ode", t_end=2.0, n_steps=10
    )
    np.testing.assert_allclose(
        rt.observables["A_ec"], orig["observables"]["A_ec"], rtol=1e-6, atol=1e-8
    )
    np.testing.assert_allclose(
        rt.observables["A_cp"], orig["observables"]["A_cp"], rtol=1e-6, atol=1e-8
    )


def test_r2_io_04_sbml_multi_uncompartmented_observables_in_compartmental_model(
    tmp_path: Path,
):
    """R2-IO-04: Uncompartmented observables in compartmental models sum across declared compartments."""
    bngl = """begin model
begin parameters
  kf 0.05
  Vec 2.5
  Vpm 0.5
end parameters
begin compartments
  EC 3 Vec
  PM 2 Vpm EC
end compartments
begin molecule types
  A(b)
  B(a)
  C(s~u~p)
end molecule types
begin seed species
  @EC:A(b) 20
  @EC:B(a) 15
  @PM:C(s~u) 10
end seed species
begin observables
  Molecules AB A(b!1).B(a!1)
  Molecules Cp C(s~p)
end observables
begin reaction rules
  A(b)@EC + B(a)@EC -> A(b!1)@EC.B(a!1)@EC kf
  C(s~u)@PM -> C(s~p)@PM 0.2
end reaction rules
end model
"""
    model = cpp.parse_string(bngl)
    net = cpp.generate_network(model)
    orig = cpp.simulate_ode(model, net, t_end=2.0, n_steps=10)

    xml_str = cpp.viz.write_sbml_multi(model)
    assert _libsbml_errors(xml_str) == []
    root = ET.fromstring(xml_str)
    ns = {"sbml": "http://www.sbml.org/sbml/level3/version1/core"}
    comp_ids = {c.attrib["id"] for c in root.findall(".//sbml:compartment", ns)}
    assert "default" not in comp_ids

    xml_path = tmp_path / "multi_obs.xml"
    xml_path.write_text(xml_str, encoding="utf-8")
    rt = bionetgen.from_sbml(xml_path.as_posix()).simulate(
        method="ode", t_end=2.0, n_steps=10
    )
    np.testing.assert_allclose(
        rt.observables["AB"], orig["observables"]["AB"], rtol=1e-6, atol=1e-8
    )
    np.testing.assert_allclose(
        rt.observables["Cp"], orig["observables"]["Cp"], rtol=1e-6, atol=1e-8
    )


def test_r2_io_05_sbml_multi_rejects_quantifier_observables():
    """R2-IO-05: SbmlMultiWriter fails closed on quantifier observable patterns instead of emitting 0."""
    bngl = """begin model
begin parameters
  k 0.1
end parameters
begin molecule types
  A(b)
end molecule types
begin seed species
  A(b) 10
  A(b!1).A(b!1) 5
end seed species
begin observables
  Species A_bound A(b!+)>0
  Molecules A_eq A()==1
end observables
begin reaction rules
  A(b) -> 0 k
end reaction rules
end model
"""
    model = cpp.parse_string(bngl)
    with pytest.raises(Exception, match="quantifier"):
        cpp.viz.write_sbml_multi(model)


def test_r2_io_06_bngl_writer_full_precision(tmp_path: Path):
    """R2-IO-06: BnglWriter::formatNumber preserves full double precision when evaluate_expressions=>1."""
    bngl = """begin model
begin parameters
  k 1.234567890123456
  k2 2 * k
  tiny 1.234567890123456e-12
  v_exact 1.234567890123456
end parameters
begin compartments
  C 3 v_exact
end compartments
begin molecule types
  A()
end molecule types
begin seed species
  @C:A() 10
end seed species
begin reaction rules
  @C:A() -> 0 k2
end reaction rules
end model
writeModel({evaluate_expressions=>1, prefix=>"eval_out"})
"""
    proc = _run_cli(tmp_path, "prec.bngl", bngl)
    assert proc.returncode == 0, proc.stderr
    out_text = (tmp_path / "eval_out.bngl").read_text(encoding="utf-8")
    reparsed = cpp.parse_string(out_text)
    assert math.isclose(
        reparsed.get_parameter("k").value, 1.234567890123456, rel_tol=1e-15, abs_tol=0.0
    )
    assert math.isclose(
        reparsed.get_parameter("k2").value,
        2.0 * 1.234567890123456,
        rel_tol=1e-15,
        abs_tol=0.0,
    )
    assert math.isclose(
        reparsed.get_parameter("tiny").value,
        1.234567890123456e-12,
        rel_tol=1e-15,
        abs_tol=0.0,
    )


def test_r2_io_07_sbml_standalone_4arg_hill_and_3arg_mm(tmp_path: Path):
    """R2-IO-07: SbmlWriter and SbmlMultiWriter support standalone 4-arg Hill and 3-arg MM."""
    bngl = """begin model
begin parameters
  Vmax 3.0
  Kh 6.0
  nh 2.0
  kcat 2.5
  Km 4.0
end parameters
begin molecule types
  A()
  B()
end molecule types
begin seed species
  A() 20
  B() 15
end seed species
begin observables
  Molecules At A()
  Molecules Bt B()
end observables
begin reaction rules
  A() -> 0 Hill(Vmax, Kh, nh, At)
  B() -> 0 MM(kcat, Km, Bt)
end reaction rules
end model
"""
    model = cpp.parse_string(bngl)
    net = cpp.generate_network(model)
    orig = cpp.simulate_ode(model, net, t_end=2.0, n_steps=10)

    sbml_path = tmp_path / "standalone_hill_mm.xml"
    cpp.io.write_sbml(model, net, sbml_path.as_posix())
    sbml_xml = sbml_path.read_text(encoding="utf-8")
    assert _libsbml_errors(sbml_xml) == []
    rr_res = _simulate_roadrunner(sbml_xml, 2.0, 10, ["At", "Bt"])
    np.testing.assert_allclose(
        rr_res["At"], orig["observables"]["At"], rtol=1e-5, atol=1e-7
    )
    np.testing.assert_allclose(
        rr_res["Bt"], orig["observables"]["Bt"], rtol=1e-5, atol=1e-7
    )

    multi_xml = cpp.viz.write_sbml_multi(model)
    assert _libsbml_errors(multi_xml) == []
    multi_path = tmp_path / "standalone_hill_mm_multi.xml"
    multi_path.write_text(multi_xml, encoding="utf-8")
    multi_rt = bionetgen.from_sbml(multi_path.as_posix()).simulate(
        method="ode", t_end=2.0, n_steps=10
    )
    np.testing.assert_allclose(
        multi_rt.observables["At"], orig["observables"]["At"], rtol=1e-6, atol=1e-8
    )
    np.testing.assert_allclose(
        multi_rt.observables["Bt"], orig["observables"]["Bt"], rtol=1e-6, atol=1e-8
    )


def test_r2_core_01_hybrid_barrier_ode_parity(tmp_path: Path):
    """R2-CORE-01: Hybrid population-mapped Arrhenius + BarrierPattern matches atomistic ODE."""
    atom_bngl = """begin model
begin parameters
  k 1
  e_val -2
  b_val 1.2
  phi 0.3
  Ea0 1.5
end parameters
begin molecule types
  A(x)
  B(y)
end molecule types
begin seed species
  A(x) 500
  B(y) 500
end seed species
begin observables
  Molecules AB A(x!1).B(y!1)
  Molecules Afree A(x)
end observables
begin energy patterns
  A(x!1).B(y!1) e_val
end energy patterns
begin barrier patterns
  bind_bar: A(x) + B(y) -> A(x!1).B(y!1) b_val
end barrier patterns
begin reaction rules
  R1: A(x) + B(y) <-> A(x!1).B(y!1) Arrhenius(phi, Ea0)
end reaction rules
end model
generate_network({overwrite=>1})
simulate({method=>"ode", t_end=>0.2, n_steps=>4, prefix=>"atom_ode"})
"""
    hyb_bngl = """begin model
begin parameters
  k 1
  e_val -2
  b_val 1.2
  phi 0.3
  Ea0 1.5
end parameters
begin molecule types
  A(x)
  B(y)
  pop_A population
end molecule types
begin seed species
  A(x) 500
  B(y) 500
end seed species
begin observables
  Molecules AB A(x!1).B(y!1)
  Molecules Afree A(x)
end observables
begin energy patterns
  A(x!1).B(y!1) e_val
end energy patterns
begin barrier patterns
  bind_bar: A(x) + B(y) -> A(x!1).B(y!1) b_val
end barrier patterns
begin population maps
  A(x) -> pop_A() k
end population maps
begin reaction rules
  R1: A(x) + B(y) <-> A(x!1).B(y!1) Arrhenius(phi, Ea0)
end reaction rules
end model
generate_hybrid_model({overwrite=>1, execute=>0, prefix=>"hyb"})
"""
    env = {"BNG_NFSIM_GENERAL_ENERGY": "1"}
    p_atom = _run_cli(tmp_path, "atom.bngl", atom_bngl, extra_env=env)
    assert p_atom.returncode == 0, p_atom.stderr
    p_hyb = _run_cli(tmp_path, "hyb_gen.bngl", hyb_bngl, extra_env=env)
    assert p_hyb.returncode == 0, p_hyb.stderr

    hyb_hpp = tmp_path / "hyb_hpp.bngl"
    assert hyb_hpp.is_file()
    hyb_text = (
        hyb_hpp.read_text(encoding="utf-8")
        + '\ngenerate_network({overwrite=>1})\nsimulate({method=>"ode", t_end=>0.2, n_steps=>4, prefix=>"hyb_ode"})\n'
    )
    p_hyb_run = _run_cli(tmp_path, "hyb_run.bngl", hyb_text, extra_env=env)
    assert p_hyb_run.returncode == 0, p_hyb_run.stderr

    atom_g = _read_gdat(tmp_path / "atom_ode.gdat")
    hyb_g = _read_gdat(tmp_path / "hyb_ode.gdat")
    np.testing.assert_allclose(hyb_g["AB"], atom_g["AB"], rtol=1e-6, atol=1e-6)
    np.testing.assert_allclose(hyb_g["Afree"], atom_g["Afree"], rtol=1e-6, atol=1e-6)


def test_r2_core_04_arrhenius_in_func_and_two_rate(tmp_path: Path):
    """R2-CORE-04: Function-wrapped Arrhenius and 2-rate Arrhenius lower phi and dG accurately."""
    func_bngl = """begin model
begin parameters
  phi 0.3
  Ea0 2.0
  G -1.5
end parameters
begin molecule types
  A(b)
  B(a)
end molecule types
begin seed species
  A(b) 100
  B(a) 100
end seed species
begin energy patterns
  A(b!1).B(a!1) G
end energy patterns
begin functions
  f_arr() = Arrhenius(phi, Ea0)
end functions
begin observables
  Molecules AB A(b!1).B(a!1)
end observables
begin reaction rules
  R1: A(b) + B(a) <-> A(b!1).B(a!1) f_arr()
end reaction rules
end model
generate_network({overwrite=>1})
writeNetwork({prefix=>"func_arr", overwrite=>1})
simulate({method=>"ode", t_end=>1.0, n_steps=>4, prefix=>"func_arr"})
"""
    p_fn = _run_cli(tmp_path, "func_arr.bngl", func_bngl)
    assert p_fn.returncode == 0, p_fn.stderr
    fn_net = (tmp_path / "func_arr.net").read_text(encoding="utf-8")
    assert "R1Rate_1" in fn_net
    assert "R1rRate_1" in fn_net
    ref_fn_bngl = func_bngl.replace(
        "R1: A(b) + B(a) <-> A(b!1).B(a!1) f_arr()",
        "R1: A(b) + B(a) <-> A(b!1).B(a!1) Arrhenius(phi, Ea0)",
    ).replace("func_arr", "ref_arr")
    p_ref = _run_cli(tmp_path, "ref_arr.bngl", ref_fn_bngl)
    assert p_ref.returncode == 0, p_ref.stderr
    np.testing.assert_allclose(
        _read_gdat(tmp_path / "func_arr.gdat")["AB"],
        _read_gdat(tmp_path / "ref_arr.gdat")["AB"],
        rtol=1e-9,
        atol=1e-9,
    )

    two_rate_bngl = """begin model
begin parameters
  phi 0.3
  Ea0 2.0
  G -1.5
  pref 2.5
end parameters
begin molecule types
  A(b)
  B(a)
end molecule types
begin seed species
  A(b) 100
  B(a) 100
end seed species
begin energy patterns
  A(b!1).B(a!1) G
end energy patterns
begin observables
  Molecules AB A(b!1).B(a!1)
end observables
begin reaction rules
  R1: A(b) + B(a) <-> A(b!1).B(a!1) pref*Arrhenius(phi, Ea0), pref*Arrhenius(1-phi, Ea0)
end reaction rules
end model
generate_network({overwrite=>1})
writeNetwork({prefix=>"two_arr", overwrite=>1})
simulate({method=>"ode", t_end=>1.0, n_steps=>4, prefix=>"two_arr"})
"""
    p_two = _run_cli(tmp_path, "two_arr.bngl", two_rate_bngl)
    assert p_two.returncode == 0, p_two.stderr
    two_net = (tmp_path / "two_arr.net").read_text(encoding="utf-8")
    # Forward: 2.5 * exp(-(2.0 + 0.3 * (-1.5))) = 2.5 * exp(-1.55)
    # Reverse: 2.5 * exp(-(2.0 + 0.7 * 1.5)) = 2.5 * exp(-3.05)
    expected_kr = 2.5 * math.exp(-(2.0 + 0.7 * 1.5))
    kr_line = next(l for l in two_net.splitlines() if "R1rRate_1" in l)
    kr_val = float(kr_line.split()[2])
    assert math.isclose(kr_val, expected_kr, rel_tol=1e-12)


def test_r2_nfcore_05_xml_writer_emits_count_unique(tmp_path: Path):
    """R2-NFCORE-05: XmlWriter emits countUnique='1' on Observable when CountUnique is enabled."""
    bngl = """begin model
setOption("MoleculesObservables", "CountUnique")
setOption("SpeciesObservables", "CountUnique")
begin molecule types
  A(b,s~u~p)
  B(a)
end molecule types
begin seed species
  A(b!1,s~u).A(b!1,s~p) 40
  B(a) 10
end seed species
begin observables
  Molecules Mol_cu A(b!1).A(b!1), B(a)
  Species Sp_cu A(s~p)>1, A(s~u)>0
end observables
begin reaction rules
  A(s~u) -> A(s~u) 0.0
end reaction rules
end model
"""
    model = cpp.parse_string(bngl)
    xml = cpp.io.write_xml_string(model)
    root = ET.fromstring(xml)
    ns = {"x": "http://www.sbml.org/sbml/level3"}
    obs_by_name = {
        el.attrib["name"]: el
        for el in root.findall(".//x:ListOfObservables/x:Observable", ns)
    }
    assert obs_by_name["Mol_cu"].attrib.get("countUnique") == "1"
    assert obs_by_name["Sp_cu"].attrib.get("countUnique") == "1"

    xml_nf = (
        bngl
        + 'simulate({method=>"nfcore", t_end=>0.1, n_steps=>1, seed=>1, prefix=>"cu_xml"})\n'
    )
    proc = _run_cli(
        tmp_path,
        "cu_xml.bngl",
        xml_nf,
        extra_env={"BNG_NFSIM_FORCE_XML": "1", "BNG_NFSIM_ALLOW_XML_FALLBACK": "1"},
    )
    assert proc.returncode == 0, proc.stderr
    gdat = _read_gdat(tmp_path / "cu_xml.gdat")
    assert gdat["Mol_cu"][-1] == pytest.approx(50.0)
    assert gdat["Sp_cu"][-1] == pytest.approx(0.0)


def test_r2_sec_01_tfun_reader_redacts_tokens(tmp_path: Path):
    """R2-SEC-01: TfunReader redacts non-numeric/unexpected tokens from parse error messages."""
    secret = tmp_path / "secret.tfun"
    secret.write_text("SECRET_R2_LEAK_TOKEN 42\n", encoding="utf-8")
    trailing = tmp_path / "trailing.tfun"
    trailing.write_text("0.0 1.0 EXTRA_SECRET_TOKEN\n", encoding="utf-8")

    for tag, tfun_path in [("tok", secret), ("trail", trailing)]:
        bngl = f"""begin model
begin molecule types
  A()
end molecule types
begin seed species
  A() 10
end seed species
begin functions
  f() = tfun("{tfun_path.as_posix()}", time)
end functions
begin reaction rules
  A() -> 0 f()
end reaction rules
end model
generate_network({{overwrite=>1}})
writeSBML()
"""
        proc = _run_cli(tmp_path, f"leak_{tag}.bngl", bngl)
        assert proc.returncode != 0
        assert "SECRET_R2_LEAK_TOKEN" not in proc.stderr
        assert "EXTRA_SECRET_TOKEN" not in proc.stderr

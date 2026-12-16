"""Regression tests for second-pass audit findings (PR 1: Import, Export & Checkpoints).

Covers: D7, D9, D13, D15, I1, I2, I3, I4, I7, I8, I9, I10.
"""

from __future__ import annotations

import math
import subprocess
import zipfile
from pathlib import Path

import numpy as np
import pytest

import bionetgen
from bionetgen.atomizer.modern.archive import extract_sbml_from_archive
from bionetgen.model import _cpp


def _bng3_bin() -> Path:
    root = Path(__file__).resolve().parents[2]
    for candidate in (
        root / "build" / "cpp" / "bng_cpp",
        root / "build" / "cpp" / "bng_cpp.exe",
        root / "build" / "cpp" / "Release" / "bng_cpp.exe",
        root / "build" / "bng_cpp",
    ):
        if candidate.is_file():
            return candidate
    raise AssertionError(f"bng_cpp CLI binary not found near {root / 'build'}")


def _run_cli(bngl_path: Path, cwd: Path) -> subprocess.CompletedProcess[str]:
    return subprocess.run(
        [str(_bng3_bin()), str(bngl_path)],
        cwd=str(cwd),
        capture_output=True,
        text=True,
        check=False,
    )


def _read_table_last(path: Path) -> dict[str, float]:
    lines = [ln.strip() for ln in path.read_text().splitlines() if ln.strip()]
    headers = lines[0].lstrip("#").split()
    vals = [float(x) for x in lines[-1].split()]
    return dict(zip(headers, vals))


def _read_table_first(path: Path) -> dict[str, float]:
    lines = [ln.strip() for ln in path.read_text().splitlines() if ln.strip()]
    headers = lines[0].lstrip("#").split()
    vals = [float(x) for x in lines[1].split()]
    return dict(zip(headers, vals))


# ---------------------------------------------------------------------------
# D7: Native SBML setVolume override rejected rather than silently disagreeing
# ---------------------------------------------------------------------------


def test_d7_sbml_setvolume_rejected_instead_of_corrupting_extent(tmp_path: Path):
    sbml = tmp_path / "source.xml"
    sbml.write_text("""<?xml version="1.0" encoding="UTF-8"?>
<sbml xmlns="http://www.sbml.org/sbml/level3/version2/core" level="3" version="2">
  <model id="m">
    <listOfCompartments>
      <compartment id="V" spatialDimensions="3" size="2" constant="true"/>
    </listOfCompartments>
    <listOfSpecies>
      <species id="A" compartment="V" initialAmount="0" hasOnlySubstanceUnits="true" boundaryCondition="false" constant="false"/>
    </listOfSpecies>
    <listOfReactions>
      <reaction id="R1" reversible="false">
        <listOfProducts><speciesReference species="A" stoichiometry="1" constant="true"/></listOfProducts>
        <kineticLaw><math xmlns="http://www.w3.org/1998/Math/MathML"><cn>1</cn></math></kineticLaw>
      </reaction>
    </listOfReactions>
  </model>
</sbml>
""")
    bngl = tmp_path / "run.bngl"
    bngl.write_text(
        f'readFile({{file=>"{sbml.as_posix()}"}})\n'
        'setVolume("V", 10)\n'
        'simulate({method=>"ode", t_end=>1, n_steps=>10})\n'
    )
    proc = _run_cli(bngl, tmp_path)
    assert proc.returncode != 0
    assert "setVolume" in (proc.stderr + proc.stdout)


# ---------------------------------------------------------------------------
# D9: SBML display names must not collapse species or reroute reactions
# ---------------------------------------------------------------------------


def test_d9_sbml_display_names_do_not_collapse_species(tmp_path: Path):
    sbml = tmp_path / "collide.xml"
    sbml.write_text("""<?xml version="1.0" encoding="UTF-8"?>
<sbml xmlns="http://www.sbml.org/sbml/level3/version2/core" level="3" version="2">
  <model id="m">
    <listOfCompartments>
      <compartment id="V" spatialDimensions="3" size="1" constant="true"/>
    </listOfCompartments>
    <listOfSpecies>
      <species id="X" name="X" compartment="V" initialAmount="0" hasOnlySubstanceUnits="true" boundaryCondition="false" constant="false"/>
      <species id="A" name="A_C" compartment="V" initialAmount="0" hasOnlySubstanceUnits="true" boundaryCondition="false" constant="false"/>
      <species id="B" name="A" compartment="V" initialAmount="0" hasOnlySubstanceUnits="true" boundaryCondition="false" constant="false"/>
      <species id="C" name="A" compartment="V" initialAmount="100" hasOnlySubstanceUnits="true" boundaryCondition="false" constant="false"/>
      <species id="D" name="D" compartment="V" initialAmount="0" hasOnlySubstanceUnits="true" boundaryCondition="false" constant="false"/>
    </listOfSpecies>
    <listOfReactions>
      <reaction id="R1" reversible="false">
        <listOfReactants><speciesReference species="C" stoichiometry="1" constant="true"/></listOfReactants>
        <listOfProducts><speciesReference species="X" stoichiometry="1" constant="true"/></listOfProducts>
        <kineticLaw><math xmlns="http://www.w3.org/1998/Math/MathML"><ci>C</ci></math></kineticLaw>
      </reaction>
    </listOfReactions>
  </model>
</sbml>
""")
    bngl = tmp_path / "run.bngl"
    bngl.write_text(
        f'readFile({{file=>"{sbml.as_posix()}"}})\n'
        'simulate({method=>"ode", t_end=>1, n_steps=>10, rtol=>1e-9, atol=>1e-12})\n'
    )
    proc = _run_cli(bngl, tmp_path)
    assert proc.returncode == 0, proc.stderr
    last = _read_table_last(tmp_path / "run.cdat")
    # All 5 species preserved; X (col 1) reaches 100*(1 - exp(-1)) = 63.212056
    assert len(last) == 6  # time + 5 species
    assert math.isclose(
        list(last.values())[1], 100.0 * (1.0 - math.exp(-1.0)), rel_tol=1e-4
    )


# ---------------------------------------------------------------------------
# D13: SBML initialConcentration resolves compartment-local units
# ---------------------------------------------------------------------------


def test_d13_sbml_initial_concentration_uses_compartment_local_units(tmp_path: Path):
    sbml = tmp_path / "conc.xml"
    sbml.write_text("""<?xml version="1.0" encoding="UTF-8"?>
<sbml xmlns="http://www.sbml.org/sbml/level3/version2/core" level="3" version="2">
  <model id="m" substanceUnits="item" extentUnits="item" timeUnits="second">
    <listOfCompartments>
      <compartment id="V" spatialDimensions="3" size="2" units="litre" constant="true"/>
    </listOfCompartments>
    <listOfSpecies>
      <species id="A" compartment="V" initialConcentration="2" hasOnlySubstanceUnits="false" boundaryCondition="false" constant="false"/>
      <species id="X" compartment="V" initialAmount="0" hasOnlySubstanceUnits="true" boundaryCondition="false" constant="false"/>
    </listOfSpecies>
    <listOfParameters>
      <parameter id="k" value="1" constant="true"/>
    </listOfParameters>
    <listOfReactions>
      <reaction id="R1" reversible="false">
        <listOfReactants><speciesReference species="A" stoichiometry="1" constant="true"/></listOfReactants>
        <listOfProducts><speciesReference species="X" stoichiometry="1" constant="true"/></listOfProducts>
        <kineticLaw>
          <math xmlns="http://www.w3.org/1998/Math/MathML">
            <apply><times/><ci>V</ci><ci>A</ci><ci>k</ci></apply>
          </math>
        </kineticLaw>
      </reaction>
    </listOfReactions>
  </model>
</sbml>
""")
    bngl = tmp_path / "run.bngl"
    bngl.write_text(
        f'readFile({{file=>"{sbml.as_posix()}"}})\n'
        'simulate({method=>"ode", t_end=>1, n_steps=>10, rtol=>1e-9, atol=>1e-12})\n'
    )
    proc = _run_cli(bngl, tmp_path)
    assert proc.returncode == 0, proc.stderr
    first = _read_table_first(tmp_path / "run.cdat")
    last = _read_table_last(tmp_path / "run.cdat")
    # A(0) = conc * V = 2 * 2 = 4; X(1) = 4 * (1 - exp(-1)) = 2.528482
    assert math.isclose(list(first.values())[1], 4.0, rel_tol=1e-6)
    assert math.isclose(
        list(last.values())[2], 4.0 * (1.0 - math.exp(-1.0)), rel_tol=1e-4
    )


# ---------------------------------------------------------------------------
# D15: Compound arithmetic preserves SBML extent conversion (Avogadro)
# ---------------------------------------------------------------------------


@pytest.mark.parametrize(
    "math_xml,mult",
    [
        ("<ci>a</ci>", 1.0),
        ("<apply><times/><ci>a</ci><cn>1</cn></apply>", 1.0),
        ("<apply><divide/><ci>a</ci><cn>1</cn></apply>", 1.0),
        ("<apply><plus/><ci>a</ci><ci>a</ci></apply>", 2.0),
    ],
)
def test_d15_sbml_extent_unit_conversion_preserved_through_arithmetic(
    tmp_path: Path, math_xml: str, mult: float
):
    na = 6.02214076e23
    sbml = tmp_path / "avogadro.xml"
    sbml.write_text(f"""<?xml version="1.0" encoding="UTF-8"?>
<sbml xmlns="http://www.sbml.org/sbml/level3/version2/core" level="3" version="2">
  <model id="m" substanceUnits="mole" extentUnits="mole" timeUnits="second" volumeUnits="litre">
    <listOfUnitDefinitions>
      <unitDefinition id="mol_per_s">
        <listOfUnits>
          <unit kind="mole" exponent="1" scale="0" multiplier="1"/>
          <unit kind="second" exponent="-1" scale="0" multiplier="1"/>
        </listOfUnits>
      </unitDefinition>
    </listOfUnitDefinitions>
    <listOfCompartments>
      <compartment id="V" spatialDimensions="3" size="1" constant="true"/>
    </listOfCompartments>
    <listOfSpecies>
      <species id="X" compartment="V" initialAmount="0" hasOnlySubstanceUnits="true" boundaryCondition="false" constant="false"/>
    </listOfSpecies>
    <listOfParameters>
      <parameter id="a" value="1" units="mol_per_s" constant="true"/>
    </listOfParameters>
    <listOfReactions>
      <reaction id="R1" reversible="false">
        <listOfProducts><speciesReference species="X" stoichiometry="1" constant="true"/></listOfProducts>
        <kineticLaw>
          <math xmlns="http://www.w3.org/1998/Math/MathML">{math_xml}</math>
        </kineticLaw>
      </reaction>
    </listOfReactions>
  </model>
</sbml>
""")
    bngl = tmp_path / "run.bngl"
    bngl.write_text(
        'setOption("units", "permissive")\n'
        f'setOption("NumberPerQuantityUnit", {na})\n'
        f'readFile({{file=>"{sbml.as_posix()}"}})\n'
        'simulate({method=>"ode", t_end=>1, n_steps=>10, rtol=>1e-9, atol=>1e-12})\n'
    )
    proc = _run_cli(bngl, tmp_path)
    assert proc.returncode == 0, proc.stderr
    last = _read_table_last(tmp_path / "run.cdat")
    assert math.isclose(list(last.values())[1], mult * na, rel_tol=1e-4)


# ---------------------------------------------------------------------------
# I1: NET-to-BNGL export does not double-apply symmetry or volume factors
# ---------------------------------------------------------------------------


def test_i1_net_to_bngl_preserves_homodimer_rate(tmp_path: Path):
    src = tmp_path / "dimer.bngl"
    src.write_text("""
begin model
begin parameters
  k 1
end parameters
begin molecule types
  A()
  B()
end molecule types
begin seed species
  A() 10
end seed species
begin observables
  Molecules nA A()
end observables
begin reaction rules
  A() + A() -> B() k
end reaction rules
end model
generate_network({overwrite=>1})
simulate({method=>"ode", t_end=>1, n_steps=>10, rtol=>1e-9, atol=>1e-12})
""")
    proc1 = _run_cli(src, tmp_path)
    assert proc1.returncode == 0, proc1.stderr
    ref_a = _read_table_last(tmp_path / "dimer.gdat")["nA"]

    export = tmp_path / "export.bngl"
    export.write_text(
        f'readFile({{file=>"{(tmp_path / "dimer.net").as_posix()}"}})\n'
        'writeBNGL({suffix=>"reloaded"})\n'
    )
    proc2 = _run_cli(export, tmp_path)
    assert proc2.returncode == 0, proc2.stderr

    reloaded = tmp_path / "export_reloaded.bngl"
    reloaded.write_text(
        reloaded.read_text()
        + "\ngenerate_network({overwrite=>1})\n"
        + 'simulate({method=>"ode", t_end=>1, n_steps=>10, rtol=>1e-9, atol=>1e-12})\n'
    )
    proc3 = _run_cli(reloaded, tmp_path)
    assert proc3.returncode == 0, proc3.stderr
    got_a = _read_table_last(tmp_path / "export_reloaded.gdat")["nA"]
    assert math.isclose(got_a, ref_a, rel_tol=1e-4)


# ---------------------------------------------------------------------------
# I2: NET-to-BNGL preserves positive integer indexed observable weights
# ---------------------------------------------------------------------------


def test_i2_net_to_bngl_preserves_indexed_observable_weights(tmp_path: Path):
    net = tmp_path / "weighted.net"
    net.write_text("""
begin parameters
  1 k 1
end parameters
begin species
  1 A() 10
  2 B() 5
end species
begin reactions
  1 1 2 k
end reactions
begin groups
  1 G 1,2*2
end groups
""")
    export = tmp_path / "exp.bngl"
    export.write_text(
        f'readFile({{file=>"{net.as_posix()}"}})\n' 'writeBNGL({suffix=>"out"})\n'
    )
    proc1 = _run_cli(export, tmp_path)
    assert proc1.returncode == 0, proc1.stderr

    reloaded = tmp_path / "exp_out.bngl"
    reloaded.write_text(
        reloaded.read_text()
        + "\ngenerate_network({overwrite=>1})\n"
        + 'simulate({method=>"ode", t_end=>1, n_steps=>10, rtol=>1e-9, atol=>1e-12})\n'
    )
    proc2 = _run_cli(reloaded, tmp_path)
    assert proc2.returncode == 0, proc2.stderr
    first = _read_table_first(tmp_path / "exp_out.gdat")
    last = _read_table_last(tmp_path / "exp_out.gdat")
    # G(0) = 1*10 + 2*5 = 20; G(1) = 10*exp(-1) + 2*(5 + 10*(1 - exp(-1))) = 30 - 10*exp(-1) = 26.321206
    assert math.isclose(first["G"], 20.0, rel_tol=1e-6)
    assert math.isclose(last["G"], 30.0 - 10.0 * math.exp(-1.0), rel_tol=1e-4)


# ---------------------------------------------------------------------------
# I3: writeBNGL({evaluate_expressions=>1}) preserves inherited seed units
# ---------------------------------------------------------------------------


def test_i3_evaluate_expressions_preserves_inherited_seed_units(tmp_path: Path):
    src = tmp_path / "units.bngl"
    src.write_text("""
setOption("units", "strict")
setOption("NumberPerQuantityUnit", 6.02214076e23)
begin model
begin parameters
  A0 1 [uM]
  V 2 [fL]
end parameters
begin compartments
  cell 3 V [fL]
end compartments
begin molecule types
  A()
end molecule types
begin seed species
  @cell:A() A0
end seed species
begin observables
  Molecules nA A()
end observables
begin reaction rules
end reaction rules
end model
writeBNGL({evaluate_expressions=>1, suffix=>"eval"})
""")
    proc1 = _run_cli(src, tmp_path)
    assert proc1.returncode == 0, proc1.stderr

    reloaded = tmp_path / "units_eval.bngl"
    reloaded.write_text(
        reloaded.read_text()
        + "\ngenerate_network({overwrite=>1})\n"
        + 'simulate({method=>"ode", t_end=>1, n_steps=>2})\n'
    )
    proc2 = _run_cli(reloaded, tmp_path)
    assert proc2.returncode == 0, proc2.stderr
    first = _read_table_first(tmp_path / "units_eval.gdat")
    # 1 uM * 2 fL * 6.02214076e23 = 1204.428152 molecules
    assert math.isclose(first["nA"], 1204.428152, rel_tol=1e-4)


# ---------------------------------------------------------------------------
# I4: NET reload agrees with in-memory setVolume and zero-order NET rescales
# ---------------------------------------------------------------------------


def test_i4_net_setvolume_write_reload_and_zero_order(tmp_path: Path):
    # Part A: bimolecular NET + setVolume(2 -> 4) + writeNetwork + reload
    src = tmp_path / "bimol.bngl"
    src.write_text("""
begin model
begin parameters
  k 1
end parameters
begin compartments
  V 3 2
end compartments
begin molecule types
  A()
  B()
end molecule types
begin seed species
  @V:A() 10
end seed species
begin observables
  Molecules nA A()
end observables
begin reaction rules
  @V:A() + @V:A() -> @V:B() k
end reaction rules
end model
generate_network({overwrite=>1})
""")
    assert _run_cli(src, tmp_path).returncode == 0

    override = tmp_path / "override.bngl"
    override.write_text(
        f'readFile({{file=>"{(tmp_path / "bimol.net").as_posix()}"}})\n'
        'setVolume("V", 4)\n'
        'writeNetwork({suffix=>"v4"})\n'
        'simulate({method=>"ode", t_end=>1, n_steps=>10, rtol=>1e-9, atol=>1e-12})\n'
    )
    proc_mem = _run_cli(override, tmp_path)
    assert proc_mem.returncode == 0, proc_mem.stderr
    in_mem_a = _read_table_last(tmp_path / "override.gdat")["nA"]

    reload_v4 = tmp_path / "reload_v4.bngl"
    reload_v4.write_text(
        f'readFile({{file=>"{(tmp_path / "override_v4.net").as_posix()}"}})\n'
        'simulate({method=>"ode", t_end=>1, n_steps=>10, rtol=>1e-9, atol=>1e-12})\n'
    )
    proc_rel = _run_cli(reload_v4, tmp_path)
    assert proc_rel.returncode == 0, proc_rel.stderr
    reloaded_a = _read_table_last(tmp_path / "reload_v4.gdat")["nA"]
    assert math.isclose(in_mem_a, reloaded_a, rel_tol=1e-4)

    # Part B: zero-order NET source rescales from 2 to 4 under setVolume(2 -> 4)
    src0 = tmp_path / "zero.bngl"
    src0.write_text("""
begin model
begin parameters
  k 1
end parameters
begin compartments
  V 3 2
end compartments
begin molecule types
  A()
end molecule types
begin seed species
  @V:A() 0
end seed species
begin observables
  Molecules nA A()
end observables
begin reaction rules
  0 -> @V:A() k
end reaction rules
end model
generate_network({overwrite=>1})
""")
    assert _run_cli(src0, tmp_path).returncode == 0
    ov0 = tmp_path / "ov0.bngl"
    ov0.write_text(
        f'readFile({{file=>"{(tmp_path / "zero.net").as_posix()}"}})\n'
        'setVolume("V", 4)\n'
        'simulate({method=>"ode", t_end=>1, n_steps=>10, rtol=>1e-9, atol=>1e-12})\n'
    )
    proc0 = _run_cli(ov0, tmp_path)
    assert proc0.returncode == 0, proc0.stderr
    assert math.isclose(
        _read_table_last(tmp_path / "ov0.gdat")["nA"], 4.0, rel_tol=1e-4
    )


# ---------------------------------------------------------------------------
# I7: Compatibility runner resolves tfun against source dir & filters stale GDAT
# ---------------------------------------------------------------------------


def test_i7_compat_runner_resolves_tfun_from_source_and_ignores_stale_gdat(
    tmp_path: Path,
):
    src_dir = tmp_path / "src"
    out_dir = tmp_path / "out"
    src_dir.mkdir()
    out_dir.mkdir()
    # Distinct constant tables: source=2, output=9
    (src_dir / "tbl.dat").write_text("0 2\n10 2\n")
    (out_dir / "tbl.dat").write_text("0 9\n10 9\n")

    model_file = src_dir / "m.bngl"
    model_file.write_text("""
begin model
begin molecule types
  A()
end molecule types
begin seed species
  A() 0
end seed species
begin observables
  Molecules nA A()
end observables
begin functions
  r() = tfun("tbl.dat", time)
end functions
begin reaction rules
  0 -> A() r()
end reaction rules
end model
generate_network({overwrite=>1})
simulate({method=>"ode", t_end=>1, n_steps=>10})
""")
    res = bionetgen.run(str(model_file), out=str(out_dir), suppress=True)
    assert "m" in res.gdats
    assert math.isclose(float(res.gdats["m"]["nA"][-1]), 2.0, rel_tol=1e-3)

    # Second run that only generates a network must NOT re-report preexisting m.gdat
    gen_only = src_dir / "genonly.bngl"
    gen_only.write_text("""
begin model
begin molecule types
  A()
end molecule types
begin seed species
  A() 1
end seed species
begin reaction rules
end reaction rules
end model
generate_network({overwrite=>1})
""")
    res2 = bionetgen.run(str(gen_only), out=str(out_dir), suppress=True)
    assert "m" not in res2.gdats


# ---------------------------------------------------------------------------
# I8: OMEX archive manifest resolution independent of ZIP entry order
# ---------------------------------------------------------------------------


def test_i8_omex_manifest_order_independent_and_rejects_missing_master(tmp_path: Path):
    sbml_main = b'<sbml xmlns="http://www.sbml.org/sbml/level3/version2/core" level="3" version="2"><model id="main"/></sbml>'
    sbml_sub = b'<sbml xmlns="http://www.sbml.org/sbml/level3/version2/core" level="3" version="2"><model id="sub"/></sbml>'
    root_manifest = b"""<?xml version="1.0" encoding="utf-8"?>
<omexManifest xmlns="http://identifiers.org/combine.specifications/omex-manifest">
  <content location="main.xml" format="http://identifiers.org/combine.specifications/sbml" master="true"/>
</omexManifest>"""
    sub_manifest = b"""<?xml version="1.0" encoding="utf-8"?>
<omexManifest xmlns="http://identifiers.org/combine.specifications/omex-manifest">
  <content location="sub.xml" format="http://identifiers.org/combine.specifications/sbml" master="true"/>
</omexManifest>"""

    # Put nested manifest FIRST in ZIP order
    omex1 = tmp_path / "reordered.omex"
    with zipfile.ZipFile(omex1, "w") as zf:
        zf.writestr("old/manifest.xml", sub_manifest)
        zf.writestr("old/sub.xml", sbml_sub)
        zf.writestr("manifest.xml", root_manifest)
        zf.writestr("main.xml", sbml_main)

    extracted = extract_sbml_from_archive(omex1)
    assert extracted.member == "main.xml"

    # Missing declared root master must raise ValueError, not silently fall back
    omex2 = tmp_path / "missing_master.omex"
    with zipfile.ZipFile(omex2, "w") as zf:
        zf.writestr("manifest.xml", root_manifest)
        zf.writestr("old/sub.xml", sbml_sub)

    with pytest.raises(ValueError, match="missing master"):
        extract_sbml_from_archive(omex2)


# ---------------------------------------------------------------------------
# I9: Default live writeBNGL() must not reload molecule counts as moles
# ---------------------------------------------------------------------------


def test_i9_live_writebngl_preserves_item_units_under_mole_default(tmp_path: Path):
    src = tmp_path / "live_mole.bngl"
    src.write_text("""
setOption("units", "permissive")
setOption("NumberPerQuantityUnit", 6.02214076e23)
begin model
begin units
  substanceUnits mole
  volumeUnits litre
  timeUnits second
end units
begin parameters
  A0 1 [uM]
  V 2 [fL]
  k 1 [item/s]
end parameters
begin compartments
  cell 3 V [fL]
end compartments
begin molecule types
  A()
end molecule types
begin seed species
  @cell:A() A0
end seed species
begin observables
  Molecules nA A()
end observables
begin reaction rules
  0 -> @cell:A() k
end reaction rules
end model
generate_network({overwrite=>1})
simulate({method=>"ode", t_end=>1, n_steps=>10})
writeBNGL({suffix=>"ckpt"})
""")
    proc1 = _run_cli(src, tmp_path)
    assert proc1.returncode == 0, proc1.stderr
    expected_nA = _read_table_last(tmp_path / "live_mole.gdat")["nA"]

    ckpt = tmp_path / "live_mole_ckpt.bngl"
    ckpt.write_text(
        ckpt.read_text()
        + "\ngenerate_network({overwrite=>1})\n"
        + 'simulate({method=>"ode", t_end=>0.001, n_steps=>1})\n'
    )
    proc2 = _run_cli(ckpt, tmp_path)
    assert proc2.returncode == 0, proc2.stderr
    reloaded_nA = _read_table_first(tmp_path / "live_mole_ckpt.gdat")["nA"]
    assert math.isclose(reloaded_nA, expected_nA, rel_tol=1e-4)


# ---------------------------------------------------------------------------
# I10: NET-to-BNGL export preserves delay and NonConsuming semantics
# ---------------------------------------------------------------------------


def test_i10_net_to_bngl_preserves_delay(tmp_path: Path):
    src = tmp_path / "delayed.bngl"
    src.write_text("""
begin model
begin parameters
  k 1
end parameters
begin molecule types
  A()
  B()
end molecule types
begin seed species
  A() 10
end seed species
begin observables
  Molecules nB B()
end observables
begin reaction rules
  A() -> B() k delay=2
end reaction rules
end model
generate_network({overwrite=>1})
""")
    assert _run_cli(src, tmp_path).returncode == 0

    exp = tmp_path / "exp.bngl"
    exp.write_text(
        f'readFile({{file=>"{(tmp_path / "delayed.net").as_posix()}"}})\n'
        'writeBNGL({suffix=>"out"})\n'
    )
    proc1 = _run_cli(exp, tmp_path)
    assert proc1.returncode == 0, proc1.stderr

    reloaded = tmp_path / "exp_out.bngl"
    assert "delay=2" in reloaded.read_text()
    reloaded.write_text(
        reloaded.read_text()
        + "\ngenerate_network({overwrite=>1})\n"
        + 'simulate({method=>"ode", t_end=>1, n_steps=>10})\n'
    )
    proc2 = _run_cli(reloaded, tmp_path)
    assert proc2.returncode == 0, proc2.stderr
    assert math.isclose(
        _read_table_last(tmp_path / "exp_out.gdat")["nB"], 0.0, abs_tol=1e-9
    )

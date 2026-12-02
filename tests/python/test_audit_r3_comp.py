"""Round 3 adversarial audit regression tests for cpp/compile/ and cpp/actions/ (COMP-NEW-1..11)."""

from __future__ import annotations

import os
import shutil
import subprocess
from pathlib import Path

import pytest
from _extdep import require_extension

require_extension()
import bionetgen._bionetgen_cpp as cpp


def _find_bng_cpp() -> Path:
    configured = os.environ.get("BNG_CPP")
    if configured:
        path = Path(configured)
        if path.is_file():
            return path
    repo_root = Path(__file__).resolve().parents[2]
    for rel in (
        "build/cpp/bng_cpp.exe",
        "build/cpp/bng_cpp",
        "build/bng_cpp.exe",
        "build/bng_cpp",
    ):
        candidate = repo_root / rel
        if candidate.is_file():
            return candidate
    for name in ("bng_cpp.exe", "bng_cpp"):
        found = shutil.which(name)
        if found is not None:
            return Path(found)
    raise AssertionError("bng_cpp CLI binary not found")


def _run_bng_cpp(bngl: Path, outdir: Path) -> subprocess.CompletedProcess[str]:
    return subprocess.run(
        [str(_find_bng_cpp()), str(bngl), "--outdir", str(outdir)],
        cwd=str(outdir),
        capture_output=True,
        text=True,
        check=False,
    )


def _read_table(path: Path) -> tuple[list[str], list[list[float]]]:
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


# ---------------------------------------------------------------------------
# COMP-NEW-1: CompiledRule bidirectional reverse product-only completeness
# ---------------------------------------------------------------------------


def test_comp_new_01_bidirectional_reverse_wildcard_bond_marked_incomplete(
    tmp_path: Path,
) -> None:
    """COMP-NEW-1: A(b) <-> A(b!?) reverse direction marks transformations_complete=False and fails closed."""
    model_src = """begin model
begin parameters
  kf 0.0
  kr 10.0
end parameters
begin molecule types
  A(b)
  B(a)
end molecule types
begin seed species
  A(b!1).B(a!1) 100
end seed species
begin observables
  Molecules FreeA A(b)
  Molecules BoundA A(b!+)
end observables
begin reaction rules
  A(b) <-> A(b!?) kf, kr
end reaction rules
end model
"""
    model = cpp.parse_string(model_src)
    snap = cpp._compiled_snapshot(model)
    rule = snap["rules"][0]
    assert rule["forward"]["transformations_complete"] is True
    assert rule["reverse"]["transformations_complete"] is False

    for engine in ("nfnext", "nfcore"):
        bngl = tmp_path / f"comp_new_01_{engine}.bngl"
        bngl.write_text(
            model_src
            + f'simulate({{method=>"nf", engine=>"{engine}", t_end=>5, n_steps=>1, seed=>1}})\n',
            encoding="utf-8",
        )
        proc = _run_bng_cpp(bngl, tmp_path)
        assert (
            proc.returncode != 0
        ), f"{engine} should fail closed on incomplete reverse rule"
        assert "incomplete" in (proc.stderr + proc.stdout).lower()


# ---------------------------------------------------------------------------
# COMP-NEW-2: parameter_scan(method=>"protocol") restores non-scanned parameters
# ---------------------------------------------------------------------------


def test_comp_new_02_parameter_scan_protocol_isolates_setparameter(
    tmp_path: Path,
) -> None:
    """COMP-NEW-2: parameter_scan(method=>'protocol') restores non-scanned parameters between points."""
    base_bngl = """begin model
begin parameters
  k1 1.0
  k2 0.0
end parameters
begin molecule types
  A()
  B()
  C()
end molecule types
begin seed species
  A() 100
end seed species
begin observables
  Molecules obsA A()
  Molecules obsB B()
  Molecules obsC C()
end observables
begin reaction rules
  A() -> B() k1
  A() -> C() k2
end reaction rules
begin protocol
  simulate({method=>"ode", t_end=>1, n_steps=>1})
  setParameter("k2", 100.0)
  simulate({method=>"ode", t_end=>2, n_steps=>1})
end protocol
end model
"""
    serial_dir = tmp_path / "serial"
    serial_dir.mkdir()
    serial_bngl = serial_dir / "scan_serial.bngl"
    serial_bngl.write_text(
        base_bngl
        + 'parameter_scan({parameter=>"k1", par_scan_vals=>[1.0, 1.0], method=>"protocol", reset_conc=>1})\n',
        encoding="utf-8",
    )
    proc_serial = _run_bng_cpp(serial_bngl, serial_dir)
    assert proc_serial.returncode == 0, proc_serial.stderr + proc_serial.stdout
    _, serial_rows = _read_table(serial_dir / "scan_serial_k1.scan")
    assert len(serial_rows) == 2
    assert serial_rows[1][2] == pytest.approx(serial_rows[0][2], rel=1e-6, abs=1e-6)
    assert serial_rows[1][3] == pytest.approx(serial_rows[0][3], rel=1e-6, abs=1e-6)
    # In stage 1 (k1=1, k2=0), A decays to 100*e^-1 (~36.79) and B grows to ~63.21.
    assert serial_rows[1][2] > 60.0

    par_dir = tmp_path / "parallel"
    par_dir.mkdir()
    par_bngl = par_dir / "scan_par.bngl"
    par_bngl.write_text(
        base_bngl
        + 'parameter_scan({parameter=>"k1", par_scan_vals=>[1.0, 1.0], method=>"protocol", reset_conc=>1, parallel=>2})\n',
        encoding="utf-8",
    )
    proc_par = _run_bng_cpp(par_bngl, par_dir)
    assert proc_par.returncode == 0, proc_par.stderr + proc_par.stdout
    _, par_rows = _read_table(par_dir / "scan_par_k1.scan")
    assert len(par_rows) == 2
    assert serial_rows[1][2] == pytest.approx(par_rows[1][2], rel=1e-6, abs=1e-6)
    assert serial_rows[1][3] == pytest.approx(par_rows[1][3], rel=1e-6, abs=1e-6)


# ---------------------------------------------------------------------------
# COMP-NEW-3: parameter_scan(method=>"nf"/"nfcore", reset_conc=>0) carries state
# ---------------------------------------------------------------------------


@pytest.mark.parametrize("method", ["nf", "nfcore"])
def test_comp_new_03_parameter_scan_nf_honors_reset_conc_zero(
    tmp_path: Path, method: str
) -> None:
    """COMP-NEW-3: parameter_scan(method=>'nf'/'nfcore', reset_conc=>0) carries final species forward."""
    bngl = tmp_path / f"comp_new_03_{method}.bngl"
    bngl.write_text(
        f"""begin model
begin parameters
  k 1.0
end parameters
begin molecule types
  A()
  B()
end molecule types
begin seed species
  A() 1000
end seed species
begin observables
  Molecules obsA A()
  Molecules obsB B()
end observables
begin reaction rules
  A() -> B() k
end reaction rules
end model
parameter_scan({{parameter=>"k", par_scan_vals=>[10.0, 0.0], t_end=>1, n_steps=>1, reset_conc=>0, method=>"{method}", seed=>1}})
""",
        encoding="utf-8",
    )
    proc = _run_bng_cpp(bngl, tmp_path)
    assert proc.returncode == 0, proc.stderr + proc.stdout
    _, rows = _read_table(tmp_path / f"comp_new_03_{method}_k.scan")
    assert len(rows) == 2
    # Point 1 depletes almost all A into B; point 2 (k=0) must carry that state forward.
    assert rows[0][1] < 50.0
    assert rows[1][1] == pytest.approx(rows[0][1], abs=1e-9)
    assert rows[1][2] == pytest.approx(rows[0][2], abs=1e-9)


# ---------------------------------------------------------------------------
# COMP-NEW-4: runProtocol implicit continuation for NFnext (method=>"nf")
# ---------------------------------------------------------------------------


def test_comp_new_04_protocol_implicit_continuation_nfnext(tmp_path: Path) -> None:
    """COMP-NEW-4: Multi-stage begin protocol with method=>'nf' continues across stages."""
    bngl = tmp_path / "comp_new_04.bngl"
    bngl.write_text(
        """begin model
begin parameters
  k 1.0
end parameters
begin molecule types
  A()
  B()
end molecule types
begin seed species
  A() 1000
end seed species
begin observables
  Molecules obsA A()
  Molecules obsB B()
end observables
begin reaction rules
  A() -> B() k
end reaction rules
begin protocol
  simulate({method=>"nf", t_end=>1, n_steps=>1, seed=>1})
  setParameter("k", 0)
  simulate({method=>"nf", t_end=>2, n_steps=>1, seed=>1})
end protocol
end model
simulate_protocol()
""",
        encoding="utf-8",
    )
    proc = _run_bng_cpp(bngl, tmp_path)
    assert proc.returncode == 0, proc.stderr + proc.stdout
    _, rows = _read_table(tmp_path / "comp_new_04.gdat")
    assert len(rows) == 3
    assert [r[0] for r in rows] == pytest.approx([0.0, 1.0, 2.0])
    assert rows[0][1] == pytest.approx(1000.0)
    # Stage 1 converted a large fraction of A to B; Stage 2 (k=0) must preserve that state.
    assert rows[1][2] > 400.0
    assert rows[2][1] == pytest.approx(rows[1][1], abs=1e-9)
    assert rows[2][2] == pytest.approx(rows[1][2], abs=1e-9)


# ---------------------------------------------------------------------------
# COMP-NEW-5: Network-level concentration updates propagate to NFnext & NFcore
# ---------------------------------------------------------------------------


def test_comp_new_05_setconcentration_and_readnfspecies_propagate_to_nf(
    tmp_path: Path,
) -> None:
    """COMP-NEW-5: setConcentration (including non-seed complexes) & readNFspecies reach NFnext/NFcore."""
    # Case 1: setConcentration before simulate(method=>"nfnext")
    bngl1 = tmp_path / "comp_new_05_setconc.bngl"
    bngl1.write_text(
        """begin model
begin parameters
  k 0.0
end parameters
begin molecule types
  A()
  B()
end molecule types
begin seed species
  A() 10
end seed species
begin observables
  Molecules obsA A()
end observables
begin reaction rules
  A() -> B() k
end reaction rules
end model
setConcentration("A()", 500)
simulate({method=>"nfnext", t_end=>1, n_steps=>1, seed=>1})
""",
        encoding="utf-8",
    )
    proc1 = _run_bng_cpp(bngl1, tmp_path)
    assert proc1.returncode == 0, proc1.stderr + proc1.stdout
    _, rows1 = _read_table(tmp_path / "comp_new_05_setconc.gdat")
    assert rows1[0][1] == pytest.approx(500.0)
    assert rows1[-1][1] == pytest.approx(500.0)

    # Case 2: setConcentration on a non-seed complex before nf (NFcore) and nfnext
    bngl2 = tmp_path / "comp_new_05_nonseed.bngl"
    bngl2.write_text(
        """begin model
begin parameters
  kf 1.0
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
  Molecules Cplx A(b!1).B(a!1)
  Molecules FreeA A(b)
end observables
begin reaction rules
  A(b) + B(a) -> A(b!1).B(a!1) kf
end reaction rules
end model
generate_network({overwrite=>1})
setParameter("kf", 0.0)
setConcentration("A(b!1).B(a!1)", 50)
simulate({method=>"nf", t_end=>1, n_steps=>1, seed=>1, suffix=>"nf"})
simulate({method=>"nfnext", t_end=>1, n_steps=>1, seed=>1, suffix=>"nfnext"})
""",
        encoding="utf-8",
    )
    proc2 = _run_bng_cpp(bngl2, tmp_path)
    assert proc2.returncode == 0, proc2.stderr + proc2.stdout
    for suffix in ("nf", "nfnext"):
        _, rows = _read_table(tmp_path / f"comp_new_05_nonseed_{suffix}.gdat")
        assert rows[0][1] == pytest.approx(50.0)
        assert rows[0][2] == pytest.approx(10.0)

    # Case 3: readNFspecies with non-seed species before nf (NFcore) and nfnext
    (tmp_path / "init.species").write_text("A() 77\nB() 33\n", encoding="utf-8")
    bngl3 = tmp_path / "comp_new_05_readnfsp.bngl"
    bngl3.write_text(
        """begin model
begin parameters
  k 0.0
end parameters
begin molecule types
  A()
  B()
end molecule types
begin seed species
  A() 10
end seed species
begin observables
  Molecules obsA A()
  Molecules obsB B()
end observables
begin reaction rules
  A() -> B() k
end reaction rules
end model
readNFspecies({file=>"init.species"})
simulate({method=>"nf", t_end=>1, n_steps=>1, seed=>1, suffix=>"nf"})
simulate({method=>"nfnext", t_end=>1, n_steps=>1, seed=>1, suffix=>"nfnext"})
""",
        encoding="utf-8",
    )
    proc3 = _run_bng_cpp(bngl3, tmp_path)
    assert proc3.returncode == 0, proc3.stderr + proc3.stdout
    for suffix in ("nf", "nfnext"):
        _, rows = _read_table(tmp_path / f"comp_new_05_readnfsp_{suffix}.gdat")
        assert rows[0][1] == pytest.approx(77.0)
        assert rows[0][2] == pytest.approx(33.0)


# ---------------------------------------------------------------------------
# COMP-NEW-6: NF addConcentration re-evaluates symbolic setConcentration
# ---------------------------------------------------------------------------


def test_comp_new_06_nf_addconcentration_after_symbolic_setconcentration_and_setparameter(
    tmp_path: Path,
) -> None:
    """COMP-NEW-6: addConcentration in NF mode re-evaluates symbolicAmount after setParameter."""
    bngl = tmp_path / "comp_new_06.bngl"
    bngl.write_text(
        """begin model
begin parameters
  k_init 10
  k 0
end parameters
begin molecule types
  A()
  B()
end molecule types
begin seed species
  A() 100
end seed species
begin observables
  Molecules obsA A()
end observables
begin reaction rules
  A() -> B() k
end reaction rules
end model
simulate({method=>"nf", t_end=>1, n_steps=>1, seed=>1, suffix=>"p1"})
setConcentration("A()", "k_init")
setParameter("k_init", 50)
addConcentration("A()", 5)
simulate({method=>"nf", t_end=>2, n_steps=>1, continue=>1, seed=>2, suffix=>"p2"})
""",
        encoding="utf-8",
    )
    proc = _run_bng_cpp(bngl, tmp_path)
    assert proc.returncode == 0, proc.stderr + proc.stdout
    _, rows = _read_table(tmp_path / "comp_new_06_p2.gdat")
    assert rows[0][1] == pytest.approx(55.0)
    assert rows[-1][1] == pytest.approx(55.0)


# ---------------------------------------------------------------------------
# COMP-NEW-7: addNetCompartments handles spaced/parenthesized volume expressions
# ---------------------------------------------------------------------------


def test_comp_new_07_net_roundtrip_spaced_compartment_volume_expression(
    tmp_path: Path,
) -> None:
    """COMP-NEW-7: readFile(.net) preserves spaced/parenthesized compartment expressions and parents."""
    gen_bngl = tmp_path / "comp_new_07_gen.bngl"
    gen_bngl.write_text(
        """begin model
begin parameters
  V 5.0
  k 1.0
end parameters
begin compartments
  EC 3 3*V
  PM 2 2*V EC
end compartments
begin molecule types
  A(b)
  B(a)
end molecule types
begin seed species
  @EC:A(b) 10
  @EC:B(a) 10
end seed species
begin observables
  Molecules Cplx A(b!1).B(a!1)
end observables
begin reaction rules
  @EC:A(b) + @EC:B(a) -> @EC:A(b!1).B(a!1) k
end reaction rules
end model
generate_network({overwrite=>1, evaluate_expressions=>0})
writeNetwork({prefix=>"comp_expr", overwrite=>1, evaluate_expressions=>0})
""",
        encoding="utf-8",
    )
    proc_gen = _run_bng_cpp(gen_bngl, tmp_path)
    assert proc_gen.returncode == 0, proc_gen.stderr + proc_gen.stdout

    rt_bngl = tmp_path / "comp_new_07_rt.bngl"
    rt_bngl.write_text(
        """readFile({file=>"comp_expr.net"})
writeNetwork({prefix=>"comp_rt", overwrite=>1, evaluate_expressions=>1})
""",
        encoding="utf-8",
    )
    proc_rt = _run_bng_cpp(rt_bngl, tmp_path)
    assert proc_rt.returncode == 0, proc_rt.stderr + proc_rt.stdout
    assert "missing ')'" not in proc_rt.stderr

    rt_net = (tmp_path / "comp_rt.net").read_text(encoding="utf-8")
    comp_lines = []
    in_comp = False
    for raw in rt_net.splitlines():
        s = raw.strip()
        if s == "begin compartments":
            in_comp = True
            continue
        if s == "end compartments":
            break
        if in_comp and s:
            comp_lines.append(s.split())
    by_name = {parts[0]: parts for parts in comp_lines}
    assert by_name["EC"] == ["EC", "3", "15"]
    assert by_name["PM"] == ["PM", "2", "10", "EC"]


# ---------------------------------------------------------------------------
# COMP-NEW-8: readFile clears stale lastSimulationState / lastSimulationEndTime
# ---------------------------------------------------------------------------


def test_comp_new_08_readfile_clears_stale_simulation_state_before_protocol(
    tmp_path: Path,
) -> None:
    """COMP-NEW-8: readFile(.net) clears prior simulation state so simulate_protocol runs cleanly."""
    bngl = tmp_path / "comp_new_08.bngl"
    bngl.write_text(
        """begin model
begin parameters
  k 1.0
end parameters
begin molecule types
  A()
  B()
end molecule types
begin seed species
  A() 100
end seed species
begin observables
  Molecules obsA A()
end observables
begin reaction rules
  A() -> B() k
end reaction rules
begin protocol
  simulate({method=>"ode", t_end=>10, n_steps=>1})
end protocol
end model
generate_network({overwrite=>1})
writeNetwork({prefix=>"m1", overwrite=>1})
simulate({method=>"ode", t_end=>5, n_steps=>1, suffix=>"pre"})
readFile({file=>"m1.net"})
simulate_protocol({prefix=>"after_read"})
""",
        encoding="utf-8",
    )
    proc = _run_bng_cpp(bngl, tmp_path)
    assert proc.returncode == 0, proc.stderr + proc.stdout
    _, rows = _read_table(tmp_path / "after_read.gdat")
    assert len(rows) == 2
    assert rows[0][0] == pytest.approx(0.0)
    assert rows[0][1] == pytest.approx(100.0)
    assert rows[-1][0] == pytest.approx(10.0)


# ---------------------------------------------------------------------------
# COMP-NEW-9: UnitAnalysis rejects non-amount/non-concentration seed units
# ---------------------------------------------------------------------------


@pytest.mark.parametrize(
    "bad_unit",
    ["mole/second", "mole*metre^3", "mole^2", "mole/metre^4"],
)
def test_comp_new_09_unit_analysis_rejects_invalid_seed_dimensions(
    bad_unit: str,
) -> None:
    """COMP-NEW-9: UnitAnalysis rejects flux and invalid-dimension seed units in strict mode."""
    bngl = f"""setOption("units","strict")
begin model
begin parameters
  k 1.0 [1/s]
end parameters
begin molecule types
  A()
  B()
end molecule types
begin seed species
  A() 10 [{bad_unit}]
end seed species
begin reaction rules
  A() -> B() k
end reaction rules
end model
"""
    model = cpp.parse_string(bngl)
    with pytest.raises(RuntimeError, match="invalid model"):
        cpp._compiled_snapshot(model)

    # Also test inferred (undeclared on seed) parameter-backed bad unit
    bngl_inferred = f"""setOption("units","strict")
begin model
begin parameters
  k 1.0 [1/s]
  flux 10.0 [{bad_unit}]
end parameters
begin molecule types
  A()
  B()
end molecule types
begin seed species
  A() flux
end seed species
begin reaction rules
  A() -> B() k
end reaction rules
end model
"""
    model_inf = cpp.parse_string(bngl_inferred)
    with pytest.raises(RuntimeError, match="invalid model"):
        cpp._compiled_snapshot(model_inf)


# ---------------------------------------------------------------------------
# COMP-NEW-10: validateFunctionExpressions with nested calls to unused formals
# ---------------------------------------------------------------------------


def test_comp_new_10_validate_function_expressions_nested_unused_formal(
    tmp_path: Path,
) -> None:
    """COMP-NEW-10: g(y)=k*5; f(x)=g(Ap(x)) infers x as LocalScope and compiles validly."""
    bngl_src = """begin model
begin parameters
  k 1.0
end parameters
begin molecule types
  A(b~u~p)
end molecule types
begin seed species
  A(b~u) 10
end seed species
begin observables
  Molecules Ap A(b~p)
end observables
begin functions
  g(y) = k * 5
  f(x) = g(Ap(x))
  h(z) = 2 * f(z)
end functions
begin reaction rules
  A(b~u) -> A(b~p) k
end reaction rules
end model
"""
    model = cpp.parse_string(bngl_src)
    snap = cpp._compiled_snapshot(model)
    assert len(snap["functions"]) == 3

    bngl = tmp_path / "comp_new_10.bngl"
    bngl.write_text(
        bngl_src
        + 'simulate({method=>"nf", engine=>"nfnext", t_end=>1, n_steps=>1, seed=>1})\n',
        encoding="utf-8",
    )
    proc = _run_bng_cpp(bngl, tmp_path)
    assert proc.returncode == 0, proc.stderr + proc.stdout

    # Negative control: conflicting usage inside g(Ap(x)) + x must still fail.
    invalid_src = bngl_src.replace("f(x) = g(Ap(x))", "f(x) = g(Ap(x)) + x").replace(
        "h(z) = 2 * f(z)\n", ""
    )
    with pytest.raises(RuntimeError, match="invalid model"):
        cpp._compiled_snapshot(cpp.parse_string(invalid_src))


# ---------------------------------------------------------------------------
# COMP-NEW-11: writeFile(format=>"sbml", level=>3) defaults version to 2
# ---------------------------------------------------------------------------


def test_comp_new_11_writefile_sbml_level3_defaults_to_version2(
    tmp_path: Path,
) -> None:
    """COMP-NEW-11: writeFile(format=>'sbml', level=>3) defaults to valid SBML L3V2."""
    bngl = tmp_path / "comp_new_11.bngl"
    bngl.write_text(
        """begin model
begin parameters
  k 1.0
end parameters
begin molecule types
  A()
  B()
end molecule types
begin seed species
  A() 100
end seed species
begin reaction rules
  A() -> B() k
end reaction rules
end model
generate_network({overwrite=>1})
writeFile({format=>"sbml", level=>3, overwrite=>1})
""",
        encoding="utf-8",
    )
    proc = _run_bng_cpp(bngl, tmp_path)
    assert proc.returncode == 0, proc.stderr + proc.stdout
    sbml_path = tmp_path / "comp_new_11.xml"
    assert sbml_path.is_file()
    sbml_text = sbml_path.read_text(encoding="utf-8")
    assert 'level="3"' in sbml_text
    assert 'version="2"' in sbml_text

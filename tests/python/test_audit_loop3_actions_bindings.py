"""Loop 3 regression tests for ActionDispatch, CLI main, and engine pybind11 bindings."""

from __future__ import annotations

import math
import os
import shutil
import subprocess
from pathlib import Path

import bionetgen
import bionetgen._bionetgen_cpp as cpp
import numpy as np
import pytest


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
    found = shutil.which("bng_cpp")
    assert found is not None, "bng_cpp CLI binary not found"
    return Path(found)


def test_l3_11_03_outdir_symlink_confinement_blocks_escape(tmp_path: Path) -> None:
    bng_cpp = _find_bng_cpp()
    outdir = tmp_path / "outdir"
    outside = tmp_path / "outside"
    outdir.mkdir()
    outside.mkdir()
    try:
        os.symlink(outside, outdir / "link", target_is_directory=True)
        os.symlink(outside / "dangling_target.bngl", outdir / "dangling.bngl")
    except OSError as exc:
        pytest.skip(f"symlinks unavailable in this environment: {exc}")
    secret = outside / "pwned.bngl"
    secret.write_text("ORIGINAL_SECRET_CONTENT\n", encoding="utf-8")

    bngl_dir_link = tmp_path / "m_dir.bngl"
    bngl_dir_link.write_text(
        """begin model
begin molecule types
  A()
end molecule types
begin seed species
  A() 10
end seed species
end model
writeModel({prefix=>"link/pwned", overwrite=>1})
""",
        encoding="utf-8",
    )
    res1 = subprocess.run(
        [str(bng_cpp), "--outdir", str(outdir), str(bngl_dir_link)],
        capture_output=True,
        text=True,
        timeout=15,
    )
    assert res1.returncode != 0
    assert secret.read_text(encoding="utf-8") == "ORIGINAL_SECRET_CONTENT\n"

    bngl_file_link = tmp_path / "m_file.bngl"
    bngl_file_link.write_text(
        """begin model
begin molecule types
  A()
end molecule types
begin seed species
  A() 10
end seed species
end model
writeModel({prefix=>"dangling", overwrite=>1})
""",
        encoding="utf-8",
    )
    res2 = subprocess.run(
        [str(bng_cpp), "--outdir", str(outdir), str(bngl_file_link)],
        capture_output=True,
        text=True,
        timeout=15,
    )
    assert res2.returncode != 0
    assert not (outside / "dangling_target.bngl").exists()


def test_l3_11_02_generate_hybrid_model_suffix_traversal_blocked(
    tmp_path: Path,
) -> None:
    bng_cpp = _find_bng_cpp()
    outdir = tmp_path / "a" / "b" / "outdir"
    outdir.mkdir(parents=True)
    escaped = tmp_path / "a" / "escaped.bngl"
    bngl = tmp_path / "exploit.bngl"
    bngl.write_text(
        """begin model
begin parameters
  k 1
end parameters
begin molecule types
  A()
end molecule types
begin seed species
  A() 100
end seed species
begin observables
  Molecules Aobs A()
end observables
begin population maps
  A() -> P_A()
end population maps
begin reaction rules
  A() -> 0 k
end reaction rules
end model
generate_hybrid_model({prefix=>"c_x/dummy", suffix=>"1", overwrite=>1})
generate_hybrid_model({prefix=>"d1/d2/c", suffix=>"x/../../../escaped", overwrite=>1})
""",
        encoding="utf-8",
    )
    res = subprocess.run(
        [str(bng_cpp), "--outdir", str(outdir), str(bngl)],
        capture_output=True,
        text=True,
        timeout=15,
    )
    assert res.returncode != 0
    assert not escaped.exists()


@pytest.mark.parametrize(
    "action_block",
    [
        'generate_network({overwrite=>1})\nsimulate({method=>"ode",t_end=>1,n_steps=>1e15})\n',
        'generate_network({overwrite=>1})\nsimulate({method=>"ssa",t_end=>1,n_steps=>1e12})\n',
        'simulate({method=>"nfnext",t_end=>1,n_steps=>1e12})\n',
        'generate_network({overwrite=>1})\nparameter_scan({parameter=>"k",par_min=>1,par_max=>2,n_scan_pts=>1e15,method=>"ode",t_end=>1,n_steps=>2})\n',
        'generate_network({overwrite=>1})\nbifurcate({parameter=>"k",par_min=>1,par_max=>2,n_scan_pts=>1e15,method=>"ode",t_end=>1,n_steps=>2})\n',
        "generate_network({overwrite=>1})\nLinearParameterSensitivity({t_end=>1,n_steps=>1e15,init_equil=>0,re_equil=>0})\n",
    ],
)
def test_l3_11_08_unbounded_nsteps_and_nscanpts_fail_cleanly(
    tmp_path: Path, action_block: str
) -> None:
    bng_cpp = _find_bng_cpp()
    outdir = tmp_path / "out"
    outdir.mkdir()
    bngl = tmp_path / "bounds.bngl"
    bngl.write_text(
        """begin model
begin parameters
  k 1
end parameters
begin molecule types
  A()
end molecule types
begin seed species
  A() 10
end seed species
begin observables
  Molecules Aobs A()
end observables
begin reaction rules
  A() -> 0 k
end reaction rules
end model
""" + action_block,
        encoding="utf-8",
    )
    res = subprocess.run(
        [str(bng_cpp), "--outdir", str(outdir), str(bngl)],
        capture_output=True,
        text=True,
        timeout=15,
    )
    assert res.returncode == 1
    assert "exceeds maximum supported" in res.stderr or "must be in range" in res.stderr


def test_l3_11_08_python_bindings_reject_excessive_nsteps() -> None:
    m = cpp.parse_string("""begin model
begin molecule types
  A()
end molecule types
begin seed species
  A() 10
end seed species
begin observables
  Molecules Aobs A()
end observables
begin reaction rules
  A() -> 0 1
end reaction rules
end model
""")
    net = cpp.generate_network(m)
    with pytest.raises(ValueError, match="exceeds maximum supported"):
        cpp.simulate_ode(m, net, t_end=1.0, n_steps=50_000_000)
    with pytest.raises(ValueError, match="exceeds maximum supported"):
        cpp.simulate_ssa(m, net, t_end=1.0, n_steps=50_000_000, seed=1)


def test_l3_11_09_cli_parallel_rejects_negative_and_non_digit(tmp_path: Path) -> None:
    bng_cpp = _find_bng_cpp()
    m1 = tmp_path / "a.bngl"
    m1.write_text(
        "begin model\nbegin molecule types\n  A()\nend molecule types\nend model\n",
        encoding="utf-8",
    )
    pout = tmp_path / "pout"
    for bad in ("-1", "0", "+2", " 2", "abc"):
        res = subprocess.run(
            [str(bng_cpp), "--parallel", bad, "--parallel-dir", str(pout), str(m1)],
            capture_output=True,
            text=True,
            timeout=10,
        )
        assert res.returncode == 1, f"Expected failure for --parallel {bad!r}"
        assert "--parallel requires a positive integer" in res.stderr


def test_l3_10_02_runprotocol_explicit_tstart_zero_not_forced_continue(
    tmp_path: Path,
) -> None:
    bng_cpp = _find_bng_cpp()
    bngl = tmp_path / "proto.bngl"
    bngl.write_text(
        """begin model
begin molecule types
  A()
  B()
end molecule types
begin seed species
  A() 100
  B() 0
end seed species
begin observables
  Molecules A_obs A()
  Molecules B_obs B()
end observables
begin reaction rules
  A() -> B() 0.1
end reaction rules
begin protocol
  simulate({method=>"ode", t_start=>0, t_end=>10, n_steps=>2, suffix=>"eq"})
  setConcentration("A()", 50)
  simulate({method=>"ode", t_start=>0, t_end=>5, n_steps=>2, suffix=>"stim"})
end protocol
end model
generate_network({overwrite=>1})
simulate_protocol({})
""",
        encoding="utf-8",
    )
    res = subprocess.run(
        [str(bng_cpp), str(bngl), "--outdir", str(tmp_path)],
        capture_output=True,
        text=True,
        timeout=15,
    )
    assert res.returncode == 0, res.stderr
    _, eq_rows = _read_table(tmp_path / "proto_eq.gdat")
    _, stim_rows = _read_table(tmp_path / "proto_stim.gdat")
    assert eq_rows[-1][0] == pytest.approx(10.0)
    assert stim_rows[0][0] == pytest.approx(0.0)
    assert stim_rows[-1][0] == pytest.approx(5.0)
    assert stim_rows[0][1] == pytest.approx(50.0, rel=1e-6)
    expected_b_eq = 100.0 * (1.0 - math.exp(-1.0))
    assert stim_rows[0][2] == pytest.approx(expected_b_eq, rel=1e-4)
    assert stim_rows[-1][1] == pytest.approx(50.0 * math.exp(-0.5), rel=1e-4)


def test_l3_10_06_nfcore_population_multistage_without_continue(tmp_path: Path) -> None:
    bng_cpp = _find_bng_cpp()
    base = """begin model
begin molecule types
  A() population
  B() population
end molecule types
begin seed species
  A() 100
  B() 0
end seed species
begin observables
  Molecules B_obs B()
end observables
begin reaction rules
  A() -> B() 0.5
end reaction rules
end model
simulate_nf({suffix=>"s1", t_end=>10, n_steps=>5, seed=>1})
"""
    for idx, second_stage in enumerate(
        (
            'simulate({method=>"nf", suffix=>"s2", t_end=>10, n_steps=>5, seed=>2})\n',
            'simulate({method=>"nf", suffix=>"s2", t_start=>0, t_end=>10, n_steps=>5, seed=>2})\n',
        )
    ):
        case_dir = tmp_path / f"case_{idx}"
        case_dir.mkdir()
        bngl = case_dir / "pop.bngl"
        bngl.write_text(base + second_stage, encoding="utf-8")
        res = subprocess.run(
            [str(bng_cpp), str(bngl), "--outdir", str(case_dir)],
            capture_output=True,
            text=True,
            timeout=15,
        )
        assert res.returncode == 0, res.stderr
        _, rows = _read_table(case_dir / "pop_s2.gdat")
        assert len(rows) == 6
        assert rows[0][0] == pytest.approx(0.0)
        assert rows[-1][0] == pytest.approx(10.0)


def test_l3_02_03_setparameter_before_generate_network_refreshes_seeds(
    tmp_path: Path,
) -> None:
    bng_cpp = _find_bng_cpp()
    template = """begin model
begin parameters
  k1 {k1}
  k2 3*k1
end parameters
begin compartments
  EC 3 k1
end compartments
begin molecule types
  A()
  B()
  C()
end molecule types
begin seed species
  @EC:A() 5*k1
  @EC:B() 10.0
end seed species
begin observables
  Molecules A_obs A()
  Molecules C_obs C()
end observables
begin reaction rules
  @EC:A() + @EC:B() -> @EC:C() k2
end reaction rules
end model
begin actions
  {extra}
  generate_network({{overwrite=>1}})
  simulate({{method=>"ode", t_end=>0.2, n_steps=>10, suffix=>"s"}})
end actions
"""
    p_set = tmp_path / "setp.bngl"
    p_ref = tmp_path / "ref.bngl"
    p_set.write_text(
        template.format(k1="2.0", extra='setParameter("k1", 10.0)'), encoding="utf-8"
    )
    p_ref.write_text(template.format(k1="10.0", extra=""), encoding="utf-8")
    subprocess.run(
        [str(bng_cpp), str(p_set)],
        cwd=tmp_path,
        check=True,
        capture_output=True,
        text=True,
    )
    subprocess.run(
        [str(bng_cpp), str(p_ref)],
        cwd=tmp_path,
        check=True,
        capture_output=True,
        text=True,
    )
    _, r_set = _read_table(tmp_path / "setp_s.gdat")
    _, r_ref = _read_table(tmp_path / "ref_s.gdat")
    assert r_set[0][1] == pytest.approx(50.0, rel=1e-6)
    assert r_set[-1][1] == pytest.approx(r_ref[-1][1], rel=1e-5)
    assert r_set[-1][2] == pytest.approx(r_ref[-1][2], rel=1e-5)


def test_l3_10_10_inplace_parameter_scan_updates_seeds_rates_and_volumes(
    tmp_path: Path,
) -> None:
    bngl = tmp_path / "scan_inplace.bngl"
    bngl.write_text(
        """begin model
begin parameters
  k1 1.0
  k2 2*k1
end parameters
begin compartments
  C 3 k1
end compartments
begin molecule types
  A()
  B()
end molecule types
begin seed species
  @C:A() 10*k1
end seed species
begin observables
  Molecules A_obs A()
  Molecules B_obs B()
end observables
begin reaction rules
  @C:A() -> @C:B() k2
end reaction rules
end model
begin actions
  generate_network({overwrite=>1})
  parameter_scan({parameter=>"k1", par_scan_vals=>[1.0, 2.0, 4.0], method=>"ode", t_end=>0.5, n_steps=>10})
end actions
""",
        encoding="utf-8",
    )
    bionetgen.load(str(bngl)).execute()
    _, rows = _read_table(tmp_path / "scan_inplace_k1.scan")
    assert len(rows) == 3
    for row, k1 in zip(rows, (1.0, 2.0, 4.0)):
        a0 = 10.0 * k1
        k2 = 2.0 * k1
        assert row[0] == pytest.approx(k1, rel=1e-6)
        assert row[1] == pytest.approx(a0 * math.exp(-k2 * 0.5), rel=1e-4)
        assert row[2] == pytest.approx(a0 * (1.0 - math.exp(-k2 * 0.5)), rel=1e-4)


def test_l3_02_04_net_load_preserves_derived_parameter_expressions(
    tmp_path: Path,
) -> None:
    bng_cpp = _find_bng_cpp()
    base = tmp_path / "base.bngl"
    base.write_text(
        """begin model
begin parameters
  k1 1.0
  k2 2*k1
end parameters
begin molecule types
  A()
  B()
end molecule types
begin seed species
  A() 100.0
end seed species
begin observables
  Molecules A_obs A()
end observables
begin reaction rules
  A() -> B() k2
end reaction rules
end model
begin actions
  generate_network({overwrite=>1, evaluate_expressions=>0})
end actions
""",
        encoding="utf-8",
    )
    subprocess.run(
        [str(bng_cpp), str(base)], cwd=tmp_path, check=True, capture_output=True
    )

    scan = tmp_path / "scan.bngl"
    scan.write_text(
        """begin actions
  readFile({file=>"base.net"})
  parameter_scan({parameter=>"k1", par_scan_vals=>[1.0, 5.0], method=>"ode", t_end=>0.1, n_steps=>10})
end actions
""",
        encoding="utf-8",
    )
    subprocess.run(
        [str(bng_cpp), str(scan)], cwd=tmp_path, check=True, capture_output=True
    )
    _, rows = _read_table(tmp_path / "scan_k1.scan")
    assert rows[0][1] == pytest.approx(100.0 * math.exp(-0.2), rel=1e-4)
    assert rows[1][1] == pytest.approx(100.0 * math.exp(-1.0), rel=1e-4)


def test_l3_02_08_lps_init_equil_without_reequil_preserves_equilibrated_state(
    tmp_path: Path,
) -> None:
    bng_cpp = _find_bng_cpp()
    bngl = tmp_path / "lps.bngl"
    bngl.write_text(
        """begin model
begin parameters
  k_prod 10.0
  k_deg  1.0
end parameters
begin molecule types
  A()
end molecule types
begin seed species
  A() 0.0
end seed species
begin observables
  Molecules A_obs A()
end observables
begin reaction rules
  0 -> A() k_prod
  A() -> 0 k_deg
end reaction rules
end model
begin actions
  generate_network({overwrite=>1})
  LinearParameterSensitivity({t_end=>1.0, n_steps=>5, bump=>10, init_equil=>1, re_equil=>0, t_equil=>100, suffix=>"s"})
end actions
""",
        encoding="utf-8",
    )
    subprocess.run(
        [str(bng_cpp), str(bngl)], cwd=tmp_path, check=True, capture_output=True
    )
    _, base_rows = _read_table(tmp_path / "lps_basecase_s.gdat")
    _, bump_rows = _read_table(tmp_path / "lps_k_prod_s.gdat")
    assert base_rows[0][1] == pytest.approx(10.0, rel=1e-4)
    assert bump_rows[0][1] == pytest.approx(10.0, rel=1e-4)


def test_l3_02_09_readfile_nested_paths_and_child_state_retained(
    tmp_path: Path,
) -> None:
    bng_cpp = _find_bng_cpp()
    leaf_src = """begin model
begin parameters
  k1 1.0
end parameters
begin molecule types
  A()
  B()
end molecule types
begin seed species
  A() 100.0
end seed species
begin observables
  Molecules A_obs A()
end observables
begin reaction rules
  A() -> B() k1
end reaction rules
end model
begin actions
  setConcentration("A()", 42.0)
end actions
"""
    sub = tmp_path / "sub"
    sub.mkdir()
    (sub / "leaf.bngl").write_text(leaf_src, encoding="utf-8")
    (sub / "mid.bngl").write_text(
        'begin actions\n  readFile({file=>"leaf.bngl", skip_actions=>0})\nend actions\n',
        encoding="utf-8",
    )
    outer = tmp_path / "outer.bngl"
    outer.write_text(
        "begin actions\n"
        '  readFile({file=>"sub/mid.bngl", skip_actions=>0})\n'
        '  simulate({method=>"ode", t_end=>0.1, n_steps=>5, suffix=>"s"})\n'
        "end actions\n",
        encoding="utf-8",
    )
    res = subprocess.run(
        [str(bng_cpp), str(outer)],
        cwd=tmp_path,
        capture_output=True,
        text=True,
        timeout=15,
    )
    assert res.returncode == 0, res.stderr
    _, rows = _read_table(tmp_path / "outer_s.gdat")
    assert rows[0][1] == pytest.approx(42.0, rel=1e-6)
    assert rows[-1][1] == pytest.approx(42.0 * math.exp(-0.1), rel=1e-4)


def test_l3_02_10_net_reload_preserves_compartments_on_writenetwork(
    tmp_path: Path,
) -> None:
    bng_cpp = _find_bng_cpp()
    src = tmp_path / "c.bngl"
    src.write_text(
        """begin model
begin parameters
  V 2.5
  kf 0.5
end parameters
begin compartments
  EC 3 V
end compartments
begin molecule types
  A()
  B()
  C()
end molecule types
begin seed species
  @EC:A() 10.0
  @EC:B() 10.0
end seed species
begin observables
  Molecules A_obs A()
end observables
begin reaction rules
  @EC:A() + @EC:B() -> @EC:C() kf
end reaction rules
end model
begin actions
  generate_network({overwrite=>1})
end actions
""",
        encoding="utf-8",
    )
    subprocess.run(
        [str(bng_cpp), str(src)], cwd=tmp_path, check=True, capture_output=True
    )
    rw = tmp_path / "rw.bngl"
    rw.write_text(
        'begin actions\n  readFile({file=>"c.net"})\n  writeNetwork({prefix=>"rewritten", overwrite=>1})\nend actions\n',
        encoding="utf-8",
    )
    subprocess.run(
        [str(bng_cpp), str(rw)], cwd=tmp_path, check=True, capture_output=True
    )
    rewritten_text = (tmp_path / "rewritten.net").read_text(encoding="utf-8")
    assert "begin compartments" in rewritten_text
    assert "EC 3 2.5" in rewritten_text


def test_l3_02_11_setvolume_in_protocol(tmp_path: Path) -> None:
    bng_cpp = _find_bng_cpp()
    bngl = tmp_path / "proto_vol.bngl"
    bngl.write_text(
        """begin model
begin parameters
  kf 0.1
end parameters
begin compartments
  EC 3 1.0
end compartments
begin molecule types
  A()
  B()
  C()
end molecule types
begin seed species
  @EC:A() 10.0
  @EC:B() 10.0
end seed species
begin observables
  Molecules C_obs C()
end observables
begin reaction rules
  @EC:A() + @EC:B() -> @EC:C() kf
end reaction rules
begin protocol
  setVolume({target=>"EC", value=>5.0})
  simulate({method=>"ode", t_start=>0, t_end=>1.0, n_steps=>10, suffix=>"v5"})
end protocol
end model
generate_network({overwrite=>1})
simulate_protocol({})
""",
        encoding="utf-8",
    )
    res = subprocess.run(
        [str(bng_cpp), str(bngl), "--outdir", str(tmp_path)],
        capture_output=True,
        text=True,
        timeout=15,
    )
    assert res.returncode == 0, res.stderr
    _, rows = _read_table(tmp_path / "proto_vol_v5.gdat")
    # Bimolecular A + B -> C with A0=B0=10, effective rate k_eff = kf / V = 0.02:
    # A(t) = A0 / (1 + A0 * k_eff * t) => C(1) = 10 - 10 / 1.2 = 1.6666667
    expected_c = 10.0 - 10.0 / (1.0 + 10.0 * (0.1 / 5.0) * 1.0)
    assert rows[-1][1] == pytest.approx(expected_c, rel=1e-4)


def test_l3_06_13_nfnext_continue_appends_gdat(tmp_path: Path) -> None:
    bng_cpp = _find_bng_cpp()
    bngl = tmp_path / "nf_cont.bngl"
    bngl.write_text(
        """begin model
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
  A(s~0) -> A(s~1) 1.0
end reaction rules
end model
simulate({method=>"nfnext",t_start=>1,t_end=>2,n_steps=>2,seed=>7})
setConcentration("A(s~0)", 50)
simulate({method=>"nfnext",t_end=>3,n_steps=>2,continue=>1,seed=>8})
""",
        encoding="utf-8",
    )
    res = subprocess.run(
        [str(bng_cpp), str(bngl), "--outdir", str(tmp_path)],
        capture_output=True,
        text=True,
        timeout=15,
    )
    assert res.returncode == 0, res.stderr
    _, rows = _read_table(tmp_path / "nf_cont.gdat")
    times = [r[0] for r in rows]
    assert times == pytest.approx([1.0, 1.5, 2.0, 2.5, 3.0])


def test_l3_01_08_file_backed_tfun_via_parse_file_ode_and_ssa(tmp_path: Path) -> None:
    tf = tmp_path / "rates.tfun"
    tf.write_text("# x y\n0 0.05\n150 0.3\n300 0.6\n", encoding="utf-8")

    bngl_inline = """begin model
begin molecule types
  A()
  B()
end molecule types
begin seed species
  A() 300
  B() 0
end seed species
begin observables
  Molecules A_tot A()
  Molecules B_tot B()
end observables
begin functions
  r_lin() = tfun([0, 150, 300], [0.05, 0.3, 0.6], A_tot, method=>"linear")
end functions
begin reaction rules
  A() -> B() r_lin()
end reaction rules
end model
"""
    m_inline = cpp.parse_string(bngl_inline)
    n_inline = cpp.generate_network(m_inline)
    oracle = float(
        cpp.simulate_ode(
            m_inline, n_inline, t_end=2.0, n_steps=20, rtol=1e-9, atol=1e-12
        )["observables"]["B_tot"][-1]
    )

    p_bngl = tmp_path / "m.bngl"
    p_bngl.write_text(
        f"""begin model
begin molecule types
  A()
  B()
end molecule types
begin seed species
  A() 300
  B() 0
end seed species
begin observables
  Molecules A_tot A()
  Molecules B_tot B()
end observables
begin functions
  r_file() = tfun("{tf.as_posix()}", A_tot, method=>"linear")
end functions
begin reaction rules
  A() -> B() r_file()
end reaction rules
end model
""",
        encoding="utf-8",
    )
    m_file = cpp.parse_file(str(p_bngl))
    n_file = cpp.generate_network(m_file)
    ode_val = float(
        cpp.simulate_ode(m_file, n_file, t_end=2.0, n_steps=20, rtol=1e-9, atol=1e-12)[
            "observables"
        ]["B_tot"][-1]
    )
    assert ode_val == pytest.approx(oracle, rel=1e-6)

    ssa_vals = [
        float(
            cpp.simulate_ssa(m_file, n_file, t_end=2.0, n_steps=5, seed=s)[
                "observables"
            ]["B_tot"][-1]
        )
        for s in range(1, 25)
    ]
    assert abs(float(np.mean(ssa_vals)) - oracle) < 10.0


def test_l3_05_06_batch_ssa_metrics_preserve_float64_precision() -> None:
    bngl = """begin model
begin molecule types
  A()
  B()
end molecule types
begin seed species
  A() 20000000
  B() 0
end seed species
begin observables
  Molecules obsA A()
  Molecules obsB B()
end observables
begin reaction rules
  A() -> B() 5e-8
end reaction rules
end model
"""
    m = cpp.parse_string(bngl)
    net = cpp.generate_network(m)
    res = cpp.simulate_batch_ssa_cpu(
        m, net, batch_size=200, t_end=1.0, n_steps=2, base_seed=42, threads=2
    )
    assert res["observable_means"]["obsA"].dtype == np.float64
    assert res["observable_stds"]["obsA"].dtype == np.float64
    assert res["observable_means"]["obsB"].dtype == np.float64
    assert res["observable_stds"]["obsB"].dtype == np.float64
    total_mean = float(res["observable_means"]["obsA"][-1]) + float(
        res["observable_means"]["obsB"][-1]
    )
    # Exact conservation requires double precision above 2^24 (16,777,216)
    assert abs(total_mean - 20_000_000.0) < 1e-6

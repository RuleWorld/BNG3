"""Round 1 parser/core regression tests for p1-parser-core fixes."""

from __future__ import annotations

import math
import os
import shutil
import subprocess
from pathlib import Path

import pytest

import _extdep

_extdep.require_extension()

import bionetgen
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
    found = shutil.which("bng_cpp")
    assert found is not None, "bng_cpp CLI binary not found"
    return Path(found)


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


def test_r1_core_01_arrhenius_semantics_and_ode(tmp_path: Path) -> None:
    bng_cpp = _find_bng_cpp()
    bngl = tmp_path / "arrhenius.bngl"
    bngl.write_text(
        """begin model
begin molecule types
  A()
  B()
end molecule types
begin seed species
  A() 100
end seed species
begin observables
  Molecules A_obs A()
  Molecules B_obs B()
end observables
begin reaction rules
  A() -> B() Arrhenius(0.5, 2.0)
end reaction rules
end model
generate_network({overwrite=>1})
simulate_ode({t_end=>0.5, n_steps=>1})
""",
        encoding="utf-8",
    )
    proc = subprocess.run(
        [str(bng_cpp), bngl.as_posix(), "--outdir", tmp_path.as_posix()],
        capture_output=True,
        text=True,
        check=False,
    )
    assert proc.returncode == 0, proc.stderr + proc.stdout
    headers, rows = _read_table(tmp_path / "arrhenius.gdat")
    assert "A_obs" in headers
    a_idx = headers.index("A_obs")
    expected_rate = math.exp(-2.0)
    expected_a = 100.0 * math.exp(-expected_rate * 0.5)
    assert math.isclose(rows[-1][a_idx], expected_a, rel_tol=1e-5, abs_tol=1e-5)


def test_r1_core_02_bidirectional_and_factor_arrhenius_expansion(
    tmp_path: Path,
) -> None:
    bng_cpp = _find_bng_cpp()
    bngl = tmp_path / "arrhenius_bi.bngl"
    bngl.write_text(
        """begin model
begin molecule types
  A(b)
  B(a)
end molecule types
begin seed species
  A(b) 10
  B(a) 10
end seed species
begin observables
  Molecules Dimers A(b!1).B(a!1)
  Molecules SymDimers A(b!1).A(b!1)
end observables
begin reaction rules
  A(b) + B(a) <-> A(b!1).B(a!1) Arrhenius(0.3, 1.5)
  A(b) + A(b) -> A(b!1).A(b!1) Arrhenius(0.4, 1.0)
end reaction rules
end model
generate_network({overwrite=>1})
simulate_ode({t_end=>0.2, n_steps=>2})
""",
        encoding="utf-8",
    )
    proc = subprocess.run(
        [str(bng_cpp), bngl.as_posix(), "--outdir", tmp_path.as_posix()],
        capture_output=True,
        text=True,
        check=False,
    )
    assert proc.returncode == 0, proc.stderr + proc.stdout
    net_text = (tmp_path / "arrhenius_bi.net").read_text(encoding="utf-8")
    assert "*Arrhenius(" not in net_text
    param_values: list[float] = []
    in_params = False
    for raw in net_text.splitlines():
        line = raw.strip()
        if line == "begin parameters":
            in_params = True
            continue
        if line == "end parameters":
            in_params = False
            continue
        if in_params and line and not line.startswith("#"):
            parts = line.split()
            if len(parts) >= 3:
                param_values.append(float(parts[2]))
    assert (
        sum(1 for v in param_values if math.isclose(v, math.exp(-1.5), rel_tol=1e-9))
        >= 2
    )
    assert (
        sum(1 for v in param_values if math.isclose(v, math.exp(-1.0), rel_tol=1e-9))
        >= 1
    )
    assert any(
        "*R2Rate_1" in line
        and math.isclose(float(line.split()[3].split("*")[0]), 0.5, rel_tol=1e-9)
        for line in net_text.splitlines()
        if "#R2" in line
    )
    headers, rows = _read_table(tmp_path / "arrhenius_bi.gdat")
    dimer_idx = headers.index("Dimers")
    sym_idx = headers.index("SymDimers")
    assert rows[-1][dimer_idx] > 0.0
    assert rows[-1][sym_idx] > 0.0


def test_r1_core_03_hybrid_model_preserves_barrier_patterns(tmp_path: Path) -> None:
    bng_cpp = _find_bng_cpp()
    bngl = tmp_path / "hybrid_barrier.bngl"
    bngl.write_text(
        """begin model
begin parameters
  k 1.0
  e_val 0.5
  b_val 1.2
end parameters
begin molecule types
  A(x)
  B(y)
end molecule types
begin seed species
  A(x) 500
  B(y) 500
end seed species
begin energy patterns
  A(x!1).B(y!1) e_val
end energy patterns
begin barrier patterns
  bind_bar: A(x) + B(y) -> A(x!1).B(y!1) b_val
end barrier patterns
begin observables
  Molecules AB A(x!1).B(y!1)
end observables
begin population maps
  A(x) -> pop_A() k
end population maps
begin reaction rules
  A(x) + B(y) <-> A(x!1).B(y!1) Arrhenius(0.5, 1.0)
end reaction rules
end model
generate_hybrid_model({suffix=>"hpp", overwrite=>1, actions=>["simulate_nf({t_end=>0.1,n_steps=>1})"]})
""",
        encoding="utf-8",
    )
    proc = subprocess.run(
        [str(bng_cpp), bngl.as_posix(), "--outdir", tmp_path.as_posix()],
        capture_output=True,
        text=True,
        check=False,
    )
    assert proc.returncode == 0, proc.stderr + proc.stdout
    hpp = tmp_path / "hybrid_barrier_hpp.bngl"
    assert hpp.is_file(), "Expected generated *_hpp.bngl file"
    hpp_text = hpp.read_text(encoding="utf-8")
    assert "begin barrier patterns" in hpp_text
    assert "b_val" in hpp_text


def test_r1_core_04_incomplete_synthesized_products_rejected_and_deletemolecules_preserved() -> (
    None
):
    incomplete_synth = """begin model
begin molecule types
  A(b,c~0~1)
end molecule types
begin seed species
  A(b,c~0) 10
end seed species
begin reaction rules
  0 -> A(b) 1.0
end reaction rules
end model
"""
    with pytest.raises(Exception):
        cpp.parse_string(incomplete_synth)

    missing_state_synth = """begin model
begin molecule types
  A(b,c~0~1)
end molecule types
begin seed species
  A(b,c~0) 10
end seed species
begin reaction rules
  0 -> A(b,c) 1.0
end reaction rules
end model
"""
    with pytest.raises(Exception):
        cpp.parse_string(missing_state_synth)

    incomplete_dup = """begin model
begin molecule types
  A(b,c~0~1)
end molecule types
begin seed species
  A(b,c~0) 10
end seed species
begin reaction rules
  A(b,c~0) -> A(b) + A(b) 1.0 DeleteMolecules
end reaction rules
end model
"""
    with pytest.raises(Exception):
        cpp.parse_string(incomplete_dup)

    valid_partial_delete = """begin model
begin molecule types
  A(x,y,s~u~p)
  B(x)
end molecule types
begin seed species
  A(x!1,y,s~u).B(x!1) 10
end seed species
begin reaction rules
  A(x!1,s~u).B(x!1) -> A(x!1,s~p).B(x!1) 1.0 DeleteMolecules
  A(x!+) -> B(x) 1.0 DeleteMolecules
end reaction rules
end model
"""
    parsed = cpp.parse_string(valid_partial_delete)
    assert len(parsed.reaction_rules) == 2


def test_r1_core_06_param_function_collision_resolution(tmp_path: Path) -> None:
    bng_cpp = _find_bng_cpp()
    bngl = tmp_path / "collision.bngl"
    bngl.write_text(
        """begin model
begin parameters
  a 5.0
end parameters
begin molecule types
  X()
  Y()
  Z()
end molecule types
begin seed species
  X() 1
end seed species
begin observables
  Molecules Y_obs Y()
  Molecules Z_obs Z()
end observables
begin functions
  a() = 20.0
end functions
begin reaction rules
  X() -> X() + Y() a
  X() -> X() + Z() a()
end reaction rules
end model
generate_network({overwrite=>1})
simulate_ode({t_end=>1.0, n_steps=>1})
""",
        encoding="utf-8",
    )
    proc = subprocess.run(
        [str(bng_cpp), bngl.as_posix(), "--outdir", tmp_path.as_posix()],
        capture_output=True,
        text=True,
        check=False,
    )
    assert proc.returncode == 0, proc.stderr + proc.stdout
    headers, rows = _read_table(tmp_path / "collision.gdat")
    y_idx = headers.index("Y_obs")
    z_idx = headers.index("Z_obs")
    assert math.isclose(rows[-1][y_idx], 5.0, rel_tol=1e-5)
    assert math.isclose(rows[-1][z_idx], 20.0, rel_tol=1e-5)


def test_r1_core_07_and_r1_ode_05_sat_mm_hill_zero_guards(tmp_path: Path) -> None:
    bng_cpp = _find_bng_cpp()
    bngl = tmp_path / "sat_mm_hill_guards.bngl"
    bngl.write_text(
        """begin model
begin parameters
  p_sat Sat(2.0, 0.0, 0.0)
  p_mm3 MM(2.0, 0.0, 0.0)
  p_mm4_zero MM(2.0, 0.0, 0.0, 5.0)
  p_mm4_sat MM(2.0, 0.0, 3.0, 5.0)
  p_hill Hill(2.0, 0.0, 2.0, 0.0)
end parameters
begin molecule types
  S()
  P_sat()
  P_mm3()
  P_mm4_z()
  P_mm4_s()
  P_hill()
  Dummy()
end molecule types
begin seed species
  Dummy() 1
end seed species
begin observables
  Molecules S_obs S()
  Molecules P_sat_obs P_sat()
  Molecules P_mm3_obs P_mm3()
  Molecules P_mm4_z_obs P_mm4_z()
  Molecules P_mm4_s_obs P_mm4_s()
  Molecules P_hill_obs P_hill()
end observables
begin reaction rules
  Dummy() -> Dummy() + P_sat() p_sat
  Dummy() -> Dummy() + P_mm3() p_mm3
  Dummy() -> Dummy() + P_mm4_z() p_mm4_zero
  Dummy() -> Dummy() + P_mm4_s() p_mm4_sat
  Dummy() -> Dummy() + P_hill() p_hill
  S() -> 0 Sat(2.0, 0.0)
end reaction rules
end model
generate_network({overwrite=>1})
simulate_ode({t_end=>1.0, n_steps=>1})
""",
        encoding="utf-8",
    )
    proc = subprocess.run(
        [str(bng_cpp), bngl.as_posix(), "--outdir", tmp_path.as_posix()],
        capture_output=True,
        text=True,
        check=False,
    )
    assert proc.returncode == 0, proc.stderr + proc.stdout
    headers, rows = _read_table(tmp_path / "sat_mm_hill_guards.gdat")
    vals = dict(zip(headers[1:], rows[-1][1:]))
    assert math.isclose(vals["P_sat_obs"], 0.0, abs_tol=1e-9)
    assert math.isclose(vals["P_mm3_obs"], 0.0, abs_tol=1e-9)
    assert math.isclose(vals["P_mm4_z_obs"], 0.0, abs_tol=1e-9)
    assert math.isclose(vals["P_mm4_s_obs"], 6.0, rel_tol=1e-5)
    assert math.isclose(vals["P_hill_obs"], 0.0, abs_tol=1e-9)
    assert math.isclose(vals["S_obs"], 0.0, abs_tol=1e-9)


def test_r1_core_08_short_circuit_and_nan_falsy(tmp_path: Path) -> None:
    bng_cpp = _find_bng_cpp()
    bngl = tmp_path / "nan_shortcircuit.bngl"
    bngl.write_text(
        """begin model
begin parameters
  p_and_sc 0 && (0/0)
  p_or_sc 1 || (0/0)
  p_nan_and (0/0) && 1
  p_and_nan 1 && (0/0)
  p_nan_or (0/0) || 0
  p_nan_or_1 (0/0) || 1
  p_if_nan if(0/0, 10, 20)
  p_not_nan !(0/0)
end parameters
begin molecule types
  D()
  O1()
  O2()
  O3()
  O4()
  O5()
  O6()
  O7()
  O8()
end molecule types
begin seed species
  D() 1
end seed species
begin observables
  Molecules O1_obs O1()
  Molecules O2_obs O2()
  Molecules O3_obs O3()
  Molecules O4_obs O4()
  Molecules O5_obs O5()
  Molecules O6_obs O6()
  Molecules O7_obs O7()
  Molecules O8_obs O8()
end observables
begin reaction rules
  D() -> D() + O1() 0 && (0/0)
  D() -> D() + O2() 1 || (0/0)
  D() -> D() + O3() (0/0) && 1
  D() -> D() + O4() 1 && (0/0)
  D() -> D() + O5() (0/0) || 0
  D() -> D() + O6() (0/0) || 1
  D() -> D() + O7() if(0/0, 10, 20)
  D() -> D() + O8() !(0/0)
end reaction rules
end model
generate_network({overwrite=>1})
simulate_ode({t_end=>1.0, n_steps=>1})
""",
        encoding="utf-8",
    )
    proc = subprocess.run(
        [str(bng_cpp), bngl.as_posix(), "--outdir", tmp_path.as_posix()],
        capture_output=True,
        text=True,
        check=False,
    )
    assert proc.returncode == 0, proc.stderr + proc.stdout
    headers, rows = _read_table(tmp_path / "nan_shortcircuit.gdat")
    vals = dict(zip(headers[1:], rows[-1][1:]))
    assert math.isclose(vals["O1_obs"], 0.0, abs_tol=1e-9)
    assert math.isclose(vals["O2_obs"], 1.0, rel_tol=1e-5)
    assert math.isclose(vals["O3_obs"], 0.0, abs_tol=1e-9)
    assert math.isclose(vals["O4_obs"], 0.0, abs_tol=1e-9)
    assert math.isclose(vals["O5_obs"], 0.0, abs_tol=1e-9)
    assert math.isclose(vals["O6_obs"], 1.0, rel_tol=1e-5)
    assert math.isclose(vals["O7_obs"], 20.0, rel_tol=1e-5)
    assert math.isclose(vals["O8_obs"], 1.0, rel_tol=1e-5)


def test_r1_core_09_corpus_01_05_syntax_compat(tmp_path: Path) -> None:
    bng_cpp = _find_bng_cpp()
    bngl = tmp_path / "syntax_compat.bngl"
    bngl.write_text(
        """begin protocol
  simulate_ode({sample_times=>[0.0, 0.25, 0.5,],})
end protocol
Begin model
begin parameters
  end 0.5
  time 2.0
end parameters
Begin molecules
  A()
  B()
End molecules
begin molecular types
  C()
end molecular types
begin seed species
  A() 10
end seed species
begin observables
  Molecules B_obs B()
end observables
begin functions
  method() = 3.0
end functions
begin reaction rules
  A() -> B() method() * end
end reaction rules
End model
generate_network({overwrite=>1})
simulate_protocol({prefix=>"syntax_compat"})
""",
        encoding="utf-8",
    )
    proc = subprocess.run(
        [str(bng_cpp), bngl.as_posix(), "--outdir", tmp_path.as_posix()],
        capture_output=True,
        text=True,
        check=False,
    )
    assert proc.returncode == 0, proc.stderr + proc.stdout
    headers, rows = _read_table(tmp_path / "syntax_compat.gdat")
    assert len(rows) == 3
    b_idx = headers.index("B_obs")
    assert rows[-1][b_idx] > 0.0


def test_r1_core_10_compartment_dimension_nesting() -> None:
    invalid_2d_in_2d = """begin model
begin compartments
  EC 3 10.0
  PM 2 1.0 EC
  INNER 2 0.5 PM
end compartments
begin molecule types
  A()
end molecule types
begin seed species
  @EC:A() 1
end seed species
end model
"""
    with pytest.raises(Exception, match="2D"):
        cpp.parse_string(invalid_2d_in_2d)

    valid_3d_in_3d = """begin model
begin compartments
  EC 3 10.0
  CYTO 3 5.0 EC
end compartments
begin molecule types
  A()
end molecule types
begin seed species
  @CYTO:A() 1
end seed species
end model
"""
    model = cpp.parse_string(valid_3d_in_3d)
    assert len(model.compartments) == 2


def test_r1_core_11_loose_actions_backslash_continuation(tmp_path: Path) -> None:
    bng_cpp = _find_bng_cpp()
    bngl = tmp_path / "loose_backslash.bngl"
    bngl.write_text(
        """begin model
begin molecule types
  A()
end molecule types
begin seed species
  A() 10
end seed species
begin observables
  Molecules A_obs A()
end observables
begin reaction rules
  A() -> 0 1.0
end reaction rules
generate_network({overwrite=>1})
simulate_ode({t_end=>0.5, \\
              n_steps=>2})
end model
""",
        encoding="utf-8",
    )
    proc = subprocess.run(
        [str(bng_cpp), bngl.as_posix(), "--outdir", tmp_path.as_posix()],
        capture_output=True,
        text=True,
        check=False,
    )
    assert proc.returncode == 0, proc.stderr + proc.stdout
    _, rows = _read_table(tmp_path / "loose_backslash.gdat")
    assert len(rows) == 3


def test_r1_corpus_02_deep_if_chain_allowed_but_deep_parens_blocked() -> None:
    depth = 360
    chain = "1"
    for idx in range(depth - 1, -1, -1):
        chain = f"if(t < {idx + 1}, {idx + 1}, {chain})"

    deep_if_bngl = f"""begin model
begin parameters
  t 0.5
  y {chain}
end parameters
begin molecule types
  A()
end molecule types
begin seed species
  A() y
end seed species
end model
"""
    model = cpp.parse_string(deep_if_bngl)
    assert len(model.parameter_list) == 2

    nested_parens = "(" * 350 + "1" + ")" * 350
    dos_bngl = f"""begin model
begin parameters
  bad {nested_parens}
end parameters
end model
"""
    with pytest.raises(Exception, match="nesting depth"):
        cpp.parse_string(dos_bngl)

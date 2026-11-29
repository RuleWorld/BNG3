"""Round 1 regression tests for ODE/events, ActionDispatch, CLI BatchRunner, and security confinement."""

from __future__ import annotations

import math
import os
import shutil
import struct
import subprocess
from pathlib import Path

import numpy as np
import pytest
from _extdep import require_extension

require_extension()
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
    for name in ("bng_cpp.exe", "bng_cpp"):
        found = shutil.which(name)
        if found is not None:
            return Path(found)
    raise AssertionError("bng_cpp CLI binary not found")


def _run_bng_cpp(args: list[str], cwd: Path) -> subprocess.CompletedProcess[str]:
    return subprocess.run(
        [str(_find_bng_cpp()), *args],
        cwd=str(cwd),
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
# R1-ODE-01, R1-ODE-02, R1-ODE-03: Event root derivatives and IDA zero-roots
# ---------------------------------------------------------------------------


def test_r1_ode_01_conjunctive_strict_trigger_derivative_at_tstart(
    tmp_path: Path,
) -> None:
    """R1-ODE-01: Conjunctive strict trigger (t > 0 && A_obs > 10) at tStart=0.

    Even though A_obs - 10 == 0 with positive derivative +1 at tStart=0,
    the tied minimum surface across conjuncts must track min(d/dt lhs - rhs)
    rather than picking t - 0 solely on equal difference.
    """
    bngl = tmp_path / "r1_ode_01.bngl"
    bngl.write_text(
        """begin model
begin molecule types
  A()
  Flag()
end molecule types
begin seed species
  A() 10
  Flag() 0
end seed species
begin observables
  Molecules A_obs A()
  Molecules Flag_obs Flag()
end observables
begin reaction rules
  0 -> A() 1
end reaction rules
begin bng3_events version 1
  event "e_conj"
    trigger: (time > 0) && (A_obs > 10)
    initial_value: false
    persistent: true
    use_values_from_trigger_time: true
    assignment: Flag_obs = 1
  end event
end bng3_events
end model
begin actions
  simulate({method=>"ode", t_end=>1, n_steps=>4, prefix=>"out"})
end actions
""",
        encoding="utf-8",
    )
    proc = _run_bng_cpp([str(bngl)], tmp_path)
    assert proc.returncode == 0, proc.stderr + proc.stdout
    _, rows = _read_table(tmp_path / "out.gdat")
    assert rows[-1][2] == pytest.approx(1.0)


def test_r1_ode_02_user_function_derivative_in_event_trigger(tmp_path: Path) -> None:
    """R1-ODE-02: eventSideDerivative must expand user-defined functions."""
    bngl = tmp_path / "r1_ode_02.bngl"
    bngl.write_text(
        """begin model
begin parameters
  k 1
end parameters
begin molecule types
  A()
  Flag()
end molecule types
begin seed species
  A() 10
  Flag() 0
end seed species
begin observables
  Molecules A_obs A()
  Molecules Flag_obs Flag()
end observables
begin functions
  excess() = A_obs - 10
end functions
begin reaction rules
  0 -> A() k
end reaction rules
begin bng3_events version 1
  event "e_fn"
    trigger: excess() > 0
    initial_value: false
    persistent: true
    use_values_from_trigger_time: true
    assignment: Flag_obs = 1
  end event
end bng3_events
end model
begin actions
  simulate({method=>"ode", t_end=>1, n_steps=>4, prefix=>"out"})
end actions
""",
        encoding="utf-8",
    )
    proc = _run_bng_cpp([str(bngl)], tmp_path)
    assert proc.returncode == 0, proc.stderr + proc.stdout
    _, rows = _read_table(tmp_path / "out.gdat")
    assert rows[-1][2] == pytest.approx(1.0)


def test_r1_ode_03_ida_initially_zero_strict_trigger_with_zero_derivative(
    tmp_path: Path,
) -> None:
    """R1-ODE-03: IDA must handle strict triggers with diff==0 and deriv==0 at tStart."""
    bngl = tmp_path / "r1_ode_03.bngl"
    bngl.write_text(
        """begin model
begin molecule types
  A()
  B()
  Z()
  Flag()
end molecule types
begin seed species
  A() 0
  B() 0
  Z() 0
  Flag() 0
end seed species
begin observables
  Molecules A_obs A()
  Molecules B_obs B()
  Molecules Z_obs Z()
  Molecules Flag_obs Flag()
end observables
begin reaction rules
  0 -> A() 1
  A() -> B() 1
end reaction rules
begin bng3_events version 1
  event "e_zero_deriv"
    trigger: Z_obs > 0
    initial_value: false
    persistent: true
    use_values_from_trigger_time: false
    assignment: Flag_obs = Flag_obs + 1
  end event
  event "e_initially_zero_stay_false"
    trigger: B_obs > 0
    initial_value: false
    persistent: true
    use_values_from_trigger_time: false
    assignment: Flag_obs = Flag_obs + 2
  end event
end bng3_events
end model
""",
        encoding="utf-8",
    )
    model = cpp.parse_file(str(bngl))
    net = cpp.generate_network(model)
    # Z_obs tracks B_obs algebraically (at t=0, B_obs=0 and dB/dt=A_obs=0).
    res = cpp.simulate_ode(
        model,
        net,
        t_end=2.0,
        n_steps=20,
        algebraic_rules=[("Z_obs", "Z_obs - B_obs")],
    )
    flag_vals = np.asarray(res["observables"]["Flag_obs"], dtype=float)
    assert flag_vals[-1] == pytest.approx(3.0)


# ---------------------------------------------------------------------------
# R1-ODE-04: 4-argument MM(kcat, Km, St, Et) in reaction rules preserves Et
# ---------------------------------------------------------------------------


def test_r1_ode_04_explicit_4arg_mm_preserves_et(tmp_path: Path) -> None:
    """R1-ODE-04: Explicit 4-arg MM(kcat, Km, St, Et) must not drop Et."""
    bngl = tmp_path / "r1_ode_04.bngl"
    # kcat=2, Km=1, St=100, Et=3 -> constant production rate MM(2, 1, 100, 3)
    # With Et=3 preserved: b = 100 - 3 + 1 = 98, q = sqrt(98^2 + 4*3*1) ~= 98.0612,
    # S = 2*100*1 / (98.0612 + 98) ~= 1.01999, C = St - S (wait S_free ~ St - Et = 97.0297),
    # actually: MM(kcat,Km,St,Et) = kcat*Et*S/(Km+S) ~= 2 * 3 * 97.03 / 98.03 ~= 5.9388.
    # Dropping Et (Sat(2, 1, 100)) would yield 2 * 100 / 101 = 1.9802.
    bngl.write_text(
        """begin model
begin molecule types
  P()
end molecule types
begin seed species
  P() 0
end seed species
begin observables
  Molecules P_obs P()
end observables
begin reaction rules
  0 -> P() MM(2, 1, 100, 3)
end reaction rules
end model
begin actions
  generate_network({overwrite=>1})
  simulate({method=>"ode", t_end=>1, n_steps=>2, prefix=>"mm4"})
end actions
""",
        encoding="utf-8",
    )
    proc = _run_bng_cpp([str(bngl)], tmp_path)
    assert proc.returncode == 0, proc.stderr + proc.stdout
    _, rows = _read_table(tmp_path / "mm4.gdat")
    b = 100.0 - 1.0 - 3.0
    q = math.sqrt(b * b + 4.0 * 100.0 * 1.0)
    s = 0.5 * (b + q)
    expected_rate = 2.0 * 3.0 * s / (1.0 + s)
    assert rows[-1][1] == pytest.approx(expected_rate, rel=1e-6)


# ---------------------------------------------------------------------------
# R1-ODE-06 & R1-ODE-07: SimulationSession isolation and resetConcentrations()
# ---------------------------------------------------------------------------


@pytest.mark.parametrize(
    "mid_action", ["parameter_scan", "LinearParameterSensitivity", "bifurcate"]
)
def test_r1_ode_06_scans_and_sensitivity_preserve_simulation_session(
    tmp_path: Path, mid_action: str
) -> None:
    """R1-ODE-06: parameter_scan, LinearParameterSensitivity, bifurcate preserve session."""
    if mid_action == "parameter_scan":
        action_call = (
            'parameter_scan({parameter=>"k", par_min=>1, par_max=>2, n_scan_pts=>2, '
            'method=>"ode", t_end=>1, n_steps=>2, prefix=>"mid"})'
        )
    elif mid_action == "LinearParameterSensitivity":
        action_call = (
            "LinearParameterSensitivity({t_end=>1, n_steps=>2, bump=>5, "
            'init_equil=>0, re_equil=>0, prefix=>"mid"})'
        )
    else:
        action_call = (
            'bifurcate({parameter=>"k", par_min=>1, par_max=>2, n_scan_pts=>2, '
            't_end=>1, n_steps=>2, prefix=>"mid"})'
        )

    bngl = tmp_path / f"r1_ode_06_{mid_action}.bngl"
    bngl.write_text(
        f"""begin model
begin parameters
  k 1
end parameters
begin molecule types
  A()
  Flag()
end molecule types
begin seed species
  A() 10
  Flag() 0
end seed species
begin observables
  Molecules A_obs A()
  Molecules Flag_obs Flag()
end observables
begin reaction rules
  A() -> 0 k
end reaction rules
begin bng3_events version 1
  event "e1"
    trigger: time >= 0.5
    initial_value: false
    persistent: true
    use_values_from_trigger_time: true
    assignment: k = 5
    assignment: Flag_obs = 1
  end event
end bng3_events
end model
begin actions
  simulate({{method=>"ode", t_end=>1, n_steps=>2, prefix=>"seg1"}})
  {action_call}
  simulate({{method=>"ode", continue=>1, t_end=>2, n_steps=>2, prefix=>"seg2"}})
end actions
""",
        encoding="utf-8",
    )
    proc = _run_bng_cpp([str(bngl)], tmp_path)
    assert proc.returncode == 0, proc.stderr + proc.stdout
    _, rows = _read_table(tmp_path / "seg2.gdat")
    # At t=0.5, k became 5; seg1 ends at t=1 with 10*exp(-0.5 - 2.5)=10*exp(-3);
    # seg2 must continue from t=1..2 with preserved k=5 -> 10*exp(-0.5 - 7.5)=10*exp(-8).
    assert rows[0][0] >= 1.0
    assert rows[-1][0] == pytest.approx(2.0)
    assert rows[-1][1] == pytest.approx(10.0 * math.exp(-8.0), rel=1e-5)


def test_r1_ode_07_top_level_reset_concentrations_resets_session_and_tstart(
    tmp_path: Path,
) -> None:
    """R1-ODE-07: Top-level resetConcentrations() resets session event params and t_start."""
    bngl = tmp_path / "r1_ode_07.bngl"
    bngl.write_text(
        """begin model
begin parameters
  k 1
end parameters
begin molecule types
  A()
  Flag()
end molecule types
begin seed species
  A() 10
  Flag() 0
end seed species
begin observables
  Molecules A_obs A()
  Molecules Flag_obs Flag()
end observables
begin reaction rules
  A() -> 0 k
end reaction rules
begin bng3_events version 1
  event "e1"
    trigger: A_obs < 8
    initial_value: false
    persistent: true
    use_values_from_trigger_time: true
    assignment: k = 10
    assignment: Flag_obs = 1
  end event
end bng3_events
end model
begin actions
  simulate({method=>"ode", t_end=>1, n_steps=>2, prefix=>"run1"})
  resetConcentrations()
  simulate({method=>"ode", t_end=>2, n_steps=>2, continue=>1, prefix=>"run2"})
end actions
""",
        encoding="utf-8",
    )
    proc = _run_bng_cpp([str(bngl)], tmp_path)
    assert proc.returncode == 0, proc.stderr + proc.stdout
    _, rows1 = _read_table(tmp_path / "run1.gdat")
    _, rows2 = _read_table(tmp_path / "run2.gdat")
    # run2 starts cleanly at t=0 with reset concentrations (10, 0) and reset k=1;
    # at t=1 it crosses A_obs < 8 cleanly just like run1, NOT starting at t=1 with stale k=10.
    assert rows2[0][0] == pytest.approx(0.0)
    assert rows2[0][1] == pytest.approx(10.0)
    assert rows2[0][2] == pytest.approx(0.0)
    assert rows2[1][0] == pytest.approx(1.0)
    assert rows2[1][1] == pytest.approx(rows1[2][1], rel=1e-5)


# ---------------------------------------------------------------------------
# R1-ODE-08 & R1-ODE-09: DDE sourceRateExpr and setParameter crossing events
# ---------------------------------------------------------------------------


def test_r1_ode_08_dde_local_function_and_arrhenius_set_parameter_continue(
    tmp_path: Path,
) -> None:
    """R1-ODE-08: DDE from LocalFunction and Arrhenius keeps historical rate after setParameter."""
    for label, extra_blocks, rule_expr, mut_param, mut_value in (
        (
            "localfn",
            "begin functions\n  r_prod(x) = k_prod\nend functions",
            "R1: %x:A() -> B() r_prod(x) delay=0.5",
            "k_prod",
            0,
        ),
        (
            "arrh",
            "begin energy patterns\n  B() G\nend energy patterns",
            "R1: A() -> B() Arrhenius(phi, Ea0) delay=0.5",
            "Ea0",
            100,
        ),
    ):
        bngl = tmp_path / f"r1_ode_08_{label}.bngl"
        bngl.write_text(
            f"""begin model
begin parameters
  k_prod 1
  phi 0.5
  Ea0 0.0
  G 0.0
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
  Molecules A_obs A()
  Molecules B_obs B()
end observables
{extra_blocks}
begin reaction rules
  {rule_expr}
end reaction rules
end model
begin actions
  generate_network({{overwrite=>1}})
  simulate({{method=>"ode", t_end=>0.5, n_steps=>5, prefix=>"seg_{label}"}})
  setParameter("{mut_param}", {mut_value})
  simulate({{method=>"ode", continue=>1, t_end=>1.0, n_steps=>5, prefix=>"seg_{label}"}})
end actions
""",
            encoding="utf-8",
        )
        proc = _run_bng_cpp([str(bngl)], tmp_path)
        assert proc.returncode == 0, proc.stderr + proc.stdout
        _, rows = _read_table(tmp_path / f"seg_{label}.gdat")
        expected_b = 100.0 * (1.0 - math.exp(-0.5))
        assert rows[-1][2] == pytest.approx(expected_b, rel=1e-4)


def test_r1_ode_09_continue_after_set_parameter_fires_crossed_native_event(
    tmp_path: Path,
) -> None:
    """R1-ODE-09: setParameter crossing trigger between phases fires event on continue=>1."""
    bngl = tmp_path / "r1_ode_09.bngl"
    bngl.write_text(
        """begin model
begin parameters
  thresh 100
end parameters
begin molecule types
  A()
  Flag()
end molecule types
begin seed species
  A() 10
  Flag() 0
end seed species
begin observables
  Molecules A_obs A()
  Molecules Flag_obs Flag()
end observables
begin reaction rules
  0 -> A() 1
end reaction rules
begin bng3_events version 1
  event "e_thresh"
    trigger: A_obs > thresh
    initial_value: false
    persistent: true
    use_values_from_trigger_time: true
    assignment: Flag_obs = 1
  end event
end bng3_events
end model
begin actions
  simulate({method=>"ode", t_end=>0.5, n_steps=>1, prefix=>"seg"})
  setParameter("thresh", 5)
  simulate({method=>"ode", continue=>1, t_end=>2.0, n_steps=>3, prefix=>"seg"})
end actions
""",
        encoding="utf-8",
    )
    proc = _run_bng_cpp([str(bngl)], tmp_path)
    assert proc.returncode == 0, proc.stderr + proc.stdout
    _, rows = _read_table(tmp_path / "seg.gdat")
    assert rows[1][2] == pytest.approx(0.0)
    assert rows[2][2] == pytest.approx(1.0)
    assert rows[-1][2] == pytest.approx(1.0)


# ---------------------------------------------------------------------------
# R1-ODE-10, R1-ODE-11, R1-ODE-12, R1-ODE-13: Seed, binary append, SSA fns/steps
# ---------------------------------------------------------------------------


def test_r1_ode_10_ode_seed_forwarded_for_deterministic_event_tie_breaking(
    tmp_path: Path,
) -> None:
    """R1-ODE-10: simulate({method=>'ode', seed=>...}) must break event ties deterministically."""
    bngl = tmp_path / "r1_ode_10.bngl"
    bngl.write_text(
        """begin model
begin molecule types
  Flag()
end molecule types
begin seed species
  Flag() 0
end seed species
begin observables
  Molecules Flag_obs Flag()
end observables
begin reaction rules
end reaction rules
begin bng3_events version 1
  event "e1"
    trigger: time >= 0.5
    initial_value: false
    persistent: true
    use_values_from_trigger_time: true
    assignment: Flag_obs = 1
  end event
  event "e2"
    trigger: time >= 0.5
    initial_value: false
    persistent: true
    use_values_from_trigger_time: true
    assignment: Flag_obs = 2
  end event
end bng3_events
end model
begin actions
  simulate({method=>"ode", t_end=>1, n_steps=>2, seed=>42, prefix=>"run"})
end actions
""",
        encoding="utf-8",
    )
    observed = []
    for i in range(5):
        sub = tmp_path / f"r{i}"
        sub.mkdir()
        proc = _run_bng_cpp(["--outdir", str(sub), str(bngl)], tmp_path)
        assert proc.returncode == 0, proc.stderr + proc.stdout
        _, rows = _read_table(sub / "run.gdat")
        observed.append(rows[-1][1])
    assert len(set(observed)) == 1


def test_r1_ode_11_binary_output_continue_appends_without_duplicate_tstart(
    tmp_path: Path,
) -> None:
    """R1-ODE-11: binary_output=>1 + continue=>1 appends and skips duplicate t_start."""
    bngl = tmp_path / "r1_ode_11.bngl"
    bngl.write_text(
        """begin model
begin molecule types
  A()
end molecule types
begin seed species
  A() 100
end seed species
begin observables
  Molecules A_obs A()
end observables
begin reaction rules
  A() -> 0 1
end reaction rules
end model
begin actions
  generate_network({overwrite=>1})
  simulate({method=>"ode", t_end=>1, n_steps=>2, binary_output=>1, prefix=>"bin"})
  simulate({method=>"ode", continue=>1, t_end=>2, n_steps=>2, binary_output=>1, prefix=>"bin"})
end actions
""",
        encoding="utf-8",
    )
    proc = _run_bng_cpp([str(bngl)], tmp_path)
    assert proc.returncode == 0, proc.stderr + proc.stdout
    raw = (tmp_path / "bin.gdat").read_bytes()
    # 5 rows (t=0.0, 0.5, 1.0, 1.5, 2.0) * 2 columns (time, A_obs) * 4-byte float = 40 bytes.
    assert len(raw) == 40
    vals = struct.unpack("<10f", raw)
    times = vals[0::2]
    assert times == pytest.approx([0.0, 0.5, 1.0, 1.5, 2.0], abs=1e-6)


def test_r1_ode_12_ssa_print_functions_and_python_result_functions_reflect_events(
    tmp_path: Path,
) -> None:
    """R1-ODE-12: SSA event parameter mutations appear in .gdat functions and Python res['functions']."""
    bngl = tmp_path / "r1_ode_12.bngl"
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
  Molecules A_obs A()
end observables
begin functions
  fk() = k
end functions
begin reaction rules
  A() -> 0 0
end reaction rules
begin bng3_events version 1
  event "e_param"
    trigger: time >= 0.5
    initial_value: false
    persistent: true
    use_values_from_trigger_time: true
    assignment: k = 5
  end event
end bng3_events
end model
begin actions
  simulate({method=>"ssa", t_end=>1, n_steps=>2, print_functions=>1, seed=>1, prefix=>"ssa_fn"})
end actions
""",
        encoding="utf-8",
    )
    proc = _run_bng_cpp([str(bngl)], tmp_path)
    assert proc.returncode == 0, proc.stderr + proc.stdout
    headers, rows = _read_table(tmp_path / "ssa_fn.gdat")
    assert "fk" in headers
    fk_col = headers.index("fk")
    assert rows[0][fk_col] == pytest.approx(1.0)
    assert rows[1][fk_col] == pytest.approx(5.0)
    assert rows[2][fk_col] == pytest.approx(5.0)

    model = cpp.parse_file(str(bngl))
    net = cpp.generate_network(model)
    py_res = cpp.simulate_ssa(model, net, t_end=1.0, n_steps=2, seed=1)
    assert "functions" in py_res
    assert np.asarray(py_res["functions"]["fk"], dtype=float) == pytest.approx(
        [1.0, 5.0, 5.0]
    )


def test_r1_ode_13_ssa_output_step_interval_no_spurious_event_rows(
    tmp_path: Path,
) -> None:
    """R1-ODE-13: output_step_interval>0 must not emit extra rows on event wakeups."""
    bngl = tmp_path / "r1_ode_13.bngl"
    bngl.write_text(
        """begin model
begin molecule types
  A()
  Flag()
end molecule types
begin seed species
  A() 10
  Flag() 0
end seed species
begin observables
  Molecules A_obs A()
  Molecules Flag_obs Flag()
end observables
begin reaction rules
  A() -> 0 1
end reaction rules
begin bng3_events version 1
  event "e1"
    trigger: time >= 0.01
    initial_value: false
    persistent: true
    use_values_from_trigger_time: true
    assignment: Flag_obs = 1
  end event
  event "e2"
    trigger: time >= 0.02
    initial_value: false
    persistent: true
    use_values_from_trigger_time: true
    assignment: Flag_obs = 2
  end event
  event "e3"
    trigger: time >= 5.0
    initial_value: false
    persistent: true
    use_values_from_trigger_time: true
    assignment: Flag_obs = 3
  end event
end bng3_events
end model
begin actions
  simulate({method=>"ssa", t_end=>5, output_step_interval=>5, seed=>1, prefix=>"step5"})
end actions
""",
        encoding="utf-8",
    )
    proc = _run_bng_cpp([str(bngl)], tmp_path)
    assert proc.returncode == 0, proc.stderr + proc.stdout
    _, rows = _read_table(tmp_path / "step5.gdat")
    # 10 reactions with output_step_interval=5 -> steps 0, 5 (A_obs=5), 10 (A_obs=0),
    # plus final t_end=5.0 row -> 4 rows total (NOT 6 rows including t=0.01, t=0.02).
    assert len(rows) == 4
    assert [row[1] for row in rows] == pytest.approx([10.0, 5.0, 0.0, 0.0])


# ---------------------------------------------------------------------------
# R1-CORPUS-04: Stiff sparse=>1 ODE converges cleanly via dense fallback
# ---------------------------------------------------------------------------


def test_r1_corpus_04_stiff_sparse_ode_converges_via_dense_fallback(
    tmp_path: Path,
) -> None:
    """R1-CORPUS-04: Stiff Robertson model with sparse=>1 must converge cleanly."""
    bngl = tmp_path / "r1_corpus_04.bngl"
    bngl.write_text(
        """begin model
begin molecule types
  A()
  B()
  C()
end molecule types
begin seed species
  A() 1.0
  B() 0.0
  C() 0.0
end seed species
begin observables
  Molecules A_obs A()
  Molecules B_obs B()
  Molecules C_obs C()
end observables
begin reaction rules
  A() -> B() 0.04
  B() + B() -> B() + C() 3e7
  B() + C() -> A() + C() 1e4
end reaction rules
end model
begin actions
  generate_network({overwrite=>1})
  simulate_ode({t_end=>1000, n_steps=>10, sparse=>1, prefix=>"robertson_sparse"})
  resetConcentrations()
  simulate_ode({t_end=>1000, n_steps=>10, sparse=>0, prefix=>"robertson_dense"})
end actions
""",
        encoding="utf-8",
    )
    proc = _run_bng_cpp([str(bngl)], tmp_path)
    assert proc.returncode == 0, proc.stderr + proc.stdout
    _, rows_sparse = _read_table(tmp_path / "robertson_sparse.gdat")
    _, rows_dense = _read_table(tmp_path / "robertson_dense.gdat")
    assert np.asarray(rows_sparse) == pytest.approx(
        np.asarray(rows_dense), rel=1e-5, abs=1e-8
    )
    total_end = rows_sparse[-1][1] + rows_sparse[-1][2] + rows_sparse[-1][3]
    assert total_end == pytest.approx(1.0, rel=1e-6)


# ---------------------------------------------------------------------------
# R1-NFNEXT-01 & R1-NFNEXT-04: NFnext concentration state tracking & save/reset
# ---------------------------------------------------------------------------


def test_r1_nfnext_01_add_concentration_uses_live_stage_without_explicit_get_final_state(
    tmp_path: Path,
) -> None:
    """R1-NFNEXT-01: addConcentration after nfnext must read live *nfnextStage."""
    bngl = tmp_path / "r1_nfnext_01.bngl"
    bngl.write_text(
        """begin model
begin parameters
  k 1.0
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
  A() -> 0 k
end reaction rules
end model
begin actions
  simulate({method=>"nfnext", t_end=>1.0, n_steps=>1, seed=>1, prefix=>"s1"})
  setConcentration("A()", 100)
  simulate({method=>"nfnext", continue=>1, t_end=>3.0, n_steps=>2, seed=>2, prefix=>"s2"})
  addConcentration("A()", 10)
  simulate({method=>"nfnext", continue=>1, t_end=>5.0, n_steps=>2, seed=>3, prefix=>"s3"})
end actions
""",
        encoding="utf-8",
    )
    proc = _run_bng_cpp([str(bngl)], tmp_path)
    assert proc.returncode == 0, proc.stderr + proc.stdout
    _, rows_s2 = _read_table(tmp_path / "s2.gdat")
    _, rows_s3 = _read_table(tmp_path / "s3.gdat")
    assert rows_s3[0][1] == pytest.approx(rows_s2[-1][1] + 10.0)


def test_r1_nfnext_04_save_and_reset_concentrations_preserve_nfnext_state_and_continue(
    tmp_path: Path,
) -> None:
    """R1-NFNEXT-04: saveConcentrations/resetConcentrations preserves NFnext state and continue=>1."""
    bngl = tmp_path / "r1_nfnext_04.bngl"
    bngl.write_text(
        """begin model
begin molecule types
  A()
end molecule types
begin seed species
  A() 50
end seed species
begin observables
  Molecules Atot A()
end observables
begin reaction rules
  A() -> 0 1.0
end reaction rules
end model
begin actions
  simulate({method=>"nfnext", t_end=>1.6094, n_steps=>2, seed=>1, prefix=>"s1"})
  saveConcentrations("mid")
  simulate({method=>"nfnext", continue=>1, t_end=>4.0, n_steps=>2, seed=>2, prefix=>"s2"})
  resetConcentrations("mid")
  simulate({method=>"nfnext", t_end=>1.0, n_steps=>1, seed=>3, prefix=>"s3_reseed"})
  resetConcentrations("mid")
  simulate({method=>"nfnext", continue=>1, t_end=>3.0, n_steps=>1, seed=>4, prefix=>"s4_cont"})
end actions
""",
        encoding="utf-8",
    )
    proc = _run_bng_cpp([str(bngl)], tmp_path)
    assert proc.returncode == 0, proc.stderr + proc.stdout
    _, rows_s1 = _read_table(tmp_path / "s1.gdat")
    _, rows_s3 = _read_table(tmp_path / "s3_reseed.gdat")
    _, rows_s4 = _read_table(tmp_path / "s4_cont.gdat")
    mid_val = rows_s1[-1][1]
    assert mid_val < 30.0
    assert rows_s3[0][1] == pytest.approx(mid_val)
    assert rows_s4[0][0] == pytest.approx(1.6094, rel=1e-5)
    assert rows_s4[0][1] == pytest.approx(mid_val)


# ---------------------------------------------------------------------------
# R1-NFCORE-01: Compartmentalized seedAmountOverrides in NFcore
# ---------------------------------------------------------------------------


def test_r1_nfcore_01_compartmentalized_seed_overrides_in_nfcore(
    tmp_path: Path,
) -> None:
    """R1-NFCORE-01: After ODE + resetConcentrations(), NFcore preserves compartmentalized seed counts."""
    bngl = tmp_path / "r1_nfcore_01.bngl"
    bngl.write_text(
        """begin model
begin parameters
  V_ec 2.0
  V_cp 5.0
end parameters
begin molecule types
  A(b)
  B(a)
end molecule types
begin compartments
  EC 3 V_ec
  PM 2 1.0 EC
  CP 3 V_cp PM
end compartments
begin seed species
  @EC:A(b!1).B(a!1) 100
  @CP:A(b) 25
end seed species
begin observables
  Molecules A_ec @EC:A()
  Molecules A_cp @CP:A()
end observables
begin reaction rules
  @EC:A(b!1).B(a!1) -> @EC:A(b!1).B(a!1) 0
end reaction rules
end model
begin actions
  simulate({method=>"ode", t_end=>0.2, n_steps=>1, prefix=>"ode_out"})
  resetConcentrations()
  simulate({method=>"nfcore", t_end=>0.2, n_steps=>1, prefix=>"nf_out", seed=>1})
end actions
""",
        encoding="utf-8",
    )
    proc = _run_bng_cpp([str(bngl)], tmp_path)
    assert proc.returncode == 0, proc.stderr + proc.stdout
    _, rows = _read_table(tmp_path / "nf_out.gdat")
    assert rows[0][1] == pytest.approx(100.0)
    assert rows[0][2] == pytest.approx(25.0)


# ---------------------------------------------------------------------------
# R1-SEC-01, R1-SEC-02, R1-SEC-03, R1-IO-11: Confinement, --outdir, --parallel
# ---------------------------------------------------------------------------


def test_r1_sec_01_outdir_symlink_confinement_on_extension_appended_outputs(
    tmp_path: Path,
) -> None:
    """R1-SEC-01: Extension-appended outputs (.gdat/.species/etc.) cannot escape --outdir via symlink."""
    outdir = tmp_path / "outdir"
    outside = tmp_path / "outside"
    outdir.mkdir()
    outside.mkdir()
    os.symlink(outside / "leak.gdat", outdir / "escape.gdat")
    os.symlink(outside / "leak.species", outdir / "sp_escape.species")

    bngl_gdat = tmp_path / "sec01_gdat.bngl"
    bngl_gdat.write_text(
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
  A() -> 0 1
end reaction rules
end model
begin actions
  generate_network({overwrite=>1})
  simulate({method=>"ode", t_end=>1, n_steps=>1, prefix=>"escape"})
end actions
""",
        encoding="utf-8",
    )
    proc_gdat = _run_bng_cpp(["--outdir", str(outdir), str(bngl_gdat)], tmp_path)
    assert proc_gdat.returncode != 0
    assert "escape" in (proc_gdat.stderr + proc_gdat.stdout).lower()
    assert not (outside / "leak.gdat").exists()

    bngl_sp = tmp_path / "sec01_sp.bngl"
    bngl_sp.write_text(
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
  A() -> 0 1
end reaction rules
end model
begin actions
  simulate({method=>"nfnext", t_end=>1, n_steps=>1, seed=>1, prefix=>"sp_escape"})
end actions
""",
        encoding="utf-8",
    )
    proc_sp = _run_bng_cpp(["--outdir", str(outdir), str(bngl_sp)], tmp_path)
    assert proc_sp.returncode != 0
    assert not (outside / "leak.species").exists()


def test_r1_sec_02_input_confinement_allow_external_reads_and_redaction(
    tmp_path: Path,
) -> None:
    """R1-SEC-02: Input reads cannot escape model dir by default, allow opt-in, and redact contents."""
    model_dir = tmp_path / "model_dir"
    secret_dir = tmp_path / "secret_dir"
    model_dir.mkdir()
    secret_dir.mkdir()

    secret_tfun = secret_dir / "secret_tfun.dat"
    secret_tfun.write_text("SECRET_MARKER_TOKEN_XYZ 42\n", encoding="utf-8")
    secret_rnf = secret_dir / "secret.rnf"
    secret_rnf.write_text("RNF_SECRET_LINE_ABC\n", encoding="utf-8")

    bngl_tfun = model_dir / "sec02_tfun.bngl"
    bngl_tfun.write_text(
        """begin model
begin molecule types
  A()
end molecule types
begin seed species
  A() 1
end seed species
begin observables
  Molecules A_obs A()
end observables
begin functions
  f(x) = tfun("../secret_dir/secret_tfun.dat", x)
end functions
begin reaction rules
  0 -> A() f(time)
end reaction rules
end model
begin actions
  generate_network({overwrite=>1})
  simulate({method=>"ode", t_end=>1, n_steps=>1})
end actions
""",
        encoding="utf-8",
    )
    proc_blocked = _run_bng_cpp([str(bngl_tfun)], tmp_path)
    assert proc_blocked.returncode != 0
    combined = proc_blocked.stderr + proc_blocked.stdout
    assert "SECRET_MARKER_TOKEN_XYZ" not in combined

    # Opt-in allows external read (still redacts bad numeric content if malformed).
    ext_tfun = secret_dir / "valid_tfun.dat"
    ext_tfun.write_text("0.0 2.0\n2.0 2.0\n", encoding="utf-8")
    bngl_tfun_ok = model_dir / "sec02_tfun_ok.bngl"
    bngl_tfun_ok.write_text(
        f"""begin model
begin molecule types
  A()
end molecule types
begin seed species
  A() 0
end seed species
begin observables
  Molecules A_obs A()
end observables
begin functions
  f(x) = tfun("{ext_tfun.as_posix()}", x)
end functions
begin reaction rules
  0 -> A() f(time)
end reaction rules
end model
begin actions
  generate_network({{overwrite=>1}})
  simulate({{method=>"ode", t_end=>1, n_steps=>1, prefix=>"ext_ok"}})
end actions
""",
        encoding="utf-8",
    )
    proc_default_blocked = _run_bng_cpp([str(bngl_tfun_ok)], model_dir)
    assert proc_default_blocked.returncode != 0
    proc_allowed = _run_bng_cpp(
        ["--allow-external-reads", str(bngl_tfun_ok)], model_dir
    )
    assert proc_allowed.returncode == 0, proc_allowed.stderr + proc_allowed.stdout

    # Local malformed tfun / rnf must never echo raw secret lines in errors.
    local_bad_tfun = model_dir / "bad_local.dat"
    local_bad_tfun.write_text("CANARY_RAW_TFUN_SECRET 1\n", encoding="utf-8")
    bngl_bad_tfun = model_dir / "bad_tfun.bngl"
    bngl_bad_tfun.write_text(
        """begin model
begin molecule types
  A()
end molecule types
begin seed species
  A() 0
end seed species
begin observables
  Molecules A_obs A()
end observables
begin functions
  f(x) = tfun("bad_local.dat", x)
end functions
begin reaction rules
  0 -> A() f(time)
end reaction rules
end model
begin actions
  generate_network({overwrite=>1})
  simulate({method=>"ode", t_end=>1, n_steps=>1})
end actions
""",
        encoding="utf-8",
    )
    proc_bad_tfun = _run_bng_cpp([str(bngl_bad_tfun)], model_dir)
    assert proc_bad_tfun.returncode != 0
    assert "CANARY_RAW_TFUN_SECRET" not in (proc_bad_tfun.stderr + proc_bad_tfun.stdout)

    bngl_rnf = model_dir / "sec02_rnf.bngl"
    bngl_rnf.write_text(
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
  A() -> 0 1
end reaction rules
end model
begin actions
  simulate({method=>"nfcore", t_end=>1, n_steps=>1, param=>"-rnf ../secret_dir/secret.rnf"})
end actions
""",
        encoding="utf-8",
    )
    proc_rnf = _run_bng_cpp([str(bngl_rnf)], model_dir)
    assert proc_rnf.returncode != 0
    assert "RNF_SECRET_LINE_ABC" not in (proc_rnf.stderr + proc_rnf.stdout)


def test_r1_sec_03_outdir_preserves_source_dir_for_relative_inputs(
    tmp_path: Path,
) -> None:
    """R1-SEC-03 & R1-IO-11: --outdir and --parallel resolve relative companion files from source dir."""
    src_dir = tmp_path / "src_model"
    out_dir = tmp_path / "out_dir"
    par_dir = tmp_path / "par_dir"
    src_dir.mkdir()
    out_dir.mkdir()
    par_dir.mkdir()

    (src_dir / "rate_table.dat").write_text("0.0 3.0\n2.0 3.0\n", encoding="utf-8")
    (src_dir / "extra_params.bngl").write_text(
        "begin parameters\n  extra_k 1\nend parameters\n", encoding="utf-8"
    )
    bngl = src_dir / "rel_inputs.bngl"
    bngl.write_text(
        """begin model
begin molecule types
  A()
end molecule types
begin seed species
  A() 0
end seed species
begin observables
  Molecules A_obs A()
end observables
begin functions
  r_tf(x) = tfun("rate_table.dat", x)
end functions
begin reaction rules
  0 -> A() r_tf(time)
end reaction rules
end model
begin actions
  include_model({file=>"extra_params.bngl"})
  generate_network({overwrite=>1})
  simulate({method=>"ode", t_end=>1, n_steps=>2, prefix=>"rel_out"})
end actions
""",
        encoding="utf-8",
    )

    proc_outdir = _run_bng_cpp(["--outdir", str(out_dir), str(bngl)], tmp_path)
    assert proc_outdir.returncode == 0, proc_outdir.stderr + proc_outdir.stdout
    _, rows_out = _read_table(out_dir / "rel_out.gdat")
    assert rows_out[-1][1] == pytest.approx(3.0, rel=1e-5)

    proc_parallel = _run_bng_cpp(
        ["--parallel", "1", "--parallel-dir", str(par_dir), str(bngl)],
        tmp_path,
    )
    assert proc_parallel.returncode == 0, proc_parallel.stderr + proc_parallel.stdout
    job_gdat = par_dir / "job_000-rel_inputs" / "rel_out.gdat"
    assert job_gdat.is_file()
    _, rows_par = _read_table(job_gdat)
    assert rows_par[-1][1] == pytest.approx(3.0, rel=1e-5)

"""Round 3 regression tests for ODE/DAE/DDE/events, ActionDispatch, bindings, and security."""

from __future__ import annotations

import math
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
# R3-ODE-01: persistent:false strict species triggers in CVODE and IDA
# ---------------------------------------------------------------------------


@pytest.mark.parametrize("trigger_expr", ["X_obs > 0", "X_obs > 0.5"])
def test_r3_ode_01_nonpersistent_strict_species_triggers(
    tmp_path: Path, trigger_expr: str
) -> None:
    """R3-ODE-01: persistent:false strict species triggers fire in both CVODE and IDA."""
    model_text = f"""begin model
begin parameters
  k 1.0
end parameters
begin molecule types
  X()
  Y()
  Z()
end molecule types
begin seed species
  X() 0
  Y() 0
  Z() 0
end seed species
begin observables
  Molecules X_obs X()
  Molecules Y_obs Y()
  Molecules Z_obs Z()
end observables
begin reaction rules
  0 -> X() k
end reaction rules
begin bng3_events version 1
  event "e1"
    trigger: {trigger_expr}
    initial_value: true
    persistent: false
    use_values_from_trigger_time: true
    assignment: Y_obs = 10
  end event
end bng3_events
end model
"""
    bngl = tmp_path / "r3_ode_01.bngl"
    bngl.write_text(
        model_text
        + '\nsimulate({method=>"ode", t_end=>1.0, n_steps=>10, prefix=>"cv"})\n',
        encoding="utf-8",
    )
    proc = _run_bng_cpp([str(bngl)], tmp_path)
    assert proc.returncode == 0, proc.stderr + proc.stdout
    headers, rows = _read_table(tmp_path / "cv.gdat")
    y_idx = headers.index("Y_obs")
    assert rows[0][y_idx] == pytest.approx(0.0)
    assert rows[-1][y_idx] == pytest.approx(10.0)

    ida_bngl = tmp_path / "r3_ode_01_ida.bngl"
    ida_bngl.write_text(model_text, encoding="utf-8")
    model = cpp.parse_file(str(ida_bngl))
    net = cpp.generate_network(model)
    ida_res = cpp.simulate_ode(
        model,
        net,
        t_end=1.0,
        n_steps=10,
        algebraic_rules=[("Z_obs", "Z_obs - 2 * X_obs")],
    )
    assert ida_res["observables"]["Y_obs"][0] == pytest.approx(0.0)
    assert ida_res["observables"]["Y_obs"][-1] == pytest.approx(10.0)


# ---------------------------------------------------------------------------
# R3-ODE-02: Dynamic compartment volume + delayed reactions preserve mass
# ---------------------------------------------------------------------------


def test_r3_ode_02_dynamic_compartment_volume_delayed_reaction(tmp_path: Path) -> None:
    """R3-ODE-02: Time-varying and event-mutated volumes use live V(t-tau) in history."""
    dyn_bngl = tmp_path / "r3_ode_02_dyn.bngl"
    dyn_bngl.write_text(
        """begin model
begin parameters
  kf 1.0
  tau 0.5
end parameters
begin compartments
  C 3 1.0+9.0*time
end compartments
begin molecule types
  A()
  B()
  P()
end molecule types
begin seed species
  @C:A() 10
  @C:B() 10
  @C:P() 0
end seed species
begin observables
  Molecules A_obs A()
  Molecules P_obs P()
end observables
begin reaction rules
  @C:A() + @C:B() -> @C:P() kf delay=tau
end reaction rules
end model
begin actions
  simulate({method=>"ode", t_end=>1.5, n_steps=>15, atol=>1e-10, rtol=>1e-10, prefix=>"dyn"})
end actions
""",
        encoding="utf-8",
    )
    proc = _run_bng_cpp([str(dyn_bngl)], tmp_path)
    assert proc.returncode == 0, proc.stderr + proc.stdout
    headers, rows = _read_table(tmp_path / "dyn.gdat")
    a_idx = headers.index("A_obs")
    p_idx = headers.index("P_obs")
    exact_a_1 = 10.0 / (1.0 + (10.0 / 9.0) * math.log(10.0))
    exact_a_15 = 10.0 / (1.0 + (10.0 / 9.0) * math.log(1.0 + 9.0 * 1.5))
    exact_p_15 = 10.0 - exact_a_1
    assert rows[-1][a_idx] == pytest.approx(exact_a_15, rel=1e-5)
    assert rows[-1][p_idx] == pytest.approx(exact_p_15, rel=1e-5)

    ev_bngl = tmp_path / "r3_ode_02_ev.bngl"
    ev_bngl.write_text(
        """begin model
begin parameters
  kf 1.0
  tau 0.5
  vol 1.0
end parameters
begin compartments
  C 3 vol
end compartments
begin molecule types
  A()
  B()
  P()
end molecule types
begin seed species
  @C:A() 10
  @C:B() 10
  @C:P() 0
end seed species
begin observables
  Molecules A_obs A()
  Molecules P_obs P()
end observables
begin reaction rules
  @C:A() + @C:B() -> @C:P() kf delay=tau
end reaction rules
begin bng3_events version 1
  event "grow"
    trigger: time >= 0.5
    initial_value: false
    persistent: true
    use_values_from_trigger_time: true
    assignment: vol = 10.0
  end event
end bng3_events
end model
begin actions
  simulate({method=>"ode", t_end=>1.5, n_steps=>15, atol=>1e-10, rtol=>1e-10, prefix=>"ev"})
end actions
""",
        encoding="utf-8",
    )
    proc_ev = _run_bng_cpp([str(ev_bngl)], tmp_path)
    assert proc_ev.returncode == 0, proc_ev.stderr + proc_ev.stdout
    ev_headers, ev_rows = _read_table(tmp_path / "ev.gdat")
    ev_a_idx = ev_headers.index("A_obs")
    ev_p_idx = ev_headers.index("P_obs")
    exact_ev_a_1 = 1.0 / (0.1 + 0.5 + 0.05)
    exact_ev_p_15 = 10.0 - exact_ev_a_1
    assert ev_rows[10][ev_a_idx] == pytest.approx(exact_ev_a_1, rel=1e-5)
    assert ev_rows[-1][ev_p_idx] == pytest.approx(exact_ev_p_15, rel=1e-5)
    assert ev_rows[10][ev_a_idx] + ev_rows[-1][ev_p_idx] == pytest.approx(
        10.0, abs=1e-5
    )


# ---------------------------------------------------------------------------
# R3-ODE-03: Strict triggers do not spuriously fire at t_end in CVODE & IDA
# ---------------------------------------------------------------------------


@pytest.mark.parametrize(
    ("trigger_expr", "expected_y"),
    [
        ("time > 1.0", 0.0),
        ("X_obs > 1.0", 0.0),
        ("X_obs >= 1.0", 99.0),
    ],
)
def test_r3_ode_03_strict_triggers_do_not_fire_at_t_end(
    tmp_path: Path, trigger_expr: str, expected_y: float
) -> None:
    """R3-ODE-03: Strict triggers (> t_end) do not fire at t_end while >= t_end still fires."""
    model_text = f"""begin model
begin parameters
  k 1.0
end parameters
begin molecule types
  X()
  Y()
  Z()
end molecule types
begin seed species
  X() 0
  Y() 0
  Z() 0
end seed species
begin observables
  Molecules X_obs X()
  Molecules Y_obs Y()
  Molecules Z_obs Z()
end observables
begin reaction rules
  0 -> X() k
end reaction rules
begin bng3_events version 1
  event "e1"
    trigger: {trigger_expr}
    initial_value: true
    persistent: true
    use_values_from_trigger_time: true
    assignment: Y_obs = 99
  end event
end bng3_events
end model
"""
    bngl = tmp_path / "r3_ode_03.bngl"
    bngl.write_text(
        model_text
        + '\nsimulate({method=>"ode", t_end=>1.0, n_steps=>10, prefix=>"out"})\n',
        encoding="utf-8",
    )
    proc = _run_bng_cpp([str(bngl)], tmp_path)
    assert proc.returncode == 0, proc.stderr + proc.stdout
    headers, rows = _read_table(tmp_path / "out.gdat")
    assert rows[-1][headers.index("Y_obs")] == pytest.approx(expected_y)

    ida_bngl = tmp_path / "r3_ode_03_ida.bngl"
    ida_bngl.write_text(model_text, encoding="utf-8")
    model = cpp.parse_file(str(ida_bngl))
    net = cpp.generate_network(model)
    ida_res = cpp.simulate_ode(
        model,
        net,
        t_end=1.0,
        n_steps=10,
        algebraic_rules=[("Z_obs", "Z_obs - 2 * X_obs")],
    )
    assert ida_res["observables"]["Y_obs"][-1] == pytest.approx(expected_y)


# ---------------------------------------------------------------------------
# R3-ODE-04: CVODE retry restores activeSimulationSession_
# ---------------------------------------------------------------------------


def test_r3_ode_04_cvode_retry_restores_session_state(tmp_path: Path) -> None:
    """R3-ODE-04: Failed Attempt 1 does not leak eventParameterValues into retry."""
    bngl = tmp_path / "r3_ode_04.bngl"
    bngl.write_text(
        """begin model
begin parameters
  k 100.0
  p 1.0
end parameters
begin molecule types
  X()
  Y()
  Z()
end molecule types
begin seed species
  X() 1.0
  Y() 0.0
  Z() 0.0
end seed species
begin observables
  Molecules X_obs X()
  Molecules Y_obs Y()
  Molecules Z_obs Z()
end observables
begin reaction rules
  X() -> 0 k
  0 -> Y() p
  0 -> Z() if(X_obs >= 0, 0, ln(X_obs))
end reaction rules
begin bng3_events version 1
  event "e1"
    trigger: time >= 0.01
    initial_value: true
    persistent: true
    use_values_from_trigger_time: true
    assignment: p = 10.0
  end event
end bng3_events
end model
simulate({method=>"ode", t_end=>0.5, n_steps=>10, atol=>1e-4, rtol=>1e-4, prefix=>"ret"})
""",
        encoding="utf-8",
    )
    proc = _run_bng_cpp([str(bngl)], tmp_path)
    assert proc.returncode == 0, proc.stderr + proc.stdout
    headers, rows = _read_table(tmp_path / "ret.gdat")
    y_idx = headers.index("Y_obs")
    assert rows[1][0] == pytest.approx(0.05)
    assert rows[1][y_idx] == pytest.approx(0.41, abs=1e-4)
    assert rows[-1][y_idx] == pytest.approx(4.91, abs=1e-4)


# ---------------------------------------------------------------------------
# R3-ODE-05: CVODE t=t_start functions & stop_if preserve pre-0+ parameters
# ---------------------------------------------------------------------------


def test_r3_ode_05_cvode_tstart_functions_and_stop_if(tmp_path: Path) -> None:
    """R3-ODE-05: CVODE t=t_start functions and stop_if read pre-event parameters."""
    model_text = """begin model
begin parameters
  p 1.0
end parameters
begin molecule types
  X()
end molecule types
begin seed species
  X() 0.0
end seed species
begin observables
  Molecules X_obs X()
end observables
begin functions
  f_p() = p
end functions
begin reaction rules
  0 -> X() p
end reaction rules
begin bng3_events version 1
  event "e1"
    trigger: time > 0
    initial_value: true
    persistent: true
    use_values_from_trigger_time: true
    assignment: p = 10.0
  end event
end bng3_events
end model
"""
    bngl = tmp_path / "r3_ode_05.bngl"
    bngl.write_text(
        model_text
        + '\nsimulate({method=>"ode", t_end=>1.0, n_steps=>5, print_functions=>1, prefix=>"fp"})\n',
        encoding="utf-8",
    )
    proc = _run_bng_cpp([str(bngl)], tmp_path)
    assert proc.returncode == 0, proc.stderr + proc.stdout
    headers, rows = _read_table(tmp_path / "fp.gdat")
    fp_idx = headers.index("f_p")
    assert rows[0][fp_idx] == pytest.approx(1.0)
    assert rows[1][fp_idx] == pytest.approx(10.0)

    m_file = tmp_path / "r3_ode_05_stop.bngl"
    m_file.write_text(model_text, encoding="utf-8")
    model = cpp.parse_file(str(m_file))
    net = cpp.generate_network(model)
    stop_pre = cpp.simulate_ode(model, net, t_end=1.0, n_steps=5, stop_if="p == 1")
    assert list(stop_pre["time"]) == [pytest.approx(0.0)]

    net2 = cpp.generate_network(model)
    stop_post = cpp.simulate_ode(model, net2, t_end=1.0, n_steps=5, stop_if="p == 10")
    assert len(stop_post["time"]) == 2
    assert stop_post["time"][0] == pytest.approx(0.0)
    assert stop_post["time"][1] == pytest.approx(0.2)


# ---------------------------------------------------------------------------
# R3-ODE-06: steady_state=>1 with delayed reactions & sample_times[0] > t_start
# ---------------------------------------------------------------------------


def test_r3_ode_06_steady_state_delay_and_sample_times(tmp_path: Path) -> None:
    """R3-ODE-06: steady_state waits for delay horizon and checks sample_times[0] > t_start."""
    delay_bngl = tmp_path / "r3_ode_06_delay.bngl"
    delay_bngl.write_text(
        """begin model
begin parameters
  k1 1.0
  k2 10.0
  tau 5.0
end parameters
begin molecule types
  A()
  B()
end molecule types
begin seed species
  A() 0.1
  B() 0
end seed species
begin observables
  Molecules A_obs A()
  Molecules B_obs B()
end observables
begin reaction rules
  0 -> A() k1
  A() -> B() k2 delay=tau
end reaction rules
end model
simulate({method=>"ode", t_end=>10.0, n_steps=>20, steady_state=>1, atol=>1e-6, prefix=>"ss"})
""",
        encoding="utf-8",
    )
    proc = _run_bng_cpp([str(delay_bngl)], tmp_path)
    assert proc.returncode == 0, proc.stderr + proc.stdout
    headers, rows = _read_table(tmp_path / "ss.gdat")
    assert rows[-1][0] == pytest.approx(10.0)
    assert rows[-1][headers.index("B_obs")] == pytest.approx(5.0, abs=1e-4)

    st_bngl = tmp_path / "r3_ode_06_st.bngl"
    st_bngl.write_text(
        """begin model
begin parameters
  k 100.0
end parameters
begin molecule types
  A()
  Z()
end molecule types
begin seed species
  A() 10.0
  Z() 20.0
end seed species
begin observables
  Molecules A_obs A()
  Molecules Z_obs Z()
end observables
begin reaction rules
  A() -> 0 k
end reaction rules
end model
""",
        encoding="utf-8",
    )
    model = cpp.parse_file(str(st_bngl))
    for method in ("cvode", "euler", "rk4"):
        net = cpp.generate_network(model)
        res = cpp.simulate_ode(
            model,
            net,
            t_start=0.0,
            t_end=10.0,
            method=method,
            max_step=0.005 if method in ("euler", "rk4") else 0.0,
            sample_times=[5.0, 10.0],
            steady_state=True,
            steady_state_tol=1e-6,
        )
        assert list(res["time"]) == [pytest.approx(5.0)]

    ida_net = cpp.generate_network(model)
    ida_res = cpp.simulate_ode(
        model,
        ida_net,
        t_start=0.0,
        t_end=10.0,
        sample_times=[5.0, 10.0],
        steady_state=True,
        steady_state_tol=1e-6,
        algebraic_rules=[("Z_obs", "Z_obs - 2 * A_obs")],
    )
    assert list(ida_res["time"]) == [pytest.approx(5.0)]


# ---------------------------------------------------------------------------
# R3-ODE-07: begin protocol implicit continue=>1 with sample_times
# ---------------------------------------------------------------------------


def test_r3_ode_07_protocol_implicit_continue_with_sample_times(tmp_path: Path) -> None:
    """R3-ODE-07: Sequential protocol simulate with sample_times (no t_end) continues."""
    bngl = tmp_path / "r3_ode_07.bngl"
    bngl.write_text(
        """begin protocol
  simulate({method=>"ode", sample_times=>[0, 0.5, 1.0], prefix=>"p1"})
  simulate({method=>"ode", sample_times=>[1.2, 1.5, 2.0], prefix=>"p2"})
end protocol
begin model
begin parameters
  k 1.0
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
  0 -> A() k
end reaction rules
end model
begin actions
  simulate_protocol({})
end actions
""",
        encoding="utf-8",
    )
    proc = _run_bng_cpp([str(bngl)], tmp_path)
    assert proc.returncode == 0, proc.stderr + proc.stdout
    _, rows_p2 = _read_table(tmp_path / "p2.gdat")
    assert [r[0] for r in rows_p2] == pytest.approx([1.2, 1.5, 2.0])
    assert [r[1] for r in rows_p2] == pytest.approx([1.2, 1.5, 2.0], abs=1e-5)


# ---------------------------------------------------------------------------
# R3-ODE-08: Reject non-positive / non-finite setVolume and tolerances
# ---------------------------------------------------------------------------


@pytest.mark.parametrize("bad_vol", ["0.0", "-2.0", "0/0"])
def test_r3_ode_08_rejects_invalid_set_volume(tmp_path: Path, bad_vol: str) -> None:
    """R3-ODE-08: Both top-level and protocol setVolume reject <= 0 or non-finite values."""
    bngl_top = tmp_path / "sv_top.bngl"
    bngl_top.write_text(
        f"""begin model
begin compartments
  C 3 1.0
end compartments
begin molecule types
  A()
end molecule types
begin seed species
  @C:A() 10
end seed species
begin reaction rules
  @C:A() -> 0 1.0
end reaction rules
end model
begin actions
  setVolume({{target=>"C", value=>{bad_vol}}})
end actions
""",
        encoding="utf-8",
    )
    proc_top = _run_bng_cpp([str(bngl_top)], tmp_path)
    assert proc_top.returncode != 0
    assert "positive" in (proc_top.stderr + proc_top.stdout).lower()

    bngl_proto = tmp_path / "sv_proto.bngl"
    bngl_proto.write_text(
        f"""begin protocol
  setVolume({{target=>"C", value=>{bad_vol}}})
  simulate({{method=>"ode", t_end=>1.0, n_steps=>2}})
end protocol
begin model
begin compartments
  C 3 1.0
end compartments
begin molecule types
  A()
end molecule types
begin seed species
  @C:A() 10
end seed species
begin reaction rules
  @C:A() -> 0 1.0
end reaction rules
end model
begin actions
  simulate_protocol({{}})
end actions
""",
        encoding="utf-8",
    )
    proc_proto = _run_bng_cpp([str(bngl_proto)], tmp_path)
    assert proc_proto.returncode != 0
    assert "positive" in (proc_proto.stderr + proc_proto.stdout).lower()


@pytest.mark.parametrize(
    "kwargs",
    [
        {"rtol": 0.0},
        {"rtol": -1e-6},
        {"rtol": float("nan")},
        {"atol": 0.0},
        {"atol": -1.0},
        {"atol": float("inf")},
        {"steady_state_tol": 0.0},
        {"steady_state_tol": -1.0},
        {"steady_state_tol": float("nan")},
    ],
)
def test_r3_ode_08_cpp_simulate_ode_rejects_invalid_tolerances(
    tmp_path: Path, kwargs: dict[str, float]
) -> None:
    """R3-ODE-08: cpp.simulate_ode rejects <= 0 or non-finite rtol, atol, steady_state_tol."""
    bngl = tmp_path / "tol.bngl"
    bngl.write_text(
        """begin model
begin molecule types
  A()
end molecule types
begin seed species
  A() 1.0
end seed species
begin observables
  Molecules A_obs A()
end observables
begin reaction rules
  A() -> 0 1.0
end reaction rules
end model
""",
        encoding="utf-8",
    )
    model = cpp.parse_file(str(bngl))
    net = cpp.generate_network(model)
    with pytest.raises(ValueError, match="finite and positive"):
        cpp.simulate_ode(model, net, t_end=1.0, n_steps=2, method="euler", **kwargs)


# ---------------------------------------------------------------------------
# R3-SEC-01: Model getters safe against reallocation UAF
# ---------------------------------------------------------------------------


def test_r3_sec_01_model_getters_survive_reallocation() -> None:
    """R3-SEC-01: Handles from observables / get_parameter / parameter_list survive mutations."""
    model = cpp.parse_string("""begin model
begin parameters
  k 1.0
end parameters
begin compartments
  C 3 2.0
end compartments
begin molecule types
  A()
end molecule types
begin seed species
  @C:A() 5
end seed species
begin observables
  Molecules O1 A()
end observables
begin functions
  f1() = k
end functions
end model
""")
    obs0 = model.observables[0]
    p0 = model.get_parameter("k")
    p1 = model.parameter_list["k"]
    mt0 = model.molecule_types[0]
    ss0 = model.seed_species[0]
    fn0 = model.functions[0]
    c0 = model.compartments[0]

    for i in range(100):
        model.addObservable(cpp.Observable(f"O_{i}", "Molecules", ["A()"]))
    model.set_parameter("k", 42.0)

    assert obs0.name == "O1"
    assert p0.value == pytest.approx(1.0)
    assert p1.value == pytest.approx(1.0)
    assert model.get_parameter("k").value == pytest.approx(42.0)
    assert mt0.name == "A"
    assert ss0.pattern == "A()"
    assert ss0.compartment == "C"
    assert fn0.name == "f1"
    assert c0.name == "C"


# ---------------------------------------------------------------------------
# R3-SEC-02: integrateSSA rejects NaN, Inf, and negative initial species
# ---------------------------------------------------------------------------


@pytest.mark.parametrize("amount_expr", ["0/0", "1/0", "-5"])
def test_r3_sec_02_ssa_rejects_nonfinite_or_negative_seed(
    tmp_path: Path, amount_expr: str
) -> None:
    """R3-SEC-02: simulate_ssa fails closed on NaN, Inf, and negative initial species."""
    bngl_text = f"""begin model
begin parameters
  p {amount_expr}
end parameters
begin molecule types
  A()
end molecule types
begin seed species
  A() p
end seed species
begin observables
  Molecules A_obs A()
end observables
begin reaction rules
  0 -> A() 1.0
end reaction rules
end model
"""
    model = cpp.parse_string(bngl_text)
    net = cpp.generate_network(model)
    with pytest.raises(RuntimeError, match="SSA"):
        cpp.simulate_ssa(model, net, t_end=1.0, n_steps=2, seed=1)

    bngl_path = tmp_path / "ssa_bad.bngl"
    bngl_path.write_text(
        bngl_text + '\nsimulate({method=>"ssa", t_end=>1.0, n_steps=>2, seed=>1})\n',
        encoding="utf-8",
    )
    proc = _run_bng_cpp([str(bngl_path)], tmp_path)
    assert proc.returncode != 0


# ---------------------------------------------------------------------------
# R3-NFNEXT-06: CLI runNfnextSimulation fails closed on stop_if
# ---------------------------------------------------------------------------


def test_r3_nfnext_06_cli_nfnext_rejects_stop_if(tmp_path: Path) -> None:
    """R3-NFNEXT-06: CLI NFnext simulation rejects unsupported stop_if instead of ignoring it."""
    bngl = tmp_path / "nfnext_stop_if.bngl"
    bngl.write_text(
        """begin model
begin molecule types
  A()
end molecule types
begin species
  A() 10
end species
begin observables
  Molecules A_obs A()
end observables
begin reaction rules
  A() -> 0 1.0
end reaction rules
end model
simulate({method=>"nfnext", t_end=>10.0, n_steps=>10, seed=>1, stop_if=>"A_obs==5"})
""",
        encoding="utf-8",
    )
    proc = _run_bng_cpp([str(bngl)], tmp_path)
    assert proc.returncode != 0
    assert "stop_if" in (proc.stderr + proc.stdout)


# ---------------------------------------------------------------------------
# R3-CORPUS-02: simulate_rm executes cleanly
# ---------------------------------------------------------------------------


def test_r3_corpus_02_simulate_rm_executes(tmp_path: Path) -> None:
    """R3-CORPUS-02: simulate_rm and method=>'rm' execute network-free simulations."""
    bngl = tmp_path / "rm_decay.bngl"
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
  A() -> 0 1
end reaction rules
end model
simulate_rm({t_end=>1, n_steps=>5, seed=>1, prefix=>"rm1"})
simulate({method=>"rm", t_end=>1, n_steps=>5, seed=>1, prefix=>"rm2"})
""",
        encoding="utf-8",
    )
    proc = _run_bng_cpp([str(bngl)], tmp_path)
    assert proc.returncode == 0, proc.stderr + proc.stdout
    for stem in ("rm1", "rm2"):
        headers, rows = _read_table(tmp_path / f"{stem}.gdat")
        assert headers[0] == "time"
        assert "A_obs" in headers
        assert len(rows) == 6
        assert rows[0][1] == pytest.approx(10.0)
        assert rows[-1][0] == pytest.approx(1.0)

    tlbr_bngl = tmp_path / "tlbr_rm.bngl"
    tlbr_bngl.write_text(
        """begin parameters
  t_end 2
  n_steps 4
  Lig_tot 40
  Rec_tot 20
  kp1 0.01
  km1 0.01
end parameters
begin molecule types
  L(r,r,r)
  R(l,l)
end molecule types
begin species
  L(r,r,r) Lig_tot
  R(l,l) Rec_tot
end species
begin reaction rules
  L(r,r,r) + R(l) <-> L(r!1,r,r).R(l!1) kp1,km1
  L(r,r,r!+) + R(l) <-> L(r!1,r,r!+).R(l!1) kp1,km1
  L(r,r!+,r!+) + R(l) <-> L(r!1,r!+,r!+).R(l!1) kp1,km1
end reaction rules
begin observables
  Species Ligfree L(r,r,r)
  Molecules Ligbnd3 L(r!+,r!+,r!+)
end observables
simulate_rm({t_end=>t_end, n_steps=>n_steps, seed=>7});
""",
        encoding="utf-8",
    )
    proc_tlbr = _run_bng_cpp([str(tlbr_bngl)], tmp_path)
    assert proc_tlbr.returncode == 0, proc_tlbr.stderr + proc_tlbr.stdout
    headers_t, rows_t = _read_table(tmp_path / "tlbr_rm.gdat")
    assert "Ligfree" in headers_t and "Ligbnd3" in headers_t
    assert len(rows_t) == 5
    assert rows_t[-1][0] == pytest.approx(2.0)

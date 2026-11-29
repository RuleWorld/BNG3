"""Round 2 regression tests for ODE/DAE/DDE/events, ActionDispatch, bindings, and security."""

from __future__ import annotations

import math
import os
import shutil
import subprocess
from pathlib import Path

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
# R2-ODE-01 & R2-ODE-03: IDA zero-root right-limit probe & t_end threshold
# ---------------------------------------------------------------------------


def test_r2_ode_01_03_ida_zero_root_probe_and_tend_threshold(tmp_path: Path) -> None:
    """R2-ODE-01/03: IDA triggers zero-root at t=0+ and threshold right at t_end."""
    bngl = tmp_path / "r2_ida_events.bngl"
    bngl.write_text(
        """begin model
begin parameters
  k 1
end parameters
begin molecule types
  X()
  Y()
  F0()
  Fend()
end molecule types
begin seed species
  X() 0
  Y() 0
  F0() 0
  Fend() 0
end seed species
begin observables
  Molecules X_obs X()
  Molecules Y_obs Y()
  Molecules F0_obs F0()
  Molecules Fend_obs Fend()
end observables
begin reaction rules
  0 -> X() k
end reaction rules
begin bng3_events version 1
  event "e_zero"
    trigger: X_obs > 0
    initial_value: true
    persistent: true
    use_values_from_trigger_time: true
    assignment: F0_obs = 1
  end event
  event "e_end"
    trigger: Y_obs >= 4
    initial_value: true
    persistent: true
    use_values_from_trigger_time: true
    assignment: Fend_obs = 1
  end event
end bng3_events
end model
""",
        encoding="utf-8",
    )
    model = cpp.parse_file(str(bngl))
    net = cpp.generate_network(model)
    res = cpp.simulate_ode(
        model,
        net,
        t_end=2.0,
        n_steps=4,
        algebraic_rules=[("Y_obs", "Y_obs - 2 * X_obs")],
    )
    assert res["time"][-1] == pytest.approx(2.0)
    assert res["observables"]["F0_obs"][0] == pytest.approx(0.0)
    assert res["observables"]["F0_obs"][1] == pytest.approx(1.0)
    assert res["observables"]["Fend_obs"][-1] == pytest.approx(1.0)


# ---------------------------------------------------------------------------
# R2-ODE-02: Protocol resetParameters clears eventParameterValues
# ---------------------------------------------------------------------------


def test_r2_ode_02_protocol_reset_parameters_clears_event_override(
    tmp_path: Path,
) -> None:
    """R2-ODE-02: Protocol resetParameters clears stale event parameter overrides."""
    bngl = tmp_path / "r2_ode_02.bngl"
    bngl.write_text(
        """begin protocol
  saveParameters({label=>"p0"})
  simulate({method=>"ode", t_end=>2, n_steps=>4, prefix=>"seg1"})
  resetParameters({label=>"p0"})
  simulate({method=>"ode", t_end=>3, n_steps=>2, continue=>1, prefix=>"seg2"})
end protocol
begin model
begin parameters
  k 1
end parameters
begin molecule types
  A()
end molecule types
begin seed species
  A() 0
end seed species
begin observables
  Molecules A_obs A()
end observables
begin reaction rules
  0 -> A() k
end reaction rules
begin bng3_events version 1
  event "boost"
    trigger: time >= 1
    initial_value: false
    persistent: true
    use_values_from_trigger_time: true
    assignment: k = 10
  end event
end bng3_events
end model
begin actions
  simulate_protocol({})
end actions
""",
        encoding="utf-8",
    )
    proc = _run_bng_cpp([str(bngl)], tmp_path)
    assert proc.returncode == 0, proc.stderr + proc.stdout
    _, rows1 = _read_table(tmp_path / "seg1.gdat")
    _, rows2 = _read_table(tmp_path / "seg2.gdat")
    # During [0,1]: slope 1 -> A=1; during [1,2]: slope 10 -> A=11.
    assert rows1[-1][1] == pytest.approx(11.0, abs=1e-4)
    # After resetParameters("p0"), k=1 is restored during [2,3]: A = 11 + 1 = 12.
    assert rows2[-1][1] == pytest.approx(12.0, abs=1e-4)


# ---------------------------------------------------------------------------
# R2-ODE-04 & R2-ODE-05: Retry session snapshot & CVODE ClearStopTime
# ---------------------------------------------------------------------------


def test_r2_ode_04_retry_preserves_session_on_fallback(tmp_path: Path) -> None:
    """R2-ODE-04: Delayed model retry leaves clean session history without corruption."""
    bngl = tmp_path / "r2_ode_04.bngl"
    bngl.write_text(
        """begin model
begin parameters
  k 2
  tau 0.5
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
  Molecules A_obs A()
  Molecules B_obs B()
end observables
begin reaction rules
  A() -> B() k delay=tau
end reaction rules
end model
begin actions
  generate_network({overwrite=>1})
  simulate({method=>"ode", t_end=>1, n_steps=>10, prefix=>"p1"})
  simulate({method=>"ode", t_end=>2, n_steps=>10, continue=>1, prefix=>"p2"})
end actions
""",
        encoding="utf-8",
    )
    proc = _run_bng_cpp([str(bngl)], tmp_path)
    assert proc.returncode == 0, proc.stderr + proc.stdout
    _, rows2 = _read_table(tmp_path / "p2.gdat")
    assert rows2[-1][0] == pytest.approx(2.0)
    expected_a = 10.0 * math.exp(-4.0)
    expected_b = 10.0 * (1.0 - math.exp(-3.0))
    assert rows2[-1][1] == pytest.approx(expected_a, rel=1e-5)
    assert rows2[-1][2] == pytest.approx(expected_b, rel=1e-5)


def test_r2_ode_05_cvode_root_return_coinciding_with_internal_stop(
    tmp_path: Path,
) -> None:
    """R2-ODE-05: CV_ROOT_RETURN coinciding with tfun(step)/delayed event avoids CV_ILL_INPUT."""
    tfun_file = tmp_path / "drive.dat"
    tfun_file.write_text("0.0 1.0\n1.0 5.0\n2.0 5.0\n", encoding="utf-8")
    bngl = tmp_path / "r2_ode_05.bngl"
    bngl.write_text(
        f"""begin model
begin parameters
  k 1
end parameters
begin functions
  drive(t) = tfun("{tfun_file.as_posix()}", t, method=>"step")
end functions
begin molecule types
  A()
  Flag()
end molecule types
begin seed species
  A() 0
  Flag() 0
end seed species
begin observables
  Molecules A_obs A()
  Molecules Flag_obs Flag()
end observables
begin reaction rules
  0 -> A() drive(time)
end reaction rules
begin bng3_events version 1
  event "at_knot"
    trigger: time >= 1.0
    initial_value: false
    persistent: true
    use_values_from_trigger_time: true
    delay: 0.5
    assignment: Flag_obs = 1
  end event
  event "threshold_near_delay"
    trigger: A_obs >= 3.5
    initial_value: false
    persistent: true
    use_values_from_trigger_time: true
    assignment: Flag_obs = Flag_obs + 2
  end event
end bng3_events
end model
begin actions
  simulate({{method=>"ode", t_end=>2.0, n_steps=>20, prefix=>"out"}})
end actions
""",
        encoding="utf-8",
    )
    proc = _run_bng_cpp([str(bngl)], tmp_path)
    assert proc.returncode == 0, proc.stderr + proc.stdout
    headers, rows = _read_table(tmp_path / "out.gdat")
    flag_idx = headers.index("Flag_obs")
    assert rows[-1][0] == pytest.approx(2.0)
    assert rows[-1][flag_idx] == pytest.approx(3.0)


# ---------------------------------------------------------------------------
# R2-ODE-06: Historical compartment volumes for delayed bimolecular reactions
# ---------------------------------------------------------------------------


def test_r2_ode_06_delayed_bimolecular_uses_historical_volume(tmp_path: Path) -> None:
    """R2-ODE-06: setVolume + continue=>1 uses V(t - delay) for delayed bimolecular rates."""
    bngl = tmp_path / "r2_ode_06.bngl"
    bngl.write_text(
        """begin model
begin compartments
  C 3 1.0
end compartments
begin parameters
  kf 1.0
  tau 1.0
end parameters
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
  Molecules P_obs P()
end observables
begin reaction rules
  @C:A() + @C:B() -> @C:P() kf delay=tau
end reaction rules
end model
begin actions
  generate_network({overwrite=>1})
  simulate({method=>"ode", t_end=>1.0, n_steps=>10, prefix=>"p1"})
  setVolume({target=>"C", value=>10.0})
  simulate({method=>"ode", t_end=>1.5, n_steps=>5, continue=>1, prefix=>"p2"})
end actions
""",
        encoding="utf-8",
    )
    proc = _run_bng_cpp([str(bngl)], tmp_path)
    assert proc.returncode == 0, proc.stderr + proc.stdout
    _, rows1 = _read_table(tmp_path / "p1.gdat")
    _, rows2 = _read_table(tmp_path / "p2.gdat")
    # During t in [1, 1.5], completions draw reactants from [0, 0.5] where V(C) was 1.0,
    # NOT the mutated V(C)=10.0 (which would give ~0.5 instead of >4.0).
    p_at_1 = rows1[-1][1]
    p_at_1_5 = rows2[-1][1]
    assert p_at_1_5 - p_at_1 > 3.0


# ---------------------------------------------------------------------------
# R2-ODE-07 & R2-CORE-04: Prefactor-wrapped Arrhenius + functions + 2-rate rev
# ---------------------------------------------------------------------------


def test_r2_ode_07_core_04_prefactor_arrhenius_delay_and_events(tmp_path: Path) -> None:
    """R2-ODE-07/CORE-04: k_pref * Arrhenius(phi, Ea0) via parameter/function + events/delay."""
    bngl = tmp_path / "r2_arrh_pref.bngl"
    bngl.write_text(
        """begin model
begin parameters
  pref 2.0
  phi 0.5
  Ea0 0.0
  E_b 2.0
end parameters
begin molecule types
  A(s~0~1)
end molecule types
begin seed species
  A(s~0) 10
end seed species
begin observables
  Molecules A0 A(s~0)
  Molecules A1 A(s~1)
end observables
begin energy patterns
  A(s~1) E_b
end energy patterns
begin reaction rules
  A(s~0) -> A(s~1) pref * Arrhenius(phi, Ea0)
end reaction rules
begin bng3_events version 1
  event "change_pref"
    trigger: time >= 1.0
    initial_value: false
    persistent: true
    use_values_from_trigger_time: true
    assignment: pref = 4.0
  end event
end bng3_events
end model
begin actions
  simulate({method=>"ode", t_end=>2.0, n_steps=>20, prefix=>"out"})
end actions
""",
        encoding="utf-8",
    )
    proc = _run_bng_cpp([str(bngl)], tmp_path)
    assert proc.returncode == 0, proc.stderr + proc.stdout
    _, rows = _read_table(tmp_path / "out.gdat")
    k1 = 2.0 * math.exp(-1.0)
    k2 = 4.0 * math.exp(-1.0)
    expected_final = 10.0 * math.exp(-k1 * 1.0 - k2 * 1.0)
    assert rows[-1][1] == pytest.approx(expected_final, rel=1e-4)

    # Also verify prefactor-wrapped Arrhenius with delay + setParameter + continue=>1.
    bngl_dde = tmp_path / "r2_arrh_pref_dde.bngl"
    bngl_dde.write_text(
        """begin model
begin parameters
  pref 1.0
  phi 0.5
  Ea0 0.0
  E_b 2.0
  tau 0.5
end parameters
begin molecule types
  A(s~0~1)
end molecule types
begin seed species
  A(s~0) 10
end seed species
begin observables
  Molecules A0 A(s~0)
  Molecules A1 A(s~1)
end observables
begin energy patterns
  A(s~1) E_b
end energy patterns
begin reaction rules
  A(s~0) -> A(s~1) pref * Arrhenius(phi, Ea0) delay=tau
end reaction rules
end model
begin actions
  generate_network({overwrite=>1})
  simulate({method=>"ode", t_end=>0.5, n_steps=>5, prefix=>"d1"})
  setParameter("pref", 3.0)
  simulate({method=>"ode", t_end=>1.0, n_steps=>5, continue=>1, prefix=>"d2"})
end actions
""",
        encoding="utf-8",
    )
    proc_dde = _run_bng_cpp([str(bngl_dde)], tmp_path)
    assert proc_dde.returncode == 0, proc_dde.stderr + proc_dde.stdout
    _, drows = _read_table(tmp_path / "d2.gdat")
    k_hist = 1.0 * math.exp(-1.0)
    assert drows[-1][2] == pytest.approx(
        10.0 * (1.0 - math.exp(-k_hist * 0.5)), rel=1e-4
    )


# ---------------------------------------------------------------------------
# R2-ODE-08 & R2-IO-01: Compound/scaled implicit Sat/MM/Hill
# ---------------------------------------------------------------------------


def test_r2_ode_08_io_01_compound_scaled_sat_mm_hill(tmp_path: Path) -> None:
    """R2-ODE-08/IO-01: Scaled/offset implicit Sat, MM, Hill match analytic ODE rates."""
    bngl = tmp_path / "r2_compound_macro.bngl"
    bngl.write_text(
        """begin model
begin parameters
  k_mult 2.0
  k0 0.5
  vmax 3.0
  km 4.0
end parameters
begin molecule types
  S()
  E()
  P()
  Q()
  H()
end molecule types
begin seed species
  S() 8
  E() 2
  P() 0
  Q() 0
  H() 0
end seed species
begin observables
  Molecules S_obs S()
  Molecules P_obs P()
  Molecules Q_obs Q()
  Molecules H_obs H()
end observables
begin reaction rules
  S() -> P() k_mult * Sat(vmax, km)
  S() + E() -> Q() + E() k_mult * MM(vmax, km) + k0
  S() -> H() k_mult * Hill(vmax, km, 2)
end reaction rules
end model
begin actions
  generate_network({overwrite=>1})
  simulate({method=>"ode", t_end=>0.01, n_steps=>1, prefix=>"out"})
end actions
""",
        encoding="utf-8",
    )
    proc = _run_bng_cpp([str(bngl)], tmp_path)
    assert proc.returncode == 0, proc.stderr + proc.stdout

    model = cpp.parse_file(str(bngl))
    net = cpp.generate_network(model)
    S, E = 8.0, 2.0
    rhs = cpp._validation_ode_rhs(model, net, 0.0, [S, E, 0.0, 0.0, 0.0])
    expected_dP = 2.0 * (3.0 * S / (4.0 + S))
    # Morrison/total-QSSA MM(kcat, Km, St, Et) for 2 reactants S, E:
    km_val = 4.0
    b_mm = S + E + km_val
    c_mm = 0.5 * (b_mm - math.sqrt(b_mm * b_mm - 4.0 * S * E))
    expected_dQ = 2.0 * (3.0 * c_mm) + 0.5 * S * E
    expected_dH = 2.0 * (3.0 * (S**2) / (4.0**2 + S**2))
    assert rhs[2] == pytest.approx(expected_dP, rel=1e-9)
    assert rhs[3] == pytest.approx(expected_dQ, rel=1e-9)
    assert rhs[4] == pytest.approx(expected_dH, rel=1e-9)


def test_r2_ode_08_invalid_sat_arity_fails_closed(tmp_path: Path) -> None:
    """R2-ODE-08: Parseable invalid-arity MM(1.0) raises instead of falling back."""
    bngl = tmp_path / "r2_bad_mm.bngl"
    bngl.write_text(
        """begin model
begin molecule types
  S()
  P()
end molecule types
begin seed species
  S() 5
  P() 0
end seed species
begin reaction rules
  S() -> P() 2.0 * MM(1.0)
end reaction rules
end model
""",
        encoding="utf-8",
    )
    model = cpp.parse_file(str(bngl))
    net = cpp.generate_network(model)
    with pytest.raises(Exception, match=r"(?i)mm"):
        cpp.simulate_ode(model, net, t_end=1.0, n_steps=2)


# ---------------------------------------------------------------------------
# R2-ODE-09: SSA does not overwrite t_start row with t_start+ right-limit
# ---------------------------------------------------------------------------


def test_r2_ode_09_ssa_preserves_tstart_row_before_right_limit(tmp_path: Path) -> None:
    """R2-ODE-09: SSA right-limit (time > 0) event leaves t_start row untouched."""
    bngl = tmp_path / "r2_ssa_tstart.bngl"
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
begin bng3_events version 1
  event "at_zero_plus"
    trigger: time > 0
    initial_value: true
    persistent: true
    use_values_from_trigger_time: true
    assignment: A_obs = 5
  end event
end bng3_events
end model
begin actions
  simulate({method=>"ssa", t_end=>1.0, n_steps=>4, seed=>1, prefix=>"out"})
end actions
""",
        encoding="utf-8",
    )
    proc = _run_bng_cpp([str(bngl)], tmp_path)
    assert proc.returncode == 0, proc.stderr + proc.stdout
    _, rows = _read_table(tmp_path / "out.gdat")
    assert rows[0][0] == pytest.approx(0.0)
    assert rows[0][1] == pytest.approx(0.0)
    assert rows[1][1] == pytest.approx(5.0)
    assert rows[-1][1] == pytest.approx(5.0)


# ---------------------------------------------------------------------------
# R2-ODE-10: saveConcentrations(label) / resetConcentrations(label) preserves session
# ---------------------------------------------------------------------------


def test_r2_ode_10_save_reset_concentrations_preserves_session_and_time(
    tmp_path: Path,
) -> None:
    """R2-ODE-10: Named save/resetConcentrations preserves simulationSession and t_end."""
    bngl = tmp_path / "r2_save_reset.bngl"
    bngl.write_text(
        """begin model
begin parameters
  k 1
  tau 0.5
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
  Molecules A_obs A()
  Molecules B_obs B()
end observables
begin reaction rules
  A() -> B() k delay=tau
end reaction rules
end model
begin actions
  generate_network({overwrite=>1})
  simulate({method=>"ode", t_end=>1.0, n_steps=>5, prefix=>"p1"})
  saveConcentrations("mid")
  setConcentration("A()", 50)
  simulate({method=>"ode", t_end=>1.5, n_steps=>5, continue=>1, prefix=>"branch"})
  resetConcentrations("mid")
  simulate({method=>"ode", t_end=>2.0, n_steps=>5, continue=>1, prefix=>"resumed"})
end actions
""",
        encoding="utf-8",
    )
    proc = _run_bng_cpp([str(bngl)], tmp_path)
    assert proc.returncode == 0, proc.stderr + proc.stdout
    _, rows_resumed = _read_table(tmp_path / "resumed.gdat")
    assert rows_resumed[0][0] == pytest.approx(1.2)
    assert rows_resumed[-1][0] == pytest.approx(2.0)
    assert rows_resumed[-1][1] == pytest.approx(10.0 * math.exp(-2.0), rel=1e-4)
    assert rows_resumed[-1][2] == pytest.approx(10.0 * (1.0 - math.exp(-1.5)), rel=1e-4)


# ---------------------------------------------------------------------------
# R2-ODE-11: Euler and RK4 honor state-dependent tfun(..., "step") knots
# ---------------------------------------------------------------------------


@pytest.mark.parametrize("method", ["euler", "rk4"])
def test_r2_ode_11_explicit_solvers_hit_state_tfun_knots(
    tmp_path: Path, method: str
) -> None:
    """R2-ODE-11: Euler and RK4 localize state-dependent tfun step discontinuities."""
    tfun_file = tmp_path / "step_state.dat"
    tfun_file.write_text("0.0 1.0\n2.0 5.0\n10.0 5.0\n", encoding="utf-8")
    bngl = tmp_path / f"r2_{method}.bngl"
    bngl.write_text(
        f"""begin model
begin parameters
  k0 1.0
end parameters
begin molecule types
  X()
end molecule types
begin seed species
  X() 0
end seed species
begin observables
  Molecules X_obs X()
end observables
begin functions
  rate_fn() = k0 * tfun("{tfun_file.as_posix()}", X_obs, method=>"step")
end functions
begin reaction rules
  0 -> X() rate_fn()
end reaction rules
end model
begin actions
  generate_network({{overwrite=>1}})
  simulate({{method=>"{method}", t_end=>4.0, n_steps=>4, max_step=>0.05, prefix=>"out"}})
end actions
""",
        encoding="utf-8",
    )
    proc = _run_bng_cpp([str(bngl)], tmp_path)
    assert proc.returncode == 0, proc.stderr + proc.stdout
    _, rows = _read_table(tmp_path / "out.gdat")
    assert rows[-1][1] == pytest.approx(12.0, abs=0.35)


# ---------------------------------------------------------------------------
# R2-ACT-01: parameter_scan(method=>"protocol") restores setVolume
# ---------------------------------------------------------------------------


def test_r2_act_01_parameter_scan_protocol_restores_compartment_volumes(
    tmp_path: Path,
) -> None:
    """R2-ACT-01: parameter_scan(method=>'protocol') isolates setVolume across points & after scan."""
    bngl = tmp_path / "r2_act_01.bngl"
    bngl.write_text(
        """begin protocol
  setVolume({target=>"C", value=>10.0})
  simulate({method=>"ode", t_end=>1.0, n_steps=>4})
end protocol
begin model
begin compartments
  C 3 1.0
end compartments
begin parameters
  k 1.0
end parameters
begin molecule types
  A()
  B()
  P()
end molecule types
begin seed species
  @C:A() 4
  @C:B() 4
  @C:P() 0
end seed species
begin observables
  Molecules P_obs P()
end observables
begin reaction rules
  @C:A() + @C:B() -> @C:P() k
end reaction rules
end model
begin actions
  generate_network({overwrite=>1})
  parameter_scan({parameter=>"k", par_scan_vals=>[1.0, 2.0], method=>"protocol", prefix=>"scan"})
  simulate({method=>"ode", t_end=>1.0, n_steps=>4, prefix=>"after"})
end actions
""",
        encoding="utf-8",
    )
    proc = _run_bng_cpp([str(bngl)], tmp_path)
    assert proc.returncode == 0, proc.stderr + proc.stdout
    _, after_rows = _read_table(tmp_path / "after.gdat")
    # Post-scan simulate must restore V=1.0: P(1) = 4 - 4/(1 + 4*1*1) = 3.2.
    assert after_rows[-1][1] == pytest.approx(3.2, abs=1e-4)


# ---------------------------------------------------------------------------
# R2-STOCH-04: Cross-solver continue=>1 from pla/psa into ode/ssa
# ---------------------------------------------------------------------------


@pytest.mark.parametrize(
    ("first_method", "second_method"),
    [("pla", "ode"), ("psa", "ode"), ("pla", "ssa"), ("psa", "ssa")],
)
def test_r2_stoch_04_cross_solver_continue_from_pla_psa(
    tmp_path: Path, first_method: str, second_method: str
) -> None:
    """R2-STOCH-04: continue=>1 cleanly transitions from pla/psa into ode/ssa."""
    extra_arg = (
        'pla_config=>"fEuler|pre-neg:sb|eps=0.1",'
        if first_method == "pla"
        else "poplevel=>10,"
    )
    bngl = tmp_path / f"r2_stoch_04_{first_method}_{second_method}.bngl"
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
  A() 20
  B() 0
end seed species
begin observables
  Molecules A_obs A()
  Molecules B_obs B()
end observables
begin reaction rules
  A() -> B() k
end reaction rules
end model
begin actions
  generate_network({{overwrite=>1}})
  simulate({{method=>"{first_method}", {extra_arg} t_end=>1.0, n_steps=>5, seed=>7, prefix=>"p1"}})
  simulate({{method=>"{second_method}", t_end=>2.0, n_steps=>5, seed=>7, continue=>1, prefix=>"p2"}})
end actions
""",
        encoding="utf-8",
    )
    proc = _run_bng_cpp([str(bngl)], tmp_path)
    assert proc.returncode == 0, proc.stderr + proc.stdout
    _, rows1 = _read_table(tmp_path / "p1.gdat")
    _, rows2 = _read_table(tmp_path / "p2.gdat")
    assert rows2[0][0] == pytest.approx(1.2)
    assert rows2[-1][0] == pytest.approx(2.0)
    assert rows2[0][1] <= rows1[-1][1] + 1e-9
    assert rows2[-1][1] + rows2[-1][2] == pytest.approx(20.0, abs=1e-5)


# ---------------------------------------------------------------------------
# R2-NFNEXT-05 & R2-NFNEXT-06: NFnext scan without network & addConcentration
# ---------------------------------------------------------------------------


def test_r2_nfnext_05_parameter_scan_nfnext_skips_network_and_honors_reset_conc(
    tmp_path: Path,
) -> None:
    """R2-NFNEXT-05: parameter_scan(method=>'nfnext', reset_conc=>0) skips generate_network."""
    bngl = tmp_path / "r2_nfnext_05.bngl"
    bngl.write_text(
        """begin model
begin parameters
  k 1.0
end parameters
begin molecule types
  A(s~0~1)
end molecule types
begin seed species
  A(s~0) 50
end seed species
begin observables
  Molecules A1 A(s~1)
end observables
begin reaction rules
  A(s~0) -> A(s~1) k
end reaction rules
end model
begin actions
  parameter_scan({parameter=>"k", par_scan_vals=>[0.5, 1.0], method=>"nfnext", t_end=>1.0, n_steps=>4, reset_conc=>0, seed=>3, prefix=>"nfscan"})
end actions
""",
        encoding="utf-8",
    )
    proc = _run_bng_cpp([str(bngl)], tmp_path)
    assert proc.returncode == 0, proc.stderr + proc.stdout
    _, p1 = _read_table(tmp_path / "nfscan_k" / "nfscan_k_00001.gdat")
    _, p2 = _read_table(tmp_path / "nfscan_k" / "nfscan_k_00002.gdat")
    assert p1[-1][1] > 0.0
    assert p2[0][1] == pytest.approx(p1[-1][1])


def test_r2_nfnext_06_add_concentration_targets_nfnext_species_with_network(
    tmp_path: Path,
) -> None:
    """R2-NFNEXT-06: addConcentration updates NFnext-formed complex even if network exists."""
    bngl = tmp_path / "r2_nfnext_06.bngl"
    bngl.write_text(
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
  Molecules AB A(b!1).B(a!1)
end observables
begin reaction rules
  A(b) + B(a) -> A(b!1).B(a!1) kf
end reaction rules
end model
begin actions
  generate_network({overwrite=>1})
  simulate({method=>"nfnext", t_end=>0.5, n_steps=>2, seed=>11, prefix=>"nf1"})
  addConcentration("A(b!1).B(a!1)", 25)
  simulate({method=>"nfnext", t_end=>1.0, n_steps=>2, continue=>1, seed=>11, prefix=>"nf2"})
end actions
""",
        encoding="utf-8",
    )
    proc = _run_bng_cpp([str(bngl)], tmp_path)
    assert proc.returncode == 0, proc.stderr + proc.stdout
    _, rows2 = _read_table(tmp_path / "nf2.gdat")
    assert rows2[-1][1] >= 25.0


# ---------------------------------------------------------------------------
# R2-SEC-01 & R2-FUZZ-01: Writer tfun validation & batch_size cap
# ---------------------------------------------------------------------------


@pytest.mark.parametrize(
    "writer_action",
    [
        'writeSBML({prefix=>"leak"})',
        'writeCppfile({prefix=>"leak"})',
        'writeCPYfile({prefix=>"leak"})',
        'writeMfile({prefix=>"leak"})',
        'writeMEXfile({prefix=>"leak"})',
        'writeFile({format=>"sbml", prefix=>"leak"})',
    ],
)
def test_r2_sec_01_writers_validate_tfun_paths_before_export(
    tmp_path: Path, writer_action: str
) -> None:
    """R2-SEC-01: Writers enforce validateTfunInputPaths including bng3_events tfun refs."""
    escaped = tmp_path.parent / "secret.tfun"
    escaped.write_text("0 1\n1 1\n", encoding="utf-8")
    work_dir = tmp_path / "confined"
    work_dir.mkdir()
    bngl = work_dir / "sec.bngl"
    bngl.write_text(
        f"""begin model
begin parameters
  k 1
end parameters
begin molecule types
  A()
end molecule types
begin seed species
  A() 1
end seed species
begin observables
  Molecules A_obs A()
end observables
begin reaction rules
  0 -> A() k
end reaction rules
begin bng3_events version 1
  event "e_sec"
    trigger: time >= 0.5
    initial_value: false
    persistent: true
    use_values_from_trigger_time: true
    assignment: k = tfun("../secret.tfun", time)
  end event
end bng3_events
end model
begin actions
  {writer_action}
end actions
""",
        encoding="utf-8",
    )
    proc = _run_bng_cpp(["--input-root", str(work_dir), str(bngl)], work_dir)
    assert proc.returncode != 0
    assert (
        "input-root" in (proc.stderr + proc.stdout).lower()
        or "outside" in (proc.stderr + proc.stdout).lower()
    )


def test_r2_fuzz_01_batch_size_cap_rejects_oom_request(tmp_path: Path) -> None:
    """R2-FUZZ-01: Huge batch_size fails explicitly without allocating gigabytes."""
    bngl = tmp_path / "r2_fuzz.bngl"
    bngl.write_text(
        """begin model
begin molecule types
  A()
end molecule types
begin seed species
  A() 5
end seed species
begin reaction rules
  A() -> 0 1
end reaction rules
end model
begin actions
  generate_network({overwrite=>1})
  simulate({method=>"ssa", t_end=>1, n_steps=>2, batch_size=>100000000, prefix=>"oom"})
end actions
""",
        encoding="utf-8",
    )
    proc = _run_bng_cpp([str(bngl)], tmp_path)
    assert proc.returncode != 0

    model = cpp.parse_file(str(bngl))
    net = cpp.generate_network(model)
    with pytest.raises(ValueError, match="batch_size"):
        cpp.simulate_ssa(model, net, t_end=1.0, n_steps=2, batch_size=100000000)
    with pytest.raises(ValueError, match="batch_size"):
        cpp.simulate_batch_ssa_cpu(
            model, net, batch_size=100000000, t_end=1.0, n_steps=2
        )


# ---------------------------------------------------------------------------
# R2-API-03: Relative tfun() paths resolved from model source directory
# ---------------------------------------------------------------------------


def test_r2_api_03_relative_tfun_resolved_without_matching_cwd(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """R2-API-03: cpp.simulate_ode resolves relative tfun() from model source directory."""
    model_dir = tmp_path / "subdir"
    other_cwd = tmp_path / "elsewhere"
    model_dir.mkdir()
    other_cwd.mkdir()
    (model_dir / "tbl.dat").write_text("0.0 2.0\n2.0 2.0\n", encoding="utf-8")
    bngl = model_dir / "model.bngl"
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
  f() = tfun("tbl.dat", time)
end functions
begin reaction rules
  0 -> A() f()
end reaction rules
end model
""",
        encoding="utf-8",
    )
    monkeypatch.chdir(other_cwd)
    model = cpp.parse_file(str(bngl))
    net = cpp.generate_network(model)
    res_ode = cpp.simulate_ode(model, net, t_end=1.0, n_steps=4)
    assert res_ode["observables"]["A_obs"][-1] == pytest.approx(2.0, rel=1e-5)

    # Also test state-dependent relative tfun() with simulate_ssa/simulate_pla/simulate_psa.
    (model_dir / "state_tbl.dat").write_text("0.0 2.0\n100.0 2.0\n", encoding="utf-8")
    bngl_state = model_dir / "model_state.bngl"
    bngl_state.write_text(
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
  f(x) = tfun("state_tbl.dat", x)
end functions
begin reaction rules
  0 -> A() f(A_obs)
end reaction rules
end model
""",
        encoding="utf-8",
    )
    sm = cpp.parse_file(str(bngl_state))
    sn = cpp.generate_network(sm)
    res_ssa = cpp.simulate_ssa(sm, sn, t_end=1.0, n_steps=4, seed=1)
    assert res_ssa["observables"]["A_obs"][-1] >= 0.0
    res_pla = cpp.simulate_pla(sm, sn, t_end=1.0, n_steps=4, seed=1)
    assert res_pla["observables"]["A_obs"][-1] >= 0.0
    res_psa = cpp.simulate_psa(sm, sn, t_end=1.0, n_steps=4, seed=1)
    assert res_psa["observables"]["A_obs"][-1] >= 0.0


# ---------------------------------------------------------------------------
# R2-IO-02: writeSBML -> readFile(.xml) -> simulate(ode) unitless roundtrip
# ---------------------------------------------------------------------------


@pytest.mark.parametrize(
    ("name", "model_body"),
    [
        (
            "unitless_bimol",
            """begin parameters
  kf 0.1
end parameters
begin molecule types
  A()
  B()
  C()
end molecule types
begin seed species
  A() 10
  B() 5
  C() 0
end seed species
begin observables
  Molecules C_obs C()
end observables
begin reaction rules
  A() + B() -> C() kf
end reaction rules""",
        ),
        (
            "compartmental_3d_2d",
            """begin compartments
  EC 3 2.0
  PM 2 1.0 EC
  CP 3 0.5 PM
end compartments
begin parameters
  kf 0.5
end parameters
begin molecule types
  L()
  R()
  LR()
end molecule types
begin seed species
  @EC:L() 10
  @PM:R() 5
  @PM:LR() 0
end seed species
begin observables
  Molecules LR_obs LR()
end observables
begin reaction rules
  @EC:L() + @PM:R() -> @PM:LR() kf
end reaction rules""",
        ),
    ],
)
def test_r2_io_02_sbml_roundtrip_simulate_ode_matches_bngl(
    tmp_path: Path, name: str, model_body: str
) -> None:
    """R2-IO-02: Unitless writeSBML -> readFile(.xml) -> simulate(ode) preserves BNGL kinetics."""
    bngl = tmp_path / f"{name}.bngl"
    bngl.write_text(
        f"""begin model
{model_body}
end model
begin actions
  generate_network({{overwrite=>1}})
  writeSBML({{prefix=>"exp", suffix=>"sbml"}})
  simulate({{method=>"ode", t_end=>1.0, n_steps=>5, prefix=>"ref"}})
end actions
""",
        encoding="utf-8",
    )
    proc1 = _run_bng_cpp([str(bngl)], tmp_path)
    assert proc1.returncode == 0, proc1.stderr + proc1.stdout
    ref_headers, ref_rows = _read_table(tmp_path / "ref.gdat")
    obs_name = "C_obs" if name == "unitless_bimol" else "LR_obs"
    ref_val = ref_rows[-1][ref_headers.index(obs_name)]

    rt_bngl = tmp_path / f"{name}_rt.bngl"
    rt_bngl.write_text(
        f"""begin actions
  readFile({{file=>"{(tmp_path / 'exp_sbml.xml').as_posix()}"}})
  simulate({{method=>"ode", t_end=>1.0, n_steps=>5, prefix=>"rt"}})
end actions
""",
        encoding="utf-8",
    )
    proc2 = _run_bng_cpp([str(rt_bngl)], tmp_path)
    assert proc2.returncode == 0, proc2.stderr + proc2.stdout
    rt_headers, rt_rows = _read_table(tmp_path / "rt.gdat")
    rt_idx = rt_headers.index(obs_name) if obs_name in rt_headers else 1
    assert rt_rows[-1][rt_idx] == pytest.approx(ref_val, rel=1e-5, abs=1e-6)

from __future__ import annotations

import math
from pathlib import Path
import pytest

import bionetgen._bionetgen_cpp as cpp


def _parse_and_generate(bngl: str):
    model = cpp.parse_string(bngl)
    network = cpp.generate_network(model)
    return model, network


def test_issue_154_non_arrhenius_driven_by_simulates_mass_action():
    """Mass-action rules carrying driven_by(w) reservoir accounting must simulate in ODE."""
    bngl = """
begin model
begin parameters
  k 0.5
  w 2.0
end parameters
begin molecule types
  A(x~u~p)
  B()
end molecule types
begin seed species
  A(x~p) 10.0
  B() 0.0
end seed species
begin observables
  Molecules Ap A(x~p)
  Molecules Btot B()
end observables
begin reaction rules
  A(x~p) -> B() k driven_by(w)
end reaction rules
end model
"""
    m, n = _parse_and_generate(bngl)
    res = cpp.simulate_ode(
        m, n, method="cvode", t_end=2.0, n_steps=4, rtol=1e-10, atol=1e-12
    )
    expected_ap = 10.0 * math.exp(-1.0)
    assert math.isclose(res["observables"]["Ap"][-1], expected_ap, rel_tol=1e-6)
    assert math.isclose(
        res["observables"]["Btot"][-1], 10.0 - expected_ap, rel_tol=1e-6
    )


def test_l3_04_01_ida_algebraic_event_trigger():
    """L3-04-01: IDA DAE must detect continuous event triggers on algebraic species."""
    bngl_a = """
begin model
begin molecule types
  X()
  Z()
  Flag()
end molecule types
begin seed species
  X() 1
  Z() 2
  Flag() 0
end seed species
begin observables
  Molecules X_obs X()
  Molecules Z_obs Z()
  Molecules Flag_obs Flag()
end observables
begin reaction rules
  0 -> X() 2.0
end reaction rules
begin bng3_events version 1
  event "E_alg"
    trigger: Z_obs >= 8.0
    initial_value: true
    persistent: true
    use_values_from_trigger_time: true
    assignment: Flag_obs = time
  end event
end bng3_events
end model
"""
    m_a, n_a = _parse_and_generate(bngl_a)
    res_a = cpp.simulate_ode(
        m_a,
        n_a,
        method="cvode",
        t_end=3.0,
        n_steps=6,
        rtol=1e-10,
        atol=1e-12,
        algebraic_rules=[("Z_obs", "Z_obs - 2 * X_obs")],
    )
    assert math.isclose(
        res_a["observables"]["Flag_obs"][-1], 1.5, rel_tol=1e-6, abs_tol=1e-6
    )

    bngl_b = """
begin model
begin molecule types
  Z()
  Flag()
end molecule types
begin seed species
  Z() 0
  Flag() 0
end seed species
begin observables
  Molecules Z_obs Z()
  Molecules Flag_obs Flag()
end observables
begin reaction rules
end reaction rules
begin bng3_events version 1
  event "E_alg_sin"
    trigger: Z_obs >= 0.5
    initial_value: true
    persistent: true
    use_values_from_trigger_time: true
    assignment: Flag_obs = time
  end event
end bng3_events
end model
"""
    m_b, n_b = _parse_and_generate(bngl_b)
    res_b = cpp.simulate_ode(
        m_b,
        n_b,
        method="cvode",
        t_end=2.0,
        n_steps=4,
        rtol=1e-10,
        atol=1e-12,
        algebraic_rules=[("Z_obs", "Z_obs - sin(time)")],
    )
    assert math.isclose(
        res_b["observables"]["Flag_obs"][-1], math.pi / 6.0, rel_tol=1e-6, abs_tol=1e-6
    )


def test_l3_04_02_and_l3_11_05_cyclic_event_cascade_raises():
    """L3-04-02 / L3-11-05: Cyclic zero-delay event cascades must raise instead of hanging."""
    bngl = """
begin model
begin molecule types
  A()
  B()
end molecule types
begin seed species
  A() 1
  B() 0
end seed species
begin observables
  Molecules A_obs A()
  Molecules B_obs B()
end observables
begin reaction rules
  A() -> 0 0
end reaction rules
begin bng3_events version 1
  event "E1"
    trigger: A_obs >= 1
    initial_value: false
    persistent: true
    use_values_from_trigger_time: true
    assignment: A_obs = 0
    assignment: B_obs = 1
  end event
  event "E2"
    trigger: B_obs >= 1
    initial_value: true
    persistent: true
    use_values_from_trigger_time: true
    assignment: B_obs = 0
    assignment: A_obs = 1
  end event
end bng3_events
end model
"""
    m, n = _parse_and_generate(bngl)
    with pytest.raises(RuntimeError, match="cascade"):
        cpp.simulate_ode(m, n, method="cvode", t_end=1.0, n_steps=5)
    with pytest.raises(RuntimeError, match="cascade"):
        cpp.simulate_ssa(m, n, t_end=1.0, n_steps=5, seed=1)


def test_l3_04_03_nonzero_tstart_zero_root_strict_trigger():
    """L3-04-03: Nonzero t_start with initially-zero strict trigger must not skip step 1."""
    bngl = """
begin model
begin molecule types
  X()
  Y()
end molecule types
begin seed species
  X() 0
  Y() 0
end seed species
begin observables
  Molecules X_obs X()
  Molecules Y_obs Y()
end observables
begin functions
  rx() = time - 100.0
end functions
begin reaction rules
  0 -> X() rx()
end reaction rules
begin bng3_events version 1
  event "E_strict"
    trigger: X_obs > 0.0
    initial_value: true
    persistent: true
    use_values_from_trigger_time: true
    assignment: Y_obs = time
  end event
end bng3_events
end model
"""
    m, n = _parse_and_generate(bngl)
    res = cpp.simulate_ode(
        m,
        n,
        method="cvode",
        t_start=100.0,
        t_end=104.0,
        n_steps=4,
        rtol=1e-10,
        atol=1e-12,
    )
    assert math.isclose(res["observables"]["X_obs"][1], 0.5, rel_tol=1e-6, abs_tol=1e-6)
    assert math.isclose(
        res["observables"]["X_obs"][-1], 8.0, rel_tol=1e-6, abs_tol=1e-6
    )
    assert math.isclose(
        res["observables"]["Y_obs"][1], 100.0, rel_tol=1e-6, abs_tol=1e-4
    )


def test_l3_04_04_user_param_t_not_hijacked_by_event_clock():
    """L3-04-04: User-defined parameter 't' must not be hijacked as simulation time."""
    bngl_clk = """
begin model
begin parameters
  t 100.0
end parameters
begin molecule types
  R()
  C()
end molecule types
begin seed species
  R() 0
  C() 0
end seed species
begin observables
  Molecules R_obs R()
  Molecules C_obs C()
end observables
begin reaction rules
end reaction rules
begin bng3_events version 1
  event "E_t_param"
    trigger: t >= R_obs + 1.0
    initial_value: false
    persistent: true
    use_values_from_trigger_time: true
    assignment: R_obs = t
    assignment: C_obs = C_obs + 1
  end event
end bng3_events
end model
"""
    m, n = _parse_and_generate(bngl_clk)
    res = cpp.simulate_ode(m, n, method="cvode", t_end=5.0, n_steps=5)
    assert math.isclose(res["observables"]["R_obs"][-1], 100.0, rel_tol=1e-6)
    assert math.isclose(res["observables"]["C_obs"][-1], 1.0, rel_tol=1e-6)


def test_l3_04_05_and_l3_01_08_ode_rate_errors_and_file_backed_tfun(tmp_path: Path):
    """L3-04-05 / L3-01-08: Propagate functional rate errors and auto-load file-backed tfun."""
    bngl_neg_delay = """
begin model
begin molecule types
  X()
  Y()
end molecule types
begin seed species
  X() 0
  Y() 0
end seed species
begin observables
  Molecules X_obs X()
  Molecules Y_obs Y()
end observables
begin functions
  ry() = delay(X_obs, 1.0 - X_obs)
end functions
begin reaction rules
  0 -> X() 1.0
  0 -> Y() ry()
end reaction rules
end model
"""
    m1, n1 = _parse_and_generate(bngl_neg_delay)
    with pytest.raises(
        RuntimeError, match="delay duration must be finite and nonnegative"
    ):
        cpp.simulate_ode(m1, n1, method="cvode", t_end=2.0, n_steps=4)

    bngl_missing_tfun = """
begin model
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
  f() = tfun('nonexistent_table_file.tfun', time, method=>"linear")
end functions
begin reaction rules
  0 -> X() f()
end reaction rules
end model
"""
    m2, n2 = _parse_and_generate(bngl_missing_tfun)
    with pytest.raises(RuntimeError, match="not loaded|Cannot open tfun file"):
        cpp.simulate_ode(m2, n2, method="cvode", t_end=2.0, n_steps=4)

    tf_path = tmp_path / "rates.tfun"
    tf_path.write_text("0.0 0.0\n2.0 10.0\n", encoding="utf-8")
    bngl_valid_tfun = f"""
begin model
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
  f_lin() = tfun('{tf_path.as_posix()}', time, method=>"linear")
end functions
begin reaction rules
  0 -> X() f_lin()
end reaction rules
end model
"""
    m3, n3 = _parse_and_generate(bngl_valid_tfun)
    r3 = cpp.simulate_ode(
        m3, n3, method="cvode", t_end=2.0, n_steps=4, rtol=1e-9, atol=1e-12
    )
    assert math.isclose(
        r3["observables"]["X_obs"][-1], 10.0, rel_tol=1e-5, abs_tol=1e-5
    )

    obs_tf = tmp_path / "obs_rates.tfun"
    obs_tf.write_text("0 0.05\n150 0.3\n300 0.6\n", encoding="utf-8")
    bngl_obs_tfun = f"""
begin model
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
  r_file() = tfun('{obs_tf.as_posix()}', A_tot, method=>"linear")
end functions
begin reaction rules
  A() -> B() r_file()
end reaction rules
end model
"""
    m4, n4 = _parse_and_generate(bngl_obs_tfun)
    r4_ode = cpp.simulate_ode(
        m4, n4, method="cvode", t_end=2.0, n_steps=10, rtol=1e-9, atol=1e-12
    )
    r4_ssa = cpp.simulate_ssa(m4, n4, t_end=2.0, n_steps=5, seed=7)
    assert r4_ode["observables"]["B_tot"][-1] > 150.0
    assert r4_ssa["observables"]["B_tot"][-1] > 100.0


def test_l3_04_06_nonpersistent_t0_edge_bounce_cvode_and_ida():
    """L3-04-06: persistent:false event triggered at g(t0)=0 must cancel when g drops negative."""
    bngl = """
begin model
begin molecule types
  X()
  Y()
  Z()
end molecule types
begin seed species
  X() 1.0
  Y() 0.0
  Z() 2.0
end seed species
begin observables
  Molecules X_obs X()
  Molecules Y_obs Y()
  Molecules Z_obs Z()
end observables
begin functions
  dx() = -2.0 + 6.0 * time
end functions
begin reaction rules
  0 -> X() dx()
end reaction rules
begin bng3_events version 1
  event "E_np"
    trigger: X_obs >= 1.0
    initial_value: false
    persistent: false
    use_values_from_trigger_time: false
    delay: 1.0
    assignment: Y_obs = time
  end event
end bng3_events
end model
"""
    m, n = _parse_and_generate(bngl)
    r_cv = cpp.simulate_ode(
        m,
        n,
        method="cvode",
        t_end=2.0,
        n_steps=10,
        rtol=1e-10,
        atol=1e-12,
        max_step=0.01,
    )
    r_ida = cpp.simulate_ode(
        m,
        n,
        method="cvode",
        t_end=2.0,
        n_steps=10,
        rtol=1e-10,
        atol=1e-12,
        max_step=0.01,
        algebraic_rules=[("Z_obs", "Z_obs - 2 * X_obs")],
    )
    assert math.isclose(r_cv["observables"]["Y_obs"][5], 0.0, abs_tol=1e-6)
    assert math.isclose(
        r_cv["observables"]["Y_obs"][9], 5.0 / 3.0, rel_tol=1e-5, abs_tol=1e-5
    )
    assert math.isclose(r_ida["observables"]["Y_obs"][5], 0.0, abs_tol=1e-6)
    assert math.isclose(
        r_ida["observables"]["Y_obs"][9], 5.0 / 3.0, rel_tol=1e-5, abs_tol=1e-5
    )


def test_l3_04_07_zero_species_executes_bng3_events():
    """L3-04-07: Parameter-only models (nSpecies == 0) must still execute bng3_events."""
    bngl = """
begin model
begin parameters
  p 1
end parameters
begin molecule types
end molecule types
begin seed species
end seed species
begin observables
end observables
begin functions
  p_view() = p
end functions
begin reaction rules
end reaction rules
begin bng3_events version 1
  event "E_param"
    trigger: time >= 1.0
    initial_value: true
    persistent: true
    use_values_from_trigger_time: true
    assignment: p = 10
  end event
end bng3_events
end model
"""
    m, n = _parse_and_generate(bngl)
    res = cpp.simulate_ode(m, n, method="cvode", t_end=2.0, n_steps=4)
    expected = [1.0, 1.0, 10.0, 10.0, 10.0]
    for got, exp in zip(res["functions"]["p_view"], expected):
        assert math.isclose(got, exp, rel_tol=1e-9, abs_tol=1e-9)


def test_l3_04_08_continue_set_parameter_not_shadowed_by_event():
    """L3-04-08: set_parameter() before continue_simulation=True must override prior event value."""
    bngl = """
begin model
begin parameters
  p 1.0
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
begin reaction rules
  0 -> X() p
end reaction rules
begin bng3_events version 1
  event "E_p"
    trigger: time >= 1.0
    initial_value: true
    persistent: true
    use_values_from_trigger_time: true
    assignment: p = 10.0
  end event
end bng3_events
end model
"""
    m, n = _parse_and_generate(bngl)
    r1 = cpp.simulate_ode(
        m, n, method="cvode", t_start=0.0, t_end=2.0, n_steps=4, rtol=1e-10, atol=1e-12
    )
    assert math.isclose(r1["observables"]["X_obs"][-1], 11.0, rel_tol=1e-6)
    m.set_parameter("p", 50.0)
    r2 = cpp.simulate_ode(
        m,
        n,
        method="cvode",
        t_start=2.0,
        t_end=3.0,
        n_steps=2,
        rtol=1e-10,
        atol=1e-12,
        continue_simulation=True,
    )
    assert math.isclose(r2["observables"]["X_obs"][-1], 61.0, rel_tol=1e-6)


def test_l3_04_09_linear_tfun_narrow_pulse_captured():
    """L3-04-09: CVODE must stop at linear tfun knots so narrow triangular pulses are not skipped."""
    bngl = """
begin model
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
  pulse() = tfun([0, 4.99, 5.0, 5.01, 10], [0, 0, 1000, 0, 0], time, method=>"linear")
end functions
begin reaction rules
  0 -> X() pulse()
end reaction rules
end model
"""
    m, n = _parse_and_generate(bngl)
    res = cpp.simulate_ode(
        m, n, method="cvode", t_end=10.0, n_steps=5, rtol=1e-8, atol=1e-10
    )
    assert math.isclose(
        res["observables"]["X_obs"][-1], 10.0, rel_tol=1e-4, abs_tol=1e-4
    )


def test_l3_04_10_steady_state_does_not_stop_early_on_time_dependent_rates():
    """L3-04-10: steady_state=True must not stop early when any reaction rate depends on time."""
    bngl_ramp = """
begin model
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
  ramp() = tfun([0, 2, 4], [0, 0, 10], time, method=>"linear")
end functions
begin reaction rules
  0 -> X() ramp()
end reaction rules
end model
"""
    m1, n1 = _parse_and_generate(bngl_ramp)
    r1 = cpp.simulate_ode(
        m1,
        n1,
        method="cvode",
        t_end=4.0,
        n_steps=4,
        steady_state=True,
        steady_state_tol=1e-6,
    )
    assert math.isclose(r1["time"][-1], 4.0)
    assert math.isclose(r1["observables"]["X_obs"][-1], 10.0, rel_tol=1e-4)

    bngl_sin = """
begin model
begin molecule types
  X()
  Z()
end molecule types
begin seed species
  X() 0
  Z() 0
end seed species
begin observables
  Molecules X_obs X()
  Molecules Z_obs Z()
end observables
begin functions
  f() = sin(3.141592653589793 * time)
end functions
begin reaction rules
  0 -> X() f()
end reaction rules
end model
"""
    m2, n2 = _parse_and_generate(bngl_sin)
    r2_cv = cpp.simulate_ode(
        m2,
        n2,
        method="cvode",
        t_end=3.0,
        n_steps=3,
        steady_state=True,
        steady_state_tol=1e-6,
    )
    r2_ida = cpp.simulate_ode(
        m2,
        n2,
        method="cvode",
        t_end=3.0,
        n_steps=3,
        steady_state=True,
        steady_state_tol=1e-6,
        algebraic_rules=[("Z_obs", "Z_obs - 2 * X_obs")],
    )
    assert math.isclose(r2_cv["time"][-1], 3.0)
    assert math.isclose(r2_ida["time"][-1], 3.0)


def test_l3_04_11_ida_stop_if_at_tstart_when_sample_times_omits_tstart():
    """L3-04-11: IDA must check stop_if at t_start even when sample_times omits t_start."""
    bngl = """
begin model
begin molecule types
  X()
  Z()
end molecule types
begin seed species
  X() 5
  Z() 10
end seed species
begin observables
  Molecules X_obs X()
  Molecules Z_obs Z()
end observables
begin reaction rules
  0 -> X() 1.0
end reaction rules
end model
"""
    m, n = _parse_and_generate(bngl)
    r_ida = cpp.simulate_ode(
        m,
        n,
        method="cvode",
        t_start=0.0,
        t_end=5.0,
        sample_times=[2.0, 5.0],
        stop_if="X_obs >= 5",
        algebraic_rules=[("Z_obs", "Z_obs - 2 * X_obs")],
    )
    assert len(r_ida["time"]) == 1
    assert math.isclose(r_ida["time"][0], 0.0)
    assert math.isclose(r_ida["observables"]["X_obs"][0], 5.0)


def test_l3_04_12_ida_large_tstart_small_span_ic_succeeds():
    """L3-04-12: IDACalcIC icDelta must scale cleanly when t_start >> (t_end - t_start)."""
    bngl = """
begin model
begin molecule types
  X()
  Z()
end molecule types
begin seed species
  X() 1
  Z() 2
end seed species
begin observables
  Molecules X_obs X()
  Molecules Z_obs Z()
end observables
begin reaction rules
  0 -> X() 10.0
end reaction rules
end model
"""
    m, n = _parse_and_generate(bngl)
    t_start = 1e9
    t_end = 1e9 + 1e-6
    res = cpp.simulate_ode(
        m,
        n,
        method="cvode",
        t_start=t_start,
        t_end=t_end,
        n_steps=2,
        algebraic_rules=[("Z_obs", "Z_obs - 2 * X_obs")],
    )
    exp_x = 1.0 + 10.0 * (t_end - t_start)
    assert math.isclose(res["observables"]["X_obs"][-1], exp_x, rel_tol=1e-9)
    assert math.isclose(res["observables"]["Z_obs"][-1], 2.0 * exp_x, rel_tol=1e-9)


def test_l3_02_02_net_roundtrip_leading_factor_sat_mm_hill(tmp_path: Path):
    """L3-02-02: Reloaded .net files with <factor>*Sat/MM/Hill must match direct ODE."""
    bngl = """
begin model
begin parameters
  V 4.0
  k1 5.0
  k2 10.0
  kcat 2.0
  Km 8.0
end parameters
begin compartments
  EC 3 V
end compartments
begin molecule types
  A()
  B()
  E()
  P()
  Q()
end molecule types
begin seed species
  @EC:A() 20
  @EC:B() 15
  @EC:E() 5
  @EC:P() 0
  @EC:Q() 0
end seed species
begin observables
  Molecules P_obs P()
  Molecules Q_obs Q()
end observables
begin reaction rules
  @EC:A() + @EC:A() -> @EC:P() Sat(k1, k2)
  @EC:B() + @EC:E() -> @EC:Q() + @EC:E() MM(kcat, Km)
end reaction rules
end model
"""
    m, n = _parse_and_generate(bngl)
    r_direct = cpp.simulate_ode(
        m, n, method="cvode", t_end=1.0, n_steps=10, rtol=1e-8, atol=1e-10
    )

    src_path = tmp_path / "m.bngl"
    src_path.write_text(
        bngl + "\nbegin actions\n  generate_network({overwrite=>1})\nend actions\n",
        encoding="utf-8",
    )
    m_gen = cpp.parse_file(str(src_path))
    cpp.execute(m_gen, str(src_path), False)
    net_path = tmp_path / "m.net"
    assert net_path.exists()

    reload_bngl = f"""
begin actions
  readFile({{file=>"{net_path.as_posix()}"}})
  simulate({{method=>"ode", t_end=>1.0, n_steps=>10, atol=>1e-10, rtol=>1e-8, suffix=>"reload"}})
end actions
"""
    reload_path = tmp_path / "r.bngl"
    reload_path.write_text(reload_bngl, encoding="utf-8")
    m_reload = cpp.parse_file(str(reload_path))
    cpp.execute(m_reload, str(reload_path), False)

    gdat_lines = [
        line.strip()
        for line in (tmp_path / "r_reload.gdat")
        .read_text(encoding="utf-8")
        .splitlines()
        if line.strip() and not line.startswith("#")
    ]
    last = [float(x) for x in gdat_lines[-1].split()]
    assert math.isclose(
        last[1], r_direct["observables"]["P_obs"][-1], rel_tol=1e-5, abs_tol=1e-5
    )
    assert math.isclose(
        last[2], r_direct["observables"]["Q_obs"][-1], rel_tol=1e-5, abs_tol=1e-5
    )


def test_l3_02_13_direct_4arg_hill_uses_named_substrate():
    """L3-02-13: Direct 4-argument Hill(Vmax, Kh, n, X_obs) on a rule must use X_obs."""
    bngl = """
begin model
begin parameters
  Vmax 2.0
  Kh 5.0
  n 2.0
end parameters
begin molecule types
  A()
  X()
  P()
end molecule types
begin seed species
  A() 20
  X() 10
  P() 0
end seed species
begin observables
  Molecules A_obs A()
  Molecules X_obs X()
  Molecules P_obs P()
end observables
begin reaction rules
  A() -> P() Hill(Vmax, Kh, n, X_obs)
end reaction rules
end model
"""
    m, n = _parse_and_generate(bngl)
    res = cpp.simulate_ode(
        m, n, method="cvode", t_end=1.0, n_steps=10, rtol=1e-10, atol=1e-12
    )
    # X_obs = 10 -> Hill(2, 5, 2, 10) = 2 * 100 / 125 = 1.6 -> A(1) = 20 - 1.6 = 18.4
    assert math.isclose(
        res["observables"]["A_obs"][-1], 18.4, rel_tol=1e-6, abs_tol=1e-6
    )
    assert math.isclose(
        res["observables"]["P_obs"][-1], 1.6, rel_tol=1e-6, abs_tol=1e-6
    )


def test_l3_03_07_prefix_compartment_observable_with_molecule_compartments():
    """L3-03-07: Species prefix @PM: on observables with molecule compartments must filter species."""
    bngl = """
begin model
begin compartments
  EC 3 1
  PM 2 1 EC
end compartments
begin molecule types
  L(r)
  R(l)
end molecule types
begin seed species
  @PM:L(r!1)@EC.R(l!1)@PM 10
  @EC:L(r!1)@EC.R(l!1)@EC 25
end seed species
begin observables
  Molecules obs_pm_prefix @PM:L(r!1)@EC.R(l!1)
  Molecules obs_ec_prefix @EC:L(r!1)@EC.R(l!1)
end observables
begin reaction rules
end reaction rules
end model
"""
    m, n = _parse_and_generate(bngl)
    r_ode = cpp.simulate_ode(m, n, method="cvode", t_end=1.0, n_steps=2)
    r_ssa = cpp.simulate_ssa(m, n, t_end=1.0, n_steps=2, seed=42)
    assert math.isclose(r_ode["observables"]["obs_pm_prefix"][0], 10.0)
    assert math.isclose(r_ode["observables"]["obs_ec_prefix"][0], 25.0)
    assert math.isclose(r_ssa["observables"]["obs_pm_prefix"][0], 10.0)
    assert math.isclose(r_ssa["observables"]["obs_ec_prefix"][0], 25.0)


def test_l3_11_06_rk4_euler_tiny_max_step_and_negative_max_step_rejected():
    """L3-11-06: Euler/RK4 must reject excessive substeps and negative max_step cleanly."""
    bngl = """
begin model
begin parameters
  k 1
end parameters
begin molecule types
  A()
end molecule types
begin seed species
  A() 10
end seed species
begin reaction rules
  A() -> 0 k
end reaction rules
end model
"""
    m, n = _parse_and_generate(bngl)
    for method in ("euler", "rk4"):
        with pytest.raises(RuntimeError, match="substeps"):
            cpp.simulate_ode(m, n, method=method, t_end=1.0, n_steps=5, max_step=1e-300)
        with pytest.raises((RuntimeError, ValueError), match="max_step"):
            cpp.simulate_ode(m, n, method=method, t_end=1.0, n_steps=5, max_step=-1.0)


def test_l3_11_08_huge_n_steps_rejected_before_allocation():
    """L3-11-08: Unbounded n_steps must fail validation before reserving huge vectors."""
    bngl = """
begin model
begin molecule types
  A()
end molecule types
begin seed species
  A() 10
end seed species
begin reaction rules
  A() -> 0 1
end reaction rules
end model
"""
    m, n = _parse_and_generate(bngl)
    with pytest.raises((RuntimeError, ValueError), match="n_steps"):
        cpp.simulate_ode(m, n, method="cvode", t_end=1.0, n_steps=100_000_000)


def test_l3_11_10_distrib_poisson_zero_and_large_mean():
    """L3-11-10: distrib_poisson(0) returns 0 without UB and lambda > 1e9 uses normal approx."""

    def run_poisson(lam: str) -> float:
        bngl = f"""
begin model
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
  A() -> 0 0
end reaction rules
begin bng3_events version 1
  event "e1"
    trigger: time >= 0.1
    initial_value: false
    persistent: true
    use_values_from_trigger_time: true
    assignment: Aobs = distrib_poisson({lam})
  end event
end bng3_events
end model
"""
        m, n = _parse_and_generate(bngl)
        r = cpp.simulate_ode(m, n, method="cvode", t_end=1.0, n_steps=5, seed=42)
        return float(r["observables"]["Aobs"][-1])

    assert run_poisson("0") == 0.0
    large_val = run_poisson("1e30")
    assert math.isfinite(large_val)
    assert math.isclose(large_val, 1e30, rel_tol=1e-6)

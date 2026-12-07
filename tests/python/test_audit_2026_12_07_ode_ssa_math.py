"""Regression tests for ODE/SSA/PSA/BatchSsa/HybridModelGenerator mathematical & semantic fixes (2026-12-07 audit)."""

from __future__ import annotations

import math
import os
import statistics
import subprocess
from pathlib import Path

import pytest

from bionetgen import _bionetgen_cpp as cpp


def _bng_cpp_path() -> Path:
    configured = os.environ.get("BNG_CPP")
    if configured:
        binary = Path(configured)
        assert binary.is_file(), f"BNG_CPP does not point to a binary: {binary}"
        return binary.resolve()

    repo_root = Path(__file__).resolve().parents[2]
    for directory in (
        Path(cpp.__file__).resolve().parent,
        repo_root / "build" / "cpp",
        repo_root / "build" / "cpp" / "Release",
    ):
        for name in ("bng_cpp", "bng_cpp.exe"):
            candidate = directory / name
            if candidate.is_file():
                return candidate
    pytest.fail(
        "bng_cpp executable not found beside the extension, in build/cpp, or via BNG_CPP"
    )


@pytest.mark.parametrize(
    "rate_law",
    [
        "MM(kcat, Km, S_obs, E_obs)",
        "MM(50.0, Km, S_obs)",
        "Hill(50.0, Km, 2, S_obs)",
    ],
)
def test_psa_explicit_mm_and_hill_no_secondary_reactant_multiplication(
    rate_law: str,
) -> None:
    """Explicit 3/4-arg MM and 4-arg Hill are complete fluxes and must not multiply by E."""
    bngl = f"""begin model
begin parameters
  kcat 1.0
  Km 10.0
end parameters
begin molecule types
  S()
  E()
  P()
end molecule types
begin seed species
  S() 100
  E() 50
  P() 0
end seed species
begin observables
  Molecules S_obs S()
  Molecules E_obs E()
  Molecules P_obs P()
end observables
begin reaction rules
  S() + E() -> P() + E() {rate_law}
end reaction rules
end model"""
    model = cpp.parse_string(bngl)
    net = cpp.generate_network(model)
    ode_p = float(
        cpp.simulate_ode(model, net, t_end=1.0, n_steps=5)["observables"]["P_obs"][-1]
    )
    ssa_mean = statistics.mean(
        float(
            cpp.simulate_ssa(model, net, t_end=1.0, n_steps=5, seed=s)["observables"][
                "P_obs"
            ][-1]
        )
        for s in range(1, 31)
    )
    psa_mean = statistics.mean(
        float(
            cpp.simulate_psa(model, net, t_end=1.0, n_steps=5, poplevel=0.0, seed=s)[
                "observables"
            ]["P_obs"][-1]
        )
        for s in range(1, 31)
    )
    assert ode_p < 55.0
    assert abs(ssa_mean - ode_p) < 5.0
    assert abs(psa_mean - ode_p) < 5.0


def test_psa_function_wrapped_sat_matches_ode() -> None:
    """PSA expands user functions wrapping Sat/MM/Hill before typed extraction."""
    bngl = """begin model
begin parameters
  kcat 1.0
  Km 10.0
end parameters
begin molecule types
  S()
  P()
end molecule types
begin seed species
  S() 100
  P() 0
end seed species
begin observables
  Molecules P_obs P()
end observables
begin functions
  my_sat() = Sat(kcat, Km)
end functions
begin reaction rules
  S() -> P() my_sat()
end reaction rules
end model"""
    model = cpp.parse_string(bngl)
    net = cpp.generate_network(model)
    ode_p = float(
        cpp.simulate_ode(model, net, t_end=10.0, n_steps=5)["observables"]["P_obs"][-1]
    )
    psa_mean = statistics.mean(
        float(
            cpp.simulate_psa(model, net, t_end=10.0, n_steps=5, poplevel=0.0, seed=s)[
                "observables"
            ]["P_obs"][-1]
        )
        for s in range(1, 31)
    )
    assert abs(psa_mean - ode_p) < 3.0


def test_time_units_minute_periodic_clock_ssa_and_file_tfun(tmp_path: Path) -> None:
    """Non-second timeUnits scales SSA affine triggers, PeriodicEventClock, and file TFUN step knots."""
    # 1. Periodic clock with timeUnits = minute: period 0.5 min = 30s.
    ev_bngl = """begin model
  setOption("units", "permissive")
  begin units
    timeUnits = minute
  end units
  begin molecule types
    Reset()
    Tick()
  end molecule types
  begin seed species
    Reset() 0
    Tick() 0
  end seed species
  begin observables
    Molecules reset Reset()
    Molecules ticks Tick()
  end observables
  begin bng3_events version 1
    event "tick"
      trigger: time >= reset + 0.5
      initial_value: false
      persistent: false
      use_values_from_trigger_time: true
      assignment: reset = time
      assignment: ticks = ticks + 1
    end event
  end bng3_events
end model"""
    m_ev = cpp.parse_string(ev_bngl)
    n_ev = cpp.generate_network(m_ev)
    for runner in (
        lambda: cpp.simulate_ode(m_ev, n_ev, t_end=120.0, n_steps=4),
        lambda: cpp.simulate_ssa(m_ev, n_ev, t_end=120.0, n_steps=4, seed=1),
    ):
        res = runner()
        assert list(res["observables"]["ticks"]) == [0.0, 1.0, 2.0, 3.0, 4.0]
        assert list(res["observables"]["reset"]) == [0.0, 0.5, 1.0, 1.5, 2.0]

    # 2. File-backed TFUN with timeUnits = minute: step knot at t = 1 min = 60s.
    tf_path = tmp_path / "pulse.tfun"
    tf_path.write_text("0 0\n1 100\n1.01 0\n2 0\n", encoding="utf-8")
    bngl_tf = f"""begin model
  setOption("units", "permissive")
  begin units
    timeUnits = minute
  end units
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
    pulse() = tfun("{tf_path.name}", time, method=>"step")
    f_out() = pulse()
  end functions
  begin reaction rules
    0 -> A() pulse()
  end reaction rules
end model"""
    model_path = tmp_path / "tfun_minute.bngl"
    model_path.write_text(bngl_tf, encoding="utf-8")
    m_tf = cpp.parse_file(str(model_path))
    n_tf = cpp.generate_network(m_tf)
    res_tf = cpp.simulate_ode(
        m_tf, n_tf, t_end=120.0, n_steps=2, source_path=str(model_path)
    )
    assert float(res_tf["observables"]["A_obs"][-1]) == pytest.approx(60.0, abs=1e-4)
    assert list(res_tf["functions"]["f_out"]) == pytest.approx(
        [0.0, 100.0, 0.0], abs=1e-12
    )


def test_clock_expression_tfun_and_reciprocal_pole_step_knots(tmp_path: Path) -> None:
    """CVODE isolates step knots for file-backed TFUN(time - 49) and reciprocal poles."""
    tf_path = tmp_path / "shifted.tfun"
    tf_path.write_text("0 0\n1 100000\n1.00001 0\n100 0\n", encoding="utf-8")
    bngl_shift = f"""begin model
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
  pulse() = tfun("{tf_path.name}", time - 49, method=>"step")
end functions
begin reaction rules
  0 -> A() pulse()
end reaction rules
end model"""
    model_path = tmp_path / "shifted.bngl"
    model_path.write_text(bngl_shift, encoding="utf-8")
    m = cpp.parse_file(str(model_path))
    n = cpp.generate_network(m)
    res = cpp.simulate_ode(m, n, t_end=100.0, n_steps=1, source_path=str(model_path))
    assert float(res["observables"]["A_obs"][-1]) == pytest.approx(1.0, abs=1e-5)

    bngl_pole = """begin model
begin molecule types
  A()
  B()
end molecule types
begin seed species
  A() 100
  B() 0
end seed species
begin observables
  Molecules B_obs B()
end observables
begin functions
  pulse() = if(1 / (time - 1) > 1000, 1000, 0)
end functions
begin reaction rules
  A() -> B() pulse()
end reaction rules
end model"""
    mp = cpp.parse_string(bngl_pole)
    np_ = cpp.generate_network(mp)
    res_p = cpp.simulate_ode(mp, np_, t_end=2.0, n_steps=2)
    expected = 100.0 * (1.0 - math.exp(-1.0))
    assert float(res_p["observables"]["B_obs"][-1]) == pytest.approx(expected, rel=1e-4)


def test_hybrid_scoped_function_and_compartment_executable(tmp_path: Path) -> None:
    """generate_hybrid_model specializes scoped functions and strips bound population scopes."""
    bngl = """begin model
begin parameters
  kg 100.0
end parameters
begin compartments
  EC 3 10.0
  PM 2 1.0 EC
end compartments
begin molecule types
  A(b)
  B(a)
end molecule types
begin seed species
  A(b)@EC 100
  B(a)@PM 50
end seed species
begin observables
  Molecules A_EC A(b)@EC
  Molecules AB_all A(b!1).B(a!1)
end observables
begin functions
  k_ec(x) = 2.0 * A_EC(x)
end functions
begin reaction rules
  R1: %x:A(b)@EC + B(a)@PM -> %x:A(b!1)@EC.B(a!1)@PM k_ec(x)
end reaction rules
begin population maps
  A(b)@EC -> A_ec_pop() kg
end population maps
end model
generate_hybrid_model({prefix=>"hyb", overwrite=>1, safe=>0})
"""
    src_path = tmp_path / "hyb.bngl"
    src_path.write_text(bngl, encoding="utf-8")
    proc = subprocess.run(
        [str(_bng_cpp_path()), "--outdir", str(tmp_path), str(src_path)],
        capture_output=True,
        text=True,
        timeout=20,
    )
    assert proc.returncode == 0, proc.stderr
    hpp_path = tmp_path / "hyb_hpp.bngl"
    hpp_text = hpp_path.read_text(encoding="utf-8")
    assert "%x:" not in hpp_text

    sim_path = tmp_path / "hyb_sim.bngl"
    sim_path.write_text(
        hpp_text + '\nsimulate({method=>"nf", t_end=>0.5, n_steps=>5, seed=>1})\n',
        encoding="utf-8",
    )
    proc_sim = subprocess.run(
        [str(_bng_cpp_path()), "--outdir", str(tmp_path), str(sim_path)],
        capture_output=True,
        text=True,
        timeout=20,
    )
    assert proc_sim.returncode == 0, proc_sim.stderr
    gdat = (tmp_path / "hyb_sim.gdat").read_text(encoding="utf-8").strip().splitlines()
    assert float(gdat[-1].split()[-1]) > 10.0


def test_batch_ssa_endpoint_grid_and_large_km_mm4() -> None:
    """BatchSsa matches ODE endpoint grid and avoids float32 b^2 overflow on 4-arg MM."""
    bngl = """begin model
begin parameters
  kcat 1e18
  Km 1e20
end parameters
begin molecule types
  S()
  E()
  P()
end molecule types
begin seed species
  S() 100
  E() 50
  P() 0
end seed species
begin observables
  Molecules S_obs S()
  Molecules E_obs E()
  Molecules P_obs P()
end observables
begin reaction rules
  S() + E() -> P() + E() MM(kcat, Km)
end reaction rules
end model"""
    model = cpp.parse_string(bngl)
    net = cpp.generate_network(model)
    ode_p = float(
        cpp.simulate_ode(model, net, t_end=0.7, n_steps=7)["observables"]["P_obs"][-1]
    )
    batch = cpp.simulate_batch_ssa_cpu(
        model, net, batch_size=64, t_end=0.7, n_steps=7, base_seed=42, threads=2
    )
    assert float(batch["time"][-1]) == 0.7
    assert abs(float(batch["observable_means"]["P_obs"][-1]) - ode_p) < 5.0

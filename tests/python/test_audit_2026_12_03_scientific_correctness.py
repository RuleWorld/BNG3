"""Regression tests for the 2026-12-03 scientific correctness audit (SC-01..SC-07)."""

from __future__ import annotations

import math
import os
from pathlib import Path
import shutil
import subprocess

import bionetgen
from bionetgen import _bionetgen_cpp as cpp
import numpy as np
import pytest


def _native(source: str):
    return bionetgen.BioNetGenModel(cpp.parse_string(source))


def _find_bng_cpp() -> Path:
    env = os.environ.get("BNG3_NATIVE_CLI") or os.environ.get("BNG_CPP")
    if env and Path(env).is_file():
        return Path(env)
    ext_dir = Path(cpp.__file__).resolve().parent
    for name in ("bng_cpp", "bng_cpp.exe"):
        candidate = ext_dir / name
        if candidate.is_file():
            return candidate
    repo_root = Path(__file__).resolve().parents[2]
    for rel in (
        "build/cpp/bng_cpp.exe",
        "build/cpp/bng_cpp",
        "build/cpp/Release/bng_cpp.exe",
        "build/bng_cpp.exe",
        "build/bng_cpp",
    ):
        candidate = repo_root / rel
        if candidate.is_file():
            return candidate
    found = shutil.which("bng_cpp")
    if found is not None:
        return Path(found)
    pytest.skip("bng_cpp CLI executable not available in this test environment")


# ---------------------------------------------------------------------------
# SC-01: Species-scoped local functions honor MoleculesObservables CountUnique
# ---------------------------------------------------------------------------

LOCAL_COUNT_MODEL = """setOption("MoleculesObservables","MODE")
begin model
begin molecule types
  A(b,b,s~u~p)
  B(a)
end molecule types
begin seed species
  A(b!1,b!2,s~u).B(a!1).B(a!2) 5
end seed species
begin observables
  Molecules Pair B(a!1).A(b!1,b!2).B(a!2)
  Molecules U A(s~u)
end observables
begin functions
  rate_fn(x) = Pair(x)
end functions
begin reaction rules
  %x::A(s~u) -> %x::A(s~p) rate_fn(x)
end reaction rules
end model
"""


@pytest.mark.parametrize(
    ("mode", "expected_rate"), [("CountUnique", 1), ("CountAll", 2)]
)
def test_sc01_local_molecules_count_mode(mode, expected_rate):
    model = _native(LOCAL_COUNT_MODEL.replace("MODE", mode))
    result = model.simulate(t_end=1, n_steps=2, rtol=1e-9, atol=1e-12)
    assert result.observables["Pair"][0] == pytest.approx(5 * expected_rate)
    assert result.observables["U"][-1] == pytest.approx(
        5 * math.exp(-expected_rate), rel=1e-7
    )


# ---------------------------------------------------------------------------
# SC-02: Hill kinetics numerical stability (underflow, overflow, boundaries)
# ---------------------------------------------------------------------------

HILL_ODE_MODEL = """begin model
begin molecule types
  S()
  P()
end molecule types
begin seed species
  S() SVAL
  P() 0
end seed species
begin observables
  Molecules Sn S()
  Molecules Pn P()
end observables
begin reaction rules
  S() -> S() + P() Hill(1,KHVAL,POWER)
end reaction rules
end model
"""

HILL_BIRTH_MODEL = """begin model
begin molecule types
  A()
end molecule types
begin seed species
  A() 0
end seed species
begin observables
  Molecules An A()
end observables
begin reaction rules
  0 -> A() RATE
end reaction rules
end model
"""


def _hill_ode_product(s_val, kh_val, power):
    src = (
        HILL_ODE_MODEL.replace("SVAL", str(s_val))
        .replace("KHVAL", str(kh_val))
        .replace("POWER", str(power))
    )
    result = _native(src).simulate(method="ode", t_end=1, n_steps=10)
    return float(result.observables["Pn"][-1])


@pytest.mark.parametrize(
    ("s_val", "kh_val", "power", "expected"),
    [
        (1, 1, 40, 0.5),
        (1e-9, 1e-9, 40, 0.5),
        (1e-50, 1e-50, 40, 0.5),
        (1e50, 1e50, 40, 0.5),
        (2e-9, 1e-9, 40, 1.0 / (1.0 + 2.0**-40)),
        (0.5e-9, 1e-9, 40, 2.0**-40 / (1.0 + 2.0**-40)),
        (1e-9, 0, 40, 1.0),
        (1.0, 1.0, 0, 0.5),
    ],
)
def test_sc02_hill_stability_and_boundaries_native_ode(s_val, kh_val, power, expected):
    assert _hill_ode_product(s_val, kh_val, power) == pytest.approx(
        expected, rel=1e-6, abs=1e-12
    )


def test_sc02_hill_explicit_zero_exponent_boundary():
    src = """begin model
begin molecule types
  A()
end molecule types
begin seed species
  A() 0
end seed species
begin observables
  Molecules An A()
end observables
begin functions
  h0() = Hill(1, 1e-9, 0, 1e-9)
end functions
begin reaction rules
  0 -> A() h0()
end reaction rules
end model
"""
    result = _native(src).simulate(method="ode", t_end=1, n_steps=10)
    assert float(result.observables["An"][-1]) == pytest.approx(0.5, rel=1e-9)


def test_sc02_hill_monotonicity_underflow_regime():
    levels = [0.5e-9, 0.9e-9, 1.0e-9, 1.1e-9, 2.0e-9]
    rates = [_hill_ode_product(s, 1e-9, 40) for s in levels]
    assert rates[0] < rates[1] < rates[2] < rates[3] < rates[4]
    assert rates[2] == pytest.approx(0.5, rel=1e-6)


def test_sc02_hill_scale_invariance_jax_float32():
    jax = pytest.importorskip("jax")
    from bionetgen import jax_ode

    def _model(level):
        return _native(
            HILL_ODE_MODEL.replace("SVAL", str(level))
            .replace("KHVAL", str(level))
            .replace("POWER", "10")
        )

    with jax.enable_x64(False):
        scaled = jax_ode.simulate_jax_ode(_model(1), t_end=1, n_steps=10)
        small = jax_ode.simulate_jax_ode(_model(1e-6), t_end=1, n_steps=10)
        large = jax_ode.simulate_jax_ode(_model(1e6), t_end=1, n_steps=10)
    assert scaled["concentrations"][-1, 1] == pytest.approx(0.5, abs=1e-6)
    assert small["concentrations"][-1, 1] == pytest.approx(0.5, abs=1e-6)
    assert large["concentrations"][-1, 1] == pytest.approx(0.5, abs=1e-6)


@pytest.mark.parametrize("method", ["ssa", "psa"])
def test_sc02_stochastic_hill_scale_invariance(method):
    results = [
        _native(
            HILL_BIRTH_MODEL.replace("RATE", f"Hill(2000,{level},40,{level})")
        ).simulate(method=method, t_end=1, n_steps=1, seed=30000)
        for level in ("1", "1e-9", "1e50")
    ]
    endpoints = [result.observables["An"][-1] for result in results]
    assert endpoints[0] > 0
    assert endpoints[1] == endpoints[0]
    assert endpoints[2] == endpoints[0]


def test_sc02_batch_ssa_hill_scale_invariance_cpu_and_metal():
    caps = {c["name"]: c for c in bionetgen.gpu_backend_capabilities()}
    backends = ["none"]
    if caps.get("metal", {}).get("available"):
        backends.append("metal")
    for backend in backends:
        results = []
        for rate in ("1000", "Hill(2000,1,10,1)", "Hill(2000,1e-6,10,1e-6)"):
            model = _native(HILL_BIRTH_MODEL.replace("RATE", rate))
            batch = model.simulate_batch_ssa(
                backend=backend, batch_size=32, t_end=1, n_steps=1, base_seed=30000
            )
            results.append(batch)
        assert float(np.mean(results[0]["final_species"])) > 900
        np.testing.assert_array_equal(
            results[1]["final_species"], results[0]["final_species"]
        )
        np.testing.assert_array_equal(
            results[2]["final_species"], results[0]["final_species"]
        )


# ---------------------------------------------------------------------------
# SC-03: CVODE and IDA narrow pulses with event-mutable or nonlinear guards
# ---------------------------------------------------------------------------

PULSE_MODEL = """begin model
begin parameters
  on @ON@
  off @OFF@
end parameters
begin molecule types
  X()
end molecule types
begin seed species
  X() 0
end seed species
begin observables
  Molecules Xn X()
end observables
begin functions
  pulse() = if(CONDITION, 500, 0)
  on_value() = on
  off_value() = off
end functions
begin reaction rules
  0 -> X() pulse()
end reaction rules
EVENT
end model
"""

SWITCH_EVENT = """begin bng3_events version 1
  event "switch"
    trigger: time >= 0.25
    initial_value: true
    persistent: true
    use_values_from_trigger_time: true
    assignment: on = 0.501
    assignment: off = 0.503
  end event
end bng3_events"""

AFFINE_COND = "(time() >= on) && (time() < off)"
QUADRATIC_COND = "(time()^2 >= on^2) && (time()^2 < off^2)"
QUARTIC_COND = "(time()^4 >= on^4) && (time()^4 < off^4)"
CENTERED_QUAD_COND = "((time() - 0.502)^2 <= 0.001^2)"
CUBIC_SUM_COND = "(time()^3 + time() >= on^3 + on) && (time()^3 + time() < off^3 + off)"
PULSE_AREA = 500.0 * (0.503 - 0.501)


def _pulse_source(condition: str, event: str = "") -> str:
    on, off = ("3", "4") if event else ("0.501", "0.503")
    return (
        PULSE_MODEL.replace("@ON@", on)
        .replace("@OFF@", off)
        .replace("CONDITION", condition)
        .replace("EVENT", event)
    )


@pytest.mark.parametrize(
    ("condition", "event"),
    [
        (AFFINE_COND, ""),
        (AFFINE_COND, SWITCH_EVENT),
        (QUADRATIC_COND, ""),
        (QUADRATIC_COND, SWITCH_EVENT),
        (QUARTIC_COND, ""),
        (CENTERED_QUAD_COND, ""),
        (CUBIC_SUM_COND, ""),
    ],
    ids=[
        "static_affine",
        "event_mutable_affine",
        "quadratic",
        "event_mutable_quadratic",
        "quartic",
        "centered_quadratic_double_crossing",
        "unresolved_cubic_rootfinding",
    ],
)
def test_sc03_cvode_pulse_integral(condition, event):
    result = _native(_pulse_source(condition, event)).simulate(
        method="ode", t_end=2, n_steps=1, rtol=1e-10, atol=1e-12
    )
    if event:
        assert result.functions["on_value"][-1] == pytest.approx(0.501)
        assert result.functions["off_value"][-1] == pytest.approx(0.503)
    assert result.observables["Xn"][-1] == pytest.approx(PULSE_AREA, abs=1e-7)


@pytest.mark.parametrize(
    ("condition", "event"),
    [
        (AFFINE_COND, ""),
        (AFFINE_COND, SWITCH_EVENT),
        (QUADRATIC_COND, ""),
        (QUADRATIC_COND, SWITCH_EVENT),
        (CENTERED_QUAD_COND, ""),
        (CUBIC_SUM_COND, ""),
    ],
    ids=[
        "static_affine",
        "event_mutable_affine",
        "quadratic",
        "event_mutable_quadratic",
        "centered_quadratic",
        "unresolved_cubic",
    ],
)
def test_sc03_ida_pulse_integral(condition, event):
    source = (
        _pulse_source(condition, event)
        .replace("  X()\nend molecule", "  X()\n  Z()\nend molecule")
        .replace("  X() 0\nend seed", "  X() 0\n  Z() 0\nend seed")
        .replace(
            "  Molecules Xn X()\nend observables",
            "  Molecules Xn X()\n  Molecules Zn Z()\nend observables",
        )
    )
    model = cpp.parse_string(source)
    result = cpp.simulate_ode(
        model,
        cpp.generate_network(model),
        t_end=2,
        n_steps=1,
        rtol=1e-9,
        atol=1e-12,
        algebraic_rules=[("Zn", "Zn - 2 * Xn")],
    )
    assert result["observables"]["Xn"][-1] == pytest.approx(PULSE_AREA, abs=1e-7)
    assert result["observables"]["Zn"][-1] == pytest.approx(2.0 * PULSE_AREA, abs=1e-7)


# ---------------------------------------------------------------------------
# SC-04: Native SBML readFile lowers n-ary relations as pairwise conjunctions
# ---------------------------------------------------------------------------

SBML_RELATION_TEMPLATE = """<?xml version="1.0" encoding="UTF-8"?>
<sbml xmlns="http://www.sbml.org/sbml/level3/version2/core" level="3" version="2">
<model id="relation" substanceUnits="item" extentUnits="item" timeUnits="second"
       volumeUnits="litre">
  <listOfCompartments>
    <compartment id="cell" size="1" spatialDimensions="3" constant="true"/>
  </listOfCompartments>
  <listOfSpecies>
    <species id="X" compartment="cell" initialAmount="0" hasOnlySubstanceUnits="true"
             boundaryCondition="false" constant="false"/>
  </listOfSpecies>
  <listOfReactions>
    <reaction id="birth" reversible="false">
      <listOfProducts>
        <speciesReference species="X" stoichiometry="1" constant="true"/>
      </listOfProducts>
      <kineticLaw>
        <math xmlns="http://www.w3.org/1998/Math/MathML">
          <piecewise>
            <piece><cn>2</cn> CONDITION </piece>
            <otherwise><cn>7</cn></otherwise>
          </piecewise>
        </math>
      </kineticLaw>
    </reaction>
  </listOfReactions>
</model>
</sbml>
"""


@pytest.mark.parametrize(
    ("condition", "expected"),
    [
        ("<apply><gt/><cn>3</cn><cn>2</cn><cn>1</cn></apply>", 2),
        ("<apply><lt/><cn>3</cn><cn>2</cn><cn>1</cn></apply>", 7),
        ("<apply><lt/><cn>1</cn><cn>2</cn><cn>3</cn></apply>", 2),
        ("<apply><geq/><cn>3</cn><cn>3</cn><cn>1</cn></apply>", 2),
        ("<apply><leq/><cn>1</cn><cn>2</cn><cn>2</cn></apply>", 2),
        ("<apply><eq/><cn>2</cn><cn>2</cn><cn>2</cn></apply>", 2),
        ("<apply><eq/><cn>2</cn><cn>2</cn><cn>1</cn></apply>", 7),
        (
            "<apply><and/><apply><gt/><cn>3</cn><cn>2</cn></apply>"
            "<apply><gt/><cn>2</cn><cn>1</cn></apply></apply>",
            2,
        ),
    ],
)
def test_sc04_native_sbml_chained_relations(tmp_path: Path, condition, expected):
    cli = _find_bng_cpp()
    xml_path = tmp_path / "relation.xml"
    xml_path.write_text(
        SBML_RELATION_TEMPLATE.replace("CONDITION", condition), encoding="utf-8"
    )
    driver = tmp_path / "read_relation.bngl"
    driver.write_text(
        'readFile({file=>"relation.xml"})\n'
        'simulate({method=>"ode",t_end=>1,n_steps=>1})\n',
        encoding="utf-8",
    )
    subprocess.run([str(cli), driver.name], cwd=tmp_path, check=True, timeout=30)
    data = np.loadtxt(tmp_path / "read_relation.cdat")
    assert data[-1, 0] == pytest.approx(1.0)
    assert data[-1, 1] == pytest.approx(expected)


@pytest.mark.parametrize("op", ["neq", "rem"])
def test_sc04_native_sbml_rejects_nonbinary_strict_operators(tmp_path: Path, op):
    cli = _find_bng_cpp()
    xml_path = tmp_path / "bad_arity.xml"
    cond = f"<apply><{op}/><cn>3</cn><cn>2</cn><cn>1</cn></apply>"
    xml_path.write_text(
        SBML_RELATION_TEMPLATE.replace("CONDITION", cond), encoding="utf-8"
    )
    driver = tmp_path / "read_bad.bngl"
    driver.write_text(
        'readFile({file=>"bad_arity.xml"})\n'
        'simulate({method=>"ode",t_end=>1,n_steps=>1})\n',
        encoding="utf-8",
    )
    proc = subprocess.run(
        [str(cli), driver.name],
        cwd=tmp_path,
        capture_output=True,
        text=True,
        timeout=30,
    )
    assert proc.returncode != 0


# ---------------------------------------------------------------------------
# SC-05 & SC-06: Native SSA local time coordinate, tolerances, delayed arrivals
# ---------------------------------------------------------------------------

SSA_BIRTH = """begin model
begin molecule types
  A()
end molecule types
begin seed species
  A() 0
end seed species
begin observables
  Molecules An A()
end observables
begin reaction rules
  0 -> A() 4096
end reaction rules
end model
"""

SSA_DELAYED = """begin model
begin molecule types
  A()
  B()
end molecule types
begin seed species
  A() 1
  B() 0
end seed species
begin observables
  Molecules An A()
  Molecules Bn B()
end observables
begin reaction rules
  A() -> B() 4096 delay=0.01171875
end reaction rules
end model
"""

SSA_SPAN = 32 / 4096
SSA_ORIGIN = 2**40


def _ssa_run(
    model,
    network,
    seed=30000,
    origin=SSA_ORIGIN,
    span=SSA_SPAN,
    event_interval=0,
    continue_sim=False,
):
    return cpp.simulate_ssa(
        model,
        network,
        seed=seed,
        t_start=origin,
        t_end=origin + span,
        n_steps=1,
        output_step_interval=event_interval,
        continue_simulation=continue_sim,
    )


def test_sc05_ssa_uniform_output_matches_event_output_at_large_origin():
    m = cpp.parse_string(SSA_BIRTH)
    n = cpp.generate_network(m)
    uniform = _ssa_run(m, n)
    event_output = _ssa_run(m, n, event_interval=1)
    assert list(uniform["time"]) == [SSA_ORIGIN, SSA_ORIGIN + SSA_SPAN]
    assert event_output["observables"]["An"][-1] > 0
    assert uniform["observables"]["An"][-1] == event_output["observables"]["An"][-1]


@pytest.mark.parametrize("origin", [0, SSA_ORIGIN])
def test_sc05_ssa_delayed_product_boundary_and_continuation(origin):
    m = cpp.parse_string(SSA_DELAYED)
    n = cpp.generate_network(m)
    seg1 = _ssa_run(m, n, origin=origin, span=SSA_SPAN, event_interval=1)
    assert seg1["observables"]["An"][-1] == 0
    assert seg1["observables"]["Bn"][-1] == 0

    # Continuing past the minimum delay must deliver the in-flight product B.
    seg2 = _ssa_run(
        m,
        n,
        origin=origin + SSA_SPAN,
        span=SSA_SPAN,
        event_interval=1,
        continue_sim=True,
    )
    assert seg2["observables"]["An"][-1] == 0
    assert seg2["observables"]["Bn"][-1] == 1


def test_sc06_ssa_fixed_seed_clock_translation_invariance():
    m = cpp.parse_string(SSA_BIRTH)
    n = cpp.generate_network(m)
    baseline = _ssa_run(m, n, origin=0, event_interval=1)
    shifted = _ssa_run(m, n, origin=SSA_ORIGIN, event_interval=1)
    assert shifted["observables"]["An"][-1] == baseline["observables"]["An"][-1]


def test_sc06_ssa_shifted_clock_poisson_mean():
    m = cpp.parse_string(SSA_BIRTH)
    n = cpp.generate_network(m)
    seeds = range(30000, 32048)
    zero_counts = []
    shifted_counts = []
    for seed in seeds:
        zero_counts.append(
            int(
                _ssa_run(m, n, seed=seed, origin=0, event_interval=1)["observables"][
                    "An"
                ][-1]
            )
        )
        shifted_counts.append(
            int(
                _ssa_run(m, n, seed=seed, origin=SSA_ORIGIN, event_interval=1)[
                    "observables"
                ]["An"][-1]
            )
        )
    assert shifted_counts == zero_counts
    assert 31.25 <= float(np.mean(zero_counts)) <= 32.75


# ---------------------------------------------------------------------------
# SC-07: Conflicting fixed and free isomorphic seed declarations are rejected
# ---------------------------------------------------------------------------

SEED_CONFLICT_MODEL = """begin model
begin molecule types
  A(b)
  B(a)
end molecule types
begin seed species
  ROWS
  B(a) 0
end seed species
begin observables
  Molecules An A()
  Molecules Bn B()
end observables
begin reaction rules
  A(b) -> B(a) 1
end reaction rules
end model
"""


def test_sc07_equal_constancy_duplicate_seeds_sum():
    free_res = _native(
        SEED_CONFLICT_MODEL.replace("ROWS", "A(b) 3\n  A(b) 2")
    ).simulate(t_end=2, n_steps=2)
    assert free_res.observables["An"][0] == pytest.approx(5.0)
    assert free_res.observables["Bn"][-1] == pytest.approx(
        5.0 * (1.0 - math.exp(-2.0)), rel=1e-7
    )

    fixed_res = _native(
        SEED_CONFLICT_MODEL.replace("ROWS", "$A(b) 3\n  $A(b) 2")
    ).simulate(t_end=2, n_steps=2)
    assert fixed_res.observables["An"][0] == pytest.approx(5.0)
    assert fixed_res.observables["An"][-1] == pytest.approx(5.0)
    assert fixed_res.observables["Bn"][-1] == pytest.approx(10.0, rel=1e-7)


@pytest.mark.parametrize(
    "seed_rows",
    [
        "$A(b) 2\n  A(b) 3",
        "A(b) 3\n  $A(b) 2",
        "$A(b!1).B(a!1) 2\n  B(a!1).A(b!1) 3",
        "B(a!1).A(b!1) 3\n  $A(b!1).B(a!1) 2",
    ],
)
def test_sc07_conflicting_fixed_and_free_seed_rejected(seed_rows):
    model = _native(SEED_CONFLICT_MODEL.replace("ROWS", seed_rows))
    with pytest.raises(
        RuntimeError, match="(?i)fixed|constant|constancy|isomorph|duplicat"
    ):
        model.simulate(method="ode", t_end=2, n_steps=2)

"""Regression tests for the 2026-12-04 scientific correctness audit (D04-01..D04-10)."""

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

ODE_TOLERANCES = dict(rtol=1e-10, atol=1e-12)
MATHML_NS = "http://www.w3.org/1998/Math/MathML"
TIME_CSYMBOL = (
    '<csymbol encoding="text" '
    'definitionURL="http://www.sbml.org/sbml/symbols/time">time</csymbol>'
)
DELAY_CSYMBOL = (
    '<csymbol encoding="text" '
    'definitionURL="http://www.sbml.org/sbml/symbols/delay">delay</csymbol>'
)


def _bngl(
    types: str,
    seeds: str,
    observables: str,
    rules: str = "",
    *,
    compartments: str = "",
    functions: str = "",
    parameters: str = "",
    events: str = "",
) -> str:
    blocks = [
        ("parameters", parameters),
        ("compartments", compartments),
        ("molecule types", types),
        ("seed species", seeds),
        ("observables", observables),
        ("functions", functions),
        ("reaction rules", rules),
        ("bng3_events version 1", events),
    ]
    return (
        "begin model\n"
        + "".join(
            f"begin {name}\n{body}\nend {name.split(' version ')[0]}\n"
            for name, body in blocks
            if body
        )
        + "end model\n"
    )


def _native(source: str):
    model = cpp.parse_string(source)
    return model, cpp.generate_network(model)


def _ode(source: str, **options):
    return cpp.simulate_ode(*_native(source), **ODE_TOLERANCES, **options)


def _event(
    name: str,
    trigger: str,
    *assignments: str,
    priority: int = 0,
    delay: str | None = None,
    persistent: bool = True,
) -> str:
    delay_line = f"  delay: {delay}\n" if delay is not None else ""
    assignment_lines = "".join(f"  assignment: {entry}\n" for entry in assignments)
    return (
        f'event "{name}"\n'
        f"  trigger: {trigger}\n"
        "  initial_value: true\n"
        f"  persistent: {'true' if persistent else 'false'}\n"
        "  use_values_from_trigger_time: false\n"
        f"{delay_line}"
        f"  priority: {priority}\n"
        f"{assignment_lines}end event\n"
    )


def _find_native_cli() -> Path | None:
    env_cli = os.environ.get("BNG3_NATIVE_CLI")
    if env_cli and Path(env_cli).is_file():
        return Path(env_cli).resolve()
    repo_root = Path(__file__).resolve().parents[2]
    for candidate in (
        repo_root / "build" / "cpp" / "bng_cpp",
        repo_root / "build" / "cpp" / "bng_cpp.exe",
        repo_root / "build" / "cpp" / "Release" / "bng_cpp.exe",
    ):
        if candidate.is_file():
            return candidate
    found = shutil.which("bng_cpp")
    if found:
        return Path(found).resolve()
    return None


def _run_cli(path: Path) -> subprocess.CompletedProcess:
    cli = _find_native_cli()
    assert cli is not None, "bng_cpp CLI executable not found"
    run = subprocess.run(
        [str(cli), path.name],
        cwd=path.parent,
        capture_output=True,
        text=True,
        timeout=30,
    )
    assert run.returncode == 0, run.stdout + run.stderr
    return run


def _validate_sbml_if_libsbml_available(path: Path) -> None:
    try:
        import libsbml  # type: ignore
    except ImportError:
        return
    doc = libsbml.readSBMLFromFile(str(path))
    doc.checkConsistency()
    errors = [
        doc.getError(i).getMessage()
        for i in range(doc.getNumErrors())
        if doc.getError(i).getSeverity() >= libsbml.LIBSBML_SEV_ERROR
    ]
    assert not errors, errors


def _native_sbml_cdat(
    source: Path, *, t_end: float = 1.0, n_steps: int = 4
) -> np.ndarray:
    driver = source.with_name("driver.bngl")
    driver.write_text(
        f'readFile({{file=>"{source.name}"}})\n'
        f'simulate({{method=>"ode",t_end=>{t_end},n_steps=>{n_steps},'
        "rtol=>1e-10,atol=>1e-12})\n"
    )
    _run_cli(driver)
    return np.loadtxt(driver.with_suffix(".cdat"))


# ---------------------------------------------------------------------------
# D04-01: Native SBML assignment rule dependency order
# ---------------------------------------------------------------------------


def _write_assignment_order_sbml(
    path: Path,
    rules: list[tuple[str, str]],
    *,
    compartment_size: float = 4.0,
    has_only_substance_units: bool = False,
    flux_var: str = "r",
) -> Path:
    init_attr = (
        f'initialAmount="{3.0 * compartment_size}"'
        if has_only_substance_units
        else 'initialConcentration="3"'
    )
    params_xml = "\n".join(
        f'      <parameter id="{var}" value="0" constant="false"/>' for var, _ in rules
    )
    rules_xml = "\n".join(
        f'      <assignmentRule variable="{var}">'
        f'<math xmlns="{MATHML_NS}">{math_xml}</math></assignmentRule>'
        for var, math_xml in rules
    )
    xml = f"""<?xml version="1.0" encoding="UTF-8"?>
<sbml xmlns="http://www.sbml.org/sbml/level3/version2/core" level="3" version="2">
  <model id="d04_01_assignment_order">
    <listOfCompartments>
      <compartment id="V" spatialDimensions="3" size="{compartment_size}" constant="true"/>
    </listOfCompartments>
    <listOfSpecies>
      <species id="A" compartment="V" {init_attr}
               hasOnlySubstanceUnits="{'true' if has_only_substance_units else 'false'}"
               boundaryCondition="true" constant="true"/>
      <species id="P" compartment="V" initialAmount="0"
               hasOnlySubstanceUnits="true" boundaryCondition="false" constant="false"/>
    </listOfSpecies>
    <listOfParameters>
{params_xml}
    </listOfParameters>
    <listOfRules>
{rules_xml}
    </listOfRules>
    <listOfReactions>
      <reaction id="birth" reversible="false">
        <listOfProducts>
          <speciesReference species="P" stoichiometry="1" constant="true"/>
        </listOfProducts>
        <kineticLaw>
          <math xmlns="{MATHML_NS}"><ci>{flux_var}</ci></math>
        </kineticLaw>
      </reaction>
    </listOfReactions>
  </model>
</sbml>
"""
    path.write_text(xml)
    _validate_sbml_if_libsbml_available(path)
    return path


@pytest.mark.parametrize("order", ["dependency-first", "dependency-last"])
def test_d04_01_native_sbml_assignment_rule_order_concentration(
    tmp_path: Path, order: str
):
    rules = [
        ("q", "<ci>A</ci>"),
        ("r", "<apply><plus/><ci>q</ci><cn>1</cn></apply>"),
    ]
    if order == "dependency-last":
        rules.reverse()
    source = _write_assignment_order_sbml(
        tmp_path / "model.xml", rules, compartment_size=4.0
    )
    cdat = _native_sbml_cdat(source, t_end=1.0, n_steps=4)
    np.testing.assert_allclose(
        cdat[:, -1], np.linspace(0.0, 4.0, 5), rtol=1e-8, atol=1e-11
    )


def test_d04_01_native_sbml_multi_hop_reversed_assignment_chain(tmp_path: Path):
    rules = [
        ("s", "<apply><plus/><ci>r</ci><cn>2</cn></apply>"),
        ("r", "<apply><plus/><ci>q</ci><cn>1</cn></apply>"),
        ("q", "<ci>A</ci>"),
    ]
    source = _write_assignment_order_sbml(
        tmp_path / "chain.xml", rules, compartment_size=4.0, flux_var="s"
    )
    cdat = _native_sbml_cdat(source, t_end=1.0, n_steps=4)
    np.testing.assert_allclose(
        cdat[:, -1], np.linspace(0.0, 6.0, 5), rtol=1e-8, atol=1e-11
    )


def test_d04_01_native_sbml_unit_volume_and_substance_controls(tmp_path: Path):
    rules_rev = [
        ("r", "<apply><plus/><ci>q</ci><cn>1</cn></apply>"),
        ("q", "<ci>A</ci>"),
    ]
    unit_vol = _write_assignment_order_sbml(
        tmp_path / "unit_vol.xml", rules_rev, compartment_size=1.0
    )
    np.testing.assert_allclose(
        _native_sbml_cdat(unit_vol, t_end=1.0, n_steps=4)[:, -1],
        np.linspace(0.0, 4.0, 5),
        rtol=1e-8,
        atol=1e-11,
    )
    substance = _write_assignment_order_sbml(
        tmp_path / "substance.xml",
        rules_rev,
        compartment_size=4.0,
        has_only_substance_units=True,
    )
    np.testing.assert_allclose(
        _native_sbml_cdat(substance, t_end=1.0, n_steps=4)[:, -1],
        np.linspace(0.0, 13.0, 5),
        rtol=1e-8,
        atol=1e-11,
    )


# ---------------------------------------------------------------------------
# D04-02: SSA continuation at a strict trigger boundary
# ---------------------------------------------------------------------------


@pytest.mark.parametrize("comparison", [">", ">="])
@pytest.mark.parametrize("split", [0.75, 1.0, 1.25])
@pytest.mark.parametrize("method", ["ssa", "ode"])
def test_d04_02_event_fires_once_across_continuation_splits(
    tmp_path: Path, comparison: str, split: float, method: str
):
    source = _bngl(
        "A()",
        "A() 0",
        "Molecules X A()",
        events=_event("pulse", f"time {comparison} 1", "X = X + 1"),
    )
    path = tmp_path / "event.bngl"
    path.write_text(source)
    full = bionetgen.load(path).simulate(method=method, t_end=2, n_steps=4, seed=123)
    staged = bionetgen.load(path)
    stage1 = staged.simulate(method=method, t_end=split, n_steps=2, seed=123)
    continued = staged.simulate(
        method=method,
        t_start=split,
        t_end=2,
        n_steps=2,
        continue_simulation=True,
    )
    assert float(full.observables["X"][-1]) == 1.0
    assert float(continued.observables["X"][-1]) == 1.0
    if comparison == ">" and split == 1.0:
        assert float(stage1.observables["X"][-1]) == 0.0
        assert float(continued.observables["X"][0]) == 0.0


def test_d04_02_ssa_continuation_strict_boundary_with_delay(tmp_path: Path):
    source = _bngl(
        "A()",
        "A() 0",
        "Molecules X A()",
        events=_event("delayed_pulse", "time > 1", "X = X + 1", delay="0.25"),
    )
    path = tmp_path / "delayed_event.bngl"
    path.write_text(source)
    staged = bionetgen.load(path)
    stage1 = staged.simulate(method="ssa", t_end=1.0, n_steps=2, seed=123)
    continued = staged.simulate(
        method="ssa",
        t_start=1.0,
        t_end=2.0,
        n_steps=10,
        continue_simulation=True,
    )
    assert float(stage1.observables["X"][-1]) == 0.0
    # At t=1.0 and t=1.2 (< 1.25), the delayed assignment has not executed yet.
    assert float(continued.observables["X"][0]) == 0.0
    assert float(continued.observables["X"][2]) == 0.0
    # At t=1.3 (> 1.25) through t=2.0, it has executed exactly once.
    assert float(continued.observables["X"][3]) == 1.0
    assert float(continued.observables["X"][-1]) == 1.0


# ---------------------------------------------------------------------------
# D04-03 (+ short-delay history coalescence): CVODE DDE time rescaling
# ---------------------------------------------------------------------------


@pytest.mark.parametrize(
    ("horizon", "steps", "delayed"),
    [
        (1.0, 4, True),
        (1e-6, 4, True),
        (1e-10, 4, True),
        (1e-11, 4, True),
        (1e-12, 1, True),
        (1e-12, 4, True),
        (1e-12, 4, False),
    ],
)
def test_d04_03_dde_time_rescaling_and_short_delay_history(
    horizon: float, steps: int, delayed: bool
):
    coefficient = 1.0 / horizon
    rules = f"0 -> A() {coefficient:.17g}"
    if delayed:
        rules += f"\n0 -> B() {coefficient:.17g} * delay(An,{horizon / 4:.17g})"
    source = _bngl(
        "A()\nB()",
        "A() 0\nB() 0",
        "Molecules An A()\nMolecules Bn B()",
        rules,
    )
    result = _ode(source, t_end=horizon, n_steps=steps)
    normalized_times = np.linspace(0.0, 1.0, steps + 1)
    amounts = np.array([result["observables"]["An"], result["observables"]["Bn"]])
    expected_b = (
        np.maximum(0.0, normalized_times - 0.25) ** 2 / 2.0
        if delayed
        else np.zeros_like(normalized_times)
    )
    np.testing.assert_allclose(
        amounts,
        np.array([normalized_times, expected_b]),
        rtol=2e-6,
        atol=2e-8,
    )


# ---------------------------------------------------------------------------
# D04-04: Scale-invariant CVODE/IDA coincident event guard priority
# ---------------------------------------------------------------------------


@pytest.mark.parametrize(
    "multiplier_str,threshold_str",
    [
        ("1", "0.731"),
        ("1e15", "731e12"),
        ("1e-15", "731e-18"),
    ],
)
@pytest.mark.parametrize("steps", [1, 4])
@pytest.mark.parametrize("dae", [False, True])
@pytest.mark.parametrize("swap_priority", [False, True])
def test_d04_04_rescaled_event_guard_preserves_priority(
    multiplier_str: str,
    threshold_str: str,
    steps: int,
    dae: bool,
    swap_priority: bool,
):
    clock_prio = 2 if swap_priority else 1
    state_prio = 1 if swap_priority else 2
    # If state runs first: 0 -> 1 -> 3. If clock runs first: 0 -> 1 -> 4.
    expected_y = 4.0 if swap_priority else 3.0
    events = _event("clock", "time >= 0.731", "Y = 2*Y + 1", priority=clock_prio)
    events += _event(
        "state",
        f"{multiplier_str}*X >= {threshold_str}",
        "Y = 3*Y + 1",
        priority=state_prio,
    )
    types = "A()\nB()"
    seeds = "A() 0\nB() 0"
    observables = "Molecules X A()\nMolecules Y B()"
    options: dict = {}
    if dae:
        types += "\nZ()"
        seeds += "\nZ() 1"
        observables += "\nMolecules Zn Z()"
        options["algebraic_rules"] = [("Zn", "Zn - 1")]
    source = _bngl(types, seeds, observables, "0 -> A() 1", events=events)
    result = _ode(source, t_end=1.0, n_steps=steps, seed=31, **options)
    assert float(result["observables"]["Y"][-1]) == expected_y


def test_d04_04_distinct_close_events_preserve_chronological_order():
    # Clock event fires at 0.731 (priority 1); state event fires genuinely later
    # at 0.731001 (priority 2). Chronological order must put clock first -> Y=4.
    events = _event("clock", "time >= 0.731", "Y = 2*Y + 1", priority=1)
    events += _event("state", "1e15*X >= 731001e9", "Y = 3*Y + 1", priority=2)
    source = _bngl(
        "A()\nB()",
        "A() 0\nB() 0",
        "Molecules X A()\nMolecules Y B()",
        "0 -> A() 1",
        events=events,
    )
    result = _ode(source, t_end=1.0, n_steps=1, seed=31)
    assert float(result["observables"]["Y"][-1]) == 4.0


# ---------------------------------------------------------------------------
# D04-05: Higher-degree polynomial and factored clock guards
# ---------------------------------------------------------------------------


@pytest.mark.parametrize("method", ["cvode", "ida"])
@pytest.mark.parametrize(
    "guard",
    [
        "time>0.6 && time<0.601",
        "(time-0.6)*(time-0.601)*(time+1)<0",
        "time^3 - 0.201*time^2 - 0.8404*time + 0.3606 < 0",
        "(time-0.6)*(time-0.601)*(time+1)*(time+2)<0",
    ],
    ids=["explicit-window", "factored-cubic", "expanded-cubic", "factored-quartic"],
)
def test_d04_05_polynomial_and_factored_clock_pulse(method: str, guard: str):
    source = _bngl(
        "A()\nZ()",
        "A() 0\nZ() 1",
        "Molecules X A()\nMolecules Zn Z()",
        f"0 -> A() if({guard},1000,0)",
    )
    options = {"algebraic_rules": [("Zn", "Zn - 1")]} if method == "ida" else {}
    result = _ode(source, t_end=1.0, n_steps=1, **options)
    assert float(result["observables"]["X"][-1]) == pytest.approx(1.0, rel=2e-6)


# ---------------------------------------------------------------------------
# D04-06: Native SBML delay preserves negative pre-simulation clock
# ---------------------------------------------------------------------------


def _write_delay_sbml(
    path: Path, kinetic_law_math: str, *, include_a: bool = False
) -> Path:
    extra_species = (
        '<species id="A" compartment="V" initialAmount="2" '
        'hasOnlySubstanceUnits="true" boundaryCondition="false" constant="false"/>'
        if include_a
        else ""
    )
    extra_rxn = (
        f"""      <reaction id="growA" reversible="false">
        <listOfProducts>
          <speciesReference species="A" stoichiometry="1" constant="true"/>
        </listOfProducts>
        <kineticLaw><math xmlns="{MATHML_NS}"><cn>1</cn></math></kineticLaw>
      </reaction>"""
        if include_a
        else ""
    )
    modifier_xml = (
        '<listOfModifiers><modifierSpeciesReference species="A"/></listOfModifiers>'
        if include_a
        else ""
    )
    xml = f"""<?xml version="1.0" encoding="UTF-8"?>
<sbml xmlns="http://www.sbml.org/sbml/level3/version2/core" level="3" version="2">
  <model id="d04_06_delay">
    <listOfCompartments>
      <compartment id="V" spatialDimensions="3" size="1" constant="true"/>
    </listOfCompartments>
    <listOfSpecies>
      {extra_species}
      <species id="P" compartment="V" initialAmount="0"
               hasOnlySubstanceUnits="true" boundaryCondition="false" constant="false"/>
    </listOfSpecies>
    <listOfReactions>
      {extra_rxn}
      <reaction id="birth" reversible="false">
        <listOfProducts>
          <speciesReference species="P" stoichiometry="1" constant="true"/>
        </listOfProducts>
        {modifier_xml}
        <kineticLaw><math xmlns="{MATHML_NS}">{kinetic_law_math}</math></kineticLaw>
      </reaction>
    </listOfReactions>
  </model>
</sbml>
"""
    path.write_text(xml)
    _validate_sbml_if_libsbml_available(path)
    return path


def test_d04_06_native_sbml_delay_negative_clock_and_mixed_history(tmp_path: Path):
    # Pure delayed clock: flux = 2 + delay(time, 1) = 1 + t => P(t) = t + t^2/2.
    pure_clock = _write_delay_sbml(
        tmp_path / "delay_clock.xml",
        f"<apply><plus/><cn>2</cn>"
        f"<apply>{DELAY_CSYMBOL}{TIME_CSYMBOL}<cn>1</cn></apply></apply>",
    )
    t = np.linspace(0.0, 1.0, 5)
    expected = t + 0.5 * t * t
    np.testing.assert_allclose(
        _native_sbml_cdat(pure_clock, t_end=1.0, n_steps=4)[:, -1],
        expected,
        rtol=2e-7,
        atol=1e-9,
    )

    # Mixed delayed expression across t = delay = 0.5:
    # A(0) = 2, A' = 1 => A(t) = 2 + t for t >= 0, A(t) = 2 for t < 0.
    # flux = 2 + delay(A + time, 0.5):
    #   [0, 0.5]: 2 + 2 + (t - 0.5) = 3.5 + t => P(0.5) = 1.875
    #   [0.5, 1]: 2 + (1.5 + t) + (t - 0.5) = 3 + 2t => P(1.0) = 1.875 + 2.25 = 4.125
    mixed = _write_delay_sbml(
        tmp_path / "delay_mixed.xml",
        f"<apply><plus/><cn>2</cn>"
        f"<apply>{DELAY_CSYMBOL}"
        f"<apply><plus/><ci>A</ci>{TIME_CSYMBOL}</apply>"
        f"<cn>0.5</cn></apply></apply>",
        include_a=True,
    )
    cdat = _native_sbml_cdat(mixed, t_end=1.0, n_steps=4)
    p_vals = cdat[:, -1]
    assert float(p_vals[2]) == pytest.approx(1.875, rel=1e-6)
    assert float(p_vals[4]) == pytest.approx(4.125, rel=1e-6)


# ---------------------------------------------------------------------------
# D04-07: CPU batch SSA aggregation at large clock origins
# ---------------------------------------------------------------------------


@pytest.mark.parametrize("origin", [0.0, 1e16], ids=["zero-clock", "large-clock"])
def test_d04_07_batch_ssa_aggregation_preserves_grid_and_moments(origin: float):
    model, network = _native(_bngl("A()", "A() 0", "Molecules X A()", "0 -> A() 1"))
    options = dict(t_start=origin, t_end=origin + 4.0, n_steps=2, batch_size=32)
    series = cpp.simulate_ssa(
        model, network, seed=42, batch_gpu_preferred=False, **options
    )
    anchor = cpp.simulate_batch_ssa_cpu(model, network, base_seed=42, **options)
    np.testing.assert_array_equal(series["time"] - origin, [0.0, 2.0, 4.0])
    assert float(anchor["observable_means"]["X"][0]) == 0.0
    assert float(anchor["observable_stds"]["X"][0]) == 0.0
    assert float(anchor["observable_stds"]["X"][1]) > 0.0
    np.testing.assert_array_equal(
        series["observables"]["X"], anchor["observable_means"]["X"]
    )
    assert float(series["observables"]["X"][0]) == 0.0
    assert float(series["observables"]["X"][1]) < float(series["observables"]["X"][2])


# ---------------------------------------------------------------------------
# D04-08: NFnext elapsed-time waiting clock at large origins
# ---------------------------------------------------------------------------


@pytest.mark.parametrize("seed", [1, 13], ids=["control", "rounded-wait"])
def test_d04_08_nfnext_clock_origin_preserves_prejump_state(seed: int):
    model = cpp.parse_string(
        _bngl(
            "A(s~u~p)",
            "A(s~u) 1",
            "Molecules P A(s~p)",
            "A(s~u) -> A(s~p) 0.1",
        )
    )
    baseline = cpp.simulate_nfnext(model, sample_times=[0.0, 2.0, 3.0], seed=seed)
    shifted = cpp.simulate_nfnext(
        model,
        t_start=1e16,
        sample_times=[1e16, 1e16 + 2.0],
        seed=seed,
    )
    if seed == 13:
        np.testing.assert_array_equal(baseline["observables"]["P"], [0.0, 0.0, 1.0])
    np.testing.assert_array_equal(
        shifted["observables"]["P"],
        baseline["observables"]["P"][:2],
    )


def test_d04_08_nfnext_ensemble_matches_shifted_origin_and_exponential_law():
    model = cpp.parse_string(
        _bngl(
            "A(s~u~p)",
            "A(s~u) 1",
            "Molecules P A(s~p)",
            "A(s~u) -> A(s~p) 0.25",
        )
    )
    offsets = [0.0, 2.0, 4.0]
    n_runs = 128
    base_counts = np.zeros(len(offsets))
    shift_counts = np.zeros(len(offsets))
    for seed in range(1, n_runs + 1):
        b = cpp.simulate_nfnext(model, sample_times=offsets, seed=seed)["observables"][
            "P"
        ]
        s = cpp.simulate_nfnext(
            model,
            t_start=1e16,
            sample_times=[1e16 + dt for dt in offsets],
            seed=seed,
        )["observables"]["P"]
        np.testing.assert_array_equal(s, b)
        base_counts += b
        shift_counts += s
    assert shift_counts[0] == 0.0
    # Expected P(t=4) = 1 - exp(-1) ~= 0.6321 => ~81 of 128 runs.
    assert 55.0 <= shift_counts[-1] <= 105.0


# ---------------------------------------------------------------------------
# D04-09: Single-substrate PSA Michaelis-Menten overflow safety
# ---------------------------------------------------------------------------


@pytest.mark.parametrize(
    ("method", "constant"),
    [
        ("psa", "1e300"),
        ("ssa", "1e308"),
        ("psa", "1e308"),
    ],
    ids=["psa-finite-intermediate", "ssa-control", "psa-overflow"],
)
def test_d04_09_single_substrate_mm_poisson_births(method: str, constant: str):
    model, network = _native(
        _bngl(
            "A()\nB()",
            "$A() 10\nB() 0",
            "Molecules X B()",
            f"A() -> A() + B() MM({constant},{constant})",
        )
    )
    simulate = cpp.simulate_ssa if method == "ssa" else cpp.simulate_psa
    totals = [
        float(
            simulate(model, network, t_end=1.0, n_steps=1, seed=seed)["observables"][
                "X"
            ][-1]
        )
        for seed in range(12001, 12129)
    ]
    assert 1030.0 <= sum(totals) <= 1530.0, f"{method} total births {sum(totals)}"


def test_d04_09_psa_surfaces_genuinely_nonfinite_propensity():
    # Two indistinguishable sites give statFactor = 2; 2 * 1e308 overflows to inf.
    model, network = _native(
        _bngl(
            "A(s~u~p,s~u~p)",
            "A(s~u,s~u) 10",
            "Molecules P A(s~p)",
            "A(s~u) -> A(s~p) MM(1e308,1e-10)",
        )
    )
    with pytest.raises(RuntimeError, match="non-finite"):
        cpp.simulate_psa(model, network, t_end=1.0, n_steps=1, seed=1)


# ---------------------------------------------------------------------------
# D04-10 (+ product-side local scope): Local rate matching uses complex compartment
# ---------------------------------------------------------------------------


@pytest.mark.parametrize("scope", ["%x:", "%x::"], ids=["molecule", "species"])
@pytest.mark.parametrize(
    ("pattern", "matches"),
    [
        ("@EC:R()", 0),
        ("@PM:R()", 1),
        ("R()@PM", 1),
    ],
    ids=["aqueous-prefix", "membrane-prefix", "membrane-suffix"],
)
def test_d04_10_reactant_local_rate_uses_complex_compartment(
    scope: str, pattern: str, matches: int
):
    source = _bngl(
        "R(b,s~u~p)\nL(a)",
        "R(b!1,s~u)@PM.L(a!1)@EC 5",
        f"Species Matches {pattern}\nMolecules U R(s~u)",
        f"{scope}R(s~u) -> {scope}R(s~p) f(x)",
        compartments="EC 3 1\nPM 2 1 EC",
        functions="f(x) = 1 + 2*Matches(x)",
    )
    result = _ode(source, t_end=1.0, n_steps=1)
    assert float(result["observables"]["Matches"][0]) == pytest.approx(5.0 * matches)
    assert float(result["observables"]["U"][-1]) == pytest.approx(
        5.0 * math.exp(-(1.0 + 2.0 * matches)), rel=2e-7
    )


@pytest.mark.parametrize("scope", ["%x:", "%x::"], ids=["molecule", "species"])
@pytest.mark.parametrize(
    ("pattern", "matches"),
    [
        ("@EC:R()", 0),
        ("@PM:R()", 1),
        ("R()@PM", 1),
    ],
    ids=["aqueous-prefix", "membrane-prefix", "membrane-suffix"],
)
def test_d04_10_product_local_rate_uses_complex_compartment(
    scope: str, pattern: str, matches: int
):
    # Product-side local scope evaluates Matches(x) on the generated membrane
    # complex R(b!1,s~p)@PM.L(a!1)@EC (whole-species compartment PM, not EC).
    source = _bngl(
        "R(b,s~u~p)\nL(a)",
        "R(b!1,s~u)@PM.L(a!1)@EC 5",
        f"Species Matches {pattern}\nMolecules U R(s~u)",
        f"R(s~u) -> {scope}R(s~p) f(x)",
        compartments="EC 3 1\nPM 2 1 EC",
        functions="f(x) = 1 + 2*Matches(x)",
    )
    result = _ode(source, t_end=1.0, n_steps=1)
    assert float(result["observables"]["Matches"][0]) == pytest.approx(5.0 * matches)
    assert float(result["observables"]["U"][-1]) == pytest.approx(
        5.0 * math.exp(-(1.0 + 2.0 * matches)), rel=2e-7
    )

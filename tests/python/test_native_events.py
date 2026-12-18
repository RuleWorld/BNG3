"""Analytic contracts for continuous-root native event execution."""

import math

import numpy as np
import pytest
from _extdep import require_extension

require_extension()
import bionetgen


def model(tmp_path, trigger="X >= 5", assignments="X = 0", initial="false", extra=""):
    path = tmp_path / "events.bngl"
    path.write_text(f"""begin model
begin parameters
 k 1
end parameters
begin molecule types
 A()
 B()
end molecule types
begin seed species
 A() 10
 B() 2
end seed species
begin observables
 Molecules X A()
 Molecules Y B()
end observables
begin reaction rules
 A() -> 0 k
end reaction rules
begin bng3_events version 1
 event "reset"
 trigger: {trigger}
 initial_value: {initial}
 persistent: true
 use_values_from_trigger_time: true
 {extra}
 {''.join('assignment: '+a.strip()+chr(10) for a in assignments.split(';'))}
 end event
end bng3_events
end model
""")
    return bionetgen.load(str(path))


@pytest.mark.parametrize("steps", [1, 17])
def test_decay_crossing_is_independent_of_output_grid(tmp_path, steps):
    result = model(tmp_path, "X <= 5", "Y = X; X = 1").simulate(
        method="ode", t_end=2, n_steps=steps
    )
    assert result.observables["Y"][-1] == pytest.approx(5, abs=2e-6)
    assert result.observables["X"][-1] == pytest.approx(2 * np.exp(-2), rel=2e-6)


@pytest.mark.parametrize("initial,expected", [("false", 0), ("true", 10 * np.exp(-1))])
def test_initial_trigger_history(tmp_path, initial, expected):
    result = model(tmp_path, "X > 5", "X = 0", initial=initial).simulate(
        method="ode", t_end=1, n_steps=1
    )
    assert result.observables["X"][-1] == pytest.approx(expected, abs=2e-6)


@pytest.mark.parametrize("operator", ["<", "<="])
def test_recurring_reset_rearms_after_trigger_becomes_false(tmp_path, operator):
    result = model(tmp_path, f"X {operator} 5", "X = 10").simulate(
        method="ode", t_end=2, n_steps=1
    )
    assert result.observables["X"][-1] == pytest.approx(40 * np.exp(-2), rel=2e-6)


def test_time_root_and_simultaneous_pre_event_values(tmp_path):
    result = model(tmp_path, "time >= 0.7", "Y = X; X = Y").simulate(
        method="ode", t_end=2, n_steps=1
    )
    assert result.observables["Y"][-1] == pytest.approx(10 * np.exp(-0.7), rel=2e-6)
    assert result.observables["X"][-1] == pytest.approx(2 * np.exp(-1.3), rel=2e-6)


def test_action_parameter_change_preserves_pending_native_event(tmp_path):
    model(tmp_path, "time >= 0.25", "X = 1", extra="delay: 0.5")
    path = tmp_path / "events.bngl"
    with path.open("a") as source:
        source.write("""
begin actions
  simulate({method=>"ode",t_end=>0.5,n_steps=>2})
  setParameter("k","2")
  simulate({method=>"ode",continue=>1,t_start=>0.5,t_end=>1,n_steps=>2})
end actions
""")

    bionetgen.load(str(path)).execute()
    data = np.genfromtxt(path.with_suffix(".gdat"), names=True, deletechars="#")
    assert data["time"][-1] == 1.0
    assert data["X"][-1] == pytest.approx(math.exp(-0.5), rel=2e-6)
    assert not path.with_suffix(".net").exists()


def test_native_event_evaluates_logarithm_at_trigger_state(tmp_path):
    result = model(tmp_path, "X + Y <= 7", "Y = ln(X)").simulate(
        method="ode", t_end=2, n_steps=3
    )
    assert result.observables["Y"][-1] == pytest.approx(math.log(5), rel=2e-6)


def test_repeated_runs_do_not_share_event_history(tmp_path):
    instance = model(tmp_path, "X <= 5", "X = 10")
    first = instance.simulate(method="ode", t_end=2, n_steps=4)
    second = instance.simulate(method="ode", t_end=2, n_steps=4)
    np.testing.assert_array_equal(first.observables["X"], second.observables["X"])


def test_nonstrict_initial_equality_fires(tmp_path):
    result = model(tmp_path, "X >= 10", "X = 0").simulate(
        method="ode", t_end=1, n_steps=1
    )
    assert result.observables["X"][0] == 0


def test_strict_initial_threshold_equality_fires_on_a_rising_surface(tmp_path):
    result = model(tmp_path, "time > 0", "X = 0").simulate(
        method="ode", t_end=1, n_steps=1
    )
    assert result.observables["X"][-1] == pytest.approx(0.0, abs=1e-12)


@pytest.mark.parametrize("trigger", ["(time-1)*(time-1) <= 0", "X*X <= 25"])
def test_nonmonotone_root_surfaces_are_refused(tmp_path, trigger):
    with pytest.raises(
        RuntimeError,
        match="trigger requires one time or species observable against a static threshold",
    ):
        model(tmp_path, trigger, "X = 0").simulate(method="ode", t_end=2, n_steps=1)


def test_affine_state_difference_trigger_executes_with_analytic_law(tmp_path):
    """An affine arithmetic root over reaction-driven observables is a genuine
    sign change.  In this model only A decays, so X = 10*exp(-t) and Y = 2;
    X - Y crosses 5 at t = ln(10/7).  The event sets X = 1, hence
    X(t_end) = exp(-(t_end - ln(10/7))) and Y(t_end) = 2.
    """
    t_end = 2.0
    crossing = math.log(10.0 / 7.0)
    result = model(tmp_path, "X - Y <= 5", "X = 1").simulate(
        method="ode", t_end=t_end, n_steps=2
    )
    assert result.observables["X"][-1] == pytest.approx(
        math.exp(-(t_end - crossing)), rel=1e-5
    )
    assert result.observables["Y"][-1] == pytest.approx(2.0, rel=1e-12)


def test_affine_scaled_state_combination_trigger_executes(tmp_path):
    """Static coefficients times observables stay affine: 2*X - 3*Y =
    20*exp(-t) - 6 crosses 1 at t = ln(20/7), after which X restarts from 1.
    """
    t_end = 3.0
    crossing = math.log(20.0 / 7.0)
    result = model(tmp_path, "2*X - 3*Y < 1", "X = 1").simulate(
        method="ode", t_end=t_end, n_steps=2
    )
    assert result.observables["X"][-1] == pytest.approx(
        math.exp(-(t_end - crossing)), rel=1e-5
    )
    assert result.observables["Y"][-1] == pytest.approx(2.0, rel=1e-12)


@pytest.mark.parametrize(
    "trigger",
    [
        "X*Y <= 25",
        "Y/X <= 5",
        "abs(X) <= 5",
        "(X+Y)*(X-Y) >= 0",
        "X + X*X <= 25",
        "X - 2 <= X*X",
    ],
)
def test_nonlinear_arithmetic_root_surfaces_stay_refused(tmp_path, trigger):
    """Admitting affine surfaces and invariant rational roots must not broaden
    the guard to non-conserved quotients, products, or nonlinear functions,
    whose roots can be tangential or multiple.
    """
    with pytest.raises(
        RuntimeError,
        match=(
            "trigger requires one time or species observable"
            "|event division requires a static nonzero denominator"
        ),
    ):
        model(tmp_path, trigger, "X = 0").simulate(method="ode", t_end=2, n_steps=1)


@pytest.mark.parametrize(
    "syntax",
    [
        "X / (X + Y) <= 0.5",
        "X * (X + Y)^(-1) <= 0.5",
        "X * (X + Y)**(-1) <= 0.5",
    ],
)
@pytest.mark.parametrize("steps", [1, 7, 33])
def test_rational_trigger_with_provably_positive_conserved_denominator_executes_analytically(
    tmp_path, syntax, steps
):
    """Exact rational triggers whose denominator is provably positive and
    invariant across continuous reaction steps and discrete event jumps execute
    at the exact analytic crossing time.
    Here A() -> B() with k=1, X=A, Y=B, Z=C.
    X(t) = 10*exp(-t), Y(t) = 12 - 10*exp(-t).
    X(t)/(X(t) + Y(t)) = 10*exp(-t)/12 crosses 0.5 at t = ln(5/3), where
    X = 6.0 identically.  The event assignment Z = X records this state.
    """
    path = tmp_path / f"events_rational_{steps}.bngl"
    path.write_text(f"""begin model
begin parameters
 k 1
end parameters
begin molecule types
 A()
 B()
 C()
end molecule types
begin seed species
 A() 10
 B() 2
 C() 0
end seed species
begin observables
 Molecules X A()
 Molecules Y B()
 Molecules Z C()
end observables
begin reaction rules
 A() -> B() k
end reaction rules
begin bng3_events version 1
 event "rational_crossing"
 trigger: {syntax}
 initial_value: false
 persistent: true
 use_values_from_trigger_time: true
 assignment: Z = X
 end event
end bng3_events
end model
""")
    loaded = bionetgen.load(str(path))
    result = loaded.simulate(method="ode", t_end=2.0, n_steps=steps)
    assert result.observables["Z"][-1] == pytest.approx(6.0, abs=1e-5)


@pytest.mark.parametrize(
    "trigger,assignment",
    [
        # Denominator crosses zero: X(t) decays from 10 to 0, so X - 5 crosses 0 at t = ln(2)
        ("Y / (X - 5) <= 1", "Z = 1"),
        # Denominator is modified by an event assignment: X is in the denominator
        ("X / (X + Y) <= 0.5", "X = 1"),
        # Denominator is initially negative: X(0) + Y(0) - 20 = -8 < 0
        ("Y / (X + Y - 20) <= 1", "Z = 1"),
        # Denominator depends on time: time is dynamic and not invariant
        ("X / (time + 1) <= 2", "Z = 1"),
    ],
)
def test_rational_trigger_noninvariant_or_crossing_denominators_are_refused(
    tmp_path, trigger, assignment
):
    """Denominators that cross zero, depend on time, are initially non-positive,
    or are modified by event assignments cannot certify global positivity and
    must be strictly refused.
    """
    path = tmp_path / "events_rational_refusal.bngl"
    path.write_text(f"""begin model
begin parameters
 k 1
end parameters
begin molecule types
 A()
 B()
 C()
end molecule types
begin seed species
 A() 10
 B() 2
 C() 0
end seed species
begin observables
 Molecules X A()
 Molecules Y B()
 Molecules Z C()
end observables
begin reaction rules
 A() -> B() k
end reaction rules
begin bng3_events version 1
 event "refusal_test"
 trigger: {trigger}
 initial_value: false
 persistent: true
 use_values_from_trigger_time: true
 assignment: {assignment}
 end event
end bng3_events
end model
""")
    loaded = bionetgen.load(str(path))
    with pytest.raises(
        RuntimeError,
        match="trigger requires one time or species observable",
    ):
        loaded.simulate(method="ode", t_end=2.0, n_steps=1)


def test_delayed_assignment_that_reevaluates_the_trigger_triggers_the_event_again(
    tmp_path,
):
    # SBML 4.12.8: the trigger is re-tested after an execution.  The event is
    # triggered when the amount falls below 5, and its delayed execution
    # happens after the amount has risen above 5 again, so the assignment
    # that restores it makes the trigger true once more.
    # The trigger holds at the start of the simulation and the trigger's
    # initial value is false, so the event fires at t = 0 and its delayed
    # execution runs at t = 1, when the amount has fallen below 5 and the
    # trigger is false.  The assignment restores the amount, which makes the
    # trigger true again, so the event triggers once more.
    result = model(tmp_path, "X > 5", "X = 10", extra="delay: 1.0").simulate(
        method="ode", t_end=1.5, n_steps=15
    )
    values = np.asarray(result.observables["X"], dtype=float)
    # Without the re-test the amount would have kept decaying from 10.
    assert values[-1] == pytest.approx(10.0 * np.exp(-0.5), rel=1e-6)


def test_a_single_event_carries_its_priority_without_changing_the_execution(
    tmp_path,
):
    # The priority orders events that are executed simultaneously.  With one
    # event there is nothing to order, so the value must not change when or
    # what the event does.
    plain = model(tmp_path, "X < 5", "X = 1").simulate(method="ode", t_end=1, n_steps=4)
    prioritised = model(tmp_path, "X < 5", "X = 1", extra="priority: 7").simulate(
        method="ode", t_end=1, n_steps=4
    )
    np.testing.assert_allclose(
        np.asarray(plain.observables["X"]),
        np.asarray(prioritised.observables["X"]),
    )


@pytest.mark.parametrize("rules", ["A() -> B() k\n B() -> A() k", "A() -> 0 time+1"])
def test_species_root_executes_a_non_monotone_surface(tmp_path, rules):
    # The runtime's contract is the first sign change of the root function,
    # not a proven monotone surface, so a species whose amount is not monotone
    # still executes: the event fires at the first crossing and resets it.
    model(tmp_path, "X <= 5", "X = 10")
    path = tmp_path / "events.bngl"
    path.write_text(path.read_text().replace("A() -> 0 k", rules))
    instance = bionetgen.load(str(path))
    result = instance.simulate(method="ode", t_end=2, n_steps=1)
    # The reset to 10 is visible: the value at the end of the run is above the
    # threshold that the trigger watches.
    assert result.observables["X"][-1] > 5.0


def test_recurring_native_event_matches_independent_roadrunner(tmp_path):
    roadrunner = pytest.importorskip("roadrunner")
    sbml = """<sbml xmlns="http://www.sbml.org/sbml/level3/version2/core" level="3" version="2">
<model id="decay_reset"><listOfCompartments><compartment id="c" size="1" constant="true"/></listOfCompartments>
<listOfSpecies>
<species id="A" compartment="c" initialAmount="10" hasOnlySubstanceUnits="true" boundaryCondition="false" constant="false"/>
<species id="B" compartment="c" initialAmount="2" hasOnlySubstanceUnits="true" boundaryCondition="false" constant="false"/>
</listOfSpecies><listOfReactions><reaction id="decay" reversible="false">
<listOfReactants><speciesReference species="A" stoichiometry="1" constant="true"/></listOfReactants>
<kineticLaw><math xmlns="http://www.w3.org/1998/Math/MathML"><ci>A</ci></math></kineticLaw>
</reaction></listOfReactions><listOfEvents><event id="reset" useValuesFromTriggerTime="true">
<trigger initialValue="false" persistent="true"><math xmlns="http://www.w3.org/1998/Math/MathML"><apply><leq/><ci>A</ci><cn>5</cn></apply></math></trigger>
<listOfEventAssignments>
<eventAssignment variable="A"><math xmlns="http://www.w3.org/1998/Math/MathML"><cn>10</cn></math></eventAssignment>
<eventAssignment variable="B"><math xmlns="http://www.w3.org/1998/Math/MathML"><ci>A</ci></math></eventAssignment>
</listOfEventAssignments></event></listOfEvents></model></sbml>"""
    oracle = roadrunner.RoadRunner(sbml)
    oracle.integrator.relative_tolerance = 1e-10
    oracle.integrator.absolute_tolerance = 1e-12
    expected = oracle.simulate(0, 2, 18, selections=["time", "A", "B"])
    actual = model(tmp_path, "X <= 5", "X = 10; Y = X").simulate(
        method="ode", t_end=2, n_steps=17
    )
    np.testing.assert_allclose(
        actual.observables["X"], expected[:, 1], rtol=2e-6, atol=2e-6
    )
    np.testing.assert_allclose(
        actual.observables["Y"], expected[:, 2], rtol=2e-6, atol=2e-6
    )


@pytest.mark.parametrize("time_symbol", ["time", "t"])
def test_dynamic_native_event_priorities_match_independent_roadrunner(
    tmp_path, time_symbol
):
    roadrunner = pytest.importorskip("roadrunner")
    path = tmp_path / "dynamic-priorities.bngl"
    path.write_text(f"""begin molecule types
  S()
  O()
end molecule types
begin seed species
  S() 0
  O() 0
end seed species
begin observables
  Molecules Signal S()
  Molecules Result O()
end observables
begin bng3_events version 1
  event "raise_signal"
    trigger: time >= 1
    initial_value: false
    persistent: true
    use_values_from_trigger_time: false
    delay: 1
    priority: 100
    assignment: Signal = 10
  end event
  event "set_first"
    trigger: time >= 1
    initial_value: false
    persistent: true
    use_values_from_trigger_time: false
    delay: 1
    priority: 10 - Signal + {time_symbol}
    assignment: Result = 1
  end event
  event "set_last"
    trigger: time >= 1
    initial_value: false
    persistent: true
    use_values_from_trigger_time: false
    delay: 1
    priority: 5 + Signal - {time_symbol}
    assignment: Result = 2
  end event
end bng3_events
""")
    actual = bionetgen.load(str(path)).simulate(method="ode", t_end=3, n_steps=3)

    sbml = """<sbml xmlns="http://www.sbml.org/sbml/level3/version2/core" level="3" version="2">
<model id="dynamic_priority"><listOfCompartments><compartment id="c" size="1" constant="true"/></listOfCompartments>
<listOfSpecies>
<species id="Signal" compartment="c" initialAmount="0" hasOnlySubstanceUnits="true" boundaryCondition="false" constant="false"/>
<species id="Result" compartment="c" initialAmount="0" hasOnlySubstanceUnits="true" boundaryCondition="false" constant="false"/>
</listOfSpecies><listOfEvents>
<event id="raise_signal" useValuesFromTriggerTime="false"><trigger initialValue="false" persistent="true"><math xmlns="http://www.w3.org/1998/Math/MathML"><apply><geq/><csymbol definitionURL="http://www.sbml.org/sbml/symbols/time">time</csymbol><cn>1</cn></apply></math></trigger><delay><math xmlns="http://www.w3.org/1998/Math/MathML"><cn>1</cn></math></delay><priority><math xmlns="http://www.w3.org/1998/Math/MathML"><cn>100</cn></math></priority><listOfEventAssignments><eventAssignment variable="Signal"><math xmlns="http://www.w3.org/1998/Math/MathML"><cn>10</cn></math></eventAssignment></listOfEventAssignments></event>
<event id="set_first" useValuesFromTriggerTime="false"><trigger initialValue="false" persistent="true"><math xmlns="http://www.w3.org/1998/Math/MathML"><apply><geq/><csymbol definitionURL="http://www.sbml.org/sbml/symbols/time">time</csymbol><cn>1</cn></apply></math></trigger><delay><math xmlns="http://www.w3.org/1998/Math/MathML"><cn>1</cn></math></delay><priority><math xmlns="http://www.w3.org/1998/Math/MathML"><apply><plus/><apply><minus/><cn>10</cn><ci>Signal</ci></apply><csymbol definitionURL="http://www.sbml.org/sbml/symbols/time">time</csymbol></apply></math></priority><listOfEventAssignments><eventAssignment variable="Result"><math xmlns="http://www.w3.org/1998/Math/MathML"><cn>1</cn></math></eventAssignment></listOfEventAssignments></event>
<event id="set_last" useValuesFromTriggerTime="false"><trigger initialValue="false" persistent="true"><math xmlns="http://www.w3.org/1998/Math/MathML"><apply><geq/><csymbol definitionURL="http://www.sbml.org/sbml/symbols/time">time</csymbol><cn>1</cn></apply></math></trigger><delay><math xmlns="http://www.w3.org/1998/Math/MathML"><cn>1</cn></math></delay><priority><math xmlns="http://www.w3.org/1998/Math/MathML"><apply><minus/><apply><plus/><cn>5</cn><ci>Signal</ci></apply><csymbol definitionURL="http://www.sbml.org/sbml/symbols/time">time</csymbol></apply></math></priority><listOfEventAssignments><eventAssignment variable="Result"><math xmlns="http://www.w3.org/1998/Math/MathML"><cn>2</cn></math></eventAssignment></listOfEventAssignments></event>
</listOfEvents></model></sbml>"""
    oracle = roadrunner.RoadRunner(sbml)
    oracle.integrator.relative_tolerance = 1e-10
    oracle.integrator.absolute_tolerance = 1e-12
    expected = oracle.simulate(0, 3, 4, selections=["time", "Signal", "Result"])
    assert expected[2, 2] == pytest.approx(1.0)
    np.testing.assert_allclose(
        actual.observables["Signal"], expected[:, 1], rtol=0, atol=1e-12
    )
    np.testing.assert_allclose(
        actual.observables["Result"], expected[:, 2], rtol=0, atol=1e-12
    )


def test_simultaneous_assignments_refuse_two_aliases_for_same_species(tmp_path):
    model(tmp_path, assignments="X = 1; Y = 2")
    path = tmp_path / "events.bngl"
    path.write_text(path.read_text().replace("Molecules Y B()", "Molecules Y A()"))
    with pytest.raises(RuntimeError, match="assignments alias the same species"):
        bionetgen.load(str(path)).simulate(method="ode", t_end=2, n_steps=1)


def multi_event_model(tmp_path, events):
    """A model with several native events.

    ``events`` is the text of the ``event`` blocks, one after the other.
    """
    path = tmp_path / "events.bngl"
    path.write_text(f"""begin model
begin parameters
  k 1
end parameters
begin molecule types
  A()
  B()
end molecule types
begin seed species
  A() 10
  B() 2
end seed species
begin observables
  Molecules X A()
  Molecules Y B()
end observables
begin reaction rules
  A() -> 0 k
end reaction rules
begin bng3_events version 1
{events}
end bng3_events
end model
""")
    return bionetgen.load(str(path))


def event_block(
    name, trigger, assignments, priority=None, delay=None, persistent="true"
):
    lines = [
        f'  event "{name}"',
        f"  trigger: {trigger}",
        "  initial_value: false",
        f"  persistent: {persistent}",
        "  use_values_from_trigger_time: true",
    ]
    if delay is not None:
        lines.append(f"  delay: {delay}")
    if priority is not None:
        lines.append(f"  priority: {priority}")
    for assignment in assignments:
        lines.append(f"  assignment: {assignment}")
    lines.append("  end event")
    return "\n".join(lines)


def test_simultaneous_events_are_executed_in_priority_order(tmp_path):
    # SBML L3V2 Core Sec. 4.12.3: the event with the higher priority is
    # executed first, so the lower priority's assignment is the one that
    # survives.
    high_first = multi_event_model(
        tmp_path,
        event_block("high", "X < 5", ["Y = 1"], priority=10)
        + "\n"
        + event_block("low", "X < 5", ["Y = 2"], priority=1),
    ).simulate(method="ode", t_end=2, n_steps=4)
    low_first = multi_event_model(
        tmp_path,
        event_block("high", "X < 5", ["Y = 1"], priority=1)
        + "\n"
        + event_block("low", "X < 5", ["Y = 2"], priority=10),
    ).simulate(method="ode", t_end=2, n_steps=4)

    assert high_first.observables["Y"][-1] == pytest.approx(2.0)
    assert low_first.observables["Y"][-1] == pytest.approx(1.0)


def test_non_persistent_event_is_not_executed_when_its_trigger_is_false(tmp_path):
    # SBML L3V2 Core Sec. 4.12.2: a trigger that is not persistent is
    # re-evaluated before the execution.  The trigger below holds on an
    # interval that is shorter than the delay, so the event is not executed.
    persistent = multi_event_model(
        tmp_path,
        event_block("window", "(X < 5) && (X > 1)", ["Y = 1"], delay=2.0),
    ).simulate(method="ode", t_end=4, n_steps=4)
    not_persistent = multi_event_model(
        tmp_path,
        event_block(
            "window", "(X < 5) && (X > 1)", ["Y = 1"], delay=2.0, persistent="false"
        ),
    ).simulate(method="ode", t_end=4, n_steps=4)

    assert persistent.observables["Y"][-1] == pytest.approx(1.0)
    assert not_persistent.observables["Y"][-1] == pytest.approx(2.0)


def test_an_execution_that_triggers_another_event_runs_a_cascade(tmp_path):
    # SBML L3V2 Core Sec. 4.12.7: every trigger is re-tested after an
    # execution, so the event whose trigger the assignment made true is
    # executed at the same instant.
    result = multi_event_model(
        tmp_path,
        event_block("first", "X < 5", ["Y = 200"])
        + "\n"
        + event_block("second", "Y > 100", ["X = 1"]),
    ).simulate(method="ode", t_end=2, n_steps=4)

    # The second event resets X at the instant the first one fires, so X
    # decays from 1 instead of continuing to decay from 10.
    assert result.observables["Y"][-1] == pytest.approx(200.0)
    assert result.observables["X"][-1] == pytest.approx(np.exp(-(2.0 - np.log(2.0))))


def test_nonfirst_cvode_root_group_executes_its_event(tmp_path):
    result = multi_event_model(
        tmp_path,
        event_block("later", "time >= 100", ["Y = 999"])
        + "\n"
        + event_block("decay", "X < 5", ["Y = 123"]),
    ).simulate(method="ode", t_end=2, n_steps=4)

    assert result.observables["Y"][-1] == pytest.approx(123.0)


@pytest.mark.parametrize("threshold,expected", [(4, 7), (6, 9)])
def test_event_assignment_samples_a_piecewise_value(tmp_path, threshold, expected):
    # X=5 at the crossing; the condition is sampled when the event assigns Y.
    result = model(tmp_path, "X <= 5", f"Y = if(X > {threshold}, 7, 9)").simulate(
        method="ode", t_end=1, n_steps=1
    )
    assert result.observables["Y"][-1] == pytest.approx(expected)


def test_piecewise_assignment_does_not_sample_an_unselected_distribution(tmp_path):
    plain = model(tmp_path, "X <= 5", "Y = 7; X = distrib_uniform(1, 2)")
    expected = plain.simulate(method="ode", t_end=1, n_steps=1, seed=17)
    conditional = model(
        tmp_path,
        "X <= 5",
        "Y = if(X > 4, 7, distrib_uniform(1, 2)); X = distrib_uniform(1, 2)",
    )
    actual = conditional.simulate(method="ode", t_end=1, n_steps=1, seed=17)
    np.testing.assert_array_equal(actual.concentrations, expected.concentrations)


def test_cross_compartment_catalyst_product_keeps_declared_compartment(tmp_path):
    """A catalyst product must not inherit the other reactant's compartment."""
    import bionetgen._bionetgen_cpp as cpp

    bngl = tmp_path / "comptest.bngl"
    bngl.write_text("""begin model
begin compartments
  c1 3 1
  c2 3 1
end compartments
begin molecule types
  A()
  B()
  C()
end molecule types
begin seed species
  @c1:A() 10
  @c2:B() 5
end seed species
begin observables
  Species Cc @c1:C()
end observables
begin reaction rules
  r: @c1:A() + @c2:B() -> @c1:C() + @c2:B() 1
end reaction rules
end model
""")
    model = cpp.parse_file(str(bngl))
    network = cpp.generate_network(model)
    names = list(network.species_names)
    assert any("c1" in n and "C()" in n for n in names), names
    assert not any("c2" in n and "C()" in n for n in names), names


def test_strict_trigger_at_zero_with_zero_initial_slope_does_not_refuse(tmp_path):
    """A strict trigger false at t=0 with a zero initial slope is not an error.

    The event may still rise later; CVODE's per-step crossing check detects
    that. Refusing to simulate at initialization turns a valid model into an
    unsupported one.
    """
    import bionetgen._bionetgen_cpp as cpp
    from bionetgen.model import BioNetGenModel

    bngl = tmp_path / "strict0.bngl"
    bngl.write_text("""begin model
begin parameters
  k 0
end parameters
begin molecule types
  X()
  A()
end molecule types
begin seed species
  X() 0
  A() 10
end seed species
begin observables
  Species Aobs A()
  Species A_amt A()
  Species X_amt X()
end observables
begin reaction rules
  decay: A() -> 0 0.01
end reaction rules
begin bng3_events version 1
  event "growth"
    trigger: X_amt > 0
    initial_value: true
    persistent: true
    use_values_from_trigger_time: true
    assignment: A_amt = 0
  end event
end bng3_events
end model
""")
    model = cpp.parse_file(str(bngl))
    result = BioNetGenModel(model, source_path=str(bngl)).simulate(
        method="ode", t_end=1.0, n_steps=5
    )
    assert len(result.observables["Aobs"]) == 6
    assert result.observables["Aobs"][-1] < 10


def test_single_reactant_catalyst_is_not_transported_by_new_product(tmp_path):
    """A catalyst that is also the sole reactant stays in its compartment.

    With one reactant and two products, index-based reactant→product pairing
    would move the catalyst into the new product's compartment, turning a
    nuclear catalyst that synthesizes a cytoplasmic product into a spurious
    transport reaction.
    """
    import bionetgen._bionetgen_cpp as cpp

    bngl = tmp_path / "catalyst_transport.bngl"
    bngl.write_text("""begin model
begin compartments
  nucleus 3 1
  cytoplasm 3 1 nucleus
end compartments
begin molecule types
  D()
  M()
end molecule types
begin seed species
  @nucleus:D() 2
  @cytoplasm:M() 0
end seed species
begin observables
  Species Dnuc @nucleus:D()
  Species Mcyt @cytoplasm:M()
end observables
begin reaction rules
  tx: @nucleus:D() -> @cytoplasm:M() + @nucleus:D() 1
end reaction rules
end model
""")
    model = cpp.parse_file(str(bngl))
    network = cpp.generate_network(model)
    names = list(network.species_names)
    assert not any("cytoplasm" in n and "D()" in n for n in names), names
    assert any("nucleus" in n and "D()" in n for n in names), names


def test_declared_function_named_e_shadows_euler_builtin(tmp_path):
    """A user function E() must not be replaced by Euler's constant e.

    Function names are lowercased on parse; the compiled rate-law resolver
    must consult declared functions before builtins so E() keeps its dynamic
    value instead of evaluating to 2.718... .
    """
    import bionetgen

    bngl = tmp_path / "named_e.bngl"
    bngl.write_text("""begin model
begin parameters
  k 1
  Et 10
end parameters
begin molecule types
  A()
end molecule types
begin seed species
  A() 2
end seed species
begin observables
  Species Aobs A()
end observables
begin functions
  E() = Et - Aobs
end functions
begin reaction rules
  r: 0 -> A() E() TotalRate
end reaction rules
end model
""")
    result = bionetgen.load(str(bngl)).simulate(method="ode", t_end=1, n_steps=2)
    assert result.observables["Aobs"][0] == 2.0
    # dA/dt = E() = 10 - A; A(1) = 10 - 8*exp(-1) ~= 7.057, not 2 + e ~= 4.718.
    assert result.observables["Aobs"][-1] == pytest.approx(7.057, rel=1e-3)


def test_strict_trigger_root_zero_fires_at_start_right_limit(tmp_path):
    """A strict trigger at zero must fire at t_start+, not the first grid point.

    CVODE sees a root that starts at exactly zero as having no crossing. The
    engine probes the right limit with a tiny step and polls the trigger after
    that step, including CV_TSTOP_RETURN, so the event fires before species
    the event freezes can accumulate.
    """
    import bionetgen

    bngl = tmp_path / "zero_root_right_limit.bngl"
    bngl.write_text("""begin model
begin parameters
  k 1e9
  alive 1
end parameters
begin molecule types
  X()
  Y()
  A()
end molecule types
begin seed species
  X() 0
  Y() 0
  A() 0
end seed species
begin observables
  Species X_amt X()
  Species Y_amt Y()
  Species A_amt A()
end observables
begin functions
  prod() = k * alive
end functions
begin reaction rules
  grow: 0 -> A() prod() TotalRate
  make_y: 0 -> Y() 0.1 TotalRate
  raise_x: 0 -> X() 10 * Y_amt TotalRate
end reaction rules
begin bng3_events version 1
  event "stop"
    trigger: X_amt > 0
    initial_value: true
    persistent: true
    use_values_from_trigger_time: true
    assignment: alive = 0
  end event
end bng3_events
end model
""")
    # A() production (k=1e9) starts immediately; the event fires as soon as
    # X>0. If it fires at the first grid point (t=0.05), A reaches ~5e7; at
    # the right limit it stays near zero.
    result = bionetgen.load(str(bngl)).simulate(method="ode", t_end=0.1, n_steps=2)
    assert result.observables["A_amt"][-1] < 1.0, list(result.observables["A_amt"])


def test_strict_time_gt_zero_preserves_initial_output_and_functions(tmp_path):
    """A ``time > 0`` event is false at t=0 and fires at t=0+.

    Both observables and zero-argument functions evaluated at t=0 must see the
    pre-event initial state, while t > 0 sees the post-event state.
    """
    import bionetgen

    bngl = tmp_path / "strict_initial_output.bngl"
    bngl.write_text("""begin model
begin parameters
  k 0
end parameters
begin molecule types
  X()
  V()
end molecule types
begin seed species
  X() 6
  V() 1
end seed species
begin observables
  Species X_amt X()
  Species V_amt V()
end observables
begin functions
  conc_x() = X_amt / V_amt
end functions
begin reaction rules
  hold: X() -> X() k
end reaction rules
begin bng3_events version 1
  event "dilute"
    trigger: time > 0
    initial_value: true
    persistent: true
    use_values_from_trigger_time: true
    assignment: V_amt = V_amt * 3
  end event
end bng3_events
end model
""")
    result = bionetgen.load(str(bngl)).simulate(method="ode", t_end=1.0, n_steps=4)
    assert result.observables["V_amt"][0] == pytest.approx(1.0, abs=1e-12)
    assert result.observables["V_amt"][1] == pytest.approx(3.0, abs=1e-12)
    assert result.functions["conc_x"][0] == pytest.approx(6.0, abs=1e-12)
    assert result.functions["conc_x"][1] == pytest.approx(2.0, abs=1e-12)


def test_simultaneous_conjunctive_roots_and_zero_arg_time_function(tmp_path):
    """Simultaneous rising CVODE roots across conjunctive triggers must all be checked.

    When an earlier event shares the rising conjunct ``time >= last + step``
    with a false guard ``time >= 10`` while a later event has a true guard
    ``time < 10``, the later event must still fire and evaluate zero-argument
    ``time()`` inside a referenced assignment-rule function.
    """
    import bionetgen

    bngl = tmp_path / "simultaneous_conjunctive_roots.bngl"
    bngl.write_text("""begin model
begin parameters
  step 0.25
  t_switch 10
  k 0
end parameters
begin molecule types
  Last()
  Val()
end molecule types
begin seed species
  Last() 0
  Val() 0
end seed species
begin observables
  Species Last_amt Last()
  Species Val_amt Val()
end observables
begin functions
  clock_fn() = time() * 2
end functions
begin reaction rules
  hold: Val() -> Val() k
end reaction rules
begin bng3_events version 1
  event "late_regime"
    trigger: (time >= t_switch) && (time > Last_amt + step)
    initial_value: true
    persistent: true
    use_values_from_trigger_time: true
    assignment: Val_amt = 999
    assignment: Last_amt = time
  end event
  event "early_regime"
    trigger: (time < t_switch) && (time >= Last_amt + step)
    initial_value: true
    persistent: true
    use_values_from_trigger_time: true
    assignment: Val_amt = clock_fn()
    assignment: Last_amt = time
  end event
end bng3_events
end model
""")
    result = bionetgen.load(str(bngl)).simulate(method="ode", t_end=1.0, n_steps=4)
    assert result.observables["Last_amt"][-1] == pytest.approx(1.0, abs=1e-6)
    assert result.observables["Val_amt"][-1] == pytest.approx(2.0, abs=1e-6)


def test_many_scheduled_set_parameter_actions_avoid_quadratic_reparse(tmp_path):
    """Repeated setParameter actions must refresh CompiledModel without re-parsing the protocol."""
    import time
    import bionetgen._bionetgen_cpp as cpp

    n_phases = 250
    lines = [
        "begin model",
        "begin parameters",
        "  p_val 0",
        "end parameters",
        "begin functions",
        "  out_p() = p_val",
        "end functions",
        "end model",
        "begin actions",
        "  generate_network({overwrite=>1})",
    ]
    for i in range(1, n_phases + 1):
        t0 = (i - 1) * 0.01
        t1 = i * 0.01
        cont = "continue=>1, " if i > 1 else ""
        lines.append(
            f'  simulate({{{cont}method=>"ode", t_start=>{t0:.4f}, t_end=>{t1:.4f}, '
            f"n_steps=>1, print_functions=>1}})"
        )
        lines.append(f'  setParameter("p_val", "{t1:.4f}")')
    lines.append("end actions")

    bngl_path = tmp_path / "many_set_param.bngl"
    bngl_path.write_text("\n".join(lines) + "\n", encoding="utf-8")
    model = cpp.parse_string(bngl_path.read_text(encoding="utf-8"))
    t_start = time.perf_counter()
    cpp.execute(model, str(bngl_path), False)
    elapsed = time.perf_counter() - t_start

    gdat_lines = [
        line.strip()
        for line in (tmp_path / "many_set_param.gdat").read_text().splitlines()
        if line.strip() and not line.lstrip().startswith("#")
    ]
    assert len(gdat_lines) >= n_phases
    last_fields = [float(tok) for tok in gdat_lines[-1].split()]
    assert last_fields[0] == pytest.approx(n_phases * 0.01, abs=1e-6)
    assert last_fields[1] == pytest.approx((n_phases - 1) * 0.01, abs=1e-6)
    assert elapsed < 15.0, f"Action execution regressed to quadratic: {elapsed:.2f}s"


def test_event_gdat_print_functions_reuses_session_snapshot(tmp_path):
    """writeOutputFiles with print_functions=1 must not deep-copy SimulationSession per cell."""
    import time
    import bionetgen._bionetgen_cpp as cpp

    fn_defs = "\n".join(f"  f_{i}() = X_obs + k_p + {i}" for i in range(20))
    bngl_text = f"""begin model
begin parameters
  k_p 1
  k_r 0.2
end parameters
begin molecule types
  X()
end molecule types
begin seed species
  X() 1
end seed species
begin observables
  Species X_obs X()
end observables
begin functions
{fn_defs}
end functions
begin reaction rules
  grow: 0 -> X() k_r
end reaction rules
begin bng3_events version 1
  event "bump_k"
    trigger: time >= 5
    initial_value: false
    persistent: true
    use_values_from_trigger_time: true
    assignment: k_p = 10
  end event
end bng3_events
end model
begin actions
  generate_network({{overwrite=>1}})
  simulate({{method=>"ode", t_end=>10, n_steps=>400, print_functions=>1}})
end actions
"""
    bngl_path = tmp_path / "event_gdat_perf.bngl"
    bngl_path.write_text(bngl_text, encoding="utf-8")
    model = cpp.parse_string(bngl_text)
    t_start = time.perf_counter()
    cpp.execute(model, str(bngl_path), False)
    elapsed = time.perf_counter() - t_start

    rows = [
        [float(tok) for tok in line.split()]
        for line in (tmp_path / "event_gdat_perf.gdat").read_text().splitlines()
        if line.strip() and not line.lstrip().startswith("#")
    ]
    assert len(rows) == 401
    # Before event (t=0): X=1, k_p=1 -> f_0 = 2.0, f_19 = 21.0
    assert rows[0][2] == pytest.approx(2.0, abs=1e-6)
    assert rows[0][21] == pytest.approx(21.0, abs=1e-6)
    # After event (t=10): X=1 + 0.2*10 = 3.0, k_p=10 -> f_0 = 13.0, f_19 = 32.0
    assert rows[-1][2] == pytest.approx(13.0, abs=1e-5)
    assert rows[-1][21] == pytest.approx(32.0, abs=1e-5)
    assert elapsed < 10.0, f"Event gdat print_functions took too long: {elapsed:.2f}s"


@pytest.mark.parametrize(
    "p_after,expected_b_at_8",
    [
        # E1 fires at t=2 (A=2): p=5 => q=5*2=10 > 8, so E2 cascades immediately at t=2 with B=10.
        (5.0, 10.0),
        # E1 fires at t=2 (A=2): p=2 => q=2*2=4 <= 8; A(t)=1+0.5*t grows until q=2*A=8 at t=6,
        # where E2 triggers continuously with B=8.
        (2.0, 8.0),
        # E1 fires at t=2 (A=2): p=0 => q=0 for t>=2, so E2 never triggers (B stays 0).
        (0.0, 0.0),
    ],
)
def test_sbml_event_trigger_multiplying_event_assigned_parameter_and_continuous_species(
    tmp_path, p_after, expected_b_at_8
):
    """Piecewise-affine triggers of the form p * A > threshold (where p is an
    event-modified discrete parameter/state and A is continuous) must be admitted
    and match exact analytical values (and libRoadRunner when installed) for both
    same-instant cascades and subsequent continuous crossings.
    """
    sbml_path = tmp_path / f"event_assignrule_prod_{int(p_after)}.xml"
    sbml_path.write_text(
        f"""<?xml version="1.0" encoding="UTF-8"?>
<sbml xmlns="http://www.sbml.org/sbml/level3/version2/core" level="3" version="2">
  <model id="event_assignrule_prod" timeUnits="second" substanceUnits="mole" extentUnits="mole">
    <listOfCompartments>
      <compartment id="C" spatialDimensions="3" size="1.0" constant="true"/>
    </listOfCompartments>
    <listOfSpecies>
      <species id="A" compartment="C" initialAmount="1.0" hasOnlySubstanceUnits="true" boundaryCondition="false" constant="false"/>
      <species id="B" compartment="C" initialAmount="0.0" hasOnlySubstanceUnits="true" boundaryCondition="false" constant="false"/>
    </listOfSpecies>
    <listOfParameters>
      <parameter id="p" value="1.0" constant="false"/>
      <parameter id="q" constant="false"/>
    </listOfParameters>
    <listOfRules>
      <rateRule variable="A">
        <math xmlns="http://www.w3.org/1998/Math/MathML"><cn>0.5</cn></math>
      </rateRule>
      <assignmentRule variable="q">
        <math xmlns="http://www.w3.org/1998/Math/MathML">
          <apply><times/><ci>p</ci><ci>A</ci></apply>
        </math>
      </assignmentRule>
    </listOfRules>
    <listOfEvents>
      <event id="E1" useValuesFromTriggerTime="true">
        <trigger initialValue="true" persistent="true">
          <math xmlns="http://www.w3.org/1998/Math/MathML">
            <apply><geq/><csymbol encoding="text" definitionURL="http://www.sbml.org/sbml/symbols/time">time</csymbol><cn>2.0</cn></apply>
          </math>
        </trigger>
        <listOfEventAssignments>
          <eventAssignment variable="p"><math xmlns="http://www.w3.org/1998/Math/MathML"><cn>{p_after}</cn></math></eventAssignment>
        </listOfEventAssignments>
      </event>
      <event id="E2" useValuesFromTriggerTime="true">
        <trigger initialValue="true" persistent="true">
          <math xmlns="http://www.w3.org/1998/Math/MathML">
            <apply><gt/><ci>q</ci><cn>8.0</cn></apply>
          </math>
        </trigger>
        <listOfEventAssignments>
          <eventAssignment variable="B"><math xmlns="http://www.w3.org/1998/Math/MathML"><ci>q</ci></math></eventAssignment>
        </listOfEventAssignments>
      </event>
    </listOfEvents>
  </model>
</sbml>
""",
        encoding="utf-8",
    )
    loaded = bionetgen.from_sbml(str(sbml_path))
    result = loaded.simulate(
        method="ode", t_end=8.0, n_steps=40, rtol=1e-10, atol=1e-12
    )
    assert result.observables["A"][-1] == pytest.approx(5.0, abs=1e-6)
    assert result.observables["B"][-1] == pytest.approx(expected_b_at_8, abs=1e-6)

    try:
        import roadrunner
    except ImportError:
        return
    rr = roadrunner.RoadRunner(str(sbml_path))
    rr_res = rr.simulate(0.0, 8.0, 41)
    assert result.observables["B"][-1] == pytest.approx(
        float(rr_res[-1, rr_res.colnames.index("[B]")]), abs=1e-5
    )

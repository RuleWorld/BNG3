"""SBML event translation for the Playground-derived atomizer.

Fixed-time events and narrowly proven analytic state-event systems are lowered
to executable BNGL action phases. General state-dependent event scheduling
remains explicit because the BNGL action language has no trigger scheduler.
"""

from __future__ import annotations

import ast
import copy
import math
import re
from collections.abc import Mapping
from dataclasses import dataclass, field, replace
from typing import Any, Callable, Dict, List, Optional, Sequence, Set, Tuple

from .types import SBMLEvent, SBMLRule, standardize_name


def _no_event_affine_rate(
    _identifier: str, _event: SBMLEvent
) -> Optional[Tuple[float, float]]:
    return None


def _no_event_exponential_rate(
    _identifier: str, _event: SBMLEvent
) -> Optional[Tuple[float, float]]:
    return None


def _no_event_square_linear_rate(
    _identifier: str, _event: SBMLEvent
) -> Optional[Tuple[float, float]]:
    return None


def _no_event_species_volume_change(
    _identifier: str, _event: SBMLEvent
) -> Optional[Tuple[float, float]]:
    return None


def _no_event_volume_assignment_targets(
    _identifier: str, _event: SBMLEvent
) -> Sequence[str]:
    return ()


def _no_compartment_state_pattern(_compartment_id: str) -> Optional[str]:
    return None


def _no_species_concentration_volume(
    _species_id: str, _event: SBMLEvent, _time: float
) -> Optional[float]:
    return 1.0


def _no_event_reaction_rate(_identifier: str, _event: SBMLEvent) -> Optional[float]:
    return None


def _no_priority_event_reaction_rate(
    _identifier: str,
    _event: SBMLEvent,
    _state_values: Optional[Mapping[str, float]] = None,
) -> Optional[float]:
    return None


def _no_priority_assignment_value(
    _identifier: str,
    _time: float,
    _event: SBMLEvent,
    _state_values: Mapping[str, float],
) -> Optional[float]:
    return None


def _no_event_quadratic_rate(
    _identifier: str, _event: SBMLEvent
) -> Optional[Tuple[float, float, float, float]]:
    return None


def _no_event_quadratic_state_values(
    _identifier: str, _value: float, _event: SBMLEvent
) -> Optional[Mapping[str, float]]:
    return None


def _no_event_quadratic_rate_from_state(
    _identifier: str,
    _event: SBMLEvent,
    _state_values: Mapping[str, float],
) -> Optional[Tuple[float, float, float, float]]:
    return None


def _no_event_quadratic_state_values_from_state(
    _identifier: str,
    _value: float,
    _event: SBMLEvent,
    _state_values: Mapping[str, float],
) -> Optional[Mapping[str, float]]:
    return None


def _no_first_order_cycle_event_system() -> (
    Optional[Tuple[Tuple[str, str, str], Tuple[float, float, float]]]
):
    return None


def _no_first_order_transfer_event_system() -> Optional[Tuple[str, str, float]]:
    return None


def _no_first_order_chain_event_system() -> (
    Optional[Tuple[str, str, str, float, float]]
):
    return None


@dataclass(frozen=True)
class _FirstOrderCycleTrajectory:
    total: float
    rates: Tuple[float, float, float]
    equilibrium: Tuple[float, float, float]
    mu: float
    discriminant: float
    u: float
    w: float
    v: float
    z: float
    a11: float
    a12: float
    a21: float
    a22: float

    @property
    def discriminant_tolerance(self) -> float:
        scale = max(
            (self.rates[0] + self.rates[2]) ** 2,
            self.rates[1] ** 2,
            abs(self.rates[0] * self.rates[2]),
            1e-300,
        )
        return 1e-14 * scale

    def state_at(self, elapsed: float) -> Optional[Tuple[float, float, float]]:
        if not math.isfinite(elapsed) or elapsed < 0:
            return None
        q = self.discriminant
        tolerance = self.discriminant_tolerance
        if q > tolerance:
            delta = math.sqrt(q)
            try:
                plus = math.exp((self.mu + delta) * elapsed)
                minus = math.exp((self.mu - delta) * elapsed)
            except OverflowError:
                return None
            first = (
                0.5 * (self.u + self.v / delta) * plus
                + 0.5 * (self.u - self.v / delta) * minus
            )
            second = (
                0.5 * (self.w + self.z / delta) * plus
                + 0.5 * (self.w - self.z / delta) * minus
            )
        elif q < -tolerance:
            omega = math.sqrt(-q)
            try:
                decay = math.exp(self.mu * elapsed)
            except OverflowError:
                return None
            cosine = math.cos(omega * elapsed)
            sine = math.sin(omega * elapsed)
            first = decay * (self.u * cosine + self.v * sine / omega)
            second = decay * (self.w * cosine + self.z * sine / omega)
        else:
            try:
                decay = math.exp(self.mu * elapsed)
            except OverflowError:
                return None
            first = decay * (self.u + self.v * elapsed)
            second = decay * (self.w + self.z * elapsed)

        first += self.equilibrium[0]
        second += self.equilibrium[1]
        third = self.total - first - second
        values = [first, second, third]
        if not all(math.isfinite(value) for value in values):
            return None
        scale = max(1e-300, abs(self.total), *(abs(value) for value in values))
        for index, value in enumerate(values):
            if value < -1e-12 * scale:
                return None
            if value < 0:
                values[index] = 0.0
        correction = self.total - math.fsum(values)
        values[2] += correction
        if values[2] < -1e-12 * scale:
            return None
        return values[0], values[1], max(0.0, values[2])

    def first_derivative(self, elapsed: float) -> Optional[float]:
        values = self.state_at(elapsed)
        if values is None:
            return None
        first, _second, third = values
        derivative = -self.rates[0] * first + self.rates[2] * third
        return derivative if math.isfinite(derivative) else None

    def extrema_times(self, horizon: float) -> Optional[List[float]]:
        if not math.isfinite(horizon) or horizon < 0:
            return None
        q = self.discriminant
        tolerance = self.discriminant_tolerance
        roots: List[float] = []
        if q < -tolerance:
            omega = math.sqrt(-q)
            cosine_coefficient = self.mu * self.u + self.v
            sine_coefficient = self.mu * self.v / omega - omega * self.u
            if not math.isfinite(cosine_coefficient) or not math.isfinite(
                sine_coefficient
            ):
                return None
            if cosine_coefficient == 0 and sine_coefficient == 0:
                return roots
            phase = math.atan2(-cosine_coefficient, sine_coefficient)
            if not math.isfinite(phase):
                return None
            first_n = math.floor(-phase / math.pi) - 1
            span_ratio = omega * horizon / math.pi
            if not math.isfinite(span_ratio) or span_ratio > 10_000:
                return None
            count = math.ceil(span_ratio) + 4
            if count > 10_000:
                return None
            for n in range(first_n, first_n + count):
                value = (phase + n * math.pi) / omega
                if 1e-12 < value < horizon - 1e-12:
                    roots.append(value)
        elif q > tolerance:
            delta = math.sqrt(q)
            positive_mode = 0.5 * (self.u + self.v / delta)
            negative_mode = 0.5 * (self.u - self.v / delta)
            numerator = -(self.mu - delta) * negative_mode
            denominator = (self.mu + delta) * positive_mode
            if denominator != 0 and numerator / denominator > 0:
                value = math.log(numerator / denominator) / (2.0 * delta)
                if 1e-12 < value < horizon - 1e-12:
                    roots.append(value)
        elif self.mu * self.v != 0:
            value = -(self.mu * self.u + self.v) / (self.mu * self.v)
            if 1e-12 < value < horizon - 1e-12:
                roots.append(value)
        return sorted(set(roots))


def _first_order_cycle_trajectory(
    state: Sequence[float], rates: Sequence[float]
) -> Optional[_FirstOrderCycleTrajectory]:
    if len(state) != 3 or len(rates) != 3:
        return None
    values = tuple(float(value) for value in state)
    cycle_rates = tuple(float(rate) for rate in rates)
    if not all(math.isfinite(value) and value >= 0 for value in values) or not all(
        math.isfinite(rate) and rate > 0 for rate in cycle_rates
    ):
        return None
    total = math.fsum(values)
    inverse_rate_sum = math.fsum(1.0 / rate for rate in cycle_rates)
    if not math.isfinite(total) or not math.isfinite(inverse_rate_sum):
        return None
    flux = total / inverse_rate_sum
    equilibrium = tuple(flux / rate for rate in cycle_rates)
    m00 = -(cycle_rates[0] + cycle_rates[2])
    m01 = -cycle_rates[2]
    m10 = cycle_rates[0]
    m11 = -cycle_rates[1]
    mu = 0.5 * (m00 + m11)
    a11, a12, a21, a22 = m00 - mu, m01, m10, m11 - mu
    discriminant = a11 * a11 + a12 * a21
    u = values[0] - equilibrium[0]
    w = values[1] - equilibrium[1]
    v = a11 * u + a12 * w
    z = a21 * u + a22 * w
    components = (*equilibrium, total, mu, discriminant, u, w, v, z)
    if not all(math.isfinite(value) for value in components):
        return None
    return _FirstOrderCycleTrajectory(
        total,
        cycle_rates,
        equilibrium,
        mu,
        discriminant,
        u,
        w,
        v,
        z,
        a11,
        a12,
        a21,
        a22,
    )


def _first_order_transfer_state_at(
    source: float, sink: float, rate: float, elapsed: float
) -> Optional[Tuple[float, float]]:
    if (
        not all(math.isfinite(value) for value in (source, sink, rate, elapsed))
        or source < 0
        or sink < 0
        or rate <= 0
        or elapsed < 0
    ):
        return None
    try:
        remaining = math.exp(-rate * elapsed)
    except OverflowError:
        return None
    next_source = source * remaining
    next_sink = sink + source * (1.0 - remaining)
    if not all(
        math.isfinite(value) and value >= 0 for value in (next_source, next_sink)
    ):
        return None
    return next_source, next_sink


def _first_order_chain_state_at(
    source: float,
    intermediate: float,
    first_rate: float,
    second_rate: float,
    elapsed: float,
) -> Optional[Tuple[float, float]]:
    """Return source and intermediate states in a two-step first-order chain."""
    if (
        not all(
            math.isfinite(value)
            for value in (source, intermediate, first_rate, second_rate, elapsed)
        )
        or source < 0
        or intermediate < 0
        or first_rate <= 0
        or second_rate <= 0
        or elapsed < 0
    ):
        return None
    try:
        first_decay = math.exp(-first_rate * elapsed)
        second_decay = math.exp(-second_rate * elapsed)
    except OverflowError:
        return None
    next_source = source * first_decay
    rate_scale = max(first_rate, second_rate, 1e-300)
    if abs(first_rate - second_rate) <= 1e-14 * rate_scale:
        next_intermediate = second_decay * (
            intermediate + first_rate * source * elapsed
        )
    else:
        next_intermediate = second_decay * intermediate + (
            first_rate
            * source
            * (first_decay - second_decay)
            / (second_rate - first_rate)
        )
    if not all(
        math.isfinite(value) and value >= 0
        for value in (next_source, next_intermediate)
    ):
        return None
    return next_source, next_intermediate


def _first_order_cycle_next_trigger_crossing(
    state: Sequence[float],
    rates: Sequence[float],
    threshold: float,
    operator: str,
    horizon: float,
) -> Optional[Tuple[float, bool]]:
    trajectory = _first_order_cycle_trajectory(state, rates)
    if trajectory is None:
        return None
    extrema = trajectory.extrema_times(horizon)
    if extrema is None:
        return None
    partitions = [0.0, *extrema, horizon]

    for left, right in zip(partitions, partitions[1:]):
        if right <= 1e-12:
            continue
        left_state = trajectory.state_at(left)
        right_state = trajectory.state_at(right)
        if left_state is None or right_state is None:
            return None
        left_delta = left_state[0] - threshold
        right_delta = right_state[0] - threshold
        same_sign = (left_delta > 0 and right_delta > 0) or (
            left_delta < 0 and right_delta < 0
        )
        zero_tolerance = 1e-13 * max(
            1e-300,
            abs(threshold),
            abs(left_state[0]),
            abs(right_state[0]),
        )
        if same_sign or (abs(left_delta) <= zero_tolerance and left <= 1e-12):
            continue
        if abs(left_delta) <= zero_tolerance:
            root = left
        elif abs(right_delta) <= zero_tolerance:
            root = right
        else:
            low, high = left, right
            low_value = left_delta
            for _ in range(80):
                middle = 0.5 * (low + high)
                middle_state = trajectory.state_at(middle)
                if middle_state is None:
                    return None
                middle_value = middle_state[0] - threshold
                if (middle_value < 0) == (low_value < 0):
                    low, low_value = middle, middle_value
                else:
                    high = middle
            root = 0.5 * (low + high)
        if root <= 1e-12 or root > horizon + 1e-12:
            continue
        root_state = trajectory.state_at(root)
        if root_state is None:
            return None
        derivative = trajectory.first_derivative(root)
        derivative_scale = max(
            1e-300,
            trajectory.rates[0] * root_state[0],
            trajectory.rates[2] * root_state[2],
        )
        if derivative is None:
            return None
        if abs(derivative) <= 1e-14 * derivative_scale:
            if operator in {"leq", "geq"}:
                return None
            continue
        enters_true = (operator in {"lt", "leq"} and derivative < 0) or (
            operator in {"gt", "geq"} and derivative > 0
        )
        return min(root, horizon), enters_true
    return math.inf, False


from .types import standardize_name


@dataclass
class EventTranslationContext:
    """Callbacks and simulation defaults needed for event translation."""

    resolve_species_pattern: Callable[[str], Optional[str]]
    resolve_param: Callable[[str], Optional[float]]
    is_param: Callable[[str], bool]
    method: str = "ode"
    # True when some of the model's events were lowered to scheduled actions.
    # A native event that fires at a fixed time could then coincide with a
    # scheduled phase boundary, whose relative order the two mechanisms do
    # not share.
    scheduled_events_present: bool = False
    # The fixed times of those scheduled actions. A native fixed-time event
    # whose own execution instant is provably different from every one of
    # them has a defined order and need not be refused.
    scheduled_execution_times: Tuple[float, ...] = ()
    # The seed the caller asked for.  A generated schedule must carry it into
    # every generated ``simulate`` phase, otherwise the seed the caller asked
    # for is silently dropped and the run is no longer reproducible.
    seed: Optional[str] = None
    base_t_end: float = 10
    base_steps: int = 100
    # False when the caller did not specify a simulation horizon (e.g.
    # ``from_sbml(path)`` without ``t_end``), so horizon-truncating passes
    # like ``_pure_time_trigger_crossings`` do not silently bake ``t_end=10``.
    horizon_specified: bool = True
    # Only immutable SBML identifiers may be folded into scheduled actions.
    # Default keeps the older direct-call contract source-compatible.
    is_compile_time_constant: Callable[[str], bool] = lambda _identifier: True
    # True when the source model carries an algebraic rule that the Atomizer
    # did not apply.  The source dynamics are then unknown, so a
    # state-dependent event can neither be scheduled nor certified inactive.
    unapplied_algebraic_rule: bool = False
    # Optional values for immutable species and other non-parameter symbols.
    resolve_constant: Callable[[str], Optional[float]] = lambda _identifier: None
    # Inline pure SBML function definitions before folding fixed-time events.
    expand_functions: Callable[[str], str] = lambda expression: expression
    is_compartment: Callable[[str], bool] = lambda _identifier: False
    # Resolve a static compartment id to its constant volume literal.  A
    # compartment whose size can change during the run returns None, so the
    # native static-denominator guard refuses instead of freezing that size.
    resolve_static_compartment_volume: Callable[[str], Optional[float]] = (
        lambda _identifier: None
    )
    # Initial values can determine a trigger's t=0 rising edge even when the
    # referenced symbol changes later. This callback is used only for that
    # edge and immediate assignment values, never for later schedule times.
    resolve_initial_value: Callable[[str], Optional[float]] = lambda _identifier: None
    # Return the SBML rate-rule expression for a state whose derivative may
    # depend on parameters updated by an already-proven periodic event group.
    resolve_rate_rule_expression_for_event: Callable[
        [str, SBMLEvent], Optional[str]
    ] = lambda _identifier, _event: None
    # Return (initial value, constant derivative) only for independently
    # affine states. Used to solve simple one-variable threshold crossings.
    resolve_affine_rate: Callable[[str], Optional[Tuple[float, float]]] = (
        lambda _identifier: None
    )
    # Event-local affine proof may ignore that event's own future assignment
    # while rejecting every other controller of the state.
    resolve_affine_rate_for_event: Callable[
        [str, SBMLEvent], Optional[Tuple[float, float]]
    ] = _no_event_affine_rate
    # Priority evaluation may inspect pre-execution trajectories when only
    # simultaneous, same-trigger assignments would otherwise make them
    # ambiguous.
    resolve_affine_priority_rate: Callable[
        [str, SBMLEvent], Optional[Tuple[float, float]]
    ] = _no_event_affine_rate
    # Return (initial value, exponent) for independently exponential states
    # whose exact trajectory is initial * exp(exponent * time).
    resolve_exponential_rate: Callable[[str], Optional[Tuple[float, float]]] = (
        lambda _identifier: None
    )
    resolve_exponential_rate_for_event: Callable[
        [str, SBMLEvent], Optional[Tuple[float, float]]
    ] = _no_event_exponential_rate
    # Return (initial value, squared-state slope) for exact trajectories
    # satisfying state(t)^2 = initial^2 + slope * time.
    resolve_square_linear_rate_for_event: Callable[
        [str, SBMLEvent], Optional[Tuple[float, float]]
    ] = _no_event_square_linear_rate
    # Return the old and assigned volumes when a concentration state has one
    # statically resolved event-driven compartment change.
    resolve_species_volume_change_for_event: Callable[
        [str, SBMLEvent], Optional[Tuple[float, float]]
    ] = _no_event_species_volume_change
    # Compartment assignment rules may alias a mutable parameter that an event
    # updates. Those volume targets must receive matching executable actions.
    resolve_event_volume_assignment_targets: Callable[
        [str, SBMLEvent], Sequence[str]
    ] = _no_event_volume_assignment_targets
    # A compartment whose size is driven by a rate rule carries that size in
    # a BNGL state species. Return the pattern of that state so an event
    # assignment to the compartment updates the size it governs.
    resolve_compartment_state_pattern: Callable[[str], Optional[str]] = (
        _no_compartment_state_pattern
    )
    # Return the compartment volume in effect immediately before the event
    # fires. An SBML assignment to a species whose symbol denotes a
    # concentration sets the species' amount, so the assigned concentration
    # has to be scaled by that volume.
    resolve_species_concentration_volume: Callable[
        [str, SBMLEvent, float], Optional[float]
    ] = _no_species_concentration_volume
    # Return (initial, quadratic, linear, constant) for a proven scalar ODE
    # dx/dt = quadratic*x^2 + linear*x + constant.
    resolve_quadratic_rate_for_event: Callable[
        [str, SBMLEvent], Optional[Tuple[float, float, float, float]]
    ] = _no_event_quadratic_rate
    # Resolve model states at a proven quadratic trigger crossing for
    # trigger-time event assignment snapshots.
    resolve_quadratic_state_values_for_event: Callable[
        [str, float, SBMLEvent], Optional[Mapping[str, float]]
    ] = _no_event_quadratic_state_values
    # Re-resolve an exact quadratic trajectory from a post-event state snapshot.
    resolve_quadratic_rate_from_state: Callable[
        [str, SBMLEvent, Mapping[str, float]],
        Optional[Tuple[float, float, float, float]],
    ] = _no_event_quadratic_rate_from_state
    resolve_quadratic_state_values_from_state: Callable[
        [str, float, SBMLEvent, Mapping[str, float]], Optional[Mapping[str, float]]
    ] = _no_event_quadratic_state_values_from_state
    # Resolve a reaction identifier as its kinetic-law rate when that rate is
    # exactly foldable before the event executes.
    resolve_reaction_rate_for_event: Callable[[str, SBMLEvent], Optional[float]] = (
        _no_event_reaction_rate
    )
    # Resolve a reaction rate from the state immediately before a group of
    # simultaneous, same-trigger events. This is stricter than general event
    # rate folding and is used only to order that group's priorities.
    resolve_priority_reaction_rate_for_event: Callable[
        [str, SBMLEvent, Optional[Mapping[str, float]]], Optional[float]
    ] = _no_priority_event_reaction_rate
    resolve_priority_assignment_value: Callable[
        [str, float, SBMLEvent, Mapping[str, float]], Optional[float]
    ] = _no_priority_assignment_value
    # Resolve assignment-rule values from event-local state trajectories when
    # folding delayed event assignments. This uses stricter, non-simultaneous
    # controller checks than priority evaluation.
    resolve_assignment_rule_value_for_event: Callable[
        [str, float, SBMLEvent, Mapping[str, float]], Optional[float]
    ] = _no_priority_assignment_value
    # Initial value for a parameter that has no rule controller. Priority
    # evaluation may use it before the current simultaneous event group runs.
    resolve_priority_initial_parameter_value: Callable[[str], Optional[float]] = (
        lambda _identifier: None
    )
    # Allow periodic reset lowering to inspect a constant rate-rule state even
    # when the event itself assigns that state.
    resolve_rate_reset: Callable[[str], Optional[Tuple[float, float]]] = (
        lambda _identifier: None
    )
    # Resolve the BNGL state species that carries a rate-ruled parameter.
    # A rate rule determines the parameter's rate of change for the whole
    # simulation (SBML Level 3 Version 2 Core, Sec. 4.9.4 "RateRule"), so
    # the parameter's *value* is a derived quantity, and an event assignment
    # to it sets that value (Sec. 4.12.5 "EventAssignment") and the rule
    # continues from it.
    resolve_rate_rule_state_pattern: Callable[[str], Optional[str]] = (
        lambda _identifier: None
    )
    # True only when the model has no reactions, rules, or initial assignments;
    # event-local mutable symbols then remain at their initial values unless
    # an event fires.
    static_event_state: bool = False
    # Event-system callbacks stay at the end to preserve positional
    # initializer compatibility.
    resolve_first_order_cycle_event_system: Callable[
        [], Optional[Tuple[Tuple[str, str, str], Tuple[float, float, float]]]
    ] = _no_first_order_cycle_event_system
    # Return source species, sink species, and a positive concentration-rate
    # constant for one isolated first-order transfer event system.
    resolve_first_order_transfer_event_system: Callable[
        [], Optional[Tuple[str, str, float]]
    ] = _no_first_order_transfer_event_system
    # Return source, intermediate, product and both first-order rate constants
    # for an isolated irreversible two-step chain.
    resolve_first_order_chain_event_system: Callable[
        [], Optional[Tuple[str, str, str, float, float]]
    ] = _no_first_order_chain_event_system
    # Native ``bng3_events`` lowering.  Maps an SBML state symbol (a species
    # or a rate-rule parameter) to the BNGL observable that carries its
    # state, the factor that converts the SBML value into that observable's
    # units, and the compartment the state lives in.
    resolve_native_state: Callable[[str], Optional["NativeStateTarget"]] = (
        lambda _identifier: None
    )
    # Return the BNGL parameter name for an event-mutable global SBML
    # parameter, when its event assignment can be represented natively.
    resolve_native_parameter: Callable[[str], Optional[str]] = lambda _identifier: None
    # Return the zero-argument BNGL function name for an SBML assignment rule
    # symbol that is emitted in ``begin functions`` and can be referenced by a
    # native event expression (for example an event-only discrete trigger).
    resolve_native_assignment_function: Callable[[str], Optional[str]] = (
        lambda _identifier: None
    )
    # Return the explicit SBML <rateRule> math expression for an identifier, or
    # None when the identifier has no explicit SBML rateRule (distinct from
    # resolve_rate_rule_expression_for_event, which also synthesizes net
    # reaction derivatives for standard species).
    resolve_explicit_rate_rule_expression: Callable[[str], Optional[str]] = (
        lambda _identifier: None
    )
    # True when the model contains discrete reactions alongside rules/events.
    has_reactions: bool = False
    # True when a discrete reaction depends on an explicit continuous rateRule
    # variable (making Gillespie propensities continuously time-varying).
    has_reaction_reading_rate_rule: bool = False
    # Return additional scheduled sets when a compartment volume changes by
    # event assignment. Used to rescale concentration-valued species amounts so
    # that concentrations remain continuous across a discrete volume change,
    # except for species explicitly assigned in the same event.
    resolve_compartment_volume_rescales: Callable[
        [str, SBMLEvent, float, float, set[str]], Sequence[Tuple[str, str, float]]
    ] = lambda _compartment, _event, _time, _new_volume, _assigned: ()
    # Mapping from (event.id, event.trigger, event.delay) to synthetic
    # (arm_var, (snap_var_0, ...)) rate-0 state variables used to separate
    # trigger-time concentration evaluation from execution-time compartment
    # volume scaling on delayed useValuesFromTriggerTime="true" events.
    delayed_volume_snapshots: Mapping[
        Tuple[str, str, str], Tuple[str, Tuple[str, ...]]
    ] = field(default_factory=dict)
    or_trigger_vars: Mapping[Tuple[str, str], Tuple[str, Tuple[str, ...]]] = field(
        default_factory=dict
    )
    resolve_assignment_rule_expression: Callable[[str], Optional[str]] = (
        lambda _identifier: None
    )
    is_algebraic_state: Callable[[str], bool] = lambda _identifier: False

    @property
    def resolveSpeciesPattern(self):
        return self.resolve_species_pattern

    @resolveSpeciesPattern.setter
    def resolveSpeciesPattern(self, value):
        self.resolve_species_pattern = value

    @property
    def resolveParam(self):
        return self.resolve_param

    @resolveParam.setter
    def resolveParam(self, value):
        self.resolve_param = value

    @property
    def isParam(self):
        return self.is_param

    @isParam.setter
    def isParam(self, value):
        self.is_param = value

    @property
    def isCompileTimeConstant(self):
        return self.is_compile_time_constant

    @isCompileTimeConstant.setter
    def isCompileTimeConstant(self, value):
        self.is_compile_time_constant = value

    @property
    def baseTEnd(self):
        return self.base_t_end

    @baseTEnd.setter
    def baseTEnd(self, value):
        self.base_t_end = value

    @property
    def baseSteps(self):
        return self.base_steps

    @baseSteps.setter
    def baseSteps(self, value):
        self.base_steps = value


@dataclass
class EventSet:
    kind: str
    target: str
    value: float
    variable: str


@dataclass(frozen=True)
class NativeStateTarget:
    """BNGL state that an SBML event trigger or assignment refers to.

    ``observable`` is the BNGL observable that carries the state's amount,
    ``amount_factor`` converts an SBML value of that state into the same
    amount units, ``compartment`` names the compartment the state lives in,
    and ``volume_observable`` names the dynamic compartment-size observable
    (``<C>_amt``) when a concentration-valued species lives in a dynamic
    compartment whose size is tracked as a state species.
    """

    observable: str
    amount_factor: float
    compartment: str
    volume_observable: Optional[str] = None


@dataclass(frozen=True)
class NativeEventEntry:
    """One SBML event lowered to the native event runtime."""

    identifier: str
    trigger: str
    initial_value: bool
    persistent: bool
    use_values_from_trigger_time: bool
    delay: Optional[str]
    priority: Optional[str]
    assignments: Tuple[Tuple[str, str], ...]


@dataclass(frozen=True)
class NativeEventLowering:
    """The native event lowering of a model: a block, or the reason there is none."""

    block: Optional[str]
    reason: Optional[str] = None


@dataclass
class EventTranslationResult:
    actions_block: Optional[str]
    converted: int
    untranslated: List[Tuple[SBMLEvent, str]]
    horizon_limited: int = 0
    scheduled_times: Tuple[float, ...] = ()

    @property
    def actionsBlock(self):
        return self.actions_block

    @actionsBlock.setter
    def actionsBlock(self, value):
        self.actions_block = value


EventActionsResult = EventTranslationResult


# A single definition of what an identifier token is, shared by the tokenizer
# and the parser that consumes its output.  The class is the writer's whole-id
# run (``_SBML_ID_RUN``) rather than a narrower ``[A-Za-z_][A-Za-z0-9_]*``:
# ``standardize_name`` runs on a raw SBML id only at emission, so a species,
# parameter or function id such as ``A-B`` reaches expression analysis in its
# source spelling, and a class that stops at ``-`` reads it as the difference
# ``A - B``.  The two spellings never collide because the MathML reader
# serialises a real ``<minus>`` with surrounding spaces (``A - B``) while a
# ``<ci>`` body comes back verbatim, so a maximal run that contains ``-`` is a
# declared id and never an operator.  A run that names nothing resolves to
# nothing and the expression refuses.
_SBML_ID_TOKEN = re.compile(r"[A-Za-z_][A-Za-z0-9_-]*")

_TOKEN = re.compile(
    r"\s*("
    r"[A-Za-z_][A-Za-z0-9_-]*|"
    r"(?:\d+(?:\.\d*)?|\.\d+)(?:[eE][+-]?\d+)?|"
    r"[(),+\-*/^])"
)


def _tokenize(expression: str) -> Optional[List[str]]:
    token_pattern = _TOKEN
    tokens: List[str] = []
    position = 0
    while position < len(expression):
        match = token_pattern.match(expression, position)
        if match is None:
            if expression[position:].strip():
                return None
            break
        tokens.append(match.group(1))
        position = match.end()
    return tokens


def _expression_id_runs(expression: str) -> Set[str]:
    """Return the maximal id runs of ``expression`` as whole-id spellings.

    ``standardize_name`` runs on a raw SBML id only at emission, so a species,
    parameter or compartment id such as ``A-B`` reaches event analysis in its
    source spelling and is invisible to the ``[A-Za-z_][A-Za-z0-9_]*`` tokens a
    plain identifier scan (``re.findall``) produces.  Scanning maximal id runs
    keeps such an id whole, so a membership test sees the declared symbol
    rather than two fragments of it that happen to look like other symbols;
    the MathML reader serializes a real difference with surrounding spaces
    (``A - B``), which stays two runs.  The pattern is the writer's single
    definition, imported lazily because the writer imports this module.
    """

    from .writer import _id_runs

    return _id_runs(expression)


def _preserves_hyphenated_ids(source: str, rewritten: str) -> bool:
    """False when a Python AST round trip re-read a hyphenated id as arithmetic.

    ``ast.parse`` reads ``A-B`` as the subtraction ``A - B`` and ``ast.unparse``
    spells it back with spaces, so an expression that names a raw SBML id
    silently changes meaning on its way through the module's AST rewriters.
    Only a run carrying ``-`` can be lost that way -- every other id survives
    verbatim -- so comparing those runs is enough to catch the
    reinterpretation, and refusing leaves the expression unevaluated instead
    of folding a difference nobody wrote.
    """

    before = {run for run in _expression_id_runs(source) if "-" in run}
    return before <= _expression_id_runs(rewritten)


class _NumericParser:
    def __init__(
        self, tokens: Sequence[str], resolve: Callable[[str], Optional[float]]
    ) -> None:
        self.tokens = list(tokens)
        self.resolve = resolve
        self.position = 0

    def peek(self) -> Optional[str]:
        if self.position >= len(self.tokens):
            return None
        return self.tokens[self.position]

    def take(self) -> Optional[str]:
        token = self.peek()
        if token is not None:
            self.position += 1
        return token

    def parse(self) -> Optional[float]:
        value = self.parse_expression()
        if value is None or self.position != len(self.tokens):
            return None
        return value if self._finite(value) else None

    @staticmethod
    def _finite(value: object) -> bool:
        return isinstance(value, (int, float)) and math.isfinite(value)

    def parse_expression(self) -> Optional[float]:
        left = self.parse_term()
        if left is None:
            return None
        while self.peek() in {"+", "-"}:
            operator = self.take()
            right = self.parse_term()
            if right is None:
                return None
            left = left + right if operator == "+" else left - right
        return left

    def parse_term(self) -> Optional[float]:
        left = self.parse_factor()
        if left is None:
            return None
        while self.peek() in {"*", "/"}:
            operator = self.take()
            right = self.parse_factor()
            if right is None or (operator == "/" and right == 0):
                return None
            left = left * right if operator == "*" else left / right
        return left

    def parse_factor(self) -> Optional[float]:
        base = self.parse_unary()
        if base is None:
            return None
        if self.peek() == "^":
            self.take()
            exponent = self.parse_factor()
            if exponent is None:
                return None
            try:
                base = base**exponent
            except (OverflowError, ValueError):
                return None
        return base if self._finite(base) else None

    def parse_unary(self) -> Optional[float]:
        if self.peek() == "+":
            self.take()
            return self.parse_unary()
        if self.peek() == "-":
            self.take()
            value = self.parse_unary()
            return -value if value is not None else None
        return self.parse_primary()

    def parse_primary(self) -> Optional[float]:
        token = self.peek()
        if token is None:
            return None
        if token == "(":
            self.take()
            value = self.parse_expression()
            if value is None or self.take() != ")":
                return None
            return value
        if re.fullmatch(r"(?:\d+(?:\.\d*)?|\.\d+)(?:[eE][+-]?\d+)?", token):
            self.take()
            value = float(token)
            return value if math.isfinite(value) else None
        if _SBML_ID_TOKEN.fullmatch(token):
            if (
                self.position + 1 < len(self.tokens)
                and self.tokens[self.position + 1] == "("
            ):
                function_name = token.lower()
                self.take()
                self.take()  # opening parenthesis
                arguments: List[Optional[float]] = []
                if self.peek() != ")":
                    while True:
                        argument = self.parse_expression()
                        arguments.append(argument)
                        if self.peek() != ",":
                            break
                        self.take()
                if self.take() != ")":
                    return None
                unary = {
                    "abs": abs,
                    "sqrt": math.sqrt,
                    "exp": math.exp,
                    "ln": math.log,
                    "log10": math.log10,
                    "sin": math.sin,
                    "cos": math.cos,
                    "tan": math.tan,
                    "asin": math.asin,
                    "acos": math.acos,
                    "atan": math.atan,
                    "asinh": math.asinh,
                    "acosh": math.acosh,
                    "atanh": math.atanh,
                    "arcsinh": math.asinh,
                    "arccosh": math.acosh,
                    "arctanh": math.atanh,
                    "sinh": math.sinh,
                    "cosh": math.cosh,
                    "tanh": math.tanh,
                    "floor": math.floor,
                    "ceil": math.ceil,
                }
                try:
                    comparisons = {
                        "lt": lambda a, b: a < b,
                        "leq": lambda a, b: a <= b,
                        "gt": lambda a, b: a > b,
                        "geq": lambda a, b: a >= b,
                        "eq": lambda a, b: a == b,
                        "neq": lambda a, b: a != b,
                    }
                    # ``token`` is already lower-cased, so the spelled-out
                    # names reach here exactly as the alias table spells them.
                    order = _COMPARISON_ALIASES.get(function_name)
                    if (
                        order is not None
                        and len(arguments) >= 2
                        and all(value is not None for value in arguments)
                    ):
                        return float(
                            all(
                                comparisons[order](left, right)
                                for left, right in zip(arguments, arguments[1:])
                            )
                        )
                    if (
                        function_name == "eq"
                        and len(arguments) >= 2
                        and all(value is not None for value in arguments)
                    ):
                        return float(
                            all(value == arguments[0] for value in arguments[1:])
                        )
                    if (
                        function_name == "neq"
                        and len(arguments) == 2
                        and all(value is not None for value in arguments)
                    ):
                        return float(comparisons[function_name](*arguments))
                    if function_name == "if" and len(arguments) == 3:
                        condition = arguments[0]
                        if condition is None:
                            return None
                        return arguments[1] if condition != 0 else arguments[2]
                    if function_name == "piecewise" and arguments:
                        pair_limit = len(arguments) - (1 if len(arguments) % 2 else 0)
                        for index in range(0, pair_limit, 2):
                            condition = arguments[index + 1]
                            if condition is None:
                                return None
                            if condition != 0:
                                return arguments[index]
                        return arguments[-1] if len(arguments) % 2 else None
                    if function_name == "piecewise_undefined":
                        return None
                    if function_name == "and" and arguments:
                        if any(value == 0 for value in arguments):
                            return 0.0
                        if all(value is not None for value in arguments):
                            return 1.0
                        return None
                    if function_name == "or" and arguments:
                        if any(value is not None and value != 0 for value in arguments):
                            return 1.0
                        if all(value is not None for value in arguments):
                            return 0.0
                        return None
                    if function_name == "xor" and arguments:
                        if all(value is not None for value in arguments):
                            return float(
                                sum(1 for value in arguments if value != 0) % 2
                            )
                        return None
                    if (
                        function_name == "not"
                        and len(arguments) == 1
                        and arguments[0] is not None
                    ):
                        return float(arguments[0] == 0)
                    if any(argument is None for argument in arguments):
                        return None
                    arguments = [float(argument) for argument in arguments]
                    if function_name == "plus":
                        value = sum(arguments)
                    elif function_name == "times":
                        value = math.prod(arguments)
                    elif function_name == "minus" and len(arguments) == 1:
                        value = -arguments[0]
                    elif function_name == "minus" and len(arguments) >= 2:
                        value = arguments[0] - sum(arguments[1:])
                    elif function_name == "divide" and len(arguments) == 2:
                        value = arguments[0] / arguments[1]
                    elif function_name == "arcsec" and len(arguments) == 1:
                        value = math.acos(1 / arguments[0])
                    elif function_name == "arccsc" and len(arguments) == 1:
                        value = math.asin(1 / arguments[0])
                    elif function_name == "arccot" and len(arguments) == 1:
                        # MathML's ``arccot`` is the reciprocal of ``atan``:
                        # ``arccot(x) = atan(1/x)``.  That is the convention
                        # the shared built-in table lowers the call to, so the
                        # folded value has to agree with the emitted model
                        # (and with the official reference, which uses it
                        # too).  ``atan2(1, x)`` would put the result in
                        # ``(0, pi)`` and differ by ``pi`` for a negative
                        # argument.
                        value = math.atan(1.0 / arguments[0])
                    elif function_name == "arcsech" and len(arguments) == 1:
                        value = math.acosh(1 / arguments[0])
                    elif function_name == "arccsch" and len(arguments) == 1:
                        value = math.asinh(1 / arguments[0])
                    elif function_name == "arccoth" and len(arguments) == 1:
                        value = math.atanh(1 / arguments[0])
                    elif function_name in unary and len(arguments) == 1:
                        value = unary[function_name](arguments[0])
                    elif function_name == "log" and len(arguments) == 1:
                        value = math.log10(arguments[0])
                    elif function_name == "log" and len(arguments) == 2:
                        value = math.log(arguments[1], arguments[0])
                    elif function_name in {"pow", "power"} and len(arguments) == 2:
                        value = arguments[0] ** arguments[1]
                    elif function_name == "root" and len(arguments) == 2:
                        from .math_builtins import evaluate_real_root

                        value = evaluate_real_root(arguments[0], arguments[1])
                    elif function_name == "sec" and len(arguments) == 1:
                        value = 1 / math.cos(arguments[0])
                    elif function_name == "csc" and len(arguments) == 1:
                        value = 1 / math.sin(arguments[0])
                    elif function_name == "cot" and len(arguments) == 1:
                        value = 1 / math.tan(arguments[0])
                    elif function_name == "sech" and len(arguments) == 1:
                        value = 1 / math.cosh(arguments[0])
                    elif function_name == "csch" and len(arguments) == 1:
                        value = 1 / math.sinh(arguments[0])
                    elif function_name == "coth" and len(arguments) == 1:
                        value = math.cosh(arguments[0]) / math.sinh(arguments[0])
                    elif function_name == "min" and arguments:
                        value = min(arguments)
                    elif function_name == "max" and arguments:
                        value = max(arguments)
                    else:
                        return None
                except (ArithmeticError, OverflowError, TypeError, ValueError):
                    return None
                return value if self._finite(value) else None
            self.take()
            value = self.resolve(token)
            return value if value is not None and self._finite(value) else None
        return None


def fold_numeric(
    expression: str, resolve: Callable[[str], Optional[float]]
) -> Optional[float]:
    """Evaluate a small constant arithmetic language without ``eval``."""

    if not expression or not expression.strip():
        return None
    tokens = _tokenize(expression)
    if not tokens:
        return None
    return _NumericParser(tokens, resolve).parse()


def _strip_outer_parens(value: str) -> str:
    result = value.strip()
    while result.startswith("(") and result.endswith(")"):
        depth = 0
        balanced = True
        for index, character in enumerate(result):
            if character == "(":
                depth += 1
            elif character == ")":
                depth -= 1
                if depth == 0 and index != len(result) - 1:
                    balanced = False
                    break
        if not balanced or depth != 0:
            break
        result = result[1:-1].strip()
    return result


def _drop_unmatched_trailing_paren(value: str) -> str:
    result = value.strip()
    while result.endswith(")") and result.count(")") > result.count("("):
        result = result[:-1].rstrip()
    return result


def _balanced_inner(value: str) -> str:
    depth = 0
    for index, character in enumerate(value):
        if character == "(":
            depth += 1
        elif character == ")":
            if depth == 0:
                return value[:index].strip()
            depth -= 1
    return value.strip()


def _is_strict_time_trigger(trigger: str) -> bool:
    """Whether a fixed-time trigger is strict (``time > T`` or ``time < T``).

    A strict comparison is false at the threshold itself and only becomes
    true immediately afterwards.  A scheduled action placed exactly at ``T``
    would therefore fire one instant too early relative to an independent
    continuous-time simulator, which observes the left limit at ``T``.
    """

    value = str(trigger or "").strip()
    comparison = _match_comparison_call(value)
    if comparison is not None:
        operator, arguments_text = comparison
        parts = _split_arguments(arguments_text)
        if parts is not None and len(parts) == 2:
            left, right = parts[0].strip().lower(), parts[1].strip().lower()
            if operator in {"gt", "lt"}:
                return (operator == "gt" and left == "time") or (
                    operator == "lt" and right == "time"
                )
            return False
    lowered = value.lower()
    if re.match(r"^\(?\s*time\s*>\s*(?!=)", lowered):
        return True
    if re.search(r"(?<![<>=])<\s*time\s*\)?\s*$", lowered):
        return True
    return False


def parse_time_threshold(trigger: str) -> Optional[str]:
    """Return the threshold from a trigger that crosses a time boundary."""

    if not trigger:
        return None
    value = trigger.strip()
    comparison = _match_comparison_call(value)
    if comparison is not None:
        operator, arguments_text = comparison
        arguments = _split_arguments(arguments_text)
        if arguments is not None and len(arguments) == 2:
            left, right = arguments
            if operator in {"gt", "geq"} and left.strip().lower() == "time":
                return _strip_outer_parens(right)
            if operator in {"lt", "leq"} and right.strip().lower() == "time":
                return _strip_outer_parens(left)
    match = re.match(r"^eq\s*\(\s*time\s*,\s*(.+)\)\s*$", value, re.IGNORECASE)
    if match:
        return _strip_outer_parens(_balanced_inner(match.group(1)))
    match = re.match(
        r"^\(?\s*time\s*(?:>=|>)\s*(.+?)\s*\)?$",
        value,
        re.IGNORECASE,
    )
    if match:
        return _strip_outer_parens(_drop_unmatched_trailing_paren(match.group(1)))
    match = re.match(
        r"^\(?\s*time\s*==\s*(.+?)\s*\)?$",
        value,
        re.IGNORECASE,
    )
    if match:
        return _strip_outer_parens(_drop_unmatched_trailing_paren(match.group(1)))
    match = re.match(
        r"^\(?\s*(.+?)\s*(?:<=|<)\s*time\s*\)?$",
        value,
        re.IGNORECASE,
    )
    if match:
        return _strip_outer_parens(_drop_unmatched_trailing_paren(match.group(1)))
    return None


def _split_call_arguments(expression: str) -> Optional[List[str]]:
    """Split a function call's arguments without splitting nested calls."""

    value = expression.strip()
    opening = value.find("(")
    if opening <= 0 or not value.endswith(")"):
        return None
    if value[:opening].strip().lower() != "and":
        return None
    body = value[opening + 1 : -1]
    arguments: List[str] = []
    depth = 0
    start = 0
    for index, character in enumerate(body):
        if character == "(":
            depth += 1
        elif character == ")":
            depth -= 1
            if depth < 0:
                return None
        elif character == "," and depth == 0:
            arguments.append(body[start:index].strip())
            start = index + 1
    if depth != 0:
        return None
    arguments.append(body[start:].strip())
    return arguments if len(arguments) >= 2 and all(arguments) else None


def _parse_time_window(trigger: str) -> Optional[Tuple[List[str], List[str]]]:
    """Parse a conjunction of monotone time bounds as lower/upper thresholds.

    Only direct comparisons against ``time`` are accepted. Mixed state
    predicates, disjunctions, scaled time, and equality remain outside this
    fixed schedule lowering.
    """

    terms = _split_call_arguments(trigger)
    if terms is None:
        return None
    lower: List[str] = []
    upper: List[str] = []
    for term in terms:
        comparison = _match_comparison_call(term)
        if comparison is None:
            return None
        operator, arguments_text = comparison
        parts = _split_arguments(arguments_text)
        if parts is None or len(parts) != 2:
            return None
        left, right = (_strip_outer_parens(part) for part in parts)
        if left.lower() == "time" and "time" not in right.lower():
            (lower if operator in {"geq", "gt"} else upper).append(right)
        elif right.lower() == "time" and "time" not in left.lower():
            (lower if operator in {"leq", "lt"} else upper).append(left)
        else:
            return None
    return (lower, upper) if lower else None


def _parse_gated_time_window(
    trigger: str, fold_static: Callable[[str], Optional[float]]
) -> Optional[Tuple[List[str], List[str], bool]]:
    """Parse a time window conjoined with immutable, foldable predicates."""

    terms = _split_call_arguments(trigger)
    if terms is None:
        return None
    lower: List[str] = []
    upper: List[str] = []
    for term in terms:
        comparison = _match_comparison_call(term) or _match_equality_call(term)
        if comparison is None:
            value = fold_static(term)
            if value is None:
                return None
            if value == 0:
                return ([], [], False)
            continue
        operator, arguments_text = comparison
        parts = _split_arguments(arguments_text)
        if parts is None or len(parts) != 2:
            return None
        left, right = (_strip_outer_parens(part) for part in parts)
        if (
            operator in {"gt", "geq", "lt", "leq"}
            and left.lower() == "time"
            and "time" not in right.lower()
        ):
            (lower if operator in {"geq", "gt"} else upper).append(right)
        elif (
            operator in {"gt", "geq", "lt", "leq"}
            and right.lower() == "time"
            and "time" not in left.lower()
        ):
            (lower if operator in {"leq", "lt"} else upper).append(left)
        else:
            # It may be a constant predicate, such as ``gt(k, 0)`` or ``eq(flag, 1)``.
            value = fold_static(term)
            if value is None and operator in {"eq", "neq"}:
                lval = fold_static(left)
                rval = fold_static(right)
                if lval is not None and rval is not None:
                    holds = (lval == rval) if operator == "eq" else (lval != rval)
                    value = 1.0 if holds else 0.0
            if value is None:
                return None
            if value == 0:
                return ([], [], False)
    return (lower, upper, True) if lower else None


def _split_arguments(expression: str) -> Optional[List[str]]:
    """Split a comma-separated argument body at its outermost level."""

    parts: List[str] = []
    depth = 0
    start = 0
    for index, character in enumerate(expression):
        if character == "(":
            depth += 1
        elif character == ")":
            depth -= 1
            if depth < 0:
                return None
        elif character == "," and depth == 0:
            parts.append(expression[start:index].strip())
            start = index + 1
    if depth != 0:
        return None
    parts.append(expression[start:].strip())
    return parts if all(parts) else None


def _parse_scaled_time_threshold(trigger: str) -> Optional[Tuple[str, str]]:
    """Solve ``time / positive_constant > threshold`` for ``time``."""

    comparison = _match_comparison_call(trigger)
    if comparison is None or comparison[0] not in {"gt", "geq"}:
        return None
    arguments = _split_arguments(comparison[1])
    if arguments is None or len(arguments) != 2:
        return None
    scaled_time = re.fullmatch(
        r"\(?\s*time\s*/\s*([A-Za-z_][A-Za-z0-9_]*)\s*\)?",
        arguments[0].strip(),
        re.IGNORECASE,
    )
    if scaled_time is None:
        return None
    scale_identifier = scaled_time.group(1)
    threshold = _strip_outer_parens(arguments[1])
    return f"({threshold}) * ({scale_identifier})", scale_identifier


# An event trigger reaches these resolvers spelled in more than one way.
# MathML content markup lowers to the short relation names ``gt``, ``geq``,
# ``lt`` and ``leq`` (see ``_mathml_to_formula`` in ``parser.py``), while
# triggers that arrive from a ``formula`` attribute or a non-MathML producer
# keep the spelled-out name (``greaterThan``, ``lessOrEqual``, ...).  Both
# name the same comparison, so one table and one recognition helper serve
# every resolver; a second copy is how a spelling ends up accepted by one
# lowering path and silently refused by another.  ``eq`` and ``neq`` are
# deliberately absent: they are not order comparisons, and these resolvers
# lower order comparisons and equality gates used inside a conjunction.
_COMPARISON_ALIASES = {
    "gt": "gt",
    "greaterthan": "gt",
    "geq": "geq",
    "greaterorequal": "geq",
    "greaterthanorequal": "geq",
    "lt": "lt",
    "lessthan": "lt",
    "leq": "leq",
    "lessorequal": "leq",
    "lessthanorequal": "leq",
}
_COMPARISON_ALIAS_PATTERN = "|".join(
    sorted(_COMPARISON_ALIASES, key=lambda alias: (-len(alias), alias))
)
_REVERSED_COMPARISON_OPERATOR = {"gt": "lt", "geq": "leq", "lt": "gt", "leq": "geq"}

# The native ``bng3_events`` runtime locates the trigger's rising edge with
# continuous root finding.  A strict inequality is true exactly on one side of
# its root, so a sign change is the rising trigger edge; a non-strict
# inequality is also true at a tangential contact that leaves no sign change.
# Both therefore carry the same documented limitation: a truth interval that
# opens and closes between two solver steps is not observed.
_NATIVE_COMPARISON_OPERATORS = {
    "eq": "==",
    "lt": "<",
    "gt": ">",
    "leq": "<=",
    "geq": ">=",
}


# Names a trigger expression uses for built-in functions rather than model
# symbols.  The comparison entries come from the alias table so that a
# spelled-out relation is not mistaken for a species or parameter.
_RESERVED_TRIGGER_SYMBOLS = frozenset(
    {
        "abs",
        "and",
        "eq",
        "exponentiale",
        *_COMPARISON_ALIASES,
        "if",
        "neq",
        "not",
        "or",
        "pi",
        "plus",
        "times",
    }
)


# Equality names a value, not an order.  A continuous quantity equals a value
# only at isolated instants, so an equality has no rising edge the order
# resolvers can schedule; it is exact only as a gate on state that changes at
# event instants, which the native runtime evaluates inside a conjunction.
# It is matched separately so that no order resolver can claim it.
_EQUALITY_ALIASES = {"eq": "eq", "neq": "neq"}
_EQUALITY_ALIAS_PATTERN = "|".join(
    sorted(_EQUALITY_ALIASES, key=lambda alias: (-len(alias), alias))
)


def _match_equality_call(expression: str) -> Optional[Tuple[str, str]]:
    """Return ``("eq" | "neq", argument text)`` for an equality call."""
    match = re.match(
        rf"^({_EQUALITY_ALIAS_PATTERN})\s*\((.*)\)$",
        str(expression or "").strip(),
        re.IGNORECASE,
    )
    if match is None:
        return None
    return _EQUALITY_ALIASES[match.group(1).lower()], match.group(2)


def _match_comparison_call(expression: str) -> Optional[Tuple[str, str]]:
    """Return the canonical operator and argument text of a comparison call."""
    match = re.match(
        rf"^({_COMPARISON_ALIAS_PATTERN})\s*\((.*)\)$",
        str(expression or "").strip(),
        re.IGNORECASE,
    )
    if match is None:
        return None
    return _COMPARISON_ALIASES[match.group(1).lower()], match.group(2)


# The SBML ``SId`` class, spelled once.  It is narrower than the writer's
# whole-id run (``_SBML_ID_TOKEN``), so a raw id that carries a hyphen cannot
# be a threshold state: parsing needs a name it can look up, not one it has to
# echo.  ``_unspellable_state_id`` reads the same class so the two agree on
# exactly which spellings a state threshold can accept.
_SBML_SID_TOKEN = re.compile(r"[A-Za-z_][A-Za-z0-9_]*")


def _parse_affine_state_threshold(
    trigger: str,
) -> Optional[Tuple[str, str, str]]:
    """Parse one state comparison, dropping statically true ``and`` terms."""
    value = str(trigger or "").strip()
    comparison = _match_comparison_call(value)
    if comparison is None:
        conjunction = _split_call_arguments(value)
        if conjunction is not None:
            dynamic_terms = []
            for term in conjunction:
                static_value = fold_numeric(term, lambda _identifier: None)
                if static_value is None:
                    dynamic_terms.append(term)
                elif static_value == 0:
                    return None
            if len(dynamic_terms) == 1:
                return _parse_affine_state_threshold(dynamic_terms[0])
        return None
    operator, arguments_text = comparison
    arguments = _split_arguments(arguments_text)
    if arguments is None or len(arguments) != 2:
        return None
    left, right = (_strip_outer_parens(argument) for argument in arguments)
    if _SBML_SID_TOKEN.fullmatch(left):
        return left, operator, right
    if _SBML_SID_TOKEN.fullmatch(right):
        return right, _REVERSED_COMPARISON_OPERATOR[operator], left
    return None


def _unspellable_state_id(
    trigger: str, fold_threshold: Callable[[str], Optional[float]]
) -> Optional[str]:
    """Return the state id that alone keeps a plain threshold from lowering.

    A raw SBML id is stored verbatim and standardized only at emission, so a
    species such as ``A-B`` reaches trigger analysis in a spelling the SId
    class cannot carry.  ``_parse_affine_state_threshold`` rejects the whole
    comparison for that spelling alone, which is a naming problem, not a
    scheduling one: given a spellable id the same text is a state threshold
    and takes the ordinary lowering path.

    Returning an id is therefore a claim that the id is the *sole* cause, so
    this accepts only what ``_parse_affine_state_threshold`` would accept once
    the id is repaired: one comparison, exactly one operand that is a whole id
    run, that run carrying a character outside the SId class, and a threshold
    side that folds to a constant.  Anything else -- an expression operand, a
    state on both sides, several dynamic conjuncts -- is refused for its own
    shape and keeps the state-dependent reason.
    """
    comparison = _match_comparison_call(str(trigger or "").strip())
    if comparison is None:
        return None
    _operator, arguments_text = comparison
    arguments = _split_arguments(arguments_text)
    if arguments is None or len(arguments) != 2:
        return None
    left, right = (_strip_outer_parens(argument) for argument in arguments)
    for state_side, threshold_side in ((left, right), (right, left)):
        if _SBML_SID_TOKEN.fullmatch(state_side) or not _SBML_ID_TOKEN.fullmatch(
            state_side
        ):
            continue
        if fold_threshold(threshold_side) is not None:
            return state_side
    return None


def expand_sinusoidal_assignment_rule_events(
    events: Sequence[SBMLEvent],
    rules: Sequence[SBMLRule],
    *,
    t_end: float,
    resolve_constant: Callable[[str], Optional[float]],
    expand_functions: Callable[[str], str] = lambda expression: expression,
) -> List[SBMLEvent]:
    """Replace a narrow time-only sine trigger with its exact rising edges.

    Supported rules have the form ``piecewise(sin(a*time+b), time < t, c)``
    with finite constant coefficients. The fallback must not introduce an
    additional rising edge at the piecewise boundary. Delayed events must be
    persistent so each analytically scheduled firing remains valid.
    """

    def constant(node: ast.AST) -> Optional[float]:
        try:
            value = fold_numeric(ast.unparse(node), resolve_constant)
        except (TypeError, ValueError, SyntaxError):
            return None
        return value if value is not None and math.isfinite(value) else None

    def time_affine(node: ast.AST) -> Optional[Tuple[float, float]]:
        if isinstance(node, ast.Name):
            return (0.0, 1.0) if node.id.lower() == "time" else None
        if isinstance(node, ast.Constant) and isinstance(node.value, (int, float)):
            return float(node.value), 0.0
        if isinstance(node, ast.UnaryOp) and isinstance(node.op, (ast.UAdd, ast.USub)):
            value = time_affine(node.operand)
            if value is None:
                return None
            scale = -1.0 if isinstance(node.op, ast.USub) else 1.0
            return value[0] * scale, value[1] * scale
        if isinstance(node, ast.BinOp):
            left = time_affine(node.left)
            right = time_affine(node.right)
            if left is None or right is None:
                return None
            if isinstance(node.op, ast.Add):
                return left[0] + right[0], left[1] + right[1]
            if isinstance(node.op, ast.Sub):
                return left[0] - right[0], left[1] - right[1]
            if isinstance(node.op, ast.Mult):
                if left[1] and right[1]:
                    return None
                return (
                    left[0] * right[0],
                    left[0] * right[1] + left[1] * right[0],
                )
            if isinstance(node.op, ast.Div) and right[1] == 0 and right[0] != 0:
                return left[0] / right[0], left[1] / right[0]
        if not any(
            isinstance(item, ast.Name) and item.id.lower() == "time"
            for item in ast.walk(node)
        ):
            value = constant(node)
            return (value, 0.0) if value is not None else None
        return None

    rule_by_variable = {
        standardize_name(str(rule.variable)): rule
        for rule in rules
        if rule.type == "assignment" and rule.variable
    }
    output: List[SBMLEvent] = []
    for event in events:
        parsed_trigger = _parse_affine_state_threshold(event.trigger)
        if parsed_trigger is None:
            output.append(event)
            continue
        identifier, operator, threshold_expression = parsed_trigger
        rule = rule_by_variable.get(standardize_name(identifier))
        if rule is None or operator not in {"gt", "geq", "lt", "leq"}:
            output.append(event)
            continue
        if event.delay and event.trigger_persistent is False:
            output.append(event)
            continue
        threshold = fold_numeric(
            expand_functions(str(threshold_expression)), resolve_constant
        )
        if threshold is None or not math.isfinite(threshold) or abs(threshold) > 1:
            output.append(event)
            continue
        formula = re.sub(
            r"\bif\s*\(", "sbml_if(", expand_functions(str(rule.math or "")), flags=re.I
        )
        try:
            expression = ast.parse(formula, mode="eval").body
        except (TypeError, ValueError, SyntaxError):
            output.append(event)
            continue
        if not (
            isinstance(expression, ast.Call)
            and isinstance(expression.func, ast.Name)
            and expression.func.id.lower() in {"piecewise", "sbml_if"}
            and len(expression.args) == 3
        ):
            output.append(event)
            continue
        if expression.func.id.lower() == "sbml_if":
            condition, sine, fallback = expression.args
        else:
            sine, condition, fallback = expression.args
        if (
            isinstance(condition, ast.Call)
            and isinstance(condition.func, ast.Name)
            and condition.func.id.lower() in {"lt", "leq"}
            and len(condition.args) == 2
            and isinstance(condition.args[0], ast.Name)
            and condition.args[0].id.lower() == "time"
        ):
            condition_operator = condition.func.id.lower()
            condition_variable = condition.args[0]
            condition_cutoff = condition.args[1]
        elif (
            isinstance(condition, ast.Compare)
            and len(condition.ops) == 1
            and len(condition.comparators) == 1
            and isinstance(condition.left, ast.Name)
            and condition.left.id.lower() == "time"
            and isinstance(condition.ops[0], (ast.Lt, ast.LtE))
        ):
            condition_operator = (
                "leq" if isinstance(condition.ops[0], ast.LtE) else "lt"
            )
            condition_variable = condition.left
            condition_cutoff = condition.comparators[0]
        else:
            condition_operator = ""
            condition_variable = None
            condition_cutoff = None
        if not (
            isinstance(sine, ast.Call)
            and isinstance(sine.func, ast.Name)
            and sine.func.id.lower() == "sin"
            and len(sine.args) == 1
            and condition_operator in {"lt", "leq"}
            and condition_variable is not None
            and condition_cutoff is not None
        ):
            output.append(event)
            continue
        coefficients = time_affine(sine.args[0])
        cutoff = constant(condition_cutoff)
        fallback_value = constant(fallback)
        if (
            coefficients is None
            or cutoff is None
            or fallback_value is None
            or coefficients[1] == 0
            or t_end <= 0
        ):
            output.append(event)
            continue

        phase, omega = coefficients
        scan_end = min(float(t_end), cutoff)
        asin_threshold = math.asin(float(threshold))
        families = (asin_threshold, math.pi - asin_threshold)
        y_end = phase + omega * scan_end
        y_min, y_max = sorted((phase, y_end))
        roots: List[float] = []
        ambiguous_boundary = False
        period = 2 * math.pi
        for base in families:
            first = math.floor((y_min - base) / period) - 1
            last = math.ceil((y_max - base) / period) + 1
            if last - first > 100_000:
                roots = []
                break
            for cycle in range(first, last + 1):
                time_value = (base + cycle * period - phase) / omega
                if time_value < -1e-12 or time_value > scan_end + 1e-12:
                    continue
                if abs(time_value - cutoff) <= 1e-12:
                    ambiguous_boundary = True
                    continue
                delta = min(1e-6 / abs(omega), 1e-5)

                def trigger_true(value: float) -> bool:
                    return {
                        "gt": value > threshold,
                        "geq": value >= threshold,
                        "lt": value < threshold,
                        "leq": value <= threshold,
                    }[operator]

                left_time = max(0.0, time_value - delta)
                right_time = min(scan_end, time_value + delta)
                left_truth = trigger_true(math.sin(phase + omega * left_time))
                right_truth = trigger_true(math.sin(phase + omega * right_time))
                if time_value <= 1e-12:
                    left_truth = bool(event.trigger_initial_value)
                if not left_truth and right_truth:
                    roots.append(max(0.0, time_value))

        # A jump at the piecewise boundary is a distinct possible rising edge.
        boundary_time = cutoff
        if boundary_time <= t_end and boundary_time > 0:
            delta = min(1e-6 / abs(omega), 1e-5)
            before = trigger_true(math.sin(phase + omega * (boundary_time - delta)))
            after = trigger_true(fallback_value)
            if not before and after:
                roots.append(boundary_time)
        if ambiguous_boundary or not roots:
            # Leave no-crossing cases to the ordinary fail-closed path until
            # their initialValue and piecewise-boundary semantics are proven.
            output.append(event)
            continue

        roots = sorted({round(value, 14) for value in roots})
        for index, time_value in enumerate(roots, 1):
            output.append(
                replace(
                    event,
                    id=f"{event.id}__sine_edge_{index}",
                    trigger=f"geq(time, {_format_number(time_value)})",
                    trigger_initial_value=False,
                )
            )
    return output


def expand_cosh_assignment_rule_events(
    events: Sequence[SBMLEvent],
    rules: Sequence[SBMLRule],
    *,
    resolve_constant: Callable[[str], Optional[float]],
    expand_functions: Callable[[str], str] = lambda expression: expression,
) -> List[SBMLEvent]:
    """Rewrite monotone ``cosh(time)`` assignment-rule triggers as time bounds.

    This handles one rising threshold or a conjunction of lower and upper
    thresholds on the same time-only ``cosh(time)`` assignment rule. On
    SBML's nonnegative time axis, thresholds above one map exactly through
    ``acosh``. Other trajectories and predicate shapes are left for the normal
    event translator to reject explicitly.
    """

    rules_by_variable = {
        standardize_name(str(rule.variable)): rule
        for rule in rules
        if rule.type == "assignment" and rule.variable
    }
    output: List[SBMLEvent] = []
    for event in events:
        terms = _split_call_arguments(str(event.trigger or "").strip())
        if terms is None:
            terms = [str(event.trigger or "").strip()]
        if len(terms) not in {1, 2}:
            output.append(event)
            continue

        parsed: List[Tuple[str, float]] = []
        unsupported = False
        for term in terms:
            comparison = _match_comparison_call(term)
            arguments = (
                _split_arguments(comparison[1]) if comparison is not None else None
            )
            if comparison is None or arguments is None or len(arguments) != 2:
                unsupported = True
                break
            left, right = (_strip_outer_parens(value) for value in arguments)
            operator = comparison[0]
            cosh_time = lambda expression: (
                isinstance(expression, ast.Call)
                and isinstance(expression.func, ast.Name)
                and expression.func.id.lower() == "cosh"
                and len(expression.args) == 1
                and isinstance(expression.args[0], ast.Name)
                and expression.args[0].id.lower() == "time"
            )
            try:
                left_node = ast.parse(expand_functions(left), mode="eval").body
            except (TypeError, ValueError, SyntaxError):
                left_node = None
            if cosh_time(left_node):
                function_node = left_node
                threshold_expression = right
            else:
                try:
                    right_node = ast.parse(expand_functions(right), mode="eval").body
                except (TypeError, ValueError, SyntaxError):
                    right_node = None
                if not cosh_time(right_node):
                    unsupported = True
                    break
                function_node = right_node
                threshold_expression = left
                # ``X <op> cosh(time)`` is ``cosh(time) <rev op> X``.  ``acosh``
                # is strictly increasing on ``[0, inf)``, so mapping the
                # threshold through it keeps this direction rather than
                # inverting the trigger: ``2 lt cosh(time)`` holds exactly
                # for ``t > acosh(2)``, and reversing gives ``gt``.
                operator = _REVERSED_COMPARISON_OPERATOR[operator]
            if not cosh_time(function_node):
                unsupported = True
                break
            threshold = fold_numeric(
                expand_functions(threshold_expression), resolve_constant
            )
            if threshold is None or not math.isfinite(threshold):
                unsupported = True
                break
            parsed.append((operator, float(threshold)))

        if unsupported or len(parsed) != len(terms):
            output.append(event)
            continue
        matching_rule = None
        for candidate in rules_by_variable.values():
            try:
                rule_expression = ast.parse(
                    re.sub(
                        r"\bif\s*\(",
                        "sbml_if(",
                        expand_functions(str(candidate.math or "")),
                        flags=re.I,
                    ),
                    mode="eval",
                ).body
            except (TypeError, ValueError, SyntaxError):
                continue
            if (
                isinstance(rule_expression, ast.Call)
                and isinstance(rule_expression.func, ast.Name)
                and rule_expression.func.id.lower() == "cosh"
                and len(rule_expression.args) == 1
                and isinstance(rule_expression.args[0], ast.Name)
                and rule_expression.args[0].id.lower() == "time"
            ):
                matching_rule = candidate
                break
        if matching_rule is None:
            output.append(event)
            continue

        if len(parsed) == 1:
            operator, threshold = parsed[0]
            if operator not in {"gt", "geq"}:
                output.append(event)
                continue
            trigger_time = 0.0 if threshold < 1 else math.acosh(threshold)
            output.append(
                replace(
                    event,
                    trigger=f"geq(time, {_format_number(trigger_time)})",
                )
            )
            continue

        lower = next((item for item in parsed if item[0] in {"gt", "geq"}), None)
        upper = next((item for item in parsed if item[0] in {"lt", "leq"}), None)
        if lower is None or upper is None or lower[1] <= 1 or upper[1] <= lower[1]:
            output.append(event)
            continue
        lower_time = math.acosh(lower[1])
        upper_time = math.acosh(upper[1])
        lower_operator = "geq" if lower[0] == "geq" else "gt"
        upper_operator = "leq" if upper[0] == "leq" else "lt"
        rewritten = (
            f"and({lower_operator}(time, {_format_number(lower_time)}), "
            f"{upper_operator}(time, {_format_number(upper_time)}))"
        )
        output.append(replace(event, trigger=rewritten))
    return output


def expand_static_parameter_event_system(
    events: Sequence[SBMLEvent],
    *,
    t_end: float,
    parameter_ids: Sequence[str],
    resolve_initial: Callable[[str], Optional[float]],
    affine_rate_parameters: Optional[Mapping[str, float]] = None,
    expand_functions: Callable[[str], str] = lambda expression: expression,
) -> Optional[List[SBMLEvent]]:
    """Compile parameter-only event systems into fixed-time events.

    Optional affine rate rules are limited to parameters with constant slopes.
    Returns ``None`` unless every trigger, delay, priority, and assignment can
    be simulated exactly over the requested horizon.
    """
    if not math.isfinite(float(t_end)) or t_end < 0:
        return None
    events = [event for event in events if str(event.trigger or "").strip()]
    if not events:
        return []

    parameter_names = {standardize_name(name): name for name in parameter_ids}
    if len(parameter_names) != len(parameter_ids):
        return None
    affine_rates = {
        standardize_name(identifier): float(slope)
        for identifier, slope in (affine_rate_parameters or {}).items()
    }
    if any(
        identifier not in parameter_names or not math.isfinite(slope)
        for identifier, slope in affine_rates.items()
    ):
        return None
    values: dict[str, float] = {}
    for normalized, identifier in parameter_names.items():
        initial = resolve_initial(identifier)
        if initial is None or not math.isfinite(float(initial)):
            return None
        values[normalized] = float(initial)

    initial_values = dict(values)

    def resolve_state(
        identifier: str, state: Mapping[str, float], time_value: float
    ) -> Optional[float]:
        if identifier.lower() == "pi":
            return math.pi
        if identifier.lower() == "exponentiale":
            return math.e
        normalized = standardize_name(identifier)
        if normalized in affine_rates:
            value = initial_values[normalized] + affine_rates[normalized] * time_value
            return value if math.isfinite(value) else None
        return state.get(normalized)

    def evaluate(
        expression: str, state: Mapping[str, float], time_value: Optional[float] = None
    ) -> Optional[float]:
        expanded = expand_functions(str(expression or ""))
        current_time = 0.0 if time_value is None else float(time_value)
        expanded = re.sub(
            r"\btime\b", _format_number(current_time), expanded, flags=re.IGNORECASE
        )
        expanded = re.sub(r"\bif\s*\(", "_event_if(", expanded, flags=re.IGNORECASE)

        class RateHistoryRewriter(ast.NodeTransformer):
            def condition_value(self, node: ast.AST) -> Optional[bool]:
                if isinstance(node, ast.Compare) and len(node.ops) == 1:
                    left = fold_numeric(
                        ast.unparse(self.visit(node.left)),
                        lambda name: resolve_state(name, state, current_time),
                    )
                    right = fold_numeric(
                        ast.unparse(self.visit(node.comparators[0])),
                        lambda name: resolve_state(name, state, current_time),
                    )
                    if left is None or right is None:
                        return None
                    operator = node.ops[0]
                    if isinstance(operator, ast.Eq):
                        return left == right
                    if isinstance(operator, ast.NotEq):
                        return left != right
                    if isinstance(operator, ast.Lt):
                        return left < right
                    if isinstance(operator, ast.LtE):
                        return left <= right
                    if isinstance(operator, ast.Gt):
                        return left > right
                    if isinstance(operator, ast.GtE):
                        return left >= right
                return None

            def visit_Call(self, node: ast.Call) -> ast.AST:
                if (
                    isinstance(node.func, ast.Name)
                    and node.func.id.lower() in {"if", "_event_if"}
                    and len(node.args) == 3
                ):
                    condition_value = self.condition_value(node.args[0])
                    if condition_value is not None:
                        branch = node.args[1] if condition_value else node.args[2]
                        return self.visit(branch)
                if (
                    isinstance(node.func, ast.Name)
                    and node.func.id.lower() == "rateof"
                    and len(node.args) == 1
                    and isinstance(node.args[0], ast.Name)
                ):
                    slope = affine_rates.get(standardize_name(node.args[0].id))
                    if slope is not None:
                        return ast.copy_location(ast.Constant(value=slope), node)
                if (
                    isinstance(node.func, ast.Name)
                    and node.func.id.lower() == "delay"
                    and len(node.args) == 2
                    and isinstance(node.args[0], ast.Name)
                ):
                    identifier = standardize_name(node.args[0].id)
                    slope = affine_rates.get(identifier)
                    if slope is not None:
                        duration_expression = ast.unparse(self.visit(node.args[1]))
                        duration = fold_numeric(
                            duration_expression,
                            lambda name: resolve_state(name, state, current_time),
                        )
                        if (
                            duration is not None
                            and math.isfinite(duration)
                            and duration >= 0
                        ):
                            query_time = current_time - duration
                            value = initial_values[identifier] + slope * max(
                                0.0, query_time
                            )
                            if math.isfinite(value):
                                return ast.copy_location(
                                    ast.Constant(value=value), node
                                )
                return self.generic_visit(node)

        source = expanded
        try:
            tree = ast.parse(expanded, mode="eval")
            expanded = ast.unparse(RateHistoryRewriter().visit(tree))
        except (TypeError, ValueError, SyntaxError):
            return None
        if not _preserves_hyphenated_ids(source, expanded):
            return None
        value = fold_numeric(
            expanded, lambda name: resolve_state(name, state, current_time)
        )
        return value if value is not None and math.isfinite(value) else None

    def parse_time_edge(trigger: str) -> Optional[Tuple[Optional[str], float]]:
        comparison = _match_comparison_call(trigger)
        arguments = _split_arguments(comparison[1]) if comparison is not None else None
        if comparison is None or arguments is None or len(arguments) != 2:
            return None
        operator = comparison[0]
        left, right = (_strip_outer_parens(value) for value in arguments)
        if operator in {"gt", "geq"}:
            time_expression, threshold_expression = left, right
        else:
            threshold_expression, time_expression = left, right
        offset: Optional[str] = None
        if time_expression.lower() != "time":
            offset_match = re.fullmatch(
                r"time\s*-\s*([A-Za-z_][A-Za-z0-9_]*)", time_expression, re.I
            )
            if offset_match is None:
                return None
            offset = standardize_name(offset_match.group(1))
            if offset not in parameter_names:
                return None
        if any(
            identifier.lower() not in {"pi", "exponentiale"}
            for identifier in re.findall(
                r"\b[A-Za-z_][A-Za-z0-9_]*\b", threshold_expression
            )
        ):
            return None
        threshold = evaluate(threshold_expression, values, 0.0)
        if threshold is None or threshold < 0:
            return None
        return offset, threshold

    def parse_affine_state_edge(
        trigger: str,
    ) -> Optional[Tuple[str, str, float]]:
        comparison = _match_comparison_call(trigger)
        arguments = _split_arguments(comparison[1]) if comparison is not None else None
        if comparison is None or arguments is None or len(arguments) != 2:
            return None
        operator = comparison[0]
        left, right = (_strip_outer_parens(value) for value in arguments)
        identifier: Optional[str] = None
        threshold_expression: Optional[str] = None
        if re.fullmatch(r"[A-Za-z_][A-Za-z0-9_]*", left):
            candidate = standardize_name(left)
            if candidate in affine_rates:
                identifier = candidate
                threshold_expression = right
        if identifier is None and re.fullmatch(r"[A-Za-z_][A-Za-z0-9_]*", right):
            candidate = standardize_name(right)
            if candidate in affine_rates:
                identifier = candidate
                threshold_expression = left
                # The state sits on the right, so the comparison reads
                # ``threshold <op> state``; rewrite it around the state
                # without flipping which way it points.
                operator = _REVERSED_COMPARISON_OPERATOR[operator]
        if identifier is None or threshold_expression is None:
            return None
        if any(
            name.lower() not in {"pi", "exponentiale"}
            for name in re.findall(r"\b[A-Za-z_][A-Za-z0-9_]*\b", threshold_expression)
        ):
            return None
        threshold = evaluate(threshold_expression, values, 0.0)
        slope = affine_rates[identifier]
        rising = (operator in {"gt", "geq"} and slope > 0) or (
            operator in {"lt", "leq"} and slope < 0
        )
        if threshold is None or not rising:
            return None
        return identifier, operator, threshold

    triggers: List[str] = []
    time_edges: List[Optional[Tuple[Optional[str], float]]] = []
    state_edges: List[Optional[Tuple[str, str, float]]] = []
    delay_expressions: List[Optional[str]] = []
    targets: List[List[Tuple[str, str]]] = []
    for event in events:
        trigger = expand_functions(str(event.trigger or ""))
        time_edge = (
            parse_time_edge(trigger)
            if re.search(r"\btime\b", trigger, re.IGNORECASE)
            else None
        )
        if re.search(r"\btime\b", trigger, re.IGNORECASE) and time_edge is None:
            return None
        rate_symbols = [
            identifier
            for identifier in affine_rates
            if re.search(rf"\b{re.escape(identifier)}\b", trigger, re.IGNORECASE)
        ]
        state_edge = parse_affine_state_edge(trigger) if rate_symbols else None
        if rate_symbols and state_edge is None:
            return None
        identifiers = list(re.finditer(r"\b[A-Za-z_][A-Za-z0-9_]*\b", trigger))
        if not trigger or any(
            standardize_name(match.group()) not in parameter_names
            for match in identifiers
            if match.group().lower() not in {"pi", "exponentiale", "time"}
            and not trigger[match.end() :].lstrip().startswith("(")
        ):
            return None
        trigger_value = evaluate(trigger, values, 0.0)
        if trigger_value is None:
            return None
        delay_expression = (
            None if not event.delay else expand_functions(str(event.delay))
        )
        event_targets: List[Tuple[str, str]] = []
        for assignment in event.assignments:
            variable, expression = _event_assignment(assignment)
            normalized = standardize_name(variable)
            if normalized not in parameter_names or normalized in affine_rates:
                return None
            event_targets.append((normalized, expand_functions(expression)))
        if not event_targets:
            return None
        triggers.append(trigger)
        time_edges.append(time_edge)
        state_edges.append(state_edge)
        delay_expressions.append(delay_expression)
        targets.append(event_targets)

    # A pending record keeps trigger-time values for SBML's snapshot option.
    pending: List[dict] = []
    trigger_truth = [
        (
            True
            if event.trigger_initial_value is None
            else bool(event.trigger_initial_value)
        )
        for event in events
    ]
    sequence = 0

    def state_edge_time(index: int) -> float:
        edge = state_edges[index]
        if edge is None:
            return math.inf
        identifier, _operator, threshold = edge
        slope = affine_rates[identifier]
        return (threshold - initial_values[identifier]) / slope

    def trigger_value(index: int, time_value: float) -> Optional[float]:
        """The trigger's truth value at ``time_value``.

        A trigger whose threshold is crossed exactly at ``time_value`` is
        true there by construction: the crossing time is computed from the
        same arithmetic as the trigger's own expression, so evaluating the
        expression again can land one ulp on the wrong side of the
        threshold.  ``time - reset >= 0.01`` with ``reset = 0.02`` at
        ``t = 0.03`` is the case in point: ``0.03 - 0.02`` is
        ``0.009999999999999998`` in binary floating point, so the direct
        evaluation says the trigger is false at the very moment it crossed.

        Every place that asks whether a trigger holds has to ask it the
        same way, or the expander schedules a firing and then cancels it.
        """

        edge = time_edges[index]
        if edge is not None:
            offset, threshold = edge
            crossing = (values[offset] if offset else 0.0) + threshold
            if abs(crossing - time_value) <= 1e-12:
                return 1.0
        if (
            state_edges[index] is not None
            and abs(state_edge_time(index) - time_value) <= 1e-12
        ):
            return 1.0
        return evaluate(triggers[index], values, time_value)

    def schedule_edges(time_value: float, previous: Sequence[bool]) -> None:
        nonlocal sequence
        for index, (event, expression) in enumerate(zip(events, triggers)):
            actual = trigger_value(index, time_value)
            if actual is None:
                raise ValueError("trigger evaluation failed")
            current = bool(actual)
            if not previous[index] and current:
                delay = (
                    0.0
                    if delay_expressions[index] is None
                    else evaluate(delay_expressions[index], values, time_value)
                )
                if delay is None or delay < 0:
                    raise ValueError("delay evaluation failed")
                pending.append(
                    {
                        "index": index,
                        "due": time_value + delay,
                        "snapshot": dict(values),
                        "trigger_time": time_value,
                        "active": True,
                        "sequence": sequence,
                    }
                )
                sequence += 1
            if (
                previous[index]
                and not current
                and events[index].trigger_persistent is False
            ):
                for record in pending:
                    if record["index"] == index:
                        record["active"] = False
            trigger_truth[index] = current

    try:
        schedule_edges(0.0, trigger_truth)
        executions: List[Tuple[float, SBMLEvent]] = []
        count = 0
        current_time = 0.0
        while True:
            pending = [record for record in pending if record["active"]]
            next_due = min((record["due"] for record in pending), default=math.inf)
            clock_edges = {
                index: (values[offset] if offset else 0.0) + threshold
                for index, time_edge in enumerate(time_edges)
                if time_edge is not None and not trigger_truth[index]
                for offset, threshold in [time_edge]
                if (values[offset] if offset else 0.0) + threshold
                > current_time + 1e-12
            }
            state_clock_edges = {
                state_edge_time(index)
                for index, edge in enumerate(state_edges)
                if edge is not None
                and not trigger_truth[index]
                and state_edge_time(index) >= current_time - 1e-12
            }
            next_clock = min(
                [*clock_edges.values(), *state_clock_edges], default=math.inf
            )
            next_time = min(next_due, next_clock)
            if not math.isfinite(next_time) or next_time > float(t_end) + 1e-12:
                break
            if abs(next_clock - next_time) <= 1e-12:
                previous = list(trigger_truth)
                schedule_edges(next_time, previous)
            batch = [
                record for record in pending if abs(record["due"] - next_time) <= 1e-12
            ]
            pending = [record for record in pending if record not in batch]
            candidates = [
                record
                for record in batch
                if events[record["index"]].trigger_persistent is not False
                or bool(trigger_value(record["index"], next_time))
            ]
            while candidates:
                priority_values: List[Optional[float]] = []
                for record in candidates:
                    priority = events[record["index"]].priority
                    priority_value = (
                        None if not priority else evaluate(priority, values, next_time)
                    )
                    if priority and priority_value is None:
                        return None
                    priority_values.append(priority_value)

                def independent(records: Sequence[dict]) -> bool:
                    for left_record in records:
                        left_index = left_record["index"]
                        left_event = events[left_index]
                        left_targets = {target for target, _ in targets[left_index]}
                        left_assignment_reads = {
                            standardize_name(identifier)
                            for _target, expression in targets[left_index]
                            for identifier in re.findall(
                                r"\b[A-Za-z_][A-Za-z0-9_]*\b", expression
                            )
                        }
                        for right_record in records:
                            if (
                                right_record is left_record
                                or right_record["index"] == left_index
                            ):
                                continue
                            right_index = right_record["index"]
                            right_event = events[right_index]
                            right_targets = {
                                target for target, _ in targets[right_index]
                            }
                            for shared_target in left_targets & right_targets:
                                left_expression = dict(targets[left_index])[
                                    shared_target
                                ]
                                right_expression = dict(targets[right_index])[
                                    shared_target
                                ]
                                left_uses_trigger_values = (
                                    left_event.use_values_from_trigger_time
                                )
                                right_uses_trigger_values = (
                                    right_event.use_values_from_trigger_time
                                )
                                left_value = evaluate(
                                    left_expression,
                                    (
                                        left_record["snapshot"]
                                        if left_uses_trigger_values
                                        else values
                                    ),
                                    (
                                        left_record["trigger_time"]
                                        if left_uses_trigger_values
                                        else next_time
                                    ),
                                )
                                right_value = evaluate(
                                    right_expression,
                                    (
                                        right_record["snapshot"]
                                        if right_uses_trigger_values
                                        else values
                                    ),
                                    (
                                        right_record["trigger_time"]
                                        if right_uses_trigger_values
                                        else next_time
                                    ),
                                )
                                if (
                                    left_value is None
                                    or right_value is None
                                    or left_value != right_value
                                ):
                                    return False
                            right_trigger_reads = {
                                standardize_name(identifier)
                                for identifier in re.findall(
                                    r"\b[A-Za-z_][A-Za-z0-9_]*\b",
                                    triggers[right_index],
                                )
                            }
                            right_priority_reads = {
                                standardize_name(identifier)
                                for identifier in re.findall(
                                    r"\b[A-Za-z_][A-Za-z0-9_]*\b",
                                    right_event.priority or "",
                                )
                            }
                            if (
                                right_event.trigger_persistent is False
                                and left_targets & right_trigger_reads
                            ):
                                return False
                            if (
                                right_event.priority
                                and left_targets & right_priority_reads
                            ):
                                return False
                            if not left_event.use_values_from_trigger_time and (
                                left_assignment_reads & right_targets
                            ):
                                return False
                    return True

                has_priority = any(value is not None for value in priority_values)
                has_unprioritized = any(value is None for value in priority_values)
                if has_priority and has_unprioritized and not independent(candidates):
                    return None
                if has_priority:
                    order = sorted(
                        range(len(candidates)),
                        key=lambda index: (
                            priority_values[index] is not None,
                            (
                                priority_values[index]
                                if priority_values[index] is not None
                                else 0.0
                            ),
                        ),
                        reverse=True,
                    )
                else:
                    order = list(range(len(candidates)))
                selected = order[0]
                selected_priority = priority_values[selected]
                tied = [
                    candidates[index]
                    for index, value in enumerate(priority_values)
                    if value == selected_priority
                ]
                if len(tied) > 1 and not independent(tied):
                    return None

                record = candidates.pop(selected)
                event_index = record["index"]
                event = events[event_index]
                count += 1
                if count > 10000:
                    return None
                pre_execution = dict(values)
                assignment_state = (
                    record["snapshot"]
                    if event.use_values_from_trigger_time
                    else pre_execution
                )
                assignment_time = (
                    record["trigger_time"]
                    if event.use_values_from_trigger_time
                    else next_time
                )
                updates: dict[str, float] = {}
                for target, expression in targets[event_index]:
                    if target in updates:
                        return None
                    value = evaluate(expression, assignment_state, assignment_time)
                    if value is None:
                        return None
                    updates[target] = value
                values.update(updates)

                materialized = replace(
                    event,
                    id=f"{event.id or 'event'}__static_{record['sequence'] + 1}",
                    trigger=f"geq(time, {_format_number(next_time)})",
                    delay=None,
                    trigger_initial_value=False,
                    trigger_persistent=True,
                    priority=None,
                    assignments=[
                        (parameter_names[target], _format_number(updates[target]))
                        for target, _expression in targets[record["index"]]
                    ],
                )
                executions.append((next_time, materialized))

                previous = list(trigger_truth)
                schedule_edges(next_time, previous)
                candidates = [
                    candidate
                    for candidate in candidates
                    if events[candidate["index"]].trigger_persistent is not False
                    or bool(trigger_value(candidate["index"], next_time))
                ]
                same_time = [
                    pending_record
                    for pending_record in pending
                    if pending_record["active"]
                    and abs(pending_record["due"] - next_time) <= 1e-12
                ]
                pending = [
                    pending_record
                    for pending_record in pending
                    if pending_record not in same_time
                ]
                candidates.extend(
                    pending_record
                    for pending_record in same_time
                    if events[pending_record["index"]].trigger_persistent is not False
                    or bool(trigger_value(pending_record["index"], next_time))
                )
            current_time = next_time
        return [event for _time, event in executions]
    except (ArithmeticError, OverflowError, TypeError, ValueError):
        return None


def _parse_state_difference_threshold(
    trigger: str,
) -> Optional[Tuple[str, str, str]]:
    """Parse a comparison between two state symbols as a zero threshold."""
    comparison = _match_comparison_call(trigger)
    if comparison is None:
        return None
    operator, arguments_text = comparison
    arguments = _split_arguments(arguments_text)
    if arguments is None or len(arguments) != 2:
        return None
    left, right = (_strip_outer_parens(argument) for argument in arguments)
    identifier = r"[A-Za-z_][A-Za-z0-9_]*"
    if re.fullmatch(identifier, left) and re.fullmatch(identifier, right):
        return f"({left}) - ({right})", operator, "0"
    return None


def _state_difference_components(expression: str) -> Optional[Tuple[str, str]]:
    """Return the two state IDs in the normalized ``left - right`` form."""
    match = re.fullmatch(
        r"\(?\s*([A-Za-z_][A-Za-z0-9_]*)\s*\)?\s*-\s*"
        r"\(?\s*([A-Za-z_][A-Za-z0-9_]*)\s*\)?",
        str(expression or "").strip(),
    )
    return match.groups() if match is not None else None


def _parse_gated_affine_state_threshold(
    trigger: str, fold_static: Callable[[str], Optional[float]]
) -> Optional[Tuple[str, List[str], List[str], bool]]:
    """Parse one state threshold conjoined with fixed time bounds/constants."""
    terms = _split_call_arguments(str(trigger or "").strip())
    if terms is None:
        return None
    lower: List[str] = []
    upper: List[str] = []
    dynamic: List[str] = []
    for term in terms:
        comparison = _match_comparison_call(term)
        if comparison is not None:
            operator, arguments_text = comparison
            arguments = _split_arguments(arguments_text)
            if arguments is None or len(arguments) != 2:
                return None
            left, right = (_strip_outer_parens(value) for value in arguments)
            if left.lower() == "time" and "time" not in right.lower():
                (lower if operator in {"geq", "gt"} else upper).append(right)
                continue
            if right.lower() == "time" and "time" not in left.lower():
                (lower if operator in {"leq", "lt"} else upper).append(left)
                continue
        value = fold_static(term)
        if value is not None:
            if value == 0:
                return ("", [], [], False)
            continue
        dynamic.append(term)
    if len(dynamic) != 1 or not lower:
        return None
    if _parse_affine_state_threshold(dynamic[0]) is None:
        return None
    return dynamic[0], lower, upper, True


def _parse_affine_state_interval(
    trigger: str,
) -> Optional[Tuple[str, List[Tuple[str, str]]]]:
    """Parse a conjunction of lower and upper bounds on one state."""

    comparisons = _split_call_arguments(str(trigger or "").strip())
    if comparisons is None or len(comparisons) != 2:
        return None
    parsed = [_parse_affine_state_threshold(term) for term in comparisons]
    if any(item is None for item in parsed):
        return None
    concrete = [item for item in parsed if item is not None]
    identifiers = {item[0] for item in concrete}
    operators = [item[1] for item in concrete]
    if len(identifiers) != 1 or not any(op in {"gt", "geq"} for op in operators):
        return None
    if not any(op in {"lt", "leq"} for op in operators):
        return None
    return next(iter(identifiers)), [(op, value) for _identifier, op, value in concrete]


def _parse_delayed_affine_state_interval(
    trigger: str,
) -> Optional[Tuple[str, str, List[Tuple[str, str]]]]:
    """Parse a two-bound interval over one fixed-delay state history."""
    terms = _split_call_arguments(str(trigger or "").strip())
    if terms is None or len(terms) != 2:
        return None
    parsed: List[Tuple[str, str, str, str]] = []
    for term in terms:
        comparison = _match_comparison_call(term)
        if comparison is None:
            return None
        operator, arguments_text = comparison
        arguments = _split_arguments(arguments_text)
        if arguments is None or len(arguments) != 2:
            return None
        left, right = (_strip_outer_parens(value) for value in arguments)
        state = re.fullmatch(r"delay\s*\((.*)\)", left, re.I)
        bound = right
        if state is None:
            state = re.fullmatch(r"delay\s*\((.*)\)", right, re.I)
            if state is None:
                return None
            # The state is on the right, so the bound is on the left; keep the
            # comparison pointing the same way by reversing the relation.
            operator, bound = _REVERSED_COMPARISON_OPERATOR[operator], left
        delay_arguments = _split_arguments(state.group(1))
        if delay_arguments is None or len(delay_arguments) != 2:
            return None
        identifier = _strip_outer_parens(delay_arguments[0])
        delay = _strip_outer_parens(delay_arguments[1])
        if not re.fullmatch(r"[A-Za-z_][A-Za-z0-9_]*", identifier):
            return None
        parsed.append((identifier, delay, operator, bound))
    identifiers = {item[0] for item in parsed}
    delays = {item[1] for item in parsed}
    operators = [item[2] for item in parsed]
    if (
        len(identifiers) != 1
        or len(delays) != 1
        or not any(operator in {"gt", "geq"} for operator in operators)
        or not any(operator in {"lt", "leq"} for operator in operators)
    ):
        return None
    return (
        next(iter(identifiers)),
        next(iter(delays)),
        [(operator, bound) for _identifier, _delay, operator, bound in parsed],
    )


def _parse_rate_of_state_threshold(
    trigger: str,
) -> Optional[Tuple[str, str, str]]:
    """Parse one comparison between ``rateOf(state)`` and a constant."""

    comparison = _match_comparison_call(trigger)
    if comparison is None:
        return None
    operator, arguments_text = comparison
    arguments = _split_arguments(arguments_text)
    if arguments is None or len(arguments) != 2:
        return None
    left, right = (_strip_outer_parens(value) for value in arguments)
    rate_of = re.compile(r"^rateof\s*\(\s*([A-Za-z_][A-Za-z0-9_]*)\s*\)$", re.I)
    left_match, right_match = rate_of.fullmatch(left), rate_of.fullmatch(right)
    if left_match is not None:
        return left_match.group(1), operator, right
    if right_match is not None:
        # ``constant <op> rateOf(state)`` reads around the state without
        # changing which way the comparison points.
        return right_match.group(1), _REVERSED_COMPARISON_OPERATOR[operator], left
    return None


def _parse_scaled_state_threshold(
    trigger: str,
    resolve_scale: Optional[Callable[[str], Optional[float]]] = None,
) -> Optional[Tuple[str, str, str, str]]:
    """Parse a comparison of one state times a constant expression."""

    comparison = _match_comparison_call(trigger)
    if comparison is None:
        return None
    operator, arguments_text = comparison
    arguments = _split_arguments(arguments_text)
    if arguments is None or len(arguments) != 2:
        return None
    left, right = (_strip_outer_parens(value) for value in arguments)

    def parse_scaled(value: str) -> List[Tuple[str, str]]:
        expression = _strip_outer_parens(value)
        try:
            parsed = ast.parse(expression, mode="eval").body
        except (TypeError, ValueError, SyntaxError):
            return []
        names = sorted(
            {
                node.id
                for node in ast.walk(parsed)
                if isinstance(node, ast.Name)
                and not any(
                    isinstance(parent, ast.Call) and parent.func is node
                    for parent in ast.walk(parsed)
                )
            }
        )

        def decompose(
            node: ast.AST, identifier: str
        ) -> Optional[Tuple[Optional[str], Optional[str]]]:
            """Return constant and linear terms; reject offsets/nonlinear forms."""
            if not any(
                isinstance(child, ast.Name) and child.id == identifier
                for child in ast.walk(node)
            ):
                return ast.unparse(node), None
            if isinstance(node, ast.Name) and node.id == identifier:
                return None, "1"
            if isinstance(node, ast.UnaryOp) and isinstance(
                node.op, (ast.UAdd, ast.USub)
            ):
                value = decompose(node.operand, identifier)
                if value is None:
                    return None
                sign = "-" if isinstance(node.op, ast.USub) else "+"
                return (
                    f"({sign}{value[0]})" if value[0] is not None else None,
                    f"({sign}{value[1]})" if value[1] is not None else None,
                )
            if isinstance(node, ast.BinOp):
                left_term = decompose(node.left, identifier)
                right_term = decompose(node.right, identifier)
                if left_term is None or right_term is None:
                    return None
                left_constant, left_linear = left_term
                right_constant, right_linear = right_term
                if isinstance(node.op, (ast.Add, ast.Sub)):
                    if left_linear is not None or right_linear is not None:
                        if left_constant is not None or right_constant is not None:
                            return None
                        operator = "+" if isinstance(node.op, ast.Add) else "-"
                        return None, f"({left_linear}) {operator} ({right_linear})"
                    return ast.unparse(node), None
                if isinstance(node.op, ast.Mult):
                    if left_linear is not None and right_linear is not None:
                        return None
                    if left_linear is not None:
                        return None, f"({left_linear}) * ({right_constant})"
                    if right_linear is not None:
                        return None, f"({left_constant}) * ({right_linear})"
                    return ast.unparse(node), None
                if isinstance(node.op, ast.Div):
                    if right_linear is not None:
                        return None
                    if left_linear is not None:
                        return None, f"({left_linear}) / ({right_constant})"
                    return ast.unparse(node), None
                if isinstance(node.op, ast.Pow) and right_linear is None:
                    try:
                        power = float(right_constant or "nan")
                    except ValueError:
                        return None
                    if power == 1 and left_linear is not None:
                        return None, left_linear
                    if left_linear is None:
                        return ast.unparse(node), None
            return None

        candidates = []
        for identifier in names:
            result = decompose(parsed, identifier)
            if result is None or result[0] is not None or result[1] is None:
                continue
            candidates.append((identifier, result[1]))
        if resolve_scale is not None:
            candidates = [
                candidate
                for candidate in candidates
                if (value := resolve_scale(candidate[1])) is not None
                and math.isfinite(value)
                and value != 0
            ]
        return candidates

    left_scaled = parse_scaled(left)
    if left_scaled:
        identifier, scale = left_scaled[0]
        return identifier, operator, right, scale
    right_scaled = parse_scaled(right)
    if right_scaled:
        identifier, scale = right_scaled[0]
        return identifier, _REVERSED_COMPARISON_OPERATOR[operator], left, scale
    return None


def _parse_periodic_reset_trigger(
    trigger: str,
) -> Optional[Tuple[str, str, str]]:
    """Parse ``time - reset >= interval`` with one reset symbol."""

    comparison = _match_comparison_call(trigger)
    if comparison is None or comparison[0] not in {"gt", "geq"}:
        return None
    operator, arguments_text = comparison
    arguments = _split_arguments(arguments_text)
    if arguments is None or len(arguments) != 2:
        return None
    elapsed, interval = (_strip_outer_parens(value) for value in arguments)
    elapsed_match = re.fullmatch(
        r"(?:minus|subtract)\s*\(\s*time\s*,\s*" r"([A-Za-z_][A-Za-z0-9_]*)\s*\)",
        elapsed,
        re.IGNORECASE,
    )
    if elapsed_match is None:
        elapsed_match = re.fullmatch(
            r"time\s*-\s*([A-Za-z_][A-Za-z0-9_]*)", elapsed, re.IGNORECASE
        )
    return (elapsed_match.group(1), operator, interval) if elapsed_match else None


def _event_assignment(assignment: object) -> Tuple[str, str]:
    if isinstance(assignment, Mapping):
        return str(assignment.get("variable", "")), str(assignment.get("math", ""))
    if isinstance(assignment, (tuple, list)) and len(assignment) >= 2:
        return str(assignment[0]), str(assignment[1])
    return "", ""


def _format_number(value: float) -> str:
    if float(value).is_integer():
        return str(int(value))
    return str(float(f"{value:.12g}"))


def _quadratic_state_at_time(
    initial: float, quadratic: float, linear: float, constant: float, time: float
) -> Optional[float]:
    if time < 0 or not all(
        math.isfinite(value) for value in (initial, quadratic, linear, constant, time)
    ):
        return None
    if time == 0:
        return initial
    scale = max(1.0, abs(quadratic), abs(linear), abs(constant))
    if abs(quadratic) <= 1e-14 * scale:
        if abs(linear) <= 1e-14 * scale:
            value = initial + constant * time
            return value if math.isfinite(value) else None
        equilibrium = -constant / linear
        try:
            value = equilibrium + (initial - equilibrium) * math.exp(linear * time)
        except OverflowError:
            return None
        return value if math.isfinite(value) else None
    discriminant = linear * linear - 4.0 * quadratic * constant
    tolerance = 1e-14 * max(1.0, linear * linear, abs(4.0 * quadratic * constant))
    if not (math.isfinite(discriminant) and math.isfinite(tolerance)):
        return None
    if discriminant > tolerance:
        root = math.sqrt(discriminant)
        if linear >= 0.0:
            denom_q = -linear - root
            second = denom_q / (2.0 * quadratic)
            first = (2.0 * constant) / denom_q
        else:
            denom_q = -linear + root
            first = denom_q / (2.0 * quadratic)
            second = (2.0 * constant) / denom_q
        if not (math.isfinite(first) and math.isfinite(second)):
            return None
        if abs(initial - first) <= 1e-14 * max(abs(initial), abs(first)) or abs(
            initial - second
        ) <= 1e-14 * max(abs(initial), abs(second)):
            return initial
        initial_ratio = (initial - first) / (initial - second)
        blows_up = 0.0 < initial_ratio < 1.0
        try:
            ratio = initial_ratio * math.exp(root * time)
        except OverflowError:
            return None if blows_up else second
        if not math.isfinite(ratio):
            return None if blows_up else second
        if blows_up and ratio >= 1.0 - 1e-14:
            return None
        denominator = ratio - 1.0
        if abs(denominator) <= 1e-14:
            return None
        value = (ratio * second - first) / denominator
    elif discriminant < -tolerance:
        root = math.sqrt(-discriminant)
        angle = math.atan((2.0 * quadratic * initial + linear) / root)
        angle += root * time / 2.0
        if angle >= math.pi / 2.0:
            return None
        value = (root * math.tan(angle) - linear) / (2.0 * quadratic)
    else:
        repeated = -linear / (2.0 * quadratic)
        delta = initial - repeated
        if delta == 0:
            return initial
        denominator = 1.0 - quadratic * delta * time
        if denominator <= 1e-14:
            return None
        value = repeated + delta / denominator
    return value if math.isfinite(value) else None


def _quadratic_crossing_time(
    initial: float,
    target: float,
    quadratic: float,
    linear: float,
    constant: float,
) -> Optional[float]:
    if not all(
        math.isfinite(value) for value in (initial, target, quadratic, linear, constant)
    ):
        return None
    if initial == target:
        return 0.0
    scale = max(1.0, abs(quadratic), abs(linear), abs(constant))
    if abs(quadratic) <= 1e-14 * scale:
        if abs(linear) <= 1e-14 * scale:
            return (target - initial) / constant if constant else None
        initial_derivative = linear * initial + constant
        if initial_derivative == 0:
            return None
        ratio = (target + constant / linear) / (initial + constant / linear)
        if ratio <= 0:
            return None
        time = math.log(ratio) / linear
    else:
        discriminant = linear * linear - 4.0 * quadratic * constant
        tolerance = 1e-14 * max(1.0, linear * linear, abs(4.0 * quadratic * constant))
        if not (math.isfinite(discriminant) and math.isfinite(tolerance)):
            return None
        if discriminant > tolerance:
            root = math.sqrt(discriminant)
            if linear >= 0.0:
                denom_q = -linear - root
                second = denom_q / (2.0 * quadratic)
                first = (2.0 * constant) / denom_q
            else:
                denom_q = -linear + root
                first = denom_q / (2.0 * quadratic)
                second = (2.0 * constant) / denom_q
            if not (math.isfinite(first) and math.isfinite(second)):
                return None
            if (
                target == first
                or target == second
                or initial == first
                or initial == second
            ):
                return None
            initial_ratio = (initial - first) / (initial - second)
            target_ratio = (target - first) / (target - second)
            if 0.0 < initial_ratio < 1.0 and target_ratio >= 1.0:
                return None
            ratio = target_ratio / initial_ratio if initial_ratio else -1.0
            if ratio <= 0 or not math.isfinite(ratio):
                return None
            time = math.log(ratio) / root
        elif discriminant < -tolerance:
            root = math.sqrt(-discriminant)
            initial_angle = math.atan((2.0 * quadratic * initial + linear) / root)
            target_angle = math.atan((2.0 * quadratic * target + linear) / root)
            time = 2.0 * (target_angle - initial_angle) / root
        else:
            repeated = -linear / (2.0 * quadratic)
            initial_delta = initial - repeated
            target_delta = target - repeated
            if initial_delta == 0 or target_delta == 0:
                return None
            if initial_delta * target_delta <= 0.0:
                return None
            time = (1.0 / initial_delta - 1.0 / target_delta) / quadratic
    return time if math.isfinite(time) and time >= 0 else None


def _render_set(kind: str, target: str, value: float) -> str:
    if kind == "volume":
        return f'setVolume({{target=>"{target}", value=>{_format_number(value)}}})'
    command = {
        # BNGL's ``setConcentration`` assigns a species' substance amount,
        # which is how a rate-ruled compartment's size state is updated.
        "conc": "setConcentration",
        "amount": "setConcentration",
        "param": "setParameter",
    }.get(kind)
    if command is None:
        raise ValueError(f"unsupported event assignment kind: {kind}")
    return f'{command}("{target}", "{_format_number(value)}")'


def _assignment_action(
    context: EventTranslationContext,
    variable: str,
    event: SBMLEvent,
    time: float,
    value: float,
    pattern: Optional[str],
) -> Optional[Tuple[str, str, float]]:
    """Return the scheduled action that applies one SBML assignment value.

    An SBML assignment sets the assigned symbol's *value*.  For a species
    whose identifier denotes a concentration (``hasOnlySubstanceUnits="false"``)
    that value is a concentration and the species' amount is the assigned value
    times the size of the species' compartment (SBML Level 3 Version 2 Core,
    Sec. 4.6.5 and Sec. 4.6.8).  BNGL keeps the amount as the species' state
    and ``setConcentration`` assigns that state (BNG2 writes the species'
    ``Concentrations`` entry, which is the amount), so the conversion belongs
    to the lowering rather than to the action.  When the compartment volume at
    ``time`` cannot be resolved statically, returns ``None`` so the caller
    routes the event to the native event runtime rather than silently dropping
    volume scaling.

    A parameter that carries a rate rule is a *derived* quantity: the rule
    determines its rate of change for the whole simulation (Sec. 4.9.4
    "RateRule"), and an event assignment sets the parameter's *value*
    (Sec. 4.12.5 "EventAssignment"), from which the rule then continues.  The
    generated model keeps that value in a state species whose amount is the
    parameter's value, so the assignment has to reach that state and not the
    parameter, whose value the rule owns.
    """

    if pattern is None:
        state_pattern = context.resolve_rate_rule_state_pattern(variable)
        if state_pattern is not None:
            # The state species' amount is the parameter's value, so the
            # assigned value needs no volume conversion.
            return ("conc", state_pattern, value)
        return ("param", standardize_name(variable), value)
    volume = context.resolve_species_concentration_volume(variable, event, time)
    if volume is None:
        return None
    amount = value * volume
    return ("conc", pattern, amount)


def _render_sets(sets: Sequence[Tuple[str, str, float]]) -> List[str]:
    lines: List[str] = []
    for kind, target, value in sets:
        lines.append(_render_set(kind, target, value))
        if kind == "volume":
            # The importer uses this parameter for concentration conversion
            # and volume-scaled reaction laws. Keep it in sync with the
            # simulator's compartment size after a scheduled volume change.
            lines.append(
                f'setParameter("__compartment_{target}__", '
                f'"{_format_number(value)}")'
            )
    return lines


def _native_state_target(
    identifier: str, context: EventTranslationContext
) -> Optional[NativeStateTarget]:
    """Return the BNGL state that an SBML identifier names, if any."""
    text = str(identifier or "").strip()
    if not text or not re.fullmatch(r"[A-Za-z_][A-Za-z0-9_]*", text):
        return None
    return context.resolve_native_state(text)


def _native_static_text(
    expression: str, context: EventTranslationContext
) -> Optional[str]:
    """Return the BNGL text of a static SBML expression, or ``None``.

    A static side of a trigger may not reference any dynamic state: the
    native runtime classifies the crossing by the sign of the difference
    between the two sides, so both sides have to be continuous functions of
    the model state, and a mixed expression hides that classification.
    """
    expanded = context.expand_functions(str(expression or "").strip())
    if not expanded:
        return None
    runs = list(_expression_id_runs(expanded))
    if any(
        context.resolve_native_state(run) is not None
        or _is_sbml_time_symbol(run, context)
        for run in runs
    ):
        return None
    replacements: dict[str, str] = {}
    for run in runs:
        if context.is_compile_time_constant(run):
            continue
        constant_value = context.resolve_constant(run)
        if constant_value is not None and math.isfinite(constant_value):
            replacements[run] = _format_number(constant_value)
            continue
        folded = _native_fold_term_text(expanded, context)
        if folded is not None and math.isfinite(folded):
            return _format_number(folded)
        return None
    if replacements:
        for run, literal in sorted(
            replacements.items(), key=lambda item: -len(item[0])
        ):
            expanded = re.sub(rf"\b{re.escape(run)}\b", literal, expanded)
    return expanded


def _is_sbml_time_symbol(
    identifier: str, context: Optional[EventTranslationContext] = None
) -> bool:
    """Return True iff *identifier* denotes SBML simulation clock ``time``.

    In the atomizer IR, the SBML ``time`` csymbol is normalized to exact
    lowercase ``"time"`` (never ``"t"`` or ``"T"``), and any user entity
    named ``"time"`` is already renamed by the parser.  We also verify that
    *identifier* does not resolve to a model entity in *context*.
    """
    if identifier == "__sbml_time_csymbol__":
        return True
    if identifier != "time":
        return False
    if context is not None:
        if (
            context.resolve_native_state(identifier) is not None
            or context.is_param(identifier)
            or context.resolve_static_compartment_volume(identifier) is not None
            or context.resolve_constant(identifier) is not None
            or context.resolve_native_assignment_function(identifier) is not None
            or context.resolve_assignment_rule_expression(identifier) is not None
            or context.resolve_explicit_rate_rule_expression(identifier) is not None
        ):
            return False
    return True


def _native_continuous_expression(
    expression: str,
    context: EventTranslationContext,
    *,
    allow_delay: bool = False,
    allow_nonroot_calls: bool = True,
    _visited: Optional[Set[str]] = None,
) -> Optional[Tuple[str, bool, bool]]:
    """Render a continuous SBML expression over native state and constants."""
    expanded = context.expand_functions(str(expression or "").strip())
    # SBML's ``^`` denotes power; Python parses it as low-precedence XOR.
    # Normalize before building the AST so the emitted expression keeps the
    # source MathML grouping (for example, ``(x - a)^2 / a``).
    expanded = expanded.replace("^", "**")
    if not expanded:
        return None
    try:
        tree = ast.parse(expanded, mode="eval")
    except (TypeError, ValueError, SyntaxError):
        return None
    has_state = False
    has_time = False

    class Render(ast.NodeTransformer):
        def visit_Name(self, node: ast.Name) -> ast.AST:
            nonlocal has_state, has_time
            if _is_sbml_time_symbol(node.id, context):
                has_time = True
                return ast.copy_location(ast.Name(id="time", ctx=ast.Load()), node)
            target = context.resolve_native_state(node.id)
            if target is not None:
                has_state = True
                rendered = target.observable
                if target.volume_observable:
                    rendered = f"({rendered} / {target.volume_observable})"
                elif target.amount_factor != 1.0:
                    rendered = f"({rendered} / {_format_number(target.amount_factor)})"
                return ast.copy_location(ast.parse(rendered, mode="eval").body, node)
            volume = context.resolve_static_compartment_volume(node.id)
            if volume is not None:
                return ast.copy_location(ast.Constant(value=volume), node)
            if context.is_compile_time_constant(node.id):
                return ast.copy_location(
                    ast.Name(id=standardize_name(node.id), ctx=ast.Load()), node
                )
            constant_value = context.resolve_constant(node.id)
            if constant_value is not None and math.isfinite(constant_value):
                return ast.copy_location(ast.Constant(value=constant_value), node)
            assignment_fn = context.resolve_native_assignment_function(node.id)
            if assignment_fn is not None:
                if assignment_fn.endswith("()"):
                    assign_expr = context.resolve_assignment_rule_expression(node.id)
                    if assign_expr is not None:
                        visited = _visited or set()
                        if node.id in visited:
                            raise ValueError(f"cyclic assignment rule {node.id}")
                        inlined = _native_continuous_expression(
                            assign_expr,
                            context,
                            allow_delay=allow_delay,
                            allow_nonroot_calls=allow_nonroot_calls,
                            _visited=visited | {node.id},
                        )
                        if inlined is None:
                            raise ValueError(f"unsupported assignment rule {node.id}")
                        if inlined[1]:
                            has_state = True
                        if inlined[2]:
                            has_time = True
                        return ast.copy_location(
                            ast.parse(assignment_fn, mode="eval").body,
                            node,
                        )
                has_state = True
                return ast.copy_location(
                    ast.parse(assignment_fn, mode="eval").body,
                    node,
                )
            raise ValueError(f"non-static identifier {node.id}")

        def visit_BinOp(self, node: ast.BinOp) -> ast.AST:
            node.left = self.visit(node.left)
            node.right = self.visit(node.right)
            if not allow_nonroot_calls and isinstance(node.op, ast.Pow):
                # Trigger root surfaces only support reciprocal power (^-1) or
                # purely static powers (handled outside dynamic comparisons).
                is_neg_one = (
                    isinstance(node.right, ast.UnaryOp)
                    and isinstance(node.right.op, ast.USub)
                    and isinstance(node.right.operand, ast.Constant)
                    and node.right.operand.value == 1
                ) or (isinstance(node.right, ast.Constant) and node.right.value == -1)
                if not is_neg_one:
                    raise ValueError("unsupported power in continuous trigger")
            return node

        def visit_Call(self, node: ast.Call) -> ast.AST:
            nonlocal has_state
            if not isinstance(node.func, ast.Name):
                raise ValueError("unsupported continuous trigger function")
            func_id = node.func.id.lower()
            if func_id == "delay":
                if not allow_delay or len(node.args) != 2:
                    raise ValueError("unsupported continuous delay call")
                has_state = True
                node.args = [self.visit(argument) for argument in node.args]
                return node
            allowed = (
                {"abs", "floor", "min", "max"}
                if (allow_nonroot_calls or _visited is None)
                else set()
            )
            if func_id not in allowed:
                raise ValueError("unsupported continuous trigger function")
            node.args = [self.visit(argument) for argument in node.args]
            if func_id in {"min", "max"}:
                return _lower_continuous_minmax_ast(func_id, node.args, node)
            return node

    try:
        tree = Render().visit(tree)
        ast.fix_missing_locations(tree)
        rendered = ast.unparse(tree.body)
    except (TypeError, ValueError, SyntaxError):
        return None
    if _visited is None and not has_state and not has_time:
        return None
    return rendered, has_state, has_time


def _lower_continuous_minmax_ast(
    func_id: str, args: Sequence[ast.AST], node: ast.AST
) -> ast.AST:
    """Lower n-ary ``min``/``max`` to continuous ``abs`` arithmetic for C++ events."""

    if not args:
        raise ValueError(f"{func_id} requires at least one argument")
    result = args[0]
    for argument in args[1:]:
        a = copy.deepcopy(result)
        b = copy.deepcopy(argument)
        sum_ab = ast.BinOp(left=a, op=ast.Add(), right=b)
        diff_ab = ast.Call(
            func=ast.Name(id="abs", ctx=ast.Load()),
            args=[
                ast.BinOp(left=copy.deepcopy(a), op=ast.Sub(), right=copy.deepcopy(b))
            ],
            keywords=[],
        )
        combined = ast.BinOp(
            left=sum_ab,
            op=ast.Sub() if func_id == "min" else ast.Add(),
            right=diff_ab,
        )
        result = ast.copy_location(
            ast.BinOp(left=ast.Constant(value=0.5), op=ast.Mult(), right=combined),
            node,
        )
    return result


def _lower_piecewise_minmax_ast(
    func_id: str, args: Sequence[ast.AST], node: ast.AST
) -> ast.AST:
    """Lower n-ary ``min``/``max`` to nested ``if`` expressions for assignments."""

    if not args:
        raise ValueError(f"{func_id} requires at least one argument")
    cmp_name = "leq" if func_id == "min" else "geq"
    result = args[0]
    for argument in args[1:]:
        a = copy.deepcopy(result)
        b = copy.deepcopy(argument)
        cond = ast.Call(
            func=ast.Name(id=cmp_name, ctx=ast.Load()),
            args=[a, b],
            keywords=[],
        )
        result = ast.copy_location(
            ast.Call(
                func=ast.Name(id="_bng_if_", ctx=ast.Load()),
                args=[cond, copy.deepcopy(a), copy.deepcopy(b)],
                keywords=[],
            ),
            node,
        )
    return result


# SBML calls whose names are Python keywords, renamed while the value is
# parsed as a Python expression.
_NATIVE_VALUE_KEYWORD_CALLS = {
    "if": "_bng_if_",
    "and": "_bng_and_",
    "or": "_bng_or_",
    "not": "_bng_not_",
}
_NATIVE_VALUE_CALLS = {
    "abs",
    "floor",
    "min",
    "max",
    "piecewise_undefined",
    "quotient",
    "rem",
    "sqrt",
    "ln",
    "root",
    "delay",
    "gt",
    "lt",
    "geq",
    "leq",
    "eq",
    "neq",
    *_NATIVE_VALUE_KEYWORD_CALLS.values(),
}


def _native_piecewise_value_expression(
    expression: str, context: EventTranslationContext
) -> Optional[Tuple[str, bool, bool]]:
    """Render an assignment value that holds an SBML piecewise or sqrt/ln.

    The value is written over native state and constants as in
    ``_native_continuous_expression``, then the SBML comparison and logic
    calls become BNGL operators exactly as the writer renders a function.
    Only an assignment value uses this: a trigger needs a continuous
    surface for the root finder.
    """

    expanded = context.expand_functions(str(expression or "").strip())
    if not expanded:
        return None
    for keyword, placeholder in _NATIVE_VALUE_KEYWORD_CALLS.items():
        expanded = re.sub(rf"\b{keyword}\s*\(", f"{placeholder}(", expanded)
    expanded = expanded.replace("^", "**")
    try:
        tree = ast.parse(expanded, mode="eval")
    except (TypeError, ValueError, SyntaxError):
        return None
    has_state = False
    has_time = False

    class Render(ast.NodeTransformer):
        def visit_Name(self, node: ast.Name) -> ast.AST:
            nonlocal has_state, has_time
            if _is_sbml_time_symbol(node.id, context):
                has_time = True
                return ast.copy_location(ast.Name(id="time", ctx=ast.Load()), node)
            target = context.resolve_native_state(node.id)
            if target is not None:
                has_state = True
                rendered = target.observable
                if target.volume_observable:
                    rendered = f"({rendered} / {target.volume_observable})"
                elif target.amount_factor != 1.0:
                    rendered = f"({rendered} / {_format_number(target.amount_factor)})"
                return ast.copy_location(ast.parse(rendered, mode="eval").body, node)
            volume = context.resolve_static_compartment_volume(node.id)
            if volume is not None:
                return ast.copy_location(ast.Constant(value=volume), node)
            if context.is_compile_time_constant(node.id):
                return ast.copy_location(
                    ast.Name(id=standardize_name(node.id), ctx=ast.Load()), node
                )
            constant_value = context.resolve_constant(node.id)
            if constant_value is not None and math.isfinite(constant_value):
                return ast.copy_location(ast.Constant(value=constant_value), node)
            assignment_fn = context.resolve_native_assignment_function(node.id)
            if assignment_fn is not None:
                has_state = True
                return ast.copy_location(
                    ast.parse(assignment_fn, mode="eval").body,
                    node,
                )
            raise ValueError(f"non-static identifier {node.id}")

        def visit_Call(self, node: ast.Call) -> ast.AST:
            if (
                not isinstance(node.func, ast.Name)
                or node.func.id not in _NATIVE_VALUE_CALLS
            ):
                raise ValueError("unsupported native assignment function")
            node.args = [self.visit(argument) for argument in node.args]
            if (
                node.func.id == "root"
                and len(node.args) == 2
                and isinstance(node.args[0], ast.Constant)
                and node.args[0].value == 2
            ):
                return ast.copy_location(
                    ast.Call(
                        func=ast.Name(id="sqrt", ctx=ast.Load()),
                        args=[node.args[1]],
                        keywords=[],
                    ),
                    node,
                )
            if node.func.id == "root":
                raise ValueError("unsupported native assignment function")
            if node.func.id in {"min", "max"}:
                return _lower_piecewise_minmax_ast(node.func.id, node.args, node)
            return node

    try:
        tree = Render().visit(tree)
        ast.fix_missing_locations(tree)
        rendered = ast.unparse(tree.body)
    except (TypeError, ValueError, SyntaxError):
        return None
    if not has_state and not has_time:
        return None
    for keyword, placeholder in _NATIVE_VALUE_KEYWORD_CALLS.items():
        rendered = rendered.replace(f"{placeholder}(", f"{keyword}(")
    from .writer import convert_math_expression

    return convert_math_expression(rendered.replace("**", "^")), has_state, has_time


_COMPARISON_COMPLEMENTS = {
    "gt": "leq",
    "lt": "geq",
    "geq": "lt",
    "leq": "gt",
    "eq": "neq",
    "neq": "eq",
}


def complement_negated_comparison(trigger: str) -> str:
    """Rewrite ``not(cmp(a, b))`` as the complementary comparison.

    ``not(gt(a, b))`` holds exactly when ``leq(a, b)`` holds for real
    values, so an SBML trigger written with ``not`` becomes the comparison
    the event lowering recognizes.  Any other text is returned unchanged.
    """

    text = str(trigger or "").strip()
    match = re.fullmatch(r"not\s*\((.*)\)", text, re.S)
    if match is None:
        return trigger
    inner = match.group(1).strip()
    depth = 0
    for character in inner:
        depth += {"(": 1, ")": -1}.get(character, 0)
        if depth < 0:
            # The outer parentheses do not enclose the whole trigger.
            return trigger
    if depth != 0:
        return trigger
    comparison = _match_comparison_call(inner) or _match_equality_call(inner)
    if comparison is None:
        return trigger
    operator, arguments_text = comparison
    if operator not in _COMPARISON_COMPLEMENTS:
        return trigger
    arguments = _split_arguments(arguments_text)
    if arguments is None or len(arguments) != 2:
        return trigger
    # The match must cover the whole inner text, so a trigger such as
    # not(gt(a, b)) && c is not rewritten.
    if inner != f"{operator}({arguments_text})":
        return trigger
    return f"{_COMPARISON_COMPLEMENTS[operator]}({arguments_text})"


def _extract_affine_time(
    expression: str, context: EventTranslationContext
) -> Optional[Tuple[float, float]]:
    """Return ``(slope, offset)`` for ``slope * time + offset`` when ``slope != 0``."""

    expanded = context.expand_functions(str(expression or "").strip()).replace(
        "^", "**"
    )
    if not expanded:
        return None
    try:
        tree = ast.parse(expanded, mode="eval").body
    except (TypeError, ValueError, SyntaxError):
        return None

    def eval_affine(node: ast.AST) -> Optional[Tuple[float, float]]:
        if isinstance(node, ast.Constant) and isinstance(node.value, (int, float)):
            val = float(node.value)
            return (0.0, val) if math.isfinite(val) else None
        if isinstance(node, ast.Name):
            if _is_sbml_time_symbol(node.id, context):
                return (1.0, 0.0)
            if (
                context.resolve_native_state(node.id) is not None
                or context.resolve_native_assignment_function(node.id) is not None
                or context.resolve_explicit_rate_rule_expression(node.id) is not None
            ):
                return None
            folded = _native_fold_term_text(node.id, context)
            if folded is not None and math.isfinite(folded):
                return (0.0, float(folded))
            return None
        if isinstance(node, ast.UnaryOp):
            inner = eval_affine(node.operand)
            if inner is None:
                return None
            if isinstance(node.op, ast.UAdd):
                return inner
            if isinstance(node.op, ast.USub):
                return (-inner[0], -inner[1])
            return None
        if isinstance(node, ast.BinOp):
            left = eval_affine(node.left)
            right = eval_affine(node.right)
            if left is None or right is None:
                return None
            a1, b1 = left
            a2, b2 = right
            if isinstance(node.op, ast.Add):
                res = (a1 + a2, b1 + b2)
            elif isinstance(node.op, ast.Sub):
                res = (a1 - a2, b1 - b2)
            elif isinstance(node.op, ast.Mult):
                if a1 != 0.0 and a2 != 0.0:
                    return None
                if a1 == 0.0:
                    res = (b1 * a2, b1 * b2)
                else:
                    res = (a1 * b2, b1 * b2)
            elif isinstance(node.op, ast.Div):
                if a2 != 0.0 or b2 == 0.0:
                    return None
                res = (a1 / b2, b1 / b2)
            else:
                return None
            if math.isfinite(res[0]) and math.isfinite(res[1]):
                return res
            return None
        return None

    parsed = eval_affine(tree)
    if parsed is None or parsed[0] == 0.0:
        return None
    return parsed


def _native_time_against_static(
    left_text: str, right_text: str, context: EventTranslationContext
) -> bool:
    """True when one side is affine in time and the other a static value.

    Time increases at rate one, so affine time comparisons cross their
    threshold transversally: a non-strict comparison of affine time against a
    static value has no tangential contact, and its rising edge is the root of
    ``a * time + b - c``.
    """

    def is_time_affine(text: str) -> bool:
        stripped = _strip_outer_parens(text).strip()
        if _is_sbml_time_symbol(stripped, context):
            return True
        return _extract_affine_time(stripped, context) is not None

    if context.scheduled_events_present:
        # The other events are scheduled actions, which split the run into
        # phases at fixed times; a native fixed-time trigger at a phase
        # boundary has no defined order relative to them.
        return False
    if is_time_affine(left_text):
        return (
            _native_static_text(right_text, context) is not None
            or _native_fold_term_text(right_text, context) is not None
        )
    if is_time_affine(right_text):
        return (
            _native_static_text(left_text, context) is not None
            or _native_fold_term_text(left_text, context) is not None
        )
    return False


def _native_time_minus_state_comparison(
    left_text: str,
    right_text: str,
    symbol: str,
    context: EventTranslationContext,
) -> Optional[str]:
    """Rewrite ``time - state OP constant`` as a moving time threshold."""
    try:
        left = ast.parse(context.expand_functions(left_text), mode="eval").body
    except (TypeError, ValueError, SyntaxError):
        return None
    if not (
        isinstance(left, ast.BinOp)
        and isinstance(left.op, ast.Sub)
        and isinstance(left.left, ast.Name)
        and _is_sbml_time_symbol(left.left.id, context)
        and isinstance(left.right, ast.Name)
    ):
        return None
    target = context.resolve_native_state(left.right.id)
    threshold = _native_static_text(right_text, context)
    if target is None or threshold is None:
        return None
    state_text = target.observable
    if target.amount_factor != 1.0:
        state_text = f"({state_text} / {_format_number(target.amount_factor)})"
    threshold_text = (
        threshold
        if re.fullmatch(
            r"(?:[-+]?(?:\d+(?:\.\d*)?|\.\d+)(?:[eE][-+]?\d+)?|[A-Za-z_][A-Za-z0-9_]*)",
            threshold,
        )
        else f"({threshold})"
    )
    return f"time {symbol} {state_text} + {threshold_text}"


def _native_state_minus_time_comparison(
    left_text: str,
    right_text: str,
    operator: str,
    context: EventTranslationContext,
) -> Optional[str]:
    """Rewrite ``state - time OP constant`` as a moving time threshold.

    ``state - time <= c`` holds exactly when ``time >= state - c``.  Reversing
    the subtraction turns the SBML form into the native trigger orientation,
    so the runtime locates the same rising edge with its existing root finder.
    Only a single state symbol minus the clock is accepted: a general
    expression could reverse its derivative and make the non-strict edge
    ambiguous.
    """
    flipped = {">": "<", ">=": "<=", "<": ">", "<=": ">="}.get(operator)
    if flipped is None:
        return None
    try:
        left = ast.parse(context.expand_functions(left_text), mode="eval").body
    except (TypeError, ValueError, SyntaxError):
        return None
    if not (
        isinstance(left, ast.BinOp)
        and isinstance(left.op, ast.Sub)
        and isinstance(left.left, ast.Name)
        and isinstance(left.right, ast.Name)
        and _is_sbml_time_symbol(left.right.id, context)
    ):
        return None
    target = context.resolve_native_state(left.left.id)
    threshold = _native_static_text(right_text, context)
    if target is None or threshold is None:
        return None
    state_text = target.observable
    if target.amount_factor != 1.0:
        state_text = f"({state_text} / {_format_number(target.amount_factor)})"
    return f"time {flipped} {state_text} - ({threshold})"


def _native_scaled_static(
    expression: str, factor: float, context: EventTranslationContext
) -> Optional[str]:
    """Scale a static SBML side into the units of a stateful side."""
    static = _native_static_text(expression, context)
    if static is None:
        return None
    if factor == 1.0:
        return static
    return f"({_format_number(factor)} * ({static}))"


def _extract_time_only_piecewise_branches(
    node: ast.AST, context: EventTranslationContext
) -> Optional[Tuple[List[Tuple[Optional[float], Optional[float], float]], Set[float]]]:
    """Extract constant slopes on time intervals from nested piecewise/if ASTs.

    Returns ``(intervals, breakpoints)`` where each interval is
    ``(t_min_exclusive_or_inclusive, t_max_exclusive_or_inclusive, slope)``
    with unbounded endpoints represented as ``None``, or ``None`` if the
    expression is not purely piecewise-constant over ``time``.
    """

    def _time_threshold_condition(
        cond: ast.AST,
    ) -> Optional[Tuple[str, float]]:
        # Handle ``lt(time, T)`` / ``leq(time, T)`` / ``gt(time, T)`` / ``geq(time, T)``
        if isinstance(cond, ast.Call) and isinstance(cond.func, ast.Name):
            op = cond.func.id.lower()
            if op in {"lt", "leq", "gt", "geq"} and len(cond.args) == 2:
                left, right = cond.args
                if isinstance(left, ast.Name) and _is_sbml_time_symbol(
                    left.id, context
                ):
                    val = _native_fold_term(right, context)
                    if val is not None and math.isfinite(val):
                        return op, float(val)
                if isinstance(right, ast.Name) and _is_sbml_time_symbol(
                    right.id, context
                ):
                    val = _native_fold_term(left, context)
                    if val is not None and math.isfinite(val):
                        flipped = {"lt": "gt", "leq": "geq", "gt": "lt", "geq": "leq"}[
                            op
                        ]
                        return flipped, float(val)
        if (
            isinstance(cond, ast.Compare)
            and len(cond.ops) == 1
            and len(cond.comparators) == 1
        ):
            op_map = {ast.Lt: "lt", ast.LtE: "leq", ast.Gt: "gt", ast.GtE: "geq"}
            op = op_map.get(type(cond.ops[0]))
            if op is not None:
                left, right = cond.left, cond.comparators[0]
                if isinstance(left, ast.Name) and _is_sbml_time_symbol(
                    left.id, context
                ):
                    val = _native_fold_term(right, context)
                    if val is not None and math.isfinite(val):
                        return op, float(val)
                if isinstance(right, ast.Name) and _is_sbml_time_symbol(
                    right.id, context
                ):
                    val = _native_fold_term(left, context)
                    if val is not None and math.isfinite(val):
                        flipped = {"lt": "gt", "leq": "geq", "gt": "lt", "geq": "leq"}[
                            op
                        ]
                        return flipped, float(val)
        return None

    def _collect(
        cur: ast.AST, lo: Optional[float], hi: Optional[float]
    ) -> Optional[
        Tuple[List[Tuple[Optional[float], Optional[float], float]], Set[float]]
    ]:
        if lo is not None and hi is not None and lo >= hi:
            return [], set()
        if (
            isinstance(cur, ast.Call)
            and isinstance(cur.func, ast.Name)
            and cur.func.id == "_bng_if_"
            and len(cur.args) == 3
        ):
            parsed_cond = _time_threshold_condition(cur.args[0])
            if parsed_cond is None:
                return None
            op, t_val = parsed_cond
            if op in {"lt", "leq"}:
                then_lo, then_hi = lo, min(hi, t_val) if hi is not None else t_val
                else_lo, else_hi = max(lo, t_val) if lo is not None else t_val, hi
            else:
                then_lo, then_hi = max(lo, t_val) if lo is not None else t_val, hi
                else_lo, else_hi = lo, min(hi, t_val) if hi is not None else t_val
            then_res = _collect(cur.args[1], then_lo, then_hi)
            else_res = _collect(cur.args[2], else_lo, else_hi)
            if then_res is None or else_res is None:
                return None
            bps = set(then_res[1]) | set(else_res[1])
            if t_val > 0.0:
                bps.add(t_val)
            return [*then_res[0], *else_res[0]], bps
        if (
            isinstance(cur, ast.Call)
            and isinstance(cur.func, ast.Name)
            and cur.func.id == "piecewise"
            and len(cur.args) >= 3
            and len(cur.args) % 2 == 1
        ):
            nested = cur.args[-1]
            for idx in range(len(cur.args) - 3, -1, -2):
                nested = ast.Call(
                    func=ast.Name(id="_bng_if_", ctx=ast.Load()),
                    args=[cur.args[idx + 1], cur.args[idx], nested],
                    keywords=[],
                )
            return _collect(nested, lo, hi)
        val = _native_fold_term(cur, context)
        if val is None or not math.isfinite(val):
            return None
        return [(lo, hi, float(val))], set()

    return _collect(node, 0.0, None)


def _native_piecewise_time_rate_crosses_transversally(
    identifier: str,
    threshold: float,
    event: SBMLEvent,
    context: EventTranslationContext,
) -> bool:
    """True when an explicit piecewise-constant time rateRule crosses threshold transversally."""
    rate_expr = context.resolve_explicit_rate_rule_expression(identifier)
    if not rate_expr or context.resolve_initial_value is None:
        return False
    initial = context.resolve_initial_value(identifier)
    if initial is None or not math.isfinite(float(initial)):
        return False
    expanded = context.expand_functions(str(rate_expr)).strip()
    if not expanded:
        return False
    rewritten = expanded.replace("^", "**")
    for keyword, placeholder in _NATIVE_VALUE_KEYWORD_CALLS.items():
        rewritten = re.sub(rf"\b{keyword}\s*\(", f"{placeholder}(", rewritten)
    try:
        tree = ast.parse(rewritten, mode="eval").body
    except (TypeError, ValueError, SyntaxError):
        return False
    extracted = _extract_time_only_piecewise_branches(tree, context)
    if extracted is None:
        return False
    intervals, breakpoints = extracted
    if len(intervals) < 2:
        return False
    # Every active branch slope must be nonzero so no plateau touches the threshold.
    for lo, hi, slope in intervals:
        if lo is not None and hi is not None and lo >= hi:
            continue
        if abs(slope) <= 1e-15:
            return False
    # Walk sorted positive breakpoints to verify the state value at every switch
    # point is strictly separated from the trigger threshold (no corner tangency).
    sorted_bps = sorted(t for t in breakpoints if t > 0.0)
    cur_t = 0.0
    cur_val = float(initial)
    for bp in sorted_bps:
        mid = 0.5 * (cur_t + bp)
        slope = next(
            (
                s
                for lo, hi, s in intervals
                if (lo is None or mid >= lo) and (hi is None or mid <= hi)
            ),
            None,
        )
        if slope is None:
            return False
        cur_val += slope * (bp - cur_t)
        cur_t = bp
        if abs(cur_val - float(threshold)) <= 1e-12:
            return False
    return True


def _native_state_is_monotone(
    identifier: str,
    event: SBMLEvent,
    context: EventTranslationContext,
    threshold: Optional[float] = None,
    _visited: Optional[Set[str]] = None,
) -> bool:
    """True when the state has a provably monotone trajectory.

    A non-strict comparison is also true at a tangential contact that leaves
    no sign change, so its rising edge is only a crossing when the state
    cannot reverse at the threshold.  A state whose trajectory is affine,
    exponential, or square-linear with a fixed sign has no such contact.
    """
    affine = context.resolve_affine_rate_for_event(identifier, event)
    if affine is not None:
        try:
            initial, slope = affine
        except (TypeError, ValueError):
            initial = slope = None
        if (
            initial is not None
            and slope is not None
            and math.isfinite(float(initial))
            and math.isfinite(float(slope))
        ):
            return True
    exponential = context.resolve_exponential_rate_for_event(identifier, event)
    if exponential is not None:
        try:
            initial, exponent = exponential
        except (TypeError, ValueError):
            initial = exponent = None
        if (
            initial is not None
            and exponent is not None
            and math.isfinite(float(initial))
            and math.isfinite(float(exponent))
        ):
            # y(t) = y0 * exp(r * t) has derivative y0 * r * exp(r * t), which
            # never changes sign for any finite (y0, r) — both growth and decay
            # are monotone and cross any threshold transversally.
            return True
    square_linear = context.resolve_square_linear_rate_for_event(identifier, event)
    if square_linear is not None:
        try:
            initial, squared_slope = square_linear
        except (TypeError, ValueError):
            initial = squared_slope = None
        if (
            initial is not None
            and squared_slope is not None
            and math.isfinite(float(initial))
            and math.isfinite(float(squared_slope))
        ):
            return float(squared_slope) >= 0.0
    explicit_rate = context.resolve_explicit_rate_rule_expression(identifier)
    if explicit_rate is not None:
        # dX/dt = a * X + b with finite constants a, b has solution whose derivative
        # is (a*X0 + b) * exp(a*t), so it never reverses sign between events.
        try:
            rate_ast = ast.parse(
                context.expand_functions(explicit_rate).replace("^", "**"), mode="eval"
            ).body
        except (TypeError, ValueError, SyntaxError):
            rate_ast = None
        if rate_ast is not None:
            ident_std = standardize_name(identifier)

            def _rate_linear(node: ast.AST) -> Optional[Tuple[float, float]]:
                if isinstance(node, ast.Constant) and isinstance(
                    node.value, (int, float)
                ):
                    v = float(node.value)
                    return (0.0, v) if math.isfinite(v) else None
                if isinstance(node, ast.Name):
                    if node.id == identifier or standardize_name(node.id) == ident_std:
                        return (1.0, 0.0)
                    v = _native_fold_term_text(node.id, context)
                    if v is not None and math.isfinite(v):
                        return (0.0, float(v))
                    return None
                if isinstance(node, ast.UnaryOp):
                    inner = _rate_linear(node.operand)
                    if inner is None:
                        return None
                    if isinstance(node.op, ast.UAdd):
                        return inner
                    if isinstance(node.op, ast.USub):
                        return (-inner[0], -inner[1])
                    return None
                if isinstance(node, ast.BinOp):
                    l = _rate_linear(node.left)
                    r = _rate_linear(node.right)
                    if l is None or r is None:
                        return None
                    la, lb = l
                    ra, rb = r
                    if isinstance(node.op, ast.Add):
                        return (la + ra, lb + rb)
                    if isinstance(node.op, ast.Sub):
                        return (la - ra, lb - rb)
                    if isinstance(node.op, ast.Mult):
                        if la != 0.0 and ra != 0.0:
                            return None
                        if la == 0.0:
                            return (lb * ra, lb * rb)
                        return (la * rb, lb * rb)
                    if isinstance(node.op, ast.Div) and ra == 0.0 and rb != 0.0:
                        return (la / rb, lb / rb)
                return None

            parsed_rate = _rate_linear(rate_ast)
            if (
                parsed_rate is not None
                and math.isfinite(parsed_rate[0])
                and math.isfinite(parsed_rate[1])
            ):
                return True
    if threshold is not None and math.isfinite(float(threshold)):
        if _native_piecewise_time_rate_crosses_transversally(
            identifier, float(threshold), event, context
        ):
            return True
    if not context.unapplied_algebraic_rule and context.is_algebraic_state(identifier):
        return True
    assign_expr = context.resolve_assignment_rule_expression(identifier)
    if assign_expr is not None:
        visited = set(_visited or ())
        if identifier not in visited:
            visited.add(identifier)
            try:
                tree = ast.parse(
                    context.expand_functions(assign_expr).replace("^", "**"),
                    mode="eval",
                ).body
            except (TypeError, ValueError, SyntaxError):
                tree = None

            def extract_linear_terms(
                node: ast.AST,
            ) -> Optional[Tuple[float, Dict[str, float]]]:
                if isinstance(node, ast.Constant) and isinstance(
                    node.value, (int, float)
                ):
                    val = float(node.value)
                    return (val, {}) if math.isfinite(val) else None
                if isinstance(node, ast.Name):
                    folded = _native_fold_term_text(node.id, context)
                    if (
                        folded is not None
                        and math.isfinite(folded)
                        and context.resolve_native_state(node.id) is None
                        and context.resolve_assignment_rule_expression(node.id) is None
                        and context.resolve_explicit_rate_rule_expression(node.id)
                        is None
                        and not context.is_algebraic_state(node.id)
                    ):
                        return (float(folded), {})
                    return (0.0, {node.id: 1.0})
                if isinstance(node, ast.UnaryOp):
                    inner = extract_linear_terms(node.operand)
                    if inner is None:
                        return None
                    if isinstance(node.op, ast.UAdd):
                        return inner
                    if isinstance(node.op, ast.USub):
                        return (-inner[0], {k: -v for k, v in inner[1].items()})
                    return None
                if isinstance(node, ast.BinOp):
                    left = extract_linear_terms(node.left)
                    right = extract_linear_terms(node.right)
                    if left is None or right is None:
                        return None
                    lc, lt = left
                    rc, rt = right
                    if isinstance(node.op, ast.Add):
                        merged = dict(lt)
                        for k, v in rt.items():
                            merged[k] = merged.get(k, 0.0) + v
                        return (lc + rc, {k: v for k, v in merged.items() if v != 0.0})
                    if isinstance(node.op, ast.Sub):
                        merged = dict(lt)
                        for k, v in rt.items():
                            merged[k] = merged.get(k, 0.0) - v
                        return (lc - rc, {k: v for k, v in merged.items() if v != 0.0})
                    if isinstance(node.op, ast.Mult):
                        if not lt:
                            return (lc * rc, {k: lc * v for k, v in rt.items()})
                        if not rt:
                            return (lc * rc, {k: rc * v for k, v in lt.items()})
                        return None
                    if isinstance(node.op, ast.Div) and not rt and rc != 0.0:
                        return (lc / rc, {k: v / rc for k, v in lt.items()})
                return None

            linear = extract_linear_terms(tree) if tree is not None else None
            if linear is not None and linear[1]:
                active_monotone = 0
                ok = True
                for dep_id in linear[1]:
                    if _is_sbml_time_symbol(dep_id, context):
                        active_monotone += 1
                        continue
                    dep_affine = context.resolve_affine_rate_for_event(dep_id, event)
                    if dep_affine is not None and dep_affine[1] == 0.0:
                        continue
                    if dep_id not in visited and _native_state_is_monotone(
                        dep_id, event, context, None, visited
                    ):
                        active_monotone += 1
                        continue
                    ok = False
                    break
                if ok and active_monotone == 1:
                    return True
    return False


def _normalize_native_trigger_boolean(
    trigger: str, context: EventTranslationContext
) -> str:
    """Normalize exact Boolean identities on an SBML trigger expression.

    Rewrites ``not(not(x)) -> x``, ``not(cmp(a, b)) -> complement(a, b)``,
    De Morgan ``not(or(a, b, ...)) -> and(not(a), not(b), ...)``, nested
    ``and(and(a, b), c) -> and(a, b, c)``, and ``or(false_const, x) -> x``.
    """

    text = _strip_outer_parens(str(trigger or "").strip())
    if not text:
        return text
    not_match = re.fullmatch(r"not\s*\((.*)\)", text, re.S)
    if not_match is not None:
        inner = not_match.group(1).strip()
        # Verify the outer parentheses belong to this single ``not(...)`` call.
        depth = 0
        balanced = True
        for character in inner:
            depth += {"(": 1, ")": -1}.get(character, 0)
            if depth < 0:
                balanced = False
                break
        if balanced and depth == 0:
            inner_not = re.fullmatch(r"not\s*\((.*)\)", inner, re.S)
            if inner_not is not None:
                return _normalize_native_trigger_boolean(inner_not.group(1), context)
            or_match = re.fullmatch(r"or\s*\((.*)\)", inner, re.S)
            if or_match is not None:
                or_terms = _split_arguments(or_match.group(1))
                if or_terms and len(or_terms) >= 2:
                    negated = [
                        _normalize_native_trigger_boolean(f"not({term})", context)
                        for term in or_terms
                    ]
                    return _normalize_native_trigger_boolean(
                        f"and({', '.join(negated)})", context
                    )
            complemented = complement_negated_comparison(text)
            if complemented != text:
                return complemented
    or_match = re.fullmatch(r"or\s*\((.*)\)", text, re.S)
    if or_match is not None:
        or_terms = _split_arguments(or_match.group(1))
        if or_terms and len(or_terms) >= 2:
            remaining: List[str] = []
            for term in or_terms:
                normalized_term = _normalize_native_trigger_boolean(term, context)
                folded = _native_fold_term_text(normalized_term, context)
                if folded is not None and math.isfinite(folded):
                    if folded == 0.0:
                        continue
                    # Provably true disjunct collapses the whole trigger to true.
                    return text
                cmp_match = _match_comparison_call(
                    normalized_term
                ) or _match_equality_call(normalized_term)
                if cmp_match is not None:
                    op, arg_text = cmp_match
                    args = _split_arguments(arg_text)
                    if args and len(args) == 2:
                        lv = _native_fold_term_text(args[0], context)
                        rv = _native_fold_term_text(args[1], context)
                        if (
                            lv is not None
                            and rv is not None
                            and math.isfinite(lv)
                            and math.isfinite(rv)
                        ):
                            holds = {
                                "gt": lv > rv,
                                "geq": lv >= rv,
                                "lt": lv < rv,
                                "leq": lv <= rv,
                                "eq": lv == rv,
                                "neq": lv != rv,
                            }.get(op)
                            if holds is False:
                                continue
                            if holds is True:
                                return text
                remaining.append(normalized_term)
            if len(remaining) == 1:
                return remaining[0]
    and_terms = _split_call_arguments(text)
    if and_terms is not None and len(and_terms) >= 2:
        flattened: List[str] = []
        for term in and_terms:
            normalized_term = _normalize_native_trigger_boolean(term, context)
            sub_terms = _split_call_arguments(normalized_term)
            if sub_terms is not None and len(sub_terms) >= 2:
                flattened.extend(sub_terms)
            else:
                flattened.append(normalized_term)
        return f"and({', '.join(flattened)})"
    return text


def _native_comparison_expression(
    left_text: str,
    right_text: str,
    operator: str,
    event: SBMLEvent,
    context: EventTranslationContext,
) -> Optional[str]:
    """Render one comparison of state and static quantities in BNGL terms."""
    symbol = _NATIVE_COMPARISON_OPERATORS[operator]
    left_state = _native_state_target(left_text, context)
    right_state = _native_state_target(right_text, context)
    if left_state is not None and right_state is not None:
        if (
            left_state.volume_observable == right_state.volume_observable
            and left_state.amount_factor == right_state.amount_factor
        ):
            return f"{left_state.observable} {symbol} {right_state.observable}"
        if (
            not left_state.volume_observable
            and not right_state.volume_observable
            and left_state.amount_factor > 0
            and right_state.amount_factor > 0
        ):
            # Two concentration species in different constant compartments:
            # S1_amt / V1 OP S2_amt / V2 is affine in (S1_amt, S2_amt) after
            # clearing the positive constant volumes V1, V2.
            return (
                f"({_format_number(right_state.amount_factor)} * {left_state.observable})"
                f" {symbol} "
                f"({_format_number(left_state.amount_factor)} * {right_state.observable})"
            )
        return None
    if left_state is not None:
        if left_state.volume_observable:
            static = _native_static_text(right_text, context)
            if static is not None:
                # Positive compartment volume V > 0: S_amt / V OP c iff S_amt OP c * V,
                # which is affine in (S_amt, V) for CVODE root finding.
                return (
                    f"{left_state.observable} {symbol} "
                    f"(({static}) * {left_state.volume_observable})"
                )
        else:
            scaled = _native_scaled_static(
                right_text, left_state.amount_factor, context
            )
            if scaled is not None:
                return f"{left_state.observable} {symbol} {scaled}"
    elif right_state is not None:
        if right_state.volume_observable:
            static = _native_static_text(left_text, context)
            if static is not None:
                return (
                    f"(({static}) * {right_state.volume_observable}) "
                    f"{symbol} {right_state.observable}"
                )
        else:
            scaled = _native_scaled_static(
                left_text, right_state.amount_factor, context
            )
            if scaled is not None:
                return f"{scaled} {symbol} {right_state.observable}"
    # Otherwise the other side moves (it reads time or another state), and
    # both sides are rendered in their SBML units below.
    time_rewrite = _native_time_minus_state_comparison(
        left_text, right_text, symbol, context
    )
    if time_rewrite is None:
        time_rewrite = _native_state_minus_time_comparison(
            left_text, right_text, symbol, context
        )
    if time_rewrite is not None:
        return time_rewrite
    left_dynamic = _native_continuous_expression(
        left_text, context, allow_nonroot_calls=False
    )
    right_dynamic = _native_continuous_expression(
        right_text, context, allow_nonroot_calls=False
    )
    if left_dynamic is None:
        static = _native_static_text(left_text, context)
        if static is not None:
            left_dynamic = (static, False, False)
    if right_dynamic is None:
        static = _native_static_text(right_text, context)
        if static is not None:
            right_dynamic = (static, False, False)
    if (
        left_dynamic is not None
        and right_dynamic is not None
        and (left_dynamic[1] or left_dynamic[2] or right_dynamic[1] or right_dynamic[2])
    ):
        return f"{left_dynamic[0]} {symbol} {right_dynamic[0]}"
    return None


def _native_is_clock_window(trigger: str, context: EventTranslationContext) -> bool:
    """True when a trigger is a conjunction of clock-vs-literal comparisons."""

    terms = _split_call_arguments(str(trigger or "").strip())
    if terms is None or len(terms) < 2:
        return False
    for term in terms:
        comparison = _match_comparison_call(term)
        if comparison is None:
            return False
        arguments = _split_arguments(comparison[1])
        if arguments is None or len(arguments) != 2:
            return False
        left_text, right_text = (_strip_outer_parens(arg) for arg in arguments)
        if not _native_time_against_static(left_text, right_text, context):
            return False
    return True


def _native_conjunction_expression(
    trigger: str, event: SBMLEvent, context: EventTranslationContext
) -> Optional[str]:
    """Lower a conjunction of state comparisons to a native BNGL expression.

    A conjunction holds only where every conjunct holds, so the native
    runtime compares the smallest signed inequality surface with zero.
    Equality conjuncts are state gates: they are evaluated exactly and the
    other continuous surfaces determine the rising edge.
    """
    terms = _split_call_arguments(str(trigger or "").strip())
    if terms is None or len(terms) < 2:
        return None
    # A conjunction whose every conjunct compares the clock with a literal
    # is a fixed time window. Its rising and falling edges are exact schedule
    # times, which the action dispatcher represents directly; the native ODE
    # root finder can miss the opening edge of such a window.  The native SSA
    # scheduler solves affine time crossings analytically and handles them
    # directly.  However, when persistent="false" is paired with a dynamic
    # (non-static) delay, or when no finite horizon was specified, dropping the
    # window's falling edge in _pure_time_trigger_crossings would break
    # cancellation or truncate the horizon, so keep the native window trigger.
    has_dynamic_delay = bool(event.delay) and (
        _native_fold_term_text(event.delay, context) is None
    )
    keep_native_window = (
        event.trigger_persistent is False and has_dynamic_delay
    ) or not getattr(context, "horizon_specified", True)
    if (
        str(context.method or "ode").lower() not in {"ssa", "stochastic"}
        and not keep_native_window
        and _native_is_clock_window(str(trigger or ""), context)
    ):
        return None
    rendered: List[str] = []
    for term in terms:
        # An equality conjunct is an exact gate; the other conjuncts supply
        # the continuous surface whose crossing is the rising edge.
        comparison = _match_comparison_call(term) or _match_equality_call(term)
        if comparison is None:
            return None
        operator, arguments_text = comparison
        if operator not in _NATIVE_COMPARISON_OPERATORS:
            return None
        arguments = _split_arguments(arguments_text)
        if arguments is None or len(arguments) != 2:
            return None
        left_text, right_text = (_strip_outer_parens(arg) for arg in arguments)
        expression = _native_comparison_expression(
            left_text, right_text, operator, event, context
        )
        if expression is None:
            # A conjunct whose two sides are both compile-time constants has a
            # fixed truth value across the entire run.  Drop a provably-true
            # constant gate so the remaining dynamic conjuncts determine the
            # native trigger surface.
            left_val = _native_fold_term_text(left_text, context)
            right_val = _native_fold_term_text(right_text, context)
            if (
                left_val is not None
                and right_val is not None
                and math.isfinite(left_val)
                and math.isfinite(right_val)
            ):
                holds = {
                    "gt": left_val > right_val,
                    "geq": left_val >= right_val,
                    "lt": left_val < right_val,
                    "leq": left_val <= right_val,
                    "eq": left_val == right_val,
                    "neq": left_val != right_val,
                }.get(operator)
                if holds is True:
                    continue
                if holds is False:
                    # A provably-false constant gate makes the entire conjunction
                    # identically false across [0, inf); emit a valid impossible
                    # clock predicate so the event never triggers at t >= 0.
                    return "time < -1"
            return None
        rendered.append(f"({expression})")
    if not rendered:
        return None
    if len(rendered) == 1:
        # Strip the extra outer parentheses when constant-gate simplification
        # leaves a single comparison.
        return rendered[0][1:-1]
    return " && ".join(rendered)


def _native_trigger_expression(
    event: SBMLEvent, context: EventTranslationContext, *, instantaneous: bool
) -> Optional[str]:
    """Lower a state-dependent SBML trigger to a native BNGL inequality."""
    normalized_trigger = _normalize_native_trigger_boolean(event.trigger, context)
    conjunction = _native_conjunction_expression(normalized_trigger, event, context)
    if conjunction is not None:
        return conjunction
    comparison = _match_comparison_call(normalized_trigger) or _match_equality_call(
        normalized_trigger
    )
    if comparison is None:
        return None
    operator, arguments_text = comparison
    arguments = _split_arguments(arguments_text)
    if arguments is None or len(arguments) != 2:
        return None
    left_text, right_text = (_strip_outer_parens(arg) for arg in arguments)
    stochastic = str(context.method or "ode").lower() in {"ssa", "stochastic"}
    if operator == "eq":
        if _native_time_against_static(left_text, right_text, context):
            left_aff = _extract_affine_time(left_text, context)
            right_aff = _extract_affine_time(right_text, context)
            instant: Optional[float] = None
            if left_aff is not None and right_aff is None:
                rhs_val = _native_fold_term_text(right_text, context)
                if rhs_val is not None and math.isfinite(rhs_val):
                    instant = (rhs_val - left_aff[1]) / left_aff[0]
            elif right_aff is not None and left_aff is None:
                lhs_val = _native_fold_term_text(left_text, context)
                if lhs_val is not None and math.isfinite(lhs_val):
                    instant = (lhs_val - right_aff[1]) / right_aff[0]
            if instant is not None and math.isfinite(instant):
                # A positive, fixed clock instant produces one rising edge. With
                # immediate execution its subsequent falling edge cannot cancel work.
                if not instantaneous:
                    return None
                if instant > 0.0:
                    return f"time >= {_format_number(instant)}"
                if instant == 0.0:
                    # The clock equals zero only at the initial instant.  The
                    # native runtime's startup check executes a non-strict trigger
                    # that holds at t=0 only when its initialValue is false, which
                    # is exactly the SBML rising edge for eq(time, 0).  With
                    # initialValue=true there is no edge, and the clock never
                    # returns to zero, so this form never executes again.
                    return "time <= 0"
            return None
        if stochastic:
            ge = _native_comparison_expression(
                left_text, right_text, "geq", event, context
            )
            le = _native_comparison_expression(
                left_text, right_text, "leq", event, context
            )
            if ge is not None and le is not None:
                return f"({ge}) && ({le})"
        return None
    # A standalone non-strict inequality can fire on a tangential contact,
    # which the root finder cannot distinguish from a crossing.  Keep those
    # on the analytic path.  Inside a conjunction the other continuous
    # surfaces provide the rising edge while the non-strict term is an exact
    # state gate.
    if operator not in _NATIVE_COMPARISON_OPERATORS:
        return None
    if operator == "geq":
        try:
            left_node = ast.parse(context.expand_functions(left_text), mode="eval").body
        except (TypeError, ValueError, SyntaxError):
            left_node = None
        if (
            isinstance(left_node, ast.Call)
            and isinstance(left_node.func, ast.Name)
            and left_node.func.id.lower() == "floor"
            and len(left_node.args) == 1
        ):
            threshold = _native_fold_term_text(right_text, context)
            inner = _native_continuous_expression(
                ast.unparse(left_node.args[0]), context
            )
            if (
                threshold is not None
                and math.isfinite(threshold)
                and threshold.is_integer()
                and inner is not None
                and (inner[1] or inner[2])
            ):
                static_threshold = _native_static_text(right_text, context)
                if static_threshold is not None:
                    return f"{inner[0]} >= {static_threshold}"
    if (
        not stochastic
        and operator in {"leq", "geq"}
        and not _native_time_against_static(left_text, right_text, context)
        and _native_time_minus_state_comparison(
            left_text,
            right_text,
            _NATIVE_COMPARISON_OPERATORS[operator],
            context,
        )
        is None
        and _native_state_minus_time_comparison(
            left_text, right_text, _NATIVE_COMPARISON_OPERATORS[operator], context
        )
        is None
    ):
        # A promoted, event-assigned SBML parameter with zero rate changes
        # only at event execution points, and a state with a provably monotone
        # trajectory crosses its threshold transversally without tangential
        # contact.
        try:
            left_state = ast.parse(left_text, mode="eval").body
            right_state = ast.parse(right_text, mode="eval").body
        except (TypeError, ValueError, SyntaxError):
            left_state = right_state = None
        left_threshold = _native_fold_term_text(right_text, context)
        right_threshold = _native_fold_term_text(left_text, context)
        transversal_oscillator = (
            isinstance(left_state, ast.Name)
            and left_state.id.startswith("__trig_osc_")
            and left_threshold is not None
            and 1.0 < left_threshold < 3.0
        ) or (
            isinstance(right_state, ast.Name)
            and right_state.id.startswith("__trig_osc_")
            and right_threshold is not None
            and 1.0 < right_threshold < 3.0
        )

        def _affine_single_state(
            node: Optional[ast.AST],
        ) -> Optional[Tuple[str, float, float]]:
            if node is None:
                return None
            if isinstance(node, ast.Name):
                return (node.id, 1.0, 0.0)
            if isinstance(node, ast.UnaryOp) and isinstance(
                node.op, (ast.UAdd, ast.USub)
            ):
                inner = _affine_single_state(node.operand)
                if inner is None:
                    return None
                sign = -1.0 if isinstance(node.op, ast.USub) else 1.0
                return (inner[0], sign * inner[1], sign * inner[2])
            if isinstance(node, ast.BinOp):
                if isinstance(node.op, (ast.Add, ast.Sub)):
                    sign = 1.0 if isinstance(node.op, ast.Add) else -1.0
                    lf = _native_fold_term(node.left, context)
                    rf = _native_fold_term(node.right, context)
                    if lf is not None and math.isfinite(lf):
                        inner = _affine_single_state(node.right)
                        if inner is not None:
                            return (inner[0], sign * inner[1], lf + sign * inner[2])
                    if rf is not None and math.isfinite(rf):
                        inner = _affine_single_state(node.left)
                        if inner is not None:
                            return (inner[0], inner[1], inner[2] + sign * rf)
                if isinstance(node.op, ast.Mult):
                    lf = _native_fold_term(node.left, context)
                    rf = _native_fold_term(node.right, context)
                    if lf is not None and math.isfinite(lf) and lf != 0.0:
                        inner = _affine_single_state(node.right)
                        if inner is not None:
                            return (inner[0], lf * inner[1], lf * inner[2])
                    if rf is not None and math.isfinite(rf) and rf != 0.0:
                        inner = _affine_single_state(node.left)
                        if inner is not None:
                            return (inner[0], rf * inner[1], rf * inner[2])
                if isinstance(node.op, ast.Div):
                    rf = _native_fold_term(node.right, context)
                    if rf is not None and math.isfinite(rf) and rf != 0.0:
                        inner = _affine_single_state(node.left)
                        if inner is not None:
                            return (inner[0], inner[1] / rf, inner[2] / rf)
            return None

        left_aff = _affine_single_state(left_state)
        right_aff = _affine_single_state(right_state)
        monotone_crossing = (
            transversal_oscillator
            or (
                left_aff is not None
                and left_aff[1] != 0.0
                and _native_static_text(right_text, context) is not None
                and _native_state_is_monotone(
                    left_aff[0],
                    event,
                    context,
                    threshold=(
                        (left_threshold - left_aff[2]) / left_aff[1]
                        if left_threshold is not None
                        else None
                    ),
                )
            )
            or (
                right_aff is not None
                and right_aff[1] != 0.0
                and _native_static_text(left_text, context) is not None
                and _native_state_is_monotone(
                    right_aff[0],
                    event,
                    context,
                    threshold=(
                        (right_threshold - right_aff[2]) / right_aff[1]
                        if right_threshold is not None
                        else None
                    ),
                )
            )
        )
        if not monotone_crossing:
            event_only_parameter = None
            if isinstance(left_state, ast.Name) and context.is_param(left_state.id):
                event_only_parameter = left_state.id
            elif isinstance(right_state, ast.Name) and context.is_param(right_state.id):
                event_only_parameter = right_state.id
            rate = (
                context.resolve_rate_rule_expression_for_event(
                    event_only_parameter, event
                )
                if event_only_parameter is not None
                else None
            )
            if rate is None or _native_fold_term_text(rate, context) != 0.0:
                return None
    return _native_comparison_expression(
        left_text, right_text, operator, event, context
    )


def _native_fold_term(
    node: ast.AST, context: EventTranslationContext
) -> Optional[float]:
    """Fold one additive term to a number when it names only static values."""
    try:
        text = ast.unparse(node)
    except (AttributeError, TypeError, ValueError):
        return None
    return _native_fold_term_text(text, context)


def _native_fold_term_text(
    text: str, context: EventTranslationContext
) -> Optional[float]:
    """Fold an SBML expression to a number when it names only static values."""
    expanded = context.expand_functions(str(text or "").strip())
    if not expanded:
        return None

    def resolve(identifier: str) -> Optional[float]:
        if context.resolve_native_state(identifier) is not None:
            return None
        if not context.is_compile_time_constant(identifier):
            return None
        return context.resolve_param(identifier)

    return fold_numeric(expanded, resolve)


def _native_additive_terms(node: ast.AST) -> Optional[List[Tuple[int, ast.AST]]]:
    """Flatten an additive expression into signed multiplicative terms."""
    if isinstance(node, ast.UnaryOp) and isinstance(node.op, (ast.UAdd, ast.USub)):
        inner = _native_additive_terms(node.operand)
        if inner is None:
            return None
        if isinstance(node.op, ast.USub):
            return [(-sign, term) for sign, term in inner]
        return inner
    if isinstance(node, ast.BinOp) and isinstance(node.op, (ast.Add, ast.Sub)):
        left = _native_additive_terms(node.left)
        right = _native_additive_terms(node.right)
        if left is None or right is None:
            return None
        if isinstance(node.op, ast.Sub):
            right = [(-sign, term) for sign, term in right]
        return left + right
    return [(1, node)]


def _native_multiplicative_factors(node: ast.AST) -> Optional[List[ast.AST]]:
    """Flatten a multiplicative term into its factors."""
    if isinstance(node, ast.BinOp) and isinstance(node.op, ast.Mult):
        left = _native_multiplicative_factors(node.left)
        right = _native_multiplicative_factors(node.right)
        if left is None or right is None:
            return None
        return left + right
    if isinstance(node, ast.BinOp):
        # A quotient between a state and a constant would need the state's
        # unit factor in a denominator; the native value grammar has no
        # division.
        return None
    return [node]


def _native_factor_constant(
    node: ast.AST, context: EventTranslationContext
) -> Optional[float]:
    """Return the numeric value of a constant factor, or ``None``."""
    if isinstance(node, ast.Constant) and isinstance(node.value, (int, float)):
        if isinstance(node.value, bool):
            return None
        return float(node.value)
    if isinstance(node, ast.UnaryOp) and isinstance(node.op, (ast.UAdd, ast.USub)):
        inner = _native_factor_constant(node.operand, context)
        if inner is None:
            return None
        return inner if isinstance(node.op, ast.UAdd) else -inner
    return None


def _native_term_expression(
    sign: int,
    node: ast.AST,
    target: NativeStateTarget,
    context: EventTranslationContext,
) -> Optional[str]:
    """Render one assignment term in the units of the assignment target."""
    folded = _native_fold_term(node, context)
    if folded is not None:
        value = folded * sign
        if value == 0:
            return "0"
        if target.volume_observable:
            return f"({_format_number(value)}) * {target.volume_observable}"
        if target.amount_factor == 1.0:
            return _format_number(value)
        return (
            f"({_format_number(value)} * " f"({_format_number(target.amount_factor)}))"
        )
    # SBML distrib csymbols are only executable as native event
    # assignments, where the seeded event runtime samples each call.
    # Keep the call intact so C++ can draw it at trigger or execution
    # time according to useValuesFromTriggerTime.
    if (
        isinstance(node, ast.Call)
        and isinstance(node.func, ast.Name)
        and node.func.id.startswith("distrib_")
    ):

        class LowerDistributionRoots(ast.NodeTransformer):
            def visit_Call(self, call: ast.Call) -> ast.AST:
                call = self.generic_visit(call)
                if (
                    isinstance(call.func, ast.Name)
                    and call.func.id == "root"
                    and len(call.args) == 2
                    and isinstance(call.args[0], ast.Constant)
                    and call.args[0].value == 2
                ):
                    return ast.copy_location(
                        ast.Call(
                            func=ast.Name(id="sqrt", ctx=ast.Load()),
                            args=[call.args[1]],
                            keywords=[],
                        ),
                        call,
                    )
                if (
                    isinstance(call.func, ast.Name)
                    and call.func.id == "exp"
                    and len(call.args) == 1
                    and isinstance(call.args[0], ast.Constant)
                    and isinstance(call.args[0].value, (int, float))
                    and float(call.args[0].value) >= 1000.0
                ):
                    # Represent MathML <infinity/> as pure arithmetic overflow
                    # so native event validation accepts it as an unbounded
                    # truncation limit for SBML distrib draws.
                    return ast.copy_location(
                        ast.BinOp(
                            left=ast.Constant(value=1e308),
                            op=ast.Mult(),
                            right=ast.Constant(value=1e308),
                        ),
                        call,
                    )
                return call

        expression = ast.unparse(LowerDistributionRoots().visit(node))
        if sign < 0:
            expression = f"-({expression})"
        if target.volume_observable:
            expression = f"({expression}) * {target.volume_observable}"
        elif target.amount_factor != 1.0:
            expression = f"({expression}) * ({_format_number(target.amount_factor)})"
        return expression
    factors = _native_multiplicative_factors(node)
    if factors is None:
        return None
    coefficient = float(sign)
    names: List[str] = []
    state: Optional[NativeStateTarget] = None
    has_time = False
    for factor in factors:
        value = _native_factor_constant(factor, context)
        if value is not None:
            coefficient *= value
            continue
        if isinstance(factor, ast.Name):
            if _is_sbml_time_symbol(factor.id, context):
                if has_time:
                    return None
                has_time = True
                continue
            resolved = context.resolve_native_state(factor.id)
            if resolved is not None:
                if state is not None:
                    # Two states in one term would need their unit factors
                    # multiplied out; the native value grammar keeps a single
                    # state per term.
                    return None
                state = resolved
                continue
            if not context.is_compile_time_constant(factor.id):
                return None
            names.append(standardize_name(factor.id))
            continue
        return None
    if state is not None:
        if has_time:
            return None
        if (
            state.amount_factor != target.amount_factor
            or state.volume_observable != target.volume_observable
        ):
            return None
        parts: List[str] = []
        if coefficient != 1.0:
            parts.append(_format_number(coefficient))
        parts.extend(names)
        parts.append(state.observable)
        return " * ".join(parts)
    if has_time:
        parts: List[str] = []
        if coefficient != 1.0:
            parts.append(_format_number(coefficient))
        parts.append("time")
        parts.extend(names)
        if target.volume_observable:
            parts.append(target.volume_observable)
        elif target.amount_factor != 1.0:
            parts.append(f"({_format_number(target.amount_factor)})")
        return " * ".join(parts)
    if not names and coefficient == 0:
        return "0"
    parts = []
    if coefficient != 1.0:
        parts.append(_format_number(coefficient))
    parts.extend(names)
    if target.volume_observable:
        parts.append(target.volume_observable)
    elif target.amount_factor != 1.0:
        parts.append(f"({_format_number(target.amount_factor)})")
    if not parts:
        parts.append("1")
    return " * ".join(parts)


def _native_value_expression(
    expression: str, target: NativeStateTarget, context: EventTranslationContext
) -> Optional[str]:
    """Rewrite an SBML assignment value into the units of its target."""
    text = str(expression or "").strip()
    if not text:
        return None
    # Keep the narrow linear lowering above for simple expressions.  When a
    # source value is nonlinear, render the full continuous expression and
    # convert from SBML units to the native amount units exactly once.
    continuous = _native_continuous_expression(text, context, allow_delay=True)
    if continuous is None:
        # An assignment value is evaluated once at execution and has no
        # root, so it may also hold the comparisons, logic and ``if`` of an
        # SBML piecewise.
        continuous = _native_piecewise_value_expression(text, context)
    if continuous is not None:
        rendered, _, _ = continuous
        if target.volume_observable:
            return f"({rendered}) * {target.volume_observable}"
        if target.amount_factor != 1.0:
            return f"({rendered}) * {_format_number(target.amount_factor)}"
        return rendered
    if target.volume_observable and "distrib_" not in text:
        folded = _native_fold_term_text(text, context)
        if folded is not None and math.isfinite(folded):
            return f"({_format_number(folded)}) * {target.volume_observable}"
        static = _native_static_text(text, context)
        if static is not None:
            return f"({static}) * {target.volume_observable}"
        return None
    try:
        tree = ast.parse(context.expand_functions(text), mode="eval")
    except (TypeError, ValueError, SyntaxError):
        return None
    terms = _native_additive_terms(tree.body)
    if terms is None:
        return None
    rendered: List[str] = []
    for sign, node in terms:
        term = _native_term_expression(1, node, target, context)
        if term is None:
            return None
        safe_term = f"({term})" if term.startswith("-") else term
        if not rendered:
            rendered.append(term if sign > 0 else f"-({term})")
        else:
            rendered.append((" + " if sign > 0 else " - ") + safe_term)
    if not rendered:
        return None
    return "".join(rendered)


# The reasons the native runtime cannot execute a group of events that may be
# executed simultaneously.  SBML L3V2 Core Sec. 4.12.3 requires two events
# whose priority values are equal to be executed in a random order, and an
# event without a priority has an undefined order with respect to the other
# events of the same execution point.  Neither order is reproducible, so the
# model is refused rather than executed with an arbitrary order.
#
# Two events with different triggers can still be triggered at the same
# instant, and nothing in the model proves that they cannot, so every event
# of a model with more than one event needs a static priority of its own.
_NATIVE_SIMULTANEOUS_ORDER_REFUSAL = (
    "simultaneous same-priority event group requires a random execution order"
)
_NATIVE_UNORDERED_EVENT_REFUSAL = (
    "simultaneous event without a priority has an undefined execution order"
)


def _native_fixed_trigger_instant(
    trigger: str, context: EventTranslationContext
) -> Optional[float]:
    """Return the literal instant of a ``time OP constant`` trigger, if any."""

    comparison = _match_comparison_call(str(trigger or "").strip())
    if comparison is None:
        return None
    operator, arguments_text = comparison
    if operator not in _NATIVE_COMPARISON_OPERATORS:
        return None
    arguments = _split_arguments(arguments_text)
    if arguments is None or len(arguments) != 2:
        return None
    left_text, right_text = (_strip_outer_parens(arg) for arg in arguments)
    left_aff = _extract_affine_time(left_text, context)
    right_aff = _extract_affine_time(right_text, context)
    if (left_aff is not None) == (right_aff is not None):
        return None
    if left_aff is not None:
        other_val = _native_fold_term_text(right_text, context)
        if other_val is None or not math.isfinite(other_val):
            return None
        slope, offset = left_aff
        value = (other_val - offset) / slope
    else:
        assert right_aff is not None
        other_val = _native_fold_term_text(left_text, context)
        if other_val is None or not math.isfinite(other_val):
            return None
        slope, offset = right_aff
        value = (other_val - offset) / slope
    if not math.isfinite(value):
        return None
    if operator in {"gt", "lt"}:
        eff_lt = (operator == "lt") if slope > 0 else (operator == "gt")
        value += -1e-9 if eff_lt else 1e-9
    return value


def _is_ssa_affine_trigger_expression(
    trigger: str, continuous_observables: Set[str]
) -> bool:
    """Return True when every conjunct of a lowered BNGL trigger is affine in
    (time, continuous_observables) for fixed discrete state."""

    if not trigger:
        return False
    # Split top-level conjunctions joined by ``&&`` and check each comparison.
    expr_text = trigger.replace("&&", " and ").replace("||", " or ")
    try:
        tree = ast.parse(expr_text, mode="eval").body
    except SyntaxError:
        return False

    def classify_affine(node: ast.AST) -> int:
        # 0 = constant between jumps, 1 = affine in (time, continuous), -1 = non-affine
        if isinstance(node, ast.Constant):
            return 0 if isinstance(node.value, (int, float)) else -1
        if isinstance(node, ast.Name):
            if node.id == "time" or node.id in continuous_observables:
                return 1
            return 0
        if isinstance(node, ast.UnaryOp) and isinstance(node.op, (ast.UAdd, ast.USub)):
            return classify_affine(node.operand)
        if isinstance(node, ast.BinOp):
            left = classify_affine(node.left)
            right = classify_affine(node.right)
            if left < 0 or right < 0:
                return -1
            if isinstance(node.op, (ast.Add, ast.Sub)):
                return max(left, right)
            if isinstance(node.op, ast.Mult):
                if left == 1 and right == 1:
                    return -1
                return max(left, right)
            if isinstance(node.op, ast.Div):
                return left if right == 0 else -1
            return 0 if (left == 0 and right == 0) else -1
        if isinstance(node, ast.Call):
            if isinstance(node.func, ast.Name) and node.func.id.lower() in {
                "delay",
                "tfun",
            }:
                return -1
            return 0 if all(classify_affine(arg) == 0 for arg in node.args) else -1
        return -1

    def check_bool(node: ast.AST) -> bool:
        if isinstance(node, ast.BoolOp) and isinstance(node.op, ast.And):
            return all(check_bool(value) for value in node.values)
        if isinstance(node, ast.Compare) and len(node.comparators) == 1:
            return (
                classify_affine(node.left) >= 0
                and classify_affine(node.comparators[0]) >= 0
            )
        return False

    return check_bool(tree)


def parse_disjunctive_trigger_ast(
    trigger: Optional[str],
    context: Optional[EventTranslationContext] = None,
) -> Optional[Tuple[List[Tuple[str, str, str]], Any]]:
    """Parse a disjunctive/boolean SBML trigger into unique inequality leaves and a boolean AST.

    Returns ``(leaves, ast_node)`` when the normalized boolean trigger uses
    ``or`` or ``xor`` (and contains at most 16 inequality leaves), or ``None``
    otherwise. Each leaf is ``(operator, lhs_text, rhs_text)``.
    """

    raw = str(trigger or "").strip()
    if not raw:
        return None
    normalized = (
        _normalize_native_trigger_boolean(raw, context)
        if context is not None
        else _strip_outer_parens(raw)
    )
    if not re.search(r"\b(?:or|xor)\s*\(", normalized):
        return None

    leaves: List[Tuple[str, str, str]] = []
    leaf_index: Dict[Tuple[str, str, str], int] = {}

    def _call(expr: str) -> Optional[Tuple[str, List[str]]]:
        stripped = _strip_outer_parens(expr)
        match = re.match(r"^([A-Za-z_][A-Za-z0-9_]*)\s*\((.*)\)$", stripped, re.DOTALL)
        if not match:
            return None
        args = _split_arguments(match.group(2))
        if args is None:
            return None
        return match.group(1), args

    def _parse(expr: str) -> Optional[Any]:
        stripped = _strip_outer_parens(expr)
        call = _call(stripped)
        if call is None:
            return None
        op, args = call
        if op in {"and", "or", "xor"}:
            if not args or len(args) > 8:
                return None
            children: List[Any] = []
            for arg in args:
                sub = _parse(arg)
                if sub is None:
                    return None
                children.append(sub)
            if op == "xor":
                node = children[0]
                for nxt in children[1:]:
                    node = ("xor", (node, nxt))
                return node
            return (op, tuple(children))
        if op == "not":
            if len(args) != 1:
                return None
            sub = _parse(args[0])
            return ("not", sub) if sub is not None else None
        if op in {"lt", "leq", "gt", "geq"} and len(args) == 2:
            key = (op, _strip_outer_parens(args[0]), _strip_outer_parens(args[1]))
            idx = leaf_index.get(key)
            if idx is None:
                if len(leaves) >= 16:
                    return None
                idx = len(leaves)
                leaf_index[key] = idx
                leaves.append(key)
            return ("leaf", idx)
        return None

    parsed = _parse(normalized)
    if parsed is None or not leaves:
        return None
    return leaves, parsed


def _render_disjunctive_formula(node: Any, leaf_observables: Sequence[str]) -> str:
    """Render a parsed boolean AST into an exact {0, 1} arithmetic expression."""

    kind = node[0]
    if kind == "leaf":
        return str(leaf_observables[node[1]])
    if kind == "not":
        inner = _render_disjunctive_formula(node[1], leaf_observables)
        return f"(1 - {inner})"
    if kind == "and":
        parts = [
            _render_disjunctive_formula(child, leaf_observables) for child in node[1]
        ]
        return "(" + " * ".join(parts) + ")"
    if kind == "or":
        parts = [
            _render_disjunctive_formula(child, leaf_observables) for child in node[1]
        ]
        factors = " * ".join(f"(1 - {part})" for part in parts)
        return f"(1 - {factors})"
    if kind == "xor":
        left = _render_disjunctive_formula(node[1][0], leaf_observables)
        right = _render_disjunctive_formula(node[1][1], leaf_observables)
        return f"({left} + {right} - 2 * {left} * {right})"
    raise ValueError(f"unsupported disjunctive AST node: {kind}")


def _shift_fall_comparison(
    fall_cond: str, rhs_text: str, context: EventTranslationContext
) -> str:
    """Shift a leaf's falling comparison slightly past the shared threshold.

    CVODE root localization stops within numerical tolerance of ``lhs == rhs``;
    without a hysteresis margin past the threshold, ``fall`` fires immediately in
    the same event-resolution pass (or at ``t = 0`` for ``geq`` with
    ``initialValue="false"``) and resets ``p_m = 0``.
    """
    depth = 0
    i = 0
    n = len(fall_cond)
    match_span: Optional[Tuple[int, int, str]] = None
    while i < n:
        ch = fall_cond[i]
        if ch == "(":
            depth += 1
        elif ch == ")":
            depth = max(0, depth - 1)
        elif depth == 0:
            two = fall_cond[i : i + 2]
            if two in {"<=", ">="}:
                match_span = (i, i + 2, two)
                break
            if ch in {"<", ">"}:
                match_span = (i, i + 1, ch)
                break
        i += 1
    if match_span is None:
        return fall_cond
    start, end, op_sym = match_span
    left_part = fall_cond[:start].strip()
    right_part = fall_cond[end:].strip()
    # Compute hysteresis in the *emitted* (amount-scaled) RHS coordinate so
    # cell-scale compartments (e.g. V = 1e-12) or nanomolar thresholds do not
    # have an unscaled 1e-8 floor subtracted from a much smaller threshold.
    scaled_rhs_val = _native_fold_term_text(right_part, context)
    if scaled_rhs_val is None or not math.isfinite(scaled_rhs_val):
        scaled_rhs_val = _native_fold_term_text(rhs_text, context)
    if scaled_rhs_val is not None and math.isfinite(scaled_rhs_val):
        mag = abs(scaled_rhs_val)
        eps = max(1e-11 * mag, min(1e-8, 1e-6 * mag)) if mag > 0.0 else 1e-8
    else:
        eps = 1e-8
    eps_str = _format_number(eps)
    if op_sym in {"<", "<="}:
        return f"({left_part}) < ({right_part}) - {eps_str}"
    return f"({left_part}) > ({right_part}) + {eps_str}"


def _expand_pure_time_trigger(
    raw_trigger: str, context: EventTranslationContext
) -> Optional[str]:
    """Expand function definitions and pure-time assignment rules in a trigger."""
    expanded = context.expand_functions(raw_trigger)
    for _ in range(32):
        replaced = False
        tokens = set(re.findall(r"\b[A-Za-z_][A-Za-z0-9_]*\b", expanded))
        fn_tokens = {
            m.group(1)
            for m in re.finditer(r"\b([A-Za-z_][A-Za-z0-9_]*)\s*\(", expanded)
        }
        for tok in sorted(tokens - fn_tokens, key=len, reverse=True):
            if _is_sbml_time_symbol(tok, context):
                continue
            if (
                context.resolve_native_state(tok) is not None
                or context.resolve_explicit_rate_rule_expression(tok) is not None
            ):
                return None
            assign_expr = context.resolve_assignment_rule_expression(tok)
            if assign_expr is not None:
                expanded = re.sub(
                    rf"\b{re.escape(tok)}\b(?!\s*\()",
                    f"({context.expand_functions(assign_expr)})",
                    expanded,
                )
                replaced = True
        if not replaced:
            break
    else:
        return None
    return expanded


def extract_periodic_trig_trigger(
    trigger: Optional[str], context: EventTranslationContext
) -> Optional[Tuple[str, float, float, str, float]]:
    """Extract ``(trig_fn, omega, phase, op, threshold)`` from a pure-time sine/cosine trigger.

    Matches ``amp * sin(omega * time + phase) + offset OP rhs`` (or ``cos``)
    when ``amp != 0``, ``omega != 0``, and the normalized threshold ``c``
    satisfies ``|c| < 1`` (strictly transversal crossings with no tangential
    contacts).  This lets the writer lower periodic trigonometric triggers to
    an exact horizon-independent ODE oscillator state instead of truncating at
    an import-time ``t_end``.
    """
    raw = str(trigger or "").strip()
    if not raw:
        return None
    expanded = _expand_pure_time_trigger(raw, context)
    if expanded is None:
        return None
    normalized = _normalize_native_trigger_boolean(expanded, context)
    comparison = _match_comparison_call(normalized)
    if comparison is None:
        return None
    operator, arguments_text = comparison
    if operator not in {"gt", "geq", "lt", "leq"}:
        return None
    arguments = _split_arguments(arguments_text)
    if arguments is None or len(arguments) != 2:
        return None
    left_text, right_text = (_strip_outer_parens(arg) for arg in arguments)

    def _parse_affine_trig(
        expr_text: str,
    ) -> Optional[Tuple[str, float, float, float, float]]:
        # Returns (trig_fn, omega, phase, amp, offset) or None.
        try:
            tree = ast.parse(expr_text.replace("^", "**"), mode="eval").body
        except (TypeError, ValueError, SyntaxError):
            return None

        def _visit(
            node: ast.AST,
        ) -> Optional[Tuple[Optional[Tuple[str, float, float]], float, float]]:
            # Returns (trig_key_or_None, amp, offset)
            if isinstance(node, ast.Constant) and isinstance(node.value, (int, float)):
                if isinstance(node.value, bool):
                    return None
                val = float(node.value)
                return (None, 0.0, val) if math.isfinite(val) else None
            if isinstance(node, ast.Name):
                val = _native_fold_term_text(node.id, context)
                if val is not None and math.isfinite(val):
                    return (None, 0.0, float(val))
                return None
            if isinstance(node, ast.Call) and isinstance(node.func, ast.Name):
                fn = node.func.id.lower()
                if fn in {"sin", "cos"} and len(node.args) == 1:
                    arg_text = ast.unparse(node.args[0])
                    aff = _extract_affine_time(arg_text, context)
                    if aff is not None and aff[0] != 0.0:
                        return ((fn, float(aff[0]), float(aff[1])), 1.0, 0.0)
                return None
            if isinstance(node, ast.UnaryOp):
                inner = _visit(node.operand)
                if inner is None:
                    return None
                key, amp, off = inner
                if isinstance(node.op, ast.UAdd):
                    return (key, amp, off)
                if isinstance(node.op, ast.USub):
                    return (key, -amp, -off)
                return None
            if isinstance(node, ast.BinOp):
                left = _visit(node.left)
                right = _visit(node.right)
                if left is None or right is None:
                    return None
                lk, la, lo = left
                rk, ra, ro = right
                if isinstance(node.op, (ast.Add, ast.Sub)):
                    sign = 1.0 if isinstance(node.op, ast.Add) else -1.0
                    if lk is not None and rk is not None and lk != rk:
                        return None
                    return (lk or rk, la + sign * ra, lo + sign * ro)
                if isinstance(node.op, ast.Mult):
                    if lk is not None and rk is not None:
                        return None
                    if lk is None:
                        return (rk, lo * ra, lo * ro)
                    return (lk, la * ro, lo * ro)
                if isinstance(node.op, ast.Div):
                    if rk is not None or ro == 0.0:
                        return None
                    return (lk, la / ro, lo / ro)
            return None

        parsed = _visit(tree)
        if parsed is None or parsed[0] is None or parsed[1] == 0.0:
            return None
        (fn, omega, phase), amp, offset = parsed
        if not all(math.isfinite(v) for v in (omega, phase, amp, offset)):
            return None
        return (fn, omega, phase, amp, offset)

    flip_op = {"gt": "lt", "geq": "leq", "lt": "gt", "leq": "geq"}
    trig_side = _parse_affine_trig(left_text)
    rhs_val = _native_fold_term_text(right_text, context)
    eff_op = operator
    if trig_side is None or rhs_val is None or not math.isfinite(rhs_val):
        trig_side = _parse_affine_trig(right_text)
        rhs_val = _native_fold_term_text(left_text, context)
        eff_op = flip_op[operator]
        if trig_side is None or rhs_val is None or not math.isfinite(rhs_val):
            return None
    fn, omega, phase, amp, offset = trig_side
    threshold = (float(rhs_val) - offset) / amp
    if amp < 0.0:
        eff_op = flip_op[eff_op]
    if not math.isfinite(threshold) or abs(threshold) >= 1.0:
        return None
    return (fn, omega, phase, eff_op, threshold)


_Interval = Tuple[float, float]


def _interval_ok(value: _Interval) -> Optional[_Interval]:
    lo, hi = value
    if math.isnan(lo) or math.isnan(hi) or lo > hi:
        return None
    return value


class _TimeTailIntervalParser:
    """Conservatively bound a pure-time expression over ``time`` in ``[T, inf)``.

    Mirrors the ``_NumericParser`` grammar but evaluates each subexpression to
    a closed interval enclosing every value it takes for ``time >= 0``.  Only
    operations with a sound, simple enclosure are supported; anything else
    yields ``None`` (unknown).  Boolean results are ``(0, 0)``, ``(1, 1)`` or
    ``(0, 1)`` (undetermined).
    """

    def __init__(
        self, tokens: Sequence[str], resolve: Callable[[str], Optional[_Interval]]
    ) -> None:
        self.tokens = list(tokens)
        self.resolve = resolve
        self.position = 0

    def peek(self) -> Optional[str]:
        return self.tokens[self.position] if self.position < len(self.tokens) else None

    def take(self) -> Optional[str]:
        token = self.peek()
        if token is not None:
            self.position += 1
        return token

    def parse(self) -> Optional[_Interval]:
        value = self.parse_expression()
        if value is None or self.position != len(self.tokens):
            return None
        return value

    @staticmethod
    def add(a: _Interval, b: _Interval) -> Optional[_Interval]:
        return _interval_ok((a[0] + b[0], a[1] + b[1]))

    @staticmethod
    def neg(a: _Interval) -> _Interval:
        return (-a[1], -a[0])

    @staticmethod
    def mul(a: _Interval, b: _Interval) -> Optional[_Interval]:
        products = [x * y for x in a for y in b]
        if any(math.isnan(p) for p in products):
            return None
        return (min(products), max(products))

    @classmethod
    def div(cls, a: _Interval, b: _Interval) -> Optional[_Interval]:
        if b[0] <= 0.0 <= b[1]:
            return None
        return cls.mul(a, (1.0 / b[1], 1.0 / b[0]))

    @staticmethod
    def monotone(
        func: Callable[[float], float], a: _Interval, lower_open: float
    ) -> Optional[_Interval]:
        if a[0] <= lower_open:
            return None
        values = []
        for x in a:
            try:
                values.append(func(x))
            except OverflowError:
                values.append(math.inf)
            except ValueError:
                return None
        return _interval_ok((values[0], values[1]))

    @staticmethod
    def compare(op: str, a: _Interval, b: _Interval) -> _Interval:
        if op in {"gt", "geq"}:
            a, b = b, a
            op = "lt" if op == "gt" else "leq"
        # Now decide ``a < b`` or ``a <= b``.
        strict = op == "lt"
        if (a[1] < b[0]) if strict else (a[1] <= b[0]):
            return (1.0, 1.0)
        if (a[0] >= b[1]) if strict else (a[0] > b[1]):
            return (0.0, 0.0)
        return (0.0, 1.0)

    def parse_expression(self) -> Optional[_Interval]:
        left = self.parse_term()
        while left is not None and self.peek() in {"+", "-"}:
            operator = self.take()
            right = self.parse_term()
            if right is None:
                return None
            left = self.add(left, right if operator == "+" else self.neg(right))
        return left

    def parse_term(self) -> Optional[_Interval]:
        left = self.parse_factor()
        while left is not None and self.peek() in {"*", "/"}:
            operator = self.take()
            right = self.parse_factor()
            if right is None:
                return None
            left = self.mul(left, right) if operator == "*" else self.div(left, right)
        return left

    def parse_factor(self) -> Optional[_Interval]:
        base = self.parse_unary()
        if base is None or self.peek() != "^":
            return base
        self.take()
        exponent = self.parse_factor()
        return None if exponent is None else self.power(base, exponent)

    @staticmethod
    def power(base: _Interval, exponent: _Interval) -> Optional[_Interval]:
        # Only a fixed non-negative exponent over a non-negative base, where
        # ``x ** e`` is monotone non-decreasing.
        if exponent[0] != exponent[1] or exponent[0] < 0 or base[0] < 0:
            return None
        e = exponent[0]
        values = []
        for x in base:
            try:
                values.append(x**e)
            except OverflowError:
                values.append(math.inf)
        return _interval_ok((values[0], values[1]))

    def parse_unary(self) -> Optional[_Interval]:
        if self.peek() == "+":
            self.take()
            return self.parse_unary()
        if self.peek() == "-":
            self.take()
            value = self.parse_unary()
            return self.neg(value) if value is not None else None
        return self.parse_primary()

    def parse_primary(self) -> Optional[_Interval]:
        token = self.peek()
        if token is None:
            return None
        if token == "(":
            self.take()
            value = self.parse_expression()
            if value is None or self.take() != ")":
                return None
            return value
        if re.fullmatch(r"(?:\d+(?:\.\d*)?|\.\d+)(?:[eE][+-]?\d+)?", token):
            self.take()
            value = float(token)
            return (value, value) if math.isfinite(value) else None
        if not _SBML_ID_TOKEN.fullmatch(token):
            return None
        is_call = (
            self.position + 1 < len(self.tokens)
            and self.tokens[self.position + 1] == "("
        )
        self.take()
        if not is_call:
            return self.resolve(token)
        name = token.lower()
        self.take()  # opening parenthesis
        arguments: List[_Interval] = []
        if self.peek() != ")":
            while True:
                argument = self.parse_expression()
                if argument is None:
                    return None
                arguments.append(argument)
                if self.peek() != ",":
                    break
                self.take()
        if self.take() != ")":
            return None
        return self.call(name, arguments)

    def call(self, name: str, args: List[_Interval]) -> Optional[_Interval]:
        order = _COMPARISON_ALIASES.get(name)
        if order is not None and len(args) == 2:
            return self.compare(order, args[0], args[1])
        if name in {"and", "or"} and args:
            if any(arg not in {(0.0, 0.0), (1.0, 1.0), (0.0, 1.0)} for arg in args):
                return None
            if name == "and":
                if any(arg == (0.0, 0.0) for arg in args):
                    return (0.0, 0.0)
                return (1.0, 1.0) if all(a == (1.0, 1.0) for a in args) else (0.0, 1.0)
            if any(arg == (1.0, 1.0) for arg in args):
                return (1.0, 1.0)
            return (0.0, 0.0) if all(a == (0.0, 0.0) for a in args) else (0.0, 1.0)
        if name == "not" and len(args) == 1 and args[0] in {(0.0, 0.0), (1.0, 1.0)}:
            return (1.0 - args[0][0], 1.0 - args[0][0])
        if name == "plus" and args:
            total: Optional[_Interval] = (0.0, 0.0)
            for arg in args:
                total = self.add(total, arg) if total is not None else None
            return total
        if name == "times" and args:
            product: Optional[_Interval] = (1.0, 1.0)
            for arg in args:
                product = self.mul(product, arg) if product is not None else None
            return product
        if name == "minus" and len(args) == 1:
            return self.neg(args[0])
        if name == "minus" and len(args) == 2:
            return self.add(args[0], self.neg(args[1]))
        if name == "divide" and len(args) == 2:
            return self.div(args[0], args[1])
        if name in {"pow", "power"} and len(args) == 2:
            return self.power(args[0], args[1])
        if name == "exp" and len(args) == 1:
            return self.monotone(math.exp, args[0], -math.inf)
        if name == "ln" and len(args) == 1:
            return self.monotone(math.log, args[0], 0.0)
        if name == "sqrt" and len(args) == 1 and args[0][0] >= 0:
            return self.monotone(math.sqrt, args[0], -math.inf)
        if name == "abs" and len(args) == 1:
            lo, hi = args[0]
            if lo >= 0:
                return (lo, hi)
            if hi <= 0:
                return (-hi, -lo)
            return (0.0, max(-lo, hi))
        return None


def _pure_time_trigger_truth_on_tail(
    expanded: str,
    is_time: Callable[[str], bool],
    resolve_constant: Callable[[str], Optional[float]],
    time_lower: float,
) -> Optional[bool]:
    """Return the trigger's truth if it is constant for every ``time >= time_lower``.

    ``True``/``False`` only when interval enclosure proves the value over all
    of ``[time_lower, inf)``; ``None`` when the trigger may change there or
    cannot be bounded.
    """

    tokens = _tokenize(expanded)
    if not tokens:
        return None

    def resolve(identifier: str) -> Optional[_Interval]:
        if is_time(identifier):
            return (float(time_lower), math.inf)
        value = resolve_constant(identifier)
        if value is None or not math.isfinite(value):
            return None
        return (value, value)

    bounds = _TimeTailIntervalParser(tokens, resolve).parse()
    if bounds is None:
        return None
    if bounds == (0.0, 0.0):
        return False
    if bounds[0] > 0.0 or bounds[1] < 0.0:
        return True
    return None


def _pure_time_trigger_crossings(
    event: SBMLEvent,
    context: EventTranslationContext,
    delay_seconds: float,
    *,
    delay_is_dynamic: bool = False,
) -> Optional[List[Tuple[str, bool]]]:
    """Resolve pure-time triggers (including assignmentRule calls) to rising edges.

    Returns a list of ``(bng_trigger_str, initial_value)`` pairs when the
    expanded trigger depends solely on ``time`` and compile-time constants, or
    ``None`` when the trigger is state-dependent or cannot be evaluated.
    """
    raw_trigger = str(event.trigger or "").strip()
    if not raw_trigger:
        return None

    expanded = _expand_pure_time_trigger(raw_trigger, context)
    if expanded is None:
        return None

    # Point-equality impulses (eq/neq) and discontinuous modulo/piecewise
    # triggers cannot be faithfully lowered by grid-sampled rising edges:
    # measure-zero impulses depend on grid alignment and periodic schedules
    # can fire beyond the sampling horizon.
    if re.search(
        r"\b(?:eq|neq|floor|ceil|mod|rem|quotient|if|piecewise)\s*\(",
        expanded,
        re.IGNORECASE,
    ):
        return None

    # Verify every non-function identifier in the expanded trigger is time or static.
    check_text = re.sub(r"\b[A-Za-z_][A-Za-z0-9_]*\s*\(", "(", expanded)
    for tok in re.findall(r"\b[A-Za-z_][A-Za-z0-9_]*\b", check_text):
        if _is_sbml_time_symbol(tok, context) or tok.lower() in {
            "pi",
            "exponentiale",
            "true",
            "false",
        }:
            continue
        if (
            context.resolve_native_state(tok) is not None
            or context.resolve_explicit_rate_rule_expression(tok) is not None
            or context.resolve_assignment_rule_expression(tok) is not None
        ):
            return None
        if not context.is_compile_time_constant(tok):
            cval = context.resolve_constant(tok)
            if cval is None or not math.isfinite(cval):
                return None

    def eval_at(t_val: float) -> Optional[bool]:
        def resolve(identifier: str) -> Optional[float]:
            if _is_sbml_time_symbol(identifier, context):
                return float(t_val)
            if identifier == "pi":
                return math.pi
            if identifier == "exponentiale":
                return math.e
            if context.is_compile_time_constant(identifier):
                return context.resolve_param(identifier)
            return context.resolve_constant(identifier)

        val = fold_numeric(expanded, resolve)
        if val is None or not math.isfinite(val):
            return None
        return bool(val != 0.0)

    v0 = eval_at(0.0)
    if v0 is None:
        return None

    horizon = max(float(getattr(context, "base_t_end", 10.0) or 10.0), 10.0)
    n_grid = max(2000, int(math.ceil(horizon * 200)))
    crossings: List[Tuple[str, bool, float]] = []
    falling_edges: List[Tuple[float, bool]] = []
    if event.trigger_initial_value is False and v0:
        crossings.append(("time >= 0", False, 0.0))

    prev_t = 0.0
    prev_v = v0
    for k in range(1, n_grid + 1):
        cur_t = horizon * (k / n_grid)
        cur_v = eval_at(cur_t)
        if cur_v is None:
            return None
        if (not prev_v) and cur_v:
            lo, hi = prev_t, cur_t
            for _ in range(60):
                mid = 0.5 * (lo + hi)
                mv = eval_at(mid)
                if mv is None:
                    return None
                if mv:
                    hi = mid
                else:
                    lo = mid
            t_cross = 0.5 * (lo + hi)
            v_cross = eval_at(t_cross)
            if v_cross is None:
                return None
            if not crossings or abs(t_cross - crossings[-1][2]) > 1e-12:
                if t_cross <= 1e-15 and not v0:
                    crossings.append(("time > 0", True, 0.0))
                else:
                    op_str = ">=" if v_cross else ">"
                    crossings.append(
                        (f"time {op_str} {_format_number(t_cross)}", True, t_cross)
                    )
        elif prev_v and (not cur_v):
            lo, hi = prev_t, cur_t
            for _ in range(60):
                mid = 0.5 * (lo + hi)
                mv = eval_at(mid)
                if mv is None:
                    return None
                if mv:
                    lo = mid
                else:
                    hi = mid
            t_fall = 0.5 * (lo + hi)
            v_fall = eval_at(t_fall)
            if v_fall is None:
                return None
            if not falling_edges or abs(t_fall - falling_edges[-1][0]) > 1e-12:
                falling_edges.append((t_fall, bool(v_fall)))
        prev_t, prev_v = cur_t, cur_v

    if not getattr(context, "horizon_specified", True):
        # No simulation horizon was given, so the grid above only covers a
        # default window.  Its edges are complete -- and independent of any
        # horizon -- only if the trigger provably keeps its final value for
        # every later time; otherwise leave the event untranslated rather
        # than bake in a horizon the source never stated.
        def resolve_constant(identifier: str) -> Optional[float]:
            if identifier == "pi":
                return math.pi
            if identifier == "exponentiale":
                return math.e
            if context.is_compile_time_constant(identifier):
                return context.resolve_param(identifier)
            return context.resolve_constant(identifier)

        tail = _pure_time_trigger_truth_on_tail(
            expanded,
            lambda identifier: _is_sbml_time_symbol(identifier, context),
            resolve_constant,
            horizon,
        )
        if tail is None or tail != prev_v:
            return None

    if event.trigger_persistent is False and delay_is_dynamic:
        windowed: List[Tuple[str, bool, float]] = []
        for trig_str, init_val, t_rise in crossings:
            matching_fall = next(
                ((tf, vf) for tf, vf in falling_edges if tf > t_rise + 1e-12),
                None,
            )
            if matching_fall is not None:
                t_fall, v_fall = matching_fall
                fall_op = "<=" if v_fall else "<"
                windowed.append(
                    (
                        f"({trig_str}) && (time {fall_op} {_format_number(t_fall)})",
                        init_val,
                        t_rise,
                    )
                )
            else:
                windowed.append((trig_str, init_val, t_rise))
        crossings = windowed
    elif event.trigger_persistent is False and delay_seconds > 0:
        filtered: List[Tuple[str, bool, float]] = []
        for trig_str, init_val, t_rise in crossings:
            stayed_true = True
            for step in range(1, 33):
                probe = t_rise + delay_seconds * (step / 32.0)
                pv = eval_at(probe)
                if pv is not True:
                    stayed_true = False
                    break
            if stayed_true:
                filtered.append((trig_str, init_val, t_rise))
        crossings = filtered

    if not crossings:
        return None
    return [(trig_str, init_val) for trig_str, init_val, _ in crossings]


def _lower_native_event(
    event: SBMLEvent, context: EventTranslationContext
) -> Optional[List[NativeEventEntry]]:
    """Lower one SBML event to the native event runtime, or return ``None``."""

    is_ssa = str(context.method or "ode").lower() in {"ssa", "stochastic"}
    ssa_continuous_observables: Set[str] = set()
    if is_ssa:
        if context.has_reaction_reading_rate_rule:
            return None
        # Hybrid SSA supports exact analytical continuous drift for SBML
        # rateRules whose rate is a finite constant (e.g., periodic clocks
        # dt/dt = 1 in SBML distrib models) coupled with discrete SSA jumps.
        # Non-constant / nonlinear continuous rateRules coupled to discrete
        # reactions must fail closed rather than be approximated as Poisson
        # jumps.
        for ident in re.findall(r"[A-Za-z_][A-Za-z0-9_]*", str(event.trigger or "")):
            explicit_rate = context.resolve_explicit_rate_rule_expression(ident)
            if explicit_rate is None:
                continue
            folded_rate = _native_fold_term_text(explicit_rate, context)
            if folded_rate is None or not math.isfinite(folded_rate):
                if context.has_reactions:
                    return None
                continue
            if folded_rate != 0.0:
                resolved = context.resolve_native_state(ident)
                if resolved is not None:
                    ssa_continuous_observables.add(resolved.observable)

    priority: Optional[str] = None
    if event.priority:
        static_priority = _native_fold_term_text(event.priority, context)
        if static_priority is not None and math.isfinite(static_priority):
            priority = _format_number(static_priority)
        else:
            dynamic_priority = _native_continuous_expression(event.priority, context)
            if dynamic_priority is None:
                return None
            priority = dynamic_priority[0]
    delay: Optional[str] = None
    delay_seconds = 0.0
    delay_is_dynamic = False
    if event.delay:
        static_delay = _native_fold_term_text(event.delay, context)
        if static_delay is not None:
            if not math.isfinite(static_delay) or static_delay < 0:
                return None
            delay_seconds = static_delay
            if static_delay > 0:
                delay = _format_number(static_delay)
        else:
            dynamic_delay = _native_continuous_expression(event.delay, context)
            if dynamic_delay is None:
                return None
            delay = dynamic_delay[0]
            delay_is_dynamic = True
    trigger_context = context
    if context.scheduled_events_present:
        instant = _native_fixed_trigger_instant(event.trigger, context)
        if instant is not None:
            execution_instant = instant + delay_seconds
            if all(
                abs(execution_instant - scheduled) > 1e-9
                for scheduled in context.scheduled_execution_times
            ):
                # This event cannot execute at a scheduled phase boundary,
                # so the two mechanisms have a defined order.
                trigger_context = replace(context, scheduled_events_present=False)
    trigger = _native_trigger_expression(
        event, trigger_context, instantaneous=delay is None
    )
    pure_time_triggers: Optional[List[Tuple[str, bool]]] = None
    aux_entries: List[NativeEventEntry] = []
    or_all_triggers: List[str] = []
    if trigger is None:
        disj_parsed = parse_disjunctive_trigger_ast(event.trigger, trigger_context)
        if disj_parsed is None:
            if not trigger_context.scheduled_events_present:
                pure_time_triggers = _pure_time_trigger_crossings(
                    event,
                    trigger_context,
                    delay_seconds,
                    delay_is_dynamic=delay_is_dynamic,
                )
            if not pure_time_triggers:
                return None
            trigger = pure_time_triggers[0][0]
        else:
            leaves, bool_ast = disj_parsed
            event_key = (str(event.id or ""), str(event.trigger or ""))
            or_spec = context.or_trigger_vars.get(event_key)
            if or_spec is None:
                return None
            gate_var, leaf_vars = or_spec
            if len(leaf_vars) != len(leaves):
                return None
            gate_target = context.resolve_native_state(gate_var)
            if gate_target is None:
                return None
            leaf_targets: List[NativeStateTarget] = []
            leaf_conditions: List[Tuple[str, str]] = []
            for (op, lhs, rhs), p_var in zip(leaves, leaf_vars):
                p_target = context.resolve_native_state(p_var)
                if p_target is None:
                    return None
                rise_cond = _native_comparison_expression(
                    lhs, rhs, op, event, trigger_context
                )
                fall_cond = _native_comparison_expression(
                    lhs, rhs, _COMPARISON_COMPLEMENTS[op], event, trigger_context
                )
                if rise_cond is None or fall_cond is None:
                    return None
                fall_cond = _shift_fall_comparison(fall_cond, rhs, trigger_context)
                leaf_targets.append(p_target)
                leaf_conditions.append((rise_cond, fall_cond))
            idx_match = re.search(r"(\d+)$", gate_var)
            base_idx = (int(idx_match.group(1)) if idx_match else 0) * 64
            base_id = event.id or "event"
            for m, (p_target, (rise_cond, fall_cond)) in enumerate(
                zip(leaf_targets, leaf_conditions)
            ):
                p_obs = p_target.observable
                rise_trig = f"({rise_cond}) && ({p_obs} < 0.5)"
                fall_trig = f"({fall_cond}) && ({p_obs} > 0.5)"
                or_all_triggers.extend((rise_trig, fall_trig))
                aux_entries.append(
                    NativeEventEntry(
                        identifier=f"{base_id}__or_rise_{m}",
                        trigger=rise_trig,
                        initial_value=False,
                        persistent=True,
                        use_values_from_trigger_time=True,
                        delay=None,
                        priority=_format_number(1e13 + base_idx + 2 * m),
                        assignments=((p_obs, "1"),),
                    )
                )
                aux_entries.append(
                    NativeEventEntry(
                        identifier=f"{base_id}__or_fall_{m}",
                        trigger=fall_trig,
                        initial_value=False,
                        persistent=True,
                        use_values_from_trigger_time=True,
                        delay=None,
                        priority=_format_number(1e13 + base_idx + 2 * m + 1),
                        assignments=((p_obs, "0"),),
                    )
                )
            d_expr = _render_disjunctive_formula(
                bool_ast, [target_item.observable for target_item in leaf_targets]
            )
            gate_obs = gate_target.observable
            if event.trigger_initial_value is False:
                gate_trig = f"(time >= 0) && ({gate_obs} < 0.5)"
                gate_pers = True
                gate_id = f"{base_id}__or_gate"
            else:
                gate_trig = f"(({d_expr}) < 0.5) && ({gate_obs} < 0.5)"
                gate_pers = False
                gate_id = f"{base_id}__or_arm"
            aux_entries.append(
                NativeEventEntry(
                    identifier=gate_id,
                    trigger=gate_trig,
                    initial_value=False,
                    persistent=gate_pers,
                    use_values_from_trigger_time=True,
                    delay=None,
                    priority=_format_number(1e12 + base_idx),
                    assignments=((gate_obs, "1"),),
                )
            )
            trigger = f"({gate_obs} >= 0.5) && (({d_expr}) >= 0.5)"
            or_all_triggers.extend((gate_trig, trigger))
    if trigger is None:
        return None
    if (
        is_ssa
        and context.has_reactions
        and ssa_continuous_observables
        and any(
            not _is_ssa_affine_trigger_expression(trig, ssa_continuous_observables)
            for trig in (or_all_triggers or [trigger])
        )
    ):
        return None
    resolved_assignments: List[
        Tuple[str, str, Optional[NativeStateTarget], Optional[str]]
    ] = []
    for assignment in event.assignments:
        variable, expression = _event_assignment(assignment)
        target = context.resolve_native_state(variable)
        if target is None:
            parameter = context.resolve_native_parameter(variable)
            if parameter is None:
                return None
            resolved_assignments.append((variable, expression, None, parameter))
        else:
            resolved_assignments.append((variable, expression, target, None))
    if not resolved_assignments:
        return None

    use_trigger_values = event.use_values_from_trigger_time is not False
    needs_exec_volume_scale = (
        delay is not None
        and use_trigger_values
        and any(
            target is not None and target.volume_observable is not None
            for _, _, target, _ in resolved_assignments
        )
    )
    if needs_exec_volume_scale:
        # Per SBML L3V2 Core Sec. 4.12.5, useValuesFromTriggerTime="true"
        # evaluates the concentration RHS at trigger time, while converting
        # concentration to amount uses the compartment size at execution time.
        # Lower into a trigger-time snapshot event paired with an immediate
        # high-priority execution-time applier.
        event_key = (
            str(event.id or ""),
            str(event.trigger or ""),
            str(event.delay or ""),
        )
        snapshot_spec = context.delayed_volume_snapshots.get(event_key)
        if snapshot_spec is None:
            return None
        arm_var, snap_vars = snapshot_spec
        arm_target = context.resolve_native_state(arm_var)
        if arm_target is None or len(snap_vars) != len(resolved_assignments):
            return None
        trigger_assignments: List[Tuple[str, str]] = []
        apply_assignments: List[Tuple[str, str]] = []
        snap_targets: List[Optional[NativeStateTarget]] = []
        for (variable, expression, target, parameter), snap_var in zip(
            resolved_assignments, snap_vars
        ):
            if target is None:
                snap_targets.append(None)
                continue
            snap_target = context.resolve_native_state(snap_var)
            if snap_target is None:
                return None
            snap_targets.append(snap_target)
        for (variable, expression, target, parameter), snap_target in zip(
            resolved_assignments, snap_targets
        ):
            if target is None:
                assert parameter is not None
                folded_param = _native_fold_term_text(expression, context)
                if folded_param is None or not math.isfinite(folded_param):
                    return None
                apply_assignments.append((parameter, _format_number(folded_param)))
                continue
            assert snap_target is not None
            if target.volume_observable:
                unscaled_target = replace(
                    target, volume_observable=None, amount_factor=1.0
                )
                snap_expr = _native_value_expression(
                    expression, unscaled_target, context
                )
                if snap_expr is None:
                    return None
                trigger_assignments.append((snap_target.observable, snap_expr))
                # Per SBML Test Suite 01779, all event assignments execute
                # simultaneously against the pre-event compartment volume, not
                # the post-event volume assigned by the same event.
                apply_assignments.append(
                    (
                        target.observable,
                        f"({snap_target.observable}) * {target.volume_observable}",
                    )
                )
            else:
                snap_expr = _native_value_expression(expression, target, context)
                if snap_expr is None:
                    return None
                trigger_assignments.append((snap_target.observable, snap_expr))
                apply_assignments.append((target.observable, snap_target.observable))
        trigger_assignments.append((arm_target.observable, "1"))
        apply_assignments.append((arm_target.observable, "0"))
        return [
            *aux_entries,
            NativeEventEntry(
                identifier=event.id or "event",
                trigger=trigger,
                initial_value=event.trigger_initial_value is not False,
                persistent=event.trigger_persistent is not False,
                use_values_from_trigger_time=True,
                delay=delay,
                priority=priority,
                assignments=tuple(trigger_assignments),
            ),
            NativeEventEntry(
                identifier=f"{event.id or 'event'}__exec_scale",
                trigger=f"{arm_target.observable} >= 0.5",
                initial_value=True,
                persistent=True,
                use_values_from_trigger_time=False,
                delay=None,
                priority="1e100",
                assignments=tuple(apply_assignments),
            ),
        ]

    assignments: List[Tuple[str, str]] = []
    for variable, expression, target, parameter in resolved_assignments:
        if target is None:
            assert parameter is not None
            value = _native_fold_term_text(expression, context)
            if value is not None and math.isfinite(value):
                assignments.append((parameter, _format_number(value)))
            elif str(getattr(event, "id", "") or "").startswith("__distrib_ia_"):
                unit_target = NativeStateTarget(
                    observable=parameter, amount_factor=1.0, compartment=""
                )
                rendered_param = _native_value_expression(
                    expression, unit_target, context
                )
                if rendered_param is None:
                    return None
                assignments.append((parameter, rendered_param))
            else:
                return None
        else:
            value = _native_value_expression(expression, target, context)
            if value is None:
                return None
            assignments.append((target.observable, value))
    if pure_time_triggers is not None:
        return [
            NativeEventEntry(
                identifier=(
                    event.id or "event"
                    if idx == 0
                    else f"{event.id or 'event'}__t_{idx}"
                ),
                trigger=trig_str,
                initial_value=init_val,
                persistent=event.trigger_persistent is not False,
                use_values_from_trigger_time=use_trigger_values,
                delay=delay,
                priority=priority,
                assignments=tuple(assignments),
            )
            for idx, (trig_str, init_val) in enumerate(pure_time_triggers)
        ]
    return [
        *aux_entries,
        NativeEventEntry(
            identifier=event.id or "event",
            trigger=trigger,
            initial_value=event.trigger_initial_value is not False,
            persistent=event.trigger_persistent is not False,
            use_values_from_trigger_time=use_trigger_values,
            delay=delay,
            priority=priority,
            assignments=tuple(assignments),
        ),
    ]


def _native_simultaneous_order_refusal(
    entries: Sequence[NativeEventEntry],
) -> Optional[str]:
    """Return why the events of a model cannot be ordered, or ``None``.

    A model with one event needs no order: nothing else is executed at the
    same instant.  A model with several events does: two events that are
    triggered at the same instant are executed simultaneously, and the
    specification only defines that order through the events' priorities.
    """

    return None


def lower_native_events(
    events: Sequence[SBMLEvent], context: EventTranslationContext
) -> NativeEventLowering:
    """Lower the SBML events into the native ``bng3_events`` block.

    The native runtime detects trigger rising edges at continuous ODE roots
    or after stochastic jumps, so it executes a state-dependent trigger that
    no finite list of scheduled actions can express. Several events may share
    the block: the runtime orders simultaneous events by priority and
    re-tests every trigger after each execution.
    """

    if not events:
        return NativeEventLowering(None)
    if context.unapplied_algebraic_rule:
        # The source model has an algebraic rule the Atomizer did not apply,
        # so the generated model does not reproduce the source dynamics and
        # the trigger cannot be evaluated on it.
        return NativeEventLowering(None)
    if str(context.method or "ode").lower() not in {
        "ode",
        "cvode",
        "ssa",
        "stochastic",
    }:
        # Native trigger checks are implemented for continuous ODE roots and
        # stochastic state jumps, not for the partitioned simulators.
        return NativeEventLowering(None)
    entries: List[NativeEventEntry] = []
    for event in events:
        event_entries = _lower_native_event(event, context)
        if not event_entries:
            return NativeEventLowering(None)
        entries.extend(event_entries)
    refusal = _native_simultaneous_order_refusal(entries)
    if refusal is not None:
        return NativeEventLowering(None, refusal)
    lines = ["begin bng3_events version 1"]
    for entry in entries:
        lines.append(f'  event "{entry.identifier}"')
        lines.append(f"    trigger: {entry.trigger}")
        lines.append(
            "    initial_value: " + ("true" if entry.initial_value else "false")
        )
        lines.append("    persistent: " + ("true" if entry.persistent else "false"))
        lines.append(
            "    use_values_from_trigger_time: "
            + ("true" if entry.use_values_from_trigger_time else "false")
        )
        if entry.delay:
            lines.append(f"    delay: {entry.delay}")
        if entry.priority is not None:
            lines.append(f"    priority: {entry.priority}")
        for observable, value in entry.assignments:
            lines.append(f"    assignment: {observable} = {value}")
        lines.append("  end event")
    lines.append("end bng3_events")
    return NativeEventLowering("\n".join(lines))


def synthesize_native_event_block(
    events: Sequence[SBMLEvent], context: EventTranslationContext
) -> Optional[str]:
    """Lower the SBML events into the native ``bng3_events`` block.

    The native runtime detects the trigger's rising edge with continuous root
    finding, so it executes a state-dependent trigger that no finite list of
    scheduled actions can express.  The supported subclass is deliberately
    narrow: a continuous trigger, a finite nonnegative delay evaluated at its
    trigger time, a static priority, and assignments to observable state.
    """

    return lower_native_events(events, context).block


def _group_trigger_is_independent_of_assignments(
    events: Sequence[SBMLEvent], event: SBMLEvent
) -> bool:
    """True when no event of a group assigns a symbol the shared trigger reads.

    The events that share one trigger cross at the same instant, because the
    model state evolves identically until the first crossing and the
    assignments happen at the crossing.  An assignment to a symbol the trigger
    reads could make the trigger re-enter after the crossing, and then the
    crossings of the group would differ, so the group would not be one
    simultaneous execution and could not be ordered by its priorities.
    """

    trigger_symbols = {
        standardize_name(identifier)
        for identifier in re.findall(r"\b[A-Za-z_][A-Za-z0-9_]*\b", event.trigger or "")
    }
    for group_event in events:
        if group_event.trigger.strip() != event.trigger.strip():
            continue
        for assignment in group_event.assignments:
            variable, _expression = _event_assignment(assignment)
            if standardize_name(variable) in trigger_symbols:
                return False
    return True


# The refusal for a group of simultaneous events that share a priority and
# disagree about the value of a shared target.
_EQUAL_PRIORITY_CONFLICT_REFUSAL = (
    "simultaneous equal-priority events assign conflicting values to a "
    "shared target; the specification requires a random execution order"
)


def _equal_priority_conflicts(
    members: Sequence[Tuple[float, Sequence[Tuple[str, str, float]]]],
) -> List[Tuple[str, str]]:
    """Return the shared targets that two equal-priority events assign
    differently.

    SBML leaves the execution order of two simultaneous events that share a
    priority undefined: they are executed in a random order, so the order
    differs from run to run.  When their assignments disagree on a shared
    target the outcome depends on that order, so the group cannot be
    serialized into one deterministic action sequence.  The conflict is
    reported instead of being resolved by an arbitrary order.
    """
    tiers: dict[float, List[Sequence[Tuple[str, str, float]]]] = {}
    for priority, sets in members:
        tiers.setdefault(priority, []).append(sets)
    conflicts: List[Tuple[str, str]] = []
    for tier in tiers.values():
        if len(tier) < 2:
            continue
        for index in range(len(tier)):
            left = {(kind, target): value for kind, target, value in tier[index]}
            for other in range(index + 1, len(tier)):
                right = {(kind, target): value for kind, target, value in tier[other]}
                for key in sorted(set(left) & set(right)):
                    if left[key] != right[key]:
                        conflicts.append((key[1], f"{left[key]} != {right[key]}"))
    return conflicts


def synthesize_event_actions(
    events: Sequence[SBMLEvent], context: EventTranslationContext
) -> EventTranslationResult:
    """Translate safe fixed-time events and report all rejected events."""

    untranslated: List[Tuple[SBMLEvent, str]] = []
    scheduled: List[
        Tuple[
            float,
            List[Tuple[str, str, float]],
            float,
            Optional[SBMLEvent],
            bool,
            List[Tuple[str, float]],
        ]
    ] = []
    scheduled_values: List[Tuple[float, str, float]] = []
    scheduled_times: Tuple[float, ...] = ()
    horizon_limited = 0
    distribution_events: List[SBMLEvent] = []
    remaining_events: List[SBMLEvent] = []
    for event in events:
        has_distribution_draw = any(
            re.search(r"\bdistrib_[A-Za-z0-9_]+\s*\(", _event_assignment(item)[1])
            for item in event.assignments
        )
        if has_distribution_draw or str(getattr(event, "id", "") or "").startswith(
            "__distrib_ia_"
        ):
            distribution_events.append(event)
        else:
            remaining_events.append(event)
    if distribution_events:
        untranslated.extend(
            (event, "SBML distrib draws require native event execution")
            for event in distribution_events
        )
    events = remaining_events
    # Deterministic crossings cannot stand in for state changes caused by
    # stochastic reaction jumps.
    if context.method.lower() == "ssa" and not context.static_event_state:
        stochastic_events: List[SBMLEvent] = []
        for event in events:
            if parse_time_threshold(event.trigger) is None:
                untranslated.append(
                    (
                        event,
                        "state-triggered SBML events require stochastic jump "
                        "scheduling",
                    )
                )
            else:
                stochastic_events.append(event)
        events = stochastic_events

    if context.unapplied_algebraic_rule:
        # The source model has an algebraic rule the Atomizer did not apply,
        # so the generated model does not reproduce the source dynamics.  A
        # state-dependent event therefore cannot be scheduled, and it cannot
        # be certified inactive either: the trigger may well become true in
        # the source model.  Only an event whose trigger is the simulation
        # time alone is independent of the model's dynamics.
        remaining_events: List[SBMLEvent] = []
        for event in events:
            trigger = str(event.trigger or "").strip()
            if trigger and parse_time_threshold(trigger) is None:
                untranslated.append(
                    (
                        event,
                        "the model's algebraic rule is not applied, so the "
                        "event's trigger cannot be evaluated",
                    )
                )
            else:
                remaining_events.append(event)
        events = remaining_events

    def fold(
        expression: str,
        time_value: Optional[float] = None,
        dynamic_values: Optional[Mapping[str, float]] = None,
        event_context: Optional[SBMLEvent] = None,
    ) -> Optional[float]:
        if time_value is not None:
            expression = re.sub(
                r"\btime\b", _format_number(time_value), expression, flags=re.IGNORECASE
            )
        expression = context.expand_functions(expression)

        def resolve(identifier: str) -> Optional[float]:
            if dynamic_values is not None and identifier in dynamic_values:
                return dynamic_values[identifier]
            if event_context is not None:
                reaction_rate = context.resolve_reaction_rate_for_event(
                    identifier, event_context
                )
                if reaction_rate is not None:
                    return reaction_rate
            if context.is_compile_time_constant(identifier):
                value = context.resolve_param(identifier)
                if value is not None:
                    return value
            return context.resolve_constant(identifier)

        return fold_numeric(expression, resolve)

    def fold_initial(expression: str) -> Optional[float]:
        expression = context.expand_functions(str(expression or ""))
        expression = re.sub(r"\btime\b", "0", expression, flags=re.IGNORECASE)
        return fold_numeric(expression, context.resolve_initial_value)

    # Freeze an initial-state gate only when no distinct or delayed event can
    # change it before the shared trigger edge is queued.
    static_initial_gates_are_safe = (
        context.static_event_state
        and bool(events)
        and all(
            not str(event.delay or "").strip()
            and str(event.trigger or "").strip() == str(events[0].trigger or "").strip()
            and (
                not event.priority
                or fold(event.priority, event_context=event) is not None
            )
            for event in events
        )
    )

    def fold_static_event_gate(
        expression: str, event_context: SBMLEvent
    ) -> Optional[float]:
        value = fold(expression, event_context=event_context)
        if value is not None or not static_initial_gates_are_safe:
            return value
        return fold_initial(expression)

    def fold_at_state(
        expression: str,
        time_value: float,
        state_values: Optional[Mapping[str, float]] = None,
        event_context: Optional[SBMLEvent] = None,
        *,
        priority_evaluation: bool = False,
    ) -> Optional[float]:
        """Fold an event value using only proven state trajectories."""
        values = dict(state_values or {})
        expanded = context.expand_functions(str(expression or ""))

        def delayed_state_value(identifier: str, query_time: float) -> Optional[float]:
            if query_time <= 0:
                initial = context.resolve_initial_value(identifier)
                return float(initial) if initial is not None else None
            trajectory = (
                context.resolve_affine_rate_for_event(identifier, event_context)
                if event_context is not None
                else context.resolve_affine_rate(identifier)
            )
            if trajectory is not None:
                initial, slope = trajectory
                value = initial + slope * query_time
                return value if math.isfinite(value) else None
            exponential = (
                context.resolve_exponential_rate_for_event(identifier, event_context)
                if event_context is not None
                else context.resolve_exponential_rate(identifier)
            )
            if exponential is None:
                square_linear = (
                    context.resolve_square_linear_rate_for_event(
                        identifier, event_context
                    )
                    if event_context is not None
                    else None
                )
                if square_linear is None:
                    return None
                initial, squared_slope = square_linear
                radicand = initial * initial + squared_slope * query_time
                return math.sqrt(radicand) if radicand >= 0 else None
            initial, exponent = exponential
            try:
                value = initial * math.exp(exponent * query_time)
            except OverflowError:
                return None
            return value if math.isfinite(value) else None

        def rate_of_state_value(identifier: str, query_time: float) -> Optional[float]:
            affine = (
                context.resolve_affine_priority_rate(identifier, event_context)
                if priority_evaluation and event_context is not None
                else (
                    context.resolve_affine_rate_for_event(identifier, event_context)
                    if event_context is not None
                    else context.resolve_affine_rate(identifier)
                )
            )
            if affine is not None:
                return float(affine[1]) if math.isfinite(affine[1]) else None
            exponential = (
                context.resolve_exponential_rate_for_event(identifier, event_context)
                if event_context is not None
                else context.resolve_exponential_rate(identifier)
            )
            if exponential is not None:
                initial, exponent = exponential
                try:
                    rate = exponent * initial * math.exp(exponent * query_time)
                except OverflowError:
                    return None
                return rate if math.isfinite(rate) else None
            square_linear = (
                context.resolve_square_linear_rate_for_event(identifier, event_context)
                if event_context is not None
                else None
            )
            if square_linear is None:
                return None
            initial, squared_slope = square_linear
            radicand = initial * initial + squared_slope * query_time
            if radicand <= 0:
                return None
            rate = squared_slope / (2.0 * math.sqrt(radicand))
            return rate if math.isfinite(rate) else None

        class DelayHistoryRewriter(ast.NodeTransformer):
            def visit_Call(self, node: ast.Call) -> ast.AST:
                if (
                    isinstance(node.func, ast.Name)
                    and node.func.id.lower() == "rateof"
                    and len(node.args) == 1
                    and isinstance(node.args[0], ast.Name)
                ):
                    value = rate_of_state_value(node.args[0].id, time_value)
                    if value is not None:
                        return ast.copy_location(ast.Constant(value=value), node)
                if (
                    isinstance(node.func, ast.Name)
                    and node.func.id.lower() == "delay"
                    and len(node.args) == 2
                    and isinstance(node.args[0], ast.Name)
                ):
                    duration = fold(
                        ast.unparse(node.args[1]), event_context=event_context
                    )
                    if (
                        duration is not None
                        and math.isfinite(duration)
                        and duration >= 0
                    ):
                        value = delayed_state_value(
                            node.args[0].id, time_value - duration
                        )
                        if value is not None:
                            return ast.copy_location(ast.Constant(value=value), node)
                return self.generic_visit(node)

        source = expanded
        try:
            tree = ast.parse(expanded, mode="eval")
        except (TypeError, ValueError, SyntaxError):
            tree = None
        if tree is not None:
            rewritten = ast.unparse(DelayHistoryRewriter().visit(tree))
            if not _preserves_hyphenated_ids(source, rewritten):
                return None
            expanded = rewritten
        identifiers = set(re.findall(r"\b[A-Za-z_][A-Za-z0-9_]*\b", expanded))
        for identifier in identifiers:
            if identifier in values:
                continue
            if event_context is not None and context.static_event_state:
                prior_values = [
                    value
                    for execution_time, symbol, value in scheduled_values
                    if symbol == standardize_name(identifier)
                    and execution_time < time_value
                ]
                if prior_values:
                    values[identifier] = prior_values[-1]
                    continue
                initial = context.resolve_initial_value(identifier)
                if initial is not None and math.isfinite(initial):
                    values[identifier] = float(initial)
                    continue
            trajectory = (
                context.resolve_affine_priority_rate(identifier, event_context)
                if priority_evaluation and event_context is not None
                else (
                    context.resolve_affine_rate_for_event(identifier, event_context)
                    if event_context is not None
                    else context.resolve_affine_rate(identifier)
                )
            )
            try:
                if trajectory is not None:
                    initial, slope = trajectory
                    value = initial + slope * time_value
                else:
                    exponential = (
                        context.resolve_exponential_rate_for_event(
                            identifier, event_context
                        )
                        if event_context is not None
                        else context.resolve_exponential_rate(identifier)
                    )
                    if exponential is not None:
                        initial, exponent = exponential
                        value = initial * math.exp(exponent * time_value)
                    else:
                        square_linear = (
                            context.resolve_square_linear_rate_for_event(
                                identifier, event_context
                            )
                            if event_context is not None
                            else None
                        )
                        if square_linear is not None:
                            initial, squared_slope = square_linear
                            radicand = initial * initial + squared_slope * time_value
                            if radicand < 0:
                                continue
                            value = math.sqrt(radicand)
                        elif event_context is not None:
                            assignment_value = (
                                context.resolve_priority_assignment_value
                                if priority_evaluation
                                else context.resolve_assignment_rule_value_for_event
                            )(identifier, time_value, event_context, values)
                            if assignment_value is not None:
                                value = assignment_value
                            else:
                                initial_parameter = (
                                    context.resolve_priority_initial_parameter_value(
                                        identifier
                                    )
                                    if priority_evaluation
                                    else None
                                )
                                earlier_parameter_write = any(
                                    standardize_name(symbol)
                                    == standardize_name(identifier)
                                    and execution_time < time_value
                                    for execution_time, symbol, _value in scheduled_values
                                )
                                if (
                                    initial_parameter is not None
                                    and math.isfinite(initial_parameter)
                                    and not earlier_parameter_write
                                ):
                                    values[identifier] = float(initial_parameter)
                                    continue
                                reaction_rate = (
                                    context.resolve_priority_reaction_rate_for_event(
                                        identifier, event_context, values
                                    )
                                    if priority_evaluation
                                    else context.resolve_reaction_rate_for_event(
                                        identifier, event_context
                                    )
                                )
                                if reaction_rate is None:
                                    continue
                                value = reaction_rate
                        else:
                            continue
            except OverflowError:
                continue
            if math.isfinite(value):
                values[identifier] = value

        def numeric_ast(node: ast.AST) -> Optional[float | bool]:
            if isinstance(node, ast.Constant) and isinstance(
                node.value, (int, float, bool)
            ):
                return node.value
            if isinstance(node, ast.UnaryOp) and isinstance(
                node.op, (ast.UAdd, ast.USub, ast.Not)
            ):
                value = numeric_ast(node.operand)
                if value is None:
                    return None
                if isinstance(node.op, ast.Not):
                    return not bool(value)
                return value if isinstance(node.op, ast.UAdd) else -value
            if isinstance(node, ast.BinOp) and isinstance(
                node.op, (ast.Add, ast.Sub, ast.Mult, ast.Div, ast.Pow)
            ):
                left, right = numeric_ast(node.left), numeric_ast(node.right)
                if left is None or right is None:
                    return None
                try:
                    if isinstance(node.op, ast.Add):
                        return left + right
                    if isinstance(node.op, ast.Sub):
                        return left - right
                    if isinstance(node.op, ast.Mult):
                        return left * right
                    if isinstance(node.op, ast.Div):
                        return left / right if right != 0 else None
                    return left**right
                except (OverflowError, TypeError, ValueError, ZeroDivisionError):
                    return None
            if isinstance(node, ast.Compare) and len(node.ops) == 1:
                left, right = numeric_ast(node.left), numeric_ast(node.comparators[0])
                if left is None or right is None:
                    return None
                operator = node.ops[0]
                if isinstance(operator, ast.Lt):
                    return left < right
                if isinstance(operator, ast.LtE):
                    return left <= right
                if isinstance(operator, ast.Gt):
                    return left > right
                if isinstance(operator, ast.GtE):
                    return left >= right
                if isinstance(operator, ast.Eq):
                    return left == right
                if isinstance(operator, ast.NotEq):
                    return left != right
            return None

        class TimeConditionalRewriter(ast.NodeTransformer):
            def visit_Call(self, node: ast.Call) -> ast.AST:
                node = self.generic_visit(node)
                if (
                    isinstance(node.func, ast.Name)
                    and node.func.id == "_event_if"
                    and len(node.args) == 3
                ):
                    condition = numeric_ast(node.args[0])
                    if condition is not None:
                        return self.visit(node.args[1 if bool(condition) else 2])
                return node

        timed_expression = re.sub(
            r"\btime\b", _format_number(time_value), expanded, flags=re.IGNORECASE
        )
        timed_expression = re.sub(
            r"\bif\s*\(", "_event_if(", timed_expression, flags=re.IGNORECASE
        )
        try:
            timed_tree = ast.parse(timed_expression, mode="eval")
            reduced_expression = ast.unparse(
                TimeConditionalRewriter().visit(timed_tree)
            )
            reduced_expression = reduced_expression.replace("_event_if(", "if(")
        except (TypeError, ValueError, SyntaxError):
            reduced_expression = timed_expression.replace("_event_if(", "if(")
        if not _preserves_hyphenated_ids(timed_expression, reduced_expression):
            return None
        return fold(reduced_expression, dynamic_values=values)

    def simultaneous_priority_group_eligible(
        event: SBMLEvent,
        trigger_time: float,
        execution_time: float,
        delay: float,
    ) -> bool:
        if trigger_time <= 0 or len(events) < 2:
            return False
        threshold = parse_time_threshold(event.trigger)
        # A state trigger has no fixed threshold, so the group is checked
        # against the state instead: the events that share one trigger cross
        # at the same instant, because the model state evolves identically
        # until the first crossing and the assignments happen at the crossing.
        # That holds only when no event of the group assigns one of the
        # symbols the trigger reads, because such an assignment could make
        # the trigger re-enter and the crossings would then differ.
        state_trigger = threshold is None
        if state_trigger and not _group_trigger_is_independent_of_assignments(
            events, event
        ):
            return False
        for other_event in events:
            if other_event.trigger.strip() != event.trigger.strip():
                return False
            if (
                other_event.trigger_initial_value != event.trigger_initial_value
                or not other_event.use_values_from_trigger_time
            ):
                return False
            other_delay = (
                fold_at_state(
                    other_event.delay,
                    trigger_time,
                    event_context=other_event,
                )
                if other_event.delay
                else 0.0
            )
            if (
                other_delay is None
                or not math.isfinite(other_delay)
                or other_delay < 0
                or abs(other_delay - delay) > 1e-12
            ):
                return False
            if state_trigger:
                # The shared trigger crosses at the same instant, so the
                # executions coincide when the delays coincide.
                if abs(trigger_time + delay - execution_time) > 1e-12:
                    return False
                continue
            other_threshold = parse_time_threshold(other_event.trigger)
            if other_threshold is None:
                return False
            other_trigger_time = fold(other_threshold, event_context=other_event)
            if (
                other_trigger_time is None
                or abs(other_trigger_time - trigger_time) > 1e-12
            ):
                return False
            if (
                other_delay is None
                or not math.isfinite(other_delay)
                or other_delay < 0
                or abs(other_delay - delay) > 1e-12
                or abs(other_trigger_time + other_delay - execution_time) > 1e-12
            ):
                return False
        return True

    periodic_groups: dict[Tuple[str, str, float], List[SBMLEvent]] = {}
    periodic_handled: set[int] = set()
    periodic_converted = 0
    periodic_target_ids: set[str] = set()
    periodic_rate_state_ids: set[str] = set()
    periodic_changes: List[Tuple[float, Mapping[str, float]]] = []
    periodic_initial_values: dict[str, float] = {}
    event_proven_inactive: set[int] = set()
    for event in events:
        parsed = _parse_periodic_reset_trigger(event.trigger)
        if parsed is None:
            continue
        reset_identifier, operator, interval_expression = parsed
        interval = fold(interval_expression)
        if interval is None or interval <= 0:
            continue
        periodic_groups.setdefault((reset_identifier, operator, interval), []).append(
            event
        )

    for (reset_identifier, _operator, interval), group in periodic_groups.items():
        group_ids = {id(event) for event in group}
        periodic_handled.update(group_ids)
        delays = [0.0 if not event.delay else fold(event.delay) for event in group]
        delay = delays[0] if delays and delays[0] is not None else None
        assignments_by_event = [
            [_event_assignment(assignment) for assignment in event.assignments]
            for event in group
        ]
        group_targets = {
            variable
            for assignments in assignments_by_event
            for variable, _expression in assignments
        }
        valid = (
            not (group_targets & periodic_target_ids)
            and context.is_param(reset_identifier)
            and all(
                delay is not None
                and delay >= 0
                and math.isfinite(delay)
                and (delay == 0 or not event.use_values_from_trigger_time)
                and event_delay == delay
                and (not event.priority or fold(event.priority) is not None)
                and any(
                    variable == reset_identifier
                    and re.sub(r"[()\s]", "", expression).lower() == "time"
                    for variable, expression in assignments
                )
                and all(context.is_param(variable) for variable, _ in assignments)
                for event, assignments, event_delay in zip(
                    group, assignments_by_event, delays
                )
            )
            and all(
                variable == reset_identifier
                or sum(
                    variable == target
                    for assignments in assignments_by_event
                    for target, _expression in assignments
                )
                == 1
                for variable in group_targets
            )
            and not any(
                id(other) not in group_ids
                and any(
                    variable in group_targets
                    for assignment in other.assignments
                    for variable, _expression in [_event_assignment(assignment)]
                )
                for other in events
            )
        )
        initial_reset = context.resolve_initial_value(reset_identifier)
        current_values = {
            variable: context.resolve_initial_value(variable)
            for variable in group_targets
        }
        valid = (
            valid
            and initial_reset is not None
            and all(value is not None for value in current_values.values())
        )
        if not valid:
            untranslated.extend(
                (event, "periodic reset event has dynamic or conflicting assignments")
                for event in group
            )
            continue

        initial_elapsed = -float(initial_reset)
        initially_true = (
            initial_elapsed > interval
            if _operator == "gt"
            else initial_elapsed >= interval
        )
        trigger_initial_value = group[0].trigger_initial_value
        if any(event.trigger_initial_value != trigger_initial_value for event in group):
            untranslated.extend(
                (
                    event,
                    "simultaneous periodic reset events disagree on trigger initialization",
                )
                for event in group
            )
            continue
        if initially_true:
            if not trigger_initial_value:
                next_time = 0.0
            else:
                # The trigger starts true and remains true until this event
                # itself resets the clock; no rising edge occurs in-range.
                periodic_converted += len(group)
                continue
        else:
            next_time = float(initial_reset) + interval + float(delay)

        if initially_true and not trigger_initial_value:
            next_time += float(delay)

        first_time = next_time
        initial_group_values = dict(current_values)
        event_count = 0
        group_schedule: List[Tuple[float, List[Tuple[str, str, float]], float]] = []
        group_changes: List[Tuple[float, Mapping[str, float]]] = []
        while next_time <= context.base_t_end + 1e-12:
            event_count += 1
            if event_count > 10_000:
                valid = False
                break
            updates: dict[str, float] = {}
            sets: List[Tuple[str, str, float]] = []
            for assignments in assignments_by_event:
                for variable, expression in assignments:
                    value = fold(expression, next_time, current_values)
                    if value is None or variable not in current_values:
                        valid = False
                        break
                    normalized = standardize_name(variable)
                    updates[variable] = value
                    sets.append(("param", normalized, value))
                if not valid:
                    break
            if not valid:
                break
            if len(updates) != len(
                {variable for a in assignments_by_event for variable, _ in a}
            ):
                valid = False
                break
            group_schedule.append((next_time, sets, 0.0))
            current_values.update(updates)
            group_changes.append((next_time, dict(current_values)))
            next_time = first_time + event_count * interval

        if valid:
            scheduled.extend(group_schedule)
            periodic_target_ids.update(group_targets)
            periodic_initial_values.update(
                {key: float(value) for key, value in initial_group_values.items()}
            )
            periodic_changes.extend(group_changes)
            periodic_converted += len(group)
        else:
            untranslated.extend(
                (
                    event,
                    "periodic reset assignments do not fold to finite parameter values",
                )
                for event in group
            )

    # A constant rate-rule state can act as a resettable clock too. Once an
    # event resets that state to a fixed value, its linear trajectory crosses
    # the same threshold at a fixed interval on every recurrence.
    rate_groups: dict[Tuple[str, str, float, float, float], List[SBMLEvent]] = {}
    for event in events:
        parsed = _parse_affine_state_threshold(event.trigger)
        if parsed is None:
            continue
        reset_identifier, operator, threshold_expression = parsed
        trajectory = context.resolve_rate_reset(reset_identifier)
        threshold = fold(threshold_expression)
        if trajectory is None or threshold is None:
            continue
        initial_value, slope = trajectory
        if not math.isfinite(initial_value) or not math.isfinite(slope) or slope == 0:
            continue
        rising = (operator in {"gt", "geq"} and slope > 0) or (
            operator in {"lt", "leq"} and slope < 0
        )
        if not rising:
            continue
        assignments = [_event_assignment(item) for item in event.assignments]
        reset_values = [
            fold(expression)
            for variable, expression in assignments
            if variable == reset_identifier
        ]
        if len(reset_values) != 1 or reset_values[0] is None:
            continue
        reset_value = float(reset_values[0])
        period = (float(threshold) - reset_value) / slope
        first_time = (float(threshold) - initial_value) / slope
        if (
            not math.isfinite(period)
            or not math.isfinite(first_time)
            or period <= 0
            or first_time < 0
        ):
            continue
        rate_groups.setdefault(
            (reset_identifier, operator, float(threshold), slope, reset_value), []
        ).append(event)

    for (
        reset_identifier,
        operator,
        threshold,
        slope,
        reset_value,
    ), group in rate_groups.items():
        group_ids = {id(event) for event in group}
        periodic_handled.update(group_ids)
        assignments_by_event = [
            [_event_assignment(assignment) for assignment in event.assignments]
            for event in group
        ]
        group_targets = {
            variable
            for assignments in assignments_by_event
            for variable, _expression in assignments
        }
        initial_rate = context.resolve_rate_reset(reset_identifier)
        initial_reset = initial_rate[0] if initial_rate is not None else None
        valid = (
            not (group_targets & periodic_target_ids)
            and context.is_param(reset_identifier)
            and all(
                not event.delay
                and (not event.priority or fold(event.priority) is not None)
                for event in group
            )
            and all(
                variable == reset_identifier or context.is_param(variable)
                for assignments in assignments_by_event
                for variable, _expression in assignments
            )
            and all(
                len(
                    [
                        expression
                        for variable, expression in assignments
                        if variable == reset_identifier
                    ]
                )
                == 1
                and fold(
                    next(
                        expression
                        for variable, expression in assignments
                        if variable == reset_identifier
                    )
                )
                == reset_value
                for assignments in assignments_by_event
            )
            and all(
                variable == reset_identifier
                or sum(
                    variable == target
                    for assignments in assignments_by_event
                    for target, _expression in assignments
                )
                == 1
                for variable in group_targets
            )
            and not any(
                id(other) not in group_ids
                and any(
                    variable in group_targets
                    for assignment in other.assignments
                    for variable, _expression in [_event_assignment(assignment)]
                )
                for other in events
            )
        )
        current_values = {
            variable: (
                initial_reset
                if variable == reset_identifier
                else context.resolve_initial_value(variable)
            )
            for variable in group_targets
        }
        valid = (
            valid
            and initial_reset is not None
            and all(value is not None for value in current_values.values())
        )
        trigger_initial_value = group[0].trigger_initial_value
        if any(event.trigger_initial_value != trigger_initial_value for event in group):
            valid = False
        if not valid:
            untranslated.extend(
                (event, "rate-rule reset event has dynamic or conflicting assignments")
                for event in group
            )
            continue

        initially_true = (
            initial_reset > threshold
            if operator == "gt"
            else (
                initial_reset >= threshold
                if operator == "geq"
                else (
                    initial_reset < threshold
                    if operator == "lt"
                    else initial_reset <= threshold
                )
            )
        )
        if initially_true and trigger_initial_value:
            periodic_converted += len(group)
            continue
        period = (threshold - reset_value) / slope
        first_time = 0.0 if initially_true else (threshold - initial_reset) / slope
        initial_group_values = dict(current_values)

        def fold_rate_assignment(expression: str, time_value: float) -> Optional[float]:
            expanded = str(expression or "")
            delay_call = re.compile(
                r"\bdelay\s*\(\s*([A-Za-z_][A-Za-z0-9_]*)\s*,\s*([^()]*)\)",
                re.IGNORECASE,
            )
            while True:
                match = delay_call.search(expanded)
                if match is None:
                    break
                if standardize_name(match.group(1)) != standardize_name(
                    reset_identifier
                ):
                    return None
                duration = fold(match.group(2))
                if duration is None or duration < 0 or not math.isfinite(duration):
                    return None
                history_time = time_value - duration
                if duration == 0 and initially_true and first_time == 0:
                    history_value = float(initial_reset)
                elif duration == 0:
                    # At a threshold crossing, trigger-time assignments read
                    # the pre-event rate-rule value, before the reset occurs.
                    history_value = threshold
                elif history_time <= 0:
                    history_value = float(initial_reset)
                elif history_time < first_time:
                    history_value = float(initial_reset) + slope * history_time
                else:
                    recurrence = math.floor(
                        (history_time - first_time) / period + 1e-12
                    )
                    last_reset_time = first_time + recurrence * period
                    history_value = reset_value + slope * (
                        history_time - last_reset_time
                    )
                expanded = (
                    expanded[: match.start()]
                    + _format_number(history_value)
                    + expanded[match.end() :]
                )
            if re.search(r"\bdelay\s*\(", expanded, re.IGNORECASE):
                return None
            return fold(expanded, time_value, current_values)

        event_count = 0
        group_schedule = []
        group_changes = []
        next_time = first_time
        while next_time <= context.base_t_end + 1e-12:
            event_count += 1
            if event_count > 10_000:
                valid = False
                break
            updates: dict[str, float] = {}
            sets: List[Tuple[str, str, float]] = []
            for assignments in assignments_by_event:
                for variable, expression in assignments:
                    value = fold_rate_assignment(expression, next_time)
                    if value is None:
                        valid = False
                        break
                    updates[variable] = value
                    sets.append(("param", standardize_name(variable), value))
                if not valid:
                    break
            if not valid:
                break
            group_schedule.append((next_time, sets, 0.0))
            current_values.update(updates)
            group_changes.append((next_time, dict(current_values)))
            next_time = first_time + event_count * period

        if valid:
            scheduled.extend(group_schedule)
            periodic_target_ids.update(group_targets)
            periodic_rate_state_ids.add(reset_identifier)
            periodic_initial_values.update(
                {key: float(value) for key, value in initial_group_values.items()}
            )
            periodic_changes.extend(group_changes)
            periodic_converted += len(group)
        else:
            untranslated.extend(
                (
                    event,
                    "rate-rule reset assignments do not fold to finite parameter values",
                )
                for event in group
            )

    # A single exponential rate-rule state can be reset to a fixed value by
    # its own threshold event. A monotone trajectory gives an exact recurrence
    # for each later rising edge and execution time.
    for event in events:
        if id(event) in periodic_handled or len(events) != 1:
            continue
        parsed = _parse_affine_state_threshold(event.trigger)
        if parsed is None:
            continue
        identifier, operator, threshold_expression = parsed
        threshold = fold(threshold_expression)
        trajectory = context.resolve_exponential_rate_for_event(identifier, event)
        assignments = [_event_assignment(item) for item in event.assignments]
        delay = 0.0 if not event.delay else fold(event.delay)
        if (
            threshold is None
            or trajectory is None
            or delay is None
            or not math.isfinite(delay)
            or delay < 0
            or not assignments
            or sum(variable == identifier for variable, _ in assignments) != 1
            or len({variable for variable, _ in assignments}) != len(assignments)
            or any(
                not context.is_param(variable)
                and not context.resolve_species_pattern(variable)
                for variable, _ in assignments
            )
            or (event.priority and fold(event.priority) is None)
        ):
            continue
        assignment_values = {
            variable: fold(expression) for variable, expression in assignments
        }
        if any(
            value is None or not math.isfinite(float(value))
            for value in assignment_values.values()
        ):
            continue
        reset_value = assignment_values[identifier]
        initial, exponent = trajectory
        threshold = float(threshold)
        if (
            not math.isfinite(initial)
            or not math.isfinite(exponent)
            or exponent == 0
            or not math.isfinite(threshold)
            or threshold <= 0
        ):
            continue
        reset_value = float(reset_value)
        if not math.isfinite(reset_value) or reset_value <= 0:
            continue
        rising = (operator in {"lt", "leq"} and exponent < 0) or (
            operator in {"gt", "geq"} and exponent > 0
        )
        if not rising:
            continue
        reset_is_false = (
            reset_value >= threshold
            if operator == "lt"
            else (
                reset_value > threshold
                if operator == "leq"
                else (
                    reset_value <= threshold
                    if operator == "gt"
                    else reset_value < threshold
                )
            )
        )
        if not reset_is_false:
            continue

        initially_true = (
            initial > threshold
            if operator == "gt"
            else (
                initial >= threshold
                if operator == "geq"
                else initial < threshold if operator == "lt" else initial <= threshold
            )
        )
        if initially_true:
            if event.trigger_initial_value:
                periodic_handled.add(id(event))
                periodic_converted += 1
                continue
            first_trigger = 0.0
        else:
            ratio = threshold / initial if initial != 0 else math.nan
            if ratio <= 0 or not math.isfinite(ratio):
                continue
            first_trigger = math.log(ratio) / exponent
            if not math.isfinite(first_trigger) or first_trigger < 0:
                continue
            if first_trigger > context.base_t_end + 1e-12:
                periodic_handled.add(id(event))
                horizon_limited += 1
                continue

        reset_ratio = threshold / reset_value
        if reset_ratio <= 0 or not math.isfinite(reset_ratio):
            continue
        period = math.log(reset_ratio) / exponent
        if not math.isfinite(period) or period <= 0:
            continue
        recurrence: List[Tuple[float, List[Tuple[str, str, float]], float]] = []
        trigger_time = first_trigger
        count = 0
        while trigger_time <= context.base_t_end + 1e-12:
            execution_time = trigger_time + float(delay)
            if not math.isfinite(execution_time):
                recurrence = []
                break
            step_actions: List[Tuple[str, str, float]] = []
            for variable, value in assignment_values.items():
                action = _assignment_action(
                    context,
                    variable,
                    event,
                    execution_time,
                    float(value),
                    context.resolve_species_pattern(variable),
                )
                if action is None:
                    step_actions = []
                    break
                step_actions.append(action)
            if not step_actions:
                recurrence = []
                break
            recurrence.append((execution_time, step_actions, 0.0))
            count += 1
            if count > 10_000:
                recurrence = []
                break
            trigger_time = execution_time + period
        if recurrence:
            scheduled.extend(recurrence)
            periodic_handled.add(id(event))
            periodic_converted += 1

    # A constant-slope rate-rule state can reset itself through an affine
    # assignment, with additional assignments limited to static values.
    # Preserve delayed-event semantics by evaluating the reset at trigger or
    # execution time as requested by SBML.
    for event in events:
        if id(event) in periodic_handled or len(events) != 1:
            continue
        parsed = _parse_affine_state_threshold(event.trigger)
        if parsed is None:
            continue
        identifier, operator, threshold_expression = parsed
        threshold = fold(threshold_expression)
        trajectory = context.resolve_affine_rate_for_event(identifier, event)
        assignments = [_event_assignment(item) for item in event.assignments]
        delay = 0.0 if not event.delay else fold(event.delay)
        is_parameter = context.is_param(identifier)
        species_target = (
            None if is_parameter else context.resolve_species_pattern(identifier)
        )
        assignment_map = dict(assignments)
        companion_values = {
            variable: fold(expression)
            for variable, expression in assignments
            if variable != identifier
        }
        if (
            threshold is None
            or trajectory is None
            or delay is None
            or not math.isfinite(delay)
            or delay < 0
            or len(assignment_map) != len(assignments)
            or identifier not in assignment_map
            or (not is_parameter and species_target is None)
            or any(
                not context.is_param(variable)
                and not context.resolve_species_pattern(variable)
                for variable in assignment_map
            )
            or any(
                value is None or not math.isfinite(value)
                for value in companion_values.values()
            )
            or (event.priority and fold(event.priority) is None)
        ):
            continue
        initial, slope = trajectory
        threshold = float(threshold)
        if (
            not math.isfinite(initial)
            or not math.isfinite(slope)
            or slope == 0
            or not math.isfinite(threshold)
        ):
            continue
        rising = (operator in {"lt", "leq"} and slope < 0) or (
            operator in {"gt", "geq"} and slope > 0
        )
        if not rising:
            continue
        initially_true = (
            initial > threshold
            if operator == "gt"
            else (
                initial >= threshold
                if operator == "geq"
                else initial < threshold if operator == "lt" else initial <= threshold
            )
        )
        if initially_true:
            if event.trigger_initial_value:
                periodic_handled.add(id(event))
                periodic_converted += 1
                continue
            first_trigger = 0.0
        else:
            first_trigger = (threshold - initial) / slope
            if not math.isfinite(first_trigger) or first_trigger < 0:
                continue

        assignment = assignment_map[identifier]
        trigger_state = initial if first_trigger == 0 and initially_true else threshold
        execution_state = trigger_state + slope * float(delay)
        value_time = (
            first_trigger
            if event.use_values_from_trigger_time
            else first_trigger + float(delay)
        )
        assignment_state = (
            trigger_state if event.use_values_from_trigger_time else execution_state
        )
        reset_value = fold_at_state(
            assignment,
            value_time,
            {identifier: assignment_state},
            event_context=event,
        )
        if reset_value is None or not math.isfinite(reset_value):
            continue

        def assignment_actions(
            self_value: float, execution_time: float
        ) -> Optional[List[Tuple[str, str, float]]]:
            values = {identifier: self_value, **companion_values}
            actions: List[Tuple[str, str, float]] = []
            for variable in assignment_map:
                target_species = (
                    None
                    if context.is_param(variable)
                    else context.resolve_species_pattern(variable)
                )
                action = _assignment_action(
                    context,
                    variable,
                    event,
                    execution_time,
                    float(values[variable]),
                    target_species,
                )
                if action is None:
                    return None
                actions.append(action)
            return actions

        reset_is_false = (
            reset_value >= threshold
            if operator == "lt"
            else (
                reset_value > threshold
                if operator == "leq"
                else (
                    reset_value <= threshold
                    if operator == "gt"
                    else reset_value < threshold
                )
            )
        )
        if not reset_is_false:
            single_actions = assignment_actions(
                float(reset_value), first_trigger + float(delay)
            )
            if single_actions is None:
                continue
            scheduled.append(
                (
                    first_trigger + float(delay),
                    single_actions,
                    0.0,
                    None,
                    False,
                    [],
                )
            )
            periodic_handled.add(id(event))
            periodic_converted += 1
            continue
        # Repeated resets need a closed-form recurrence. Keep that path
        # restricted to assignments that fold with the reset state alone.
        reset_value = fold(
            assignment,
            value_time,
            dynamic_values={identifier: assignment_state},
        )
        if reset_value is None or not math.isfinite(reset_value):
            continue
        period = (threshold - reset_value) / slope
        if not math.isfinite(period) or period <= 0:
            continue

        recurrence: List[Tuple[float, List[Tuple[str, str, float]], float]] = []
        trigger_time = first_trigger
        count = 0
        while trigger_time <= context.base_t_end + 1e-12:
            execution_time = trigger_time + float(delay)
            if not math.isfinite(execution_time):
                recurrence = []
                break
            trigger_state = (
                initial if trigger_time == 0 and initially_true else threshold
            )
            execution_state = trigger_state + slope * float(delay)
            assignment_state = (
                trigger_state if event.use_values_from_trigger_time else execution_state
            )
            value_time = (
                trigger_time if event.use_values_from_trigger_time else execution_time
            )
            value = fold(
                assignment, value_time, dynamic_values={identifier: assignment_state}
            )
            if value is None or not math.isfinite(value):
                recurrence = []
                break
            step_actions = assignment_actions(float(value), execution_time)
            if step_actions is None:
                recurrence = []
                break
            recurrence.append((execution_time, step_actions, 0.0))
            count += 1
            if count > 10_000:
                recurrence = []
                break
            trigger_time = execution_time + period
        if recurrence:
            scheduled.extend(recurrence)
            periodic_handled.add(id(event))
            periodic_converted += 1

    affine_interval_schedules: dict[
        int,
        Tuple[str, str, float, float, float, float, float, float, str, str, float],
    ] = {}
    affine_interval_no_action: set[int] = set()
    static_event_no_action: set[int] = set()
    static_event_initial_fires: dict[int, dict[str, float]] = {}
    if context.static_event_state and len(events) == 1:
        event = events[0]
        static_threshold = _parse_affine_state_threshold(event.trigger)
        if static_threshold is not None:
            identifier, operator, expression = static_threshold
            initial = context.resolve_initial_value(identifier)
            threshold = fold_initial(expression)
            if (
                initial is not None
                and threshold is not None
                and math.isfinite(float(initial))
                and math.isfinite(float(threshold))
            ):
                initial = float(initial)
                threshold = float(threshold)
                initially_true = (
                    initial > threshold
                    if operator == "gt"
                    else (
                        initial >= threshold
                        if operator == "geq"
                        else (
                            initial < threshold
                            if operator == "lt"
                            else initial <= threshold
                        )
                    )
                )
                if not initially_true or event.trigger_initial_value:
                    static_event_no_action.add(id(event))
                else:
                    static_event_initial_fires[id(event)] = {identifier: initial}

    for event in events:
        if event.trigger_initial_value is not False:
            continue
        expression = context.expand_functions(event.trigger)
        identifiers = set(re.findall(r"\b[A-Za-z_][A-Za-z0-9_]*\b", expression))
        function_names = {
            name.lower()
            for name in re.findall(r"\b([A-Za-z_][A-Za-z0-9_]*)\s*\(", expression)
        }
        identifiers = {
            identifier
            for identifier in identifiers
            if identifier.lower() not in function_names
        }
        if not identifiers or "time" in {item.lower() for item in identifiers}:
            continue
        initial_values: dict[str, float] = {}
        statically_resolved = True
        for identifier in identifiers:
            if not context.is_param(identifier):
                statically_resolved = False
                break
            value = context.resolve_initial_value(identifier)
            if value is None or not math.isfinite(float(value)):
                statically_resolved = False
                break
            initial_values[identifier] = float(value)
        if not statically_resolved or any(
            other is not event
            and any(
                standardize_name(variable)
                in {standardize_name(identifier) for identifier in identifiers}
                for assignment in other.assignments
                for variable, _expression in [_event_assignment(assignment)]
            )
            for other in events
        ):
            continue
        initial_truth = fold(
            expression, dynamic_values=initial_values, event_context=event
        )
        if initial_truth == 1:
            static_event_initial_fires[id(event)] = initial_values

    for event in events:
        parsed_delayed_interval = _parse_delayed_affine_state_interval(event.trigger)
        parsed_interval = _parse_affine_state_interval(event.trigger)
        interval_shift = 0.0
        if parsed_delayed_interval is not None:
            identifier, delay_expression, comparisons = parsed_delayed_interval
            interval_shift_value = fold(delay_expression)
            if (
                interval_shift_value is None
                or not math.isfinite(interval_shift_value)
                or interval_shift_value < 0
            ):
                continue
            parsed_interval = (identifier, comparisons)
            interval_shift = float(interval_shift_value)
        if parsed_interval is None or len(events) != 1:
            continue
        identifier, comparisons = parsed_interval
        lower_bounds = [
            (operator, fold(expression))
            for operator, expression in comparisons
            if operator in {"gt", "geq"}
        ]
        upper_bounds = [
            (operator, fold(expression))
            for operator, expression in comparisons
            if operator in {"lt", "leq"}
        ]
        if (
            len(lower_bounds) != 1
            or len(upper_bounds) != 1
            or lower_bounds[0][1] is None
            or upper_bounds[0][1] is None
        ):
            continue
        lower_operator, lower_value = lower_bounds[0]
        upper_operator, upper_value = upper_bounds[0]
        lower = float(lower_value)
        upper = float(upper_value)
        if not math.isfinite(lower) or not math.isfinite(upper) or lower >= upper:
            continue
        trajectory = context.resolve_affine_rate_for_event(identifier, event)
        trajectory_kind = "affine"
        if trajectory is None:
            exponential = context.resolve_exponential_rate_for_event(identifier, event)
            if exponential is not None:
                trajectory = exponential
                trajectory_kind = "exponential"
        if trajectory is None:
            continue
        initial, slope = trajectory
        if not math.isfinite(initial) or not math.isfinite(slope) or slope == 0:
            continue
        if trajectory_kind == "exponential" and any(
            standardize_name(variable) == standardize_name(identifier)
            for assignment in event.assignments
            for variable, _expression in [_event_assignment(assignment)]
        ):
            continue

        def inside_interval(value: float) -> bool:
            lower_ok = value > lower if lower_operator == "gt" else value >= lower
            upper_ok = value < upper if upper_operator == "lt" else value <= upper
            return lower_ok and upper_ok

        initially_inside = inside_interval(initial)
        if initially_inside and event.trigger_initial_value:
            affine_interval_no_action.add(id(event))
            continue
        if trajectory_kind == "affine":
            if slope > 0:
                entry = (
                    0.0
                    if initially_inside
                    else interval_shift + (lower - initial) / slope
                )
                exit_time = interval_shift + (upper - initial) / slope
            else:
                entry = (
                    0.0
                    if initially_inside
                    else interval_shift + (upper - initial) / slope
                )
                exit_time = interval_shift + (lower - initial) / slope
            entry_state = initial + slope * entry
        else:
            if initial <= 0 or lower <= 0 or upper <= 0:
                continue
            if slope > 0:
                entry = (
                    0.0
                    if initially_inside
                    else interval_shift + math.log(lower / initial) / slope
                )
                exit_time = interval_shift + math.log(upper / initial) / slope
                entry_state = initial if initially_inside else lower
            else:
                entry = (
                    0.0
                    if initially_inside
                    else interval_shift + math.log(upper / initial) / slope
                )
                exit_time = interval_shift + math.log(lower / initial) / slope
                entry_state = initial if initially_inside else upper
        if trajectory_kind == "exponential" and parsed_delayed_interval is not None:
            try:
                entry_state = initial * math.exp(slope * entry)
            except OverflowError:
                continue
        if (
            not math.isfinite(entry)
            or not math.isfinite(exit_time)
            or entry < 0
            or exit_time <= entry
        ):
            affine_interval_no_action.add(id(event))
            continue
        if initially_inside and event.trigger_initial_value:
            affine_interval_no_action.add(id(event))
            continue
        affine_interval_schedules[id(event)] = (
            identifier,
            trajectory_kind,
            initial,
            slope,
            entry,
            lower,
            upper,
            exit_time,
            lower_operator,
            upper_operator,
            entry_state,
        )

    def provably_false_in_horizon(
        expression: str, dynamic_values: Mapping[str, float]
    ) -> bool:
        """Prove a trigger false over this run from a static state trajectory."""
        normalized = str(expression or "").strip()
        match = re.match(r"^(and|or)\s*\((.*)\)$", normalized, re.I)
        if match is not None:
            arguments = _split_arguments(match.group(2))
            if arguments is None:
                return False
            proofs = [
                provably_false_in_horizon(argument, dynamic_values)
                for argument in arguments
            ]
            if match.group(1).lower() == "and":
                return any(proofs)
            return all(proofs)

        comparison = _match_comparison_call(normalized)
        if comparison is not None:
            operation, arguments_text = comparison
            arguments = _split_arguments(arguments_text)
            if arguments is not None and len(arguments) == 2:
                left, right = (_strip_outer_parens(value) for value in arguments)
                if left.lower() == "time":
                    if operation not in {"gt", "geq"}:
                        return False
                    bound = fold(right, dynamic_values=dynamic_values)
                    if bound is not None:
                        value = (
                            context.base_t_end > bound
                            if operation == "gt"
                            else context.base_t_end >= bound
                        )
                        return not value
                if right.lower() == "time":
                    if operation not in {"lt", "leq"}:
                        return False
                    bound = fold(left, dynamic_values=dynamic_values)
                    if bound is not None:
                        value = (
                            bound < context.base_t_end
                            if operation == "lt"
                            else bound <= context.base_t_end
                        )
                        return not value
        value = fold(normalized, dynamic_values=dynamic_values)
        return value == 0

    periodic_changes.sort(key=lambda item: item[0])
    initial_state = {
        identifier: periodic_initial_values.get(
            identifier, context.resolve_initial_value(identifier)
        )
        for identifier in periodic_target_ids
    }
    for event in events:
        if id(event) in periodic_handled:
            continue
        identifiers = set(re.findall(r"\b[A-Za-z_][A-Za-z0-9_]*\b", event.trigger))
        symbol_ids = {
            identifier for identifier in identifiers if context.is_param(identifier)
        }
        self_targets = {
            variable
            for assignment in event.assignments
            for variable, _expression in [_event_assignment(assignment)]
            if context.is_param(variable)
        }
        if (
            not symbol_ids
            or symbol_ids & periodic_rate_state_ids
            or any(
                context.resolve_rate_rule_expression_for_event(symbol, event)
                is not None
                for symbol in symbol_ids
            )
            or not symbol_ids.issubset(
                periodic_target_ids
                | self_targets
                | {
                    identifier
                    for identifier in symbol_ids
                    if context.is_compile_time_constant(identifier)
                }
            )
            or any(
                id(other) not in periodic_handled
                and other is not event
                and any(
                    variable in symbol_ids
                    for assignment in other.assignments
                    for variable, _expression in [_event_assignment(assignment)]
                )
                for other in events
            )
        ):
            continue
        dynamic_state = dict(initial_state)
        self_initial_values = {
            identifier: context.resolve_initial_value(identifier)
            for identifier in self_targets
        }
        if any(value is None for value in self_initial_values.values()):
            continue
        dynamic_state.update(
            {
                identifier: float(value)
                for identifier, value in self_initial_values.items()
            }
        )
        initial_truth = fold(event.trigger, dynamic_values=dynamic_state)
        if initial_truth != 0 and not provably_false_in_horizon(
            event.trigger, dynamic_state
        ):
            continue
        always_false = True
        for _time, changes in periodic_changes:
            dynamic_state.update(changes)
            trigger_value = fold(event.trigger, dynamic_values=dynamic_state)
            if trigger_value != 0 and not provably_false_in_horizon(
                event.trigger, dynamic_state
            ):
                always_false = False
                break
        if always_false:
            event_proven_inactive.add(id(event))
            if periodic_target_ids:
                periodic_handled.add(id(event))
                periodic_target_ids.update(self_targets)
                periodic_initial_values.update(
                    {
                        identifier: float(value)
                        for identifier, value in self_initial_values.items()
                    }
                )
                initial_state.update(
                    {
                        identifier: float(value)
                        for identifier, value in self_initial_values.items()
                    }
                )
                periodic_converted += 1

    # A rate-rule state can remain below an absolute threshold while periodic
    # events update the parameters in its derivative. Integrate its exact
    # piecewise-constant slope across the already-proven event schedule.
    for event in events:
        if id(event) in periodic_handled or not periodic_changes:
            continue
        absolute_threshold = _match_comparison_call(event.trigger)
        if absolute_threshold is None or absolute_threshold[0] not in {"gt", "geq"}:
            continue
        arguments = _split_arguments(absolute_threshold[1])
        if arguments is None or len(arguments) != 2:
            continue
        absolute = re.fullmatch(
            r"abs\s*\(\s*([A-Za-z_][A-Za-z0-9_]*)\s*\)",
            arguments[0].strip(),
            re.IGNORECASE,
        )
        if absolute is None:
            continue
        identifier = absolute.group(1)
        threshold_expression = arguments[1]
        threshold = fold(threshold_expression, event_context=event)
        initial_value = context.resolve_initial_value(identifier)
        rate_expression = context.resolve_rate_rule_expression_for_event(
            identifier, event
        )
        if (
            threshold is None
            or not math.isfinite(threshold)
            or threshold <= 0
            or initial_value is None
            or not math.isfinite(initial_value)
            or rate_expression is None
            or any(
                standardize_name(variable) == standardize_name(identifier)
                for assignment in event.assignments
                for variable, _expression in [_event_assignment(assignment)]
            )
            or any(
                standardize_name(variable) == standardize_name(identifier)
                for other in events
                if other is not event
                for assignment in other.assignments
                for variable, _expression in [_event_assignment(assignment)]
            )
        ):
            continue
        rate_symbols = {
            symbol
            for symbol in re.findall(
                r"[A-Za-z_][A-Za-z0-9_]*", context.expand_functions(rate_expression)
            )
            if symbol.lower() not in {"pi", "exponentiale"}
        }
        if (
            not rate_symbols
            or rate_symbols & periodic_rate_state_ids
            or any(
                context.resolve_rate_rule_expression_for_event(symbol, event)
                is not None
                for symbol in rate_symbols
            )
            or not rate_symbols.issubset(
                periodic_target_ids
                | {
                    symbol
                    for symbol in rate_symbols
                    if context.is_compile_time_constant(symbol)
                }
            )
            or any(
                id(other) not in periodic_handled
                and other is not event
                and any(
                    standardize_name(variable) == standardize_name(symbol)
                    for assignment in other.assignments
                    for variable, _expression in [_event_assignment(assignment)]
                    for symbol in rate_symbols
                )
                for other in events
            )
        ):
            continue

        dynamic_values = dict(initial_state)
        state_value = float(initial_value)
        current_time = 0.0

        def safely_below_threshold(value: float) -> bool:
            tolerance = 1e-12 * max(1.0, threshold, abs(value))
            return abs(value) < threshold - tolerance

        stays_below = safely_below_threshold(state_value)
        for change_time, changes in periodic_changes:
            if change_time < current_time or change_time > context.base_t_end:
                continue
            slope = fold(
                rate_expression,
                current_time,
                dynamic_values=dynamic_values,
                event_context=event,
            )
            if slope is None or not math.isfinite(slope):
                stays_below = False
                break
            state_value += float(slope) * (change_time - current_time)
            stays_below = stays_below and safely_below_threshold(state_value)
            dynamic_values.update(changes)
            current_time = change_time
        if stays_below:
            slope = fold(
                rate_expression,
                current_time,
                dynamic_values=dynamic_values,
                event_context=event,
            )
            if slope is None or not math.isfinite(slope):
                stays_below = False
            else:
                state_value += float(slope) * (context.base_t_end - current_time)
                stays_below = safely_below_threshold(state_value)
        if stays_below:
            event_proven_inactive.add(id(event))
            periodic_handled.add(id(event))
            self_targets = {
                variable
                for assignment in event.assignments
                for variable, _expression in [_event_assignment(assignment)]
                if context.is_param(variable)
            }
            self_initial_values = {
                target: context.resolve_initial_value(target) for target in self_targets
            }
            if any(value is None for value in self_initial_values.values()):
                periodic_handled.remove(id(event))
                event_proven_inactive.remove(id(event))
                continue
            periodic_target_ids.update(self_targets)
            periodic_initial_values.update(
                {target: float(value) for target, value in self_initial_values.items()}
            )
            initial_state.update(
                {target: float(value) for target, value in self_initial_values.items()}
            )
            periodic_converted += 1

    # A fixed-time trigger can use a mutable gate when prior periodic events
    # prove that gate true at the crossing and keep it true afterward.
    for event in events:
        if id(event) in periodic_handled or event.delay or event.priority:
            continue
        terms = _split_call_arguments(str(event.trigger or ""))
        if terms is None:
            continue
        time_terms = [
            term
            for term in terms
            if re.match(r"^geq\s*\(\s*time\s*,", term, re.IGNORECASE)
        ]
        if len(time_terms) != 1:
            continue
        threshold_expression = parse_time_threshold(time_terms[0])
        trigger_time = (
            fold(threshold_expression, event_context=event)
            if threshold_expression is not None
            else None
        )
        if (
            trigger_time is None
            or not math.isfinite(trigger_time)
            or trigger_time <= 0
            or trigger_time > context.base_t_end
        ):
            continue
        gate_terms = [term for term in terms if term != time_terms[0]]
        if not gate_terms:
            continue
        gate_symbols = {
            symbol
            for term in gate_terms
            for symbol in re.findall(r"[A-Za-z_][A-Za-z0-9_]*", term)
            if symbol.lower() not in _RESERVED_TRIGGER_SYMBOLS
        }
        if (
            any(
                symbol not in periodic_target_ids
                and not context.is_compile_time_constant(symbol)
                for symbol in gate_symbols
            )
            or any(
                context.resolve_rate_rule_expression_for_event(symbol, event)
                is not None
                for symbol in gate_symbols
            )
            or any(
                id(other) not in periodic_handled
                and other is not event
                and any(
                    standardize_name(variable) == standardize_name(symbol)
                    for assignment in other.assignments
                    for variable, _expression in [_event_assignment(assignment)]
                    for symbol in gate_symbols
                )
                for other in events
            )
        ):
            continue

        def gate_is_true(values: Mapping[str, float]) -> bool:
            return all(
                (
                    value := fold(
                        term,
                        trigger_time,
                        dynamic_values=values,
                        event_context=event,
                    )
                )
                is not None
                and value != 0
                for term in gate_terms
            )

        values_before = dict(initial_state)
        values_after = dict(initial_state)
        for change_time, changes in periodic_changes:
            time_tolerance = 1e-12 * max(1.0, abs(trigger_time))
            same_time = abs(change_time - trigger_time) <= time_tolerance
            if change_time < trigger_time and not same_time:
                values_before.update(changes)
                values_after.update(changes)
            elif same_time:
                values_after.update(changes)
        if not gate_is_true(values_before) or not gate_is_true(values_after):
            continue
        gate_stays_true = True
        for change_time, changes in periodic_changes:
            if change_time <= trigger_time:
                continue
            values_after.update(changes)
            if not gate_is_true(values_after):
                gate_stays_true = False
                break
        if not gate_stays_true:
            continue

        assignments: List[Tuple[str, str, float]] = []
        event_targets: set[str] = set()
        for assignment in event.assignments:
            variable, expression = _event_assignment(assignment)
            if (
                not context.is_param(variable)
                or standardize_name(variable) in event_targets
                or standardize_name(variable) in gate_symbols
                or standardize_name(variable)
                in {standardize_name(target) for target in periodic_target_ids}
                or any(
                    other is not event
                    and any(
                        standardize_name(other_variable) == standardize_name(variable)
                        for other_assignment in other.assignments
                        for other_variable, _other_expression in [
                            _event_assignment(other_assignment)
                        ]
                    )
                    for other in events
                )
            ):
                assignments = []
                break
            value = fold(expression, trigger_time, event_context=event)
            if value is None or not math.isfinite(value):
                assignments = []
                break
            event_targets.add(standardize_name(variable))
            assignments.append(("param", standardize_name(variable), float(value)))
        if not assignments:
            continue
        scheduled.append((trigger_time, assignments, 0.0, event, False, []))
        scheduled_values.extend(
            (trigger_time, target, value) for _kind, target, value in assignments
        )
        periodic_handled.add(id(event))
        periodic_target_ids.update(event_targets)
        periodic_initial_values.update(
            {
                variable: float(value)
                for variable in event_targets
                if (value := context.resolve_initial_value(variable)) is not None
            }
        )
        periodic_converted += 1

    def fixed_execution_time(event: SBMLEvent) -> float:
        threshold = parse_time_threshold(event.trigger)
        if threshold is None:
            return math.inf
        trigger_time = fold(threshold, event_context=event)
        if trigger_time is None or not math.isfinite(trigger_time):
            return math.inf
        delay = (
            fold(event.delay, trigger_time, event_context=event) if event.delay else 0.0
        )
        if delay is None or not math.isfinite(delay) or delay < 0:
            return math.inf
        return trigger_time + delay

    ordered_events = (
        sorted(
            enumerate(events),
            key=lambda item: (fixed_execution_time(item[1]), item[0]),
        )
        if context.static_event_state
        else list(enumerate(events))
    )
    normal_converted = 0
    recurrent_handled: set[int] = set()
    if len(events) == 1 and context.method.lower() != "ssa":
        event = events[0]
        cycle_system = context.resolve_first_order_cycle_event_system()
        parsed_cycle_trigger = _parse_affine_state_threshold(event.trigger)
        if cycle_system is not None and parsed_cycle_trigger is not None:
            cycle_ids, cycle_rates = cycle_system
            identifier, operator, threshold_expression = parsed_cycle_trigger
            normalized_cycle_ids = [standardize_name(sid) for sid in cycle_ids]
            trigger_index = next(
                (
                    index
                    for index, sid in enumerate(normalized_cycle_ids)
                    if sid == standardize_name(identifier)
                ),
                None,
            )
            if trigger_index is not None:
                cycle_ids = cycle_ids[trigger_index:] + cycle_ids[:trigger_index]
                cycle_rates = cycle_rates[trigger_index:] + cycle_rates[:trigger_index]

            threshold_symbols = _expression_id_runs(threshold_expression)
            delay_symbols = _expression_id_runs(event.delay or "")
            threshold = fold(threshold_expression, event_context=event)
            delay_value = fold(event.delay, event_context=event) if event.delay else 0.0
            state_values = {
                sid: context.resolve_initial_value(sid) for sid in cycle_ids
            }
            cycle_event_is_supported = (
                trigger_index is not None
                and operator in {"lt", "leq", "gt", "geq"}
                and not event.priority
                and event.trigger_persistent
                and event.use_values_from_trigger_time
                and fold_initial(event.trigger) == 0
                and threshold is not None
                and math.isfinite(threshold)
                and delay_value is not None
                and math.isfinite(delay_value)
                and delay_value >= 0
                and all(
                    context.is_compile_time_constant(symbol)
                    for symbol in (*threshold_symbols, *delay_symbols)
                )
                and all(
                    value is not None and math.isfinite(value) and value >= 0
                    for value in state_values.values()
                )
                and abs(float(state_values[cycle_ids[0]]) - float(threshold))
                > 1e-13
                * max(
                    1e-300,
                    abs(float(threshold)),
                    abs(float(state_values[cycle_ids[0]])),
                )
            )
            assignment_targets: List[Tuple[str, str, str]] = []
            seen_targets: set[str] = set()
            if cycle_event_is_supported:
                for assignment in event.assignments:
                    variable, expression = _event_assignment(assignment)
                    normalized_variable = standardize_name(variable)
                    pattern = context.resolve_species_pattern(variable)
                    if (
                        normalized_variable not in normalized_cycle_ids
                        or pattern is None
                        or normalized_variable in seen_targets
                        or not str(expression or "").strip()
                    ):
                        cycle_event_is_supported = False
                        break
                    seen_targets.add(normalized_variable)
                    assignment_targets.append((variable, pattern, expression))
                if not assignment_targets:
                    cycle_event_is_supported = False

            if cycle_event_is_supported:
                current_values = tuple(float(state_values[sid]) for sid in cycle_ids)
                current_time = 0.0
                cycle_schedule = []
                pending_actions: List[
                    Tuple[
                        float,
                        List[Tuple[str, str, float]],
                        List[Tuple[str, float]],
                    ]
                ] = []
                trigger_active = False
                event_armed = True
                for _ in range(10_000):
                    remaining = float(context.base_t_end) - current_time
                    if remaining <= 1e-12:
                        break
                    crossing = _first_order_cycle_next_trigger_crossing(
                        current_values,
                        cycle_rates,
                        float(threshold),
                        operator,
                        remaining,
                    )
                    if crossing is None:
                        cycle_event_is_supported = False
                        break
                    crossing_delta, enters_true = crossing
                    crossing_time = (
                        current_time + crossing_delta
                        if math.isfinite(crossing_delta)
                        else math.inf
                    )
                    due_time = min(
                        (item[0] for item in pending_actions), default=math.inf
                    )
                    if not math.isfinite(crossing_time) and not math.isfinite(due_time):
                        break
                    if (
                        math.isfinite(crossing_time)
                        and math.isfinite(due_time)
                        and abs(crossing_time - due_time) <= 1e-12
                    ):
                        cycle_event_is_supported = False
                        break
                    if crossing_time < due_time:
                        trajectory = _first_order_cycle_trajectory(
                            current_values, cycle_rates
                        )
                        crossing_values = (
                            trajectory.state_at(crossing_delta)
                            if trajectory is not None
                            else None
                        )
                        if crossing_values is None:
                            cycle_event_is_supported = False
                            break
                        if enters_true == trigger_active:
                            cycle_event_is_supported = False
                            break
                        current_values = crossing_values
                        current_time = crossing_time
                        trigger_active = enters_true
                        if not enters_true:
                            event_armed = True
                        elif event_armed:
                            trigger_snapshot = dict(zip(cycle_ids, crossing_values))
                            next_values = dict(trigger_snapshot)
                            scheduled_sets = []
                            event_values = []
                            for variable, pattern, expression in assignment_targets:
                                value = fold_at_state(
                                    expression,
                                    crossing_time,
                                    state_values=trigger_snapshot,
                                    event_context=event,
                                )
                                if (
                                    value is None
                                    or not math.isfinite(value)
                                    or value < 0
                                ):
                                    cycle_event_is_supported = False
                                    break
                                action = _assignment_action(
                                    context,
                                    variable,
                                    event,
                                    crossing_time,
                                    float(value),
                                    pattern,
                                )
                                if action is None:
                                    cycle_event_is_supported = False
                                    break
                                scheduled_sets.append(action)
                                normalized_variable = standardize_name(variable)
                                event_values.append((normalized_variable, float(value)))
                                target_id = next(
                                    sid
                                    for sid in cycle_ids
                                    if standardize_name(sid) == normalized_variable
                                )
                                next_values[target_id] = float(value)
                            if not cycle_event_is_supported:
                                break
                            event_armed = False
                            if delay_value > 0:
                                execution_time = crossing_time + float(delay_value)
                                if execution_time <= float(context.base_t_end) + 1e-12:
                                    pending_actions.append(
                                        (
                                            min(
                                                execution_time,
                                                float(context.base_t_end),
                                            ),
                                            scheduled_sets,
                                            event_values,
                                        )
                                    )
                            else:
                                trigger_target = next_values[cycle_ids[0]]
                                trigger_scale = max(
                                    1e-300,
                                    abs(float(threshold)),
                                    abs(trigger_target),
                                )
                                if (
                                    abs(trigger_target - float(threshold))
                                    <= 1e-13 * trigger_scale
                                ):
                                    cycle_event_is_supported = False
                                    break
                                cycle_schedule.append(
                                    (
                                        crossing_time,
                                        scheduled_sets,
                                        0.0,
                                        event,
                                        False,
                                        event_values,
                                    )
                                )
                                post_trigger = fold_at_state(
                                    event.trigger,
                                    crossing_time,
                                    state_values=next_values,
                                    event_context=event,
                                )
                                if post_trigger is None or not math.isfinite(
                                    post_trigger
                                ):
                                    cycle_event_is_supported = False
                                    break
                                trigger_active = post_trigger != 0
                                if not trigger_active:
                                    event_armed = True
                                current_values = tuple(
                                    next_values[sid] for sid in cycle_ids
                                )
                    else:
                        trajectory = _first_order_cycle_trajectory(
                            current_values, cycle_rates
                        )
                        due_delta = due_time - current_time
                        due_values = (
                            trajectory.state_at(due_delta)
                            if trajectory is not None
                            else None
                        )
                        if due_values is None:
                            cycle_event_is_supported = False
                            break
                        current_values = due_values
                        current_time = due_time
                        due = [
                            item
                            for item in pending_actions
                            if abs(item[0] - due_time) <= 1e-12
                        ]
                        if len(due) != 1:
                            cycle_event_is_supported = False
                            break
                        pending_actions = [
                            item for item in pending_actions if item is not due[0]
                        ]
                        next_values = dict(zip(cycle_ids, current_values))
                        for normalized_variable, value in due[0][2]:
                            target_id = next(
                                sid
                                for sid in cycle_ids
                                if standardize_name(sid) == normalized_variable
                            )
                            next_values[target_id] = value
                        post_trigger = fold_at_state(
                            event.trigger,
                            current_time,
                            state_values=next_values,
                            event_context=event,
                        )
                        if post_trigger is None or not math.isfinite(post_trigger):
                            cycle_event_is_supported = False
                            break
                        trigger_target = next_values[cycle_ids[0]]
                        trigger_scale = max(
                            1e-300,
                            abs(float(threshold)),
                            abs(trigger_target),
                        )
                        if (
                            abs(trigger_target - float(threshold))
                            <= 1e-13 * trigger_scale
                        ):
                            cycle_event_is_supported = False
                            break
                        trigger_after_action = post_trigger != 0
                        if not trigger_active and trigger_after_action:
                            cycle_event_is_supported = False
                            break
                        if trigger_active and not trigger_after_action:
                            event_armed = True
                        trigger_active = trigger_after_action
                        current_values = tuple(next_values[sid] for sid in cycle_ids)
                        cycle_schedule.append(
                            (
                                current_time,
                                due[0][1],
                                0.0,
                                event,
                                False,
                                due[0][2],
                            )
                        )
                else:
                    cycle_event_is_supported = False

                if cycle_event_is_supported:
                    scheduled.extend(cycle_schedule)
                    recurrent_handled.add(id(event))
                    normal_converted += 1
                    if not cycle_schedule:
                        event_proven_inactive.add(id(event))
                        horizon_limited += 1

    if len(events) == 2 and context.method.lower() != "ssa":
        transfer_system = context.resolve_first_order_transfer_event_system()
        if transfer_system is not None:
            source_id, sink_id, transfer_rate = transfer_system
            source_key = standardize_name(source_id)
            sink_key = standardize_name(sink_id)
            source_initial = context.resolve_initial_value(source_id)
            sink_initial = context.resolve_initial_value(sink_id)
            transfer_supported = (
                source_key != sink_key
                and source_initial is not None
                and sink_initial is not None
                and math.isfinite(float(source_initial))
                and math.isfinite(float(sink_initial))
                and float(source_initial) >= 0
                and float(sink_initial) >= 0
                and math.isfinite(float(transfer_rate))
                and float(transfer_rate) > 0
                and math.isfinite(float(context.base_t_end))
                and float(context.base_t_end) > 0
            )
            transfer_plans: List[
                Tuple[
                    SBMLEvent,
                    str,
                    str,
                    float,
                    float,
                    List[Tuple[str, str, str]],
                ]
            ] = []
            trigger_roles: set[str] = set()
            if transfer_supported:
                for event in events:
                    parsed = _parse_affine_state_threshold(event.trigger)
                    if parsed is None:
                        transfer_supported = False
                        break
                    identifier, operator, threshold_expression = parsed
                    normalized_identifier = standardize_name(identifier)
                    threshold_symbols = re.findall(
                        r"[A-Za-z_][A-Za-z0-9_]*",
                        context.expand_functions(threshold_expression),
                    )
                    delay_symbols = re.findall(
                        r"[A-Za-z_][A-Za-z0-9_]*",
                        context.expand_functions(event.delay or ""),
                    )
                    delay = (
                        0.0
                        if not event.delay
                        else fold(event.delay, event_context=event)
                    )
                    if normalized_identifier == source_key and operator == "lt":
                        trigger_role = "source"
                    elif normalized_identifier == sink_key and operator == "gt":
                        trigger_role = "sink"
                    else:
                        transfer_supported = False
                        break
                    threshold = fold(threshold_expression, event_context=event)
                    if (
                        threshold is None
                        or not math.isfinite(float(threshold))
                        or float(threshold) <= 0
                        or any(
                            standardize_name(symbol) in {source_key, sink_key, "time"}
                            for symbol in threshold_symbols
                        )
                        or delay is None
                        or not math.isfinite(float(delay))
                        or float(delay) < 0
                        or any(
                            standardize_name(symbol) in {source_key, sink_key, "time"}
                            for symbol in delay_symbols
                        )
                        or event.priority
                        or event.trigger_initial_value is not True
                        or event.trigger_persistent is not True
                        or event.use_values_from_trigger_time is not True
                        or trigger_role in trigger_roles
                    ):
                        transfer_supported = False
                        break
                    trigger_roles.add(trigger_role)
                    assignment_targets: List[Tuple[str, str, str]] = []
                    seen_targets: set[str] = set()
                    for assignment in event.assignments:
                        variable, expression = _event_assignment(assignment)
                        target_key = standardize_name(variable)
                        pattern = context.resolve_species_pattern(variable)
                        if (
                            target_key not in {source_key, sink_key}
                            or pattern is None
                            or target_key in seen_targets
                            or not str(expression or "").strip()
                        ):
                            transfer_supported = False
                            break
                        seen_targets.add(target_key)
                        assignment_targets.append((variable, pattern, expression))
                    if not transfer_supported or not assignment_targets:
                        transfer_supported = False
                        break
                    transfer_plans.append(
                        (
                            event,
                            identifier,
                            operator,
                            float(threshold),
                            float(delay),
                            assignment_targets,
                        )
                    )
            if transfer_supported and trigger_roles == {"source", "sink"}:
                transfer_state = {
                    source_id: float(source_initial),
                    sink_id: float(sink_initial),
                }
                transfer_active: List[bool] = []
                for (
                    _event,
                    identifier,
                    operator,
                    threshold,
                    _delay,
                    _assignments,
                ) in transfer_plans:
                    state_value = transfer_state.get(identifier)
                    if state_value is None:
                        transfer_supported = False
                        break
                    transfer_active.append(
                        state_value < threshold
                        if operator == "lt"
                        else state_value > threshold
                    )

                transfer_schedule: List[
                    Tuple[
                        float,
                        List[Tuple[str, str, float]],
                        float,
                        Optional[SBMLEvent],
                        bool,
                        List[Tuple[str, float]],
                    ]
                ] = []
                current_time = 0.0
                last_fired_at: dict[int, float] = {}
                pending: List[int] = []
                pending_actions: List[
                    Tuple[float, dict[str, Tuple[str, str, float]]]
                ] = []
                for _ in range(10_000):
                    if not transfer_supported:
                        break
                    if not pending:
                        candidates: List[Tuple[float, int]] = []
                        source_value = transfer_state[source_id]
                        sink_value = transfer_state[sink_id]
                        for index, plan in enumerate(transfer_plans):
                            if transfer_active[index]:
                                continue
                            (
                                _event,
                                identifier,
                                operator,
                                threshold,
                                _delay,
                                _assignments,
                            ) = plan
                            if (
                                standardize_name(identifier) == source_key
                                and operator == "lt"
                            ):
                                if source_value < threshold:
                                    transfer_supported = False
                                    break
                                delta = math.log(source_value / threshold) / float(
                                    transfer_rate
                                )
                            else:
                                available = source_value
                                fraction = (
                                    (threshold - sink_value) / available
                                    if available > 0
                                    else math.inf
                                )
                                if fraction < 0:
                                    transfer_supported = False
                                    break
                                if fraction >= 1 or not math.isfinite(fraction):
                                    continue
                                delta = -math.log1p(-fraction) / float(transfer_rate)
                            if not math.isfinite(delta) or delta < -1e-12:
                                transfer_supported = False
                                break
                            candidates.append((max(0.0, delta), index))
                        if not transfer_supported:
                            break
                        next_delta = (
                            min(candidate[0] for candidate in candidates)
                            if candidates
                            else math.inf
                        )
                        crossing_time = current_time + next_delta
                        due_time = min(
                            (action[0] for action in pending_actions),
                            default=math.inf,
                        )
                        simultaneous_tolerance = 1e-11 * max(
                            1.0,
                            abs(next_delta) if math.isfinite(next_delta) else 0.0,
                            (
                                abs(due_time - current_time)
                                if math.isfinite(due_time)
                                else 0.0
                            ),
                        )
                        if (
                            math.isfinite(crossing_time)
                            and due_time <= float(context.base_t_end) + 1e-12
                            and abs(crossing_time - due_time) <= simultaneous_tolerance
                        ):
                            transfer_supported = False
                            break

                        if (
                            due_time <= float(context.base_t_end) + 1e-12
                            and due_time < crossing_time
                        ):
                            due_delta = due_time - current_time
                            if due_delta < -1e-12:
                                transfer_supported = False
                                break
                            due_state = _first_order_transfer_state_at(
                                transfer_state[source_id],
                                transfer_state[sink_id],
                                float(transfer_rate),
                                max(0.0, due_delta),
                            )
                            if due_state is None:
                                transfer_supported = False
                                break
                            transfer_state[source_id], transfer_state[sink_id] = (
                                due_state
                            )
                            current_time = due_time
                            due_records = [
                                action
                                for action in pending_actions
                                if action[0] == due_time
                            ]
                            near_due_records = [
                                action[0]
                                for action in pending_actions
                                if abs(action[0] - due_time) <= simultaneous_tolerance
                            ]
                            if any(time != due_time for time in near_due_records):
                                transfer_supported = False
                                break
                            pending_actions = [
                                action
                                for action in pending_actions
                                if action[0] != due_time
                            ]
                            due_updates: dict[str, Tuple[str, str, float]] = {}
                            for _action_time, action_updates in due_records:
                                for target_key, update in action_updates.items():
                                    prior = due_updates.get(target_key)
                                    if prior is not None and prior[2] != update[2]:
                                        transfer_supported = False
                                        break
                                    due_updates[target_key] = update
                                if not transfer_supported:
                                    break
                            if not transfer_supported:
                                break
                            previous_active = list(transfer_active)
                            for target_key, (
                                variable,
                                _pattern,
                                value,
                            ) in due_updates.items():
                                actual_target = (
                                    source_id if target_key == source_key else sink_id
                                )
                                transfer_state[actual_target] = value
                            event_sets = []
                            for variable, pattern, value in due_updates.values():
                                action = _assignment_action(
                                    context,
                                    variable,
                                    event,
                                    current_time,
                                    value,
                                    pattern,
                                )
                                if action is None:
                                    transfer_supported = False
                                    break
                                event_sets.append(action)
                            if not transfer_supported:
                                break
                            event_values = [
                                (variable, value)
                                for variable, _pattern, value in due_updates.values()
                            ]
                            transfer_schedule.append(
                                (
                                    current_time,
                                    event_sets,
                                    0.0,
                                    None,
                                    False,
                                    event_values,
                                )
                            )
                            newly_triggered: List[int] = []
                            for index, plan in enumerate(transfer_plans):
                                (
                                    _event,
                                    identifier,
                                    operator,
                                    threshold,
                                    _delay,
                                    _assignments,
                                ) = plan
                                value = transfer_state[identifier]
                                is_active = (
                                    value < threshold
                                    if operator == "lt"
                                    else value > threshold
                                )
                                if not previous_active[index] and is_active:
                                    newly_triggered.append(index)
                                transfer_active[index] = is_active
                            pending = newly_triggered
                            continue

                        if not candidates:
                            break
                        next_time = crossing_time
                        if next_time > float(context.base_t_end) + 1e-12:
                            break
                        simultaneous_tolerance = 1e-11 * max(1.0, abs(next_delta))
                        near_simultaneous = [
                            delta
                            for delta, _index in candidates
                            if abs(delta - next_delta) <= simultaneous_tolerance
                        ]
                        if any(delta != next_delta for delta in near_simultaneous):
                            transfer_supported = False
                            break
                        next_state = _first_order_transfer_state_at(
                            transfer_state[source_id],
                            transfer_state[sink_id],
                            float(transfer_rate),
                            next_delta,
                        )
                        if next_state is None:
                            transfer_supported = False
                            break
                        transfer_state[source_id], transfer_state[sink_id] = next_state
                        current_time = min(next_time, float(context.base_t_end))
                        for index, plan in enumerate(transfer_plans):
                            (
                                _event,
                                identifier,
                                operator,
                                threshold,
                                _delay,
                                _assignments,
                            ) = plan
                            value = transfer_state[identifier]
                            transfer_active[index] = (
                                value < threshold
                                if operator == "lt"
                                else value > threshold
                            )
                        pending = [
                            index for delta, index in candidates if delta == next_delta
                        ]
                        for index in pending:
                            transfer_active[index] = True
                    if not pending:
                        continue

                    for index in pending:
                        previous = last_fired_at.get(index)
                        if (
                            previous is not None
                            and abs(previous - current_time) <= 1e-12
                        ):
                            transfer_supported = False
                            break
                    if not transfer_supported:
                        break

                    trigger_state = dict(transfer_state)
                    updates: dict[str, Tuple[str, str, float]] = {}
                    update_values: dict[str, float] = {}
                    for index in pending:
                        (
                            event,
                            _identifier,
                            _operator,
                            _threshold,
                            _delay,
                            assignments,
                        ) = transfer_plans[index]
                        for variable, pattern, expression in assignments:
                            value = fold_at_state(
                                expression,
                                current_time,
                                state_values=trigger_state,
                                event_context=event,
                            )
                            if value is None or not math.isfinite(value) or value < 0:
                                transfer_supported = False
                                break
                            target_key = standardize_name(variable)
                            prior_value = update_values.get(target_key)
                            if prior_value is not None and prior_value != float(value):
                                transfer_supported = False
                                break
                            if prior_value is None:
                                updates[target_key] = (variable, pattern, float(value))
                                update_values[target_key] = float(value)
                        if not transfer_supported:
                            break
                    if not transfer_supported:
                        break

                    event_sets = []
                    for variable, pattern, value in updates.values():
                        action = _assignment_action(
                            context, variable, event, current_time, value, pattern
                        )
                        if action is None:
                            transfer_supported = False
                            break
                        event_sets.append(action)
                    if not transfer_supported:
                        break
                    event_values = [
                        (variable, value)
                        for variable, _pattern, value in updates.values()
                    ]
                    event_delays = {transfer_plans[index][4] for index in pending}
                    if len(event_delays) != 1:
                        transfer_supported = False
                        break
                    delay = next(iter(event_delays))
                    for index in pending:
                        last_fired_at[index] = current_time
                    if delay > 0:
                        execution_time = current_time + delay
                        if not math.isfinite(execution_time):
                            transfer_supported = False
                            break
                        if execution_time <= float(context.base_t_end) + 1e-12:
                            pending_actions.append(
                                (
                                    min(execution_time, float(context.base_t_end)),
                                    updates,
                                )
                            )
                        pending = []
                        continue

                    for target_key, (variable, _pattern, value) in updates.items():
                        actual_target = (
                            source_id if target_key == source_key else sink_id
                        )
                        transfer_state[actual_target] = value
                    transfer_schedule.append(
                        (current_time, event_sets, 0.0, None, False, event_values)
                    )

                    newly_triggered: List[int] = []
                    for index, plan in enumerate(transfer_plans):
                        was_active = transfer_active[index]
                        (
                            _event,
                            identifier,
                            operator,
                            threshold,
                            _delay,
                            _assignments,
                        ) = plan
                        value = transfer_state[identifier]
                        is_active = (
                            value < threshold if operator == "lt" else value > threshold
                        )
                        if not was_active and is_active:
                            newly_triggered.append(index)
                        transfer_active[index] = is_active
                    pending = newly_triggered
                else:
                    transfer_supported = False

                if transfer_supported:
                    scheduled.extend(transfer_schedule)
                    recurrent_handled.update(id(event) for event in events)
                    normal_converted += len(events)
                    if not transfer_schedule:
                        horizon_limited += len(events)

    if (
        len(events) == 1
        and context.method.lower() != "ssa"
        and id(events[0]) not in recurrent_handled
    ):
        event = events[0]
        chain = context.resolve_first_order_chain_event_system()
        parsed = _parse_affine_state_threshold(event.trigger)
        chain_supported = chain is not None and parsed is not None
        if chain_supported:
            assert chain is not None and parsed is not None
            (
                source_id,
                intermediate_id,
                product_id,
                first_rate,
                second_rate,
            ) = chain
            identifier, operator, threshold_expression = parsed
            threshold = fold(threshold_expression, event_context=event)
            delay = fold(event.delay, event_context=event) if event.delay else 0.0
            initial_values = {
                name: context.resolve_initial_value(name)
                for name in (source_id, intermediate_id, product_id)
            }
            chain_supported = (
                standardize_name(identifier) == standardize_name(product_id)
                and operator in {"gt", "geq"}
                and threshold is not None
                and math.isfinite(float(threshold))
                and delay is not None
                and math.isfinite(float(delay))
                and float(delay) >= 0
                and (float(delay) == 0 or event.trigger_persistent is not False)
                and math.isfinite(float(first_rate))
                and math.isfinite(float(second_rate))
                and float(first_rate) > 0
                and float(second_rate) > 0
                and all(
                    value is not None
                    and math.isfinite(float(value))
                    and float(value) >= 0
                    for value in initial_values.values()
                )
                and not event.priority
                and len(event.assignments) == 1
            )
            if chain_supported:
                variable, assignment_expression = _event_assignment(
                    event.assignments[0]
                )
                assignment_value = fold(assignment_expression, event_context=event)
                chain_supported = (
                    standardize_name(variable) == standardize_name(product_id)
                    and assignment_value is not None
                    and math.isfinite(float(assignment_value))
                    and (
                        operator != "gt" or float(assignment_value) != float(threshold)
                    )
                )
            if chain_supported:
                assert threshold is not None and assignment_value is not None
                source = float(initial_values[source_id])
                intermediate = float(initial_values[intermediate_id])
                product = float(initial_values[product_id])
                threshold_value = float(threshold)
                assignment_number = float(assignment_value)
                horizon = float(context.base_t_end)
                delay_value = float(delay)
                current_time = 0.0
                initially_active = (
                    product > threshold_value
                    if operator == "gt"
                    else product >= threshold_value
                )
                pending_initial = initially_active and not event.trigger_initial_value
                active = initially_active
                chain_schedule: List[
                    Tuple[
                        float,
                        List[Tuple[str, str, float]],
                        float,
                        Optional[SBMLEvent],
                        bool,
                        List[Tuple[str, float]],
                    ]
                ] = []
                pending_due: Optional[float] = None

                def terminal_after(
                    elapsed: float,
                ) -> Optional[Tuple[float, float, float]]:
                    states = _first_order_chain_state_at(
                        source,
                        intermediate,
                        float(first_rate),
                        float(second_rate),
                        elapsed,
                    )
                    if states is None:
                        return None
                    next_source, next_intermediate = states
                    next_product = (
                        product
                        + source
                        + intermediate
                        - next_source
                        - next_intermediate
                    )
                    if not math.isfinite(next_product) or next_product < -1e-12:
                        return None
                    return max(0.0, next_product), next_source, next_intermediate

                chain_valid = True
                for _ in range(10_000):
                    if pending_due is not None:
                        if pending_due > horizon:
                            chain_valid = False
                            break
                        due_state = terminal_after(pending_due - current_time)
                        if due_state is None:
                            chain_valid = False
                            break
                        current_time = pending_due
                        product, source, intermediate = due_state
                        pending_due = None
                        pattern = context.resolve_species_pattern(variable)
                        if pattern is None:
                            chain_valid = False
                            break
                        action = _assignment_action(
                            context,
                            variable,
                            event,
                            current_time,
                            assignment_number,
                            pattern,
                        )
                        if action is None:
                            chain_valid = False
                            break
                        chain_schedule.append(
                            (
                                current_time,
                                [action],
                                0.0,
                                event,
                                False,
                                [(standardize_name(variable), assignment_number)],
                            )
                        )
                        product = assignment_number
                        active = (
                            product > threshold_value
                            if operator == "gt"
                            else product >= threshold_value
                        )
                        if current_time >= horizon or active:
                            break
                        continue

                    crossing_delta: Optional[float] = 0.0 if pending_initial else None
                    pending_initial = False
                    if crossing_delta is None:
                        if active or current_time >= horizon:
                            break
                        remaining = horizon - current_time
                        endpoint = terminal_after(remaining)
                        if endpoint is None:
                            chain_valid = False
                            break
                        endpoint_true = (
                            endpoint[0] > threshold_value
                            if operator == "gt"
                            else endpoint[0] >= threshold_value
                        )
                        if not endpoint_true:
                            break
                        low, high = 0.0, remaining
                        for _ in range(80):
                            middle = 0.5 * (low + high)
                            candidate = terminal_after(middle)
                            if candidate is None:
                                chain_valid = False
                                break
                            candidate_true = (
                                candidate[0] > threshold_value
                                if operator == "gt"
                                else candidate[0] >= threshold_value
                            )
                            if candidate_true:
                                high = middle
                            else:
                                low = middle
                        if not chain_valid:
                            break
                        crossing_delta = high

                    crossing_state = terminal_after(crossing_delta)
                    if crossing_state is None:
                        chain_valid = False
                        break
                    current_time += crossing_delta
                    product, source, intermediate = crossing_state
                    if delay_value > 0:
                        pending_due = current_time + delay_value
                        if pending_due > horizon:
                            chain_valid = False
                            break
                        continue
                    pattern = context.resolve_species_pattern(variable)
                    if pattern is None or not chain_supported:
                        chain_valid = False
                        break
                    action = _assignment_action(
                        context,
                        variable,
                        event,
                        current_time,
                        assignment_number,
                        pattern,
                    )
                    if action is None:
                        chain_valid = False
                        break
                    chain_schedule.append(
                        (
                            current_time,
                            [action],
                            0.0,
                            event,
                            False,
                            [(standardize_name(variable), assignment_number)],
                        )
                    )
                    product = assignment_number
                    active = (
                        product > threshold_value
                        if operator == "gt"
                        else product >= threshold_value
                    )
                    if current_time >= horizon or active:
                        break
                else:
                    chain_valid = False

                if chain_valid:
                    scheduled.extend(chain_schedule)
                    recurrent_handled.add(id(event))
                    normal_converted += 1
                    if not chain_schedule:
                        horizon_limited += 1

    if (
        len(events) > 1
        and context.method.lower() != "ssa"
        and all(
            id(event) not in recurrent_handled
            and id(event) not in event_proven_inactive
            for event in events
        )
    ):
        quadratic_plans: List[dict[str, object]] = []
        statically_inactive_events: List[SBMLEvent] = []
        required_state_symbols: set[str] = set()
        event_target_seed_symbols: set[str] = set()
        quadratic_group_supported = True
        for event in events:
            parsed_threshold = _parse_affine_state_threshold(event.trigger)
            parsed_difference = _parse_state_difference_threshold(event.trigger)
            difference_components = (
                _state_difference_components(parsed_difference[0])
                if parsed_difference is not None
                else None
            )
            if (
                (
                    parsed_threshold is None
                    or fold(parsed_threshold[2], event_context=event) is None
                )
                and difference_components is not None
                and all(
                    context.resolve_species_pattern(symbol) is not None
                    for symbol in difference_components
                )
            ):
                parsed_threshold = parsed_difference
            expanded_delay = context.expand_functions(event.delay or "")
            delay_symbols = _expression_id_runs(expanded_delay)
            delay = fold(event.delay, event_context=event) if event.delay else 0.0
            delay_uses_time = any(symbol.lower() == "time" for symbol in delay_symbols)
            if (
                parsed_threshold is None
                or event.priority
                or (delay is None and not delay_uses_time)
                or (delay is not None and (not math.isfinite(delay) or delay < 0))
                or any(
                    symbol.lower() != "time"
                    and not context.is_compile_time_constant(symbol)
                    for symbol in delay_symbols
                )
                or not event.trigger_persistent
                or (
                    (delay is None or delay > 0)
                    and not event.use_values_from_trigger_time
                )
                or fold_initial(event.trigger) != 0
            ):
                quadratic_group_supported = False
                break
            trigger_expression, operator, threshold_expression = parsed_threshold
            identifier = (
                difference_components[0]
                if difference_components is not None
                and parsed_threshold is parsed_difference
                else trigger_expression
            )
            threshold = fold(threshold_expression, event_context=event)
            if (
                operator not in {"lt", "gt"}
                or threshold is None
                or not math.isfinite(threshold)
            ):
                quadratic_group_supported = False
                break
            trigger_state_ids = (
                difference_components
                if parsed_threshold is parsed_difference
                and difference_components is not None
                else (identifier,)
            )
            trigger_state_names = {
                standardize_name(symbol) for symbol in trigger_state_ids
            }
            trigger_is_assigned = any(
                standardize_name(variable) in trigger_state_names
                for candidate in events
                for assignment in candidate.assignments
                for variable, _expression in [_event_assignment(assignment)]
            )
            constant_trajectory = context.resolve_affine_rate_for_event(
                identifier, event
            )
            initial_trigger_state = context.resolve_initial_value(identifier)
            if (
                difference_components is None
                and not trigger_is_assigned
                and constant_trajectory is not None
                and constant_trajectory[1] == 0
                and initial_trigger_state is not None
                and math.isfinite(initial_trigger_state)
                and not (
                    initial_trigger_state < threshold
                    if operator == "lt"
                    else initial_trigger_state > threshold
                )
            ):
                statically_inactive_events.append(event)
                continue
            assignments: List[Tuple[str, str, str]] = []
            seen_targets: set[str] = set()
            for assignment in event.assignments:
                variable, expression = _event_assignment(assignment)
                pattern = context.resolve_species_pattern(variable)
                normalized_variable = standardize_name(variable)
                if (
                    pattern is None
                    or normalized_variable in seen_targets
                    or not str(expression or "").strip()
                ):
                    quadratic_group_supported = False
                    break
                seen_targets.add(normalized_variable)
                assignments.append((variable, pattern, expression))
                # Supply every event target's initial value to trajectory
                # resolvers. Another event may assign a species used by this
                # event's rate law, even when that species is not a trigger
                # coordinate. Do not require unrelated targets in snapshots:
                # the trajectory may not determine their later values.
                event_target_seed_symbols.add(variable)
                for symbol in re.findall(
                    r"[A-Za-z_][A-Za-z0-9_]*", str(expression or "")
                ):
                    if standardize_name(symbol) == "time":
                        continue
                    if context.is_compile_time_constant(symbol):
                        continue
                    if (
                        context.resolve_species_pattern(symbol) is not None
                        or context.is_param(symbol)
                        or context.is_compartment(symbol)
                    ):
                        required_state_symbols.add(symbol)
            if not quadratic_group_supported or not assignments:
                quadratic_group_supported = False
                break
            required_state_symbols.add(identifier)
            if parsed_threshold is parsed_difference and difference_components:
                required_state_symbols.update(difference_components)
            quadratic_plans.append(
                {
                    "event": event,
                    "identifier": identifier,
                    "operator": operator,
                    "threshold": float(threshold),
                    "difference_components": (
                        difference_components
                        if parsed_threshold is parsed_difference
                        else None
                    ),
                    "assignments": assignments,
                    "delay": None if delay is None else float(delay),
                    "delay_expression": event.delay or "",
                }
            )

        initial_state: dict[str, float] = {}
        if quadratic_group_supported:
            for symbol in required_state_symbols | event_target_seed_symbols:
                value = context.resolve_initial_value(symbol)
                if value is None or not math.isfinite(value):
                    quadratic_group_supported = False
                    break
                initial_state[symbol] = float(value)

        required_state_names = {
            standardize_name(symbol) for symbol in required_state_symbols
        }
        if quadratic_group_supported:
            for plan in quadratic_plans:
                event = plan["event"]
                identifier = str(plan["identifier"])
                trajectory = context.resolve_quadratic_rate_from_state(
                    identifier, event, initial_state
                )
                if trajectory is None:
                    quadratic_group_supported = False
                    break
                initial_value = trajectory[0]
                initial_snapshot = context.resolve_quadratic_state_values_from_state(
                    identifier, initial_value, event, initial_state
                )
                if initial_snapshot is None or not required_state_names.issubset(
                    {standardize_name(symbol) for symbol in initial_snapshot}
                ):
                    quadratic_group_supported = False
                    break

        def quadratic_trigger_active(
            plan: Mapping[str, object], state_values: Mapping[str, float]
        ) -> Optional[bool]:
            identifier = str(plan["identifier"])
            components = plan.get("difference_components")
            if isinstance(components, tuple) and len(components) == 2:
                normalized_components = tuple(
                    standardize_name(str(symbol)) for symbol in components
                )
                component_values = {
                    standardize_name(symbol): float(value)
                    for symbol, value in state_values.items()
                }
                if not all(
                    symbol in component_values for symbol in normalized_components
                ):
                    return None
                state_value = (
                    component_values[normalized_components[0]]
                    - component_values[normalized_components[1]]
                )
            else:
                normalized_identifier = standardize_name(identifier)
                state_value = next(
                    (
                        float(value)
                        for symbol, value in state_values.items()
                        if standardize_name(symbol) == normalized_identifier
                    ),
                    None,
                )
            if state_value is None or not math.isfinite(state_value):
                return None
            threshold = float(plan["threshold"])
            operator = str(plan["operator"])
            if state_value != threshold:
                return (
                    state_value < threshold
                    if operator == "lt"
                    else state_value > threshold
                )
            event = plan["event"]
            if isinstance(components, tuple) and len(components) == 2:
                derivatives = []
                for symbol in components:
                    trajectory = context.resolve_quadratic_rate_from_state(
                        str(symbol), event, state_values
                    )
                    if trajectory is None:
                        return None
                    initial, quadratic, linear, constant = trajectory
                    derivatives.append(
                        quadratic * initial * initial + linear * initial + constant
                    )
                derivative = derivatives[0] - derivatives[1]
            else:
                trajectory = context.resolve_quadratic_rate_from_state(
                    identifier, event, state_values
                )
                if trajectory is None:
                    return None
                initial, quadratic, linear, constant = trajectory
                derivative = quadratic * initial * initial + linear * initial + constant
            return derivative < 0 if operator == "lt" else derivative > 0

        def quadratic_plan_crossing(
            plan: Mapping[str, object], state_values: Mapping[str, float]
        ) -> Optional[
            Tuple[Optional[float], float, float, Tuple[float, float, float, float]]
        ]:
            identifier = str(plan["identifier"])
            event = plan["event"]
            trajectory = context.resolve_quadratic_rate_from_state(
                identifier, event, state_values
            )
            if trajectory is None:
                return None
            initial, quadratic, linear, constant = trajectory
            threshold = float(plan["threshold"])
            components = plan.get("difference_components")
            if not isinstance(components, tuple) or len(components) != 2:
                derivative = (
                    quadratic * threshold * threshold + linear * threshold + constant
                )
                return (
                    _quadratic_crossing_time(
                        initial, threshold, quadratic, linear, constant
                    ),
                    threshold,
                    derivative,
                    trajectory,
                )

            normalized_values = {
                standardize_name(symbol): float(value)
                for symbol, value in state_values.items()
            }
            left_name, right_name = (str(symbol) for symbol in components)
            left_key, right_key = (
                standardize_name(left_name),
                standardize_name(right_name),
            )
            if left_key not in normalized_values or right_key not in normalized_values:
                return None
            current_difference = (
                normalized_values[left_key] - normalized_values[right_key]
            )
            step = max(1.0, abs(initial))
            projected_differences: List[float] = []
            for coordinate in (initial + step, initial + 2.0 * step):
                snapshot = context.resolve_quadratic_state_values_from_state(
                    identifier, coordinate, event, state_values
                )
                if snapshot is None:
                    return None
                values = {
                    standardize_name(symbol): float(value)
                    for symbol, value in snapshot.items()
                }
                if left_key not in values or right_key not in values:
                    return None
                projected_differences.append(values[left_key] - values[right_key])
            slope = (projected_differences[0] - current_difference) / step
            predicted_second = current_difference + 2.0 * slope * step
            if not math.isfinite(slope) or abs(
                projected_differences[1] - predicted_second
            ) > 1e-12 * max(
                1.0,
                abs(current_difference),
                abs(projected_differences[0]),
                abs(projected_differences[1]),
            ):
                return None
            if abs(slope) <= 1e-14:
                return None, initial, 0.0, trajectory
            crossing_coordinate = initial - current_difference / slope
            if not math.isfinite(crossing_coordinate):
                return None
            derivative = slope * (
                quadratic * crossing_coordinate * crossing_coordinate
                + linear * crossing_coordinate
                + constant
            )
            return (
                _quadratic_crossing_time(
                    initial,
                    crossing_coordinate,
                    quadratic,
                    linear,
                    constant,
                ),
                crossing_coordinate,
                derivative,
                trajectory,
            )

        group_schedule: List[
            Tuple[
                float,
                List[Tuple[str, str, float]],
                float,
                Optional[SBMLEvent],
                bool,
                List[Tuple[str, float]],
            ]
        ] = []
        pending_quadratic_actions: List[dict[str, object]] = []
        group_state = dict(initial_state)
        group_time = 0.0
        initial_trigger_state_pending = True
        if quadratic_group_supported:
            for _ in range(10_000):
                active_by_event: dict[int, bool] = {}
                for plan in quadratic_plans:
                    active = (
                        bool(fold_initial(plan["event"].trigger))
                        if initial_trigger_state_pending
                        else quadratic_trigger_active(plan, group_state)
                    )
                    if active is None:
                        quadratic_group_supported = False
                        break
                    active_by_event[id(plan["event"])] = active
                if not quadratic_group_supported:
                    break

                transitions: List[Tuple[float, Mapping[str, object], str, float]] = []
                remaining = max(0.0, float(context.base_t_end) - group_time)
                for plan in quadratic_plans:
                    event = plan["event"]
                    identifier = str(plan["identifier"])
                    crossing = quadratic_plan_crossing(plan, group_state)
                    if crossing is None:
                        quadratic_group_supported = False
                        break
                    crossing_delta, coordinate_threshold, derivative, trajectory = (
                        crossing
                    )
                    initial, quadratic, linear, constant = trajectory
                    current_active = active_by_event[id(event)]
                    if crossing_delta is None:
                        endpoint = _quadratic_state_at_time(
                            initial, quadratic, linear, constant, remaining
                        )
                        if endpoint is None:
                            quadratic_group_supported = False
                            break
                        components = plan.get("difference_components")
                        if isinstance(components, tuple) and len(components) == 2:
                            endpoint_state = (
                                context.resolve_quadratic_state_values_from_state(
                                    identifier, endpoint, event, group_state
                                )
                            )
                            endpoint_active = (
                                None
                                if endpoint_state is None
                                else quadratic_trigger_active(plan, endpoint_state)
                            )
                        else:
                            endpoint_active = (
                                endpoint < float(plan["threshold"])
                                if plan["operator"] == "lt"
                                else endpoint > float(plan["threshold"])
                            )
                        if endpoint_active is None:
                            quadratic_group_supported = False
                            break
                        if endpoint_active != current_active:
                            quadratic_group_supported = False
                            break
                        continue

                    if crossing_delta <= 1e-12:
                        if initial_trigger_state_pending and not current_active:
                            enters_true = (
                                derivative < 0
                                if plan["operator"] == "lt"
                                else derivative > 0
                            )
                            if enters_true:
                                transitions.append(
                                    (
                                        group_time,
                                        plan,
                                        "entry",
                                        coordinate_threshold,
                                    )
                                )
                        continue
                    event_time = group_time + crossing_delta
                    endpoint = _quadratic_state_at_time(
                        initial, quadratic, linear, constant, remaining
                    )
                    if endpoint is None:
                        quadratic_group_supported = False
                        break
                    components = plan.get("difference_components")
                    if isinstance(components, tuple) and len(components) == 2:
                        endpoint_state = (
                            context.resolve_quadratic_state_values_from_state(
                                identifier, endpoint, event, group_state
                            )
                        )
                        endpoint_active = (
                            None
                            if endpoint_state is None
                            else quadratic_trigger_active(plan, endpoint_state)
                        )
                    else:
                        endpoint_active = (
                            endpoint < float(plan["threshold"])
                            if plan["operator"] == "lt"
                            else endpoint > float(plan["threshold"])
                        )
                    if endpoint_active is None:
                        quadratic_group_supported = False
                        break
                    if event_time > float(context.base_t_end) + 1e-12:
                        if endpoint_active != current_active:
                            quadratic_group_supported = False
                            break
                        continue

                    enters_true = (
                        derivative < 0 if plan["operator"] == "lt" else derivative > 0
                    )
                    is_entry = not current_active and enters_true
                    is_exit = current_active and not enters_true
                    if not is_entry and not is_exit:
                        if endpoint_active != current_active:
                            quadratic_group_supported = False
                            break
                        continue
                    transitions.append(
                        (
                            event_time,
                            plan,
                            "entry" if is_entry else "exit",
                            coordinate_threshold,
                        )
                    )

                if not quadratic_group_supported:
                    break
                if not transitions and not pending_quadratic_actions:
                    break
                transitions.sort(key=lambda item: item[0])
                if (
                    len(transitions) > 1
                    and abs(transitions[1][0] - transitions[0][0]) < 1e-12
                ):
                    quadratic_group_supported = False
                    break

                event_time, plan, transition_kind, coordinate_threshold = (
                    transitions[0] if transitions else (math.inf, {}, "", 0.0)
                )
                next_pending_time = min(
                    (float(action["time"]) for action in pending_quadratic_actions),
                    default=math.inf,
                )
                if next_pending_time <= event_time + 1e-12:
                    if abs(next_pending_time - event_time) < 1e-12:
                        quadratic_group_supported = False
                        break
                    pending = [
                        action
                        for action in pending_quadratic_actions
                        if abs(float(action["time"]) - next_pending_time) < 1e-12
                    ]
                    if len(pending) != 1:
                        quadratic_group_supported = False
                        break
                    action = pending[0]
                    pending_plan = action["plan"]
                    if not isinstance(pending_plan, Mapping):
                        quadratic_group_supported = False
                        break
                    pending_event = pending_plan["event"]
                    pending_identifier = str(pending_plan["identifier"])
                    pending_trajectory = context.resolve_quadratic_rate_from_state(
                        pending_identifier, pending_event, group_state
                    )
                    if pending_trajectory is None:
                        quadratic_group_supported = False
                        break
                    pending_value = _quadratic_state_at_time(
                        *pending_trajectory, next_pending_time - group_time
                    )
                    if pending_value is None:
                        quadratic_group_supported = False
                        break
                    pending_state = context.resolve_quadratic_state_values_from_state(
                        pending_identifier,
                        pending_value,
                        pending_event,
                        group_state,
                    )
                    if pending_state is None or not required_state_names.issubset(
                        {standardize_name(symbol) for symbol in pending_state}
                    ):
                        quadratic_group_supported = False
                        break
                    active_before: dict[int, bool] = {}
                    for other_plan in quadratic_plans:
                        active = quadratic_trigger_active(other_plan, pending_state)
                        if active is None:
                            quadratic_group_supported = False
                            break
                        active_before[id(other_plan["event"])] = active
                    if not quadratic_group_supported:
                        break
                    next_state = {
                        **group_state,
                        **{
                            str(symbol): float(value)
                            for symbol, value in pending_state.items()
                        },
                    }
                    pending_values = list(action["values"])
                    assignment_variables = {
                        standardize_name(variable): variable
                        for variable, _pattern, _expression in pending_plan[
                            "assignments"
                        ]
                    }
                    for normalized_target, numeric_value in pending_values:
                        variable = assignment_variables.get(normalized_target)
                        if variable is None:
                            quadratic_group_supported = False
                            break
                        next_state[variable] = float(numeric_value)
                    if not quadratic_group_supported:
                        break
                    for other_plan in quadratic_plans:
                        post_active = quadratic_trigger_active(other_plan, next_state)
                        if post_active is None or (
                            other_plan["event"] is not pending_event
                            and not active_before[id(other_plan["event"])]
                            and post_active
                        ):
                            quadratic_group_supported = False
                            break
                    if not quadratic_group_supported:
                        break
                    group_schedule.append(
                        (
                            next_pending_time,
                            list(action["sets"]),
                            0.0,
                            pending_event,
                            False,
                            pending_values,
                        )
                    )
                    pending_quadratic_actions.remove(action)
                    group_state = next_state
                    group_time = next_pending_time
                    initial_trigger_state_pending = False
                    continue

                if not transitions:
                    break
                initial_trigger_state_pending = False
                event = plan["event"]
                identifier = str(plan["identifier"])
                threshold = float(coordinate_threshold)
                crossing_state = context.resolve_quadratic_state_values_from_state(
                    identifier, threshold, event, group_state
                )
                if crossing_state is None or not required_state_names.issubset(
                    {standardize_name(symbol) for symbol in crossing_state}
                ):
                    quadratic_group_supported = False
                    break
                group_state = {
                    **group_state,
                    **{
                        str(symbol): float(value)
                        for symbol, value in crossing_state.items()
                    },
                }
                if transition_kind == "exit":
                    group_time = event_time
                    continue

                scheduled_sets: List[Tuple[str, str, float]] = []
                event_values: List[Tuple[str, float]] = []
                next_state = dict(group_state)
                event_value_state = {**group_state, "time": event_time}
                for variable, pattern, expression in plan["assignments"]:
                    value = fold_at_state(
                        expression,
                        event_time,
                        state_values=event_value_state,
                        event_context=event,
                    )
                    if value is None or not math.isfinite(value):
                        quadratic_group_supported = False
                        break
                    numeric_value = float(value)
                    action = _assignment_action(
                        context,
                        variable,
                        event,
                        float(event_value_state["time"]),
                        numeric_value,
                        pattern,
                    )
                    if action is None:
                        quadratic_group_supported = False
                        break
                    scheduled_sets.append(action)
                    event_values.append((standardize_name(variable), numeric_value))
                    next_state[variable] = numeric_value
                if not quadratic_group_supported:
                    break

                planned_delay = plan["delay"]
                delay_value = (
                    fold(
                        str(plan["delay_expression"]),
                        time_value=event_time,
                        event_context=event,
                    )
                    if planned_delay is None
                    else float(planned_delay)
                )
                if (
                    delay_value is None
                    or not math.isfinite(delay_value)
                    or delay_value < 0
                ):
                    quadratic_group_supported = False
                    break
                delay = float(delay_value)
                if delay == 0:
                    for other_plan in quadratic_plans:
                        post_active = quadratic_trigger_active(other_plan, next_state)
                        if post_active is None:
                            quadratic_group_supported = False
                            break
                        if (
                            other_plan["event"] is not event
                            and not active_by_event[id(other_plan["event"])]
                            and post_active
                        ):
                            # An immediate assignment caused another trigger
                            # to become true at this same time; ordering
                            # without priorities is ambiguous.
                            quadratic_group_supported = False
                            break
                if not quadratic_group_supported:
                    break

                execution_time = event_time + delay
                if delay > 0 and execution_time <= float(context.base_t_end) + 1e-12:
                    pending_quadratic_actions.append(
                        {
                            "time": execution_time,
                            "plan": plan,
                            "sets": scheduled_sets,
                            "values": event_values,
                        }
                    )
                if delay == 0:
                    group_schedule.append(
                        (event_time, scheduled_sets, 0.0, event, False, event_values)
                    )
                    group_state = next_state
                group_time = event_time
            else:
                quadratic_group_supported = False

        if quadratic_group_supported:
            inactive_event_ids = {id(event) for event in statically_inactive_events}
            recurrent_handled.update(
                id(event) for event in events if id(event) not in inactive_event_ids
            )
            event_proven_inactive.update(inactive_event_ids)
            if group_schedule:
                scheduled.extend(group_schedule)
                normal_converted += len(quadratic_plans)
                horizon_limited += len(statically_inactive_events)
            else:
                event_proven_inactive.update(id(event) for event in events)
                horizon_limited += len(events)

    if len(events) == 1 and id(events[0]) not in recurrent_handled:
        event = events[0]
        parsed_difference = _parse_state_difference_threshold(event.trigger)
        difference_components = (
            _state_difference_components(parsed_difference[0])
            if parsed_difference is not None
            else None
        )
        if difference_components is not None and all(
            context.resolve_species_pattern(symbol) is not None
            for symbol in difference_components
        ):
            parsed_threshold = parsed_difference
        else:
            parsed_threshold = _parse_affine_state_threshold(event.trigger)
        delay_symbols = _expression_id_runs(event.delay or "")
        delay_value = fold(event.delay, event_context=event) if event.delay else 0.0
        quadratic_delay_is_supported = (
            delay_value is not None
            and math.isfinite(delay_value)
            and delay_value >= 0
            and all(
                context.is_compile_time_constant(symbol) for symbol in delay_symbols
            )
            and (
                delay_value == 0
                or (event.trigger_persistent and event.use_values_from_trigger_time)
            )
        )
        if (
            parsed_threshold is not None
            and quadratic_delay_is_supported
            and not event.priority
            and float(context.base_t_end) > 0
            and math.isfinite(float(context.base_t_end))
        ):
            identifier, operator, threshold_expression = parsed_threshold
            threshold = fold(threshold_expression, event_context=event)
            initial_truth = fold_initial(event.trigger)
            assignment_targets: List[Tuple[str, str, str]] = []
            assignments_are_species = True
            seen_targets: set[str] = set()
            for assignment in event.assignments:
                variable, expression = _event_assignment(assignment)
                pattern = context.resolve_species_pattern(variable)
                normalized_variable = standardize_name(variable)
                if (
                    pattern is None
                    or normalized_variable in seen_targets
                    or not str(expression or "").strip()
                ):
                    assignments_are_species = False
                    break
                seen_targets.add(normalized_variable)
                assignment_targets.append((variable, pattern, expression))

            if (
                threshold is not None
                and math.isfinite(threshold)
                and initial_truth == 0
                and assignments_are_species
                and assignments
            ):

                def comparison_true(value: float) -> bool:
                    if operator == "gt":
                        return value > threshold
                    if operator == "geq":
                        return value >= threshold
                    if operator == "lt":
                        return value < threshold
                    return value <= threshold

                state_values: Mapping[str, float] = {}
                time_value = 0.0
                recurrence: List[
                    Tuple[
                        float,
                        List[Tuple[str, str, float]],
                        float,
                        Optional[SBMLEvent],
                        bool,
                        List[Tuple[str, float]],
                    ]
                ] = []
                recurrence_is_proven = True
                no_firing_within_horizon = False
                pending_action: Optional[
                    Tuple[
                        float,
                        List[Tuple[str, str, float]],
                        List[Tuple[str, float]],
                    ]
                ] = None
                for _ in range(10_000):
                    if pending_action is not None:
                        due_time, scheduled_sets, event_values = pending_action
                        if due_time > float(context.base_t_end) + 1e-12:
                            no_firing_within_horizon = not recurrence
                            break
                        trajectory = context.resolve_quadratic_rate_from_state(
                            identifier, event, state_values
                        )
                        if trajectory is None:
                            recurrence_is_proven = False
                            break
                        initial, quadratic, linear, constant = trajectory
                        due_delta = due_time - time_value
                        if due_delta < -1e-12:
                            recurrence_is_proven = False
                            break
                        due_coordinate = _quadratic_state_at_time(
                            initial,
                            quadratic,
                            linear,
                            constant,
                            max(0.0, due_delta),
                        )
                        if due_coordinate is None or not comparison_true(
                            due_coordinate
                        ):
                            recurrence_is_proven = False
                            break
                        due_state = context.resolve_quadratic_state_values_from_state(
                            identifier, due_coordinate, event, state_values
                        )
                        if due_state is None:
                            recurrence_is_proven = False
                            break
                        next_state = dict(due_state)
                        for normalized_variable, value in event_values:
                            target = next(
                                (
                                    variable
                                    for variable, _pattern, _expression in assignment_targets
                                    if standardize_name(variable) == normalized_variable
                                ),
                                None,
                            )
                            if target is None:
                                recurrence_is_proven = False
                                break
                            next_state[target] = value
                        if not recurrence_is_proven:
                            break
                        post_trigger = fold_at_state(
                            event.trigger,
                            due_time,
                            state_values=next_state,
                            event_context=event,
                        )
                        if post_trigger is None or not math.isfinite(post_trigger):
                            recurrence_is_proven = False
                            break
                        recurrence.append(
                            (
                                due_time,
                                scheduled_sets,
                                0.0,
                                event,
                                False,
                                event_values,
                            )
                        )
                        pending_action = None
                        if post_trigger != 0:
                            break
                        state_values = next_state
                        time_value = due_time
                        continue

                    trajectory = context.resolve_quadratic_rate_from_state(
                        identifier, event, state_values
                    )
                    if trajectory is None:
                        recurrence_is_proven = False
                        break
                    initial, quadratic, linear, constant = trajectory
                    crossing_delta = _quadratic_crossing_time(
                        initial, threshold, quadratic, linear, constant
                    )
                    if crossing_delta is None:
                        endpoint = _quadratic_state_at_time(
                            initial,
                            quadratic,
                            linear,
                            constant,
                            float(context.base_t_end) - time_value,
                        )
                        if endpoint is not None and not comparison_true(endpoint):
                            if recurrence:
                                break
                            # Autonomous scalar quadratic trajectories are
                            # monotone between equilibria; a false endpoint
                            # plus no threshold root proves no firing here.
                            no_firing_within_horizon = True
                            break
                        recurrence_is_proven = False
                        break
                    derivative = (
                        quadratic * threshold * threshold
                        + linear * threshold
                        + constant
                    )
                    rising = (operator in {"gt", "geq"} and derivative > 0) or (
                        operator in {"lt", "leq"} and derivative < 0
                    )
                    crossing_time = time_value + crossing_delta
                    if (
                        not rising
                        or crossing_delta <= 1e-12
                        or not math.isfinite(crossing_time)
                    ):
                        endpoint = _quadratic_state_at_time(
                            initial,
                            quadratic,
                            linear,
                            constant,
                            float(context.base_t_end) - time_value,
                        )
                        if endpoint is not None and not comparison_true(endpoint):
                            if not recurrence:
                                no_firing_within_horizon = True
                            break
                        recurrence_is_proven = False
                        break
                    if crossing_time > float(context.base_t_end) + 1e-12:
                        no_firing_within_horizon = not recurrence
                        break
                    crossing_state = context.resolve_quadratic_state_values_from_state(
                        identifier, threshold, event, state_values
                    )
                    if crossing_state is None:
                        recurrence_is_proven = False
                        break
                    next_state = dict(crossing_state)
                    scheduled_sets: List[Tuple[str, str, float]] = []
                    event_values: List[Tuple[str, float]] = []
                    for variable, pattern, expression in assignment_targets:
                        value = fold_at_state(
                            expression,
                            crossing_time,
                            state_values=crossing_state,
                            event_context=event,
                        )
                        if value is None or not math.isfinite(value):
                            recurrence_is_proven = False
                            break
                        action = _assignment_action(
                            context,
                            variable,
                            event,
                            crossing_time,
                            float(value),
                            pattern,
                        )
                        if action is None:
                            recurrence_is_proven = False
                            break
                        scheduled_sets.append(action)
                        event_values.append((standardize_name(variable), float(value)))
                        next_state[variable] = value
                    if not recurrence_is_proven:
                        break
                    if delay_value > 0:
                        execution_time = crossing_time + float(delay_value)
                        if execution_time > float(context.base_t_end) + 1e-12:
                            no_firing_within_horizon = not recurrence
                            break
                        pending_action = (
                            min(execution_time, float(context.base_t_end)),
                            scheduled_sets,
                            event_values,
                        )
                        state_values = crossing_state
                        time_value = crossing_time
                        continue
                    post_trigger = fold_at_state(
                        event.trigger,
                        crossing_time,
                        state_values=next_state,
                        event_context=event,
                    )
                    if post_trigger is None:
                        recurrence_is_proven = False
                        break
                    recurrence.append(
                        (
                            crossing_time,
                            scheduled_sets,
                            0.0,
                            event,
                            False,
                            event_values,
                        )
                    )
                    if post_trigger != 0:
                        # A scalar autonomous quadratic trajectory is monotone
                        # between equilibria. If the reset leaves the trigger
                        # true, it can exit the trigger region only once and
                        # cannot create another false-to-true edge.
                        break
                    state_values = next_state
                    time_value = crossing_time
                else:
                    recurrence_is_proven = False
                if recurrence and recurrence_is_proven:
                    scheduled.extend(recurrence)
                    recurrent_handled.add(id(event))
                    normal_converted += 1
                elif no_firing_within_horizon and recurrence_is_proven:
                    event_proven_inactive.add(id(event))
                    horizon_limited += 1

    def conjunction_stays_false_through_horizon(event: SBMLEvent) -> bool:
        """Prove one monotone conjunct stays false for this run's horizon."""
        terms = _split_call_arguments(event.trigger)
        if terms is None:
            return False
        horizon = float(context.base_t_end)
        if not math.isfinite(horizon) or horizon < 0:
            return False
        for term in terms:
            parsed = _parse_affine_state_threshold(term)
            if parsed is None:
                continue
            identifier, operator, threshold_expression = parsed
            threshold = fold(threshold_expression, event_context=event)
            initial = context.resolve_initial_value(identifier)
            if (
                threshold is None
                or initial is None
                or not math.isfinite(threshold)
                or not math.isfinite(initial)
            ):
                continue
            trajectory = context.resolve_affine_rate_for_event(identifier, event)
            exponential = None
            if trajectory is None:
                exponential = context.resolve_exponential_rate_for_event(
                    identifier, event
                )
            if trajectory is not None:
                value_at_end = trajectory[0] + trajectory[1] * horizon
            elif exponential is not None:
                try:
                    value_at_end = exponential[0] * math.exp(exponential[1] * horizon)
                except OverflowError:
                    continue
            else:
                continue
            if not math.isfinite(value_at_end):
                continue

            def satisfies(value: float) -> bool:
                if operator == "gt":
                    return value > threshold
                if operator == "geq":
                    return value >= threshold
                if operator == "lt":
                    return value < threshold
                return value <= threshold

            # Each accepted trajectory is monotone, so a one-sided comparison
            # that is false at both endpoints is false throughout the run.
            if not satisfies(initial) and not satisfies(value_at_end):
                return True
        return False

    for _source_index, event in ordered_events:
        if (
            id(event) in periodic_handled
            or id(event) in event_proven_inactive
            or id(event) in recurrent_handled
        ):
            continue
        if id(event) in static_event_no_action:
            normal_converted += 1
            continue
        if id(event) in affine_interval_no_action:
            normal_converted += 1
            continue
        if conjunction_stays_false_through_horizon(event):
            normal_converted += 1
            horizon_limited += 1
            continue
        event_trigger = event.trigger
        gated_time_bounds: Optional[Tuple[float, float]] = None
        gated_state = _parse_gated_affine_state_threshold(
            event.trigger, lambda expression: fold(expression, event_context=event)
        )
        if gated_state is not None:
            state_expression, lower_expressions, upper_expressions, gate_is_true = (
                gated_state
            )
            if not gate_is_true:
                normal_converted += 1
                continue
            lower_values = [
                fold(value, event_context=event) for value in lower_expressions
            ]
            upper_values = [
                fold(value, event_context=event) for value in upper_expressions
            ]
            initial_state_truth = fold_initial(state_expression)
            if static_initial_gates_are_safe and initial_state_truth == 0:
                normal_converted += 1
                continue
            if (
                all(
                    value is not None and math.isfinite(value) for value in lower_values
                )
                and all(
                    value is not None and math.isfinite(value) for value in upper_values
                )
                and initial_state_truth == 0
            ):
                lower_bound = max(float(value) for value in lower_values)
                upper_bound = (
                    min(float(value) for value in upper_values)
                    if upper_values
                    else math.inf
                )
                if lower_bound <= upper_bound:
                    event_trigger = state_expression
                    gated_time_bounds = (lower_bound, upper_bound)
        trigger_state_values: Optional[dict[str, float]] = None
        trigger_state_trajectory: Optional[Tuple[str, str, float, float]] = None
        trigger_threshold_value: Optional[float] = None
        event_changes_trigger_state = False
        affine_interval = affine_interval_schedules.get(id(event))
        static_initial_values = static_event_initial_fires.get(id(event))
        if static_initial_values is not None:
            threshold = "0"
            window_end: Optional[float] = None
            trigger_state_values = dict(static_initial_values)
        elif affine_interval is not None:
            (
                interval_identifier,
                interval_kind,
                interval_initial,
                interval_slope,
                interval_entry,
                _interval_lower,
                _interval_upper,
                interval_exit,
                _interval_lower_operator,
                _interval_upper_operator,
                interval_entry_state,
            ) = affine_interval
            threshold = _format_number(interval_entry)
            window_end: Optional[float] = interval_exit
            trigger_state_values = {interval_identifier: interval_entry_state}
            trigger_state_trajectory = (
                interval_identifier,
                interval_kind,
                interval_initial,
                interval_slope,
            )
        else:
            threshold = parse_time_threshold(event_trigger)
            window_end = None
        scale_identifier: Optional[str] = None
        if threshold is None:
            state_threshold = _parse_affine_state_threshold(event_trigger)
            rate_of_threshold = False
            state_threshold_scale = "1"
            difference_threshold = _parse_state_difference_threshold(event_trigger)
            if difference_threshold is not None and (
                context.resolve_quadratic_rate_for_event(difference_threshold[0], event)
                is not None
                or all(
                    context.resolve_affine_rate_for_event(identifier, event) is not None
                    for identifier in _state_difference_components(
                        difference_threshold[0]
                    )
                    or ()
                )
            ):
                state_threshold = difference_threshold
            if state_threshold is None:
                state_threshold = _parse_rate_of_state_threshold(event_trigger)
                rate_of_threshold = state_threshold is not None
            if state_threshold is None:
                scaled_threshold = _parse_scaled_state_threshold(
                    event_trigger,
                    resolve_scale=lambda expression: fold(
                        expression, event_context=event
                    ),
                )
                if scaled_threshold is not None:
                    (
                        scaled_identifier,
                        scaled_operator,
                        scaled_expression,
                        scale_expression,
                    ) = scaled_threshold
                    scale_value = fold(scale_expression)
                    if scale_value is not None and math.isfinite(scale_value):
                        if scale_value < 0:
                            # A negative scale flips the comparison's
                            # direction; the resolver already returns a
                            # canonical operator, so this cannot ``KeyError``.
                            scaled_operator = _REVERSED_COMPARISON_OPERATOR[
                                scaled_operator
                            ]
                            scale_value = -scale_value
                        if scale_value > 0:
                            state_threshold = (
                                scaled_identifier,
                                scaled_operator,
                                scaled_expression,
                            )
                            state_threshold_scale = _format_number(scale_value)
            if state_threshold is not None:
                identifier, operator, threshold_expression = state_threshold
                difference_components = _state_difference_components(identifier)
                trigger_state_ids = difference_components or (identifier,)
                event_changes_trigger_state = any(
                    standardize_name(variable)
                    in {standardize_name(state_id) for state_id in trigger_state_ids}
                    and standardize_name(_strip_outer_parens(assignment_expression))
                    != standardize_name(variable)
                    for assignment in event.assignments
                    for variable, assignment_expression in [
                        _event_assignment(assignment)
                    ]
                )
                difference_trajectories = (
                    [
                        context.resolve_affine_rate_for_event(state_id, event)
                        for state_id in difference_components
                    ]
                    if difference_components is not None
                    and not event_changes_trigger_state
                    and (
                        event.use_values_from_trigger_time
                        or not event.delay
                        or fold(event.delay, event_context=event) == 0
                    )
                    else None
                )
                trajectory = None
                if not rate_of_threshold:
                    if difference_trajectories and all(difference_trajectories):
                        left, right = difference_trajectories
                        assert left is not None and right is not None
                        trajectory = (left[0] - right[0], left[1] - right[1])
                    elif difference_components is None:
                        trajectory = context.resolve_affine_rate_for_event(
                            identifier, event
                        )
                        if trajectory is None:
                            # Events sharing this trigger cannot have changed
                            # the state before its first rising edge.
                            trajectory = context.resolve_affine_priority_rate(
                                identifier, event
                            )
                if (
                    trajectory is None
                    and not rate_of_threshold
                    and not event_changes_trigger_state
                    and difference_components is None
                    and context.resolve_affine_rate_for_event is _no_event_affine_rate
                ):
                    trajectory = context.resolve_affine_rate(identifier)
                crossing_value = fold(threshold_expression)
                if crossing_value is not None:
                    scale_value = float(state_threshold_scale)
                    crossing_value /= scale_value
                    trigger_threshold_value = crossing_value
                if (
                    difference_components is not None
                    and not rate_of_threshold
                    and crossing_value is not None
                    and state_threshold_scale == "1"
                ):
                    stationary_difference = context.resolve_quadratic_rate_for_event(
                        identifier, event
                    )
                    if stationary_difference is not None and stationary_difference[
                        1:
                    ] == (0.0, 0.0, 0.0):
                        initial_difference = stationary_difference[0]
                        initially_true = (
                            initial_difference > crossing_value
                            if operator == "gt"
                            else (
                                initial_difference >= crossing_value
                                if operator == "geq"
                                else (
                                    initial_difference < crossing_value
                                    if operator == "lt"
                                    else initial_difference <= crossing_value
                                )
                            )
                        )
                        if not initially_true:
                            normal_converted += 1
                            continue
                if trajectory is not None and crossing_value is not None:
                    initial_value, slope = trajectory
                    trigger_state_trajectory = (
                        identifier,
                        "affine",
                        initial_value,
                        slope,
                    )
                    initially_true = (
                        initial_value > crossing_value
                        if operator == "gt"
                        else (
                            initial_value >= crossing_value
                            if operator == "geq"
                            else (
                                initial_value < crossing_value
                                if operator == "lt"
                                else initial_value <= crossing_value
                            )
                        )
                    )
                    if slope == 0:
                        if initially_true and not event.trigger_initial_value:
                            threshold = "0"
                            trigger_state_values = (
                                {
                                    difference_components[0]: difference_trajectories[
                                        0
                                    ][0],
                                    difference_components[1]: difference_trajectories[
                                        1
                                    ][0],
                                }
                                if difference_components is not None
                                and difference_trajectories is not None
                                else {identifier: initial_value}
                            )
                        else:
                            normal_converted += 1
                            continue
                    elif initially_true:
                        if not event.trigger_initial_value:
                            threshold = "0"
                            trigger_state_values = (
                                {
                                    difference_components[0]: difference_trajectories[
                                        0
                                    ][0],
                                    difference_components[1]: difference_trajectories[
                                        1
                                    ][0],
                                }
                                if difference_components is not None
                                and difference_trajectories is not None
                                else {identifier: initial_value}
                            )
                        else:
                            normal_converted += 1
                            continue
                    else:
                        rising = (operator in {"gt", "geq"} and slope > 0) or (
                            operator in {"lt", "leq"} and slope < 0
                        )
                        if not rising:
                            normal_converted += 1
                            continue
                        crossing_time = (crossing_value - initial_value) / slope
                        if math.isfinite(crossing_time) and crossing_time >= 0:
                            threshold = _format_number(crossing_time)
                            trigger_state_values = (
                                {
                                    difference_components[0]: difference_trajectories[
                                        0
                                    ][0]
                                    + difference_trajectories[0][1] * crossing_time,
                                    difference_components[1]: difference_trajectories[
                                        1
                                    ][0]
                                    + difference_trajectories[1][1] * crossing_time,
                                }
                                if difference_components is not None
                                and difference_trajectories is not None
                                else {identifier: crossing_value}
                            )
                elif crossing_value is not None:
                    exponential = context.resolve_exponential_rate_for_event(
                        identifier, event
                    )
                    if (
                        exponential is None
                        and context.resolve_exponential_rate_for_event
                        is _no_event_exponential_rate
                    ):
                        exponential = context.resolve_exponential_rate(identifier)
                    if exponential is not None:
                        initial_value, exponent = exponential
                        trigger_state_trajectory = (
                            identifier,
                            "exponential",
                            initial_value,
                            exponent,
                        )
                        initial_trigger_value = (
                            initial_value * exponent
                            if rate_of_threshold
                            else initial_value
                        )
                        crossing_state_value = (
                            crossing_value / exponent
                            if rate_of_threshold and exponent != 0
                            else crossing_value
                        )
                        initially_true = (
                            initial_trigger_value > crossing_value
                            if operator == "gt"
                            else (
                                initial_trigger_value >= crossing_value
                                if operator == "geq"
                                else (
                                    initial_trigger_value < crossing_value
                                    if operator == "lt"
                                    else initial_trigger_value <= crossing_value
                                )
                            )
                        )
                        if (
                            exponent == 0
                            or initial_trigger_value == 0
                            or (
                                rate_of_threshold
                                and not math.isfinite(crossing_state_value)
                            )
                        ):
                            if initially_true and not event.trigger_initial_value:
                                threshold = "0"
                                trigger_state_values = {identifier: initial_value}
                            else:
                                normal_converted += 1
                                continue
                        elif initially_true:
                            if not event.trigger_initial_value:
                                threshold = "0"
                                trigger_state_values = {identifier: initial_value}
                            else:
                                normal_converted += 1
                                continue
                        else:
                            derivative_sign = initial_trigger_value * exponent
                            rising = (
                                operator in {"gt", "geq"} and derivative_sign > 0
                            ) or (operator in {"lt", "leq"} and derivative_sign < 0)
                            ratio = crossing_value / initial_trigger_value
                            if not rising or ratio <= 0:
                                normal_converted += 1
                                continue
                            crossing_time = math.log(ratio) / exponent
                            if math.isfinite(crossing_time) and crossing_time >= 0:
                                threshold = _format_number(crossing_time)
                                trigger_state_values = {
                                    identifier: crossing_state_value
                                }
                    elif not event_changes_trigger_state and not rate_of_threshold:
                        square_linear = context.resolve_square_linear_rate_for_event(
                            identifier, event
                        )
                        if square_linear is not None:
                            initial_value, squared_slope = square_linear
                            if initial_value <= 0 or crossing_value <= 0:
                                continue
                            initially_true = (
                                initial_value > crossing_value
                                if operator == "gt"
                                else (
                                    initial_value >= crossing_value
                                    if operator == "geq"
                                    else (
                                        initial_value < crossing_value
                                        if operator == "lt"
                                        else initial_value <= crossing_value
                                    )
                                )
                            )
                            if initially_true:
                                if not event.trigger_initial_value:
                                    threshold = "0"
                                    trigger_state_values = {identifier: initial_value}
                                else:
                                    normal_converted += 1
                                    continue
                            else:
                                rising = (
                                    operator in {"gt", "geq"} and squared_slope > 0
                                ) or (operator in {"lt", "leq"} and squared_slope < 0)
                                crossing_time = (
                                    (
                                        crossing_value * crossing_value
                                        - initial_value * initial_value
                                    )
                                    / squared_slope
                                    if squared_slope != 0
                                    else math.inf
                                )
                                if (
                                    rising
                                    and math.isfinite(crossing_time)
                                    and crossing_time >= 0
                                ):
                                    volume_change = (
                                        context.resolve_species_volume_change_for_event(
                                            identifier, event
                                        )
                                    )
                                    if volume_change is not None:
                                        old_volume, new_volume = volume_change
                                        post_event_value = (
                                            crossing_value * old_volume / new_volume
                                        )
                                        post_event_true = (
                                            post_event_value > crossing_value
                                            if operator == "gt"
                                            else (
                                                post_event_value >= crossing_value
                                                if operator == "geq"
                                                else (
                                                    post_event_value < crossing_value
                                                    if operator == "lt"
                                                    else post_event_value
                                                    <= crossing_value
                                                )
                                            )
                                        )
                                        if not post_event_true and squared_slope != 0:
                                            reentry_delay = (
                                                crossing_value * crossing_value
                                                - post_event_value * post_event_value
                                            ) / squared_slope
                                            reentry_time = crossing_time + reentry_delay
                                            if (
                                                math.isfinite(reentry_time)
                                                and reentry_delay >= 0
                                                and reentry_time
                                                <= context.base_t_end + 1e-12
                                            ):
                                                untranslated.append(
                                                    (
                                                        event,
                                                        "volume change can cause the state trigger to re-enter within the simulation horizon",
                                                    )
                                                )
                                                continue
                                    threshold = _format_number(crossing_time)
                                    trigger_state_trajectory = (
                                        identifier,
                                        "square_linear",
                                        initial_value,
                                        squared_slope,
                                    )
                                    trigger_state_values = {identifier: crossing_value}
                    if (
                        threshold is None
                        and not event_changes_trigger_state
                        and not rate_of_threshold
                        and (not event.delay or event.trigger_persistent)
                    ):
                        quadratic_trajectory = context.resolve_quadratic_rate_for_event(
                            identifier, event
                        )
                        if quadratic_trajectory is not None:
                            (
                                initial_value,
                                quadratic,
                                linear,
                                constant,
                            ) = quadratic_trajectory
                            initially_true = (
                                initial_value > crossing_value
                                if operator == "gt"
                                else (
                                    initial_value >= crossing_value
                                    if operator == "geq"
                                    else (
                                        initial_value < crossing_value
                                        if operator == "lt"
                                        else initial_value <= crossing_value
                                    )
                                )
                            )
                            if initially_true:
                                if not event.trigger_initial_value:
                                    threshold = "0"
                                    trigger_state_values = {identifier: initial_value}
                                else:
                                    normal_converted += 1
                                    continue
                            else:
                                crossing_time = _quadratic_crossing_time(
                                    initial_value,
                                    crossing_value,
                                    quadratic,
                                    linear,
                                    constant,
                                )
                                derivative = (
                                    quadratic * crossing_value * crossing_value
                                    + linear * crossing_value
                                    + constant
                                )
                                if (
                                    crossing_time is None
                                    and quadratic == 0
                                    and linear == 0
                                    and constant == 0
                                ):
                                    # An exactly stationary proven trajectory
                                    # that starts outside the trigger cannot
                                    # produce a rising edge at any later time.
                                    normal_converted += 1
                                    continue
                                rising = (
                                    operator in {"gt", "geq"} and derivative > 0
                                ) or (operator in {"lt", "leq"} and derivative < 0)
                                if rising and crossing_time is not None:
                                    threshold = _format_number(crossing_time)
                                    trigger_state_values = {identifier: crossing_value}
                                    if event.use_values_from_trigger_time:
                                        trigger_snapshot = context.resolve_quadratic_state_values_for_event(
                                            identifier, crossing_value, event
                                        )
                                        if trigger_snapshot is not None:
                                            trigger_state_values.update(
                                                trigger_snapshot
                                            )
        if threshold is None:
            window = _parse_gated_time_window(
                event_trigger,
                lambda expression: fold_static_event_gate(expression, event),
            )
            if window is not None:
                lower_expressions, upper_expressions, gate_is_true = window
                if not gate_is_true:
                    normal_converted += 1
                    continue
                lower_values = [fold(expression) for expression in lower_expressions]
                upper_values = [fold(expression) for expression in upper_expressions]
                if all(value is not None for value in lower_values) and all(
                    value is not None for value in upper_values
                ):
                    trigger_time = max(float(value) for value in lower_values)
                    window_end = (
                        min(float(value) for value in upper_values)
                        if upper_values
                        else None
                    )
                    if window_end is not None and trigger_time >= window_end:
                        untranslated.append(
                            (
                                event,
                                "time-window bounds do not form a nonempty interval",
                            )
                        )
                        continue
                    if trigger_time <= 0:
                        untranslated.append(
                            (
                                event,
                                "time windows beginning at or before t=0 are not lowered",
                            )
                        )
                        continue
                    threshold = _format_number(trigger_time)
        if threshold is None:
            scaled_threshold = _parse_scaled_time_threshold(event_trigger)
            if scaled_threshold is not None:
                threshold, scale_identifier = scaled_threshold
                scale = (
                    context.resolve_param(scale_identifier)
                    if context.is_compile_time_constant(scale_identifier)
                    else None
                )
                if scale is None or not math.isfinite(scale) or scale <= 0:
                    untranslated.append(
                        (
                            event,
                            f'time scale "{scale_identifier}" is not a positive constant',
                        )
                    )
                    continue
        if threshold is None:
            constant_trigger = fold(event_trigger, event_context=event)
            if constant_trigger is not None and constant_trigger in {0, 1}:
                # A time-invariant trigger fires only when SBML's declared
                # pre-simulation trigger value is false and the actual value
                # at t=0 is true. A permanently false trigger never fires.
                if constant_trigger == 0 or event.trigger_initial_value:
                    continue
                threshold = "0"
            else:
                # SBML initializes trigger truth from triggerInitialValue, then
                # evaluates the actual initial model state. If those differ,
                # the trigger has an exact rising edge at t=0, regardless of
                # whether a referenced parameter/species changes afterwards.
                initial_trigger = fold_initial(event_trigger)
                zero_delay = (
                    not event.delay or fold(event.delay, 0, event_context=event) == 0
                )
                if (
                    initial_trigger == 1
                    and not event.trigger_initial_value
                    and zero_delay
                ):
                    threshold = "0"
                else:
                    unspellable_id = _unspellable_state_id(
                        event_trigger,
                        lambda expression: fold(expression, event_context=event),
                    )
                    if unspellable_id is None:
                        reason = (
                            "trigger is not a simple time threshold "
                            "(state-dependent triggers cannot be scheduled)"
                        )
                    else:
                        reason = (
                            f'trigger references id "{unspellable_id}", which '
                            "contains a character outside the SBML SId class and "
                            "cannot be matched; rename the id to a legal SBML SId"
                        )
                    untranslated.append((event, reason))
                    continue
        trigger_time = fold(threshold, event_context=event)
        if trigger_time is None:
            untranslated.append(
                (
                    event,
                    f'trigger time "{threshold}" does not reduce to a constant',
                )
            )
            continue
        if trigger_time <= 0.0 and event.trigger_initial_value:
            initial_truth = fold_initial(event_trigger)
            if initial_truth == 1:
                # SBML initializes a trigger's value from
                # ``triggerInitialValue`` and fires the event only when that
                # value *transitions* from false to true (SBML Level 3
                # Version 2 Core, Sec. 4.12.2 "Trigger" and Sec. 4.12.7
                # "Detailed semantics of events").  A trigger that is already
                # true at t=0 never rises, so the event does not fire at all.
                normal_converted += 1
                continue
        if gated_time_bounds is not None:
            lower_bound, upper_bound = gated_time_bounds
            if trigger_time < lower_bound - 1e-12 or trigger_time > upper_bound + 1e-12:
                untranslated.append(
                    (
                        event,
                        "state threshold crosses outside its fixed time gate",
                    )
                )
                continue
            window_end = (
                min(window_end, upper_bound) if window_end is not None else upper_bound
            )
        execution_time = trigger_time
        if _is_strict_time_trigger(event.trigger):
            # ``time > T`` is false at T; schedule the action at the first
            # representable instant after T so the left limit at T stays the
            # pre-event state, matching continuous-time readers.
            execution_time = trigger_time + max(1e-9, abs(trigger_time) * 1e-9)
        delay = 0.0
        if event.delay:
            delay = fold_at_state(event.delay, trigger_time, event_context=event)
            if delay is None:
                untranslated.append(
                    (
                        event,
                        f'delay "{event.delay}" is not constant',
                    )
                )
                continue
            execution_time += delay
        if (
            window_end is not None
            and not event.trigger_persistent
            and execution_time >= window_end
        ):
            if affine_interval is not None or window_end is not None:
                normal_converted += 1
                continue
            untranslated.append(
                (event, "nonpersistent delayed event may be canceled at the window end")
            )
            continue

        sets: List[Tuple[str, str, float]] = []
        event_values: List[Tuple[str, float]] = []
        assigned_species_ids: set[str] = set()
        failure: Optional[str] = None
        for assignment in event.assignments:
            variable, expression = _event_assignment(assignment)
            evaluation_time = (
                trigger_time if event.use_values_from_trigger_time else execution_time
            )
            assignment_state_values = trigger_state_values
            if not event.use_values_from_trigger_time and trigger_state_trajectory:
                identifier, trajectory_kind, initial_value, rate = (
                    trigger_state_trajectory
                )
                try:
                    if trajectory_kind == "affine":
                        state_value = initial_value + rate * evaluation_time
                    elif trajectory_kind == "square_linear":
                        radicand = (
                            initial_value * initial_value + rate * evaluation_time
                        )
                        state_value = math.sqrt(radicand) if radicand >= 0 else math.inf
                    else:
                        state_value = initial_value * math.exp(rate * evaluation_time)
                except OverflowError:
                    state_value = math.inf
                if not math.isfinite(state_value):
                    failure = "event state at execution time is not finite"
                    break
                assignment_state_values = {identifier: state_value}
            value = fold_at_state(
                expression,
                evaluation_time,
                state_values=assignment_state_values,
                event_context=event,
            )
            if value is None and execution_time == 0:
                value = fold_initial(expression)
            if value is None:
                failure = (
                    f'assignment "{variable} := {expression}" is not constant '
                    "(depends on species/time or a function)"
                )
                break
            event_values.append((standardize_name(variable), value))
            if affine_interval is not None and standardize_name(
                variable
            ) == standardize_name(affine_interval[0]):
                (
                    _identifier,
                    trajectory_kind,
                    initial,
                    slope,
                    _entry,
                    lower,
                    upper,
                    _exit,
                    lower_operator,
                    upper_operator,
                    _entry_state,
                ) = affine_interval

                def in_interval(state: float) -> bool:
                    lower_ok = (
                        state > lower if lower_operator == "gt" else state >= lower
                    )
                    upper_ok = (
                        state < upper if upper_operator == "lt" else state <= upper
                    )
                    return lower_ok and upper_ok

                state_before = (
                    initial + slope * execution_time
                    if trajectory_kind == "affine"
                    else initial * math.exp(slope * execution_time)
                )
                no_reentry_within_run = False
                if trajectory_kind == "affine" and slope > 0 and value < lower:
                    next_entry = execution_time + (lower - value) / slope
                    no_reentry_within_run = next_entry > max(
                        context.base_t_end, execution_time
                    )
                elif trajectory_kind == "affine" and slope < 0 and value > upper:
                    next_entry = execution_time + (upper - value) / slope
                    no_reentry_within_run = next_entry > max(
                        context.base_t_end, execution_time
                    )
                if not (
                    (in_interval(state_before) and in_interval(value))
                    or (trajectory_kind == "affine" and slope > 0 and value >= upper)
                    or (trajectory_kind == "affine" and slope < 0 and value <= lower)
                    or no_reentry_within_run
                ):
                    failure = (
                        "delayed interval assignment can create another rising "
                        "trigger edge"
                    )
                    break
            pattern = context.resolve_species_pattern(variable)
            if pattern:
                # An SBML assignment to a species whose symbol denotes a
                # concentration (hasOnlySubstanceUnits="false") sets the
                # species' amount to the assigned concentration scaled by the
                # compartment volume in effect before the event's own
                # assignments (SBML Test Suite 01779).  BNGL keeps the
                # amount as the species' state, so the scale factor has to be
                # applied here.
                action = _assignment_action(
                    context, variable, event, execution_time, value, pattern
                )
                if action is None:
                    failure = (
                        f'compartment volume for concentration species "{variable}" '
                        "cannot be resolved statically"
                    )
                    break
                sets.append(action)
                assigned_species_ids.add(standardize_name(variable))
            elif context.is_compartment(variable):
                state_pattern = context.resolve_compartment_state_pattern(variable)
                if state_pattern:
                    # The compartment's size is carried by a rate-rule state
                    # species, so the event assigns that state.
                    sets.append(("amount", state_pattern, value))
                else:
                    sets.append(("volume", standardize_name(variable), value))
                    sets.extend(
                        context.resolve_compartment_volume_rescales(
                            variable,
                            event,
                            execution_time,
                            value,
                            assigned_species_ids,
                        )
                    )
            elif context.is_param(variable):
                sets.append(("param", standardize_name(variable), value))
                for compartment in context.resolve_event_volume_assignment_targets(
                    variable, event
                ):
                    sets.append(("volume", standardize_name(compartment), value))
                    sets.extend(
                        context.resolve_compartment_volume_rescales(
                            compartment,
                            event,
                            execution_time,
                            value,
                            assigned_species_ids,
                        )
                    )
            else:
                failure = (
                    f' assignment target "{variable}" is neither a known species '
                    "nor a parameter"
                ).lstrip()
                break
        if failure is not None:
            untranslated.append((event, failure))
            continue

        if (
            event_changes_trigger_state
            and trigger_state_trajectory is not None
            and trigger_state_trajectory[1] == "exponential"
        ):
            if len(events) != 1 or event.delay:
                failure = (
                    "exponential self-reset requires one undelayed event to prove "
                    "that the trigger cannot re-enter"
                )
            elif trigger_threshold_value is None:
                failure = "exponential self-reset has no proven trigger threshold"
            else:
                identifier, _kind, _initial, exponent = trigger_state_trajectory
                assigned_state = next(
                    (
                        value
                        for symbol, value in event_values
                        if standardize_name(symbol) == standardize_name(identifier)
                    ),
                    None,
                )
                if assigned_state is None:
                    failure = "exponential self-reset does not assign its trigger state"
                else:
                    threshold_value = trigger_threshold_value
                    reset_trigger_true = (
                        assigned_state > threshold_value
                        if operator == "gt"
                        else (
                            assigned_state >= threshold_value
                            if operator == "geq"
                            else (
                                assigned_state < threshold_value
                                if operator == "lt"
                                else assigned_state <= threshold_value
                            )
                        )
                    )
                    if not reset_trigger_true and exponent != 0:
                        rising = (
                            operator in {"gt", "geq"} and threshold_value * exponent > 0
                        ) or (
                            operator in {"lt", "leq"} and threshold_value * exponent < 0
                        )
                        ratio = (
                            threshold_value / assigned_state if assigned_state else -1
                        )
                        if rising and ratio > 0:
                            reentry_time = execution_time + math.log(ratio) / exponent
                            if (
                                math.isfinite(reentry_time)
                                and reentry_time <= context.base_t_end + 1e-12
                            ):
                                failure = (
                                    "exponential self-reset can make the state trigger "
                                    "re-enter within the simulation horizon"
                                )
            if failure is not None:
                untranslated.append((event, failure))
                continue

        priority = 0.0
        dynamic_priority = False
        if getattr(event, "priority", None):
            folded_priority = fold(
                event.priority or "", execution_time, event_context=event
            )
            if folded_priority is None and simultaneous_priority_group_eligible(
                event, trigger_time, trigger_time + delay, delay
            ):
                state_priority = fold_at_state(
                    event.priority or "",
                    execution_time,
                    state_values={"time": execution_time},
                    event_context=event,
                    priority_evaluation=True,
                )
                if state_priority is not None:
                    folded_priority = state_priority
                    dynamic_priority = True
            if folded_priority is None:
                untranslated.append(
                    (
                        event,
                        f'priority "{event.priority}" is not compile-time constant',
                    )
                )
                continue
            priority = folded_priority
        scheduled.append(
            (execution_time, sets, priority, event, dynamic_priority, event_values)
        )
        scheduled_values.extend(
            (execution_time, symbol, value) for symbol, value in event_values
        )
        normal_converted += 1

    if not scheduled:
        return EventTranslationResult(
            None,
            periodic_converted + normal_converted,
            untranslated,
            horizon_limited,
        )

    scheduled.sort(key=lambda item: item[0])
    normalized_scheduled = [
        item if len(item) == 6 else (item[0], item[1], item[2], None, False, [])
        for item in scheduled
    ]
    scheduled_times = tuple(float(item[0]) for item in normalized_scheduled)
    ordered_scheduled: List[
        Tuple[
            float,
            List[Tuple[str, str, float]],
            float,
            Optional[SBMLEvent],
            bool,
            List[Tuple[str, float]],
        ]
    ] = []
    index = 0
    while index < len(normalized_scheduled):
        end = index + 1
        while (
            end < len(normalized_scheduled)
            and abs(normalized_scheduled[end][0] - normalized_scheduled[index][0])
            < 1e-12
        ):
            end += 1
        group = normalized_scheduled[index:end]
        conflicts = _equal_priority_conflicts(
            (item[2], item[1])
            for item in group
            if item[3] is not None
            and str(getattr(item[3], "priority", "") or "").strip()
        )
        if not conflicts:
            # Equal-priority simultaneous events also conflict when one event's
            # assignment modifies a symbol read by another equal-priority
            # non-persistent event's trigger (SBML L3V2 Core Sec. 4.12.2/4.12.3):
            # whichever fires first can cancel the other, so a deterministic
            # action schedule cannot preserve the required random order.
            by_tier: dict[float, List[SBMLEvent]] = {}
            for item in group:
                ev = item[3]
                if ev is not None and str(getattr(ev, "priority", "") or "").strip():
                    by_tier.setdefault(item[2], []).append(ev)
            for tier_events in by_tier.values():
                if len(tier_events) < 2:
                    continue
                if not any(ev.trigger_persistent is False for ev in tier_events):
                    continue
                tier_targets = [
                    {standardize_name(_event_assignment(a)[0]) for a in ev.assignments}
                    for ev in tier_events
                ]
                tier_reads = [
                    {
                        standardize_name(tok)
                        for tok in re.findall(
                            r"[A-Za-z_][A-Za-z0-9_]*", ev.trigger or ""
                        )
                    }
                    for ev in tier_events
                ]
                for i, left_targets in enumerate(tier_targets):
                    if not left_targets:
                        continue
                    for j, right_event in enumerate(tier_events):
                        if i == j or right_event.trigger_persistent is not False:
                            continue
                        if left_targets & tier_reads[j]:
                            conflicts.append(
                                (right_event.id or "event", "non-persistent trigger")
                            )
                            break
                    if conflicts:
                        break
                if conflicts:
                    break
        if conflicts:
            # Two events that are executed simultaneously and declare the
            # same priority are executed in a random order, so their
            # assignments must not disagree about a shared target: the
            # outcome would depend on an order the specification leaves to
            # chance.  A deterministic action sequence cannot express that,
            # so the group is refused instead of being serialized in an
            # arbitrary order.  An event without a priority is not part of
            # this rule: the specification leaves the order of such events
            # undefined, and any order is a valid implementation.
            normal_converted -= sum(item[3] is not None for item in group)
            for item in group:
                if item[3] is not None:
                    untranslated.append((item[3], _EQUAL_PRIORITY_CONFLICT_REFUSAL))
            index = end
            continue
        if not any(item[4] for item in group):
            priority_order = sorted(group, key=lambda item: -item[2])
            group_events = [item[3] for item in group]
            group_is_complete = (
                len(group) == len(events)
                and all(event is not None for event in group_events)
                and {id(event) for event in group_events if event is not None}
                == {id(event) for event in events}
            )
            if (
                static_initial_gates_are_safe
                and group_is_complete
                and any(
                    event is not None and event.trigger_persistent is False
                    for event in group_events
                )
            ):
                # SBML cancels a pending nonpersistent event as soon as an
                # earlier same-time assignment makes its trigger false.
                event_state: dict[str, float] = {"time": group[0][0]}
                for event in group_events:
                    assert event is not None
                    for symbol in re.findall(
                        r"[A-Za-z_][A-Za-z0-9_]*", event.trigger or ""
                    ):
                        if standardize_name(symbol) == "time":
                            continue
                        initial_value = context.resolve_initial_value(symbol)
                        if initial_value is None or not math.isfinite(initial_value):
                            continue
                        event_state[symbol] = float(initial_value)
                        event_state[standardize_name(symbol)] = float(initial_value)

                remaining = list(priority_order)
                ordered_group = []
                while remaining:
                    selected = remaining.pop(0)
                    selected_event = selected[3]
                    if selected_event is not None and (
                        selected_event.trigger_persistent is False
                    ):
                        trigger_value = fold(
                            selected_event.trigger,
                            selected[0],
                            dynamic_values=event_state,
                            event_context=selected_event,
                        )
                        if trigger_value is None or not math.isfinite(trigger_value):
                            group_is_complete = False
                            break
                        if trigger_value == 0:
                            continue

                    ordered_group.append(selected)
                    for symbol, value in selected[5]:
                        event_state[symbol] = value
                        event_state[standardize_name(symbol)] = value

                    pending = []
                    for item in remaining:
                        event = item[3]
                        if event is not None and event.trigger_persistent is False:
                            trigger_value = fold(
                                event.trigger,
                                item[0],
                                dynamic_values=event_state,
                                event_context=event,
                            )
                            if trigger_value is None or not math.isfinite(
                                trigger_value
                            ):
                                group_is_complete = False
                                break
                            if trigger_value == 0:
                                continue
                        pending.append(item)
                    if not group_is_complete:
                        break
                    remaining = pending

                if group_is_complete:
                    ordered_scheduled.extend(ordered_group)
                else:
                    normal_converted -= sum(item[3] is not None for item in group)
                    for item in group:
                        if item[3] is not None:
                            untranslated.append(
                                (
                                    item[3],
                                    "simultaneous nonpersistent event cancellation "
                                    "could not be resolved",
                                )
                            )
            else:
                ordered_scheduled.extend(priority_order)
            index = end
            continue

        group_events = [item[3] for item in group]
        group_is_complete = (
            len(group) == len(events)
            and all(event is not None for event in group_events)
            and {id(event) for event in group_events if event is not None}
            == {id(event) for event in events}
        )
        if group_is_complete:
            execution_time = group[0][0]
            for event in group_events:
                assert event is not None
                threshold = parse_time_threshold(event.trigger)
                if threshold is not None:
                    trigger_time = fold(threshold, event_context=event)
                    delay = (
                        fold_at_state(
                            event.delay,
                            trigger_time,
                            event_context=event,
                        )
                        if event.delay and trigger_time is not None
                        else 0.0
                    )
                else:
                    # A state trigger has no fixed threshold: the event's
                    # execution instant and its delay give the instant the
                    # trigger crossed.
                    delay = (
                        fold_at_state(
                            event.delay,
                            execution_time,
                            event_context=event,
                        )
                        if event.delay
                        else 0.0
                    )
                    trigger_time = (
                        execution_time - delay
                        if delay is not None and math.isfinite(delay)
                        else None
                    )
                if (
                    trigger_time is None
                    or delay is None
                    or not math.isfinite(trigger_time)
                    or not math.isfinite(delay)
                    or not simultaneous_priority_group_eligible(
                        event, trigger_time, trigger_time + delay, delay
                    )
                ):
                    group_is_complete = False
                    break
        ordered_group: List[
            Tuple[
                float,
                List[Tuple[str, str, float]],
                float,
                Optional[SBMLEvent],
                bool,
                List[Tuple[str, float]],
            ]
        ] = []
        if group_is_complete:
            remaining = list(group)
            event_state: dict[str, float] = {"time": group[0][0]}
            while remaining:
                if len(remaining) == 1:
                    ordered_group.extend(remaining)
                    break
                priorities: List[float] = []
                for item in remaining:
                    event = item[3]
                    assert event is not None
                    priority = (
                        fold_at_state(
                            event.priority,
                            item[0],
                            state_values=event_state,
                            event_context=event,
                            priority_evaluation=True,
                        )
                        if event.priority
                        else 0.0
                    )
                    if priority is None or not math.isfinite(priority):
                        group_is_complete = False
                        break
                    priorities.append(priority)
                if not group_is_complete:
                    break
                selected_index = max(
                    range(len(remaining)), key=lambda candidate: priorities[candidate]
                )
                selected = remaining.pop(selected_index)
                ordered_group.append(selected)
                for symbol, value in selected[5]:
                    event_state[symbol] = value
                    event_state[standardize_name(symbol)] = value
        if group_is_complete:
            ordered_scheduled.extend(ordered_group)
        else:
            normal_converted -= sum(item[3] is not None for item in group)
            periodic_converted -= sum(item[3] is None for item in group)
            for item in group:
                if item[3] is not None:
                    untranslated.append(
                        (
                            item[3],
                            "simultaneous dynamic-priority event group could not be "
                            "ordered soundly",
                        )
                    )
        index = end

    merged: List[Tuple[float, List[Tuple[str, str, float]]]] = []
    for time, sets, _priority, _event, _dynamic_priority, _values in ordered_scheduled:
        if (
            _event is not None
            and _is_strict_time_trigger(_event.trigger)
            and time == 0.0
        ):
            # ``time > 0`` is false at the start of the simulation.  Keep the
            # assignment out of the initial state so the first output row is
            # still the pre-event value; schedule it one instant later.
            time = 1e-9
        if merged and abs(merged[-1][0] - time) < 1e-12:
            merged[-1][1].extend(sets)
        else:
            merged.append((time, list(sets)))

    if not merged:
        return EventTranslationResult(
            None,
            periodic_converted + normal_converted,
            untranslated,
            horizon_limited,
            scheduled_times,
        )

    last_fire = merged[-1][0]
    t_final = (
        context.base_t_end
        if periodic_changes or context.base_t_end > last_fire
        else last_fire * 1.5 + 1
    )
    method = context.method or "ode"
    boundaries = [0.0]
    boundaries.extend(time for time, _sets in merged if time > 0)
    boundaries.append(t_final)
    boundaries = [
        value
        for index, value in enumerate(boundaries)
        if index == 0 or value > boundaries[index - 1]
    ]

    def steps_for(start: float, end: float) -> int:
        scale = (end - start) / (t_final - boundaries[0])
        # JavaScript Math.round rounds nonnegative half ties upward; Python round ties to even.
        return max(1, math.floor(context.base_steps * scale + 0.5))

    deterministic_method = method.lower() in {"ode", "cvode"}
    if deterministic_method:
        requested_duration = float(context.base_t_end)
        output_grid = [
            requested_duration * index / max(1, context.base_steps)
            for index in range(max(1, context.base_steps) + 1)
        ]
        if t_final > requested_duration:
            output_grid.append(t_final)

    def sample_grid_for(
        start: float, end: float, *, include_start: bool
    ) -> List[float]:
        samples = [value for value in output_grid if value > start and value < end]
        if include_start:
            samples.insert(0, start)
        samples.append(end)
        return samples

    def sample_times_for(start: float, end: float, *, include_start: bool) -> str:
        samples = sample_grid_for(start, end, include_start=include_start)
        return "[" + ",".join(_format_number(value) for value in samples) + "]"

    def render_simulation(
        start: float,
        end: float,
        *,
        continue_action: bool,
        sample_argument: str,
    ) -> str:
        continuation = "continue=>1, " if continue_action else ""
        return (
            f'simulate({{{continuation}method=>"{method}", '
            f"t_start=>{_format_number(start)}, t_end=>{_format_number(end)}, "
            f"{sample_argument}{seed_argument}}})"
        )

    def phase_simulations(
        start: float,
        end: float,
        *,
        include_start: bool,
        continue_action: bool,
    ) -> List[str]:
        if deterministic_method:
            samples = sample_grid_for(start, end, include_start=include_start)
            if len(samples) < 3:
                # `sample_times` requires at least three values. Preserve the
                # requested output grid by lowering each adjacent pair to a
                # one-step simulation; continued actions suppress repeated
                # initial timestamps, so no synthetic sample times are added.
                points = samples if include_start else [start, *samples]
                return [
                    render_simulation(
                        left,
                        right,
                        continue_action=continue_action or index > 0,
                        sample_argument="n_steps=>1",
                    )
                    for index, (left, right) in enumerate(zip(points, points[1:]))
                ]
            sample_argument = f"sample_times=>{sample_times_for(start, end, include_start=include_start)}"
        else:
            sample_argument = f"n_steps=>{steps_for(start, end)}"

        return [
            render_simulation(
                start,
                end,
                continue_action=continue_action,
                sample_argument=sample_argument,
            )
        ]

    lines = [
        f"# {len(merged)} time-triggered SBML event(s) translated to scheduled actions.",
        "generate_network({overwrite=>1})",
    ]
    for time, sets in merged:
        if time <= 0:
            lines.extend(_render_sets(sets))

    phase_start = 0.0
    first = True
    # The requested seed belongs to every generated phase.  A stochastic
    # schedule that dropped it would not be the run the caller asked for.
    seed_argument = (
        f", seed=>{context.seed}"
        if context.seed is not None and method.lower() == "ssa"
        else ""
    )
    for end in boundaries[1:]:
        lines.extend(
            phase_simulations(
                phase_start,
                end,
                include_start=first,
                continue_action=not first,
            )
        )
        first = False
        for time, sets in merged:
            if time > 0 and abs(time - end) < 1e-12:
                lines.extend(_render_sets(sets))
                # The phase simulation records its endpoint before the
                # scheduled assignments execute. Emit the post-event state at
                # the same simulation time so discontinuities follow SBML's
                # right-continuous event output semantics.
                if deterministic_method:
                    lines.append(
                        f'simulate({{continue=>1, method=>"{method}", '
                        f"t_start=>{_format_number(time)}, "
                        f"t_end=>{_format_number(time)}, n_steps=>1}})"
                    )
        phase_start = end

    if abs(phase_start - t_final) > 1e-12:
        lines.extend(
            phase_simulations(
                phase_start,
                t_final,
                include_start=False,
                continue_action=True,
            )
        )

    return EventTranslationResult(
        "\n".join(lines),
        periodic_converted + normal_converted,
        untranslated,
        horizon_limited,
        scheduled_times,
    )


foldNumeric = fold_numeric
parseTimeThreshold = parse_time_threshold
synthesizeEventActions = synthesize_event_actions
synthesizeNativeEventBlock = synthesize_native_event_block


__all__ = [
    "EventActionsResult",
    "EventSet",
    "EventTranslationContext",
    "EventTranslationResult",
    "NativeStateTarget",
    "foldNumeric",
    "fold_numeric",
    "parseTimeThreshold",
    "parse_time_threshold",
    "synthesizeEventActions",
    "synthesize_event_actions",
    "synthesizeNativeEventBlock",
    "synthesize_native_event_block",
]

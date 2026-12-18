"""SBML event lowering and scheduled action synthesis backed by C++.

SBML Level 3 Version 2 Core references implemented in the C++ event backend:
- Sec. 4.12.2 "Trigger" (event trigger expressions and initialValue/persistent semantics)
"""

from __future__ import annotations

import re
from dataclasses import dataclass, field
from typing import Callable, List, Mapping, Optional, Sequence, Tuple

from .types import SBMLEvent, SBMLRule, _event_from_dict, _native_cpp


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

    def _cpp_obj(self):
        return _native_cpp()._FirstOrderCycleTrajectory(
            total=self.total,
            rates=self.rates,
            equilibrium=self.equilibrium,
            mu=self.mu,
            discriminant=self.discriminant,
            u=self.u,
            w=self.w,
            v=self.v,
            z=self.z,
            a11=self.a11,
            a12=self.a12,
            a21=self.a21,
            a22=self.a22,
        )

    @property
    def discriminant_tolerance(self) -> float:
        return float(self._cpp_obj().discriminant_tolerance)

    def state_at(self, elapsed: float) -> Optional[Tuple[float, float, float]]:
        return self._cpp_obj().state_at(float(elapsed))

    def first_derivative(self, elapsed: float) -> Optional[float]:
        return self._cpp_obj().first_derivative(float(elapsed))

    def extrema_times(self, horizon: float) -> Optional[List[float]]:
        return self._cpp_obj().extrema_times(float(horizon))


@dataclass
class EventTranslationContext:
    """Callbacks and simulation defaults needed for event translation."""

    resolve_species_pattern: Callable[[str], Optional[str]]
    resolve_param: Callable[[str], Optional[float]]
    is_param: Callable[[str], bool]
    method: str = "ode"
    scheduled_events_present: bool = False
    scheduled_execution_times: Tuple[float, ...] = ()
    seed: Optional[str] = None
    base_t_end: float = 10
    base_steps: int = 100
    horizon_specified: bool = True
    is_compile_time_constant: Callable[[str], bool] = lambda _identifier: True
    unapplied_algebraic_rule: bool = False
    resolve_constant: Callable[[str], Optional[float]] = lambda _identifier: None
    expand_functions: Callable[[str], str] = lambda expression: expression
    is_compartment: Callable[[str], bool] = lambda _identifier: False
    resolve_static_compartment_volume: Callable[[str], Optional[float]] = (
        lambda _identifier: None
    )
    resolve_initial_value: Callable[[str], Optional[float]] = lambda _identifier: None
    resolve_rate_rule_expression_for_event: Callable[
        [str, SBMLEvent], Optional[str]
    ] = lambda _identifier, _event: None
    resolve_affine_rate: Callable[[str], Optional[Tuple[float, float]]] = (
        lambda _identifier: None
    )
    resolve_affine_rate_for_event: Callable[
        [str, SBMLEvent], Optional[Tuple[float, float]]
    ] = _no_event_affine_rate
    resolve_affine_priority_rate: Callable[
        [str, SBMLEvent], Optional[Tuple[float, float]]
    ] = _no_event_affine_rate
    resolve_exponential_rate: Callable[[str], Optional[Tuple[float, float]]] = (
        lambda _identifier: None
    )
    resolve_exponential_rate_for_event: Callable[
        [str, SBMLEvent], Optional[Tuple[float, float]]
    ] = _no_event_exponential_rate
    resolve_square_linear_rate_for_event: Callable[
        [str, SBMLEvent], Optional[Tuple[float, float]]
    ] = _no_event_square_linear_rate
    resolve_species_volume_change_for_event: Callable[
        [str, SBMLEvent], Optional[Tuple[float, float]]
    ] = _no_event_species_volume_change
    resolve_event_volume_assignment_targets: Callable[
        [str, SBMLEvent], Sequence[str]
    ] = _no_event_volume_assignment_targets
    resolve_compartment_state_pattern: Callable[[str], Optional[str]] = (
        _no_compartment_state_pattern
    )
    resolve_species_concentration_volume: Callable[
        [str, SBMLEvent, float], Optional[float]
    ] = _no_species_concentration_volume
    resolve_quadratic_rate_for_event: Callable[
        [str, SBMLEvent], Optional[Tuple[float, float, float, float]]
    ] = _no_event_quadratic_rate
    resolve_quadratic_state_values_for_event: Callable[
        [str, float, SBMLEvent], Optional[Mapping[str, float]]
    ] = _no_event_quadratic_state_values
    resolve_quadratic_rate_from_state: Callable[
        [str, SBMLEvent, Mapping[str, float]],
        Optional[Tuple[float, float, float, float]],
    ] = _no_event_quadratic_rate_from_state
    resolve_quadratic_state_values_from_state: Callable[
        [str, float, SBMLEvent, Mapping[str, float]], Optional[Mapping[str, float]]
    ] = _no_event_quadratic_state_values_from_state
    resolve_reaction_rate_for_event: Callable[[str, SBMLEvent], Optional[float]] = (
        _no_event_reaction_rate
    )
    resolve_priority_reaction_rate_for_event: Callable[
        [str, SBMLEvent, Optional[Mapping[str, float]]], Optional[float]
    ] = _no_priority_event_reaction_rate
    resolve_priority_assignment_value: Callable[
        [str, float, SBMLEvent, Mapping[str, float]], Optional[float]
    ] = _no_priority_assignment_value
    resolve_assignment_rule_value_for_event: Callable[
        [str, float, SBMLEvent, Mapping[str, float]], Optional[float]
    ] = _no_priority_assignment_value
    resolve_priority_initial_parameter_value: Callable[[str], Optional[float]] = (
        lambda _identifier: None
    )
    resolve_rate_reset: Callable[[str], Optional[Tuple[float, float]]] = (
        lambda _identifier: None
    )
    resolve_rate_rule_state_pattern: Callable[[str], Optional[str]] = (
        lambda _identifier: None
    )
    static_event_state: bool = False
    resolve_first_order_cycle_event_system: Callable[
        [], Optional[Tuple[Tuple[str, str, str], Tuple[float, float, float]]]
    ] = _no_first_order_cycle_event_system
    resolve_first_order_transfer_event_system: Callable[
        [], Optional[Tuple[str, str, float]]
    ] = _no_first_order_transfer_event_system
    resolve_first_order_chain_event_system: Callable[
        [], Optional[Tuple[str, str, str, float, float]]
    ] = _no_first_order_chain_event_system
    resolve_native_state: Callable[[str], Optional["NativeStateTarget"]] = (
        lambda _identifier: None
    )
    resolve_native_parameter: Callable[[str], Optional[str]] = lambda _identifier: None
    resolve_native_assignment_function: Callable[[str], Optional[str]] = (
        lambda _identifier: None
    )
    resolve_explicit_rate_rule_expression: Callable[[str], Optional[str]] = (
        lambda _identifier: None
    )
    has_reactions: bool = False
    has_reaction_reading_rate_rule: bool = False
    resolve_compartment_volume_rescales: Callable[
        [str, SBMLEvent, float, float, set[str]], Sequence[Tuple[str, str, float]]
    ] = lambda _compartment, _event, _time, _new_volume, _assigned: ()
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
    observable: str
    amount_factor: float
    compartment: str
    volume_observable: Optional[str] = None


@dataclass(frozen=True)
class NativeEventEntry:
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

_SBML_ID_TOKEN = re.compile(r"[A-Za-z_][A-Za-z0-9_-]*")
_SBML_SID_TOKEN = re.compile(r"[A-Za-z_][A-Za-z0-9_]*")
_TOKEN = re.compile(
    r"\s*("
    r"[A-Za-z_][A-Za-z0-9_-]*|"
    r"(?:\d+(?:\.\d*)?|\.\d+)(?:[eE][+-]?\d+)?|"
    r"[(),+\-*/^])"
)

_REVERSED_COMPARISON_OPERATOR: Mapping[str, str] = {
    "gt": "lt",
    "lt": "gt",
    "geq": "leq",
    "leq": "geq",
}


def fold_numeric(
    expression: str, resolve: Callable[[str], Optional[float]]
) -> Optional[float]:
    return _native_cpp().fold_numeric(str(expression), resolve)


def parse_time_threshold(trigger: str) -> Optional[str]:
    return _native_cpp().parse_time_threshold(str(trigger))


def complement_negated_comparison(trigger: str) -> str:
    return str(_native_cpp().complement_negated_comparison(str(trigger)))


def synthesize_event_actions(
    events: Sequence[SBMLEvent], context: EventTranslationContext
) -> EventTranslationResult:
    raw = _native_cpp().synthesize_event_actions(list(events), context)
    untranslated = [
        (_event_from_dict(ev), str(reason))
        for ev, reason in (raw.get("untranslated") or [])
    ]
    return EventTranslationResult(
        actions_block=raw.get("actions_block"),
        converted=int(raw.get("converted", 0)),
        untranslated=untranslated,
        horizon_limited=int(raw.get("horizon_limited", 0)),
        scheduled_times=tuple(float(t) for t in (raw.get("scheduled_times") or ())),
    )


def lower_native_events(
    events: Sequence[SBMLEvent], context: EventTranslationContext
) -> NativeEventLowering:
    raw = _native_cpp().lower_native_events(list(events), context)
    return NativeEventLowering(
        block=raw.get("block"),
        reason=raw.get("reason"),
    )


def synthesize_native_event_block(
    events: Sequence[SBMLEvent], context: EventTranslationContext
) -> Optional[str]:
    return lower_native_events(events, context).block


def expand_cosh_assignment_rule_events(
    events: Sequence[SBMLEvent],
    rules: Sequence[SBMLRule],
    resolve_constant: Callable[[str], Optional[float]],
    expand_functions: Callable[[str], str] = lambda expression: expression,
) -> List[SBMLEvent]:
    raw = _native_cpp().expand_cosh_assignment_rule_events(
        list(events), list(rules), resolve_constant, expand_functions
    )
    return [_event_from_dict(ev) for ev in raw]


def expand_static_parameter_event_system(
    events: Sequence[SBMLEvent],
    t_end: float,
    parameter_ids: Sequence[str],
    resolve_initial: Callable[[str], Optional[float]],
    affine_rate_parameters: Optional[Mapping[str, float]] = None,
    expand_functions: Callable[[str], str] = lambda expression: expression,
) -> Optional[List[SBMLEvent]]:
    raw = _native_cpp().expand_static_parameter_event_system(
        list(events),
        float(t_end),
        [str(p) for p in parameter_ids],
        resolve_initial,
        dict(affine_rate_parameters) if affine_rate_parameters is not None else None,
        expand_functions,
    )
    if raw is None:
        return None
    return [_event_from_dict(ev) for ev in raw]


def _first_order_cycle_trajectory(
    state: Sequence[float], rates: Sequence[float]
) -> Optional[_FirstOrderCycleTrajectory]:
    raw = _native_cpp()._first_order_cycle_trajectory(
        [float(v) for v in state], [float(v) for v in rates]
    )
    if raw is None:
        return None
    return _FirstOrderCycleTrajectory(
        total=raw.total,
        rates=tuple(raw.rates),
        equilibrium=tuple(raw.equilibrium),
        mu=raw.mu,
        discriminant=raw.discriminant,
        u=raw.u,
        w=raw.w,
        v=raw.v,
        z=raw.z,
        a11=raw.a11,
        a12=raw.a12,
        a21=raw.a21,
        a22=raw.a22,
    )


def _first_order_cycle_next_trigger_crossing(
    state: Sequence[float],
    rates: Sequence[float],
    threshold: float,
    operator: str,
    horizon: float,
) -> Optional[Tuple[float, bool]]:
    res = _native_cpp()._first_order_cycle_next_trigger_crossing(
        [float(v) for v in state],
        [float(v) for v in rates],
        float(threshold),
        str(operator),
        float(horizon),
    )
    return (float(res[0]), bool(res[1])) if res is not None else None


def _split_arguments(expression: str) -> Optional[List[str]]:
    return _native_cpp()._split_arguments(str(expression))


def _match_comparison_call(expression: str) -> Optional[Tuple[str, str]]:
    return _native_cpp()._match_comparison_call(str(expression))


def _parse_affine_state_threshold(trigger: str):
    return _native_cpp()._parse_affine_state_threshold(str(trigger))


def _parse_delayed_affine_state_interval(trigger: str):
    return _native_cpp()._parse_delayed_affine_state_interval(str(trigger))


def _parse_gated_affine_state_threshold(
    trigger: str, fold_static: Callable[[str], Optional[float]]
):
    return _native_cpp()._parse_gated_affine_state_threshold(str(trigger), fold_static)


def _parse_gated_time_window(
    trigger: str, fold_static: Callable[[str], Optional[float]]
):
    return _native_cpp()._parse_gated_time_window(str(trigger), fold_static)


def _parse_periodic_reset_trigger(trigger: str):
    return _native_cpp()._parse_periodic_reset_trigger(str(trigger))


def _parse_rate_of_state_threshold(trigger: str):
    return _native_cpp()._parse_rate_of_state_threshold(str(trigger))


def _parse_scaled_state_threshold(
    trigger: str,
    resolve_scale: Optional[Callable[[str], Optional[float]]] = None,
):
    return _native_cpp()._parse_scaled_state_threshold(str(trigger), resolve_scale)


def _parse_scaled_time_threshold(trigger: str):
    return _native_cpp()._parse_scaled_time_threshold(str(trigger))


def _parse_state_difference_threshold(trigger: str):
    return _native_cpp()._parse_state_difference_threshold(str(trigger))


def _parse_time_window(trigger: str):
    return _native_cpp()._parse_time_window(str(trigger))


def _pure_time_trigger_truth_on_tail(
    expanded: str,
    is_time: Callable[[str], bool],
    resolve_constant: Callable[[str], Optional[float]],
    time_lower: float,
) -> Optional[bool]:
    return _native_cpp()._pure_time_trigger_truth_on_tail(
        str(expanded), is_time, resolve_constant, float(time_lower)
    )


def _quadratic_crossing_time(
    initial: float,
    target: float,
    quadratic: float,
    linear: float,
    constant: float,
) -> Optional[float]:
    return _native_cpp()._quadratic_crossing_time(
        float(initial), float(target), float(quadratic), float(linear), float(constant)
    )


def _quadratic_state_at_time(
    initial: float,
    quadratic: float,
    linear: float,
    constant: float,
    time: float,
) -> Optional[float]:
    return _native_cpp()._quadratic_state_at_time(
        float(initial), float(quadratic), float(linear), float(constant), float(time)
    )


def _native_trigger_expression(
    event: SBMLEvent,
    context: EventTranslationContext,
    instantaneous: bool = True,
) -> Optional[str]:
    return _native_cpp()._native_trigger_expression(
        event, context, bool(instantaneous)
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

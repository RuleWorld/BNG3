"""Rule-based analysis helpers backed by C++."""

from __future__ import annotations

from dataclasses import dataclass
from typing import Dict, List, Set

from .structures import Action, Rule, Species, _rule_from_dict, _species_from_dict
from .types import _native_cpp


@dataclass
class ComponentGroup:
    name: str
    molecule: str
    states: List[str]
    patterns: List[Species]


@dataclass
class TransformationCenter:
    action: str
    site1: str
    site2: str
    molecules: List[str]


@dataclass
class TransformationContext:
    patterns: List[Species]
    modifiers: List[str]


@dataclass
class RuleGrouping:
    center: TransformationCenter
    context: TransformationContext
    rate: str
    rules: List[Rule]


@dataclass
class StateTransition:
    from_state: str
    to_state: str
    molecule: str
    component: str
    rate: str
    rule: Rule


@dataclass
class StateTransitionDiagram:
    states: Set[str]
    transitions: List[StateTransition]
    initial_state: str


def _match_original_rule(candidate: Rule, pool: List[Rule], used: Set[int]) -> Rule:
    sig = (candidate.label, str(candidate))
    for idx, orig in enumerate(pool):
        if idx not in used and (orig.label, str(orig)) == sig:
            used.add(idx)
            return orig
    for idx, orig in enumerate(pool):
        if (orig.label, str(orig)) == sig:
            return orig
    return candidate


def build_state_transition_diagram(
    rules: List[Rule], molecule_name: str, component_name: str
) -> StateTransitionDiagram:
    raw = _native_cpp().build_state_transition_diagram(
        list(rules), str(molecule_name), str(component_name)
    )
    used: Set[int] = set()
    transitions = [
        StateTransition(
            from_state=str(t.get("from_state", "")),
            to_state=str(t.get("to_state", "")),
            molecule=str(t.get("molecule", "")),
            component=str(t.get("component", "")),
            rate=str(t.get("rate", "")),
            rule=_match_original_rule(_rule_from_dict(t.get("rule")), rules, used),
        )
        for t in (raw.get("transitions") or [])
    ]
    return StateTransitionDiagram(
        states={str(s) for s in (raw.get("states") or ())},
        transitions=transitions,
        initial_state=str(raw.get("initial_state", "")),
    )


def extract_transformation_center(rule: Rule) -> TransformationCenter:
    raw = _native_cpp().extract_transformation_center(rule)
    return TransformationCenter(
        action=str(raw.get("action", "")),
        site1=str(raw.get("site1", "")),
        site2=str(raw.get("site2", "")),
        molecules=[str(m) for m in (raw.get("molecules") or [])],
    )


def _extract_transformation_context(rule: Rule) -> TransformationContext:
    raw = _native_cpp().extract_transformation_context(rule)
    return TransformationContext(
        patterns=[_species_from_dict(p) for p in (raw.get("patterns") or [])],
        modifiers=[str(m) for m in (raw.get("modifiers") or [])],
    )


def species_equal(first: Species, second: Species) -> bool:
    return bool(_native_cpp().species_equal(first, second))


def group_by_reaction_center(rules: List[Rule]) -> Dict[str, List[Rule]]:
    raw = _native_cpp().group_by_reaction_center(list(rules))
    used: Set[int] = set()
    return {
        str(k): [
            _match_original_rule(_rule_from_dict(r), rules, used) for r in grp
        ]
        for k, grp in raw.items()
    }


def find_redundant_rules(rules: List[Rule]) -> Dict[str, List[Rule]]:
    raw = _native_cpp().find_redundant_rules(list(rules))
    used: Set[int] = set()
    return {
        str(k): [
            _match_original_rule(_rule_from_dict(r), rules, used) for r in grp
        ]
        for k, grp in raw.items()
    }


def collapse_redundant_rules(rules: List[Rule]) -> List[Rule]:
    raw = _native_cpp().collapse_redundant_rules(list(rules))
    return [_rule_from_dict(r) for r in raw]


def extract_parameters(rules: List[Rule]) -> Set[str]:
    return {str(p) for p in _native_cpp().extract_parameters_from_rules(list(rules))}


def analyze_rate_law(rate: str, reactant_species: List[str]) -> Dict[str, object]:
    return dict(_native_cpp().analyze_rate_law(str(rate), [str(s) for s in reactant_species]))


buildStateTransitionDiagram = build_state_transition_diagram
groupByReactionCenter = group_by_reaction_center
groupRulesByCenter = group_by_reaction_center
findRedundantRules = find_redundant_rules
collapseRedundantRules = collapse_redundant_rules
extractParameters = extract_parameters
analyzeRateLaw = analyze_rate_law
extractTransformationCenter = extract_transformation_center
extractTransformationContext = _extract_transformation_context
speciesEqual = species_equal


__all__ = [
    "Action",
    "ComponentGroup",
    "RuleGrouping",
    "StateTransition",
    "StateTransitionDiagram",
    "TransformationCenter",
    "TransformationContext",
    "analyzeRateLaw",
    "analyze_rate_law",
    "buildStateTransitionDiagram",
    "build_state_transition_diagram",
    "collapseRedundantRules",
    "collapse_redundant_rules",
    "extractParameters",
    "extractTransformationCenter",
    "extractTransformationContext",
    "extract_parameters",
    "extract_transformation_center",
    "findRedundantRules",
    "find_redundant_rules",
    "groupByReactionCenter",
    "groupRulesByCenter",
    "group_by_reaction_center",
    "speciesEqual",
    "species_equal",
]

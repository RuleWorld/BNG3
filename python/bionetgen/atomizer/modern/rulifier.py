"""Rule-based analysis helpers from the Playground Atomizer.

The Rulifier operates on the modern structured ``Rule`` representation. It
keeps transformation centers, state transitions, redundant-rule groups, and
rate-law diagnostics explicit so callers can audit each generalization.
"""

from __future__ import annotations

import ast
import json
import re
from dataclasses import asdict, dataclass
from typing import Dict, List, Optional, Set, Tuple

from .structures import Action, Rule, Species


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


def _parse_action_site(
    site_id: str, patterns: List[Species]
) -> Optional[Tuple[str, str]]:
    for pattern in patterns:
        for molecule in pattern.molecules:
            for component in molecule.components:
                if component.idx == site_id:
                    return molecule.name, component.name
    return None


def _find_component_state(
    patterns: List[Species], molecule_name: str, component_name: str
) -> Optional[str]:
    for pattern in patterns:
        for molecule in pattern.molecules:
            if molecule.name != molecule_name:
                continue
            for component in molecule.components:
                if component.name == component_name:
                    return component.active_state or None
    return None


def build_state_transition_diagram(
    rules: List[Rule], molecule_name: str, component_name: str
) -> StateTransitionDiagram:
    """Build a state graph for one molecule component across reaction rules."""

    states: Set[str] = set()
    transitions: List[StateTransition] = []
    initial_state = "0"

    for rule in rules:
        for action in rule.actions:
            if action.action != "StateChange":
                continue
            site_info = _parse_action_site(action.site1, rule.reactants)
            if site_info != (molecule_name, component_name):
                continue

            reactant_state = _find_component_state(
                rule.reactants, molecule_name, component_name
            )
            product_state = _find_component_state(
                rule.products, molecule_name, component_name
            )
            if reactant_state and product_state and reactant_state != product_state:
                states.update((reactant_state, product_state))
                transitions.append(
                    StateTransition(
                        from_state=reactant_state,
                        to_state=product_state,
                        molecule=molecule_name,
                        component=component_name,
                        rate=rule.rates[0] if rule.rates else "1",
                        rule=rule,
                    )
                )

    if "0" in states:
        initial_state = "0"
    elif "U" in states:
        initial_state = "U"
    elif states:
        # State collection is a set. Choose a stable fallback so identical
        # SBML imports do not emit different component-state declarations.
        initial_state = sorted(states)[0]

    return StateTransitionDiagram(states, transitions, initial_state)


def extract_transformation_center(rule: Rule) -> TransformationCenter:
    """Extract the first action and all molecules touched by a rule."""

    action = rule.actions[0] if rule.actions else Action()
    molecules: List[str] = []
    for pattern in [*rule.reactants, *rule.products]:
        for molecule in pattern.molecules:
            if molecule.name not in molecules:
                molecules.append(molecule.name)
    return TransformationCenter(
        action=action.action,
        site1=action.site1,
        site2=action.site2,
        molecules=molecules,
    )


def _extract_transformation_context(rule: Rule) -> TransformationContext:
    patterns: List[Species] = []
    for reactant in rule.reactants:
        for product in rule.products:
            if str(reactant) == str(product):
                patterns.append(reactant)
    return TransformationContext(patterns=patterns, modifiers=[])


def species_equal(first: Species, second: Species) -> bool:
    """Compare species using the same rendered-pattern identity as the port."""

    return str(first) == str(second)


def group_by_reaction_center(rules: List[Rule]) -> Dict[str, List[Rule]]:
    """Group rules by action sites and participating molecule names."""

    groups: Dict[str, List[Rule]] = {}
    for rule in rules:
        center = extract_transformation_center(rule)
        key = json.dumps(asdict(center), separators=(",", ":"))
        groups.setdefault(key, []).append(rule)
    return groups


def _rule_state_changes(rule: Rule) -> Tuple[Tuple[str, str, str, str], ...]:
    """Return ordered (molecule, component, reactant_state, product_state) diffs."""

    changes: List[Tuple[str, str, str, str]] = []
    for r_pat, p_pat in zip(rule.reactants, rule.products):
        for r_mol, p_mol in zip(r_pat.molecules, p_pat.molecules):
            if r_mol.name != p_mol.name:
                continue
            p_by_name = {comp.name: comp for comp in p_mol.components}
            for r_comp in r_mol.components:
                p_comp = p_by_name.get(r_comp.name)
                if p_comp is None:
                    continue
                if r_comp.active_state != p_comp.active_state:
                    changes.append(
                        (
                            r_mol.name,
                            r_comp.name,
                            r_comp.active_state,
                            p_comp.active_state,
                        )
                    )
    return tuple(changes)


def _rule_bond_changes(
    rule: Rule,
) -> Tuple[Tuple[str, str, Tuple[str, ...], Tuple[str, ...]], ...]:
    """Return ordered (molecule, component, reactant_bonds, product_bonds) diffs."""

    changes: List[Tuple[str, str, Tuple[str, ...], Tuple[str, ...]]] = []
    for r_pat, p_pat in zip(rule.reactants, rule.products):
        for r_mol, p_mol in zip(r_pat.molecules, p_pat.molecules):
            if r_mol.name != p_mol.name:
                continue
            p_by_name = {comp.name: comp for comp in p_mol.components}
            for r_comp in r_mol.components:
                p_comp = p_by_name.get(r_comp.name)
                if p_comp is None:
                    continue
                r_bonds = tuple(str(b) for b in r_comp.bonds)
                p_bonds = tuple(str(b) for b in p_comp.bonds)
                if r_bonds != p_bonds:
                    changes.append((r_mol.name, r_comp.name, r_bonds, p_bonds))
    return tuple(changes)


def _rule_redundancy_signature(rule: Rule) -> str:
    """Signature capturing action list, transformation direction, rates, and context."""

    context = _extract_transformation_context(rule)
    payload = {
        "actions": [
            [action.action, action.site1, action.site2] for action in rule.actions
        ],
        "arity": [len(rule.reactants), len(rule.products)],
        "bidirectional": bool(rule.bidirectional),
        "rates": [str(rate).strip() for rate in rule.rates],
        "state_changes": [list(item) for item in _rule_state_changes(rule)],
        "bond_changes": [
            [m, c, list(rb), list(pb)] for m, c, rb, pb in _rule_bond_changes(rule)
        ],
        "context": sorted(str(pattern) for pattern in context.patterns),
    }
    return json.dumps(payload, separators=(",", ":"))


def find_redundant_rules(rules: List[Rule]) -> Dict[str, List[Rule]]:
    """Find rules sharing transformation center, direction, rates, and unchanged context."""

    redundant: Dict[str, List[Rule]] = {}
    for center_key, center_rules in group_by_reaction_center(rules).items():
        if len(center_rules) <= 1:
            continue
        context_signatures: Dict[str, List[Rule]] = {}
        for rule in center_rules:
            sig_key = _rule_redundancy_signature(rule)
            context_signatures.setdefault(sig_key, []).append(rule)
        for sig_key, sig_rules in context_signatures.items():
            if len(sig_rules) > 1:
                redundant[f"{center_key}_{sig_key}"] = sig_rules
    return redundant


def _generalize_species(
    patterns: List[Species],
    protected_sites: Optional[Set[Tuple[str, str]]] = None,
) -> Species:
    if not patterns:
        return Species()
    protected = protected_sites or set()
    base_pattern = patterns[0].copy()
    states: Dict[str, Dict[str, Set[str]]] = {}
    for pattern in patterns:
        for molecule in pattern.molecules:
            molecule_states = states.setdefault(molecule.name, {})
            for component in molecule.components:
                if component.active_state:
                    molecule_states.setdefault(component.name, set()).add(
                        component.active_state
                    )

    for molecule in base_pattern.molecules:
        molecule_states = states.get(molecule.name, {})
        for component in molecule.components:
            if (molecule.name, component.name) in protected:
                continue
            component_states = molecule_states.get(component.name, set())
            if len(component_states) > 1:
                component.active_state = ""
    return base_pattern


def _generalize_rule(rules: List[Rule]) -> Rule:
    if not rules:
        return Rule()
    base_rule = rules[0]
    protected_sites: Set[Tuple[str, str]] = set()
    for rule in rules:
        for mol_name, comp_name, _r_st, _p_st in _rule_state_changes(rule):
            protected_sites.add((mol_name, comp_name))
        for action in rule.actions:
            if action.action == "StateChange":
                site_info = _parse_action_site(action.site1, rule.reactants)
                if site_info is not None:
                    protected_sites.add(site_info)
    generalized = Rule(f"{base_rule.label}_generalized")
    for index in range(len(base_rule.reactants)):
        generalized.add_reactant(
            _generalize_species(
                [
                    rule.reactants[index]
                    for rule in rules
                    if index < len(rule.reactants)
                ],
                protected_sites=protected_sites,
            )
        )
    for index in range(len(base_rule.products)):
        generalized.add_product(
            _generalize_species(
                [rule.products[index] for rule in rules if index < len(rule.products)],
                protected_sites=protected_sites,
            )
        )
    for rate in base_rule.rates:
        generalized.add_rate(rate)
    generalized.bidirectional = base_rule.bidirectional
    generalized.actions = list(base_rule.actions)
    return generalized


def collapse_redundant_rules(rules: List[Rule]) -> List[Rule]:
    """Replace each redundant group with one generalized rule."""

    collapsed: List[Rule] = []
    processed: Set[Rule] = set()
    for group in find_redundant_rules(rules).values():
        collapsed.append(_generalize_rule(group))
        processed.update(group)
    collapsed.extend(rule for rule in rules if rule not in processed)
    return collapsed


_RESERVED_RATE_WORDS = {
    "if",
    "then",
    "else",
    "ln",
    "log",
    "exp",
    "sin",
    "cos",
    "tan",
    "sqrt",
    "abs",
    "min",
    "max",
}


def extract_parameters(rules: List[Rule]) -> Set[str]:
    """Extract identifier-like rate terms excluding common math functions."""

    parameters: Set[str] = set()
    for rule in rules:
        for rate in rule.rates:
            for parameter in re.findall(r"\b[a-zA-Z_][a-zA-Z0-9_]*\b", rate):
                if parameter.lower() not in _RESERVED_RATE_WORDS:
                    parameters.add(parameter)
    return parameters


def analyze_rate_law(rate: str, reactant_species: List[str]) -> Dict[str, object]:
    """Estimate reaction order and mass-action status from a rate expression."""

    source = str(rate or "").strip()
    order = 0
    for species in reactant_species:
        pattern = re.compile(rf"\b{re.escape(species)}\b")
        matches = pattern.findall(source)
        if matches:
            order += len(matches)

    reactant_set = set(reactant_species)

    def _collect_mult_factors(node: ast.AST) -> List[ast.AST]:
        if isinstance(node, ast.BinOp) and isinstance(node.op, ast.Mult):
            return _collect_mult_factors(node.left) + _collect_mult_factors(node.right)
        return [node]

    def _contains_reactant(node: ast.AST) -> bool:
        return any(
            isinstance(child, ast.Name) and child.id in reactant_set
            for child in ast.walk(node)
        )

    is_mass_action = False
    rate_constant: Optional[str] = None
    try:
        parsed = ast.parse(source, mode="eval").body
    except SyntaxError:
        parsed = None

    if parsed is not None:
        factors = _collect_mult_factors(parsed)
        remaining: List[ast.AST] = []
        for factor in factors:
            if isinstance(factor, ast.Name) and factor.id in reactant_set:
                continue
            remaining.append(factor)
        if not any(_contains_reactant(node) for node in remaining):
            if not remaining:
                is_mass_action = True
                rate_constant = "1"
            elif len(remaining) == 1:
                only = remaining[0]
                if isinstance(only, ast.Name):
                    is_mass_action = True
                    rate_constant = only.id
                elif (
                    isinstance(only, ast.Constant)
                    and isinstance(only.value, (int, float))
                    and not isinstance(only.value, bool)
                ):
                    seg = ast.get_source_segment(source, only)
                    is_mass_action = True
                    rate_constant = (
                        seg if seg is not None else str(only.value)
                    ).strip()
                elif (
                    isinstance(only, ast.UnaryOp)
                    and isinstance(only.op, (ast.UAdd, ast.USub))
                    and isinstance(only.operand, ast.Constant)
                    and isinstance(only.operand.value, (int, float))
                    and not isinstance(only.operand.value, bool)
                ):
                    seg = ast.get_source_segment(source, only)
                    is_mass_action = True
                    rate_constant = (
                        seg if seg is not None else str(only.operand.value)
                    ).strip()

    return {
        "order": order,
        "mass_action": is_mass_action,
        "rate_constant": rate_constant if is_mass_action else None,
    }


# Source-facing aliases ease migration of callers that still use the
# Playground's camelCase names.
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

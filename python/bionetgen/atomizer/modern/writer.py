"""BNGL writer and rate-lowering facade backed by C++.

SBML Level 3 Version 2 Core references implemented in the C++ writer backend:
- Sec. 3.4.6, "Use of csymbol elements in MathML expressions in SBML"
- Sec. 4.3.4, "Calling user-defined functions"
- Sec. 4.6.4 ("The initialAmount, initialConcentration, and substanceUnits attributes")
- Sec. 4.8.5 ("Semantics of initial assignments")
- Sec. 4.11.6 ("LocalParameter")
- Sec. 4.11.8, "Use of reaction identifiers in mathematical expressions"
"""

from __future__ import annotations

from collections import OrderedDict
from contextvars import ContextVar
from dataclasses import dataclass, field
from functools import lru_cache
import json
import re
from typing import (
    Any,
    Dict,
    Iterable,
    Iterator,
    List,
    Mapping,
    Optional,
    Sequence,
    Set,
    Tuple,
)
from urllib.parse import quote

from .helpers import logger
from .math_builtins import format_number as _number
from .structures import Molecule, Species
from .types import (
    SBMLModel,
    SBMLRule,
    SeedSpeciesEntry,
    SpeciesCompositionTable,
    _native_cpp,
    _sync_model_from_dict,
    standardize_name,
)

_SBML_ID_RUN = re.compile(r"[A-Za-z_][A-Za-z0-9_-]*")


@dataclass
class BNGLGenerationResult:
    """Named result returned by the Playground BNGL generation facade."""

    bngl: str
    observable_map: Mapping[str, str]
    warnings: List[str] = field(default_factory=list)

    @property
    def observableMap(self) -> Mapping[str, str]:
        return self.observable_map

    def __iter__(self) -> Iterator[object]:
        yield self.bngl
        yield self.observable_map

    def __len__(self) -> int:
        return 2

    def __getitem__(self, index: int) -> object:
        if index == 0:
            return self.bngl
        if index == 1:
            return self.observable_map
        raise IndexError(index)


@dataclass(frozen=True)
class ProcessedRate:
    """Result of the Playground writer's unified reaction-rate pipeline."""

    rate_string: str
    force_irreversible: bool = False
    is_split_rxn: bool = False
    is_total_rate: bool = False
    forward_is_total_rate: bool = False
    reverse_is_total_rate: bool = False

    @property
    def rateString(self) -> str:
        return self.rate_string

    @property
    def forceIrreversible(self) -> bool:
        return self.force_irreversible

    @property
    def isSplitRxn(self) -> bool:
        return self.is_split_rxn

    @property
    def isTotalRate(self) -> bool:
        return self.is_total_rate


@dataclass(frozen=True)
class ReversibleRateSplit:
    """Reference-shaped result for reversible SBML rate decomposition."""

    success: bool
    forward_rate: str
    reverse_rate: str

    @property
    def forwardRate(self) -> str:
        return self.forward_rate

    @property
    def reverseRate(self) -> str:
        return self.reverse_rate


@dataclass
class _ModelWriterCache:
    model: object
    protected_math_names: Optional[frozenset[str]] = None
    reserved_model_names: Optional[frozenset[str]] = None
    reserved_model_names_lower: Optional[frozenset[str]] = None
    reserved_model_amt_names: Optional[frozenset[str]] = None
    parameter_amt_names: Optional[frozenset[str]] = None
    species_map: Optional[Dict[str, str]] = None
    species_amt_names: Optional[frozenset[str]] = None
    compartment_ids: Optional[Tuple[str, ...]] = None
    compartment_amt_names: Optional[frozenset[str]] = None


_ACTIVE_MODEL_CACHE: ContextVar[Optional[_ModelWriterCache]] = ContextVar(
    "_ACTIVE_MODEL_CACHE", default=None
)


def _id_runs(expression: str) -> Set[str]:
    return {str(x) for x in _native_cpp().id_runs(str(expression))}


def _rewrite_zero_argument_calls(expression: str, names: Iterable[str]) -> str:
    return str(
        _native_cpp().rewrite_zero_argument_calls(
            str(expression), [str(n) for n in names]
        )
    )


@lru_cache(maxsize=128)
def _function_call_pattern(function: str):
    return re.compile(rf"\b{re.escape(function)}\s*\(")


def _amt_collision_names(
    reserved_amt_names: Optional[Iterable[str]],
    sbml_to_bngl_id: Optional[Iterable[str]],
    parameter_dict: Optional[Iterable[str]],
    compartments: Optional[Iterable[str]],
    assignment_rule_variables: Optional[Iterable[str]],
    rate_rule_variables: Optional[Iterable[str]],
) -> Set[str]:
    names: Set[str] = set()
    if reserved_amt_names:
        for item in reserved_amt_names:
            if str(item).endswith("_amt"):
                names.add(str(item))
    for group in (
        sbml_to_bngl_id,
        parameter_dict,
        compartments,
        assignment_rule_variables,
        rate_rule_variables,
    ):
        if group:
            for item in group:
                std = standardize_name(str(item))
                if std.endswith("_amt"):
                    names.add(std)
    return names


def _event_metadata_block(
    model: SBMLModel, species_to_pattern: Mapping[str, str]
) -> List[str]:
    if not model.events:
        return []
    species_ids = sorted(
        (str(identifier) for identifier in model.species), key=len, reverse=True
    )
    species_replacement_map = {
        identifier: f"{standardize_name(identifier)}_amt" for identifier in species_ids
    }
    species_pattern = (
        re.compile(r"\b(?:" + "|".join(re.escape(i) for i in species_ids) + r")\b")
        if species_ids
        else None
    )

    def bngl_expression(expression: object) -> str:
        value = str(expression or "")
        if not value or species_pattern is None:
            return value
        return species_pattern.sub(lambda m: species_replacement_map[m.group(0)], value)

    lines = ["# ==== SBML EVENT METADATA ===="]
    for index, event in enumerate(model.events):
        assignments = []
        for assignment in event.assignments:
            variable = getattr(assignment, "variable", None)
            expression = getattr(assignment, "math", None)
            if variable is None and isinstance(assignment, Mapping):
                variable = assignment.get("variable", "")
                expression = assignment.get("math", "")
            elif variable is None and isinstance(assignment, (tuple, list)):
                variable = assignment[0] if assignment else ""
                expression = assignment[1] if len(assignment) > 1 else ""
            variable = str(variable or "")
            assignments.append(
                {
                    "variable": variable,
                    "math": str(expression or ""),
                    "bnglVariable": standardize_name(variable),
                    "bnglTarget": species_to_pattern.get(variable),
                    "bnglMath": bngl_expression(expression),
                }
            )
        payload = {
            "id": event.id or f"event_{index}",
            "name": event.name or event.id or f"event_{index}",
            "trigger": event.trigger,
            "bnglTrigger": bngl_expression(event.trigger),
            "delay": event.delay,
            "bnglDelay": bngl_expression(event.delay),
            "priority": event.priority,
            "bnglPriority": bngl_expression(event.priority),
            "useValuesFromTriggerTime": event.use_values_from_trigger_time,
            "triggerInitialValue": event.trigger_initial_value,
            "triggerPersistent": event.trigger_persistent,
            "assignments": assignments,
        }
        encoded = quote(json.dumps(payload, separators=(",", ":")), safe="")
        lines.append(f"# @sbml-event {encoded}")
    lines.append("# ==============================")
    return lines


def _compartment_factor_shape(expression: str, compartment_id: str) -> str:
    if not compartment_id:
        return "none"
    name = standardize_name(str(compartment_id))
    identifiers = {str(compartment_id), name, f"__compartment_{name}__"}
    multiplicative = 0
    divisive = 0
    for identifier in identifiers:
        escaped = re.escape(identifier)
        multiplicative += len(re.findall(rf"\*\s*{escaped}\b", expression)) + len(
            re.findall(rf"^\s*{escaped}\b\s*\*", expression)
        )
        divisive += len(re.findall(rf"/\s*{escaped}\b", expression))
    if multiplicative == divisive:
        return "none"
    return "multiplicative" if multiplicative > divisive else "divisive"


def _lowerable_species_assignment_rules(
    model: SBMLModel,
) -> "OrderedDict[str, SBMLRule]":
    candidates: "OrderedDict[str, SBMLRule]" = OrderedDict()
    duplicate_targets: Set[str] = set()
    event_targets = {
        str(getattr(assignment, "variable", "") or "")
        for event in model.events
        for assignment in event.assignments
        if getattr(assignment, "variable", None)
    }
    for rule in model.rules:
        variable = str(rule.variable or "")
        if (
            rule.type != "assignment"
            or not variable
            or variable not in model.species
            or not str(rule.math or "").strip()
            or getattr(rule, "math_from_empty_boolean", False)
        ):
            continue
        if variable in duplicate_targets:
            continue
        if variable in candidates:
            duplicate_targets.add(variable)
            candidates.pop(variable, None)
        elif variable not in event_targets:
            candidates[variable] = rule

    if not candidates:
        return candidates

    standardized_candidates = {
        variable: standardize_name(variable) for variable in candidates
    }
    dependencies: Dict[str, Set[str]] = {}
    for variable, rule in candidates.items():
        math_expr = rule.math
        dependencies[variable] = {
            dependency
            for dependency in candidates
            if dependency != variable
            and (
                dependency in math_expr
                or standardized_candidates[dependency] in math_expr
            )
            and (
                re.search(rf"\b{re.escape(dependency)}\b", math_expr)
                or re.search(
                    rf"\b{re.escape(standardized_candidates[dependency])}\b", math_expr
                )
            )
        }

    visiting: Set[str] = set()
    visited: Set[str] = set()
    cyclic: Set[str] = set()

    def visit(variable: str, path: Tuple[str, ...] = ()) -> None:
        if variable in visiting:
            if variable in path:
                cyclic.update(path[path.index(variable) :])
            else:
                cyclic.add(variable)
            return
        if variable in visited:
            return
        visiting.add(variable)
        for dependency in dependencies.get(variable, set()):
            visit(dependency, (*path, variable))
        visiting.remove(variable)
        visited.add(variable)

    for variable in list(candidates):
        visit(variable)
    for variable in cyclic:
        candidates.pop(variable, None)
    return candidates


def _substitute_seed_symbols(
    expression: str,
    symbols: Mapping[str, float],
    *,
    protected: Optional[Set[str]] = None,
) -> Optional[float]:
    result = convert_math_expression(expression, protected=protected)
    if symbols and result:
        formatted = {symbol: _number(value) for symbol, value in symbols.items()}
        for _ in range(8):
            present = [symbol for symbol in formatted if symbol in result]
            if not present:
                break
            present.sort(key=len, reverse=True)
            pattern = re.compile(
                r"\b("
                + "|".join(re.escape(symbol) for symbol in present)
                + r")(?:\s*\(\s*\)|\b(?!\s*\())"
            )
            result, count = pattern.subn(lambda m: formatted[m.group(1)], result)
            if not count:
                break
    return _safe_numeric_expression(result, {})


def bngl_reaction(
    reactants: Sequence[Tuple[str, float, str]],
    products: Sequence[Tuple[str, float, str]],
    rate: str,
    tags: Mapping[str, str],
    translator: Optional[Mapping[str, Species]] = None,
    is_compartments: bool = False,
    reversible: bool = True,
    comment: str = "",
    reaction_name: Optional[str] = None,
) -> str:
    for species_id, sto, _comp in (*reactants, *products):
        if sto > 0 and abs(sto - round(sto)) > 1e-12:
            logger.warning(
                "BNW002",
                f"Non-integer stoichiometry ({sto}) for {species_id}; emitted single term",
            )
    return str(
        _native_cpp().bngl_reaction(
            [(str(s), float(sto), str(c)) for s, sto, c in reactants],
            [(str(s), float(sto), str(c)) for s, sto, c in products],
            str(rate),
            dict(tags),
            dict(translator) if translator is not None else None,
            bool(is_compartments),
            bool(reversible),
            str(comment),
            reaction_name,
        )
    )


def convert_math_expression(
    expression: str, protected: Optional[Iterable[str]] = None
) -> str:
    return str(
        _native_cpp().convert_math_expression(
            str(expression), list(protected) if protected is not None else None
        )
    )


def extend_function(
    function_string: str,
    parameter_dict: Mapping[str, Any],
    function_definitions: Mapping[str, Any],
) -> str:
    for fn_id in function_definitions:
        fn_obj = function_definitions[fn_id]
        fn_name = getattr(fn_obj, "name", None) or (
            fn_obj.get("name") if isinstance(fn_obj, Mapping) else None
        )
        for candidate in (str(fn_id), str(fn_name or "")):
            if candidate and candidate in function_string:
                _function_call_pattern(candidate)
    return str(
        _native_cpp().extend_function(
            str(function_string), dict(parameter_dict), dict(function_definitions)
        )
    )


def inline_sbml_functions(
    expression: str, function_definitions: Mapping[str, Any]
) -> str:
    return str(
        _native_cpp().inline_sbml_functions(str(expression), dict(function_definitions))
    )


def _reserved_model_names(model: SBMLModel) -> Set[str]:
    return {str(x) for x in _native_cpp()._reserved_model_names(model)}


def _synthetic_amount_observable_name(
    identifier: str, reserved_names: Iterable[str]
) -> str:
    return str(
        _native_cpp()._synthetic_amount_observable_name(
            str(identifier), set(reserved_names)
        )
    )


def curate_parameters(parameters: Mapping[str, Any]) -> Dict[str, str]:
    return {
        str(k): str(v)
        for k, v in _native_cpp().curate_parameters(dict(parameters)).items()
    }


def bngl_function(
    rule: str,
    function_title: str = "",
    reactants: Iterable[str] = (),
    compartments: Iterable[str] = (),
    parameter_dict: Optional[Mapping[str, Any]] = None,
    reaction_dict: Optional[Mapping[str, str]] = None,
    assignment_rule_variables: Optional[Iterable[str]] = None,
    observable_ids: Optional[Iterable[str]] = None,
    species_to_has_only_substance_units: Optional[Mapping[str, bool]] = None,
    observable_converted_rules: Optional[Iterable[str]] = None,
    species_with_conc_functions: Optional[Iterable[str]] = None,
    sbml_to_bngl_id: Optional[Mapping[str, str]] = None,
    rate_rule_variables: Optional[Iterable[str]] = None,
    reserved_amt_names: Optional[Iterable[str]] = None,
    protected: Optional[Iterable[str]] = None,
) -> str:
    return str(
        _native_cpp().bngl_function(
            str(rule),
            str(function_title),
            list(reactants),
            list(compartments),
            dict(parameter_dict) if parameter_dict is not None else None,
            dict(reaction_dict) if reaction_dict is not None else None,
            (
                list(assignment_rule_variables)
                if assignment_rule_variables is not None
                else None
            ),
            list(observable_ids) if observable_ids is not None else None,
            (
                dict(species_to_has_only_substance_units)
                if species_to_has_only_substance_units is not None
                else None
            ),
            (
                list(observable_converted_rules)
                if observable_converted_rules is not None
                else None
            ),
            (
                list(species_with_conc_functions)
                if species_with_conc_functions is not None
                else None
            ),
            dict(sbml_to_bngl_id) if sbml_to_bngl_id is not None else None,
            list(rate_rule_variables) if rate_rule_variables is not None else None,
            list(reserved_amt_names) if reserved_amt_names is not None else None,
            list(protected) if protected is not None else None,
        )
    )


def split_reversible_rate(rate_expression: str) -> ReversibleRateSplit:
    raw = _native_cpp().split_reversible_rate(str(rate_expression))
    return ReversibleRateSplit(
        success=bool(raw.get("success", False)),
        forward_rate=str(raw.get("forward_rate", rate_expression)),
        reverse_rate=str(raw.get("reverse_rate", "0")),
    )


def check_mass_action(
    rate_expression: str,
    divisor_expression: str,
    volume_expression: str,
    parameter_dict: Mapping[str, Any],
    compartments: Mapping[str, Any],
    species_to_compartment: Mapping[str, str],
    assignment_rule_variables: Optional[Iterable[str]] = None,
    reaction_order: Optional[int] = None,
) -> Optional[float]:
    return _native_cpp().check_mass_action(
        str(rate_expression),
        str(divisor_expression),
        str(volume_expression),
        dict(parameter_dict),
        dict(compartments),
        dict(species_to_compartment),
        (
            list(assignment_rule_variables)
            if assignment_rule_variables is not None
            else None
        ),
        reaction_order,
    )


def process_reaction_rate(
    reaction: Any,
    reaction_id: str,
    model: SBMLModel,
    observable_converted_rules: Optional[Iterable[str]] = None,
    reactant_structures: Optional[Mapping[str, Species]] = None,
    conversion_factor: Optional[str] = None,
    replace_loc_params: bool = True,
    synthetic_rate_rule_variables: Optional[Iterable[str]] = None,
    feature_count_overrides: Optional[Mapping[Tuple[str, str], int]] = None,
) -> ProcessedRate:
    raw = _native_cpp().process_reaction_rate(
        reaction,
        str(reaction_id),
        model,
        (
            list(observable_converted_rules)
            if observable_converted_rules is not None
            else None
        ),
        dict(reactant_structures) if reactant_structures is not None else None,
        conversion_factor,
        bool(replace_loc_params),
        (
            list(synthetic_rate_rule_variables)
            if synthetic_rate_rule_variables is not None
            else None
        ),
        dict(feature_count_overrides) if feature_count_overrides is not None else None,
    )
    return ProcessedRate(
        rate_string=str(raw.get("rate_string", "")),
        force_irreversible=bool(raw.get("force_irreversible", False)),
        is_split_rxn=bool(raw.get("is_split_rxn", False)),
        is_total_rate=bool(raw.get("is_total_rate", False)),
        forward_is_total_rate=bool(raw.get("forward_is_total_rate", False)),
        reverse_is_total_rate=bool(raw.get("reverse_is_total_rate", False)),
    )


def write_parameters(
    model: SBMLModel,
    assignment_variables: Optional[Iterable[str]] = None,
    include_local_parameters: bool = False,
) -> List[str]:
    return [
        str(line)
        for line in _native_cpp().write_parameters(
            model,
            list(assignment_variables) if assignment_variables is not None else None,
            bool(include_local_parameters),
        )
    ]


def write_compartments(model: SBMLModel) -> List[str]:
    return [str(line) for line in _native_cpp().write_compartments(model)]


def write_molecule_types(molecule_types: Sequence[Molecule]) -> List[str]:
    return [
        str(line) for line in _native_cpp().write_molecule_types(list(molecule_types))
    ]


def write_seed_species(
    seed_species: Sequence[SeedSpeciesEntry],
    sct: SpeciesCompositionTable,
    model: SBMLModel,
    algebraic_targets: Optional[Iterable[str]] = None,
) -> Tuple[List[str], Dict[str, str], Dict[str, str]]:
    raw = _native_cpp().write_seed_species(
        list(seed_species),
        sct,
        model,
        list(algebraic_targets) if algebraic_targets is not None else None,
    )
    return (
        [str(line) for line in (raw.get("lines") or [])],
        OrderedDict(
            (str(k), str(v)) for k, v in (raw.get("sbml_to_pattern") or {}).items()
        ),
        OrderedDict(
            (str(k), str(v)) for k, v in (raw.get("pattern_to_id") or {}).items()
        ),
    )


def write_observables(
    model: SBMLModel,
    sct: SpeciesCompositionTable,
    species_to_pattern: Mapping[str, str],
) -> Tuple[List[str], Dict[str, str]]:
    raw = _native_cpp().write_observables(model, sct, dict(species_to_pattern))
    return (
        [str(line) for line in (raw.get("lines") or [])],
        OrderedDict(
            (str(k), str(v)) for k, v in (raw.get("observable_map") or {}).items()
        ),
    )


def write_functions(
    model: SBMLModel,
    synthetic_rate_rule_variables: Optional[Iterable[str]] = None,
    skip_assignment_rules: Optional[Iterable[str]] = None,
    keep_parameterized: bool = False,
    replace_loc_params: bool = True,
    algebraic_residuals: bool = False,
) -> List[str]:
    raw = _native_cpp().write_functions(
        model,
        (
            list(synthetic_rate_rule_variables)
            if synthetic_rate_rule_variables is not None
            else None
        ),
        list(skip_assignment_rules) if skip_assignment_rules is not None else None,
        bool(keep_parameterized),
        bool(replace_loc_params),
        bool(algebraic_residuals),
    )
    _sync_model_from_dict(model, raw["model"])
    return [str(line) for line in (raw.get("lines") or [])]


def write_reaction_rules(
    model: SBMLModel,
    sct: SpeciesCompositionTable,
    atomize: bool,
    observable_converted_rules: Optional[Iterable[str]] = None,
    time_rate_functions: Optional[List[str]] = None,
    replace_loc_params: bool = True,
    species_compartment_prefix: bool = False,
    synthetic_rate_rule_variables: Optional[Iterable[str]] = None,
    algebraic_targets: Optional[Iterable[str]] = None,
) -> List[str]:
    raw = _native_cpp().write_reaction_rules(
        model,
        sct,
        bool(atomize),
        (
            list(observable_converted_rules)
            if observable_converted_rules is not None
            else None
        ),
        bool(replace_loc_params),
        bool(species_compartment_prefix),
        (
            list(synthetic_rate_rule_variables)
            if synthetic_rate_rule_variables is not None
            else None
        ),
        list(algebraic_targets) if algebraic_targets is not None else None,
    )
    _sync_model_from_dict(model, raw["model"])
    if time_rate_functions is not None:
        time_rate_functions.extend(
            str(f) for f in (raw.get("time_rate_functions") or [])
        )
    return [str(line) for line in (raw.get("lines") or [])]


def _write_reaction_rules_mode(
    mode: str,
    model: SBMLModel,
    sct: SpeciesCompositionTable,
    observable_converted_rules: Optional[Iterable[str]] = None,
    time_rate_functions: Optional[List[str]] = None,
    replace_loc_params: bool = True,
    species_compartment_prefix: bool = False,
    synthetic_rate_rule_variables: Optional[Iterable[str]] = None,
    algebraic_targets: Optional[Iterable[str]] = None,
) -> str:
    raw = _native_cpp().write_reaction_rules_mode(
        mode,
        model,
        sct,
        (
            list(observable_converted_rules)
            if observable_converted_rules is not None
            else None
        ),
        bool(replace_loc_params),
        bool(species_compartment_prefix),
        (
            list(synthetic_rate_rule_variables)
            if synthetic_rate_rule_variables is not None
            else None
        ),
        list(algebraic_targets) if algebraic_targets is not None else None,
    )
    _sync_model_from_dict(model, raw["model"])
    if time_rate_functions is not None:
        time_rate_functions.extend(
            str(f) for f in (raw.get("time_rate_functions") or [])
        )
    return str(raw.get("text", ""))


def write_reaction_rules_flat(
    model: SBMLModel,
    sct: SpeciesCompositionTable,
    observable_converted_rules: Optional[Iterable[str]] = None,
    time_rate_functions: Optional[List[str]] = None,
    replace_loc_params: bool = True,
    species_compartment_prefix: bool = False,
    synthetic_rate_rule_variables: Optional[Iterable[str]] = None,
    algebraic_targets: Optional[Iterable[str]] = None,
) -> str:
    return _write_reaction_rules_mode(
        "flat",
        model,
        sct,
        observable_converted_rules,
        time_rate_functions,
        replace_loc_params,
        species_compartment_prefix,
        synthetic_rate_rule_variables,
        algebraic_targets,
    )


def write_reaction_rules_atomized(
    model: SBMLModel,
    sct: SpeciesCompositionTable,
    observable_converted_rules: Optional[Iterable[str]] = None,
    time_rate_functions: Optional[List[str]] = None,
    replace_loc_params: bool = True,
    species_compartment_prefix: bool = False,
    synthetic_rate_rule_variables: Optional[Iterable[str]] = None,
    algebraic_targets: Optional[Iterable[str]] = None,
) -> str:
    return _write_reaction_rules_mode(
        "atomized",
        model,
        sct,
        observable_converted_rules,
        time_rate_functions,
        replace_loc_params,
        species_compartment_prefix,
        synthetic_rate_rule_variables,
        algebraic_targets,
    )


def write_reaction_rules_flat_v2(
    model: SBMLModel,
    sct: SpeciesCompositionTable,
    observable_converted_rules: Optional[Iterable[str]] = None,
    time_rate_functions: Optional[List[str]] = None,
    replace_loc_params: bool = True,
    species_compartment_prefix: bool = False,
    synthetic_rate_rule_variables: Optional[Iterable[str]] = None,
    algebraic_targets: Optional[Iterable[str]] = None,
) -> str:
    return _write_reaction_rules_mode(
        "flat_v2",
        model,
        sct,
        observable_converted_rules,
        time_rate_functions,
        replace_loc_params,
        species_compartment_prefix,
        synthetic_rate_rule_variables,
        algebraic_targets,
    )


def generate_bngl(
    model: SBMLModel,
    sct: SpeciesCompositionTable,
    molecule_types: Sequence[Molecule],
    seed_species: Sequence[SeedSpeciesEntry],
    atomize: bool = False,
    actions: str = "",
    t_end: float = 10,
    n_steps: int = 100,
    replace_loc_params: bool = True,
    _promoted_event_parameters: Optional[Set[str]] = None,
    _allow_event_parameter_promotion: bool = True,
    native_dae_runtime: bool = False,
) -> BNGLGenerationResult:
    raw = _native_cpp().generate_bngl(
        model,
        sct,
        list(molecule_types),
        list(seed_species),
        bool(atomize),
        str(actions),
        t_end,
        n_steps,
        bool(replace_loc_params),
        bool(native_dae_runtime),
    )
    _sync_model_from_dict(model, raw["model"])
    bngl_text = str(raw.get("bngl", ""))
    for rxn_id, rxn in model.reactions.items():
        kl_math = (
            str(rxn.kinetic_law.get("math", ""))
            if isinstance(rxn.kinetic_law, Mapping)
            else str(getattr(rxn.kinetic_law, "math", "") or "")
        )
        if not kl_math.strip():
            logger.warning(
                "BNW011",
                f"Reaction {rxn_id} missing kinetic law; using fallback rate 0",
            )
        if len(rxn.reactants) == 1 and len(rxn.products) == 1:
            r_sp = model.species.get(rxn.reactants[0].species)
            p_sp = model.species.get(rxn.products[0].species)
            if (
                r_sp is not None
                and p_sp is not None
                and r_sp.compartment
                and p_sp.compartment
                and r_sp.compartment != p_sp.compartment
            ):
                logger.info(
                    "BNW004",
                    f"Transport reaction {rxn_id}: {p_sp.id} moves from {r_sp.compartment} to {p_sp.compartment}",
                )
    rate_state_count = len(
        re.findall(r"^\s*__rate_rule_[^:]+:", bngl_text, re.MULTILINE)
    )
    if rate_state_count > 0:
        logger.info(
            "BNW012",
            f"Synthesized {rate_state_count} rate-" "rule state species",
        )
    return BNGLGenerationResult(
        bngl=bngl_text,
        observable_map=OrderedDict(
            (str(k), str(v)) for k, v in (raw.get("observable_map") or {}).items()
        ),
        warnings=[str(w) for w in (raw.get("warnings") or [])],
    )


def native_algebraic_targets(model: SBMLModel) -> List[str]:
    return [str(t) for t in _native_cpp().native_algebraic_targets(model)]


def algebraic_residual_name(index: int) -> str:
    return str(_native_cpp().algebraic_residual_name(int(index)))


def _lower_bounded_event_state_delays(model: SBMLModel, t_end: float = 100.0) -> int:
    raw = _native_cpp()._lower_bounded_event_state_delays(model, float(t_end))
    _sync_model_from_dict(model, raw["model"])
    return int(raw.get("count", 0))


def _rewrite_assignment_rule_references(
    expression: str,
    assignment_rule_variables: Iterable[str],
    rate_rule_variables: Optional[Iterable[str]] = None,
    reserved_amt_names: Optional[Iterable[str]] = None,
) -> str:
    return str(
        _native_cpp()._rewrite_assignment_rule_references(
            str(expression),
            list(assignment_rule_variables),
            list(rate_rule_variables) if rate_rule_variables is not None else None,
            list(reserved_amt_names) if reserved_amt_names is not None else None,
        )
    )


def _rewrite_mass_action_symbols(
    expression: str,
    species_to_compartment: Mapping[str, str],
    compartments: Optional[Mapping[str, Any]] = None,
    assignment_rule_variables: Optional[Iterable[str]] = None,
    protected: Optional[Iterable[str]] = None,
) -> str:
    return str(
        _native_cpp()._rewrite_mass_action_symbols(
            str(expression),
            dict(species_to_compartment),
            dict(compartments) if compartments is not None else None,
            (
                list(assignment_rule_variables)
                if assignment_rule_variables is not None
                else None
            ),
            list(protected) if protected is not None else None,
        )
    )


def _requires_explicit_compartment_flux(reaction: Any, model: SBMLModel) -> bool:
    return bool(_native_cpp()._requires_explicit_compartment_flux(reaction, model))


def _bngl_reactant_symmetry_factorial(
    species_id: str,
    stoichiometry: float,
    product_counts: Optional[Mapping[str, int]] = None,
    reactant_structures: Optional[Mapping[str, Species]] = None,
    product_structures: Optional[Mapping[str, Species]] = None,
) -> int:
    return int(
        _native_cpp()._bngl_reactant_symmetry_factorial(
            str(species_id),
            int(stoichiometry),
            dict(product_counts) if product_counts is not None else None,
            dict(reactant_structures) if reactant_structures is not None else None,
            dict(product_structures) if product_structures is not None else None,
        )
    )


def _contains_static_zero_divisor(expression: str) -> bool:
    return bool(_native_cpp()._contains_static_zero_divisor(str(expression)))


def _protected_math_names(model: SBMLModel) -> Set[str]:
    return {str(x) for x in _native_cpp()._protected_math_names(model)}


def _safe_numeric_expression(
    expression: str, variables: Mapping[str, float]
) -> Optional[float]:
    return _native_cpp()._safe_numeric_expression(
        str(expression), {str(k): float(v) for k, v in variables.items()}
    )


bnglFunction = bngl_function
bnglReaction = bngl_reaction
checkMassAction = check_mass_action
curateParameters = curate_parameters
extendFunction = extend_function
generateBNGL = generate_bngl
inlineSBMLFunctions = inline_sbml_functions
processReactionRate = process_reaction_rate
splitReversibleRate = split_reversible_rate
writeParameters = write_parameters
writeCompartments = write_compartments
writeMoleculeTypes = write_molecule_types
writeSeedSpecies = write_seed_species
writeObservables = write_observables
writeFunctions = write_functions
writeReactionRules = write_reaction_rules
writeReactionRulesFlat = write_reaction_rules_flat
writeReactionRulesAtomized = write_reaction_rules_atomized
writeReactionRulesFlat_V2 = write_reaction_rules_flat_v2


__all__ = [
    "BNGLGenerationResult",
    "ProcessedRate",
    "bnglFunction",
    "bngl_function",
    "bnglReaction",
    "bngl_reaction",
    "convert_math_expression",
    "checkMassAction",
    "check_mass_action",
    "curateParameters",
    "curate_parameters",
    "extendFunction",
    "extend_function",
    "generateBNGL",
    "generate_bngl",
    "inlineSBMLFunctions",
    "inline_sbml_functions",
    "processReactionRate",
    "process_reaction_rate",
    "ReversibleRateSplit",
    "splitReversibleRate",
    "split_reversible_rate",
    "writeCompartments",
    "write_compartments",
    "writeFunctions",
    "write_functions",
    "writeMoleculeTypes",
    "write_molecule_types",
    "writeObservables",
    "write_observables",
    "writeParameters",
    "write_parameters",
    "writeReactionRules",
    "write_reaction_rules",
    "writeReactionRulesFlat",
    "write_reaction_rules_flat",
    "writeReactionRulesAtomized",
    "write_reaction_rules_atomized",
    "writeReactionRulesFlat_V2",
    "write_reaction_rules_flat_v2",
    "writeSeedSpecies",
    "write_seed_species",
]

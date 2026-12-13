"""BNGL writer for the Playground atomizer port."""

from __future__ import annotations

import ast
import copy
import dataclasses
import itertools
import json
import math
import os
import re
from collections import OrderedDict
from contextlib import contextmanager
from contextvars import ContextVar
from dataclasses import dataclass, field
from fractions import Fraction
from functools import lru_cache

from typing import (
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

from .core import _distrib_initial_assignment_closure
from .events import (
    EventTranslationResult,
    EventTranslationContext,
    NativeStateTarget,
    _event_assignment,
    fold_numeric,
    expand_cosh_assignment_rule_events,
    expand_sinusoidal_assignment_rule_events,
    expand_static_parameter_event_system,
    extract_periodic_trig_trigger,
    parse_disjunctive_trigger_ast,
    parse_time_threshold,
    synthesize_event_actions,
    lower_native_events,
    _native_fixed_trigger_instant,
)
from .rate_rule_constants import (
    ASSIGN_RULE_META_PREFIX,
    RATE_RULE_META_PREFIX,
    RATE_RULE_NEG_PREFIX,
    RATE_RULE_POS_PREFIX,
    SYNTH_RATE_RULE_SPECIES_PREFIX,
)
from .structures import Molecule, Species, read_from_string
from .helpers import logger
from .math_builtins import (
    MATH_BUILTINS,
    evaluate_math_builtin,
    format_number as _number,
)
from .metadata import metadata_payload
from .types import (
    BNGL_LEXER_KEYWORDS,
    SBMLEvent,
    SBMLModel,
    SBMLKineticLaw,
    SBMLParameter,
    SBMLReaction,
    SBMLRule,
    SCTEntry,
    SeedSpeciesEntry,
    SpeciesCompositionTable,
    coerce_import_warning,
    get_kinetic_math,
    is_ghost_empty_set,
    standardize_name as _raw_standardize_name,
)

standardize_name = lru_cache(maxsize=65536)(_raw_standardize_name)

_PROTECTED_BUILTIN_OPERANDS = frozenset({"time", "_pi", "_e", "true", "false"})
# SBML Level 3 Version 2 Core fixes the value of the built-in ``avogadro``
# csymbol at 6.02214179e+23 and requires every reader of this SBML version to
# use exactly that number.  BNGL's ``__Avogadro__`` is BNG's molecule-count
# factor and is 1, so the two quantities are not interchangeable.
_SBML_AVOGADRO = 6.02214179e23
_MULTI_SUM_TOKEN = re.compile(r"__SBML_MULTI_SUM__([A-Za-z_][A-Za-z0-9_]*)__")
_MULTI_SUMREF_TOKEN = re.compile(
    r"__SBML_MULTI_SUMREF__([A-Za-z_][A-Za-z0-9_]*)__([A-Za-z_][A-Za-z0-9_]*)__"
)
_MULTI_NUMERIC_TOKEN = re.compile(r"__SBML_MULTI_NUMERIC__([A-Za-z_][A-Za-z0-9_]*)__")
_MULTI_NUMREF_TOKEN = re.compile(
    r"__SBML_MULTI_NUMREF__([A-Za-z_][A-Za-z0-9_]*)__([A-Za-z_][A-Za-z0-9_]*)__"
)
_MULTI_SREF_TOKEN = re.compile(
    r"__SBML_MULTI_SREF__([A-Za-z_][A-Za-z0-9_]*)__([A-Za-z_][A-Za-z0-9_]*)__"
)

# ``standardize_name`` runs on a raw SBML id only at emission, so a species,
# reaction, rule-variable or function id such as ``A-B`` reaches the writer in
# its source spelling and is invisible to the ``[A-Za-z_][A-Za-z0-9_]*`` tokens
# a formula tokenizer produces.  The parser's MathML reader accepts ``-``
# inside a single ``<ci>`` and serializes a real difference with surrounding
# The parser's MathML reader serializes every *binary* operator with
# surrounding spaces (``A - B``), so a maximal id run is exactly the span a
# source id occupies -- and a fragment of one never is.
#
# The qualification "binary" is load-bearing, and this comment previously
# overstated it.  A *unary* minus is emitted unspaced (``parser.py:833``), so
# "an unspaced hyphen can only be an id character" is false as written; what
# holds is that a hyphen between two operands is always spaced.
# ``_is_id_hyphen`` relies on the narrower truth, using leading-position and
# exponent-predecessor guards rather than on spacing alone.
#
# This class is a scanner heuristic, not the reachable id alphabet.  The parser
# applies no character validation to a ``<ci>`` body, so ids such as ``A.B``,
# ``A*B`` and ``2A`` are legal input this class cannot span.  Those are recorded
# as governed ``identifier``/``dropped`` diagnostics at emission rather than
# rewritten; see ``_report_unspellable_identifiers``.
_SBML_ID_RUN = re.compile(r"[A-Za-z_][A-Za-z0-9_-]*")

_RE_MATH_ZERO_CALL = re.compile(r"(^|\s)0\(\)(?=\s|$)")
_RE_MATH_PI = re.compile(r"\bpi\b")
_RE_MATH_MIN = re.compile(r"\bmin\s*\(", flags=re.IGNORECASE)
_RE_MATH_MAX = re.compile(r"\bmax\s*\(", flags=re.IGNORECASE)
_RE_MATH_EXPONENTIALE = re.compile(r"\bexponentiale\b", flags=re.IGNORECASE)
_RE_MATH_TRUE = re.compile(r"\btrue\b", flags=re.IGNORECASE)
_RE_MATH_FALSE = re.compile(r"\bfalse\b", flags=re.IGNORECASE)
_RE_MATH_TIME = re.compile(r"\btime\b(?!\s*\()")
_RE_MATH_ZERO_CALL_NO_ARGS = re.compile(r"(?<![A-Za-z0-9_])0\s*\(\s*\)")
_RE_MATH_IF = re.compile(r"\bif\s*\(")
_RE_MATH_NOT = re.compile(r"(?<![=!<>])!(?!=)")


def _declared_id_spans(
    expression: str, names: Iterable[str]
) -> List[Tuple["re.Match[str]", str]]:
    """Pair each id run of ``expression`` that names a declared symbol.

    ``names`` holds the ids the caller declared.  A run matches when it spells
    one of them exactly, either raw or in its BNGL-safe form, because the body
    being scanned may already have been standardized elsewhere.  Matching whole
    runs -- rather than tokenizer tokens -- is what keeps a fragment of a
    hyphenated id from being read as a symbol of its own.
    """

    spans = list(_SBML_ID_RUN.finditer(expression))
    if not spans:
        return []
    declared = (
        names
        if isinstance(names, (set, frozenset, dict))
        else {str(name) for name in names if str(name)}
    )
    if not declared:
        return []
    by_standard: Optional[Dict[str, str]] = None
    matched: List[Tuple["re.Match[str]", str]] = []
    for span in spans:
        run = span.group(0)
        if run in declared:
            matched.append((span, run))
            continue
        if by_standard is None:
            by_standard = {
                standardize_name(str(name)): str(name) for name in declared if str(name)
            }
        source = by_standard.get(run)
        if source is not None:
            matched.append((span, source))
    return matched


def _id_runs(expression: str) -> Set[str]:
    """Return the maximal id runs of ``expression`` as whole-id spellings."""

    return {span.group(0) for span in _SBML_ID_RUN.finditer(expression)}


def _rewrite_declared_id_runs(
    expression: str,
    names: Iterable[str],
    replacement,
    *,
    skip_callees: bool = True,
) -> str:
    """Rewrite every whole-id run of ``expression`` that names a declared symbol.

    ``skip_callees`` leaves a run that is already applied to an argument list
    alone, so a declared function is not turned into a call of itself.
    """

    matched = _declared_id_spans(expression, names)
    if not matched:
        return expression
    pieces: List[str] = []
    position = 0
    for span, source in matched:
        if skip_callees and re.match(r"\s*\(", expression[span.end() :]):
            continue
        pieces.append(expression[position : span.start()])
        pieces.append(replacement(source))
        position = span.end()
    if not pieces:
        return expression
    pieces.append(expression[position:])
    return "".join(pieces)


def _standardize_declared_id_runs(expression: str, names: Iterable[str]) -> str:
    """Standardize every whole-id run of ``expression`` that names a declared symbol.

    The species maps are keyed by the raw species id as well as by its BNGL-safe
    form, so a raw ``A-B`` is a legitimate key -- but a tokenizer token can only
    ever see ``A`` and ``B``.  Standardizing the raw spellings first lets each
    emitter classify them exactly as it classifies the standardized spelling,
    which is what the source id means in the model.

    ``skip_callees`` is off because every caller wants the declared spelling even
    where the run is applied to an argument list: standardization is idempotent
    on an already-standard run, and each caller's own callee rules run after.
    """

    return _rewrite_declared_id_runs(
        expression, names, standardize_name, skip_callees=True
    )


# Function identifiers and formal arguments have a narrower reserved-word
# contract than general SBML/BNGL names.  Keep this aligned with the
# Playground writer: these names are legal SBML identifiers but collide with
# strict BNGL parser tokens when emitted in a functions block.
_BNGL_FUNCTION_IDENTIFIER_RESERVED = frozenset(
    {
        "function",
        "functions",
        "parameter",
        "param",
        "modifier",
        "mod",
        "substrate",
        "model",
        "begin",
        "end",
        "reaction",
        "reactions",
        "rule",
        "rules",
    }
)


def _sanitize_function_identifier(value: str) -> str:
    """Return the Playground-safe identifier used in a functions block."""

    standardized = standardize_name(value)
    if not standardized:
        return "unnamed"
    if standardized.lower() in _BNGL_FUNCTION_IDENTIFIER_RESERVED:
        return f"{standardized}_id"
    return standardized


# A reaction whose SBML source carries no kinetic law has no rate defined by
# the source model.  SBML Level 3 Version 2 Core Sec. 4.11.1 names three
# simulator behaviours for that situation -- refuse to simulate, use an
# effective rate of zero, or use NaN -- and states that the choice is not
# standardized.  Zero is the only reading that keeps the rest of the
# mathematical model intact, so it is the rate used for the emitted reaction
# while the import reports the reaction as not supported by the source model.
_MISSING_KINETIC_RATE_FALLBACK = (
    os.environ.get("BNGL_MISSING_KINETIC_RATE", "0").strip() or "0"
)
try:
    _MISSING_KINETIC_LOG_LIMIT = int(
        os.environ.get("BNGL_MISSING_KINETIC_LOG_LIMIT", "25")
    )
except ValueError:
    _MISSING_KINETIC_LOG_LIMIT = 25
_missing_kinetic_log_count = 0

try:
    _TRANSPORT_LOG_LIMIT = int(os.environ.get("BNGL_TRANSPORT_LOG_LIMIT", "40"))
except ValueError:
    _TRANSPORT_LOG_LIMIT = 40
_transport_log_count = 0

_ENABLE_MASS_ACTION_CHECK = (
    os.environ.get("BNGL_ENABLE_MASS_ACTION_CHECK", "1").strip() != "0"
)
try:
    _MASS_ACTION_SKIP_MIN_REACTIONS = int(
        os.environ.get("BNGL_SKIP_MASS_ACTION_MIN_REACTIONS", "500")
    )
except ValueError:
    _MASS_ACTION_SKIP_MIN_REACTIONS = 500
try:
    _MASS_ACTION_SKIP_EXPR_LEN = int(
        os.environ.get("BNGL_SKIP_MASS_ACTION_EXPR_LEN", "2000")
    )
except ValueError:
    _MASS_ACTION_SKIP_EXPR_LEN = 2000


@dataclass
class BNGLGenerationResult:
    """Named result returned by the Playground BNGL generation facade."""

    bngl: str
    observable_map: Mapping[str, str]
    warnings: List[str] = field(default_factory=list)

    @property
    def observableMap(self) -> Mapping[str, str]:
        """Expose the TypeScript spelling without copying the map."""

        return self.observable_map

    def __iter__(self) -> Iterator[object]:
        """Keep the historical Python ``bngl, observable_map = ...`` contract."""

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
    # A reversible SBML net law can lower to one complete flux in one
    # direction and one elementary law in the other.  BNGL's trailing
    # ``TotalRate`` modifier applies to the whole reversible rule, so retain
    # the directional classification for the writer's two-rule fallback.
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


def _log_missing_kinetic(message: str) -> None:
    global _missing_kinetic_log_count

    if (
        _MISSING_KINETIC_LOG_LIMIT < 0
        or _missing_kinetic_log_count < _MISSING_KINETIC_LOG_LIMIT
    ):
        logger.warning("BNW011", message)
    elif _missing_kinetic_log_count == _MISSING_KINETIC_LOG_LIMIT:
        logger.warning("BNW011", "Additional missing-kinetic-law logs suppressed.")
    _missing_kinetic_log_count += 1


def _log_transport_info(message: str) -> None:
    global _transport_log_count

    if _TRANSPORT_LOG_LIMIT < 0 or _transport_log_count < _TRANSPORT_LOG_LIMIT:
        logger.info("BNW004", message)
    elif _transport_log_count == _TRANSPORT_LOG_LIMIT:
        logger.info("BNW004", "Additional transport reaction logs suppressed.")
    _transport_log_count += 1


def _section(name: str, lines: Iterable[str]) -> str:
    content = list(lines)
    if not content:
        return ""
    return (
        "begin "
        + name
        + "\n"
        + "\n".join(f"  {line}" for line in content)
        + "\nend "
        + name
    )


def _print_reaction_species(
    chemical: Tuple[str, float, str],
    tag: str,
    translator: Mapping[str, Species],
) -> str:
    """Render one Playground ``bnglReaction`` species entry."""

    species, stoichiometry, _compartment = chemical
    if species not in translator:
        rendered = f"{species}{tag}"
    else:
        pattern = translator[species]
        pattern.add_compartment(tag)
        pattern.renumber_bonds()
        rendered = str(pattern)

    if float(stoichiometry).is_integer():
        return " + ".join(rendered for _ in range(int(stoichiometry)))

    logger.error("BNW002", f"Non-integer stoichiometry: {stoichiometry} * {species}")
    return rendered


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
    """Render one reaction using the Playground writer's public contract."""

    translator = translator or {}
    if not reactants or (len(reactants) == 1 and reactants[0][1] == 0):
        result = "0 "
    else:
        rendered = []
        for species, stoichiometry, compartment in reactants:
            tag = tags.get(compartment, "") if is_compartments else ""
            rendered.append(
                _print_reaction_species(
                    (species, stoichiometry, compartment), tag, translator
                )
            )
        result = " + ".join(rendered)

    result += " <-> " if reversible else " -> "

    if not products:
        result += "0 "
    else:
        rendered = []
        for species, stoichiometry, compartment in products:
            tag = tags.get(compartment, "") if is_compartments else ""
            rendered.append(
                _print_reaction_species(
                    (species, stoichiometry, compartment), tag, translator
                )
            )
        result += " + ".join(rendered)

    result += f" {rate}"
    if comment:
        result += f" {comment}"
    result = _RE_MATH_ZERO_CALL.sub(r"\1 0", result)
    if reaction_name:
        result = f"{reaction_name}: {result}"
    return result


def _molecule_pattern(molecule: Molecule) -> str:
    value = molecule.to_string(True).replace("-", "_")
    if "(" not in value:
        value = value + "()"
    return value


def _override_structure_compartment(
    structure: Species, compartment_override: str, default_compartment: str = ""
) -> None:
    """Apply a Multi compartmentReference override, replacing the species default compartment."""

    if not compartment_override:
        return
    target = standardize_name(compartment_override)
    default_std = standardize_name(default_compartment) if default_compartment else ""
    for molecule in structure.molecules:
        if not molecule.compartment or (
            not default_std or standardize_name(molecule.compartment) == default_std
        ):
            molecule.set_compartment(target)


def _pattern(species: Species, compartment: str = "") -> str:
    species.renumber_bonds()
    molecules = []
    for molecule in species.molecules:
        value = _molecule_pattern(molecule)
        if not value.startswith("M_"):
            value = re.sub(r"^([A-Za-z_][A-Za-z0-9_]*)", r"M_\1", value)
        if "@" not in value and compartment:
            value += "@" + standardize_name(compartment)
        molecules.append(value)
    return ".".join(sorted(molecules))


def _factorial(value: float) -> int:
    return math.factorial(int(value))


def _requested_simulation_seed(actions: Optional[str]) -> Optional[str]:
    """Return the seed expression from the requested simulation action.

    A generated event schedule replaces the requested action block, so the
    seed expression has to be carried into every generated ``simulate``
    phase. Preserve it as BNGL source: native action parsing evaluates
    parameter and arithmetic expressions, and converting them here would
    duplicate that semantics.
    """
    if not actions:
        return None
    match = re.search(r"\bseed\s*=>", actions)
    if match is None:
        return None

    start = match.end()
    while start < len(actions) and actions[start].isspace():
        start += 1
    closers: List[str] = []
    quote: Optional[str] = None
    escaped = False
    end = len(actions)
    for index, character in enumerate(actions[start:], start=start):
        if quote is not None:
            if escaped:
                escaped = False
            elif character == "\\":
                escaped = True
            elif character == quote:
                quote = None
            continue
        if character in {"'", '"'}:
            quote = character
        elif character in "([":
            closers.append(")" if character == "(" else "]")
        elif character in ")]":
            if not closers:
                end = index
                break
            if character == closers[-1]:
                closers.pop()
        elif character == "}":
            if not closers:
                end = index
                break
        elif character == "," and not closers:
            end = index
            break
    expression = actions[start:end].strip()
    return expression or None


def _evaluate_arithmetic(expression: str) -> Optional[float]:
    """Evaluate a restricted numeric expression used for constant seed folding."""

    normalized = _RE_MATH_IF.sub("if_(", expression)
    normalized = normalized.replace("&&", " and ").replace("||", " or ")
    normalized = normalized.replace("^", "**")
    try:
        tree = ast.parse(normalized, mode="eval")
    except (RecursionError, SyntaxError, ValueError):
        return None

    def evaluate(node: ast.AST) -> object:
        if isinstance(node, ast.Expression):
            return evaluate(node.body)
        if isinstance(node, ast.Constant) and isinstance(node.value, (int, float)):
            return float(node.value)
        if isinstance(node, ast.UnaryOp) and isinstance(node.op, (ast.UAdd, ast.USub)):
            value = evaluate(node.operand)
            return value if isinstance(node.op, ast.UAdd) else -value
        if isinstance(node, ast.BinOp) and isinstance(
            node.op, (ast.Add, ast.Sub, ast.Mult, ast.Div, ast.Pow)
        ):
            left = evaluate(node.left)
            right = evaluate(node.right)
            if isinstance(node.op, ast.Add):
                return left + right
            if isinstance(node.op, ast.Sub):
                return left - right
            if isinstance(node.op, ast.Mult):
                return left * right
            if isinstance(node.op, ast.Div):
                return left / right
            return left**right
        if isinstance(node, ast.BoolOp) and isinstance(node.op, (ast.And, ast.Or)):
            values = iter(node.values)
            result = evaluate(next(values))
            for value_node in values:
                if isinstance(node.op, ast.And) and not result:
                    return result
                if isinstance(node.op, ast.Or) and result:
                    return result
                result = evaluate(value_node)
            return result
        if isinstance(node, ast.Compare):
            left = evaluate(node.left)
            for operator, comparator in zip(node.ops, node.comparators):
                right = evaluate(comparator)
                if isinstance(operator, ast.Eq):
                    matched = left == right
                elif isinstance(operator, ast.NotEq):
                    matched = left != right
                elif isinstance(operator, ast.Lt):
                    matched = left < right
                elif isinstance(operator, ast.LtE):
                    matched = left <= right
                elif isinstance(operator, ast.Gt):
                    matched = left > right
                elif isinstance(operator, ast.GtE):
                    matched = left >= right
                else:
                    raise ValueError("unsupported comparison")
                if not matched:
                    return False
                left = right
            return True
        if isinstance(node, ast.Call) and isinstance(node.func, ast.Name):
            if node.func.id != "if_" or len(node.args) != 3 or node.keywords:
                raise ValueError("unsupported function")
            condition = evaluate(node.args[0])
            return evaluate(node.args[1] if condition else node.args[2])
        raise ValueError("unsupported expression")

    try:
        value = evaluate(tree)
        if isinstance(value, bool) or not isinstance(value, (int, float)):
            return None
        number = float(value)
        return number if math.isfinite(number) else None
    except (ArithmeticError, OverflowError, RecursionError, TypeError, ValueError):
        return None


def _numeric_value(value: object) -> Optional[float]:
    try:
        number = float(value)
    except (TypeError, ValueError):
        return None
    return number if math.isfinite(number) else None


def _relation_expression(args: Sequence[str], operator: str) -> str:
    """Lower a MathML relation, honouring its n-ary form.

    MathML allows a relation such as ``gt`` to take more than two operands.
    SBML defines such an n-ary relation as the conjunction of the successive
    pairs, so ``gt(2, 1, 2)`` is ``(2 > 1) && (1 > 2)`` and is false.  A
    C-style chained comparison would instead evaluate ``2 > 1 > 2`` as
    ``(2 > 1) > 2``, which is a different expression and gives the wrong
    result.  The official SBML Test Suite case ``semantic/01216`` checks
    exactly this distinction.
    """

    arguments = [str(argument) for argument in args]
    if not arguments:
        return "0"
    if len(arguments) == 1:
        return arguments[0]
    if len(arguments) == 2:
        return f"({arguments[0]} {operator} {arguments[1]})"
    pairs = [
        f"({arguments[index]} {operator} {arguments[index + 1]})"
        for index in range(len(arguments) - 1)
    ]
    return "(" + " && ".join(pairs) + ")"


_MATH_BUILTIN_SYMBOL_NAMES = frozenset({"pi", "exponentiale", "true", "false", "time"})
_MATH_CASE_INSENSITIVE_BUILTIN_NAMES = frozenset({"exponentiale", "true", "false"})


@dataclass
class _ModelWriterCache:
    """Read-only structural lookup cache scoped to one writer invocation.

    Only active inside ``_writer_model_cache(model)`` or ``generate_bngl``.
    Outside that scope helpers compute fresh so direct caller mutations to a
    model between calls are always observed.
    """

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
    event_parameter_targets: Optional[frozenset[str]] = None
    fn_lookup_with_names: Optional[Dict[str, Tuple[List[str], str]]] = None
    fn_lookup_ids_only: Optional[Dict[str, Tuple[List[str], str]]] = None
    parameters_plain_ascii: Optional[bool] = None

    def get_species_map(self) -> Dict[str, str]:
        if self.species_map is None:
            smap: Dict[str, str] = {}
            for species_id in getattr(self.model, "species", None) or ():
                smap[species_id] = species_id
                smap[standardize_name(species_id)] = species_id
            self.species_map = smap
        return self.species_map

    def get_species_amt_names(self) -> frozenset[str]:
        if self.species_amt_names is None:
            self.species_amt_names = frozenset(
                std
                for species_id in getattr(self.model, "species", None) or ()
                for std in (standardize_name(str(species_id)),)
                if std.endswith("_amt")
            )
        return self.species_amt_names

    def get_parameter_amt_names(self) -> frozenset[str]:
        if self.parameter_amt_names is None:
            self.parameter_amt_names = frozenset(
                std
                for pid in getattr(self.model, "parameters", None) or ()
                for std in (standardize_name(str(pid)),)
                if std.endswith("_amt")
            )
        return self.parameter_amt_names

    def get_compartment_ids(self) -> Tuple[str, ...]:
        if self.compartment_ids is None:
            self.compartment_ids = tuple(
                getattr(self.model, "compartments", None) or ()
            )
        return self.compartment_ids

    def get_compartment_amt_names(self) -> frozenset[str]:
        if self.compartment_amt_names is None:
            self.compartment_amt_names = frozenset(
                std
                for cid in self.get_compartment_ids()
                for std in (standardize_name(str(cid)),)
                if std.endswith("_amt")
            )
        return self.compartment_amt_names

    def get_event_parameter_targets(self) -> frozenset[str]:
        if self.event_parameter_targets is None:
            params = getattr(self.model, "parameters", None) or ()
            self.event_parameter_targets = frozenset(
                standardize_name(str(assignment.variable))
                for event in getattr(self.model, "events", None) or ()
                for assignment in getattr(event, "assignments", None) or ()
                if getattr(assignment, "variable", None)
                and str(assignment.variable) in params
            )
        return self.event_parameter_targets

    def get_parameters_plain_ascii(self) -> bool:
        if self.parameters_plain_ascii is None:
            params = getattr(self.model, "parameters", None) or ()
            self.parameters_plain_ascii = all(
                _is_plain_ascii_ident(str(key)) for key in params
            )
        return self.parameters_plain_ascii


_ACTIVE_MODEL_CACHE: ContextVar[Optional[_ModelWriterCache]] = ContextVar(
    "_bng3_writer_model_cache", default=None
)


def _active_model_cache(model: object) -> Optional[_ModelWriterCache]:
    active = _ACTIVE_MODEL_CACHE.get()
    if active is not None and active.model is model:
        return active
    return None


@contextmanager
def _writer_model_cache(model: object) -> Iterator[_ModelWriterCache]:
    active = _ACTIVE_MODEL_CACHE.get()
    if active is not None and active.model is model:
        yield active
        return
    cache = _ModelWriterCache(model)
    token = _ACTIVE_MODEL_CACHE.set(cache)
    try:
        yield cache
    finally:
        _ACTIVE_MODEL_CACHE.reset(token)


def _protected_math_names(model: object) -> frozenset[str]:
    """Declared SBML symbols that collide with MathML built-in spellings.

    ``<ci> pi </ci>`` names a model symbol, while ``<pi/>`` names the constant.
    The parser keeps that distinction, but a bare ``pi`` reaching the writer
    would otherwise be rewritten to the built-in value and silently replace a
    model parameter of the same name.  Case-insensitive MathML regexes
    (``true``, ``false``, ``exponentiale``) also match case-variant SBML IDs
    such as ``TRUE`` or ``ExponentialE``, so those must be protected too.
    """

    cache = _active_model_cache(model)
    if cache is not None and cache.protected_math_names is not None:
        return cache.protected_math_names

    found: Set[str] = set()
    exact_names = _MATH_BUILTIN_SYMBOL_NAMES
    ci_names = _MATH_CASE_INSENSITIVE_BUILTIN_NAMES

    def _maybe_add(raw: object) -> None:
        if not raw:
            return
        name = raw if type(raw) is str else str(raw)
        if name in exact_names or name.lower() in ci_names:
            found.add(name)

    for collection in (
        getattr(model, "parameters", None),
        getattr(model, "species", None),
        getattr(model, "compartments", None),
        getattr(model, "function_definitions", None),
        getattr(model, "reactions", None),
    ):
        if isinstance(collection, dict) or isinstance(collection, Mapping):
            for key in collection:
                _maybe_add(key)
    for rule in getattr(model, "rules", ()) or ():
        _maybe_add(getattr(rule, "variable", None))
    reactions = getattr(model, "reactions", None)
    if reactions:
        for rxn in reactions.values():
            for ref in getattr(rxn, "reactants", ()) or ():
                _maybe_add(getattr(ref, "id", None))
            for ref in getattr(rxn, "products", ()) or ():
                _maybe_add(getattr(ref, "id", None))
            kl = getattr(rxn, "kinetic_law", None)
            if kl is not None:
                loc_params = (
                    kl.get("localParameters", ())
                    if isinstance(kl, dict) or isinstance(kl, Mapping)
                    else getattr(kl, "local_parameters", ())
                )
                for lp in loc_params or ():
                    lp_id = (
                        lp.get("id")
                        if isinstance(lp, dict) or isinstance(lp, Mapping)
                        else getattr(lp, "id", None)
                    )
                    _maybe_add(lp_id)
    result = frozenset(found)
    if cache is not None:
        cache.protected_math_names = result
    return result


def convert_math_expression(
    expression: str, protected: Optional[Set[str]] = None
) -> str:
    """Convert common MathML/libSBML function spellings to BNGL syntax."""

    result = str(expression or "").strip()
    placeholders: Dict[str, str] = {}
    for index, name in enumerate(sorted(protected or ())):
        token = f"__SBML_DECLARED_SYMBOL_{index}__"
        placeholders[token] = name
        result = re.sub(
            rf"(?<![A-Za-z0-9_]){re.escape(name)}(?![A-Za-z0-9_])", token, result
        )
    # The MathML built-ins are lowered from one shared table so that the
    # writer's lowering and the parser's static evaluator cannot drift: the
    # evaluator computes the value of exactly the expression emitted here.
    for builtin in MATH_BUILTINS:
        if builtin.lower is None:
            continue
        for name in builtin.lowering_names:
            result = _replace_nested_function(result, name, builtin.lower)

    # libSBML's MathML visitor may expose n-ary arithmetic as named calls
    # (multiply/add/divide/subtract) instead of infix operators.  BNGL's
    # expression parser accepts the latter, so lower these calls before the
    # remaining function rewrites.
    for function, operator in {
        "multiply": "*",
        "times": "*",
        "add": "+",
        "plus": "+",
        "divide": "/",
    }.items():
        result = _replace_nested_function(
            result,
            function,
            lambda args, operator=operator, function=function: (
                f"({(' ' + operator + ' ').join(f'({arg})' for arg in args)})"
                if len(args) >= 2
                else (
                    args[0]
                    if len(args) == 1
                    else ("1" if function in {"multiply", "times", "divide"} else "0")
                )
            ),
        )
    for function in ("subtract", "minus"):
        result = _replace_nested_function(
            result,
            function,
            lambda args, function=function: (
                f"(-({args[0]}))"
                if len(args) == 1
                else (
                    f"({(' - ').join(f'({arg})' for arg in args)})"
                    if len(args) >= 2
                    else "0"
                )
            ),
        )

    # SBML log(base, value) is distinct from the one-argument natural log.
    # The shared table already lowered ``log`` and ``log10`` above.
    for function, operator in {
        "gt": ">",
        "lt": "<",
        "geq": ">=",
        "leq": "<=",
        "eq": "==",
        "neq": "!=",
    }.items():
        result = _replace_nested_function(
            result,
            function,
            lambda args, operator=operator: _relation_expression(args, operator),
        )
    for function, operator in {
        "and": "&&",
        "or": "||",
    }.items():
        result = _replace_nested_function(
            result,
            function,
            lambda args, operator=operator, function=function: (
                f"({(' ' + operator + ' ').join(args)})"
                if len(args) >= 2
                else (
                    args[0] if len(args) == 1 else ("1" if function == "and" else "0")
                )
            ),
        )

    def logical_xor(args: List[str]) -> str:
        if len(args) == 1:
            return args[0]
        if not args:
            return "0"
        if len(args) < 2:
            return f"xor({', '.join(args)})"
        value = f"({args[0]})"
        for argument in args[1:]:
            other = f"({argument})"
            value = f"(({value} || {other}) && !({value} && {other}))"
        return value

    result = _replace_nested_function(result, "xor", logical_xor)
    result = _replace_nested_function(
        result,
        "not",
        lambda args: f"(!{args[0]})" if len(args) == 1 else f"not({', '.join(args)})",
    )
    result = _replace_nested_function(result, "piecewise", _piecewise_expression)
    result = _replace_nested_function(
        result,
        "Sat",
        lambda args: (
            f"(({args[0]}) * Sat({args[2]}, {args[1]}))"
            if len(args) == 3
            else f"Sat({', '.join(args)})"
        ),
    )
    result = _replace_nested_function(
        result,
        "MM",
        lambda args: (
            f"(({args[0]}) * MM({args[2]}, {args[1]}))"
            if len(args) == 3
            else f"MM({', '.join(args)})"
        ),
    )
    result = _replace_nested_function(
        result,
        "Hill",
        lambda args: (
            f"(({args[0]}) * ({args[2]})^({args[3]}) / (({args[1]})^({args[3]}) + ({args[2]})^({args[3]})))"
            if len(args) == 4
            else f"Hill({', '.join(args)})"
        ),
    )

    result = _RE_MATH_PI.sub("3.14159265358979", result)
    # A few SBML formula exporters use upper-case function names.  BNGL's
    # expression lexer uses the canonical lower-case tokens.
    result = _RE_MATH_MIN.sub("min(", result)
    result = _RE_MATH_MAX.sub("max(", result)
    result = _RE_MATH_EXPONENTIALE.sub("2.71828182845905", result)
    result = _RE_MATH_TRUE.sub("1", result)
    result = _RE_MATH_FALSE.sub("0", result)
    result = _RE_MATH_TIME.sub("time()", result)
    # A zero-valued SBML expression can arrive from libSBML as ``0()`` after
    # function/assignment folding.  BNGL accepts the scalar literal ``0``;
    # ``0()`` is a syntax error and is never a meaningful call.
    result = _RE_MATH_ZERO_CALL_NO_ARGS.sub("0", result)
    result = result.replace("--", "+")
    for token, name in placeholders.items():
        result = result.replace(token, standardize_name(name))
    return result


def _split_arguments(inner: str) -> List[str]:
    arguments: List[str] = []
    current: List[str] = []
    depth = 0
    for char in inner:
        if char == "(":
            depth += 1
        elif char == ")":
            depth -= 1
        if char == "," and depth == 0:
            arguments.append("".join(current).strip())
            current = []
        else:
            current.append(char)
    arguments.append("".join(current).strip())
    return arguments


@lru_cache(maxsize=128)
def _function_call_pattern(function: str):
    """Compile the call-site matcher, retaining a bounded working set.

    The existing event-function writer fixture exercises 51 distinct names
    in one SBML conversion. 128 entries leave room for model-defined names
    alongside the built-in MathML names while preventing the cache from
    growing with untrusted or one-off SBML identifiers.
    """
    return re.compile(rf"\b{re.escape(function)}\s*\(")


@lru_cache(maxsize=128)
def _formal_pattern(names: Tuple[str, ...]):
    """Compile the argument replacer, retaining a bounded working set."""
    return re.compile(
        rf"\b(?:{'|'.join(re.escape(name) for name in names)})\b(?!\s*\()"
    )


def _replace_nested_function(expression: str, function: str, replacer) -> str:
    result = expression
    if function not in result:
        return result
    pattern = _function_call_pattern(function)
    search_index = 0
    guard = 0
    while guard < 10000:
        match = pattern.search(result, search_index)
        if match is None:
            break
        depth = 1
        close = match.end()
        while close < len(result) and depth:
            if result[close] == "(":
                depth += 1
            elif result[close] == ")":
                depth -= 1
            close += 1
        if depth:
            break
        inner = result[match.end() : close - 1]
        replacement = replacer(_split_arguments(inner))
        original = result[match.start() : close]
        if replacement == original:
            search_index = close
        else:
            result = result[: match.start()] + replacement + result[close:]
            search_index = match.start()
        guard += 1
    return result


def _piecewise_expression(args: List[str]) -> str:
    if len(args) == 1:
        return args[0]
    if len(args) == 2:
        return f"if({args[1]}, {args[0]}, piecewise_undefined())"
    otherwise = args[-1] if len(args) % 2 else "piecewise_undefined()"
    start = len(args) - 3 if len(args) % 2 else len(args) - 2
    result = otherwise
    for index in range(start, -1, -2):
        result = f"if({args[index + 1]}, {args[index]}, {result})"
    return result


def _substitute_formal_arguments(
    body: str, formals: Sequence[str], actuals: Sequence[str]
) -> str:
    """Bind a function definition's formal arguments in a single pass.

    SBML function definitions are lambdas: the caller's argument expressions
    are evaluated in the caller's scope and only then bound to the callee's
    ``bvar`` names (SBML Level 3 Version 2 Core, Sec. 4.3.4, "Calling
    user-defined functions").  Substituting the formals one at a time would
    re-scan text that a previous
    substitution had just inserted, so a caller argument that happens to
    spell a formal of the callee (or of a function called by the callee)
    would be captured by the wrong binding.  A single regex pass leaves the
    inserted argument text untouched.
    """

    mapping = {
        str(formal): str(actual)
        for formal, actual in zip(formals, actuals)
        if str(formal)
    }
    if not mapping:
        return body
    names = tuple(sorted(mapping, key=len, reverse=True))
    pattern = _formal_pattern(names)
    return pattern.sub(lambda match: f"({mapping[match.group(0)]})", body)


_CALL_SITE_RE = re.compile(r"\b([A-Za-z_][A-Za-z0-9_]*)\s*\(")
_IDENT_WORD_RE = re.compile(r"\b([A-Za-z_][A-Za-z0-9_]*)\b")
_IDENT_NON_CALL_RE = re.compile(r"\b([A-Za-z_][A-Za-z0-9_]*)\b(?!\s*\()")
_IDENT_CALL_OPT_RE = re.compile(r"\b([A-Za-z_][A-Za-z0-9_]*)\b(?:\s*\(\s*\)|(?!\s*\())")


def _is_plain_ascii_ident(name: str) -> bool:
    return bool(name) and name.isascii() and name.isidentifier()


def _substitute_id_map(
    expression: str,
    mapping: Mapping[str, object],
    *,
    suffix_pattern: str = "",
    value_fn=None,
) -> str:
    """Substitute identifier keys in ``expression`` in one linear pass.

    Uses a precompiled word-identifier regex when every key is a plain ASCII
    identifier, and falls back to a longest-first single-pass alternation
    filtered to keys present in ``expression`` when any key contains non-word
    characters (such as raw hyphenated SBML identifiers like ``A-B``).
    """
    if not mapping or not expression:
        return expression
    active_cache = _ACTIVE_MODEL_CACHE.get()
    if active_cache is not None and mapping is getattr(
        active_cache.model, "parameters", None
    ):
        all_plain = active_cache.get_parameters_plain_ascii()
    else:
        all_plain = all(_is_plain_ascii_ident(str(key)) for key in mapping)
    if all_plain:
        if suffix_pattern == "":
            pattern = _IDENT_WORD_RE
        elif suffix_pattern == r"(?!\s*\()":
            pattern = _IDENT_NON_CALL_RE
        elif suffix_pattern == r"(?:\s*\(\s*\)|(?!\s*\())":
            pattern = _IDENT_CALL_OPT_RE
        else:
            pattern = re.compile(rf"\b([A-Za-z_][A-Za-z0-9_]*)\b{suffix_pattern}")
        if value_fn is None:
            return pattern.sub(
                lambda match: str(mapping.get(match.group(1), match.group(0))),
                expression,
            )
        return pattern.sub(
            lambda match: (
                value_fn(mapping[match.group(1)])
                if match.group(1) in mapping
                else match.group(0)
            ),
            expression,
        )
    present_keys = [str(key) for key in mapping if str(key) and str(key) in expression]
    if not present_keys:
        return expression
    ordered_keys = sorted(present_keys, key=len, reverse=True)
    pattern = re.compile(
        rf"\b({'|'.join(re.escape(key) for key in ordered_keys)})\b{suffix_pattern}"
    )
    if value_fn is None:
        return pattern.sub(lambda match: str(mapping[match.group(1)]), expression)
    return pattern.sub(lambda match: value_fn(mapping[match.group(1)]), expression)


def _expand_calls_with_lookup(
    expression: str,
    lookup: Mapping[str, Tuple[List[str], str]],
    *,
    strict_arity: bool,
    max_passes: int = 20,
) -> str:
    """Expand calls present in ``expression`` against ``lookup`` without scanning
    unrelated definitions.

    Each pass finds only the function-call sites actually occurring in the
    current expression string and expands them in a single left-to-right scan,
    avoiding O(|expr| * |function_definitions|) scans and regex-cache thrashing
    on large SBML models with hundreds of function definitions.
    """
    result = expression
    if not lookup or "(" not in result:
        return result
    if all(_is_plain_ascii_ident(key) for key in lookup):
        call_re = _CALL_SITE_RE
    else:
        ordered = sorted(lookup, key=len, reverse=True)
        call_re = re.compile(rf"\b({'|'.join(re.escape(key) for key in ordered)})\s*\(")
    for _ in range(max_passes):
        pieces: List[str] = []
        cursor = 0
        changed = False
        search_pos = 0
        length = len(result)
        while search_pos < length:
            match = call_re.search(result, search_pos)
            if match is None:
                break
            call_name = match.group(1)
            entry = lookup.get(call_name)
            if entry is None:
                search_pos = match.end()
                continue
            # Keep the bounded call-pattern cache populated for actually-called
            # definitions without compiling patterns for unreferenced functions.
            _function_call_pattern(call_name)
            # Find matching closing parenthesis.
            depth = 1
            close = match.end()
            while close < length and depth:
                ch = result[close]
                if ch == "(":
                    depth += 1
                elif ch == ")":
                    depth -= 1
                close += 1
            if depth:
                break
            inner = result[match.end() : close - 1]
            args = _split_arguments(inner)
            arguments, body = entry
            if strict_arity:
                if not arguments and len(args) == 1 and not args[0]:
                    replacement = f"({body})"
                elif len(args) == 1 and not args[0] and arguments:
                    replacement = result[match.start() : close]
                elif len(args) != len(arguments):
                    replacement = result[match.start() : close]
                else:
                    expanded = _substitute_formal_arguments(body, arguments, args)
                    replacement = f"({expanded})"
            else:
                actuals = [arg.strip() for arg in args]
                formals = [str(formal).strip() for formal in arguments]
                if formals:
                    expanded = _substitute_formal_arguments(body, formals, actuals)
                else:
                    expanded = body
                replacement = f"({expanded})"
            original = result[match.start() : close]
            if replacement == original:
                search_pos = close
                continue
            pieces.append(result[cursor : match.start()])
            pieces.append(replacement)
            cursor = close
            search_pos = close
            changed = True
        if not changed:
            break
        pieces.append(result[cursor:])
        result = "".join(pieces)
    return result


_LAST_EXTEND_LOOKUP: Tuple[
    Optional[Mapping[str, object]],
    Tuple[Tuple[str, object, str, Tuple[str, ...], str], ...],
    Dict[str, Tuple[List[str], str]],
] = (
    None,
    (),
    {},
)


def _function_definition_lookup(
    function_definitions: Mapping[str, object], *, include_names: bool
) -> Dict[str, Tuple[List[str], str]]:
    global _LAST_EXTEND_LOOKUP
    active_cache = _ACTIVE_MODEL_CACHE.get()
    if active_cache is not None and function_definitions is getattr(
        active_cache.model, "function_definitions", None
    ):
        cached = (
            active_cache.fn_lookup_with_names
            if include_names
            else active_cache.fn_lookup_ids_only
        )
        if cached is not None:
            return cached
        lookup: Dict[str, Tuple[List[str], str]] = {}
        for function_id, definition in function_definitions.items():
            if include_names:
                name = getattr(definition, "name", "") or function_id
                arguments = list(getattr(definition, "arguments", []) or [])
                body = str(getattr(definition, "math", "") or "")
                entry = (arguments, body)
                lookup.setdefault(str(name), entry)
                if str(function_id) != str(name):
                    lookup.setdefault(str(function_id), entry)
            else:
                body = str(_definition_field(definition, "math", "") or "")
                formal_arguments = list(
                    _definition_field(definition, "arguments", []) or []
                )
                lookup[str(function_id)] = (formal_arguments, body)
        if include_names:
            active_cache.fn_lookup_with_names = lookup
        else:
            active_cache.fn_lookup_ids_only = lookup
        return lookup
    if include_names:
        cached_mapping, cached_snapshot, cached_lookup = _LAST_EXTEND_LOOKUP
        if (
            cached_mapping is function_definitions
            and len(function_definitions) == len(cached_snapshot)
            and all(
                function_definitions.get(key) is definition
                and (getattr(definition, "name", "") or key) == name
                and tuple(getattr(definition, "arguments", []) or ()) == args
                and str(getattr(definition, "math", "") or "") == body
                for key, definition, name, args, body in cached_snapshot
            )
        ):
            return cached_lookup
    lookup = {}
    snapshot: List[Tuple[str, object, str, Tuple[str, ...], str]] = []
    for function_id, definition in function_definitions.items():
        if include_names:
            name = getattr(definition, "name", "") or function_id
            arguments = list(getattr(definition, "arguments", []) or [])
            body = str(getattr(definition, "math", "") or "")
            entry = (arguments, body)
            lookup.setdefault(str(name), entry)
            if str(function_id) != str(name):
                lookup.setdefault(str(function_id), entry)
            snapshot.append((function_id, definition, name, tuple(arguments), body))
        else:
            body = str(_definition_field(definition, "math", "") or "")
            formal_arguments = list(
                _definition_field(definition, "arguments", []) or []
            )
            lookup[str(function_id)] = (formal_arguments, body)
    if include_names:
        _LAST_EXTEND_LOOKUP = (function_definitions, tuple(snapshot), lookup)
    return lookup


def extend_function(
    function_string: str,
    parameter_dict: Mapping[str, object],
    function_definitions: Mapping[str, object],
) -> str:
    """Inline SBML function definitions and scalar parameters at call sites."""

    result = str(function_string or "")
    if function_definitions and "(" in result:
        lookup = _function_definition_lookup(function_definitions, include_names=True)
        result = _expand_calls_with_lookup(result, lookup, strict_arity=True)

    if parameter_dict:
        result = _substitute_id_map(
            result,
            parameter_dict,
            suffix_pattern=r"(?!\s*\()",
            value_fn=_number,
        )
    return result


def _definition_field(definition: object, field: str, default: object) -> object:
    value = getattr(definition, field, None)
    if value is None and isinstance(definition, Mapping):
        value = definition.get(field, default)
    return default if value is None else value


def _expand_function_call(
    expression: str, function_name: str, definition: object
) -> str:
    """Expand every call of one SBML function with parenthesis-aware parsing."""

    body = str(_definition_field(definition, "math", "") or "")
    formal_arguments = list(_definition_field(definition, "arguments", []) or [])
    return _expand_calls_with_lookup(
        expression,
        {function_name: (formal_arguments, body)},
        strict_arity=False,
        max_passes=20,
    )


def inline_sbml_functions(
    rate_expression: str, function_definitions: Mapping[str, object]
) -> str:
    """Inline SBML function calls using a bounded call-driven expansion loop."""

    result = str(rate_expression or "")
    if not function_definitions or "(" not in result:
        return result
    lookup = _function_definition_lookup(function_definitions, include_names=False)
    return _expand_calls_with_lookup(result, lookup, strict_arity=False, max_passes=20)


def _reserved_model_names(model: SBMLModel) -> frozenset[str]:
    """Return standardized SBML entity names declared by *model*.

    Excludes round-trip observable mirror rules emitted by BNG3's SBML writer
    (a non-species parameter ``<S>_amt`` whose assignment rule is literally
    ``<S>_amt = <S>`` for a declared species ``<S>``).
    """
    cache = _active_model_cache(model)
    if cache is not None and cache.reserved_model_names is not None:
        return cache.reserved_model_names

    species_std = {
        standardize_name(str(sid)) for sid in (getattr(model, "species", None) or ())
    }
    mirror_amt_aliases: Set[str] = set()
    for rule in getattr(model, "rules", None) or ():
        if getattr(rule, "type", "") != "assignment":
            continue
        var = getattr(rule, "variable", None)
        math_text = str(getattr(rule, "math", "") or "").strip()
        if not var or not math_text:
            continue
        var_std = standardize_name(str(var))
        math_std = standardize_name(math_text)
        if (
            var_std not in species_std
            and math_std in species_std
            and var_std == f"{math_std}_amt"
        ):
            mirror_amt_aliases.add(var_std)

    names: Set[str] = set(species_std)
    for pid in getattr(model, "parameters", None) or ():
        std = standardize_name(str(pid))
        if std not in mirror_amt_aliases:
            names.add(std)
    for cid in getattr(model, "compartments", None) or ():
        names.add(standardize_name(str(cid)))
    for fid in getattr(model, "function_definitions", None) or ():
        names.add(standardize_name(str(fid)))
    for rule in getattr(model, "rules", None) or ():
        var = getattr(rule, "variable", None)
        if var:
            std = standardize_name(str(var))
            if std not in mirror_amt_aliases:
                names.add(std)
    result = frozenset(names)
    if cache is not None:
        cache.reserved_model_names = result
        cache.reserved_model_amt_names = frozenset(
            name for name in result if name.endswith("_amt")
        )
    return result


def _reserved_model_names_lower(
    model: SBMLModel, reserved_names: Optional[Iterable[str]] = None
) -> frozenset[str]:
    cache = _active_model_cache(model)
    if cache is not None:
        if cache.reserved_model_names_lower is not None:
            return cache.reserved_model_names_lower
        base = (
            reserved_names
            if reserved_names is not None
            else _reserved_model_names(model)
        )
        lowered = frozenset(token.lower() for token in base)
        cache.reserved_model_names_lower = lowered
        return lowered
    base = (
        reserved_names if reserved_names is not None else _reserved_model_names(model)
    )
    return frozenset(token.lower() for token in base)


def _synthetic_amount_observable_name(
    identifier: str, reserved_names: Iterable[str]
) -> str:
    """Return a collision-free observable name for a synthetic state alias.

    Uses ``<std>_amt`` whenever no SBML entity owns that identifier, and falls
    back to ``__bng_amt_<std>`` (with numeric disambiguation if needed) so a
    synthetic state observable can never shadow a user species, parameter,
    compartment, or function.
    """
    std = standardize_name(str(identifier))
    candidate = f"{std}_amt"
    if candidate not in reserved_names:
        return candidate
    candidate = f"__bng_amt_{std}"
    suffix = 2
    while candidate in reserved_names:
        candidate = f"__bng_amt_{std}_{suffix}"
        suffix += 1
    return candidate


def _amt_collision_names(
    reserved_amt_names: Optional[Iterable[str]],
    sbml_to_bngl_id: Optional[Iterable[str]],
    parameter_dict: Optional[Iterable[str]],
    compartments: Optional[Iterable[str]],
    assignment_rule_variables: Optional[Iterable[str]],
    rate_rule_variables: Optional[Iterable[str]],
) -> Set[str]:
    """``*_amt`` names that force ``bngl_function`` to emit ``<S>`` instead of ``<S>_amt``.

    Shared with the symbolic mass-action extractor so it recognizes exactly
    the amount tokens that ``bngl_function`` produced.
    """
    cache = _ACTIVE_MODEL_CACHE.get()
    names: Set[str] = set()
    if reserved_amt_names:
        if cache is not None and reserved_amt_names is cache.reserved_model_names:
            if cache.reserved_model_amt_names is None:
                cache.reserved_model_amt_names = frozenset(
                    item for item in reserved_amt_names if item.endswith("_amt")
                )
            names.update(cache.reserved_model_amt_names)
        else:
            for item in reserved_amt_names:
                if item.endswith("_amt"):
                    names.add(item)

    if sbml_to_bngl_id:
        if cache is not None and sbml_to_bngl_id is cache.species_map:
            names.update(cache.get_species_amt_names())
        else:
            for item in sbml_to_bngl_id:
                std = standardize_name(str(item))
                if std.endswith("_amt"):
                    names.add(std)

    if parameter_dict:
        if cache is not None and parameter_dict is getattr(
            cache.model, "parameters", None
        ):
            names.update(cache.get_parameter_amt_names())
        else:
            for item in parameter_dict:
                std = standardize_name(str(item))
                if std.endswith("_amt"):
                    names.add(std)

    if compartments:
        if cache is not None and compartments is cache.compartment_ids:
            names.update(cache.get_compartment_amt_names())
        else:
            for item in compartments:
                std = standardize_name(str(item))
                if std.endswith("_amt"):
                    names.add(std)

    for group in (assignment_rule_variables, rate_rule_variables):
        if group:
            for item in group:
                std = standardize_name(str(item))
                if std.endswith("_amt"):
                    names.add(std)
    return names


def bngl_function(
    rule: str,
    function_title: str = "",
    reactants: Optional[Sequence[str]] = None,
    compartments: Optional[Sequence[str]] = None,
    parameter_dict: Optional[Mapping[str, object]] = None,
    reaction_dict: Optional[Mapping[str, str]] = None,
    assignment_rule_variables: Optional[Set[str]] = None,
    observable_ids: Optional[Set[str]] = None,
    species_to_has_only_substance_units: Optional[Mapping[str, bool]] = None,
    observable_converted_rules: Optional[Set[str]] = None,
    species_with_conc_functions: Optional[Set[str]] = None,
    sbml_to_bngl_id: Optional[Mapping[str, str]] = None,
    rate_rule_variables: Optional[Set[str]] = None,
    reserved_amt_names: Optional[Set[str]] = None,
    protected: Optional[Set[str]] = None,
) -> str:
    """Translate a rate/function expression using the Playground contract."""

    del function_title, observable_ids, species_to_has_only_substance_units
    result = str(rule or "")
    reactants = list(reactants or [])
    raw_compartments = compartments
    compartments = list(compartments or [])
    reaction_dict = reaction_dict or {}
    assignment_rule_variables = assignment_rule_variables or set()
    observable_converted_rules = observable_converted_rules or set()
    species_with_conc_functions = species_with_conc_functions or set()
    sbml_to_bngl_id = sbml_to_bngl_id or {}
    rate_rule_variables = rate_rule_variables or set()
    reserved_names = _amt_collision_names(
        reserved_amt_names,
        sbml_to_bngl_id,
        parameter_dict,
        raw_compartments,
        assignment_rule_variables,
        rate_rule_variables,
    )
    assignment_aliases = {
        alias
        for variable in assignment_rule_variables
        for alias in (str(variable), standardize_name(str(variable)))
    }
    rate_rule_aliases = {
        alias
        for variable in rate_rule_variables
        for alias in (str(variable), standardize_name(str(variable)))
    }
    is_saturation = bool(re.search(r"\b(?:Sat|MM|Hill)\s*\(", result))

    def map_token(match: re.Match) -> str:
        token = match.group(1)
        end = match.end()
        if re.match(r"\s*\(", result[end:]):
            return token
        # Assignment-rule targets that are also SBML species must resolve as
        # zero-argument BNGL functions, not as the amount observable that the
        # ordinary species namespace would select.  Rate-rule targets remain
        # amount-valued states and keep the historical mapping below.
        token_aliases = {token, standardize_name(token)}
        if token_aliases & assignment_aliases and not token_aliases & rate_rule_aliases:
            return token
        mapped = sbml_to_bngl_id.get(token)
        if mapped is not None:
            observed_name = standardize_name(token)
            amt_name = observed_name + "_amt"
            amt_collides = amt_name in reserved_names
            if is_saturation and observed_name in species_with_conc_functions:
                return observed_name if amt_collides else amt_name
            if observed_name in species_with_conc_functions:
                return "_c_" + observed_name + "()"
            return observed_name if amt_collides else amt_name
        if token in BNGL_LEXER_KEYWORDS and token not in _PROTECTED_BUILTIN_OPERANDS:
            return standardize_name(token)
        return token

    # ``map_token`` only ever sees identifier tokens, so the raw spellings have
    # to be standardized first; it then classifies them exactly as it
    # classifies the standardized spelling.
    result = _standardize_declared_id_runs(result, sbml_to_bngl_id)
    result = re.sub(r"\b([A-Za-z_][A-Za-z0-9_]*)\b", map_token, result)
    result = convert_math_expression(result, protected=protected)

    if compartments:
        comp_map = {
            str(compartment): f"__compartment_{standardize_name(compartment)}__"
            for compartment in compartments
            if not (
                compartment in assignment_rule_variables
                or standardize_name(compartment) in assignment_rule_variables
            )
        }
        if comp_map:
            result = _substitute_id_map(result, comp_map, suffix_pattern=r"(?!\s*\()")
    if reaction_dict:
        rxn_map = {
            str(reaction_id): f"netflux_{reaction_name}"
            for reaction_id, reaction_name in reaction_dict.items()
        }
        result = _substitute_id_map(result, rxn_map, suffix_pattern=r"(?!\s*\()")
    if assignment_rule_variables or rate_rule_variables:
        rate_replace: Dict[str, str] = {}
        assign_replace: Dict[str, str] = {}
        all_rule_vars = list(assignment_rule_variables)
        seen_rule_vars = set(all_rule_vars)
        for variable in rate_rule_variables:
            if variable not in seen_rule_vars:
                seen_rule_vars.add(variable)
                all_rule_vars.append(variable)
        for variable in all_rule_vars:
            standard = standardize_name(variable)
            if (
                variable in observable_converted_rules
                or standard in observable_converted_rules
            ):
                replacement = standard
            elif variable in rate_rule_variables or standard in rate_rule_variables:
                replacement = _synthetic_amount_observable_name(
                    standard, reserved_names
                )
            elif standard in species_with_conc_functions:
                replacement = "_c_" + standard + "()"
            else:
                replacement = standard + "()"
            if variable in rate_rule_variables or standard in rate_rule_variables:
                rate_replace[str(variable)] = replacement
            else:
                assign_replace[str(variable)] = replacement
        if rate_replace:
            result = _substitute_id_map(
                result,
                rate_replace,
                suffix_pattern=r"(?:\s*\(\s*\)|(?!\s*\())",
            )
        if assign_replace:
            result = _substitute_id_map(
                result,
                assign_replace,
                suffix_pattern=r"(?!\s*\()",
            )

    # Sat/MM/Hill are factor-style laws in BNGL.  The Playground writer adds
    # the first reactant as substrate when the SBML expression omits it.
    substrate = standardize_name(reactants[0]) + "_amt" if reactants else ""
    if substrate:
        result = _replace_nested_function(
            result,
            "Sat",
            lambda args: (
                f"Sat({', '.join(args + [substrate])})"
                if len(args) == 2
                else f"Sat({', '.join(args)})"
            ),
        )
        result = _replace_nested_function(
            result,
            "MM",
            lambda args: (
                f"MM({', '.join(args + [substrate])})"
                if len(args) == 2
                else f"MM({', '.join(args)})"
            ),
        )
        result = _replace_nested_function(
            result,
            "Hill",
            lambda args: (
                f"Hill({', '.join(args + [substrate])})"
                if len(args) == 3
                else f"Hill({', '.join(args)})"
            ),
        )
    return result


def curate_parameters(parameters: Mapping[str, object]) -> Dict[str, str]:
    """Curate SBML parameter values for BNGL emission.

    This mirrors the Playground writer's public ``curateParameters`` helper:
    IEEE non-finite values are emitted as BNGL expressions that evaluate to
    infinity or NaN, and identifiers use the same BNGL-safe spelling as the
    writer.
    """

    curated: Dict[str, str] = {}
    for parameter_id, parameter in parameters.items():
        value = (
            parameter.get("value", "")
            if isinstance(parameter, Mapping)
            else getattr(parameter, "value", "")
        )
        value_text = str(value)
        if re.fullmatch(r"\+?(?:inf|infinity)", value_text, flags=re.IGNORECASE):
            value_text = "exp(1000)"
        elif re.fullmatch(r"-(?:inf|infinity)", value_text, flags=re.IGNORECASE):
            value_text = "-exp(1000)"
        elif re.fullmatch(r"[+-]?nan", value_text, flags=re.IGNORECASE):
            value_text = "sqrt(-1)"
        curated[standardize_name(str(parameter_id))] = value_text
    return curated


def _strip_mass_action_factors_checked(
    expression: str, reactant_ids: Sequence[str]
) -> Tuple[str, bool]:
    """Remove explicit SBML species factors and report whether all were stripped."""

    if not reactant_ids:
        return expression.strip() or "1", False
    value = str(expression or "").strip()
    # Split only at top-level '*' (never inside parentheses or on '**').
    pieces: List[str] = []
    depth = 0
    start = 0
    idx = 0
    while idx < len(value):
        ch = value[idx]
        if ch in "([":
            depth += 1
        elif ch in ")]":
            depth -= 1
        elif ch == "*" and depth == 0:
            if (idx + 1 < len(value) and value[idx + 1] == "*") or (
                idx > 0 and value[idx - 1] == "*"
            ):
                idx += 1
                continue
            pieces.append(value[start:idx].strip())
            start = idx + 1
        idx += 1
    pieces.append(value[start:].strip())
    if len(pieces) <= 1 and len(reactant_ids) > 1:
        return value or "1", False
    species_aliases = []
    for species_id in reactant_ids:
        raw_name = str(species_id)
        name = standardize_name(raw_name)
        species_aliases.append(
            {
                raw_name.lower(),
                name.lower(),
                f"{name}_amt".lower(),
                f"_c_{name}()".lower(),
                f"obs_{name}".lower(),
                f"obs_{name}()".lower(),
            }
        )
    remaining: List[str] = []
    removed = 0
    for piece in pieces:
        normalized = piece.strip()
        while normalized.startswith("(") and normalized.endswith(")"):
            normalized = normalized[1:-1].strip()
        key = normalized.lower()
        alias_index = next(
            (index for index, aliases in enumerate(species_aliases) if key in aliases),
            None,
        )
        if alias_index is not None:
            species_aliases.pop(alias_index)
            removed += 1
        else:
            remaining.append(piece)
    if removed != len(reactant_ids):
        return value or "1", False
    return (" * ".join(remaining) if remaining else "1"), True


def _strip_mass_action_factors(expression: str, reactant_ids: Sequence[str]) -> str:
    """Remove explicit SBML species factors from an elementary mass-action law."""

    stripped, _did_strip = _strip_mass_action_factors_checked(expression, reactant_ids)
    return stripped


def _strip_explicit_reactant_factors_checked(
    expression: str, reactant_ids: Sequence[str]
) -> Tuple[str, bool]:
    """Remove top-level reactant factors from a functional flux only if all match."""

    value = str(expression or "").strip()
    if not reactant_ids:
        return value or "1", False
    while value.startswith("(") and value.endswith(")"):
        depth = 0
        encloses_all = True
        for index, character in enumerate(value):
            if character in "([":
                depth += 1
            elif character in ")]":
                depth -= 1
                if depth == 0 and index < len(value) - 1:
                    encloses_all = False
                    break
        if not encloses_all:
            break
        value = value[1:-1].strip()

    factors: List[str] = []
    depth = 0
    start = 0
    index = 0
    while index < len(value):
        character = value[index]
        if character in "([":
            depth += 1
        elif character in ")]":
            depth -= 1
        elif character == "*" and depth == 0:
            if (index + 1 < len(value) and value[index + 1] == "*") or (
                index > 0 and value[index - 1] == "*"
            ):
                index += 1
                continue
            factors.append(value[start:index].strip())
            start = index + 1
        index += 1
    factors.append(value[start:].strip())

    species_aliases = []
    for species_id in reactant_ids:
        raw_name = str(species_id)
        name = standardize_name(raw_name)
        species_aliases.append(
            {
                raw_name.lower(),
                name.lower(),
                f"{name}_amt".lower(),
                f"_c_{name}()".lower(),
                f"obs_{name}".lower(),
                f"obs_{name}()".lower(),
            }
        )

    kept: List[str] = []
    removed = 0
    for factor in factors:
        normalized = factor.strip()
        while normalized.startswith("(") and normalized.endswith(")"):
            normalized = normalized[1:-1].strip()
        key = normalized.lower()
        alias_index = next(
            (idx for idx, aliases in enumerate(species_aliases) if key in aliases),
            None,
        )
        if alias_index is not None:
            species_aliases.pop(alias_index)
            removed += 1
        else:
            kept.append(factor)
    if removed != len(reactant_ids):
        return value or "1", False
    return (" * ".join(kept) if kept else "1"), True


def _strip_explicit_reactant_factors(
    expression: str, reactant_ids: Sequence[str]
) -> str:
    """Remove only top-level reactant factors from a functional flux.

    Conditions and denominators may contain the same species symbol. Splitting
    only at top-level multiplication preserves those live dependencies.
    """

    stripped, _did_strip = _strip_explicit_reactant_factors_checked(
        expression, reactant_ids
    )
    return stripped


def _apply_stripped_reactant_volume_correction(
    expression: str,
    reaction: SBMLReaction,
    model: SBMLModel,
    reactants: Sequence[str],
) -> Optional[str]:
    """Scale a rate expression whose reactant factors were stripped from an SBML
    extent flux so BNGL's mass-action expansion reproduces the exact SBML flux.

    Stripping ``m`` reactant factors (``c`` concentration-valued in compartment
    ``V`` and ``m - c`` amount-valued) removes ``prod(n_i) / V**c``, while BNGL's
    non-``TotalRate`` rule multiplies by ``prod(n_i) / (prod(s_j!) * V**(m - 1))``.
    Multiplying the remaining expression by ``prod(s_j!) * V**(m - 1 - c)``
    preserves exact SBML extent flux. Returns ``None`` for cross-compartment or
    unresolvable reactant layouts so callers keep the complete ``TotalRate`` flux.
    """

    if not reactants:
        return expression
    known = [model.species[sp_id] for sp_id in reactants if sp_id in model.species]
    if len(known) != len(reactants):
        return None
    comp_ids = {sp.compartment for sp in known if sp.compartment}
    if len(comp_ids) > 1:
        return None
    comp_id = next(iter(comp_ids), None) or _reaction_compartment_id(reaction, model)
    is_0d = False
    if comp_id and comp_id in model.compartments:
        is_0d = model.compartments[comp_id].spatial_dimensions == 0
    conc_count = sum(1 for sp in known if not sp.has_only_substance_units and not is_0d)
    order = len(reactants)
    vol_exp = ((order - 1) - conc_count) if (comp_id and not is_0d) else 0

    counts: Dict[str, int] = {}
    for sp_id in reactants:
        counts[sp_id] = counts.get(sp_id, 0) + 1
    sym_factor = 1
    for count in counts.values():
        if count > 1:
            sym_factor *= _factorial(count)

    result = expression
    if sym_factor != 1:
        result = f"({sym_factor}) * ({result})"
    if vol_exp != 0 and comp_id:
        vol_name = f"__compartment_{standardize_name(comp_id)}__"
        if vol_exp == -1:
            result = f"({result}) / ({vol_name})"
        elif vol_exp == 1:
            result = f"({result}) * ({vol_name})"
        elif vol_exp < 0:
            result = f"({result}) / (({vol_name})^{abs(vol_exp)})"
        else:
            result = f"({result}) * (({vol_name})^{vol_exp})"
    return result


def _is_functional_rate_expression(expression: str) -> bool:
    return bool(
        re.search(
            r"\b(?:if|piecewise)\s*\(|(?:>=|<=|==|!=|>|<)",
            str(expression or ""),
            re.IGNORECASE,
        )
    )


def _sanitize_bngl_comment(value: object) -> str:
    """Keep untrusted SBML metadata/notes on a single BNGL `#` comment line."""

    text = str(value if value is not None else "")
    return re.sub(r"[\r\n\u2028\u2029\x00-\x1f\x7f]+", " ", text).strip()


def _event_metadata_block(
    model: SBMLModel, species_to_pattern: Mapping[str, str]
) -> List[str]:
    """Preserve original SBML event semantics in machine-readable BNGL comments."""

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


def _source_metadata_block(model: SBMLModel) -> List[str]:
    """Classify non-kinetic SBML metadata in generated BNGL comments."""

    payload = metadata_payload(model)
    if not payload.get("packages") and not payload.get("metadataEntities"):
        return []
    encoded = quote(json.dumps(payload, separators=(",", ":")), safe="")
    return [
        "# ==== SBML SOURCE METADATA ====",
        "# Source notes, CVTerms/MIRIAM annotations, SBO terms, and package declarations",
        "# are retained by the parser but are not executable BNGL state.",
        "# The ordinary C++ SBML writer does not serialize this metadata channel.",
        f"# @sbml-metadata {encoded}",
        "# ================================",
    ]


def _species_automorphism_count(species: Species, default_compartment: str = "") -> int:
    """Compute exact BNGL graph automorphism count |Aut(species)| for a species."""

    molecules = list(getattr(species, "molecules", ()) or ())
    if not molecules:
        return 1

    fallback_comp = str(
        default_compartment or getattr(species, "compartment", "") or ""
    )
    if not fallback_comp:
        non_empty_comps = {
            str(m.compartment) for m in molecules if getattr(m, "compartment", "")
        }
        if len(non_empty_comps) == 1:
            fallback_comp = next(iter(non_empty_comps))

    # Single-molecule fast path (handles repeated unbound sites and self-bonds).
    if len(molecules) == 1:
        mol = molecules[0]
        unbound_counts: Dict[Tuple[str, str], int] = {}
        bound_by_label: Dict[str, List[Tuple[str, str]]] = {}
        for comp in mol.components:
            sig = (str(comp.name), str(comp.active_state or ""))
            if not comp.bonds:
                unbound_counts[sig] = unbound_counts.get(sig, 0) + 1
            else:
                for bond in comp.bonds:
                    bound_by_label.setdefault(str(bond), []).append(sig)
        aut = 1
        for count in unbound_counts.values():
            if count > 1:
                aut *= math.factorial(count)
        # Parallel identical self-bonds on one molecule.
        self_bond_counts: Dict[Tuple[Tuple[str, str], Tuple[str, str]], int] = {}
        for endpoints in bound_by_label.values():
            if len(endpoints) == 2:
                pair = tuple(sorted(endpoints))
                self_bond_counts[pair] = self_bond_counts.get(pair, 0) + 1
                if pair[0] == pair[1]:
                    aut *= 2
        for count in self_bond_counts.values():
            if count > 1:
                aut *= math.factorial(count)
        return aut

    n = len(molecules)
    if n > 10:
        # Guard against combinatorial blowup on huge synthetic complexes;
        # fall back to per-molecule unbound-site factor.
        aut = 1
        for mol in molecules:
            unbound_counts = {}
            for comp in mol.components:
                if not comp.bonds:
                    sig = (str(comp.name), str(comp.active_state or ""))
                    unbound_counts[sig] = unbound_counts.get(sig, 0) + 1
            for count in unbound_counts.values():
                if count > 1:
                    aut *= math.factorial(count)
        return aut

    # Partition molecules by intrinsic signature (name, compartment, component multiset).
    mol_sigs: List[Tuple[str, str, Tuple[Tuple[str, str, int], ...]]] = []
    per_mol_unbound_aut = 1
    bond_endpoints: Dict[str, List[Tuple[int, Tuple[str, str]]]] = {}
    for m_idx, mol in enumerate(molecules):
        comp_sigs: List[Tuple[str, str, int]] = []
        unbound_counts = {}
        for comp in mol.components:
            sig = (str(comp.name), str(comp.active_state or ""))
            n_bonds = len(comp.bonds)
            comp_sigs.append((sig[0], sig[1], n_bonds))
            if n_bonds == 0:
                unbound_counts[sig] = unbound_counts.get(sig, 0) + 1
            else:
                for bond in comp.bonds:
                    bond_endpoints.setdefault(str(bond), []).append((m_idx, sig))
        for count in unbound_counts.values():
            if count > 1:
                per_mol_unbound_aut *= math.factorial(count)
        mol_sigs.append(
            (
                str(mol.name),
                str(mol.compartment or fallback_comp),
                tuple(sorted(comp_sigs)),
            )
        )

    # Build directed edge signature multisets between molecule index pairs.
    # For each ordered pair (u, v), edges[u][v] is the sorted tuple of
    # (sig_on_u, sig_on_v) for every bond connecting u to v.
    raw_edges: Dict[Tuple[int, int], List[Tuple[Tuple[str, str], Tuple[str, str]]]] = {}
    parallel_bond_factor = 1
    for endpoints in bond_endpoints.values():
        if len(endpoints) != 2:
            continue
        (u, su), (v, sv) = endpoints
        raw_edges.setdefault((u, v), []).append((su, sv))
        if u != v:
            raw_edges.setdefault((v, u), []).append((sv, su))
        elif su == sv:
            parallel_bond_factor *= 2
    edges: Dict[
        Tuple[int, int], Tuple[Tuple[Tuple[str, str], Tuple[str, str]], ...]
    ] = {}
    for (u, v), elist in raw_edges.items():
        edges[(u, v)] = tuple(sorted(elist))
        if u <= v:
            pair_counts: Dict[Tuple[Tuple[str, str], Tuple[str, str]], int] = {}
            for e in elist:
                key = tuple(sorted(e)) if u == v else e
                pair_counts[key] = pair_counts.get(key, 0) + 1
            for count in pair_counts.values():
                if count > 1:
                    parallel_bond_factor *= math.factorial(count)

    # Backtracking over molecule permutations preserving signatures and edges.
    groups: Dict[Tuple[str, str, Tuple[Tuple[str, str, int], ...]], List[int]] = {}
    for idx, sig in enumerate(mol_sigs):
        groups.setdefault(sig, []).append(idx)

    # If every molecule has a unique signature, only the identity permutation exists.
    if all(len(members) == 1 for members in groups.values()):
        return per_mol_unbound_aut * parallel_bond_factor

    perm = [-1] * n
    used = [False] * n
    mol_perms = 0

    def backtrack(idx: int) -> None:
        nonlocal mol_perms
        if idx == n:
            mol_perms += 1
            return
        for cand in groups[mol_sigs[idx]]:
            if used[cand]:
                continue
            ok = True
            if edges.get((idx, idx)) != edges.get((cand, cand)):
                ok = False
            if ok:
                for prev in range(idx):
                    if edges.get((prev, idx)) != edges.get((perm[prev], cand)):
                        ok = False
                        break
            if not ok:
                continue
            perm[idx] = cand
            used[cand] = True
            backtrack(idx + 1)
            used[cand] = False
            perm[idx] = -1

    backtrack(0)
    return max(1, mol_perms) * per_mol_unbound_aut * parallel_bond_factor


def _extract_statistical_factor(
    rate: str,
    reactant_structures: Mapping[str, Species],
    product_structures: Optional[Mapping[str, Species]] = None,
    reactant_counts: Optional[Mapping[str, int]] = None,
    product_counts: Optional[Mapping[str, int]] = None,
) -> str:
    """Remove a leading symmetry factor already represented by BNGL patterns."""

    lhs_internal_aut = 1
    for species_id, species in reactant_structures.items():
        aut = _species_automorphism_count(species)
        count = int((reactant_counts or {}).get(species_id, 1))
        if aut > 1 and count > 0:
            lhs_internal_aut *= aut**count

    rhs_aut = 1
    if product_structures is not None:
        for species_id, species in product_structures.items():
            aut = _species_automorphism_count(species)
            count = int((product_counts or {}).get(species_id, 1))
            if count > 1:
                rhs_aut *= math.factorial(count)
            if aut > 1 and count > 0:
                rhs_aut *= aut**count
    elif product_counts is not None:
        for count in product_counts.values():
            if count > 1:
                rhs_aut *= math.factorial(int(count))

    expected = (
        lhs_internal_aut // math.gcd(lhs_internal_aut, rhs_aut)
        if lhs_internal_aut > 1
        else 1
    )
    if expected <= 1:
        return rate

    match = re.match(r"^\s*\(?\s*(\d+(?:\.\d+)?)\s*\*\s*(.+?)\s*\)?\s*$", rate)
    if match is not None:
        coefficient = float(match.group(1))
        if abs(coefficient - expected) < 1e-9:
            return match.group(2).strip()
    return rate


def _extract_top_level_additive_terms(expression: str) -> List[str]:
    """Split an expression at top-level ``+``/``-`` operators.

    A hyphen is a difference operator only when it is not part of a source id
    and not the head of an arrow.  ``standardize_name`` maps the id ``A-B`` and
    the id ``A_B`` to one BNGL name, so cutting ``k2 * A-B`` after the hyphen
    would hand the caller a second "law" that is a fragment of an identifier.
    The parser serialises a genuine MathML ``<minus>`` with surrounding spaces
    (``parser.py``: ``expression = f" {symbol} ".join(args)``), so an unspaced
    hyphen can only be an id character, and an arrow cannot occur in a rate law
    at all -- it is rejected here rather than split into a meaningless law.
    """

    id_runs = [span.span() for span in _SBML_ID_RUN.finditer(expression)]
    terms: List[str] = []
    depth = 0
    current_start = 0
    for index, char in enumerate(expression):
        if char in "([":
            depth += 1
        elif char in ")]":
            depth -= 1
        elif (
            depth == 0
            and char in "+-"
            and index > 0
            and expression[index - 1] not in "eE*/^(["
            and not _is_id_hyphen(expression, index, id_runs)
        ):
            term = expression[current_start:index].strip()
            if term:
                terms.append(term)
            current_start = index
    last = expression[current_start:].strip()
    if last:
        terms.append(last)
    return terms


def _is_id_hyphen(
    expression: str, index: int, id_runs: Sequence[Tuple[int, int]]
) -> bool:
    """Report whether the ``-`` at ``index`` is an id character or an arrow."""

    if expression[index + 1 : index + 2] == ">":
        return True
    return any(start < index < end for start, end in id_runs)


def _split_reversible_rate(
    expression: str, *, distribute_outer_factors: bool = False
) -> Optional[Tuple[str, str]]:
    """Recover forward and reverse laws from an SBML net reversible rate."""

    value = expression.strip()
    while value.startswith("(") and value.endswith(")"):
        depth = 0
        encloses_all = True
        for index, char in enumerate(value):
            if char == "(":
                depth += 1
            elif char == ")":
                depth -= 1
                if depth == 0 and index < len(value) - 1:
                    encloses_all = False
                    break
        if not encloses_all:
            break
        value = value[1:-1].strip()

    positive: List[str] = []
    negative: List[str] = []
    for term in _extract_top_level_additive_terms(value):
        term = term.strip()
        if term.startswith("-"):
            body = term[1:].strip()
            if body:
                negative.append(body)
        elif term.startswith("+"):
            body = term[1:].strip()
            if body:
                positive.append(body)
        else:
            positive.append(term)
    if not positive or not negative:
        if not distribute_outer_factors:
            return None
        # Distribute pure outer multiplicative factors (such as compartment
        # volumes in ``C * (kf * R - kr * P)``) into both directional terms
        # without dropping the outer factor.
        factors: List[Tuple[str, str]] = []
        depth = 0
        start = 0
        pending_op = "*"
        idx = 0
        while idx < len(value):
            ch = value[idx]
            if ch in "([":
                depth += 1
            elif ch in ")]":
                depth -= 1
            elif depth == 0 and ch in "*/":
                if ch == "*" and (
                    (idx + 1 < len(value) and value[idx + 1] == "*")
                    or (idx > 0 and value[idx - 1] == "*")
                ):
                    idx += 1
                    continue
                part = value[start:idx].strip()
                if part:
                    factors.append((pending_op, part))
                pending_op = ch
                start = idx + 1
            idx += 1
        tail = value[start:].strip()
        if tail:
            factors.append((pending_op, tail))
        if len(factors) >= 2:
            splittable: List[Tuple[int, Tuple[str, str]]] = []
            for f_idx, (f_op, f_text) in enumerate(factors):
                if f_op != "*":
                    continue
                inner = _split_reversible_rate(
                    f_text, distribute_outer_factors=distribute_outer_factors
                )
                if inner is not None:
                    splittable.append((f_idx, inner))
            if len(splittable) == 1:
                split_idx, (inner_pos, inner_neg) = splittable[0]
                outer_safe = True
                for f_idx, (f_op, f_text) in enumerate(factors):
                    if f_idx == split_idx:
                        continue
                    # Do not distribute sign-flipping outer factors or
                    # compound denominators (e.g. reversible Michaelis-Menten).
                    if f_op == "/":
                        stripped_f = f_text.strip("() ")
                        if not re.fullmatch(
                            r"[A-Za-z_][A-Za-z0-9_]*|[0-9]+(?:\.[0-9]+)?(?:[eE][+-]?[0-9]+)?",
                            stripped_f,
                        ):
                            outer_safe = False
                            break
                    else:
                        if _split_reversible_rate(
                            f_text
                        ) is not None or f_text.startswith("-"):
                            outer_safe = False
                            break
                if outer_safe:

                    def _rebuild_with(inner_expr: str) -> str:
                        pieces: List[str] = []
                        for f_idx, (f_op, f_text) in enumerate(factors):
                            term_text = (
                                f"({inner_expr})" if f_idx == split_idx else f_text
                            )
                            if not pieces:
                                pieces.append(term_text)
                            else:
                                pieces.append(f"{f_op} {term_text}")
                        return " ".join(pieces)

                    return _rebuild_with(inner_pos), _rebuild_with(inner_neg)
        return None

    def combine(terms: Sequence[str]) -> str:
        return (
            terms[0] if len(terms) == 1 else " + ".join(f"({term})" for term in terms)
        )

    return combine(positive), combine(negative)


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


def split_reversible_rate(rate_expression: str) -> ReversibleRateSplit:
    """Split a net reversible rate into positive and negative laws."""

    split = _split_reversible_rate(rate_expression)
    if split is None:
        return ReversibleRateSplit(False, rate_expression, "0")
    return ReversibleRateSplit(True, split[0], split[1])


def _find_top_level_division(expression: str) -> int:
    """Return the first division outside parentheses, matching the reference writer."""

    depth = 0
    for index, character in enumerate(expression):
        if character in "([":
            depth += 1
        elif character in ")]":
            depth -= 1
        elif character == "/" and depth == 0:
            return index
    return -1


def _has_denominator_issue(neutralized_rate: str, reactant_ids: Sequence[str]) -> bool:
    """Detect saturation-like denominators after reactant neutralization.

    The Playground writer's ``split_rxn`` fallback protects a reversible rule
    when neutralizing a reactant would turn a denominator such as ``Km + A``
    into ``Km + 1``.  Removing that factor would change the rate law, so the
    complete net expression must remain on an irreversible functional rule.
    """

    normalized = neutralized_rate
    for species_id in reactant_ids:
        name = standardize_name(species_id)
        normalized = re.sub(
            rf"_c_{re.escape(name)}\(\)", "1", normalized, flags=re.IGNORECASE
        )
        normalized = re.sub(
            rf"\b{re.escape(name)}_amt\b", "1", normalized, flags=re.IGNORECASE
        )
        normalized = re.sub(
            rf"\b{re.escape(name)}\b", "1", normalized, flags=re.IGNORECASE
        )

    division_index = _find_top_level_division(normalized)
    if division_index < 0:
        return False
    denominator = normalized[division_index + 1 :].strip()
    if "+" not in denominator:
        return False
    return bool(
        re.search(r"[\(+]\s*1\s*[+\)]", denominator)
        or re.search(r"[\(+]\s*1\s*$", denominator)
    )


def _numeric_parameter_value(value: object) -> float:
    if isinstance(value, Mapping):
        value = value.get("value", value.get("size"))
    else:
        value = getattr(value, "value", value)
    try:
        return float(value)
    except (TypeError, ValueError):
        return float("nan")


def _safe_numeric_expression(
    expression: str, variables: Mapping[str, float]
) -> Optional[float]:
    """Evaluate the bounded arithmetic subset used by source mass-action checks."""

    normalized = str(expression or "")
    normalized = normalized.replace("^", "**")
    normalized = normalized.replace("&&", " and ").replace("||", " or ")
    normalized = _RE_MATH_IF.sub("if_(", normalized)
    eval_variables: Dict[str, float] = dict(variables)
    # Protect case-variant SBML identifiers like True/False/TRUE/FALSE in
    # ``variables`` before substituting MathML boolean literals and before
    # Python's ``ast.parse`` turns ``True``/``False`` into ``ast.Constant``.
    for py_kw in ("True", "False"):
        if py_kw in eval_variables:
            alias = f"__sbml_bool_var_{py_kw}__"
            eval_variables[alias] = eval_variables[py_kw]
            normalized = re.sub(rf"\b{py_kw}\b", alias, normalized)
    normalized = _RE_MATH_TRUE.sub(
        lambda m: m.group(0) if m.group(0) in eval_variables else "1", normalized
    )
    normalized = _RE_MATH_FALSE.sub(
        lambda m: m.group(0) if m.group(0) in eval_variables else "0", normalized
    )
    normalized = _RE_MATH_NOT.sub(" not ", normalized)
    try:
        tree = ast.parse(normalized, mode="eval")
    except SyntaxError:
        return None

    def _eval_required_builtin(name: str, a: float, b: float) -> float:
        value = evaluate_math_builtin(name, [a, b])
        if value is None:
            raise ValueError(f"undefined {name}({a}, {b})")
        return value

    functions = {
        "abs": abs,
        "acos": math.acos,
        "asin": math.asin,
        "atan": math.atan,
        "ceil": math.ceil,
        "cos": math.cos,
        "cosh": math.cosh,
        "exp": math.exp,
        "floor": math.floor,
        "ln": math.log,
        "log": math.log10,
        "log10": math.log10,
        "max": max,
        "min": min,
        "pow": pow,
        "quotient": lambda a, b: _eval_required_builtin("quotient", a, b),
        "rem": lambda a, b: _eval_required_builtin("rem", a, b),
        "rint": lambda x: (
            x
            if not math.isfinite(x)
            else (
                (float(math.floor(x)) + 1.0)
                if (x - float(math.floor(x))) >= 0.5
                else float(math.floor(x))
            )
        ),
        "sin": math.sin,
        "sinh": math.sinh,
        "sqrt": math.sqrt,
        "tan": math.tan,
        "tanh": math.tanh,
    }

    def evaluate(node: ast.AST) -> float:
        if isinstance(node, ast.Expression):
            return evaluate(node.body)
        if isinstance(node, ast.Constant) and isinstance(node.value, (int, float)):
            return float(node.value)
        if isinstance(node, ast.Name):
            if node.id not in eval_variables:
                raise ValueError(node.id)
            return float(eval_variables[node.id])
        if isinstance(node, ast.UnaryOp):
            operand = evaluate(node.operand)
            if isinstance(node.op, ast.UAdd):
                return operand
            if isinstance(node.op, ast.USub):
                return -operand
            if isinstance(node.op, ast.Not):
                return float(not operand)
            raise ValueError(type(node.op).__name__)
        if isinstance(node, ast.BinOp):
            left = evaluate(node.left)
            right = evaluate(node.right)
            if isinstance(node.op, ast.Add):
                return left + right
            if isinstance(node.op, ast.Sub):
                return left - right
            if isinstance(node.op, ast.Mult):
                return left * right
            if isinstance(node.op, ast.Div):
                return left / right
            if isinstance(node.op, ast.Mod):
                if right == 0.0:
                    raise ZeroDivisionError("modulo by zero")
                return math.fmod(left, right)
            if isinstance(node.op, ast.Pow):
                return left**right
            raise ValueError(type(node.op).__name__)
        if isinstance(node, ast.BoolOp):
            if isinstance(node.op, ast.And):
                for value in node.values:
                    if not evaluate(value):
                        return 0.0
                return 1.0
            if isinstance(node.op, ast.Or):
                for value in node.values:
                    if evaluate(value):
                        return 1.0
                return 0.0
            raise ValueError(type(node.op).__name__)
        if isinstance(node, ast.Compare):
            left = evaluate(node.left)
            for operator, comparator in zip(node.ops, node.comparators):
                right = evaluate(comparator)
                if isinstance(operator, ast.Gt):
                    passed = left > right
                elif isinstance(operator, ast.GtE):
                    passed = left >= right
                elif isinstance(operator, ast.Lt):
                    passed = left < right
                elif isinstance(operator, ast.LtE):
                    passed = left <= right
                elif isinstance(operator, ast.Eq):
                    passed = left == right
                elif isinstance(operator, ast.NotEq):
                    passed = left != right
                else:
                    raise ValueError(type(operator).__name__)
                if not passed:
                    return 0.0
                left = right
            return 1.0
        if isinstance(node, ast.Call) and isinstance(node.func, ast.Name):
            name = node.func.id
            if name == "time":
                if node.args:
                    raise ValueError("time arguments")
                return 0.0
            if name == "if_":
                if len(node.args) != 3:
                    raise ValueError("if arguments")
                return evaluate(
                    node.args[1] if evaluate(node.args[0]) else node.args[2]
                )
            function = functions.get(name)
            if function is None or node.keywords:
                raise ValueError(name)
            return float(function(*(evaluate(argument) for argument in node.args)))
        raise ValueError(type(node).__name__)

    try:
        result = evaluate(tree)
    except (ArithmeticError, TypeError, ValueError, OverflowError):
        return None
    if isinstance(result, complex):
        return None
    return result if math.isfinite(result) else None


def _contains_static_zero_divisor(expression: str) -> bool:
    """Detect a literal arithmetic division by zero in an SBML expression."""

    text = str(expression or "")
    numeric_only = re.compile(r"[0-9eE+*/^().\s-]+")
    for match in re.finditer(r"/", text):
        index = match.end()
        while index < len(text) and text[index].isspace():
            index += 1
        if index >= len(text):
            continue
        start = index
        if text[index] == "(":
            depth = 0
            while index < len(text):
                if text[index] == "(":
                    depth += 1
                elif text[index] == ")":
                    depth -= 1
                    if depth == 0:
                        index += 1
                        break
                index += 1
            divisor = text[start:index]
        else:
            number = re.match(
                r"[+-]?(?:\d+(?:\.\d*)?|\.\d+)(?:[eE][+-]?\d+)?", text[index:]
            )
            if number is None:
                continue
            index += number.end()
            divisor = text[start:index]
        if not numeric_only.fullmatch(divisor):
            continue
        if _safe_numeric_expression(divisor, {}) == 0.0:
            return True
    return False


_MASS_ACTION_CONC_RE = re.compile(r"_c_([A-Za-z0-9_]+)\s*\(\s*\)", re.IGNORECASE)
_MASS_ACTION_AMT_RE = re.compile(r"\b([A-Za-z0-9_]+)_amt\b", re.IGNORECASE)
_MASS_ACTION_CALL_RE = re.compile(r"\b([A-Za-z_][A-Za-z0-9_]*)\s*\(\s*\)")


def _rewrite_mass_action_symbols(
    expression: str,
    species_to_compartment: Mapping[str, str],
    compartments: Optional[Mapping[str, object]] = None,
    assignment_rule_variables: Iterable[str] = (),
    protected_names: Optional[Set[str]] = None,
) -> str:
    result = str(expression or "")
    if not result:
        return result
    if species_to_compartment:
        lower_result = result.lower()
        has_conc = "_c_" in lower_result
        has_amt = "_amt" in lower_result
        if has_conc or has_amt:
            species_names = {
                standardize_name(str(species_id)): str(compartment_id or "")
                for species_id, compartment_id in species_to_compartment.items()
            }
            ordered = sorted(
                species_names.items(), key=lambda item: (-len(item[0]), item[0])
            )
            if has_conc:
                conc_map: Dict[str, str] = {}
                for name, compartment_id in ordered:
                    key = name.lower()
                    if key not in conc_map:
                        conc_map[key] = (
                            f"({name} / __compartment_{standardize_name(compartment_id)}__)"
                            if compartment_id
                            else name
                        )
                result = _MASS_ACTION_CONC_RE.sub(
                    lambda m: conc_map.get(m.group(1).lower(), m.group(0)), result
                )
            if has_amt:
                protected_lower = {name.lower() for name in (protected_names or ())}
                protected_lower.update(name.lower() for name in species_names)
                amt_map: Dict[str, str] = {}
                for name, _ in ordered:
                    if f"{name}_amt".lower() not in protected_lower:
                        amt_map.setdefault(name.lower(), name)
                result = _MASS_ACTION_AMT_RE.sub(
                    lambda m: (
                        m.group(0)
                        if m.group(0).lower() in protected_lower
                        else amt_map.get(m.group(1).lower(), m.group(0))
                    ),
                    result,
                )
    if "(" in result and assignment_rule_variables:
        var_set = {standardize_name(str(value)) for value in assignment_rule_variables}
        if var_set:
            result = _MASS_ACTION_CALL_RE.sub(
                lambda m: m.group(1) if m.group(1) in var_set else m.group(0), result
            )
    return result


def _ast_is_number(node: ast.AST) -> bool:
    return (
        isinstance(node, ast.Constant)
        and isinstance(node.value, (int, float))
        and not isinstance(node.value, bool)
    )


def _ast_is_const(node: ast.AST, target: float) -> bool:
    return _ast_is_number(node) and node.value == target


def _ast_num(value: object) -> ast.Constant:
    if isinstance(value, float) and value.is_integer() and abs(value) < 1e15:
        return ast.Constant(value=int(value))
    return ast.Constant(value=value)


def _ast_neg(node: ast.expr) -> ast.expr:
    if _ast_is_number(node):
        return _ast_num(-node.value)
    if isinstance(node, ast.UnaryOp) and isinstance(node.op, ast.USub):
        return node.operand
    return ast.UnaryOp(op=ast.USub(), operand=node)


def _ast_add(left: ast.expr, right: ast.expr) -> ast.expr:
    if _ast_is_const(left, 0):
        return right
    if _ast_is_const(right, 0):
        return left
    if _ast_is_number(left) and _ast_is_number(right):
        return _ast_num(left.value + right.value)
    if isinstance(right, ast.UnaryOp) and isinstance(right.op, ast.USub):
        return ast.BinOp(left=left, op=ast.Sub(), right=right.operand)
    return ast.BinOp(left=left, op=ast.Add(), right=right)


def _ast_mul(left: ast.expr, right: ast.expr) -> ast.expr:
    if _ast_is_const(left, 0) or _ast_is_const(right, 0):
        return ast.Constant(value=0)
    if _ast_is_const(left, 1):
        return right
    if _ast_is_const(right, 1):
        return left
    if _ast_is_const(left, -1):
        return _ast_neg(right)
    if _ast_is_const(right, -1):
        return _ast_neg(left)
    if _ast_is_number(left) and _ast_is_number(right):
        return _ast_num(left.value * right.value)
    return ast.BinOp(left=left, op=ast.Mult(), right=right)


def _ast_div(left: ast.expr, right: ast.expr) -> ast.expr:
    if _ast_is_const(left, 0):
        return ast.Constant(value=0)
    if _ast_is_const(right, 1):
        return left
    if _ast_is_const(right, -1):
        return _ast_neg(left)
    return ast.BinOp(left=left, op=ast.Div(), right=right)


def _ast_pow(base: ast.expr, exp: ast.expr) -> ast.expr:
    if _ast_is_const(exp, 1):
        return base
    if _ast_is_const(exp, 0):
        return ast.Constant(value=1)
    return ast.BinOp(left=base, op=ast.Pow(), right=exp)


def _ast_literal_int(node: ast.AST) -> Optional[int]:
    """Return an exact integer only for a pure literal numeric expression."""

    def eval_literal(current: ast.AST) -> Optional[float]:
        if _ast_is_number(current):
            return float(current.value)
        if isinstance(current, ast.UnaryOp):
            operand = eval_literal(current.operand)
            if operand is None:
                return None
            if isinstance(current.op, ast.UAdd):
                return operand
            if isinstance(current.op, ast.USub):
                return -operand
            return None
        if isinstance(current, ast.BinOp):
            left = eval_literal(current.left)
            right = eval_literal(current.right)
            if left is None or right is None:
                return None
            if isinstance(current.op, ast.Add):
                return left + right
            if isinstance(current.op, ast.Sub):
                return left - right
            if isinstance(current.op, ast.Mult):
                return left * right
            if isinstance(current.op, ast.Div):
                return None if right == 0 else left / right
            if isinstance(current.op, ast.Pow):
                if abs(right) > 20:
                    return None
                return left**right
            return None
        return None

    value = eval_literal(node)
    if value is None or not math.isfinite(value) or not value.is_integer():
        return None
    return int(value)


def _scale_ast_by_volume(
    expr: ast.expr, vol_exp: int, vol_name: Optional[str]
) -> ast.expr:
    if vol_exp == 0 or not vol_name:
        return expr
    vol_node: ast.expr = ast.Name(id=vol_name, ctx=ast.Load())
    if vol_exp != 1:
        vol_node = _ast_pow(vol_node, ast.Constant(value=vol_exp))
    return _ast_mul(expr, vol_node)


def _poly_add_term(
    target: Dict[Tuple[Tuple[str, int], ...], Tuple[ast.expr, int]],
    monomial: Tuple[Tuple[str, int], ...],
    coeff: ast.expr,
    vol_exp: int,
    rxn_vol_name: Optional[str],
) -> None:
    if _ast_is_const(coeff, 0):
        return
    existing = target.get(monomial)
    if existing is None:
        target[monomial] = (coeff, vol_exp)
        return
    prev_coeff, prev_vol = existing
    if prev_vol == vol_exp:
        combined = _ast_add(prev_coeff, coeff)
        common_vol = prev_vol
    else:
        common_vol = min(prev_vol, vol_exp)
        scaled_prev = _scale_ast_by_volume(
            prev_coeff, prev_vol - common_vol, rxn_vol_name
        )
        scaled_new = _scale_ast_by_volume(coeff, vol_exp - common_vol, rxn_vol_name)
        combined = _ast_add(scaled_prev, scaled_new)
    if _ast_is_const(combined, 0):
        target.pop(monomial, None)
    else:
        target[monomial] = (combined, common_vol)


def _poly_mul(
    left: Dict[Tuple[Tuple[str, int], ...], Tuple[ast.expr, int]],
    right: Dict[Tuple[Tuple[str, int], ...], Tuple[ast.expr, int]],
    rxn_vol_name: Optional[str],
    max_terms: int = 64,
) -> Optional[Dict[Tuple[Tuple[str, int], ...], Tuple[ast.expr, int]]]:
    if not left or not right:
        return {}
    if len(left) * len(right) > max_terms:
        return None
    result: Dict[Tuple[Tuple[str, int], ...], Tuple[ast.expr, int]] = {}
    for m_left, (c_left, v_left) in left.items():
        for m_right, (c_right, v_right) in right.items():
            if not m_left:
                merged = m_right
            elif not m_right:
                merged = m_left
            else:
                counts: Dict[str, int] = dict(m_left)
                for var, exp in m_right:
                    counts[var] = counts.get(var, 0) + exp
                merged = tuple(sorted(counts.items()))
            _poly_add_term(
                result,
                merged,
                _ast_mul(c_left, c_right),
                v_left + v_right,
                rxn_vol_name,
            )
            if len(result) > max_terms:
                return None
    return result


def _parse_expr_to_poly(
    expression: str,
    *,
    state_vars: Set[str],
    amt_token_to_var: Mapping[str, str] = (),  # type: ignore[assignment]
    conc_call_to_var_comp: Mapping[str, Tuple[str, str]] = (),  # type: ignore[assignment]
    rxn_comp_id: str = "",
    rxn_vol_name: Optional[str] = None,
    max_terms: int = 64,
) -> Optional[Dict[Tuple[Tuple[str, int], ...], Tuple[ast.expr, int]]]:
    """Expand an arithmetic expression into an exact polynomial over state variables.

    Returns a mapping ``monomial -> (coeff_ast, rxn_vol_exp)`` representing
    ``sum(coeff_ast * rxn_vol**rxn_vol_exp * prod(var**exp))``.  Returns ``None``
    whenever the expression is not algebraically a polynomial in ``state_vars``
    (for example rational denominators depending on species, transcendental
    functions of species, or non-integer/symbolic exponents of species).
    """

    normalized = str(expression or "").replace("^", "**")
    if not normalized.strip():
        return None
    try:
        tree = ast.parse(normalized, mode="eval").body
    except SyntaxError:
        return None

    amt_map = dict(amt_token_to_var) if amt_token_to_var else {}
    conc_map = dict(conc_call_to_var_comp) if conc_call_to_var_comp else {}

    def contains_state(node: ast.AST) -> bool:
        for child in ast.walk(node):
            if isinstance(child, ast.Name):
                if child.id in state_vars or child.id in amt_map:
                    return True
            elif isinstance(child, ast.Call) and isinstance(child.func, ast.Name):
                fname = child.func.id
                if fname.lower() in conc_map or fname in state_vars:
                    return True
        return False

    def walk(
        node: ast.AST,
    ) -> Optional[Dict[Tuple[Tuple[str, int], ...], Tuple[ast.expr, int]]]:
        if _ast_is_number(node):
            if node.value == 0:
                return {}
            return {(): (node, 0)}  # type: ignore[dict-item]
        if isinstance(node, ast.Name):
            if rxn_vol_name and node.id == rxn_vol_name:
                return {(): (ast.Constant(value=1), 1)}
            if node.id in amt_map:
                return {((amt_map[node.id], 1),): (ast.Constant(value=1), 0)}
            if node.id in state_vars:
                return {((node.id, 1),): (ast.Constant(value=1), 0)}
            return {(): (node, 0)}
        if isinstance(node, ast.Call):
            if isinstance(node.func, ast.Name) and not node.keywords:
                fname = node.func.id
                if not node.args and fname.lower() in conc_map:
                    var, comp_id = conc_map[fname.lower()]
                    if (
                        comp_id
                        and rxn_comp_id
                        and comp_id == rxn_comp_id
                        and rxn_vol_name
                    ):
                        return {((var, 1),): (ast.Constant(value=1), -1)}
                    if comp_id:
                        comp_vol = ast.Name(
                            id=f"__compartment_{standardize_name(comp_id)}__",
                            ctx=ast.Load(),
                        )
                        return {
                            ((var, 1),): (
                                ast.BinOp(
                                    left=ast.Constant(value=1),
                                    op=ast.Div(),
                                    right=comp_vol,
                                ),
                                0,
                            )
                        }
                    return {((var, 1),): (ast.Constant(value=1), 0)}
                if fname == "pow" and len(node.args) == 2:
                    return walk_pow(node.args[0], node.args[1], node)
                if not node.args and fname in state_vars:
                    return {((fname, 1),): (ast.Constant(value=1), 0)}
            if contains_state(node):
                return None
            return {(): (node, 0)}
        if isinstance(node, ast.UnaryOp):
            if isinstance(node.op, ast.UAdd):
                return walk(node.operand)
            if isinstance(node.op, ast.USub):
                sub = walk(node.operand)
                if sub is None:
                    return None
                return {m: (_ast_neg(c), v) for m, (c, v) in sub.items()}
            return None if contains_state(node) else {(): (node, 0)}
        if isinstance(node, ast.BinOp):
            if isinstance(node.op, (ast.Add, ast.Sub)):
                left = walk(node.left)
                right = walk(node.right)
                if left is None or right is None:
                    return None
                result: Dict[Tuple[Tuple[str, int], ...], Tuple[ast.expr, int]] = dict(
                    left
                )
                is_sub = isinstance(node.op, ast.Sub)
                for m, (c, v) in right.items():
                    _poly_add_term(
                        result,
                        m,
                        _ast_neg(c) if is_sub else c,
                        v,
                        rxn_vol_name,
                    )
                    if len(result) > max_terms:
                        return None
                return result
            if isinstance(node.op, ast.Mult):
                left = walk(node.left)
                right = walk(node.right)
                if left is None or right is None:
                    return None
                return _poly_mul(left, right, rxn_vol_name, max_terms=max_terms)
            if isinstance(node.op, ast.Div):
                left = walk(node.left)
                right = walk(node.right)
                if left is None or right is None or len(right) != 1:
                    return None
                m_right, (c_right, v_right) = next(iter(right.items()))
                if m_right != ():
                    return None
                return {
                    m: (_ast_div(c_left, c_right), v_left - v_right)
                    for m, (c_left, v_left) in left.items()
                }
            if isinstance(node.op, ast.Pow):
                return walk_pow(node.left, node.right, node)
            return None
        return None

    def walk_pow(
        base_node: ast.expr, exp_node: ast.expr, orig_node: ast.expr
    ) -> Optional[Dict[Tuple[Tuple[str, int], ...], Tuple[ast.expr, int]]]:
        p_base = walk(base_node)
        p_exp = walk(exp_node)
        if p_base is None or p_exp is None:
            return None
        if any(m != () for m in p_exp):
            return None
        base_has_state = any(m != () for m in p_base)
        if not base_has_state:
            int_exp = _ast_literal_int(exp_node)
            if int_exp is not None and len(p_base) == 1 and () in p_base:
                c_base, v_base = p_base[()]
                if _ast_is_const(c_base, 1):
                    return {(): (ast.Constant(value=1), v_base * int_exp)}
                if v_base != 0:
                    return {(): (_ast_pow(c_base, exp_node), v_base * int_exp)}
            return {(): (orig_node, 0)}
        int_exp = _ast_literal_int(exp_node)
        if int_exp is None or int_exp < 0 or int_exp > 6:
            return None
        if int_exp == 0:
            return {(): (ast.Constant(value=1), 0)}
        acc = p_base
        for _ in range(int_exp - 1):
            acc = _poly_mul(acc, p_base, rxn_vol_name, max_terms=max_terms)  # type: ignore[assignment]
            if acc is None:
                return None
        return acc

    return walk(tree)


def _extract_symbolic_mass_action_rate(
    converted_full: str,
    reaction: SBMLReaction,
    model: SBMLModel,
    reactants: Sequence[str],
    *,
    species_map: Mapping[str, str],
    product_counts: Mapping[str, int],
    reactant_structures: Optional[Mapping[str, Species]],
    product_structures: Optional[Mapping[str, Species]],
    assignment_rule_variables: Set[str],
    rate_rule_variables: Optional[Set[str]] = None,
    reserved_amt_names: Optional[Set[str]] = None,
) -> Tuple[Optional[str], bool]:
    """Symbolically classify and factor an elementary SBML mass-action law.

    Returns ``(rate_expr, is_negative_mass_action)``.
    - ``(rate_expr, False)`` when ``converted_full`` is algebraically equivalent
      to a non-negative elementary mass-action law over ``reactants``, preserving
      symbolic parameters and exact compartment-volume scaling.
    - ``(None, True)`` when ``converted_full`` is algebraically a mass-action
      monomial over ``reactants`` whose coefficient evaluates negative at source
      parameter defaults (the caller must preserve the complete signed flux as
      ``TotalRate`` rather than stripping reactant factors).
    - ``(None, False)`` when elementary equivalence cannot be established.
    """

    if not reactants:
        return None, False
    if any(species_id not in model.species for species_id in reactants):
        return None, False

    reactant_comp_ids = {
        model.species[species_id].compartment
        for species_id in reactants
        if model.species[species_id].compartment
    }
    if len(reactant_comp_ids) > 1:
        return None, False

    rxn_comp_id = _reaction_compartment_id(reaction, model)
    rxn_vol_name = (
        f"__compartment_{standardize_name(rxn_comp_id)}__" if rxn_comp_id else None
    )

    amt_collisions = _amt_collision_names(
        reserved_amt_names,
        species_map,
        model.parameters,
        model.compartments,
        assignment_rule_variables,
        rate_rule_variables,
    )
    state_vars: Set[str] = set()
    amt_token_to_var: Dict[str, str] = {}
    conc_call_to_var_comp: Dict[str, Tuple[str, str]] = {}
    for species_id, species in model.species.items():
        std = standardize_name(species_id)
        var = f"__sp_{std}"
        state_vars.add(var)
        amt_name = f"{std}_amt"
        amt_token = std if amt_name in amt_collisions else amt_name
        amt_token_to_var[amt_token] = var
        conc_call_to_var_comp[f"_c_{std.lower()}"] = (
            var,
            str(getattr(species, "compartment", "") or ""),
        )
        if species_id in assignment_rule_variables or std in assignment_rule_variables:
            state_vars.add(std)

    poly = _parse_expr_to_poly(
        converted_full,
        state_vars=state_vars,
        amt_token_to_var=amt_token_to_var,
        conc_call_to_var_comp=conc_call_to_var_comp,
        rxn_comp_id=rxn_comp_id,
        rxn_vol_name=rxn_vol_name,
    )
    if poly is None:
        return None, False

    counts: "OrderedDict[str, int]" = OrderedDict()
    for species_id in reactants:
        counts[species_id] = counts.get(species_id, 0) + 1
    target_counts: Dict[str, int] = {}
    sym_factor = 1
    for species_id, stoichiometry in counts.items():
        var = f"__sp_{standardize_name(species_id)}"
        target_counts[var] = target_counts.get(var, 0) + stoichiometry
        if stoichiometry > 1:
            sym_factor *= _bngl_reactant_symmetry_factorial(
                species_id,
                stoichiometry,
                product_counts,
                reactant_structures,
                product_structures,
            )
    target_monomial = tuple(sorted(target_counts.items()))

    if not poly:
        return "0", False
    if len(poly) != 1 or target_monomial not in poly:
        return None, False

    coeff_ast, vol_exp = poly[target_monomial]
    if sym_factor != 1:
        coeff_ast = _ast_mul(ast.Constant(value=sym_factor), coeff_ast)
    net_vol_exp = (vol_exp + (len(reactants) - 1)) if rxn_vol_name else 0

    coeff_expr = ast.unparse(coeff_ast)
    eval_context: Dict[str, float] = {"__Avogadro__": 1.0}
    for parameter_id, parameter in model.parameters.items():
        if parameter_id in assignment_rule_variables:
            continue
        value = _numeric_parameter_value(parameter)
        eval_context[str(parameter_id)] = value
        eval_context[standardize_name(str(parameter_id))] = value
    for compartment_id, compartment in model.compartments.items():
        size = _numeric_parameter_value(getattr(compartment, "size", compartment))
        name = standardize_name(str(compartment_id))
        eval_context[f"__compartment_{name}__"] = size
        eval_context[name] = size

    numeric_coeff = _safe_numeric_expression(coeff_expr, eval_context)
    if numeric_coeff is not None and numeric_coeff < 0:
        return None, True

    if net_vol_exp == 0 or not rxn_vol_name:
        return coeff_expr, False
    return f"({coeff_expr}) * ({rxn_vol_name})**{net_vol_exp}", False


def check_mass_action(
    rate_expression: str,
    divisor_expression: str,
    volume_expression: str,
    parameter_dict: Mapping[str, object],
    compartments: Mapping[str, object],
    species_to_compartment: Mapping[str, str],
    assignment_rule_variables: Optional[Set[str]] = None,
    reaction_order: Optional[int] = None,
) -> Optional[float]:
    """Algebraically check whether a processed rate is a constant mass-action law.

    Normalizes amount and concentration operands, expands the rate and
    stoichiometric divisor as exact polynomials in all species and
    assignment rule variables, and accepts only an exact monomial match whose
    quotient is algebraically free of every state variable.  ``reaction_order``
    is the number of concentration-valued reactant operands to normalize; it
    defaults to one for compatibility with the public helper's historical
    first-order contract.
    """

    assignment_rule_variables = assignment_rule_variables or set()
    protected_names = {standardize_name(str(k)) for k in parameter_dict}
    rate = _rewrite_mass_action_symbols(
        rate_expression,
        species_to_compartment,
        compartments,
        assignment_rule_variables,
        protected_names=protected_names,
    )
    divisor = _rewrite_mass_action_symbols(
        divisor_expression,
        species_to_compartment,
        compartments,
        assignment_rule_variables,
        protected_names=protected_names,
    )
    volume = _rewrite_mass_action_symbols(
        volume_expression,
        species_to_compartment,
        compartments,
        assignment_rule_variables,
        protected_names=protected_names,
    )
    base: Dict[str, float] = {"__Avogadro__": 1.0}
    for parameter_id, parameter in parameter_dict.items():
        value = _numeric_parameter_value(parameter)
        base[str(parameter_id)] = value
        base[standardize_name(str(parameter_id))] = value
    for compartment_id, compartment in compartments.items():
        size = _numeric_parameter_value(getattr(compartment, "size", compartment))
        name = standardize_name(str(compartment_id))
        base[f"__compartment_{name}__"] = size
        base[name] = size

    state_vars = {
        standardize_name(str(species_id)) for species_id in species_to_compartment
    } | {standardize_name(str(value)) for value in assignment_rule_variables}

    volume_power = max(0, int(reaction_order if reaction_order is not None else 1))
    volume_factor = f"({volume})**{volume_power}" if volume_power else "1"

    p_rate = _parse_expr_to_poly(rate, state_vars=state_vars)
    p_divisor = _parse_expr_to_poly(divisor, state_vars=state_vars)
    if p_rate is None or p_divisor is None or len(p_divisor) != 1:
        return None
    m_div, (c_div, _) = next(iter(p_divisor.items()))
    if not p_rate:
        return 0.0
    if len(p_rate) != 1 or m_div not in p_rate:
        return None
    c_rate, _ = p_rate[m_div]
    quotient_expr = (
        f"({ast.unparse(c_rate)}) * ({volume_factor}) / ({ast.unparse(c_div)})"
    )
    value = _safe_numeric_expression(quotient_expr, base)
    if value is None:
        return None
    return float(format(value, ".15g"))


def _prepared_kinetic_math(
    reaction: SBMLReaction,
    model: SBMLModel,
    replace_loc_params: bool = True,
    reaction_id: Optional[str] = None,
    feature_count_overrides: Optional[Mapping[Tuple[str, str], int]] = None,
) -> str:
    """Inline functions and substitute reaction-local parameters once."""

    math_expression = extend_function(
        get_kinetic_math(reaction.kinetic_law),
        {},
        model.function_definitions,
    )
    resolved_reaction_id = reaction_id or getattr(reaction, "id", "") or ""

    def _emit_sum_for(species_id: str, compartment_override: str = "") -> str:
        if model.multi_executable and model.multi_species_patterns.get(species_id):
            observable = f"__multi_sum_{standardize_name(species_id)}"
            species = model.species.get(species_id)
            if species is not None and not species.has_only_substance_units:
                compartment_id = compartment_override or species.compartment
                if compartment_id and compartment_id in model.compartments:
                    volume = _current_compartment_size_expression(compartment_id, model)
                    return f"({observable} / {volume})"
                _record_import_warning(
                    model,
                    f"Multi sum representation for concentration species "
                    f'"{species_id}" has no executable compartment size.',
                    category="package:multi",
                    severity="dropped",
                )
                return standardize_name(species_id)
            return observable
        _record_import_warning(
            model,
            f'Multi sum representation for species "{species_id}" could not be '
            "lowered to a BNGL pattern observable.",
            category="package:multi",
            severity="dropped",
        )
        return standardize_name(species_id)

    def replace_sum(match: re.Match[str]) -> str:
        return _emit_sum_for(match.group(1))

    def replace_sumref(match: re.Match[str]) -> str:
        sref_id = match.group(1)
        species_id = match.group(2)
        sref_entry = (getattr(model, "multi_species_ref_observables", {}) or {}).get(
            (resolved_reaction_id, sref_id)
        )
        if sref_entry is not None:
            ref_sp, ref_comp = sref_entry
            obs = (
                f"__multi_sref_{standardize_name(resolved_reaction_id)}_"
                f"{standardize_name(sref_id)}"
            )
            species = model.species.get(ref_sp)
            if species is not None and not species.has_only_substance_units:
                if ref_comp and ref_comp in model.compartments:
                    volume = _current_compartment_size_expression(ref_comp, model)
                    return f"({obs} / {volume})"
            return obs
        return _emit_sum_for(species_id)

    def replace_numeric(match: re.Match[str]) -> str:
        value_id = match.group(1)
        parameter_id = model.multi_numeric_values.get(value_id)
        if parameter_id:
            return standardize_name(parameter_id)
        _record_import_warning(
            model,
            f'Multi numericValue "{value_id}" has no referenced parameter.',
            category="package:multi",
            severity="dropped",
        )
        return standardize_name(value_id)

    def replace_numref(match: re.Match[str]) -> str:
        value_id = match.group(2)
        parameter_id = model.multi_numeric_values.get(value_id)
        if parameter_id:
            return standardize_name(parameter_id)
        _record_import_warning(
            model,
            f'Multi numericValue "{value_id}" has no referenced parameter.',
            category="package:multi",
            severity="dropped",
        )
        return standardize_name(value_id)

    def replace_sref(match: re.Match[str]) -> str:
        sref_id = match.group(1)
        content = match.group(2)
        if feature_count_overrides and (sref_id, content) in feature_count_overrides:
            return str(feature_count_overrides[(sref_id, content)])
        fc_spec = (getattr(model, "multi_feature_count_specs", {}) or {}).get(
            (resolved_reaction_id, sref_id, content)
        )
        if fc_spec is not None:
            if fc_spec.get("fixed_count") is not None:
                return str(fc_spec["fixed_count"])
            variant_counts = fc_spec.get("variant_counts") or []
            if variant_counts:
                return str(variant_counts[0])
            return str(fc_spec.get("occur", 1))
        sref_entry = (getattr(model, "multi_species_ref_observables", {}) or {}).get(
            (resolved_reaction_id, sref_id)
        )
        if sref_entry is not None:
            ref_sp, ref_comp = sref_entry
            obs = (
                f"__multi_sref_{standardize_name(resolved_reaction_id)}_"
                f"{standardize_name(sref_id)}"
            )
            species = model.species.get(ref_sp)
            if species is not None and not species.has_only_substance_units:
                if ref_comp and ref_comp in model.compartments:
                    volume = _current_compartment_size_expression(ref_comp, model)
                    return f"({obs} / {volume})"
            return obs
        return content

    math_expression = _MULTI_SUMREF_TOKEN.sub(replace_sumref, math_expression)
    math_expression = _MULTI_SUM_TOKEN.sub(replace_sum, math_expression)
    math_expression = _MULTI_NUMREF_TOKEN.sub(replace_numref, math_expression)
    math_expression = _MULTI_NUMERIC_TOKEN.sub(replace_numeric, math_expression)
    math_expression = _MULTI_SREF_TOKEN.sub(replace_sref, math_expression)
    kinetic_law = reaction.kinetic_law
    local_parameters = (
        kinetic_law.get("localParameters", [])
        if isinstance(kinetic_law, Mapping)
        else getattr(kinetic_law, "local_parameters", [])
    )
    local_parameter_ids: Set[str] = set()
    for parameter in local_parameters or []:
        parameter_id = getattr(parameter, "id", None)
        if parameter_id is None and isinstance(parameter, Mapping):
            parameter_id = parameter.get("id")
        parameter_value = getattr(parameter, "value", None)
        if parameter_value is None and isinstance(parameter, Mapping):
            parameter_value = parameter.get("value")
        if parameter_id:
            local_parameter_ids.add(str(parameter_id))
            replacement = (
                _curated_parameter_value(model, str(parameter_id), parameter_value)
                if replace_loc_params
                else standardize_name(f"{reaction_id or reaction.id}_{parameter_id}")
            )
            math_expression = re.sub(
                rf"\b{re.escape(str(parameter_id))}\b",
                replacement,
                math_expression,
            )

    # In SBML Level 3 a speciesReference id is a reaction-scoped stoichiometry
    # symbol.  It is not a global BNGL parameter.  Substitute its fixed value
    # in the kinetic law when no same-named local parameter shadows it; this
    # covers the suite's stoichiometry-reference cases without leaking a
    # reaction-local identifier into the generated model.
    for reference in [*reaction.reactants, *reaction.products]:
        reference_id = getattr(reference, "id", None)
        if reference_id is None and isinstance(reference, Mapping):
            reference_id = reference.get("id")
        if not reference_id or str(reference_id) in local_parameter_ids:
            continue
        stoichiometry = getattr(reference, "stoichiometry", None)
        if stoichiometry is None and isinstance(reference, Mapping):
            stoichiometry = reference.get("stoichiometry", 1)
        if getattr(reference, "variable_stoichiometry", False):
            dynamic_expression = _dynamic_species_reference_expression(
                reference, model, reaction_id or reaction.id
            )
            if dynamic_expression is None:
                _record_import_warning(
                    model,
                    f'Reaction "{reaction_id or reaction.id}" references variable '
                    f'stoichiometry symbol "{reference_id}" without a lowerable '
                    "expression.",
                    category="stoichiometry",
                    severity="dropped",
                )
                continue
            math_expression = re.sub(
                rf"\b{re.escape(str(reference_id))}\b",
                f"({dynamic_expression})",
                math_expression,
            )
            continue
        value = _numeric_value(stoichiometry)
        if value is not None:
            math_expression = re.sub(
                rf"\b{re.escape(str(reference_id))}\b",
                _number(value),
                math_expression,
            )

    assignment_variables = {
        str(rule.variable)
        for rule in model.rules
        if rule.variable and getattr(rule, "type", "") in {"assignment", "rate"}
    }
    species_map = {
        alias: species_id
        for species_id in model.species
        for alias in (species_id, standardize_name(species_id))
    }
    species_assignment_targets = {
        standardize_name(variable)
        for variable in _lowerable_species_assignment_rules(model)
    }
    concentration_names = {
        standardize_name(species_id)
        for species_id, species in model.species.items()
        if (
            not species.has_only_substance_units
            and standardize_name(species_id) not in species_assignment_targets
        )
    }
    math_expression = _inline_reaction_fluxes(
        math_expression,
        model,
        assignment_variables,
        set(),
        concentration_names,
        species_map,
        replace_loc_params,
        exclude_reaction_id=reaction_id or reaction.id,
    )
    return math_expression


def _current_compartment_size_expression(compartment_id: str, model: SBMLModel) -> str:
    """Return the BNGL expression for a compartment's current size."""

    name = standardize_name(compartment_id)
    if any(
        rule.variable == compartment_id and rule.type == "rate" for rule in model.rules
    ):
        return _synthetic_amount_observable_name(name, _reserved_model_names(model))
    if any(
        rule.variable == compartment_id for rule in _assignment_rules_for_writer(model)
    ):
        return f"{name}()"
    return f"__compartment_{name}__"


def _dynamic_species_reference_expression(
    reference: object, model: SBMLModel, reaction_id: str
) -> Optional[str]:
    """Map a dynamic species-reference value into executable BNGL math."""

    expression = str(getattr(reference, "stoichiometry_math", "") or "").strip()
    reference_id = str(getattr(reference, "id", "") or "").strip()
    if not expression and reference_id:
        targets = {
            standardize_name(str(rule.variable))
            for rule in model.rules
            if rule.variable and rule.type in {"assignment", "rate"}
        }
        targets.update(
            standardize_name(str(assignment.variable))
            for event in model.events
            for assignment in event.assignments
            if getattr(assignment, "variable", None)
        )
        if standardize_name(reference_id) in targets:
            expression = reference_id
    if not expression:
        return None
    synthetic = SBMLReaction(
        id=f"{reaction_id}_stoichiometry",
        kinetic_law=SBMLKineticLaw(math=expression),
    )
    prepared = _prepared_kinetic_math(synthetic, model, replace_loc_params=False)
    return _rate_for_reaction(
        synthetic,
        model,
        reactant_ids=[],
        prepared_math=prepared,
        replace_loc_params=False,
    )


def _strip_compartment_rate_factors(
    expression: str,
    model: SBMLModel,
    reactants: Sequence[str],
    reaction_compartment: Optional[str] = None,
) -> str:
    """Return the elementary candidate without its reaction volume factor.

    This is used only as a classification candidate.  A complete SBML flux
    must retain its compartment geometry; the caller keeps the original
    expression whenever it is nonlinear or state-dependent.
    """

    result = str(expression or "")
    if not reactants:
        return result
    if not any(
        re.search(rf"\b{re.escape(standardize_name(species_id))}\b", result)
        for species_id in reactants
    ):
        return result
    target_compartment = None
    if reactants:
        reactant_compartments = {
            getattr(model.species.get(sid), "compartment", None)
            for sid in reactants
            if model.species.get(sid) is not None
            and getattr(model.species.get(sid), "compartment", None)
        }
        if len(reactant_compartments) == 1:
            target_compartment = next(iter(reactant_compartments))
    if not target_compartment:
        target_compartment = reaction_compartment
    if not target_compartment or target_compartment not in model.compartments:
        return result.strip() or "1"
    standardized = standardize_name(str(target_compartment))
    for pattern in (
        rf"\s*\*\s*__compartment_{re.escape(standardized)}__\s*",
        rf"\s*\*\s*{re.escape(str(target_compartment))}\b\s*",
        rf"\s*/\s*__compartment_{re.escape(standardized)}__\s*",
        rf"\s*/\s*{re.escape(str(target_compartment))}\b\s*",
    ):
        result = re.sub(pattern, " ", result)
    result = re.sub(
        rf"^\s*__compartment_{re.escape(standardized)}__\s*\*\s*", "", result
    )
    result = re.sub(rf"^\s*{re.escape(str(target_compartment))}\b\s*\*\s*", "", result)
    return result.strip() or "1"


def _law_references_compartment(
    expression: str, model: SBMLModel, exclude: str = ""
) -> bool:
    """Report whether a rate law names a compartment's size explicitly.

    A law that carries the compartment factor already states its own volume
    dependence, so the volume correction does not apply to it.  ``exclude``
    names the one compartment the caller accounts for separately.
    """

    for compartment_id in model.compartments:
        if exclude and str(compartment_id) == str(exclude):
            continue
        name = standardize_name(str(compartment_id))
        if re.search(rf"\b{re.escape(str(compartment_id))}\b", expression):
            return True
        if re.search(rf"\b{re.escape(name)}\b", expression):
            return True
        if re.search(rf"\b{re.escape('__compartment_' + name + '__')}\b", expression):
            return True
    return False


def _compartment_factor_shape(expression: str, compartment_id: str) -> str:
    """Classify how a rate law uses a compartment's size.

    Returns ``"multiplicative"`` when the law multiplies by the
    compartment's size, ``"divisive"`` when it divides by it, and
    ``"none"`` when the law does not name the compartment at all.  A law
    that names the compartment in both positions is reported as
    ``"none"``: the two factors cancel and the law carries no net volume
    dependence.
    """

    if not compartment_id:
        return "none"
    name = standardize_name(str(compartment_id))
    identifiers = {
        str(compartment_id),
        name,
        f"__compartment_{name}__",
    }
    multiplicative = 0
    divisive = 0
    for identifier in identifiers:
        escaped = re.escape(identifier)
        multiplicative += len(re.findall(rf"\*\s*{escaped}\b", expression)) + len(
            re.findall(rf"^\s*{escaped}\b\s*\*", expression)
        )
        divisive += len(re.findall(rf"/\s*{escaped}\b", expression))
    # Count the factors, not just their presence: a law such as
    # ``V * k * (A/V) * (B/V)`` has one multiplicative and two divisive uses,
    # so the net dependence is 1/V, not cancellation.
    if multiplicative == divisive:
        return "none"
    return "multiplicative" if multiplicative > divisive else "divisive"


def _rate_law_volume_exponent(
    reaction: SBMLReaction,
    model: SBMLModel,
    reactants: Sequence[str],
    compartment_factor_shape: str = "none",
) -> int:
    """Return the power of the compartment's volume a BNGL constant needs.

    An SBML kinetic law's value is the rate of change of the reaction's
    extent, so the species' amounts change by ``stoichiometry * extent
    rate`` (SBML Level 3 Version 2 Core, Sec. 4.11).  BNGL's rate law is a
    concentration rate: a rule ``A + B -> C`` with constant ``k`` produces
    ``d[A]/dt = -k*[A]*[B]``, and the reaction's extent rate is that value
    times the compartment volume.

    A species' *value* in an SBML expression is its amount when it has
    ``hasOnlySubstanceUnits="true"`` and its concentration
    (``amount / compartmentSize``) otherwise (SBML Level 3 Version 2 Core,
    Sec. 4.6 "Species").  A law with ``m`` reactant factors therefore has
    the value ``k * n**m / V**c``, where ``c`` counts the concentration-valued
    factors and ``a = m - c`` counts the amount-valued ones.  BNGL's own
    mass-action rate divides the extent rate by one volume factor per
    reactant beyond the first, so the equivalent BNGL constant is
    ``k * V**(m - 1 - c)``, which is ``k * V**(a - 1)``.

    A law that names the compartment states its own volume dependence, and
    the shape of that dependence decides the exponent: a law that multiplies
    by the compartment (``cell * k * A * A``) states the opposite dependence
    of one that divides by it (``k * A * A / cell``), so it needs one more
    volume factor, and a law that divides by it needs one fewer.

    A zero-order law has no species operand, so it states a complete flux and
    needs no volume factor.
    """

    order = len(reactants)
    if order == 0:
        # A zero-order law is emitted as a complete flux, which already is the
        # extent rate.
        return 0
    known = [
        model.species[species_id]
        for species_id in reactants
        if species_id in model.species
    ]
    if len(known) != order:
        # An operand the model does not define leaves the law's units
        # undetermined, so no correction is applied.
        return 0
    amount_operands = sum(1 for species in known if species.has_only_substance_units)
    explicit = {"multiplicative": 1, "divisive": -1}.get(compartment_factor_shape, 0)
    return amount_operands - 1 + explicit


def _volume_scaled_mass_action_constant(
    mass_action_constant: float,
    reaction: SBMLReaction,
    model: SBMLModel,
    reactants: Sequence[str],
    complete_flux: bool = False,
    compartment_factor_shape: str = "none",
    law_references_other_compartment: bool = False,
) -> str:
    """Correct a recovered mass-action constant for the law's volume units.

    The recovered constant is the law's own coefficient; the BNGL constant
    has to carry the volume factor that turns the law's extent rate into the
    concentration rate BNGL states.  See :func:`_rate_law_volume_exponent`
    for the rule and its derivation.

    A law that names a compartment other than the reaction's own states a
    volume dependence the rule cannot express, so it keeps the constant it
    was recovered with.  A rate that is emitted as a complete flux
    (``complete_flux``) is the extent rate itself and likewise needs no
    correction.
    """

    constant = _number(mass_action_constant)
    if complete_flux:
        # A complete flux already is the extent rate.
        return constant
    if law_references_other_compartment:
        # A law that names another compartment states its own volume
        # dependence, which the reaction's compartment factor cannot carry.
        return constant
    exponent = _rate_law_volume_exponent(
        reaction,
        model,
        reactants,
        compartment_factor_shape=compartment_factor_shape,
    )
    if exponent == 0:
        return constant
    volume = _reaction_volume_expression(reaction, model)
    if volume == "1":
        # The reaction has no compartment volume to scale by.
        return constant
    return f"({constant}) * ({volume})**{exponent}"


def _reaction_compartment_id(reaction: SBMLReaction, model: SBMLModel) -> str:
    """Return the identifier of a reaction's compartment for mass-action scaling.

    Per SBML L3V2 Sec. 4.11.1, ``reaction@compartment`` is advisory and does
    not rescale reactant species concentrations; BNGL scales mass-action rates
    using the participating species' compartment. Prefer the shared compartment
    of reactants (then products), falling back to ``reaction.compartment`` only
    when participants declare no compartment.
    """

    for refs in (reaction.reactants, reaction.products):
        participant_comps: List[str] = []
        for reference in refs:
            if is_ghost_empty_set(reference.species, model):
                continue
            species = model.species.get(reference.species)
            if species is not None and species.compartment:
                comp = str(species.compartment)
                if comp in model.compartments and comp not in participant_comps:
                    participant_comps.append(comp)
        if participant_comps:
            return participant_comps[0]
    compartment_id = str(reaction.compartment or "")
    if not compartment_id or compartment_id not in model.compartments:
        return ""
    return compartment_id


def _reaction_volume_expression(reaction: SBMLReaction, model: SBMLModel) -> str:
    """Return the BNGL size expression of a reaction's compartment."""

    compartment_id = _reaction_compartment_id(reaction, model)
    if not compartment_id:
        return "1"
    return f"__compartment_{standardize_name(compartment_id)}__"


def _requires_explicit_compartment_flux(
    reaction: SBMLReaction, model: SBMLModel
) -> bool:
    """Keep SBML's full flux where BNGL geometry cannot track its volume."""
    compartment_ids = set()
    if reaction.compartment:
        compartment_ids.add(reaction.compartment)
    for reference in [*reaction.reactants, *reaction.products]:
        species = model.species.get(reference.species)
        if species is not None and species.compartment:
            compartment_ids.add(species.compartment)

    volume_rules = [*_assignment_rules_for_writer(model), *model.rules]
    variable_compartments = {
        rule.variable
        for rule in volume_rules
        if rule.variable in model.compartments
        and getattr(rule, "type", "") in {"assignment", "rate"}
    }
    for compartment_id in compartment_ids:
        compartment = model.compartments.get(compartment_id)
        if compartment_id in variable_compartments:
            return True
        if compartment is not None:
            spatial_dimensions = compartment.spatial_dimensions
            if spatial_dimensions is None:
                spatial_dimensions = 3
            if float(spatial_dimensions) not in {2.0, 3.0}:
                return True
    return False


def _local_parameter_entries(model: SBMLModel) -> List[Tuple[str, object]]:
    """Return source-scoped local parameters under stable BNGL identifiers."""

    entries: "OrderedDict[str, object]" = OrderedDict()
    for reaction_id, reaction in model.reactions.items():
        kinetic_law = reaction.kinetic_law
        local_parameters = (
            kinetic_law.get("localParameters", [])
            if isinstance(kinetic_law, Mapping)
            else getattr(kinetic_law, "local_parameters", [])
        )
        for parameter in local_parameters or []:
            parameter_id = getattr(parameter, "id", None)
            if parameter_id is None and isinstance(parameter, Mapping):
                parameter_id = parameter.get("id")
            if not parameter_id:
                continue
            parameter_value = getattr(parameter, "value", None)
            if parameter_value is None and isinstance(parameter, Mapping):
                parameter_value = parameter.get("value")
            name = standardize_name(f"{reaction_id}_{parameter_id}")
            entries.setdefault(name, parameter_value)
    return list(entries.items())


def _bngl_reactant_symmetry_factorial(
    species_id: str,
    stoichiometry: int,
    product_counts: Mapping[str, int],
    reactant_structures: Optional[Mapping[str, Species]],
    product_structures: Optional[Mapping[str, Species]],
) -> int:
    """Return the actual BNGL NetworkGenerator symmetry divisor for ``stoichiometry`` copies.

    When a reactant appears ``r >= 2`` times in a rule, NetworkGenerator divides
    by ``m_1! * ... * m_k! * d!`` where ``m_i`` copies map indistinguishably to
    identical product destinations and ``d`` copies are deleted, NOT always ``r!``.
    """
    r = int(round(stoichiometry))
    if r <= 1:
        return 1
    struct = (reactant_structures or {}).get(species_id)
    if struct is None or not struct.molecules or not product_structures:
        preserved = min(r, int(round(product_counts.get(species_id, 0))))
        return _factorial(preserved) * _factorial(r - preserved)

    def _mol_sig(mol: Molecule) -> tuple:
        return (mol.name, tuple(sorted(c.name for c in mol.components)))

    if len(struct.molecules) > 1:
        preserved = min(r, int(round(product_counts.get(species_id, 0))))
        rem = r - preserved
        if rem <= 1:
            return _factorial(preserved)
        # Collect remaining product molecule slots by (molecule name, sorted component names)
        # to mirror ReactionRule::initialize()'s greedy molecule mapping.
        slots_by_sig: Dict[tuple, List[tuple]] = {}
        for pid, raw_p_count in product_counts.items():
            p_count = int(round(raw_p_count))
            if pid == species_id:
                p_count = max(0, p_count - preserved)
            p_struct = product_structures.get(pid)
            if p_count <= 0 or p_struct is None:
                continue
            p_str = p_struct.str2()
            is_single = len(p_struct.molecules) == 1
            aut = 1 if is_single else _species_automorphism_count(p_struct)
            sig_counts: Dict[tuple, int] = {}
            for pm in p_struct.molecules:
                sig = _mol_sig(pm)
                sig_counts[sig] = sig_counts.get(sig, 0) + 1
            for copy_idx in range(p_count):
                sig_seen: Dict[tuple, int] = {}
                for pm in p_struct.molecules:
                    sig = _mol_sig(pm)
                    k = sig_counts[sig]
                    slot_idx = sig_seen.get(sig, 0)
                    sig_seen[sig] = slot_idx + 1
                    if is_single:
                        key = ("single", p_str)
                    elif k > 1 and (aut % _factorial(k) == 0):
                        key = ("complex", p_str, copy_idx)
                    else:
                        key = ("complex", p_str, copy_idx, slot_idx)
                    slots_by_sig.setdefault(sig, []).append(key)
        copy_dests: Dict[tuple, int] = OrderedDict()
        react_sigs = [_mol_sig(m) for m in struct.molecules]
        for _ in range(rem):
            dest = []
            for sig in react_sigs:
                bucket = slots_by_sig.get(sig)
                if bucket:
                    dest.append(bucket.pop(0))
                else:
                    dest.append(None)
            dest_key = tuple(dest)
            copy_dests[dest_key] = copy_dests.get(dest_key, 0) + 1
        sym = _factorial(preserved)
        for cnt in copy_dests.values():
            sym *= _factorial(cnt)
        return sym

    mol_sig = _mol_sig(struct.molecules[0])
    # Collect product molecule destinations matching mol_sig, preserving exact
    # self-matches first so unchanged species keep their identity pairing.
    destinations: Dict[tuple, int] = OrderedDict()
    ordered_pids = list(product_counts.keys())
    if species_id in ordered_pids:
        ordered_pids = [species_id] + [p for p in ordered_pids if p != species_id]
    matched = 0
    for pid in ordered_pids:
        if matched >= r:
            break
        p_count = int(round(product_counts.get(pid, 0)))
        p_struct = product_structures.get(pid)
        if p_count <= 0 or p_struct is None:
            continue
        mols_of_type = [m for m in p_struct.molecules if _mol_sig(m) == mol_sig]
        if not mols_of_type:
            continue
        if len(p_struct.molecules) == 1:
            take = min(r - matched, p_count)
            key = ("single", p_struct.str2())
            destinations[key] = destinations.get(key, 0) + take
            matched += take
        else:
            k = len(mols_of_type)
            aut = _species_automorphism_count(p_struct)
            symmetric_within = k > 1 and (aut % _factorial(k) == 0)
            for copy_idx in range(p_count):
                if matched >= r:
                    break
                if symmetric_within:
                    take = min(r - matched, k)
                    key = ("complex", p_struct.str2(), copy_idx)
                    destinations[key] = destinations.get(key, 0) + take
                    matched += take
                else:
                    for slot_idx in range(k):
                        if matched >= r:
                            break
                        key = ("complex", p_struct.str2(), copy_idx, slot_idx)
                        destinations[key] = destinations.get(key, 0) + 1
                        matched += 1
    deleted = max(0, r - matched)
    sym = _factorial(deleted)
    for cnt in destinations.values():
        sym *= _factorial(cnt)
    return sym


def _rate_for_reaction(
    reaction: SBMLReaction,
    model: SBMLModel,
    conversion_factor: Optional[str] = None,
    observable_converted_rules: Optional[Set[str]] = None,
    reactant_structures: Optional[Mapping[str, Species]] = None,
    reactant_ids: Optional[Sequence[str]] = None,
    prepared_math: Optional[str] = None,
    replace_loc_params: bool = True,
    complete_flux: bool = False,
    synthetic_rate_rule_variables: Optional[Set[str]] = None,
) -> str:
    protected = _protected_math_names(model)

    def apply_conversion(rate: str) -> str:
        if conversion_factor is None:
            return rate
        return f"{conversion_factor} * ({rate})"

    math = (
        prepared_math
        if prepared_math is not None
        else _prepared_kinetic_math(
            reaction,
            model,
            replace_loc_params=replace_loc_params,
        )
    )
    if not math or not str(math).strip():
        _log_missing_kinetic(
            f"Reaction {standardize_name(reaction.name or reaction.id)} "
            f"missing kinetic law; using fallback rate {_MISSING_KINETIC_RATE_FALLBACK}"
        )
        return apply_conversion(_MISSING_KINETIC_RATE_FALLBACK)
    reactants = (
        list(reactant_ids)
        if reactant_ids is not None
        else [
            reference.species
            for reference in reaction.reactants
            if not is_ghost_empty_set(reference.species, model)
            for _ in range(max(0, int(round(reference.stoichiometry))))
        ]
    )
    requires_explicit_compartment_flux = _requires_explicit_compartment_flux(
        reaction, model
    )
    model_cache = _active_model_cache(model)
    if model_cache is not None:
        species_map = model_cache.get_species_map()
        event_parameter_targets = model_cache.get_event_parameter_targets()
        compartment_ids = model_cache.get_compartment_ids()
    else:
        species_map = {}
        for species_id in model.species:
            species_map[species_id] = species_id
            species_map[standardize_name(species_id)] = species_id
        event_parameter_targets = {
            standardize_name(str(assignment.variable))
            for event in model.events
            for assignment in event.assignments
            if getattr(assignment, "variable", None)
            and str(assignment.variable) in model.parameters
        }
        compartment_ids = tuple(model.compartments)
    assignment_variables = {
        rule.variable
        for rule in [*_assignment_rules_for_writer(model), *model.rules]
        if rule.variable and getattr(rule, "type", "") in {"assignment", "rate"}
    }
    observable_converted_rules = observable_converted_rules or set()
    synthetic_rate_rule_variables = synthetic_rate_rule_variables or set()
    assignment_variables.update(synthetic_rate_rule_variables)
    rate_rule_variables = {
        standardize_name(rule.variable)
        for rule in model.rules
        if rule.variable and rule.type == "rate"
    }
    rate_rule_variables.update(
        standardize_name(variable) for variable in synthetic_rate_rule_variables
    )
    rate_rule_variables.update(
        str(variable) for variable in synthetic_rate_rule_variables
    )

    def references_event_parameter(expression: str) -> bool:
        return any(
            re.search(rf"\b{re.escape(identifier)}\b", expression)
            for identifier in event_parameter_targets
        )

    lowerable_species_std = {
        standardize_name(variable)
        for variable in _lowerable_species_assignment_rules(model)
    }
    concentration_names = {
        standardize_name(species_id)
        for species_id, species in model.species.items()
        if (
            not species.has_only_substance_units
            and standardize_name(species_id) not in lowerable_species_std
        )
    }
    all_species_structures = reactant_structures
    reactant_counts: Dict[str, int] = {}
    for species_id in reactants:
        reactant_counts[species_id] = reactant_counts.get(species_id, 0) + 1
    product_counts: Dict[str, int] = {}
    for reference in reaction.products:
        if not is_ghost_empty_set(reference.species, model):
            stoich = max(0, int(round(reference.stoichiometry)))
            if stoich > 0:
                product_counts[reference.species] = (
                    product_counts.get(reference.species, 0) + stoich
                )
    product_structures: Optional[Dict[str, Species]] = None
    if all_species_structures is not None:
        reactant_structures = {
            species_id: structure
            for species_id, structure in all_species_structures.items()
            if species_id in reactant_counts
        }
        product_structures = {
            species_id: structure
            for species_id, structure in all_species_structures.items()
            if species_id in product_counts
        }

    # A law that names its compartment states its own volume dependence, and
    # the shape of that dependence decides how the volume correction has to
    # account for it.
    reaction_compartment_id = _reaction_compartment_id(reaction, model)
    compartment_factor_shape = _compartment_factor_shape(math, reaction_compartment_id)
    # A law that names a *different* compartment states a volume dependence
    # the reaction's own compartment factor cannot carry.
    law_references_other_compartment = _law_references_compartment(
        math, model, exclude=reaction_compartment_id
    )
    has_saturation = bool(re.search(r"\b(?:Sat|MM|Hill)\s*\(", math))
    functional = _is_functional_rate_expression(math)
    if reactant_structures:
        # Do this before the mass-action classifier.  Otherwise an explicit
        # repeated-site/statistical factor changes the numeric probe and the
        # writer emits that factor as a kinetic constant instead of removing
        # the factor already represented by the BNGL pattern.
        math = _extract_statistical_factor(
            convert_math_expression(math, protected=protected),
            reactant_structures,
            product_structures=product_structures,
            reactant_counts=reactant_counts,
            product_counts=product_counts,
        )
    # Multi sums and sub-compartment species references are source
    # amount/concentration projections. Keep explicit volume factors rather
    # than treating them as elementary reactant factors.
    multi_sum_rate = "__multi_sum_" in math or "__multi_sref_" in math
    compartment_stripped_math = (
        math
        if multi_sum_rate
        else _strip_compartment_rate_factors(
            math,
            model,
            reactants,
            reaction_compartment=reaction.compartment,
        )
    )
    reactant_names = {standardize_name(species_id) for species_id in reactants}

    classification_math = compartment_stripped_math
    classification_tokens = set(
        re.findall(r"[A-Za-z_][A-Za-z0-9_]*", classification_math)
    )
    reserved_names = _reserved_model_names(model)
    reserved_lower = _reserved_model_names_lower(model, reserved_names)
    classification_tokens_lower = {token.lower() for token in classification_tokens}
    classification_calls_lower = {
        match.group(1).lower() for match in _CALL_SITE_RE.finditer(classification_math)
    }

    def references_species_in_classification(species_id: str) -> bool:
        standardized = standardize_name(species_id)
        low = standardized.lower()
        amt_low = f"{low}_amt"
        return (
            standardized in classification_tokens
            or f"_c_{low}" in classification_calls_lower
            or (
                amt_low not in reserved_lower and amt_low in classification_tokens_lower
            )
        )

    def references_species(expression: str, species_id: str) -> bool:
        standardized = standardize_name(species_id)
        low = standardized.lower()
        tokens = set(re.findall(r"[A-Za-z_][A-Za-z0-9_]*", expression))
        if standardized in tokens:
            return True
        tokens_lower = {token.lower() for token in tokens}
        amt_low = f"{low}_amt"
        if amt_low not in reserved_lower and amt_low in tokens_lower:
            return True
        return any(
            match.group(1).lower() == f"_c_{low}"
            for match in _CALL_SITE_RE.finditer(expression)
        )

    # A retained SBML flux is already a complete amount/time expression.  If
    # it omits any consumed species, it cannot be emitted as an elementary
    # BNGL coefficient: the reaction pattern would multiply the law by that
    # species a second time.  Treat this as a nonlinear/complete flux so the
    # caller can mark the rule TotalRate.
    has_missing_reactant = bool(reactants) and any(
        not references_species_in_classification(species_id)
        for species_id in set(reactants)
    )
    sp_keys = tuple(model.species.keys())
    sp_index = getattr(model, "_cached_species_ref_index", None)
    if (
        sp_index is None
        or sp_index[0] is not model.species
        or sp_index[1] != sp_keys
        or len(sp_index) < 6
        or (sp_index[5] is not reserved_lower and sp_index[5] != reserved_lower)
    ):
        std_to_std: Dict[str, str] = {}
        amt_to_std: Dict[str, str] = {}
        conc_to_std: Dict[str, str] = {}
        for species_id in sp_keys:
            std = standardize_name(species_id)
            low = std.lower()
            std_to_std[std] = std
            if f"{low}_amt" not in reserved_lower:
                amt_to_std[f"{low}_amt"] = std
            conc_to_std[f"_c_{low}"] = std
        sp_index = (
            model.species,
            sp_keys,
            std_to_std,
            amt_to_std,
            conc_to_std,
            reserved_lower,
        )
        try:
            setattr(model, "_cached_species_ref_index", sp_index)
        except Exception:
            pass
    std_to_std, amt_to_std, conc_to_std = sp_index[2], sp_index[3], sp_index[4]
    has_nonreactant_species = (
        any(
            token in std_to_std and std_to_std[token] not in reactant_names
            for token in classification_tokens
        )
        or any(
            token in amt_to_std and amt_to_std[token] not in reactant_names
            for token in classification_tokens_lower
        )
        or any(
            token in conc_to_std and conc_to_std[token] not in reactant_names
            for token in classification_calls_lower
        )
    )
    # A law that names a species the reaction does not consume is a complete
    # flux: its value depends on that species' state, so it is not an
    # elementary mass-action law and cannot be replaced by a coefficient.
    # The numeric mass-action probe below may still accept such a law (the
    # probe replaces the species by a fixed state and fits the result), and
    # the fitted coefficient is then a snapshot of the law at the probe
    # points rather than the law itself: it changes with the probe, and the
    # model it produces is not the model the source states.  The probe is
    # therefore not allowed to claim a law that names a non-reactant species.
    nonlinear = (
        multi_sum_rate
        or has_saturation
        or "/" in classification_math
        or functional
        or has_nonreactant_species
        or has_missing_reactant
        or requires_explicit_compartment_flux
        or bool(
            re.search(r"\^\s*\(\s*-\s*\d", classification_math)
            or re.search(r"\^\s*-\s*\d", classification_math)
        )
    )

    # The reaction-compartment factor is redundant only for an elementary
    # amount law.  Preserve it on complete SBML fluxes, where it converts the
    # concentration-valued state expression back to an amount/time flux.
    original_math = math
    if not nonlinear:
        math = compartment_stripped_math

    # Algebraically verify whether the complete SBML flux is equivalent to an
    # elementary mass-action law over ``reactants``.  Preserving the symbolic
    # coefficient keeps parameters live for edits, parameter scans, and
    # sensitivity analysis, while rejecting non-elementary laws (such as weak
    # higher-order terms) regardless of numerical scale.
    converted_full = bngl_function(
        convert_math_expression(original_math, protected=protected),
        reaction.name or reaction.id,
        reactants,
        compartment_ids,
        parameter_dict=model.parameters,
        assignment_rule_variables=assignment_variables,
        observable_converted_rules=observable_converted_rules,
        species_with_conc_functions=concentration_names,
        sbml_to_bngl_id=species_map,
        rate_rule_variables=rate_rule_variables,
        reserved_amt_names=reserved_names,
        protected=protected,
    )
    if (
        _ENABLE_MASS_ACTION_CHECK
        and not complete_flux
        and bool(reactants)
        and not functional
        and not has_saturation
        and not multi_sum_rate
        and not has_nonreactant_species
        and not requires_explicit_compartment_flux
        and len(model.reactions) < _MASS_ACTION_SKIP_MIN_REACTIONS
        and len(converted_full) < _MASS_ACTION_SKIP_EXPR_LEN
        and not re.search(r"\btime\s*\(", converted_full)
        and not references_event_parameter(converted_full)
    ):
        symbolic_rate, is_negative_mass_action = _extract_symbolic_mass_action_rate(
            converted_full,
            reaction,
            model,
            reactants,
            species_map=species_map,
            product_counts=product_counts,
            reactant_structures=reactant_structures,
            product_structures=product_structures,
            assignment_rule_variables=assignment_variables,
            rate_rule_variables=rate_rule_variables,
            reserved_amt_names=reserved_names,
        )
        # A negative mass-action coefficient cannot be emitted as a BNGL rate.
        # Keep the complete signed flux as TotalRate rather than stripping
        # reactant factors and turning a state-dependent flux into a constant.
        if is_negative_mass_action:
            return apply_conversion(converted_full)
        if symbolic_rate is not None:
            return apply_conversion(symbolic_rate)

    # The Playground writer keeps nonlinear laws intact and maps their species
    # operands to concentration functions (or amount observables for Sat/MM/
    # Hill).  Only elementary mass-action factors are removed before that
    # mapping; stripping a substrate from a saturation or rational law changes
    # its biology.
    if nonlinear:
        converted_function = bngl_function(
            convert_math_expression(math, protected=protected),
            reaction.name or reaction.id,
            reactants,
            compartment_ids,
            parameter_dict=model.parameters,
            assignment_rule_variables=assignment_variables,
            observable_converted_rules=observable_converted_rules,
            species_with_conc_functions=concentration_names,
            sbml_to_bngl_id=species_map,
            rate_rule_variables=rate_rule_variables,
            reserved_amt_names=reserved_names,
            protected=protected,
        )
        if functional and reactants and not requires_explicit_compartment_flux:
            stripped_func, did_strip_func = _strip_explicit_reactant_factors_checked(
                converted_function, reactants
            )
            if did_strip_func:
                corrected_func = _apply_stripped_reactant_volume_correction(
                    stripped_func, reaction, model, reactants
                )
                if corrected_func is not None:
                    converted_function = corrected_func
        return apply_conversion(converted_function)

    converted = convert_math_expression(math, protected=protected)

    stripped_candidate, did_strip_converted = _strip_mass_action_factors_checked(
        converted, reactants
    )
    retains_reactants = any(
        references_species(stripped_candidate, species_id) for species_id in reactants
    )
    needs_post_strip_correction = False
    if retains_reactants:
        # No mass-action constant could carry this law's volume correction; work
        # from the complete source expression and apply the exact stripped-factor
        # volume/symmetry correction if all reactant factors strip cleanly.
        full_converted = convert_math_expression(original_math, protected=protected)
        stripped_full, did_strip_full = _strip_mass_action_factors_checked(
            full_converted, reactants
        )
        if (
            did_strip_full
            and not complete_flux
            and not requires_explicit_compartment_flux
            and not law_references_other_compartment
            and _apply_stripped_reactant_volume_correction(
                "1", reaction, model, reactants
            )
            is not None
        ):
            stripped = stripped_full
            needs_post_strip_correction = True
        else:
            stripped = full_converted
    else:
        stripped = stripped_candidate
        if (
            not complete_flux
            and not law_references_other_compartment
            and did_strip_converted
        ):
            # A constant that the numeric mass-action probe could not evaluate (for
            # example a function in an assignment rule) still needs the volume exponent
            # that converts the SBML extent rate into BNGL's concentration rate.
            exponent = _rate_law_volume_exponent(
                reaction,
                model,
                reactants,
                compartment_factor_shape=compartment_factor_shape,
            )
            rate_volume = _reaction_volume_expression(reaction, model)
            if exponent and rate_volume != "1":
                stripped = f"({stripped}) * ({rate_volume})**{exponent}"
    rendered_rate = bngl_function(
        stripped,
        reaction.name or reaction.id,
        reactants,
        compartment_ids,
        parameter_dict=model.parameters,
        assignment_rule_variables=assignment_variables,
        observable_converted_rules=observable_converted_rules,
        species_with_conc_functions=concentration_names,
        sbml_to_bngl_id=species_map,
        rate_rule_variables=rate_rule_variables,
        reserved_amt_names=reserved_names,
        protected=protected,
    )
    if needs_post_strip_correction:
        corrected_rate = _apply_stripped_reactant_volume_correction(
            rendered_rate, reaction, model, reactants
        )
        if corrected_rate is not None:
            rendered_rate = corrected_rate
    return apply_conversion(rendered_rate)


def _reaction_species_ids(
    references: Sequence[object],
    model: Optional[SBMLModel] = None,
) -> List[str]:
    species_ids: List[str] = []
    for reference in references:
        species_id = getattr(reference, "species", None)
        if species_id is None and isinstance(reference, Mapping):
            species_id = reference.get("species")
        if is_ghost_empty_set(
            str(species_id) if species_id is not None else None, model
        ):
            continue
        stoichiometry = getattr(reference, "stoichiometry", None)
        if stoichiometry is None and isinstance(reference, Mapping):
            stoichiometry = reference.get("stoichiometry", 1)
        try:
            count = max(0, int(round(float(stoichiometry))))
        except (TypeError, ValueError):
            count = 0
        species_ids.extend([str(species_id)] * count)
    return species_ids


def _expression_mentions_species(expression: str, species_id: str) -> bool:
    """Report whether ``expression`` uses ``species_id`` as an operand.

    A raw SBML id reaches the writer in its source spelling and is
    standardized only at emission, so a source law reads ``k2 * A-B`` while
    the species it names is emitted as ``A_B``.  Searching for the emitted
    spelling alone therefore fails to see the operand, and a mass-action law
    whose source explicitly carried the reactant factor is then classified as
    a complete flux -- the model keeps the same text and changes the rate.  A
    maximal id run that standardizes to the species name names the species in
    either spelling, and the amount/compartment observables the lowering emits
    are matched as before.
    """

    standardized = standardize_name(species_id)
    if any(standardize_name(run) == standardized for run in _id_runs(expression)):
        return True
    return bool(
        re.search(
            rf"(?:_c_{re.escape(standardized)}\s*\(|"
            rf"\b{re.escape(standardized)}_amt\b)",
            expression,
            re.IGNORECASE,
        )
    )


def _count_species_mentions(
    expression: str,
    species_id: str,
    allow_amt_alias: bool = True,
) -> int:
    """Count operand occurrences of one species in an emitted rate expression."""

    standardized = standardize_name(species_id)
    count = 0
    for run in set(_id_runs(expression)):
        if standardize_name(run) == standardized:
            count += len(
                re.findall(
                    rf"(?<![A-Za-z0-9_]){re.escape(run)}(?![A-Za-z0-9_])",
                    expression,
                )
            )
    if allow_amt_alias:
        count += len(
            re.findall(
                rf"(?:_c_{re.escape(standardized)}\s*\(|"
                rf"\b{re.escape(standardized)}_amt\b)",
                expression,
                re.IGNORECASE,
            )
        )
    else:
        count += len(
            re.findall(
                rf"_c_{re.escape(standardized)}\s*\(",
                expression,
                re.IGNORECASE,
            )
        )
    return count


def _rate_requires_total_rate(
    rate: str,
    reactant_ids: Optional[Sequence[str]] = None,
    source_rate: Optional[str] = None,
    known_species_names: Optional[Set[str]] = None,
) -> bool:
    """Identify retained SBML fluxes that still contain dynamic state factors.

    Numeric elementary coefficients are emitted without ``TotalRate`` when
    the original SBML law explicitly contained the reactant factor.  That is
    the mass-action case: the lowering removes the factor and BNGL must add
    it back from the reaction pattern.  A parameter-only SBML law is already
    a complete flux, even when its value is numeric, and must retain
    ``TotalRate`` so BNGL does not multiply it by the reactant population.
    Any non-numeric expression that survives rate lowering is likewise a
    complete SBML flux: it either retains a live reactant operand or has had
    an explicit reactant factor removed from a functional/compound law.
    """

    parts = _split_reversible_rate(rate) or (rate,)
    reactants = list(reactant_ids or [])
    if not reactants:
        # A reaction without reactants has no reactant population for BNGL to
        # multiply, and an SBML kinetic law's value is the reaction's extent
        # rate (SBML Level 3 Version 2 Core, Sec. 4.11), so the rule states the
        # complete flux.
        return True
    saw_dynamic_part = False
    source_parts = (
        list(_split_reversible_rate(source_rate) or (source_rate,))
        if source_rate
        else []
    )
    for index, part in enumerate(parts):
        source_part = (
            source_parts[min(index, len(source_parts) - 1)] if source_parts else ""
        )
        source_has_reactant = bool(source_part) and any(
            _expression_mentions_species(source_part, species_id)
            for species_id in reactants
        )
        lowered_has_reactant = any(
            _expression_mentions_species(part, species_id) for species_id in reactants
        )
        if source_parts:
            # If the source flux contains no consumed species, it is complete
            # even when it is numerically constant. If the source does contain
            # a consumed species, the lowered law is complete only when that
            # dynamic operand remains in the expression; otherwise BNGL must
            # supply it from the reaction pattern.
            if not source_has_reactant:
                return True
            # The lowering may remove one reactant factor from a compound law
            # whose source carried that species more than once (for example an
            # autocatalytic ``k * A * A`` with a single ``A -> ...`` reactant).
            # The surviving operand must then be supplied again by BNGL's
            # mass-action expansion; treating the partial law as an absolute
            # flux would drop that factor and change the trajectory.
            if any(
                _count_species_mentions(
                    source_part,
                    species_id,
                    allow_amt_alias=(
                        f"{standardize_name(species_id)}_amt"
                        not in (known_species_names or set())
                    ),
                )
                > _count_species_mentions(
                    part,
                    species_id,
                    allow_amt_alias=(
                        f"{standardize_name(species_id)}_amt"
                        not in (known_species_names or set())
                    ),
                )
                for species_id in reactants
            ):
                continue
            if lowered_has_reactant:
                return True
            continue
        if _evaluate_arithmetic(convert_math_expression(part)) is not None:
            continue
        saw_dynamic_part = True
        if lowered_has_reactant:
            return True
    return saw_dynamic_part


def process_reaction_rate(
    reaction: SBMLReaction,
    reaction_id: str,
    model: SBMLModel,
    observable_converted_rules: Optional[Set[str]] = None,
    reactant_structures: Optional[Mapping[str, Species]] = None,
    conversion_factor: Optional[str] = None,
    replace_loc_params: bool = True,
    synthetic_rate_rule_variables: Optional[Set[str]] = None,
    feature_count_overrides: Optional[Mapping[Tuple[str, str], int]] = None,
) -> ProcessedRate:
    """Process one SBML rate using the source-shaped reversible pipeline."""

    prepared_math = _prepared_kinetic_math(
        reaction,
        model,
        replace_loc_params=replace_loc_params,
        reaction_id=reaction_id,
        feature_count_overrides=feature_count_overrides,
    )
    structures = reactant_structures or {}
    # A law whose reactants draw from different compartments cannot be
    # represented by one folded BNGL mass-action constant: SBML concentrations
    # carry each compartment's own volume, and a single directional constant
    # loses that geometry.  Keep the complete flux as an absolute TotalRate
    # rule instead.  This applies to irreversible and reversible laws alike.
    reactant_compartments = {
        str(model.species.get(getattr(reference, "species", ""), None).compartment)
        for reference in reaction.reactants
        if model.species.get(getattr(reference, "species", ""), None) is not None
    }
    if len(reactant_compartments) > 1:
        # write_functions has already emitted the full extent-rate expression
        # as a zero-argument function.  Reference it so the rule keeps the
        # source law instead of a folded compartment-blind mass-action value,
        # while still applying any uniform reaction conversionFactor.
        rate_functions = getattr(model, "reaction_rate_functions", {}) or {}
        rate_name = rate_functions.get(str(getattr(reaction, "id", "")))
        if rate_name:
            full_rate = (
                f"{conversion_factor} * ({rate_name}())"
                if conversion_factor is not None
                else f"{rate_name}()"
            )
        else:
            full_rate = _rate_for_reaction(
                reaction,
                model,
                conversion_factor,
                observable_converted_rules,
                structures,
                prepared_math=prepared_math,
                replace_loc_params=replace_loc_params,
                synthetic_rate_rule_variables=synthetic_rate_rule_variables,
            )
        return ProcessedRate(
            full_rate,
            force_irreversible=True,
            is_split_rxn=True,
            is_total_rate=True,
        )

    if not prepared_math or not str(prepared_math).strip():
        rate = _rate_for_reaction(
            reaction,
            model,
            conversion_factor,
            observable_converted_rules,
            structures,
            prepared_math=prepared_math,
            replace_loc_params=replace_loc_params,
            synthetic_rate_rule_variables=synthetic_rate_rule_variables,
        )
        return ProcessedRate(
            rate,
            force_irreversible=bool(reaction.reversible),
            is_total_rate=_rate_requires_total_rate(
                rate,
                _reaction_species_ids(reaction.reactants, model),
                prepared_math,
                known_species_names={standardize_name(sid) for sid in model.species},
            ),
        )

    forward_ids = _reaction_species_ids(reaction.reactants, model)
    split = None
    if reaction.reversible:
        converted_prepared = convert_math_expression(
            prepared_math, protected=_protected_math_names(model)
        )
        # Prefer the source-shaped net flux.  An outer compartment factor is
        # part of the SBML amount/time flux and must not be dropped merely to
        # expose two directional laws.  If the source expression has no
        # directly splittable top-level subtraction, retain the complete net
        # flux and let the caller lower it to an irreversible TotalRate rule.
        split = _split_reversible_rate(
            converted_prepared,
            distribute_outer_factors=bool(model.multi_executable),
        )
    if split is None:
        rate = _rate_for_reaction(
            reaction,
            model,
            conversion_factor,
            observable_converted_rules,
            structures,
            prepared_math=prepared_math,
            replace_loc_params=replace_loc_params,
            synthetic_rate_rule_variables=synthetic_rate_rule_variables,
        )
        return ProcessedRate(
            rate,
            force_irreversible=bool(reaction.reversible),
            is_total_rate=_rate_requires_total_rate(
                rate,
                _reaction_species_ids(reaction.reactants, model),
                prepared_math,
                known_species_names={standardize_name(sid) for sid in model.species},
            ),
        )

    reverse_ids = _reaction_species_ids(reaction.products, model)
    forward_rate = _rate_for_reaction(
        reaction,
        model,
        conversion_factor,
        observable_converted_rules,
        structures,
        reactant_ids=forward_ids,
        prepared_math=split[0],
        replace_loc_params=replace_loc_params,
        synthetic_rate_rule_variables=synthetic_rate_rule_variables,
    )
    reverse_rate = _rate_for_reaction(
        reaction,
        model,
        conversion_factor,
        observable_converted_rules,
        structures,
        reactant_ids=reverse_ids,
        prepared_math=split[1],
        replace_loc_params=replace_loc_params,
        synthetic_rate_rule_variables=synthetic_rate_rule_variables,
    )
    if _has_denominator_issue(forward_rate, forward_ids) or _has_denominator_issue(
        reverse_rate, reverse_ids
    ):
        return ProcessedRate(
            _rate_for_reaction(
                reaction,
                model,
                conversion_factor,
                observable_converted_rules,
                structures,
                prepared_math=prepared_math,
                replace_loc_params=replace_loc_params,
                synthetic_rate_rule_variables=synthetic_rate_rule_variables,
            ),
            force_irreversible=True,
            is_split_rxn=True,
        )
    known_species = {standardize_name(sid) for sid in model.species}
    forward_is_total_rate = _rate_requires_total_rate(
        forward_rate, forward_ids, split[0], known_species_names=known_species
    )
    reverse_is_total_rate = _rate_requires_total_rate(
        reverse_rate, reverse_ids, split[1], known_species_names=known_species
    )
    return ProcessedRate(
        f"{forward_rate}, {reverse_rate}",
        force_irreversible=False,
        is_split_rxn=False,
        is_total_rate=forward_is_total_rate or reverse_is_total_rate,
        forward_is_total_rate=forward_is_total_rate,
        reverse_is_total_rate=reverse_is_total_rate,
    )


def _record_import_warning(
    model: SBMLModel,
    message: str,
    category: str = "conversionFactor",
    severity: str = "approximated",
) -> None:
    warnings = getattr(model, "import_warnings", None)
    if warnings is None:
        model.import_warnings = []
        warnings = model.import_warnings
    if any(
        warning.get("category") == category and warning.get("message") == message
        for warning in warnings
    ):
        return
    warnings.append(
        {
            "category": category,
            "message": message,
            "count": 1,
            "severity": severity,
        }
    )


# ``standardize_name`` replaces every non-alphanumeric character with ``_``, so
# distinct SBML SIds such as ``A-B`` and ``A_B`` generate the same BNGL name.
# That is only a defect where the generated name becomes a *declaration*: the
# namespaces below are emitted verbatim into a BNGL declaration block, so two
# colliding ids become two declarations of one name.  Each entry records the
# consequence the writer actually produces for that block.
_COLLIDING_DECLARATION_NAMESPACES = (
    (
        "compartment",
        "compartments",
        "the BNGL compartment block declares that name twice, once per "
        "compartment size",
    ),
    (
        "species",
        "species",
        "both species become one molecule type, so one seed amount is dropped "
        "and both share one reaction pattern",
    ),
)

# Two SBML namespaces are deliberately absent because the writer receives
# already-disambiguated, or self-disambiguating, names.
#
# ``parameter``: the parser uniquifies parameter SIds before this module runs,
# so ``k-1`` and ``k_1`` arrive as ``k_1`` and ``k_1_2`` and never collide
# here.  ``write_parameters`` does not suffix on its own, so a record here
# would only ever fire on a hand-built model the import path cannot produce.
#
# ``reaction``: the rule writer disambiguates a repeated rule label with a
# numeric suffix, so two colliding reaction ids still produce two distinct,
# correctly rated rules.
#
# Either way, recording one would cost a correct model its numerical claim.
_FUNCTION_COLLIDING_LABEL = (
    "function",
    "the function block declares that name twice with its two different bodies",
)

# ``assignmentRule``: a rule target is emitted as a BNGL function, so two
# targets that normalize to one name are two declarations of it -- the one
# collision that cannot be resolved by rewriting, because the source model
# says which value each target holds and BNGL has one name for both.
_ASSIGNMENT_RULE_COLLIDING_LABEL = (
    "assignment rule target",
    "the function block declares that name twice, so only one of the two rule "
    "bodies is reachable",
)


def _colliding_identifier_groups(
    candidates: Iterable[object],
) -> List[Tuple[str, List[str]]]:
    """Group ``candidates`` by the BNGL name ``standardize_name`` gives them."""

    by_generated: Dict[str, List[str]] = OrderedDict()
    for sbml_id in candidates:
        by_generated.setdefault(standardize_name(str(sbml_id)), []).append(str(sbml_id))
    return [
        (generated, sbml_ids)
        for generated, sbml_ids in by_generated.items()
        if len(sbml_ids) > 1
    ]


def _declared_function_ids(model: SBMLModel) -> List[object]:
    """Return the function ids the writer emits as BNGL function declarations.

    ``write_functions`` inlines argument-taking definitions at their call sites
    and never declares them, so only zero-argument definitions reach the
    ``functions`` block under a generated name.  Those are the only function ids
    that can collide.
    """

    definitions = getattr(model, "function_definitions", None) or {}
    return [
        function_id
        for function_id, function in definitions.items()
        if not getattr(function, "arguments", None)
    ]


def _declared_assignment_rule_ids(model: SBMLModel) -> List[object]:
    """Return the ids whose assignment rule reaches the functions block.

    ``write_functions`` emits a rule targeting a species as a BNGL function
    when that rule is lowerable, and every other assignment rule as a BNGL
    function, so both groups declare a name that a colliding second id would
    declare again.  Rule variables never reach that block any other way.
    """

    lowered_species = set(_lowerable_species_assignment_rules(model))
    species_rule_variables = {
        str(rule.variable)
        for rule in model.rules
        if rule.type == "assignment"
        and rule.variable
        and str(rule.variable) in model.species
    }
    declared: List[object] = []
    for rule in _assignment_rules_for_writer(model):
        variable = str(rule.variable or "")
        if (
            not variable
            or variable in declared
            or (variable in species_rule_variables and variable not in lowered_species)
        ):
            continue
        declared.append(variable)
    return declared


def _record_identifier_collision(
    model: SBMLModel, label: str, generated: str, sbml_ids: List[str], consequence: str
) -> None:
    message = (
        f"SBML {label} ids {', '.join(repr(value) for value in sbml_ids)} "
        f'normalize to the single BNGL identifier "{generated}"; {consequence}.'
    )
    _record_import_warning(model, message, category="identifier", severity="dropped")
    logger.warning("BNW013", message)


def _report_identifier_collisions(model: SBMLModel) -> None:
    """Record SBML ids that declare one BNGL name twice.

    Only the namespaces whose generated name reaches a declaration block are
    reported, because only those produce a wrong model.  Fail closed with a
    governed diagnostic instead of emitting a different model.
    """

    for label, attribute, consequence in _COLLIDING_DECLARATION_NAMESPACES:
        declared = getattr(model, attribute, None) or {}
        for generated, sbml_ids in _colliding_identifier_groups(declared):
            _record_identifier_collision(model, label, generated, sbml_ids, consequence)

    label, consequence = _FUNCTION_COLLIDING_LABEL
    for generated, sbml_ids in _colliding_identifier_groups(
        _declared_function_ids(model)
    ):
        _record_identifier_collision(model, label, generated, sbml_ids, consequence)

    label, consequence = _ASSIGNMENT_RULE_COLLIDING_LABEL
    for generated, sbml_ids in _colliding_identifier_groups(
        _declared_assignment_rule_ids(model)
    ):
        _record_identifier_collision(model, label, generated, sbml_ids, consequence)


_UNSPELLABLE_DECLARATION_NAMESPACES = (
    ("species", "species", "species"),
    ("compartment", "compartments", "compartment"),
    ("reaction", "reactions", "rate-law"),
)


def _report_unspellable_identifiers(model: SBMLModel) -> None:
    """Record ids this writer cannot locate a reference to.

    Every SBML id has a well-defined BNGL spelling -- ``standardize_name`` maps
    ``A.B`` to ``A_B`` and ``A*B`` to ``AmB`` -- so none of these models is
    inherently unlowerable.  The defect is ours: ``_SBML_ID_RUN`` cannot *span*
    the id, so a reference to it is not rewritten and survives into the emitted
    BNGL in its source spelling.

    That is not cosmetic.  ``A*B`` is a legal BNGL operator, so a body reading
    ``F() = k1*(A*B)`` silently denotes the *product* of two other species while
    the model declares a single species named ``A*B``.  For a character BNGL
    cannot lex at all, the model fails later and more loudly, at load.

    Reported rather than rewritten, deliberately.  The class cannot be widened
    to cover this alphabet: a class admitting a space also admits ``A - B``, and
    a class admitting a leading digit also matches a bare numeric literal.
    Widening would fix some ids and enlarge the blast radius on all of them.
    """

    for label, attribute, block in _UNSPELLABLE_DECLARATION_NAMESPACES:
        declared = getattr(model, attribute, None) or {}
        for sbml_id in declared:
            if _SBML_ID_RUN.fullmatch(str(sbml_id)) is None:
                _record_import_warning(
                    model,
                    f"SBML {label} id {sbml_id!r} contains a character this writer "
                    f"cannot match in expression text, so the {block} reference "
                    f"keeps its source spelling; rename it to a legal SBML SId",
                    category="identifier",
                    severity="dropped",
                )


def _unrepresentable_math_function_reason(
    function_name: str, *, dynamic_delay: bool = False
) -> str:
    """Return the reason an SBML math function has no executable equivalent."""

    if function_name == "delay":
        if dynamic_delay:
            return (
                "BNG3 CVODE evaluates variable delay durations against recorded "
                "simulation history; "
                "libRoadRunner cannot load an SBML model containing delay"
            )
        return (
            "BNG3 CVODE evaluates delay calls with static durations from its "
            "recorded simulation history; libRoadRunner cannot load an SBML "
            "model containing delay"
        )
    if function_name == "rateOf":
        return (
            "the C++ SBML writer serializes the call, but neither the BNG3 "
            "engine nor libRoadRunner can evaluate SBML rateOf semantics"
        )
    return "BNGL has no built-in function with those semantics"


def _unrepresentable_math_function_message(
    function_name: str, *, dynamic_delay: bool = False
) -> str:
    """Describe why an SBML math function has no complete execution path.

    The C++ SBML writer can serialize the SBML Level 3 Version 2 spelling of
    ``delay`` and ``rateOf`` (Core Sec. 3.4.6, "Use of csymbol elements in
    MathML expressions in SBML"), so the remaining boundary is the execution
    path: BNG3 CVODE evaluates delayed history for static durations, while
    libRoadRunner rejects a written model that still uses ``delay``. The
    latter limits independent comparison only; it does not make a delay call
    unsupported by BNG3.
    """

    if function_name == "delay":
        return (
            "SBML delay calls with static or variable durations are executable "
            "in BNG3 CVODE using recorded simulation history; "
            "libRoadRunner cannot load a written model that still uses delay, "
            "so the independent comparison is unavailable."
        )
    return (
        f'SBML math function "{function_name}" is not losslessly representable '
        "in the BNG3 engine/libRoadRunner path: "
        f"{_unrepresentable_math_function_reason(function_name, dynamic_delay=dynamic_delay)}."
    )


def _delay_arguments(expression: str) -> List[Optional[List[str]]]:
    """Return parsed argument lists for each delay call in one expression."""

    calls = []
    pattern = re.compile(r"\bdelay\s*\(", re.IGNORECASE)
    for match in pattern.finditer(expression):
        opening = match.end() - 1
        depth = 1
        closing = opening + 1
        while closing < len(expression) and depth:
            if expression[closing] == "(":
                depth += 1
            elif expression[closing] == ")":
                depth -= 1
            closing += 1
        if depth:
            calls.append(None)
            continue
        arguments = _split_arguments(expression[opening + 1 : closing - 1])
        calls.append(arguments if len(arguments) == 2 else None)
    return calls


def _delay_duration_is_static(expression: str, model: SBMLModel) -> bool:
    """Prove that a delay duration has no mutable or time-dependent inputs."""

    initial_assignment_targets = {
        str(assignment.symbol)
        for assignment in model.initial_assignments
        if assignment.symbol
    }
    changing_symbols = {str(rule.variable) for rule in model.rules if rule.variable} | {
        str(getattr(assignment, "variable", "") or "")
        for event in model.events
        for assignment in event.assignments
        if getattr(assignment, "variable", None)
    }
    expanded = inline_sbml_functions(expression, model.function_definitions)

    def resolve(identifier: str) -> Optional[float]:
        lowered = identifier.lower()
        if lowered == "pi":
            return math.pi
        if lowered == "exponentiale":
            return math.e
        if identifier in changing_symbols or identifier in initial_assignment_targets:
            return None
        parameter = model.parameters.get(identifier)
        if parameter is not None:
            if parameter.constant or identifier not in changing_symbols:
                try:
                    return float(parameter.value)
                except (TypeError, ValueError):
                    return None
        compartment = model.compartments.get(identifier)
        if compartment is not None:
            if compartment.constant or identifier not in changing_symbols:
                try:
                    return float(compartment.size)
                except (TypeError, ValueError):
                    return None
        species = model.species.get(identifier)
        if species is not None and species.constant:
            try:
                compartment = model.compartments.get(species.compartment or "")
                volume = float(compartment.size) if compartment is not None else 1.0
                if species.has_only_substance_units:
                    return (
                        float(species.initial_amount)
                        if species.initial_amount_set
                        else float(species.initial_concentration) * volume
                    )
                if species.initial_concentration_set:
                    return float(species.initial_concentration)
                return float(species.initial_amount) / volume
            except (TypeError, ValueError, ZeroDivisionError):
                return None
        return None

    try:
        return fold_numeric(expanded, resolve) is not None
    except (TypeError, ValueError):
        return False


def _model_has_dynamic_delay(model: SBMLModel, expressions: Iterable[str]) -> bool:
    """Return whether any retained delay call has an unproven duration."""

    for expression in expressions:
        for arguments in _delay_arguments(str(expression or "")):
            if arguments is None or not _delay_duration_is_static(arguments[1], model):
                return True
    return False


def _lower_bounded_event_state_delays(model: SBMLModel, t_end: float) -> int:
    """Fold delayed history that stays at or before simulation start.

    This is exact only for delay calls whose duration is at least the requested
    nonnegative simulation horizon. Their entire queried history is the SBML
    initial state, even if the delayed state changes during the run.
    """
    if math.isnan(t_end) or t_end < 0:
        return 0
    horizon_bounded = math.isfinite(t_end)
    event_targets = {
        str(variable)
        for event in model.events
        for assignment in event.assignments
        for variable, _expression in [_event_assignment(assignment)]
        if variable
    }
    initial_assignment_targets = {
        str(assignment.symbol)
        for assignment in model.initial_assignments
        if assignment.symbol
    }
    time_dependent_ia_targets = {
        str(assignment.symbol)
        for assignment in model.initial_assignments
        if assignment.symbol
        and re.search(r"\btime\b", str(assignment.math or ""), re.IGNORECASE)
    }
    delay_call = re.compile(r"\bdelay\s*\(", re.IGNORECASE)

    def initial_value(target: str) -> Optional[float]:
        target_rules = [rule for rule in model.rules if rule.variable == target]
        if target in initial_assignment_targets:
            assignments = [
                assignment
                for assignment in model.initial_assignments
                if assignment.symbol == target
            ]
            if len(assignments) != 1:
                return None
            expression = re.sub(
                r"\btime\b", "0", str(assignments[0].math or ""), flags=re.I
            )
            return initial_expression(expression, require_immutable_symbols=True)
        if any(rule.type == "assignment" for rule in target_rules):
            return None
        parameter = model.parameters.get(target)
        if parameter is not None:
            return float(parameter.value)
        species = model.species.get(target)
        if species is not None:
            species_compartment = model.compartments.get(species.compartment or "")
            if species.compartment and (
                species_compartment is None
                or any(
                    rule.type == "assignment" and rule.variable == species.compartment
                    for rule in model.rules
                )
                or species.compartment in initial_assignment_targets
            ):
                return None
            volume = (
                float(species_compartment.size)
                if species_compartment is not None
                else 1.0
            )
            amount = float(species.initial_amount)
            concentration = float(species.initial_concentration)
            if species.has_only_substance_units:
                return amount if species.initial_amount_set else concentration * volume
            if species.initial_concentration_set:
                return concentration
            return amount / volume if volume != 0 else None
        compartment = model.compartments.get(target)
        if compartment is not None:
            return float(compartment.size)
        reference_values = [
            float(reference.stoichiometry)
            for reaction in model.reactions.values()
            for reference in (*reaction.reactants, *reaction.products)
            if reference.id == target and not reference.stoichiometry_math
        ]
        if reference_values and all(
            value == reference_values[0] for value in reference_values
        ):
            return reference_values[0]
        return None

    def initial_expression(
        expression: str, *, require_immutable_symbols: bool = False
    ) -> Optional[float]:
        expanded = inline_sbml_functions(expression, model.function_definitions)

        def resolve(identifier: str) -> Optional[float]:
            if identifier.lower() == "pi":
                return math.pi
            if identifier.lower() == "exponentiale":
                return math.e
            if require_immutable_symbols:
                if (
                    identifier in initial_assignment_targets
                    or identifier in event_targets
                ):
                    return None
                if any(rule.variable == identifier for rule in model.rules):
                    return None
                parameter = model.parameters.get(identifier)
                if parameter is not None:
                    return float(parameter.value) if parameter.constant else None
                compartment = model.compartments.get(identifier)
                if compartment is not None:
                    return float(compartment.size) if compartment.constant else None
                species = model.species.get(identifier)
                if species is not None:
                    return initial_value(identifier) if species.constant else None
                return None
            return initial_value(identifier)

        return fold_numeric(expanded, resolve)

    def bounded_constant_expression(
        expression: str, resolving: Optional[Set[str]] = None
    ) -> Optional[float]:
        """Resolve a constant value over the full simulation time interval."""
        direct = initial_expression(expression, require_immutable_symbols=True)
        if direct is not None:
            return direct

        resolving = set(resolving or ())
        value = expression.strip()
        while value.startswith("(") and value.endswith(")"):
            depth = 0
            balanced = True
            for index, character in enumerate(value):
                if character == "(":
                    depth += 1
                elif character == ")":
                    depth -= 1
                    if depth == 0 and index != len(value) - 1:
                        balanced = False
                        break
            if not balanced or depth != 0:
                break
            value = value[1:-1].strip()

        if (match := re.fullmatch(r"if\s*\((.*)\)", value, re.IGNORECASE)) is not None:
            arguments = _split_arguments(match.group(1))
            if len(arguments) == 3:
                condition = time_condition_over_horizon(arguments[0])
                if condition is True:
                    return bounded_constant_expression(arguments[1], resolving)
                if condition is False:
                    return bounded_constant_expression(arguments[2], resolving)
                then_value = bounded_constant_expression(arguments[1], resolving)
                else_value = bounded_constant_expression(arguments[2], resolving)
                if (
                    then_value is not None
                    and else_value is not None
                    and then_value == else_value
                ):
                    return then_value
                return None

        identifier = re.fullmatch(r"[A-Za-z_][A-Za-z0-9_]*", value)
        if identifier is None:
            return None
        symbol = identifier.group(0)
        if (
            symbol in resolving
            or symbol in event_targets
            or symbol in initial_assignment_targets
        ):
            return None
        target_rules = [rule for rule in model.rules if rule.variable == symbol]
        if len(target_rules) != 1 or target_rules[0].type != "assignment":
            return None
        return bounded_constant_expression(
            str(target_rules[0].math or ""), resolving | {symbol}
        )

    def time_condition_over_horizon(expression: str) -> Optional[bool]:
        """Prove a simple affine-in-time comparison has one truth value."""
        if not horizon_bounded:
            return None
        try:
            condition = ast.parse(expression, mode="eval").body
        except (SyntaxError, ValueError):
            return None
        if not isinstance(condition, ast.Compare) or len(condition.ops) != 1:
            return None

        def affine_time(node: ast.AST) -> Optional[Tuple[Fraction, Fraction]]:
            if isinstance(node, ast.Constant) and isinstance(node.value, (int, float)):
                value = int(node.value) if isinstance(node.value, bool) else node.value
                return Fraction(0), Fraction(str(value))
            if isinstance(node, ast.Name):
                if node.id == "time":
                    return Fraction(1), Fraction(0)
                constant = initial_expression(node.id, require_immutable_symbols=True)
                return (
                    (Fraction(0), Fraction(str(constant)))
                    if constant is not None
                    else None
                )
            if isinstance(node, ast.UnaryOp) and isinstance(
                node.op, (ast.UAdd, ast.USub)
            ):
                operand = affine_time(node.operand)
                if operand is None:
                    return None
                sign = Fraction(-1) if isinstance(node.op, ast.USub) else Fraction(1)
                return sign * operand[0], sign * operand[1]
            if not isinstance(node, ast.BinOp):
                return None
            left = affine_time(node.left)
            right = affine_time(node.right)
            if left is None or right is None:
                return None
            if isinstance(node.op, ast.Add):
                return left[0] + right[0], left[1] + right[1]
            if isinstance(node.op, ast.Sub):
                return left[0] - right[0], left[1] - right[1]
            if isinstance(node.op, ast.Mult):
                if left[0] != 0 and right[0] != 0:
                    return None
                if left[0] != 0:
                    return left[0] * right[1], left[1] * right[1]
                if right[0] != 0:
                    return right[0] * left[1], right[1] * left[1]
                return Fraction(0), left[1] * right[1]
            if isinstance(node.op, ast.Div):
                if right[0] != 0 or right[1] == 0:
                    return None
                return left[0] / right[1], left[1] / right[1]
            return None

        left = affine_time(condition.left)
        right = affine_time(condition.comparators[0])
        if left is None or right is None:
            return None
        slope = left[0] - right[0]
        intercept = left[1] - right[1]
        endpoints = (intercept, slope * Fraction(str(t_end)) + intercept)
        low, high = min(endpoints), max(endpoints)
        operator = condition.ops[0]
        if isinstance(operator, ast.Lt):
            return True if high < 0 else False if low >= 0 else None
        if isinstance(operator, ast.LtE):
            return True if high <= 0 else False if low > 0 else None
        if isinstance(operator, ast.Gt):
            return True if low > 0 else False if high <= 0 else None
        if isinstance(operator, ast.GtE):
            return True if low >= 0 else False if high < 0 else None
        if isinstance(operator, ast.Eq):
            if slope == 0:
                return intercept == 0
            return False if high < 0 or low > 0 else None
        if isinstance(operator, ast.NotEq):
            if slope == 0:
                return intercept != 0
            return True if high < 0 or low > 0 else None
        return None

    def affine_time_bounds(expression: str) -> Optional[Tuple[Fraction, Fraction]]:
        """Bound a simple affine-in-time expression on ``[0, t_end]``."""
        if not horizon_bounded:
            return None
        try:
            root = ast.parse(expression, mode="eval").body

            def affine(node: ast.AST) -> Optional[Tuple[Fraction, Fraction]]:
                if isinstance(node, ast.Constant) and isinstance(
                    node.value, (int, float)
                ):
                    if not math.isfinite(float(node.value)):
                        return None
                    return Fraction(0), Fraction(str(node.value))
                if isinstance(node, ast.Name):
                    if node.id == "time":
                        return Fraction(1), Fraction(0)
                    constant = initial_expression(
                        node.id, require_immutable_symbols=True
                    )
                    if constant is None or not math.isfinite(constant):
                        return None
                    return Fraction(0), Fraction(str(constant))
                if isinstance(node, ast.UnaryOp) and isinstance(
                    node.op, (ast.UAdd, ast.USub)
                ):
                    value = affine(node.operand)
                    if value is None:
                        return None
                    sign = (
                        Fraction(-1) if isinstance(node.op, ast.USub) else Fraction(1)
                    )
                    return sign * value[0], sign * value[1]
                if not isinstance(node, ast.BinOp):
                    return None
                left = affine(node.left)
                right = affine(node.right)
                if left is None or right is None:
                    return None
                if isinstance(node.op, ast.Add):
                    return left[0] + right[0], left[1] + right[1]
                if isinstance(node.op, ast.Sub):
                    return left[0] - right[0], left[1] - right[1]
                if isinstance(node.op, ast.Mult):
                    if left[0] != 0 and right[0] != 0:
                        return None
                    if left[0] != 0:
                        return left[0] * right[1], left[1] * right[1]
                    if right[0] != 0:
                        return right[0] * left[1], right[1] * left[1]
                    return Fraction(0), left[1] * right[1]
                if isinstance(node.op, ast.Div):
                    if right[0] != 0 or right[1] == 0:
                        return None
                    return left[0] / right[1], left[1] / right[1]
                return None

            value = affine(root)
            if value is None:
                return None
            slope, intercept = value
            endpoints = (intercept, slope * Fraction(str(t_end)) + intercept)
            lower, upper = min(endpoints), max(endpoints)
            if not math.isfinite(float(lower)) or not math.isfinite(float(upper)):
                return None
            return lower, upper
        except (OverflowError, SyntaxError, TypeError, ValueError, ZeroDivisionError):
            return None

    def affine_trajectory(target: str) -> Optional[Tuple[float, float]]:
        """Prove a target has an independent constant-rate trajectory."""
        initial = initial_value(target)
        if initial is None or not math.isfinite(initial):
            return None
        target_rules = [rule for rule in model.rules if rule.variable == target]
        if any(rule.type == "assignment" for rule in target_rules):
            return None
        if any(
            variable == target
            for event in model.events
            for assignment in event.assignments
            for variable, _expression in [_event_assignment(assignment)]
        ):
            return None

        rate_rule = [rule for rule in target_rules if rule.type == "rate"]
        if rate_rule:
            if len(rate_rule) != 1:
                return None
            derivative = inline_sbml_functions(
                str(rate_rule[0].math or ""), model.function_definitions
            )
            slope = initial_expression(derivative, require_immutable_symbols=True)
            return (initial, slope) if slope is not None else None

        if any(rule.type == "algebraic" for rule in target_rules):
            return None
        parameter = model.parameters.get(target)
        if parameter is not None:
            # A parameter that no rule and no event assignment touches keeps
            # the value its initial assignment gave it at ``t = 0`` for the
            # whole run (SBML Level 3 Version 2 Core, Sec. 3.4.8, "Initial
            # conditions and special considerations"), so its trajectory is
            # constant.
            return (initial, 0.0)

        species = model.species.get(target)
        if species is None:
            return None
        if species.constant or species.boundary_condition:
            return initial, 0.0
        if species.conversion_factor or model.conversion_factor:
            return None
        net_amount_rate = 0.0
        found = False
        for reaction in model.reactions.values():
            references = [
                reference
                for reference in (*reaction.reactants, *reaction.products)
                if reference.species == target
            ]
            if not references:
                continue
            if reaction.fast or reaction.conversion_factor:
                return None
            net_coefficient = 0.0
            for sign, side in (
                (-1.0, reaction.reactants),
                (1.0, reaction.products),
            ):
                for reference in side:
                    if reference.species != target:
                        continue
                    if reference.variable_stoichiometry:
                        return None
                    net_coefficient += sign * float(reference.stoichiometry)
            if net_coefficient == 0:
                continue
            law = reaction.kinetic_law
            expression = str(
                law.get("math", "")
                if isinstance(law, Mapping)
                else getattr(law, "math", "") or ""
            ).strip()
            if not expression:
                return None
            flux = initial_expression(expression, require_immutable_symbols=True)
            if flux is None or not math.isfinite(flux):
                return None
            net_amount_rate += net_coefficient * flux
            found = True
        if not found:
            # An unruled species with no net stoichiometric participation has
            # no state equation; its initial value is constant.
            return initial, 0.0
        if not species.has_only_substance_units:
            compartment = model.compartments.get(species.compartment or "")
            if (
                compartment is None
                or not compartment.constant
                or compartment.size == 0
                or any(rule.variable == species.compartment for rule in model.rules)
                or species.compartment in initial_assignment_targets
                or any(
                    variable == species.compartment
                    for event in model.events
                    for assignment in event.assignments
                    for variable, _expression in [_event_assignment(assignment)]
                )
            ):
                return None
            net_amount_rate /= float(compartment.size)
        return (initial, net_amount_rate) if math.isfinite(net_amount_rate) else None

    def single_fixed_event_lag(expression: str) -> Optional[Tuple[float, float, float]]:
        """Resolve a mutable parameter changed once by a fixed-time event."""
        identifier = re.fullmatch(r"[A-Za-z_][A-Za-z0-9_]*", expression.strip())
        if identifier is None or len(model.events) != 1:
            return None
        symbol = identifier.group(0)
        parameter = model.parameters.get(symbol)
        if (
            parameter is None
            or parameter.constant
            or symbol in initial_assignment_targets
            or any(rule.variable == symbol for rule in model.rules)
        ):
            return None

        event = model.events[0]
        if event.delay or event.priority is not None or len(event.assignments) != 1:
            return None
        if not re.match(r"^\s*geq\s*\(\s*time\s*,", event.trigger, re.IGNORECASE):
            return None
        assignments = [
            _event_assignment(assignment)
            for assignment in event.assignments
            if _event_assignment(assignment)[0] == symbol
        ]
        if len(assignments) != 1:
            return None
        threshold = parse_time_threshold(event.trigger)
        if threshold is None:
            return None
        try:
            initial_duration = initial_value(symbol)
            event_time = initial_expression(threshold, require_immutable_symbols=True)
            assigned_duration = initial_expression(
                assignments[0][1], require_immutable_symbols=True
            )
        except (TypeError, ValueError, OverflowError):
            return None
        if (
            initial_duration is None
            or event_time is None
            or assigned_duration is None
            or not all(
                math.isfinite(value)
                for value in (initial_duration, event_time, assigned_duration)
            )
            or event_time <= 0
            or initial_duration < 0
            or assigned_duration < 0
        ):
            return None
        return event_time, initial_duration, assigned_duration

    def pre_simulation_history(target: str, duration: float) -> Optional[str]:
        """Return the exact history of a delayed symbol before ``t = 0``.

        SBML Level 3 Version 2 Core Sec. 3.4.8 ("Initial conditions and
        special considerations") keeps an ``initialAssignment`` in effect for
        times before the simulation starts: "Any InitialAssignment definition
        continues to take effect. Since these contain mathematical formulas,
        different values may be computed at each time step".  A delayed read
        of such a symbol therefore returns the assignment evaluated at the
        delayed time, not the symbol's value at ``t = 0``.

        The assignment may only depend on time and on symbols that keep the
        same value before the simulation starts; anything else would need the
        history of a symbol this lowering cannot evaluate.

        The history is reconstructed by evaluating the assignment at
        ``time - duration``.  That is exact for the start time SBML assumes,
        ``t0 = 0``: the Atomizer has no ``t_start`` parameter, and SBML
        itself fixes the start time of a simulation at zero.
        """

        if target not in initial_assignment_targets:
            return None
        assignments = [
            assignment
            for assignment in model.initial_assignments
            if str(getattr(assignment, "symbol", "")) == target
        ]
        if len(assignments) != 1:
            return None
        expression = str(getattr(assignments[0], "math", "") or "")
        if not expression:
            return None
        for call in re.finditer(r"\b([A-Za-z_][A-Za-z0-9_]*)\s*\(", expression):
            if call.group(1) in model.function_definitions:
                return None
        for identifier in re.findall(
            r"\b[A-Za-z_][A-Za-z0-9_]*\b(?!\s*\()", expression
        ):
            if identifier.lower() == "time":
                continue
            if identifier in model.species or identifier in model.compartments:
                return None
            if identifier in initial_assignment_targets or identifier in event_targets:
                return None
            parameter = model.parameters.get(identifier)
            if parameter is None or not parameter.constant:
                return None
        return re.sub(
            r"\btime\b",
            f"(time - {duration!r})",
            expression,
            flags=re.IGNORECASE,
        )

    def affine_delayed_value(
        target: str, trajectory: Tuple[float, float], duration: float
    ) -> Optional[str]:
        initial, slope = trajectory
        if duration == 0:
            return target
        history = pre_simulation_history(target, duration)
        if duration >= t_end:
            return repr(initial) if history is None else history
        displacement = slope * duration
        if not math.isfinite(displacement):
            return None
        if history is None:
            history = repr(initial)
        if slope == 0:
            # A state with a constant trajectory holds the same value at every
            # time, so the delayed read is that value.
            return f"if(time < {duration!r}, {history}, {initial!r})"
        return f"if(time < {duration!r}, {history}, ({target} - {displacement!r}))"

    def pre_simulation_expression_history(expr: str, duration: float) -> Optional[str]:
        """Return the exact pre-simulation history of *expr* at ``time - duration``.

        Used when *expr* references ``time`` or a symbol with a time-dependent
        ``initialAssignment`` (SBML L3V2 Core Sec. 3.4.8).
        """
        if re.search(r"\b(?:delay|rateOf)\s*\(", expr, re.IGNORECASE):
            return None
        for call in re.finditer(r"\b([A-Za-z_][A-Za-z0-9_]*)\s*\(", expr):
            if call.group(1) in model.function_definitions:
                return None

        failed = False

        def _replace_ident(match: re.Match) -> str:
            nonlocal failed
            tok = match.group(0)
            if tok == "time":
                return f"(time - {duration!r})"
            if tok in {"pi", "exponentiale", "true", "false", "__Avogadro__"}:
                return tok
            if tok in time_dependent_ia_targets:
                hist = pre_simulation_history(tok, duration)
                if hist is None:
                    failed = True
                    return tok
                return f"({hist})"
            val = initial_value(tok)
            if val is None or not math.isfinite(val):
                failed = True
                return tok
            return repr(val)

        rewritten = re.sub(r"\b[A-Za-z_][A-Za-z0-9_]*\b(?!\s*\()", _replace_ident, expr)
        if failed:
            return None
        return rewritten

    def _expr_uses_time_dependent_pre_history(expr: str) -> bool:
        if re.search(r"\btime\b", expr):
            return True
        if not time_dependent_ia_targets:
            return False
        for ident in re.findall(r"\b[A-Za-z_][A-Za-z0-9_]*\b(?!\s*\()", expr):
            if ident in time_dependent_ia_targets:
                return True
        return False

    unwrapped_delay_ia_symbols: Set[str] = set()

    def _record_unwrapped_ia_symbols(expr: str) -> None:
        for ident in re.findall(r"\b[A-Za-z_][A-Za-z0-9_]*\b(?!\s*\()", expr):
            if ident in time_dependent_ia_targets:
                unwrapped_delay_ia_symbols.add(ident)

    def fold_bounded_delays(
        expression: str, *, lower_affine_state_history: bool = True
    ) -> Tuple[str, int]:
        replacements: List[Tuple[int, int, str]] = []
        position = 0
        while (match := delay_call.search(expression, position)) is not None:
            opening = match.end() - 1
            depth = 1
            closing = opening + 1
            while closing < len(expression) and depth:
                if expression[closing] == "(":
                    depth += 1
                elif expression[closing] == ")":
                    depth -= 1
                closing += 1
            if depth:
                return expression, 0
            call_end = closing
            arguments = _split_arguments(expression[opening + 1 : closing - 1])
            if arguments is None or len(arguments) != 2:
                return expression, 0
            try:
                duration = initial_expression(
                    arguments[1], require_immutable_symbols=True
                )
                if duration is None:
                    duration = bounded_constant_expression(arguments[1])
            except (TypeError, ValueError):
                return expression, 0
            delayed_expression = arguments[0].strip()
            state_match = re.fullmatch(r"[A-Za-z_][A-Za-z0-9_]*", delayed_expression)
            if duration is None and horizon_bounded:
                # A dynamic lag can still be folded when its affine range is
                # valid for the full run and its shifted read stays inside a
                # horizon where the delayed expression is already proven
                # constant. This keeps the duration's domain check and avoids
                # making assumptions about pre-simulation history.
                duration_bounds = affine_time_bounds(arguments[1])
                try:
                    delayed_value = initial_expression(
                        delayed_expression, require_immutable_symbols=True
                    )
                except (TypeError, ValueError, ZeroDivisionError):
                    delayed_value = None
                if delayed_value is None and state_match:
                    delayed_value = bounded_constant_expression(delayed_expression)
                if duration_bounds is not None and delayed_value is not None:
                    duration_low, _duration_high = duration_bounds
                    lag = affine_time_bounds(f"time - ({arguments[1]})")
                    if (
                        duration_low >= 0
                        and math.isfinite(delayed_value)
                        and lag is not None
                        and lag[0] >= 0
                        and lag[1] <= Fraction(str(t_end))
                    ):
                        replacements.append(
                            (match.start(), call_end, repr(delayed_value))
                        )
                        position = call_end
                        continue
            if duration is None and state_match and lower_affine_state_history:
                lag_schedule = single_fixed_event_lag(arguments[1])
                if lag_schedule is not None:
                    trigger_time, before_duration, after_duration = lag_schedule
                    trajectory = affine_trajectory(state_match.group(0))
                    if trajectory is not None:
                        before = affine_delayed_value(
                            state_match.group(0), trajectory, before_duration
                        )
                        after = affine_delayed_value(
                            state_match.group(0), trajectory, after_duration
                        )
                        if before is not None and after is not None:
                            replacement = (
                                before
                                if horizon_bounded and trigger_time > t_end
                                else f"if(time < {trigger_time!r}, {before}, {after})"
                            )
                            replacements.append((match.start(), call_end, replacement))
                            position = call_end
                            continue
            if duration is None or not math.isfinite(duration) or duration < 0:
                _record_unwrapped_ia_symbols(delayed_expression)
                return expression, 0
            if duration == 0:
                replacements.append((match.start(), call_end, delayed_expression))
                position = call_end
                continue
            if 0 < duration < t_end and state_match:
                target = state_match.group(0)
                trajectory = affine_trajectory(target)
                if trajectory is not None:
                    if not lower_affine_state_history:
                        position = call_end
                        continue
                    replacement = affine_delayed_value(target, trajectory, duration)
                    if replacement is not None:
                        replacements.append((match.start(), call_end, replacement))
                        position = call_end
                        continue
            if (not horizon_bounded) or duration < t_end:
                if (
                    lower_affine_state_history
                    and _expr_uses_time_dependent_pre_history(delayed_expression)
                ):
                    pre_hist = pre_simulation_expression_history(
                        delayed_expression, duration
                    )
                    if pre_hist is not None:
                        replacement = (
                            f"if(time < {duration!r}, ({pre_hist}), "
                            f"delay({delayed_expression}, {duration!r}))"
                        )
                        replacements.append((match.start(), call_end, replacement))
                        position = call_end
                        continue
                _record_unwrapped_ia_symbols(delayed_expression)
                return expression, 0
            # The delayed state is read as a whole id: a raw ``A-B`` is one
            # symbol, not the two tokens a formula tokenizer produces, and the
            # event target that writes it is carried raw.
            delayed_symbols = _id_runs(delayed_expression)
            if duration == t_end and any(
                symbol in event_targets
                and event.trigger_initial_value is False
                and any(
                    other_assignment.variable == symbol
                    for other_assignment in event.assignments
                )
                for event in model.events
                for symbol in delayed_symbols
            ):
                # At the single t=0 history boundary, an explicit false
                # trigger initialization may cause an immediate assignment.
                _record_unwrapped_ia_symbols(delayed_expression)
                return expression, 0
            if _expr_uses_time_dependent_pre_history(delayed_expression):
                pre_hist = pre_simulation_expression_history(
                    delayed_expression, duration
                )
                if pre_hist is None:
                    _record_unwrapped_ia_symbols(delayed_expression)
                    return expression, 0
                replacements.append((match.start(), call_end, f"({pre_hist})"))
                position = call_end
                continue
            value = initial_expression(delayed_expression)
            if value is None or not math.isfinite(value):
                _record_unwrapped_ia_symbols(delayed_expression)
                return expression, 0
            replacements.append((match.start(), call_end, repr(value)))
            position = call_end
        if not replacements:
            return expression, 0
        for start, end, value in reversed(replacements):
            expression = expression[:start] + value + expression[end:]
        return expression, len(replacements)

    lowered = 0
    for rule in model.rules:
        if not rule.math:
            continue
        rule.math, count = fold_bounded_delays(rule.math)
        lowered += count
    for function in model.function_definitions.values():
        expression = str(getattr(function, "math", "") or "")
        if expression:
            function.math, count = fold_bounded_delays(expression)
            lowered += count
    for assignment in model.initial_assignments:
        expression = str(getattr(assignment, "math", "") or "")
        if expression:
            assignment.math, count = fold_bounded_delays(expression)
            lowered += count
    for event in model.events:
        if event.trigger:
            event.trigger, count = fold_bounded_delays(
                event.trigger, lower_affine_state_history=False
            )
            lowered += count
        for assignment in event.assignments:
            variable, expression = _event_assignment(assignment)
            if not expression:
                continue
            folded, count = fold_bounded_delays(
                expression, lower_affine_state_history=False
            )
            if not count:
                continue
            if isinstance(assignment, dict):
                assignment["math"] = folded
            elif hasattr(assignment, "math"):
                assignment.math = folded
            lowered += count
    for reaction in model.reactions.values():
        law = reaction.kinetic_law
        expression = str(
            law.get("math", "")
            if isinstance(law, Mapping)
            else getattr(law, "math", "") or ""
        )
        if expression:
            folded, count = fold_bounded_delays(expression)
            if count:
                if isinstance(law, dict):
                    law["math"] = folded
                else:
                    law.math = folded
                lowered += count
        for reference in (*reaction.reactants, *reaction.products):
            expression = str(reference.stoichiometry_math or "")
            if not expression:
                continue
            folded, count = fold_bounded_delays(expression)
            if count:
                try:
                    value = float(folded)
                except ValueError:
                    continue
                if not math.isfinite(value):
                    continue
                reference.stoichiometry = value
                reference.stoichiometry_math = ""
                reference.stoichiometry_set = True
                reference.variable_stoichiometry = False
                lowered += count

    # An initial assignment is evaluated once, at the start of the simulation
    # (SBML Level 3 Version 2 Core, Sec. 3.4.8, "Initial conditions and
    # special considerations"): a symbol that no rule and no event assignment
    # touches keeps the value it had at ``t = 0`` for the whole run.  The
    # pre-simulation history has already been folded into the delayed reads
    # above, so an assignment that reads the simulation time may now be
    # reduced to that value instead of being re-evaluated at every time.
    for assignment in model.initial_assignments:
        symbol = str(getattr(assignment, "symbol", "") or "")
        expression = str(getattr(assignment, "math", "") or "")
        if not symbol or symbol in model.species:
            continue
        if symbol in unwrapped_delay_ia_symbols:
            continue
        if not re.search(r"\btime\b", expression):
            continue
        if any(rule.variable == symbol for rule in model.rules):
            continue
        if any(
            getattr(event_assignment, "variable", None) == symbol
            for event in model.events
            for event_assignment in event.assignments
        ):
            continue
        value = initial_value(symbol)
        if value is None or not math.isfinite(value):
            continue
        assignment.math = repr(value)

    if not lowered:
        return 0
    horizon_note = (
        f"for simulation horizon t <= {t_end:g}."
        if horizon_bounded
        else "for all simulation times t >= 0."
    )
    _record_import_warning(
        model,
        "SBML delay calls with zero duration, bounded initial history, "
        "provable affine-state history, or a constant value over a bounded "
        f"dynamic-delay interval were lowered exactly {horizon_note}",
        category="delay",
        severity="info",
    )

    reaction_expressions = []
    for reaction in model.reactions.values():
        law = reaction.kinetic_law
        reaction_expressions.append(
            str(
                law.get("math", "")
                if isinstance(law, Mapping)
                else getattr(law, "math", "") or ""
            )
        )
    expressions = [
        *(str(rule.math or "") for rule in model.rules),
        *(str(function.math or "") for function in model.function_definitions.values()),
        *(str(assignment.math or "") for assignment in model.initial_assignments),
        *reaction_expressions,
        *(
            str(expression or "")
            for event in model.events
            for expression in (
                event.trigger,
                event.delay,
                event.priority,
                *(assignment.math for assignment in event.assignments),
            )
        ),
    ]
    if not any(
        re.search(r"\bdelay\s*\(", expression, re.IGNORECASE)
        for expression in expressions
    ):
        model.import_warnings = [
            warning
            for warning in model.import_warnings
            if not (
                warning.get("category") == "mathml"
                and "delay" in str(warning.get("message", "")).lower()
            )
        ]
    return lowered


def _lowerable_species_assignment_rules(
    model: SBMLModel,
) -> "OrderedDict[str, SBMLRule]":
    """Return dynamic species assignment rules that can be emitted as functions.

    A species assignment rule is algebraic rather than a population state.  A
    zero-argument BNGL function is an exact representation when the target is
    not an event target or part of an ambiguous or cyclic assignment-rule set.
    Reaction stoichiometry for algebraic targets is removed below: assignment
    rules, rather than reaction populations, own those species values.
    """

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
        if variable in candidates:
            duplicate_targets.add(variable)
        else:
            candidates[variable] = rule

    for variable in duplicate_targets:
        candidates.pop(variable, None)

    candidates = OrderedDict(
        (
            variable,
            rule,
        )
        for variable, rule in candidates.items()
        if variable not in event_targets
    )
    if not candidates:
        return candidates

    # Assignment functions may reference one another.  Reject cycles as a
    # group; C++ function evaluation is intentionally not a cyclic algebraic
    # solver and must not recurse indefinitely on malformed input.
    standardized_candidates = {
        variable: standardize_name(variable) for variable in candidates
    }
    dependencies: Dict[str, Set[str]] = {}
    for variable, rule in candidates.items():
        math = rule.math
        dependencies[variable] = {
            dependency
            for dependency in candidates
            if dependency != variable
            and (dependency in math or standardized_candidates[dependency] in math)
            and (
                re.search(rf"\b{re.escape(dependency)}\b", rule.math)
                or re.search(
                    rf"\b{re.escape(standardized_candidates[dependency])}\b", math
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

    for variable in candidates:
        visit(variable)
    for variable in cyclic:
        candidates.pop(variable, None)
    return candidates


def _update_event_translation_warning(
    model: SBMLModel,
    event_result: object,
    native_event_block: object = None,
    native_event_count: int = 0,
) -> None:
    """Make the event diagnostic reflect the executable lowering result."""

    converted = int(getattr(event_result, "converted", 0) or 0)
    untranslated = list(getattr(event_result, "untranslated", []) or [])
    horizon_limited = int(getattr(event_result, "horizon_limited", 0) or 0)
    if native_event_block:
        message = f"{native_event_count} SBML event(s) lowered to the native BNG3 event runtime"
        if converted:
            message += f"; {converted} event(s) lowered to scheduled actions"
        message += (
            ", which detects trigger rising edges and applies the assignments "
            "at the corresponding execution instant."
        )
        for warning in getattr(model, "import_warnings", []) or []:
            if warning.get("category") != "event":
                continue
            warning.message = message
            warning.severity = "info"
            warning.count = len(model.events)
        return
    if not converted and not untranslated:
        if horizon_limited:
            message = (
                f"{horizon_limited} SBML event(s) are proven to make no state "
                "changes through the configured simulation horizon; no "
                "scheduled actions are required."
            )
            for warning in getattr(model, "import_warnings", []) or []:
                if warning.get("category") != "event":
                    continue
                warning.message = message
                warning.severity = "info"
                warning.count = len(model.events)
                return
        if model.events:
            message = (
                f"{len(model.events)} SBML event(s) were proven not to fire; "
                "no scheduled actions are required."
            )
            for warning in getattr(model, "import_warnings", []) or []:
                if warning.get("category") != "event":
                    continue
                warning.message = message
                warning.severity = "info"
                warning.count = len(model.events)
                return
        return
    if untranslated:
        message = (
            f"{len(model.events)} SBML event(s) parsed; {converted} fixed-time "
            f"event(s) lowered to scheduled actions, while {len(untranslated)} "
            "state-dependent or non-constant event(s) remain untranslated."
        )
        severity = "dropped"
    else:
        message = (
            f"{converted} fixed-time, constant-valued SBML event(s) lowered to "
            "scheduled BNGL actions; trigger-time semantics are represented by "
            "explicit simulation phase boundaries."
        )
        severity = "info"
    for warning in getattr(model, "import_warnings", []) or []:
        if warning.get("category") != "event":
            continue
        warning.message = message
        warning.severity = severity
        warning.count = len(model.events)
        return


def _curated_parameter_value(model: SBMLModel, parameter_id: str, value: object) -> str:
    """Emit exact IEEE non-finite values as executable BNGL expressions."""

    try:
        number = float(value)
    except (TypeError, ValueError):
        return str(value)
    if math.isnan(number):
        return "sqrt(-1)"
    if math.isinf(number):
        return "-exp(1000)" if number < 0 else "exp(1000)"
    return _number(number)


def _reaction_flux_math(
    reaction: SBMLReaction,
    model: SBMLModel,
    reaction_id: str,
    replace_loc_params: bool,
) -> str:
    """Return the reaction's own kinetic law with its local parameters resolved.

    A law that names another reaction is *not* resolved here: the caller
    that inlines a reaction's rate into a rule resolves it, and resolving it
    here as well would make two reactions that name each other recurse.
    """

    math_expression = get_kinetic_math(reaction.kinetic_law)
    kinetic_law = reaction.kinetic_law
    local_parameters = (
        kinetic_law.get("localParameters", [])
        if isinstance(kinetic_law, Mapping)
        else getattr(kinetic_law, "local_parameters", [])
    )
    for parameter in local_parameters or []:
        parameter_id = getattr(parameter, "id", None)
        if parameter_id is None and isinstance(parameter, Mapping):
            parameter_id = parameter.get("id")
        parameter_value = getattr(parameter, "value", None)
        if parameter_value is None and isinstance(parameter, Mapping):
            parameter_value = parameter.get("value")
        if parameter_id:
            replacement = (
                _curated_parameter_value(model, str(parameter_id), parameter_value)
                if replace_loc_params
                else standardize_name(f"{reaction_id}_{parameter_id}")
            )
            math_expression = re.sub(
                rf"\b{re.escape(str(parameter_id))}\b",
                replacement,
                math_expression,
            )
    return extend_function(math_expression, {}, model.function_definitions)


def _reaction_rate_expression(
    reaction_id: str,
    reaction: SBMLReaction,
    model: SBMLModel,
    assignment_rule_variables: Set[str],
    observable_converted_rules: Set[str],
    species_with_conc_functions: Set[str],
    sbml_to_bngl_id: Mapping[str, str],
    rate_rule_variables: Optional[Set[str]] = None,
    replace_loc_params: bool = True,
    prepared_math: Optional[str] = None,
) -> Optional[str]:
    """Return the BNGL expression of a reaction's SBML rate.

    SBML Level 3 Version 2 Core, Sec. 4.11.8: "The value of the ``id``
    attribute of a Reaction can be used as the content of a ``ci`` element in
    MathML formulas elsewhere in the model.  Such a ``ci`` element or symbol
    represents the rate of the given reaction as given by the reaction's
    KineticLaw object."  Sec. 4.2.5 makes that rate the rate of change of
    the reaction's *extent*, and Sec. 4.6 makes a species' value its amount
    when it has ``hasOnlySubstanceUnits="true"`` and its concentration
    otherwise.  The expression is therefore the source kinetic law with the
    source species' values, and it is a function of the state: it has to be
    evaluated along the trajectory, not frozen at the initial state.

    ``prepared_math`` supplies an already-prepared kinetic law.  The reaction
    rule's own preparation is used for the rate the model states, because
    that preparation resolves a law that names another reaction into that
    reaction's rate.
    """

    if prepared_math is None:
        prepared_math = _reaction_flux_math(
            reaction, model, reaction_id, replace_loc_params
        )
        if not prepared_math.strip():
            return _MISSING_KINETIC_RATE_FALLBACK
    model_cache = _active_model_cache(model)
    compartment_ids = (
        model_cache.get_compartment_ids()
        if model_cache is not None
        else list(model.compartments)
    )
    try:
        flux = bngl_function(
            prepared_math,
            reaction_id,
            [],
            compartment_ids,
            parameter_dict=model.parameters,
            assignment_rule_variables=assignment_rule_variables,
            observable_converted_rules=observable_converted_rules,
            species_with_conc_functions=species_with_conc_functions,
            sbml_to_bngl_id=sbml_to_bngl_id,
            rate_rule_variables=rate_rule_variables or set(),
            reserved_amt_names=_reserved_model_names(model),
            protected=_protected_math_names(model),
        )
    except (TypeError, ValueError, re.error):
        return None
    return flux


# The BNGL built-in functions a lowered SBML expression may name.  A rate
# expression that names anything else would be an unresolved symbol in the
# generated model, so the reaction keeps no rate output at all rather than
# an output that the model cannot evaluate.
_BNGL_BUILTIN_FUNCTIONS = frozenset(
    {
        "Abs",
        "Arrhenius",
        "Hill",
        "If",
        "MM",
        "MM2",
        "Sat",
        "abs",
        "acos",
        "acosh",
        "asin",
        "asinh",
        "atan",
        "atanh",
        "avg",
        "cos",
        "cosh",
        "eulerian",
        "exp",
        "hill",
        "if",
        "ln",
        "log",
        "log10",
        "log2",
        "max",
        "min",
        "mm",
        "mratio",
        "piecewise",
        "piecewise_undefined",
        "pow",
        "power",
        "quotient",
        "rem",
        "rint",
        "sat",
        "sin",
        "sinh",
        "sqrt",
        "sum",
        "tan",
        "tanh",
        "t_end",
        "t_start",
        "tfun",
        "time",
    }
)


def _expression_identifiers(expression: str) -> Set[str]:
    """Return the identifier runs of a lowered BNGL expression.

    Numeric literals are removed first so that a value such as ``1e-5`` is
    not read as the identifier ``e-5``.
    """

    text = re.sub(
        r"(?<![A-Za-z_0-9.])\d+(?:\.\d+)?(?:[eE][-+]?\d+)?", " ", str(expression or "")
    )
    return {span.group(0) for span in _SBML_ID_RUN.finditer(text)}


def _reaction_rate_function_name(reaction_id: str, taken: Set[str]) -> str:
    """Return a BNGL-safe, collision-free name for a reaction's rate."""

    base = f"{standardize_name(reaction_id)}_rate"
    name = base
    suffix = 1
    while name in taken:
        name = f"{base}_{suffix}"
        suffix += 1
    return name


def _inline_reaction_fluxes(
    expression: str,
    model: SBMLModel,
    assignment_rule_variables: Set[str],
    observable_converted_rules: Set[str],
    species_with_conc_functions: Set[str],
    sbml_to_bngl_id: Mapping[str, str],
    replace_loc_params: bool = True,
    exclude_reaction_id: Optional[str] = None,
) -> str:
    """Inline reaction IDs used as SBML ``rateOf`` expressions."""

    if not model.reactions:
        return expression
    # Fast path: build reaction-alias lookup once per model snapshot and exit
    # in O(|expression|) when the expression references no reaction ID at all.
    initial_present = _id_runs(expression) | set(
        re.findall(r"[A-Za-z_][A-Za-z0-9_]*", expression)
    )
    if not initial_present:
        return expression
    rxn_keys = tuple(model.reactions.keys())
    rxn_index = getattr(model, "_cached_reaction_alias_index", None)
    if (
        rxn_index is None
        or rxn_index[0] is not model.reactions
        or rxn_index[1] != rxn_keys
    ):
        alias_to_id: Dict[str, str] = {}
        aliases_map: Dict[str, tuple[str, ...]] = {}
        for reaction_id in rxn_keys:
            raw_id = str(reaction_id)
            std_id = standardize_name(raw_id)
            aliases_map[raw_id] = (raw_id, std_id)
            alias_to_id.setdefault(raw_id, raw_id)
            alias_to_id.setdefault(std_id, raw_id)
        rxn_index = (model.reactions, rxn_keys, alias_to_id, aliases_map)
        try:
            setattr(model, "_cached_reaction_alias_index", rxn_index)
        except Exception:
            pass
    alias_to_id = rxn_index[2]
    reaction_aliases = rxn_index[3]
    if not any(
        token in alias_to_id
        and not (exclude_reaction_id and alias_to_id[token] == str(exclude_reaction_id))
        for token in initial_present
    ):
        return expression

    defined = set(model.parameters) | set(model.species)
    defined.update(
        standardize_name(name) for name in (*model.parameters, *model.species)
    )
    defined.update(assignment_rule_variables)
    defined.update(standardize_name(name) for name in assignment_rule_variables)
    for function_id, function in model.function_definitions.items():
        defined.add(function_id)
        defined.add(standardize_name(function_id))
        if getattr(function, "name", ""):
            defined.add(function.name)
            defined.add(standardize_name(function.name))

    cache: Dict[str, Optional[str]] = {}

    def reaction_flux(reaction_id: str, reaction: SBMLReaction) -> Optional[str]:
        if reaction_id in cache:
            return cache[reaction_id]
        flux = _reaction_rate_expression(
            reaction_id,
            reaction,
            model,
            assignment_rule_variables,
            observable_converted_rules,
            species_with_conc_functions,
            sbml_to_bngl_id,
            replace_loc_params=replace_loc_params,
        )
        cache[reaction_id] = flux
        return flux

    result = expression
    # A reaction id in the math of a rule denotes that reaction's rate
    # (SBML Level 3 Version 2 Core, Sec. 4.11.8, "Use of reaction identifiers
    # in mathematical expressions": the reaction ``id`` may be used in
    # mathematical formulas to represent the rate of that reaction).
    # Every such reference has to be replaced, not only the first few: a rule
    # that names five reactions must not keep the fifth id in the emitted
    # expression, where it would be an unresolved symbol.
    handled: Set[str] = set()
    while True:
        # A reaction id such as ``R-1`` is one whole id run, not the two tokens
        # a formula tokenizer produces, so the flux has to be selected and
        # replaced by matching whole runs.
        present = _id_runs(result)
        candidates = [
            (reaction_id, reaction)
            for reaction_id, reaction in model.reactions.items()
            if not (
                exclude_reaction_id and str(reaction_id) == str(exclude_reaction_id)
            )
            and str(reaction_id) not in handled
            and not (
                str(reaction_id) in defined
                or standardize_name(str(reaction_id)) in defined
            )
            and present.intersection(reaction_aliases[str(reaction_id)])
        ]
        if not candidates:
            break
        changed = False
        for reaction_id, reaction in candidates:
            reaction_id = str(reaction_id)
            flux = reaction_flux(reaction_id, reaction)
            handled.add(reaction_id)
            if flux is None:
                continue
            rewritten = _rewrite_declared_id_runs(
                result, reaction_aliases[reaction_id], lambda _source: f"({flux})"
            )
            if rewritten == result:
                continue
            result = rewritten
            changed = True
            break
        if not changed:
            break
    return result


def _conversion_factor_for_species(species_id: str, model: SBMLModel) -> Optional[str]:
    """Resolve the effective SBML conversion factor for one species."""

    species = model.species.get(species_id)
    factor_id = (getattr(species, "conversion_factor", None) if species else None) or (
        getattr(model, "conversion_factor", None) or None
    )
    if factor_id is None:
        return None
    factor_std = standardize_name(factor_id)
    parameter = model.parameters.get(factor_id)
    is_constant = True
    if parameter is not None:
        raw_constant = (
            parameter.get("constant", True)
            if isinstance(parameter, Mapping)
            else getattr(parameter, "constant", True)
        )
        is_constant = bool(raw_constant)
    rule_types = {
        rule.type
        for rule in model.rules
        if getattr(rule, "variable", None)
        and standardize_name(str(rule.variable)) == factor_std
    }
    if "rate" in rule_types:
        return _synthetic_amount_observable_name(
            factor_std, _reserved_model_names(model)
        )
    if "assignment" in rule_types:
        return f"{factor_std}()"
    modified_by_event = any(
        standardize_name(str(getattr(assign, "variable", "") or "")) == factor_std
        for event in model.events
        for assign in event.assignments
    )
    referenced_by_algebraic = any(
        rule.type == "algebraic"
        and factor_std
        in {
            standardize_name(tok)
            for tok in re.findall(r"[A-Za-z_][A-Za-z0-9_]*", rule.math or "")
        }
        for rule in model.rules
    )
    if referenced_by_algebraic and not is_constant and not modified_by_event:
        try:
            alg_targets = {standardize_name(t) for t in native_algebraic_targets(model)}
        except ValueError:
            alg_targets = set()
        if factor_std in alg_targets:
            return f"{factor_std}_amt"
    if not is_constant or modified_by_event or referenced_by_algebraic:
        return factor_std
    value = getattr(parameter, "value", None) if parameter is not None else None
    if isinstance(parameter, Mapping):
        value = parameter.get("value")
    try:
        numeric_value = float(value)
    except (TypeError, ValueError):
        numeric_value = None
    if numeric_value is not None and numeric_value == numeric_value:
        return _number(numeric_value)
    return factor_std


def _expr_provably_nonnegative(
    expr_text: str, model: SBMLModel, depth: int = 0
) -> bool:
    if depth > 2 or not str(expr_text or "").strip():
        return False
    try:
        tree = ast.parse(str(expr_text).strip().replace("^", "**"), mode="eval")
    except SyntaxError:
        return False

    assign_targets = {
        standardize_name(str(rule.variable))
        for rule in model.rules
        if rule.type == "assignment" and rule.variable
    }
    rate_rules = {
        standardize_name(str(rule.variable)): str(rule.math or "")
        for rule in model.rules
        if rule.type == "rate" and rule.variable
    }
    event_assigns: Dict[str, List[str]] = {}
    for event in model.events:
        for assign in event.assignments:
            var = getattr(assign, "variable", None)
            if var:
                event_assigns.setdefault(standardize_name(str(var)), []).append(
                    str(getattr(assign, "math", "") or "")
                )

    def _name_nonnegative(name: str) -> bool:
        base = name[:-4] if name.endswith("_amt") else name
        std_base = standardize_name(base)
        if std_base in assign_targets:
            return False
        for assigned_math in event_assigns.get(std_base, ()):
            val = _numeric_value(assigned_math)
            if val is None or not math.isfinite(val) or val < 0:
                return False
        if std_base in rate_rules:
            if not _expr_provably_nonnegative(rate_rules[std_base], model, depth + 1):
                return False
        for pid, param in model.parameters.items():
            if standardize_name(pid) == std_base:
                val = _numeric_value(getattr(param, "value", None))
                return val is not None and math.isfinite(val) and val >= 0
        for sid, sp in model.species.items():
            if standardize_name(sid) == std_base:
                if std_base in rate_rules:
                    val = _numeric_value(
                        sp.initial_amount
                        if sp.initial_amount_set
                        else sp.initial_concentration
                    )
                    return val is not None and math.isfinite(val) and val >= 0
                return True
        for rxn in model.reactions.values():
            for ref in [*rxn.reactants, *rxn.products]:
                if ref.id and standardize_name(str(ref.id)) == std_base:
                    val = _numeric_value(ref.stoichiometry)
                    return val is not None and math.isfinite(val) and val >= 0
        return False

    def _node_nonnegative(node: ast.AST) -> bool:
        if isinstance(node, ast.Constant):
            return (
                isinstance(node.value, (int, float))
                and not isinstance(node.value, bool)
                and math.isfinite(node.value)
                and node.value >= 0
            )
        if isinstance(node, ast.UnaryOp) and isinstance(node.op, ast.UAdd):
            return _node_nonnegative(node.operand)
        if isinstance(node, ast.BinOp) and isinstance(
            node.op, (ast.Add, ast.Mult, ast.Div, ast.Pow)
        ):
            return _node_nonnegative(node.left) and _node_nonnegative(node.right)
        if isinstance(node, ast.Call) and isinstance(node.func, ast.Name):
            fn = node.func.id.lower()
            if fn in {"exp", "abs"} and len(node.args) == 1:
                return True
            if fn.startswith("_c_") and not node.args:
                return _name_nonnegative(node.func.id[3:])
            return False
        if isinstance(node, ast.Name):
            return _name_nonnegative(node.id)
        return False

    return _node_nonnegative(tree.body)


def _variable_stoich_term_nonnegative(
    coeff_expr: str,
    source_flux: str,
    factor_expr: Optional[str],
    model: SBMLModel,
) -> bool:
    if not _expr_provably_nonnegative(coeff_expr, model):
        return False
    if not _expr_provably_nonnegative(source_flux, model):
        return False
    if factor_expr is not None and not _expr_provably_nonnegative(factor_expr, model):
        return False
    return True


def _mixed_conversion_factor_expressions(
    reaction: SBMLReaction, model: SBMLModel
) -> Optional[Dict[str, Optional[str]]]:
    """Return per-species factors when one SBML flux needs multiple scalars."""

    expressions: "OrderedDict[str, Optional[str]]" = OrderedDict()
    for reference in [*reaction.reactants, *reaction.products]:
        if is_ghost_empty_set(reference.species, model):
            continue
        species_id = str(reference.species)
        expressions[species_id] = _conversion_factor_for_species(species_id, model)
    if len(set(expressions.values())) <= 1:
        return None
    return dict(expressions)


def _conversion_factor_for_reaction(
    reaction: SBMLReaction, model: SBMLModel
) -> Optional[str]:
    """Resolve one BNGL-wide scalar, or report an unrepresentable mixed flux."""

    factors = _mixed_conversion_factor_expressions(reaction, model)
    if factors is not None:
        _record_import_warning(
            model,
            f'Reaction "{reaction.id}" has species with differing '
            "conversionFactors; a single BNGL rule cannot apply different "
            "scalars per species, so the factor was not applied.",
            severity="dropped",
        )
        return None
    for factor in [
        _conversion_factor_for_species(str(reference.species), model)
        for reference in [*reaction.reactants, *reaction.products]
        if not is_ghost_empty_set(reference.species, model)
    ]:
        if factor is not None:
            return factor
    return None


def _has_package_warning(model: SBMLModel, package: str) -> bool:
    """Return whether the model carries a diagnostic for an SBML package.

    The parser names a package diagnostic ``package:<name>``; comparing
    against the bare package name never matches, so a guard written against
    the bare name would never fire.
    """

    category = f"package:{package}"
    return any(
        str(warning.get("category") or "") == category
        for warning in model.import_warnings
    )


def write_parameters(
    model: SBMLModel,
    assignment_variables: Optional[Set[str]] = None,
    include_local_parameters: bool = False,
) -> List[str]:
    assignment_variables = assignment_variables or set()
    lines = ["__Avogadro__ 1"]
    for compartment_id, compartment in model.compartments.items():
        size = _numeric_value(compartment.size)
        lines.append(
            f"__compartment_{standardize_name(compartment_id)}__ "
            f"{_number(size if size is not None else 1)}"
        )
    for parameter_id, parameter in model.parameters.items():
        name = standardize_name(parameter_id)
        # These symbols are emitted from compartments and are already present
        # in the BNGL preamble.  Re-emitting them from an SBML round-trip
        # model creates duplicate parameter declarations and an invalid
        # compiled model.
        if (
            name in assignment_variables
            or name == "__Avogadro__"
            or name.startswith("__compartment_")
        ):
            continue
        lines.append(
            f"{name} {_curated_parameter_value(model, parameter_id, parameter.value)}"
        )
    event_targets = {
        standardize_name(str(assignment.variable))
        for event in model.events
        for assignment in event.assignments
        if getattr(assignment, "variable", None)
    }
    rule_targets = {
        standardize_name(str(rule.variable)) for rule in model.rules if rule.variable
    }
    for reaction in model.reactions.values():
        for reference in [*reaction.reactants, *reaction.products]:
            reference_id = str(reference.id or "").strip()
            normalized = standardize_name(reference_id)
            if (
                not reference_id
                or normalized not in event_targets
                or normalized in rule_targets
                or reference_id in model.parameters
                or reference.stoichiometry_math
            ):
                continue
            value = _numeric_value(reference.stoichiometry)
            if value is not None and math.isfinite(value):
                lines.append(f"{normalized} {_number(value)}")
    if include_local_parameters:
        for name, value in _local_parameter_entries(model):
            lines.append(f"{name} {_curated_parameter_value(model, name, value)}")
    return lines


def write_compartments(model: SBMLModel) -> List[str]:
    lines = []
    # For SBML L3 Multi models (where Core's L2 ``outside`` attribute no longer
    # exists), infer cBNGL parent-child adjacency from unique concrete
    # multi:compartmentReference edges whose spatialDimensions differ by 1.
    inferred_outside: Dict[str, str] = {}
    if model.multi_executable and model.multi_compartment_references:
        parent_candidates: Dict[str, Set[str]] = {}
        for parent_id, refs in model.multi_compartment_references.items():
            parent_comp = model.compartments.get(parent_id)
            if parent_comp is None or parent_comp.is_type is True:
                continue
            parent_dim = max(1, int(parent_comp.spatial_dimensions or 3))
            for child_id in refs.values():
                child_comp = model.compartments.get(child_id)
                if child_comp is None or child_comp.is_type is True:
                    continue
                child_dim = max(1, int(child_comp.spatial_dimensions or 3))
                if parent_id != child_id and abs(parent_dim - child_dim) in (0, 1):
                    parent_candidates.setdefault(child_id, set()).add(parent_id)
        for child_id, parents in parent_candidates.items():
            if len(parents) == 1:
                inferred_outside[child_id] = next(iter(parents))

    referenced_as_outside = {
        comp.outside
        for comp in model.compartments.values()
        if getattr(comp, "outside", None)
    } | set(inferred_outside.values())

    for compartment_id, compartment in model.compartments.items():
        if model.multi_executable and compartment.is_type is True:
            continue
        dimension = max(1, int(compartment.spatial_dimensions or 3))
        outside = compartment.outside or inferred_outside.get(compartment_id)
        # SBML Level 3 Core removed the L2 ``outside`` attribute, so Core
        # compartments have no containment graph and act purely as scalar size
        # factors.  In cBNGL, however, a disconnected 2D surface compartment
        # triggers strict surface-adjacency checks that reject all cross-
        # compartment bimolecular rules (3D+2D, 2D+2D).  Promote disconnected
        # non-Multi 2D compartments to dimension 3 in the emitted BNGL header
        # while preserving explicit outside/Multi compartment hierarchies.
        if (
            dimension == 2
            and not model.multi_executable
            and not outside
            and compartment_id not in referenced_as_outside
        ):
            dimension = 3
        size = _numeric_value(compartment.size)
        line = (
            f"{standardize_name(compartment_id)} {dimension} "
            f"{_number(size if size is not None else 1)}"
        )
        if outside and outside in model.compartments:
            parent = model.compartments[outside]
            parent_dimension = int(parent.spatial_dimensions or 3)
            # BNGL declares the enclosing compartment for both nesting
            # directions: a 2D membrane encloses a 3D volume and is itself
            # enclosed by another 3D volume.  Requiring parent = child + 1
            # drops volume-inside-membrane parents (e.g. cyto -> cyto_mem),
            # breaking the topology so cross-compartment rules are rejected.
            if abs(parent_dimension - dimension) == 1 or (
                model.multi_executable
                and parent_dimension == dimension
                and outside != compartment_id
            ):
                line += " " + standardize_name(outside)
        lines.append(line)
    return lines


def write_molecule_types(molecule_types: Sequence[Molecule]) -> List[str]:
    lines = []
    for molecule in molecule_types:
        # Molecule type declarations define available sites/states, not a
        # concrete complex.  Remove instance bond labels before writing them.
        declaration = molecule.copy()
        for component in declaration.components:
            component.bonds = []
        # Pattern output normalizes hyphens across molecule, component, and
        # state identifiers. Apply the same rule here so the declared site
        # schema accepts every emitted pattern.
        value = declaration.str2().replace("-", "_").split("@", 1)[0]
        if "(" not in value:
            value += "()"
        lines.append(value if value.startswith("M_") else "M_" + value)
    return sorted(dict.fromkeys(lines))


def _add_seed_symbol(symbols: Dict[str, float], name: object, value: object) -> bool:
    number = _numeric_value(value)
    if number is None or name is None:
        return False
    text = str(name)
    symbols[text] = number
    symbols[standardize_name(text)] = number
    return True


def _set_seed_symbol_if_changed(
    symbols: Dict[str, float], name: object, value: object
) -> bool:
    """Set a resolved value and report whether it changed."""

    number = _numeric_value(value)
    if number is None or name is None:
        return False
    text = str(name)
    aliases = (text, standardize_name(text))
    changed = any(alias not in symbols or symbols[alias] != number for alias in aliases)
    _add_seed_symbol(symbols, text, number)
    return changed


def _prepare_seed_expression(expression: str, model: SBMLModel) -> str:
    """Expand SBML function definitions and reaction-ID fluxes for t=0 seed folding."""

    result = str(expression or "")
    if not result.strip():
        return result
    if getattr(model, "function_definitions", None):
        result = extend_function(result, {}, model.function_definitions)
    reactions = getattr(model, "reactions", None)
    if not reactions:
        return result
    defined = (
        set(model.parameters)
        | set(model.species)
        | set(model.compartments)
        | set(model.function_definitions)
    )
    defined.update(standardize_name(str(name)) for name in list(defined))
    handled: Set[str] = set()
    for _ in range(len(reactions) + 1):
        present = _id_runs(result) | set(re.findall(r"[A-Za-z_][A-Za-z0-9_]*", result))
        changed = False
        for reaction_id, reaction in reactions.items():
            raw_id = str(reaction_id)
            std_id = standardize_name(raw_id)
            if raw_id in handled or raw_id in defined or std_id in defined:
                continue
            aliases = {raw_id, std_id}
            if not present.intersection(aliases):
                continue
            handled.add(raw_id)
            flux = _reaction_flux_math(reaction, model, raw_id, replace_loc_params=True)
            if not flux or not flux.strip():
                continue
            rewritten = _rewrite_declared_id_runs(
                result, aliases, lambda _source, flux=flux: f"({flux})"
            )
            if rewritten != result:
                result = rewritten
                changed = True
                break
        if not changed:
            break
    if getattr(model, "function_definitions", None):
        result = extend_function(result, {}, model.function_definitions)
    return result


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
    value = _evaluate_arithmetic(result)
    if value is not None:
        return value
    return _safe_numeric_expression(result, {})


def _species_reference_stoichiometry_symbols(
    model: SBMLModel,
) -> "OrderedDict[str, Optional[float]]":
    """Return each species-reference id and its effective ``stoichiometry``.

    SBML Level 3 Version 2 Core Sec. 4.11.3 gives a ``speciesReference`` id
    the meaning of a model-level symbol whose value is that reference's
    stoichiometry.  The ``stoichiometry`` attribute supplies that symbol's
    time-zero value unless an initial assignment defines the same symbol.
    A reference without the attribute has no attribute value (``None``): its
    time-zero stoichiometry has to come from an initial assignment or from
    another SBML construct, and the default of 1 would be an approximation.

    The number reported is the reference's *effective* stoichiometry: the
    parser folds an initial assignment or a rule that targets the reference
    id into ``reference.stoichiometry`` in place, so it is not necessarily the
    literal attribute value any more.
    """

    values: "OrderedDict[str, Optional[float]]" = OrderedDict()
    for reaction in model.reactions.values():
        for reference in [*reaction.reactants, *reaction.products]:
            reference_id = _species_reference_id(reference)
            if not reference_id or reference_id in values:
                continue
            values[reference_id] = _species_reference_stoichiometry(reference)
    return values


def _species_reference_id(reference: object) -> str:
    """Return a species reference's ``id``.

    The writer accepts either an IR ``SBMLSpeciesReference`` or a mapping
    with the same keys, so this helper reads both shapes.
    """

    reference_id = getattr(reference, "id", None)
    if reference_id is None and isinstance(reference, Mapping):
        reference_id = reference.get("id")
    return str(reference_id or "").strip()


def _species_reference_stoichiometry(reference: object) -> Optional[float]:
    """Return a species reference's effective ``stoichiometry`` value.

    A reference without a ``stoichiometry`` attribute has no attribute value
    (``None``): its time-zero stoichiometry has to come from an initial
    assignment or from another SBML construct, and the default of 1 would be
    an approximation.
    """

    if isinstance(reference, Mapping):
        stoichiometry_set = "stoichiometry" in reference
        raw = reference.get("stoichiometry")
    else:
        stoichiometry_set = bool(getattr(reference, "stoichiometry_set", False))
        raw = getattr(reference, "stoichiometry", None)
    if not stoichiometry_set:
        return None
    # ``_numeric_value`` already rejects values that are not finite numbers.
    return _numeric_value(raw)


def _species_reference_stoichiometry_undefined_reason(
    model: SBMLModel, symbol_id: str
) -> str:
    """State why a species-reference stoichiometry symbol has no t=0 value.

    SBML Level 3 Version 2 Core Sec. 4.11.3 makes a ``speciesReference`` id a
    model-level symbol whose time-zero value is the reference's
    ``stoichiometry`` attribute unless an initial assignment defines the same
    symbol, in which case the attribute is ignored; a rule may also target
    the symbol.  Saying that the source model "supplies neither" is only
    true when it really does supply neither, so the reason names the
    construct that was supposed to supply the value instead.
    """

    preamble = (
        "SBML Level 3 Version 2 Core Sec. 4.11.3 takes it from the species "
        "reference's stoichiometry attribute or from an initial assignment, "
    )
    if any(
        str(getattr(assignment, "symbol", "") or "") == symbol_id
        for assignment in model.initial_assignments
    ):
        return (
            preamble + "and the source model's initial assignment for it could not be "
            "resolved to a number at t=0."
        )
    if any(
        str(getattr(rule, "variable", "") or "") == symbol_id
        and getattr(rule, "type", "") == "assignment"
        for rule in model.rules
    ):
        return (
            preamble + "and the source model's assignment rule for it could not be "
            "resolved to a number at t=0."
        )
    return preamble + "and the source model supplies neither."


def _seed_symbol_values(
    model: SBMLModel, seed_species: Sequence[SeedSpeciesEntry]
) -> tuple[Dict[str, float], Dict[str, float]]:
    """Resolve numeric SBML values needed by expression-valued seed species.

    Initial values are established in SBML specification order (Sec. 3.4.8,
    "Initial conditions and special considerations", lists the steps that
    establish the values at t <= 0):

      1. explicit initial values from attributes (parameter ``value``,
         compartment ``size``, species amount/concentration) form the base;
      2. the assignment rules and the initial assignments form one set of
         assignment statements (Sec. 4.9.5) and are resolved together to a
         fixpoint.  An assignment rule holds for all time, t >= 0, and
         overrides the value assigned to its target by the object defining
         that symbol (Sec. 4.9.3), so an initial assignment that reads a
         rule-defined variable observes the rule's value -- the official
         SBML Test Suite requires this (e.g. semantic/00617).  An initial
         assignment that reads another initial assignment's target observes
         that initial assignment's value (Sec. 4.8.5);
      3. a model must not contain both an assignment rule and an initial
         assignment for the same variable: that would be indeterminate
         (Sec. 4.9.3, Sec. 4.8.5).  BNG3 resolves that invalid combination
         deterministically: the initial assignment's value is what the other
         initial assignments observe, and the assignment rule still governs
         the variable's own value in the emitted model.

    A symbol that no construct establishes a value for -- a parameter with no
    value attribute, no rule and no initial assignment -- is underdetermined
    rather than invalid, and SBML stipulates no particular course of action
    for it (Sec. 3.4.9).  BNG3 leaves such a value out of the table instead
    of inventing a 0, so an expression that reads it stays unresolved rather
    than silently becoming 0.

    Seed species expressions are folded last so their resolved amounts become
    available to later retries of the initial-assignment loop.
    """

    symbols: Dict[str, float] = {}
    rule_values: Dict[str, float] = {}
    ia_values: Dict[str, float] = {}
    _add_seed_symbol(symbols, "__Avogadro__", 1)
    # SBML initial assignments are evaluated at t=0.  Treat the built-in time
    # symbol as that initial value so expression-valued seeds become numeric
    # BNGL seed amounts instead of invalid runtime expressions.
    _add_seed_symbol(symbols, "time", 0)

    initial_assignment_symbols = {
        str(getattr(assignment, "symbol", "") or "")
        for assignment in model.initial_assignments
        if getattr(assignment, "symbol", None)
    }
    assignment_rule_symbols = {
        str(rule.variable)
        for rule in model.rules
        if getattr(rule, "type", "") == "assignment" and getattr(rule, "variable", None)
    }
    overridden_t0_keys = {
        standardize_name(symbol)
        for symbol in (initial_assignment_symbols | assignment_rule_symbols)
    }
    alg_symbol_keys = {
        standardize_name(token)
        for rule in model.rules
        if getattr(rule, "type", "") == "algebraic" and getattr(rule, "math", None)
        for token in re.findall(r"\b[A-Za-z_][A-Za-z0-9_]*\b", str(rule.math))
    }

    # --- Base: explicit initial values from attributes ---------------------
    # A constant parameter defaults to 0 when SBML omits its ``value``
    # attribute.  A non-constant parameter without a ``value`` attribute has
    # no established value (Sec. 3.4.9), so it is deliberately left out of
    # the table rather than filled in with a 0.
    for parameter_id, parameter in model.parameters.items():
        norm = standardize_name(str(parameter_id))
        if norm in overridden_t0_keys:
            continue
        if parameter.value_set or parameter.constant:
            _add_seed_symbol(symbols, parameter_id, parameter.value)
    for compartment_id, compartment in model.compartments.items():
        norm = standardize_name(str(compartment_id))
        if norm in overridden_t0_keys:
            continue
        size = getattr(compartment, "size", None)
        _add_seed_symbol(symbols, compartment_id, size)
        _add_seed_symbol(
            symbols,
            f"__compartment_{standardize_name(compartment_id)}__",
            size,
        )

    # SBML Level 3 Version 2 Core Sec. 4.11.3 gives a ``speciesReference`` id
    # the meaning of a model-level symbol whose value is that reference's
    # stoichiometry.  The symbol's time-zero value is the ``stoichiometry``
    # attribute unless an initial assignment defines the same symbol, in
    # which case Sec. 4.11.3 says the attribute is ignored.  Seed the symbol
    # with the attribute value here; the initial-assignment pass below
    # replaces it where the source model assigns one.
    for reference_id, value in _species_reference_stoichiometry_symbols(model).items():
        if (
            value is None
            or reference_id in initial_assignment_symbols
            or standardize_name(reference_id) in overridden_t0_keys
        ):
            continue
        if reference_id in symbols or standardize_name(reference_id) in symbols:
            continue
        _add_seed_symbol(symbols, reference_id, value)

    species_ids = set(model.species)
    standardized_species_ids = {
        standardize_name(species_id) for species_id in species_ids
    }

    def is_species(identifier: object) -> bool:
        value = str(identifier or "")
        return (
            value in species_ids or standardize_name(value) in standardized_species_ids
        )

    def resolved_values() -> Dict[str, float]:
        """The values that are visible while an expression is resolved.

        The initial assignments and the assignment rules are resolved
        together, and this view decides which value each variable shows:

        * a variable an initial assignment has established shows that
          initial assignment's value, so one initial assignment may reference
          another;
        * otherwise a variable an assignment rule defines shows the rule's
          value, because an assignment rule holds for all time and its target
          already carries that value at t=0;
        * otherwise the variable shows its declared attribute value.

        A variable named by both an assignment rule and an initial assignment
        is not valid SBML (Sec. 4.9.3), so that case is not specified.  This
        view merges the two maps in that order, so it holds the initial
        assignment's value for such a variable; the assignment rule still
        governs the variable's own value in the emitted model.
        """

        merged = dict(symbols)
        merged.update(rule_values)
        merged.update(ia_values)
        return merged

    def _has_known_initial_quantity(species: object, model: SBMLModel) -> bool:
        """Whether the source model defines a species' initial quantity."""

        if getattr(species, "initial_amount_set", False) or getattr(
            species, "initial_concentration_set", False
        ):
            return True
        identifier = str(getattr(species, "id", "") or "")
        return any(
            str(getattr(assignment, "symbol", "") or "") == identifier
            for assignment in model.initial_assignments
        )

    compartment_names = {
        str(compartment_id): standardize_name(str(compartment_id))
        for compartment_id in model.compartments
    }

    def set_compartment_size(
        values: Dict[str, float], identifier: object, value: Optional[float]
    ) -> bool:
        """Carry a resolved compartment size into its volume symbol.

        An assignment rule (or an initial assignment) on a compartment replaces
        its ``size`` attribute for every simulation time, including t=0 (SBML
        Level 3 Version 2 Core, Sec. 4.8.5).  The seed expressions of the
        species in that compartment use the volume parameter, so it has to
        carry the resolved size rather than the ignored attribute value.
        """

        if value is None:
            return False
        name = compartment_names.get(str(identifier))
        if name is None:
            return False
        return _set_seed_symbol_if_changed(values, f"__compartment_{name}__", value)

    protected = _protected_math_names(model)
    for _ in range(12):
        changed = False
        # Function definitions that resolve to constants are available to the
        # assignment rules and initial assignments below.
        for function_id, function in model.function_definitions.items():
            if getattr(function, "arguments", None):
                continue
            candidates = [function_id, getattr(function, "name", "") or function_id]
            if any(
                candidate in symbols or standardize_name(candidate) in symbols
                for candidate in candidates
            ):
                continue
            value = _substitute_seed_symbols(
                _prepare_seed_expression(
                    str(getattr(function, "math", "") or ""), model
                ),
                resolved_values(),
                protected=protected,
            )
            if value is not None:
                for candidate in candidates:
                    changed = _add_seed_symbol(symbols, candidate, value) or changed

        # The assignment rules and the initial assignments are resolved
        # together to a fixpoint; ``resolved_values`` decides which value
        # each variable shows.  The rules are resolved first in each pass, so
        # an initial assignment that reads a rule-defined variable observes
        # the rule's value.  The rule value is kept in its own map so that
        # resolving a rule never overwrites an initial assignment for the
        # same variable.  Species assignment rules are handled elsewhere
        # (_fold_static_species_assignments) and are not resolved here.
        for rule in model.rules:
            variable = getattr(rule, "variable", None)
            if not variable or getattr(rule, "type", "") != "assignment":
                continue
            value = _substitute_seed_symbols(
                _prepare_seed_expression(str(getattr(rule, "math", "") or ""), model),
                resolved_values(),
                protected=protected,
            )
            if value is None:
                continue
            changed = (
                _set_seed_symbol_if_changed(rule_values, variable, value) or changed
            )
            changed = set_compartment_size(rule_values, variable, value) or changed

        # The initial assignments replace the declared value of their target,
        # and one of them may reference a variable that another initial
        # assignment defines, so they are resolved against each other too.
        for assignment in model.initial_assignments:
            symbol = getattr(assignment, "symbol", "")
            value = _substitute_seed_symbols(
                _prepare_seed_expression(
                    str(getattr(assignment, "math", "") or ""), model
                ),
                resolved_values(),
                protected=protected,
            )
            if value is None:
                continue
            changed = _set_seed_symbol_if_changed(ia_values, symbol, value) or changed
            changed = set_compartment_size(ia_values, symbol, value) or changed

        for seed in seed_species:
            identifier = seed.sbml_id
            values = resolved_values()
            species = model.species.get(identifier)
            norm_id = standardize_name(identifier)
            if (
                identifier in values
                or norm_id in values
                or norm_id in overridden_t0_keys
                or (
                    species is not None
                    and not getattr(species, "constant", False)
                    and norm_id in alg_symbol_keys
                )
            ):
                continue
            species = model.species.get(identifier)
            if species is not None and not _has_known_initial_quantity(species, model):
                # SBML Level 3 Version 2 Core Sec. 4.6.4 ("The initialAmount,
                # initialConcentration, and substanceUnits attributes"):
                # "Missing
                # initialAmount and initialConcentration values implies that
                # their values either are unknown, or to be obtained from an
                # external source, or determined by an initial assignment or
                # other SBML construct elsewhere in the model."  An unknown
                # initial quantity must not resolve an expression: the
                # Atomizer's zero seed for such a species is a placeholder,
                # not a value the source model defines.
                continue
            value = _substitute_seed_symbols(
                _prepare_seed_expression(str(seed.concentration), model),
                values,
                protected=protected,
            )
            if value is None:
                continue
            species = model.species.get(identifier)
            compartment_id = getattr(species, "compartment", "") if species else ""
            compartment = model.compartments.get(compartment_id)
            size = _numeric_value(getattr(compartment, "size", None))
            if compartment_id:
                resolved_size = values.get(
                    f"__compartment_{standardize_name(compartment_id)}__"
                )
                if resolved_size not in (None, 0):
                    size = resolved_size
            raw_dims = (
                getattr(compartment, "spatial_dimensions", 3)
                if compartment is not None
                else 3
            )
            dims = 3.0 if raw_dims is None else float(raw_dims)
            is_concentration_species = (
                species is not None
                and not bool(getattr(species, "has_only_substance_units", False))
                and dims != 0
                and size not in (None, 0)
            )
            # In SBML math (initialAssignment / assignmentRule), a species
            # identifier with hasOnlySubstanceUnits=false in a non-0D
            # compartment denotes concentration (amount / volume), whereas
            # hasOnlySubstanceUnits=true denotes substance amount.
            symbol_value = value / size if is_concentration_species else value
            changed = _add_seed_symbol(symbols, identifier, symbol_value) or changed
            if size not in (None, 0):
                _add_seed_symbol(
                    symbols,
                    f"_c_{standardize_name(identifier)}",
                    value / size,
                )
        if not changed:
            break

    return resolved_values(), ia_values


def _freeze_initial_only_parameters(
    model: SBMLModel,
    initial_values: Mapping[str, float],
    *,
    only_symbols: Optional[Set[str]] = None,
) -> None:
    """Emit solved time-zero values of parameters with no runtime controller."""
    controlled = {
        standardize_name(rule.variable) for rule in model.rules if rule.variable
    }
    controlled.update(
        standardize_name(assignment.variable)
        for event in model.events
        for assignment in event.assignments
        if getattr(assignment, "variable", None)
    )
    retained = []
    for assignment in model.initial_assignments:
        symbol = str(assignment.symbol or "")
        target = standardize_name(symbol)
        if only_symbols is not None and target not in only_symbols:
            retained.append(assignment)
            continue
        parameter = model.parameters.get(symbol) or model.parameters.get(target)
        compartment = model.compartments.get(symbol) or model.compartments.get(target)
        value = initial_values.get(symbol)
        if value is None:
            value = initial_values.get(target)
        if value is None or not math.isfinite(value) or target in controlled:
            retained.append(assignment)
            continue
        if parameter is not None:
            parameter.value = value
            parameter.value_set = True
        elif compartment is not None:
            compartment.size = value
            compartment.size_set = True
        else:
            retained.append(assignment)
    model.initial_assignments = retained


def _map_seed_identifiers(expression: str, model: SBMLModel) -> str:
    """Map known raw SBML names to the identifiers emitted in BNGL sections."""

    result = expression
    for compartment_id in model.compartments:
        result = re.sub(
            rf"\b{re.escape(compartment_id)}\b",
            f"__compartment_{standardize_name(compartment_id)}__",
            result,
        )
    for parameter_id in model.parameters:
        result = re.sub(
            rf"\b{re.escape(parameter_id)}\b",
            standardize_name(parameter_id),
            result,
        )
    for function_id, function in model.function_definitions.items():
        emitted = standardize_name(getattr(function, "name", "") or function_id)
        result = re.sub(rf"\b{re.escape(function_id)}\b", emitted, result)
    for rule in model.rules:
        variable = getattr(rule, "variable", None)
        if variable:
            result = re.sub(
                rf"\b{re.escape(variable)}\b",
                standardize_name(variable),
                result,
            )
    return result


def _format_seed_pattern(pattern: str, fixed: bool) -> str:
    if not fixed:
        return pattern
    compartment, separator, molecule_pattern = pattern.partition(":")
    if separator and pattern.startswith("@"):
        return f"{compartment}:${molecule_pattern}"
    return f"${pattern}"


def write_seed_species(
    seed_species: Sequence[SeedSpeciesEntry],
    sct: SpeciesCompositionTable,
    model: SBMLModel,
    algebraic_targets: Optional[Set[str]] = None,
) -> Tuple[List[str], Dict[str, str], Dict[str, str]]:
    lines: List[str] = []
    sbml_to_pattern: Dict[str, str] = OrderedDict()
    pattern_to_id: Dict[str, str] = OrderedDict()
    # Playground writeSeedSpecies coalesces identical patterns while retaining
    # separate fixed and dynamic seed declarations.
    grouped: "OrderedDict[Tuple[bool, str], Tuple[str, object]]" = OrderedDict()
    seed_symbols, _ = _seed_symbol_values(model, seed_species)
    rate_rule_targets = {
        str(getattr(rule, "variable", "") or "")
        for rule in model.rules
        if getattr(rule, "type", "") == "rate"
    }
    species_assignment_targets = set(_lowerable_species_assignment_rules(model))
    for seed in seed_species:
        if seed.sbml_id in species_assignment_targets:
            # Assignment-rule species are algebraic outputs, not independent
            # BNGL populations.  Their values are emitted as zero-argument
            # functions below.
            continue
        pattern = _pattern(seed.species, seed.compartment)
        if not pattern:
            continue
        # Seed sections use the prefix form, which is accepted by both the
        # BNG3 parser and the historical BNG2 writer.
        if seed.compartment:
            std_comp = standardize_name(seed.compartment)
            pattern = (
                "@"
                + std_comp
                + ":"
                + re.sub(rf"@{re.escape(std_comp)}(?![A-Za-z0-9_])", "", pattern)
            )
        source_species = model.species.get(seed.sbml_id)
        fixed = bool(
            source_species
            and seed.sbml_id not in rate_rule_targets
            and seed.sbml_id not in (algebraic_targets or ())
            and (source_species.constant or source_species.boundary_condition)
        )
        concentration = seed.concentration
        if isinstance(concentration, str):
            protected = _protected_math_names(model)
            prepared_seed = _prepare_seed_expression(concentration, model)
            converted = convert_math_expression(prepared_seed, protected=protected)
            folded = _substitute_seed_symbols(
                converted, seed_symbols, protected=protected
            )
            concentration = (
                _number(folded)
                if folded is not None
                else _map_seed_identifiers(converted, model)
            )
        key = (fixed, pattern)
        if key not in grouped:
            grouped[key] = (pattern, concentration)
        sbml_to_pattern[seed.sbml_id] = pattern
        pattern_to_id.setdefault(pattern, seed.sbml_id)
        if fixed:
            # Accept the historical prefix form and the standard compartment
            # form returned in the emitted seed block.
            pattern_to_id.setdefault(f"${pattern}", seed.sbml_id)
            pattern_to_id.setdefault(
                _format_seed_pattern(pattern, fixed=True), seed.sbml_id
            )
    for (fixed, _group_pattern), (pattern, concentration) in grouped.items():
        lines.append(f"{_format_seed_pattern(pattern, fixed)} {concentration}")
    return lines, sbml_to_pattern, pattern_to_id


def write_observables(
    model: SBMLModel,
    sct: SpeciesCompositionTable,
    species_to_pattern: Mapping[str, str],
) -> Tuple[List[str], Dict[str, str]]:
    lines = []
    observable_map: Dict[str, str] = OrderedDict()
    used = set()
    species_assignment_targets = set(_lowerable_species_assignment_rules(model))
    reserved_names = _reserved_model_names(model)
    primary_species_names = {
        standardize_name(sp_id)
        for sp_id in model.species
        if sp_id not in species_assignment_targets
    }
    for species_id, species in model.species.items():
        if species_id in species_assignment_targets:
            # The source species is algebraically defined; exposing its
            # independent seed population would produce a second, divergent
            # state variable in the generated BNGL network.
            continue
        # Expressions are translated from SBML identifiers, not display
        # names.  Keep observable names on that same key so an SBML species
        # such as id="S", name="Substrate" is still referenced as S_amt.
        name = standardize_name(species_id)
        if name in used:
            name = standardize_name(species_id)
        while name in used:
            name += "_id"
        used.add(name)
        entry = sct.entries.get(species_id)
        multi_variants = (
            (getattr(model, "multi_species_pattern_variants", {}) or {}).get(species_id)
            if model.multi_executable
            else None
        )
        if multi_variants and len(multi_variants) > 1:
            formatted_variants: List[str] = []
            for variant_text in multi_variants:
                try:
                    variant_struct = read_from_string(variant_text)
                except (TypeError, ValueError):
                    continue
                formatted_variants.append(_pattern(variant_struct, species.compartment))
            pattern = ", ".join(formatted_variants)
        else:
            pattern = species_to_pattern.get(species_id)
            if not pattern and entry is not None:
                pattern = _pattern(entry.structure, species.compartment)
            if not pattern:
                pattern = "M_" + standardize_name(species_id) + "()"
                if species.compartment:
                    pattern = f"@{standardize_name(species.compartment)}:{pattern}"
        # Keep both amount and concentration-facing observable names.  The
        # amount alias is used by saturation laws; the plain name remains the
        # historical/public observable used by callers.  Skip the synthetic
        # ``<name>_amt`` alias when any SBML entity already owns that name.
        amt_name = f"{name}_amt"
        if (
            amt_name not in primary_species_names
            and amt_name not in reserved_names
            and amt_name not in used
        ):
            used.add(amt_name)
            lines.append(
                f"Species {amt_name} {pattern} # {_sanitize_bngl_comment(species_id)} amount"
            )
        lines.append(f"Species {name} {pattern} # {_sanitize_bngl_comment(species_id)}")
        observable_map[species_id] = name

    sum_species_ids = {
        match.group(1)
        for reaction in model.reactions.values()
        for match in _MULTI_SUM_TOKEN.finditer(get_kinetic_math(reaction.kinetic_law))
    } | {
        match.group(2)
        for reaction in model.reactions.values()
        for match in _MULTI_SUMREF_TOKEN.finditer(
            get_kinetic_math(reaction.kinetic_law)
        )
    }
    for species_id in sorted(sum_species_ids):
        # The Multi parser retains the source type's name (e.g. A(x~u)),
        # while the generated BNGL molecule type may be renamed to M_A and
        # receive a compartment prefix.  Reuse the emitted seed/observable
        # pattern or the sum observable silently counts zero molecules.  A
        # wildcard Multi species does not necessarily have its own seed;
        # construct its pattern exactly as for the ordinary observables.
        multi_variants = (
            (getattr(model, "multi_species_pattern_variants", {}) or {}).get(species_id)
            if model.multi_executable
            else None
        )
        species = model.species.get(species_id)
        if multi_variants and len(multi_variants) > 1 and species is not None:
            formatted_variants = []
            for variant_text in multi_variants:
                try:
                    variant_struct = read_from_string(variant_text)
                except (TypeError, ValueError):
                    continue
                formatted_variants.append(_pattern(variant_struct, species.compartment))
            pattern = ", ".join(formatted_variants)
        else:
            pattern = species_to_pattern.get(species_id)
            if not pattern:
                entry = sct.entries.get(species_id)
                if entry is not None and species is not None:
                    pattern = _pattern(entry.structure, species.compartment)
        if not pattern:
            continue
        lines.append(f"Molecules __multi_sum_{standardize_name(species_id)} {pattern}")

    for (rxn_id, sref_id), (ref_species_id, ref_compartment) in sorted(
        (getattr(model, "multi_species_ref_observables", {}) or {}).items()
    ):
        multi_variants = (
            (getattr(model, "multi_species_pattern_variants", {}) or {}).get(
                ref_species_id
            )
            if model.multi_executable
            else None
        )
        if multi_variants:
            formatted_variants = []
            for variant_text in multi_variants:
                try:
                    variant_struct = read_from_string(variant_text)
                except (TypeError, ValueError):
                    continue
                default_comp = getattr(
                    model.species.get(ref_species_id), "compartment", ""
                )
                _override_structure_compartment(
                    variant_struct, ref_compartment, default_comp
                )
                formatted_variants.append(_pattern(variant_struct))
            sref_pattern = ", ".join(formatted_variants)
        else:
            sref_pattern = _reaction_pattern(
                ref_species_id, sct, model, ref_compartment
            )
        if sref_pattern:
            obs_name = (
                f"__multi_sref_{standardize_name(rxn_id)}_{standardize_name(sref_id)}"
            )
            lines.append(f"Species {obs_name} {sref_pattern}")

    # A simple assignment rule such as ``total = A + 2 * B`` is a BNGL
    # observable, not a dynamic function.  Preserve this losslessly when all
    # terms resolve to imported species patterns; more complex rules continue
    # through the function writer below.
    for rule in model.rules:
        if rule.type != "assignment" or not rule.variable or not rule.math:
            continue
        if rule.variable in model.species:
            # An SBML species assignment rule defines an algebraic state.  A
            # BNGL Species declaration is dynamic, so turning this into a
            # same-named function/observable would silently change semantics.
            continue
        # The C++ SBML writer represents each imported observable as an
        # assignment rule (for example ``S1_amt = S1``).  These are already
        # reconstructed by the species loop above; treating them as new
        # observables would manufacture names such as ``S1_amt_amt`` on the
        # next import and make the round-trip BNGL invalid.
        variable = standardize_name(rule.variable)
        math_name = standardize_name(rule.math.strip())
        if math_name in {
            standardize_name(species_id) for species_id in model.species
        } and variable in {math_name, f"{math_name}_amt"}:
            continue
        if re.search(r"[/^()]", rule.math):
            continue
        pattern_counts: Dict[str, int] = OrderedDict()
        pattern_automorphisms: Dict[str, int] = {}
        rule_compartment = ""
        concentration_operands = False
        for term in rule.math.split("+"):
            term = term.strip()
            if not term:
                continue
            coefficient = 1
            species_id = term
            match = re.fullmatch(r"(\d+)\s*\*\s*(\S+)", term)
            if match:
                coefficient, species_id = int(match.group(1)), match.group(2)
            else:
                match = re.fullmatch(r"(\S+)\s*\*\s*(\d+)", term)
                if match:
                    species_id, coefficient = match.group(1), int(match.group(2))
            if re.fullmatch(r"\d+(?:\.\d+)?", species_id):
                # A bare numeric term carries no species pattern, so this
                # observable cannot represent the rule body.  Skipping the
                # term would declare `p` to be a smaller function of the
                # state than the rule says (`p = A + 2` came out as `A`);
                # decline the lowering and let `write_functions` emit the
                # whole expression.
                pattern_counts.clear()
                break
            pattern = species_to_pattern.get(species_id)
            species = model.species.get(species_id)
            entry = sct.entries.get(species_id)
            if not pattern:
                if entry is not None and species is not None:
                    pattern = _pattern(entry.structure, species.compartment)
            if not pattern:
                pattern_counts.clear()
                break
            # Repeated terms are repeated contributions, not alternatives:
            # `p = A + A` is two A, which the pattern spells as two copies.
            pattern_counts[pattern] = pattern_counts.get(pattern, 0) + coefficient
            if pattern not in pattern_automorphisms:
                pattern_automorphisms[pattern] = (
                    _species_automorphism_count(
                        entry.structure,
                        default_compartment=(
                            str(species.compartment or "")
                            if species is not None
                            else ""
                        ),
                    )
                    if entry is not None
                    else 1
                )
            if species is not None and species.compartment and not rule_compartment:
                rule_compartment = species.compartment
            if (
                species is not None
                and not species.has_only_substance_units
                and species.compartment
            ):
                # An SBML species identifier in an expression denotes the
                # species' amount or concentration according to its
                # ``hasOnlySubstanceUnits`` attribute (SBML Level 3 Version 2
                # Core, Sec. 4.6 "Species").  A concentration-valued operand
                # makes the rule's value a concentration, which no BNGL
                # observable can report: a ``Molecules`` observable counts
                # molecules and a ``Species`` observable of a pattern reports
                # the same count.  Leave the rule to the function writer,
                # which can express the concentration exactly.
                concentration_operands = True
        if not pattern_counts:
            continue
        if concentration_operands:
            continue
        # Account for internal pattern automorphisms: in BNGL, a ``Molecules``
        # observable already multiplies each matched species by |Aut(pattern)|.
        # Repeating a symmetric pattern ``coefficient`` times would multiply
        # the count by ``coefficient * |Aut(pattern)|``.
        obs_kind = "Molecules"
        expanded = []
        can_lower_observable = True
        if any(pattern_automorphisms.get(p, 1) > 1 for p in pattern_counts):
            if all(
                coefficient % pattern_automorphisms.get(pattern, 1) == 0
                for pattern, coefficient in pattern_counts.items()
            ):
                for pattern, coefficient in pattern_counts.items():
                    copies = coefficient // pattern_automorphisms.get(pattern, 1)
                    expanded.extend([pattern] * copies)
            elif all(coefficient == 1 for coefficient in pattern_counts.values()):
                obs_kind = "Species"
                expanded = list(pattern_counts.keys())
            else:
                can_lower_observable = False
        else:
            for pattern, coefficient in pattern_counts.items():
                expanded.extend([pattern] * coefficient)
        if not can_lower_observable:
            continue
        name = standardize_name(rule.variable)
        # Replace every prior observable with these names.  A round-tripped
        # SBML network can contain the same assignment rule both as a
        # ``Species`` projection and as a generated ``Molecules`` projection;
        # leaving both declarations makes the BNGL model invalid because
        # observable names must be unique.
        names_to_replace = {name}
        if f"{name}_amt" not in reserved_names:
            names_to_replace.add(f"{name}_amt")
        lines = [
            line
            for line in lines
            if not any(
                line.startswith(f"{kind} {candidate} ")
                for kind in ("Species", "Molecules")
                for candidate in names_to_replace
            )
        ]
        pattern_string = " ".join(expanded)
        lines.append(f"{obs_kind} {name} {pattern_string}")
        if (
            not name.endswith("_amt")
            and f"{name}_amt" not in primary_species_names
            and f"{name}_amt" not in reserved_names
        ):
            lines.append(f"{obs_kind} {name}_amt {pattern_string}")
    return lines, observable_map


def _rewrite_zero_argument_calls(expression: str, names: Iterable[str]) -> str:
    """Apply a bare reference to a declared zero-argument function as a call.

    Only the declared names are rewritten.  The body still carries raw species
    ids, and a fragment of a hyphenated id such as ``B`` in ``A-B`` is a
    tokenizer token, so gating on tokens both rewrote the fragment and made
    the real id ``A-B`` a candidate.  Matching whole id runs leaves it alone.
    """

    return _rewrite_declared_id_runs(expression, names, lambda name: f"{name}()")


def _inline_constant_function_calls(
    function_lines: Sequence[str], parameter_names: Iterable[str]
) -> List[str]:
    """Inline constant zero-argument calls before BNG2 reorders functions."""

    metadata_prefixes = (
        "__rate_rule_pos__",
        "__rate_rule_neg__",
        "__rate_rule__",
        "__assign_rule__",
    )

    def canonical_name(name: str) -> str:
        for prefix in metadata_prefixes:
            if name.startswith(prefix):
                return name[len(prefix) :]
        return name

    definition_pattern = re.compile(r"^(\s*)([A-Za-z_]\w*)\(\)\s*=\s*(.+?)\s*$")
    definitions: Dict[str, str] = {}
    for line in function_lines:
        match = definition_pattern.match(line)
        if match is None:
            continue
        name = match.group(2)
        if name.startswith("__rate_rule_"):
            continue
        definitions.setdefault(canonical_name(name), match.group(3))
    if not definitions:
        return list(function_lines)

    math_names = {
        "exp",
        "ln",
        "log",
        "log10",
        "sin",
        "cos",
        "tan",
        "asin",
        "acos",
        "atan",
        "sinh",
        "cosh",
        "tanh",
        "sqrt",
        "abs",
        "if",
        "pow",
        "power",
        "floor",
        "ceil",
        "min",
        "max",
        "rint",
        "piecewise",
        "piecewise_undefined",
        "quotient",
        "rem",
        "and",
        "or",
        "not",
        "time",
    }
    parameter_names = set(parameter_names)
    constant_values: Dict[str, str] = {}

    def inline_known(body: str) -> str:
        result = body
        for _ in range(8):
            changed = False
            for name, value in constant_values.items():
                result, count = re.subn(
                    rf"\b{re.escape(name)}\(\)", f"({value})", result
                )
                changed = changed or count > 0
            if not changed:
                break
        return result

    def constant_body(body: str) -> Optional[str]:
        if re.search(r"_c_|_amt|\btime\s*\(", body):
            return None
        result = inline_known(body)
        for match in re.finditer(r"\b([A-Za-z_]\w*)\s*\(\s*\)", result):
            if match.group(1) not in math_names:
                return None
        for match in re.finditer(r"\b([A-Za-z_]\w*)\b(?!\s*\()", result):
            name = match.group(1)
            if name not in math_names and name not in parameter_names:
                return None
        return result

    for _ in range(8):
        changed = False
        for name, body in definitions.items():
            if name in constant_values:
                continue
            value = constant_body(body)
            if value is not None:
                constant_values[name] = value
                changed = True
        if not changed:
            break
    if not constant_values:
        return list(function_lines)

    rewritten: List[str] = []
    for line in function_lines:
        match = definition_pattern.match(line)
        if match is None:
            rewritten.append(line)
            continue
        name = canonical_name(match.group(2))
        body = constant_values.get(name, inline_known(match.group(3)))
        rewritten.append(f"{match.group(1)}{match.group(2)}() = {body}")
    return rewritten


def _map_compartment_references(
    expression: str,
    model: SBMLModel,
    rate_ruled_compartments: Optional[Set[str]] = None,
    assignment_rule_compartments: Optional[Set[str]] = None,
) -> str:
    """Map bare SBML compartment IDs to emitted BNGL volume parameters.

    A compartment whose size is driven by a rule does not have a constant
    BNGL parameter, so the reference has to name the state that carries the
    current size instead.

    A reference that is already a zero-argument call keeps its form: the
    expression may have passed through the function translation, which
    already resolved a rule-driven compartment to its emitted function.
    """

    result = expression
    rate_ruled = {
        standardize_name(str(compartment_id))
        for compartment_id in (rate_ruled_compartments or set())
    }
    assignment_ruled = {
        standardize_name(str(compartment_id))
        for compartment_id in (assignment_rule_compartments or set())
    }
    reserved_names = _reserved_model_names(model)
    for compartment_id in model.compartments:
        name = standardize_name(str(compartment_id))
        if name in rate_ruled:
            replacement = _synthetic_amount_observable_name(name, reserved_names)
        elif name in assignment_ruled:
            replacement = f"{name}()"
        else:
            replacement = f"__compartment_{name}__"
        result = re.sub(
            rf"\b{re.escape(str(compartment_id))}\b(?!\s*\()",
            replacement,
            result,
        )
    return result


def _ordered_assignment_rules(rules: Sequence[object]) -> List[object]:
    """Order assignment rules after their referenced assignment variables."""

    assignment_rules = [
        rule
        for rule in rules
        if getattr(rule, "type", "") == "assignment" and getattr(rule, "variable", None)
    ]
    if len(assignment_rules) < 2:
        return assignment_rules

    by_name = {str(rule.variable): rule for rule in assignment_rules}
    if len(by_name) != len(assignment_rules):
        return assignment_rules
    ordered: List[object] = []
    visited: Set[str] = set()
    visiting: Set[str] = set()
    cycle = False

    alias_to_var: Dict[str, str] = {}
    non_plain_deps: List[str] = []
    for dependency in by_name:
        alias_to_var[dependency] = dependency
        alias_to_var[standardize_name(dependency)] = dependency
        if not _is_plain_ascii_ident(dependency):
            non_plain_deps.append(dependency)

    def visit(name: str) -> None:
        nonlocal cycle
        if name in visited:
            return
        if name in visiting:
            cycle = True
            return
        visiting.add(name)
        expression = str(getattr(by_name[name], "math", "") or "")
        tokens = _id_runs(expression) | set(
            re.findall(r"[A-Za-z_][A-Za-z0-9_]*", expression)
        )
        seen_deps: Set[str] = set()
        for token in tokens:
            dependency = alias_to_var.get(token)
            if (
                dependency is not None
                and dependency != name
                and dependency not in seen_deps
            ):
                seen_deps.add(dependency)
        for dependency in non_plain_deps:
            if (
                dependency != name
                and dependency not in seen_deps
                and dependency in expression
                and re.search(rf"\b{re.escape(dependency)}\b", expression)
            ):
                seen_deps.add(dependency)
        for dependency in by_name:
            if dependency in seen_deps:
                visit(dependency)
        visiting.remove(name)
        visited.add(name)
        ordered.append(by_name[name])

    for rule in assignment_rules:
        visit(str(rule.variable))
    if cycle:
        return assignment_rules
    return ordered


def _time_varying_symbol_names(model: SBMLModel) -> Set[str]:
    """Return raw and standardized names of symbols that can vary for t > 0."""

    varying: Set[str] = {"time"}
    for rule in model.rules:
        if not rule.variable:
            continue
        if getattr(rule, "type", "") == "rate":
            varying.add(str(rule.variable))
            varying.add(standardize_name(str(rule.variable)))
    for rule in model.rules:
        if getattr(rule, "type", "") != "algebraic" or not rule.math:
            continue
        for token in re.findall(r"\b[A-Za-z_][A-Za-z0-9_]*\b", str(rule.math)):
            norm = standardize_name(token)
            param = model.parameters.get(token)
            comp = model.compartments.get(token)
            sp = model.species.get(token)
            if (
                (param is not None and not param.constant)
                or (comp is not None and not comp.constant)
                or (sp is not None and not sp.constant)
            ):
                varying.add(token)
                varying.add(norm)
    for event in model.events:
        for assignment in event.assignments:
            variable = getattr(assignment, "variable", None)
            if variable:
                varying.add(str(variable))
                varying.add(standardize_name(str(variable)))
    for reaction in model.reactions.values():
        for reference in [*reaction.reactants, *reaction.products]:
            species_id = getattr(reference, "species", None)
            if not species_id:
                continue
            species = model.species.get(str(species_id))
            if species is not None and (
                getattr(species, "constant", False)
                or getattr(species, "boundary_condition", False)
            ):
                continue
            varying.add(str(species_id))
            varying.add(standardize_name(str(species_id)))

    # Propagate time dependence transitively through assignment rules and
    # passive dilution of concentration-valued species in varying compartments.
    assignment_rules = [
        rule
        for rule in model.rules
        if getattr(rule, "type", "") == "assignment" and getattr(rule, "variable", None)
    ]
    concentration_species_by_comp: List[Tuple[str, str, str, str]] = []
    for species_id, species in model.species.items():
        if (
            getattr(species, "constant", False)
            or getattr(species, "has_only_substance_units", False)
            or not getattr(species, "compartment", None)
        ):
            continue
        comp_id = str(species.compartment)
        comp = model.compartments.get(comp_id)
        if comp is not None and getattr(comp, "spatial_dimensions", 3) == 0:
            continue
        concentration_species_by_comp.append(
            (
                str(species_id),
                standardize_name(str(species_id)),
                comp_id,
                standardize_name(comp_id),
            )
        )
    max_iters = len(assignment_rules) + len(concentration_species_by_comp) + 1
    for _ in range(max_iters):
        changed = False
        for sp_id, sp_norm, comp_id, comp_norm in concentration_species_by_comp:
            if sp_id in varying and sp_norm in varying:
                continue
            if comp_id in varying or comp_norm in varying:
                varying.add(sp_id)
                varying.add(sp_norm)
                changed = True
        for rule in assignment_rules:
            variable = str(rule.variable)
            norm = standardize_name(variable)
            if variable in varying and norm in varying:
                continue
            if _expression_is_time_varying(str(rule.math or ""), varying):
                varying.add(variable)
                varying.add(norm)
                changed = True
        if not changed:
            break
    return varying


def _expression_is_time_varying(expression: str, varying_names: Set[str]) -> bool:
    """Return whether *expression* references simulation time or a time-varying symbol."""

    text = str(expression or "")
    if not text:
        return False
    if re.search(r"\b(?:time|delay|rateOf)\b", text, re.IGNORECASE):
        return True
    for token in _expression_identifiers(text):
        if token in varying_names or standardize_name(token) in varying_names:
            return True
    return False


def _assignment_rules_for_writer(model: SBMLModel) -> List[object]:
    """Build source-shaped assignment rules, including static non-species initial assignments."""

    rules = [
        rule
        for rule in model.rules
        if getattr(rule, "type", "") == "assignment" and getattr(rule, "variable", None)
    ]
    initial_assignments = getattr(model, "initial_assignments", None) or []
    if not initial_assignments:
        return rules
    existing = {standardize_name(str(rule.variable)) for rule in rules}
    rate_rule_targets = {
        standardize_name(str(rule.variable))
        for rule in model.rules
        if getattr(rule, "type", "") == "rate" and getattr(rule, "variable", None)
    }
    species_names = {standardize_name(str(species_id)) for species_id in model.species}
    param_names = {
        standardize_name(str(parameter_id)) for parameter_id in model.parameters
    }
    comp_names = {
        standardize_name(str(compartment_id)) for compartment_id in model.compartments
    }
    species_ref_names = {
        standardize_name(str(reference.id))
        for reaction in model.reactions.values()
        for reference in [*reaction.reactants, *reaction.products]
        if reference.id
    }
    event_parameter_targets: Set[str] = set()
    event_compartment_targets: Set[str] = set()
    event_species_reference_targets: Set[str] = set()
    for event in model.events:
        for assignment in event.assignments:
            variable = getattr(assignment, "variable", None)
            if not variable:
                continue
            std_var = standardize_name(str(variable))
            if std_var in param_names:
                event_parameter_targets.add(std_var)
            if std_var in comp_names:
                event_compartment_targets.add(std_var)
            if std_var in species_ref_names:
                event_species_reference_targets.add(std_var)
    varying_names = _time_varying_symbol_names(model)
    for initial_assignment in initial_assignments:
        symbol = str(getattr(initial_assignment, "symbol", "") or "")
        if not symbol:
            continue
        standardized = standardize_name(symbol)
        math_expr = str(getattr(initial_assignment, "math", "") or "")
        if (
            standardized in species_names
            or standardized in existing
            or standardized in rate_rule_targets
            or standardized in event_parameter_targets
            or standardized in event_compartment_targets
            or standardized in event_species_reference_targets
            or _expression_is_time_varying(math_expr, varying_names)
        ):
            continue
        rules.append(
            SBMLRule(
                type="assignment",
                variable=symbol,
                math=math_expr,
            )
        )
        existing.add(standardized)
    return rules


def _rewrite_assignment_rule_references(
    expression: str,
    assignment_rule_variables: Iterable[str],
    rate_rule_variables: Optional[Set[str]] = None,
    reserved_amt_names: Optional[Set[str]] = None,
) -> str:
    """Emit assignment functions and rate-rule state observables correctly."""

    result = expression
    rate_rule_variables = rate_rule_variables or set()
    reserved_names = reserved_amt_names or set()
    rate_aliases = {
        alias
        for variable in rate_rule_variables
        for alias in (str(variable), standardize_name(str(variable)))
    }
    rate_names = sorted(rate_aliases, key=lambda name: (-len(name), name))
    for name in rate_names:
        replacement = _synthetic_amount_observable_name(name, reserved_names)
        result = re.sub(
            rf"\b{re.escape(name)}\b(?:\s*\(\s*\))?",
            replacement,
            result,
        )
    # ``assignment_rule_variables`` holds raw rule variables, straight from the
    # XML ``variable`` attribute, so a reference to ``A-B`` reaches this body
    # in its source spelling.  Match whole id runs: a tokenizer token cannot
    # spell a hyphenated id, which left the raw reference in the emitted body.
    names = sorted(
        {
            str(name)
            for name in assignment_rule_variables
            if str(name)
            and standardize_name(str(name)) not in rate_aliases
            and str(name) not in rate_aliases
        },
        key=lambda name: (-len(name), name),
    )
    return _rewrite_declared_id_runs(
        result, names, lambda name: f"{standardize_name(name)}()"
    )


ALGEBRAIC_RESIDUAL_PREFIX = "__algebraic_residual_"


def algebraic_residual_name(index: int) -> str:
    """Return the BNGL function name of the ``index``-th SBML algebraic rule."""

    return f"{ALGEBRAIC_RESIDUAL_PREFIX}{index}"


def native_algebraic_targets(model: SBMLModel) -> List[str]:
    """Return free state symbols used as coordinates for algebraic equations.

    SBML algebraic rules do not name their dependent variable.  The native
    DAE runtime therefore uses the complete set of otherwise-free mutable
    parameters/species that occur in the system, but only when its size equals
    the number of algebraic equations.  IDA solves the coupled residual
    system; this list assigns coordinates and does not pair equations with
    individual variables semantically.
    """

    rules = [rule for rule in model.rules if rule.type == "algebraic"]
    if not rules:
        return []
    controlled = {
        str(rule.variable)
        for rule in model.rules
        if rule.type in {"assignment", "rate"} and rule.variable
    }
    controlled.update(
        str(assignment.variable)
        for event in model.events
        for assignment in event.assignments
        if assignment.variable
    )
    reaction_species = {
        str(reference.species)
        for reaction in model.reactions.values()
        for reference in [*reaction.reactants, *reaction.products]
        if not is_ghost_empty_set(reference.species, model)
    }
    symbols = {
        name
        for rule in rules
        for name in re.findall(r"\b[A-Za-z_][A-Za-z0-9_]*\b", rule.math)
    }
    candidates = {
        str(identifier): str(identifier)
        for identifier, parameter in model.parameters.items()
        if not parameter.constant and str(identifier) not in controlled
    }
    candidates.update(
        {
            str(identifier): str(identifier)
            for identifier, species in model.species.items()
            if not species.constant
            and str(identifier) not in controlled
            and (species.boundary_condition or str(identifier) not in reaction_species)
        }
    )
    targets = sorted(
        (identifier for identifier in candidates if identifier in symbols),
        key=str.casefold,
    )
    if len(targets) != len(rules):
        raise ValueError(
            "SBML algebraic rules require a square set of free mutable state "
            "candidates for the native DAE runtime"
        )
    lowered_names = [standardize_name(target) for target in targets]
    if len(set(lowered_names)) != len(lowered_names):
        raise ValueError(
            "SBML algebraic state identifiers collide after BNGL name normalization"
        )
    return targets


def write_functions(
    model: SBMLModel,
    synthetic_rate_rule_variables: Optional[Set[str]] = None,
    skip_assignment_rules: Optional[Set[str]] = None,
    keep_parameterized: bool = False,
    replace_loc_params: bool = True,
    algebraic_residuals: bool = False,
) -> List[str]:
    with _writer_model_cache(model):
        return _write_functions_impl(
            model,
            synthetic_rate_rule_variables=synthetic_rate_rule_variables,
            skip_assignment_rules=skip_assignment_rules,
            keep_parameterized=keep_parameterized,
            replace_loc_params=replace_loc_params,
            algebraic_residuals=algebraic_residuals,
        )


def _write_functions_impl(
    model: SBMLModel,
    synthetic_rate_rule_variables: Optional[Set[str]] = None,
    skip_assignment_rules: Optional[Set[str]] = None,
    keep_parameterized: bool = False,
    replace_loc_params: bool = True,
    algebraic_residuals: bool = False,
) -> List[str]:
    lines = []
    zero_argument_functions = []
    emitted_names: Set[str] = set()
    synthetic_rate_rule_variables = synthetic_rate_rule_variables or set()
    skip_assignment_rules = skip_assignment_rules or set()
    assignment_rules = _assignment_rules_for_writer(model)
    lowerable_species_assignment_rules = _lowerable_species_assignment_rules(model)
    lowerable_species_assignment_variables = {
        alias
        for variable in lowerable_species_assignment_rules
        for alias in (variable, standardize_name(variable))
    }
    synthetic_names = {
        alias
        for variable in synthetic_rate_rule_variables
        for alias in (str(variable), standardize_name(variable))
    }
    # A non-species initial assignment may target the same symbol as a
    # synthesized rate-rule state.  That assignment supplies the initial
    # amount, not a second dynamic BNGL function for the state variable.
    assignment_rules = [
        rule
        for rule in assignment_rules
        if standardize_name(str(rule.variable)) not in synthetic_names
    ]
    species_assignment_variables = {
        str(rule.variable)
        for rule in assignment_rules
        if rule.variable and str(rule.variable) in model.species
    }
    assignment_rule_variables = {
        rule.variable
        for rule in assignment_rules
        if rule.variable and str(rule.variable) not in species_assignment_variables
    }
    assignment_rule_variables.update(
        rule.variable for rule in model.rules if rule.variable and rule.type == "rate"
    )
    assignment_rule_variables.update(
        standardize_name(rule.variable)
        for rule in assignment_rules
        if rule.variable and str(rule.variable) not in species_assignment_variables
    )
    assignment_rule_variables.update(
        standardize_name(rule.variable)
        for rule in model.rules
        if rule.variable and rule.type == "rate"
    )
    assignment_rule_variables.update(lowerable_species_assignment_variables)
    rate_rule_variables = {
        standardize_name(rule.variable)
        for rule in model.rules
        if rule.variable and rule.type == "rate"
    }
    rate_rule_variables.update(
        standardize_name(variable) for variable in synthetic_rate_rule_variables
    )
    rate_ruled_compartments = {
        standardize_name(rule.variable)
        for rule in model.rules
        if (
            rule.variable
            and rule.type == "rate"
            and rule.variable in model.compartments
            and rule.variable in synthetic_rate_rule_variables
        )
    }
    function_name_map = OrderedDict(
        (
            str(function_id),
            _sanitize_function_identifier(str(function_id)),
        )
        for function_id in model.function_definitions
    )
    assignment_rule_names = {
        standardize_name(str(rule.variable))
        for rule in assignment_rules
        if rule.variable and str(rule.variable) not in species_assignment_variables
    }
    assignment_rule_parameter_ids = {
        str(rule.variable)
        for rule in assignment_rules
        if rule.variable and str(rule.variable) not in species_assignment_variables
    }
    assignment_rule_parameter_ids.update(
        standardize_name(str(rule.variable))
        for rule in assignment_rules
        if rule.variable and str(rule.variable) not in species_assignment_variables
    )
    rate_rule_parameter_ids = {
        alias
        for rule in model.rules
        if rule.variable and rule.type == "rate"
        for alias in (str(rule.variable), standardize_name(str(rule.variable)))
    }
    assignment_rule_compartments = {
        standardize_name(str(rule.variable))
        for rule in assignment_rules
        if rule.variable and str(rule.variable) in model.compartments
    }
    source_assignment_rule_compartments = {
        standardize_name(str(rule.variable))
        for rule in model.rules
        if getattr(rule, "type", "") == "assignment"
        and rule.variable
        and str(rule.variable) in model.compartments
    }
    protected = _protected_math_names(model)
    model_cache = _active_model_cache(model)
    if (
        model_cache is not None
        and not lowerable_species_assignment_rules
        and not synthetic_rate_rule_variables
    ):
        species_map = model_cache.get_species_map()
    else:
        species_map = {
            alias: species_id
            for species_id in model.species
            if species_id not in lowerable_species_assignment_rules
            for alias in (species_id, standardize_name(species_id))
        }
    for variable in synthetic_rate_rule_variables:
        # Synthetic rate-rule state species use the SBML variable as their
        # lookup key, while their generated molecule pattern is carried by
        # the observable/seed maps in generate_bngl().
        species_map[variable] = variable
        species_map[standardize_name(variable)] = variable
    lowerable_species_std = {
        standardize_name(variable) for variable in lowerable_species_assignment_rules
    }
    concentration_names = {
        standardize_name(species_id)
        for species_id, species in model.species.items()
        if (
            not species.has_only_substance_units
            and standardize_name(species_id) not in lowerable_species_std
        )
    }
    # A species without a compartment has no volume, so its SBML symbol has
    # no concentration form; the amount is the only quantity it can denote.
    concentration_species = {
        standardize_name(species_id)
        for species_id, species in model.species.items()
        if species.compartment and standardize_name(species_id) in concentration_names
    }

    reserved_names = _reserved_model_names(model)
    # SBML species are amount-valued in the BNGL observable block.  The
    # concentration helper mirrors the Playground writer and is required for
    # rational/nonlinear kinetic laws in compartments with volume != 1.
    for species_id, species in model.species.items():
        name = standardize_name(species_id)
        if species_id in lowerable_species_assignment_rules:
            continue
        function_name = "_c_" + name
        if function_name in assignment_rule_names:
            # Preserve an explicit SBML assignment rule instead of emitting
            # a second helper with the same BNGL function name.
            continue
        if function_name in emitted_names:
            continue
        emitted_names.add(function_name)
        if species.has_only_substance_units or not species.compartment:
            body = name
        else:
            compartment_name = standardize_name(species.compartment)
            compartment_volume = (
                _synthetic_amount_observable_name(compartment_name, reserved_names)
                if compartment_name in rate_ruled_compartments
                else (
                    f"{compartment_name}()"
                    if compartment_name in assignment_rule_compartments
                    else f"__compartment_{compartment_name}__"
                )
            )
            body = f"{name} / {compartment_volume}"
        lines.append(f"{function_name}() = {body}")

    for function_id, function in model.function_definitions.items():
        name = function_name_map.get(
            str(function_id), _sanitize_function_identifier(str(function_id))
        )
        if not str(function.math or "").strip():
            # SBML Level 3 Version 2 Core Sec. 4.3.2: a function definition
            # without a math element has no mathematical meaning.  The parser
            # keeps such a definition only when the model never calls it, so
            # there is nothing to emit here.
            continue
        if function.arguments and not keep_parameterized:
            # BNG2/BNGL function blocks do not consistently support
            # argument-taking SBML definitions.  Inline those definitions at
            # call sites, as the Playground writer does.
            continue
        argument_names = []
        body = function.math
        for raw_function_name, safe_function_name in function_name_map.items():
            if raw_function_name == safe_function_name:
                continue
            body = re.sub(
                rf"\b{re.escape(raw_function_name)}\b(?=\s*\()",
                safe_function_name,
                body,
            )
        for index, argument in enumerate(function.arguments):
            base = _sanitize_function_identifier(argument or f"arg{index + 1}")
            safe = f"_farg{index}_{base}"
            argument_names.append(safe)
            if argument and argument != safe:
                body = re.sub(rf"\b{re.escape(argument)}\b(?!\s*\()", safe, body)
        args = ", ".join(argument_names)
        # A definition body reaches the functions block without passing through
        # ``bngl_function``; the same pre-pass keeps a raw species id from being
        # emitted under a name the block never declares.
        body = _standardize_declared_id_runs(body, species_map)
        body = _map_compartment_references(
            convert_math_expression(body, protected=protected),
            model,
            rate_ruled_compartments=rate_ruled_compartments,
            assignment_rule_compartments=assignment_rule_compartments,
        )
        lines.append(f"{name}({args}) = {body}")
        if not function.arguments:
            zero_argument_functions.append(name)
        emitted_names.add(name)

    # A dynamic SBML assignment rule targeting a species is an algebraic
    # value, not an independently evolving BNGL population.  BNGL functions
    # preserve that value exactly for reaction laws and for the C++ SBML
    # writer, which re-emits them as native assignment rules.
    for variable, rule in lowerable_species_assignment_rules.items():
        body = _inline_reaction_fluxes(
            rule.math,
            model,
            assignment_rule_variables,
            set(),
            concentration_names,
            species_map,
            replace_loc_params,
        )
        body = extend_function(body, {}, model.function_definitions)
        body = bngl_function(
            body,
            variable,
            [],
            list(model.compartments),
            parameter_dict=model.parameters,
            assignment_rule_variables=assignment_rule_variables,
            species_with_conc_functions=concentration_names,
            sbml_to_bngl_id=species_map,
            rate_rule_variables=rate_rule_variables,
            reserved_amt_names=reserved_names,
            protected=protected,
        )
        body = _map_compartment_references(
            convert_math_expression(body, protected=protected),
            model,
            rate_ruled_compartments=rate_ruled_compartments,
            assignment_rule_compartments=assignment_rule_compartments,
        )
        name = standardize_name(variable)
        lines.append(f"{name}() = {body}")
        emitted_names.add(name)

    # The native DAE runtime evaluates each SBML algebraic rule's math as a
    # residual.  The math names SBML symbols, so it is translated exactly as
    # an assignment rule's: a concentration-valued species reads its
    # concentration function, not its amount observable.
    if algebraic_residuals:
        algebraic_rules = [rule for rule in model.rules if rule.type == "algebraic"]
        for index, rule in enumerate(algebraic_rules):
            body = _inline_reaction_fluxes(
                rule.math,
                model,
                assignment_rule_variables,
                set(),
                concentration_names,
                species_map,
                replace_loc_params,
            )
            body = extend_function(body, {}, model.function_definitions)
            body = bngl_function(
                body,
                algebraic_residual_name(index),
                [],
                list(model.compartments),
                parameter_dict=model.parameters,
                assignment_rule_variables=assignment_rule_variables,
                species_with_conc_functions=concentration_names,
                sbml_to_bngl_id=species_map,
                rate_rule_variables=rate_rule_variables,
                reserved_amt_names=reserved_names,
                protected=protected,
            )
            body = _map_compartment_references(
                convert_math_expression(body, protected=protected),
                model,
                rate_ruled_compartments=rate_ruled_compartments,
                assignment_rule_compartments=assignment_rule_compartments,
            )
            name = algebraic_residual_name(index)
            lines.append(f"{name}() = {body}")
            emitted_names.add(name)

    emitted_assignment_rules: Set[str] = set()
    for rule in _ordered_assignment_rules(assignment_rules):
        rule_name = standardize_name(rule.variable)
        if (
            str(rule.variable) in species_assignment_variables
            or rule.variable in skip_assignment_rules
            or rule_name in skip_assignment_rules
            or rule_name in emitted_assignment_rules
        ):
            continue
        emitted_assignment_rules.add(rule_name)
        body = extend_function(
            _inline_reaction_fluxes(
                rule.math,
                model,
                assignment_rule_variables,
                skip_assignment_rules,
                concentration_names,
                species_map,
                replace_loc_params,
            ),
            {
                parameter_id: parameter.value
                for parameter_id, parameter in model.parameters.items()
                if parameter.constant
                if str(parameter_id) not in assignment_rule_parameter_ids
                and standardize_name(str(parameter_id))
                not in assignment_rule_parameter_ids
                and str(parameter_id) not in rate_rule_parameter_ids
                and standardize_name(str(parameter_id)) not in rate_rule_parameter_ids
            },
            model.function_definitions,
        )
        # This body bypasses ``bngl_function``, so it has to reach the same
        # pre-pass itself: a raw species id cannot survive into the functions
        # block, where the declared symbol is its standardized spelling.
        body = _standardize_declared_id_runs(body, species_map)
        body = _map_compartment_references(
            convert_math_expression(body, protected=protected),
            model,
            rate_ruled_compartments=rate_ruled_compartments,
            assignment_rule_compartments=assignment_rule_compartments,
        )
        # An SBML species identifier denotes the species' amount or
        # concentration according to its ``hasOnlySubstanceUnits`` attribute
        # (SBML Level 3 Version 2 Core, Sec. 4.6 "Species").  The
        # concentration helper divides by the compartment's current size, so
        # it is also correct when the compartment is driven by a rule.
        body = _rewrite_declared_id_runs(
            body,
            concentration_species,
            lambda name: f"_c_{name}()",
        )
        body = _rewrite_assignment_rule_references(
            body,
            assignment_rule_variables,
            rate_rule_variables=rate_rule_variables,
            reserved_amt_names=reserved_names,
        )
        body = _rewrite_zero_argument_calls(body, zero_argument_functions)
        lines.append(f"{rule_name}() = {body}")
        lines.append(f"{ASSIGN_RULE_META_PREFIX}{rule_name}() = {body}")

    for rule in model.rules:
        if not rule.variable or rule.type != "rate":
            continue
        body = extend_function(
            _inline_reaction_fluxes(
                rule.math,
                model,
                assignment_rule_variables,
                skip_assignment_rules,
                concentration_names,
                species_map,
                replace_loc_params,
            ),
            {},
            model.function_definitions,
        )
        body = bngl_function(
            body,
            rule.variable,
            [],
            list(model.compartments),
            parameter_dict=model.parameters,
            assignment_rule_variables=assignment_rule_variables,
            observable_converted_rules=skip_assignment_rules,
            species_with_conc_functions=concentration_names,
            sbml_to_bngl_id=species_map,
            rate_rule_variables=rate_rule_variables,
            reserved_amt_names=reserved_names,
            protected=protected,
        )
        name = standardize_name(rule.variable)
        species = model.species.get(rule.variable)
        if (
            species is not None
            and not species.has_only_substance_units
            and species.compartment
        ):
            compartment = model.compartments[species.compartment]
            # SBML rate rules differentiate the species symbol. For a
            # concentration symbol, BNGL needs dN/dt = V*dC/dt + C*dV/dt.
            # Zero-dimensional compartments always use amount-valued symbols.
            if compartment.spatial_dimensions != 0:
                compartment_name = standardize_name(species.compartment)
                if compartment_name in source_assignment_rule_compartments:
                    raise ValueError(
                        "species concentration rate rule requires an explicit compartment derivative; "
                        "an assignment-rule-driven compartment size is unsupported"
                    )
                if compartment_name in rate_ruled_compartments:
                    comp_obs = _synthetic_amount_observable_name(
                        compartment_name, reserved_names
                    )
                    body = (
                        f"({body}) * {comp_obs} + "
                        f"_c_{name}() * {RATE_RULE_META_PREFIX}{compartment_name}()"
                    )
                elif compartment_name in assignment_rule_compartments:
                    # A compartment initialized by a static initialAssignment
                    # (not an SBML assignmentRule) has dV/dt = 0.
                    body = f"({body}) * {compartment_name}()"
                else:
                    # A compartment whose size only changes at discrete events has
                    # zero continuous derivative between events. Event actions
                    # update the compartment size, while species amounts remain
                    # conserved across discrete volume jumps, so dN/dt = V(t)*dC/dt
                    # is the exact continuous amount-rate form.
                    body = f"({body}) * __compartment_{compartment_name}__"
        lines.append(f"{RATE_RULE_META_PREFIX}{name}() = {body}")
        lines.append(
            f"{RATE_RULE_POS_PREFIX}{name}() = if({RATE_RULE_META_PREFIX}{name}() > 0, "
            f"{RATE_RULE_META_PREFIX}{name}(), 0)"
        )
        lines.append(
            f"{RATE_RULE_NEG_PREFIX}{name}() = if({RATE_RULE_META_PREFIX}{name}() < 0, "
            f"-({RATE_RULE_META_PREFIX}{name}()), 0)"
        )

    # SBML Level 3 Version 2 Core, Sec. 4.11.8: the value of a Reaction's
    # ``id`` denotes that reaction's rate, and Sec. 4.2.5 makes a reaction's
    # rate the rate of change of its extent.  The generated model states that
    # rate as a zero-argument function, so the source's reaction rate
    # survives the translation as an algebraic output of the model.  The
    # function is a function of the state and is evaluated along the
    # trajectory; it is never frozen at the initial state.
    reaction_rate_functions: Dict[str, str] = {}
    if model.reactions:
        observable_species = {
            standardize_name(species_id)
            for species_id in model.species
            if species_id not in lowerable_species_assignment_rules
        }
        declared = set(emitted_names)
        declared.update(
            standardize_name(parameter_id) for parameter_id in model.parameters
        )
        declared.update(
            f"__compartment_{standardize_name(compartment_id)}__"
            for compartment_id in model.compartments
        )
        declared.update(observable_species)
        declared.update(
            f"{name}_amt"
            for name in observable_species
            if f"{name}_amt" not in reserved_names
        )
        declared.update(
            _synthetic_amount_observable_name(variable, reserved_names)
            for variable in synthetic_rate_rule_variables
        )
        declared.add("__Avogadro__")
        resolvable = declared | _BNGL_BUILTIN_FUNCTIONS
        taken = set(declared)
        for reaction_id, reaction in model.reactions.items():
            if not get_kinetic_math(reaction.kinetic_law).strip():
                # A reaction without a kinetic law has an undefined rate
                # (SBML Level 3 Version 2 Core, Sec. 4.11.2), so the model
                # states no rate for it.
                continue
            try:
                prepared_math = _prepared_kinetic_math(
                    reaction,
                    model,
                    replace_loc_params=True,
                    reaction_id=str(reaction_id),
                )
            except (TypeError, ValueError, re.error):
                continue
            flux = _reaction_rate_expression(
                str(reaction_id),
                reaction,
                model,
                assignment_rule_variables,
                skip_assignment_rules,
                concentration_names,
                species_map,
                rate_rule_variables=rate_rule_variables,
                prepared_math=prepared_math,
            )
            if flux is None:
                continue
            if not _expression_identifiers(flux) <= resolvable:
                # The rate cannot be stated in the generated model's own
                # symbols, so the reaction keeps no rate output rather than
                # an output the model cannot evaluate.
                continue
            name = _reaction_rate_function_name(str(reaction_id), taken)
            lines.append(f"{name}() = {flux}")
            emitted_names.add(name)
            taken.add(name)
            reaction_rate_functions[str(reaction_id)] = name
    model.reaction_rate_functions = reaction_rate_functions
    return _inline_constant_function_calls(lines, model.parameters)


def _reaction_pattern(
    species_id: str,
    sct: SpeciesCompositionTable,
    model: SBMLModel,
    compartment_override: Optional[str] = None,
    species_compartment_prefix: bool = False,
) -> str:
    def render(pattern: str) -> str:
        return (
            _species_compartment_prefix(pattern, compartment_override)
            if species_compartment_prefix
            else pattern
        )

    multi_pattern = model.multi_species_patterns.get(species_id)
    if model.multi_executable and multi_pattern:
        try:
            structure = read_from_string(multi_pattern)
        except (TypeError, ValueError):
            structure = None
        if structure is not None:
            if compartment_override:
                default_comp = getattr(model.species.get(species_id), "compartment", "")
                _override_structure_compartment(
                    structure, compartment_override, default_comp
                )
            return render(_pattern(structure))
    entry = sct.entries.get(species_id)
    species = model.species.get(species_id)
    if entry is not None:
        return render(
            _pattern(
                entry.structure,
                (
                    compartment_override
                    if compartment_override is not None
                    else (species.compartment if species else "")
                ),
            )
        )
    name = standardize_name(species.name if species else species_id)
    return render("M_" + name + "()")


def _species_compartment_prefix(pattern: str, compartment: Optional[str]) -> str:
    """Convert writer suffixes to a species-level reaction prefix."""

    if not compartment:
        return pattern
    normalized = standardize_name(compartment)
    # `_pattern` uses suffix annotations for its public writer contract.
    # Reaction species need the species-level prefix form (`@comp:`):
    # the C++ rule engine uses that form to keep an SBML species in its
    # declared compartment when a reaction also transports another
    # participant to an adjacent compartment.
    stripped = re.sub(rf"@{re.escape(normalized)}(?![A-Za-z0-9_])", "", pattern)
    if stripped.startswith("@" + normalized + ":"):
        return stripped
    return f"@{normalized}:{stripped}"


def _multi_reference_compartment(
    reference: object, model: SBMLModel, default: str = ""
) -> str:
    """Resolve a Multi compartmentReference to its core compartment id."""

    reference_id = getattr(reference, "compartment_reference", None)
    if not reference_id:
        return default
    scoped = model.multi_compartment_references.get(default, {})
    if reference_id in scoped:
        return scoped[reference_id]
    for compartment_id, references in model.multi_compartment_references.items():
        if reference_id in references:
            return references[reference_id]
    _record_import_warning(
        model,
        f'Multi compartmentReference "{reference_id}" has no matching '
        "compartmentReference declaration; the species compartment was used.",
        category="package:multi",
        severity="approximated",
    )
    return default


def _multi_alias_location(
    model: SBMLModel, type_id: Optional[str], token: str
) -> Optional[Tuple[str, int, int]]:
    if not type_id or not token:
        return None
    locations = model.multi_component_aliases.get(type_id, {}).get(token, [])
    if len(locations) == 1:
        return tuple(locations[0])
    return None


def _clear_multi_component_state(component: object) -> None:
    component.states = []
    component.active_state = ""


def _copy_multi_component_state(
    source: object,
    target: object,
    *,
    inherit_only: bool = False,
    explicit_product_binding: bool = False,
) -> None:
    # Explicit product species features override type defaults.  During map
    # inheritance, an explicitly constrained product site also keeps its own
    # binding status (including the empty, unbound status).
    if not inherit_only or not getattr(target, "active_state", ""):
        target.states = list(getattr(source, "states", []))
        target.active_state = getattr(source, "active_state", "")
    if not (inherit_only and explicit_product_binding):
        source_bonds = list(getattr(source, "bonds", []))
        # Numeric bonds are meaningful only when both mapped endpoints are present;
        # wildcard outward status remains valid on its own.
        structural_bonds = [
            bond for bond in getattr(target, "bonds", []) if bond not in ("+", "?")
        ]
        target.bonds = structural_bonds or [
            bond for bond in source_bonds if bond in ("+", "?")
        ]


def _multi_product_structure(
    model: SBMLModel,
    species_id: str,
    reaction: SBMLReaction,
    reference: object,
    *,
    variant_index: int = 0,
    reactant_variant_overrides: Optional[Mapping[str, int]] = None,
) -> Optional[Species]:
    """Reconstruct a mapped Multi product while retaining don't-care fields."""

    species = model.species.get(species_id)
    if species is None or not model.multi_executable:
        return None
    type_pattern = model.multi_type_patterns.get(species.species_type or "")
    variants = (getattr(model, "multi_species_pattern_variants", {}) or {}).get(
        species_id
    )
    if variants and 0 <= variant_index < len(variants):
        species_pattern = variants[variant_index]
    else:
        species_pattern = model.multi_species_patterns.get(species_id)
    if not type_pattern or not species_pattern:
        return None
    try:
        result = read_from_string(type_pattern)
        explicit = read_from_string(species_pattern)
    except (TypeError, ValueError):
        return None

    # Type pattern supplies complete molecule/bond topology.  Species pattern
    # overlays only explicitly stated components; omitted features remain
    # don't-care, as required by Multi.
    used_explicit = set()
    explicit_binding_positions = {
        tuple(position)
        for position in model.multi_species_explicit_binding_positions.get(
            species_id, []
        )
    }
    mapped_positions = set()
    variant_positions_list = (
        getattr(model, "multi_species_variant_component_positions", {}) or {}
    ).get(species_id)
    if variant_positions_list and 0 <= variant_index < len(variant_positions_list):
        retained_positions = variant_positions_list[variant_index]
    else:
        retained_positions = model.multi_species_component_positions.get(species_id)
    for target_index, target in enumerate(result.molecules):
        candidate = None
        if target_index < len(explicit.molecules):
            possible = explicit.molecules[target_index]
            if possible.name == target.name:
                candidate = possible
        if candidate is None:
            for index, possible in enumerate(explicit.molecules):
                if index not in used_explicit and possible.name == target.name:
                    candidate = possible
                    used_explicit.add(index)
                    break
        if candidate is None:
            for component in target.components:
                _clear_multi_component_state(component)
            continue
        candidate_index = explicit.molecules.index(candidate)
        used_explicit.add(candidate_index)
        if candidate.compartment:
            target.compartment = candidate.compartment
        explicit_by_index = {}
        if retained_positions is not None:
            component_ordinals = [
                component_index
                for molecule_index, component_index in retained_positions
                if molecule_index == candidate_index
            ]
            if len(component_ordinals) != len(candidate.components):
                _record_import_warning(
                    model,
                    f'Multi species "{species_id}" has inconsistent retained '
                    "component positions; mapped products cannot be reconstructed.",
                    category="package:multi",
                    severity="dropped",
                )
                return None
            for original_index, source_component in zip(
                component_ordinals, candidate.components
            ):
                if (
                    original_index >= len(target.components)
                    or target.components[original_index].name != source_component.name
                ):
                    _record_import_warning(
                        model,
                        f'Multi species "{species_id}" retained component '
                        "positions disagree with its species type.",
                        category="package:multi",
                        severity="dropped",
                    )
                    return None
                explicit_by_index[original_index] = source_component
        else:
            # A name is a safe fallback only if occurrences are not ambiguous.
            remaining = list(enumerate(target.components))
            for source_component in candidate.components:
                same_name = [
                    index
                    for index, component in remaining
                    if component.name == source_component.name
                ]
                full_occurrence = sum(
                    component.name == source_component.name
                    for component in candidate.components
                ) == sum(
                    component.name == source_component.name
                    for component in target.components
                )
                if len(same_name) > 1 and not full_occurrence:
                    _record_import_warning(
                        model,
                        f'Multi species "{species_id}" has ambiguous repeated '
                        "component names without occurrence metadata.",
                        category="package:multi",
                        severity="dropped",
                    )
                    return None
                if not same_name:
                    continue
                original_index = same_name[0]
                explicit_by_index[original_index] = source_component
                remaining = [
                    (index, component)
                    for index, component in remaining
                    if index != original_index
                ]
        for component_index, component in enumerate(target.components):
            source_component = explicit_by_index.get(component_index)
            if source_component is None:
                _clear_multi_component_state(component)
            else:
                _copy_multi_component_state(source_component, component)

    def _source_components_for_molecule(
        src_sp_id: str,
        src_struct: Species,
        src_mol_idx: int,
        src_variant_idx: int,
    ) -> Optional[Dict[int, object]]:
        if src_mol_idx >= len(src_struct.molecules):
            return None
        src_mol = src_struct.molecules[src_mol_idx]
        src_vpos = (
            getattr(model, "multi_species_variant_component_positions", {}) or {}
        ).get(src_sp_id)
        if src_vpos and 0 <= src_variant_idx < len(src_vpos):
            src_positions = src_vpos[src_variant_idx]
        else:
            src_positions = model.multi_species_component_positions.get(src_sp_id)
        if src_positions is None:
            src_indices = list(range(len(src_mol.components)))
        else:
            src_indices = [
                c_idx for m_idx, c_idx in src_positions if m_idx == src_mol_idx
            ]
            if len(src_indices) != len(src_mol.components):
                _record_import_warning(
                    model,
                    f'Multi species "{src_sp_id}" has inconsistent '
                    "retained component positions; mapped products cannot be reconstructed.",
                    category="package:multi",
                    severity="dropped",
                )
                return None
        return dict(zip(src_indices, src_mol.components))

    for mapping in getattr(reference, "multi_component_maps", []) or []:
        source_reference = next(
            (
                item
                for item in reaction.reactants
                if getattr(item, "id", None) == mapping.reactant
            ),
            None,
        )
        if source_reference is None:
            _record_import_warning(
                model,
                f'Reaction "{reaction.id}" Multi product map references unknown '
                f'reactant "{mapping.reactant}"; mapping was not applied.',
                category="package:multi",
                severity="dropped",
            )
            continue
        source_species = model.species.get(source_reference.species)
        source_type = source_species.species_type if source_species else None
        source_variant_idx = (reactant_variant_overrides or {}).get(mapping.reactant, 0)
        source_variants = (
            getattr(model, "multi_species_pattern_variants", {}) or {}
        ).get(source_reference.species)
        if source_variants and 0 <= source_variant_idx < len(source_variants):
            source_pattern = source_variants[source_variant_idx]
        else:
            source_pattern = model.multi_species_patterns.get(source_reference.species)
        if not source_type or not source_pattern:
            continue
        try:
            source_structure = read_from_string(source_pattern)
        except (TypeError, ValueError):
            continue
        source_location = _multi_alias_location(
            model, source_type, mapping.reactant_component
        )
        target_location = _multi_alias_location(
            model, species.species_type, mapping.product_component
        )
        if source_location is None or target_location is None:
            _record_import_warning(
                model,
                f'Reaction "{reaction.id}" Multi product map could not resolve '
                f'"{mapping.reactant_component}" to "{mapping.product_component}"; '
                "mapping was not applied.",
                category="package:multi",
                severity="dropped",
            )
            continue
        source_kind, source_mol_spec, source_comp_spec = source_location
        target_kind, target_mol_spec, target_comp_spec = target_location

        if source_kind == "molecule" and target_kind == "molecule":
            src_comps = _source_components_for_molecule(
                source_reference.species,
                source_structure,
                source_mol_spec,
                source_variant_idx,
            )
            if src_comps is None or target_mol_spec >= len(result.molecules):
                continue
            target_molecule = result.molecules[target_mol_spec]
            for index, target_component in enumerate(target_molecule.components):
                source_component = src_comps.get(index)
                if source_component is not None:
                    _copy_multi_component_state(
                        source_component,
                        target_component,
                        inherit_only=True,
                        explicit_product_binding=(target_mol_spec, index)
                        in explicit_binding_positions,
                    )
                    mapped_positions.add((target_mol_spec, index))
        elif source_kind == "molecule_group" and target_kind == "molecule_group":
            for s_midx, t_midx in zip(source_mol_spec, target_mol_spec):
                src_comps = _source_components_for_molecule(
                    source_reference.species,
                    source_structure,
                    s_midx,
                    source_variant_idx,
                )
                if src_comps is None or t_midx >= len(result.molecules):
                    continue
                target_molecule = result.molecules[t_midx]
                for index, target_component in enumerate(target_molecule.components):
                    source_component = src_comps.get(index)
                    if source_component is not None:
                        _copy_multi_component_state(
                            source_component,
                            target_component,
                            inherit_only=True,
                            explicit_product_binding=(t_midx, index)
                            in explicit_binding_positions,
                        )
                        mapped_positions.add((t_midx, index))
        elif source_kind in {"component", "component_group"} and target_kind in {
            "component",
            "component_group",
        }:
            src_comps = _source_components_for_molecule(
                source_reference.species,
                source_structure,
                source_mol_spec,
                source_variant_idx,
            )
            if src_comps is None or target_mol_spec >= len(result.molecules):
                continue
            target_molecule = result.molecules[target_mol_spec]
            src_c_list = (
                source_comp_spec
                if source_kind == "component_group"
                else (source_comp_spec,)
            )
            tgt_c_list = (
                target_comp_spec
                if target_kind == "component_group"
                else (target_comp_spec,)
            )
            for s_cidx, t_cidx in zip(src_c_list, tgt_c_list):
                if s_cidx in src_comps and t_cidx < len(target_molecule.components):
                    _copy_multi_component_state(
                        src_comps[s_cidx],
                        target_molecule.components[t_cidx],
                        inherit_only=True,
                        explicit_product_binding=(target_mol_spec, t_cidx)
                        in explicit_binding_positions,
                    )
                    mapped_positions.add((target_mol_spec, t_cidx))
    if retained_positions is not None:
        retained = set(tuple(position) for position in retained_positions)
        retained.update(mapped_positions)
        for molecule_index, molecule in enumerate(result.molecules):
            molecule.components = [
                component
                for component_index, component in enumerate(molecule.components)
                if (molecule_index, component_index) in retained
            ]
    result.renumber_bonds()
    return result


def _align_multi_anchor_links(
    reactants: List[str], products: List[str]
) -> Tuple[List[str], List[str]]:
    """Ensure unbound __in_<comp> anchor links appear on LHS/RHS when a rule creates/destroys an anchor molecule."""

    lhs_links = set(re.findall(r"\b(__in_[A-Za-z0-9_]+)!\d+", " ".join(reactants)))
    rhs_links = set(re.findall(r"\b(__in_[A-Za-z0-9_]+)!\d+", " ".join(products)))
    if lhs_links == rhs_links:
        return reactants, products

    def add_unbound_links(patterns: List[str], needed: Set[str]) -> List[str]:
        if not needed:
            return patterns
        updated: List[str] = []
        for pat in patterns:
            cur = pat
            for link in sorted(needed):
                if link in cur:
                    continue
                # Attach unbound link onto each non-anchor molecule in the pattern.
                cur = re.sub(
                    r"(M_(?!__multi_comp_)[A-Za-z0-9_]+)\(([^)]*)\)",
                    lambda m, lnk=link: (
                        f"{m.group(1)}({m.group(2)},{lnk})"
                        if m.group(2).strip()
                        else f"{m.group(1)}({lnk})"
                    ),
                    cur,
                )
            updated.append(cur)
        return updated

    return (
        add_unbound_links(reactants, rhs_links - lhs_links),
        add_unbound_links(products, lhs_links - rhs_links),
    )


def _try_factor_elementary_multi_rate(
    rate_expr: str,
    reactant_species_ids: List[str],
    model: SBMLModel,
) -> Optional[str]:
    """Factor reactant concentration/amount terms out of a TotalRate expression for DNF elementary rules."""

    if not reactant_species_ids:
        return None
    counts: "OrderedDict[str, int]" = OrderedDict()
    for sp_id in reactant_species_ids:
        counts[sp_id] = counts.get(sp_id, 0) + 1
    try:
        tree = ast.parse(rate_expr.replace("^", "**"), mode="eval")
    except SyntaxError:
        return None

    # Flatten top-level multiplicative factors.
    factors: List[ast.AST] = []

    def collect_mul(node: ast.AST) -> None:
        if isinstance(node, ast.BinOp) and isinstance(node.op, ast.Mult):
            collect_mul(node.left)
            collect_mul(node.right)
        else:
            factors.append(node)

    collect_mul(tree.body)
    remaining = list(factors)
    extra_scalar = 1.0
    extra_divisors: List[str] = []
    reserved_names = _reserved_model_names(model)
    for sp_id, stoich in counts.items():
        std = standardize_name(sp_id)
        sp = model.species.get(sp_id)
        amt_name = f"{std}_amt" if f"{std}_amt" not in reserved_names else None
        conc_call = f"_c_{std}"
        matched = 0
        next_remaining: List[ast.AST] = []
        for fac in remaining:
            if matched < stoich:
                if isinstance(fac, ast.Name) and (
                    fac.id == std or (amt_name is not None and fac.id == amt_name)
                ):
                    matched += 1
                    continue
                if (
                    isinstance(fac, ast.Call)
                    and isinstance(fac.func, ast.Name)
                    and fac.func.id == conc_call
                    and not fac.args
                ):
                    matched += 1
                    if sp is not None and sp.compartment:
                        extra_divisors.append(
                            _current_compartment_size_expression(sp.compartment, model)
                        )
                    continue
                if (
                    isinstance(fac, ast.BinOp)
                    and isinstance(fac.op, ast.Div)
                    and isinstance(fac.left, ast.Name)
                    and (
                        fac.left.id == std
                        or (amt_name is not None and fac.left.id == amt_name)
                    )
                ):
                    matched += 1
                    extra_divisors.append(ast.unparse(fac.right))
                    continue
            next_remaining.append(fac)
        if matched != stoich:
            return None
        remaining = next_remaining
        if stoich > 1:
            extra_scalar *= math.factorial(stoich)

    # Confirm no residual dependence on any factored reactant species.
    residual_parts = [ast.unparse(fac).replace("**", "^") for fac in remaining]
    residual = " * ".join(f"({p})" for p in residual_parts) if residual_parts else "1"
    for sp_id in counts:
        std = standardize_name(sp_id)
        patterns = [f"_c_{re.escape(std)}", re.escape(std)]
        if f"{std}_amt" not in reserved_names:
            patterns.append(f"{re.escape(std)}_amt")
        if re.search(rf"\b(?:{'|'.join(patterns)})\b", residual):
            return None
    if extra_scalar != 1.0:
        residual = f"({_number(extra_scalar)}) * ({residual})"
    for div in extra_divisors:
        residual = f"({residual}) / ({div})"
    return residual


def _expand_multi_reaction_rules(
    reaction_id: str,
    reaction: SBMLReaction,
    candidate: str,
    model: SBMLModel,
    sct: SpeciesCompositionTable,
    structures: Mapping[str, Species],
    non_reaction_state_species: Set[str],
    used_labels: Set[str],
    observable_converted_rules: Optional[Set[str]],
    time_rate_functions: Optional[List[str]],
    replace_loc_params: bool,
    species_compartment_prefix: bool,
    synthetic_rate_rule_variables: Optional[Set[str]],
) -> Optional[List[str]]:
    """Expand a Multi reaction involving DNF multi-variant species or dynamic feature counts."""

    if not model.multi_executable:
        return None
    variants_map = getattr(model, "multi_species_pattern_variants", {}) or {}
    fc_specs = getattr(model, "multi_feature_count_specs", {}) or {}
    dynamic_fc_entries = {
        (sref, sf_id): spec
        for (rxn, sref, sf_id), spec in fc_specs.items()
        if rxn == reaction_id and spec.get("fixed_count") is None
    }
    active_reactants = [
        ref
        for ref in reaction.reactants
        if not is_ghost_empty_set(ref.species, model)
        and ref.species not in non_reaction_state_species
    ]
    active_products = [
        ref
        for ref in reaction.products
        if not is_ghost_empty_set(ref.species, model)
        and ref.species not in non_reaction_state_species
    ]
    has_multi_variant = any(
        len(variants_map.get(ref.species, ())) > 1
        for ref in (*active_reactants, *active_products)
    )
    if not has_multi_variant and not dynamic_fc_entries:
        return None

    # Identify reactant refs named by product component maps or dynamic feature counts.
    mapped_ref_ids = {
        mapping.reactant
        for prod in active_products
        for mapping in (getattr(prod, "multi_component_maps", []) or [])
    } | {sref for sref, _sf in dynamic_fc_entries}

    # Build reactant choice groups: identical unmapped reactant copies use
    # combinations_with_replacement so BNGL's symmetry factor reproduces the
    # exact multinomial expansion of (P_1 + ... + P_K)^m.
    reactant_groups: List[Tuple[List[Tuple[object, str]], List[Tuple[int, ...]]]] = []
    consumed_ref_indices: Set[int] = set()
    for idx, ref in enumerate(active_reactants):
        if idx in consumed_ref_indices:
            continue
        stoich = int(round(ref.stoichiometry))
        comp = _multi_reference_compartment(
            ref, model, getattr(model.species.get(ref.species), "compartment", "")
        )
        n_vars = max(1, len(variants_map.get(ref.species, ())))
        ref_id = getattr(ref, "id", None) or ""
        if ref_id in mapped_ref_ids:
            for _ in range(stoich):
                reactant_groups.append(([(ref, comp)], [(v,) for v in range(n_vars)]))
            consumed_ref_indices.add(idx)
        else:
            # Merge any identical unmapped reactant references of the same species/compartment.
            group_refs = [(ref, comp)] * stoich
            consumed_ref_indices.add(idx)
            for j in range(idx + 1, len(active_reactants)):
                if j in consumed_ref_indices:
                    continue
                other = active_reactants[j]
                other_id = getattr(other, "id", None) or ""
                other_comp = _multi_reference_compartment(
                    other,
                    model,
                    getattr(model.species.get(other.species), "compartment", ""),
                )
                if (
                    other_id not in mapped_ref_ids
                    and other.species == ref.species
                    and other_comp == comp
                ):
                    group_refs.extend(
                        [(other, other_comp)] * int(round(other.stoichiometry))
                    )
                    consumed_ref_indices.add(j)
            total_k = len(group_refs)
            combos = list(
                itertools.combinations_with_replacement(range(n_vars), total_k)
            )
            reactant_groups.append((group_refs, combos))

    def render_species_variant(sp_id: str, v_idx: int, comp_override: str) -> str:
        vars_for_sp = variants_map.get(sp_id)
        if vars_for_sp and 0 <= v_idx < len(vars_for_sp):
            struct = read_from_string(vars_for_sp[v_idx])
            if comp_override:
                default_comp = getattr(model.species.get(sp_id), "compartment", "")
                _override_structure_compartment(struct, comp_override, default_comp)
            rendered = _pattern(struct)
            if species_compartment_prefix and comp_override:
                rendered = _species_compartment_prefix(rendered, comp_override)
            return rendered
        return _reaction_pattern(
            sp_id,
            sct,
            model,
            comp_override,
            species_compartment_prefix=species_compartment_prefix,
        )

    def _state_map(struct: Species) -> Dict[Tuple[int, str], str]:
        return {
            (m_idx, comp.name): comp.active_state
            for m_idx, mol in enumerate(struct.molecules)
            for comp in mol.components
            if comp.active_state
        }

    emitted_lines: List[str] = []
    all_reactant_combos = list(
        itertools.product(*(combos for _refs, combos in reactant_groups))
    )
    if len(all_reactant_combos) > 256:
        _record_import_warning(
            model,
            f'Reaction "{reaction_id}" DNF expansion exceeds 256 rules; omitted.',
            category="package:multi",
            severity="dropped",
        )
        return []

    branch_num = 0
    for group_choices in all_reactant_combos:
        branch_num += 1
        chosen_reactants: List[str] = []
        chosen_reactant_sp_ids: List[str] = []
        ref_variant_overrides: Dict[str, int] = {}
        chosen_reactant_structs: List[Tuple[str, Species]] = []
        for (group_refs, _combos), choice_tuple in zip(reactant_groups, group_choices):
            for (ref, comp), v_idx in zip(group_refs, choice_tuple):
                ref_id = getattr(ref, "id", None) or ""
                if ref_id:
                    ref_variant_overrides[ref_id] = v_idx
                pat = render_species_variant(ref.species, v_idx, comp)
                chosen_reactants.append(pat)
                chosen_reactant_sp_ids.append(ref.species)
                vars_for_sp = variants_map.get(ref.species)
                if vars_for_sp and 0 <= v_idx < len(vars_for_sp):
                    chosen_reactant_structs.append(
                        (ref.species, read_from_string(vars_for_sp[v_idx]))
                    )

        # Resolve dynamic feature-count overrides for this branch.
        fc_overrides: Dict[Tuple[str, str], int] = {}
        for (sref, sf_id), spec in dynamic_fc_entries.items():
            v_idx = ref_variant_overrides.get(sref, 0)
            v_counts = spec.get("variant_counts") or []
            if 0 <= v_idx < len(v_counts):
                fc_overrides[(sref, sf_id)] = v_counts[v_idx]

        def _inherit_multi_spectators(
            prod_sp_id: str,
            base_struct: Species,
        ) -> List[Species]:
            """Inherit unspecified spectator component states from a matching
            same-speciesType DNF reactant branch (SBML Multi v1 spec, 3.22).
            """
            prod_sp = model.species.get(prod_sp_id)
            prod_st = prod_sp.species_type if prod_sp else None
            if not prod_st:
                return [base_struct]
            same_type_reactants = [
                (r_id, r_st)
                for r_id, r_st in chosen_reactant_structs
                if getattr(model.species.get(r_id), "species_type", None) == prod_st
                and len(r_st.molecules) == len(base_struct.molecules)
            ]
            if len(same_type_reactants) != 1:
                return [base_struct]
            r_sp_id, r_struct = same_type_reactants[0]
            allowed_by_comp = (
                getattr(model, "multi_species_allowed_feature_states", {}) or {}
            ).get(r_sp_id, {})

            candidates: List[Species] = [copy.deepcopy(base_struct)]
            for m_idx, (r_mol, p_mol) in enumerate(
                zip(r_struct.molecules, base_struct.molecules)
            ):
                if r_mol.name != p_mol.name:
                    continue
                r_groups: "OrderedDict[str, List[int]]" = OrderedDict()
                for c_idx, comp in enumerate(r_mol.components):
                    r_groups.setdefault(comp.name, []).append(c_idx)
                p_groups: "OrderedDict[str, List[int]]" = OrderedDict()
                for c_idx, comp in enumerate(p_mol.components):
                    p_groups.setdefault(comp.name, []).append(c_idx)

                for comp_name, r_indices in r_groups.items():
                    p_indices = p_groups.get(comp_name, [])
                    if not p_indices:
                        # Reactant constrains a spectator component omitted from
                        # the product pattern: append copies from the reactant.
                        for cand in candidates:
                            for r_i in r_indices:
                                cand.molecules[m_idx].components.append(
                                    copy.deepcopy(r_mol.components[r_i])
                                )
                        continue
                    if len(r_indices) == 1 and len(p_indices) == 1:
                        r_state = r_mol.components[r_indices[0]].active_state
                        p_state = p_mol.components[p_indices[0]].active_state
                        if r_state and not p_state:
                            for cand in candidates:
                                cand.molecules[m_idx].components[
                                    p_indices[0]
                                ].active_state = r_state
                        continue
                    if len(r_indices) > 1 and len(p_indices) == len(r_indices):
                        r_states = [r_mol.components[i].active_state for i in r_indices]
                        p_explicit = [
                            p_mol.components[i].active_state
                            for i in p_indices
                            if p_mol.components[i].active_state
                        ]
                        if not any(r_states) or len(p_explicit) >= len(p_indices):
                            continue
                        if not p_explicit:
                            for cand in candidates:
                                for r_i, p_i in zip(r_indices, p_indices):
                                    if r_mol.components[r_i].active_state:
                                        cand.molecules[m_idx].components[
                                            p_i
                                        ].active_state = r_mol.components[
                                            r_i
                                        ].active_state
                            continue
                        allowed_vals = allowed_by_comp.get((m_idx, comp_name))
                        eligible = [
                            k
                            for k, st in enumerate(r_states)
                            if st and (not allowed_vals or st in allowed_vals)
                        ]
                        if len(eligible) < len(p_explicit):
                            eligible = [k for k, st in enumerate(r_states) if st]
                        if len(eligible) < len(p_explicit):
                            eligible = list(range(len(r_indices)))
                        seen_transitions: Set[
                            Tuple[Tuple[str, ...], Tuple[str, ...]]
                        ] = set()
                        slot_assignments: List[List[str]] = []
                        for chosen_slots in itertools.combinations(
                            eligible, len(p_explicit)
                        ):
                            replaced_sig = tuple(
                                sorted(r_states[k] for k in chosen_slots)
                            )
                            spectator_sig = tuple(
                                sorted(
                                    r_states[k]
                                    for k in range(len(r_indices))
                                    if k not in chosen_slots
                                )
                            )
                            sig = (replaced_sig, spectator_sig)
                            if sig in seen_transitions:
                                continue
                            seen_transitions.add(sig)
                            slots_out = list(r_states)
                            for pos_k, new_st in zip(chosen_slots, p_explicit):
                                slots_out[pos_k] = new_st
                            slot_assignments.append(slots_out)
                        if not slot_assignments:
                            continue
                        next_candidates: List[Species] = []
                        for cand in candidates:
                            for slots_out in slot_assignments:
                                cloned = copy.deepcopy(cand)
                                for p_i, new_st in zip(p_indices, slots_out):
                                    cloned.molecules[m_idx].components[
                                        p_i
                                    ].active_state = new_st
                                next_candidates.append(cloned)
                        candidates = next_candidates
            return candidates

        # Specialize every product reference for this branch.
        product_variant_choices: List[List[str]] = []
        product_failed = False
        for prod_ref in active_products:
            prod_comp = _multi_reference_compartment(
                prod_ref,
                model,
                getattr(model.species.get(prod_ref.species), "compartment", ""),
            )
            prod_variants = variants_map.get(prod_ref.species, ())
            stoich_count = int(round(prod_ref.stoichiometry))
            if len(prod_variants) <= 1:
                mapped = _multi_product_structure(
                    model,
                    prod_ref.species,
                    reaction,
                    prod_ref,
                    variant_index=0,
                    reactant_variant_overrides=ref_variant_overrides,
                )
                base_struct = mapped
                if base_struct is None:
                    raw_pat = (
                        prod_variants[0]
                        if prod_variants
                        else model.multi_species_patterns.get(prod_ref.species)
                    )
                    if raw_pat:
                        try:
                            base_struct = read_from_string(raw_pat)
                        except (TypeError, ValueError):
                            base_struct = None
                if base_struct is not None:
                    inherited_structs = _inherit_multi_spectators(
                        prod_ref.species, base_struct
                    )
                    rendered_options: List[str] = []
                    for p_struct in inherited_structs:
                        _override_structure_compartment(
                            p_struct,
                            prod_comp,
                            getattr(
                                model.species.get(prod_ref.species), "compartment", ""
                            ),
                        )
                        p_pat = _pattern(p_struct, prod_comp)
                        if species_compartment_prefix:
                            p_pat = _species_compartment_prefix(p_pat, prod_comp)
                        rendered_options.append(p_pat)
                    for _ in range(stoich_count):
                        product_variant_choices.append(rendered_options)
                else:
                    p_pat = render_species_variant(prod_ref.species, 0, prod_comp)
                    for _ in range(stoich_count):
                        product_variant_choices.append([p_pat])
                continue

            # Disjunctive product: match uniquely against reactant variant states.
            prod_species = model.species.get(prod_ref.species)
            prod_type = prod_species.species_type if prod_species else None
            matching_indices: List[int] = []
            # Build expected inherited state map from same-speciesType reactant or maps.
            expected_states: Dict[Tuple[int, str], str] = {}
            same_type_reactants = [
                (r_id, r_st)
                for r_id, r_st in chosen_reactant_structs
                if getattr(model.species.get(r_id), "species_type", None) == prod_type
            ]
            if len(same_type_reactants) == 1:
                _r_sp_id, r_struct = same_type_reactants[0]
                expected_states = _state_map(r_struct)
            for p_idx, p_text in enumerate(prod_variants):
                p_struct = read_from_string(p_text)
                p_states = _state_map(p_struct)
                # Product matches if every state constrained in BOTH agrees (except
                # states explicitly changed by the product species across all variants).
                if expected_states:
                    shared_keys = set(p_states) & set(expected_states)
                    # Determine keys fixed to one value across all product variants
                    # (those are explicitly changed by the reaction).
                    all_p_states = [
                        _state_map(read_from_string(vt)) for vt in prod_variants
                    ]
                    changed_keys = {
                        k
                        for k in shared_keys
                        if len({st.get(k) for st in all_p_states}) == 1
                        and all_p_states[0].get(k) != expected_states.get(k)
                    }
                    preserved_keys = shared_keys - changed_keys
                    if all(p_states[k] == expected_states[k] for k in preserved_keys):
                        matching_indices.append(p_idx)
            if len(matching_indices) != 1:
                _record_import_warning(
                    model,
                    f'Reaction "{reaction_id}" product "{prod_ref.species}" has '
                    f"{len(matching_indices)} matching disjunctive variants; "
                    "non-deterministic disjunctive products are not representable.",
                    category="package:multi",
                    severity="dropped",
                )
                product_failed = True
                break
            p_vidx = matching_indices[0]
            mapped = _multi_product_structure(
                model,
                prod_ref.species,
                reaction,
                prod_ref,
                variant_index=p_vidx,
                reactant_variant_overrides=ref_variant_overrides,
            )
            if mapped is not None:
                inherited_structs = _inherit_multi_spectators(prod_ref.species, mapped)
                rendered_options = []
                for p_struct in inherited_structs:
                    p_pat = _pattern(p_struct, prod_comp)
                    if species_compartment_prefix:
                        p_pat = _species_compartment_prefix(p_pat, prod_comp)
                    rendered_options.append(p_pat)
                for _ in range(stoich_count):
                    product_variant_choices.append(rendered_options)
            else:
                p_pat = render_species_variant(prod_ref.species, p_vidx, prod_comp)
                for _ in range(stoich_count):
                    product_variant_choices.append([p_pat])
        if product_failed:
            return []

        processed = process_reaction_rate(
            reaction,
            reaction_id,
            model,
            observable_converted_rules=observable_converted_rules,
            reactant_structures=structures,
            conversion_factor=_conversion_factor_for_reaction(reaction, model),
            replace_loc_params=replace_loc_params,
            synthetic_rate_rule_variables=synthetic_rate_rule_variables,
            feature_count_overrides=fc_overrides or None,
        )
        rate = processed.rate_string
        is_total = processed.is_total_rate

        # When a multi-variant reactant appears in a TotalRate law (e.g.
        # multiplied by __multi_sum_... or a modifier), factor the reactant
        # linearly into an elementary BNGL functional rate so each DNF branch
        # fires strictly in proportion to its own matched species.
        if is_total and "," not in rate:
            factored = _try_factor_elementary_multi_rate(
                rate, chosen_reactant_sp_ids, model
            )
            if factored is not None:
                is_total = False
                if time_rate_functions is not None:
                    fn_name = f"_mrate_{candidate}_dnf{branch_num}"
                    time_rate_functions.append(f"{fn_name}() = {factored}")
                    rate = f"{fn_name}()"
                else:
                    rate = factored

        if is_total and model.multi_executable:
            abstract_ids = getattr(model, "multi_abstract_species_ids", set()) or set()
            if any(
                sp_id in abstract_ids and _expression_mentions_species(rate, sp_id)
                for sp_id in chosen_reactant_sp_ids
            ):
                _record_import_warning(
                    model,
                    f'Reaction "{reaction_id}" requires an aggregate TotalRate law '
                    "on an abstract SBML-Multi pattern rule, which cannot be lowered "
                    "soundly per concrete species.",
                    category="package:multi",
                    severity="dropped",
                )
                return []

        product_combos = (
            list(itertools.product(*product_variant_choices))
            if product_variant_choices
            else [()]
        )
        for prod_combo in product_combos:
            branch_reactants, branch_products = _align_multi_anchor_links(
                list(chosen_reactants), list(prod_combo)
            )
            branch_rate = rate
            if reaction.multi_intra_species and _has_real_multi_bond(
                (*branch_reactants, *branch_products)
            ):
                orig_branch_reactants = len(branch_reactants)
                if len(branch_reactants) > 1:
                    joined_r = _join_intra_species_patterns(branch_reactants)
                    if joined_r is None:
                        _record_import_warning(
                            model,
                            f'Intra-species reaction "{reaction_id}" combines molecules '
                            "in incompatible compartments and cannot be lowered.",
                            category="package:multi",
                            severity="dropped",
                        )
                        return []
                    branch_reactants = [joined_r]
                    if not is_total:
                        branch_comp = _reaction_compartment_id(reaction, model)
                        if branch_comp:
                            comp_obj = model.compartments.get(branch_comp)
                            if (
                                comp_obj is None
                                or int(comp_obj.spatial_dimensions or 3) != 0
                            ):
                                vol_token = (
                                    f"__compartment_{standardize_name(branch_comp)}__"
                                )
                                scale_div = (
                                    f"({vol_token})**({orig_branch_reactants - 1})"
                                    if orig_branch_reactants > 2
                                    else vol_token
                                )
                                split_branch = _split_top_level_comma(branch_rate)
                                if split_branch is not None:
                                    branch_rate = (
                                        f"({split_branch[0]}) / ({scale_div}), "
                                        f"{split_branch[1]}"
                                    )
                                else:
                                    branch_rate = f"({branch_rate}) / ({scale_div})"
                if len(branch_products) > 1:
                    joined_p = _join_intra_species_patterns(branch_products)
                    if joined_p is None:
                        _record_import_warning(
                            model,
                            f'Intra-species reaction "{reaction_id}" produces molecules '
                            "in incompatible compartments and cannot be lowered.",
                            category="package:multi",
                            severity="dropped",
                        )
                        return []
                    branch_products = [joined_p]
            if _multi_has_incompatible_cross_compartment_bond(
                [*branch_reactants, *branch_products], model
            ):
                _record_import_warning(
                    model,
                    f'Reaction "{reaction_id}" bonds Multi molecules across compartments '
                    "whose spatial dimensions are not adjacent (|dim1 - dim2| != 1).",
                    category="package:multi",
                    severity="dropped",
                )
                return []
            rule_label = f"{candidate}_dnf{branch_num}"
            suffix = 2
            while rule_label in used_labels:
                rule_label = f"{candidate}_dnf{branch_num}_{suffix}"
                suffix += 1
            used_labels.add(rule_label)
            total_mod = " TotalRate" if is_total else ""
            emitted_lines.append(
                f"{rule_label}: {' + '.join(branch_reactants) if branch_reactants else '0'} "
                f"-> {' + '.join(branch_products) if branch_products else '0'} {branch_rate}{total_mod}"
            )

    return emitted_lines


def _split_top_level_comma(text: str) -> Optional[Tuple[str, str]]:
    """Split ``text`` on the first comma outside parentheses."""

    depth = 0
    for index, character in enumerate(text):
        if character == "(":
            depth += 1
        elif character == ")":
            depth -= 1
        elif character == "," and depth == 0:
            return text[:index].strip(), text[index + 1 :].strip()
    return None


def _multi_molecule_type_definitions(
    model: SBMLModel,
) -> Dict[str, List[Tuple[str, List[str]]]]:
    """Return declared component definitions ``{mol_name: [(comp_name, states)]}``."""

    defs: Dict[str, List[Tuple[str, List[str]]]] = {}
    for mt_str in getattr(model, "multi_molecule_types", ()) or ():
        try:
            parsed = read_from_string(str(mt_str))
        except (TypeError, ValueError):
            continue
        for mol in parsed.molecules:
            comps = [(c.name, list(c.states)) for c in mol.components]
            defs[mol.name] = comps
            defs[f"M_{standardize_name(mol.name)}"] = comps
    return defs


def _intra_products_can_stay_connected(
    products: Sequence[str], model: SBMLModel
) -> bool:
    """Return True when intraSpeciesReaction product molecules can stay tethered."""

    defs = _multi_molecule_type_definitions(model)
    if not defs:
        return True
    for pat in products:
        body = pat
        if body.startswith("@") and ":" in body:
            body = body.split(":", 1)[1]
        try:
            parsed = read_from_string(body)
        except (TypeError, ValueError):
            return True
        for mol in parsed.molecules:
            mt_comps = defs.get(mol.name)
            if mt_comps is None:
                continue
            present_counts: Dict[str, int] = {}
            for comp in mol.components:
                present_counts[comp.name] = present_counts.get(comp.name, 0) + 1
                if any(str(b) in {"+", "?"} for b in comp.bonds):
                    return True
            mt_binding_counts: Dict[str, int] = {}
            for comp_name, states in mt_comps:
                if not states:
                    mt_binding_counts[comp_name] = (
                        mt_binding_counts.get(comp_name, 0) + 1
                    )
            for comp_name, total_count in mt_binding_counts.items():
                if present_counts.get(comp_name, 0) < total_count:
                    return True
    return False


def _handle_multi_component_map_permutation(
    reaction_id: str,
    reaction: SBMLReaction,
    model: SBMLModel,
    species_compartment_prefix: bool,
) -> Optional[Tuple[str, object]]:
    """Detect and expand (or refuse) Multi component-map swaps that collapse to X -> X."""

    active_reactants = [
        ref for ref in reaction.reactants if not is_ghost_empty_set(ref.species, model)
    ]
    active_products = [
        ref for ref in reaction.products if not is_ghost_empty_set(ref.species, model)
    ]
    if not any(getattr(ref, "multi_component_maps", None) for ref in active_products):
        return None

    has_mapped_change = False
    mol_map_1to1: Dict[int, int] = {}
    can_expand_1to1 = (
        len(active_reactants) == 1
        and len(active_products) == 1
        and int(round(active_reactants[0].stoichiometry)) == 1
        and int(round(active_products[0].stoichiometry)) == 1
    )

    for prod_ref in active_products:
        maps = getattr(prod_ref, "multi_component_maps", None) or ()
        if not maps:
            continue
        prod_species = model.species.get(prod_ref.species)
        prod_type = prod_species.species_type if prod_species else None
        prod_pattern = model.multi_species_patterns.get(prod_ref.species)
        if not prod_type or not prod_pattern:
            continue
        try:
            prod_struct = read_from_string(prod_pattern)
        except (TypeError, ValueError):
            continue
        for mapping in maps:
            src_ref = next(
                (
                    item
                    for item in active_reactants
                    if getattr(item, "id", None) == mapping.reactant
                ),
                None,
            )
            if src_ref is None:
                continue
            src_species = model.species.get(src_ref.species)
            src_type = src_species.species_type if src_species else None
            src_pattern = model.multi_species_patterns.get(src_ref.species)
            if not src_type or not src_pattern:
                continue
            try:
                src_struct = read_from_string(src_pattern)
            except (TypeError, ValueError):
                continue
            src_loc = _multi_alias_location(model, src_type, mapping.reactant_component)
            dst_loc = _multi_alias_location(model, prod_type, mapping.product_component)
            if src_loc is None or dst_loc is None:
                continue
            src_kind, src_mol_spec, src_comp_spec = src_loc
            dst_kind, dst_mol_spec, dst_comp_spec = dst_loc
            pairs: List[Tuple[int, int]] = []
            if src_kind == "molecule" and dst_kind == "molecule":
                pairs = [(src_mol_spec, dst_mol_spec)]
            elif src_kind == "molecule_group" and dst_kind == "molecule_group":
                pairs = list(zip(src_mol_spec, dst_mol_spec))
            elif src_kind in {"component", "component_group"} and dst_kind in {
                "component",
                "component_group",
            }:
                pairs = [(src_mol_spec, dst_mol_spec)]
            for s_idx, d_idx in pairs:
                if s_idx >= len(src_struct.molecules) or d_idx >= len(
                    prod_struct.molecules
                ):
                    continue
                if can_expand_1to1:
                    mol_map_1to1[s_idx] = d_idx
                s_mol = src_struct.molecules[s_idx]
                d_mol = prod_struct.molecules[d_idx]
                s_by_name = {c.name: c for c in s_mol.components}
                for d_comp in d_mol.components:
                    s_comp = s_by_name.get(d_comp.name)
                    if s_comp is None:
                        continue
                    if (
                        s_comp.active_state
                        and d_comp.active_state
                        and s_comp.active_state != d_comp.active_state
                    ):
                        has_mapped_change = True
                    if s_comp.bonds != d_comp.bonds:
                        has_mapped_change = True

    if not has_mapped_change:
        return None

    # A non-identity component-map permutation collapsed into identical BNGL
    # reactant and product patterns (which BNGL's minimum-edit matcher would
    # silently turn into a no-op). Expand over distinguishing finite-state
    # components when possible; otherwise fail closed.
    if not can_expand_1to1:
        return (
            "dropped",
            f'Reaction "{reaction_id}" speciesTypeComponentMapInProduct induces a '
            "non-identity permutation that collapses to a BNGL no-op and cannot be "
            "expanded automatically.",
        )

    src_ref = active_reactants[0]
    prod_ref = active_products[0]
    src_pattern = model.multi_species_patterns.get(src_ref.species)
    prod_pattern = model.multi_species_patterns.get(prod_ref.species)
    if not src_pattern or not prod_pattern:
        return (
            "dropped",
            f'Reaction "{reaction_id}" speciesTypeComponentMapInProduct permutation '
            "collapsed to a BNGL no-op.",
        )
    src_struct = read_from_string(src_pattern)
    mapped_prod = _multi_product_structure(model, prod_ref.species, reaction, prod_ref)
    if mapped_prod is None:
        mapped_prod = read_from_string(prod_pattern)
    if (
        len(src_struct.molecules) != len(mapped_prod.molecules)
        or set(mol_map_1to1.keys()) != set(range(len(src_struct.molecules)))
        or set(mol_map_1to1.values()) != set(range(len(mapped_prod.molecules)))
    ):
        return (
            "dropped",
            f'Reaction "{reaction_id}" speciesTypeComponentMapInProduct permutation '
            "collapsed to a BNGL no-op without a complete molecule bijection.",
        )

    defs = _multi_molecule_type_definitions(model)
    slots: List[Tuple[int, str, List[str]]] = []
    for m_idx, mol in enumerate(src_struct.molecules):
        mt_comps = defs.get(mol.name)
        if mt_comps is None:
            return (
                "dropped",
                f'Reaction "{reaction_id}" speciesTypeComponentMapInProduct permutation '
                "collapsed to a BNGL no-op for an undeclared molecule type.",
            )
        present_by_name: Dict[str, List[object]] = {}
        for comp in mol.components:
            present_by_name.setdefault(comp.name, []).append(comp)
        mt_counts: Dict[str, int] = {}
        for comp_name, states in mt_comps:
            mt_counts[comp_name] = mt_counts.get(comp_name, 0) + 1
            if not states:
                # Binding site: if omitted or wildcarded, subunits can differ by
                # arbitrary bound partner graphs, which cannot be finitely expanded.
                present_list = present_by_name.get(comp_name, [])
                if len(present_list) < mt_counts[comp_name]:
                    return (
                        "dropped",
                        f'Reaction "{reaction_id}" speciesTypeComponentMapInProduct '
                        "permutation depends on an unspecified binding site and cannot "
                        "be expanded losslessly.",
                    )
                if any(
                    str(b) in {"+", "?"}
                    for c in present_list
                    for b in getattr(c, "bonds", ())
                ):
                    return (
                        "dropped",
                        f'Reaction "{reaction_id}" speciesTypeComponentMapInProduct '
                        "permutation depends on a wildcard binding site and cannot "
                        "be expanded losslessly.",
                    )
        # Collect unspecified finite-state components on this molecule.
        seen_state_names: Set[str] = set()
        for comp_name, states in mt_comps:
            if len(states) < 2 or comp_name in seen_state_names:
                continue
            seen_state_names.add(comp_name)
            present_list = present_by_name.get(comp_name, [])
            if len(present_list) == 1 and not getattr(
                present_list[0], "active_state", ""
            ):
                slots.append((m_idx, comp_name, list(states)))
            elif not present_list:
                slots.append((m_idx, comp_name, list(states)))

    if not slots:
        # No unspecified features or binding sites distinguish the subunits:
        # the symmetric graph is physically identical.
        return None

    total_combos = 1
    for _m_idx, _cname, states in slots:
        total_combos *= len(states)
        if total_combos > 64:
            return (
                "dropped",
                f'Reaction "{reaction_id}" speciesTypeComponentMapInProduct permutation '
                "requires expanding too many distinguishing feature states.",
            )

    src_comp = _multi_reference_compartment(
        src_ref,
        model,
        getattr(model.species.get(src_ref.species), "compartment", ""),
    )
    prod_comp = _multi_reference_compartment(
        prod_ref,
        model,
        getattr(model.species.get(prod_ref.species), "compartment", ""),
    )

    expanded_pairs: List[Tuple[str, str]] = []
    seen_pairs: Set[Tuple[str, str]] = set()
    for state_combo in itertools.product(*(states for _m, _c, states in slots)):
        r_clone = src_struct.copy()
        p_clone = mapped_prod.copy()
        for (m_idx, comp_name, _states), chosen_state in zip(slots, state_combo):
            for clone_mol in (
                r_clone.molecules[m_idx],
                p_clone.molecules[mol_map_1to1[m_idx]],
            ):
                target_comp = next(
                    (c for c in clone_mol.components if c.name == comp_name), None
                )
                if target_comp is not None:
                    target_comp.active_state = chosen_state
                else:
                    from .structures import Component as _MultiComponent

                    clone_mol.components.append(
                        _MultiComponent(
                            comp_name, states=[chosen_state], active_state=chosen_state
                        )
                    )
        _override_structure_compartment(
            r_clone,
            src_comp,
            getattr(model.species.get(src_ref.species), "compartment", ""),
        )
        _override_structure_compartment(
            p_clone,
            prod_comp,
            getattr(model.species.get(prod_ref.species), "compartment", ""),
        )
        r_pat = _pattern(r_clone, src_comp)
        p_pat = _pattern(p_clone, prod_comp)
        if species_compartment_prefix:
            r_pat = _species_compartment_prefix(r_pat, src_comp)
            p_pat = _species_compartment_prefix(p_pat, prod_comp)
        if r_pat != p_pat and (r_pat, p_pat) not in seen_pairs:
            seen_pairs.add((r_pat, p_pat))
            expanded_pairs.append((r_pat, p_pat))

    if expanded_pairs:
        return ("expanded", expanded_pairs)
    return None


def _has_real_multi_bond(patterns: Sequence[str]) -> bool:
    for pat in patterns:
        cleaned = re.sub(
            r"__multi_comp_[^(]+\([^)]*\)|__(?:in|child)_[^,)]*!\d+", "", pat
        )
        if re.search(r"!\d+", cleaned):
            return True
    return False


def _join_intra_species_patterns(patterns: Sequence[str]) -> Optional[str]:
    """Combine intraSpeciesReaction reactant/product patterns into one complex."""
    if not patterns:
        return None
    if len(patterns) == 1:
        return patterns[0]
    comp_prefixes: List[str] = []
    stripped: List[str] = []
    next_bond = 1
    for pat in patterns:
        text = str(pat).strip()
        prefix = ""
        m = re.match(r"^@([A-Za-z0-9_]+):(.*)$", text)
        if m:
            prefix = m.group(1)
            text = m.group(2).strip()
        comp_prefixes.append(prefix)
        bond_map: Dict[str, str] = {}

        def _remap_bond(bm: re.Match[str]) -> str:
            nonlocal next_bond
            old = bm.group(1)
            if old not in bond_map:
                bond_map[old] = str(next_bond)
                next_bond += 1
            return f"!{bond_map[old]}"

        text = re.sub(r"!(\d+)", _remap_bond, text)
        stripped.append(text)
    unique_comps = {c for c in comp_prefixes if c}
    if len(unique_comps) > 1:
        return None
    joined = ".".join(stripped)
    if unique_comps:
        return f"@{next(iter(unique_comps))}:{joined}"
    return joined


def _multi_has_incompatible_cross_compartment_bond(
    patterns: Sequence[str], model: SBMLModel
) -> bool:
    """True when any Multi pattern bonds molecules in compartments with |dim1 - dim2| != 1."""
    if not model.multi_executable or not model.compartments:
        return False
    comp_dims: Dict[str, int] = {
        standardize_name(cid): max(1, int(comp.spatial_dimensions or 3))
        for cid, comp in model.compartments.items()
        if not comp.is_type
    }
    for pat in patterns:
        text = str(pat or "").strip()
        if not text or text == "0":
            continue
        try:
            parse_text = re.sub(r"^@([A-Za-z0-9_]+):(?!:)", r"@\1::", text)
            struct = read_from_string(parse_text)
        except (TypeError, ValueError):
            continue
        species_comp = ""
        prefix_match = re.match(r"^@([A-Za-z0-9_]+):", text)
        if prefix_match:
            species_comp = standardize_name(prefix_match.group(1))
        bond_comps: Dict[str, Set[str]] = {}
        for mol in struct.molecules:
            mcomp = standardize_name(mol.compartment or species_comp)
            if not mcomp:
                continue
            for comp in mol.components:
                for bond in comp.bonds:
                    if bond and bond not in ("+", "?"):
                        bond_comps.setdefault(str(bond), set()).add(mcomp)
        for comps in bond_comps.values():
            if len(comps) < 2:
                continue
            comp_list = sorted(comps)
            for idx, c1 in enumerate(comp_list):
                d1 = comp_dims.get(c1)
                if d1 is None:
                    continue
                for c2 in comp_list[idx + 1 :]:
                    d2 = comp_dims.get(c2)
                    if d2 is None:
                        continue
                    if abs(d1 - d2) != 1:
                        return True
    return False


def _compartments_are_adjacent(
    first_id: Optional[str],
    second_id: Optional[str],
    compartments: Mapping[str, object],
) -> bool:
    if not first_id or not second_id:
        return False
    first = compartments.get(first_id)
    second = compartments.get(second_id)
    if first is None or second is None:
        return False
    return (
        getattr(first, "outside", None) == second_id
        or getattr(second, "outside", None) == first_id
    )


def write_reaction_rules(
    model: SBMLModel,
    sct: SpeciesCompositionTable,
    atomize: bool,
    observable_converted_rules: Optional[Set[str]] = None,
    time_rate_functions: Optional[List[str]] = None,
    replace_loc_params: bool = True,
    species_compartment_prefix: bool = False,
    synthetic_rate_rule_variables: Optional[Set[str]] = None,
    algebraic_targets: Optional[Set[str]] = None,
) -> List[str]:
    with _writer_model_cache(model):
        return _write_reaction_rules_impl(
            model,
            sct,
            atomize,
            observable_converted_rules=observable_converted_rules,
            time_rate_functions=time_rate_functions,
            replace_loc_params=replace_loc_params,
            species_compartment_prefix=species_compartment_prefix,
            synthetic_rate_rule_variables=synthetic_rate_rule_variables,
            algebraic_targets=algebraic_targets,
        )


def _write_reaction_rules_impl(
    model: SBMLModel,
    sct: SpeciesCompositionTable,
    atomize: bool,
    observable_converted_rules: Optional[Set[str]] = None,
    time_rate_functions: Optional[List[str]] = None,
    replace_loc_params: bool = True,
    species_compartment_prefix: bool = False,
    synthetic_rate_rule_variables: Optional[Set[str]] = None,
    algebraic_targets: Optional[Set[str]] = None,
) -> List[str]:
    # BNGL represents stoichiometry by repeating a species pattern. Very
    # large source stoichiometries cannot therefore be represented as a
    # practical rule-based pattern, even though SBML accepts the integer.
    max_bngl_stoichiometry = 100
    lines = []
    used_labels = set()
    # In SBML, a rate rule is the defining derivative for its variable.  A
    # species may still occur in a reaction in real-world models (including
    # several BioModels records), but retaining that participant in BNGL would
    # add the reaction stoichiometric contribution a second time.  Keep the
    # species in the kinetic expression as a state operand while removing it
    # from the reaction pattern; the synthetic TotalRate rule below then owns
    # its derivative, matching libRoadRunner's rate-rule semantics.
    rate_rule_species = {
        species_id
        for species_id in model.species
        if any(
            rule.variable == species_id
            or standardize_name(str(rule.variable or ""))
            == standardize_name(str(species_id))
            for rule in model.rules
            if getattr(rule, "type", "") == "rate" and rule.variable
        )
    }
    algebraic_assignment_species = set(_lowerable_species_assignment_rules(model))
    boundary_algebraic_species = {
        species_id
        for species_id in (algebraic_targets or ())
        if species_id in model.species
        and getattr(model.species[species_id], "boundary_condition", False)
    }
    non_reaction_state_species = (
        rate_rule_species | algebraic_assignment_species | boundary_algebraic_species
    )
    for reaction_id, reaction in model.reactions.items():
        # SBML permits a reaction with no species references.  Preserve its
        # kinetic-law identity as a zero-effect BNGL rule; BNG3's parser and
        # SBML writer both retain ``0 -> 0`` reactions.  This is distinct from
        # a reaction whose participants were removed below because a rate rule
        # is the sole owner of those species derivatives.
        source_is_noop = not reaction.reactants and not reaction.products
        reactant_species = (
            model.species.get(reaction.reactants[0].species)
            if reaction.reactants
            else None
        )
        reactant_compartment = (
            getattr(reactant_species, "compartment", None)
            if reactant_species is not None
            else None
        )
        if reaction.reactants:
            reactant_compartment = _multi_reference_compartment(
                reaction.reactants[0], model, reactant_compartment or ""
            )
        if model.compartments and reactant_compartment:
            for reference in reaction.products:
                if is_ghost_empty_set(reference.species, model):
                    continue
                product_species = model.species.get(reference.species)
                product_compartment = (
                    getattr(product_species, "compartment", None)
                    if product_species is not None
                    else None
                )
                product_compartment = _multi_reference_compartment(
                    reference, model, product_compartment or ""
                )
                if (
                    product_compartment
                    and product_compartment != reactant_compartment
                    and not _compartments_are_adjacent(
                        reactant_compartment,
                        product_compartment,
                        model.compartments,
                    )
                ):
                    _log_transport_info(
                        f"Transport reaction {reaction_id}: {reference.species} "
                        f"moves from {reactant_compartment} to {product_compartment}"
                    )
        dynamic_references = [
            reference
            for reference in [*reaction.reactants, *reaction.products]
            if not is_ghost_empty_set(reference.species, model)
            and reference.variable_stoichiometry
        ]
        # A BNGL reaction pattern can only spell a nonnegative integer
        # molecule count.  A fixed stoichiometry that is negative or
        # fractional is therefore carried by the deterministic flux lowering,
        # where the sign and the fraction live in the rate coefficient
        # instead of in the pattern.
        negative_stoichiometry = any(
            not is_ghost_empty_set(reference.species, model)
            and not reference.variable_stoichiometry
            and math.isfinite(reference.stoichiometry)
            and reference.stoichiometry < 0
            for reference in [*reaction.reactants, *reaction.products]
        )
        # A nonzero fixed stoichiometry that rounds to zero (for example
        # 1.666e-18) cannot be spelled as a BNGL pattern count: emitting a
        # count of zero would silently drop the reaction.  The absolute
        # 1e-9 integer tolerance also misclassifies such tiny coefficients as
        # integral, so detect the rounds-to-zero case explicitly and lower it
        # to a deterministic TotalRate flux that carries the coefficient.
        fractional_stoichiometry = any(
            not is_ghost_empty_set(reference.species, model)
            and not reference.variable_stoichiometry
            and math.isfinite(reference.stoichiometry)
            and (
                (round(reference.stoichiometry) == 0 and reference.stoichiometry != 0)
                or abs(reference.stoichiometry - round(reference.stoichiometry)) > 1e-9
            )
            for reference in [*reaction.reactants, *reaction.products]
        )
        non_pattern_stoichiometry = negative_stoichiometry or fractional_stoichiometry
        oversized_stoichiometries = [
            reference
            for reference in [*reaction.reactants, *reaction.products]
            if not is_ghost_empty_set(reference.species, model)
            and math.isfinite(reference.stoichiometry)
            and reference.stoichiometry >= 0
            and int(round(reference.stoichiometry)) > max_bngl_stoichiometry
        ]
        if dynamic_references:
            dynamic_coefficients = {
                id(reference): _dynamic_species_reference_expression(
                    reference, model, reaction_id
                )
                for reference in dynamic_references
            }
            not_lowerable = next(
                (
                    reference
                    for reference in dynamic_references
                    if dynamic_coefficients[id(reference)] is None
                ),
                None,
            )
            has_fbc = _has_package_warning(model, "fbc")
            if (
                not_lowerable is not None
                or reaction.fast
                or model.multi_executable
                or reaction.multi_intra_species
                or has_fbc
            ):
                reason = (
                    f'Reaction "{reaction_id}" has variable stoichiometry for '
                    f'"{not_lowerable.species}" without a lowerable expression.'
                    if not_lowerable is not None
                    else f'Reaction "{reaction_id}" has variable stoichiometry, '
                    "but fast, executable Multi, or FBC semantics prevent "
                    "deterministic flux lowering."
                )
                _record_import_warning(
                    model,
                    reason,
                    category="stoichiometry",
                    severity="dropped",
                )
                continue

            prepared_math = _prepared_kinetic_math(
                reaction,
                model,
                replace_loc_params=replace_loc_params,
                reaction_id=reaction_id,
            )
            source_flux = _rate_for_reaction(
                reaction,
                model,
                conversion_factor=None,
                observable_converted_rules=observable_converted_rules,
                reactant_ids=[],
                prepared_math=prepared_math,
                replace_loc_params=replace_loc_params,
                synthetic_rate_rule_variables=synthetic_rate_rule_variables,
            )
            net_terms: "OrderedDict[str, List[str]]" = OrderedDict()
            for sign, references in (
                ("-", reaction.reactants),
                ("+", reaction.products),
            ):
                for reference in references:
                    if is_ghost_empty_set(reference.species, model):
                        continue
                    coefficient = dynamic_coefficients.get(id(reference))
                    if coefficient is None:
                        coefficient = _number(reference.stoichiometry)
                    net_terms.setdefault(reference.species, []).append(
                        f"{sign}({coefficient})"
                    )

            _record_import_warning(
                model,
                f'Reaction "{reaction_id}" has a time-varying coefficient; its '
                "deterministic ODE flux was lowered to species-specific TotalRate "
                "rules. Stochastic shared-event trajectories are not claimed.",
                category="stoichiometry",
                severity="info",
            )
            for species_id, terms in net_terms.items():
                species = model.species.get(species_id)
                if (
                    species_id in non_reaction_state_species
                    or species is None
                    or getattr(species, "boundary_condition", False)
                    or getattr(species, "constant", False)
                ):
                    continue
                coefficient = " + ".join(terms)
                factor = _conversion_factor_for_species(species_id, model)
                derivative = f"({coefficient}) * ({source_flux})"
                if factor is not None:
                    derivative = f"({factor}) * ({derivative})"
                pattern = _reaction_pattern(
                    species_id,
                    sct,
                    model,
                    getattr(species, "compartment", ""),
                    species_compartment_prefix=species_compartment_prefix,
                )
                rule_specs = (
                    ("produce", f"if(({derivative}) > 0, ({derivative}), 0)"),
                    ("consume", f"if(({derivative}) < 0, -({derivative}), 0)"),
                )
                can_skip_sign_guard = (
                    not reaction.reversible
                    and len(terms) == 1
                    and _variable_stoich_term_nonnegative(
                        terms[0][1:], source_flux, factor, model
                    )
                )
                for side, rate_expression in rule_specs:
                    if can_skip_sign_guard:
                        produces = terms[0].startswith("+")
                        if (side == "produce") != produces:
                            continue
                        rate_expression = f"({terms[0][1:]}) * ({source_flux})"
                        if factor is not None:
                            rate_expression = f"({factor}) * ({rate_expression})"
                    rule_label = (
                        f"{standardize_name(reaction_id)}_{side}_"
                        f"{standardize_name(species_id)}"
                    )
                    suffix = 2
                    base_label = rule_label
                    while rule_label in used_labels:
                        rule_label = f"{base_label}_{suffix}"
                        suffix += 1
                    used_labels.add(rule_label)
                    if (
                        time_rate_functions is not None
                        and re.search(r"\btime\s*\(", rate_expression)
                        and not re.search(r"(?:_amt\b|_c_)", rate_expression)
                    ):
                        function_name = (
                            f"_trate_{standardize_name(reaction_id)}_{side}_"
                            f"{standardize_name(species_id)}"
                        )
                        time_rate_functions.append(
                            f"{function_name}() = {rate_expression}"
                        )
                        rate_expression = f"{function_name}()"
                    left, right = (
                        ("0", pattern) if side == "produce" else (pattern, "0")
                    )
                    lines.append(
                        f"{rule_label}: {left} -> {right} {rate_expression} TotalRate"
                    )
            continue
        oversized_dynamic_stoichiometry = next(
            (
                reference
                for reference in oversized_stoichiometries
                if reference.variable_stoichiometry
            ),
            None,
        )
        if oversized_dynamic_stoichiometry is not None:
            _record_import_warning(
                model,
                f'Reaction "{reaction_id}" has dynamic stoichiometry for '
                f'"{oversized_dynamic_stoichiometry.species}" above the BNGL '
                "expansion limit; deterministic flux lowering requires fixed "
                "stoichiometry.",
                category="stoichiometry",
                severity="dropped",
            )
            continue
        oversized_fixed_stoichiometry = bool(oversized_stoichiometries)
        # A fixed negative or fractional stoichiometry is carried by the
        # deterministic flux lowering below, so only a stoichiometry that is
        # not a finite number stays unsupported here.
        unsupported = next(
            (
                reference
                for reference in [*reaction.reactants, *reaction.products]
                if not is_ghost_empty_set(reference.species, model)
                and not math.isfinite(reference.stoichiometry)
            ),
            None,
        )
        if unsupported is not None:
            _record_import_warning(
                model,
                f'Reaction "{reaction_id}" has unsupported stoichiometry for '
                f'"{unsupported.species}"; the reaction was omitted because BNGL '
                "requires a fixed finite stoichiometry.",
                category="stoichiometry",
                severity="dropped",
            )
            continue
        if (non_pattern_stoichiometry or oversized_fixed_stoichiometry) and (
            reaction.fast
            or model.multi_executable
            or reaction.multi_intra_species
            or _has_package_warning(model, "fbc")
        ):
            _record_import_warning(
                model,
                f'Reaction "{reaction_id}" has a fixed stoichiometry that a BNGL '
                "reaction pattern cannot spell, but fast, executable Multi, or "
                "FBC semantics prevent deterministic flux lowering; the reaction "
                "was omitted.",
                category="stoichiometry",
                severity="dropped",
            )
            continue
        deterministic_flux_lowering = (
            non_pattern_stoichiometry or oversized_fixed_stoichiometry
        )
        reactants: List[str] = []
        products: List[str] = []
        for reference in reaction.reactants:
            if (
                is_ghost_empty_set(reference.species, model)
                or reference.species in non_reaction_state_species
            ):
                continue
            reactants.extend(
                [
                    _reaction_pattern(
                        reference.species,
                        sct,
                        model,
                        _multi_reference_compartment(
                            reference,
                            model,
                            getattr(
                                model.species.get(reference.species),
                                "compartment",
                                "",
                            ),
                        ),
                        species_compartment_prefix=species_compartment_prefix,
                    )
                ]
                * int(round(reference.stoichiometry))
            )
        for reference in reaction.products:
            if (
                is_ghost_empty_set(reference.species, model)
                or reference.species in non_reaction_state_species
            ):
                continue
            mapped = _multi_product_structure(
                model, reference.species, reaction, reference
            )
            product_compartment = _multi_reference_compartment(
                reference,
                model,
                getattr(model.species.get(reference.species), "compartment", ""),
            )
            if mapped is not None:
                _override_structure_compartment(
                    mapped,
                    product_compartment,
                    getattr(model.species.get(reference.species), "compartment", ""),
                )
                product_pattern = _pattern(mapped, product_compartment)
                if species_compartment_prefix:
                    product_pattern = _species_compartment_prefix(
                        product_pattern, product_compartment
                    )
            else:
                product_pattern = _reaction_pattern(
                    reference.species,
                    sct,
                    model,
                    product_compartment,
                    species_compartment_prefix=species_compartment_prefix,
                )
            products.extend([product_pattern] * int(round(reference.stoichiometry)))
        if (
            not reactants
            and not products
            and not source_is_noop
            and not deterministic_flux_lowering
        ):
            # A reaction whose only participant is rate-rule-controlled has no
            # independent stoichiometric effect after the target is removed.
            # Its kinetic law remains available to rate-rule inlining above.
            # A reaction with fractional or negative stoichiometry is
            # different: its pattern list is empty because the count rounds
            # to zero, while the deterministic flux lowering below still
            # emits the species-specific rate rules that carry its
            # stoichiometry.
            continue
        label = standardize_name(reaction.name or reaction_id)
        candidate = label
        suffix = 2
        while candidate in used_labels:
            candidate = f"{label}_{suffix}"
            suffix += 1
        used_labels.add(candidate)
        structures = {
            species_id: entry.structure
            for species_id, entry in sct.entries.items()
            if entry.structure is not None
        }
        if model.multi_executable and not deterministic_flux_lowering:
            expanded_multi = _expand_multi_reaction_rules(
                reaction_id,
                reaction,
                candidate,
                model,
                sct,
                structures,
                non_reaction_state_species,
                used_labels,
                observable_converted_rules,
                time_rate_functions,
                replace_loc_params,
                species_compartment_prefix,
                synthetic_rate_rule_variables,
            )
            if expanded_multi is not None:
                lines.extend(expanded_multi)
                continue
            reactants, products = _align_multi_anchor_links(reactants, products)

        # A time-only rate has no species/observable marker for BNG2's
        # functional-rate path. Keep it live by emitting a zero-argument
        # function, matching the bounded time-rate port used below.
        def needs_time_wrap(value: str) -> bool:
            return bool(re.search(r"\btime\s*\(", value)) and not re.search(
                r"(?:_amt\b|_c_)", value
            )

        def wrap_time_rate(value: str, suffix: str = "") -> str:
            if time_rate_functions is None or not needs_time_wrap(value):
                return value
            function_name = f"_trate_{candidate}{suffix}"
            time_rate_functions.append(f"{function_name}() = {value}")
            return f"{function_name}()"

        if deterministic_flux_lowering:
            prepared_math = _prepared_kinetic_math(
                reaction,
                model,
                replace_loc_params=replace_loc_params,
                reaction_id=reaction_id,
            )
            source_flux = _rate_for_reaction(
                reaction,
                model,
                conversion_factor=None,
                observable_converted_rules=observable_converted_rules,
                reactant_structures=structures,
                reactant_ids=[],
                prepared_math=prepared_math,
                replace_loc_params=replace_loc_params,
                synthetic_rate_rule_variables=synthetic_rate_rule_variables,
            )
            net_stoichiometry: "OrderedDict[str, float]" = OrderedDict()
            for reference in reaction.reactants:
                if not is_ghost_empty_set(reference.species, model):
                    net_stoichiometry[reference.species] = (
                        net_stoichiometry.get(reference.species, 0.0)
                        - reference.stoichiometry
                    )
            for reference in reaction.products:
                if not is_ghost_empty_set(reference.species, model):
                    net_stoichiometry[reference.species] = (
                        net_stoichiometry.get(reference.species, 0.0)
                        + reference.stoichiometry
                    )
            if negative_stoichiometry:
                message = (
                    f'Reaction "{reaction_id}" has a negative fixed stoichiometry; '
                    "its ODE flux was lowered to species-specific TotalRate rules "
                    "that carry the sign of the coefficient."
                )
            elif fractional_stoichiometry:
                message = (
                    f'Reaction "{reaction_id}" has fixed fractional stoichiometry; '
                    "its ODE flux was lowered to species-specific TotalRate rules."
                )
            else:
                message = (
                    f'Reaction "{reaction_id}" exceeds the BNGL expansion limit '
                    f"of {max_bngl_stoichiometry}; its fixed-stoichiometry ODE flux "
                    "was lowered to species-specific TotalRate rules."
                )
            message += (
                " Deterministic trajectories preserve SBML derivatives; stochastic "
                "trajectories do not preserve shared reaction-event coupling."
            )
            _record_import_warning(
                model,
                message,
                category="stoichiometry",
                severity="info",
            )
            for species_id, coefficient in net_stoichiometry.items():
                species = model.species.get(species_id)
                if (
                    species_id in non_reaction_state_species
                    or coefficient == 0
                    or species is None
                    or getattr(species, "boundary_condition", False)
                    or getattr(species, "constant", False)
                ):
                    continue
                factor = _conversion_factor_for_species(species_id, model)
                # The coefficient has to keep every digit the source value
                # carries: the lowered rule *is* the species' derivative, so a
                # coefficient rounded to six significant digits changes the
                # trajectory.
                derivative = f"({_number(coefficient)}) * ({source_flux})"
                if factor is not None:
                    derivative = f"({factor}) * ({derivative})"
                pattern = _reaction_pattern(
                    species_id,
                    sct,
                    model,
                    getattr(species, "compartment", ""),
                    species_compartment_prefix=species_compartment_prefix,
                )
                # The reaction's extent rate is the kinetic law's value, and a
                # negative one runs the reaction backwards (SBML Level 3
                # Version 2 Core Sec. 4.11.7), so the side follows the sign
                # of the derivative and not the sign of the coefficient.  A
                # single rule with a signed rate is correct for the ODE, but
                # the stochastic engine cannot give a reaction a negative
                # propensity, so the rate is guarded on the derivative's sign.
                positive = f"if(({derivative}) > 0, ({derivative}), 0)"
                negative = f"if(({derivative}) < 0, -({derivative}), 0)"
                rule_specs = (("produce", positive), ("consume", negative))
                for side, rate_expression in rule_specs:
                    produces = side == "produce"
                    rule_label = f"{candidate}_{side}_{standardize_name(species_id)}"
                    label_suffix = 2
                    while rule_label in used_labels:
                        rule_label = (
                            f"{candidate}_{side}_{standardize_name(species_id)}"
                            f"_{label_suffix}"
                        )
                        label_suffix += 1
                    used_labels.add(rule_label)
                    rate_expression = wrap_time_rate(
                        rate_expression,
                        f"_{side}_{standardize_name(species_id)}",
                    )
                    left, right = ("0", pattern) if produces else (pattern, "0")
                    lines.append(
                        f"{rule_label}: {left} -> {right} {rate_expression} TotalRate"
                    )
            continue
        species_cf_map = _mixed_conversion_factor_expressions(reaction, model)
        mixed_source_rate: Optional[str] = None
        if species_cf_map is not None and not model.multi_executable:
            prepared_math = _prepared_kinetic_math(
                reaction,
                model,
                replace_loc_params=replace_loc_params,
                reaction_id=reaction_id,
            )
            reversible_split = (
                _split_reversible_rate(
                    convert_math_expression(
                        prepared_math, protected=_protected_math_names(model)
                    )
                )
                if reaction.reversible
                else None
            )
            # A source-shaped net flux can be projected onto the individual
            # SBML species derivatives.  A reversible law already split into
            # forward/reverse propensities needs a separate directional
            # projection and remains on the conservative unsupported path.
            if reversible_split is None:
                mixed_source_rate = _rate_for_reaction(
                    reaction,
                    model,
                    conversion_factor=None,
                    observable_converted_rules=observable_converted_rules,
                    reactant_structures=structures,
                    reactant_ids=[],
                    prepared_math=prepared_math,
                    replace_loc_params=replace_loc_params,
                    complete_flux=True,
                    synthetic_rate_rule_variables=synthetic_rate_rule_variables,
                )
        # A participant removed from the pattern because a rule controls its
        # value is still an operand of the kinetic law, so
        # the mass-action conversion must not divide its factor out: the rule
        # owns its value, and the law's flux still depends on it.
        rate_reaction = reaction
        if any(
            reference.species in non_reaction_state_species
            for reference in [*reaction.reactants, *reaction.products]
        ):
            rate_reaction = copy.copy(reaction)
            rate_reaction.reactants = [
                reference
                for reference in reaction.reactants
                if reference.species not in non_reaction_state_species
            ]
            rate_reaction.products = [
                reference
                for reference in reaction.products
                if reference.species not in non_reaction_state_species
            ]
        processed = process_reaction_rate(
            rate_reaction,
            reaction_id,
            model,
            observable_converted_rules=observable_converted_rules,
            reactant_structures=structures,
            conversion_factor=(
                None
                if mixed_source_rate is not None
                else _conversion_factor_for_reaction(reaction, model)
            ),
            replace_loc_params=replace_loc_params,
            synthetic_rate_rule_variables=synthetic_rate_rule_variables,
        )
        rate = processed.rate_string
        reversed_numeric_flux = False
        if "," not in rate:
            numeric_rate = _evaluate_arithmetic(convert_math_expression(rate))
            if numeric_rate is not None and numeric_rate < 0:
                # SBML kinetic laws are signed net fluxes.  BNGL reaction
                # rates must be nonnegative, but a constant negative flux is
                # exactly representable by reversing the reaction sides and
                # using its positive magnitude.  Keep this limited to a
                # compile-time constant: a state-dependent sign change would
                # require a conditional propensity that BNGL cannot express
                # without changing the model semantics.
                reversed_numeric_flux = True
                reactants, products = products, reactants
                rate = _number(-numeric_rate)
                _record_import_warning(
                    model,
                    f'Reaction "{reaction_id}" has a negative numeric rate '
                    f"({numeric_rate:g}); reversed the reaction sides and "
                    "emitted the positive flux magnitude.",
                    category="rate",
                    severity="info",
                )
        arrow = (
            "<->"
            if reaction.reversible
            and not processed.force_irreversible
            and not reversed_numeric_flux
            else "->"
        )

        if mixed_source_rate is not None and species_cf_map is not None:
            net_stoichiometry: "OrderedDict[str, float]" = OrderedDict()
            for reference in reaction.reactants:
                if is_ghost_empty_set(reference.species, model):
                    continue
                net_stoichiometry[reference.species] = (
                    net_stoichiometry.get(reference.species, 0.0)
                    - reference.stoichiometry
                )
            for reference in reaction.products:
                if is_ghost_empty_set(reference.species, model):
                    continue
                net_stoichiometry[reference.species] = (
                    net_stoichiometry.get(reference.species, 0.0)
                    + reference.stoichiometry
                )
            _record_import_warning(
                model,
                f'Reaction "{reaction_id}" has differing conversionFactors; '
                "decomposed its deterministic flux into species-specific "
                "TotalRate rules. BNGL stochastic trajectories do not retain "
                "the original shared reaction-event coupling.",
                category="conversionFactor",
                severity="info",
            )
            for species_id, coefficient in net_stoichiometry.items():
                species = model.species.get(species_id)
                if (
                    species_id in non_reaction_state_species
                    or abs(coefficient) <= 1e-12
                    or species is None
                    or getattr(species, "boundary_condition", False)
                    or getattr(species, "constant", False)
                ):
                    continue
                factor = species_cf_map.get(species_id)
                scaled_rate = (
                    mixed_source_rate
                    if factor is None
                    else f"{factor} * ({mixed_source_rate})"
                )
                pattern = _reaction_pattern(
                    species_id,
                    sct,
                    model,
                    getattr(species, "compartment", "") if species else "",
                    species_compartment_prefix=species_compartment_prefix,
                )
                count = int(round(abs(coefficient)))
                repeated = " + ".join([pattern] * count)
                side = "produce" if coefficient > 0 else "consume"
                rule_label = f"{candidate}_{side}_{standardize_name(species_id)}"
                label_suffix = 2
                while rule_label in used_labels:
                    rule_label = (
                        f"{candidate}_{side}_{standardize_name(species_id)}"
                        f"_{label_suffix}"
                    )
                    label_suffix += 1
                used_labels.add(rule_label)
                scaled_rate = wrap_time_rate(
                    scaled_rate,
                    f"_{side}_{standardize_name(species_id)}",
                )
                if coefficient > 0:
                    left, right = "0", repeated
                else:
                    left, right = repeated, "0"
                lines.append(f"{rule_label}: {left} -> {right} {scaled_rate} TotalRate")
            continue

        if arrow == "<->":
            depth = 0
            split_at = -1
            for index, character in enumerate(rate):
                if character == "(":
                    depth += 1
                elif character == ")":
                    depth -= 1
                elif character == "," and depth == 0:
                    split_at = index
                    break
            if split_at >= 0:
                forward = wrap_time_rate(rate[:split_at].strip(), "_f")
                reverse = wrap_time_rate(rate[split_at + 1 :].strip(), "_r")
                rate = f"{forward}, {reverse}"
            else:
                rate = wrap_time_rate(rate)
        else:
            rate = wrap_time_rate(rate)

        # Fail closed when an SBML-Multi pattern rule matching multiple concrete
        # species cannot be factored into an elementary per-species law: applying
        # an aggregate TotalRate flux to every matching concrete species drives
        # unpopulated species negative.
        if model.multi_executable:
            abstract_ids = getattr(model, "multi_abstract_species_ids", set()) or set()
            fwd_rate_text = forward if arrow == "<->" and split_at >= 0 else rate
            rev_rate_text = reverse if arrow == "<->" and split_at >= 0 else rate
            fwd_abstract_ref = any(
                ref.species in abstract_ids
                and _expression_mentions_species(fwd_rate_text, ref.species)
                for ref in rate_reaction.reactants
            )
            rev_abstract_ref = any(
                ref.species in abstract_ids
                and _expression_mentions_species(rev_rate_text, ref.species)
                for ref in rate_reaction.products
            )
            fwd_unsafe = fwd_abstract_ref and (
                processed.forward_is_total_rate
                if arrow == "<->"
                else processed.is_total_rate
            )
            rev_unsafe = (
                arrow == "<->" and rev_abstract_ref and processed.reverse_is_total_rate
            )
            if fwd_unsafe or rev_unsafe:
                _record_import_warning(
                    model,
                    f'Reaction "{reaction_id}" requires an aggregate TotalRate law '
                    "on an abstract SBML-Multi pattern rule, which cannot be lowered "
                    "soundly per concrete species.",
                    category="package:multi",
                    severity="dropped",
                )
                continue

        if (
            model.multi_executable
            and sorted(reactants) == sorted(products)
            and any(
                getattr(ref, "multi_component_maps", None) for ref in reaction.products
            )
        ):
            cmap_outcome = _handle_multi_component_map_permutation(
                reaction_id, reaction, model, species_compartment_prefix
            )
            if cmap_outcome is not None:
                outcome_kind, outcome_payload = cmap_outcome
                if outcome_kind == "dropped":
                    _record_import_warning(
                        model,
                        str(outcome_payload),
                        category="package:multi",
                        severity="dropped",
                    )
                    continue
                if outcome_kind == "expanded":
                    total_mod = " TotalRate" if processed.is_total_rate else ""
                    for pair_idx, (r_pat, p_pat) in enumerate(outcome_payload, 1):
                        pair_label = f"{candidate}_cmap{pair_idx}"
                        suffix = 2
                        while pair_label in used_labels:
                            pair_label = f"{candidate}_cmap{pair_idx}_{suffix}"
                            suffix += 1
                        used_labels.add(pair_label)
                        lines.append(
                            f"{pair_label}: {r_pat} {arrow} {p_pat} {rate}{total_mod}"
                        )
                    continue

        if reaction.multi_intra_species and _has_real_multi_bond(
            (*reactants, *products)
        ):
            orig_reactant_count = len(reactants)
            if len(reactants) > 1:
                joined_r = _join_intra_species_patterns(reactants)
                if joined_r is None:
                    _record_import_warning(
                        model,
                        f'Intra-species reaction "{reaction_id}" combines molecules '
                        "in incompatible compartments and cannot be lowered.",
                        category="package:multi",
                        severity="dropped",
                    )
                    continue
                reactants = [joined_r]
                fwd_is_total = (
                    processed.forward_is_total_rate
                    if arrow == "<->"
                    else processed.is_total_rate
                )
                if not fwd_is_total and reactant_compartment:
                    comp_obj = model.compartments.get(reactant_compartment)
                    if comp_obj is None or int(comp_obj.spatial_dimensions or 3) != 0:
                        vol_token = (
                            f"__compartment_{standardize_name(reactant_compartment)}__"
                        )
                        scale_div = (
                            f"({vol_token})**({orig_reactant_count - 1})"
                            if orig_reactant_count > 2
                            else vol_token
                        )
                        split_rate = _split_top_level_comma(rate)
                        if split_rate is not None:
                            fwd_part, rev_part = split_rate
                            forward = f"({fwd_part}) / ({scale_div})"
                            reverse = rev_part
                            rate = f"{forward}, {reverse}"
                            split_at = len(forward)
                        else:
                            rate = f"({rate}) / ({scale_div})"
            if len(products) > 1 and arrow == "<->":
                orig_product_count = len(products)
                joined_p = _join_intra_species_patterns(products)
                if joined_p is None:
                    _record_import_warning(
                        model,
                        f'Intra-species reaction "{reaction_id}" produces molecules '
                        "in incompatible compartments and cannot be lowered.",
                        category="package:multi",
                        severity="dropped",
                    )
                    continue
                split_rate = _split_top_level_comma(rate)
                if split_rate is not None:
                    fwd_part, rev_part = split_rate
                else:
                    fwd_part, rev_part = rate, rate
                prod_comp = reactant_compartment or _reaction_compartment_id(
                    reaction, model
                )
                if reaction.products:
                    first_prod_sp = model.species.get(reaction.products[0].species)
                    first_prod_comp = _multi_reference_compartment(
                        reaction.products[0],
                        model,
                        getattr(first_prod_sp, "compartment", "") or "",
                    )
                    if first_prod_comp:
                        prod_comp = first_prod_comp
                if not processed.reverse_is_total_rate and prod_comp:
                    comp_obj = model.compartments.get(prod_comp)
                    if comp_obj is None or int(comp_obj.spatial_dimensions or 3) != 0:
                        vol_token = f"__compartment_{standardize_name(prod_comp)}__"
                        scale_div_p = (
                            f"({vol_token})**({orig_product_count - 1})"
                            if orig_product_count > 2
                            else vol_token
                        )
                        rev_part = f"({rev_part}) / ({scale_div_p})"
                fwd_mod = " TotalRate" if processed.forward_is_total_rate else ""
                rev_mod = " TotalRate" if processed.reverse_is_total_rate else ""
                fwd_lbl = f"{candidate}_forward"
                rev_lbl = f"{candidate}_reverse"
                while fwd_lbl in used_labels or rev_lbl in used_labels:
                    fwd_lbl = f"{fwd_lbl}_2"
                    rev_lbl = f"{rev_lbl}_2"
                used_labels.update((fwd_lbl, rev_lbl))
                lines.append(
                    f"{fwd_lbl}: {' + '.join(reactants)} -> {joined_p} {fwd_part.strip()}{fwd_mod}"
                )
                lines.append(
                    f"{rev_lbl}: {joined_p} -> {' + '.join(reactants)} {rev_part.strip()}{rev_mod}"
                )
                continue
            if len(products) > 1 and _intra_products_can_stay_connected(
                products, model
            ):
                joined_p = _join_intra_species_patterns(products)
                if joined_p is None:
                    _record_import_warning(
                        model,
                        f'Intra-species reaction "{reaction_id}" produces molecules '
                        "in incompatible compartments and cannot be lowered.",
                        category="package:multi",
                        severity="dropped",
                    )
                    continue
                products = [joined_p]
        if model.multi_executable and _multi_has_incompatible_cross_compartment_bond(
            [*reactants, *products], model
        ):
            _record_import_warning(
                model,
                f'Reaction "{reaction_id}" bonds Multi molecules across compartments '
                "whose spatial dimensions are not adjacent (|dim1 - dim2| != 1).",
                category="package:multi",
                severity="dropped",
            )
            continue

        # BNGL has one TotalRate modifier for a reversible rule, while an
        # SBML net law may require it for only one directional component.
        # Emit two ordinary rules in that mixed case so each direction keeps
        # its source semantics (complete flux versus mass action).
        if (
            arrow == "<->"
            and processed.forward_is_total_rate != processed.reverse_is_total_rate
            and split_at >= 0
        ):
            forward_modifier = " TotalRate" if processed.forward_is_total_rate else ""
            reverse_modifier = " TotalRate" if processed.reverse_is_total_rate else ""
            forward_label = f"{candidate}_forward"
            reverse_label = f"{candidate}_reverse"
            while forward_label in used_labels or reverse_label in used_labels:
                forward_label = f"{forward_label}_2"
                reverse_label = f"{reverse_label}_2"
            used_labels.update((forward_label, reverse_label))
            reactant_text = " + ".join(reactants) if reactants else "0"
            product_text = " + ".join(products) if products else "0"
            lines.append(
                f"{forward_label}: {reactant_text} -> {product_text} "
                f"{forward}{forward_modifier}"
            )
            lines.append(
                f"{reverse_label}: {product_text} -> {reactant_text} "
                f"{reverse}{reverse_modifier}"
            )
            continue
        total_rate_modifier = " TotalRate" if processed.is_total_rate else ""
        lines.append(
            f"{candidate}: {' + '.join(reactants) if reactants else '0'} "
            f"{arrow} {' + '.join(products) if products else '0'} {rate}"
            f"{total_rate_modifier}"
        )

    for rule in model.rules:
        if not rule.variable or rule.type != "rate":
            continue
        target_id = rule.variable
        if model.multi_executable and target_id in (
            getattr(model, "multi_abstract_species_ids", None) or set()
        ):
            _record_import_warning(
                model,
                f'Rate rule "{rule.variable}" targets abstract SBML-Multi species '
                f'"{target_id}", which cannot be lowered to a concrete seed species.',
                category="package:multi",
                severity="dropped",
            )
            continue
        if target_id not in sct.entries and target_id not in model.species:
            standardized = standardize_name(target_id)
            if standardized in sct.entries:
                target_id = standardized
            else:
                _record_import_warning(
                    model,
                    f'Rate rule "{rule.variable}" has no materialized SBML species; '
                    "it was retained as metadata but no source/sink rule was emitted.",
                )
                continue
        pattern = _reaction_pattern(
            target_id,
            sct,
            model,
            getattr(model.species.get(target_id), "compartment", ""),
            species_compartment_prefix=species_compartment_prefix,
        )
        name = standardize_name(rule.variable)
        lines.append(
            f"__rate_rule_{name}: 0 -> {pattern} {RATE_RULE_META_PREFIX}{name}() TotalRate"
        )
    return lines


def _extract_piecewise_time_breakpoints(
    model: SBMLModel, model_text: str
) -> List[float]:
    """Extract positive finite time thresholds from <piecewise>-derived conditions."""
    has_piecewise = any(
        "piecewise(" in str(getattr(item, "math", "") or "")
        or "if(" in str(getattr(item, "math", "") or "")
        for item in [
            *model.rules,
            *[getattr(rxn, "kinetic_law", None) for rxn in model.reactions.values()],
            *model.function_definitions.values(),
        ]
        if item is not None
    )
    if not has_piecewise:
        return []
    param_vals: Dict[str, float] = {}
    for pid, param in model.parameters.items():
        v = _numeric_value(getattr(param, "value", param))
        if v is not None and math.isfinite(v):
            param_vals[standardize_name(pid)] = float(v)
            param_vals[str(pid)] = float(v)
    term_pat = r"([+-]?(?:\d+(?:\.\d*)?|\.\d+)(?:[eE][+-]?\d+)?|[A-Za-z_][A-Za-z0-9_]*)"
    breakpoints: List[float] = []
    # Scan lowered if(...) expressions in functions and reaction rules for time() comparisons.
    for match in re.finditer(
        rf"(?:\btime\s*\(\s*\)\s*(?:>=|<=|>|<|==|!=)\s*{term_pat}"
        rf"|{term_pat}\s*(?:>=|<=|>|<|==|!=)\s*\btime\s*\(\s*\))",
        model_text,
    ):
        raw_val = match.group(1) or match.group(2)
        if raw_val in param_vals:
            t_val = param_vals[raw_val]
        else:
            try:
                t_val = float(raw_val)
            except (TypeError, ValueError):
                continue
        if math.isfinite(t_val) and t_val > 0.0:
            if not any(abs(t_val - existing) <= 1e-12 for existing in breakpoints):
                breakpoints.append(t_val)
        if len(breakpoints) >= 500:
            break
    return sorted(breakpoints)


def _extract_piecewise_state_breakpoints(
    model: SBMLModel, model_text: str
) -> List[Tuple[str, str]]:
    """Extract CVODE-valid state inequality surfaces from <piecewise>-derived conditions."""

    has_piecewise = any(
        "piecewise(" in str(getattr(item, "math", "") or "")
        or "if(" in str(getattr(item, "math", "") or "")
        for item in [
            *model.rules,
            *[getattr(rxn, "kinetic_law", None) for rxn in model.reactions.values()],
            *model.function_definitions.values(),
        ]
        if item is not None
    )
    if not has_piecewise:
        return []

    def _section_lines(name: str) -> List[str]:
        m = re.search(
            rf"(?ims)^begin\s+{re.escape(name)}\s*$(.*?)^end\s+{re.escape(name)}\s*$",
            model_text,
        )
        if m is None:
            return []
        return [
            line.split("#", 1)[0].strip()
            for line in m.group(1).splitlines()
            if line.split("#", 1)[0].strip()
        ]

    obs_names: Set[str] = set()
    for line in _section_lines("observables"):
        parts = line.split()
        if len(parts) >= 2:
            obs_names.add(parts[1])

    param_names: Set[str] = set()
    for line in _section_lines("parameters"):
        parts = line.split()
        if parts:
            param_names.add(parts[0])

    zero_arg_fns: Dict[str, str] = {}
    for line in _section_lines("functions"):
        m = re.match(r"^([A-Za-z_][A-Za-z0-9_]*)\s*\(\s*\)\s*=\s*(.+)$", line)
        if m:
            zero_arg_fns[m.group(1)] = m.group(2).strip()

    if not obs_names:
        return []

    def _expand_helpers(expr: str) -> str:
        cur = expr
        for _ in range(4):
            nxt = re.sub(
                r"\b([A-Za-z_][A-Za-z0-9_]*)\s*\(\s*\)",
                lambda m: (
                    "time"
                    if m.group(1) == "time"
                    else (
                        f"({zero_arg_fns[m.group(1)]})"
                        if m.group(1) in zero_arg_fns
                        else m.group(0)
                    )
                ),
                cur,
            )
            if nxt == cur:
                break
            cur = nxt
        return cur

    def _classify_affine(node: ast.AST) -> Tuple[int, bool]:
        # Returns (degree in (time, observables): 0=param/const, 1=affine, -1=invalid, has_obs)
        if isinstance(node, ast.Constant) and isinstance(node.value, (int, float)):
            return (0, False)
        if isinstance(node, ast.Name):
            if node.id == "time":
                return (1, False)
            if node.id in obs_names:
                return (1, True)
            if node.id in param_names:
                return (0, False)
            return (-1, False)
        if isinstance(node, ast.UnaryOp) and isinstance(node.op, (ast.UAdd, ast.USub)):
            return _classify_affine(node.operand)
        if isinstance(node, ast.BinOp):
            ldeg, lobs = _classify_affine(node.left)
            rdeg, robs = _classify_affine(node.right)
            if ldeg < 0 or rdeg < 0:
                return (-1, False)
            if isinstance(node.op, (ast.Add, ast.Sub)):
                return (max(ldeg, rdeg), lobs or robs)
            if isinstance(node.op, ast.Mult):
                if ldeg == 1 and rdeg == 1:
                    return (-1, False)
                return (max(ldeg, rdeg), lobs or robs)
            if isinstance(node.op, ast.Div):
                if rdeg == 0:
                    return (ldeg, lobs)
                return (-1, False)
        return (-1, False)

    seen_pairs: Set[Tuple[str, str]] = set()
    surfaces: List[Tuple[str, str]] = []

    def _try_add_compare(lhs_raw: str, rhs_raw: str) -> None:
        lhs = _expand_helpers(lhs_raw)
        rhs = _expand_helpers(rhs_raw)
        try:
            ltree = ast.parse(lhs.replace("^", "**"), mode="eval").body
            rtree = ast.parse(rhs.replace("^", "**"), mode="eval").body
        except SyntaxError:
            return
        ldeg, lobs = _classify_affine(ltree)
        rdeg, robs = _classify_affine(rtree)
        if ldeg < 0 or rdeg < 0 or not (lobs or robs):
            return
        lhs_norm = ast.unparse(ltree)
        rhs_norm = ast.unparse(rtree)
        canonical = tuple(sorted((lhs_norm, rhs_norm)))
        if canonical in seen_pairs:
            return
        seen_pairs.add(canonical)
        surfaces.append((lhs_norm, rhs_norm))

    def _collect_compares(node: ast.AST) -> None:
        if isinstance(node, ast.BoolOp):
            for val in node.values:
                _collect_compares(val)
        elif isinstance(node, ast.UnaryOp) and isinstance(node.op, ast.Not):
            _collect_compares(node.operand)
        elif isinstance(node, ast.Compare) and len(node.comparators) == 1:
            _try_add_compare(ast.unparse(node.left), ast.unparse(node.comparators[0]))

    for line in [*_section_lines("functions"), *_section_lines("reaction rules")]:
        idx = 0
        while True:
            match = re.search(r"\bif\s*\(", line[idx:])
            if match is None:
                break
            start = idx + match.end()
            depth = 1
            pos = start
            comma_at = -1
            while pos < len(line) and depth > 0:
                ch = line[pos]
                if ch == "(":
                    depth += 1
                elif ch == ")":
                    depth -= 1
                elif ch == "," and depth == 1 and comma_at < 0:
                    comma_at = pos
                    break
                pos += 1
            if comma_at > start:
                cond_raw = line[start:comma_at].strip()
                py_cond = cond_raw.replace("&&", " and ").replace("||", " or ")
                py_cond = re.sub(r"(?<![=!<>])!(?!=)", " not ", py_cond)
                try:
                    cond_ast = ast.parse(py_cond.replace("^", "**"), mode="eval").body
                    _collect_compares(cond_ast)
                except SyntaxError:
                    pass
            idx = start
            if len(surfaces) >= 200:
                return surfaces
    return surfaces


def _reaction_rules_section(
    model: SBMLModel,
    sct: SpeciesCompositionTable,
    atomize: bool,
    observable_converted_rules: Optional[Set[str]] = None,
    time_rate_functions: Optional[List[str]] = None,
    replace_loc_params: bool = True,
    species_compartment_prefix: bool = False,
    synthetic_rate_rule_variables: Optional[Set[str]] = None,
    algebraic_targets: Optional[Set[str]] = None,
) -> str:
    """Render the shared reaction-rule implementation as a BNGL section."""

    return _section(
        "reaction rules",
        write_reaction_rules(
            model,
            sct,
            atomize,
            observable_converted_rules=observable_converted_rules,
            time_rate_functions=time_rate_functions,
            replace_loc_params=replace_loc_params,
            species_compartment_prefix=species_compartment_prefix,
            synthetic_rate_rule_variables=synthetic_rate_rule_variables,
            algebraic_targets=algebraic_targets,
        ),
    )


def write_reaction_rules_flat(
    model: SBMLModel,
    sct: SpeciesCompositionTable,
    observable_converted_rules: Optional[Set[str]] = None,
    time_rate_functions: Optional[List[str]] = None,
    replace_loc_params: bool = True,
    species_compartment_prefix: bool = False,
    synthetic_rate_rule_variables: Optional[Set[str]] = None,
    algebraic_targets: Optional[Set[str]] = None,
) -> str:
    """Render the Playground flat reaction-rule writer entry point.

    The Python port receives the already selected species-composition table;
    the table is elemental for flat translation and structured for atomized
    translation.  Both source writer variants therefore share the one
    validation and rate-processing implementation below.
    """

    return _reaction_rules_section(
        model,
        sct,
        atomize=False,
        observable_converted_rules=observable_converted_rules,
        time_rate_functions=time_rate_functions,
        replace_loc_params=replace_loc_params,
        species_compartment_prefix=species_compartment_prefix,
        synthetic_rate_rule_variables=synthetic_rate_rule_variables,
        algebraic_targets=algebraic_targets,
    )


def write_reaction_rules_atomized(
    model: SBMLModel,
    sct: SpeciesCompositionTable,
    observable_converted_rules: Optional[Set[str]] = None,
    time_rate_functions: Optional[List[str]] = None,
    replace_loc_params: bool = True,
    species_compartment_prefix: bool = False,
    synthetic_rate_rule_variables: Optional[Set[str]] = None,
    algebraic_targets: Optional[Set[str]] = None,
) -> str:
    """Render the Playground atomized reaction-rule writer entry point."""

    return _reaction_rules_section(
        model,
        sct,
        atomize=True,
        observable_converted_rules=observable_converted_rules,
        time_rate_functions=time_rate_functions,
        replace_loc_params=replace_loc_params,
        species_compartment_prefix=species_compartment_prefix,
        synthetic_rate_rule_variables=synthetic_rate_rule_variables,
        algebraic_targets=algebraic_targets,
    )


def write_reaction_rules_flat_v2(
    model: SBMLModel,
    sct: SpeciesCompositionTable,
    observable_converted_rules: Optional[Set[str]] = None,
    time_rate_functions: Optional[List[str]] = None,
    replace_loc_params: bool = True,
    species_compartment_prefix: bool = False,
    synthetic_rate_rule_variables: Optional[Set[str]] = None,
    algebraic_targets: Optional[Set[str]] = None,
) -> str:
    """Render the patched Playground flat writer used by BNGL generation."""

    return _reaction_rules_section(
        model,
        sct,
        atomize=False,
        observable_converted_rules=observable_converted_rules,
        time_rate_functions=time_rate_functions,
        replace_loc_params=replace_loc_params,
        species_compartment_prefix=species_compartment_prefix,
        synthetic_rate_rule_variables=synthetic_rate_rule_variables,
        algebraic_targets=algebraic_targets,
    )


def _native_event_ids_for_promotion(
    events: Sequence[SBMLEvent],
    untranslated: Sequence[SBMLEvent],
    context: "EventTranslationContext",
) -> Set[str]:
    """Select the events that must share the native runtime after promotion.

    Only the events that could not be lowered to scheduled actions need the
    native runtime. A scheduled event whose execution instant coincides with
    one of theirs must join it: the two mechanisms have no shared order at
    that instant. Events with distinct instants keep the scheduled path.
    """

    def execution_instant(event: SBMLEvent) -> Optional[float]:
        trigger_time = _native_fixed_trigger_instant(str(event.trigger or ""), context)
        if trigger_time is None:
            return None
        delay_text = str(event.delay or "").strip()
        delay = _numeric_value(delay_text) if delay_text else 0.0
        if delay is None or delay < 0:
            return None
        return round(trigger_time + delay, 9)

    native_ids = {str(event.id) for event in untranslated}
    coincident = {
        instant
        for event in untranslated
        if (instant := execution_instant(event)) is not None
    }
    for event in events:
        if str(event.id) in native_ids:
            continue
        instant = execution_instant(event)
        if instant is not None and instant in coincident:
            native_ids.add(str(event.id))
    # The native runtime orders simultaneous events by priority. If two of
    # them share an instant without distinct priorities, their order is a
    # random draw the source leaves undefined; keep the scheduled lowering
    # and the explicit untranslated diagnostic instead.
    by_instant: Dict[float, List[Optional[float]]] = {}
    for event in events:
        if str(event.id) not in native_ids:
            continue
        instant = execution_instant(event)
        if instant is None:
            continue
        priority_text = str(getattr(event, "priority", None) or "").strip()
        by_instant.setdefault(instant, []).append(_numeric_value(priority_text))
    for priorities in by_instant.values():
        if len(priorities) > 1 and (
            any(priority is None for priority in priorities)
            or len(set(priorities)) != len(priorities)
        ):
            return set()
    return native_ids


def _disambiguate_colliding_compartment_parameters(
    model: SBMLModel,
) -> Tuple[SBMLModel, Dict[str, Tuple[str, str]]]:
    """Disambiguate user parameters colliding with synthetic ``__compartment_<c>__`` or ``_c_<s>``."""

    comp_param_names = {
        f"__compartment_{standardize_name(cid)}__": standardize_name(cid)
        for cid in model.compartments
    }
    conc_helper_names = {
        f"_c_{standardize_name(sid)}": standardize_name(sid) for sid in model.species
    }
    colliding_comp = [
        pid for pid in model.parameters if standardize_name(pid) in comp_param_names
    ]
    colliding_conc = [
        pid
        for pid in model.parameters
        if standardize_name(pid) in conc_helper_names and pid not in colliding_comp
    ]
    if not colliding_comp and not colliding_conc:
        return model, {}
    working = copy.deepcopy(model)
    used_names = (
        {standardize_name(k) for k in working.parameters}
        | {standardize_name(k) for k in working.species}
        | {standardize_name(k) for k in working.compartments}
        | {standardize_name(k) for k in working.function_definitions}
    )
    swaps: Dict[str, Tuple[str, str]] = {}
    rename_map: Dict[str, str] = {}
    for pid in colliding_comp:
        std_pid = standardize_name(pid)
        std_cid = comp_param_names[std_pid]
        temp_user = f"__bng3_user_param_{std_cid}__"
        suffix = 1
        while temp_user in used_names:
            temp_user = f"__bng3_user_param_{std_cid}_{suffix}__"
            suffix += 1
        used_names.add(temp_user)
        comp_alias = f"__bng3_compartment_{std_cid}__"
        suffix = 1
        while comp_alias in used_names:
            comp_alias = f"__bng3_compartment_{std_cid}_{suffix}__"
            suffix += 1
        used_names.add(comp_alias)
        swaps[std_pid] = (temp_user, comp_alias)
        rename_map[pid] = temp_user
        rename_map[std_pid] = temp_user
        param_obj = working.parameters.pop(pid)
        param_obj.id = temp_user
        working.parameters[temp_user] = param_obj
    for pid in colliding_conc:
        std_pid = standardize_name(pid)
        std_sid = conc_helper_names[std_pid]
        temp_user = f"__bng3_user_conc_{std_sid}__"
        suffix = 1
        while temp_user in used_names:
            temp_user = f"__bng3_user_conc_{std_sid}_{suffix}__"
            suffix += 1
        used_names.add(temp_user)
        conc_alias = f"__bng3_c_{std_sid}"
        suffix = 1
        while conc_alias in used_names:
            conc_alias = f"__bng3_c_{std_sid}_{suffix}"
            suffix += 1
        used_names.add(conc_alias)
        swaps[std_pid] = (temp_user, conc_alias)
        rename_map[pid] = temp_user
        rename_map[std_pid] = temp_user
        param_obj = working.parameters.pop(pid)
        param_obj.id = temp_user
        working.parameters[temp_user] = param_obj

    rename_re = re.compile(
        r"\b(?:"
        + "|".join(re.escape(k) for k in sorted(rename_map, key=len, reverse=True))
        + r")\b"
    )

    def _sub(expr: Optional[str]) -> Optional[str]:
        if not expr:
            return expr
        return rename_re.sub(lambda m: rename_map[m.group(0)], expr)

    if getattr(working, "conversion_factor", None) in rename_map:
        working.conversion_factor = rename_map[working.conversion_factor]
    for sp in working.species.values():
        if getattr(sp, "conversion_factor", None) in rename_map:
            sp.conversion_factor = rename_map[sp.conversion_factor]
    for rxn in working.reactions.values():
        kl = getattr(rxn, "kinetic_law", None)
        if kl is not None:
            if isinstance(kl, dict) and kl.get("math"):
                kl["math"] = _sub(str(kl["math"]))
            elif getattr(kl, "math", None):
                kl.math = _sub(kl.math)
    for rule in working.rules:
        if rule.variable in rename_map:
            rule.variable = rename_map[rule.variable]
        if rule.math:
            rule.math = _sub(rule.math)
    for ia in working.initial_assignments:
        if ia.symbol in rename_map:
            ia.symbol = rename_map[ia.symbol]
        if ia.math:
            ia.math = _sub(ia.math)
    for event in working.events:
        if event.trigger:
            event.trigger = _sub(event.trigger)
        if event.delay:
            event.delay = _sub(event.delay)
        if getattr(event, "priority", None):
            event.priority = _sub(event.priority)
        for assign in event.assignments:
            if getattr(assign, "variable", None) in rename_map:
                assign.variable = rename_map[assign.variable]
            if getattr(assign, "math", None):
                assign.math = _sub(assign.math)
    for fn in working.function_definitions.values():
        if getattr(fn, "math", None):
            fn.math = _sub(fn.math)
    return working, swaps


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
    _force_all_native_events: bool = False,
    _native_event_ids: Optional[Set[str]] = None,
    _delayed_volume_snapshots: Optional[
        Mapping[Tuple[str, str, str], Tuple[str, Tuple[str, ...]]]
    ] = None,
    _or_trigger_vars: Optional[
        Mapping[Tuple[str, str], Tuple[str, Tuple[str, ...]]]
    ] = None,
) -> BNGLGenerationResult:
    cache_token = _ACTIVE_MODEL_CACHE.set(None)
    try:
        return _generate_bngl_impl(
            model,
            sct,
            molecule_types,
            seed_species,
            atomize=atomize,
            actions=actions,
            t_end=t_end,
            n_steps=n_steps,
            replace_loc_params=replace_loc_params,
            _promoted_event_parameters=_promoted_event_parameters,
            _allow_event_parameter_promotion=_allow_event_parameter_promotion,
            native_dae_runtime=native_dae_runtime,
            _force_all_native_events=_force_all_native_events,
            _native_event_ids=_native_event_ids,
            _delayed_volume_snapshots=_delayed_volume_snapshots,
            _or_trigger_vars=_or_trigger_vars,
        )
    finally:
        _ACTIVE_MODEL_CACHE.reset(cache_token)


def _generate_bngl_impl(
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
    _force_all_native_events: bool = False,
    _native_event_ids: Optional[Set[str]] = None,
    _delayed_volume_snapshots: Optional[
        Mapping[Tuple[str, str, str], Tuple[str, Tuple[str, ...]]]
    ] = None,
    _or_trigger_vars: Optional[
        Mapping[Tuple[str, str], Tuple[str, Tuple[str, ...]]]
    ] = None,
) -> BNGLGenerationResult:
    if _promoted_event_parameters is None:
        global _missing_kinetic_log_count, _transport_log_count
        _missing_kinetic_log_count = 0
        _transport_log_count = 0
    caller_model = model
    model, comp_param_swaps = _disambiguate_colliding_compartment_parameters(model)
    if _promoted_event_parameters is None and getattr(
        model, "initial_assignments", None
    ):
        distrib_ia_symbols, distrib_dep_symbols = _distrib_initial_assignment_closure(
            model
        )
        if distrib_ia_symbols:
            ia_by_sym = {
                str(getattr(ia, "symbol", "") or ""): ia
                for ia in model.initial_assignments
                if str(getattr(ia, "symbol", "") or "") in distrib_ia_symbols
            }
            assign_by_sym = {
                str(getattr(rule, "variable", "") or ""): str(
                    getattr(rule, "math", "") or ""
                )
                for rule in getattr(model, "rules", ())
                if getattr(rule, "type", "") == "assignment"
                and getattr(rule, "variable", None)
                and not getattr(rule, "math_from_empty_boolean", False)
            }
            dep_cache: Dict[str, int] = {}

            def _ia_rank(sym: str, visiting: Set[str]) -> int:
                if sym in dep_cache:
                    return dep_cache[sym]
                if sym in visiting:
                    return 0
                if sym in ia_by_sym:
                    expr = str(getattr(ia_by_sym[sym], "math", "") or "")
                elif sym in assign_by_sym:
                    expr = assign_by_sym[sym]
                else:
                    return 0
                deps = [
                    other
                    for other in distrib_dep_symbols
                    if other != sym and re.search(rf"\b{re.escape(other)}\b", expr)
                ]
                sp_obj = model.species.get(sym)
                if (
                    sp_obj is not None
                    and not sp_obj.has_only_substance_units
                    and sp_obj.compartment in distrib_dep_symbols
                    and sp_obj.compartment not in deps
                ):
                    deps.append(sp_obj.compartment)
                rank = 0
                if deps:
                    next_visiting = visiting | {sym}
                    rank = 1 + max(_ia_rank(dep, next_visiting) for dep in deps)
                dep_cache[sym] = rank
                return rank

            model = copy.deepcopy(model)
            remaining_ia = []
            for idx, ia in enumerate(model.initial_assignments):
                sym = str(getattr(ia, "symbol", "") or "")
                if sym in distrib_ia_symbols:
                    param_obj = model.parameters.get(sym)
                    if param_obj is not None:
                        param_obj.constant = False
                    comp_obj = model.compartments.get(sym)
                    if comp_obj is not None:
                        comp_obj.constant = False
                    rank = _ia_rank(sym, set())
                    model.events.append(
                        SBMLEvent(
                            id=f"__distrib_ia_{idx}_{standardize_name(sym)}",
                            trigger="eq(time, 0)",
                            trigger_initial_value=False,
                            trigger_persistent=True,
                            use_values_from_trigger_time=False,
                            priority=str(1_000_000_000 - rank),
                            assignments=[(sym, str(getattr(ia, "math", "") or ""))],
                        )
                    )
                else:
                    remaining_ia.append(ia)
            model.initial_assignments = remaining_ia
            distrib_seed_names = {
                standardize_name(sym)
                for sym in distrib_ia_symbols
                if sym in model.species
            }
            if distrib_seed_names and seed_species:
                seed_species = [
                    (
                        SeedSpeciesEntry(
                            species=entry.species,
                            concentration=(
                                "0"
                                if (
                                    standardize_name(str(entry.sbml_id or ""))
                                    in distrib_seed_names
                                    or str(entry.sbml_id or "") in distrib_ia_symbols
                                )
                                else entry.concentration
                            ),
                            compartment=entry.compartment,
                            sbml_id=entry.sbml_id,
                        )
                        if isinstance(entry, SeedSpeciesEntry)
                        else entry
                    )
                    for entry in seed_species
                ]
    import_warnings_before_generation = copy.deepcopy(model.import_warnings)
    unsupported_import = next(
        (
            warning
            for warning in map(coerce_import_warning, model.import_warnings)
            if warning.category in {"constraint", "compFlattening", "arraysFlattening"}
            and warning.severity == "dropped"
        ),
        None,
    )
    if unsupported_import is not None:
        raise ValueError(unsupported_import.message)
    native_algebraic_supported = False
    algebraic_target_ids: Set[str] = set()
    if native_dae_runtime and any(rule.type == "algebraic" for rule in model.rules):
        try:
            algebraic_target_ids = set(native_algebraic_targets(model))
            native_algebraic_supported = bool(algebraic_target_ids)
        except ValueError:
            # Keep the parser's explicit loss diagnostic for systems whose
            # free-state dimension cannot be represented by the native DAE.
            pass
        if native_algebraic_supported:
            model.import_warnings = [
                warning
                for warning in model.import_warnings
                if warning.get("category") != "algebraicRule"
            ]
    promoted_event_parameters = set(_promoted_event_parameters or ())
    horizon_specified = math.isfinite(float(t_end))
    effective_t_end = float(t_end) if horizon_specified else 10.0
    _lower_bounded_event_state_delays(model, float(t_end))
    _ACTIVE_MODEL_CACHE.set(_ModelWriterCache(model))
    lowerable_species_assignment_rules = _lowerable_species_assignment_rules(model)
    algebraic_reaction_species = set(lowerable_species_assignment_rules) & {
        str(reference.species)
        for reaction in model.reactions.values()
        for reference in [*reaction.reactants, *reaction.products]
        if not is_ghost_empty_set(reference.species, model)
    }
    if algebraic_reaction_species:
        _record_import_warning(
            model,
            "Algebraic assignment-rule species used as reaction participants "
            "are emitted as functions and removed from reaction state patterns. "
            "Deterministic SBML ODE semantics are preserved; stochastic reaction "
            "event trajectories are not preserved for these species.",
            category="speciesAssignmentRule",
            severity="info",
        )
    species_assignment_variables = {
        str(rule.variable)
        for rule in model.rules
        if rule.type == "assignment"
        and rule.variable
        and str(rule.variable) in model.species
    }
    for variable in sorted(
        species_assignment_variables - set(lowerable_species_assignment_rules)
    ):
        _record_import_warning(
            model,
            f'SBML assignment rule targets species "{variable}"; BNGL cannot '
            "enforce an algebraic species state, so the rule was not applied.",
            category="speciesAssignmentRule",
            severity="dropped",
        )

    unsupported_functions = ("gcd", "lcm", "rint", "delay")
    reaction_local_symbols = set()
    species_reference_symbols = set()
    reaction_scopes: Dict[str, Set[str]] = {}
    for reaction_id, reaction in model.reactions.items():
        reaction_scope: Set[str] = set()
        kinetic_law = reaction.kinetic_law
        local_parameters = (
            kinetic_law.get("localParameters", [])
            if isinstance(kinetic_law, Mapping)
            else getattr(kinetic_law, "local_parameters", [])
        )
        for parameter in local_parameters or []:
            parameter_id = getattr(parameter, "id", None)
            if parameter_id is None and isinstance(parameter, Mapping):
                parameter_id = parameter.get("id")
            if parameter_id:
                reaction_scope.add(str(parameter_id))
        for reference in [*reaction.reactants, *reaction.products]:
            reference_id = getattr(reference, "id", None)
            if reference_id is None and isinstance(reference, Mapping):
                reference_id = reference.get("id")
            if reference_id:
                reference_id = str(reference_id)
                reaction_scope.add(reference_id)
                species_reference_symbols.add(reference_id)
        reaction_scopes[str(reaction_id)] = reaction_scope
        reaction_local_symbols.update(reaction_scope)
    globally_visible = {
        *map(str, model.parameters),
        *map(str, model.species),
        *map(str, model.compartments),
        *map(str, model.function_definitions),
        *species_reference_symbols,
        *(str(rule.variable) for rule in model.rules if rule.variable),
        *(
            str(getattr(assignment, "symbol", ""))
            for assignment in model.initial_assignments
        ),
        "time",
    }
    global_math_sources = [
        *(str(rule.math or "") for rule in model.rules),
        *(
            str(getattr(assignment, "math", "") or "")
            for assignment in model.initial_assignments
        ),
        *(
            str(expression or "")
            for event in model.events
            for expression in (
                event.trigger,
                event.delay,
                event.priority,
                *(assignment.math for assignment in event.assignments),
            )
        ),
    ]
    for symbol in sorted(
        reaction_local_symbols - globally_visible, key=lambda name: (-len(name), name)
    ):
        if any(
            re.search(rf"\b{re.escape(symbol)}\b", expression)
            for expression in global_math_sources
        ):
            _record_import_warning(
                model,
                f'Reaction-local SBML symbol "{symbol}" is referenced by a '
                "global rule or initial assignment and has no BNGL-wide scope.",
                category="scope",
                severity="dropped",
            )
    for reaction_id, reaction in model.reactions.items():
        current_scope = reaction_scopes.get(str(reaction_id), set())
        expression = get_kinetic_math(reaction.kinetic_law)
        for symbol in sorted(
            reaction_local_symbols - globally_visible - current_scope,
            key=lambda name: (-len(name), name),
        ):
            if not re.search(rf"\b{re.escape(symbol)}\b", expression):
                continue
            owner = next(
                (
                    owner_id
                    for owner_id, scope in reaction_scopes.items()
                    if owner_id != str(reaction_id) and symbol in scope
                ),
                "another reaction",
            )
            _record_import_warning(
                model,
                f'Reaction "{reaction_id}" references reaction-local SBML '
                f'symbol "{symbol}" scoped to "{owner}"; it has no BNGL-wide '
                "scope.",
                category="scope",
                severity="dropped",
            )
    math_sources = [
        *(
            get_kinetic_math(reaction.kinetic_law)
            for reaction in model.reactions.values()
        ),
        *(str(rule.math or "") for rule in model.rules),
        *(str(function.math or "") for function in model.function_definitions.values()),
        *(str(assignment.math or "") for assignment in model.initial_assignments),
        *(
            str(expression or "")
            for event in model.events
            for expression in (
                event.trigger,
                event.priority,
                *(assignment.math for assignment in event.assignments),
            )
        ),
    ]
    dynamic_delay = _model_has_dynamic_delay(model, math_sources)
    for function_name in unsupported_functions:
        if any(
            re.search(rf"\b{re.escape(function_name)}\s*\(", expression, re.IGNORECASE)
            for expression in math_sources
        ):
            _record_import_warning(
                model,
                _unrepresentable_math_function_message(
                    function_name,
                    dynamic_delay=dynamic_delay if function_name == "delay" else False,
                ),
                category="mathml",
                severity="info" if function_name == "delay" else "dropped",
            )

    _report_identifier_collisions(model)
    _report_unspellable_identifiers(model)

    if not native_algebraic_supported:
        for rule in model.rules:
            if rule.type != "algebraic":
                continue
            variable = rule.variable or ""
            message = (
                f'Algebraic rule "{variable}" is an implicit DAE constraint '
                "with no BNGL equivalent; it was not applied."
            )
            if not any(
                warning.get("category") == "algebraicRule"
                for warning in model.import_warnings
            ):
                model.import_warnings.append(
                    {
                        "category": "algebraicRule",
                        "message": message,
                        "count": 1,
                        "severity": "dropped",
                    }
                )
    # SBML rate rules may target a parameter or another model variable that
    # has no listOfSpecies entry.  BNGL can only evolve molecule populations,
    # so follow the Playground contract and materialize such targets as
    # amount-only synthetic species with a source/sink rule pair below.
    augmented_sct_entries: Dict[str, SCTEntry] = OrderedDict(sct.entries)
    augmented_sct = SpeciesCompositionTable(
        entries=augmented_sct_entries,
        dependencies=sct.dependencies,
        reverse_dependencies=sct.reverse_dependencies,
        sorted_species=list(sct.sorted_species),
        weights=list(sct.weights),
    )
    augmented_molecule_types = list(molecule_types)
    augmented_seed_species = list(seed_species)
    seed_symbol_values, initial_values = _seed_symbol_values(model, seed_species)
    # Initial assignments are evaluated once at t=0. Freeze resolved values
    # for parameters/compartments with no runtime controller whenever either
    # the model is parameter-only (with no active delay) or the initial
    # assignment reads time-varying state (so it never becomes a live rule).
    delay_referenced_symbols: Set[str] = set()
    has_any_delay = False
    for expression in (
        *math_sources,
        *(str(event.delay or "") for event in model.events),
    ):
        for first_arg, _second_arg in _delay_arguments(expression):
            has_any_delay = True
            for token in _expression_identifiers(first_arg):
                delay_referenced_symbols.add(standardize_name(token))
    if initial_values:
        if not model.species and not model.reactions and not has_any_delay:
            _freeze_initial_only_parameters(model, initial_values)
        else:
            varying_names = _time_varying_symbol_names(model)
            freeze_targets = {
                standardize_name(str(assignment.symbol))
                for assignment in model.initial_assignments
                if getattr(assignment, "symbol", None)
                and _expression_is_time_varying(
                    str(getattr(assignment, "math", "") or ""), varying_names
                )
                and not (
                    re.search(
                        r"\btime\b",
                        str(getattr(assignment, "math", "") or ""),
                        re.IGNORECASE,
                    )
                    and standardize_name(str(assignment.symbol))
                    in delay_referenced_symbols
                )
            }
            if freeze_targets:
                _freeze_initial_only_parameters(
                    model, initial_values, only_symbols=freeze_targets
                )
    # Fail closed if an unfolded non-species initialAssignment depends on a
    # time-varying symbol and could not be frozen at t=0: converting it into a
    # live assignmentRule would silently corrupt t > 0 trajectories.
    if model.initial_assignments:
        varying_names = _time_varying_symbol_names(model)
        controlled_targets = {
            standardize_name(str(rule.variable))
            for rule in model.rules
            if getattr(rule, "variable", None)
        }
        controlled_targets.update(
            standardize_name(str(assignment.variable))
            for event in model.events
            for assignment in event.assignments
            if getattr(assignment, "variable", None)
        )
        species_norm_names = {
            standardize_name(str(species_id)) for species_id in model.species
        }
        for assignment in model.initial_assignments:
            symbol = str(getattr(assignment, "symbol", "") or "")
            if not symbol:
                continue
            std_symbol = standardize_name(symbol)
            math_expr = str(getattr(assignment, "math", "") or "")
            if (
                std_symbol in species_norm_names
                or std_symbol in controlled_targets
                or not _expression_is_time_varying(math_expr, varying_names)
            ):
                continue
            if (
                re.search(r"\btime\b", math_expr, re.IGNORECASE)
                and std_symbol in delay_referenced_symbols
            ):
                continue
            _record_import_warning(
                model,
                f'Initial assignment for "{symbol}" depends on time-varying '
                "state and could not be resolved to a fixed time-zero value; "
                "it cannot be lowered as a live assignment rule.",
                category="initialAssignment",
                severity="dropped",
            )
    assignment_variables = {
        standardize_name(rule.variable)
        for rule in _assignment_rules_for_writer(model)
        if rule.variable and str(rule.variable) not in species_assignment_variables
    }
    assignment_variables.update(
        standardize_name(variable) for variable in promoted_event_parameters
    )
    # A compartment's ``size`` attribute is ignored when an initial assignment
    # or an assignment rule defines the size (SBML Level 3 Version 2 Core,
    # Sec. 4.8.5).  The resolved size has to be the one the generated model
    # emits, both as the compartment's own size and as the volume parameter
    # the seed amounts and the rate laws use.  Two compartments whose ids
    # normalize to the same BNGL name share that name, so their sizes cannot
    # be told apart and are left as they are.
    compartment_name_counts: Dict[str, int] = {}
    for compartment_id in model.compartments:
        name = standardize_name(str(compartment_id))
        compartment_name_counts[name] = compartment_name_counts.get(name, 0) + 1
    for compartment_id, compartment in model.compartments.items():
        name = standardize_name(str(compartment_id))
        if compartment_name_counts.get(name, 0) != 1:
            continue
        resolved = seed_symbol_values.get(f"__compartment_{name}__")
        if resolved is not None and math.isfinite(resolved):
            compartment.size = resolved
    synthetic_rate_rule_variables: Set[str] = set()
    default_compartment = next(iter(model.compartments), "")
    existing_seed_ids = {seed.sbml_id for seed in augmented_seed_species}
    existing_molecule_names = {
        standardize_name(molecule.name) for molecule in augmented_molecule_types
    }
    # Species-reference ids that carry a stoichiometry symbol (SBML Level 3
    # Version 2 Core Sec. 4.11.3).  A rate-ruled one needs a defined time-zero
    # value for the state variable that carries it.
    stoichiometry_symbol_ids = set(_species_reference_stoichiometry_symbols(model))
    for rule in model.rules:
        if not rule.variable or rule.type != "rate":
            continue
        variable = rule.variable
        target = standardize_name(variable)
        if (
            variable in model.species
            or target in model.species
            or variable in existing_seed_ids
            or target in existing_seed_ids
        ):
            continue

        synthetic_rate_rule_variables.add(variable)
        molecule_name = f"{SYNTH_RATE_RULE_SPECIES_PREFIX}{target}"
        if standardize_name(molecule_name) not in existing_molecule_names:
            augmented_molecule_types.append(Molecule(molecule_name))
            existing_molecule_names.add(standardize_name(molecule_name))

        structure = Species()
        structure.add_molecule(Molecule(molecule_name))
        state_compartment = (
            "" if variable in promoted_event_parameters else default_compartment
        )
        if state_compartment:
            structure.add_compartment(state_compartment)
        structure.renumber_bonds()
        parameter = model.parameters.get(variable) or model.parameters.get(target)
        compartment_obj = model.compartments.get(variable) or model.compartments.get(
            target
        )
        initial_value = seed_symbol_values.get(variable)
        if initial_value is None:
            initial_value = seed_symbol_values.get(target)
        if initial_value is None and compartment_obj is not None:
            initial_value = seed_symbol_values.get(f"__compartment_{target}__")
        resolved = initial_value is not None
        if initial_value is None:
            if compartment_obj is not None:
                initial_value = compartment_obj.size
                resolved = initial_value is not None
            else:
                initial_value = getattr(parameter, "value", 0) if parameter else 0
        if not resolved and variable in stoichiometry_symbol_ids:
            # SBML Level 3 Version 2 Core Sec. 4.11.3: the time-zero value of
            # a species-reference stoichiometry symbol comes from the
            # reference's ``stoichiometry`` attribute or from an initial
            # assignment that defines the same symbol.  With neither, the
            # symbol has no defined value at t=0 and seeding it with a
            # default would silently change the model.  The reason names the
            # construct that was supposed to supply the value, because the
            # source model may well supply one whose value does not resolve.
            _record_import_warning(
                model,
                f'The stoichiometry symbol "{variable}" has no defined value at '
                "t=0: "
                + _species_reference_stoichiometry_undefined_reason(model, variable),
                category="stoichiometry",
                severity="dropped",
            )
        try:
            initial = float(initial_value)
            if not math.isfinite(initial):
                initial = 0.0
        except (TypeError, ValueError):
            initial = 0.0
        augmented_seed_species.append(
            SeedSpeciesEntry(
                species=structure.copy(),
                concentration=_number(initial),
                compartment=state_compartment,
                sbml_id=variable,
            )
        )
        existing_seed_ids.add(variable)
        augmented_sct_entries.setdefault(
            variable,
            SCTEntry(
                structure=structure,
                components=[],
                sbml_id=variable,
                is_elemental=True,
                modifications={},
                weight=0,
                bonds=[],
            ),
        )

    synthetic_algebraic_variables: Set[str] = set()
    if native_dae_runtime:
        try:
            synthetic_algebraic_variables = {
                variable
                for variable in native_algebraic_targets(model)
                if variable not in model.species
            }
        except ValueError:
            # The importer reports the retained algebraicRule loss diagnostic;
            # do not invent state coordinates for a non-square system.
            pass
    # Algebraic parameter coordinates use the same native state-species
    # representation as parameters governed by rate rules. They do not receive source/sink
    # rules: IDA determines them from the coupled algebraic residuals.
    for variable in synthetic_algebraic_variables:
        target = standardize_name(variable)
        molecule_name = f"{SYNTH_RATE_RULE_SPECIES_PREFIX}{target}"
        if standardize_name(molecule_name) not in existing_molecule_names:
            augmented_molecule_types.append(Molecule(molecule_name))
            existing_molecule_names.add(standardize_name(molecule_name))
        structure = Species()
        structure.add_molecule(Molecule(molecule_name))
        structure.renumber_bonds()
        initial_value = seed_symbol_values.get(variable)
        if initial_value is None:
            raise ValueError(
                f'Algebraic state parameter "{variable}" has no defined '
                "time-zero value"
            )
        initial = float(initial_value)
        if not math.isfinite(initial):
            raise ValueError(
                f'Algebraic state parameter "{variable}" has a non-finite '
                "time-zero value"
            )
        augmented_seed_species.append(
            SeedSpeciesEntry(
                species=structure.copy(),
                concentration=_number(initial),
                compartment="",
                sbml_id=variable,
            )
        )
        existing_seed_ids.add(variable)
        augmented_sct_entries.setdefault(
            variable,
            SCTEntry(
                structure=structure,
                components=[],
                sbml_id=variable,
                is_elemental=True,
                modifications={},
                weight=0,
                bonds=[],
            ),
        )
    synthetic_state_variables = (
        synthetic_rate_rule_variables | synthetic_algebraic_variables
    )
    assignment_variables.update(
        standardize_name(variable) for variable in synthetic_state_variables
    )

    if synthetic_rate_rule_variables:
        logger.info(
            "BNW012",
            f"Synthesized {len(synthetic_rate_rule_variables)} rate-rule state species",
        )

    # A compartment whose size is driven by a rate rule keeps that size in a
    # BNGL state species.  An event assignment to the compartment has to
    # update that state, because the compartment's declared size is only the
    # size at time zero.
    rate_ruled_compartment_ids = {
        str(rule.variable)
        for rule in model.rules
        if (
            rule.variable
            and rule.type == "rate"
            and rule.variable in model.compartments
            and rule.variable in synthetic_rate_rule_variables
        )
    }

    sections = [
        "# BNGL model generated by the Playground-derived Python atomizer",
        f"# Model: {_sanitize_bngl_comment(model.name)}",
        f"# Species: {len(model.species)}, Reactions: {len(model.reactions)}",
        "",
        "begin model",
        _section(
            "parameters",
            write_parameters(
                model,
                assignment_variables,
                include_local_parameters=not replace_loc_params,
            ),
        ),
    ]
    if model.compartments:
        sections.append(_section("compartments", write_compartments(model)))
    sections.append(
        _section("molecule types", write_molecule_types(augmented_molecule_types))
    )
    seed_lines, species_to_pattern, _pattern_to_id = write_seed_species(
        augmented_seed_species,
        augmented_sct,
        model,
        algebraic_targets=algebraic_target_ids,
    )
    if seed_lines:
        sections.append(_section("seed species", seed_lines))
    observable_lines, observable_map = write_observables(model, sct, species_to_pattern)
    reserved_model_names = _reserved_model_names(model)
    emitted_species_observables = {
        parts[1]
        for line in observable_lines
        if len(parts := line.split()) >= 2 and parts[0] in {"Species", "Molecules"}
    }
    observable_rule_variables = {
        rule.variable
        for rule in model.rules
        if rule.type == "assignment"
        and rule.variable
        and any(
            line.startswith(f"Molecules {standardize_name(rule.variable)} ")
            for line in observable_lines
        )
    }
    for variable in sorted(synthetic_state_variables):
        pattern = species_to_pattern.get(variable)
        if pattern:
            visible_name = standardize_name(variable)
            amt_obs = _synthetic_amount_observable_name(variable, reserved_model_names)
            observable_lines.append(f"Species {amt_obs} {pattern}")
            if variable in promoted_event_parameters or (
                amt_obs != f"{visible_name}_amt"
                and visible_name not in emitted_species_observables
                and variable not in model.species
                and variable not in model.compartments
            ):
                # The source declares this symbol as a parameter, so official
                # result files name it directly. Promotion turns it into a
                # state; expose the original name alongside the amount alias
                # so the generated model keeps the source's result symbols.
                observable_lines.append(f"Species {visible_name} {pattern}")
                emitted_species_observables.add(visible_name)
    if observable_lines:
        sections.append(_section("observables", observable_lines))
    function_lines = write_functions(
        model,
        synthetic_state_variables,
        observable_rule_variables,
        replace_loc_params=replace_loc_params,
        algebraic_residuals=native_dae_runtime,
    )
    time_rate_functions: List[str] = []
    reaction_rules = (
        write_reaction_rules_atomized if atomize else write_reaction_rules_flat_v2
    )
    reaction_rule_section = reaction_rules(
        model,
        augmented_sct,
        observable_converted_rules=observable_rule_variables,
        time_rate_functions=time_rate_functions,
        replace_loc_params=replace_loc_params,
        species_compartment_prefix=True,
        synthetic_rate_rule_variables=synthetic_state_variables,
        algebraic_targets=algebraic_target_ids,
    )
    sections.append(reaction_rule_section)
    # The generated kinetic laws are SBML extent fluxes.  Retain that source
    # law per rule so BNG3's finite-network TotalRate handling does not apply
    # reactant-count factors a second time. This encoding is BNG3-specific:
    # BNG2 ignores the marker and retains its own finite-network TotalRate law.
    absolute_flux_rules = []
    for line in reaction_rule_section.splitlines():
        match = re.match(r"\s*([A-Za-z_][A-Za-z0-9_]*):.*\sTotalRate\s*$", line)
        if match:
            absolute_flux_rules.append(match.group(1))
    if absolute_flux_rules:
        sections.insert(
            5,
            'setOption("BNG3AbsoluteFluxRules","'
            + ",".join(absolute_flux_rules)
            + '")',
        )
    function_lines.extend(time_rate_functions)
    if function_lines:
        sections.insert(-1, _section("functions", function_lines))
    sections.append("end model")
    model_text = "\n\n".join(section for section in sections if section != "") + "\n"

    # Check the emitted, fully lowered expressions rather than only the raw
    # SBML formulas.  Assignment-rule/function expansion can turn a symbolic
    # denominator such as ``t_ave`` into the literal zero emitted in BNGL.
    # Such a source model has undefined numerical semantics and must remain
    # explicitly unsupported instead of being reported as a solver failure.
    if _contains_static_zero_divisor(model_text):
        _record_import_warning(
            model,
            "SBML contains a literal division by zero; the affected expression "
            "has undefined numerical semantics and cannot be represented by a "
            "finite BNGL model.",
            category="mathml",
            severity="dropped",
        )

    event_result = None
    native_event_block = None
    if model.events:
        mutable_event_ids = {rule.variable for rule in model.rules if rule.variable}
        mutable_event_ids.update(
            getattr(
                assignment,
                "variable",
                assignment[0] if isinstance(assignment, (tuple, list)) else "",
            )
            for event in model.events
            for assignment in event.assignments
            if getattr(
                assignment,
                "variable",
                assignment[0] if isinstance(assignment, (tuple, list)) else "",
            )
        )

        changing_species_ids = {
            str(rule.variable)
            for rule in model.rules
            if rule.variable and rule.type in {"assignment", "rate"}
        }
        changing_species_ids.update(
            str(assignment.symbol)
            for assignment in model.initial_assignments
            if assignment.symbol
        )
        changing_species_ids.update(
            str(assignment.variable)
            for event in model.events
            for assignment in event.assignments
            if getattr(assignment, "variable", None)
        )
        changing_species_ids.update(
            str(reference.species)
            for reaction in model.reactions.values()
            for reference in [*reaction.reactants, *reaction.products]
            if reference.species and reference.stoichiometry != 0
        )
        changing_compartments = {
            standardize_name(str(rule.variable))
            for rule in model.rules
            if rule.variable and rule.type in {"assignment", "rate"}
        }
        changing_compartments.update(
            standardize_name(str(assignment.symbol))
            for assignment in model.initial_assignments
            if assignment.symbol
        )
        changing_compartments.update(
            standardize_name(str(assignment.variable))
            for event in model.events
            for assignment in event.assignments
            if getattr(assignment, "variable", None)
        )

        constant_check_stack: set[str] = set()

        def is_compile_time_constant(identifier: str) -> bool:
            if identifier in {"__Avogadro__", "exponentiale", "pi"}:
                return True
            parameter_id = next(
                (
                    candidate
                    for candidate in model.parameters
                    if standardize_name(candidate) == standardize_name(identifier)
                ),
                identifier,
            )
            parameter = model.parameters.get(parameter_id)
            if parameter is not None:
                rules = [
                    rule
                    for rule in model.rules
                    if rule.variable
                    and standardize_name(rule.variable) == standardize_name(identifier)
                ]
                if rules:
                    if (
                        len(rules) != 1
                        or rules[0].type != "assignment"
                        or resolve_event_parameter(identifier) is None
                    ):
                        return False
                    # An assignment rule is only a compile-time constant when
                    # everything it reads is one.  A rule that copies a
                    # rate-ruled or event-driven symbol changes over the run,
                    # so folding its value would silently freeze the symbol.
                    if identifier in constant_check_stack:
                        return False
                    constant_check_stack.add(identifier)
                    try:
                        expression = extend_function(
                            rules[0].math, {}, model.function_definitions
                        )
                        return (
                            fold_numeric(expression, resolve_constant_symbol)
                            is not None
                        )
                    finally:
                        constant_check_stack.discard(identifier)
                # SBML permits a parameter with constant="false" to be
                # changed, but it remains fixed throughout this model unless
                # a rule or event actually changes it. An initial assignment
                # supplies a static initial value and remains foldable when
                # the parameter has no later controller.
                return identifier not in mutable_event_ids
            compartment = model.compartments.get(identifier)
            return bool(compartment is not None and identifier not in mutable_event_ids)

        def resolve_static_compartment_volume(identifier: str) -> Optional[float]:
            """Fold a constant compartment size, never a changing one.

            Native event values are emitted as BNGL expressions.  A compartment
            symbol left in that expression is not a scalar and the native
            runtime rejects it as an unresolved denominator.  Inlining the
            size of a compartment that is fixed for the whole run keeps that
            expression static, exactly as the concentration-to-amount factor
            already is.  A size governed by a rule or an event returns None so
            the dynamic dependency is never frozen into a literal.
            """

            compartment = model.compartments.get(identifier)
            if compartment is None or not compartment.constant:
                return None
            if (
                identifier in changing_compartments
                or identifier in rate_ruled_compartment_ids
            ):
                return None
            size = _numeric_value(compartment.size)
            if size is None or not math.isfinite(size) or float(size) <= 0.0:
                return None
            return float(size)

        def resolve_constant_symbol(identifier: str) -> Optional[float]:
            """Resolve a symbol, refusing a value that changes during the run.

            ``is_compile_time_constant`` classifies parameters and
            compartments; every other symbol keeps the historical resolution
            so that the check only withdraws values that are known to vary.
            """

            value = resolve_event_parameter(identifier)
            if value is None:
                return None
            if (
                identifier in model.parameters or identifier in model.compartments
            ) and not is_compile_time_constant(identifier):
                return None
            return value

        initial_assignment_values = {
            str(assignment.symbol): str(assignment.math or "")
            for assignment in model.initial_assignments
            if assignment.symbol
        }
        duplicate_initial_assignments = {
            str(assignment.symbol)
            for assignment in model.initial_assignments
            if assignment.symbol
            and sum(
                str(other.symbol) == str(assignment.symbol)
                for other in model.initial_assignments
            )
            > 1
        }
        initial_assignment_cache: dict[str, Optional[float]] = {}
        initial_assignment_stack: set[str] = set()
        assignment_rule_cache: dict[str, Optional[float]] = {}
        assignment_rule_stack: set[str] = set()

        def resolve_native_state(identifier: str) -> Optional[NativeStateTarget]:
            """Map an SBML state symbol to its BNGL observable and units.

            The native ``bng3_events`` runtime observes a species amount, so
            an SBML value has to be converted into that amount before the
            trigger or the assignment can be expressed in BNGL.  A species
            that reports concentrations contributes its compartment size as
            the conversion factor (or dynamic compartment observable when the
            compartment is tracked as a state species); a rateRule parameter
            or compartment keeps its own value.
            """
            species = model.species.get(identifier)
            if species is not None:
                if species.constant:
                    return None
                if species.boundary_condition:
                    is_rate_ruled_species = any(
                        rule.type == "rate"
                        and rule.variable
                        and standardize_name(str(rule.variable))
                        == standardize_name(identifier)
                        for rule in model.rules
                    )
                    if not is_rate_ruled_species:
                        return None
                base = observable_map.get(identifier)
                if base is None:
                    return None
                compartment_id = str(species.compartment or "")
                factor = 1.0
                volume_observable: Optional[str] = None
                if not species.has_only_substance_units:
                    compartment = model.compartments.get(compartment_id)
                    if compartment is None:
                        return None
                    if compartment.spatial_dimensions == 0:
                        factor = 1.0
                    elif compartment_id in rate_ruled_compartment_ids:
                        volume_observable = _synthetic_amount_observable_name(
                            compartment_id, reserved_model_names
                        )
                    elif (
                        len(
                            comp_assign_rules := [
                                rule
                                for rule in model.rules
                                if rule.type == "assignment"
                                and rule.variable
                                and standardize_name(str(rule.variable))
                                == standardize_name(compartment_id)
                            ]
                        )
                        == 1
                        and not any(
                            standardize_name(str(assignment.variable))
                            == standardize_name(compartment_id)
                            for event in model.events
                            for assignment in event.assignments
                            if getattr(assignment, "variable", None)
                        )
                        and not (
                            {
                                standardize_name(tok)
                                for tok in _expression_identifiers(
                                    extend_function(
                                        comp_assign_rules[0].math or "",
                                        {},
                                        model.function_definitions,
                                    )
                                )
                            }
                            & event_targets
                        )
                    ):
                        volume_observable = f"{standardize_name(compartment_id)}()"
                    elif compartment.constant:
                        size = _numeric_value(compartment.size)
                        if size is None or not math.isfinite(size) or size <= 0:
                            return None
                        factor = float(size)
                    else:
                        return None
                amt_candidate = f"{base}_amt"
                species_observable = (
                    amt_candidate
                    if amt_candidate not in reserved_model_names
                    and amt_candidate in emitted_species_observables
                    else base
                )
                return NativeStateTarget(
                    observable=species_observable,
                    amount_factor=factor,
                    compartment=compartment_id,
                    volume_observable=volume_observable,
                )
            if identifier not in synthetic_state_variables:
                synthetic_aliases = [
                    variable
                    for variable in synthetic_state_variables
                    if standardize_name(variable) == standardize_name(identifier)
                ]
                if len(synthetic_aliases) == 1:
                    return resolve_native_state(synthetic_aliases[0])
            if identifier in synthetic_state_variables:
                # A rateRule parameter or compartment becomes a state species
                # whose seed is its SBML value.
                parameter_state = (
                    identifier in synthetic_rate_rule_variables
                    and identifier not in rate_ruled_compartment_ids
                    and identifier in model.parameters
                )
                compartment_state = identifier in rate_ruled_compartment_ids
                if (
                    default_compartment
                    and identifier not in promoted_event_parameters
                    and not parameter_state
                    and not compartment_state
                ):
                    compartment = model.compartments.get(default_compartment)
                    if compartment is None or not compartment.constant:
                        return None
                    size = _numeric_value(compartment.size)
                    if (
                        size is None
                        or not math.isfinite(size)
                        or abs(float(size) - 1.0) > 1e-12
                    ):
                        return None
                return NativeStateTarget(
                    observable=_synthetic_amount_observable_name(
                        identifier, reserved_model_names
                    ),
                    amount_factor=1.0,
                    compartment="",
                )
            assignment_rules = [
                rule
                for rule in model.rules
                if rule.type == "assignment"
                and rule.variable
                and standardize_name(str(rule.variable)) == standardize_name(identifier)
            ]
            if (
                len(assignment_rules) == 1
                and identifier not in assignment_rule_stack
                and not any(
                    standardize_name(str(assignment.variable))
                    == standardize_name(identifier)
                    for event in model.events
                    for assignment in event.assignments
                )
            ):
                assignment_rule_stack.add(identifier)
                expression = extend_function(
                    str(assignment_rules[0].math or ""),
                    {},
                    model.function_definitions,
                ).strip()
                if re.fullmatch(r"[A-Za-z_][A-Za-z0-9_]*", expression):
                    target = resolve_native_state(expression)
                    if target is not None:
                        assignment_rule_stack.remove(identifier)
                        return target
                assignment_rule_stack.remove(identifier)
            return None

        def resolve_event_parameter(identifier: str) -> Optional[float]:
            # In BNGL, __Avogadro__ is normalized to 1 for molecule-count
            # conversions. SBML event times are still in source units, so fold
            # the SBML built-in's exact numeric value here.
            if identifier == "__Avogadro__":
                return _SBML_AVOGADRO
            if identifier == "exponentiale":
                return math.e
            if identifier == "pi":
                return math.pi
            if identifier in duplicate_initial_assignments:
                return None
            if identifier in initial_assignment_values:
                if identifier in initial_assignment_cache:
                    return initial_assignment_cache[identifier]
                if identifier in initial_assignment_stack:
                    return None
                initial_assignment_stack.add(identifier)
                expression = extend_function(
                    initial_assignment_values[identifier],
                    {},
                    model.function_definitions,
                )
                value = fold_numeric(expression, resolve_event_parameter)
                initial_assignment_stack.remove(identifier)
                initial_assignment_cache[identifier] = value
                return value
            assignment_rules = [
                rule
                for rule in model.rules
                if rule.variable == identifier and rule.type == "assignment"
            ]
            if assignment_rules:
                if len(assignment_rules) != 1 or any(
                    assignment.variable == identifier
                    for event in model.events
                    for assignment in event.assignments
                ):
                    return None
                if identifier in assignment_rule_cache:
                    return assignment_rule_cache[identifier]
                if identifier in assignment_rule_stack:
                    return None
                assignment_rule_stack.add(identifier)
                expression = extend_function(
                    assignment_rules[0].math, {}, model.function_definitions
                )
                value = fold_numeric(expression, resolve_event_parameter)
                assignment_rule_stack.remove(identifier)
                assignment_rule_cache[identifier] = value
                return value
            parameter = model.parameters.get(identifier)
            if parameter is not None:
                return parameter.value
            reference_values = [
                reference
                for reaction in model.reactions.values()
                for reference in [*reaction.reactants, *reaction.products]
                if reference.id == identifier and not reference.stoichiometry_math
            ]
            if len(reference_values) == 1:
                value = _numeric_value(reference_values[0].stoichiometry)
                if value is not None and math.isfinite(value):
                    return value
            compartment = model.compartments.get(identifier)
            return compartment.size if compartment is not None else None

        def resolve_native_parameter(identifier: str) -> Optional[str]:
            parameter = model.parameters.get(identifier)
            if parameter is None or parameter.constant:
                return None
            if identifier in event_species_reference_targets:
                return None
            if any(
                rule.variable
                and standardize_name(str(rule.variable)) == standardize_name(identifier)
                for rule in model.rules
            ):
                return None
            return standardize_name(identifier)

        def resolve_constant(identifier: str) -> Optional[float]:
            species = next(
                (
                    value
                    for species_id, value in model.species.items()
                    if standardize_name(species_id) == standardize_name(identifier)
                ),
                None,
            )
            if species is None or any(
                standardize_name(species_id) == standardize_name(identifier)
                for species_id in changing_species_ids
            ):
                return None
            compartment = model.compartments.get(species.compartment or "")
            if species.compartment and (
                compartment is None
                or standardize_name(species.compartment) in changing_compartments
            ):
                return None
            volume = float(compartment.size) if compartment is not None else 1.0
            amount = float(species.initial_amount)
            concentration = float(species.initial_concentration)
            if species.has_only_substance_units:
                if species.initial_amount_set:
                    return amount
                return concentration * volume
            if species.initial_concentration_set:
                return concentration
            return amount / volume if volume != 0 else None

        initial_event_rule_stack: set[str] = set()
        initial_event_assignment_stack: set[str] = set()

        def resolve_initial_event_value(identifier: str) -> Optional[float]:
            if identifier == "__Avogadro__":
                return _SBML_AVOGADRO
            species_references = [
                reference
                for reaction in model.reactions.values()
                for reference in [*reaction.reactants, *reaction.products]
                if reference.id
                and standardize_name(reference.id) == standardize_name(identifier)
            ]
            if species_references:
                if (
                    len(species_references) != 1
                    or any(
                        rule.variable
                        and standardize_name(rule.variable)
                        == standardize_name(identifier)
                        for rule in model.rules
                    )
                    or species_references[0].stoichiometry_math
                ):
                    return None
                if any(
                    assignment.symbol
                    and standardize_name(assignment.symbol)
                    == standardize_name(identifier)
                    for assignment in model.initial_assignments
                ):
                    return resolve_event_parameter(identifier)
                value = _numeric_value(species_references[0].stoichiometry)
                return value if value is not None and math.isfinite(value) else None
            parameter = model.parameters.get(identifier)
            if parameter is not None:
                if any(
                    standardize_name(assignment.symbol) == standardize_name(identifier)
                    for assignment in model.initial_assignments
                ):
                    return resolve_event_parameter(identifier)
                rules = [
                    rule
                    for rule in model.rules
                    if rule.variable
                    and standardize_name(rule.variable) == standardize_name(identifier)
                ]
                if len(rules) > 1:
                    return None
                if rules and rules[0].type == "assignment":
                    key = standardize_name(identifier)
                    if key in initial_event_rule_stack:
                        return None
                    initial_event_rule_stack.add(key)
                    expression = extend_function(
                        rules[0].math, {}, model.function_definitions
                    )
                    value = fold_numeric(expression, resolve_initial_event_value)
                    initial_event_rule_stack.remove(key)
                    return value
                return parameter.value
            compartment = model.compartments.get(identifier)
            if compartment is not None:
                if any(
                    standardize_name(assignment.symbol) == standardize_name(identifier)
                    for assignment in model.initial_assignments
                ):
                    return resolve_event_parameter(identifier)
                rules = [
                    rule
                    for rule in model.rules
                    if rule.variable
                    and standardize_name(rule.variable) == standardize_name(identifier)
                ]
                if len(rules) > 1:
                    return None
                if rules and rules[0].type == "assignment":
                    key = standardize_name(identifier)
                    if key in initial_event_rule_stack:
                        return None
                    initial_event_rule_stack.add(key)
                    expression = extend_function(
                        rules[0].math, {}, model.function_definitions
                    )
                    value = fold_numeric(expression, resolve_initial_event_value)
                    initial_event_rule_stack.remove(key)
                    return value
                return compartment.size
            species_id = next(
                (
                    species_id
                    for species_id in model.species
                    if standardize_name(species_id) == standardize_name(identifier)
                ),
                None,
            )
            species_rules = [
                rule
                for rule in model.rules
                if rule.variable
                and standardize_name(rule.variable)
                == standardize_name(species_id or "")
            ]
            if (
                species_id is None
                or len(species_rules) > 1
                or any(rule.type != "rate" for rule in species_rules)
            ):
                return None
            if species_id in initial_assignment_values:
                if (
                    species_id in duplicate_initial_assignments
                    or species_id in initial_event_assignment_stack
                ):
                    return None
                initial_event_assignment_stack.add(species_id)
                expression = extend_function(
                    initial_assignment_values[species_id],
                    {},
                    model.function_definitions,
                )
                value = fold_numeric(expression, resolve_initial_event_value)
                initial_event_assignment_stack.remove(species_id)
                return value if value is not None and math.isfinite(value) else None
            species = model.species[species_id]
            compartment = model.compartments.get(species.compartment or "")
            volume = (
                resolve_initial_event_value(species.compartment)
                if compartment is not None
                else 1.0
            )
            if volume is None or not math.isfinite(volume):
                return None
            amount = float(species.initial_amount)
            concentration = float(species.initial_concentration)
            if species.has_only_substance_units:
                return amount if species.initial_amount_set else concentration * volume
            if species.initial_concentration_set:
                return concentration
            return amount / volume if volume != 0 else None

        def resolve_affine_event_rate(
            identifier: str,
            event_context: Optional[SBMLEvent] = None,
            *,
            ignore_simultaneous: bool = False,
        ) -> Optional[Tuple[float, float]]:
            def controls_before_event(candidate: SBMLEvent) -> bool:
                if candidate is event_context:
                    return False
                if (
                    ignore_simultaneous
                    and event_context is not None
                    and str(candidate.trigger or "").strip()
                    == str(event_context.trigger or "").strip()
                    and str(candidate.delay or "").strip()
                    == str(event_context.delay or "").strip()
                ):
                    return False
                return True

            def has_prior_event_controlled_dependency(
                symbol: str, stack: Optional[set[str]] = None
            ) -> bool:
                normalized = standardize_name(symbol)
                if any(
                    standardize_name(assignment.variable) == normalized
                    for candidate in model.events
                    if controls_before_event(candidate)
                    for assignment in candidate.assignments
                ):
                    return True
                path = set() if stack is None else stack
                if normalized in path:
                    return True
                rules = [
                    rule
                    for rule in model.rules
                    if rule.variable and standardize_name(rule.variable) == normalized
                ]
                if not rules:
                    return False
                if len(rules) != 1 or rules[0].type != "assignment":
                    return True
                expression = extend_function(
                    rules[0].math, {}, model.function_definitions
                )
                try:
                    parsed = ast.parse(expression, mode="eval")
                except (TypeError, ValueError, SyntaxError):
                    return True
                path.add(normalized)
                dependent_symbols = {
                    node.id for node in ast.walk(parsed) if isinstance(node, ast.Name)
                }
                controlled = any(
                    has_prior_event_controlled_dependency(dependent, path)
                    for dependent in dependent_symbols
                )
                path.remove(normalized)
                return controlled

            parameter_id = next(
                (
                    candidate
                    for candidate in model.parameters
                    if standardize_name(candidate) == standardize_name(identifier)
                ),
                identifier,
            )
            parameter = model.parameters.get(parameter_id)
            if parameter is not None:
                identifier = str(parameter_id)
            if parameter is None:
                compartment_id = next(
                    (
                        compartment_id
                        for compartment_id in model.compartments
                        if standardize_name(compartment_id)
                        == standardize_name(identifier)
                    ),
                    None,
                )
                if compartment_id is not None:
                    if any(
                        assignment.symbol == compartment_id
                        for assignment in model.initial_assignments
                    ) or any(
                        assignment.variable == compartment_id
                        for event in model.events
                        if controls_before_event(event)
                        for assignment in event.assignments
                    ):
                        return None
                    rate_rules = [
                        rule
                        for rule in model.rules
                        if standardize_name(rule.variable)
                        == standardize_name(compartment_id)
                    ]
                    if len(rate_rules) != 1 or rate_rules[0].type != "rate":
                        return None
                    derivative = extend_function(
                        rate_rules[0].math, {}, model.function_definitions
                    )

                    def resolve_immutable(symbol: str) -> Optional[float]:
                        if not is_compile_time_constant(symbol):
                            return None
                        return resolve_event_parameter(symbol)

                    initial = float(model.compartments[compartment_id].size)
                    slope = fold_numeric(derivative, resolve_immutable)
                    if (
                        slope is None
                        or not math.isfinite(initial)
                        or not math.isfinite(slope)
                    ):
                        return None
                    return initial, slope
                references = [
                    reference
                    for reaction in model.reactions.values()
                    for reference in [*reaction.reactants, *reaction.products]
                    if reference.id
                    and standardize_name(reference.id) == standardize_name(identifier)
                    and reference.variable_stoichiometry
                ]
                if len(references) == 1:
                    reference = references[0]
                    if any(
                        assignment.symbol == identifier
                        for assignment in model.initial_assignments
                    ) or any(
                        assignment.variable == identifier
                        for event in model.events
                        if controls_before_event(event)
                        for assignment in event.assignments
                    ):
                        return None
                    rules = [
                        rule
                        for rule in model.rules
                        if standardize_name(rule.variable)
                        == standardize_name(identifier)
                    ]
                    if len(rules) != 1 or rules[0].type != "rate":
                        return None
                    derivative = extend_function(
                        rules[0].math, {}, model.function_definitions
                    )

                    def resolve_immutable(symbol: str) -> Optional[float]:
                        if not is_compile_time_constant(symbol):
                            return None
                        return resolve_event_parameter(symbol)

                    slope = fold_numeric(derivative, resolve_immutable)
                    initial = float(reference.stoichiometry)
                    if (
                        slope is None
                        or not math.isfinite(initial)
                        or not math.isfinite(slope)
                    ):
                        return None
                    return initial, slope
                species_id = next(
                    (
                        species_id
                        for species_id in model.species
                        if standardize_name(species_id) == standardize_name(identifier)
                    ),
                    None,
                )
                species = model.species.get(species_id) if species_id else None
                if species is None:
                    return None
                source_trajectory = getattr(
                    model, "event_affine_source_trajectory", {}
                ).get(species_id)
                if source_trajectory is not None and ignore_simultaneous:
                    return tuple(float(value) for value in source_trajectory)
                rate_rules = [
                    rule
                    for rule in model.rules
                    if rule.variable == species_id and rule.type == "rate"
                ]
                if len(rate_rules) == 1:
                    if any(
                        assignment.symbol == species_id
                        for assignment in model.initial_assignments
                    ) or any(
                        assignment.variable == species_id
                        for event in model.events
                        if controls_before_event(event)
                        for assignment in event.assignments
                    ):
                        return None
                    compartment = model.compartments.get(species.compartment or "")
                    volume = float(compartment.size) if compartment is not None else 1.0
                    if species.has_only_substance_units:
                        initial = (
                            float(species.initial_amount)
                            if species.initial_amount_set
                            else float(species.initial_concentration) * volume
                        )
                    else:
                        initial = (
                            float(species.initial_concentration)
                            if species.initial_concentration_set
                            else (
                                float(species.initial_amount) / volume
                                if volume != 0
                                else None
                            )
                        )
                    derivative = extend_function(
                        rate_rules[0].math, {}, model.function_definitions
                    )

                    def resolve_immutable(symbol: str) -> Optional[float]:
                        if not is_compile_time_constant(symbol):
                            return None
                        return resolve_event_parameter(symbol)

                    slope = fold_numeric(derivative, resolve_immutable)
                    if initial is None or slope is None:
                        return None
                    return (initial, slope) if math.isfinite(slope) else None
                if species.constant or species.boundary_condition:
                    if any(
                        assignment.variable == species_id
                        for event in model.events
                        if controls_before_event(event)
                        for assignment in event.assignments
                    ):
                        return None
                    compartment = model.compartments.get(species.compartment or "")
                    if species.compartment and (
                        compartment is None
                        or not compartment.constant
                        or any(
                            rule.variable == species.compartment for rule in model.rules
                        )
                        or any(
                            assignment.variable == species.compartment
                            for event in model.events
                            if controls_before_event(event)
                            for assignment in event.assignments
                        )
                    ):
                        return None
                    initial = resolve_initial_event_value(species_id)
                    if initial is not None:
                        return initial, 0.0
                if species.constant or species.boundary_condition:
                    initial = resolve_constant(species_id)
                    return (initial, 0.0) if initial is not None else None

                # A species whose only net production is a constant flux has
                # an exact affine trajectory.  Lower its first threshold
                # crossing when no rule, initial assignment, or event can
                # change that trajectory.  State-dependent rates remain
                # outside this proof and are left untranslated.
                if (
                    any(rule.variable == species_id for rule in model.rules)
                    or any(
                        assignment.symbol == species_id
                        for assignment in model.initial_assignments
                    )
                    or any(
                        assignment.variable == species_id
                        for event in model.events
                        if controls_before_event(event)
                        for assignment in event.assignments
                    )
                ):
                    return None
                initial = resolve_initial_event_value(species_id)
                if initial is None or not math.isfinite(initial):
                    return None
                conversion_factor_id = (
                    species.conversion_factor or model.conversion_factor
                )
                conversion_factor = 1.0
                if conversion_factor_id:
                    if any(
                        rule.variable == conversion_factor_id for rule in model.rules
                    ):
                        return None
                    resolved_factor = resolve_event_parameter(conversion_factor_id)
                    if resolved_factor is None or not math.isfinite(resolved_factor):
                        return None
                    conversion_factor = float(resolved_factor)
                net_amount_rate = 0.0
                affecting_reaction = False
                for reaction in model.reactions.values():
                    references = [
                        reference
                        for reference in [*reaction.reactants, *reaction.products]
                        if reference.species == species_id
                    ]
                    if not references:
                        continue
                    affecting_reaction = True
                    if reaction.fast:
                        # A fast reaction that is provably inactive until the
                        # event being lowered does not change the trajectory
                        # before that event's rising edge.
                        law = str(
                            getattr(getattr(reaction, "kinetic_law", None), "math", "")
                            or ""
                        )
                        symbols = {
                            node.id
                            for node in ast.walk(
                                ast.parse(law, mode="eval")
                                if law.strip()
                                else ast.parse("0", mode="eval")
                            )
                            if isinstance(node, ast.Name)
                        }
                        if any(
                            has_prior_event_controlled_dependency(symbol)
                            for symbol in symbols
                        ):
                            return None

                        def resolve_initial(symbol: str) -> Optional[float]:
                            if standardize_name(symbol) == standardize_name(species_id):
                                return resolve_initial_event_value(species_id)
                            return resolve_event_parameter(symbol)

                        flux = fold_numeric(law, resolve_initial)
                        if flux is None or flux != 0.0:
                            return None
                        continue
                    if reaction.conversion_factor:
                        return None
                    net_coefficient = 0.0
                    for sign, side in (
                        (-1.0, reaction.reactants),
                        (1.0, reaction.products),
                    ):
                        for reference in side:
                            if reference.species != species_id:
                                continue
                            if reference.variable_stoichiometry:
                                coefficient_expression = str(
                                    reference.stoichiometry_math or ""
                                ).strip()
                                if not coefficient_expression and reference.id:
                                    rule_targets = {
                                        standardize_name(str(rule.variable))
                                        for rule in model.rules
                                        if rule.variable
                                        and rule.type in {"assignment", "rate"}
                                    }
                                    if standardize_name(reference.id) in rule_targets:
                                        coefficient_expression = reference.id
                                    elif reference.id in mutable_event_ids:
                                        coefficient_expression = reference.id
                                if not reference.id or not coefficient_expression:
                                    return None

                                def resolve_stoichiometry_value(
                                    symbol: str,
                                ) -> Optional[float]:
                                    if has_prior_event_controlled_dependency(symbol):
                                        return None
                                    return resolve_event_parameter(symbol)

                                coefficient_expression = extend_function(
                                    coefficient_expression,
                                    {},
                                    model.function_definitions,
                                )
                                coefficient = fold_numeric(
                                    coefficient_expression,
                                    resolve_stoichiometry_value,
                                )
                                if coefficient is None or not math.isfinite(
                                    coefficient
                                ):
                                    return None
                            else:
                                coefficient = float(reference.stoichiometry)
                            net_coefficient += sign * float(coefficient)
                    if net_coefficient == 0:
                        continue
                    kinetic_law = reaction.kinetic_law
                    rate_expression = str(
                        getattr(kinetic_law, "math", "")
                        or (kinetic_law.get("math", "") if kinetic_law else "")
                        or ""
                    ).strip()
                    if not rate_expression:
                        return None
                    rate_expression = extend_function(
                        rate_expression, {}, model.function_definitions
                    )
                    local_parameters = (
                        kinetic_law.get("localParameters", [])
                        if isinstance(kinetic_law, Mapping)
                        else getattr(kinetic_law, "local_parameters", [])
                    )
                    local_parameter_values = {
                        str(parameter.id): float(parameter.value)
                        for parameter in local_parameters or []
                        if getattr(parameter, "id", None)
                        and getattr(parameter, "value", None) is not None
                    }

                    def resolve_immutable(identifier: str) -> Optional[float]:
                        if identifier in local_parameter_values:
                            return local_parameter_values[identifier]
                        if is_compile_time_constant(identifier):
                            parameter_value = resolve_event_parameter(identifier)
                            if parameter_value is not None:
                                return parameter_value
                        return resolve_constant(identifier)

                    flux = fold_numeric(rate_expression, resolve_immutable)
                    if flux is None or not math.isfinite(flux):
                        return None
                    net_amount_rate += net_coefficient * conversion_factor * flux
                if not affecting_reaction:
                    return None
                if not species.has_only_substance_units:
                    compartment = model.compartments.get(species.compartment or "")
                    if (
                        compartment is None
                        or not compartment.constant
                        or compartment.size == 0
                        or any(
                            rule.variable == species.compartment for rule in model.rules
                        )
                        or any(
                            assignment.symbol == species.compartment
                            for assignment in model.initial_assignments
                        )
                        or any(
                            assignment.variable == species.compartment
                            for event in model.events
                            if controls_before_event(event)
                            for assignment in event.assignments
                        )
                    ):
                        return None
                    net_amount_rate /= float(compartment.size)
                if not math.isfinite(net_amount_rate):
                    return None
                return initial, net_amount_rate
            if any(
                standardize_name(assignment.symbol) == standardize_name(identifier)
                for assignment in model.initial_assignments
            ) or any(
                standardize_name(event_assignment.variable)
                == standardize_name(identifier)
                for event in model.events
                if controls_before_event(event)
                for event_assignment in event.assignments
            ):
                return None
            rules = [
                rule
                for rule in model.rules
                if rule.variable
                and standardize_name(rule.variable) == standardize_name(identifier)
            ]
            if len(rules) != 1 or rules[0].type != "rate":
                return None
            derivative = extend_function(rules[0].math, {}, model.function_definitions)

            def resolve_immutable(identifier: str) -> Optional[float]:
                if not is_compile_time_constant(identifier):
                    return None
                return resolve_event_parameter(identifier)

            slope = fold_numeric(derivative, resolve_immutable)
            initial = float(parameter.value)
            if slope is None or not math.isfinite(initial):
                return None
            return initial, slope

        def resolve_exponential_event_rate(
            identifier: str,
            event_context: Optional[SBMLEvent] = None,
        ) -> Optional[Tuple[float, float]]:
            """Resolve an exact exponential species or parameter trajectory."""
            parameter_id = next(
                (
                    candidate
                    for candidate in model.parameters
                    if standardize_name(candidate) == standardize_name(identifier)
                ),
                identifier,
            )
            parameter = model.parameters.get(parameter_id)
            if parameter is not None:
                identifier = str(parameter_id)
            if parameter is not None:
                rules = [rule for rule in model.rules if rule.variable == identifier]
                if (
                    len(rules) != 1
                    or rules[0].type != "rate"
                    or any(
                        assignment.symbol == identifier
                        for assignment in model.initial_assignments
                    )
                    or any(
                        assignment.variable == identifier
                        for event in model.events
                        if event is not event_context
                        for assignment in event.assignments
                    )
                ):
                    return None
                initial = float(parameter.value)
                if not math.isfinite(initial):
                    return None
                derivative = extend_function(
                    rules[0].math, {}, model.function_definitions
                )

                def resolve_immutable(symbol: str) -> Optional[float]:
                    rules = [rule for rule in model.rules if rule.variable == symbol]
                    if not is_compile_time_constant(symbol) or (
                        rules
                        and not (
                            len(rules) == 1
                            and rules[0].type == "assignment"
                            and resolve_event_parameter(symbol) is not None
                        )
                    ):
                        return None
                    return resolve_event_parameter(symbol)

                def parameter_polynomial(
                    node: ast.AST,
                ) -> Optional[Tuple[float, float]]:
                    if isinstance(node, ast.Constant) and isinstance(
                        node.value, (int, float)
                    ):
                        return float(node.value), 0.0
                    if isinstance(node, ast.Name):
                        if standardize_name(node.id) == standardize_name(identifier):
                            return 0.0, 1.0
                        value = resolve_immutable(node.id)
                        return (float(value), 0.0) if value is not None else None
                    if isinstance(node, ast.UnaryOp) and isinstance(
                        node.op, (ast.UAdd, ast.USub)
                    ):
                        value = parameter_polynomial(node.operand)
                        if value is None:
                            return None
                        sign = -1.0 if isinstance(node.op, ast.USub) else 1.0
                        return sign * value[0], sign * value[1]
                    if isinstance(node, ast.BinOp):
                        left = parameter_polynomial(node.left)
                        right = parameter_polynomial(node.right)
                        if left is None or right is None:
                            return None
                        if isinstance(node.op, ast.Add):
                            return left[0] + right[0], left[1] + right[1]
                        if isinstance(node.op, ast.Sub):
                            return left[0] - right[0], left[1] - right[1]
                        if isinstance(node.op, ast.Mult):
                            if left[1] != 0 and right[1] != 0:
                                return None
                            return (
                                left[0] * right[0],
                                left[0] * right[1] + left[1] * right[0],
                            )
                        if isinstance(node.op, ast.Div) and right[1] == 0:
                            if right[0] == 0:
                                return None
                            return left[0] / right[0], left[1] / right[0]
                        if isinstance(node.op, ast.Pow) and right[1] == 0:
                            if right[0] == 0:
                                return 1.0, 0.0
                            if right[0] == 1:
                                return left
                        return None
                    if isinstance(node, ast.Call):
                        args = [parameter_polynomial(arg) for arg in node.args]
                        if any(value is None or value[1] != 0 for value in args):
                            return None
                    try:
                        folded = fold_numeric(ast.unparse(node), resolve_immutable)
                    except (TypeError, ValueError, SyntaxError):
                        return None
                    if folded is None or not math.isfinite(folded):
                        return None
                    return folded, 0.0

                try:
                    parsed = ast.parse(derivative, mode="eval")
                except (TypeError, ValueError, SyntaxError):
                    return None
                coefficients = parameter_polynomial(parsed.body)
                if coefficients is None or coefficients[0] != 0:
                    return None
                exponent = coefficients[1]
                return (initial, exponent) if math.isfinite(exponent) else None

            species_id = next(
                (
                    sid
                    for sid in model.species
                    if standardize_name(sid) == standardize_name(identifier)
                ),
                None,
            )
            species = model.species.get(species_id) if species_id else None
            if species is None or species.constant or species.boundary_condition:
                return None
            if (
                any(rule.variable == species_id for rule in model.rules)
                or any(
                    assignment.symbol == species_id
                    for assignment in model.initial_assignments
                )
                or any(
                    assignment.variable == species_id
                    for event in model.events
                    if event is not event_context
                    for assignment in event.assignments
                )
            ):
                return None
            initial = resolve_initial_event_value(species_id)
            if initial is None or not math.isfinite(initial):
                return None

            def resolve_immutable(symbol: str) -> Optional[float]:
                if is_compile_time_constant(symbol):
                    rules = [rule for rule in model.rules if rule.variable == symbol]
                    if rules and not (
                        len(rules) == 1
                        and rules[0].type == "assignment"
                        and resolve_event_parameter(symbol) is not None
                    ):
                        return None
                    value = resolve_event_parameter(symbol)
                    if value is not None:
                        return value
                return resolve_constant(symbol)

            def polynomial(node: ast.AST) -> Optional[Tuple[float, float]]:
                if isinstance(node, ast.Constant) and isinstance(
                    node.value, (int, float)
                ):
                    return float(node.value), 0.0
                if isinstance(node, ast.Name):
                    if standardize_name(node.id) == standardize_name(species_id):
                        return 0.0, 1.0
                    value = resolve_immutable(node.id)
                    return (float(value), 0.0) if value is not None else None
                if isinstance(node, ast.UnaryOp) and isinstance(
                    node.op, (ast.UAdd, ast.USub)
                ):
                    value = polynomial(node.operand)
                    if value is None:
                        return None
                    sign = -1.0 if isinstance(node.op, ast.USub) else 1.0
                    return sign * value[0], sign * value[1]
                if isinstance(node, ast.BinOp):
                    left, right = polynomial(node.left), polynomial(node.right)
                    if left is None or right is None:
                        return None
                    if isinstance(node.op, ast.Add):
                        return left[0] + right[0], left[1] + right[1]
                    if isinstance(node.op, ast.Sub):
                        return left[0] - right[0], left[1] - right[1]
                    if isinstance(node.op, ast.Mult):
                        if left[1] != 0 and right[1] != 0:
                            return None
                        return (
                            left[0] * right[0],
                            left[0] * right[1] + left[1] * right[0],
                        )
                    if isinstance(node.op, ast.Div) and right[1] == 0:
                        if right[0] == 0:
                            return None
                        return left[0] / right[0], left[1] / right[0]
                    if isinstance(node.op, ast.Pow) and right[1] == 0:
                        if right[0] == 0:
                            return 1.0, 0.0
                        if right[0] == 1:
                            return left
                    return None
                if isinstance(node, ast.Call):
                    args = [polynomial(arg) for arg in node.args]
                    if any(value is None or value[1] != 0 for value in args):
                        return None
                try:
                    folded = fold_numeric(ast.unparse(node), resolve_immutable)
                except (TypeError, ValueError, SyntaxError):
                    return None
                if folded is None or not math.isfinite(folded):
                    return None
                return folded, 0.0

            exponent = 0.0
            found = False
            for reaction in model.reactions.values():
                references = [
                    reference
                    for reference in [*reaction.reactants, *reaction.products]
                    if reference.species == species_id
                ]
                if not references:
                    continue
                if (
                    reaction.fast
                    or reaction.conversion_factor
                    or model.conversion_factor
                    or species.conversion_factor
                ):
                    return None
                net_coefficient = 0.0
                for sign, side in (
                    (-1.0, reaction.reactants),
                    (1.0, reaction.products),
                ):
                    for reference in side:
                        if reference.species != species_id:
                            continue
                        if reference.variable_stoichiometry:
                            return None
                        net_coefficient += sign * float(reference.stoichiometry)
                if net_coefficient == 0:
                    continue
                kinetic_law = reaction.kinetic_law
                expression = str(
                    getattr(kinetic_law, "math", "")
                    or (kinetic_law.get("math", "") if kinetic_law else "")
                    or ""
                ).strip()
                if not expression:
                    return None
                expression = extend_function(expression, {}, model.function_definitions)
                # A reaction's local parameters shadow the model's parameters
                # of the same name (SBML Level 3 Version 2 Core, Sec. 4.11.6
                # "LocalParameter").  The trajectory of a species this
                # reaction consumes is the trajectory the *reaction* states,
                # so the local values have to be substituted before the rate
                # law is read.  An event that overrides a local parameter
                # changes the rate law at run time, and the trajectory is
                # then not statically known.
                local_parameters = (
                    kinetic_law.get("localParameters", [])
                    if isinstance(kinetic_law, Mapping)
                    else getattr(kinetic_law, "local_parameters", [])
                )
                overridden_locals = {
                    str(assignment.variable)
                    for event in model.events
                    for assignment in event.assignments
                }
                for local in local_parameters or []:
                    local_id = str(
                        local.get("id", "")
                        if isinstance(local, Mapping)
                        else getattr(local, "id", "")
                    )
                    raw_value = (
                        local.get("value")
                        if isinstance(local, Mapping)
                        else getattr(local, "value", None)
                    )
                    if not local_id or raw_value is None:
                        return None
                    if local_id in overridden_locals:
                        continue
                    expression = re.sub(
                        rf"\b{re.escape(local_id)}\b",
                        repr(float(raw_value)),
                        expression,
                    )
                try:
                    parsed = ast.parse(expression, mode="eval")
                except (TypeError, ValueError, SyntaxError):
                    return None
                coefficients = polynomial(parsed.body)
                if coefficients is None or coefficients[0] != 0:
                    return None
                exponent += net_coefficient * coefficients[1]
                found = True
            if not found:
                return None
            if not species.has_only_substance_units:
                compartment = model.compartments.get(species.compartment or "")
                if (
                    compartment is None
                    or not compartment.constant
                    or compartment.size == 0
                    or any(rule.variable == species.compartment for rule in model.rules)
                    or any(
                        assignment.symbol == species.compartment
                        for assignment in model.initial_assignments
                    )
                    or any(
                        assignment.variable == species.compartment
                        for event in model.events
                        for assignment in event.assignments
                    )
                ):
                    return None
                exponent /= float(compartment.size)
            return (initial, exponent) if math.isfinite(exponent) else None

        def resolve_first_order_cycle_event_system() -> (
            Optional[Tuple[Tuple[str, str, str], Tuple[float, float, float]]]
        ):
            """Resolve a closed three-species first-order transfer cycle."""
            if (
                len(model.species) != 3
                or len(model.reactions) != 3
                or len(model.events) != 1
                or model.rules
                or model.initial_assignments
                or model.conversion_factor
                or len(model.compartments) != 1
                or any(
                    species.constant
                    or species.boundary_condition
                    or species.has_only_substance_units
                    or species.conversion_factor
                    for species in model.species.values()
                )
            ):
                return None
            species_by_name = {
                standardize_name(identifier): identifier for identifier in model.species
            }
            dynamic_ids = set(model.species)
            compartment_id = next(iter(model.compartments))
            compartment = model.compartments[compartment_id]
            if (
                not compartment.constant
                or not math.isfinite(float(compartment.size))
                or compartment.size <= 0
                or any(
                    species.compartment != compartment_id
                    for species in model.species.values()
                )
            ):
                return None

            outgoing: Dict[str, str] = {}
            rates_by_source: Dict[str, float] = {}
            for reaction in model.reactions.values():
                if (
                    reaction.fast
                    or reaction.conversion_factor
                    or getattr(reaction, "reversible", False)
                    or getattr(reaction, "modifiers", ())
                    or len(reaction.reactants) != 1
                    or len(reaction.products) != 1
                ):
                    return None
                reactant = reaction.reactants[0]
                product = reaction.products[0]
                if (
                    reactant.variable_stoichiometry
                    or product.variable_stoichiometry
                    or float(reactant.stoichiometry) != 1.0
                    or float(product.stoichiometry) != 1.0
                    or reactant.species not in dynamic_ids
                    or product.species not in dynamic_ids
                    or reactant.species == product.species
                    or reactant.species in outgoing
                ):
                    return None

                kinetic_law = reaction.kinetic_law
                expression = str(
                    getattr(kinetic_law, "math", "")
                    or (
                        kinetic_law.get("math", "")
                        if isinstance(kinetic_law, Mapping)
                        else ""
                    )
                    or ""
                ).strip()
                if not expression:
                    return None
                expression = extend_function(expression, {}, model.function_definitions)
                try:
                    parsed = ast.parse(expression, mode="eval").body
                except (TypeError, ValueError, SyntaxError):
                    return None

                raw_local_parameters = (
                    kinetic_law.get("localParameters", [])
                    if isinstance(kinetic_law, Mapping)
                    else getattr(kinetic_law, "local_parameters", [])
                )
                local_values: Dict[str, float] = {}
                for parameter in raw_local_parameters or []:
                    local_id = str(
                        parameter.get("id", "")
                        if isinstance(parameter, Mapping)
                        else getattr(parameter, "id", "")
                    )
                    raw_value = (
                        parameter.get("value")
                        if isinstance(parameter, Mapping)
                        else getattr(parameter, "value", None)
                    )
                    try:
                        value = float(raw_value)
                    except (TypeError, ValueError):
                        return None
                    if not local_id or not math.isfinite(value):
                        return None
                    local_values[standardize_name(local_id)] = value

                def affine_flux(node: ast.AST) -> Optional[Tuple[float, float]]:
                    if isinstance(node, ast.Constant) and isinstance(
                        node.value, (int, float)
                    ):
                        return 0.0, float(node.value)
                    if isinstance(node, ast.Name):
                        name = standardize_name(node.id)
                        if name == standardize_name(reactant.species):
                            return 1.0, 0.0
                        if name in species_by_name:
                            return None
                        if name in local_values:
                            return 0.0, local_values[name]
                        if not is_compile_time_constant(node.id):
                            return None
                        value = resolve_event_parameter(node.id)
                        return (0.0, float(value)) if value is not None else None
                    if isinstance(node, ast.UnaryOp) and isinstance(
                        node.op, (ast.UAdd, ast.USub)
                    ):
                        value = affine_flux(node.operand)
                        if value is None:
                            return None
                        sign = -1.0 if isinstance(node.op, ast.USub) else 1.0
                        return sign * value[0], sign * value[1]
                    if not isinstance(node, ast.BinOp):
                        return None
                    left = affine_flux(node.left)
                    right = affine_flux(node.right)
                    if left is None or right is None:
                        return None
                    if isinstance(node.op, ast.Add):
                        return left[0] + right[0], left[1] + right[1]
                    if isinstance(node.op, ast.Sub):
                        return left[0] - right[0], left[1] - right[1]
                    if isinstance(node.op, ast.Mult):
                        if left[0] != 0 and right[0] != 0:
                            return None
                        return (
                            left[0] * right[1] + left[1] * right[0],
                            left[1] * right[1],
                        )
                    if isinstance(node.op, ast.Div) and right[0] == 0:
                        if right[1] == 0:
                            return None
                        return left[0] / right[1], left[1] / right[1]
                    if isinstance(node.op, ast.Pow) and right[0] == 0:
                        if right[1] == 0:
                            return 0.0, 1.0
                        if right[1] == 1:
                            return left
                    return None

                coefficients = affine_flux(parsed)
                if (
                    coefficients is None
                    or abs(coefficients[1]) > 1e-14
                    or not math.isfinite(coefficients[0])
                    or coefficients[0] <= 0
                ):
                    return None
                outgoing[reactant.species] = product.species
                rates_by_source[reactant.species] = coefficients[0] / float(
                    compartment.size
                )

            if set(outgoing) != dynamic_ids or set(outgoing.values()) != dynamic_ids:
                return None
            start = min(dynamic_ids, key=standardize_name)
            second = outgoing[start]
            third = outgoing[second]
            if outgoing[third] != start:
                return None
            ordered_ids = (start, second, third)
            ordered_rates = tuple(rates_by_source[sid] for sid in ordered_ids)
            if not all(math.isfinite(rate) and rate > 0 for rate in ordered_rates):
                return None
            return ordered_ids, ordered_rates

        def resolve_first_order_transfer_event_system() -> (
            Optional[Tuple[str, str, float]]
        ):
            """Resolve one isolated source-to-sink first-order reaction."""
            if (
                len(model.species) != 2
                or len(model.reactions) != 1
                or len(model.events) != 2
                or model.rules
                or model.initial_assignments
                or model.conversion_factor
                or len(model.compartments) != 1
                or any(
                    species.constant
                    or species.boundary_condition
                    or species.has_only_substance_units
                    or species.conversion_factor
                    for species in model.species.values()
                )
                or any(
                    assignment.variable not in model.species
                    for event in model.events
                    for assignment in event.assignments
                )
            ):
                return None
            compartment_id = next(iter(model.compartments))
            compartment = model.compartments[compartment_id]
            if (
                not compartment.constant
                or not math.isfinite(float(compartment.size))
                or compartment.size <= 0
                or any(
                    species.compartment != compartment_id
                    for species in model.species.values()
                )
            ):
                return None

            reaction = next(iter(model.reactions.values()))
            if (
                reaction.fast
                or reaction.conversion_factor
                or getattr(reaction, "reversible", False)
                or getattr(reaction, "modifiers", ())
                or len(reaction.reactants) != 1
                or len(reaction.products) != 1
            ):
                return None
            reactant = reaction.reactants[0]
            product = reaction.products[0]
            if (
                reactant.variable_stoichiometry
                or product.variable_stoichiometry
                or float(reactant.stoichiometry) != 1.0
                or float(product.stoichiometry) != 1.0
                or reactant.species == product.species
                or {reactant.species, product.species} != set(model.species)
            ):
                return None

            kinetic_law = reaction.kinetic_law
            expression = str(
                getattr(kinetic_law, "math", "")
                or (
                    kinetic_law.get("math", "")
                    if isinstance(kinetic_law, Mapping)
                    else ""
                )
                or ""
            ).strip()
            if not expression:
                return None
            expression = extend_function(expression, {}, model.function_definitions)
            try:
                parsed = ast.parse(expression, mode="eval").body
            except (TypeError, ValueError, SyntaxError):
                return None

            raw_local_parameters = (
                kinetic_law.get("localParameters", [])
                if isinstance(kinetic_law, Mapping)
                else getattr(kinetic_law, "local_parameters", [])
            )
            local_values: Dict[str, float] = {}
            for parameter in raw_local_parameters or []:
                local_id = str(
                    parameter.get("id", "")
                    if isinstance(parameter, Mapping)
                    else getattr(parameter, "id", "")
                )
                raw_value = (
                    parameter.get("value")
                    if isinstance(parameter, Mapping)
                    else getattr(parameter, "value", None)
                )
                try:
                    value = float(raw_value)
                except (TypeError, ValueError):
                    return None
                if not local_id or not math.isfinite(value):
                    return None
                local_values[standardize_name(local_id)] = value

            def affine_flux(node: ast.AST) -> Optional[Tuple[float, float]]:
                if isinstance(node, ast.Constant) and isinstance(
                    node.value, (int, float)
                ):
                    return 0.0, float(node.value)
                if isinstance(node, ast.Name):
                    name = standardize_name(node.id)
                    if name == standardize_name(reactant.species):
                        return 1.0, 0.0
                    if name == standardize_name(product.species):
                        return None
                    if name in local_values:
                        return 0.0, local_values[name]
                    if not is_compile_time_constant(node.id):
                        return None
                    value = resolve_event_parameter(node.id)
                    return (0.0, float(value)) if value is not None else None
                if isinstance(node, ast.UnaryOp) and isinstance(
                    node.op, (ast.UAdd, ast.USub)
                ):
                    value = affine_flux(node.operand)
                    if value is None:
                        return None
                    sign = -1.0 if isinstance(node.op, ast.USub) else 1.0
                    return sign * value[0], sign * value[1]
                if not isinstance(node, ast.BinOp):
                    return None
                left = affine_flux(node.left)
                right = affine_flux(node.right)
                if left is None or right is None:
                    return None
                if isinstance(node.op, ast.Add):
                    return left[0] + right[0], left[1] + right[1]
                if isinstance(node.op, ast.Sub):
                    return left[0] - right[0], left[1] - right[1]
                if isinstance(node.op, ast.Mult):
                    if left[0] != 0 and right[0] != 0:
                        return None
                    return (
                        left[0] * right[1] + left[1] * right[0],
                        left[1] * right[1],
                    )
                if isinstance(node.op, ast.Div) and right[0] == 0:
                    if right[1] == 0:
                        return None
                    return left[0] / right[1], left[1] / right[1]
                if isinstance(node.op, ast.Pow) and right[0] == 0:
                    if right[1] == 0:
                        return 0.0, 1.0
                    if right[1] == 1:
                        return left
                return None

            coefficients = affine_flux(parsed)
            if (
                coefficients is None
                or coefficients[1] != 0.0
                or not math.isfinite(coefficients[0])
                or coefficients[0] <= 0
            ):
                return None
            rate = coefficients[0] / float(compartment.size)
            return (
                (reactant.species, product.species, rate)
                if math.isfinite(rate) and rate > 0
                else None
            )

        def resolve_first_order_chain_event_system() -> (
            Optional[Tuple[str, str, str, float, float]]
        ):
            """Resolve an isolated irreversible source-to-product chain."""
            if (
                len(model.reactions) != 2
                or len(model.events) != 1
                or model.conversion_factor
                or len(model.compartments) != 1
                or any(
                    species.constant
                    or species.boundary_condition
                    or species.has_only_substance_units
                    or species.conversion_factor
                    for species in model.species.values()
                )
            ):
                return None
            compartment_id = next(iter(model.compartments))
            compartment = model.compartments[compartment_id]
            if (
                not compartment.constant
                or not math.isfinite(float(compartment.size))
                or compartment.size <= 0
                or any(
                    species.compartment != compartment_id
                    for species in model.species.values()
                )
            ):
                return None

            edges: List[Tuple[str, str, object]] = []
            assignment_rule_variable = (
                model.rules[0].variable
                if len(model.rules) == 1 and model.rules[0].type == "assignment"
                else None
            )
            for reaction in model.reactions.values():
                if (
                    reaction.fast
                    or reaction.conversion_factor
                    or getattr(reaction, "reversible", False)
                    or any(
                        modifier.species != assignment_rule_variable
                        for modifier in getattr(reaction, "modifiers", ())
                    )
                    or len(reaction.reactants) != 1
                    or len(reaction.products) != 1
                ):
                    return None
                reactant = reaction.reactants[0]
                product = reaction.products[0]
                if (
                    reactant.variable_stoichiometry
                    or product.variable_stoichiometry
                    or float(reactant.stoichiometry) != 1.0
                    or float(product.stoichiometry) != 1.0
                    or reactant.species == product.species
                    or reactant.species not in model.species
                    or product.species not in model.species
                ):
                    return None
                edges.append((reactant.species, product.species, reaction))

            source_candidates = {source for source, _target, _rxn in edges} - {
                target for _source, target, _rxn in edges
            }
            product_candidates = {target for _source, target, _rxn in edges} - {
                source for source, _target, _rxn in edges
            }
            if len(source_candidates) != 1 or len(product_candidates) != 1:
                return None
            source_id = next(iter(source_candidates))
            product_id = next(iter(product_candidates))
            first_edges = [edge for edge in edges if edge[0] == source_id]
            if len(first_edges) != 1:
                return None
            intermediate_id = first_edges[0][1]
            if intermediate_id == product_id or any(
                source != source_id
                and source != intermediate_id
                or target != intermediate_id
                and target != product_id
                for source, target, _reaction in edges
            ):
                return None
            if (
                sum(source == source_id for source, _target, _reaction in edges) != 1
                or sum(
                    source == intermediate_id for source, _target, _reaction in edges
                )
                != 1
                or sum(
                    target == intermediate_id for _source, target, _reaction in edges
                )
                != 1
                or sum(target == product_id for _source, target, _reaction in edges)
                != 1
            ):
                return None
            dynamic_ids = {source_id, intermediate_id, product_id}
            if dynamic_ids - set(model.species):
                return None
            if any(
                assignment.symbol not in dynamic_ids
                for assignment in model.initial_assignments
            ):
                return None
            assignment_alias: Optional[Tuple[str, float]] = None
            if model.rules:
                if len(model.rules) != 1 or model.rules[0].type != "assignment":
                    return None
                try:
                    rule_expression = extend_function(
                        str(model.rules[0].math or ""),
                        {},
                        model.function_definitions,
                    )
                    rule_node = ast.parse(rule_expression, mode="eval").body
                except (TypeError, ValueError, SyntaxError):
                    return None

                def linear_terms(
                    node: ast.AST,
                ) -> Optional[Tuple[Dict[str, float], float]]:
                    if isinstance(node, ast.Name):
                        return {standardize_name(node.id): 1.0}, 0.0
                    if isinstance(node, ast.Constant) and isinstance(
                        node.value, (int, float)
                    ):
                        return {}, float(node.value)
                    if isinstance(node, ast.UnaryOp) and isinstance(
                        node.op, (ast.UAdd, ast.USub)
                    ):
                        value = linear_terms(node.operand)
                        if value is None:
                            return None
                        sign = -1.0 if isinstance(node.op, ast.USub) else 1.0
                        return (
                            {
                                name: sign * coefficient
                                for name, coefficient in value[0].items()
                            },
                            sign * value[1],
                        )
                    if not isinstance(node, ast.BinOp):
                        return None
                    left = linear_terms(node.left)
                    right = linear_terms(node.right)
                    if left is None or right is None:
                        return None
                    if isinstance(node.op, (ast.Add, ast.Sub)):
                        sign = -1.0 if isinstance(node.op, ast.Sub) else 1.0
                        coefficients = dict(left[0])
                        for name, coefficient in right[0].items():
                            coefficients[name] = (
                                coefficients.get(name, 0.0) + sign * coefficient
                            )
                        return coefficients, left[1] + sign * right[1]
                    if isinstance(node.op, ast.Mult):
                        if left[0] and right[0]:
                            return None
                        if left[0]:
                            scale = right[1]
                            return (
                                {
                                    name: coefficient * scale
                                    for name, coefficient in left[0].items()
                                },
                                left[1] * scale,
                            )
                        if right[0]:
                            scale = left[1]
                            return (
                                {
                                    name: coefficient * scale
                                    for name, coefficient in right[0].items()
                                },
                                right[1] * scale,
                            )
                        return {}, left[1] * right[1]
                    if isinstance(node.op, ast.Div) and not right[0]:
                        if right[1] == 0:
                            return None
                        return (
                            {
                                name: coefficient / right[1]
                                for name, coefficient in left[0].items()
                            },
                            left[1] / right[1],
                        )
                    return None

                terms = linear_terms(rule_node)
                if terms is None or abs(terms[1]) > 1e-14:
                    return None
                normalized_dynamic = {standardize_name(value) for value in dynamic_ids}
                assignment_rule_variable = model.rules[0].variable
                if (
                    assignment_rule_variable not in model.species
                    or standardize_name(assignment_rule_variable) in normalized_dynamic
                    or set(model.species) != dynamic_ids | {assignment_rule_variable}
                ):
                    return None
                if set(terms[0]) == normalized_dynamic and all(
                    terms[0].get(standardize_name(value)) == 1.0
                    for value in dynamic_ids
                ):
                    pass
                elif (
                    len(terms[0]) == 1
                    and next(iter(terms[0])) in normalized_dynamic
                    and math.isfinite(next(iter(terms[0].values())))
                    and next(iter(terms[0].values())) > 0
                ):
                    assignment_alias = (
                        next(iter(terms[0])),
                        next(iter(terms[0].values())),
                    )
                else:
                    return None
            elif set(model.species) != dynamic_ids:
                return None
            if any(
                assignment.variable != product_id
                for assignment in model.events[0].assignments
            ):
                return None

            species_compartments = {
                sid: getattr(species, "compartment", "")
                for sid, species in model.species.items()
            }
            parameter_values = {
                parameter_id: getattr(parameter, "value", parameter)
                for parameter_id, parameter in model.parameters.items()
            }
            rates: Dict[Tuple[str, str], float] = {}
            for source, target, reaction in edges:
                kinetic_law = reaction.kinetic_law
                expression = str(
                    getattr(kinetic_law, "math", "")
                    or (
                        kinetic_law.get("math", "")
                        if isinstance(kinetic_law, Mapping)
                        else ""
                    )
                    or ""
                ).strip()
                if not expression:
                    return None
                expression = extend_function(expression, {}, model.function_definitions)
                if assignment_alias is not None:
                    alias_state, alias_scale = assignment_alias
                    expression = re.sub(
                        rf"\b{re.escape(standardize_name(assignment_rule_variable))}\b",
                        f"({alias_scale!r} * {alias_state})",
                        expression,
                        flags=re.IGNORECASE,
                    )
                rate = check_mass_action(
                    expression,
                    standardize_name(source),
                    f"__compartment_{standardize_name(compartment_id)}__",
                    parameter_values,
                    model.compartments,
                    species_compartments,
                    reaction_order=1,
                )
                if rate is None or not math.isfinite(rate) or rate <= 0:
                    return None
                rates[(source, target)] = rate
            first_rate = rates.get((source_id, intermediate_id))
            second_rate = rates.get((intermediate_id, product_id))
            if first_rate is None or second_rate is None:
                return None
            return (
                source_id,
                intermediate_id,
                product_id,
                first_rate,
                second_rate,
            )

        def resolve_event_volume_assignment_targets(
            identifier: str, event_context: SBMLEvent
        ) -> Tuple[str, ...]:
            """Resolve assignment-rule compartments controlled by one parameter."""
            if identifier not in model.parameters:
                return ()
            targets = []
            for rule in model.rules:
                if rule.type != "assignment" or rule.variable not in model.compartments:
                    continue
                try:
                    expression = extend_function(
                        str(rule.math or ""), {}, model.function_definitions
                    )
                    node = ast.parse(expression, mode="eval").body
                except (TypeError, ValueError, SyntaxError):
                    continue
                if isinstance(node, ast.Name) and standardize_name(
                    node.id
                ) == standardize_name(identifier):
                    targets.append(rule.variable)
            assigned_parameters = {
                standardize_name(assignment.variable)
                for assignment in event_context.assignments
            }
            if standardize_name(identifier) not in assigned_parameters:
                return ()
            return tuple(targets)

        def resolve_species_volume_change_for_event(
            identifier: str, event_context: SBMLEvent
        ) -> Optional[Tuple[float, float]]:
            species_id = next(
                (
                    sid
                    for sid in model.species
                    if standardize_name(sid) == standardize_name(identifier)
                ),
                None,
            )
            species = model.species.get(species_id) if species_id else None
            if (
                species is None
                or species.has_only_substance_units
                or not species.compartment
                or len(model.events) != 1
                or getattr(event_context, "delay", None)
            ):
                return None
            compartment_id = species.compartment
            compartment = model.compartments.get(compartment_id)
            if compartment is None:
                return None
            initial_size = resolve_initial_event_value(compartment_id)
            if (
                initial_size is None
                or not math.isfinite(initial_size)
                or initial_size <= 0
                or len(event_context.assignments) != 1
            ):
                return None
            assignment = event_context.assignments[0]
            direct_assignment = standardize_name(
                assignment.variable
            ) == standardize_name(compartment_id)
            aliased_assignment = (
                compartment_id
                in resolve_event_volume_assignment_targets(
                    assignment.variable, event_context
                )
            )
            if not (direct_assignment or aliased_assignment):
                return None
            if any(
                assignment.symbol == compartment_id
                for assignment in model.initial_assignments
            ):
                return None
            try:
                assigned_size = fold_numeric(
                    str(assignment.math or ""),
                    lambda symbol: (
                        resolve_event_parameter(symbol)
                        if is_compile_time_constant(symbol)
                        else None
                    ),
                )
            except (TypeError, ValueError, SyntaxError):
                return None
            if (
                assigned_size is None
                or not math.isfinite(assigned_size)
                or assigned_size <= 0
            ):
                return None
            return float(initial_size), float(assigned_size)

        def _resolve_event_time_value(
            identifier: str, event_context: SBMLEvent, time: float
        ) -> Optional[float]:
            """Resolve a species/parameter value at a fixed event time when known."""
            normalized = standardize_name(identifier)
            # Direct assignment rules with constant/foldable expressions.
            assignment_rules = [
                rule
                for rule in model.rules
                if rule.type == "assignment"
                and rule.variable
                and standardize_name(rule.variable) == normalized
            ]
            if len(assignment_rules) == 1:
                expr = extend_function(
                    assignment_rules[0].math or "", {}, model.function_definitions
                )
                value = fold_numeric(
                    expr,
                    lambda symbol: (
                        _resolve_event_time_value(symbol, event_context, time)
                        if standardize_name(symbol) != normalized
                        else None
                    ),
                )
                if value is not None and math.isfinite(value):
                    return float(value)
            # Rate rules: support simple constant-derivative concentration/parameter
            # trajectories independent of other dynamic event changes.
            rate_rules = [
                rule
                for rule in model.rules
                if rule.type == "rate"
                and rule.variable
                and standardize_name(rule.variable) == normalized
            ]
            if len(rate_rules) == 1:
                expr = extend_function(
                    rate_rules[0].math or "", {}, model.function_definitions
                )
                slope = fold_numeric(
                    expr,
                    lambda symbol: (
                        resolve_event_parameter(symbol)
                        if is_compile_time_constant(symbol)
                        else None
                    ),
                )
                if slope is not None and math.isfinite(slope):
                    # Species concentration initial value vs parameter initial value.
                    species = next(
                        (
                            s
                            for sid, s in model.species.items()
                            if standardize_name(sid) == normalized
                        ),
                        None,
                    )
                    if species is not None:
                        initial = (
                            float(species.initial_concentration)
                            if not species.has_only_substance_units
                            else float(species.initial_amount)
                        )
                    elif identifier in model.parameters:
                        initial = float(model.parameters[identifier].value)
                    else:
                        initial = None
                    if initial is not None and math.isfinite(initial):
                        value = initial + float(slope) * float(time)
                        if math.isfinite(value):
                            return float(value)
            # Fall back to initial/constant values.
            value = resolve_initial_event_value(identifier)
            if value is not None and math.isfinite(value):
                return float(value)
            return None

        def resolve_compartment_volume_rescales(
            compartment_id: str,
            event_context: SBMLEvent,
            time: float,
            new_volume: float,
            assigned_species_ids: set[str],
        ):
            """Preserve species substance amounts on discrete volume events.

            Per SBML Level 3 Version 2 Core Sec. 4.6.5 / 4.12.5 and SBML Test
            Suite semantic/01505, an event assignment that changes only a
            compartment's size preserves every unassigned species' substance
            amount (causing concentration ``amount / V`` to jump).  Both
            ``from_sbml`` (native events) and libRoadRunner keep species amounts
            continuous across discrete volume events, so scheduled actions must
            not rescale amounts here.
            """
            del (
                compartment_id,
                event_context,
                time,
                new_volume,
                assigned_species_ids,
            )
            return ()

        def resolve_square_linear_event_rate(
            identifier: str, event_context: SBMLEvent
        ) -> Optional[Tuple[float, float]]:
            """Resolve an isolated positive species with dS/dt = k/S."""
            species_id = next(
                (
                    sid
                    for sid in model.species
                    if standardize_name(sid) == standardize_name(identifier)
                ),
                None,
            )
            species = model.species.get(species_id) if species_id else None
            if species is None or species.constant or species.boundary_condition:
                return None
            if (
                any(rule.variable == species_id for rule in model.rules)
                or any(
                    assignment.symbol == species_id
                    for assignment in model.initial_assignments
                )
                or any(
                    assignment.variable == species_id
                    for event in model.events
                    if event is not event_context
                    for assignment in event.assignments
                )
            ):
                return None
            initial = resolve_initial_event_value(species_id)
            if initial is None or not math.isfinite(initial) or initial <= 0:
                return None

            compartment = model.compartments.get(species.compartment or "")
            volume_change = resolve_species_volume_change_for_event(
                species_id, event_context
            )
            if not species.has_only_substance_units and (
                compartment is None
                or compartment.size <= 0
                or (not compartment.constant and volume_change is None)
                or (
                    compartment.constant
                    and (
                        any(
                            rule.variable == species.compartment for rule in model.rules
                        )
                        or any(
                            assignment.symbol == species.compartment
                            for assignment in model.initial_assignments
                        )
                        or any(
                            assignment.variable == species.compartment
                            for event in model.events
                            for assignment in event.assignments
                        )
                    )
                )
            ):
                return None

            assigned_by_trigger = {
                standardize_name(assignment.variable)
                for assignment in event_context.assignments
            }

            def resolve_flux_constant(symbol: str) -> Optional[float]:
                if is_compile_time_constant(symbol):
                    return resolve_event_parameter(symbol)
                if standardize_name(symbol) not in assigned_by_trigger:
                    return None
                if (
                    any(rule.variable == symbol for rule in model.rules)
                    or any(
                        assignment.symbol == symbol
                        for assignment in model.initial_assignments
                    )
                    or any(
                        assignment.variable == symbol
                        for event in model.events
                        if event is not event_context
                        for assignment in event.assignments
                    )
                ):
                    return None
                parameter = next(
                    (
                        value
                        for key, value in model.parameters.items()
                        if standardize_name(key) == standardize_name(symbol)
                    ),
                    None,
                )
                if parameter is not None and parameter.value is not None:
                    return float(parameter.value)
                compartment_value = next(
                    (
                        value
                        for key, value in model.compartments.items()
                        if standardize_name(key) == standardize_name(symbol)
                    ),
                    None,
                )
                if compartment_value is not None:
                    return float(compartment_value.size)
                return None

            def compartment_polynomial(
                node: ast.AST,
            ) -> Optional[Tuple[float, float]]:
                if isinstance(node, ast.Name) and standardize_name(
                    node.id
                ) == standardize_name(species.compartment or ""):
                    return (0.0, 1.0)
                if isinstance(node, ast.UnaryOp) and isinstance(
                    node.op, (ast.UAdd, ast.USub)
                ):
                    value = compartment_polynomial(node.operand)
                    if value is None:
                        return None
                    sign = -1.0 if isinstance(node.op, ast.USub) else 1.0
                    return sign * value[0], sign * value[1]
                if isinstance(node, ast.BinOp):
                    left = compartment_polynomial(node.left)
                    right = compartment_polynomial(node.right)
                    if left is None or right is None:
                        return None
                    if isinstance(node.op, ast.Add):
                        return left[0] + right[0], left[1] + right[1]
                    if isinstance(node.op, ast.Sub):
                        return left[0] - right[0], left[1] - right[1]
                    if isinstance(node.op, ast.Mult):
                        if left[1] != 0 and right[1] != 0:
                            return None
                        return (
                            left[0] * right[0],
                            left[0] * right[1] + left[1] * right[0],
                        )
                    if isinstance(node.op, ast.Div) and right[1] == 0:
                        if right[0] == 0:
                            return None
                        return left[0] / right[0], left[1] / right[0]
                    if isinstance(node.op, ast.Pow) and right[1] == 0:
                        if right[0] == 0:
                            return 1.0, 0.0
                        if right[0] == 1:
                            return left
                    return None
                if any(
                    isinstance(child, ast.Name)
                    and standardize_name(child.id)
                    == standardize_name(species.compartment or "")
                    for child in ast.walk(node)
                ):
                    return None
                folded = fold_numeric(ast.unparse(node), resolve_flux_constant)
                return (float(folded), 0.0) if folded is not None else None

            amount_rate_coefficient = 0.0
            found = False
            for reaction in model.reactions.values():
                references = [
                    reference
                    for reference in [*reaction.reactants, *reaction.products]
                    if reference.species == species_id
                ]
                if not references:
                    continue
                if (
                    reaction.fast
                    or reaction.conversion_factor
                    or model.conversion_factor
                    or species.conversion_factor
                ):
                    return None
                net_coefficient = 0.0
                for sign, side in (
                    (-1.0, reaction.reactants),
                    (1.0, reaction.products),
                ):
                    for reference in side:
                        if reference.species != species_id:
                            continue
                        if reference.variable_stoichiometry:
                            return None
                        net_coefficient += sign * float(reference.stoichiometry)
                if net_coefficient == 0:
                    continue
                kinetic_law = reaction.kinetic_law
                expression = str(
                    getattr(kinetic_law, "math", "")
                    or (kinetic_law.get("math", "") if kinetic_law else "")
                    or ""
                ).strip()
                if not expression:
                    return None
                expression = extend_function(expression, {}, model.function_definitions)
                try:
                    parsed = ast.parse(expression, mode="eval").body
                except (TypeError, ValueError, SyntaxError):
                    return None
                if not (
                    isinstance(parsed, ast.BinOp)
                    and isinstance(parsed.op, ast.Div)
                    and isinstance(parsed.right, ast.Name)
                    and standardize_name(parsed.right.id)
                    == standardize_name(species_id)
                ):
                    return None
                if volume_change is not None:
                    volume_coefficients = compartment_polynomial(parsed.left)
                    if volume_coefficients is None or volume_coefficients[0] != 0:
                        return None
                    numerator = volume_coefficients[1]
                else:
                    numerator = fold_numeric(
                        ast.unparse(parsed.left), resolve_flux_constant
                    )
                    if numerator is None:
                        return None
                if not math.isfinite(numerator):
                    return None
                amount_rate_coefficient += net_coefficient * numerator
                found = True
            if not found:
                return None
            if not species.has_only_substance_units and volume_change is None:
                amount_rate_coefficient /= float(compartment.size)
            squared_slope = 2.0 * amount_rate_coefficient
            return (initial, squared_slope) if math.isfinite(squared_slope) else None

        quadratic_state_snapshots: Dict[
            Tuple[int, str, Tuple[Tuple[str, float], ...]],
            Tuple[Dict[str, Tuple[float, float]], float, float],
        ] = {}
        quadratic_rate_rule_snapshots: Dict[
            Tuple[int, str, Tuple[Tuple[str, float], ...]],
            Dict[str, Tuple[str, float, float]],
        ] = {}

        def quadratic_state_key(
            event_context: SBMLEvent, state_values: Optional[Mapping[str, float]]
        ) -> Tuple[int, str, Tuple[Tuple[str, float], ...]]:
            normalized_values = tuple(
                sorted(
                    (
                        standardize_name(symbol),
                        float(value),
                    )
                    for symbol, value in (state_values or {}).items()
                )
            )
            return (id(event_context), "", normalized_values)

        def quadratic_species_initial_assignments_are_supported() -> bool:
            seen: set[str] = set()
            for assignment in model.initial_assignments:
                symbol = str(assignment.symbol or "")
                if (
                    symbol not in model.species
                    or symbol in seen
                    or symbol in duplicate_initial_assignments
                ):
                    return False
                value = resolve_initial_event_value(symbol)
                if value is None or not math.isfinite(value):
                    return False
                seen.add(symbol)
            return True

        def resolve_quadratic_rate_rule_event_rate(
            identifier: str,
            event_context: SBMLEvent,
            state_values: Optional[Mapping[str, float]],
        ) -> Optional[Tuple[float, float, float, float]]:
            """Resolve a rank-one quadratic system expressed as parameter rate rules."""
            if (
                model.species
                or model.reactions
                or model.initial_assignments
                or any(str(event.priority or "").strip() for event in model.events)
            ):
                return None
            rules: Dict[str, object] = {}
            names: Dict[str, str] = {}
            for rule in model.rules:
                variable = str(rule.variable or "")
                normalized = standardize_name(variable)
                parameter = model.parameters.get(variable)
                if (
                    rule.type != "rate"
                    or parameter is None
                    or parameter.constant
                    or not variable
                    or normalized in rules
                ):
                    return None
                rules[normalized] = rule
                names[normalized] = variable
            if not rules or any(
                standardize_name(assignment.variable) not in rules
                for event in model.events
                for assignment in event.assignments
            ):
                return None
            target = standardize_name(identifier)
            if target not in rules:
                return None
            state_names = set(rules)
            Polynomial = Dict[Tuple[str, ...], float]

            def clean(poly: Polynomial) -> Polynomial:
                return {key: value for key, value in poly.items() if abs(value) > 1e-14}

            def add(
                left: Polynomial, right: Polynomial, sign: float = 1.0
            ) -> Polynomial:
                result = dict(left)
                for key, value in right.items():
                    result[key] = result.get(key, 0.0) + sign * value
                return clean(result)

            def multiply(left: Polynomial, right: Polynomial) -> Optional[Polynomial]:
                result: Polynomial = {}
                for left_key, left_value in left.items():
                    for right_key, right_value in right.items():
                        key = tuple(sorted(left_key + right_key))
                        if len(key) > 2:
                            return None
                        result[key] = result.get(key, 0.0) + left_value * right_value
                return clean(result)

            def parse(node: ast.AST) -> Optional[Polynomial]:
                if isinstance(node, ast.Constant) and isinstance(
                    node.value, (int, float)
                ):
                    return {(): float(node.value)}
                if isinstance(node, ast.Name):
                    symbol = standardize_name(node.id)
                    if symbol in state_names:
                        return {(symbol,): 1.0}
                    if symbol == "time" or not is_compile_time_constant(node.id):
                        return None
                    value = resolve_event_parameter(node.id)
                    return {(): float(value)} if value is not None else None
                if isinstance(node, ast.UnaryOp) and isinstance(
                    node.op, (ast.UAdd, ast.USub)
                ):
                    value = parse(node.operand)
                    if value is None:
                        return None
                    return (
                        value
                        if isinstance(node.op, ast.UAdd)
                        else {key: -part for key, part in value.items()}
                    )
                if not isinstance(node, ast.BinOp):
                    return None
                left = parse(node.left)
                right = parse(node.right)
                if left is None or right is None:
                    return None
                if isinstance(node.op, ast.Add):
                    return add(left, right)
                if isinstance(node.op, ast.Sub):
                    return add(left, right, -1.0)
                if isinstance(node.op, ast.Mult):
                    return multiply(left, right)
                if isinstance(node.op, ast.Div):
                    if set(right) - {()} or not right.get((), 0.0):
                        return None
                    return {key: value / right[()] for key, value in left.items()}
                if isinstance(node.op, ast.Pow):
                    if set(right) - {()} or right.get(()) not in (0.0, 1.0, 2.0):
                        return None
                    power = int(right[()])
                    if power == 0:
                        return {(): 1.0}
                    if power == 1:
                        return left
                    return multiply(left, left)
                return None

            vector_field: Dict[str, Polynomial] = {}
            for variable, rule in rules.items():
                expression = extend_function(
                    str(getattr(rule, "math", "") or ""),
                    {},
                    model.function_definitions,
                )
                try:
                    parsed = ast.parse(expression, mode="eval").body
                except (TypeError, ValueError, SyntaxError):
                    return None
                polynomial = parse(parsed)
                if polynomial is None:
                    return None
                vector_field[variable] = polynomial
            if not any(
                len(monomial) == 2 and abs(value) > 1e-14
                for polynomial in vector_field.values()
                for monomial, value in polynomial.items()
            ):
                return None
            target_field = vector_field[target]
            pivot = next(iter(target_field), None)
            if pivot is None or abs(target_field[pivot]) <= 1e-14:
                return None
            ratios: Dict[str, float] = {}
            for variable, polynomial in vector_field.items():
                ratio = polynomial.get(pivot, 0.0) / target_field[pivot]
                if any(
                    abs(polynomial.get(key, 0.0) - ratio * target_field.get(key, 0.0))
                    > 1e-12
                    * max(
                        1.0,
                        abs(polynomial.get(key, 0.0)),
                        abs(ratio * target_field.get(key, 0.0)),
                    )
                    for key in set(polynomial) | set(target_field)
                ):
                    return None
                ratios[variable] = ratio
            initial: Dict[str, float] = {}
            for variable, original in names.items():
                supplied = next(
                    (
                        value
                        for symbol, value in (state_values or {}).items()
                        if standardize_name(symbol) == variable
                    ),
                    None,
                )
                value = (
                    float(supplied)
                    if supplied is not None
                    else resolve_initial_event_value(original)
                )
                if value is None or not math.isfinite(float(value)):
                    return None
                initial[variable] = float(value)
            q0 = initial[target]
            affine = {
                variable: (initial[variable] - slope * q0, slope)
                for variable, slope in ratios.items()
            }

            def univariate_multiply(
                left: Tuple[float, float, float], right: Tuple[float, float, float]
            ) -> Optional[Tuple[float, float, float]]:
                if abs(left[2] * right[1] + left[1] * right[2]) > 1e-14:
                    return None
                if abs(left[2] * right[2]) > 1e-14:
                    return None
                return (
                    left[0] * right[0],
                    left[0] * right[1] + left[1] * right[0],
                    left[1] * right[1],
                )

            quadratic = linear = constant = 0.0
            for monomial, coefficient in target_field.items():
                term = (1.0, 0.0, 0.0)
                for variable in monomial:
                    factor = (affine[variable][0], affine[variable][1], 0.0)
                    term = univariate_multiply(term, factor)
                    if term is None:
                        return None
                constant += coefficient * term[0]
                linear += coefficient * term[1]
                quadratic += coefficient * term[2]
            key_prefix = quadratic_state_key(event_context, state_values)
            quadratic_rate_rule_snapshots[key_prefix] = {
                names[variable]: (names[variable], *affine[variable])
                for variable in affine
            }
            if not all(
                math.isfinite(value) for value in (q0, quadratic, linear, constant)
            ):
                return None
            return q0, quadratic, linear, constant

        def resolve_quadratic_event_rate(
            identifier: str,
            event_context: SBMLEvent,
            state_values: Optional[Mapping[str, float]] = None,
        ) -> Optional[Tuple[float, float, float, float]]:
            """Resolve a scalar quadratic ODE in its trigger-affecting network."""
            if not quadratic_species_initial_assignments_are_supported() or any(
                rule.type == "algebraic" for rule in model.rules
            ):
                return None
            compartment_names = {
                standardize_name(compartment_id)
                for compartment_id in model.compartments
            }
            if (
                model.conversion_factor
                or any(species.conversion_factor for species in model.species.values())
                or any(
                    standardize_name(assignment.variable) in compartment_names
                    for assignment in event_context.assignments
                )
            ):
                return None
            state_expression: Optional[Tuple[Tuple[str, float], ...]] = None
            target_id = next(
                (
                    sid
                    for sid in model.species
                    if standardize_name(sid) == standardize_name(identifier)
                ),
                None,
            )
            if target_id is None:
                parameter_state = resolve_quadratic_rate_rule_event_rate(
                    identifier, event_context, state_values
                )
                if parameter_state is not None:
                    return parameter_state
                difference = re.fullmatch(
                    r"\(?\s*([A-Za-z_][A-Za-z0-9_]*)\s*\)?\s*-\s*"
                    r"\(?\s*([A-Za-z_][A-Za-z0-9_]*)\s*\)?",
                    str(identifier).strip(),
                )
                if difference is None:
                    return None
                left_id, right_id = difference.groups()
                species_ids = {standardize_name(sid): sid for sid in model.species}
                left_species = species_ids.get(standardize_name(left_id))
                right_species = species_ids.get(standardize_name(right_id))
                if left_species is None or right_species is None:
                    return None
                state_expression = ((left_species, 1.0), (right_species, -1.0))
                target_id = next(
                    (
                        species_id
                        for species_id in (left_species, right_species)
                        if not model.species[species_id].constant
                        and not model.species[species_id].boundary_condition
                    ),
                    None,
                )
                if target_id is None:
                    return None
            target = model.species.get(target_id) if target_id else None
            if target is None or target.constant or target.boundary_condition:
                return None
            target_compartment = model.compartments.get(target.compartment or "")
            if not target.has_only_substance_units and (
                target_compartment is None
                or not target_compartment.constant
                or target_compartment.size <= 0
            ):
                return None
            target_units = (
                1.0
                if target.has_only_substance_units
                else 1.0 / float(target_compartment.size)
            )

            def initial_value(symbol: str) -> Optional[float]:
                for state_symbol, state_value in (state_values or {}).items():
                    if standardize_name(state_symbol) == standardize_name(symbol):
                        return float(state_value)
                return resolve_initial_event_value(symbol)

            coordinate_initial = initial_value(target_id)
            if coordinate_initial is None or not math.isfinite(coordinate_initial):
                return None

            dynamic_species = {
                sid: species
                for sid, species in model.species.items()
                if not species.constant and not species.boundary_condition
            }
            reaction_vectors: List[Tuple[object, Dict[str, float], set[str]]] = []
            for reaction in model.reactions.values():
                vector = {sid: 0.0 for sid in dynamic_species}
                variable_stoichiometry_species: set[str] = set()
                for sign, side in (
                    (-1.0, reaction.reactants),
                    (1.0, reaction.products),
                ):
                    for reference in side:
                        if reference.variable_stoichiometry:
                            if reference.species in dynamic_species:
                                variable_stoichiometry_species.add(reference.species)
                            continue
                        if reference.species in vector:
                            vector[reference.species] += sign * float(
                                reference.stoichiometry
                            )
                if any(abs(value) > 1e-14 for value in vector.values()) or (
                    variable_stoichiometry_species
                ):
                    reaction_vectors.append(
                        (reaction, vector, variable_stoichiometry_species)
                    )

            # Scope rank-one trajectory analysis to the stoichiometric
            # component that contains the trigger coordinate. Reactions in a
            # disjoint component cannot change its autonomous trajectory.
            active_dynamic_species = {target_id}
            if state_expression is not None:
                active_dynamic_species.update(
                    species_id
                    for species_id, _multiplier in state_expression
                    if species_id in dynamic_species
                )
            changed = True
            while changed:
                changed = False
                for (
                    _reaction,
                    vector,
                    variable_stoichiometry_species,
                ) in reaction_vectors:
                    changed_species = {
                        sid for sid, value in vector.items() if abs(value) > 1e-14
                    }
                    changed_species.update(variable_stoichiometry_species)
                    if active_dynamic_species & changed_species:
                        new_species = changed_species - active_dynamic_species
                        if new_species:
                            active_dynamic_species.update(new_species)
                            changed = True
            reaction_vectors = [
                item
                for item in reaction_vectors
                if active_dynamic_species
                & (
                    {sid for sid, value in item[1].items() if abs(value) > 1e-14}
                    | item[2]
                )
            ]
            rule_targets = {
                standardize_name(rule.variable) for rule in model.rules if rule.variable
            }

            def referenced_symbols(expression: str) -> set[str]:
                expanded = extend_function(
                    str(expression or ""), {}, model.function_definitions
                )
                return {
                    standardize_name(symbol)
                    for symbol in re.findall(r"[A-Za-z_][A-Za-z0-9_]*", expanded)
                }

            # Only reactions that change the trigger coordinate determine its
            # scalar trajectory. Other reactions may share downstream species,
            # but can be excluded only when they do not change any species read
            # by the trigger or a trigger-affecting reaction rate.
            target_reaction_vectors = [
                item
                for item in reaction_vectors
                if abs(item[1].get(target_id, 0.0)) > 1e-14
            ]
            if not target_reaction_vectors:
                return None
            target_reaction_ids = {id(item[0]) for item in target_reaction_vectors}
            target_rate_symbols = referenced_symbols(event_context.trigger)
            for reaction, _vector, _variable_stoichiometry in target_reaction_vectors:
                kinetic_law = reaction.kinetic_law
                rate_expression = str(
                    getattr(kinetic_law, "math", "")
                    or (kinetic_law.get("math", "") if kinetic_law else "")
                    or ""
                )
                target_rate_symbols.update(referenced_symbols(rate_expression))
            dynamic_species_names = {
                standardize_name(species_id): species_id
                for species_id in dynamic_species
            }
            target_rate_species = {
                dynamic_species_names[name]
                for name in target_rate_symbols
                if name in dynamic_species_names
            }
            independently_changed_species = {
                species_id
                for reaction, vector, variable_stoichiometry_species in reaction_vectors
                if id(reaction) not in target_reaction_ids
                for species_id in (
                    {sid for sid, value in vector.items() if abs(value) > 1e-14}
                    | variable_stoichiometry_species
                )
            }
            if target_rate_species & independently_changed_species:
                return None
            # Excluded species cannot be reconstructed from the scalar
            # coordinate, so do not expose them as event-time snapshots.
            proven_dynamic_species = (
                active_dynamic_species - independently_changed_species
            )
            active_species_names = {
                standardize_name(species_id) for species_id in proven_dynamic_species
            }
            snapshot_species_names = {
                standardize_name(species_id)
                for species_id, species in model.species.items()
                if species_id in proven_dynamic_species
                or species.constant
                or species.boundary_condition
            }
            active_compartment_names = {
                standardize_name(model.species[species_id].compartment)
                for species_id in proven_dynamic_species
                if model.species[species_id].compartment
            }
            if rule_targets & (active_species_names | active_compartment_names):
                return None
            active_expression_symbols = set(target_rate_symbols)
            if rule_targets & active_expression_symbols:
                return None
            for reaction, _vector, _variable_stoichiometry in target_reaction_vectors:
                kinetic_law = reaction.kinetic_law
                rate_expression = str(
                    getattr(kinetic_law, "math", "")
                    or (kinetic_law.get("math", "") if kinetic_law else "")
                    or ""
                )
                rate_symbols = referenced_symbols(rate_expression)
                if rule_targets & rate_symbols:
                    return None
                active_expression_symbols.update(rate_symbols)
            active_expression_symbols.update(active_species_names)
            active_expression_symbols.update(active_compartment_names)
            # A cross-event write may be analyzed only when the caller supplies
            # the current value of every overlapping species in the trajectory
            # snapshot. The joint scheduler proves the shared component first.
            other_event_targets = {
                standardize_name(assignment.variable)
                for other_event in model.events
                if other_event is not event_context
                for assignment in other_event.assignments
            }
            relevant_other_event_targets = (
                active_expression_symbols & other_event_targets
            )
            if relevant_other_event_targets:
                supplied_state_symbols = {
                    standardize_name(symbol) for symbol in (state_values or {})
                }
                if (
                    state_values is None
                    or not relevant_other_event_targets.issubset(snapshot_species_names)
                    or not relevant_other_event_targets.issubset(supplied_state_symbols)
                ):
                    return None
            if any(
                reaction.fast or reaction.conversion_factor or variable_stoichiometry
                for reaction, _vector, variable_stoichiometry in target_reaction_vectors
            ):
                return None
            base_vector = next(
                (
                    vector
                    for _reaction, vector, _variable_stoichiometry in target_reaction_vectors
                    if abs(vector.get(target_id, 0.0)) > 1e-14
                ),
                None,
            )
            if base_vector is None:
                return None
            target_stoich = base_vector[target_id]
            for _reaction, vector, _variable_stoichiometry in target_reaction_vectors:
                ratio = vector[target_id] / target_stoich
                if any(
                    abs(vector.get(sid, 0.0) - ratio * base_vector[sid])
                    > 1e-12
                    * max(
                        1.0,
                        abs(vector.get(sid, 0.0)),
                        abs(ratio * base_vector[sid]),
                    )
                    for sid in active_dynamic_species
                ):
                    return None

            species_polynomials: Dict[str, Tuple[float, float]] = {}
            for sid, species in model.species.items():
                if sid in dynamic_species and sid not in proven_dynamic_species:
                    continue
                state_initial = initial_value(sid)
                if state_initial is None or not math.isfinite(state_initial):
                    return None
                slope = 0.0
                if sid in dynamic_species:
                    compartment = model.compartments.get(species.compartment or "")
                    if not species.has_only_substance_units and (
                        compartment is None
                        or not compartment.constant
                        or compartment.size <= 0
                    ):
                        return None
                    units = (
                        1.0
                        if species.has_only_substance_units
                        else 1.0 / float(compartment.size)
                    )
                    slope = (
                        base_vector.get(sid, 0.0)
                        * units
                        / (target_stoich * target_units)
                    )
                species_polynomials[standardize_name(sid)] = (
                    float(state_initial) - slope * float(coordinate_initial),
                    slope,
                )

            assigned_here = {
                standardize_name(assignment.variable)
                for assignment in event_context.assignments
            }

            def rate_polynomial(
                node: ast.AST, local_values: Mapping[str, float]
            ) -> Optional[Tuple[float, float, float]]:
                if isinstance(node, ast.Constant) and isinstance(
                    node.value, (int, float)
                ):
                    return (0.0, 0.0, float(node.value))
                if isinstance(node, ast.Name):
                    symbol = standardize_name(node.id)
                    if symbol in species_polynomials:
                        offset, slope = species_polynomials[symbol]
                        return (0.0, slope, offset)
                    if symbol in local_values:
                        return (0.0, 0.0, float(local_values[symbol]))
                    if is_compile_time_constant(node.id):
                        value = resolve_event_parameter(node.id)
                    elif symbol in assigned_here:
                        if any(
                            assignment.variable == node.id
                            for event in model.events
                            if event is not event_context
                            for assignment in event.assignments
                        ):
                            return None
                        value = resolve_event_parameter(node.id)
                    else:
                        value = None
                    return (0.0, 0.0, float(value)) if value is not None else None
                if isinstance(node, ast.UnaryOp) and isinstance(
                    node.op, (ast.UAdd, ast.USub)
                ):
                    value = rate_polynomial(node.operand, local_values)
                    if value is None:
                        return None
                    sign = -1.0 if isinstance(node.op, ast.USub) else 1.0
                    return tuple(sign * part for part in value)
                if not isinstance(node, ast.BinOp):
                    return None
                left = rate_polynomial(node.left, local_values)
                right = rate_polynomial(node.right, local_values)
                if left is None or right is None:
                    return None
                if isinstance(node.op, (ast.Add, ast.Sub)):
                    sign = -1.0 if isinstance(node.op, ast.Sub) else 1.0
                    return tuple(a + sign * b for a, b in zip(left, right))
                if isinstance(node.op, ast.Mult):
                    degree_three = left[0] * right[1] + left[1] * right[0]
                    degree_four = left[0] * right[0]
                    if abs(degree_three) > 1e-12 or abs(degree_four) > 1e-12:
                        return None
                    return (
                        left[0] * right[2] + left[1] * right[1] + left[2] * right[0],
                        left[1] * right[2] + left[2] * right[1],
                        left[2] * right[2],
                    )
                if isinstance(node.op, ast.Div):
                    if abs(right[0]) > 1e-14 or abs(right[1]) > 1e-14 or right[2] == 0:
                        return None
                    return tuple(value / right[2] for value in left)
                if isinstance(node.op, ast.Pow):
                    if any(abs(value) > 1e-14 for value in right[:2]):
                        return None
                    power = right[2]
                    if power not in (0, 1, 2):
                        return None
                    if power == 0:
                        return (0.0, 0.0, 1.0)
                    if power == 1:
                        return left
                    return rate_polynomial(
                        ast.BinOp(left=node.left, op=ast.Mult(), right=node.left),
                        local_values,
                    )
                return None

            flux_coefficients = (0.0, 0.0, 0.0)
            for reaction, vector, _variable_stoichiometry in target_reaction_vectors:
                net_target = vector.get(target_id, 0.0)
                if abs(net_target) <= 1e-14:
                    continue
                kinetic_law = reaction.kinetic_law
                expression = str(
                    getattr(kinetic_law, "math", "")
                    or (
                        kinetic_law.get("math", "")
                        if isinstance(kinetic_law, Mapping)
                        else ""
                    )
                    or ""
                ).strip()
                if not expression:
                    return None
                expression = extend_function(expression, {}, model.function_definitions)
                try:
                    parsed = ast.parse(expression, mode="eval").body
                except (TypeError, ValueError, SyntaxError):
                    return None
                local_parameters = (
                    kinetic_law.get("localParameters", [])
                    if isinstance(kinetic_law, Mapping)
                    else getattr(kinetic_law, "local_parameters", [])
                )
                local_values: Dict[str, float] = {}
                for parameter in local_parameters or []:
                    local_id = str(
                        parameter.get("id", "")
                        if isinstance(parameter, Mapping)
                        else getattr(parameter, "id", "")
                    )
                    raw_value = (
                        parameter.get("value")
                        if isinstance(parameter, Mapping)
                        else getattr(parameter, "value", None)
                    )
                    try:
                        local_values[standardize_name(local_id)] = float(raw_value)
                    except (TypeError, ValueError):
                        return None
                polynomial = rate_polynomial(parsed, local_values)
                if polynomial is None:
                    return None
                factor = net_target * target_units
                flux_coefficients = tuple(
                    total + factor * value
                    for total, value in zip(flux_coefficients, polynomial)
                )
            quadratic, linear, constant = flux_coefficients
            initial = float(coordinate_initial)
            offset = 0.0
            state_slope = 1.0
            if state_expression is not None:
                state_slope = 0.0
                for species_id, multiplier in state_expression:
                    species_offset, species_slope = species_polynomials[
                        standardize_name(species_id)
                    ]
                    offset += multiplier * species_offset
                    state_slope += multiplier * species_slope
                initial = offset + state_slope * float(coordinate_initial)
                if abs(state_slope) <= 1e-14:
                    return (initial, 0.0, 0.0, 0.0)
                quadratic, linear, constant = (
                    quadratic / state_slope,
                    linear - 2.0 * quadratic * offset / state_slope,
                    quadratic * offset * offset / state_slope
                    - linear * offset
                    + state_slope * constant,
                )
            key_prefix = quadratic_state_key(event_context, state_values)
            quadratic_state_snapshots[
                (key_prefix[0], standardize_name(identifier), key_prefix[2])
            ] = (dict(species_polynomials), offset, state_slope)
            if not all(
                math.isfinite(value) for value in (initial, quadratic, linear, constant)
            ):
                return None
            return initial, quadratic, linear, constant

        def resolve_quadratic_event_state_values(
            identifier: str,
            value: float,
            event_context: SBMLEvent,
            state_values: Optional[Mapping[str, float]] = None,
        ) -> Optional[Mapping[str, float]]:
            key_prefix = quadratic_state_key(event_context, state_values)
            rate_rule_snapshot = quadratic_rate_rule_snapshots.get(key_prefix)
            if rate_rule_snapshot is not None:
                normalized = standardize_name(identifier)
                target = next(
                    (
                        (name, offset, slope)
                        for name, (
                            original,
                            offset,
                            slope,
                        ) in rate_rule_snapshot.items()
                        if standardize_name(original) == normalized
                    ),
                    None,
                )
                if (
                    target is None
                    or abs(target[2]) <= 1e-14
                    or not math.isfinite(value)
                ):
                    return None
                coordinate = (value - target[1]) / target[2]
                resolved = {
                    original: offset + slope * coordinate
                    for original, offset, slope in rate_rule_snapshot.values()
                }
                return (
                    resolved
                    if all(math.isfinite(x) for x in resolved.values())
                    else None
                )
            key = (key_prefix[0], standardize_name(identifier), key_prefix[2])
            snapshot = quadratic_state_snapshots.get(key)
            if snapshot is None:
                if (
                    resolve_quadratic_event_rate(
                        identifier, event_context, state_values
                    )
                    is None
                ):
                    return None
                snapshot = quadratic_state_snapshots.get(key)
            if snapshot is None:
                return None
            species_polynomials, offset, state_slope = snapshot
            if abs(state_slope) <= 1e-14 or not math.isfinite(value):
                return None
            coordinate = (value - offset) / state_slope
            values: Dict[str, float] = {}
            for species_id in model.species:
                if standardize_name(species_id) not in species_polynomials:
                    continue
                species_offset, species_slope = species_polynomials[
                    standardize_name(species_id)
                ]
                state_value = species_offset + species_slope * coordinate
                if not math.isfinite(state_value):
                    return None
                values[species_id] = state_value
            return values

        def resolve_rate_event_reset(
            identifier: str,
        ) -> Optional[Tuple[float, float]]:
            parameter = model.parameters.get(identifier)
            if parameter is None or any(
                assignment.symbol == identifier
                for assignment in model.initial_assignments
            ):
                return None
            rules = [rule for rule in model.rules if rule.variable == identifier]
            if len(rules) != 1 or rules[0].type != "rate":
                return None
            derivative = extend_function(rules[0].math, {}, model.function_definitions)

            def resolve_immutable(identifier: str) -> Optional[float]:
                if not is_compile_time_constant(identifier):
                    return None
                return resolve_event_parameter(identifier)

            slope = fold_numeric(derivative, resolve_immutable)
            initial = float(parameter.value)
            if slope is None or not math.isfinite(initial):
                return None
            return initial, slope

        def resolve_priority_assignment_value(
            identifier: str,
            time_value: float,
            event_context: SBMLEvent,
            state_values: Mapping[str, float],
            resolving: Optional[set[str]] = None,
            *,
            allow_simultaneous: bool = True,
        ) -> Optional[float]:
            """Evaluate assignment rules from proven event-time state."""
            rules = [
                rule
                for rule in model.rules
                if rule.type == "assignment"
                and rule.variable
                and standardize_name(rule.variable) == standardize_name(identifier)
            ]
            if len(rules) != 1:
                return None
            active = set(resolving or ())
            normalized = standardize_name(identifier)
            if normalized in active:
                return None
            active.add(normalized)
            expression = extend_function(rules[0].math, {}, model.function_definitions)

            def resolve_symbol(symbol: str) -> Optional[float]:
                normalized_symbol = standardize_name(symbol)
                for state_name, state_value in state_values.items():
                    if standardize_name(state_name) == normalized_symbol:
                        return float(state_value)
                assignment_rules = [
                    rule
                    for rule in model.rules
                    if rule.type == "assignment"
                    and rule.variable
                    and standardize_name(rule.variable) == normalized_symbol
                ]
                if assignment_rules:
                    return resolve_priority_assignment_value(
                        symbol,
                        time_value,
                        event_context,
                        state_values,
                        active,
                        allow_simultaneous=allow_simultaneous,
                    )
                affine = resolve_affine_event_rate(
                    symbol,
                    event_context,
                    ignore_simultaneous=allow_simultaneous,
                )
                if affine is not None:
                    return affine[0] + affine[1] * time_value
                exponential = resolve_exponential_event_rate(symbol, event_context)
                if exponential is not None:
                    try:
                        return exponential[0] * math.exp(exponential[1] * time_value)
                    except OverflowError:
                        return None
                if is_compile_time_constant(symbol):
                    return resolve_event_parameter(symbol)
                constant = resolve_constant(symbol)
                return constant

            value = fold_numeric(expression, resolve_symbol)
            return value if value is not None and math.isfinite(value) else None

        def resolve_priority_initial_parameter_value(
            identifier: str,
        ) -> Optional[float]:
            if identifier not in model.parameters or any(
                rule.variable
                and standardize_name(rule.variable) == standardize_name(identifier)
                for rule in model.rules
            ):
                return None
            return resolve_event_parameter(identifier)

        def resolve_event_reaction_rate(
            identifier: str,
            event_context: SBMLEvent,
            *,
            priority_state: bool = False,
            state_values: Optional[Mapping[str, float]] = None,
        ) -> Optional[float]:
            reaction = next(
                (
                    value
                    for key, value in model.reactions.items()
                    if standardize_name(str(key)) == standardize_name(identifier)
                    or standardize_name(str(getattr(value, "id", "")))
                    == standardize_name(identifier)
                ),
                None,
            )
            if reaction is None:
                return None
            kinetic_law = reaction.kinetic_law
            expression = str(
                getattr(kinetic_law, "math", "")
                or (
                    kinetic_law.get("math", "")
                    if isinstance(kinetic_law, Mapping)
                    else ""
                )
                or ""
            ).strip()
            if not expression:
                return None
            expression = extend_function(expression, {}, model.function_definitions)
            local_parameters = (
                kinetic_law.get("localParameters", [])
                if isinstance(kinetic_law, Mapping)
                else getattr(kinetic_law, "local_parameters", [])
            )
            local_values: Dict[str, float] = {}
            for local in local_parameters or []:
                local_id = str(
                    local.get("id", "")
                    if isinstance(local, Mapping)
                    else getattr(local, "id", "")
                )
                raw_value = (
                    local.get("value")
                    if isinstance(local, Mapping)
                    else getattr(local, "value", None)
                )
                try:
                    local_values[standardize_name(local_id)] = float(raw_value)
                except (TypeError, ValueError):
                    return None

            assigned_here = {
                standardize_name(assignment.variable)
                for assignment in event_context.assignments
            }

            def resolve_rate_symbol(symbol: str) -> Optional[float]:
                normalized = standardize_name(symbol)
                simultaneous_priority_group = priority_state and all(
                    other_event.trigger.strip() == event_context.trigger.strip()
                    and str(other_event.delay or "").strip()
                    == str(event_context.delay or "").strip()
                    for other_event in model.events
                    if other_event is not event_context
                    and any(
                        standardize_name(assignment.variable) == normalized
                        for assignment in other_event.assignments
                    )
                )
                if normalized in local_values:
                    return local_values[normalized]
                if state_values is not None:
                    for state_name, state_value in state_values.items():
                        if standardize_name(state_name) == normalized:
                            return float(state_value)
                if is_compile_time_constant(symbol):
                    return resolve_event_parameter(symbol)
                parameter = next(
                    (
                        value
                        for key, value in model.parameters.items()
                        if standardize_name(key) == normalized
                    ),
                    None,
                )
                if parameter is None or (
                    normalized not in assigned_here and not simultaneous_priority_group
                ):
                    return None
                if (
                    any(
                        standardize_name(rule.variable) == normalized
                        for rule in model.rules
                    )
                    or any(
                        standardize_name(assignment.symbol) == normalized
                        for assignment in model.initial_assignments
                    )
                    or any(
                        standardize_name(assignment.variable) == normalized
                        for other_event in model.events
                        if other_event is not event_context
                        and not simultaneous_priority_group
                        for assignment in other_event.assignments
                    )
                ):
                    return None
                return resolve_event_parameter(symbol)

            value = fold_numeric(expression, resolve_rate_symbol)
            return value if value is not None and math.isfinite(value) else None

        def resolve_sinusoidal_constant(identifier: str) -> Optional[float]:
            if not is_compile_time_constant(identifier):
                return None
            return resolve_event_parameter(identifier)

        def resolve_affine_parameter_rate_rules() -> Optional[Dict[str, float]]:
            if not model.rules:
                return {}
            if model.species or model.reactions or model.initial_assignments:
                return None
            rate_rules: Dict[str, object] = {}
            for rule in model.rules:
                variable = str(rule.variable or "")
                normalized = standardize_name(variable)
                if (
                    rule.type != "rate"
                    or variable not in model.parameters
                    or not variable
                    or model.parameters[variable].constant
                    or normalized in rate_rules
                ):
                    return None
                rate_rules[normalized] = rule
            rate_targets = set(rate_rules)
            event_targets = {
                standardize_name(assignment.variable)
                for event in model.events
                for assignment in event.assignments
            }
            if rate_targets & event_targets:
                return None
            slopes: Dict[str, float] = {}
            for normalized, rule in rate_rules.items():
                expression = extend_function(
                    str(getattr(rule, "math", "") or ""),
                    {},
                    model.function_definitions,
                )
                try:
                    parsed = ast.parse(expression, mode="eval")
                except (TypeError, ValueError, SyntaxError):
                    return None
                dependencies = {
                    standardize_name(node.id)
                    for node in ast.walk(parsed)
                    if isinstance(node, ast.Name)
                }
                if (
                    dependencies & (rate_targets | event_targets)
                    or "time" in dependencies
                ):
                    return None
                slope = fold_numeric(expression, resolve_event_parameter)
                if slope is None or not math.isfinite(slope):
                    return None
                variable = next(
                    identifier
                    for identifier in model.parameters
                    if standardize_name(identifier) == normalized
                )
                slopes[variable] = float(slope)
            return slopes

        event_translation_events = [
            event for event in model.events if str(event.trigger or "").strip()
        ]
        event_translation_events = expand_cosh_assignment_rule_events(
            event_translation_events,
            model.rules,
            resolve_constant=resolve_sinusoidal_constant,
            expand_functions=lambda expression: extend_function(
                expression, {}, model.function_definitions
            ),
        )
        event_translation_events = expand_sinusoidal_assignment_rule_events(
            event_translation_events,
            model.rules,
            t_end=effective_t_end,
            resolve_constant=resolve_sinusoidal_constant,
            expand_functions=lambda expression: extend_function(
                expression, {}, model.function_definitions
            ),
        )
        affine_parameter_rates = resolve_affine_parameter_rate_rules()
        if (
            not model.species
            and not model.reactions
            and affine_parameter_rates is not None
        ):
            lowered_static_events = expand_static_parameter_event_system(
                event_translation_events,
                t_end=effective_t_end,
                parameter_ids=list(model.parameters),
                resolve_initial=resolve_event_parameter,
                affine_rate_parameters=affine_parameter_rates,
                expand_functions=lambda expression: extend_function(
                    expression, {}, model.function_definitions
                ),
            )
            if lowered_static_events is not None:
                event_translation_events = lowered_static_events

        def _fixed_target_value(
            variable: str, event_context: Optional[SBMLEvent] = None
        ) -> Optional[float]:
            """Value of a target that cannot change before or during simulation."""
            standardized = standardize_name(variable)
            if any(
                (rule.variable and standardize_name(str(rule.variable)) == standardized)
                or rule.type == "algebraic"
                for rule in model.rules
            ):
                return None
            if any(
                standardize_name(assignment_var) == standardized
                for other_event in model.events
                if other_event is not event_context
                for assignment in other_event.assignments
                for assignment_var, _ in [_event_assignment(assignment)]
            ):
                return None
            for species in model.species.values():
                if standardize_name(species.id) != standardized:
                    continue
                if not (species.constant or species.boundary_condition):
                    return None
                if not species.has_only_substance_units and species.compartment:
                    compartment_id = species.compartment
                    compartment = model.compartments.get(compartment_id)
                    comp_std = standardize_name(compartment_id)
                    if (
                        compartment is None
                        or not compartment.constant
                        or any(
                            rule.variable
                            and standardize_name(str(rule.variable)) == comp_std
                            for rule in model.rules
                        )
                        or any(
                            standardize_name(ia.symbol) == comp_std
                            for ia in model.initial_assignments
                        )
                        or any(
                            standardize_name(a_var) == comp_std
                            for other_event in model.events
                            for a in other_event.assignments
                            for a_var, _ in [_event_assignment(a)]
                        )
                    ):
                        return None
                return resolve_initial_event_value(species.id)
            for parameter_id, parameter in model.parameters.items():
                if standardize_name(str(parameter_id)) != standardized:
                    continue
                if not parameter.constant:
                    return None
                return resolve_initial_event_value(str(parameter_id))
            return None

        def _event_is_proven_noop(event: SBMLEvent) -> bool:
            assignments = [
                _event_assignment(assignment) for assignment in event.assignments
            ]
            if not assignments:
                return False
            for variable, expression in assignments:
                fixed = _fixed_target_value(variable, event_context=event)
                if fixed is None:
                    return False
                value = fold_numeric(
                    str(expression or "").strip(),
                    lambda identifier: (
                        _numeric_value(model.parameters[identifier].value)
                        if identifier in model.parameters
                        and model.parameters[identifier].constant
                        else None
                    ),
                )
                if value is None or abs(value - fixed) > 1e-12:
                    return False
            return True

        # An event that only writes a fixed value back to a boundary/constant
        # species or a constant parameter cannot change the trajectory. Such
        # an event is certified inert rather than refused: its target has no
        # native state representation, but no execution is needed either.
        event_translation_events = [
            event
            for event in event_translation_events
            if not _event_is_proven_noop(event)
        ]

        # A pure time-window conjunction has a fixed schedule and is lowered
        # as actions; only events the native runtime can execute are routed
        # to it. This split is explicit so the two mechanisms never need to
        # order executions at the same instant.
        native_selected_events = [
            event
            for event in event_translation_events
            if _native_event_ids and str(event.id) in _native_event_ids
        ]
        scheduled_event_candidates = (
            [
                event
                for event in event_translation_events
                if str(event.id) not in (_native_event_ids or set())
            ]
            if _native_event_ids
            else event_translation_events
        )
        native_event_candidates = (
            native_selected_events
            if _native_event_ids is not None
            else event_translation_events
        )

        event_targets = {
            standardize_name(variable)
            for event in event_translation_events
            for assignment in event.assignments
            for variable, _expression in [_event_assignment(assignment)]
        }
        rule_targets = {
            standardize_name(str(rule.variable))
            for rule in model.rules
            if rule.variable
        }
        event_species_reference_targets = {
            reference.id
            for reaction in model.reactions.values()
            for reference in [*reaction.reactants, *reaction.products]
            if reference.id
            and standardize_name(reference.id) in event_targets
            and not reference.stoichiometry_math
        }
        static_event_state = (
            not model.reactions
            and not model.initial_assignments
            and not any(rule.type == "rate" for rule in model.rules)
            and not (event_targets & rule_targets)
            and (
                not model.rules
                or all(
                    parse_time_threshold(event.trigger) is not None
                    for event in event_translation_events
                )
            )
        )

        def resolve_periodic_rate_rule_expression(identifier: str) -> Optional[str]:
            matching_rules = [
                rule
                for rule in model.rules
                if rule.variable
                and standardize_name(rule.variable) == standardize_name(identifier)
            ]
            if len(matching_rules) != 1 or matching_rules[0].type != "rate":
                if matching_rules:
                    return None
            else:
                return extend_function(
                    matching_rules[0].math or "", {}, model.function_definitions
                )

            species_id = next(
                (
                    species_id
                    for species_id in model.species
                    if standardize_name(species_id) == standardize_name(identifier)
                ),
                None,
            )
            species = model.species.get(species_id) if species_id else None
            if (
                species is None
                or species.constant
                or species.boundary_condition
                or any(rule.type == "algebraic" for rule in model.rules)
                or _has_package_warning(model, "fbc")
                or any(
                    standardize_name(str(assignment.symbol))
                    == standardize_name(species_id)
                    for assignment in model.initial_assignments
                )
                or any(
                    standardize_name(str(assignment.variable))
                    == standardize_name(species_id)
                    for event in model.events
                    for assignment in event.assignments
                )
            ):
                return None

            rate_terms = []
            affects_species = False
            for reaction in model.reactions.values():
                if reaction.fast or reaction.conversion_factor:
                    if any(
                        reference.species == species_id
                        for reference in [*reaction.reactants, *reaction.products]
                    ):
                        return None
                net_terms = []
                for sign, references in (
                    (-1.0, reaction.reactants),
                    (1.0, reaction.products),
                ):
                    for reference in references:
                        if reference.species != species_id:
                            continue
                        affects_species = True
                        if reference.variable_stoichiometry:
                            coefficient = (
                                str(reference.stoichiometry_math or "").strip()
                                or str(reference.id or "").strip()
                            )
                            if not coefficient:
                                return None
                        else:
                            numeric_coefficient = _numeric_value(
                                reference.stoichiometry
                            )
                            if numeric_coefficient is None or not math.isfinite(
                                numeric_coefficient
                            ):
                                return None
                            coefficient = repr(float(numeric_coefficient))
                        net_terms.append(f"({sign!r} * ({coefficient}))")

                if not net_terms:
                    continue
                kinetic_law = reaction.kinetic_law
                kinetic_expression = str(
                    getattr(kinetic_law, "math", "")
                    or (
                        kinetic_law.get("math", "")
                        if isinstance(kinetic_law, Mapping)
                        else ""
                    )
                    or ""
                ).strip()
                if not kinetic_expression:
                    return None
                kinetic_expression = extend_function(
                    kinetic_expression, {}, model.function_definitions
                )
                local_parameters = (
                    kinetic_law.get("localParameters", [])
                    if isinstance(kinetic_law, Mapping)
                    else getattr(kinetic_law, "local_parameters", [])
                )
                for parameter in local_parameters or []:
                    parameter_id = getattr(parameter, "id", None)
                    parameter_value = getattr(parameter, "value", None)
                    if isinstance(parameter, Mapping):
                        parameter_id = parameter.get("id", parameter_id)
                        parameter_value = parameter.get("value", parameter_value)
                    if parameter_id and parameter_value is not None:
                        numeric_parameter_value = _numeric_value(parameter_value)
                        if numeric_parameter_value is None or not math.isfinite(
                            numeric_parameter_value
                        ):
                            return None
                        kinetic_expression = re.sub(
                            rf"(?<![A-Za-z0-9_]){re.escape(str(parameter_id))}(?![A-Za-z0-9_])",
                            repr(float(numeric_parameter_value)),
                            kinetic_expression,
                        )
                net_coefficient = " + ".join(net_terms)
                rate_terms.append(f"(({net_coefficient}) * ({kinetic_expression}))")

            if not affects_species:
                return None
            expression = " + ".join(rate_terms) or "0"
            if species.conversion_factor or model.conversion_factor:
                return None
            if not species.has_only_substance_units:
                compartment = model.compartments.get(species.compartment or "")
                compartment_size = (
                    _numeric_value(compartment.size)
                    if compartment is not None
                    else None
                )
                if (
                    compartment is None
                    or not compartment.constant
                    or compartment_size is None
                    or not math.isfinite(compartment_size)
                    or compartment_size == 0
                    or any(
                        rule.variable
                        and standardize_name(rule.variable)
                        == standardize_name(species.compartment or "")
                        for rule in model.rules
                    )
                    or any(
                        standardize_name(assignment.variable)
                        == standardize_name(species.compartment or "")
                        for event in model.events
                        for assignment in event.assignments
                    )
                ):
                    return None
                expression = f"({expression}) / ({float(compartment_size)!r})"
            return expression

        def resolve_species_concentration_volume(
            species_id: str, event_context: SBMLEvent, time: float
        ) -> Optional[float]:
            """Return the compartment volume in effect before an event fires.

            SBML Level 3 Version 2 Core Sec. 4.6 relates a species' amount to
            its concentration through the size of the species' compartment.
            An event assignment to a species whose symbol denotes a
            concentration therefore sets the species' amount, and SBML
            evaluates every assignment of an event against the state before
            the event's own assignments (SBML Test Suite 01779).  The volume
            that scales the assigned concentration is the one in effect
            immediately before the event fires.
            """

            resolved_id = next(
                (
                    identifier
                    for identifier in model.species
                    if standardize_name(identifier) == standardize_name(species_id)
                ),
                None,
            )
            if resolved_id is None:
                # Synthetic state species (e.g. a rateRule parameter) carries
                # the SBML parameter's exact numeric value with no volume factor.
                return 1.0
            species = model.species[resolved_id]
            if species.has_only_substance_units or not species.compartment:
                return 1.0
            compartment_id = species.compartment
            compartment = model.compartments.get(compartment_id)
            if compartment is None or compartment.spatial_dimensions == 0:
                # A zero-dimensional compartment has unit size and its
                # species' symbol is amount-valued.
                return 1.0
            if any(
                rule.variable == compartment_id and rule.type == "assignment"
                for rule in model.rules
            ):
                # The declared size is governed by a live assignment rule.
                return None
            if any(
                assignment.variable == compartment_id
                for other_event in model.events
                if other_event is not event_context
                for assignment in other_event.assignments
            ):
                # Another event may have changed the size before this one.
                return None
            rate_rules = [
                rule
                for rule in model.rules
                if rule.variable == compartment_id and rule.type == "rate"
            ]
            if rate_rules:
                if len(rate_rules) != 1:
                    return None
                trajectory = resolve_affine_event_rate(compartment_id, event_context)
                if trajectory is None:
                    return None
                initial, slope = trajectory
                volume = initial + slope * time
            elif any(
                assignment.symbol == compartment_id
                for assignment in model.initial_assignments
            ):
                resolved_init = resolve_initial_event_value(compartment_id)
                if resolved_init is None:
                    return None
                volume = float(resolved_init)
            else:
                volume = float(compartment.size)
            if not math.isfinite(volume) or volume == 0:
                return None
            return volume

        def resolve_compartment_state_pattern(compartment_id: str) -> Optional[str]:
            """Return the state pattern carrying a rate-ruled compartment size."""

            if compartment_id not in rate_ruled_compartment_ids:
                return None
            return species_to_pattern.get(compartment_id)

        event_context = EventTranslationContext(
            resolve_species_pattern=lambda species_id: species_to_pattern.get(
                species_id
            ),
            resolve_param=resolve_event_parameter,
            seed=_requested_simulation_seed(actions),
            is_param=lambda identifier: (
                identifier in model.parameters
                or identifier in event_species_reference_targets
            ),
            is_compartment=lambda identifier: identifier in model.compartments,
            resolve_static_compartment_volume=resolve_static_compartment_volume,
            resolve_compartment_state_pattern=resolve_compartment_state_pattern,
            resolve_rate_rule_state_pattern=(
                lambda identifier: (
                    species_to_pattern.get(identifier)
                    if identifier in synthetic_rate_rule_variables
                    else None
                )
            ),
            resolve_species_concentration_volume=(resolve_species_concentration_volume),
            resolve_compartment_volume_rescales=resolve_compartment_volume_rescales,
            delayed_volume_snapshots=dict(_delayed_volume_snapshots or {}),
            or_trigger_vars=dict(_or_trigger_vars or {}),
            resolve_assignment_rule_expression=(
                lambda identifier: next(
                    (
                        extend_function(rule.math or "", {}, model.function_definitions)
                        for rule in [
                            *model.rules,
                            *_assignment_rules_for_writer(model),
                            *_lowerable_species_assignment_rules(model).values(),
                        ]
                        if getattr(rule, "type", "") == "assignment"
                        and getattr(rule, "variable", None)
                        and standardize_name(str(rule.variable))
                        == standardize_name(identifier)
                    ),
                    None,
                )
            ),
            is_algebraic_state=(
                lambda identifier: any(
                    rule.type == "algebraic"
                    and standardize_name(identifier)
                    in {
                        standardize_name(tok)
                        for tok in re.findall(
                            r"[A-Za-z_][A-Za-z0-9_]*", rule.math or ""
                        )
                    }
                    for rule in model.rules
                )
            ),
            is_compile_time_constant=is_compile_time_constant,
            unapplied_algebraic_rule=(
                any(rule.type == "algebraic" for rule in model.rules)
                and not native_dae_runtime
            ),
            resolve_constant=resolve_constant,
            expand_functions=lambda expression: extend_function(
                expression, {}, model.function_definitions
            ),
            method=(
                "ssa"
                if re.search(
                    r"simulate_ssa|method\s*=>\s*[\"']?ssa", actions or "", re.I
                )
                else "ode"
            ),
            base_t_end=effective_t_end,
            base_steps=max(1, int(n_steps)),
            horizon_specified=horizon_specified,
            resolve_initial_value=resolve_initial_event_value,
            resolve_rate_rule_expression_for_event=(
                lambda identifier, _event: resolve_periodic_rate_rule_expression(
                    identifier
                )
            ),
            resolve_first_order_cycle_event_system=(
                resolve_first_order_cycle_event_system
            ),
            resolve_first_order_transfer_event_system=(
                resolve_first_order_transfer_event_system
            ),
            resolve_first_order_chain_event_system=(
                resolve_first_order_chain_event_system
            ),
            resolve_affine_rate=resolve_affine_event_rate,
            resolve_affine_rate_for_event=lambda identifier, event: (
                resolve_affine_event_rate(identifier, event)
            ),
            resolve_affine_priority_rate=lambda identifier, event: (
                resolve_affine_event_rate(identifier, event, ignore_simultaneous=True)
            ),
            resolve_exponential_rate=resolve_exponential_event_rate,
            resolve_exponential_rate_for_event=lambda identifier, event: (
                resolve_exponential_event_rate(identifier, event)
            ),
            resolve_square_linear_rate_for_event=(resolve_square_linear_event_rate),
            resolve_species_volume_change_for_event=(
                resolve_species_volume_change_for_event
            ),
            resolve_event_volume_assignment_targets=(
                resolve_event_volume_assignment_targets
            ),
            resolve_quadratic_rate_for_event=resolve_quadratic_event_rate,
            resolve_quadratic_state_values_for_event=(
                resolve_quadratic_event_state_values
            ),
            resolve_quadratic_rate_from_state=(
                lambda identifier, event, state_values: resolve_quadratic_event_rate(
                    identifier, event, state_values
                )
            ),
            resolve_quadratic_state_values_from_state=(
                lambda identifier, value, event, state_values: resolve_quadratic_event_state_values(
                    identifier, value, event, state_values
                )
            ),
            resolve_reaction_rate_for_event=resolve_event_reaction_rate,
            resolve_priority_reaction_rate_for_event=lambda identifier, event, state: (
                resolve_event_reaction_rate(
                    identifier,
                    event,
                    priority_state=True,
                    state_values=state,
                )
            ),
            resolve_priority_assignment_value=resolve_priority_assignment_value,
            resolve_assignment_rule_value_for_event=lambda identifier, time, event, state: (
                resolve_priority_assignment_value(
                    identifier,
                    time,
                    event,
                    state,
                    allow_simultaneous=False,
                )
            ),
            resolve_priority_initial_parameter_value=(
                resolve_priority_initial_parameter_value
            ),
            resolve_rate_reset=resolve_rate_event_reset,
            static_event_state=static_event_state,
            resolve_native_state=resolve_native_state,
            resolve_native_parameter=resolve_native_parameter,
            resolve_native_assignment_function=lambda identifier: (
                (
                    standardize_name(identifier)
                    if (
                        identifier in observable_rule_variables
                        or standardize_name(identifier) in observable_rule_variables
                    )
                    else f"{standardize_name(identifier)}()"
                )
                if (
                    standardize_name(identifier)
                    in {
                        standardize_name(str(var))
                        for var in _lowerable_species_assignment_rules(model)
                    }
                    or any(
                        rule.type == "assignment"
                        and rule.variable
                        and standardize_name(str(rule.variable))
                        == standardize_name(identifier)
                        and standardize_name(str(rule.variable))
                        not in synthetic_rate_rule_variables
                        and standardize_name(str(rule.variable))
                        not in {standardize_name(str(sp_id)) for sp_id in model.species}
                        for rule in model.rules
                    )
                )
                else None
            ),
            resolve_explicit_rate_rule_expression=(
                lambda identifier: next(
                    (
                        extend_function(rule.math or "", {}, model.function_definitions)
                        for rule in model.rules
                        if rule.type == "rate"
                        and rule.variable
                        and standardize_name(str(rule.variable))
                        == standardize_name(identifier)
                    ),
                    None,
                )
            ),
            has_reactions=bool(model.reactions),
            has_reaction_reading_rate_rule=(
                bool(model.reactions)
                and bool(
                    explicit_rate_rule_ids := {
                        standardize_name(str(rule.variable))
                        for rule in model.rules
                        if rule.type == "rate"
                        and rule.variable
                        and str(rule.math or "").strip()
                        not in {"", "0", "0.0", "-0", "-0.0"}
                    }
                )
                and any(
                    (
                        {
                            standardize_name(
                                str(
                                    item
                                    if isinstance(item, str)
                                    else getattr(item, "species", "")
                                )
                            )
                            for item in (
                                list(rxn.reactants or ())
                                + list(rxn.products or ())
                                + list(rxn.modifiers or ())
                            )
                            if (
                                item
                                if isinstance(item, str)
                                else getattr(item, "species", None)
                            )
                        }
                        | {
                            standardize_name(tok)
                            for tok in re.findall(
                                r"[A-Za-z_][A-Za-z0-9_]*",
                                extend_function(
                                    str(
                                        getattr(rxn.kinetic_law, "math", None)
                                        or (
                                            rxn.kinetic_law.get("math", "")
                                            if isinstance(rxn.kinetic_law, dict)
                                            else rxn.kinetic_law or ""
                                        )
                                    ),
                                    {},
                                    model.function_definitions,
                                ),
                            )
                        }
                    )
                    & explicit_rate_rule_ids
                    for rxn in model.reactions.values()
                )
            ),
        )
        if _force_all_native_events:
            if native_dae_runtime:
                event_result = EventTranslationResult(
                    None,
                    0,
                    [
                        (event, "native event runtime")
                        for event in event_translation_events
                    ],
                )
            else:
                scheduled_result = (
                    synthesize_event_actions(scheduled_event_candidates, event_context)
                    if scheduled_event_candidates
                    else None
                )
                # Events that could not be scheduled must join the native block;
                # dropping them here would silently lose their execution.
                native_candidates = list(native_event_candidates)
                known = {id(event) for event in native_candidates}
                if scheduled_result is not None:
                    for event, _reason in scheduled_result.untranslated:
                        if id(event) not in known:
                            native_candidates.append(event)
                            known.add(id(event))
                event_result = EventTranslationResult(
                    scheduled_result.actions_block if scheduled_result else None,
                    0,
                    [(event, "native event runtime") for event in native_candidates],
                    0,
                    tuple(scheduled_result.scheduled_times) if scheduled_result else (),
                )
        elif native_dae_runtime:
            event_result = EventTranslationResult(
                None,
                0,
                [
                    (event, "event routed to native BNG3 event runtime")
                    for event in event_translation_events
                ],
            )
        else:
            event_result = synthesize_event_actions(
                scheduled_event_candidates,
                event_context,
            )
        native_event_block = None
        native_event_refusal = None
        native_event_count = 0
        if event_result.untranslated:
            native_events = [event for event, _reason in event_result.untranslated]
            native_context = event_context
            if event_result.actions_block:
                native_context = dataclasses.replace(
                    event_context,
                    scheduled_events_present=True,
                    scheduled_execution_times=tuple(event_result.scheduled_times),
                )
            native_lowering = lower_native_events(native_events, native_context)
            native_event_block = native_lowering.block
            native_event_refusal = native_lowering.reason
            if native_event_block:
                native_event_count = len(native_events)
            else:
                # A mixed scheduled/native lowering has no defined order when
                # their execution instants coincide. When every event can be
                # executed by the native runtime instead, use that single
                # mechanism: its priorities then order every execution point.
                all_native = lower_native_events(native_event_candidates, event_context)
                if all_native.block:
                    native_event_block = all_native.block
                    native_event_refusal = None
                    native_event_count = len(native_event_candidates)
                    event_result = EventTranslationResult(
                        None, 0, [], event_result.horizon_limited
                    )
            is_ode_method = str(event_context.method or "ode").lower() not in {
                "ssa",
                "stochastic",
            }
            trig_osc_specs: Dict[
                Tuple[str, str], Tuple[str, str, float, float, str, float]
            ] = {}
            if is_ode_method and _allow_event_parameter_promotion:
                for ev_idx, event in enumerate(event_translation_events):
                    parsed_trig = extract_periodic_trig_trigger(
                        getattr(event, "trigger", None), event_context
                    )
                    if parsed_trig is None:
                        continue
                    ev_key = (str(event.id or ""), str(event.trigger or ""))
                    if ev_key in trig_osc_specs:
                        continue
                    fn_name, omega, phase, eff_op, threshold = parsed_trig
                    trig_osc_specs[ev_key] = (
                        f"__trig_osc_{ev_idx}",
                        fn_name,
                        omega,
                        phase,
                        eff_op,
                        threshold,
                    )
            if (
                not native_event_block or trig_osc_specs
            ) and _allow_event_parameter_promotion:

                def is_promotable_symbol(identifier: str) -> bool:
                    standardized = standardize_name(identifier)
                    parameter = next(
                        (
                            value
                            for parameter_id, value in model.parameters.items()
                            if standardize_name(str(parameter_id)) == standardized
                        ),
                        None,
                    )
                    if parameter is not None:
                        if getattr(parameter, "constant", True):
                            return False
                        return not any(
                            rule.variable
                            and standardize_name(str(rule.variable)) == standardized
                            and rule.type in {"assignment", "rate"}
                            for rule in model.rules
                        )
                    compartment = next(
                        (
                            value
                            for comp_id, value in model.compartments.items()
                            if standardize_name(str(comp_id)) == standardized
                        ),
                        None,
                    )
                    if compartment is not None:
                        if (
                            getattr(compartment, "constant", True)
                            or getattr(compartment, "spatial_dimensions", 3) == 0
                        ):
                            return False
                        return not any(
                            rule.variable
                            and standardize_name(str(rule.variable)) == standardized
                            and rule.type in {"assignment", "rate"}
                            for rule in model.rules
                        )
                    species = next(
                        (
                            value
                            for sp_id, value in model.species.items()
                            if standardize_name(str(sp_id)) == standardized
                        ),
                        None,
                    )
                    if (
                        species is not None
                        and species.boundary_condition
                        and not species.constant
                    ):
                        return not any(
                            rule.variable
                            and standardize_name(str(rule.variable)) == standardized
                            and rule.type in {"assignment", "rate"}
                            for rule in model.rules
                        )
                    sr_ref = next(
                        (
                            ref
                            for rxn in model.reactions.values()
                            for ref in [*rxn.reactants, *rxn.products]
                            if ref.id
                            and standardize_name(str(ref.id)) == standardized
                            and not ref.constant
                            and not ref.stoichiometry_math
                            and (val := _numeric_value(ref.stoichiometry)) is not None
                            and math.isfinite(val)
                        ),
                        None,
                    )
                    if sr_ref is not None:
                        return not any(
                            rule.variable
                            and standardize_name(str(rule.variable)) == standardized
                            and rule.type in {"assignment", "rate"}
                            for rule in model.rules
                        )
                    return False

                assigned_parameters = {
                    str(assignment.variable)
                    for event in native_events
                    for assignment in event.assignments
                    if getattr(assignment, "variable", None)
                    and is_promotable_symbol(str(assignment.variable))
                }

                # Also promote promotable symbols assigned by sibling events
                # when a native event (or transitive cascading chain) reads
                # them in its trigger, delay, priority, or assignments.
                def _event_referenced_std(ev: SBMLEvent) -> Set[str]:
                    refs: Set[str] = set()
                    exprs = [ev.trigger, ev.delay, ev.priority]
                    for assign in ev.assignments:
                        if isinstance(assign, Mapping):
                            exprs.append(assign.get("math", ""))
                        else:
                            exprs.append(getattr(assign, "math", ""))
                    for expr in exprs:
                        if expr:
                            for tok in re.findall(
                                r"\b[A-Za-z_][A-Za-z0-9_]*\b", str(expr)
                            ):
                                refs.add(standardize_name(tok))
                    return refs

                native_referenced_std: Set[str] = set()
                for ev in native_events:
                    raw_trig_tokens = {
                        tok.lower()
                        for tok in re.findall(
                            r"\b[A-Za-z_][A-Za-z0-9_]*\b", str(ev.trigger or "")
                        )
                    }
                    if "time" not in raw_trig_tokens:
                        native_referenced_std.update(_event_referenced_std(ev))
                already_promoted_std = {
                    standardize_name(var) for var in assigned_parameters
                }
                cascading_sibling_events: List[SBMLEvent] = []
                cascading_seen_ids: Set[int] = {id(ev) for ev in native_events}
                changed = True
                while changed:
                    changed = False
                    for ev in event_translation_events:
                        if id(ev) in cascading_seen_ids:
                            continue
                        matched_vars = [
                            str(getattr(a, "variable", "") or "")
                            for a in ev.assignments
                            if getattr(a, "variable", None)
                            and standardize_name(str(a.variable))
                            in native_referenced_std
                            and standardize_name(str(a.variable))
                            not in already_promoted_std
                            and is_promotable_symbol(str(a.variable))
                        ]
                        if matched_vars:
                            assigned_parameters.update(matched_vars)
                            already_promoted_std.update(
                                standardize_name(v) for v in matched_vars
                            )
                            cascading_sibling_events.append(ev)
                            cascading_seen_ids.add(id(ev))
                            native_referenced_std.update(_event_referenced_std(ev))
                            changed = True
                # Also promote dynamic compartments assigned by sibling events
                # when a native event assigns a concentration-valued species in
                # those compartments.
                native_conc_compartments = {
                    standardize_name(str(sp.compartment))
                    for event in native_events
                    for assignment in event.assignments
                    if getattr(assignment, "variable", None)
                    and (
                        sp := next(
                            (
                                s
                                for sid, s in model.species.items()
                                if standardize_name(sid)
                                == standardize_name(str(assignment.variable))
                            ),
                            None,
                        )
                    )
                    is not None
                    and not sp.has_only_substance_units
                    and sp.compartment
                }
                if native_conc_compartments:
                    for event in event_translation_events:
                        for assignment in event.assignments:
                            var = str(getattr(assignment, "variable", "") or "")
                            if (
                                var
                                and standardize_name(var) in native_conc_compartments
                                and is_promotable_symbol(var)
                            ):
                                assigned_parameters.add(var)
                already_promoted = {
                    standardize_name(variable) for variable in promoted_event_parameters
                }
                assigned_parameters = {
                    variable
                    for variable in assigned_parameters
                    if standardize_name(variable) not in already_promoted
                }

                # Prepare execution-time volume-scaling snapshot state variables
                # for delayed useValuesFromTriggerTime="true" events assigning
                # concentration species in dynamic compartments (SBML L3V2 §4.12.5).
                assign_ruled_comp_std = {
                    standardize_name(str(rule.variable))
                    for rule in model.rules
                    if rule.type == "assignment"
                    and rule.variable
                    and not getattr(rule, "math_from_empty_boolean", False)
                    and any(
                        standardize_name(cid) == standardize_name(str(rule.variable))
                        for cid in model.compartments
                    )
                }
                dynamic_comp_std = (
                    {standardize_name(cid) for cid in rate_ruled_compartment_ids}
                    | {standardize_name(var) for var in assigned_parameters}
                    | assign_ruled_comp_std
                )
                delayed_snapshot_map: Dict[
                    Tuple[str, str, str], Tuple[str, Tuple[str, ...]]
                ] = {}
                delayed_snapshot_vars: List[str] = []
                for ev_idx, event in enumerate(event_translation_events):
                    delay_text = str(getattr(event, "delay", "") or "").strip()
                    if not delay_text:
                        continue
                    try:
                        if float(delay_text) == 0.0:
                            continue
                    except ValueError:
                        pass
                    if event.use_values_from_trigger_time is False:
                        continue
                    assigns_dynamic_conc = False
                    for assignment in event.assignments:
                        var = str(getattr(assignment, "variable", "") or "")
                        sp = next(
                            (
                                s
                                for sid, s in model.species.items()
                                if standardize_name(sid) == standardize_name(var)
                            ),
                            None,
                        )
                        if (
                            sp is not None
                            and not sp.has_only_substance_units
                            and sp.compartment
                            and standardize_name(str(sp.compartment))
                            in dynamic_comp_std
                        ):
                            comp_obj = model.compartments.get(str(sp.compartment))
                            if comp_obj is None or comp_obj.spatial_dimensions != 0:
                                assigns_dynamic_conc = True
                                break
                    if not assigns_dynamic_conc:
                        continue
                    ev_key = (
                        str(event.id or ""),
                        str(event.trigger or ""),
                        str(event.delay or ""),
                    )
                    if ev_key in delayed_snapshot_map:
                        continue
                    arm_var = f"__ev_arm_{ev_idx}"
                    snap_vars = tuple(
                        f"__ev_snap_{ev_idx}_{a_idx}"
                        for a_idx in range(len(event.assignments))
                    )
                    delayed_snapshot_map[ev_key] = (arm_var, snap_vars)
                    delayed_snapshot_vars.append(arm_var)
                    delayed_snapshot_vars.extend(snap_vars)

                or_trigger_map: Dict[Tuple[str, str], Tuple[str, Tuple[str, ...]]] = {}
                or_trigger_vars: List[str] = []
                for ev_idx, event in enumerate(event_translation_events):
                    disj_parsed = parse_disjunctive_trigger_ast(
                        getattr(event, "trigger", None), event_context
                    )
                    if disj_parsed is None:
                        continue
                    leaves, _ = disj_parsed
                    ev_key = (str(event.id or ""), str(event.trigger or ""))
                    if ev_key in or_trigger_map:
                        continue
                    gate_var = f"__or_gate_{ev_idx}"
                    leaf_vars = tuple(
                        f"__or_p_{ev_idx}_{m}" for m in range(len(leaves))
                    )
                    or_trigger_map[ev_key] = (gate_var, leaf_vars)
                    or_trigger_vars.append(gate_var)
                    or_trigger_vars.extend(leaf_vars)

                trig_osc_vars = [spec[0] for spec in trig_osc_specs.values()]
                if (
                    assigned_parameters
                    or delayed_snapshot_vars
                    or or_trigger_vars
                    or trig_osc_vars
                ):
                    promoted_model = copy.deepcopy(model)
                    promoted_model.import_warnings = import_warnings_before_generation
                    for (ev_id, ev_trig), (
                        osc_var,
                        fn_name,
                        omega,
                        phase,
                        eff_op,
                        threshold,
                    ) in trig_osc_specs.items():
                        init_val = (
                            math.sin(phase) + 2.0
                            if fn_name == "sin"
                            else math.cos(phase) + 2.0
                        )
                        rate_math = (
                            f"({omega!r}) * cos(({omega!r}) * time + ({phase!r}))"
                            if fn_name == "sin"
                            else f"({-omega!r}) * sin(({omega!r}) * time + ({phase!r}))"
                        )
                        if osc_var not in promoted_model.parameters:
                            promoted_model.parameters[osc_var] = SBMLParameter(
                                id=osc_var,
                                value=init_val,
                                constant=False,
                                value_set=True,
                            )
                        promoted_model.rules.append(
                            SBMLRule(type="rate", variable=osc_var, math=rate_math)
                        )
                        for prom_ev in promoted_model.events:
                            if (
                                str(prom_ev.id or ""),
                                str(prom_ev.trigger or ""),
                            ) == (ev_id, ev_trig):
                                prom_ev.trigger = (
                                    f"{eff_op}({osc_var}, {threshold + 2.0!r})"
                                )
                    for variable in sorted(assigned_parameters):
                        var_std = standardize_name(variable)
                        if (
                            variable not in promoted_model.parameters
                            and variable not in promoted_model.species
                            and variable not in promoted_model.compartments
                        ):
                            sr_ref = next(
                                (
                                    ref
                                    for rxn in promoted_model.reactions.values()
                                    for ref in [*rxn.reactants, *rxn.products]
                                    if ref.id
                                    and standardize_name(str(ref.id)) == var_std
                                ),
                                None,
                            )
                            if sr_ref is not None:
                                sr_val = _numeric_value(sr_ref.stoichiometry)
                                promoted_model.parameters[variable] = SBMLParameter(
                                    id=variable,
                                    value=float(sr_val) if sr_val is not None else 1.0,
                                    constant=False,
                                    value_set=True,
                                )
                        canonical_var = next(
                            (
                                sid
                                for sid in promoted_model.species
                                if standardize_name(sid) == var_std
                            ),
                            variable,
                        )
                        promoted_model.rules.append(
                            SBMLRule(type="rate", variable=canonical_var, math="0")
                        )
                    for snap_var in [*delayed_snapshot_vars, *or_trigger_vars]:
                        if snap_var not in promoted_model.parameters:
                            promoted_model.parameters[snap_var] = SBMLParameter(
                                id=snap_var,
                                value=0.0,
                                constant=False,
                                value_set=True,
                            )
                        promoted_model.rules.append(
                            SBMLRule(type="rate", variable=snap_var, math="0")
                        )
                    promoted_comp_std = {
                        standardize_name(var)
                        for var in assigned_parameters
                        if standardize_name(var) in native_conc_compartments
                    }
                    promotion_native_events = list(native_events)
                    known_native_ids = {id(ev) for ev in promotion_native_events}
                    for ev in cascading_sibling_events:
                        if id(ev) not in known_native_ids:
                            promotion_native_events.append(ev)
                            known_native_ids.add(id(ev))
                    for ev in event_translation_events:
                        if id(ev) in known_native_ids:
                            continue
                        if any(
                            standardize_name(str(getattr(a, "variable", "") or ""))
                            in promoted_comp_std
                            for a in ev.assignments
                        ):
                            promotion_native_events.append(ev)
                            known_native_ids.add(id(ev))
                    promoted = generate_bngl(
                        promoted_model,
                        sct,
                        molecule_types,
                        seed_species,
                        atomize=atomize,
                        actions=actions,
                        t_end=t_end,
                        n_steps=n_steps,
                        replace_loc_params=replace_loc_params,
                        _promoted_event_parameters=(
                            set(assigned_parameters)
                            | set(delayed_snapshot_vars)
                            | set(or_trigger_vars)
                            | set(trig_osc_vars)
                        ),
                        _allow_event_parameter_promotion=False,
                        native_dae_runtime=native_dae_runtime,
                        _force_all_native_events=True,
                        _native_event_ids=(
                            {str(event.id) for event in event_translation_events}
                            if native_dae_runtime
                            else _native_event_ids_for_promotion(
                                event_translation_events,
                                promotion_native_events,
                                event_context,
                            )
                        ),
                        _delayed_volume_snapshots=delayed_snapshot_map or None,
                        _or_trigger_vars=or_trigger_map or None,
                    )
                    if "begin bng3_events version 1" in promoted.bngl:
                        model.import_warnings = promoted_model.import_warnings
                        model.reaction_rate_functions = (
                            promoted_model.reaction_rate_functions
                        )
                        if comp_param_swaps:
                            swapped_bngl = promoted.bngl
                            for orig_std, (
                                temp_user,
                                comp_alias,
                            ) in comp_param_swaps.items():
                                swapped_bngl = re.sub(
                                    rf"\b{re.escape(orig_std)}\b",
                                    comp_alias,
                                    swapped_bngl,
                                )
                                swapped_bngl = swapped_bngl.replace(temp_user, orig_std)
                            caller_model.import_warnings = model.import_warnings
                            caller_model.reaction_rate_functions = (
                                model.reaction_rate_functions
                            )
                            return BNGLGenerationResult(
                                swapped_bngl,
                                promoted.observable_map,
                                promoted.warnings,
                            )
                        return promoted
        _update_event_translation_warning(
            model, event_result, native_event_block, native_event_count
        )

    if not (native_dae_runtime and getattr(model, "algebraic_rules", None)):
        pw_breakpoints = _extract_piecewise_time_breakpoints(model, model_text)
        pw_state_breakpoints = _extract_piecewise_state_breakpoints(model, model_text)
        if pw_breakpoints or pw_state_breakpoints:
            discont_param = "__pw_discont"
            existing_names = (
                {standardize_name(p) for p in model.parameters}
                | {standardize_name(s) for s in model.species}
                | {standardize_name(c) for c in model.compartments}
            )
            while discont_param in existing_names:
                discont_param += "_"
            if re.search(r"(?im)^end parameters\s*$", model_text):
                model_text = re.sub(
                    r"(?im)^(end parameters\s*)$",
                    f"  {discont_param} 0\n\\1",
                    model_text,
                    count=1,
                )
            else:
                model_text = re.sub(
                    r"(?im)^(begin model\s*)$",
                    f"\\1\n\nbegin parameters\n  {discont_param} 0\nend parameters",
                    model_text,
                    count=1,
                )
            bp_blocks = []
            bp_val = 1
            for bp_idx, t_bp in enumerate(pw_breakpoints, 1):
                bp_blocks.append(
                    f'  event "__pw_bp_{bp_idx}"\n'
                    f"    trigger: time >= {_number(t_bp)}\n"
                    f"    initial_value: true\n"
                    f"    persistent: true\n"
                    f"    use_values_from_trigger_time: true\n"
                    f"    assignment: {discont_param} = {bp_val}\n"
                    f"  end event"
                )
                bp_val += 1
            for s_idx, (lhs_surf, rhs_surf) in enumerate(pw_state_breakpoints, 1):
                for suffix, cmp_op in (("hi", ">"), ("lo", "<")):
                    bp_blocks.append(
                        f'  event "__pw_bp_s_{s_idx}_{suffix}"\n'
                        f"    trigger: ({lhs_surf}) {cmp_op} ({rhs_surf})\n"
                        f"    initial_value: true\n"
                        f"    persistent: true\n"
                        f"    use_values_from_trigger_time: true\n"
                        f"    assignment: {discont_param} = {bp_val}\n"
                        f"  end event"
                    )
                    bp_val += 1
            bp_text = "\n".join(bp_blocks)
            if native_event_block and "end bng3_events" in str(native_event_block):
                native_event_block = str(native_event_block).replace(
                    "end bng3_events", f"{bp_text}\nend bng3_events", 1
                )
            else:
                native_event_block = (
                    f"begin bng3_events version 1\n{bp_text}\nend bng3_events"
                )

    if native_event_block:
        # The native event block belongs inside the model block: the grammar
        # only accepts an actions block after ``end model``.
        end_model = re.search(r"(?im)^end model\s*$", model_text)
        if end_model is not None:
            model_text = (
                model_text[: end_model.start()]
                + str(native_event_block)
                + "\n\n"
                + model_text[end_model.start() :]
            )

    if (
        event_result is not None
        and not native_event_block
        and (event_result.actions_block or event_result.untranslated)
    ):
        notes = ["# ==== SBML DYNAMICS NOTES ====\n"]
        if event_result.converted:
            notes.append(
                f"# {event_result.converted} time-triggered event(s) converted to scheduled actions.\n"
            )
        if event_result.untranslated:
            notes.append(
                "# Events NOT simulated (state-dependent or non-constant); listed for reference:\n"
            )
            if native_event_refusal:
                # The native runtime could have executed the events, but it
                # refuses a group whose execution order the specification
                # leaves to a random draw.
                notes.append(
                    f"#   native event runtime: {_sanitize_bngl_comment(native_event_refusal)}\n"
                )
            for event, reason in event_result.untranslated:
                label = _sanitize_bngl_comment(event.id or event.name or "event")
                notes.append(f"#   event {label}: {_sanitize_bngl_comment(reason)}\n")
                notes.append(
                    f"#     trigger: {_sanitize_bngl_comment(event.trigger or '(none)')}\n"
                )
                if event.delay:
                    notes.append(
                        f"#     delay: {_sanitize_bngl_comment(event.delay)}\n"
                    )
                if getattr(event, "priority", None):
                    notes.append(
                        f"#     priority: {_sanitize_bngl_comment(event.priority)}\n"
                    )
                for assignment in event.assignments:
                    if isinstance(assignment, Mapping):
                        variable = assignment.get("variable", "")
                        assignment_math = assignment.get("math", "")
                    else:
                        variable = assignment[0] if len(assignment) > 0 else ""
                        assignment_math = assignment[1] if len(assignment) > 1 else ""
                    notes.append(
                        f"#     assign: {_sanitize_bngl_comment(variable)} := "
                        f"{_sanitize_bngl_comment(assignment_math)}\n"
                    )
        notes.append("# ============================\n")
        model_text += "\n" + "".join(notes)

    if event_result is not None and event_result.actions_block:
        action_lines = event_result.actions_block.splitlines()
        if native_event_block:
            # simulate generates its network in memory. A .net export cannot
            # preserve native events, so mixed schedules must not request one.
            action_lines = [
                line
                for line in action_lines
                if line.strip() != "generate_network({overwrite=>1})"
            ]
        model_text += "\nbegin actions\n"
        model_text += "\n".join(
            "  " + line if line and not line.startswith("#") else line
            for line in action_lines
        )
        model_text += "\nend actions\n"
    elif actions:
        model_text += "\nbegin actions\n"
        model_text += "\n".join("  " + line for line in actions.strip().splitlines())
        model_text += "\nend actions\n"

    if model.events:
        model_text += (
            "\n" + "\n".join(_event_metadata_block(model, species_to_pattern)) + "\n"
        )

    source_metadata_block = _source_metadata_block(model)
    if source_metadata_block:
        model_text += "\n" + "\n".join(source_metadata_block) + "\n"

    # Some SBML operators are lowered by the BNGL compatibility layer (for
    # example floor -> rint/piecewise). The generated BNGL is executable, but
    # the C++ SBML writer cannot serialize these calls losslessly. Record the
    # limitation on the model so validation reports it globally rather than
    # accepting a malformed or semantically altered round trip.
    for function_name in ("gcd", "lcm", "rint", "delay", "rateOf"):
        if not re.search(
            rf"\b{re.escape(function_name)}\s*\(", model_text, re.IGNORECASE
        ):
            continue
        if any(
            f'SBML math function "{function_name}"' in str(warning.get("message"))
            for warning in model.import_warnings
        ):
            # The source-level diagnostic already reported this construct.
            continue
        dynamic_delay = (
            _model_has_dynamic_delay(model, [model_text])
            if function_name == "delay"
            else False
        )
        if function_name == "delay":
            message = _unrepresentable_math_function_message(
                function_name, dynamic_delay=dynamic_delay
            )
        else:
            message = (
                f'Generated BNGL math function "{function_name}" is not '
                "losslessly representable in the C++ SBML writer/libRoadRunner "
                f"path: {_unrepresentable_math_function_reason(function_name)}."
            )
        _record_import_warning(
            model,
            message,
            category="mathml",
            severity="info" if function_name == "delay" else "dropped",
        )

    has_multi = bool(
        model.multi_molecule_types
        or model.multi_complex_patterns
        or model.multi_seed_patterns
        or model.multi_species_patterns
        or model.multi_reaction_mappings
    )
    if model.import_warnings or has_multi:
        model_text += "\n# ==== SBML IMPORT NOTES ====\n"
        for warning in model.import_warnings:
            category = _sanitize_bngl_comment(warning.get("category", "import"))
            severity = _sanitize_bngl_comment(warning.get("severity", "info"))
            message = _sanitize_bngl_comment(warning.get("message", ""))
            count = warning.get("count", 1)
            suffix = f" (x{count})" if count and count != 1 else ""
            model_text += f"# [{severity}] {category}: {message}{suffix}\n"
        if model.multi_molecule_types and not model.multi_executable:
            model_text += "# SBML Multi molecule-type skeletons (reference only):\n"
            for molecule_type in model.multi_molecule_types:
                model_text += f"#     {_sanitize_bngl_comment(molecule_type)}\n"
        if model.multi_complex_patterns and not model.multi_executable:
            model_text += "# SBML Multi bonded complex patterns (reference only):\n"
            for pattern in model.multi_complex_patterns:
                model_text += f"#     {_sanitize_bngl_comment(pattern)}\n"
        if model.multi_seed_patterns and not model.multi_executable:
            model_text += "# SBML Multi seed patterns (reference only):\n"
            for pattern in model.multi_seed_patterns:
                model_text += f"#     {_sanitize_bngl_comment(pattern)}\n"
        if model.multi_executable:
            model_text += (
                "# SBML Multi species types, patterns, and product mappings were "
                "translated into the executable BNGL model.\n"
            )
        elif has_multi:
            model_text += (
                "# Multi structures are not yet fed into the simulated network.\n"
            )
        model_text += "# ============================\n"

    model.import_warnings = [
        coerce_import_warning(warning) for warning in model.import_warnings
    ]
    if comp_param_swaps:
        for orig_std, (temp_user, comp_alias) in comp_param_swaps.items():
            model_text = re.sub(rf"\b{re.escape(orig_std)}\b", comp_alias, model_text)
            model_text = model_text.replace(temp_user, orig_std)
    if model is not caller_model:
        caller_model.import_warnings = model.import_warnings
        caller_model.reaction_rate_functions = model.reaction_rate_functions

    warnings = [
        str(warning.get("message", ""))
        for warning in model.import_warnings
        if warning.get("message")
    ]
    return BNGLGenerationResult(model_text, observable_map, warnings)


# Preserve the TypeScript reference spelling for direct facade callers.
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

"""Static flattening for SBML Level 3 ``arrays`` Version 1 models.

SBML Level 3 ``arrays`` v1 (``http://www.sbml.org/sbml/level3/version1/arrays/version1``)
adds finite rectangular arrays to Core SBML elements via ``listOfDimensions``,
``listOfIndices``, and MathML ``<vector>`` / ``<selector>`` expressions (plus
bounded ``<sum>`` / ``<product>`` reductions).

Any valid ``arrays`` model with finite, non-negative constant integer dimensions
and statically resolvable indices has an exact Core SBML equivalent obtained by
unrolling arrayed compartments, species, parameters, initial assignments, rules,
reactions (including species references, modifiers, and local parameters),
events (including event assignments), and constraints.

This module performs that static expansion before the standard Atomizer parser
and fails closed on every invalid, ambiguous, or non-static construct.
"""

from __future__ import annotations

import copy
import itertools
import math
import re
import xml.etree.ElementTree as ET
from dataclasses import dataclass
from fractions import Fraction
from typing import Any, Dict, Iterable, List, Mapping, Optional, Sequence, Set, Tuple

ARRAYS_NAMESPACE_V1 = "http://www.sbml.org/sbml/level3/version1/arrays/version1"
MATHML_NAMESPACE = "http://www.w3.org/1998/Math/MathML"

_ARRAYS_NAMESPACE_RE = re.compile(
    r"^https?://www\.sbml\.org/sbml/level3/version\d+/arrays/version(\d+)$",
    re.IGNORECASE,
)
_CORE_NAMESPACE_RE = re.compile(
    r"^https?://www\.sbml\.org/sbml/level3/version\d+/core$",
    re.IGNORECASE,
)

# Safety cap preventing accidental memory blow-up on absurdly large dimensions.
MAX_FLATTENED_ELEMENTS = 100_000

# SBML L3 arrays v1 elements permitted to carry <arrays:listOfDimensions>.
_DIMENSIONABLE_ELEMENTS = frozenset(
    {
        "compartment",
        "species",
        "parameter",
        "initialAssignment",
        "assignmentRule",
        "rateRule",
        "algebraicRule",
        "reaction",
        "speciesReference",
        "modifierSpeciesReference",
        "localParameter",
        "event",
        "eventAssignment",
        "constraint",
    }
)

# Valid SIdRef attributes that <arrays:index arrays:referencedAttribute="...">
# may index on each Core SBML element.
_INDEXABLE_ATTRIBUTES: Dict[str, frozenset[str]] = {
    "species": frozenset({"compartment", "conversionFactor"}),
    "initialAssignment": frozenset({"symbol"}),
    "assignmentRule": frozenset({"variable"}),
    "rateRule": frozenset({"variable"}),
    "reaction": frozenset({"compartment"}),
    "speciesReference": frozenset({"species"}),
    "modifierSpeciesReference": frozenset({"species"}),
    "eventAssignment": frozenset({"variable"}),
}

_ALLOWED_DIMENSION_ATTRS = frozenset({"id", "name", "size", "arrayDimension"})
_ALLOWED_INDEX_ATTRS = frozenset({"referencedAttribute", "arrayDimension"})


class ArraysFlatteningError(ValueError):
    """Raised when an SBML ``arrays`` document cannot be statically flattened."""


@dataclass(frozen=True)
class DimensionSpec:
    """Validated ``<arrays:dimension>`` declaration."""

    id: Optional[str]
    size_ref: str
    array_dimension: int
    size: int


@dataclass(frozen=True)
class IndexSpec:
    """Validated ``<arrays:index>`` declaration."""

    referenced_attribute: str
    array_dimension: int
    math: ET.Element


@dataclass(frozen=True)
class FunctionDefSpec:
    """Pure Core ``<functionDefinition>`` usable in static index expressions."""

    params: Tuple[str, ...]
    body: ET.Element


def _local_name(tag: str) -> str:
    return tag.rsplit("}", 1)[-1]


def _namespace(tag: str) -> str:
    if tag.startswith("{") and "}" in tag:
        return tag[1:].split("}", 1)[0]
    return ""


def _is_arrays_namespace(uri: str) -> bool:
    return bool(uri and _ARRAYS_NAMESPACE_RE.match(uri))


def _arrays_version(uri: str) -> Optional[int]:
    match = _ARRAYS_NAMESPACE_RE.match(uri or "")
    return int(match.group(1)) if match else None


def _build_parent_map(root: ET.Element) -> Dict[ET.Element, ET.Element]:
    return {child: parent for parent in root.iter() for child in parent}


def _inside_opaque_core_container(
    element: ET.Element, parent_map: Mapping[ET.Element, ET.Element]
) -> bool:
    parent = parent_map.get(element)
    while parent is not None:
        ns = _namespace(str(parent.tag))
        local = _local_name(str(parent.tag))
        if local in {"annotation", "notes"} and _CORE_NAMESPACE_RE.match(ns):
            return True
        parent = parent_map.get(parent)
    return False


def _is_selector_operator(node: ET.Element) -> bool:
    local = _local_name(str(node.tag)).lower()
    if local == "selector":
        return True
    if local == "csymbol":
        text = "".join(node.itertext()).strip().lower()
        definition_url = str(node.get("definitionURL", "") or "").strip().lower()
        tail = definition_url.rstrip("/").rsplit("/", 1)[-1] if definition_url else ""
        return text == "selector" or tail == "selector"
    return False



def _parse_cn_fraction(node: ET.Element) -> Fraction:
    """Parse a MathML ``<cn>`` into an exact finite ``Fraction``."""

    num_type = str(node.get("type", "real") or "real").strip().lower()
    children = list(node)
    try:
        if num_type == "rational":
            if len(children) != 1 or _local_name(str(children[0].tag)) != "sep":
                raise ArraysFlatteningError("Malformed rational <cn> in array math.")
            num_text = (node.text or "").strip()
            den_text = (children[0].tail or "").strip()
            return Fraction(int(num_text), int(den_text))
        if num_type in {"e-notation", "enotation"}:
            if len(children) != 1 or _local_name(str(children[0].tag)) != "sep":
                raise ArraysFlatteningError("Malformed e-notation <cn> in array math.")
            mantissa = Fraction((node.text or "").strip())
            exponent = int((children[0].tail or "").strip())
            if abs(exponent) > 308:
                raise ArraysFlatteningError(
                    "e-notation exponent overflow in array math."
                )
            scale = (
                Fraction(10**exponent)
                if exponent >= 0
                else Fraction(1, 10 ** (-exponent))
            )
            return mantissa * scale
        if num_type not in {"integer", "real"} or children:
            raise ArraysFlatteningError(
                f"Unsupported <cn type={num_type!r}> in static array expression."
            )
        text = (node.text or "").strip()
        if not text:
            raise ArraysFlatteningError("Empty <cn> in static array expression.")
        # Reject NaN / Inf before Fraction conversion.
        parsed_float = float(text)
        if not math.isfinite(parsed_float):
            raise ArraysFlatteningError(
                f"Non-finite numeric literal {text!r} in static array expression."
            )
        return Fraction(text)
    except ArraysFlatteningError:
        raise
    except (ValueError, ZeroDivisionError) as exc:
        raise ArraysFlatteningError(
            f"Invalid numeric literal in static array expression: {exc}"
        ) from exc


def _eval_static_value(
    node: ET.Element,
    dim_env: Mapping[str, int],
    const_scalars: Mapping[str, Fraction],
    const_arrays: Mapping[str, Any],
    func_defs: Mapping[str, FunctionDefSpec],
    depth: int = 0,
) -> Any:
    """Evaluate a MathML node statically to ``Fraction``, ``bool``, or nested ``list``."""

    if depth > 32:
        raise ArraysFlatteningError(
            "Static array expression exceeded maximum evaluation depth."
        )
    local = _local_name(str(node.tag)).lower()
    children = list(node)

    if local in {"math", "semantics", "condition"}:
        if len(children) != 1:
            raise ArraysFlatteningError(
                f"Expected single expression inside <{local}> in static array math."
            )
        return _eval_static_value(
            children[0], dim_env, const_scalars, const_arrays, func_defs, depth + 1
        )
    if local == "cn":
        return _parse_cn_fraction(node)
    if local == "true":
        return True
    if local == "false":
        return False
    if local == "ci":
        name = "".join(node.itertext()).strip()
        if name in dim_env:
            return Fraction(dim_env[name])
        if name in const_scalars:
            return const_scalars[name]
        if name in const_arrays:
            return const_arrays[name]
        raise ArraysFlatteningError(
            f"Non-constant or unknown symbol {name!r} in static array expression."
        )
    if local == "vector":
        values = [
            _eval_static_value(
                child, dim_env, const_scalars, const_arrays, func_defs, depth + 1
            )
            for child in children
        ]
        _check_rectangular_list(values)
        return values
    if local == "piecewise":
        otherwise_node: Optional[ET.Element] = None
        for part in children:
            part_local = _local_name(str(part.tag)).lower()
            part_children = list(part)
            if part_local == "piece":
                if len(part_children) != 2:
                    raise ArraysFlatteningError("Malformed <piece> in array math.")
                val_node, cond_node = part_children
                cond_val = _eval_static_value(
                    cond_node,
                    dim_env,
                    const_scalars,
                    const_arrays,
                    func_defs,
                    depth + 1,
                )
                if not isinstance(cond_val, bool):
                    raise ArraysFlatteningError(
                        "<piece> condition must evaluate to a boolean in static array math."
                    )
                if cond_val:
                    return _eval_static_value(
                        val_node,
                        dim_env,
                        const_scalars,
                        const_arrays,
                        func_defs,
                        depth + 1,
                    )
            elif part_local == "otherwise":
                if len(part_children) != 1:
                    raise ArraysFlatteningError("Malformed <otherwise> in array math.")
                otherwise_node = part_children[0]
            else:
                raise ArraysFlatteningError(
                    f"Unexpected child <{part_local}> in <piecewise>."
                )
        if otherwise_node is None:
            raise ArraysFlatteningError(
                "No <piece> matched and no <otherwise> in static array expression."
            )
        return _eval_static_value(
            otherwise_node, dim_env, const_scalars, const_arrays, func_defs, depth + 1
        )
    if local != "apply" or not children:
        raise ArraysFlatteningError(
            f"Unsupported MathML construct <{local}> in static array expression."
        )

    op = children[0]
    op_local = _local_name(str(op.tag)).lower()
    args = children[1:]

    if _is_selector_operator(op):
        if len(args) < 2:
            raise ArraysFlatteningError(
                "MathML selector requires a target array and at least one index."
            )
        target = _eval_static_value(
            args[0], dim_env, const_scalars, const_arrays, func_defs, depth + 1
        )
        current = target
        for idx_node in args[1:]:
            if not isinstance(current, list):
                raise ArraysFlatteningError(
                    "selector applied to scalar or given too many indices."
                )
            idx_val = _eval_static_int(
                idx_node, dim_env, const_scalars, const_arrays, func_defs, depth + 1
            )
            if idx_val < 0 or idx_val >= len(current):
                raise ArraysFlatteningError(
                    f"Array selector index {idx_val} out of bounds for size {len(current)}."
                )
            current = current[idx_val]
        return current

    if op_local == "ci":
        fn_name = "".join(op.itertext()).strip()
        fn_spec = func_defs.get(fn_name)
        if fn_spec is None:
            raise ArraysFlatteningError(
                f"Unknown or unsupported function {fn_name!r} in static array expression."
            )
        if len(args) != len(fn_spec.params):
            raise ArraysFlatteningError(
                f"Function {fn_name!r} expected {len(fn_spec.params)} argument(s), "
                f"got {len(args)}."
            )
        eval_args = [
            _eval_static_value(
                arg, dim_env, const_scalars, const_arrays, func_defs, depth + 1
            )
            for arg in args
        ]
        # Bind function arguments as local scalar/array symbols.
        sub_scalars = dict(const_scalars)
        sub_arrays = dict(const_arrays)
        sub_dims = {k: v for k, v in dim_env.items() if k not in fn_spec.params}
        for param_name, val in zip(fn_spec.params, eval_args):
            if isinstance(val, list):
                sub_arrays[param_name] = val
                sub_scalars.pop(param_name, None)
            elif isinstance(val, Fraction):
                sub_scalars[param_name] = val
                sub_arrays.pop(param_name, None)
            else:
                raise ArraysFlatteningError(
                    f"Unsupported argument type passed to {fn_name!r} in static array math."
                )
        return _eval_static_value(
            fn_spec.body, sub_dims, sub_scalars, sub_arrays, func_defs, depth + 1
        )

    if op_local in {"and", "or", "implies"}:
        if op_local == "implies":
            if len(args) != 2:
                raise ArraysFlatteningError("<implies> expects 2 operands.")
            lhs = _eval_static_value(
                args[0], dim_env, const_scalars, const_arrays, func_defs, depth + 1
            )
            if not isinstance(lhs, bool):
                raise ArraysFlatteningError("<implies> requires boolean operands.")
            if not lhs:
                return True
            rhs = _eval_static_value(
                args[1], dim_env, const_scalars, const_arrays, func_defs, depth + 1
            )
            if not isinstance(rhs, bool):
                raise ArraysFlatteningError("<implies> requires boolean operands.")
            return rhs
        short_val = False if op_local == "and" else True
        for arg in args:
            val = _eval_static_value(
                arg, dim_env, const_scalars, const_arrays, func_defs, depth + 1
            )
            if not isinstance(val, bool):
                raise ArraysFlatteningError(
                    f"Operator <{op_local}> requires boolean operands."
                )
            if val is short_val:
                return short_val
        return not short_val

    eval_args = [
        _eval_static_value(
            arg, dim_env, const_scalars, const_arrays, func_defs, depth + 1
        )
        for arg in args
    ]

    def _require_nums(vals: Sequence[Any]) -> List[Fraction]:
        nums: List[Fraction] = []
        for v in vals:
            if not isinstance(v, Fraction):
                raise ArraysFlatteningError(
                    f"Operator <{op_local}> requires numeric scalar operands."
                )
            nums.append(v)
        return nums

    def _require_bools(vals: Sequence[Any]) -> List[bool]:
        bools: List[bool] = []
        for v in vals:
            if not isinstance(v, bool):
                raise ArraysFlatteningError(
                    f"Operator <{op_local}> requires boolean operands."
                )
            bools.append(v)
        return bools

    if op_local == "plus":
        return sum(_require_nums(eval_args), Fraction(0))
    if op_local == "times":
        acc = Fraction(1)
        for num in _require_nums(eval_args):
            acc *= num
        return acc
    if op_local == "minus":
        nums = _require_nums(eval_args)
        if len(nums) == 1:
            return -nums[0]
        if len(nums) == 2:
            return nums[0] - nums[1]
        raise ArraysFlatteningError("<minus> expects 1 or 2 operands.")
    if op_local == "divide":
        nums = _require_nums(eval_args)
        if len(nums) != 2:
            raise ArraysFlatteningError("<divide> expects 2 operands.")
        if nums[1] == 0:
            raise ArraysFlatteningError("Division by zero in static array expression.")
        return nums[0] / nums[1]
    if op_local == "quotient":
        nums = _require_nums(eval_args)
        if len(nums) != 2 or nums[1] == 0:
            raise ArraysFlatteningError(
                "Invalid <quotient> operands in static array expression."
            )
        return Fraction(math.trunc(nums[0] / nums[1]))
    if op_local == "rem":
        nums = _require_nums(eval_args)
        if len(nums) != 2 or nums[1] == 0:
            raise ArraysFlatteningError(
                "Invalid <rem> operands in static array expression."
            )
        return nums[0] - nums[1] * math.trunc(nums[0] / nums[1])
    if op_local == "power":
        nums = _require_nums(eval_args)
        if len(nums) != 2:
            raise ArraysFlatteningError("<power> expects 2 operands.")
        base, exp = nums
        if exp.denominator != 1:
            raise ArraysFlatteningError(
                "Non-integer exponent in static array expression."
            )
        exp_int = int(exp)
        if abs(exp_int) > 1000:
            raise ArraysFlatteningError(
                "Exponent too large in static array expression."
            )
        if exp_int < 0 and base == 0:
            raise ArraysFlatteningError("Zero to negative power in static array math.")
        return base**exp_int
    if op_local == "abs":
        nums = _require_nums(eval_args)
        if len(nums) != 1:
            raise ArraysFlatteningError("<abs> expects 1 operand.")
        return abs(nums[0])
    if op_local == "floor":
        nums = _require_nums(eval_args)
        if len(nums) != 1:
            raise ArraysFlatteningError("<floor> expects 1 operand.")
        return Fraction(math.floor(nums[0]))
    if op_local == "ceiling":
        nums = _require_nums(eval_args)
        if len(nums) != 1:
            raise ArraysFlatteningError("<ceiling> expects 1 operand.")
        return Fraction(math.ceil(nums[0]))
    if op_local == "min":
        nums = _require_nums(eval_args)
        if not nums:
            raise ArraysFlatteningError("<min> expects at least 1 operand.")
        return min(nums)
    if op_local == "max":
        nums = _require_nums(eval_args)
        if not nums:
            raise ArraysFlatteningError("<max> expects at least 1 operand.")
        return max(nums)
    if op_local == "not":
        bools = _require_bools(eval_args)
        if len(bools) != 1:
            raise ArraysFlatteningError("<not> expects 1 operand.")
        return not bools[0]
    if op_local == "xor":
        return sum(_require_bools(eval_args)) % 2 == 1
    if op_local in {"eq", "neq", "lt", "leq", "gt", "geq"}:
        if len(eval_args) < 2:
            raise ArraysFlatteningError(f"<{op_local}> expects at least 2 operands.")
        if op_local in {"eq", "neq"}:
            if all(isinstance(v, bool) for v in eval_args):
                if op_local == "neq" and len(eval_args) != 2:
                    raise ArraysFlatteningError("<neq> expects 2 operands.")
                return (
                    all(a == b for a, b in zip(eval_args, eval_args[1:]))
                    if op_local == "eq"
                    else eval_args[0] != eval_args[1]
                )
        nums = _require_nums(eval_args)
        if op_local == "neq":
            if len(nums) != 2:
                raise ArraysFlatteningError("<neq> expects 2 operands.")
            return nums[0] != nums[1]
        comparators = {
            "eq": lambda a, b: a == b,
            "lt": lambda a, b: a < b,
            "leq": lambda a, b: a <= b,
            "gt": lambda a, b: a > b,
            "geq": lambda a, b: a >= b,
        }
        cmp_fn = comparators[op_local]
        return all(cmp_fn(a, b) for a, b in zip(nums, nums[1:]))

    raise ArraysFlatteningError(
        f"Unsupported MathML operator <{op_local}> in static array expression."
    )


def _eval_static_int(
    node: ET.Element,
    dim_env: Mapping[str, int],
    const_scalars: Mapping[str, Fraction],
    const_arrays: Mapping[str, Any],
    func_defs: Mapping[str, FunctionDefSpec],
    depth: int = 0,
) -> int:
    value = _eval_static_value(
        node, dim_env, const_scalars, const_arrays, func_defs, depth
    )
    if not isinstance(value, Fraction):
        raise ArraysFlatteningError(
            "Static array index expression did not evaluate to an integer."
        )
    if value.denominator != 1:
        raise ArraysFlatteningError(
            f"Static array index expression evaluated to non-integer {float(value):g}."
        )
    return int(value.numerator)


def _native_cpp():
    from bionetgen.model import _cpp

    return _cpp


def has_arrays_constructs(sbml_string: str) -> bool:
    return bool(_native_cpp().has_arrays_constructs(str(sbml_string or "")))


def flatten_arrays_sbml(sbml_string: str) -> str:
    try:
        res = _native_cpp().flatten_arrays_sbml(str(sbml_string or ""))
        return str(res["sbml_xml"])
    except ValueError as exc:
        raise ArraysFlatteningError(str(exc)) from exc


def flatten_arrays_package(sbml_string: str) -> Tuple[str, Optional[str]]:
    """Flatten SBML Level 3 ``arrays`` constructs, returning ``(xml, failure)``."""

    res = _native_cpp().flatten_arrays_package(str(sbml_string or ""))
    return str(res["sbml_xml"]), res.get("error")


__all__ = [
    "ARRAYS_NAMESPACE_V1",
    "ArraysFlatteningError",
    "MAX_FLATTENED_ELEMENTS",
    "flatten_arrays_package",
    "flatten_arrays_sbml",
    "has_arrays_constructs",
]

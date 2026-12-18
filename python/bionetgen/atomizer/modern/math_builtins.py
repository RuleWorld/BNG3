"""Shared MathML built-in semantics for the modern SBML atomizer (C++ backed)."""

from __future__ import annotations

from dataclasses import dataclass
import math
from typing import Callable, Dict, Optional, Sequence, Tuple

from .types import _native_cpp

TRUNCATED_E = 2.71828182845905
TRUNCATED_LN10 = 2.302585092994046


def format_number(value: object) -> str:
    """Render a number as a literal that denotes exactly the same double."""

    if isinstance(value, int) and not isinstance(value, bool):
        return str(value)
    try:
        number = float(value)  # type: ignore[arg-type]
    except (OverflowError, TypeError, ValueError):
        return str(value)
    return str(_native_cpp().format_number(number))


def evaluate_real_root(degree: float, radicand: float) -> float:
    return float(_native_cpp().evaluate_real_root(float(degree), float(radicand)))


def _quotient(values: Sequence[float]) -> float:
    res = evaluate_math_builtin("quotient", values)
    if res is not None:
        return res
    if len(values) == 2 and values[1] != 0.0:
        ratio = values[0] / values[1]
        if math.isinf(ratio):
            return ratio
    raise ValueError("Invalid arguments for quotient")


@dataclass(frozen=True)
class MathBuiltin:
    """One built-in backed by the C++ MathBuiltin table."""

    name: str
    mathml: Tuple[str, ...] = ()
    formula: Optional[Callable[[Sequence[str]], str]] = None
    lower: Optional[Callable[[Sequence[str]], str]] = None
    evaluate: Optional[Callable[[Sequence[float]], float]] = None

    @property
    def lowering_names(self) -> Tuple[str, ...]:
        return (self.name,) + tuple(
            spelling for spelling in self.mathml if spelling != self.name
        )


def _make_builtin(
    name: str,
    mathml: Tuple[str, ...],
    has_lower: bool,
    has_eval: bool,
) -> MathBuiltin:
    formula_fn: Callable[[Sequence[str]], str] = lambda args, n=mathml[
        0
    ]: math_builtin_formula(n, args)
    lower_fn: Optional[Callable[[Sequence[str]], str]] = (
        (lambda args, n=name: lower_math_builtin(n, args)) if has_lower else None
    )

    def _eval_fn(vals: Sequence[float], n: str = name) -> float:
        res = evaluate_math_builtin(n, vals)
        if res is None:
            raise ValueError(f"Could not evaluate {n}")
        return res

    return MathBuiltin(
        name=name,
        mathml=mathml,
        formula=formula_fn,
        lower=lower_fn,
        evaluate=_eval_fn if has_eval else None,
    )


_BUILTIN_SPECS: Tuple[Tuple[str, Tuple[str, ...], bool, bool], ...] = (
    ("pow", ("pow",), True, True),
    ("power", ("power",), True, True),
    ("sqrt", ("sqrt",), True, True),
    ("sqr", ("sqr",), True, True),
    ("exp", ("exp",), True, True),
    ("abs", ("abs",), True, True),
    ("sec", ("sec",), True, True),
    ("csc", ("csc",), True, True),
    ("cot", ("cot",), True, True),
    ("arcsec", ("arcsec",), True, True),
    ("arccsc", ("arccsc",), True, True),
    ("arccot", ("arccot",), True, True),
    ("asinh", ("arcsinh",), True, True),
    ("acosh", ("arccosh",), True, True),
    ("atanh", ("arctanh",), True, True),
    ("arcsech", ("arcsech",), True, True),
    ("arccsch", ("arccsch",), True, True),
    ("arccoth", ("arccoth",), False, True),
    ("sech", ("sech",), True, True),
    ("csch", ("csch",), True, True),
    ("coth", ("coth",), True, True),
    ("log", ("log",), True, True),
    ("log10", ("log10",), True, True),
    ("root", ("root",), True, True),
    ("floor", ("floor",), True, True),
    ("ceil", ("ceiling",), True, True),
    ("quotient", ("quotient",), False, True),
    ("rem", ("rem", "remainder"), True, True),
    ("implies", ("implies",), False, False),
    ("ln", ("ln",), False, True),
    ("sin", ("sin",), False, True),
    ("cos", ("cos",), False, True),
    ("tan", ("tan",), False, True),
    ("asin", ("arcsin",), False, True),
    ("acos", ("arccos",), False, True),
    ("atan", ("arctan",), False, True),
    ("sinh", ("sinh",), False, True),
    ("cosh", ("cosh",), False, True),
    ("tanh", ("tanh",), False, True),
    ("factorial", ("factorial",), False, True),
)

MATH_BUILTINS: Tuple[MathBuiltin, ...] = tuple(
    _make_builtin(*spec) for spec in _BUILTIN_SPECS
)
MATH_BUILTIN_BY_NAME: Dict[str, MathBuiltin] = {
    builtin.name: builtin for builtin in MATH_BUILTINS
}
MATH_BUILTIN_BY_MATHML: Dict[str, MathBuiltin] = {
    spelling: builtin for builtin in MATH_BUILTINS for spelling in builtin.mathml
}


def math_builtin_formula(name: str, arguments: Sequence[str]) -> str:
    return str(
        _native_cpp().math_builtin_formula(str(name), [str(a) for a in arguments])
    )


def lower_math_builtin(name: str, arguments: Sequence[str]) -> str:
    return str(_native_cpp().lower_math_builtin(str(name), [str(a) for a in arguments]))


def evaluate_math_builtin(name: str, values: Sequence[float]) -> Optional[float]:
    return _native_cpp().evaluate_math_builtin(str(name), [float(v) for v in values])


__all__ = [
    "MATH_BUILTINS",
    "MATH_BUILTIN_BY_MATHML",
    "MATH_BUILTIN_BY_NAME",
    "MathBuiltin",
    "TRUNCATED_E",
    "TRUNCATED_LN10",
    "evaluate_math_builtin",
    "evaluate_real_root",
    "format_number",
    "lower_math_builtin",
    "math_builtin_formula",
]

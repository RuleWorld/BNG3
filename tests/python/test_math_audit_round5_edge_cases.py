"""Regression tests for round-5 math audit edge cases (atomizer static evaluator & helpers)."""

from __future__ import annotations

import math

import pytest

from bionetgen.atomizer.modern.helpers import comb, factorial
from bionetgen.atomizer.modern.math_builtins import evaluate_math_builtin
from bionetgen.atomizer.modern.parser import _evaluate_static_arithmetic
from bionetgen.atomizer.modern.types import SBMLFunctionDefinition


def test_static_arithmetic_neq_returns_zero_when_equal() -> None:
    assert _evaluate_static_arithmetic("neq(5, 5)", {}) == 0.0
    assert _evaluate_static_arithmetic("neq(5, 6)", {}) == 1.0
    assert _evaluate_static_arithmetic("neq(1, 2, 3)", {}) is None


def test_static_arithmetic_negative_substitutions_preserve_power_precedence() -> None:
    # Negative symbol values must not lose parentheses before '^' (-2^2 == -4 vs (-2)^2 == 4).
    assert _evaluate_static_arithmetic("x^2", {"x": -2.0}) == 4.0
    assert _evaluate_static_arithmetic("x^3", {"x": -2.0}) == -8.0
    # Non-identifier symbol key fallback path
    assert _evaluate_static_arithmetic("a.b^2", {"a.b": -3.0}) == 9.0
    # Negative builtin and user-function results must also preserve precedence before '^'.
    assert _evaluate_static_arithmetic("floor(-1.5)^2", {}) == 4.0
    fn = SBMLFunctionDefinition(id="neg", arguments=["v"], math="-v")
    assert _evaluate_static_arithmetic("neg(3)^2", {}, {"neg": fn}) == 9.0


def test_static_arithmetic_rejects_negative_base_fractional_power() -> None:
    assert _evaluate_static_arithmetic("(-2)^0.5", {}) is None
    assert _evaluate_static_arithmetic("((-2)^0.5)^2", {}) is None
    assert _evaluate_static_arithmetic("(-2)^2", {}) == 4.0


def test_helpers_factorial_rejects_non_finite() -> None:
    assert factorial(0) == 1
    assert factorial(5) == 120
    with pytest.raises(ValueError, match="finite"):
        factorial(float("inf"))
    with pytest.raises(ValueError, match="finite"):
        factorial(float("-inf"))
    with pytest.raises(ValueError, match="finite"):
        factorial(float("nan"))


def test_helpers_comb_avoids_float_overflow_and_handles_non_finite() -> None:
    assert comb(5, 2) == 10
    assert comb(5, 0) == 1
    assert comb(5, 5) == 1
    assert comb(5, -1) == 0
    assert comb(5, 6) == 0
    # Previously raised OverflowError: int too large to convert to float for n >= 171
    assert comb(171, 1) == 171
    assert comb(1000, 2) == 499500
    assert math.isnan(comb(float("nan"), 1))
    assert math.isnan(comb(5, float("inf")))


def test_helpers_factorial_non_integer_floor_and_large() -> None:
    assert factorial(3.9) == 6
    assert factorial(-5.0) == 1
    assert factorial(20) == math.factorial(20)


def test_math_builtins_enforce_exact_arity() -> None:
    # Unary builtins must reject extra arguments rather than silently ignoring them.
    assert evaluate_math_builtin("sin", [0.0, 999.0]) is None
    assert evaluate_math_builtin("abs", [-2.0, 1.0]) is None
    assert evaluate_math_builtin("exp", [1.0, 2.0]) is None
    assert evaluate_math_builtin("log10", [10.0, 2.0]) is None
    assert evaluate_math_builtin("factorial", [3.0, 4.0]) is None
    assert evaluate_math_builtin("sech", [0.0, 1.0]) is None
    assert evaluate_math_builtin("cot", [1.0, 2.0]) is None
    assert evaluate_math_builtin("coth", [1.0, 2.0]) is None
    assert evaluate_math_builtin("arccot", [1.0, 2.0]) is None
    assert _evaluate_static_arithmetic("sin(0, 999)", {}) is None

    # Binary and 1-or-2-arg builtins must reject excess arguments.
    assert evaluate_math_builtin("pow", [2.0, 3.0, 4.0]) is None
    assert evaluate_math_builtin("root", [2.0, 9.0, 1.0]) is None
    assert evaluate_math_builtin("log", [10.0, 100.0, 1.0]) is None
    # Single-argument log(x) matches its BNGL lowering ln(x).
    assert evaluate_math_builtin("log", [math.e]) == pytest.approx(1.0)


def test_math_builtins_large_hyperbolic_reciprocals_avoid_overflow() -> None:
    assert evaluate_math_builtin("coth", [800.0]) == 1.0
    assert evaluate_math_builtin("coth", [-800.0]) == -1.0
    assert evaluate_math_builtin("sech", [800.0]) == 0.0
    assert evaluate_math_builtin("sech", [-800.0]) == 0.0
    assert evaluate_math_builtin("csch", [800.0]) == 0.0
    assert evaluate_math_builtin("csch", [-800.0]) == 0.0

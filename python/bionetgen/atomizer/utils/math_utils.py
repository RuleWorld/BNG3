import math


def factorial(x):
    if isinstance(x, bool):
        raise ValueError("factorial() does not accept boolean values")
    if isinstance(x, int):
        if x < 0:
            raise ValueError("factorial() not defined for negative values")
        return math.factorial(x)
    if isinstance(x, float):
        if not math.isfinite(x) or x < 0.0 or not x.is_integer():
            raise ValueError("factorial() only accepts integral non-negative values")
        return math.factorial(int(x))
    raise TypeError(f"factorial() expected an integer, got {type(x).__name__}")


def comb(x, y, exact=True):
    if isinstance(x, bool) or isinstance(y, bool):
        raise ValueError("comb() does not accept boolean values")
    if isinstance(x, float):
        if not math.isfinite(x) or not x.is_integer():
            raise ValueError("comb() requires integral arguments")
        x = int(x)
    if isinstance(y, float):
        if not math.isfinite(y) or not y.is_integer():
            raise ValueError("comb() requires integral arguments")
        y = int(y)
    if not isinstance(x, int) or not isinstance(y, int):
        raise TypeError("comb() requires integer arguments")
    if x < 0:
        raise ValueError("comb() requires non-negative n")
    if y < 0 or y > x:
        return 0 if exact else 0.0
    result = math.comb(x, y)
    return result if exact else float(result)

"""Parameter expressions from model files must not be evaluated as Python (PyBioNetGen #118)."""

import pytest

import bionetgen
from bionetgen.core.utils.safe_expr import (
    fold_numeric,
    is_safe_expression,
    is_valid_sbml_sid,
    safe_sympify,
)

POC_XML = """<?xml version="1.0" encoding="UTF-8"?>
<sbml xmlns="http://www.sbml.org/sbml/level3" level="3" version="1">
  <model id="toy">
    <ListOfParameters>
      <Parameter id="k1" type="Constant" value="1"
                 expr="{expr}"/>
    </ListOfParameters>
  </model>
</sbml>
"""


def _payload(marker):
    return "open(&apos;{}&apos;, &apos;w&apos;).write(&apos;x&apos;) or 1".format(
        marker
    )


def test_xml_parameter_expression_is_not_executed(tmp_path):
    marker = tmp_path / "executed.txt"
    model_file = tmp_path / "evil_model.xml"
    model_file.write_text(POC_XML.format(expr=_payload(marker)))

    model = bionetgen.bngmodel(str(model_file))

    assert not marker.exists()
    assert model.model_name == "toy"


def test_import_payload_is_not_executed(tmp_path):
    marker = tmp_path / "executed.txt"
    expr = "__import__('os').system('touch {}') or 1".format(marker)
    assert fold_numeric(expr) == expr
    assert not marker.exists()


@pytest.mark.parametrize(
    "text, expected",
    [
        ("2*3", "6.0"),
        ("2^3", "8.0"),
        ("1e-3", "0.001"),
        ("-(4+2)/3", "-2.0"),
        ("exp(0)", "1.0"),
        ("sqrt(16)", "4.0"),
        ("k1*2", "k1*2"),
        ("NA*V", "NA*V"),
    ],
)
def test_fold_numeric_arithmetic(text, expected):
    assert fold_numeric(text) == expected


@pytest.mark.parametrize(
    "text",
    [
        "__import__('os').system('id')",
        "open('x', 'w')",
        "().__class__.__bases__",
        "exp.__globals__",
        "[1, 2]",
        "lambda: 1",
        "_hidden + 1",
        "exp(x=1)",
        "'a string'",
        "1" * 2000,
    ],
)
def test_unsafe_or_non_arithmetic_is_left_as_text(text):
    assert not is_safe_expression(text)
    assert fold_numeric(text) == text


def test_fold_numeric_power_precedence():
    assert fold_numeric("2 + 3^2") == "11.0"
    assert fold_numeric("2 * 3^2") == "18.0"


def test_safe_sympify_valid_expressions():
    import sympy

    x, y = sympy.symbols("x y")
    assert safe_sympify("2 + 3^2") == 11
    assert safe_sympify("x * y + exp(x)", locals={"x": x, "y": y}) == x * y + sympy.exp(
        x
    )
    assert safe_sympify("min(x, y)", locals={"x": x, "y": y}) == sympy.Min(x, y)
    assert safe_sympify("max(x, y)", locals={"x": x, "y": y}) == sympy.Max(x, y)
    assert safe_sympify("ln(x)", locals={"x": x}) == sympy.log(x)
    assert safe_sympify("pow(x, 2)", locals={"x": x}) == x**2
    assert safe_sympify("__e__ * x", locals={"x": x}) == sympy.Symbol("__e__") * x


@pytest.mark.parametrize(
    "payload",
    [
        "__import__('os').system('id')",
        "open('/etc/passwd').read()",
        "().__class__.__bases__[0].__subclasses__()",
        "exp.__globals__",
        "lambda x: x",
        "[x for x in range(10)]",
        "__builtins__",
        "__import__('os')",
        "eval('1+1')",
        "exec('import os')",
        "exp(x=1)",
        "'hello'",
        "True",
        "False",
    ],
)
def test_safe_sympify_rejects_malicious_payloads(payload):
    from sympy.core.sympify import SympifyError

    with pytest.raises(SympifyError):
        safe_sympify(payload, allow_unknown_functions=False)


def test_safe_sympify_never_calls_arbitrary_locals_callable():
    from sympy.core.sympify import SympifyError

    called = []

    def evil(*args):
        called.append(args)
        return 42

    with pytest.raises(SympifyError):
        safe_sympify("evil(1)", locals={"evil": evil}, allow_unknown_functions=False)
    assert not called


@pytest.mark.parametrize(
    "name, valid",
    [
        ("k1", True),
        ("_alpha_2", True),
        ("S_0", True),
        ("1abc", False),
        ("a-b", False),
        ("a.b", False),
        ("__import__('os').system('id')", False),
        ("", False),
    ],
)
def test_is_valid_sbml_sid(name, valid):
    assert is_valid_sbml_sid(name) is valid

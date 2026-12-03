"""Regression tests for the 2026-12-03 scientific-correctness follow-up (FU-01..FU-05).

Covers:
  - FU-01: Zero-exponent and negative-exponent Hill kinetics preserve exact
    positive-substrate rates without undocumented 1e-9 smoothing, while cleanly
    localizing substrate exhaustion at S = 0.
  - FU-02: SBML ``quotient`` and ``rem`` preserve exact integer boundaries in
    both modern and native SBML import paths (constant and state-dependent).
  - FU-03: SBML ``piecewise`` without ``<otherwise>`` never fabricates zero
    when an unmatched domain is reached, while still executing when explicit
    ``<piece>`` branches cover the simulated domain.
  - FU-04: Four-argument Michaelis-Menten ``MM(kcat, Km, St, Et)`` is
    scale-invariant and immune to intermediate underflow/overflow across native
    ODE/SSA/PSA and JAX float32/float64.
  - FU-05: Saturation ``Sat(Vmax, Km, S)`` and 3-arg ``MM`` avoid premature
    underflow/overflow across native ODE and JAX float32/float64.
"""

from __future__ import annotations

import math
import os
from pathlib import Path
import subprocess

import numpy as np
import pytest

import bionetgen
from bionetgen import _bionetgen_cpp as cpp
from bionetgen.atomizer.modern.math_builtins import evaluate_math_builtin


def _find_native_cli() -> Path | None:
    env_cli = os.environ.get("BNG3_NATIVE_CLI")
    if env_cli and Path(env_cli).is_file():
        return Path(env_cli)
    repo_root = Path(__file__).resolve().parents[2]
    for candidate in (
        repo_root / "build" / "bng_cpp",
        repo_root / "build" / "cpp" / "bng_cpp",
        repo_root / "build" / "Release" / "bng_cpp",
        repo_root / "build" / "bng_cpp.exe",
    ):
        if candidate.is_file():
            return candidate
    return None


def _zero_order_model(rate: str) -> bionetgen.BioNetGenModel:
    text = f"""begin model
begin molecule types
  P()
end molecule types
begin seed species
  P() 0
end seed species
begin observables
  Molecules Pobs P()
end observables
begin reaction rules
  0 -> P() {rate}
end reaction rules
end model
"""
    return bionetgen.BioNetGenModel(cpp.parse_string(text))


def _ode_endpoint(rate: str) -> float:
    result = _zero_order_model(rate).simulate(
        t_end=1.0, n_steps=1, rtol=1e-10, atol=1e-12
    )
    return float(result.observables["Pobs"][-1])


# ===========================================================================
# FU-01: Hill zero-exponent kinetics without 1e-9 smoothing distortion
# ===========================================================================


@pytest.mark.parametrize("scale", [1.0, 1e-6, 1e-9, 1e-12, 1e-15])
@pytest.mark.parametrize("explicit", [False, True])
def test_fu01_hill_zero_exponent_native_scale_invariance(scale: float, explicit: bool):
    rate = f"Hill(1,1,0,{scale:.17g})" if explicit else "Hill(1,1,0)"
    source = f"""begin model
begin molecule types
  S()
  P()
end molecule types
begin seed species
  S() {scale:.17g}
  P() 0
end seed species
begin observables
  Molecules Sobs S()
  Molecules Pobs P()
end observables
begin reaction rules
  S() -> S() + P() {rate}
end reaction rules
end model
"""
    model = bionetgen.BioNetGenModel(cpp.parse_string(source))
    result = model.simulate(t_end=1.0, n_steps=1, rtol=1e-10, atol=1e-12)
    assert float(result.observables["Sobs"][-1]) == pytest.approx(scale, rel=1e-9)
    assert float(result.observables["Pobs"][-1]) == pytest.approx(0.5, rel=1e-6)


def test_fu01_hill_compound_expression_and_negative_exponent():
    source = """begin model
begin molecule types
  S()
  P()
  Q()
end molecule types
begin seed species
  S() 1e-9
  P() 0
  Q() 0
end seed species
begin observables
  Molecules Pobs P()
  Molecules Qobs Q()
end observables
begin reaction rules
  S() -> S() + P() 2 * Hill(1, 1, 0)
  S() -> S() + Q() Hill(1, 1e-9, -1)
end reaction rules
end model
"""
    model = bionetgen.BioNetGenModel(cpp.parse_string(source))
    result = model.simulate(t_end=1.0, n_steps=1, rtol=1e-10, atol=1e-12)
    assert float(result.observables["Pobs"][-1]) == pytest.approx(1.0, rel=1e-6)
    assert float(result.observables["Qobs"][-1]) == pytest.approx(0.5, rel=1e-6)


@pytest.mark.parametrize("scale", [1.0, 1e-6, 1e-9, 1e-12])
@pytest.mark.parametrize("explicit", [False, True])
def test_fu01_hill_zero_exponent_jax_float32(scale: float, explicit: bool):
    jax = pytest.importorskip("jax")
    from bionetgen import jax_ode

    rate = f"Hill(1,1,0,{scale:.17g})" if explicit else "Hill(1,1,0)"
    source = f"""begin model
begin molecule types
  S()
  P()
end molecule types
begin seed species
  S() {scale:.17g}
  P() 0
end seed species
begin observables
  Molecules Sobs S()
  Molecules Pobs P()
end observables
begin reaction rules
  S() -> S() + P() {rate}
end reaction rules
end model
"""
    model = bionetgen.BioNetGenModel(cpp.parse_string(source))
    with jax.enable_x64(False):
        result = jax_ode.simulate_jax_ode(model, t_end=1.0, n_steps=1)
        actual = float(result["concentrations"][-1, 1])
    assert actual == pytest.approx(0.5, rel=1e-5)


@pytest.mark.parametrize(
    ("s0", "vmax", "t_end"),
    [
        (10.0, 10.0, 5.0),
        (1e-9, 1.0, 1e-8),
    ],
)
def test_fu01_hill_zero_exponent_consumed_exhaustion_exact(
    s0: float, vmax: float, t_end: float
):
    source = f"""begin model
begin molecule types
  S()
  P()
end molecule types
begin seed species
  S() {s0:.17g}
  P() 0
end seed species
begin observables
  Molecules Sobs S()
  Molecules Pobs P()
end observables
begin reaction rules
  S() -> P() Hill({vmax:.17g}, 5.0, 0.0)
end reaction rules
end model
"""
    model = bionetgen.BioNetGenModel(cpp.parse_string(source))
    result = model.simulate(t_end=t_end, n_steps=20, rtol=1e-10, atol=1e-14)
    s_traj = np.asarray(result.observables["Sobs"], dtype=float)
    p_traj = np.asarray(result.observables["Pobs"], dtype=float)
    assert float(np.min(s_traj)) >= -1e-12 * max(1.0, s0)
    assert float(s_traj[-1]) == pytest.approx(0.0, abs=1e-12 * max(1.0, s0))
    assert float(p_traj[-1]) == pytest.approx(s0, rel=1e-5)


def test_fu01_hill_zero_initial_substrate_stays_zero():
    source = """begin model
begin molecule types
  S()
  P()
end molecule types
begin seed species
  S() 0
  P() 0
end seed species
begin observables
  Molecules Sobs S()
  Molecules Pobs P()
end observables
begin reaction rules
  S() -> P() Hill(10.0, 5.0, 0.0)
end reaction rules
end model
"""
    model = bionetgen.BioNetGenModel(cpp.parse_string(source))
    result = model.simulate(t_end=1.0, n_steps=5)
    assert float(result.observables["Sobs"][-1]) == 0.0
    assert float(result.observables["Pobs"][-1]) == 0.0


# ===========================================================================
# FU-02: SBML quotient and rem exact integer semantics
# ===========================================================================


SBML_TEMPLATE = """<?xml version="1.0" encoding="UTF-8"?>
<sbml xmlns="http://www.sbml.org/sbml/level3/version2/core" level="3" version="2">
<model id="m" timeUnits="second" extentUnits="item" substanceUnits="item" volumeUnits="litre">
 <listOfCompartments><compartment id="cell" size="1" spatialDimensions="3" constant="true"/></listOfCompartments>
 <listOfSpecies><species id="X" compartment="cell" initialAmount="0" hasOnlySubstanceUnits="true" boundaryCondition="false" constant="false"/></listOfSpecies>
 <listOfReactions><reaction id="birth" reversible="false"><listOfProducts><speciesReference species="X" stoichiometry="1" constant="true"/></listOfProducts><kineticLaw><math xmlns="http://www.w3.org/1998/Math/MathML">MATH</math></kineticLaw></reaction></listOfReactions>
</model></sbml>"""


def test_fu02_math_builtins_quotient_and_rem_exact():
    assert evaluate_math_builtin("rem", [10_000_000_000_000_000.0, 3.0]) == 1.0
    assert evaluate_math_builtin("rem", [-10_000_000_000_000_000.0, 3.0]) == -1.0
    assert evaluate_math_builtin("rem", [10_000_000_000_000_000.0, -3.0]) == 1.0
    assert evaluate_math_builtin("rem", [-7.5, 2.0]) == pytest.approx(-1.5)
    assert evaluate_math_builtin("rem", [7.5, -2.0]) == pytest.approx(1.5)
    assert evaluate_math_builtin("rem", [5.0, 0.0]) is None

    assert (
        evaluate_math_builtin("quotient", [18_000_000_000_000_002.0, 3.0])
        == 6_000_000_000_000_000.0
    )
    assert (
        evaluate_math_builtin("quotient", [-18_000_000_000_000_002.0, 3.0])
        == -6_000_000_000_000_000.0
    )
    assert (
        evaluate_math_builtin("quotient", [18_000_000_000_000_002.0, -3.0])
        == -6_000_000_000_000_000.0
    )
    assert (
        evaluate_math_builtin("quotient", [-18_000_000_000_000_002.0, -3.0])
        == 6_000_000_000_000_000.0
    )
    assert (
        evaluate_math_builtin("quotient", [18_000_000_000_000_004.0, 3.0])
        == 6_000_000_000_000_001.0
    )
    assert evaluate_math_builtin("quotient", [5.0, 0.0]) is None


@pytest.mark.parametrize(
    ("dividend", "divisor", "expected_rem"),
    [
        (100, 3, 1.0),
        (10_000_000_000_000_000, 3, 1.0),
        (-10_000_000_000_000_000, 3, -1.0),
        (10_000_000_000_000_000, -3, 1.0),
    ],
)
@pytest.mark.parametrize("engine", ["modern", "native"])
def test_fu02_sbml_rem_exact_imported_trajectories(
    tmp_path: Path, engine: str, dividend: int, divisor: int, expected_rem: float
):
    pytest.importorskip("libsbml")
    formula = (
        f"<apply><plus/><cn>5</cn><apply><rem/>"
        f"<cn>{dividend}</cn><cn>{divisor}</cn></apply></apply>"
    )
    path = tmp_path / "rem.xml"
    path.write_text(SBML_TEMPLATE.replace("MATH", formula), encoding="utf-8")
    expected = 5.0 + expected_rem
    if engine == "modern":
        res = bionetgen.from_sbml(str(path)).simulate(t_end=1.0, n_steps=1)
        actual = float(res.observables["X_amt"][-1])
    else:
        cli = _find_native_cli()
        if cli is None:
            pytest.skip("Native bng_cpp CLI not built")
        driver = tmp_path / "driver.bngl"
        driver.write_text(
            'readFile({file=>"rem.xml"})\nsimulate({method=>"ode",t_end=>1,n_steps=>1})\n',
            encoding="utf-8",
        )
        subprocess.run(
            [str(cli), driver.name],
            cwd=tmp_path,
            check=True,
            capture_output=True,
            timeout=15,
        )
        actual = float(np.loadtxt(tmp_path / "driver.cdat")[-1, 1])
    assert actual == pytest.approx(expected, rel=1e-6)


@pytest.mark.parametrize(
    ("dividend", "divisor", "expected_q"),
    [
        (180, 3, 60),
        (18_000_000_000_000_002, 3, 6_000_000_000_000_000),
        (-18_000_000_000_000_002, 3, -6_000_000_000_000_000),
        (18_000_000_000_000_002, -3, -6_000_000_000_000_000),
        (18_000_000_000_000_004, 3, 6_000_000_000_000_001),
    ],
)
@pytest.mark.parametrize("engine", ["modern", "native"])
def test_fu02_sbml_quotient_exact_imported_trajectories(
    tmp_path: Path, engine: str, dividend: int, divisor: int, expected_q: int
):
    pytest.importorskip("libsbml")
    formula = (
        f"<apply><plus/><cn>1</cn><apply><minus/><apply><quotient/>"
        f"<cn>{dividend}</cn><cn>{divisor}</cn></apply><cn>{expected_q}</cn>"
        f"</apply></apply>"
    )
    path = tmp_path / "quotient.xml"
    path.write_text(SBML_TEMPLATE.replace("MATH", formula), encoding="utf-8")
    if engine == "modern":
        res = bionetgen.from_sbml(str(path)).simulate(t_end=1.0, n_steps=1)
        actual = float(res.observables["X_amt"][-1])
    else:
        cli = _find_native_cli()
        if cli is None:
            pytest.skip("Native bng_cpp CLI not built")
        driver = tmp_path / "driver.bngl"
        driver.write_text(
            'readFile({file=>"quotient.xml"})\nsimulate({method=>"ode",t_end=>1,n_steps=>1})\n',
            encoding="utf-8",
        )
        subprocess.run(
            [str(cli), driver.name],
            cwd=tmp_path,
            check=True,
            capture_output=True,
            timeout=15,
        )
        actual = float(np.loadtxt(tmp_path / "driver.cdat")[-1, 1])
    assert actual == pytest.approx(1.0, rel=1e-6)


def test_fu02_sbml_state_dependent_quotient_and_rem(tmp_path: Path):
    """Non-constant operands prevent static folding and test the runtime evaluators."""
    pytest.importorskip("libsbml")
    # X stays in [0, 2]; X * 0 + 18000000000000002 is state-dependent in the AST.
    # Rate = 1 + (quotient(18000000000000002 + 0*X, 3) - 6000000000000000) + rem(10000000000000000 + 0*X, 3)
    # Exact rate = 1 + 0 + 1 = 2 -> X(1) = 2.
    formula = (
        "<apply><plus/><cn>1</cn>"
        "<apply><minus/>"
        "<apply><quotient/>"
        "<apply><plus/><cn>18000000000000002</cn><apply><times/><cn>0</cn><ci>X</ci></apply></apply>"
        "<cn>3</cn></apply>"
        "<cn>6000000000000000</cn></apply>"
        "<apply><rem/>"
        "<apply><plus/><cn>10000000000000000</cn><apply><times/><cn>0</cn><ci>X</ci></apply></apply>"
        "<cn>3</cn></apply>"
        "</apply>"
    )
    path = tmp_path / "state_dep.xml"
    path.write_text(SBML_TEMPLATE.replace("MATH", formula), encoding="utf-8")
    res = bionetgen.from_sbml(str(path)).simulate(t_end=1.0, n_steps=2)
    assert float(res.observables["X_amt"][-1]) == pytest.approx(2.0, rel=1e-6)


def test_fu02_zero_divisor_never_returns_finite_trajectory(tmp_path: Path):
    pytest.importorskip("libsbml")
    for op in ("rem", "quotient"):
        formula = f"<apply><{op}/><cn>5</cn><cn>0</cn></apply>"
        path = tmp_path / f"{op}_zero.xml"
        path.write_text(SBML_TEMPLATE.replace("MATH", formula), encoding="utf-8")
        try:
            res = bionetgen.from_sbml(str(path)).simulate(t_end=1.0, n_steps=1)
        except (RuntimeError, ValueError, ZeroDivisionError):
            continue
        assert not math.isfinite(float(res.observables["X_amt"][-1]))


# ===========================================================================
# FU-03: SBML piecewise without <otherwise>
# ===========================================================================


def _run_sbml_piecewise(
    tmp_path: Path, engine: str, piecewise_xml: str, t_end: float, n_steps: int
) -> tuple[bool, float | None, str]:
    path = tmp_path / "piece.xml"
    path.write_text(SBML_TEMPLATE.replace("MATH", piecewise_xml), encoding="utf-8")
    if engine == "modern":
        try:
            res = bionetgen.from_sbml(str(path)).simulate(t_end=t_end, n_steps=n_steps)
        except (RuntimeError, ValueError, NotImplementedError) as exc:
            return False, None, str(exc)
        return True, float(res.observables["X_amt"][-1]), ""
    cli = _find_native_cli()
    if cli is None:
        pytest.skip("Native bng_cpp CLI not built")
    driver = tmp_path / "driver.bngl"
    driver.write_text(
        f'readFile({{file=>"piece.xml"}})\nsimulate({{method=>"ode",t_end=>{t_end},n_steps=>{n_steps}}})\n',
        encoding="utf-8",
    )
    proc = subprocess.run(
        [str(cli), driver.name],
        cwd=tmp_path,
        capture_output=True,
        text=True,
        timeout=15,
    )
    if proc.returncode != 0:
        return False, None, proc.stdout + proc.stderr
    return True, float(np.loadtxt(tmp_path / "driver.cdat")[-1, 1]), ""


@pytest.mark.parametrize("engine", ["modern", "native"])
def test_fu03_piecewise_time_transition_into_undefined_domain(
    tmp_path: Path, engine: str
):
    pytest.importorskip("libsbml")
    pw = (
        "<piecewise><piece><cn>2</cn><apply><lt/>"
        '<csymbol encoding="text" definitionURL="http://www.sbml.org/sbml/symbols/time">time</csymbol>'
        "<cn>0.5</cn></apply></piece></piecewise>"
    )
    ok, end, msg = _run_sbml_piecewise(tmp_path, engine, pw, t_end=1.0, n_steps=2)
    assert not ok, f"Expected undefined piecewise error, got finite endpoint {end}"
    assert any(w in msg.lower() for w in ("piecewise", "undefined", "otherwise")), msg


@pytest.mark.parametrize("engine", ["modern", "native"])
def test_fu03_piecewise_false_at_start_without_otherwise(tmp_path: Path, engine: str):
    pytest.importorskip("libsbml")
    pw = (
        "<piecewise><piece><cn>2</cn><apply><gt/>"
        '<csymbol encoding="text" definitionURL="http://www.sbml.org/sbml/symbols/time">time</csymbol>'
        "<cn>0.5</cn></apply></piece></piecewise>"
    )
    ok, end, msg = _run_sbml_piecewise(tmp_path, engine, pw, t_end=1.0, n_steps=2)
    assert not ok, f"Expected undefined piecewise error, got finite endpoint {end}"
    assert any(w in msg.lower() for w in ("piecewise", "undefined", "otherwise")), msg


@pytest.mark.parametrize("engine", ["modern", "native"])
def test_fu03_piecewise_branches_covering_simulated_domain_succeed(
    tmp_path: Path, engine: str
):
    pytest.importorskip("libsbml")
    # Partial piecewise whose single branch covers the entire [0, 0.4] domain.
    pw_partial = (
        "<piecewise><piece><cn>2</cn><apply><lt/>"
        '<csymbol encoding="text" definitionURL="http://www.sbml.org/sbml/symbols/time">time</csymbol>'
        "<cn>0.5</cn></apply></piece></piecewise>"
    )
    ok, end, msg = _run_sbml_piecewise(
        tmp_path, engine, pw_partial, t_end=0.4, n_steps=2
    )
    assert ok, f"Domain-covered piecewise should succeed, got error: {msg}"
    assert end == pytest.approx(0.8, abs=1e-4)

    # Exhaustive branches without <otherwise> over [0, 1.0].
    pw_exhaustive = (
        "<piecewise>"
        "<piece><cn>2</cn><apply><lt/>"
        '<csymbol encoding="text" definitionURL="http://www.sbml.org/sbml/symbols/time">time</csymbol>'
        "<cn>0.5</cn></apply></piece>"
        "<piece><cn>5</cn><apply><geq/>"
        '<csymbol encoding="text" definitionURL="http://www.sbml.org/sbml/symbols/time">time</csymbol>'
        "<cn>0.5</cn></apply></piece>"
        "</piecewise>"
    )
    ok2, end2, msg2 = _run_sbml_piecewise(
        tmp_path, engine, pw_exhaustive, t_end=1.0, n_steps=2
    )
    assert ok2, f"Exhaustive piecewise should succeed, got error: {msg2}"
    assert end2 == pytest.approx(3.5, abs=1e-4)


@pytest.mark.parametrize("engine", ["modern", "native"])
def test_fu03_piecewise_explicit_otherwise_control(tmp_path: Path, engine: str):
    pytest.importorskip("libsbml")
    pw = (
        "<piecewise><piece><cn>2</cn><apply><lt/>"
        '<csymbol encoding="text" definitionURL="http://www.sbml.org/sbml/symbols/time">time</csymbol>'
        "<cn>0.5</cn></apply></piece><otherwise><cn>7</cn></otherwise></piecewise>"
    )
    ok, end, msg = _run_sbml_piecewise(tmp_path, engine, pw, t_end=1.0, n_steps=2)
    assert ok, msg
    assert end == pytest.approx(4.5, abs=1e-4)


# ===========================================================================
# FU-04: Scale-invariant 4-argument Michaelis-Menten
# ===========================================================================


def _mm_rate(scale: float, multiplier: float = 1.0) -> str:
    return f"MM({multiplier / scale:.17g},{scale:.17g},{scale:.17g},{scale:.17g})"


def test_fu04_mm_ode_scale_invariance_and_imbalanced_regimes():
    expected = (3.0 - math.sqrt(5.0)) / 2.0
    for scale in (1.0, 1e-150, 1e-200, 1e-300, 1e200):
        assert _ode_endpoint(_mm_rate(scale)) == pytest.approx(expected, rel=1e-7)

    # Imbalanced regime: Km=1e100, St=1e-100, Et=1e-100, kcat=1e300 => C ~= St*Et/Km = 1e-300, v = 1.0
    assert _ode_endpoint("MM(1e300, 1e100, 1e-100, 1e-100)") == pytest.approx(
        1.0, rel=1e-7
    )
    # Tight binding Km = 0: kcat * min(St, Et)
    assert _ode_endpoint("MM(1e200, 0, 2e-200, 5e-200)") == pytest.approx(2.0, rel=1e-7)
    # Boundary St = 0 or Et = 0
    assert _ode_endpoint("MM(1e200, 1e-200, 0, 1e-200)") == 0.0
    assert _ode_endpoint("MM(1e200, 1e-200, 1e-200, 0)") == 0.0


def test_fu04_mm_jax_float32_scale_invariance_and_gradient():
    jax = pytest.importorskip("jax")
    import jax.numpy as jnp
    from bionetgen import jax_ode

    expected = (3.0 - math.sqrt(5.0)) / 2.0
    with jax.enable_x64(False):
        vals = [
            float(
                jax_ode.simulate_jax_ode(
                    _zero_order_model(_mm_rate(s)), t_end=1.0, n_steps=1
                )["concentrations"][-1, 0]
            )
            for s in (1.0, 1e-15, 1e-23, 1e-35, 1e20)
        ]
    assert vals == pytest.approx([expected] * 5, rel=1e-5)

    with jax.enable_x64(True):
        f = lambda s: jax_ode._eval_mm_tight_binding(
            jnp.float64(2.0), jnp.float64(1.0), s, jnp.float64(1.0), jnp.float64
        )
        grad_at_tie = float(jax.grad(f)(jnp.float64(1.0)))
        expected_grad = 1.0 - 1.0 / math.sqrt(5.0)
        assert grad_at_tie == pytest.approx(expected_grad, rel=1e-9)


@pytest.mark.parametrize("method", ["ssa", "psa"])
def test_fu04_mm_stochastic_scale_invariance(method: str):
    values = []
    for scale in (1.0, 1e-200):
        res = _zero_order_model(_mm_rate(scale, 1000.0)).simulate(
            method=method, t_end=1.0, n_steps=1, seed=30000
        )
        values.append(float(res.observables["Pobs"][-1]))
    # Exact hazard = 1000 * (3 - sqrt(5))/2 ~= 381.97 births in [0, 1].
    assert values[0] > 200
    assert values[1] == values[0]


# ===========================================================================
# FU-05: Scale-invariant Saturation (and 3-arg MM)
# ===========================================================================


def _sat_model(scale: float) -> bionetgen.BioNetGenModel:
    source = f"""begin model
begin molecule types
  P()
end molecule types
begin seed species
  P() 0
end seed species
begin observables
  Molecules Pobs P()
end observables
begin functions
  r() = {1.0 / scale:.17g} * Sat({scale:.17g},{scale:.17g},{scale:.17g})
end functions
begin reaction rules
  0 -> P() r()
end reaction rules
end model
"""
    return bionetgen.BioNetGenModel(cpp.parse_string(source))


def test_fu05_nested_sat_ode_scale_invariance_and_boundaries():
    for scale in (1.0, 1e-150, 1e-200, 1e-300, 1e200):
        res = _sat_model(scale).simulate(t_end=1.0, n_steps=1)
        assert float(res.observables["Pobs"][-1]) == pytest.approx(0.5, rel=1e-6)

    # Extreme overflow and imbalanced regimes
    assert _ode_endpoint("Sat(1.0, 1e308, 1e308)") == pytest.approx(0.5, rel=1e-6)
    assert _ode_endpoint("Sat(1e250, 1e150, 1e-200) * 1e100") == pytest.approx(
        1.0, rel=1e-6
    )
    assert _ode_endpoint("Sat(1e200, 1e-200, 1e-250) * 1e-150") == pytest.approx(
        1.0, rel=1e-6
    )
    # Boundaries
    assert _ode_endpoint("Sat(5.0, 1.0, 0.0)") == 0.0
    assert _ode_endpoint("Sat(5.0, 0.0, 0.0)") == 0.0
    assert _ode_endpoint("Sat(5.0, 0.0, 2.0)") == pytest.approx(5.0, rel=1e-6)
    # 3-arg MM scale invariance
    assert _ode_endpoint("1e200 * MM(1e-200, 1e-200, 1e-200)") == pytest.approx(
        0.5, rel=1e-6
    )


def test_fu05_nested_sat_jax_float32_scale_invariance_and_gradient():
    jax = pytest.importorskip("jax")
    import jax.numpy as jnp
    from bionetgen import jax_ode

    with jax.enable_x64(False):
        values = [
            float(
                jax_ode.simulate_jax_ode(_sat_model(scale), t_end=1.0, n_steps=1)[
                    "concentrations"
                ][-1, 0]
            )
            for scale in (1.0, 1e-15, 1e-23, 1e-35, 1e20)
        ]
    assert values == pytest.approx([0.5] * 5, rel=1e-5)

    with jax.enable_x64(True):
        f = lambda s: jax_ode._eval_sat_jax(
            jnp.float64(2.0), jnp.float64(1.0), s, jnp.float64
        )
        assert float(jax.grad(f)(jnp.float64(1.0))) == pytest.approx(0.5, rel=1e-9)

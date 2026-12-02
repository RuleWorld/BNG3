"""Regression tests for the 2026-12-01 independent adversarial audit.

Covers:
  A1. Non-elementary SBML kinetic laws (e.g. ``X + 1e-6 * X^2``) must never be
      collapsed into constant mass-action rates by numerical sampling.
  A2. Elementary SBML mass-action laws must preserve symbolic parameter
      dependence across ``set_parameter``, ``parameter_scan``, and
      ``sensitivity_analysis``, including compound expressions and compartment
      factors.
  B.  Generated Python ODE modules (``writeCPYfile``) must preserve floating-
      point precision for ``default_y0``, ``default_parameters``, and
      ``calc_species_init`` even when all serialized default seeds are integral.
"""

from __future__ import annotations

import math
import os
import runpy
import shutil
import subprocess
from pathlib import Path

import numpy as np
import pytest

import bionetgen


def _sbml_x_to_y(
    *,
    volume: float,
    has_only_substance_units: bool,
    initial_x: float,
    mathml: str,
    k_value: float = 2.0,
) -> str:
    hosu = "true" if has_only_substance_units else "false"
    return f"""<?xml version="1.0" encoding="UTF-8"?>
<sbml xmlns="http://www.sbml.org/sbml/level3/version2/core" level="3" version="2">
  <model id="audit_model">
    <listOfCompartments>
      <compartment id="v" spatialDimensions="3" size="{volume}" constant="true"/>
    </listOfCompartments>
    <listOfSpecies>
      <species id="X" compartment="v" initialAmount="{initial_x}"
               hasOnlySubstanceUnits="{hosu}" boundaryCondition="false" constant="false"/>
      <species id="Y" compartment="v" initialAmount="0"
               hasOnlySubstanceUnits="{hosu}" boundaryCondition="false" constant="false"/>
    </listOfSpecies>
    <listOfParameters>
      <parameter id="k" value="{k_value}" constant="true"/>
    </listOfParameters>
    <listOfReactions>
      <reaction id="r" reversible="false">
        <listOfReactants>
          <speciesReference species="X" stoichiometry="1" constant="true"/>
        </listOfReactants>
        <listOfProducts>
          <speciesReference species="Y" stoichiometry="1" constant="true"/>
        </listOfProducts>
        <kineticLaw>
          <math xmlns="http://www.w3.org/1998/Math/MathML">{mathml}</math>
        </kineticLaw>
      </reaction>
    </listOfReactions>
  </model>
</sbml>
"""


@pytest.mark.parametrize("start", [6.0, 1e6])
@pytest.mark.parametrize("quad_coeff", [0.0, 1e-6, 1e-3])
def test_mixed_linear_quadratic_sbml_law_matches_analytic_trajectory(
    tmp_path: Path, start: float, quad_coeff: float
):
    """A weak quadratic term ``X + b * X^2`` must survive lowering at all scales."""
    mathml = (
        "<apply><plus/>"
        "<ci>X</ci>"
        "<apply><times/>"
        f"<cn>{quad_coeff}</cn>"
        "<apply><power/><ci>X</ci><cn>2</cn></apply>"
        "</apply>"
        "</apply>"
    )
    sbml_path = tmp_path / "mixed.xml"
    sbml_path.write_text(
        _sbml_x_to_y(
            volume=1.0,
            has_only_substance_units=True,
            initial_x=start,
            mathml=mathml,
        ),
        encoding="utf-8",
    )

    model = bionetgen.from_sbml(str(sbml_path))
    result = model.simulate(method="ode", t_end=1.0, n_steps=4)
    t = np.asarray(result.time, dtype=float)
    expected = start * np.exp(-t) / (1.0 + quad_coeff * start * (1.0 - np.exp(-t)))
    actual = np.asarray(result.observables["X"], dtype=float)

    np.testing.assert_allclose(actual, expected, rtol=2e-5, atol=1e-9)


def test_imported_sbml_elementary_law_preserves_scan_and_sensitivity(tmp_path: Path):
    """Concentration-based ``k * X`` retains live parameter dependence on scan/sensitivity."""
    mathml = "<apply><times/><ci>k</ci><ci>X</ci></apply>"
    sbml_path = tmp_path / "scan.xml"
    sbml_path.write_text(
        _sbml_x_to_y(
            volume=3.0,
            has_only_substance_units=False,
            initial_x=6.0,
            mathml=mathml,
            k_value=2.0,
        ),
        encoding="utf-8",
    )

    model = bionetgen.from_sbml(str(sbml_path))
    ks = np.array([0.5, 1.0, 2.0])
    scanned = model.parameter_scan(
        parameter="k", values=ks, t_end=1.0, n_steps=4
    ).final("Y")
    expected_scan = -6.0 * np.expm1(-ks / 3.0)
    np.testing.assert_allclose(scanned, expected_scan, rtol=2e-5, atol=1e-9)

    sensitivity = model.sensitivity_analysis(
        parameters=["k"], observables=["Y"], t_end=1.0, n_steps=4
    )
    expected_sens = (2.0 / 3.0) / math.expm1(2.0 / 3.0)
    np.testing.assert_allclose(
        sensitivity.matrix[0, 0], expected_sens, rtol=2e-5, atol=1e-9
    )


@pytest.mark.parametrize(
    ("label", "mathml"),
    [
        ("k*X", "<apply><times/><ci>k</ci><ci>X</ci></apply>"),
        (
            "(k+k)*X",
            "<apply><times/><apply><plus/><ci>k</ci><ci>k</ci></apply><ci>X</ci></apply>",
        ),
        (
            "k^2*X",
            "<apply><times/><apply><power/><ci>k</ci><cn>2</cn></apply><ci>X</ci></apply>",
        ),
        (
            "k*X/(1+X)",
            "<apply><divide/><apply><times/><ci>k</ci><ci>X</ci></apply>"
            "<apply><plus/><cn>1</cn><ci>X</ci></apply></apply>",
        ),
        (
            "k*X*X",
            "<apply><times/><ci>k</ci><ci>X</ci><ci>X</ci></apply>",
        ),
        ("k+X", "<apply><plus/><ci>k</ci><ci>X</ci></apply>"),
        ("k*X*v", "<apply><times/><ci>k</ci><ci>X</ci><ci>v</ci></apply>"),
        (
            "k*X/v",
            "<apply><divide/><apply><times/><ci>k</ci><ci>X</ci></apply><ci>v</ci></apply>",
        ),
    ],
)
def test_imported_sbml_parameter_edit_matches_roadrunner_across_laws(
    tmp_path: Path, label: str, mathml: str
):
    """Editing ``k`` before simulation matches RoadRunner across elementary and compound laws."""
    roadrunner = pytest.importorskip("roadrunner")

    sbml_path = tmp_path / "edit.xml"
    sbml_path.write_text(
        _sbml_x_to_y(
            volume=3.0,
            has_only_substance_units=False,
            initial_x=6.0,
            mathml=mathml,
            k_value=2.0,
        ),
        encoding="utf-8",
    )

    rr = roadrunner.RoadRunner(str(sbml_path))
    rr["k"] = 0.5
    oracle = float(rr.simulate(0, 1, 5, ["time", "Y"])[-1, 1])

    model = bionetgen.from_sbml(str(sbml_path))
    model.set_parameter("k", 0.5)
    actual = float(
        model.simulate(method="ode", t_end=1.0, n_steps=4).observables["Y"][-1]
    )
    assert actual == pytest.approx(oracle, rel=1e-4, abs=1e-7), label


def _find_bng_cli() -> Path:
    env_cli = os.environ.get("BNG_CLI") or os.environ.get("BNG_CPP")
    if env_cli and Path(env_cli).is_file():
        return Path(env_cli)
    repo_root = Path(__file__).resolve().parents[2]
    for candidate in (
        repo_root / "build" / "cpp" / "bng_cpp.exe",
        repo_root / "build" / "cpp" / "bng_cpp",
        repo_root / "build" / "cpp" / "Release" / "bng_cpp.exe",
        repo_root / "build" / "bng_cpp.exe",
        repo_root / "build" / "bng_cpp",
    ):
        if candidate.is_file():
            return candidate
    found = shutil.which("bng_cpp")
    assert found is not None, "native bng_cpp binary not found"
    return Path(found)


@pytest.mark.parametrize("other_seed", [0, 0.125])
def test_generated_python_ode_preserves_fractional_parameter_seed_overrides(
    tmp_path: Path, other_seed: float
):
    """``writeCPYfile()`` must keep float64 dtype even when all default seeds are integral."""
    cli = _find_bng_cli()
    bngl_path = tmp_path / "seed_model.bngl"
    bngl_path.write_text(
        f"""begin model
begin parameters
  k 3
end parameters
begin molecule types
  X()
  B()
end molecule types
begin seed species
  X() k
  B() {other_seed}
end seed species
begin observables
  Molecules Xtot X()
  Molecules Btot B()
end observables
begin reaction rules
  decay: X() -> B() 1
end reaction rules
end model
generate_network({{overwrite=>1}})
writeCPYfile()
""",
        encoding="utf-8",
    )
    subprocess.run(
        [str(cli), bngl_path.name],
        cwd=tmp_path,
        check=True,
        capture_output=True,
        timeout=30,
    )
    py_path = next(tmp_path.glob("*.py"))
    module = runpy.run_path(str(py_path))

    assert np.issubdtype(module["default_y0"].dtype, np.floating)
    assert np.issubdtype(module["default_parameters"].dtype, np.floating)

    times = np.array([0.0, 0.5, 1.0])
    k_idx = module["param_names"].index("k")
    for override in (0.5, 2.0, 3.75):
        params = module["default_parameters"].copy()
        params[k_idx] = override
        _, _, obs = module["simulate"](times, parameters=params)
        expected = override * np.exp(-times)
        assert float(obs[0, 0]) == pytest.approx(override, rel=1e-12, abs=1e-12)
        np.testing.assert_allclose(obs[:, 0], expected, rtol=2e-5, atol=1e-9)

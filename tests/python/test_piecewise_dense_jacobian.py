"""Regression tests for analytical piecewise-branch dense CVODE Jacobian.

Verifies that BNGL models with state-dependent ``if()`` / ``min()`` / ``max()``
functional rates and SBML models with state-dependent ``<piecewise>`` rate rules
match closed-form analytical solutions under default dense CVODE (``sparse=False``)
without finite-difference Jacobian straddling across threshold discontinuities.
"""

from __future__ import annotations

import math
from pathlib import Path

import numpy as np
import pytest

import bionetgen


def _exact_piecewise_decay_and_ramp(
    ts: np.ndarray, a0: float, threshold: float, k_hi: float, k_lo: float, b_rate: float
) -> tuple[np.ndarray, np.ndarray]:
    """Closed-form solution for:
    dA/dt = -k_hi * A  if A > threshold else -k_lo * A,  A(0) = a0
    dB/dt =  b_rate    if A <= threshold else 0,         B(0) = 0
    """
    t_star = math.log(a0 / threshold) / k_hi
    a_exact = np.where(
        ts <= t_star,
        a0 * np.exp(-k_hi * ts),
        threshold * np.exp(-k_lo * (ts - t_star)),
    )
    b_exact = np.where(ts <= t_star, 0.0, b_rate * (ts - t_star))
    return a_exact, b_exact


@pytest.mark.parametrize(
    "rtol,atol,tol_a,tol_b",
    [
        (1e-9, 1e-12, 1e-6, 1e-6),
        (1e-6, 1e-9, 5e-4, 5e-4),
    ],
)
def test_sbml_state_piecewise_raterule_dense_matches_analytical(
    tmp_path: Path, rtol: float, atol: float, tol_a: float, tol_b: float
) -> None:
    """SBML state-dependent piecewise RateRule matches exact analytical solution under default dense CVODE."""
    sbml_path = tmp_path / "piecewise_state_raterule.xml"
    sbml_path.write_text(
        """<?xml version="1.0" encoding="UTF-8"?>
<sbml xmlns="http://www.sbml.org/sbml/level3/version2/core" level="3" version="2">
  <model id="piecewise_state_raterule">
    <listOfCompartments>
      <compartment id="V" spatialDimensions="3" size="1.0" constant="true"/>
    </listOfCompartments>
    <listOfSpecies>
      <species id="A" compartment="V" initialConcentration="5.0"
               hasOnlySubstanceUnits="false" boundaryCondition="false" constant="false"/>
      <species id="B" compartment="V" initialConcentration="0.0"
               hasOnlySubstanceUnits="false" boundaryCondition="false" constant="false"/>
    </listOfSpecies>
    <listOfRules>
      <rateRule variable="A">
        <math xmlns="http://www.w3.org/1998/Math/MathML">
          <piecewise>
            <piece>
              <apply><times/><cn>-0.8</cn><ci>A</ci></apply>
              <apply><gt/><ci>A</ci><cn>2.5</cn></apply>
            </piece>
            <otherwise>
              <apply><times/><cn>-0.1</cn><ci>A</ci></apply>
            </otherwise>
          </piecewise>
        </math>
      </rateRule>
      <rateRule variable="B">
        <math xmlns="http://www.w3.org/1998/Math/MathML">
          <piecewise>
            <piece>
              <cn>0.5</cn>
              <apply><leq/><ci>A</ci><cn>2.5</cn></apply>
            </piece>
            <otherwise>
              <cn>0.0</cn>
            </otherwise>
          </piecewise>
        </math>
      </rateRule>
    </listOfRules>
  </model>
</sbml>
""",
        encoding="utf-8",
    )

    model = bionetgen.from_sbml(str(sbml_path))
    res = model.simulate(method="ode", t_end=6.0, n_steps=60, rtol=rtol, atol=atol)
    ts = np.linspace(0.0, 6.0, 61)
    a_exact, b_exact = _exact_piecewise_decay_and_ramp(ts, 5.0, 2.5, 0.8, 0.1, 0.5)

    a_got = np.asarray(res.observables["A"], dtype=float)
    b_got = np.asarray(res.observables["B"], dtype=float)
    assert np.max(np.abs(a_got - a_exact)) < tol_a
    assert np.max(np.abs(b_got - b_exact)) < tol_b


@pytest.mark.parametrize("threshold", [1.0, 2.5, 4.0])
def test_bngl_if_functional_rate_dense_matches_analytical_and_sparse(
    tmp_path: Path, threshold: float
) -> None:
    """Pure BNGL state-dependent if() functional rates match closed-form analytical solution and sparse CVODE."""
    bngl_path = tmp_path / f"if_threshold_{threshold}.bngl"
    bngl_path.write_text(
        f"""begin model
begin molecule types
  A()
  B()
end molecule types
begin seed species
  A() 5.0
  B() 0.0
end seed species
begin observables
  Molecules A_obs A()
  Molecules B_obs B()
end observables
begin functions
  fA() = if(A_obs > {threshold}, -0.8 * A_obs, -0.1 * A_obs)
  fB() = if(A_obs <= {threshold}, 0.5, 0.0)
end functions
begin reaction rules
  0 -> A() fA()
  0 -> B() fB()
end reaction rules
end model
""",
        encoding="utf-8",
    )

    model = bionetgen.load(str(bngl_path))
    res_dense = model.simulate(
        method="ode", t_end=6.0, n_steps=60, rtol=1e-9, atol=1e-12, sparse=False
    )
    res_sparse = model.simulate(
        method="ode", t_end=6.0, n_steps=60, rtol=1e-9, atol=1e-12, sparse=True
    )
    ts = np.linspace(0.0, 6.0, 61)
    a_exact, b_exact = _exact_piecewise_decay_and_ramp(
        ts, 5.0, threshold, 0.8, 0.1, 0.5
    )

    a_dense = np.asarray(res_dense.observables["A_obs"], dtype=float)
    b_dense = np.asarray(res_dense.observables["B_obs"], dtype=float)
    a_sparse = np.asarray(res_sparse.observables["A_obs"], dtype=float)
    b_sparse = np.asarray(res_sparse.observables["B_obs"], dtype=float)

    assert np.max(np.abs(a_dense - a_exact)) < 1e-6
    assert np.max(np.abs(b_dense - b_exact)) < 1e-6
    assert np.max(np.abs(a_dense - a_sparse)) < 1e-6
    assert np.max(np.abs(b_dense - b_sparse)) < 1e-6


def test_bngl_nested_if_and_min_max_abs_dense_matches_analytical(
    tmp_path: Path,
) -> None:
    """Nested if() with compound boolean condition and min/max/abs matches exact piecewise analytical law."""
    # dA/dt = -1.0 * A when A > 3, -0.5 * A when 1 < A <= 3, -0.1 * A when A <= 1
    # Starting at A(0) = 6.0:
    #   t1 = ln(6/3)/1.0 = ln(2)
    #   t2 = t1 + ln(3/1)/0.5 = ln(2) + 2*ln(3)
    bngl_path = tmp_path / "nested_if_piecewise.bngl"
    bngl_path.write_text(
        """begin model
begin molecule types
  A()
  B()
end molecule types
begin seed species
  A() 6.0
  B() 0.0
end seed species
begin observables
  Molecules A_obs A()
  Molecules B_obs B()
end observables
begin functions
  fA() = if(A_obs > 3.0, -abs(A_obs), if(A_obs > 1.0 && !(A_obs > 3.0), -0.5 * A_obs, -0.1 * A_obs))
  fB() = if(A_obs <= 3.0, min(0.5, max(0.2, 0.5)), 0.0)
end functions
begin reaction rules
  0 -> A() fA()
  0 -> B() fB()
end reaction rules
end model
""",
        encoding="utf-8",
    )

    model = bionetgen.load(str(bngl_path))
    res = model.simulate(
        method="ode", t_end=5.0, n_steps=50, rtol=1e-9, atol=1e-12, sparse=False
    )
    ts = np.linspace(0.0, 5.0, 51)
    t1 = math.log(2.0)
    t2 = t1 + 2.0 * math.log(3.0)
    a_exact = np.where(
        ts <= t1,
        6.0 * np.exp(-ts),
        np.where(
            ts <= t2,
            3.0 * np.exp(-0.5 * (ts - t1)),
            1.0 * np.exp(-0.1 * (ts - t2)),
        ),
    )
    b_exact = np.where(ts <= t1, 0.0, 0.5 * (ts - t1))

    a_got = np.asarray(res.observables["A_obs"], dtype=float)
    b_got = np.asarray(res.observables["B_obs"], dtype=float)
    assert np.max(np.abs(a_got - a_exact)) < 1e-6
    assert np.max(np.abs(b_got - b_exact)) < 1e-6

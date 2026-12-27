"""Unit tests for BNG3 dynamical systems analysis and state/parameter helpers."""

from pathlib import Path

import numpy as np
import pytest

import bionetgen

BINDING_BNGL = """\
begin model
begin parameters
  L0    10
  R0    1
  kon   0.5
  koff  0.05
  KD    koff/kon
end parameters
begin molecule types
  L()
  R()
  LR()
end molecule types
begin seed species
  L()   L0
  R()   R0
end seed species
begin observables
  Molecules LR  LR()
  Molecules L   L()
end observables
begin reaction rules
  bind: L() + R() <-> LR()  kon, koff
end reaction rules
end model
"""

AUTOLOOP_BNGL = """\
begin model
begin parameters
  kact    0.07
  kdephos 0.1
  ksyn0   0.02
  vmax    1.0
  K       1.0
  n       2
  kdeg    0.1
end parameters
begin molecule types
  S(Y~0~P)
end molecule types
begin seed species
  S(Y~0)  0.1
end seed species
begin observables
  Molecules STAT  S()
  Molecules pSTAT S(Y~P)
end observables
begin functions
  fsyn() = ksyn0 + vmax * pSTAT^n / (K^n + pSTAT^n)
end functions
begin reaction rules
  Syn:    0 -> S(Y~0)          fsyn()
  Deg0:   S(Y~0) -> 0          kdeg
  DegP:   S(Y~P) -> 0          kdeg
  Act:    S(Y~0) -> S(Y~P)     kact
  Dephos: S(Y~P) -> S(Y~0)     kdephos
end reaction rules
end model
"""


def _load_text(text: str, tmp_path: Path, name: str = "model.bngl"):
    p = tmp_path / name
    p.write_text(text, encoding="utf-8")
    return bionetgen.load(str(p))


def test_conservation_laws_and_steady_state(tmp_path: Path) -> None:
    m = _load_text(BINDING_BNGL, tmp_path)
    assert set(m.primary_parameter_names) == {"L0", "R0", "kon", "koff"}
    assert "KD" not in m.primary_parameter_names
    assert m.observable_names == ["LR", "L"]

    laws = m.conservation_laws
    assert laws["n_laws"] == 2
    assert laws["coefficients"].shape == (2, 3)
    assert np.all(laws["coefficients"] >= 0)
    assert sorted(laws["constants"].tolist()) == pytest.approx([1.0, 10.0])

    ss = m.steady_state(method="newton", sensitivity_params=["kon", "koff"])
    assert ss.converged
    assert len(ss.eigenvalues) == 1
    assert ss.eigenvalues[0].real < 0

    KD = 0.05 / 0.5
    b = 10.0 + 1.0 + KD
    expected_lr = (b - np.sqrt(b * b - 4 * 10.0 * 1.0)) / 2
    assert ss.observables["LR"] == pytest.approx(expected_lr, rel=1e-6)
    assert ss.to_dict()["LR()"] == pytest.approx(expected_lr, rel=1e-6)

    # Check reduced-Jacobian eigenvalue matches analytical -(kon*(L+R) + koff)
    L_eq = 10.0 - expected_lr
    R_eq = 1.0 - expected_lr
    expected_eig = -(0.5 * (L_eq + R_eq) + 0.05)
    assert ss.eigenvalues[0].real == pytest.approx(expected_eig, rel=1e-5)

    # Check steady-state sensitivity sign (dLR/dkon > 0, dLR/dkoff < 0)
    idx_lr = ss.observable_names.index("LR")
    assert ss.sensitivities_observables[idx_lr, 0] > 0
    assert ss.sensitivities_observables[idx_lr, 1] < 0

    # Verify set_parameters batch update
    m.set_parameters({"kon": 1.0, "koff": 0.1})
    assert float(m.get_parameter("kon").value) == pytest.approx(1.0)
    assert float(m.get_parameter("koff").value) == pytest.approx(0.1)


def test_set_concentration_set_state_jacobian_and_bifurcate(tmp_path: Path) -> None:
    m = _load_text(AUTOLOOP_BNGL, tmp_path)
    assert m.n_species == 2
    assert m.n_reactions == 5

    # Lower branch from default initial condition
    m.reset_simulation()
    r_low = m.simulate(method="ode", t_end=5000.0, n_steps=3)
    assert r_low.observables["STAT"][-1] < 2.0
    low_state = m.get_state()
    rhs_low = m.ode_rhs(low_state)
    assert np.max(np.abs(rhs_low)) < 1e-6
    J_low = m.jacobian(low_state)
    assert J_low.shape == (2, 2)
    assert np.linalg.eigvals(J_low).real.max() < 0

    # Upper branch from explicit state override and set_concentration
    m.set_state([1.0, 9.0])
    r_high = m.simulate(method="ode", t_end=5000.0, n_steps=3)
    assert r_high.observables["STAT"][-1] > 2.0

    m.set_concentration(m.species_names[0], 0.1)
    m.set_concentration(m.species_names[1], 0.0)
    r_low2 = m.simulate(method="ode", t_end=5000.0, n_steps=3)
    assert r_low2.observables["STAT"][-1] < 2.0

    # Continuation scan (bifurcate) reveals hysteresis in the bistable window
    k_vals = np.linspace(0.02, 0.16, 15)
    m.reset_simulation()
    up = m.bifurcate("kact", k_vals, t_end=5000.0, n_steps=2)
    down = m.bifurcate("kact", k_vals[::-1], t_end=5000.0, n_steps=2)
    s_up = np.array([r.observables["STAT"][-1] for r in up.results])
    s_down = np.array([r.observables["STAT"][-1] for r in down.results])[::-1]
    bistable_idx = int(np.argmin(np.abs(k_vals - 0.07)))
    assert s_down[bistable_idx] > s_up[bistable_idx] + 1.0

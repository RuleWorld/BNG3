"""Regression tests for Issue #1128: analytical CVODE Jacobian and ILU(0)-preconditioned GMRES."""

from pathlib import Path

import numpy as np
import pytest

import bionetgen


def test_analytical_jacobian_dense_and_ilu_gmres_match_on_stiff_nonlinear_network(
    tmp_path: Path,
) -> None:
    """Dense analytical Jacobian and sparse ILU(0)-preconditioned GMRES agree tightly.

    Includes zero-order synthesis, unimolecular decay, homodimerization (2A -> A2),
    heterodimerization, fixed species ($S), and 8 orders of magnitude stiffness.
    """
    bngl = """begin model
begin parameters
  k_syn 1e-2
  k_dim 1e3
  k_undim 1e-1
  k_fast_on 1e5
  k_fast_off 1e2
  k_slow 1e-3
end parameters
begin molecule types
  S()
  A(b,p~0~1)
  B(a)
end molecule types
begin seed species
  $S() 10.0
  A(b,p~0) 50.0
  B(a) 25.0
end seed species
begin observables
  Molecules A_tot A()
  Molecules A_p A(p~1)
  Molecules A_dimer A(b!1).A(b!1)
  Molecules AB_complex A(b!1).B(a!1)
end observables
begin reaction rules
  S() -> S() + A(b,p~0) k_syn
  A(b,p~0) + A(b,p~0) <-> A(b!1,p~0).A(b!1,p~0) k_dim, k_undim
  A(b,p~0) + B(a) <-> A(b!1,p~0).B(a!1) k_fast_on, k_fast_off
  A(p~0) <-> A(p~1) k_fast_on, k_slow
end reaction rules
end model
"""
    model_path = tmp_path / "nonlinear_stiff.bngl"
    model_path.write_text(bngl, encoding="utf-8")

    model = bionetgen.load(str(model_path))
    dense = model.simulate(
        method="ode", t_end=10.0, n_steps=50, rtol=1e-9, atol=1e-12, sparse=False
    )
    sparse = model.simulate(
        method="ode", t_end=10.0, n_steps=50, rtol=1e-9, atol=1e-12, sparse=True
    )

    for name in ("A_tot", "A_p", "A_dimer", "AB_complex"):
        np.testing.assert_allclose(
            sparse.observables[name],
            dense.observables[name],
            rtol=1e-5,
            atol=1e-8,
        )
    # Fixed species S() must remain exactly 10.0 and mass conservation must hold:
    # A_tot(t) = 50 + k_syn * 10 * t
    expected_a_tot = 50.0 + 1e-2 * 10.0 * dense.time
    np.testing.assert_allclose(dense.observables["A_tot"], expected_a_tot, rtol=1e-6)
    np.testing.assert_allclose(sparse.observables["A_tot"], expected_a_tot, rtol=1e-6)


def test_ilu_preconditioned_gmres_solves_stiff_512_species_network_accurately(
    tmp_path: Path,
) -> None:
    """ILU(0)-preconditioned GMRES integrates a stiff 512-species network accurately."""
    sites = ",".join(f"s{i}~0~1" for i in range(9))
    initial = ",".join(f"s{i}~0" for i in range(9))
    rates = [1e-3, 1e-2, 1e-1, 1.0, 10.0, 1e2, 1e3, 1e4, 1e5]
    rules = "\n".join(
        f"  A(s{i}~0) <-> A(s{i}~1) {rates[i]}, {rates[i] * 0.5}" for i in range(9)
    )
    bngl = f"""begin model
begin molecule types
  A({sites})
end molecule types
begin seed species
  A({initial}) 100.0
end seed species
begin observables
  Molecules S0_on A(s0~1)
  Molecules S4_on A(s4~1)
  Molecules S8_on A(s8~1)
end observables
begin reaction rules
{rules}
end reaction rules
end model
"""
    model_path = tmp_path / "stiff_512.bngl"
    model_path.write_text(bngl, encoding="utf-8")

    model = bionetgen.load(str(model_path))
    net = model.generate_network()
    assert net.num_species == 512

    res = model.simulate(
        method="ode", t_end=10.0, n_steps=20, rtol=1e-8, atol=1e-10, sparse=True
    )
    for idx, name in ((0, "S0_on"), (4, "S4_on"), (8, "S8_on")):
        expected = 100.0 * (2.0 / 3.0) * (1.0 - np.exp(-1.5 * rates[idx] * 10.0))
        assert res.observables[name][-1] == pytest.approx(expected, rel=1e-5)


def test_analytical_functional_jacobian_dense_and_sparse_parity(
    tmp_path: Path,
) -> None:
    """Smooth functional rate laws (Sat, MM, Hill, observable feedback, time forcing)
    agree tightly between dense CVODE and sparse analytical JacTimes + ILU(0) GMRES.
    """
    bngl = """begin model
begin parameters
  vmax_sat 50.0
  km_sat 5.0
  kcat_mm 20.0
  km_mm 2.0
  vmax_hill 30.0
  kh_hill 4.0
  n_hill 2
  k_fb 1e2
  k_slow 0.1
end parameters
begin molecule types
  A()
  E()
  P()
  Q()
end molecule types
begin seed species
  A() 40.0
  E() 10.0
  P() 5.0
  Q() 2.0
end seed species
begin observables
  Molecules A_obs A()
  Molecules E_obs E()
  Molecules P_obs P()
  Molecules Q_obs Q()
end observables
begin functions
  f_fb() = k_fb / (1.0 + 0.1 * P_obs^2)
  f_drive() = k_slow * (1.0 + 0.5 * sin(time))
end functions
begin reaction rules
  A() -> P() Sat(vmax_sat, km_sat)
  A() + E() -> P() + E() MM(kcat_mm, km_mm)
  P() -> Q() Hill(vmax_hill, kh_hill, n_hill)
  Q() -> A() f_fb()
  Q() -> P() f_drive()
end reaction rules
end model
"""
    model_path = tmp_path / "functional_stiff.bngl"
    model_path.write_text(bngl, encoding="utf-8")

    model = bionetgen.load(str(model_path))
    dense = model.simulate(
        method="ode", t_end=5.0, n_steps=50, rtol=1e-9, atol=1e-12, sparse=False
    )
    sparse = model.simulate(
        method="ode", t_end=5.0, n_steps=50, rtol=1e-9, atol=1e-12, sparse=True
    )

    for name in ("A_obs", "E_obs", "P_obs", "Q_obs"):
        np.testing.assert_allclose(
            sparse.observables[name],
            dense.observables[name],
            rtol=1e-5,
            atol=1e-8,
        )
    # Conservation of A + P + Q = 47.0
    total_dense = (
        dense.observables["A_obs"]
        + dense.observables["P_obs"]
        + dense.observables["Q_obs"]
    )
    total_sparse = (
        sparse.observables["A_obs"]
        + sparse.observables["P_obs"]
        + sparse.observables["Q_obs"]
    )
    np.testing.assert_allclose(total_dense, 47.0, rtol=1e-6)
    np.testing.assert_allclose(total_sparse, 47.0, rtol=1e-6)


def test_analytical_functional_jacobian_large_128_species_dense_and_sparse(
    tmp_path: Path,
) -> None:
    """128-species (>= 100) stiff observable-coupled functional network exercises both
    dense analytical CVodeSetJacFn and sparse analytical JacTimes + ILU(0) GMRES.
    """
    sites = ",".join(f"s{i}~0~1" for i in range(7))
    initial = ",".join(f"s{i}~0" for i in range(7))
    rates = [1e-2, 1e-1, 1.0, 10.0, 1e2, 1e3, 1e4]
    rules = [
        f"  A(s{i}~0) <-> A(s{i}~1) {rates[i]}, {rates[i] * 0.5}"
        for i in range(1, 7)
    ]
    rules.insert(0, "  A(s0~0) <-> A(s0~1) f_mod(), 0.5")
    bngl = f"""begin model
begin parameters
  k_base 10.0
end parameters
begin molecule types
  A({sites})
end molecule types
begin seed species
  A({initial}) 100.0
end seed species
begin observables
  Molecules S0_on A(s0~1)
  Molecules S3_on A(s3~1)
  Molecules S6_on A(s6~1)
end observables
begin functions
  f_mod() = k_base / (1.0 + 0.02 * S6_on)
end functions
begin reaction rules
{chr(10).join(rules)}
end reaction rules
end model
"""
    model_path = tmp_path / "functional_128.bngl"
    model_path.write_text(bngl, encoding="utf-8")

    model = bionetgen.load(str(model_path))
    net = model.generate_network()
    assert net.num_species == 128

    dense = model.simulate(
        method="ode", t_end=2.0, n_steps=20, rtol=1e-8, atol=1e-10, sparse=False
    )
    sparse = model.simulate(
        method="ode", t_end=2.0, n_steps=20, rtol=1e-8, atol=1e-10, sparse=True
    )

    for name in ("S0_on", "S3_on", "S6_on"):
        np.testing.assert_allclose(
            sparse.observables[name],
            dense.observables[name],
            rtol=1e-5,
            atol=1e-7,
        )

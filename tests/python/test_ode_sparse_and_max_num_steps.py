"""Regression tests for Issue #1122: BNG2 sparse semantics and ODE max_num_steps."""

from pathlib import Path

import numpy as np
import pytest

import bionetgen
from bionetgen import _bionetgen_cpp as _cpp


def _write_simple_decay_model(path: Path, action_block: str = "") -> Path:
    bngl = f"""begin model
begin parameters
  k 1.0
end parameters
begin molecule types
  A()
end molecule types
begin seed species
  A() 100
end seed species
begin observables
  Molecules A_obs A()
end observables
begin reaction rules
  A() -> 0 k
end reaction rules
end model
{action_block}
"""
    path.write_text(bngl, encoding="utf-8")
    return path


def test_ode_options_exposes_max_num_steps() -> None:
    opts = _cpp.OdeOptions()
    assert opts.max_num_steps == 0
    opts.max_num_steps = 25000
    assert opts.max_num_steps == 25000


def test_max_num_steps_raises_and_lowers_cvode_budget_python_api(
    tmp_path: Path,
) -> None:
    """Default auto-doubling handles BNG2-scale step counts and max_num_steps overrides it."""
    model_path = _write_simple_decay_model(tmp_path / "decay.bngl")
    model = bionetgen.load(str(model_path))

    # Default auto-doubling (2000 -> 4000 -> ... -> 200000) completes a 30,000-step
    # interval automatically without needing an explicit max_num_steps override.
    res_default = model.simulate(
        method="ode",
        t_end=3.0,
        n_steps=1,
        max_step=1e-4,
        rtol=1e-8,
        atol=1e-10,
    )
    assert res_default.observables["A_obs"][-1] == pytest.approx(
        100.0 * np.exp(-3.0), rel=1e-5
    )

    # Lowering max_num_steps explicitly below what the interval needs fails closed.
    with pytest.raises(RuntimeError, match="CVODE failed with flag -1"):
        model.simulate(
            method="ode",
            t_end=3.0,
            n_steps=1,
            max_step=1e-4,
            max_num_steps=10000,
            rtol=1e-8,
            atol=1e-10,
        )

    # Raising max_num_steps explicitly above the required count succeeds accurately.
    res_explicit = model.simulate(
        method="ode",
        t_end=3.0,
        n_steps=1,
        max_step=1e-4,
        max_num_steps=35000,
        rtol=1e-8,
        atol=1e-10,
    )
    assert res_explicit.observables["A_obs"][-1] == pytest.approx(
        100.0 * np.exp(-3.0), rel=1e-5
    )

    # Tiny explicit budget also fails closed immediately.
    with pytest.raises(RuntimeError, match="CVODE failed with flag -1"):
        model.simulate(
            method="ode",
            t_end=1.5,
            n_steps=1,
            max_step=1e-2,
            max_num_steps=5,
            rtol=1e-8,
            atol=1e-10,
        )


def test_max_num_steps_bngl_simulate_action(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """BNGL simulate({method=>"ode", max_num_steps=>...}) honors max_num_steps."""
    monkeypatch.chdir(tmp_path)

    ok_path = _write_simple_decay_model(
        tmp_path / "action_ok.bngl",
        action_block=(
            "generate_network({overwrite=>1})\n"
            'simulate({method=>"ode",suffix=>"ode",t_end=>3.0,n_steps=>1,'
            "max_step=>1e-4,max_num_steps=>35000,rtol=>1e-8,atol=>1e-10})\n"
        ),
    )
    bionetgen.load(str(ok_path)).execute()
    gdat = tmp_path / "action_ok_ode.gdat"
    assert gdat.exists()
    rows = [
        line.strip()
        for line in gdat.read_text(encoding="utf-8").splitlines()
        if line.strip() and not line.strip().startswith("#")
    ]
    final_val = float(rows[-1].split()[1])
    assert final_val == pytest.approx(100.0 * np.exp(-3.0), rel=1e-5)

    low_path = _write_simple_decay_model(
        tmp_path / "action_low.bngl",
        action_block=(
            "generate_network({overwrite=>1})\n"
            'simulate({method=>"ode",suffix=>"low",t_end=>1.5,n_steps=>1,'
            "max_step=>1e-2,max_num_steps=>5,rtol=>1e-8,atol=>1e-10})\n"
        ),
    )
    with pytest.raises(RuntimeError, match="CVODE failed with flag -1"):
        bionetgen.load(str(low_path)).execute()


def test_max_num_steps_validation_and_method_restrictions(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """Invalid values or non-ODE usage of max_num_steps are rejected cleanly."""
    model_path = _write_simple_decay_model(tmp_path / "val.bngl")
    model = bionetgen.load(str(model_path))

    with pytest.raises(
        ValueError, match="max_num_steps must be a non-negative integer"
    ):
        model.simulate(method="ode", t_end=1.0, n_steps=5, max_num_steps=-1)

    with pytest.raises(TypeError, match="max_num_steps must be a non-negative integer"):
        model.simulate(method="ode", t_end=1.0, n_steps=5, max_num_steps=True)

    with pytest.raises(ValueError, match="supported only for method='ode'"):
        model.simulate(method="ssa", t_end=1.0, n_steps=5, max_num_steps=5000)

    monkeypatch.chdir(tmp_path)
    bad_ssa = _write_simple_decay_model(
        tmp_path / "bad_ssa.bngl",
        action_block=(
            "generate_network({overwrite=>1})\n"
            'simulate({method=>"ssa",t_end=>1,n_steps=>5,max_num_steps=>5000})\n'
        ),
    )
    with pytest.raises(RuntimeError, match="require an ODE simulation method"):
        bionetgen.load(str(bad_ssa)).execute()

    bad_neg = _write_simple_decay_model(
        tmp_path / "bad_neg.bngl",
        action_block=(
            "generate_network({overwrite=>1})\n"
            'simulate({method=>"ode",t_end=>1,n_steps=>5,max_num_steps=>-5})\n'
        ),
    )
    with pytest.raises(RuntimeError, match="max_num_steps"):
        bionetgen.load(str(bad_neg)).execute()


def test_large_stiff_network_over_500_species_uses_dense_by_default(
    tmp_path: Path,
) -> None:
    """A stiff >=500-species network succeeds with default sparse=False (dense CVODE).

    Previously BNG3 forced unpreconditioned GMRES at >=500 species even when
    sparse=False (violating BNG2 semantics). With 9 independent sites (2^9 = 512
    species) spanning 8 orders of magnitude in rate constants, dense CVODE
    integrates accurately and fast.
    """
    sites = ",".join(f"s{i}~0~1" for i in range(9))
    initial = ",".join(f"s{i}~0" for i in range(9))
    # Stiff rates spanning 1e-3 to 1e5 across the 9 independent sites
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

    # Default sparse=False uses dense CVODE directly (matching BNG2).
    res = model.simulate(
        method="ode", t_end=10.0, n_steps=10, rtol=1e-8, atol=1e-10, sparse=False
    )
    # Exact analytical solution for independent reversible 2-state sites:
    # P(s_i=1, t) = (kf/(kf+kr)) * (1 - exp(-(kf+kr)*t)) = (2/3) * (1 - exp(-1.5*kf*t))
    expected_s0 = 100.0 * (2.0 / 3.0) * (1.0 - np.exp(-1.5 * rates[0] * 10.0))
    expected_s8 = 100.0 * (2.0 / 3.0) * (1.0 - np.exp(-1.5 * rates[8] * 10.0))
    assert res.observables["S0_on"][-1] == pytest.approx(expected_s0, rel=1e-5)
    assert res.observables["S8_on"][-1] == pytest.approx(expected_s8, rel=1e-5)

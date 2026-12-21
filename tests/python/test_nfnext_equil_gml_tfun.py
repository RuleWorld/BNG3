"""Parity and routing tests for NFnext equilibrate, gml, tfun (inline & file-backed),
and ActionDispatch routing for populations, delays, equil, and gml.
"""

from __future__ import annotations

import math
from pathlib import Path

import numpy as np
import pytest

import bionetgen
import _bionetgen_cpp as cpp


def test_nfnext_equilibrate_reaches_steady_state_at_t0(tmp_path: Path):
    """Reversible isomerization A <-> B (kf=2, kr=1, N=300): after equilibrate=5.0,
    t=0 should already be at steady state E[A(0)] = 100, matching NFcore."""
    bngl = """begin model
begin parameters
  kf 2.0
  kr 1.0
end parameters
begin molecule types
  A()
  B()
end molecule types
begin seed species
  A() 300
  B() 0
end seed species
begin observables
  Molecules A_obs A()
  Molecules B_obs B()
end observables
begin reaction rules
  A() <-> B() kf, kr
end reaction rules
end model
"""
    p = tmp_path / "iso_equil.bngl"
    p.write_text(bngl, encoding="utf-8")
    m = bionetgen.load(str(p))

    n_runs = 20
    nx_t0 = []
    nc_t0 = []
    for seed in range(1, n_runs + 1):
        r_nx = m.simulate(method="nfnext", t_end=1.0, n_steps=2, seed=seed, equilibrate=5.0)
        r_nc = m.simulate(method="nfcore", t_end=1.0, n_steps=2, seed=seed, equilibrate=5.0)
        assert r_nx.backend == "nfnext"
        assert r_nc.backend == "nfsim"
        assert r_nx.time[0] == pytest.approx(0.0)
        assert r_nx.time[-1] == pytest.approx(1.0)
        np.testing.assert_allclose(r_nx.observables["A_obs"] + r_nx.observables["B_obs"], 300.0)
        nx_t0.append(float(r_nx.observables["A_obs"][0]))
        nc_t0.append(float(r_nc.observables["A_obs"][0]))

    m_nx, se_nx = float(np.mean(nx_t0)), float(np.std(nx_t0)) / math.sqrt(n_runs)
    m_nc, se_nc = float(np.mean(nc_t0)), float(np.std(nc_t0)) / math.sqrt(n_runs)
    # Analytical steady state: E[A] = 100
    assert abs(m_nx - 100.0) / max(se_nx, 1.0) < 4.0
    assert abs(m_nx - m_nc) / max(math.hypot(se_nx, se_nc), 1.0) < 4.0


def test_nfnext_action_gml_enforcement_and_auto(tmp_path: Path):
    base = """begin model
begin parameters
  k 0.5
end parameters
begin molecule types
  A(s~0~1)
end molecule types
begin seed species
  A(s~0) 100
end seed species
begin observables
  Molecules A1 A(s~1)
end observables
begin reaction rules
  A(s~0) -> A(s~1) k
end reaction rules
end model
"""
    # gml=50 < 100 seed particles must fail closed
    p_small = tmp_path / "gml_small.bngl"
    p_small.write_text(
        base + 'begin actions\n  simulate({method=>"nfnext", t_end=>1, n_steps=>2, seed=>1, gml=>50})\nend actions\n',
        encoding="utf-8",
    )
    with pytest.raises(RuntimeError, match="particle budget exceeded by seeds"):
        bionetgen.load(str(p_small)).execute()

    # gml=200 and gml=>"auto" both succeed
    p_ok = tmp_path / "gml_ok.bngl"
    p_ok.write_text(
        base
        + 'begin actions\n'
        + '  simulate({method=>"nfnext", prefix=>"g200", t_end=>1, n_steps=>2, seed=>1, gml=>200})\n'
        + '  simulate({method=>"nfnext", prefix=>"gauto", t_end=>1, n_steps=>2, seed=>1, gml=>"auto"})\n'
        + 'end actions\n',
        encoding="utf-8",
    )
    bionetgen.load(str(p_ok)).execute()
    assert (tmp_path / "g200.gdat").is_file()
    assert (tmp_path / "gauto.gdat").is_file()


@pytest.mark.parametrize("mode", ["inline_linear", "inline_step", "file_linear"])
def test_nfnext_tfun_observable_parity_vs_ssa(tmp_path: Path, mode: str):
    if mode == "inline_linear":
        fn_def = "rate_fn() = tfun([0, 50, 100], [0.2, 1.0, 2.0], A_obs)"
    elif mode == "inline_step":
        fn_def = 'rate_fn() = tfun([0, 50, 100], [0.2, 1.0, 2.0], A_obs, method=>"step")'
    else:
        (tmp_path / "rates.tfun").write_text("0 0.2\n50 1.0\n100 2.0\n", encoding="utf-8")
        fn_def = 'rate_fn() = tfun("rates.tfun", A_obs)'

    bngl = f"""begin model
begin parameters
  k0 1.0
end parameters
begin molecule types
  A()
  B()
end molecule types
begin seed species
  A() 100
  B() 0
end seed species
begin observables
  Molecules A_obs A()
  Molecules B_obs B()
end observables
begin functions
  {fn_def}
end functions
begin reaction rules
  A() -> B() rate_fn()
end reaction rules
end model
"""
    p = tmp_path / f"tfun_{mode}.bngl"
    p.write_text(bngl, encoding="utf-8")
    m = bionetgen.load(str(p))

    n_runs = 20
    nx_vals, ssa_vals = [], []
    for seed in range(1, n_runs + 1):
        r_nx = m.simulate(method="nfnext", t_end=1.0, n_steps=5, seed=seed)
        r_ssa = m.simulate(method="ssa", t_end=1.0, n_steps=5, seed=seed)
        assert r_nx.backend == "nfnext"
        nx_vals.append(float(r_nx.observables["B_obs"][-1]))
        ssa_vals.append(float(r_ssa.observables["B_obs"][-1]))

    m1, se1 = float(np.mean(nx_vals)), float(np.std(nx_vals)) / math.sqrt(n_runs)
    m2, se2 = float(np.mean(ssa_vals)), float(np.std(ssa_vals)) / math.sqrt(n_runs)
    assert m1 > 10.0
    z = abs(m1 - m2) / max(math.hypot(se1, se2), 1e-6)
    assert z < 3.5, f"{mode}: NFnext={m1:.2f}±{se1:.2f} vs SSA={m2:.2f}±{se2:.2f} (z={z:.2f})"


def test_action_method_nf_routes_populations_and_constant_delay_to_nfnext(tmp_path: Path, capfd):
    # 1. Population molecule type + simple population map -> routes to NFnext
    pop_bngl = tmp_path / "pop_route.bngl"
    pop_bngl.write_text(
        """begin model
begin parameters
  k 0.5
end parameters
begin molecule types
  A()
  P_A() population
end molecule types
begin seed species
  A() 50
  P_A() 50
end seed species
begin observables
  Molecules A_obs A()
  Molecules P_obs P_A()
end observables
begin population maps
  A() -> P_A() k
end population maps
begin reaction rules
  P_A() -> A() k
end reaction rules
end model
begin actions
  simulate({method=>"nf", prefix=>"pop_nf", t_end=>1.0, n_steps=>4, seed=>7, verbose=>1})
end actions
""",
        encoding="utf-8",
    )
    bionetgen.load(str(pop_bngl)).execute(verbose=True)
    err = capfd.readouterr().err
    assert "Running NFnext in-process" in err
    assert (tmp_path / "pop_nf.gdat").is_file()

    # 2. Constant delay=tau -> routes to NFnext
    delay_bngl = tmp_path / "delay_route.bngl"
    delay_bngl.write_text(
        """begin model
begin parameters
  k 1.0
end parameters
begin molecule types
  A()
  B()
end molecule types
begin seed species
  A() 50
  B() 0
end seed species
begin observables
  Molecules A_obs A()
  Molecules B_obs B()
end observables
begin reaction rules
  A() -> B() k delay=0.2
end reaction rules
end model
begin actions
  simulate({method=>"nf", prefix=>"delay_nf", t_end=>1.0, n_steps=>4, seed=>7, verbose=>1})
end actions
""",
        encoding="utf-8",
    )
    bionetgen.load(str(delay_bngl)).execute(verbose=True)
    err = capfd.readouterr().err
    assert "Running NFnext in-process" in err
    assert (tmp_path / "delay_nf.gdat").is_file()

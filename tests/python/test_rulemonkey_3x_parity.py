"""Regression tests for RuleMonkey 3.14.2 mode in BNG3 (simulate_rm / method='rm' / -rm)."""

from __future__ import annotations

from pathlib import Path

import pytest

import bionetgen


def _run_bngl(tmp_path: Path, name: str, bngl: str):
    path = tmp_path / f"{name}.bngl"
    path.write_text(bngl, encoding="utf-8")
    return bionetgen.run(str(path), out=str(tmp_path / f"{name}_out"), suppress=True)


@pytest.mark.parametrize(
    "action_line",
    [
        "simulate_rm({t_end=>2,n_steps=>4,seed=>7})",
        'simulate({method=>"rm",t_end=>2,n_steps=>4,seed=>7})',
        'simulate({method=>"rulemonkey",t_end=>2,n_steps=>4,seed=>7})',
        'simulate_nf({t_end=>2,n_steps=>4,seed=>7,param=>"-rm"})',
    ],
)
def test_rulemonkey_dispatch_homodimer(tmp_path, action_line):
    """All RuleMonkey entry points execute homodimer binding with exact conservation."""
    bngl = f"""
begin model
begin parameters
    kf 0.01
    kr 0.1
end parameters
begin molecule types
    A(b)
end molecule types
begin seed species
    A(b) 50
end seed species
begin observables
    Molecules A_free A(b)
    Molecules A_dimer A(b!1).A(b!1)
end observables
begin reaction rules
    A(b) + A(b) <-> A(b!1).A(b!1) kf, kr
end reaction rules
end model
{action_line}
"""
    res = _run_bngl(tmp_path, "rm_homodimer", bngl)
    a_free = float(res[0]["A_free"][-1])
    a_dimer = float(res[0]["A_dimer"][-1])
    # A_dimer is Molecules observable matching each dimer twice, so A_free + A_dimer == 50
    assert a_free + a_dimer == pytest.approx(50.0)
    assert a_dimer > 0.0


def test_rulemonkey_mm_km_zero_singularity(tmp_path):
    """RuleMonkey 3.x MM branch handles Km == 0 removable singularity as kcat * min(S, E)."""
    bngl = """
begin model
begin parameters
    kcat 0.5
    Km 0
end parameters
begin molecule types
    S(p~0~1)
    E()
end molecule types
begin seed species
    S(p~0) 40
    E() 10
end seed species
begin observables
    Molecules S0 S(p~0)
    Molecules S1 S(p~1)
end observables
begin reaction rules
    S(p~0) + E() -> S(p~1) + E() MM(kcat, Km)
end reaction rules
end model
simulate_rm({t_end=>5,n_steps=>5,seed=>11})
"""
    res = _run_bngl(tmp_path, "rm_mm_km0", bngl)
    s0 = float(res[0]["S0"][-1])
    s1 = float(res[0]["S1"][-1])
    assert s0 + s1 == pytest.approx(40.0)
    assert s1 > 10.0


def test_rulemonkey_fixed_species_equivalent_components_and_self_bond(tmp_path):
    """RuleMonkey 3.14.2 #191: fixed $ species holds exact count with self-bonds."""
    bngl = """
begin model
begin parameters
    k_close 0.2
    k_open 0.1
end parameters
begin molecule types
    A(a,b)
end molecule types
begin seed species
    $A(a,b) 50
end seed species
begin observables
    Molecules A_open A(a,b)
    Molecules A_closed A(a!1,b!1)
end observables
begin reaction rules
    A(a,b) <-> A(a!1,b!1) k_close, k_open
end reaction rules
end model
simulate_rm({t_end=>5,n_steps=>5,seed=>3})
"""
    res = _run_bngl(tmp_path, "rm_fixed_selfbond", bngl)
    # Fixed $A(a,b) must stay clamped at 50 while self-bonded A(a!1,b!1) accumulates
    assert float(res[0]["A_open"][-1]) == pytest.approx(50.0)
    assert float(res[0]["A_closed"][-1]) > 0.0


def test_rulemonkey_compartment_scaling_parity_with_nfcore(tmp_path):
    """RuleMonkey preserves 1/V scaling for dynamic adjacent-membrane binding and compartmental MM."""
    binding_bngl = """
begin model
begin parameters
    kf 1.0
end parameters
begin compartments
    EC 3 1000
    PM 2 1 EC
end compartments
begin molecule types
    A(b)
    B(a)
end molecule types
begin seed species
    A(b)@EC 100
    B(a)@EC 100
end seed species
begin observables
    Molecules AB A(b!1).B(a!1)
end observables
begin reaction rules
    A(b)@EC + B(a)@EC -> A(b!1).B(a!1)@EC kf
end reaction rules
end model
"""
    rm_bind = _run_bngl(
        tmp_path,
        "rm_comp_bind",
        binding_bngl + "simulate_rm({t_end=>0.1,n_steps=>5,seed=>42})\n",
    )
    nf_bind = _run_bngl(
        tmp_path,
        "nf_comp_bind",
        binding_bngl + "simulate_nf({t_end=>0.1,n_steps=>5,seed=>42})\n",
    )
    assert float(rm_bind[0]["AB"][-1]) == pytest.approx(float(nf_bind[0]["AB"][-1]))
    assert float(rm_bind[0]["AB"][-1]) < 10.0

    mm_bngl = """
begin model
begin parameters
    kcat 1.0
    Km 50.0
end parameters
begin compartments
    cell 3 1000
end compartments
begin molecule types
    S(p~0~1)
    E()
end molecule types
begin seed species
    @cell:S(p~0) 100
    @cell:E() 100
end seed species
begin observables
    Molecules S1 S(p~1)
end observables
begin reaction rules
    @cell:S(p~0) + @cell:E() -> @cell:S(p~1) + @cell:E() MM(kcat, Km)
end reaction rules
end model
"""
    rm_mm = _run_bngl(
        tmp_path,
        "rm_comp_mm",
        mm_bngl + "simulate_rm({t_end=>1.0,n_steps=>5,seed=>42})\n",
    )
    nf_mm = _run_bngl(
        tmp_path,
        "nf_comp_mm",
        mm_bngl + "simulate_nf({t_end=>1.0,n_steps=>5,seed=>42})\n",
    )
    assert float(rm_mm[0]["S1"][-1]) == pytest.approx(float(nf_mm[0]["S1"][-1]))
    assert float(rm_mm[0]["S1"][-1]) < 5.0

"""Round 3 parser/core regression tests for p3-parser-core fixes."""

from __future__ import annotations

import math
import os
import shutil
import subprocess
from pathlib import Path

import pytest


def _find_bng_cpp() -> Path:
    configured = os.environ.get("BNG_CPP")
    if configured:
        path = Path(configured)
        if path.is_file():
            return path
    repo_root = Path(__file__).resolve().parents[2]
    for rel in (
        "build/cpp/bng_cpp.exe",
        "build/cpp/bng_cpp",
        "build/bng_cpp.exe",
        "build/bng_cpp",
    ):
        candidate = repo_root / rel
        if candidate.is_file():
            return candidate
    found = shutil.which("bng_cpp")
    assert found is not None, "bng_cpp CLI binary not found"
    return Path(found)


def _run_bng_cpp(
    bngl: Path,
    outdir: Path,
    cwd: Path | None = None,
    extra_env: dict[str, str] | None = None,
) -> subprocess.CompletedProcess[str]:
    bng_cpp = _find_bng_cpp()
    outdir.mkdir(parents=True, exist_ok=True)
    env = dict(os.environ)
    if extra_env:
        env.update(extra_env)
    return subprocess.run(
        [str(bng_cpp), bngl.as_posix(), "--outdir", outdir.as_posix()],
        cwd=cwd.as_posix() if cwd is not None else None,
        env=env,
        capture_output=True,
        text=True,
        check=False,
    )


def _read_table(path: Path) -> tuple[list[str], list[list[float]]]:
    headers: list[str] = []
    rows: list[list[float]] = []
    for raw in path.read_text(encoding="utf-8").splitlines():
        line = raw.strip()
        if not line:
            continue
        if line.startswith("#"):
            headers = line[1:].split()
            continue
        rows.append([float(tok) for tok in line.split()])
    return headers, rows


def test_r3_core_01_duplicate_component_unary_state_change_emits_reactions(
    tmp_path: Path,
) -> None:
    bngl = tmp_path / "dup_sites.bngl"
    bngl.write_text(
        """begin model
begin molecule types
  A(b~0~1,b~0~1,b~0~1)
end molecule types
begin seed species
  A(b~0,b~0,b~0) 100
end seed species
begin observables
  Molecules A000 A(b~0,b~0,b~0)
  Molecules A100 A(b~1,b~0,b~0)
end observables
begin reaction rules
  A(b~0,b~0,b~0) -> A(b~1,b~0,b~0) 1.0
end reaction rules
end model
generate_network({overwrite=>1})
simulate({method=>"ode",t_end=>0.5,n_steps=>2})
""",
        encoding="utf-8",
    )
    proc = _run_bng_cpp(bngl, tmp_path)
    assert proc.returncode == 0, proc.stderr + proc.stdout

    net_text = (tmp_path / "dup_sites.net").read_text(encoding="utf-8")
    assert "3*rateLaw1" in net_text

    headers, rows = _read_table(tmp_path / "dup_sites.gdat")
    assert rows[-1][headers.index("A000")] == pytest.approx(
        6.0 * 100.0 * math.exp(-1.5), rel=1e-4
    )
    assert rows[-1][headers.index("A100")] == pytest.approx(
        2.0 * 100.0 * (1.0 - math.exp(-1.5)), rel=1e-4
    )


def test_r3_core_02_unmangle_keyword_molecule_component_and_state(
    tmp_path: Path,
) -> None:
    bngl = tmp_path / "kw_mol_sim.bngl"
    bngl.write_text(
        """begin model
begin parameters
  model 2.0
  species 3.0
end parameters
begin molecule types
  model()
  species(method~0~1)
end molecule types
begin seed species
  model 10
  species(method~0) 5
end seed species
begin observables
  Molecules M1 model
  Molecules M2 species(method~0)
end observables
begin reaction rules
  model -> 0 model
  species(method~0) -> species(method~1) species
end reaction rules
end model
generate_network({overwrite=>1})
simulate({method=>"ode",t_end=>0.5,n_steps=>2})
""",
        encoding="utf-8",
    )
    proc = _run_bng_cpp(bngl, tmp_path)
    assert proc.returncode == 0, proc.stderr + proc.stdout

    net_text = (tmp_path / "kw_mol_sim.net").read_text(encoding="utf-8")
    assert "__bng3_kw_" not in net_text
    assert "model()" in net_text
    assert "species(method~0)" in net_text

    headers, rows = _read_table(tmp_path / "kw_mol_sim.gdat")
    assert rows[-1][headers.index("M1")] == pytest.approx(
        10.0 * math.exp(-2.0 * 0.5), rel=1e-4
    )
    assert rows[-1][headers.index("M2")] == pytest.approx(
        5.0 * math.exp(-3.0 * 0.5), rel=1e-4
    )

    comp_state_bngl = tmp_path / "kw_comp_state_net.bngl"
    comp_state_bngl.write_text(
        """begin model
begin parameters
  ode 3.0
  end 4.0
end parameters
begin molecule types
  A(ode~end~0)
end molecule types
begin seed species
  A(ode~end) 5
end seed species
begin observables
  Molecules M_ode A(ode~end)
end observables
begin reaction rules
  A(ode~end) -> A(ode~0) ode
end reaction rules
end model
generate_network({overwrite=>1})
""",
        encoding="utf-8",
    )
    proc_cs = _run_bng_cpp(comp_state_bngl, tmp_path)
    assert proc_cs.returncode == 0, proc_cs.stderr + proc_cs.stdout
    cs_net = (tmp_path / "kw_comp_state_net.net").read_text(encoding="utf-8")
    assert "__bng3_kw_" not in cs_net
    assert "1 A(ode~end) 5" in cs_net
    assert "2 A(ode~0) 0" in cs_net
    assert "1 1 2 ode" in cs_net
    assert "1 M_ode 1" in cs_net


# Note: `-2^k == (-2)^k` is the pinned BNG3 expression contract
# (see tests/cpp/test_expression_evaluator.cpp:635,
# tests/cpp/test_reaction_rule_expansion.cpp:1173, and
# tests/cpp/test_bng_cpp_setparameter_language_boundary.cmake).


def test_r3_core_04_unit_annotated_param_in_seed_species(tmp_path: Path) -> None:
    bngl = tmp_path / "seed_param_molar.bngl"
    bngl.write_text(
        """begin model
  setOption("units", "strict")
  setOption("NumberPerQuantityUnit", 6.02214076e23)
  begin parameters
    Vc 1 [fL]
    A0 1.660538863127e-7 [M]
    k 1 [s^-1]
  end parameters
  begin compartments
    cell 3 Vc [fL]
  end compartments
  begin molecule types
    A()
  end molecule types
  begin seed species
    A()@cell A0
  end seed species
  begin observables
    Molecules A_count A()@cell
  end observables
  begin reaction rules
    A()@cell -> 0 k
  end reaction rules
end model
generate_network({overwrite=>1})
simulate({method=>"ode",t_end=>1,n_steps=>1})
""",
        encoding="utf-8",
    )
    proc = _run_bng_cpp(bngl, tmp_path)
    assert proc.returncode == 0, proc.stderr + proc.stdout

    headers, rows = _read_table(tmp_path / "seed_param_molar.gdat")
    idx = headers.index("A_count")
    assert rows[0][idx] == pytest.approx(100.0, rel=1e-5)
    assert rows[-1][idx] == pytest.approx(100.0 * math.exp(-1.0), rel=1e-4)


def test_r3_core_05_2d_bimolecular_and_compartmentless_unit_rates(
    tmp_path: Path,
) -> None:
    bngl_2d = tmp_path / "rate_2d.bngl"
    bngl_2d.write_text(
        """begin model
  setOption("units", "strict")
  setOption("NumberPerQuantityUnit", 6.02214076e23)
  begin units
    unit um2 = um^2
    unit um3 = um^3
    unit k2d = um2 / (item * second)
    unit surf_conc = item / um2
  end units
  begin parameters
    V_ec 1000 [um3]
    A_pm 10.0 [um2]
    k_on 0.1 [k2d]
    R0 100 [item]
    L0 10 [surf_conc]
  end parameters
  begin compartments
    EC 3 V_ec [um3]
    PM 2 A_pm [um2]
  end compartments
  begin molecule types
    R(l)
    L(r)
  end molecule types
  begin seed species
    @PM:R(l) R0
    @PM:L(r) L0
  end seed species
  begin observables
    Molecules RL @PM:R(l!1).L(r!1)
  end observables
  begin reaction rules
    @PM:R(l) + @PM:L(r) -> @PM:R(l!1).L(r!1) k_on
  end reaction rules
end model
generate_network({overwrite=>1})
simulate({method=>"ode",t_end=>0.5,n_steps=>2})
""",
        encoding="utf-8",
    )
    proc_2d = _run_bng_cpp(bngl_2d, tmp_path)
    assert proc_2d.returncode == 0, proc_2d.stderr + proc_2d.stdout

    # R0 = 100 items, L0 = 10/um2 * 10 um2 = 100 items; effective k_eff = k_on / A_pm = 0.01 / item / s.
    # For R + L -> RL with R0 = L0 = 100: RL(t) = 100 - 100 / (1 + 100 * 0.01 * t).
    headers_2d, rows_2d = _read_table(tmp_path / "rate_2d.gdat")
    expected_rl = 100.0 - 100.0 / (1.0 + 100.0 * 0.01 * 0.5)
    assert rows_2d[-1][headers_2d.index("RL")] == pytest.approx(expected_rl, rel=1e-4)

    bngl_nocomp = tmp_path / "rate_nocomp.bngl"
    bngl_nocomp.write_text(
        """begin model
  setOption("units", "strict")
  begin parameters
    k 1 [s^-1]
  end parameters
  begin molecule types
    A(b~0~1)
  end molecule types
  begin seed species
    A(b~0) 100 [item]
  end seed species
  begin observables
    Molecules A0 A(b~0)
  end observables
  begin reaction rules
    A(b~0) -> A(b~1) k
  end reaction rules
end model
generate_network({overwrite=>1})
simulate({method=>"ode",t_end=>1.0,n_steps=>2})
""",
        encoding="utf-8",
    )
    proc_nocomp = _run_bng_cpp(bngl_nocomp, tmp_path)
    assert proc_nocomp.returncode == 0, proc_nocomp.stderr + proc_nocomp.stdout
    headers_nc, rows_nc = _read_table(tmp_path / "rate_nocomp.gdat")
    assert rows_nc[-1][headers_nc.index("A0")] == pytest.approx(
        100.0 * math.exp(-1.0), rel=1e-4
    )


def test_r3_core_06_hybrid_barrier_folded_into_user_function_arrhenius(
    tmp_path: Path,
) -> None:
    model_body = """begin parameters
  Ea0 1.0
  phi 0.5
  dG_bind -2.0
  E_barr 3.0
end parameters
begin molecule types
  A(b)
  B(a)
  {pop}
end molecule types
begin functions
  f_rate() = Arrhenius(phi, Ea0)
end functions
begin seed species
  A(b) 100
  B(a) 100
end seed species
begin observables
  Molecules AB A(b!1).B(a!1)
  Molecules Afree A(b)
end observables
begin energy patterns
  A(b!1).B(a!1) dG_bind
end energy patterns
begin barrier patterns
  A(b) + B(a) -> A(b!1).B(a!1) E_barr
end barrier patterns
{pop_maps}
begin reaction rules
  A(b) + B(a) <-> A(b!1).B(a!1) f_rate()
end reaction rules
end model
"""
    hyb = tmp_path / "hyb_fn_barrier.bngl"
    hyb.write_text(
        "begin model\n"
        + model_body.format(
            pop="  PopA() population",
            pop_maps="begin population maps\n  A(b) -> PopA() 10\nend population maps",
        )
        + 'generate_hybrid_model({overwrite=>1,suffix=>"hpp"})\n',
        encoding="utf-8",
    )
    proc_hyb = _run_bng_cpp(hyb, tmp_path, extra_env={"BNG_NFSIM_GENERAL_ENERGY": "1"})
    assert proc_hyb.returncode == 0, proc_hyb.stderr + proc_hyb.stdout

    hpp_text = (tmp_path / "hyb_fn_barrier_hpp.bngl").read_text(encoding="utf-8")
    hpp_run = tmp_path / "hyb_fn_barrier_hpp_run.bngl"
    hpp_run.write_text(
        hpp_text
        + '\ngenerate_network({overwrite=>1})\nsimulate({method=>"ode",t_end=>2.0,n_steps=>4,prefix=>"hyb_out"})\n',
        encoding="utf-8",
    )
    proc_hpp_ode = _run_bng_cpp(
        hpp_run, tmp_path, extra_env={"BNG_NFSIM_GENERAL_ENERGY": "1"}
    )
    assert proc_hpp_ode.returncode == 0, proc_hpp_ode.stderr + proc_hpp_ode.stdout

    atom = tmp_path / "atom_fn_barrier.bngl"
    atom.write_text(
        "begin model\n"
        + model_body.format(pop="", pop_maps="")
        + '\ngenerate_network({overwrite=>1})\nsimulate({method=>"ode",t_end=>2.0,n_steps=>4,prefix=>"atom_out"})\n',
        encoding="utf-8",
    )
    proc_atom = _run_bng_cpp(
        atom, tmp_path, extra_env={"BNG_NFSIM_GENERAL_ENERGY": "1"}
    )
    assert proc_atom.returncode == 0, proc_atom.stderr + proc_atom.stdout

    h_hyb, r_hyb = _read_table(tmp_path / "hyb_out.gdat")
    h_atom, r_atom = _read_table(tmp_path / "atom_out.gdat")
    assert r_hyb[-1][h_hyb.index("AB")] == pytest.approx(
        r_atom[-1][h_atom.index("AB")], rel=1e-4
    )
    assert r_hyb[-1][h_hyb.index("Afree")] == pytest.approx(
        r_atom[-1][h_atom.index("Afree")], rel=1e-4
    )

    # Verify effective barrier-folded forward rate exp(-(Ea0 + E_barr + 0.5 * dG_bind)) = exp(-3).
    hyb_net = (tmp_path / "hyb_fn_barrier_hpp_run.net").read_text(encoding="utf-8")
    assert f"{math.exp(-3.0):.6f}" in hyb_net


def test_r3_core_07_hybrid_matchonce_population_duplicate_sites(
    tmp_path: Path,
) -> None:
    bngl = tmp_path / "hyb_matchonce.bngl"
    bngl.write_text(
        """begin model
begin molecule types
  A(b~0~1,b~0~1)
  PopA0() population
end molecule types
begin population maps
  A(b~0,b~0) -> PopA0() 0
end population maps
begin seed species
  A(b~0,b~0) 200
end seed species
begin observables
  Molecules A00 A(b~0,b~0)
  Species A00_sp A(b~0,b~0)
end observables
begin reaction rules
  A(b~0) -> A(b~1) 1.0 MatchOnce
end reaction rules
end model
generate_hybrid_model({overwrite=>1,suffix=>"hpp"})
""",
        encoding="utf-8",
    )
    proc = _run_bng_cpp(bngl, tmp_path)
    assert proc.returncode == 0, proc.stderr + proc.stdout

    hpp_text = (tmp_path / "hyb_matchonce_hpp.bngl").read_text(encoding="utf-8")
    assert "_rateLaw" not in hpp_text

    hpp_run = tmp_path / "hyb_matchonce_hpp_run.bngl"
    hpp_run.write_text(
        hpp_text
        + '\ngenerate_network({overwrite=>1})\nsimulate({method=>"ode",t_end=>0.5,n_steps=>2,prefix=>"mo_hyb"})\n',
        encoding="utf-8",
    )
    proc_ode = _run_bng_cpp(hpp_run, tmp_path)
    assert proc_ode.returncode == 0, proc_ode.stderr + proc_ode.stdout

    headers, rows = _read_table(tmp_path / "mo_hyb.gdat")
    assert rows[-1][headers.index("A00_sp")] == pytest.approx(
        200.0 * math.exp(-0.5), rel=1e-4
    )
    assert rows[-1][headers.index("A00")] == pytest.approx(
        2.0 * 200.0 * math.exp(-0.5), rel=1e-4
    )


def test_r3_core_08_unit_equals_syntax_and_line_continuations(
    tmp_path: Path,
) -> None:
    bngl = tmp_path / "unit_eq_cont.bngl"
    bngl.write_text(
        """begin model
  setOption("units", "strict")
  setOption("NumberPerQuantityUnit", 6.02214076e23)
  begin parameters
    Vc=1 [fL]
    k=10 [s^-1]
  end parameters
  begin compartments
    cell 3 Vc [fL]
  end compartments
  begin molecule types
    A(b~0~1)
  end molecule types
  begin seed species
    A(b~0)@cell \\ # continued seed line
      100 [item]
  end seed species
  begin observables
    Molecules A0 A(b~0)@cell
  end observables
  begin reaction rules
    A(b~0)@cell -> A(b~1)@cell k
  end reaction rules
end model
generate_network({overwrite=>1})
simulate({method=>"ode",t_end=>0.2,n_steps=>2})
""",
        encoding="utf-8",
    )
    proc = _run_bng_cpp(bngl, tmp_path)
    assert proc.returncode == 0, proc.stderr + proc.stdout

    headers, rows = _read_table(tmp_path / "unit_eq_cont.gdat")
    assert rows[0][headers.index("A0")] == pytest.approx(100.0, rel=1e-6)
    assert rows[-1][headers.index("A0")] == pytest.approx(
        100.0 * math.exp(-2.0), rel=1e-4
    )


def test_r3_corpus_01_mixed_loose_actions_and_begin_actions(
    tmp_path: Path,
) -> None:
    bngl = tmp_path / "mixed_actions.bngl"
    bngl.write_text(
        """begin model
begin parameters
  k 1.0
end parameters
begin molecule types
  A()
end molecule types
begin seed species
  A() 10
end seed species
begin observables
  Molecules A_obs A()
end observables
begin reaction rules
  A() -> 0 k
end reaction rules
end model
setParameter("k", 2.0);
generate_network({overwrite=>1})
begin actions
  simulate({method=>"ode",t_end=>0.5,n_steps=>2,suffix=>"in_block"})
end actions
simulate({method=>"ode",t_end=>1.0,n_steps=>2,suffix=>"after_block"})
""",
        encoding="utf-8",
    )
    proc = _run_bng_cpp(bngl, tmp_path)
    assert proc.returncode == 0, proc.stderr + proc.stdout

    h1, r1 = _read_table(tmp_path / "mixed_actions_in_block.gdat")
    assert r1[-1][h1.index("A_obs")] == pytest.approx(
        10.0 * math.exp(-2.0 * 0.5), rel=1e-4
    )
    h2, r2 = _read_table(tmp_path / "mixed_actions_after_block.gdat")
    assert r2[-1][h2.index("A_obs")] == pytest.approx(10.0 * math.exp(-3.0), rel=1e-4)


def test_high_stoichiometry_rule_symmetry_factors_without_factorial_blowup():
    """Connected-component wreath-product symmetry avoids k! enumeration and OOM."""
    import time
    import bionetgen._bionetgen_cpp as cpp

    lhs_hi = " + ".join(["A()"] * 20 + ["B()"] * 15)
    rhs_hi = " + ".join(["C()"] * 20 + ["D()"] * 15)
    bngl = f"""begin model
begin parameters
  k1 1.0
  k2 2.0
end parameters
begin molecule types
  A()
  B()
  C()
  D()
  E(b)
  Cat()
end molecule types
begin seed species
  A() 25
  B() 20
  C() 0
  D() 0
  E(b) 10
  Cat() 5
end seed species
begin reaction rules
  high_stoich: {lhs_hi} -> {rhs_hi} k1
  cat_dimer: Cat() + Cat() + E(b) + E(b) -> Cat() + Cat() + E(b!1).E(b!1) k2
end reaction rules
end model
"""
    t0 = time.perf_counter()
    model = cpp.parse_string(bngl)
    net = cpp.generate_network(model, max_iter=2)
    elapsed = time.perf_counter() - t0
    assert elapsed < 5.0, f"Rule symmetry computation regressed: {elapsed:.2f}s"
    assert net.num_reactions == 2
    by_rule = dict(zip(net.reaction_rules, net.reaction_factors))
    assert by_rule["R2"] == pytest.approx(0.25, rel=1e-12, abs=0.0)
    expected_hi = 1.0 / (float(math.factorial(20)) * float(math.factorial(15)))
    assert by_rule["R1"] == pytest.approx(expected_hi, rel=1e-12, abs=0.0)


def test_cross_volume_totalrate_and_species_prefix_replacement_rules() -> None:
    """Verify cross-volume 3D rules with shifted indices, intra-compartment bonds, and replacement transport."""
    import bionetgen._bionetgen_cpp as cpp

    bngl = """begin model
begin parameters
  k 0.5
end parameters
begin compartments
  C1 3 1.0
  C2 3 1.0
end compartments
begin molecule types
  X()
  Y()
  Z()
  A(b)
  B(a)
  C(a)
end molecule types
begin seed species
  @C1:X() 10
  @C1:Y() 10
  @C2:Z() 10
  @C1:A(b!1).B(a!1) 10
  @C2:A(b) 10
end seed species
begin reaction rules
  shifted_idx: @C1:X() + @C1:Y() + @C2:Z() -> @C1:X() + @C1:X() + @C1:Y() + @C2:Z() k TotalRate
  intra_bond: @C1:X() + @C2:A(b) -> @C1:Y() + @C2:A(b!1).C(a!1) k TotalRate
  totalrate_transport: @C1:X() + @C2:Z() -> @C2:X() + @C2:Z() k TotalRate
  prefix_replace: @C1:A(b!1).B(a!1) -> @C2:A(b!1).C(a!1) k TotalRate
end reaction rules
end model
"""
    model = cpp.parse_string(bngl)
    net = cpp.generate_network(model, max_iter=2)
    assert net.num_reactions == 4
    assert "@C2::A(b!1).C(a!1)" in net.species_names
    assert "@C2::X()" in net.species_names

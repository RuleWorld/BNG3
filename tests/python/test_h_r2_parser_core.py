"""Round 2 parser/core regression tests for p2-parser-core fixes."""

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


def test_r2_corpus_01_legacy_headers_preserve_compartment_named_end(
    tmp_path: Path,
) -> None:
    bngl = tmp_path / "end_comp.bngl"
    bngl.write_text(
        """Begin model
Begin parameters
  Vol_EC 100
  Vol_PM 10
  Vol_End 5
End parameters
Begin compartments
  EC 3 Vol_EC
  End_M 2 Vol_PM EC
  End 3 Vol_End End_M
End compartments
Begin molecule types
  A(s~0~1)
End molecule types
Begin seed species
  @End:A(s~0) 25
End seed species
Begin observables
  Molecules A_end @End:A()
End observables
Begin reaction rules
  A(s~0) -> A(s~1) 0.5
End reaction rules
End model
generate_network({overwrite=>1})
""",
        encoding="utf-8",
    )
    proc = _run_bng_cpp(bngl, tmp_path)
    assert proc.returncode == 0, proc.stderr + proc.stdout
    net_text = (tmp_path / "end_comp.net").read_text(encoding="utf-8")
    assert "End\t3\t5\tEnd_M" in net_text or "End 3 5 End_M" in net_text
    assert "@End::A(s~0)" in net_text


def test_r2_core_09_unmangle_keywords_and_tfun_trailing_commas(tmp_path: Path) -> None:
    kw_bngl = tmp_path / "kw_comp_obs.bngl"
    kw_bngl.write_text(
        """begin model
begin parameters
  ode 5.0
  end 2.0
end parameters
begin compartments
  ode 3 10
end compartments
begin molecule types
  A()
end molecule types
begin seed species
  @ode:A() 10
end seed species
begin observables
  Molecules end A()
end observables
begin reaction rules
  R1: @ode:A() -> 0 ode
end reaction rules
end model
generate_network({overwrite=>1})
""",
        encoding="utf-8",
    )
    proc_kw = _run_bng_cpp(kw_bngl, tmp_path)
    assert proc_kw.returncode == 0, proc_kw.stderr + proc_kw.stdout
    net_text = (tmp_path / "kw_comp_obs.net").read_text(encoding="utf-8")
    assert "__bng3_kw_" not in net_text
    assert "ode" in net_text
    assert any(line.split()[:2] == ["1", "end"] for line in net_text.splitlines())

    tfun_bngl = tmp_path / "tfun_trailing_comma.bngl"
    tfun_bngl.write_text(
        """begin model
begin molecule types
  A()
end molecule types
begin seed species
  A() 0
end seed species
begin observables
  Molecules A_obs A()
end observables
begin functions
  ramp() = tfun([0, 1,], [10, 20,], time)
end functions
begin reaction rules
  0 -> A() ramp()
end reaction rules
end model
generate_network({overwrite=>1})
simulate({method=>"ode",t_end=>1.0,n_steps=>2})
""",
        encoding="utf-8",
    )
    proc_tfun = _run_bng_cpp(tfun_bngl, tmp_path)
    assert proc_tfun.returncode == 0, proc_tfun.stderr + proc_tfun.stdout
    headers, rows = _read_table(tmp_path / "tfun_trailing_comma.gdat")
    idx = headers.index("A_obs")
    assert rows[-1][idx] == pytest.approx(15.0, rel=1e-4)


def test_r2_core_01_hybrid_arrhenius_barrier_folded_into_pop_rules(
    tmp_path: Path,
) -> None:
    model_body = """begin parameters
  k 1
  e_val -2
  b_val 1.2
  phi 0.3
  Ea0 1.5
end parameters
begin molecule types
  A(x)
  B(y)
  {pop}
end molecule types
begin seed species
  A(x) 500
  B(y) 500
end seed species
begin observables
  Molecules AB A(x!1).B(y!1)
  Molecules Afree {afree}
end observables
begin energy patterns
  A(x!1).B(y!1) e_val
end energy patterns
begin barrier patterns
  bind_bar: A(x) + B(y) -> A(x!1).B(y!1) b_val
end barrier patterns
{pop_maps}
begin reaction rules
  R1: A(x) + B(y) <-> A(x!1).B(y!1) Arrhenius(phi, Ea0)
end reaction rules
end model
"""
    hybrid_bngl = tmp_path / "hyb_barrier.bngl"
    hybrid_bngl.write_text(
        "begin model\n"
        + model_body.format(
            pop="  pop_A population",
            afree="A(x)",
            pop_maps="begin population maps\n  A(x) -> pop_A() k\nend population maps",
        )
        + 'generate_hybrid_model({overwrite=>1,suffix=>"hpp"})\n',
        encoding="utf-8",
    )
    proc_hyb = _run_bng_cpp(
        hybrid_bngl, tmp_path, extra_env={"BNG_NFSIM_GENERAL_ENERGY": "1"}
    )
    assert proc_hyb.returncode == 0, proc_hyb.stderr + proc_hyb.stdout

    hpp_bngl = tmp_path / "hyb_barrier_hpp.bngl"
    assert hpp_bngl.is_file()
    hpp_text = hpp_bngl.read_text(encoding="utf-8")
    assert "begin barrier patterns" in hpp_text
    assert "b_val" in hpp_text

    hpp_run = tmp_path / "hyb_barrier_hpp_run.bngl"
    hpp_run.write_text(
        hpp_text
        + "\ngenerate_network({overwrite=>1})\n"
        + 'simulate({method=>"ode",t_end=>0.2,n_steps=>4,prefix=>"hyb_out"})\n',
        encoding="utf-8",
    )
    proc_hpp_ode = _run_bng_cpp(
        hpp_run, tmp_path, extra_env={"BNG_NFSIM_GENERAL_ENERGY": "1"}
    )
    assert proc_hpp_ode.returncode == 0, proc_hpp_ode.stderr + proc_hpp_ode.stdout

    atom_bngl = tmp_path / "atom_barrier.bngl"
    atom_bngl.write_text(
        "begin model\n"
        + model_body.format(pop="", afree="A(x)", pop_maps="")
        + "\ngenerate_network({overwrite=>1})\n"
        + 'simulate({method=>"ode",t_end=>0.2,n_steps=>4,prefix=>"atom_out"})\n',
        encoding="utf-8",
    )
    proc_atom = _run_bng_cpp(
        atom_bngl, tmp_path, extra_env={"BNG_NFSIM_GENERAL_ENERGY": "1"}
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
    # Forward effective rate is exp(-((1.5 + 1.2) + 0.3 * (-2))) = exp(-2.1).
    hyb_net = (tmp_path / "hyb_barrier_hpp_run.net").read_text(encoding="utf-8")
    assert f"{math.exp(-2.1):.6f}" in hyb_net


def test_r2_core_02_hybrid_homodimer_dissociation_plain_and_arrhenius(
    tmp_path: Path,
) -> None:
    # Plain mass-action homodimer dissociation
    plain_template = """begin model
begin parameters
  k 1
  kf 0.1
  kr 0.2
end parameters
begin molecule types
  A(b)
  {pop}
end molecule types
begin seed species
  A(b) 100
end seed species
begin observables
  Molecules Dim A(b!1).A(b!1)
  Molecules Mono {mono}
end observables
{pop_maps}
begin reaction rules
  R1: A(b) + A(b) <-> A(b!1).A(b!1) kf, kr
end reaction rules
end model
"""
    plain_hyb = tmp_path / "plain_homodimer.bngl"
    plain_hyb.write_text(
        plain_template.format(
            pop="pop_A population",
            mono="A(b)",
            pop_maps="begin population maps\n  A(b) -> pop_A() k\nend population maps",
        )
        + 'generate_hybrid_model({overwrite=>1,suffix=>"hpp"})\n',
        encoding="utf-8",
    )
    proc = _run_bng_cpp(plain_hyb, tmp_path)
    assert proc.returncode == 0, proc.stderr + proc.stdout
    plain_hpp_text = (tmp_path / "plain_homodimer_hpp.bngl").read_text(encoding="utf-8")
    assert "0.5 * kr" not in plain_hpp_text and "(0.5 * kr)" not in plain_hpp_text

    plain_hpp_run = tmp_path / "plain_hpp_run.bngl"
    plain_hpp_run.write_text(
        plain_hpp_text
        + '\ngenerate_network({overwrite=>1})\nsimulate({method=>"ode",t_end=>1.0,n_steps=>4,prefix=>"p_hyb"})\n',
        encoding="utf-8",
    )
    assert _run_bng_cpp(plain_hpp_run, tmp_path).returncode == 0

    plain_atom = tmp_path / "plain_atom.bngl"
    plain_atom.write_text(
        plain_template.format(pop="", mono="A(b)", pop_maps="")
        + '\ngenerate_network({overwrite=>1})\nsimulate({method=>"ode",t_end=>1.0,n_steps=>4,prefix=>"p_atom"})\n',
        encoding="utf-8",
    )
    assert _run_bng_cpp(plain_atom, tmp_path).returncode == 0

    hp_h, rp_h = _read_table(tmp_path / "p_hyb.gdat")
    hp_a, rp_a = _read_table(tmp_path / "p_atom.gdat")
    assert rp_h[-1][hp_h.index("Dim")] == pytest.approx(
        rp_a[-1][hp_a.index("Dim")], rel=1e-4
    )
    assert rp_h[-1][hp_h.index("Mono")] == pytest.approx(
        rp_a[-1][hp_a.index("Mono")], rel=1e-4
    )

    # Arrhenius homodimer dissociation
    arr_template = """begin model
begin parameters
  k 1
  phi 0.3
  Ea0 1.5
  G -2
end parameters
begin molecule types
  A(b)
  {pop}
end molecule types
begin seed species
  A(b) 100
end seed species
begin observables
  Molecules Dim A(b!1).A(b!1)
  Molecules Mono {mono}
end observables
begin energy patterns
  A(b!1).A(b!1) G
end energy patterns
{pop_maps}
begin reaction rules
  R1: A(b) + A(b) <-> A(b!1).A(b!1) Arrhenius(phi, Ea0)
end reaction rules
end model
"""
    arr_hyb = tmp_path / "arr_homodimer.bngl"
    arr_hyb.write_text(
        arr_template.format(
            pop="pop_A population",
            mono="A(b)",
            pop_maps="begin population maps\n  A(b) -> pop_A() k\nend population maps",
        )
        + 'generate_hybrid_model({overwrite=>1,suffix=>"hpp"})\n',
        encoding="utf-8",
    )
    proc_arr = _run_bng_cpp(arr_hyb, tmp_path)
    assert proc_arr.returncode == 0, proc_arr.stderr + proc_arr.stdout
    arr_hpp_text = (tmp_path / "arr_homodimer_hpp.bngl").read_text(encoding="utf-8")
    assert "-0.693147" not in arr_hpp_text

    arr_hpp_run = tmp_path / "arr_hpp_run.bngl"
    arr_hpp_run.write_text(
        arr_hpp_text
        + '\ngenerate_network({overwrite=>1})\nsimulate({method=>"ode",t_end=>1.0,n_steps=>4,prefix=>"a_hyb"})\n',
        encoding="utf-8",
    )
    assert _run_bng_cpp(arr_hpp_run, tmp_path).returncode == 0

    arr_atom = tmp_path / "arr_atom.bngl"
    arr_atom.write_text(
        arr_template.format(pop="", mono="A(b)", pop_maps="")
        + '\ngenerate_network({overwrite=>1})\nsimulate({method=>"ode",t_end=>1.0,n_steps=>4,prefix=>"a_atom"})\n',
        encoding="utf-8",
    )
    assert _run_bng_cpp(arr_atom, tmp_path).returncode == 0

    ha_h, ra_h = _read_table(tmp_path / "a_hyb.gdat")
    ha_a, ra_a = _read_table(tmp_path / "a_atom.gdat")
    assert ra_h[-1][ha_h.index("Dim")] == pytest.approx(
        ra_a[-1][ha_a.index("Dim")], rel=1e-4
    )
    assert ra_h[-1][ha_h.index("Mono")] == pytest.approx(
        ra_a[-1][ha_a.index("Mono")], rel=1e-4
    )


@pytest.mark.parametrize(
    ("name", "rule_line"),
    [
        ("synth_plus", "0 -> A(b~0!+) 1.0"),
        ("synth_qmark", "0 -> A(b~0!?) 1.0"),
        ("synth_dangling", "0 -> A(b~0!1) 1.0"),
        ("bidir_deg_wildcard_state", "A(b) <-> 0 1.0, 1.0"),
    ],
)
def test_r2_core_05_reject_invalid_synthesized_bonds_and_bidir_deg(
    tmp_path: Path, name: str, rule_line: str
) -> None:
    bngl = tmp_path / f"{name}.bngl"
    bngl.write_text(
        f"""begin model
begin molecule types
  A(b~0~1)
end molecule types
begin seed species
  A(b~0) 10
end seed species
begin reaction rules
  {rule_line}
end reaction rules
end model
generate_network({{overwrite=>1}})
""",
        encoding="utf-8",
    )
    proc = _run_bng_cpp(bngl, tmp_path)
    assert proc.returncode != 0


def test_r2_core_07_parallel_bond_wildcard_unbinding_multiplicity(
    tmp_path: Path,
) -> None:
    bngl = tmp_path / "parallel_wildcard.bngl"
    bngl.write_text(
        """begin model
begin molecule types
  A(b)
  B(a)
end molecule types
begin seed species
  A(b!1!2).B(a!1!2) 200
end seed species
begin observables
  Species AB2 A(b!1!2).B(a!1!2)
  Species AB1 A(b!1).B(a!1)
end observables
begin reaction rules
  R1: A(b!1!+).B(a!1!+) -> A(b!+).B(a!+) 1.0
end reaction rules
end model
generate_network({overwrite=>1})
simulate({method=>"ode",t_end=>0.2,n_steps=>4})
""",
        encoding="utf-8",
    )
    proc = _run_bng_cpp(bngl, tmp_path)
    assert proc.returncode == 0, proc.stderr + proc.stdout
    headers, rows = _read_table(tmp_path / "parallel_wildcard.gdat")
    ab2 = rows[-1][headers.index("AB2")]
    ab1 = rows[-1][headers.index("AB1")]
    assert ab2 == pytest.approx(200.0 * math.exp(-0.4), rel=1e-4)
    assert ab1 == pytest.approx(200.0 * (1.0 - math.exp(-0.4)), rel=1e-4)

    both_bngl = tmp_path / "parallel_both.bngl"
    both_bngl.write_text(
        """begin model
begin molecule types
  A(b)
  B(a)
end molecule types
begin seed species
  A(b!1!2).B(a!1!2) 200
end seed species
begin observables
  Species AB2 A(b!1!2).B(a!1!2)
end observables
begin reaction rules
  R1: A(b!1!2).B(a!1!2) -> A(b) + B(a) 1.0
end reaction rules
end model
generate_network({overwrite=>1})
simulate({method=>"ode",t_end=>0.2,n_steps=>4})
""",
        encoding="utf-8",
    )
    proc_both = _run_bng_cpp(both_bngl, tmp_path)
    assert proc_both.returncode == 0, proc_both.stderr + proc_both.stdout
    h_both, r_both = _read_table(tmp_path / "parallel_both.gdat")
    assert r_both[-1][h_both.index("AB2")] == pytest.approx(
        200.0 * math.exp(-0.2), rel=1e-4
    )


def test_r2_core_08_matchonce_preserves_distinct_asymmetric_isomers(
    tmp_path: Path,
) -> None:
    bngl = tmp_path / "matchonce_asym.bngl"
    bngl.write_text(
        """begin model
begin molecule types
  A(b~0~1,c~0~1,d)
end molecule types
begin seed species
  A(b~0,c~0,d!1).A(b~0,c~1,d!1) 100
end seed species
begin observables
  Molecules P_c0 A(b~1,c~0,d!1).A(b~0,c~1,d!1)
  Molecules P_c1 A(b~0,c~0,d!1).A(b~1,c~1,d!1)
end observables
begin reaction rules
  R1: A(b~0) -> A(b~1) 1.0 MatchOnce
end reaction rules
end model
generate_network({overwrite=>1})
simulate({method=>"ode",t_end=>5.0,n_steps=>2})
""",
        encoding="utf-8",
    )
    proc = _run_bng_cpp(bngl, tmp_path)
    assert proc.returncode == 0, proc.stderr + proc.stdout
    headers, rows = _read_table(tmp_path / "matchonce_asym.gdat")
    expected_isomer = 50.0 * 5.0 * math.exp(-5.0)
    assert rows[-1][headers.index("P_c0")] == pytest.approx(expected_isomer, rel=1e-4)
    assert rows[-1][headers.index("P_c1")] == pytest.approx(expected_isomer, rel=1e-4)

    sym_bngl = tmp_path / "matchonce_sym.bngl"
    sym_bngl.write_text(
        """begin model
begin molecule types
  A(b~0~1,d)
end molecule types
begin seed species
  A(b~0,d!1).A(b~0,d!1) 100
end seed species
begin observables
  Species S0 A(b~0,d!1).A(b~0,d!1)
end observables
begin reaction rules
  R1: A(b~0) -> A(b~1) 1.0 MatchOnce
end reaction rules
end model
generate_network({overwrite=>1})
simulate({method=>"ode",t_end=>1.0,n_steps=>2})
""",
        encoding="utf-8",
    )
    proc_sym = _run_bng_cpp(sym_bngl, tmp_path)
    assert proc_sym.returncode == 0, proc_sym.stderr + proc_sym.stdout
    h_sym, r_sym = _read_table(tmp_path / "matchonce_sym.gdat")
    assert r_sym[-1][h_sym.index("S0")] == pytest.approx(
        100.0 * math.exp(-1.0), rel=1e-4
    )


def test_r2_core_10_moveconnected_cargo_compartment_guard(tmp_path: Path) -> None:
    bngl = tmp_path / "moveconnected_guard.bngl"
    bngl.write_text(
        """begin model
begin compartments
  EC 3 10
  EM 2 1 EC
  CP 3 1 EM
end compartments
begin molecule types
  R(l)
  L(r,k)
  K(l)
end molecule types
begin seed species
  R(l!1)@CP.L(r!1,k!2)@CP.K(l!2)@EC 100
  R(l!1)@CP.L(r!1,k!2)@EM.K(l!2)@EM 100
end seed species
begin observables
  Species Cargo_Moved @EC:R(l!1).L(r!1,k!2).K(l!2)
  Molecules L_EC L()@EC
  Molecules K_EM K()@EM
  Species Bridge_EC_EM R(l!1)@EC.L(r!1,k!2)@EM.K(l!2)@EM
end observables
begin reaction rules
  T1: R(l!+)@CP -> R(l!+)@EC 1.0 MoveConnected
end reaction rules
end model
generate_network({overwrite=>1})
simulate({method=>"ode",t_end=>5.0,n_steps=>2})
""",
        encoding="utf-8",
    )
    proc = _run_bng_cpp(bngl, tmp_path)
    assert proc.returncode == 0, proc.stderr + proc.stdout
    headers, rows = _read_table(tmp_path / "moveconnected_guard.gdat")
    assert rows[-1][headers.index("Cargo_Moved")] > 99.0
    assert rows[-1][headers.index("Bridge_EC_EM")] > 99.0
    assert rows[-1][headers.index("K_EM")] > 99.0
    assert rows[-1][headers.index("L_EC")] > 99.0

    bridge_bngl = tmp_path / "moveconnected_surface_bridge.bngl"
    bridge_bngl.write_text(
        """begin model
begin compartments
  EC 3 10
  PM 2 1 EC
  EM 2 1 EC
  CP 3 1 PM
end compartments
begin molecule types
  R(l)
  L(r,k)
  K(l)
end molecule types
begin seed species
  @PM:R(l!1).L(r!1,k!2)@EC.K(l!2)@PM 100
end seed species
begin observables
  Molecules R_EM R()@EM
  Molecules K_EM K()@EM
end observables
begin reaction rules
  T1: R(l!1)@PM -> R(l!1)@EM 1.0 MoveConnected
end reaction rules
end model
generate_network({overwrite=>1})
simulate({method=>"ode",t_end=>1.0,n_steps=>2})
""",
        encoding="utf-8",
    )
    proc_bridge = _run_bng_cpp(bridge_bngl, tmp_path)
    assert proc_bridge.returncode == 0, proc_bridge.stderr + proc_bridge.stdout
    h_br, r_br = _read_table(tmp_path / "moveconnected_surface_bridge.gdat")
    assert r_br[-1][h_br.index("R_EM")] == pytest.approx(0.0, abs=1e-12)
    assert r_br[-1][h_br.index("K_EM")] == pytest.approx(0.0, abs=1e-12)


def test_r2_api_03_source_path_resolves_relative_tfun_with_outdir(
    tmp_path: Path,
) -> None:
    src_dir = tmp_path / "subdir"
    out_dir = tmp_path / "out"
    src_dir.mkdir(parents=True, exist_ok=True)
    (src_dir / "rate_table.dat").write_text("0.0 4.0\n2.0 4.0\n", encoding="utf-8")
    bngl = src_dir / "rel_tfun.bngl"
    bngl.write_text(
        """begin model
begin molecule types
  A()
end molecule types
begin seed species
  A() 0
end seed species
begin observables
  Molecules A_obs A()
end observables
begin functions
  r_tf(x) = tfun("rate_table.dat", x)
end functions
begin reaction rules
  0 -> A() r_tf(time)
end reaction rules
end model
generate_network({overwrite=>1})
simulate({method=>"ode",t_end=>1.0,n_steps=>2})
""",
        encoding="utf-8",
    )
    proc = _run_bng_cpp(bngl, out_dir, cwd=tmp_path)
    assert proc.returncode == 0, proc.stderr + proc.stdout
    headers, rows = _read_table(out_dir / "rel_tfun.gdat")
    assert rows[-1][headers.index("A_obs")] == pytest.approx(4.0, rel=1e-4)

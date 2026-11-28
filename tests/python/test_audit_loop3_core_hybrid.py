"""Regression tests for Loop 3 Wave A core, graph, energy compile, parser visitor, and hybrid fixes.

Covers:
- Hosted CI semantic/01133: compartment spatial dimensions >= 0
- Hosted CI Tier-P actin_branch + L3-10-01 + L3-03-04: !? -> unbound valid, !+ breaking caught at netgen without pExplicit bypass
- L3-08-01: compileBarrierCenter pure so contextual & compartmentalized rules keep barrier patterns
- L3-01-01: user parameter/observable `t` not shadowed by simulation time (including delay=t)
- L3-11-01: Expression::partialEvaluate depth & expansion budget guards + nullary memoization
- L3-11-02: HybridModelGenerator suffix & output path confinement validation
- L3-03-01..06, L3-03-08..15: mixed explicit+!?, self-bonds, parallel multi-bonds, suffix transport,
  disconnected surface transport, duplicate isomorphic seeds, hybrid refinement & generator fixes
- L3-07-14: NetworkRulePlan Species-observable local function count clamping
"""

from __future__ import annotations

import math
import os
from pathlib import Path
from unittest import mock

import pytest

from _extdep import require_extension

require_extension()
import bionetgen
import bionetgen._bionetgen_cpp as cpp

REPO_ROOT = Path(__file__).resolve().parents[2]


def _load(bngl: str, tmp_path: Path, name: str = "model") -> bionetgen.BioNetGenModel:
    path = tmp_path / f"{name}.bngl"
    path.write_text(bngl, encoding="utf-8")
    return bionetgen.load(str(path))


def _generate_hybrid(bngl: str, tmp_path: Path, name: str = "model") -> Path:
    src = bngl.rstrip() + "\ngenerate_hybrid_model({overwrite=>1})\n"
    path = tmp_path / f"{name}.bngl"
    path.write_text(src, encoding="utf-8")
    model = bionetgen.load(str(path))
    model.execute()
    hpp = tmp_path / f"{name}_hpp.bngl"
    assert hpp.exists(), f"Expected hybrid output at {hpp}"
    return hpp


def _run_ode_end(
    bngl: str, tmp_path: Path, name: str, t_end: float = 2.0
) -> dict[str, float]:
    model = _load(bngl, tmp_path, name)
    model.generate_network(max_iter=20)
    res = model.simulate(method="ode", t_end=t_end, n_steps=10)
    return {k: float(v[-1]) for k, v in res.observables.items()}


# ==============================================================================
# Hosted CI semantic/01133: arbitrary finite non-negative spatial dimensions
# ==============================================================================


@pytest.mark.parametrize("dim", [0, 1, 2, 3, 4, 7, 12])
def test_compartment_nonnegative_spatial_dimensions_accepted(dim: int):
    bngl = f"""begin model
begin compartments
  C {dim} 1.0
end compartments
end model
"""
    model = cpp.parse_string(bngl)
    assert len(model.compartments) == 1
    assert model.compartments[0].dimension == dim


def test_compartment_overflow_spatial_dimension_rejected():
    bngl = """begin model
begin compartments
  C 99999999999999999999 1.0
end compartments
end model
"""
    with pytest.raises(RuntimeError, match="spatial dimension"):
        cpp.parse_string(bngl)


# ==============================================================================
# Hosted CI Tier-P actin_branch + L3-10-01 + L3-03-04: wildcard bond rules
# ==============================================================================


def test_actin_branch_parses_and_writes_xml():
    actin_path = REPO_ROOT / "models" / "actin" / "actin_branch.bngl"
    model = cpp.parse_file(str(actin_path))
    xml = cpp.io.write_xml_string(model)
    assert "<ListOfReactionRules>" in xml


def test_l3_10_01_optional_wildcard_to_unbound_is_valid(tmp_path: Path):
    bngl = """begin model
begin parameters
  k 1.0
end parameters
begin molecule types
  A(x,s~0~1)
  B(y)
end molecule types
begin seed species
  A(x!1,s~0).B(y!1) 10
  A(x,s~0) 10
end seed species
begin observables
  Molecules A1 A(s~1)
end observables
begin reaction rules
  R1: A(x!?,s~0) -> A(x,s~1) k
end reaction rules
end model
"""
    obs = _run_ode_end(bngl, tmp_path, "opt_wildcard", t_end=1.0)
    assert obs["A1"] == pytest.approx(20.0 * (1.0 - math.exp(-1.0)), rel=1e-4)


@pytest.mark.parametrize(
    "mol_block,seed_block,rule_line",
    [
        (
            "A(b)\n  B(a)",
            "A(b!1).B(a!1) 10\n  B(a) 10",
            "A(b!+) + B(a) -> A(b!1).B(a!1) 1.0",
        ),
        (
            "A(b,b)\n  B(a)",
            "A(b!1,b).B(a!1) 10\n  B(a) 10",
            "A(b!+,b) + B(a) -> A(b,b!1).B(a!1) 1.0",
        ),
    ],
)
def test_l3_03_04_wildcard_bond_breaking_not_bypassed_by_explicit_bond(
    mol_block: str, seed_block: str, rule_line: str
):
    bngl = f"""begin model
begin molecule types
  {mol_block}
end molecule types
begin seed species
  {seed_block}
end seed species
begin reaction rules
  R1: {rule_line}
end reaction rules
end model
"""
    model = cpp.parse_string(bngl)
    with pytest.raises(RuntimeError, match="wildcard bond breaking"):
        cpp.generate_network(model)


# ==============================================================================
# L3-08-01: Contextual & compartmentalized rules keep barrier patterns
# ==============================================================================


def test_l3_08_01_contextual_and_compartmentalized_rules_apply_barriers(tmp_path: Path):
    contextual_bngl = """begin model
begin parameters
  phi 0.5
  Ea  0.0
  Gx  0.0
  Gbar 3.0
end parameters
begin molecule types
  A(x~0~1, y~0~1)
end molecule types
begin seed species
  A(x~0, y~1) 1000
end seed species
begin energy patterns
  A(x~1) Gx
end energy patterns
begin barrier patterns
  B1: A(x~0) -> A(x~1) Gbar
end barrier patterns
begin observables
  Molecules A1 A(x~1)
end observables
begin reaction rules
  R1: A(x~0, y~1) <-> A(x~1, y~1) Arrhenius(phi, Ea)
end reaction rules
end model
"""
    with mock.patch.dict(os.environ, {"BNG_NFSIM_GENERAL_ENERGY": "1"}):
        obs = _run_ode_end(contextual_bngl, tmp_path, "ctx_barrier", t_end=1.0)
        # k_f = k_r = exp(-3.0); A1(t) = 500 * (1 - exp(-2 * k * t))
        k = math.exp(-3.0)
        expected = 500.0 * (1.0 - math.exp(-2.0 * k * 1.0))
        assert obs["A1"] == pytest.approx(expected, rel=1e-3)

    comp_bngl = """begin model
begin parameters
  phi 0.5
  Ea  0.0
  Gbind 0.0
  Gbar 3.0
end parameters
begin compartments
  EC 3 10.0
  PM 2 1.0 EC
  CP 3 10.0 PM
end compartments
begin molecule types
  L(r)
  R(l)
end molecule types
begin seed species
  @EC:L(r) 100
  @PM:R(l) 100
end seed species
begin energy patterns
  L(r!1).R(l!1) Gbind
end energy patterns
begin barrier patterns
  B1: L(r) + R(l) -> L(r!1).R(l!1) Gbar
end barrier patterns
begin observables
  Molecules LR L(r!1).R(l!1)
end observables
begin reaction rules
  R1: L(r)@EC + R(l)@PM <-> L(r!1)@EC.R(l!1)@PM Arrhenius(phi, Ea)
end reaction rules
end model
"""
    with mock.patch.dict(os.environ, {"BNG_NFSIM_GENERAL_ENERGY": "1"}):
        obs_comp = _run_ode_end(comp_bngl, tmp_path, "comp_barrier", t_end=0.2)
        # With barrier Gbar=3.0 (k = exp(-3)/10), LR(0.2) is ~10, far below unbarriered ~73.5
        assert obs_comp["LR"] < 20.0
        assert obs_comp["LR"] > 5.0


# ==============================================================================
# L3-01-01: User parameter/observable named `t` not shadowed by simulation time
# ==============================================================================


def test_l3_01_01_user_symbol_t_not_shadowed_by_time(tmp_path: Path):
    param_bngl = """begin model
begin parameters
  t 0.5
end parameters
begin molecule types
  A()
  B()
end molecule types
begin seed species
  A() 200
end seed species
begin observables
  Molecules B_tot B()
end observables
begin reaction rules
  R1: A() -> B() t
end reaction rules
end model
"""
    model = _load(param_bngl, tmp_path, "param_t")
    snap = cpp._compiled_snapshot(model._model)
    assert snap["rules"][0]["forward"]["rate"]["expression"]["kind"] == "parameter_ref"
    obs = _run_ode_end(param_bngl, tmp_path, "param_t_ode", t_end=2.0)
    assert obs["B_tot"] == pytest.approx(200.0 * (1.0 - math.exp(-1.0)), rel=1e-4)

    obs_bngl = """begin model
begin molecule types
  A()
  B()
end molecule types
begin seed species
  A() 200
end seed species
begin observables
  Molecules t A()
  Molecules B_tot B()
end observables
begin functions
  f_obs() = 0.002 * t
end functions
begin reaction rules
  R1: A() -> B() f_obs()
end reaction rules
end model
"""
    obs2 = _run_ode_end(obs_bngl, tmp_path, "obs_t_ode", t_end=2.0)
    # dA/dt = -0.002 * A^2 => A(t) = A0 / (1 + 0.002*A0*t) = 200 / 1.8 = 111.111...
    assert obs2["B_tot"] == pytest.approx(200.0 - 200.0 / 1.8, rel=1e-4)

    delay_bngl = """begin model
begin parameters
  t 0.5
  k 1.0
end parameters
begin molecule types
  A()
  B()
end molecule types
begin seed species
  A() 100
end seed species
begin reaction rules
  R1: A() -> B() k delay=t
end reaction rules
end model
"""
    m_delay = cpp.parse_string(delay_bngl)
    assert len(m_delay.reaction_rules) == 1


# ==============================================================================
# L3-11-01: Expression partialEvaluate depth & DAG expansion guards
# ==============================================================================


def test_l3_11_01_deep_function_chain_and_dag_do_not_crash_or_hang():
    # Deep 2000-level function chain must throw cleanly instead of stack overflow
    chain_lines = ["  f0() = Aobs"] + [
        f"  f{i}() = f{i - 1}() + 1" for i in range(1, 2000)
    ]
    bngl_chain = (
        "begin model\n"
        "begin molecule types\n  A()\n  B()\nend molecule types\n"
        "begin seed species\n  A() 10\nend seed species\n"
        "begin observables\n  Molecules Aobs A()\nend observables\n"
        "begin functions\n" + "\n".join(chain_lines) + "\nend functions\n"
        "begin reaction rules\n  A() -> B() f1999()\nend reaction rules\n"
        "end model\n"
    )
    model_chain = cpp.parse_string(bngl_chain)
    with pytest.raises(RuntimeError, match="depth|budget"):
        cpp.generate_network(model_chain)

    # 28-level binary DAG must finish promptly via nullary memoization
    dag_lines = ["  f0() = Aobs"] + [
        f"  f{i}() = f{i - 1}() + f{i - 1}()" for i in range(1, 28)
    ]
    bngl_dag = (
        "begin model\n"
        "begin molecule types\n  A()\n  B()\nend molecule types\n"
        "begin seed species\n  A() 10\nend seed species\n"
        "begin observables\n  Molecules Aobs A()\nend observables\n"
        "begin functions\n" + "\n".join(dag_lines) + "\nend functions\n"
        "begin reaction rules\n  A() -> B() f27()\nend reaction rules\n"
        "end model\n"
    )
    model_dag = cpp.parse_string(bngl_dag)
    net_dag = cpp.generate_network(model_dag)
    assert net_dag.num_reactions == 1


# ==============================================================================
# L3-11-02: HybridModelGenerator suffix & path confinement validation
# ==============================================================================


@pytest.mark.parametrize("bad_suffix", ["..", "../escape", "sub/escape", "a\\b"])
def test_l3_11_02_hybrid_rejects_traversal_and_empty_suffix(
    tmp_path: Path, bad_suffix: str
):
    bngl = f"""begin model
begin molecule types
  A()
  B()
end molecule types
begin seed species
  A() 10
end seed species
begin reaction rules
  A() -> B() 1.0
end reaction rules
begin population maps
  A() -> A_pop() 100
end population maps
end model
generate_hybrid_model({{suffix=>"{bad_suffix}", overwrite=>1}})
"""
    p = tmp_path / "m.bngl"
    p.write_text(bngl, encoding="utf-8")
    model = cpp.parse_file(str(p))
    with pytest.raises(RuntimeError):
        cpp.execute(model, str(p), False)


# ==============================================================================
# L3-03-01..03: Mixed explicit+!?, same-component self-bond, parallel multi-bonds
# ==============================================================================


def test_l3_03_01_mixed_explicit_and_optional_wildcard_bond(tmp_path: Path):
    bngl = """begin model
begin parameters
  k 1.0
end parameters
begin molecule types
  A(b)
  B(a)
  C(a)
end molecule types
begin seed species
  A(b!1).B(a!1) 10
  A(b!1!2).B(a!1).C(a!2) 10
  A(b) 10
end seed species
begin observables
  Molecules obs_1q A(b!1!?).B(a!1)
  Molecules obs_1p A(b!1!+).B(a!1)
end observables
begin reaction rules
  R1: A(b!1!?).B(a!1) -> A(b!?) + B(a) k
end reaction rules
end model
"""
    model = _load(bngl, tmp_path, "mixed_qmark")
    net = model.generate_network(max_iter=10)
    assert net.num_reactions == 2
    res = model.simulate(method="ode", t_end=1.0, n_steps=2)
    assert float(res.observables["obs_1q"][0]) == pytest.approx(20.0, rel=1e-6)
    assert float(res.observables["obs_1p"][0]) == pytest.approx(10.0, rel=1e-6)


def test_l3_03_02_same_component_self_bond_preserved(tmp_path: Path):
    bngl = """begin model
begin parameters
  k 1.0
end parameters
begin molecule types
  A(b)
end molecule types
begin seed species
  A(b!1!1) 10
end seed species
begin observables
  Molecules obs_self A(b!1!1)
end observables
begin reaction rules
  R1: A(b!1!1) -> A(b) k
end reaction rules
end model
"""
    model = _load(bngl, tmp_path, "self_bond_comp")
    net = model.generate_network(max_iter=10)
    assert net.num_species == 2
    assert net.num_reactions == 1
    assert any("A(b!1!1)" in sp for sp in net.species_names)
    res = model.simulate(method="ode", t_end=1.0, n_steps=2)
    assert float(res.observables["obs_self"][0]) == pytest.approx(10.0, rel=1e-6)
    assert float(res.observables["obs_self"][-1]) == pytest.approx(
        10.0 * math.exp(-1.0), rel=1e-4
    )


def test_l3_03_03_parallel_multibond_rules_generate_reactions(tmp_path: Path):
    bngl = """begin model
begin parameters
  k 1.0
end parameters
begin molecule types
  A(b)
  B(a)
end molecule types
begin seed species
  A(b!1).B(a!1) 10
end seed species
begin observables
  Molecules obs_double A(b!1!2).B(a!1!2)
end observables
begin reaction rules
  R1: A(b!1).B(a!1) <-> A(b!1!2).B(a!1!2) k, k
end reaction rules
end model
"""
    model = _load(bngl, tmp_path, "parallel_bond")
    net = model.generate_network(max_iter=10)
    assert net.num_species == 2
    assert net.num_reactions >= 2
    res = model.simulate(method="ode", t_end=2.0, n_steps=5)
    assert float(res.observables["obs_double"][-1]) > 4.0


# ==============================================================================
# L3-03-05, L3-03-06, L3-03-08: Suffix transport, surface topology, dup seeds
# ==============================================================================


def test_l3_03_05_suffix_transport_without_moveconnected_does_not_drag_cargo(
    tmp_path: Path,
):
    bngl = """begin model
begin parameters
  k 1.0
end parameters
begin compartments
  EC 3 100
  PM 2 10 EC
  CP 3 10 PM
end compartments
begin molecule types
  A(b)
  B(a)
end molecule types
begin seed species
  @CP:A(b!1).B(a!1) 10
  @CP:A(b) 10
end seed species
begin observables
  Molecules A_free_EC @EC:A(b)
  Molecules B_EC B()@EC
end observables
begin reaction rules
  Rtr: A(b!?)@CP -> A(b!?)@EC k
end reaction rules
end model
"""
    obs = _run_ode_end(bngl, tmp_path, "suffix_no_mc", t_end=2.0)
    assert obs["B_EC"] == pytest.approx(0.0, abs=1e-12)
    assert obs["A_free_EC"] == pytest.approx(10.0 * (1.0 - math.exp(-2.0)), rel=1e-4)


def test_l3_03_06_disconnected_surface_transport_rejected():
    bngl = """begin model
begin compartments
  PM 2 10
  CP 3 10 PM
  EM1 2 1 CP
  EN1 3 1 EM1
end compartments
begin molecule types
  R(c)
  A(r)
end molecule types
begin seed species
  @PM:R(c!1)@PM.A(r!1)@CP 10
end seed species
begin reaction rules
  Rendo: @PM:R(c!+) -> @EM1:R(c!+) 1.0
end reaction rules
end model
"""
    model = cpp.parse_string(bngl)
    with pytest.raises(RuntimeError, match="not connected to the source compartment"):
        cpp.generate_network(model)


def test_l3_03_08_duplicate_isomorphic_seed_species_preserve_total_mass(
    tmp_path: Path,
):
    bngl = """begin model
begin molecule types
  A(b)
  B(a)
end molecule types
begin seed species
  A(b!1).B(a!1) 10
  B(a!1).A(b!1) 5
end seed species
begin observables
  Molecules AB A(b!1).B(a!1)
  Molecules Atot A()
end observables
begin reaction rules
  A(b!1).B(a!1) -> A(b) + B(a) 1.0
end reaction rules
end model
"""
    model = cpp.parse_string(bngl)
    net = cpp.generate_network(model)
    # Isomorphic seed spellings collapse into one network species (Issue #142/#167)
    # while summing their initial amounts (10 + 5 = 15) so no mass is dropped.
    assert net.num_species == 3
    obs_t0 = _run_ode_end(bngl, tmp_path, "l3_03_08", t_end=0.0)
    assert obs_t0["AB"] == pytest.approx(15.0, rel=1e-12)
    assert obs_t0["Atot"] == pytest.approx(15.0, rel=1e-12)


# ==============================================================================
# L3-03-09..15: HybridModelGenerator & RefineRule fixes
# ==============================================================================


def test_l3_03_09_hybrid_wildcard_state_keeps_particle_self_embedding(tmp_path: Path):
    base = """begin model
begin parameters
  k 1.0
end parameters
begin molecule types
  A(s~u~p)
end molecule types
begin seed species
  A(s~u) 100
  A(s~p) 100
end seed species
begin observables
  Molecules Au A(s~u)
  Molecules Ap A(s~p)
end observables
{pop}
begin reaction rules
  Rdeg: A(s) -> 0 k
end reaction rules
end model
"""
    orig = _run_ode_end(base.format(pop=""), tmp_path, "l09_orig")
    hpp = _generate_hybrid(
        base.format(
            pop="begin population maps\n  A(s~u) -> Au_pop() 1000\nend population maps"
        ),
        tmp_path,
        "l09_hyb",
    )
    hyb = _run_ode_end(hpp.read_text(encoding="utf-8"), tmp_path, "l09_hyb_sim")
    assert hyb["Ap"] == pytest.approx(orig["Ap"], rel=1e-3)
    assert hyb["Au"] == pytest.approx(orig["Au"], rel=1e-3)


def test_l3_03_10_hybrid_prefix_popmap_with_suffix_rule(tmp_path: Path):
    base = """begin model
begin parameters
  kt 0.5
  kb 0.02
end parameters
begin compartments
  EC 3 100
  PM 2 10 EC
  CP 3 10 PM
end compartments
begin molecule types
  L(r)
  R(l)
end molecule types
begin seed species
  @EC:L(r) 100
  @CP:L(r) 20
  @PM:R(l) 50
end seed species
begin observables
  Molecules L_ec @EC:L(r)
  Molecules LR   @PM:L(r!1)@EC.R(l!1)@PM
end observables
{pop}
begin reaction rules
  Rtr:   @EC:L(r) -> @CP:L(r) kt
  Rbind: L(r)@EC + R(l)@PM -> L(r!1)@EC.R(l!1)@PM kb
end reaction rules
end model
"""
    orig = _run_ode_end(base.format(pop=""), tmp_path, "l10_orig")
    hpp = _generate_hybrid(
        base.format(
            pop="begin population maps\n  @EC:L(r) -> L_ec() 1000\n  @CP:L(r) -> L_cp() 1000\nend population maps"
        ),
        tmp_path,
        "l10_hyb",
    )
    hyb = _run_ode_end(hpp.read_text(encoding="utf-8"), tmp_path, "l10_hyb_sim")
    assert hyb["LR"] == pytest.approx(orig["LR"], rel=1e-2)
    assert hyb["L_ec"] == pytest.approx(orig["L_ec"], rel=1e-2)


def test_l3_03_11_hybrid_filters_on_populations_and_bidirectional_flip(tmp_path: Path):
    base_a = """begin model
begin parameters
  k 1.0
end parameters
begin molecule types
  A(b)
  B(a)
end molecule types
begin seed species
  A(b!1).B(a!1) 100
  A(b) 100
end seed species
begin observables
  Molecules Atot A()
  Molecules Btot B()
end observables
{pop}
begin reaction rules
  Rexcl: A() -> 0 k exclude_reactants(1, B)
end reaction rules
end model
"""
    orig_a = _run_ode_end(base_a.format(pop=""), tmp_path, "l11a_orig")
    hpp_a = _generate_hybrid(
        base_a.format(
            pop="begin population maps\n  A(b!1).B(a!1) -> AB_pop() 1000\n  A(b) -> A_pop() 1000\nend population maps"
        ),
        tmp_path,
        "l11a_hyb",
    )
    hyb_a = _run_ode_end(hpp_a.read_text(encoding="utf-8"), tmp_path, "l11a_hyb_sim")
    assert hyb_a["Btot"] == pytest.approx(orig_a["Btot"], rel=1e-3)
    assert hyb_a["Atot"] == pytest.approx(orig_a["Atot"], rel=1e-3)

    base_b = """begin model
begin parameters
  kf 0.01
  kr 1.0
end parameters
begin molecule types
  A(b,c)
  B(a)
end molecule types
begin seed species
  A(b,c) 100
  A(b,c!1).B(a!1) 100
end seed species
begin observables
  Molecules Afree A(b)
  Molecules Adim  A(b!1).A(b!1)
end observables
{pop}
begin reaction rules
  Rrev: A(b) + A(b) <-> A(b!1).A(b!1) kf, kr exclude_reactants(1, B)
end reaction rules
end model
"""
    orig_b = _run_ode_end(base_b.format(pop=""), tmp_path, "l11b_orig")
    hpp_b = _generate_hybrid(
        base_b.format(
            pop="begin population maps\n  A(b,c) -> A_pop() 1000\nend population maps"
        ),
        tmp_path,
        "l11b_hyb",
    )
    hpp_b_text = hpp_b.read_text(encoding="utf-8")
    assert (
        "exclude_products(1, B)" in hpp_b_text or "exclude_products(1,B)" in hpp_b_text
    )
    hyb_b = _run_ode_end(hpp_b_text, tmp_path, "l11b_hyb_sim")
    assert hyb_b["Adim"] == pytest.approx(orig_b["Adim"], rel=2e-2)
    assert hyb_b["Afree"] == pytest.approx(orig_b["Afree"], rel=2e-2)


def test_l3_03_12_hybrid_preserves_energy_patterns(tmp_path: Path):
    base = """begin model
begin parameters
  phi 0.5
  Ea  1.0
  Gf  -2.0
end parameters
begin molecule types
  A(s~u~p)
end molecule types
begin seed species
  A(s~u) 100
  A(s~p) 0
end seed species
begin energy patterns
  A(s~p) Gf
end energy patterns
begin observables
  Molecules Au A(s~u)
  Molecules Ap A(s~p)
end observables
{pop}
begin reaction rules
  Rconv: A(s~u) <-> A(s~p) Arrhenius(phi, Ea)
end reaction rules
end model
"""
    orig = _run_ode_end(base.format(pop=""), tmp_path, "l12_orig")
    hpp = _generate_hybrid(
        base.format(
            pop="begin population maps\n  A(s~u) -> Au_pop() 1000\nend population maps"
        ),
        tmp_path,
        "l12_hyb",
    )
    hpp_text = hpp.read_text(encoding="utf-8")
    assert "begin energy patterns" in hpp_text
    hyb = _run_ode_end(hpp_text, tmp_path, "l12_hyb_sim")
    assert hyb["Ap"] == pytest.approx(orig["Ap"], rel=1e-2)
    assert hyb["Au"] == pytest.approx(orig["Au"], rel=1e-2)


def test_l3_03_13_hybrid_totalrate_and_sat_scaling(tmp_path: Path):
    base_tr = """begin model
begin parameters
  k 1.0
end parameters
begin molecule types
  A(b,b)
end molecule types
begin seed species
  A(b!1,b!2).A(b!2,b!3).A(b!3,b!1) 100
end seed species
begin observables
  Molecules Ring A(b!1,b!2).A(b!2,b!3).A(b!3,b!1)
  Molecules Open A(b!1,b).A(b!1,b!2).A(b!2,b)
end observables
{pop}
begin reaction rules
  Ropen: A(b!1).A(b!1) -> A(b).A(b) k TotalRate
end reaction rules
end model
"""
    orig_tr = _run_ode_end(base_tr.format(pop=""), tmp_path, "l13a_orig")
    hpp_tr = _generate_hybrid(
        base_tr.format(
            pop="begin population maps\n  A(b!1,b!2).A(b!2,b!3).A(b!3,b!1) -> Ring3_pop() 1000\nend population maps"
        ),
        tmp_path,
        "l13a_hyb",
    )
    hyb_tr = _run_ode_end(hpp_tr.read_text(encoding="utf-8"), tmp_path, "l13a_hyb_sim")
    assert hyb_tr["Ring"] == pytest.approx(orig_tr["Ring"], rel=2e-2)

    base_sat = """begin model
begin parameters
  k 1.0
  Km 10.0
end parameters
begin molecule types
  A(b,s~u~p)
end molecule types
begin seed species
  A(b,s~u) 100
  A(b,s~p) 100
end seed species
begin observables
  Molecules Afree A(b)
  Molecules Adim  A(b!1).A(b!1)
end observables
{pop}
begin reaction rules
  Rdim: A(b) + A(b) -> A(b!1).A(b!1) Sat(k, Km)
end reaction rules
end model
"""
    hpp_sat = _generate_hybrid(
        base_sat.format(
            pop="begin population maps\n  A(b,s~u) -> Au_pop() 1000\nend population maps"
        ),
        tmp_path,
        "l13b_hyb",
    )
    hyb_sat = _run_ode_end(
        hpp_sat.read_text(encoding="utf-8"), tmp_path, "l13b_hyb_sim"
    )
    assert hyb_sat["Adim"] > 1.0


def test_l3_03_14_hybrid_endocytosis_and_spanning_observable(tmp_path: Path):
    base_endo = """begin model
begin parameters
  k 1.0
end parameters
begin compartments
  EC 3 100
  PM 2 10 EC
  CP 3 10 PM
  EM 2 1 CP
  EN 3 1 EM
end compartments
begin molecule types
  L(r)
  R(l)
end molecule types
begin seed species
  @PM:L(r!1)@EC.R(l!1)@PM 100
end seed species
begin observables
  Molecules L_ec L(r!?)@EC
  Molecules L_en L(r!?)@EN
  Molecules R_em R(l!?)@EM
end observables
{pop}
begin reaction rules
  Rendo: @PM:R(l!+) -> @EM:R(l!+) k
end reaction rules
end model
"""
    orig_endo = _run_ode_end(base_endo.format(pop=""), tmp_path, "l14a_orig")
    hpp_endo = _generate_hybrid(
        base_endo.format(
            pop="begin population maps\n  @PM:L(r!1)@EC.R(l!1)@PM -> LR_pm_pop() 1000\nend population maps"
        ),
        tmp_path,
        "l14a_hyb",
    )
    hyb_endo = _run_ode_end(
        hpp_endo.read_text(encoding="utf-8"), tmp_path, "l14a_hyb_sim"
    )
    assert hyb_endo["L_en"] == pytest.approx(orig_endo["L_en"], rel=2e-2)
    assert hyb_endo["R_em"] == pytest.approx(orig_endo["R_em"], rel=2e-2)

    base_span = """begin model
begin parameters
  k 1.0
end parameters
begin compartments
  EC 3 100
  PM 2 10 EC
  CP 3 10 PM
end compartments
begin molecule types
  L(r)
  R(l)
end molecule types
begin seed species
  @EC:L(r) 100
  @PM:R(l) 50
end seed species
begin observables
  Molecules L_ec   L(r!?)@EC
  Molecules L_free @EC:L(r)
  Molecules LR_pm  @PM:L(r!1)@EC.R(l!1)@PM
end observables
{pop}
begin reaction rules
  Rbind: L(r)@EC + R(l)@PM -> L(r!1)@EC.R(l!1)@PM k
end reaction rules
end model
"""
    orig_span = _run_ode_end(base_span.format(pop=""), tmp_path, "l14b_orig")
    hpp_span = _generate_hybrid(
        base_span.format(
            pop="begin population maps\n  @PM:L(r!1)@EC.R(l!1)@PM -> LR_pop() 1000\nend population maps"
        ),
        tmp_path,
        "l14b_hyb",
    )
    hyb_span = _run_ode_end(
        hpp_span.read_text(encoding="utf-8"), tmp_path, "l14b_hyb_sim"
    )
    assert hyb_span["L_ec"] == pytest.approx(orig_span["L_ec"], rel=1e-3)
    assert hyb_span["L_free"] == pytest.approx(orig_span["L_free"], rel=1e-3)


def test_l3_03_15_hybrid_partial_scoped_specialization(tmp_path: Path):
    base = """begin model
begin parameters
  k0 0.01
end parameters
begin molecule types
  A(b,c)
  B(a,s~u~p)
  C(a)
end molecule types
begin seed species
  A(b,c!1).C(a!1) 50
  B(a,s~p) 50
end seed species
begin observables
  Molecules HasC C()
  Molecules Bp B(s~p)
  Molecules AB A(b!1).B(a!1)
end observables
{pop}
begin reaction rules
  Rbind: %x:A(b) + %y:B(a) -> A(b!1).B(a!1) k0 * (1 + 10*HasC(x) + 2*Bp(y))
end reaction rules
end model
"""
    orig = _run_ode_end(base.format(pop=""), tmp_path, "l15_orig")
    hpp = _generate_hybrid(
        base.format(
            pop="begin population maps\n  A(b,c!1).C(a!1) -> AC_pop() 1000\nend population maps"
        ),
        tmp_path,
        "l15_hyb",
    )
    hpp_text = hpp.read_text(encoding="utf-8")
    assert "_Rbind_local1(y)" in hpp_text
    hyb = _run_ode_end(hpp_text, tmp_path, "l15_hyb_sim")
    assert hyb["AB"] == pytest.approx(orig["AB"], rel=2e-2)


# ==============================================================================
# L3-07-14: NetworkRulePlan Species-observable count in local function
# ==============================================================================


def test_l3_07_14_local_function_species_observable_clamps_to_species_count(
    tmp_path: Path,
):
    bngl = """begin model
begin molecule types
  A(b,s~0~1)
end molecule types
begin seed species
  A(b!1,s~0).A(b!1,s~0) 150
  A(b,s~0) 150
end seed species
begin observables
  Species S_dim A(b!1).A(b!1)
  Molecules A1 A(s~1)
end observables
begin functions
  f(x) = 0.5 * (1 + 3 * S_dim(x))
end functions
begin reaction rules
  R1: %x:A(s~0) -> %x:A(s~1) f(x)
end reaction rules
end model
"""
    obs = _run_ode_end(bngl, tmp_path, "l07_14", t_end=0.5)
    # Monomer rate = 0.5*(1+0) = 0.5; Dimer rate = 0.5*(1+3*1) = 2.0 (NOT 3.5!)
    expected = 150.0 * (1.0 - math.exp(-0.5 * 0.5)) + 300.0 * (
        1.0 - math.exp(-2.0 * 0.5)
    )
    assert obs["A1"] == pytest.approx(expected, rel=1e-4)

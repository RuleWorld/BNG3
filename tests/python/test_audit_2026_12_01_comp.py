"""Regression tests for Domain 2 (COMP-1 through COMP-10) audit findings."""

from __future__ import annotations

import math
import os
import re
import xml.etree.ElementTree as ET
from pathlib import Path
from unittest import mock

from bionetgen import _bionetgen_cpp as cpp
import numpy as np
import pytest

# ---------------------------------------------------------------------------
# COMP-1: wholeReactantPermutationFactor() on 4 symmetric rule classes
# ---------------------------------------------------------------------------


@pytest.mark.parametrize(
    ("name", "bngl", "obs", "expected_final"),
    [
        (
            "sym_state_transport",
            """begin model
begin parameters
  k 0.005
end parameters
begin compartments
  EC 3 1.0
  PM 2 1.0 EC
  CP 3 1.0 PM
end compartments
begin molecule types
  A(s~u~p)
end molecule types
begin seed species
  A(s~u)@EC 200
end seed species
begin observables
  Molecules Ap A(s~p)@CP
end observables
begin reaction rules
  R1: A(s~u)@EC + A(s~u)@EC -> A(s~p)@CP + A(s~p)@CP k
end reaction rules
end model
""",
            "Ap",
            None,
        ),
        (
            "sym_state_prod_filter",
            """begin model
begin parameters
  k 0.005
end parameters
begin molecule types
  A(s~u~p)
  B()
end molecule types
begin seed species
  A(s~u) 200
end seed species
begin observables
  Molecules Ap A(s~p)
end observables
begin reaction rules
  R1: A(s~u) + A(s~u) -> A(s~p) + A(s~p) k exclude_products(1, B()) exclude_products(2, B())
end reaction rules
end model
""",
            "Ap",
            None,
        ),
        (
            "reordered_complex_state",
            """begin model
begin parameters
  k 0.005
end parameters
begin molecule types
  A(b,s~u~p)
  B(a)
end molecule types
begin seed species
  A(b!1,s~u).B(a!1) 200
end seed species
begin observables
  Molecules Ap A(s~p)
end observables
begin reaction rules
  R1: A(b!1,s~u).B(a!1) + B(a!2).A(b!2,s~u) -> A(b!1,s~p).B(a!1) + B(a!2).A(b!2,s~p) k
end reaction rules
end model
""",
            "Ap",
            None,
        ),
        (
            "sym_synth_complex",
            """begin model
begin parameters
  k 0.005
end parameters
begin molecule types
  A(s~u~p)
  C(x)
  D(y)
end molecule types
begin seed species
  A(s~u) 200
end seed species
begin observables
  Molecules CD C(x!1).D(y!1)
end observables
begin reaction rules
  R1: A(s~u) + A(s~u) -> A(s~p) + A(s~p) + C(x!1).D(y!1) k
end reaction rules
end model
""",
            "CD",
            None,
        ),
    ],
)
def test_comp1_whole_reactant_permutation_factor_symmetric_cases(
    tmp_path: Path, name: str, bngl: str, obs: str, expected_final: float | None
) -> None:
    del expected_final
    model = cpp.parse_string(bngl)
    xml_path = tmp_path / f"{name}.xml"
    cpp.io.write_xml(model, str(xml_path))
    xml_text = xml_path.read_text(encoding="utf-8")
    assert 'symmetry_factor="0.5"' in xml_text, f"{name}: missing symmetry_factor=0.5"

    net = cpp.generate_network(model)
    ode_val = float(
        cpp.simulate_ode(model, net, t_end=0.5, n_steps=10)["observables"][obs][-1]
    )
    nf_samples = [
        float(
            cpp.simulate_nf(model, t_end=0.5, n_steps=10, seed=s)["observables"][obs][
                -1
            ]
        )
        for s in range(1, 41)
    ]
    nf_mean = float(np.mean(nf_samples))
    assert math.isclose(
        nf_mean, ode_val, rel_tol=0.12
    ), f"{name}: NFsim mean {nf_mean:.2f} != ODE {ode_val:.2f}"


def test_comp1_single_product_filter_and_asymmetric_controls(tmp_path: Path) -> None:
    single_prod_filter = """begin model
begin parameters
  k 0.005
end parameters
begin molecule types
  A(b)
  B()
end molecule types
begin seed species
  A(b) 100
end seed species
begin reaction rules
  R1: A(b) + A(b) -> A(b!1).A(b!1) k exclude_products(1, B())
end reaction rules
end model
"""
    m_sym = cpp.parse_string(single_prod_filter)
    xml_sym = tmp_path / "single_prod_filter.xml"
    cpp.io.write_xml(m_sym, str(xml_sym))
    assert 'symmetry_factor="0.5"' in xml_sym.read_text(encoding="utf-8")

    asymmetric_cases = {
        "asym_transport": """begin model
begin parameters
  k 0.005
end parameters
begin compartments
  EC 3 1.0
  PM 2 1.0 EC
  CP 3 1.0 PM
end compartments
begin molecule types
  A(s~u~p)
end molecule types
begin seed species
  A(s~u)@EC 100
end seed species
begin reaction rules
  R1: A(s~u)@EC + A(s~u)@EC -> A(s~p)@CP + A(s~p)@EC k
end reaction rules
end model
""",
        "asym_prod_filter": """begin model
begin parameters
  k 0.005
end parameters
begin molecule types
  A(s~u~p)
  B()
end molecule types
begin seed species
  A(s~u) 100
end seed species
begin reaction rules
  R1: A(s~u) + A(s~u) -> A(s~p) + A(s~p) k exclude_products(1, B())
end reaction rules
end model
""",
        "asym_reordered_complex": """begin model
begin parameters
  k 0.005
end parameters
begin molecule types
  A(b,s~u~p)
  B(a)
end molecule types
begin seed species
  A(b!1,s~u).B(a!1) 100
end seed species
begin reaction rules
  R1: A(b!1,s~u).B(a!1) + B(a!2).A(b!2,s~u) -> A(b!1,s~p).B(a!1) + B(a!2).A(b!2,s~u) k
end reaction rules
end model
""",
        "asym_mixed_added_product": """begin model
begin parameters
  k 0.005
end parameters
begin molecule types
  A(b)
  C(a)
end molecule types
begin seed species
  A(b) 100
end seed species
begin reaction rules
  R1: A(b) + A(b) -> A(b!1).C(a!1) + A(b) k
end reaction rules
end model
""",
    }
    for label, bngl in asymmetric_cases.items():
        m_asym = cpp.parse_string(bngl)
        xml_asym = tmp_path / f"{label}.xml"
        cpp.io.write_xml(m_asym, str(xml_asym))
        assert "symmetry_factor=" not in xml_asym.read_text(
            encoding="utf-8"
        ), f"{label} must not emit symmetry_factor"


# ---------------------------------------------------------------------------
# COMP-2: Time-dependent parameters and time() in energy/barrier patterns
# ---------------------------------------------------------------------------


@pytest.mark.parametrize("expr", ["p_dyn", "time()"])
def test_comp2_time_dependent_barrier_patterns_rejected(expr: str) -> None:
    bngl = f"""begin model
begin parameters
  p_dyn 1.0 + 10.0*time
  Ea0 0.0
  phi 0.5
end parameters
begin molecule types
  A(s~u~p)
end molecule types
begin seed species
  A(s~u) 100
end seed species
begin observables
  Molecules Ap A(s~p)
end observables
begin energy patterns
  ep1: A(s~p) -2.0
end energy patterns
begin barrier patterns
  bp1: A(s~u) <-> A(s~p) {expr}
end barrier patterns
begin reaction rules
  R1: A(s~u) <-> A(s~p) Arrhenius(phi, Ea0)
end reaction rules
end model
"""
    model = cpp.parse_string(bngl)
    with mock.patch.dict(os.environ, {"BNG_NFSIM_GENERAL_ENERGY": "1"}):
        with pytest.raises(RuntimeError, match="statically evaluable"):
            cpp.generate_network(model)
        with pytest.raises(RuntimeError, match="statically evaluable"):
            cpp.simulate_nf(model, t_end=1.0, n_steps=2, seed=1)


@pytest.mark.parametrize("expr", ["p_dyn", "time()"])
def test_comp2_time_dependent_energy_patterns_not_frozen_in_nfsim(expr: str) -> None:
    bngl = f"""begin model
begin parameters
  p_dyn 1.0 + 10.0*time
  Ea0 0.0
  phi 0.5
end parameters
begin molecule types
  A(s~u~p)
end molecule types
begin seed species
  A(s~u) 100
end seed species
begin observables
  Molecules Ap A(s~p)
end observables
begin energy patterns
  ep1: A(s~p) {expr}
end energy patterns
begin reaction rules
  R1: A(s~u) <-> A(s~p) Arrhenius(phi, Ea0)
end reaction rules
end model
"""
    model = cpp.parse_string(bngl)
    with mock.patch.dict(os.environ, {"BNG_NFSIM_GENERAL_ENERGY": "1"}):
        with pytest.raises(RuntimeError):
            cpp.simulate_nf(model, t_end=1.0, n_steps=2, seed=1)


# ---------------------------------------------------------------------------
# COMP-3: Barrier product-side context constraints & unbound state centers
# ---------------------------------------------------------------------------


@pytest.mark.parametrize(
    ("barrier_line", "match"),
    [
        (
            "bp1: A(b,c!?) + B(a) <-> A(b!1,c!+).B(a!1) Eb",
            "context constraint on 'A.c'",
        ),
        (
            "bp1: A(b,c!?) + B(a) <-> A(b!1,c~p!?).B(a!1) Eb",
            "context constraint on 'A.c'|support exactly one state or bond change",
        ),
        (
            "bp1: A(b,c!?) + B(a) <-> A(b~p!1,c!?).B(a!1) Eb",
            "state constraint on 'A.b'|support exactly one state or bond change",
        ),
        ("bp1: A(b!?,c~u) <-> A(b!+,c~p) Eb", "context constraint on 'A.b'"),
    ],
)
def test_comp3_barrier_product_side_context_rejected(
    barrier_line: str, match: str
) -> None:
    bngl = f"""begin model
begin parameters
  Ea0 0.0
  phi 0.5
  dG -2.0
  Eb 5.0
end parameters
begin molecule types
  A(b~u~p,c~u~p)
  B(a)
end molecule types
begin seed species
  A(b~u,c~u) 100
  B(a) 100
end seed species
begin observables
  Molecules AB A(b!1).B(a!1)
end observables
begin energy patterns
  ep1: A(b!1).B(a!1) dG
end energy patterns
begin barrier patterns
  {barrier_line}
end barrier patterns
begin reaction rules
  R1: A(b) + B(a) <-> A(b!1).B(a!1) Arrhenius(phi, Ea0)
end reaction rules
end model
"""
    # A barrier whose product side assigns a state the reactant side leaves
    # unspecified is already ill-formed as a reversible transformation, so it
    # may be rejected at parse time; otherwise network generation rejects it.
    match = f"{match}|cannot transform defined state"
    with mock.patch.dict(os.environ, {"BNG_NFSIM_GENERAL_ENERGY": "1"}):
        with pytest.raises(RuntimeError, match=match):
            model = cpp.parse_string(bngl)
            cpp.generate_network(model)


def test_comp3_unbound_state_center_rejected_when_site_can_bind() -> None:
    base = """begin model
begin parameters
  Ea0 0.0
  phi 0.5
  dG -1.0
  Eb 3.0
end parameters
begin molecule types
  A(s~u~p)
  B(a)
end molecule types
begin seed species
  A(s~u!1).B(a!1) 100
end seed species
begin observables
  Molecules Ap A(s~p!?)
end observables
begin energy patterns
  ep1: A(s~p!?) dG
end energy patterns
begin barrier patterns
  {barrier_line}
end barrier patterns
begin reaction rules
  R1: A(s~u!1).B(a!1) <-> A(s~p!1).B(a!1) Arrhenius(phi, Ea0)
end reaction rules
end model
"""
    m_unbound = cpp.parse_string(base.format(barrier_line="bp1: A(s~u) <-> A(s~p) Eb"))
    with mock.patch.dict(os.environ, {"BNG_NFSIM_GENERAL_ENERGY": "1"}):
        with pytest.raises(RuntimeError, match="bond constraint on 'A.s'"):
            cpp.generate_network(m_unbound)

    # Explicit wildcard !? on the state center applies unconditionally and is allowed.
    m_wild = cpp.parse_string(base.format(barrier_line="bp1: A(s~u!?) <-> A(s~p!?) Eb"))
    with mock.patch.dict(os.environ, {"BNG_NFSIM_GENERAL_ENERGY": "1"}):
        net = cpp.generate_network(m_wild)
        assert len(net.species_names) == 2


# ---------------------------------------------------------------------------
# COMP-4: @Comp:%x:Pattern classified as species-local scope
# ---------------------------------------------------------------------------


def test_comp4_compartment_prefixed_single_colon_species_scope() -> None:
    def run_rule(rule_str: str) -> tuple[float, float]:
        bngl = f"""begin model
begin parameters
  k 1.0
end parameters
begin compartments
  EC 3 1.0
end compartments
begin molecule types
  A(s~u~p,b)
  B(a)
end molecule types
begin seed species
  @EC:A(s~u,b!1).B(a!1) 100
end seed species
begin observables
  Molecules B_obs B()
  Molecules Ap A(s~p)
end observables
begin functions
  f(x) = k * B_obs(x)
end functions
begin reaction rules
  {rule_str}
end reaction rules
end model
"""
        model = cpp.parse_string(bngl)
        net = cpp.generate_network(model)
        ode = float(
            cpp.simulate_ode(model, net, t_end=1.0, n_steps=5)["observables"]["Ap"][-1]
        )
        nf = float(
            np.mean(
                [
                    cpp.simulate_nf(model, t_end=1.0, n_steps=5, seed=s)["observables"][
                        "Ap"
                    ][-1]
                    for s in range(1, 21)
                ]
            )
        )
        return ode, nf

    ode_double, nf_double = run_rule("R1: @EC:%x::A(s~u) -> @EC:%x::A(s~p) f(x)")
    ode_single, nf_single = run_rule("R1: @EC:%x:A(s~u) -> @EC:%x:A(s~p) f(x)")

    expected = 100.0 * (1.0 - math.exp(-1.0))
    assert math.isclose(ode_double, expected, rel_tol=1e-3)
    assert math.isclose(ode_single, ode_double, rel_tol=1e-6)
    assert math.isclose(nf_single, expected, rel_tol=0.15)
    assert math.isclose(nf_double, expected, rel_tol=0.15)


# ---------------------------------------------------------------------------
# COMP-5: distrib_* and Hybrid fail closed in ResolvedExpression::evaluate()
# ---------------------------------------------------------------------------


@pytest.mark.parametrize(
    "expr",
    [
        "distrib_normal(10.0, 1.0) + 0*A_tot",
        "distrib_uniform(1.0, 2.0) + 0*A_tot",
        "distrib_poisson(5.0) + 0*A_tot",
        "Hybrid(1.0, 2.0) + 0*A_tot",
    ],
)
def test_comp5_distrib_and_hybrid_in_rate_expressions_fail_closed(expr: str) -> None:
    bngl = f"""begin model
begin molecule types
  A()
  B()
end molecule types
begin seed species
  A() 100
end seed species
begin observables
  Molecules A_tot A()
  Molecules B_tot B()
end observables
begin reaction rules
  R1: A() -> B() {expr}
end reaction rules
end model
"""
    model = cpp.parse_string(bngl)
    net = cpp.generate_network(model)
    with pytest.raises(RuntimeError, match="Unsupported function"):
        cpp.simulate_ode(model, net, t_end=1.0, n_steps=5)


# ---------------------------------------------------------------------------
# COMP-6: Pattern::toPatternGraph() preserves per-molecule compartments under prefix
# ---------------------------------------------------------------------------


def test_comp6_prefix_compartment_preserves_molecule_compartments_automorphisms(
    tmp_path: Path,
) -> None:
    bngl = """begin model
begin compartments
  EC 3 1.0
  PM 2 1.0 EC
  CP 3 1.0 PM
end compartments
begin molecule types
  A(b)
end molecule types
begin seed species
  @PM:A(b!1)@EC.A(b!1)@CP 10
end seed species
begin observables
  Molecules Cross_pref @PM:A(b!1)@EC.A(b!1)@CP
  Molecules Cross_nopref A(b!1)@EC.A(b!1)@CP
  Molecules Same_pref @PM:A(b!1)@EC.A(b!1)@EC
end observables
end model
"""
    model = cpp.parse_string(bngl)
    xml_path = tmp_path / "comp6_aut.xml"
    cpp.io.write_xml(model, str(xml_path))
    root = ET.parse(xml_path).getroot()
    automorphisms: dict[str, str] = {}
    for obs in root.iter():
        if obs.tag.endswith("Observable"):
            name = obs.attrib.get("name", "")
            for pat in obs.iter():
                if pat.tag.endswith("Pattern") and "automorphisms" in pat.attrib:
                    automorphisms[name] = pat.attrib["automorphisms"]
                    break
    assert automorphisms["Cross_pref"] == "1"
    assert automorphisms["Cross_nopref"] == "1"
    assert automorphisms["Same_pref"] == "2"


# ---------------------------------------------------------------------------
# COMP-7: Bidirectional wildcard ChangeState inversion rejected
# ---------------------------------------------------------------------------


@pytest.mark.parametrize(
    "rule_line",
    [
        "R1: A(s) <-> A(s~p) kf, kr",
        "R1: A(s~?) <-> A(s~p) kf, kr",
    ],
)
def test_comp7_bidirectional_wildcard_change_state_rejected(rule_line: str) -> None:
    bngl = f"""begin model
begin parameters
  kf 1.0
  kr 0.5
end parameters
begin molecule types
  A(s~u~p)
end molecule types
begin seed species
  A(s~u) 100
end seed species
begin observables
  Molecules Ap A(s~p)
end observables
begin reaction rules
  {rule_line}
end reaction rules
end model
"""
    # The parser rejects this reverse wildcard state change before either
    # engine can see it; if a model is still built, both engines must refuse.
    reject = "ambiguous reverse state change|cannot transform defined state"
    try:
        model = cpp.parse_string(bngl)
    except RuntimeError as exc:
        assert re.search(reject, str(exc)), str(exc)
        return
    with pytest.raises(RuntimeError, match=reject):
        cpp.generate_network(model)
    with pytest.raises(RuntimeError, match=reject):
        cpp.simulate_nf(model, t_end=1.0, n_steps=5, seed=1)


# ---------------------------------------------------------------------------
# COMP-8: UnitAnalysis timeUnits, seed scale check, and logical operators
# ---------------------------------------------------------------------------


def test_comp8_unit_analysis_time_units_respected() -> None:
    valid_min = """setOption("units", "strict")
setOption("NumberPerQuantityUnit", "1000")
begin model
begin units
  timeUnits = minute
  substanceUnits = mole
  volumeUnits = litre
end units
begin parameters
  t0 1.0 [minute]
  t1 time + t0 [minute]
  k 1.0 [1/minute]
end parameters
begin compartments
  C 3 1.0 [litre]
end compartments
begin molecule types
  A()
  B()
end molecule types
begin seed species
  A()@C 1.0 [mole]
end seed species
begin reaction rules
  R1: A()@C -> B()@C k
end reaction rules
end model
"""
    m_ok = cpp.parse_string(valid_min)
    net_ok = cpp.generate_network(m_ok)
    assert len(net_ok.species_names) == 2

    bad_sec = valid_min.replace("t0 1.0 [minute]", "t0 1.0 [second]")
    m_bad = cpp.parse_string(bad_sec)
    with pytest.raises(RuntimeError, match="differently scaled|scale"):
        cpp.generate_network(m_bad)


def test_comp8_unit_analysis_seed_scale_mismatch_rejected() -> None:
    bngl = """setOption("units", "strict")
setOption("NumberPerQuantityUnit", "1000")
begin model
begin units
  timeUnits = second
  substanceUnits = mole
  volumeUnits = litre
  unit mmol = 1e-3 * mole
end units
begin compartments
  C 3 1.0 [litre]
end compartments
begin parameters
  A0 1.0 [mmol]
  k 1.0 [1/second]
end parameters
begin molecule types
  A()
  B()
end molecule types
begin seed species
  A()@C A0 [mole]
end seed species
begin reaction rules
  R1: A()@C -> B()@C k
end reaction rules
end model
"""
    model = cpp.parse_string(bngl)
    with pytest.raises(RuntimeError, match="different scale"):
        cpp.generate_network(model)


@pytest.mark.parametrize("op", ["&&", "||", "^^"])
def test_comp8_unit_analysis_logical_operators_typed_dimensionless(op: str) -> None:
    bad_rate = f"""setOption("units", "strict")
setOption("NumberPerQuantityUnit", "1000")
begin model
begin units
  timeUnits = second
  substanceUnits = mole
  volumeUnits = litre
end units
begin compartments
  C 3 1.0 [litre]
end compartments
begin parameters
  k_bad 1.0 [second]
end parameters
begin molecule types
  A()
  B()
end molecule types
begin seed species
  A()@C 1.0 [mole]
end seed species
begin reaction rules
  R1: A()@C -> B()@C ((1 < 2) {op} (2 < 3)) * k_bad
end reaction rules
end model
"""
    m_bad = cpp.parse_string(bad_rate)
    with pytest.raises(RuntimeError, match="molecularity"):
        cpp.generate_network(m_bad)

    good_rate = bad_rate.replace("k_bad 1.0 [second]", "k_bad 1.0 [1/second]")
    m_good = cpp.parse_string(good_rate)
    net_good = cpp.generate_network(m_good)
    assert len(net_good.species_names) == 2


# ---------------------------------------------------------------------------
# COMP-9: evaluateRateString() scientific notation, spaced unary -, unary +
# ---------------------------------------------------------------------------


@pytest.mark.parametrize(
    ("rate_expr", "expected_k"),
    [
        ("2*1e-1", 0.2),
        ("1.5E+1 * 1e-2", 0.15),
        ("1.0 + 2 * -0.25", 0.5),
        ("0.2*+2", 0.4),
    ],
)
def test_comp9_rate_expressions_scientific_and_unary_signs(
    rate_expr: str, expected_k: float
) -> None:
    bngl = f"""begin model
begin molecule types
  A()
  B()
end molecule types
begin seed species
  A() 100
end seed species
begin observables
  Molecules A_obs A()
end observables
begin reaction rules
  R1: A() -> B() {rate_expr}
end reaction rules
end model
"""
    model = cpp.parse_string(bngl)
    net = cpp.generate_network(model)
    ode_res = cpp.simulate_ode(model, net, t_end=1.0, n_steps=10)
    expected_final = 100.0 * math.exp(-expected_k * 1.0)
    assert math.isclose(
        float(ode_res["observables"]["A_obs"][-1]), expected_final, rel_tol=1e-4
    )


# ---------------------------------------------------------------------------
# COMP-10: Out-of-bounds filter patternIndex validation
# ---------------------------------------------------------------------------


@pytest.mark.parametrize(
    ("modifier", "match"),
    [
        (
            "include_reactants(5, A())",
            "reactant filter pattern index 5 is out of range",
        ),
        (
            "exclude_reactants(2, A())",
            "reactant filter pattern index 2 is out of range",
        ),
        ("include_products(2, B())", "product filter pattern index 2 is out of range"),
        ("exclude_products(3, B())", "product filter pattern index 3 is out of range"),
    ],
)
def test_comp10_out_of_bounds_filter_pattern_index_rejected(
    modifier: str, match: str
) -> None:
    bngl = f"""begin model
begin parameters
  k 1.0
end parameters
begin molecule types
  A()
  B()
end molecule types
begin seed species
  A() 100
end seed species
begin observables
  Molecules B_tot B()
end observables
begin reaction rules
  R1: A() -> B() k {modifier}
end reaction rules
end model
"""
    model = cpp.parse_string(bngl)
    with pytest.raises(RuntimeError, match=match):
        cpp.generate_network(model)
    with pytest.raises(RuntimeError, match=match):
        cpp.simulate_nf(model, t_end=1.0, n_steps=2, seed=1)

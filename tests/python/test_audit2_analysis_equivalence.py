"""Regression tests for second-pass audit findings (PR 3: Analysis, Identifiability, CRNT & Equivalence).

Covers: S1, S2, S3, S4, S5, S6, analysis edges (SymPy assumptions, CRNT strict bool,
zero-copy solver advice), I5, I6, species-swap bijection, and I11.
"""

from __future__ import annotations

import math

import pytest
import sympy as sp

import bionetgen
from bionetgen.bngir import EqualityUndecided
from bionetgen.crnt import (
    build_crnt_simulation_advisory,
    export_crnt_lean_network_data,
    parse_crnt_lean_analysis,
)
from bionetgen.identifiability import (
    GLOBALLY_IDENTIFIABLE,
    LOCALLY_IDENTIFIABLE,
    NON_IDENTIFIABLE,
    UnsupportedModelError,
    structural_identifiability_ode,
)
from bionetgen.model import _cpp

# ---------------------------------------------------------------------------
# S1: Singular fiber & incomplete symbolic root enumeration
# ---------------------------------------------------------------------------


def test_s1_singular_fiber_quadratic_not_global():
    """x' = (k - 3/2)^2 with x(0)=0, y=x has k=1 and k=2 producing identical y(t)=t/4."""
    x = sp.Symbol("x")
    k = sp.Symbol("k")
    res = structural_identifiability_ode(
        [x],
        [(k - sp.Rational(3, 2)) ** 2],
        {"y": x},
        [k],
        known_initial_conditions=True,
        initial_conditions={x: sp.Integer(0)},
        backend="native",
    )
    assert res["k"] != GLOBALLY_IDENTIFIABLE
    assert res["k"] == LOCALLY_IDENTIFIABLE


def test_s1_incomplete_quintic_roots_not_global():
    """x' = k^6 - 10*k + 10 has multiple real roots giving the same slope; must not claim global."""
    x = sp.Symbol("x")
    k = sp.Symbol("k")
    res = structural_identifiability_ode(
        [x],
        [k**6 - 10 * k + 10],
        {"y": x},
        [k],
        known_initial_conditions=True,
        initial_conditions={x: sp.Integer(0)},
        backend="native",
    )
    assert res["k"] != GLOBALLY_IDENTIFIABLE
    assert res["k"] == LOCALLY_IDENTIFIABLE


# ---------------------------------------------------------------------------
# S2: Jet truncation in both directions
# ---------------------------------------------------------------------------


def test_s2_high_order_quadratic_cascade_identifiable():
    """x'=1, u'=x^2, v'=u^2, z'=k*v^2 with zero ICs gives z = k*t^15/59535 -> k is identifiable."""
    x, u, v, z = sp.symbols("x u v z")
    k = sp.Symbol("k")
    res = structural_identifiability_ode(
        [x, u, v, z],
        [sp.Integer(1), x**2, u**2, k * v**2],
        {"y": z},
        [k],
        known_initial_conditions=True,
        initial_conditions={
            x: sp.Integer(0),
            u: sp.Integer(0),
            v: sp.Integer(0),
            z: sp.Integer(0),
        },
        backend="native",
    )
    assert res["k"] != NON_IDENTIFIABLE
    assert res["k"] in (GLOBALLY_IDENTIFIABLE, LOCALLY_IDENTIFIABLE)


def test_s2_higher_derivative_resolves_global_identifiability():
    """x'=(k-1)^2 + k*x^2 with x(0)=0, y=x has x'''(0)=2*k*(x'(0))^2 -> globally identifiable."""
    x = sp.Symbol("x")
    k = sp.Symbol("k")
    res = structural_identifiability_ode(
        [x],
        [(k - 1) ** 2 + k * x**2],
        {"y": x},
        [k],
        known_initial_conditions=True,
        initial_conditions={x: sp.Integer(0)},
        backend="native",
    )
    assert res["k"] == GLOBALLY_IDENTIFIABLE
    assert res.global_check_status == "exact"


# ---------------------------------------------------------------------------
# S3: Finite-field prime alias
# ---------------------------------------------------------------------------


def test_s3_finite_field_prime_alias_does_not_inflate_identifiability():
    """x' = a + 2147483647*b only identifies the sum; neither a nor b is individually identifiable."""
    x = sp.Symbol("x")
    a, b = sp.symbols("a b")
    res = structural_identifiability_ode(
        [x],
        [a + 2147483647 * b],
        {"y": x},
        [a, b],
        known_initial_conditions=True,
        initial_conditions={x: sp.Integer(0)},
        backend="native",
    )
    assert res["a"] == NON_IDENTIFIABLE
    assert res["b"] == NON_IDENTIFIABLE


# ---------------------------------------------------------------------------
# S4: Budget fallback must not claim exact combination identifiability
# ---------------------------------------------------------------------------


def test_s4_budget_fallback_not_exact_for_unverified_combination():
    """6-state chain z'=r*(a+b-1)^2 hits budget fallback; must not report exact status."""
    x, u, v, w, r, z = sp.symbols("x u v w r z")
    a, b = sp.symbols("a b")
    res = structural_identifiability_ode(
        [x, u, v, w, r, z],
        [sp.Integer(1), x, u, v, w, r * (a + b - 1) ** 2],
        {"y": z},
        [a, b],
        known_initial_conditions=True,
        initial_conditions={s: sp.Integer(0) for s in (x, u, v, w, r, z)},
        backend="native",
    )
    assert res["a"] == NON_IDENTIFIABLE
    assert res["b"] == NON_IDENTIFIABLE
    assert res.global_check_status == "inconclusive"


# ---------------------------------------------------------------------------
# S5: Julia backend rejects zero or parameter-dependent known ICs
# ---------------------------------------------------------------------------


def test_s5_julia_backend_rejects_parameter_dependent_and_zero_known_ic():
    """StructuralIdentifiability.jl cannot represent x(0)=k or x(0)=0 known ICs."""
    x = sp.Symbol("x")
    k = sp.Symbol("k")
    with pytest.raises(UnsupportedModelError):
        structural_identifiability_ode(
            [x],
            [sp.Integer(0)],
            {"y": x},
            [k],
            known_initial_conditions=True,
            initial_conditions={x: k},
            backend="structural_identifiability_jl",
        )
    with pytest.raises(UnsupportedModelError):
        structural_identifiability_ode(
            [x],
            [k * x],
            {"y": x},
            [k],
            known_initial_conditions=True,
            initial_conditions={x: sp.Integer(0)},
            backend="structural_identifiability_jl",
        )


# ---------------------------------------------------------------------------
# Additional analysis edge: SymPy symbol assumptions
# ---------------------------------------------------------------------------


def test_identifiability_preserves_sympy_symbol_assumptions():
    """x' = k with k = Symbol('k', positive=True) must be globally identifiable."""
    x = sp.Symbol("x", real=True)
    k = sp.Symbol("k", positive=True)
    res = structural_identifiability_ode(
        [x],
        [k],
        {"y": x},
        [k],
        known_initial_conditions=True,
        initial_conditions={x: sp.Integer(0)},
        backend="native",
    )
    assert res["k"] == GLOBALLY_IDENTIFIABLE


# ---------------------------------------------------------------------------
# S6 + CRNT edges: chemostat monostability, strict bool, zero-copy advice
# ---------------------------------------------------------------------------


def test_s6_chemostat_include_constant_species_does_not_certify_monostability():
    """Including constant chemostats A,B in Schlögl must not certify monostability."""
    bngl = """
begin model
begin parameters
  k1 6
  k2 1
  k3 6
  k4 11
end parameters
begin molecule types
  A()
  B()
  X()
end molecule types
begin seed species
  $A() 1
  $B() 1
  X() 1
end seed species
begin reaction rules
  A() + X() + X() <-> X() + X() + X() k1, k2
  B() <-> X() k3, k4
end reaction rules
end model
"""
    model = bionetgen.BioNetGenModel(_cpp.parse_string(bngl))
    model.generate_network()
    payload = export_crnt_lean_network_data(model, include_constant_species=True)
    # Closed graph has apparent deficiency 0 and weak reversibility.
    fake_closed_json = {
        "version": 19,
        "deficiency": 0,
        "numSpecies": payload.network_data["numSpecies"],
        "numComplexes": 4,
        "numReactions": len(payload.network_data["reactions"]),
        "numLinkageClasses": 2,
        "numStrongLinkageClasses": 2,
        "numTerminalSLC": 2,
        "stoichRank": 2,
        "conservationLawDim": 1,
        "weaklyReversible": True,
        "hasSiphon": False,
        "minimalSiphons": [],
    }
    res = parse_crnt_lean_analysis(fake_closed_json, payload, model.crn_provenance)
    assert res.dynamical_claims_valid is False
    advisory = build_crnt_simulation_advisory(res, model)
    assert advisory.guaranteed_monostable_structural is False
    assert advisory.multistationarity_screening_needed is True


def test_crnt_strict_bool_rejects_string_false():
    """Malformed string 'false' in CRNT JSON boolean fields must raise ValueError."""
    bngl = """
begin model
begin parameters
  k 1
end parameters
begin molecule types
  A()
  B()
end molecule types
begin seed species
  A() 10
end seed species
begin reaction rules
  A() -> B() k
end reaction rules
end model
"""
    model = bionetgen.BioNetGenModel(_cpp.parse_string(bngl))
    model.generate_network()
    payload = export_crnt_lean_network_data(model)
    bad_json = {
        "version": 19,
        "deficiency": 0,
        "numSpecies": payload.network_data["numSpecies"],
        "numComplexes": 2,
        "numReactions": len(payload.network_data["reactions"]),
        "numLinkageClasses": 1,
        "numStrongLinkageClasses": 2,
        "numTerminalSLC": 1,
        "stoichRank": 1,
        "conservationLawDim": 1,
        "weaklyReversible": "false",
        "hasSiphon": False,
        "minimalSiphons": [],
    }
    with pytest.raises(ValueError, match="JSON boolean"):
        parse_crnt_lean_analysis(bad_json, payload, model.crn_provenance)


def test_crnt_zero_initial_copy_not_high_copy_ode_only():
    """Birth-death 0 <-> X with X0=0 must not be advised as high-copy ODE-only."""
    bngl = """
begin model
begin parameters
  k 1
end parameters
begin molecule types
  X()
end molecule types
begin seed species
  X() 0
end seed species
begin reaction rules
  0 <-> X() k, k
end reaction rules
end model
"""
    model = bionetgen.BioNetGenModel(_cpp.parse_string(bngl))
    model.generate_network()
    payload = export_crnt_lean_network_data(model)
    analysis_json = {
        "version": 19,
        "deficiency": 0,
        "numSpecies": payload.network_data["numSpecies"],
        "numComplexes": 2,
        "numReactions": len(payload.network_data["reactions"]),
        "numLinkageClasses": 1,
        "numStrongLinkageClasses": 1,
        "numTerminalSLC": 1,
        "stoichRank": 1,
        "conservationLawDim": 0,
        "weaklyReversible": True,
        "hasSiphon": False,
        "minimalSiphons": [],
    }
    res = parse_crnt_lean_analysis(analysis_json, payload, model.crn_provenance)
    advisory = build_crnt_simulation_advisory(res, model)
    assert advisory.recommended_backends != ("ode",)
    assert "ssa" in advisory.recommended_backends
    assert not any("High-copy regime" in note for note in advisory.notes)


# ---------------------------------------------------------------------------
# I5, I6, species-swap bijection, and I11
# ---------------------------------------------------------------------------


def test_i5_semantic_equal_respects_setparameter_intervention():
    """Models using k vs j with identical setParameter('k', 2) must not be declared equal."""
    tmpl = """
begin model
begin parameters
  k 1
  j 1
end parameters
begin molecule types
  A()
  B()
end molecule types
begin seed species
  A() 10
end seed species
begin observables
  Molecules nA A()
end observables
begin reaction rules
  A() -> B() {rate}
end reaction rules
end model
setParameter("k", 2)
simulate({{method=>"ode", t_end=>1, n_steps=>10}})
"""
    m1 = bionetgen.BioNetGenModel(_cpp.parse_string(tmpl.format(rate="k")))
    m2 = bionetgen.BioNetGenModel(_cpp.parse_string(tmpl.format(rate="j")))
    try:
        eq = bionetgen.semantic_equal(m1, m2)
        assert eq is False
    except EqualityUndecided:
        # Undecided is acceptable; false True is forbidden.
        pass


def test_i6_compartment_suffix_observables_not_falsely_equal():
    """Observables A()@CP vs A()@EC on a two-compartment transfer model must be unequal."""
    tmpl = """
begin model
begin parameters
  k 1
end parameters
begin compartments
  EC 3 1
  PM 2 1 EC
  CP 3 1 PM
end compartments
begin molecule types
  A()
end molecule types
begin seed species
  @CP:A() 10
  @EC:A() 20
end seed species
begin observables
  Molecules obs {obs_pat}
end observables
begin reaction rules
  @CP:A() -> @EC:A() k
end reaction rules
end model
"""
    m_cp = bionetgen.BioNetGenModel(_cpp.parse_string(tmpl.format(obs_pat="A()@CP")))
    m_ec = bionetgen.BioNetGenModel(_cpp.parse_string(tmpl.format(obs_pat="A()@EC")))
    assert bionetgen.semantic_equal(m_cp, m_ec) is False


def test_consistent_species_pair_swap_is_equal():
    """Consistently swapping A <-> B across seeds, rules, and observables is isomorphic."""
    m1_src = """
begin model
begin parameters
  k 1
end parameters
begin molecule types
  A()
  B()
end molecule types
begin seed species
  A() 10
  B() 0
end seed species
begin observables
  Molecules obs A()
end observables
begin reaction rules
  A() -> B() k
end reaction rules
end model
"""
    m2_src = """
begin model
begin parameters
  k 1
end parameters
begin molecule types
  A()
  B()
end molecule types
begin seed species
  A() 0
  B() 10
end seed species
begin observables
  Molecules obs B()
end observables
begin reaction rules
  B() -> A() k
end reaction rules
end model
"""
    m1 = bionetgen.BioNetGenModel(_cpp.parse_string(m1_src))
    m2 = bionetgen.BioNetGenModel(_cpp.parse_string(m2_src))
    assert bionetgen.semantic_equal(m1, m2) is True


def test_i11_eq_time_certificate_executes_real_fixture():
    """EQ-time certificate must execute the actual A0=4 fixture and match 4*exp(-0.5) < 4*exp(-0.25)."""
    from tests.validation.eq_catalogue import _certificate_row

    row = _certificate_row("EQ-time")
    assert row["status"] == "PASS"
    left = row["witness"]["left"]
    right = row["witness"]["right"]
    assert math.isclose(left, 4.0 * math.exp(-0.5), rel_tol=1e-4)
    assert math.isclose(right, 4.0 * math.exp(-0.25), rel_tol=1e-4)
    assert left < right

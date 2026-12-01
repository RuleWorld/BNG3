"""Regression tests for Domain 1 (PARSE-1 through PARSE-12) audit fixes.

Covers all parser, AST, expression, graph core, and unit fixes from the
2026-12-01 adversarial sweep:
- PARSE-1:  Relational operators bind tighter than equality in expressions & rate laws
            (while preserving canonical BNG2.pl `-2^2 == +4` and `2^3^2 == 64`)
- PARSE-2:  `Node::get_BNG2_string` and `PatternGraph::computeFingerprint` preserve `!?`
- PARSE-3:  Compartment-prefixed observables (`@COMP:pattern`) filter in local functions
- PARSE-4:  `UnitParser` recursion depth limit prevents SIGSEGV stack overflow
- PARSE-5:  `parseModelSource` checks ANTLR lexer errors (rejects Unicode minus, backtick)
- PARSE-6:  `PatternGraphBuilder` rejects undeclared components, molecule-level `!+`/`!?`,
            dangling single-endpoint bond indices, and 3-way hyperbonds
- PARSE-7:  `Node::less` and `PatternGraph` comparators obey strict weak ordering on wildcards
- PARSE-8:  Labeled compartment declarations (`c1: EC 3 100`) parse name & parent cleanly
- PARSE-9:  `ParameterList::expressionIsTimeDependent` treats pure math builtins as static
- PARSE-10: Out-of-order model blocks defer seed compartment inference, compartment volumes,
            and reaction delay validation until all blocks are visited
- PARSE-11: `normalizeUnitSyntax` handles block-header comments & multi-seed lines,
            `normalizeIntegerStateTransitions` strips comments & scopes to declared states,
            `visitObservable_def` unmangles keyword observable types
- PARSE-12: `visitEvent_def` preserves `%` modulo spacing; `10%3` in expression blocks and
            explicit unbound `A(b!-)` in pattern blocks parse cleanly
"""

from __future__ import annotations

from pathlib import Path

import pytest

import bionetgen._bionetgen_cpp as cpp

# ---------------------------------------------------------------------------
# PARSE-1: Relational tighter than equality (preserving canonical BNG2 ^)
# ---------------------------------------------------------------------------


def test_parse1_relational_binds_tighter_than_equality():
    bngl = """begin model
begin parameters
  r1  0 == 1 < 0
  r2  1 < 2 == 3 > 1
  r3  0 != 1 < 0
  r4  1 == 2 <= 1
  p1  -2^2
  p2  2^3^2
end parameters
end model
"""
    m = cpp.parse_string(bngl)
    m.parameter_list.evaluate_all()
    assert m.get_parameter("r1").value == pytest.approx(1.0)
    assert m.get_parameter("r2").value == pytest.approx(1.0)
    assert m.get_parameter("r3").value == pytest.approx(0.0)
    assert m.get_parameter("r4").value == pytest.approx(0.0)
    # Canonical BNG2.pl precedence is intentionally preserved in BNGParser
    assert m.get_parameter("p1").value == pytest.approx(4.0)
    assert m.get_parameter("p2").value == pytest.approx(64.0)


def test_parse1_rate_law_relational_binds_tighter_than_equality():
    bngl = """begin model
begin molecule types
  A()
  B()
end molecule types
begin seed species
  A() 10
end seed species
begin observables
  Molecules B_obs B()
end observables
begin reaction rules
  A() -> B() 0 == 1 < 0
end reaction rules
end model
"""
    m = cpp.parse_string(bngl)
    net = cpp.generate_network(m)
    ode = cpp.simulate_ode(m, net, t_end=1.0, n_steps=5)
    # Rate constant is (0 == (1 < 0)) == 1.0, so B(1) = 10*(1 - exp(-1)) > 6
    assert ode["observables"]["B_obs"][-1] == pytest.approx(
        10.0 * (1.0 - 2.718281828459045**-1), rel=1e-3
    )


# ---------------------------------------------------------------------------
# PARSE-2: Wildcard bond !? not corrupted into !+
# ---------------------------------------------------------------------------


def test_parse2_wildcard_bond_qmark_preserved_in_ast_and_hybrid(tmp_path: Path):
    bngl = """begin model
begin parameters
  k 1.0
end parameters
begin molecule types
  A(b)
  B(a)
  P()
  L() population
end molecule types
begin seed species
  A(b) 100
  A(b!1).B(a!1) 100
  P() 100
end seed species
begin population maps
  P() -> L()
end population maps
begin reaction rules
  r1: A(b!?) + P() -> P() k DeleteMolecules
  r2: A(b!+) + P() -> P() k DeleteMolecules
end reaction rules
end model
generate_hybrid_model({overwrite=>1, execute=>0})
"""
    m = cpp.parse_string(bngl)
    assert m.reaction_rules[0].reactant_patterns == ["A(b!?)", "P()"]
    assert m.reaction_rules[1].reactant_patterns == ["A(b!+)", "P()"]

    src = tmp_path / "t.bngl"
    src.write_text(bngl, encoding="utf-8")
    m2 = cpp.parse_file(str(src))
    cpp.execute(m2, str(src))
    hpp_text = (tmp_path / "t_hpp.bngl").read_text(encoding="utf-8")
    r1_lines = [line.strip() for line in hpp_text.splitlines() if "r1_v" in line]
    r2_lines = [line.strip() for line in hpp_text.splitlines() if "r2_v" in line]
    assert r1_lines and all("A(b!?)" in line for line in r1_lines)
    assert r2_lines and all("A(b!+)" in line for line in r2_lines)


# ---------------------------------------------------------------------------
# PARSE-3: Compartment-prefixed observables in local functions
# ---------------------------------------------------------------------------


def test_parse3_prefix_compartment_observable_in_local_function():
    bngl = """begin model
begin compartments
  EC 3 100
  PM 2 10 EC
  CP 3 100 PM
end compartments
begin molecule types
  A(b, s~u~p)
end molecule types
begin seed species
  @EC:A(b!1, s~u).A(b!1, s~p) 10
  @CP:A(b!1, s~u).A(b!1, s~p) 10
end seed species
begin observables
  Molecules P_CP @CP:A(s~p)
  Molecules EC_pp @EC:A(b!1, s~p).A(b!1, s~p)
  Molecules CP_pp @CP:A(b!1, s~p).A(b!1, s~p)
end observables
begin functions
  rate_fn(x) = P_CP(x)
end functions
begin reaction rules
  %x::A(s~u) -> %x::A(s~p) rate_fn(x)
end reaction rules
end model
"""
    m = cpp.parse_string(bngl)
    net = cpp.generate_network(m)
    ode = cpp.simulate_ode(m, net, t_end=1.0, n_steps=5)
    assert ode["observables"]["EC_pp"][-1] == pytest.approx(0.0, abs=1e-12)
    assert ode["observables"]["CP_pp"][-1] > 10.0


# ---------------------------------------------------------------------------
# PARSE-4: UnitParser bounded recursion depth
# ---------------------------------------------------------------------------


def test_parse4_deeply_nested_unit_expression_fails_cleanly():
    deep = "(" * 5000 + "s" + ")" * 5000
    with pytest.raises(Exception, match="nesting depth|unit"):
        cpp.parse_string(
            f"begin model\nbegin parameters\n  k 1.0 [{deep}]\nend parameters\nend model\n"
        )

    with pytest.raises(Exception, match="nesting depth|unit"):
        cpp.parse_string(
            f"begin model\nbegin units\n  unit myu = {deep}\nend units\nend model\n"
        )

    # Normal nesting still parses cleanly
    ok = cpp.parse_string(
        "begin model\nbegin parameters\n  k 1.0 [(((s)))]\nend parameters\nend model\n"
    )
    assert ok.get_parameter("k").value == pytest.approx(1.0)


# ---------------------------------------------------------------------------
# PARSE-5: parseModelSource checks ANTLR lexer errors
# ---------------------------------------------------------------------------


def test_parse5_lexer_errors_rejected_in_parse_model_source():
    # Unicode minus sign U+2212 must not be silently dropped (flipping -5 to +5)
    with pytest.raises(Exception):
        cpp.parse_string(
            "begin model\nbegin parameters\n  k \u22125\nend parameters\nend model\n"
        )

    # Stray backtick must not be silently dropped
    with pytest.raises(Exception):
        cpp.parse_string(
            "begin model\nbegin parameters\n  k2 5`+1\nend parameters\nend model\n"
        )


# ---------------------------------------------------------------------------
# PARSE-6: PatternGraphBuilder validation (undeclared comps, wildcards, bonds)
# ---------------------------------------------------------------------------


def test_parse6_pattern_graph_builder_validation():
    # 1. Undeclared component on explicitly declared molecule type
    with pytest.raises(Exception, match="Undeclared component|typo"):
        cpp.parse_string("""begin model
begin molecule types
  A(x~u~p)
end molecule types
begin seed species
  A(x~u) 100
end seed species
begin reaction rules
  A(typo~p) -> 0 1.0
end reaction rules
end model
""")

    # 2. Molecule-level bond wildcards (!+ and !?)
    for wc in ("!+", "!?"):
        with pytest.raises(Exception, match="Molecule-level bond wildcard"):
            cpp.parse_string(f"""begin model
begin molecule types
  A(b, c)
  B(a)
end molecule types
begin seed species
  A(b, c) 100
end seed species
begin reaction rules
  A(b){wc} -> 0 1.0 DeleteMolecules
end reaction rules
end model
""")

    # 3. Dangling single-endpoint bond index in seed species (must fail),
    # while canonical single-ended '!1' wildcard bonds in reaction rules parse as '!+'.
    with pytest.raises(Exception, match="Dangling bond"):
        cpp.parse_string("""begin model
begin molecule types
  A(b)
end molecule types
begin seed species
  A(b!1) 100
end seed species
begin reaction rules
  A(b) -> 0 1.0
end reaction rules
end model
""")

    m_single_ended = cpp.parse_string("""begin model
begin molecule types
  Rec(a)
  Lig(l, l)
end molecule types
begin seed species
  Rec(a) 10
  Lig(l, l) 10
end seed species
begin reaction rules
  Rec(a) + Lig(l,l!1) <-> Rec(a!2).Lig(l!2,l!1) 1.0, 1.0
end reaction rules
end model
""")
    assert len(m_single_ended.reaction_rules) == 1

    # 4. 3-way hyperbond
    with pytest.raises(Exception, match="Hyperbond"):
        cpp.parse_string("""begin model
begin molecule types
  A(b)
  B(a)
  C(a)
end molecule types
begin seed species
  A(b) 100
end seed species
begin reaction rules
  A(b!1).B(a!1).C(a!1) -> 0 1.0 DeleteMolecules
end reaction rules
end model
""")

    # 5. Model without `begin molecule types` still infers components cleanly
    inferred = cpp.parse_string("""begin model
begin seed species
  A(x~u) 10
end seed species
begin reaction rules
  A(x~u) -> A(x~p) 1.0
end reaction rules
end model
""")
    assert cpp.generate_network(inferred).num_species == 2


# ---------------------------------------------------------------------------
# PARSE-7: Strict weak ordering on wildcard states in Node & PatternGraph
# ---------------------------------------------------------------------------


def test_parse7_strict_weak_ordering_wildcard_states():
    m = cpp.parse_string("""begin model
begin molecule types
  A(b~a~b~c,b~a~b~c,b~a~b~c,b~a~b~c)
end molecule types
begin reaction rules
  r1: A(b~?,b~a,b~?,b~c) -> 0 1.0
  r2: A(b~a,b~?,b~c,b~?) -> 0 1.0
end reaction rules
end model
""")
    p1 = m.reaction_rules[0].reactant_patterns[0]
    p2 = m.reaction_rules[1].reactant_patterns[0]
    assert p1 == p2
    assert p1 == "A(b~?,b~?,b~a,b~c)"

    states = ["~c"] * 3 + ["~?"] * 3 + ["~a"] * 4
    m2 = cpp.parse_string(
        "begin model\nbegin molecule types\n  A("
        + ",".join(["b~a~b~c"] * 10)
        + ")\nend molecule types\nbegin reaction rules\n  A("
        + ",".join("b" + s for s in states)
        + ") -> 0 1.0\nend reaction rules\nend model\n"
    )
    assert (
        m2.reaction_rules[0].reactant_patterns[0]
        == "A(b~?,b~?,b~?,b~a,b~a,b~a,b~a,b~c,b~c,b~c)"
    )


# ---------------------------------------------------------------------------
# PARSE-8: Labeled compartment declarations
# ---------------------------------------------------------------------------


def test_parse8_labeled_compartment_declarations():
    m = cpp.parse_string("""begin model
begin compartments
  c1: EC 3 100
  c2: PM 2 10 EC
  c3: CP 3 50 PM
end compartments
end model
""")
    comps = [(c.name, c.dimension, c.volume, c.parent) for c in m.compartments]
    assert comps == [
        ("EC", 3, 100.0, ""),
        ("PM", 2, 10.0, "EC"),
        ("CP", 3, 50.0, "PM"),
    ]


# ---------------------------------------------------------------------------
# PARSE-9: Constant math builtins not misclassified as time-dependent
# ---------------------------------------------------------------------------


def test_parse9_pure_math_builtins_static_for_delays_and_compartments():
    m = cpp.parse_string("""begin model
begin parameters
  tau   sqrt(4)
  tau2  exp(0) + abs(-1) + min(1, 2)
  V_ec  sqrt(100)
  k     1.0
end parameters
begin compartments
  EC 3 V_ec
end compartments
begin molecule types
  A()
  B()
end molecule types
begin seed species
  @EC:A() 10
end seed species
begin reaction rules
  A() -> B() k delay=tau
  B() -> A() k delay=tau2
end reaction rules
end model
""")
    m.parameter_list.evaluate_all()
    assert m.get_parameter("tau").value == pytest.approx(2.0)
    assert m.get_parameter("tau2").value == pytest.approx(3.0)
    assert m.compartments[0].volume == pytest.approx(10.0)
    assert m.reaction_rules[0].has_delay
    assert m.reaction_rules[1].has_delay

    # Time-dependent math builtin must still be rejected for reaction delay
    with pytest.raises(Exception, match="cannot depend on time"):
        cpp.parse_string("""begin model
begin parameters
  tau_t sqrt(1 + time)
  k 1.0
end parameters
begin molecule types
  A()
  B()
end molecule types
begin seed species
  A() 10
end seed species
begin reaction rules
  A() -> B() k delay=tau_t
end reaction rules
end model
""")


# ---------------------------------------------------------------------------
# PARSE-10: Out-of-order model blocks
# ---------------------------------------------------------------------------


def test_parse10_out_of_order_blocks_compartments_parameters_delays():
    # 1. seed species before compartments -> infers 2D surface PM, not trailing CP
    m1 = cpp.parse_string("""begin model
begin molecule types
  A(b)
  B(a)
end molecule types
begin seed species
  A(b!1)@PM.B(a!1)@CP 10
end seed species
begin compartments
  EC 3 100
  PM 2 10 EC
  CP 3 100 PM
end compartments
end model
""")
    assert m1.seed_species[0].compartment == "PM"
    net1 = cpp.generate_network(m1)
    assert any(name.startswith("@PM:") for name in net1.species_names)

    # 2. compartments before parameters + reaction rules with delay before parameters
    m2 = cpp.parse_string("""begin model
begin compartments
  EC 3 V_ec
end compartments
begin molecule types
  A()
  B()
end molecule types
begin seed species
  @EC:A() 10
end seed species
begin reaction rules
  A() -> B() k delay=tau
end reaction rules
begin parameters
  V_ec 25.0
  k    1.0
  tau  sqrt(9)
end parameters
end model
""")
    assert m2.compartments[0].volume == pytest.approx(25.0)
    assert m2.get_parameter("tau").value == pytest.approx(3.0)


# ---------------------------------------------------------------------------
# PARSE-11: Pre-normalizer fixes (seed units, integer states, keyword obs type)
# ---------------------------------------------------------------------------


def test_parse11_prenormalizer_seed_units_integer_states_and_obs_type():
    # 1. Multi-seed line + block-header comments
    m1 = cpp.parse_string("""begin model
begin parameters # header comment
  k 1.0 [1/s]
end parameters # end comment
begin molecule types
  A()
  B()
  C()
  D()
end molecule types
begin seed species # seed header comment
  A() 10  B() 20
  C() 30 [uM]
  D() 40 [nM]  A() 5 [mM]
end seed species # end seeds
end model
""")
    assert m1.get_parameter("k").unit == "1/s"
    assert [(s.pattern, s.unit) for s in m1.seed_species] == [
        ("A()", ""),
        ("B()", ""),
        ("C()", "uM"),
        ("D()", "nM"),
        ("A()", "mM"),
    ]

    # 2. Comments and unrelated molecules do not inflate integer-state expansion
    m2 = cpp.parse_string("""begin model
begin molecule types
  A(s~0~1~2)
  B(t~0~1~2~3~4~5)
end molecule types
begin seed species
  A(s~2) 10
end seed species
# note: ~99
begin reaction rules
  A(s~^[0]) -> A(s~--) 1.0
end reaction rules
end model
""")
    assert len(m2.reaction_rules) == 2

    # 3. Keyword parameter `species` does not leak __bng3_kw_ into observable type
    m3 = cpp.parse_string("""begin model
begin parameters
  species 5
end parameters
begin molecule types
  A()
end molecule types
begin observables
  species ObsA A()
end observables
end model
""")
    assert m3.observables[0].type == "species"


# ---------------------------------------------------------------------------
# PARSE-12: Modulo in events & expressions, explicit unbound bond !-
# ---------------------------------------------------------------------------


def test_parse12_modulo_in_events_and_expressions_and_explicit_unbound():
    # 1. Modulo in bng3_events (both spaced and unspaced)
    m_ev = cpp.parse_string("""begin model
begin parameters
  a 10
  b 3
  res 0
  res2 0
end parameters
begin molecule types
  A()
end molecule types
begin seed species
  A() 0
end seed species
begin observables
  Molecules A_obs A()
end observables
begin reaction rules
  0 -> A() res + res2
end reaction rules
begin bng3_events version 1
  event "e1"
    trigger: time >= 0.5
    initial_value: false
    persistent: true
    use_values_from_trigger_time: true
    assignment: res = a % b
    assignment: res2 = a%b
  end event
end bng3_events
end model
""")
    assert m_ev is not None
    assert len(m_ev.get_parameter("a").name) == 1

    # 2. Unspaced modulo in parameters
    m_mod = cpp.parse_string("""begin model
begin parameters
  r 10%3
end parameters
end model
""")
    m_mod.parameter_list.evaluate_all()
    assert m_mod.get_parameter("r").value == pytest.approx(1.0)

    # 3. Explicit unbound bond A(b!-) matches only unbound A(b)
    m_ub = cpp.parse_string("""begin model
begin molecule types
  A(b, s~u~p)
  B(a)
end molecule types
begin seed species
  A(b!-, s~u) 10
  A(b!1, s~u).B(a!1) 10
end seed species
begin reaction rules
  A(b!-, s~u) -> 0 1.0
end reaction rules
end model
""")
    net = cpp.generate_network(m_ub)
    assert net.num_reactions == 1

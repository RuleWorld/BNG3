"""Regression tests for round-3 PARSE domain audit fixes (PARSE-NEW-1 .. PARSE-NEW-12)."""

from __future__ import annotations

from pathlib import Path
import re

import pytest

from bionetgen import _bionetgen_cpp as cpp

# --------------------------------------------------------------------------- #
# PARSE-NEW-1: NodeType::less strict weak ordering & molecule/component name collision
# --------------------------------------------------------------------------- #


def test_parse_new_1_molecule_component_same_name_canonicalization(tmp_path: Path):
    def run_ring(mol_name: str) -> str:
        bngl = tmp_path / f"ring_{mol_name}.bngl"
        bngl.write_text(
            f"""begin model
begin parameters
  k 1.0
end parameters
begin molecule types
  {mol_name}(X~0~1,a)
end molecule types
begin seed species
  {mol_name}(X~0!1,a!2).{mol_name}(X~0!2,a!3).{mol_name}(X~0!3,a!4).{mol_name}(X~0!4,a!1) 10
end seed species
begin reaction rules
  {mol_name}(X~0!1,a!2).{mol_name}(X~0!2,a!3) -> {mol_name}(X~1!1,a!2).{mol_name}(X~0!2,a!3) k
end reaction rules
end model
generate_network({{overwrite=>1,check_iso=>0}})
""",
            encoding="utf-8",
        )
        m = cpp.parse_file(str(bngl))
        cpp.execute(m, str(bngl))
        return (tmp_path / f"ring_{mol_name}.net").read_text(encoding="utf-8")

    net_y = run_ring("Y")
    net_x = run_ring("X")

    def extract_section(net_text: str, name: str) -> list[str]:
        m = re.search(rf"begin {name}\n(.*?)end {name}", net_text, re.S)
        assert m is not None
        return [line.strip() for line in m.group(1).splitlines() if line.strip()]

    species_y = extract_section(net_y, "species")
    species_x = extract_section(net_x, "species")
    rxns_y = extract_section(net_y, "reactions")
    rxns_x = extract_section(net_x, "reactions")

    assert len(species_x) == len(species_y) == 5
    assert len(rxns_x) == len(rxns_y) == 4
    # Reaction rate laws must match identically (including symmetry factor 4*k).
    rates_y = sorted(line.split()[3] for line in rxns_y)
    rates_x = sorted(line.split()[3] for line in rxns_x)
    assert rates_x == rates_y == ["4*k", "k", "k", "k"]


def test_parse_new_1_homodimer_sbml_multi_symmetry(tmp_path: Path):
    def run_dimer(mol_name: str) -> str:
        bngl = tmp_path / f"dimer_{mol_name}.bngl"
        bngl.write_text(
            f"""begin model
begin parameters
  k 1.0
end parameters
begin molecule types
  {mol_name}(X~0~1,a)
end molecule types
begin seed species
  {mol_name}(X~0,a) 10
end seed species
begin reaction rules
  {mol_name}(X~0,a) + {mol_name}(X~0,a) -> {mol_name}(X~0,a!1).{mol_name}(X~0,a!1) k
end reaction rules
end model
writeSBMLMulti()
""",
            encoding="utf-8",
        )
        m = cpp.parse_file(str(bngl))
        cpp.execute(m, str(bngl))
        return (tmp_path / f"dimer_{mol_name}_sbml_multi.xml").read_text(
            encoding="utf-8"
        )

    xml_y = run_dimer("Y")
    xml_x = run_dimer("X")
    assert "0.5" in xml_y
    assert "0.5" in xml_x


# --------------------------------------------------------------------------- #
# PARSE-NEW-2: Invalid custom unit IDs rejected & safe unit resolution (no UB)
# --------------------------------------------------------------------------- #


@pytest.mark.parametrize("bad_id", ["per-s", "1bad", "a+b", "u/s"])
def test_parse_new_2_reject_unparseable_custom_unit_ids(bad_id: str):
    src = f"""begin model
begin units
  unit {bad_id} = 1/s
end units
begin parameters
  k 1.0
end parameters
end model
"""
    with pytest.raises(RuntimeError, match="invalid unit name"):
        cpp.parse_string(src)


def test_parse_new_2_define_unit_api_rejects_invalid_id():
    m = cpp.parse_string(
        "begin model\nbegin parameters\n  k 1.0\nend parameters\nend model\n"
    )
    with pytest.raises(RuntimeError, match="invalid unit name"):
        m.define_unit("per-s", "1/s")
    with pytest.raises(RuntimeError, match="invalid unit name"):
        m.define_unit("9unit", "1/s")


def test_parse_new_2_valid_custom_unit_resolves_cleanly():
    src = """begin model
begin units
  unit per_s = 1/s
end units
begin compartments
  CP 3 1.0 [L]
end compartments
begin parameters
  k 2.0 [per_s]
end parameters
begin molecule types
  A()
end molecule types
begin seed species
  @CP:A() 10 [item]
end seed species
begin reaction rules
  A() -> 0 k
end reaction rules
end model
"""
    m = cpp.parse_string(src)
    net = cpp.generate_network(m)
    assert net.num_species == 1
    assert net.num_reactions == 1


# --------------------------------------------------------------------------- #
# PARSE-NEW-3: Molecule correspondence tags (%tag) honored in ReactionRule
# --------------------------------------------------------------------------- #


def test_parse_new_3_molecule_tag_exchange_preserves_unmatched_components():
    src = """begin model
begin parameters
  k 1.0
end parameters
begin molecule types
  A(x~0~1,y~u~p)
end molecule types
begin seed species
  A(x~0,y~u) 10
  A(x~1,y~p) 10
end seed species
begin reaction rules
  A(x~0)%1 + A(x~1)%2 -> A(x~0)%2 + A(x~1)%1 k
end reaction rules
end model
"""
    m = cpp.parse_string(src)
    net = cpp.generate_network(m)
    assert net.num_species == 4
    # Two reactions: (0,u)+(1,p) -> (0,p)+(1,u) and (0,p)+(1,u) -> (0,u)+(1,p)
    assert net.num_reactions == 2
    assert all("%" not in s for s in net.species_names)
    assert "A(x~0,y~p)" in net.species_names
    assert "A(x~1,y~u)" in net.species_names


def test_parse_new_3_molecule_tag_selective_deletion():
    src = """begin model
begin parameters
  k 1.0
end parameters
begin molecule types
  A(x~0~1,y~u~p)
end molecule types
begin seed species
  A(x~0,y~u) 10
  A(x~1,y~p) 10
end seed species
begin reaction rules
  A(x~0)%1 + A(x~1)%2 -> A(x~0)%2 k
end reaction rules
end model
"""
    m = cpp.parse_string(src)
    net = cpp.generate_network(m)
    # %2 is A(x~1,y~p) -> becomes A(x~0,y~p); %1 (A(x~0,y~u)) is deleted.
    # Two reactions: (0,u)+(1,p) -> (0,p) and (0,p)+(1,p) -> (0,p).
    assert net.num_species == 3
    assert "A(x~0,y~p)" in net.species_names
    assert net.num_reactions == 2
    assert all("%" not in s for s in net.species_names)


def test_parse_new_3_pre_paren_molecule_tag_and_zero_order_synthesis():
    src = """begin model
begin parameters
  k 1.0
end parameters
begin molecule types
  A(x~0~1,y~u~p)
end molecule types
begin seed species
  A(x~0,y~u) 10
  A(x~1,y~p) 10
end seed species
begin reaction rules
  A%1(x~0) + A%2(x~1) -> A%2(x~0) + A%1(x~1) k
  0 -> A(x~0,y~u)%9 k
end reaction rules
end model
"""
    m = cpp.parse_string(src)
    net = cpp.generate_network(m)
    assert net.num_species == 4
    assert all("%" not in s for s in net.species_names)


# --------------------------------------------------------------------------- #
# PARSE-NEW-4: Reject defined-to-wildcard state transitions in rules
# --------------------------------------------------------------------------- #


@pytest.mark.parametrize(
    "rule_line",
    [
        "A(x~1) -> A(x) k",
        "A(x~1) -> A(x~?) k",
        "A(x~1) + B(y) -> A(x!1).B(y!1) k",
        "A(x) <-> A(x~1) k, k",
    ],
)
def test_parse_new_4_reject_defined_to_wildcard_state_transition(rule_line: str):
    src = f"""begin model
begin parameters
  k 1.0
end parameters
begin molecule types
  A(x~0~1)
  B(y)
end molecule types
begin seed species
  A(x~1) 10
  B(y) 10
end seed species
begin reaction rules
  {rule_line}
end reaction rules
end model
"""
    with pytest.raises(RuntimeError, match="wildcard/unspecified state"):
        cpp.parse_string(src)


def test_parse_new_4_valid_wildcard_and_omitted_component_rules_still_work():
    src = """begin model
begin parameters
  k 1.0
end parameters
begin molecule types
  A(x~0~1,b)
  B(y)
end molecule types
begin seed species
  A(x~0,b) 10
  B(y) 10
end seed species
begin reaction rules
  A(x) -> A(x~1) k
  A(x~?,b) + B(y) -> A(x~?,b!1).B(y!1) k
  A(b) + B(y) -> A(b!1).B(y!1) k
end reaction rules
end model
"""
    m = cpp.parse_string(src)
    net = cpp.generate_network(m)
    assert net.num_species >= 2
    assert all("~?" not in s for s in net.species_names)


# --------------------------------------------------------------------------- #
# PARSE-NEW-5: Bounded recursion depth in FunctionProduct / TFUN normalization
# --------------------------------------------------------------------------- #


def test_parse_new_5_deep_function_product_nesting_throws_instead_of_crashing():
    expr = "1"
    for _ in range(400):
        expr = f"FunctionProduct({expr},1)"
    src = f"""begin model
begin parameters
  k 1.0
end parameters
begin functions
  f() = {expr}
end functions
end model
"""
    with pytest.raises(RuntimeError, match="nesting depth"):
        cpp.parse_string(src)


def test_parse_new_5_deep_tfun_nesting_throws_instead_of_crashing():
    expr = "1"
    for _ in range(400):
        expr = f"TFUN([0,1],[0,1],{expr})"
    src = f"""begin model
begin parameters
  k 1.0
end parameters
begin functions
  f() = {expr}
end functions
end model
"""
    with pytest.raises(RuntimeError, match="nesting depth"):
        cpp.parse_string(src)


# --------------------------------------------------------------------------- #
# PARSE-NEW-6: Event delay dynamic duration rejection, delay(Obs()/time), & function expansion
# --------------------------------------------------------------------------- #


@pytest.mark.parametrize(
    "trigger_expr",
    [
        "delay(A_obs, A_obs()) > 5",
        "delay(A_obs, time) > 5",
    ],
)
def test_parse_new_6_event_rejects_dynamic_delay_duration(trigger_expr: str):
    src = f"""begin model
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
begin bng3_events version 1
  event "e1"
    trigger: {trigger_expr}
    initial_value: false
    persistent: true
    use_values_from_trigger_time: true
    assignment: k = 2.0
  end event
end bng3_events
end model
"""
    m = cpp.parse_string(src)
    with pytest.raises(RuntimeError, match="delay expression duration must be static"):
        net = cpp.generate_network(m)
        cpp.simulate_ode(m, net, t_end=1.0, n_steps=10)


def test_parse_new_6_event_accepts_delay_obs_ref_time_and_function_delay_priority():
    src = """begin model
begin parameters
  k 1.0
  p 0.0
  q 0.0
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
begin functions
  my_delay() = 0.2
  my_prio() = A_obs + 1.0
end functions
begin reaction rules
  A() -> 0 k
end reaction rules
begin bng3_events version 1
  event "e1"
    trigger: delay(A_obs(), 0.2) < 8
    initial_value: false
    persistent: true
    use_values_from_trigger_time: true
    delay: my_delay()
    priority: my_prio()
    assignment: p = 1.0
  end event
  event "e2"
    trigger: delay(time, 0.2) > 0.3
    initial_value: false
    persistent: true
    use_values_from_trigger_time: true
    assignment: q = 1.0
  end event
end bng3_events
end model
"""
    m = cpp.parse_string(src)
    net = cpp.generate_network(m)
    res = cpp.simulate_ode(m, net, t_end=1.0, n_steps=20)
    assert len(res["time"]) == 21
    assert res["observables"]["A_obs"][-1] < 10.0


# --------------------------------------------------------------------------- #
# PARSE-NEW-7: ThermoSourceNormalization separator lines & quoted '#' labels
# --------------------------------------------------------------------------- #


def test_parse_new_7_thermo_separator_lines_and_quoted_hash_labels():
    src = """begin model
begin parameters
  k 1.0
  w 2.0
end parameters
begin molecule types
  A(s~0~1)
end molecule types
begin seed species
  A(s~0) 10
end seed species
begin reaction rules
  ----
  ====
  R1: A(s~0) <-> A(s~1) k, k driven_by(w)
  ----
  R2: A(s~0) -> 0 k
  "rule#1": A(s~0) <-> A(s~1) k, k driven_by(w)
end reaction rules
end model
"""
    m = cpp.parse_string(src)
    assert len(m.reaction_rules) == 3
    r1, r2, r3 = m.reaction_rules
    assert r1.has_driving_work is True
    assert r2.has_driving_work is False
    assert r3.has_driving_work is True


# --------------------------------------------------------------------------- #
# PARSE-NEW-8: Two-argument setVolume("CP", val) parsing, execution & round-trip
# --------------------------------------------------------------------------- #


def test_parse_new_8_two_arg_set_volume_executes_and_roundtrips(tmp_path: Path):
    src = """begin model
begin compartments
  CP 3 1.0
end compartments
begin molecule types
  A()
end molecule types
begin seed species
  @CP:A() 10
end seed species
end model
setVolume("CP", 2.5)
"""
    bngl = tmp_path / "setvol.bngl"
    bngl.write_text(src, encoding="utf-8")
    m = cpp.parse_file(str(bngl))
    assert m.compartments[0].volume == pytest.approx(1.0)
    cpp.execute(m, str(bngl))
    assert m.compartments[0].volume == pytest.approx(2.5)

    # Round-trip a protocol-embedded setVolume through BnglWriter and re-execute.
    proto_src = """begin model
begin compartments
  CP 3 1.0
end compartments
begin molecule types
  A()
end molecule types
begin seed species
  @CP:A() 10
end seed species
begin protocol
  setVolume("CP", 4.0)
end protocol
end model
"""
    mp = cpp.parse_string(proto_src)
    emitted = cpp.io.write_bngl_string(mp)
    assert "setVolume(" in emitted
    mp2 = cpp.parse_string(emitted)
    assert len(mp2.protocol_actions) == 1
    assert mp2.protocol_actions[0].name == "setvolume"


def test_parse_new_8_two_arg_set_volume_in_actions_protocol_and_loose_model():
    for block_src in [
        """begin model
begin compartments
  CP 3 1.0
end compartments
begin actions
  setVolume("CP", 3.0)
end actions
end model
""",
        """begin model
begin compartments
  CP 3 1.0
end compartments
begin protocol
  setVolume("CP", 3.0)
end protocol
end model
""",
        """begin model
begin compartments
  CP 3 1.0
end compartments
setVolume("CP", 3.0)
end model
""",
    ]:
        m = cpp.parse_string(block_src)
        assert len(m.actions) + len(m.protocol_actions) >= 1


# --------------------------------------------------------------------------- #
# PARSE-NEW-9: Consuming delayed self-reactions not pruned as null reactions
# --------------------------------------------------------------------------- #


def test_parse_new_9_consuming_delayed_self_reaction_preserved():
    src = """begin model
begin parameters
  k 1.0
  tau 1.0
end parameters
begin molecule types
  A()
end molecule types
begin seed species
  A() 10.0
end seed species
begin observables
  Molecules A_obs A()
end observables
begin reaction rules
  A() -> A() k delay=tau
end reaction rules
end model
"""
    m = cpp.parse_string(src)
    net = cpp.generate_network(m)
    assert net.num_reactions == 1
    res = cpp.simulate_ode(m, net, t_end=2.0, n_steps=20)
    # Consuming delayed self-reaction sequesters A in transit for tau=1.0,
    # so A_obs must drop strictly below its initial concentration of 10.0.
    assert float(min(res["observables"]["A_obs"])) < 8.0


def test_parse_new_9_nonconsuming_delayed_self_reaction_still_pruned():
    src = """begin model
begin parameters
  k 1.0
  tau 1.0
end parameters
begin molecule types
  A()
end molecule types
begin seed species
  A() 10.0
end seed species
begin reaction rules
  A() -> A() k delay=tau NonConsuming
end reaction rules
end model
"""
    m = cpp.parse_string(src)
    net = cpp.generate_network(m)
    assert net.num_reactions == 0


# --------------------------------------------------------------------------- #
# PARSE-NEW-10: Inline '#' comments on block headers handled by pre-normalizers
# --------------------------------------------------------------------------- #


def test_parse_new_10_inline_comments_on_block_headers():
    src = """begin model
begin units # custom units
  unit per_s = 1/s
end units # done units
begin compartments # comps
  CP 3 1.0
end compartments # end comps
begin parameters # kinetic parameters
  k 1.0 [per_s]
end parameters # end parameters
begin molecule types # molecules
  A()
end molecule types # end molecules
begin population types # population molecules
  PopA()
end population types # end population types
begin seed species # initial conditions
  @CP:$A() 10
end seed species # end seeds
begin population maps # pop maps
  A() -> PopA() k
end population maps # end pop maps
begin functions # helper functions
  f() = k * 2
end functions # end functions
end model
"""
    m = cpp.parse_string(src)
    assert len(m.population_maps) == 1
    assert len(m.seed_species) == 1
    assert m.seed_species[0].is_constant is True
    assert len(m.functions) == 1


# --------------------------------------------------------------------------- #
# PARSE-NEW-11: Model::merge preserves population maps, units, & rejects dup events
# --------------------------------------------------------------------------- #


def test_parse_new_11_model_merge_preserves_population_maps_and_rejects_dup_events(
    tmp_path: Path,
):
    child = tmp_path / "child_pop.bngl"
    child.write_text(
        """begin model
begin parameters
  kpop 1.0
end parameters
begin molecule types
  A()
  PopA()
end molecule types
begin population maps
  A() -> PopA() kpop
end population maps
end model
""",
        encoding="utf-8",
    )
    parent = tmp_path / "parent_pop.bngl"
    parent.write_text(
        f"""begin model
begin parameters
  k 1.0
end parameters
begin molecule types
  B()
end molecule types
begin seed species
  B() 5
end seed species
end model
readFile({{file=>"{child.name}"}})
""",
        encoding="utf-8",
    )
    m = cpp.parse_file(str(parent))
    cpp.execute(m, str(parent))
    assert len(m.population_maps) == 1

    # Duplicate event ID across merged models must raise instead of silently duplicating.
    ev_child = tmp_path / "child_ev.bngl"
    ev_child.write_text(
        """begin model
begin parameters
  p2 0
end parameters
begin bng3_events version 1
  event "dup_ev"
    trigger: time > 1.0
    initial_value: false
    persistent: true
    use_values_from_trigger_time: true
    assignment: p2 = 2
  end event
end bng3_events
end model
""",
        encoding="utf-8",
    )
    ev_parent = tmp_path / "parent_ev.bngl"
    ev_parent.write_text(
        f"""begin model
begin parameters
  p1 0
end parameters
begin bng3_events version 1
  event "dup_ev"
    trigger: time > 0.5
    initial_value: false
    persistent: true
    use_values_from_trigger_time: true
    assignment: p1 = 1
  end event
end bng3_events
end model
readFile({{file=>"{ev_child.name}"}})
""",
        encoding="utf-8",
    )
    m_ev = cpp.parse_file(str(ev_parent))
    with pytest.raises(RuntimeError, match="duplicate BNG3 event id"):
        cpp.execute(m_ev, str(ev_parent))


# --------------------------------------------------------------------------- #
# PARSE-NEW-12: Reject non-zero integers as species patterns in reaction rules
# --------------------------------------------------------------------------- #


@pytest.mark.parametrize(
    "rule_line",
    [
        "2 -> A() 1.0",
        "A() -> 99 1.0",
        "A() + 3 -> A() + A() 1.0",
    ],
)
def test_parse_new_12_reject_nonzero_integer_in_reaction_rules(rule_line: str):
    src = f"""begin model
begin molecule types
  A()
end molecule types
begin seed species
  A() 10
end seed species
begin reaction rules
  {rule_line}
end reaction rules
end model
"""
    with pytest.raises(RuntimeError, match="only '0' is allowed as the null species"):
        cpp.parse_string(src)


def test_parse_new_12_zero_null_species_still_accepted():
    src = """begin model
begin molecule types
  A()
end molecule types
begin seed species
  A() 10
end seed species
begin reaction rules
  0 -> A() 1.0
  A() -> 0 1.0
end reaction rules
end model
"""
    m = cpp.parse_string(src)
    net = cpp.generate_network(m)
    assert net.num_reactions == 2

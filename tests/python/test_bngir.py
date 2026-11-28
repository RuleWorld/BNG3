import json
from pathlib import Path

import pytest

import bionetgen

jsonschema = pytest.importorskip("jsonschema")

from _extdep import require_extension

require_extension()


MODEL = r"""
version("2.2")
setModelName("bngir_fixture")
begin model
begin parameters
    k 0.1
end parameters
begin molecule types
    X()
end molecule types
begin seed species
    X() 100
end seed species
begin observables
    Molecules Xtot X()
end observables
begin functions
    rate() = 2*k
end functions
begin reaction rules
    X() -> 0 k
end reaction rules
end model
"""


def test_bngir_is_deterministic_and_source_free():
    model = bionetgen.BioNetGenModel(bionetgen.model._cpp.parse_string(MODEL))
    assert json.loads(model.to_bngir())["version"] == "0.2"
    first = model.to_bngir(provenance={"source": "fixture"}, version="0.1")
    second = bionetgen.to_bngir(model, provenance={"source": "fixture"}, version="0.1")

    assert first == second
    assert "begin model" not in first
    assert "GeneratedNetwork" not in first
    document = json.loads(first)
    assert document["format"] == "BNGIR"
    assert document["version"] == "0.1"
    assert "functions" in document["features"]["used"]
    assert document["model"]["parameters"] == [{"name": "k", "expression": "0.1"}]


def test_bngir_round_trip_semantic_equality():
    model = bionetgen.BioNetGenModel(bionetgen.model._cpp.parse_string(MODEL))
    restored = bionetgen.from_bngir(model.to_bngir())

    assert bionetgen.semantic_equal(model, restored)
    assert restored.name == "bngir_fixture"


def test_bngir_round_trips_delayed_rules_in_both_wire_versions():
    source = r"""
begin model
begin parameters
    tau 2
end parameters
begin molecule types
    A()
    B()
end molecule types
begin seed species
    A() 1
end seed species
begin reaction rules
    A() -> B() 1 delay=tau NonConsuming
end reaction rules
end model
"""
    model = bionetgen.BioNetGenModel(bionetgen.model._cpp.parse_string(source))
    for version in ("0.1", "0.2"):
        document = model.to_bngir(version=version)
        restored = bionetgen.from_bngir(document)
        assert bionetgen.semantic_equal(model, restored, version=version)
        assert len(restored._model.reaction_rules) == 1
        rule = restored._model.reaction_rules[0]
        assert rule.has_delay
        assert rule.delay_expression == "tau"
        assert rule.is_non_consuming


def test_bngir_document_conforms_to_published_schema():
    model = bionetgen.BioNetGenModel(bionetgen.model._cpp.parse_string(MODEL))
    for version in ("0.1", "0.2"):
        document = json.loads(model.to_bngir(version=version))
        schema_path = (
            Path(__file__).parents[2]
            / "provenance"
            / "schemas"
            / f"bngir-{version}.schema.json"
        )
        jsonschema.validate(document, json.loads(schema_path.read_text()))


def test_bngir_rejects_unknown_required_features():
    model = bionetgen.BioNetGenModel(bionetgen.model._cpp.parse_string(MODEL))
    document = json.loads(model.to_bngir(version="0.1"))
    document["features"]["required"] = ["future_backend_state"]

    with pytest.raises(ValueError, match="unsupported required BNGIR features"):
        bionetgen.from_bngir(document)


def test_bngir_population_reconstruction_fails_closed():
    model = bionetgen.BioNetGenModel(bionetgen.model._cpp.parse_string(MODEL))
    document = json.loads(model.to_bngir(version="0.1"))
    document["model"]["population_maps"] = [
        {"label": "pop", "pattern": "X()", "function": "lumped", "args": []}
    ]

    with pytest.raises(ValueError, match="population map is missing rate"):
        bionetgen.from_bngir(document)


def test_bngir_rejects_unknown_action_scope():
    model = bionetgen.BioNetGenModel(bionetgen.model._cpp.parse_string(MODEL))
    document = json.loads(model.to_bngir(version="0.1"))
    document["protocol"]["actions"] = [
        {"scope": "future", "name": "simulate", "arguments": {}}
    ]

    with pytest.raises(ValueError, match="unsupported BNGIR action scope"):
        bionetgen.from_bngir(document)


def test_bngir_preserves_model_and_simulation_protocol_actions():
    source = MODEL.replace(
        "end model\n",
        "begin protocol\nsimulate({method=>ode,t_end=>1,n_steps=>2})\nend protocol\nend model\nbegin actions\ngenerate_network({overwrite=>1})\nend actions\n",
    )
    model = bionetgen.BioNetGenModel(bionetgen.model._cpp.parse_string(source))
    for version in ("0.1", "0.2"):
        schema_path = (
            Path(__file__).parents[2]
            / "provenance"
            / "schemas"
            / f"bngir-{version}.schema.json"
        )
        jsonschema.validate(
            json.loads(model.to_bngir(version=version)),
            json.loads(schema_path.read_text()),
        )
        restored = bionetgen.from_bngir(model.to_bngir(version=version))
        assert bionetgen.semantic_equal(model, restored, version=version)


def test_bngir_round_trip_preserves_compartments_energy_and_population_types():
    source = r"""
version("2.2")
begin model
begin compartments
    CYT 3 1
    NUC 3 0.5 CYT
end compartments
begin molecule types
    X(site~u~p)
    P() population
end molecule types
begin seed species
    @NUC:X(site~u) 100
end seed species
begin energy patterns
    bind: X(site~p) 1.0
end energy patterns
end model
"""
    model = bionetgen.BioNetGenModel(bionetgen.model._cpp.parse_string(source))
    restored = bionetgen.from_bngir(model.to_bngir())

    assert bionetgen.semantic_equal(model, restored)


def test_bngir_v02_is_structural_and_schema_valid():
    model = bionetgen.BioNetGenModel(bionetgen.model._cpp.parse_string(MODEL))
    document = json.loads(model.to_bngir(version="0.2"))
    assert document["version"] == "0.2"
    assert "structured_patterns" in document["features"]["required"]
    assert "structured_expressions" in document["features"]["required"]
    seed_pattern = document["model"]["seeds"][0]["pattern"]
    assert seed_pattern["molecules"][0]["type"] == "X"
    assert not isinstance(seed_pattern, str)
    assert document["model"]["parameters"][0]["expression"]["kind"] == "number"
    schema_path = (
        Path(__file__).parents[2] / "provenance" / "schemas" / "bngir-0.2.schema.json"
    )
    jsonschema.validate(document, json.loads(schema_path.read_text()))


def test_bngir_v02_round_trip_semantic_equality():
    model = bionetgen.BioNetGenModel(bionetgen.model._cpp.parse_string(MODEL))
    restored = bionetgen.from_bngir(model.to_bngir(version="0.2"))
    assert bionetgen.semantic_equal(model, restored, version="0.2")
    assert restored.name == "bngir_fixture"


def test_bngir_v02_preserves_protocol_scopes():
    source = MODEL.replace(
        "end model\n",
        "begin protocol\nsimulate({method=>ode,t_end=>1,n_steps=>2})\nend protocol\nend model\nbegin actions\ngenerate_network({overwrite=>1})\nend actions\n",
    )
    model = bionetgen.BioNetGenModel(bionetgen.model._cpp.parse_string(source))
    document = json.loads(model.to_bngir(version="0.2"))
    assert [action["scope"] for action in document["protocol"]["actions"]] == [
        "model",
        "simulation_protocol",
    ]
    restored = bionetgen.from_bngir(document)
    assert bionetgen.semantic_equal(model, restored, version="0.2")


BUILTIN_MODEL = r"""
version("2.2")
begin model
begin parameters
    phi 0.5
    Ea 1
    kcat 1.5
    Km 100
    n 2
end parameters
begin molecule types
    A(s~U~P)
    E()
end molecule types
begin seed species
    A(s~U) 100
    E() 10
end seed species
begin reaction rules
    r_arr: A(s~U) <-> A(s~P) Arrhenius(phi, Ea)
    r_sat: A(s~U) + E() -> A(s~P) + E() Sat(kcat, Km)
    r_hill: A(s~U) + E() -> A(s~P) + E() Hill(kcat, Km, n)
    r_mm: A(s~U) + E() -> A(s~P) + E() MM(kcat, Km)
end reaction rules
end model
"""


def test_bngir_v02_round_trip_preserves_builtin_rate_laws():
    model = bionetgen.BioNetGenModel(bionetgen.model._cpp.parse_string(BUILTIN_MODEL))
    restored = bionetgen.from_bngir(model.to_bngir(version="0.2"))

    assert bionetgen.semantic_equal(model, restored, version="0.2")


COUNT_MODEL = r"""
version("2.2")
begin model
begin parameters
    k 0.1
end parameters
begin molecule types
    R(l,l)
    A()
end molecule types
begin seed species
    R(l,l) 100
    A() 5
end seed species
begin observables
    Molecules Rfree R(l,l)
    Species R2 R==2
    Species R5 R>4
    Species Amin A>=1
    Species Mix R(l,l).A()>1
end observables
begin reaction rules
    R(l!1,l) -> R(l!1,l) k
end reaction rules
end model
"""


def test_bngir_v02_round_trip_preserves_observable_count_relations():
    model = bionetgen.BioNetGenModel(bionetgen.model._cpp.parse_string(COUNT_MODEL))
    restored = bionetgen.from_bngir(model.to_bngir(version="0.2"))

    assert bionetgen.semantic_equal(model, restored, version="0.2")


UNIT_MODEL = r"""
version("2.2")
begin model
begin units
    timeUnits = second
    substanceUnits = item
    volumeUnits = litre
    unit per_s = second^-1
end units
begin parameters
    KD = 100 [nM]
    koff = 0.02 [per_s]
end parameters
begin compartments
    cyto 3 1 [fL]
end compartments
begin molecule types
    A(x)
end molecule types
begin seed species
    A(x)@cyto 10 [molecule]
end seed species
begin reaction rules
    A(x~u) -> A(x~p) koff
end reaction rules
end model
"""


def test_bngir_v02_round_trip_preserves_unit_metadata():
    model = bionetgen.BioNetGenModel(bionetgen.model._cpp.parse_string(UNIT_MODEL))
    restored = bionetgen.from_bngir(model.to_bngir(version="0.2"))

    assert bionetgen.semantic_equal(model, restored, version="0.2")
    assert dict(restored._model.unit_defaults) == {
        "timeUnits": "second",
        "substanceUnits": "item",
        "volumeUnits": "litre",
    }
    assert [p.unit for p in restored._model.parameters] == ["nM", "per_s"]
    assert restored._model.compartments[0].unit == "fL"
    assert restored._model.seed_species[0].unit == "molecule"


def test_bngir_v01_and_v02_preserve_unit_metadata():
    model = bionetgen.BioNetGenModel(bionetgen.model._cpp.parse_string(UNIT_MODEL))

    for version in ("0.1", "0.2"):
        restored = bionetgen.from_bngir(model.to_bngir(version=version))
        assert bionetgen.semantic_equal(model, restored, version=version)
        assert dict(restored._model.unit_defaults) == {
            "timeUnits": "second",
            "substanceUnits": "item",
            "volumeUnits": "litre",
        }
        assert [p.unit for p in restored._model.parameters] == ["nM", "per_s"]
        assert restored._model.compartments[0].unit == "fL"
        assert restored._model.seed_species[0].unit == "molecule"


COUNTER_MODEL = r"""
version("2.2")
begin model
begin parameters
    k 0.1
end parameters
begin molecule types
    A()
end molecule types
begin seed species
    A() 10
end seed species
begin observables
    Molecules Ma A()
    Counter Ca A()
end observables
begin reaction rules
    A() -> A() k
end reaction rules
end model
"""


def test_bngir_v01_and_v02_preserve_counter_observables():
    model = bionetgen.BioNetGenModel(bionetgen.model._cpp.parse_string(COUNTER_MODEL))

    for version in ("0.1", "0.2"):
        restored = bionetgen.from_bngir(model.to_bngir(version=version))
        assert bionetgen.semantic_equal(model, restored, version=version)
        assert [(o.name, o.type) for o in restored._model.observables] == [
            ("Ma", "Molecules"),
            ("Ca", "Counter"),
        ]


def test_bngir_v02_rejects_unknown_observable_kind():
    model = bionetgen.BioNetGenModel(bionetgen.model._cpp.parse_string(MODEL))
    document = json.loads(model.to_bngir(version="0.2"))
    document["model"]["observables"][0]["kind"] = "unknown"

    with pytest.raises(ValueError, match="unsupported observable kind"):
        bionetgen.from_bngir(document)


def test_bngir_v02_rejects_reverse_direction_on_irreversible_rule():
    model = bionetgen.BioNetGenModel(bionetgen.model._cpp.parse_string(MODEL))
    document = json.loads(model.to_bngir(version="0.2"))
    rule = document["model"]["rules"][0]
    assert rule["bidirectional"] is False
    rule["reverse"] = rule["forward"]

    with pytest.raises(ValueError, match="reverse direction on a non-bidirectional"):
        bionetgen.from_bngir(document)


def test_bngir_v02_rejects_unrepresentable_rule_modifiers():
    model = bionetgen.BioNetGenModel(bionetgen.model._cpp.parse_string(MODEL))
    document = json.loads(model.to_bngir(version="0.2"))
    document["model"]["rules"][0]["modifiers"] = [{"kind": "future_modifier"}]

    with pytest.raises(ValueError, match="unsupported modifier kind"):
        bionetgen.from_bngir(document)

    document["model"]["rules"][0]["modifiers"] = [{"kind": "include_reactants"}]

    with pytest.raises(ValueError, match="no matching filter"):
        bionetgen.from_bngir(document)


MODIFIER_MODEL = r"""
version("2.2")
begin model
begin parameters
    k 0.1
    k2 0.2
end parameters
begin molecule types
    A(x~u~p)
    B(y)
end molecule types
begin seed species
    A(x~u) 100
    B(y) 50
end seed species
begin reaction rules
    r1: A(x~u) -> A(x~p) k include_reactants(1, A(x~u))
    r2: A(x) + B(y) -> A(x!1).B(y!1) k2 MatchOnce
    r3: A(x!1).B(y!1) -> A(x) + B(y) k2 DeleteMolecules
end reaction rules
end model
"""


def test_bngir_v02_round_trip_preserves_rule_modifiers():
    model = bionetgen.BioNetGenModel(bionetgen.model._cpp.parse_string(MODIFIER_MODEL))
    document = json.loads(model.to_bngir(version="0.2"))
    # The include modifier serializes through direction.filters; the pairing
    # the reader requires is exactly what the writer emitted.
    kinds = [
        modifier["kind"]
        for rule in document["model"]["rules"]
        for modifier in rule["modifiers"]
    ]
    assert "include_reactants" in kinds

    restored = bionetgen.from_bngir(document)
    assert bionetgen.semantic_equal(model, restored, version="0.2")


INDEX_REFERENCE_MODEL = r"""
version("2.2")
begin model
begin parameters
    k0 0.1
    k1 0.2
end parameters
begin molecule types
    A()
    B()
end molecule types
begin seed species
    A() 100
end seed species
begin reaction rules
    A() -> B() k0
end reaction rules
end model
"""


def _index_reference_model_and_document(version="0.2"):
    model = bionetgen.BioNetGenModel(
        bionetgen.model._cpp.parse_string(INDEX_REFERENCE_MODEL)
    )
    document = json.loads(model.to_bngir(version=version))
    return model, document


def _index_reference_rhs(model):
    network = model.generate_network()
    state = [100.0 if name == "A()" else 0.0 for name in network.species_names]
    derivative = bionetgen.model._cpp._validation_ode_rhs(
        model._model, network, 0.0, state
    )
    return dict(zip(network.species_names, derivative))


@pytest.mark.parametrize("bad_index", [True, False])
def test_bngir_v02_rejects_boolean_symbol_index_before_source_parse(
    bad_index, monkeypatch
):
    _, document = _index_reference_model_and_document()
    document["model"]["rules"][0]["forward"]["rate"]["expression"]["symbol"][
        "index"
    ] = bad_index

    schema_path = (
        Path(__file__).parents[2] / "provenance" / "schemas" / "bngir-0.2.schema.json"
    )
    with pytest.raises(jsonschema.ValidationError):
        jsonschema.validate(document, json.loads(schema_path.read_text()))

    import bionetgen.bngir as bngir_module

    def forbidden(*_args, **_kwargs):
        pytest.fail("invalid BNGIR reached source rendering or parsing")

    monkeypatch.setattr(bngir_module, "_as_bngl_v02", forbidden)
    monkeypatch.setattr(bionetgen.model._cpp, "parse_string", forbidden)
    with pytest.raises(ValueError, match="symbol is malformed"):
        bionetgen.from_bngir(document)


def test_bngir_v02_integer_symbol_index_zero_preserves_payload_and_rhs():
    model, document = _index_reference_model_and_document()
    expression = document["model"]["rules"][0]["forward"]["rate"]["expression"]
    assert type(expression["symbol"]["index"]) is int
    assert expression["symbol"]["index"] == 0

    restored = bionetgen.from_bngir(document)
    assert json.loads(restored.to_bngir(version="0.2")) == document
    assert _index_reference_rhs(model) == pytest.approx({"A()": -10.0, "B()": 10.0})
    assert _index_reference_rhs(restored) == pytest.approx({"A()": -10.0, "B()": 10.0})


@pytest.mark.parametrize("version", ["0.1", "0.2"])
def test_bngir_rejects_unknown_envelope_properties_before_source_parse(
    version, monkeypatch
):
    _, document = _index_reference_model_and_document(version)
    document["unexpected_extension"] = {"changed": True}
    schema_path = (
        Path(__file__).parents[2]
        / "provenance"
        / "schemas"
        / f"bngir-{version}.schema.json"
    )
    with pytest.raises(jsonschema.ValidationError):
        jsonschema.validate(document, json.loads(schema_path.read_text()))

    import bionetgen.bngir as bngir_module

    def forbidden(*_args, **_kwargs):
        pytest.fail(
            "unknown BNGIR envelope property reached source rendering or parsing"
        )

    monkeypatch.setattr(bngir_module, "_as_bngl_v01", forbidden)
    monkeypatch.setattr(bngir_module, "_as_bngl_v02", forbidden)
    monkeypatch.setattr(bionetgen.model._cpp, "parse_string", forbidden)
    with pytest.raises(ValueError, match="unexpected_extension"):
        bionetgen.from_bngir(document)


@pytest.mark.parametrize("version", ["0.1", "0.2"])
def test_bngir_rejects_unknown_model_properties_before_source_parse(
    version, monkeypatch
):
    _, document = _index_reference_model_and_document(version)
    document["model"]["future_semantics"] = {"reaction_order": "reverse"}
    schema_path = (
        Path(__file__).parents[2]
        / "provenance"
        / "schemas"
        / f"bngir-{version}.schema.json"
    )
    with pytest.raises(jsonschema.ValidationError):
        jsonschema.validate(document, json.loads(schema_path.read_text()))

    import bionetgen.bngir as bngir_module

    def forbidden(*_args, **_kwargs):
        pytest.fail("unknown BNGIR model property reached source rendering or parsing")

    monkeypatch.setattr(bngir_module, "_as_bngl_v01", forbidden)
    monkeypatch.setattr(bngir_module, "_as_bngl_v02", forbidden)
    monkeypatch.setattr(bionetgen.model._cpp, "parse_string", forbidden)
    with pytest.raises(ValueError, match="future_semantics"):
        bionetgen.from_bngir(document)


@pytest.mark.parametrize("version", ["0.1", "0.2"])
@pytest.mark.parametrize("location", ["features", "protocol", "action"])
def test_bngir_rejects_unknown_closed_nested_properties_before_source_parse(
    version, location, monkeypatch
):
    _, document = _index_reference_model_and_document(version)
    if location == "action":
        document["protocol"]["actions"] = [
            {
                "scope": "model",
                "name": "generate_network",
                "arguments": {"overwrite": "1"},
                "future_semantics": "must not be dropped",
            }
        ]
    else:
        document[location]["future_semantics"] = "must not be dropped"

    schema_path = (
        Path(__file__).parents[2]
        / "provenance"
        / "schemas"
        / f"bngir-{version}.schema.json"
    )
    with pytest.raises(jsonschema.ValidationError):
        jsonschema.validate(document, json.loads(schema_path.read_text()))

    import bionetgen.bngir as bngir_module

    def forbidden(*_args, **_kwargs):
        pytest.fail(
            f"unknown BNGIR {location} property reached source rendering or parsing"
        )

    monkeypatch.setattr(bngir_module, "_as_bngl_v01", forbidden)
    monkeypatch.setattr(bngir_module, "_as_bngl_v02", forbidden)
    monkeypatch.setattr(bionetgen.model._cpp, "parse_string", forbidden)
    with pytest.raises(ValueError, match="future_semantics"):
        bionetgen.from_bngir(document)


@pytest.mark.parametrize("version", ["0.1", "0.2"])
def test_bngir_preserves_arbitrary_string_action_arguments(version):
    _, document = _index_reference_model_and_document(version)
    document["protocol"]["actions"] = [
        {
            "scope": "model",
            "name": "generate_network",
            "arguments": {"overwrite": "1", "vendor_option": "opaque"},
        }
    ]
    schema_path = (
        Path(__file__).parents[2]
        / "provenance"
        / "schemas"
        / f"bngir-{version}.schema.json"
    )
    jsonschema.validate(document, json.loads(schema_path.read_text()))

    restored = bionetgen.from_bngir(document)
    round_trip = json.loads(restored.to_bngir(version=version))
    assert round_trip["protocol"]["actions"][0]["arguments"] == {
        "overwrite": "1",
        "vendor_option": "opaque",
    }


@pytest.mark.parametrize("version", ["0.1", "0.2"])
def test_bngir_optional_provenance_envelope_remains_valid(version):
    model, document = _index_reference_model_and_document(version)
    document["provenance"] = {"source": "fixture"}
    schema_path = (
        Path(__file__).parents[2]
        / "provenance"
        / "schemas"
        / f"bngir-{version}.schema.json"
    )
    jsonschema.validate(document, json.loads(schema_path.read_text()))

    restored = bionetgen.from_bngir(document)
    assert "provenance" not in json.loads(bionetgen.to_bngir(model, version=version))
    assert bionetgen.semantic_equal(model, restored, version=version)


def test_semantic_equal_split_rules():
    src_base = r"""
begin model
begin parameters
    k 1.2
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
    src_split = r"""
begin model
begin parameters
    k1 0.4
    k2 0.8
end parameters
begin molecule types
    A()
    B()
end molecule types
begin seed species
    A() 10
end seed species
begin reaction rules
    r1: A() -> B() k1
    r2: A() -> B() k2
end reaction rules
end model
"""
    src_diff = r"""
begin model
begin parameters
    k1 0.4
    k2 0.9
end parameters
begin molecule types
    A()
    B()
end molecule types
begin seed species
    A() 10
end seed species
begin reaction rules
    r1: A() -> B() k1
    r2: A() -> B() k2
end reaction rules
end model
"""
    m_base = bionetgen.BioNetGenModel(bionetgen.model._cpp.parse_string(src_base))
    m_split = bionetgen.BioNetGenModel(bionetgen.model._cpp.parse_string(src_split))
    m_diff = bionetgen.BioNetGenModel(bionetgen.model._cpp.parse_string(src_diff))

    assert bionetgen.semantic_equal(m_base, m_split)
    assert not bionetgen.semantic_equal(m_base, m_diff)


def test_semantic_equal_does_not_accept_nearby_but_distinct_rational_hazards():
    def model(rate: str):
        source = f"""
begin model
begin parameters
    k {rate}
end parameters
begin molecule types
    A()
    B()
end molecule types
begin seed species
    A() 1
end seed species
begin reaction rules
    A() -> B() k
end reaction rules
end model
"""
        return bionetgen.BioNetGenModel(bionetgen.model._cpp.parse_string(source))

    # Independent analytic oracle: from the initial state, A -> B is enabled
    # with hazards 1 and 1.0000000001. Distinct exponential holding laws are
    # not equal even though the old relative tolerance accepted the pair.
    assert not bionetgen.semantic_equal(model("1"), model("1.0000000001"))


def test_semantic_equal_does_not_certify_a_truncated_generated_network():
    def model(rate: int):
        source = f"""
begin model
begin parameters
    k {rate}
end parameters
begin molecule types
    A()
    B()
end molecule types
begin seed species
    A() 1
end seed species
begin reaction rules
    A() -> B() k
end reaction rules
begin actions
    generate_network({{max_iter=>0}})
end actions
end model
"""
        return bionetgen.BioNetGenModel(bionetgen.model._cpp.parse_string(source))

    # The finite-network path is only a valid certificate when network
    # generation reached its fixed point. A user-specified cutoff can hide
    # every reaction while leaving the same seed in both generated networks.
    with pytest.raises(bionetgen.EqualityUndecided, match="truncated"):
        bionetgen.semantic_equal(model(1), model(2))


@pytest.mark.parametrize("network_limit", ["max_agg=>1", "max_stoich=>{A=>1}"])
def test_semantic_equal_does_not_certify_networks_pruned_by_generation_limits(
    network_limit,
):
    def model(rate: int):
        source = f"""
begin model
begin parameters
    k {rate}
end parameters
begin molecule types
    A(b)
end molecule types
begin seed species
    A(b) 2
end seed species
begin reaction rules
    A(b) + A(b) -> A(b!1).A(b!1) k
end reaction rules
begin actions
    generate_network({{{network_limit}}})
end actions
end model
"""
        return bionetgen.BioNetGenModel(bionetgen.model._cpp.parse_string(source))

    left, right = model(1), model(2)
    for candidate in (left, right):
        network = candidate.generate_network()
        assert network.generation_converged
        assert network.generation_pruned_species

    # Both networks reach a fixed point after the dimer product is filtered
    # out, so convergence alone cannot establish a complete process contract.
    with pytest.raises(bionetgen.EqualityUndecided, match="generation limit"):
        bionetgen.semantic_equal(left, right)


def test_semantic_equal_does_not_certify_nonunique_species_labels():
    def model(seed_lines: str):
        source = f"""
begin model
begin molecule types
    A()
end molecule types
begin seed species
{seed_lines}
end seed species
begin actions
    generate_network({{check_iso=>0}})
end actions
end model
"""
        return bionetgen.BioNetGenModel(bionetgen.model._cpp.parse_string(source))

    split_seed = model("    A() 1\n    A() 2")
    single_seed = model("    A() 2")
    network = split_seed.generate_network()
    assert network.generation_converged
    assert network.species_names == ["A()", "A()"]

    # The extractor keys state by species label, so duplicate labels collapse
    # distinct network coordinates. BNG2 rejects duplicate isomorphic seed
    # species at parse time; BNG3 must not issue an equality proof for them.
    with pytest.raises(bionetgen.EqualityUndecided, match="non-unique species"):
        bionetgen.semantic_equal(split_seed, single_seed)


def test_semantic_equal_does_not_ignore_observable_patterns():
    def model(pattern: str):
        source = f"""
begin model
begin parameters
    k 1
end parameters
begin molecule types
    A()
    B()
end molecule types
begin seed species
    A() 1
end seed species
begin observables
    Molecules count {pattern}
end observables
begin reaction rules
    A() -> B() k
end reaction rules
end model
"""
        return bionetgen.BioNetGenModel(bionetgen.model._cpp.parse_string(source))

    assert bionetgen.semantic_equal(model("A()"), model("B()")) is False


def test_semantic_equal_does_not_ignore_function_bodies():
    def model(expression: str):
        source = f"""
begin model
begin molecule types
    A()
end molecule types
begin functions
    reported(x) = {expression}
end functions
end model
"""
        return bionetgen.BioNetGenModel(bionetgen.model._cpp.parse_string(source))

    with pytest.raises(bionetgen.EqualityUndecided):
        bionetgen.semantic_equal(model("x"), model("2*x"))


def test_semantic_equal_does_not_ignore_delayed_completion_time():
    def model(delay: int):
        source = f"""
begin model
begin parameters
    k 1
    tau {delay}
end parameters
begin molecule types
    A()
    B()
end molecule types
begin seed species
    A() 1
end seed species
begin reaction rules
    A() -> B() k delay=tau
end reaction rules
end model
"""
        return bionetgen.BioNetGenModel(bionetgen.model._cpp.parse_string(source))

    # Distinct completion delays on an enabled delayed transition are now
    # decided with a verified completion-clock counterexample (False).
    assert bionetgen.semantic_equal(model(2), model(3)) is False


def test_semantic_equal_does_not_invent_arbitrary_species_renamings():
    dimer_model = r"""
begin model
begin parameters
    k 1
end parameters
begin molecule types
    A(b)
    B()
end molecule types
begin seed species
    A(b!1).A(b!1) 1
end seed species
begin reaction rules
    A(b!1).A(b!1) -> B() k
end reaction rules
end model
"""
    monomer_model = r"""
begin model
begin parameters
    k 1
end parameters
begin molecule types
    X()
    Y()
end molecule types
begin seed species
    X() 1
end seed species
begin reaction rules
    X() -> Y() k
end reaction rules
end model
"""
    left = bionetgen.BioNetGenModel(bionetgen.model._cpp.parse_string(dimer_model))
    right = bionetgen.BioNetGenModel(bionetgen.model._cpp.parse_string(monomer_model))

    # Equal finite transition tables do not supply a molecule/site/state
    # renaming: a two-molecule complex cannot map to a one-molecule species.
    with pytest.raises(bionetgen.EqualityUndecided):
        bionetgen.semantic_equal(left, right)


def test_semantic_equal_requires_identity_type_signatures_for_identity_names():
    left_source = r"""
begin model
begin parameters
    k 1
end parameters
begin molecule types
    A(b)
    B()
end molecule types
begin seed species
    A() 1
end seed species
begin reaction rules
    A() -> B() k
end reaction rules
end model
"""
    right_source = r"""
begin model
begin parameters
    k 1
end parameters
begin molecule types
    A()
    B(b)
end molecule types
begin seed species
    A() 1
end seed species
begin reaction rules
    A() -> B(b) k
end reaction rules
end model
"""
    left = bionetgen.BioNetGenModel(bionetgen.model._cpp.parse_string(left_source))
    right = bionetgen.BioNetGenModel(bionetgen.model._cpp.parse_string(right_source))

    with pytest.raises(bionetgen.EqualityUndecided):
        bionetgen.semantic_equal(left, right)


def test_semantic_equal_ignores_unobserved_self_loop_rate():
    def model(rate: int):
        source = f"""
begin model
begin parameters
    k {rate}
end parameters
begin molecule types
    A()
end molecule types
begin seed species
    A() 1
end seed species
begin reaction rules
    A() -> A() k
end reaction rules
end model
"""
        return bionetgen.BioNetGenModel(bionetgen.model._cpp.parse_string(source))

    # Neither state nor the declared observables expose self-loop firings.
    assert bionetgen.semantic_equal(model(1), model(2))


def test_semantic_equal_rule_order():
    src1 = r"""
begin model
begin parameters
    k1 1.0
    k2 2.0
end parameters
begin molecule types
    A()
    B()
    C()
end molecule types
begin seed species
    A() 10
end seed species
begin reaction rules
    r1: A() -> B() k1
    r2: B() -> C() k2
end reaction rules
end model
"""
    src2 = r"""
begin model
begin parameters
    k1 1.0
    k2 2.0
end parameters
begin molecule types
    A()
    B()
    C()
end molecule types
begin seed species
    A() 10
end seed species
begin reaction rules
    r2: B() -> C() k2
    r1: A() -> B() k1
end reaction rules
end model
"""
    m1 = bionetgen.BioNetGenModel(bionetgen.model._cpp.parse_string(src1))
    m2 = bionetgen.BioNetGenModel(bionetgen.model._cpp.parse_string(src2))
    assert bionetgen.semantic_equal(m1, m2)


def test_semantic_equal_renaming():
    src1 = r"""
begin model
begin parameters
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
    A() -> B() k
end reaction rules
end model
"""
    src_renamed = r"""
begin model
begin parameters
    k 1.0
end parameters
begin molecule types
    X()
    Y()
end molecule types
begin seed species
    X() 10
end seed species
begin reaction rules
    X() -> Y() k
end reaction rules
end model
"""
    src_diff_amount = r"""
begin model
begin parameters
    k 1.0
end parameters
begin molecule types
    X()
    Y()
end molecule types
begin seed species
    X() 20
end seed species
begin reaction rules
    X() -> Y() k
end reaction rules
end model
"""
    m1 = bionetgen.BioNetGenModel(bionetgen.model._cpp.parse_string(src1))
    m_renamed = bionetgen.BioNetGenModel(bionetgen.model._cpp.parse_string(src_renamed))
    m_diff = bionetgen.BioNetGenModel(
        bionetgen.model._cpp.parse_string(src_diff_amount)
    )

    assert bionetgen.semantic_equal(m1, m_renamed)
    assert not bionetgen.semantic_equal(m1, m_diff)


def test_semantic_equal_unknown_raises_equality_undecided():
    src_unknown = r"""
begin model
begin parameters
    k 1.0
end parameters
begin molecule types
    A()
    B()
end molecule types
begin seed species
    A() 10
end seed species
begin functions
    f() = unknown_symbolic_term()
end functions
begin reaction rules
    A() -> B() k
end reaction rules
end model
"""
    src_other = r"""
begin model
begin parameters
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
    A() -> B() k
end reaction rules
end model
"""
    m_unknown = bionetgen.BioNetGenModel(bionetgen.model._cpp.parse_string(src_unknown))
    m_other = bionetgen.BioNetGenModel(bionetgen.model._cpp.parse_string(src_other))

    with pytest.raises(bionetgen.EqualityUndecided):
        bionetgen.semantic_equal(m_unknown, m_other)

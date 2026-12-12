"""Strict BNGL <-> CRN provenance tracking and tamper-detection tests."""

from __future__ import annotations

from dataclasses import replace
import json

import pytest

from _extdep import require_extension

require_extension()
import bionetgen
from bionetgen import (
    CRNComplexProvenance,
    CRNObservableLink,
    CRNProvenance,
    CRNProvenanceError,
    CRNReactionProvenance,
    CRNRuleOrigin,
    CRNSpeciesProvenance,
)


def _load_model(tmp_path, name: str, source: str):
    path = tmp_path / name
    path.write_text(source, encoding="utf-8")
    return bionetgen.load(path)


def test_molecule_types_homodimer_and_heterodimer_provenance(tmp_path):
    """MoleculeType <-> CRNSpecies links preserve exact molecule multiplicities."""
    model = _load_model(
        tmp_path,
        "dimers.bngl",
        """
begin model
begin parameters
    k_aa 1.0
    k_ab 2.0
    A0 100
    B0 50
end parameters
begin molecule types
    A(b)
    B(a)
end molecule types
begin seed species
    A(b) A0
    B(a) B0
end seed species
begin observables
    Molecules A_mol A()
    Species A_sp A()
    Molecules A_dimer A(b!1).A(b!1)
end observables
begin reaction rules
    homodimerize: A(b) + A(b) -> A(b!1).A(b!1) k_aa
    heterodimerize: A(b) + B(a) -> A(b!1).B(a!1) k_ab
end reaction rules
end model
""",
    )

    prov = model.crn_provenance
    assert isinstance(prov, CRNProvenance)
    prov.validate()

    by_name = {sp.name: sp for sp in model.species}
    sp_a = by_name["A(b)"]
    sp_b = by_name["B(a)"]
    sp_aa = next(sp for sp in model.species if sp.name.count("A(") == 2)
    sp_ab = next(sp for sp in model.species if "A(" in sp.name and "B(" in sp.name)

    # Forward species -> MoleculeType stoichiometry links
    assert sp_a.provenance is not None
    assert dict(sp_a.provenance.molecule_types) == {"A": 1}
    assert sp_a.provenance.seed_species_index == 0
    assert sp_a.provenance.initial_amount == pytest.approx(100.0)
    assert sp_a.provenance.initial_amount_parameters == ("A0",)

    assert sp_b.provenance is not None
    assert dict(sp_b.provenance.molecule_types) == {"B": 1}
    assert sp_b.provenance.seed_species_index == 1
    assert sp_b.provenance.initial_amount_parameters == ("B0",)

    # Homodimer has multiplicity 2 for A, and is not a seed species
    assert sp_aa.provenance is not None
    assert dict(sp_aa.provenance.molecule_types) == {"A": 2}
    assert sp_aa.provenance.seed_species_index is None

    # Heterodimer has multiplicity 1 for A and 1 for B
    assert sp_ab.provenance is not None
    assert dict(sp_ab.provenance.molecule_types) == {"A": 1, "B": 1}
    assert sp_ab.provenance.seed_species_index is None

    # Reverse MoleculeType -> CRNSpecies links
    assert set(prov.molecule_type_to_species["A"]) == {
        sp_a.index,
        sp_aa.index,
        sp_ab.index,
    }
    assert set(prov.molecule_type_to_species["B"]) == {
        sp_b.index,
        sp_ab.index,
    }

    # Reverse SeedSpecies -> CRNSpecies and Parameter -> SeedSpecies links
    assert prov.seed_species_to_species == {0: sp_a.index, 1: sp_b.index}
    param_idx = {p.name: i for i, p in enumerate(model.parameters)}
    assert prov.parameter_to_seed_species[param_idx["A0"]] == (0,)
    assert prov.parameter_to_seed_species[param_idx["B0"]] == (1,)

    # Observable <-> CRNSpecies weights: Molecules counts 2 for A_dimer, Species counts 1
    aa_obs = {link.name: link.weight for link in sp_aa.provenance.observables}
    assert aa_obs["A_mol"] == 2
    assert aa_obs["A_sp"] == 1
    assert aa_obs["A_dimer"] >= 1

    obs_idx = {o.name: i for i, o in enumerate(model.observables)}
    a_mol_weights = dict(prov.observable_to_species[obs_idx["A_mol"]])
    assert a_mol_weights[sp_a.index] == 1
    assert a_mol_weights[sp_aa.index] == 2
    assert a_mol_weights[sp_ab.index] == 1
    assert sp_b.index not in a_mol_weights

    a_sp_weights = dict(prov.observable_to_species[obs_idx["A_sp"]])
    assert a_sp_weights[sp_aa.index] == 1


def test_compartment_and_transport_provenance(tmp_path):
    """Compartment <-> CRNSpecies & CRNReaction links work for 3D/2D transport."""
    model = _load_model(
        tmp_path,
        "compartments.bngl",
        """
begin model
begin parameters
    k_in 1.5
    k_bind 0.5
end parameters
begin compartments
    EC 3 100
    PM 2 10 EC
    CP 3 20 PM
end compartments
begin molecule types
    L(r)
    R(l)
end molecule types
begin seed species
    @EC:L(r) 50
    @PM:R(l) 20
end seed species
begin reaction rules
    import_L: @EC:L(r) -> @CP:L(r) k_in
    bind_LR: @EC:L(r) + @PM:R(l) -> @PM:L(r!1).R(l!1) k_bind
end reaction rules
end model
""",
    )

    prov = model.crn_provenance
    prov.validate()

    comp_idx = {c.name: i for i, c in enumerate(model.compartments)}
    sp_by_comp = {}
    for sp in model.species:
        assert sp.provenance is not None
        assert sp.provenance.compartment in comp_idx
        assert sp.provenance.compartment_index == comp_idx[sp.provenance.compartment]
        sp_by_comp.setdefault(sp.provenance.compartment, set()).add(sp.index)

    for cname, expected_indices in sp_by_comp.items():
        assert set(prov.compartment_to_species[cname]) == expected_indices

    # Reactions record participating compartments
    rxns_by_rule = {r.provenance.origin_rules[0].rule_label: r for r in model.reactions}
    assert set(rxns_by_rule["import_L"].provenance.compartments) == {"EC", "CP"}
    assert set(rxns_by_rule["bind_LR"].provenance.compartments) == {"EC", "PM"}
    assert rxns_by_rule["import_L"].index in prov.compartment_to_reactions["EC"]
    assert rxns_by_rule["import_L"].index in prov.compartment_to_reactions["CP"]
    assert rxns_by_rule["bind_LR"].index in prov.compartment_to_reactions["PM"]


def test_bidirectional_and_merged_multi_rule_reaction_provenance(tmp_path):
    """Both directions of <-> rules and merged multi-rule reactions keep full provenance."""
    model = _load_model(
        tmp_path,
        "merged_rules.bngl",
        """
begin model
begin parameters
    k1 1.0
    k2 2.0
    k_rev 0.5
end parameters
begin molecule types
    A()
    B()
end molecule types
begin seed species
    A() 10
end seed species
begin reaction rules
    pathway1: A() <-> B() k1, k_rev
    pathway2: A() -> B() k2
end reaction rules
end model
""",
    )

    prov = model.crn_provenance
    prov.validate()

    # Check forward/reverse directions and that every contributing rule is recorded
    rule_idx_by_label = {
        r.label.rstrip(":"): i for i, r in enumerate(model.reaction_rules)
    }
    assert "pathway1" in rule_idx_by_label
    assert "pathway2" in rule_idx_by_label

    # Find all reactions converting A() -> B() and B() -> A()
    by_name = {s.name: s.index for s in model.species}
    a_idx, b_idx = by_name["A()"], by_name["B()"]

    fwd_rxns = [
        r for r in model.reactions if r.reactants == (a_idx,) and r.products == (b_idx,)
    ]
    rev_rxns = [
        r for r in model.reactions if r.reactants == (b_idx,) and r.products == (a_idx,)
    ]
    assert fwd_rxns
    assert len(rev_rxns) == 1

    # Reverse reaction comes from pathway1 in reverse direction
    rev_origins = rev_rxns[0].provenance.origin_rules
    assert len(rev_origins) == 1
    assert rev_origins[0].rule_index == rule_idx_by_label["pathway1"]
    assert rev_origins[0].direction == "reverse"
    assert rev_origins[0].is_bidirectional is True

    # Forward reactions collectively link both pathway1 (forward) and pathway2 (forward)
    fwd_origin_labels = {
        origin.rule_label for rxn in fwd_rxns for origin in rxn.provenance.origin_rules
    }
    assert fwd_origin_labels == {"pathway1", "pathway2"}

    # Reverse map rule_to_reactions links both rules to their generated reactions
    assert prov.rule_to_reactions[rule_idx_by_label["pathway1"]]
    assert prov.rule_to_reactions[rule_idx_by_label["pathway2"]]
    assert rev_rxns[0].index in prov.rule_to_reactions[rule_idx_by_label["pathway1"]]

    # If the two identical-rate rules merge into one reaction, both origins appear on that single reaction
    merged_model = _load_model(
        tmp_path,
        "identical_rate_merged.bngl",
        """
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
    r_alpha: A() -> B() k
    r_beta: A() -> B() k
end reaction rules
end model
""",
    )
    mprov = merged_model.crn_provenance
    mprov.validate()
    assert len(merged_model.reactions) == 1
    origins = merged_model.reactions[0].provenance.origin_rules
    assert len(origins) == 2
    assert {o.rule_label for o in origins} == {"r_alpha", "r_beta"}
    assert mprov.rule_to_reactions[0] == (0,)
    assert mprov.rule_to_reactions[1] == (0,)


def test_transitive_function_parameter_and_observable_rate_provenance(tmp_path):
    """Parameters, functions, observables, and units are linked transitively."""
    model = _load_model(
        tmp_path,
        "functional_prov.bngl",
        """
begin model
begin units
    timeunits second
    substanceUnits item
    unit per_min = minute^-1
end units
begin parameters
    k_base = 2.0 [per_min]
    km = 5.0
end parameters
begin molecule types
    A()
    B()
end molecule types
begin seed species
    A() 10 [item]
end seed species
begin observables
    Molecules A_tot A()
end observables
begin functions
    helper() = 2 * k_base
    eff_rate() = helper() / (km + A_tot)
end functions
begin reaction rules
    convert: A() -> B() eff_rate()
end reaction rules
end model
""",
    )

    prov = model.crn_provenance
    prov.validate()

    assert len(model.reactions) == 1
    rprov = model.reactions[0].provenance
    assert rprov is not None
    assert set(rprov.parameter_names) == {"k_base", "km"}
    assert set(rprov.function_names) == {"eff_rate", "helper"}
    assert set(rprov.observable_names) == {"A_tot"}

    param_idx = {p.name: i for i, p in enumerate(model.parameters)}
    func_idx = {f.name: i for i, f in enumerate(model.functions)}
    obs_idx = {o.name: i for i, o in enumerate(model.observables)}

    assert prov.parameter_to_reactions[param_idx["k_base"]] == (0,)
    assert prov.parameter_to_reactions[param_idx["km"]] == (0,)
    assert prov.function_to_reactions[func_idx["eff_rate"]] == (0,)
    assert prov.function_to_reactions[func_idx["helper"]] == (0,)
    assert prov.observable_to_reactions[obs_idx["A_tot"]] == (0,)


def test_provenance_validate_detects_tampering(tmp_path):
    """Corrupting any link, matrix, or digest raises CRNProvenanceError."""
    model = _load_model(
        tmp_path,
        "tamper.bngl",
        """
begin model
begin parameters
    kf 1.0
    kr 0.5
end parameters
begin molecule types
    A(b)
    B(a)
end molecule types
begin seed species
    A(b) 10
    B(a) 10
end seed species
begin observables
    Molecules A_obs A()
end observables
begin reaction rules
    bind: A(b) + B(a) <-> A(b!1).B(a!1) kf, kr
end reaction rules
end model
""",
    )

    prov = model.crn_provenance
    prov.validate()

    # 1. Tampered digest
    bad_digest = replace(prov, network_digest="0" * 64)
    with pytest.raises(CRNProvenanceError, match="digest"):
        bad_digest.validate()

    # 2. Tampered reverse molecule_type_to_species mapping
    bad_mol_map = replace(prov, molecule_type_to_species={"A": (0,)})
    with pytest.raises(CRNProvenanceError):
        bad_mol_map.validate()

    # 3. Tampered species -> complex reference
    sp0 = prov.species[0]
    bad_sp0 = replace(sp0, complex_indices=(99,))
    bad_species = replace(prov, species=(bad_sp0,) + prov.species[1:])
    with pytest.raises(CRNProvenanceError):
        bad_species.validate()

    # 4. Tampered complex -> species reference
    c0 = prov.complexes[0]
    bad_c0 = replace(c0, species_indices=(99,))
    bad_complexes = replace(prov, complexes=(bad_c0,) + prov.complexes[1:])
    with pytest.raises(CRNProvenanceError):
        bad_complexes.validate()

    # 5. Tampered rule_to_reactions reverse link
    bad_rule_map = replace(prov, rule_to_reactions={0: (0,)})
    with pytest.raises(CRNProvenanceError):
        bad_rule_map.validate()

    # 6. Tampered reaction origin_rules
    r0 = prov.reactions[0]
    bad_r0 = replace(r0, origin_rules=())
    bad_rxns = replace(prov, reactions=(bad_r0,) + prov.reactions[1:])
    with pytest.raises(CRNProvenanceError):
        bad_rxns.validate()

    # 7. Tampered species <-> complex reaction incidence (in-bounds but inconsistent)
    bad_sp0_inc = replace(sp0, reactant_reaction_indices=())
    bad_sp_inc = replace(prov, species=(bad_sp0_inc,) + prov.species[1:])
    with pytest.raises(CRNProvenanceError, match="reactant_reaction_indices"):
        bad_sp_inc.validate()


def test_to_crn_additive_v1_schema_and_deterministic_digest(tmp_path):
    """to_crn() keeps version '1.0', adds full provenance, and has deterministic digest."""
    source_a = """
begin model
begin parameters
    k 1.5
end parameters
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
    r1: A() -> B() k
end reaction rules
end model
"""
    source_b = source_a.replace("k 1.5", "k 3.0")

    m1 = _load_model(tmp_path, "m1.bngl", source_a)
    m2 = _load_model(tmp_path, "m2.bngl", source_a)
    m3 = _load_model(tmp_path, "m3.bngl", source_b)

    crn1 = m1.to_crn()
    crn2 = m2.to_crn()
    crn3 = m3.to_crn()

    # Backward-compatible version 1.0
    assert crn1["version"] == "1.0"
    assert crn1["provenance_version"] == "1.0"

    # Additive top-level BNGL object tables
    for key in (
        "molecule_types",
        "seed_species",
        "observables",
        "functions",
        "reaction_rules",
        "provenance",
    ):
        assert key in crn1

    # Structured provenance on CRN elements
    assert crn1["species"][0]["crn_id"] == "S0"
    assert crn1["species"][0]["provenance"]["seed_species_index"] == 0
    assert crn1["complexes"][0]["crn_id"] == "C0"
    assert crn1["reactions"][0]["crn_id"] == "R0"
    assert crn1["reactions"][0]["provenance"]["origin_rules"][0]["rule_label"] == "r1"

    # Deterministic digest independent of file path; changes when parameter changes
    assert crn1["provenance"]["network_digest"] == crn2["provenance"]["network_digest"]
    assert crn1["provenance"]["network_digest"] != crn3["provenance"]["network_digest"]

    # JSON round-trip via write_crn
    out = tmp_path / "roundtrip.crn.json"
    m1.write_crn(out)
    assert json.loads(out.read_text(encoding="utf-8")) == crn1

    # Cache invalidates when set_parameter mutates model
    old_digest = m1.crn_provenance.network_digest
    m1.set_parameter("k", 3.0)
    assert m1.crn_provenance.network_digest == m3.crn_provenance.network_digest
    assert m1.crn_provenance.network_digest != old_digest


def test_empty_seed_only_and_merged_seed_provenance(tmp_path):
    """Empty, seed-only, and merged isomorphic seed models validate cleanly."""
    empty = _load_model(tmp_path, "empty.bngl", "begin model\nend model\n")
    empty.crn_provenance.validate()
    assert empty.crn_provenance.species == ()
    assert empty.crn_provenance.complexes == ()
    assert empty.crn_provenance.reactions == ()
    assert empty.to_crn()["version"] == "1.0"

    seed_only = _load_model(
        tmp_path,
        "seed_only.bngl",
        """
begin model
begin parameters
    A1 10
    A2 5
end parameters
begin molecule types
    A()
end molecule types
begin seed species
    A() A1
    A() A2
end seed species
end model
""",
    )
    prov = seed_only.crn_provenance
    prov.validate()
    assert len(seed_only.species) == 1
    assert prov.seed_species_to_species == {0: 0, 1: 0}
    assert prov.species[0].seed_species_index == 0
    assert prov.species[0].initial_amount == pytest.approx(15.0)
    assert prov.species[0].initial_amount_parameters == ("A1", "A2")
    assert prov.parameter_to_seed_species == {0: (0,), 1: (1,)}


def test_resolve_rule_origin_preserves_literal_reverse_prefix():
    """Rules literally named '_reverse__...' must not be misclassified as reverse."""
    from types import SimpleNamespace
    from bionetgen.crnt import _resolve_rule_origin

    literal_rule = SimpleNamespace(
        rule_name="_reverse__custom",
        label="_reverse__custom:",
        is_bidirectional=False,
    )
    bidir_rule = SimpleNamespace(
        rule_name="R2",
        label="bind:",
        is_bidirectional=True,
    )
    rules_by_key = {
        "R1": (0, literal_rule),
        "_reverse__custom": (0, literal_rule),
        "R2": (1, bidir_rule),
        "bind": (1, bidir_rule),
    }

    lit_origin = _resolve_rule_origin("_reverse__custom", rules_by_key)
    assert lit_origin.rule_index == 0
    assert lit_origin.rule_name == "_reverse__custom"
    assert lit_origin.rule_label == "_reverse__custom"
    assert lit_origin.direction == "forward"
    assert lit_origin.is_bidirectional is False

    rev_origin = _resolve_rule_origin("_reverse__R2", rules_by_key)
    assert rev_origin.rule_index == 1
    assert rev_origin.rule_name == "R2"
    assert rev_origin.rule_label == "bind"
    assert rev_origin.direction == "reverse"
    assert rev_origin.is_bidirectional is True

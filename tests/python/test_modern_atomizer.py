"""Acceptance tests for the Python port of the Playground atomizer.

These expectations are intentionally derived from the public TypeScript
atomizer in RuleWorld/bngplayground, rather than from BNG3's legacy
translator.  Keep the fixture small so each inferred relationship is
discriminating and easy to compare with the source implementation.
"""

from __future__ import annotations

from collections import OrderedDict
import io
import zipfile

import pytest

SBML_FIXTURE = """<?xml version="1.0" encoding="UTF-8"?>
<sbml xmlns="http://www.sbml.org/sbml/level3/version1/core"
      xmlns:rdf="http://www.w3.org/1999/02/22-rdf-syntax-ns#"
      xmlns:bqbiol="http://biomodels.net/biology-qualifiers/"
      level="3" version="1">
  <model id="playground_fixture" name="Playground fixture">
    <listOfUnitDefinitions>
      <unitDefinition id="mM">
        <listOfUnits><unit kind="mole" scale="-3" exponent="1" multiplier="1"/></listOfUnits>
      </unitDefinition>
    </listOfUnitDefinitions>
    <listOfCompartments>
      <compartment id="cell" name="cell" spatialDimensions="3" size="2" constant="true"/>
    </listOfCompartments>
    <listOfSpecies>
      <species id="A" name="A" compartment="cell" initialAmount="2" hasOnlySubstanceUnits="false" boundaryCondition="false" constant="false">
        <annotation><rdf:RDF><rdf:Description rdf:about="#A">
          <bqbiol:is><rdf:Bag><rdf:li rdf:resource="urn:miriam:uniprot:P12345"/></rdf:Bag></bqbiol:is>
        </rdf:Description></rdf:RDF></annotation>
      </species>
      <species id="B" name="B" compartment="cell" hasOnlySubstanceUnits="false" boundaryCondition="false" constant="false"/>
      <species id="C" name="A_P" compartment="cell" initialAmount="0" hasOnlySubstanceUnits="false" boundaryCondition="false" constant="false"/>
      <species id="D" name="AB" compartment="cell" initialAmount="0" hasOnlySubstanceUnits="false" boundaryCondition="false" constant="false"/>
    </listOfSpecies>
    <listOfParameters>
      <parameter id="kf" value="0.1" constant="true"/>
      <parameter id="kp" value="0.2" constant="true"/>
    </listOfParameters>
    <listOfInitialAssignments>
      <initialAssignment symbol="B"><math xmlns="http://www.w3.org/1998/Math/MathML"><cn>4</cn></math></initialAssignment>
    </listOfInitialAssignments>
    <listOfReactions>
      <reaction id="bind" name="binding" reversible="false" fast="false">
        <listOfReactants>
          <speciesReference species="A" constant="false"/>
          <speciesReference species="B" constant="false"/>
        </listOfReactants>
        <listOfProducts><speciesReference species="D" constant="false"/></listOfProducts>
        <kineticLaw><math xmlns="http://www.w3.org/1998/Math/MathML">
          <apply><times/><ci>kf</ci><ci>A</ci><ci>B</ci></apply>
        </math></kineticLaw>
      </reaction>
      <reaction id="modify" name="phosphorylation" reversible="false" fast="false">
        <listOfReactants><speciesReference species="A" constant="false"/></listOfReactants>
        <listOfProducts><speciesReference species="C" constant="false"/></listOfProducts>
        <kineticLaw><math xmlns="http://www.w3.org/1998/Math/MathML">
          <apply><times/><ci>kp</ci><ci>A</ci></apply>
        </math></kineticLaw>
      </reaction>
    </listOfReactions>
  </model>
</sbml>
"""


def test_playground_structures_preserve_states_bonds_and_compartments():
    from bionetgen.atomizer.modern import Component, read_from_string

    species = read_from_string("@cell::A(site~P!1).B(bind!1)@mem")

    assert [m.name for m in species.molecules] == ["A", "B"]
    assert species.molecules[0].compartment == "cell"
    assert species.molecules[1].compartment == "mem"
    assert species.molecules[0].components[0].active_state == "P"
    assert species.molecules[0].components[0].bonds == ["1"]
    assert species.molecules[1].components[0].bonds == ["1"]
    assert str(species) == "A(site!1~P)@cell.B(bind!1)@mem"

    component = Component("site")
    component.add_state("P")
    assert component.states == ["P", "0"]
    assert component.str2() == "site~P~0"


def test_molecule_type_writer_normalizes_component_names_for_bngl():
    from bionetgen.atomizer.modern import Component, Molecule, write_molecule_types

    erk = Molecule("ERK")
    erk.add_component(Component("double-phosphorylation", states=["0", "PP"]))

    assert write_molecule_types([erk]) == ["M_ERK(double_phosphorylation~0~PP)"]


def test_molecule_type_writer_preserves_existing_bngl_molecule_prefix():
    from bionetgen.atomizer.modern import Molecule, write_molecule_types

    assert write_molecule_types([Molecule("M_ERK")]) == ["M_ERK()"]


def test_atomizer_preserves_explicit_pattern_names_for_site_free_seeds():
    from bionetgen.atomizer.modern import (
        SBMLModel,
        SBMLSpecies,
        build_species_composition_table,
        generate_bngl,
        get_molecule_types,
        get_seed_species,
    )

    model = SBMLModel(
        id="explicit_pattern_name",
        species=OrderedDict(
            [
                (
                    "S1",
                    SBMLSpecies(
                        id="S1",
                        name="M_ERK()",
                        initial_amount=1,
                        initial_amount_set=True,
                    ),
                )
            ]
        ),
    )
    sct = build_species_composition_table(model)
    bngl, _ = generate_bngl(
        model, sct, get_molecule_types(sct), get_seed_species(sct, model)
    )

    assert "  M_ERK()" in bngl
    assert "  M_ERK() 1" in bngl


def test_atomizer_preserves_numeric_active_state_in_explicit_pattern_name():
    from bionetgen.atomizer.modern import (
        SBMLModel,
        SBMLSpecies,
        build_species_composition_table,
        generate_bngl,
        get_molecule_types,
        get_seed_species,
    )

    model = SBMLModel(
        id="numeric_pattern_state",
        species=OrderedDict(
            [
                (
                    "S1",
                    SBMLSpecies(
                        id="S1",
                        name="M_ERK(phosphorylation~0)",
                        initial_amount=1,
                        initial_amount_set=True,
                    ),
                )
            ]
        ),
    )
    sct = build_species_composition_table(model)
    bngl, _ = generate_bngl(
        model, sct, get_molecule_types(sct), get_seed_species(sct, model)
    )

    assert "  M_ERK(phosphorylation~0)" in bngl
    assert "  M_ERK(phosphorylation~0) 1" in bngl


def test_combine_archive_extracts_manifest_selected_sbml():
    from bionetgen.atomizer.modern import (
        Atomizer,
        extract_sbml_from_archive,
        extract_sbml_from_combine_archive,
    )

    sbml = SBML_FIXTURE.replace("playground_fixture", "archive_fixture")
    manifest = """<?xml version="1.0" encoding="UTF-8"?>
<omexManifest xmlns="http://identifiers.org/combine.specifications/omex-manifest">
  <content location="." format="http://identifiers.org/combine.specifications/omex"/>
  <content location="./model.xml" format="http://identifiers.org/combine.specifications/sbml" master="true"/>
  <content location="./simulation.sedml" format="http://identifiers.org/combine.specifications/sed-ml"/>
</omexManifest>
"""
    buffer = io.BytesIO()
    with zipfile.ZipFile(buffer, "w") as archive:
        archive.writestr("manifest.xml", manifest)
        archive.writestr("model.xml", sbml)
        archive.writestr("simulation.sedml", "not SBML")

    extraction = extract_sbml_from_combine_archive(buffer.getvalue())
    assert extract_sbml_from_archive(buffer.getvalue()).member == "model.xml"
    assert extraction.member == "model.xml"
    assert extraction.candidates == ("model.xml",)
    assert extraction.manifest_member == "manifest.xml"
    assert extraction.manifest_entries[1]["location"] == "model.xml"
    assert extraction.manifest_entries[1]["master"] == "true"
    assert "archive_fixture" in extraction.sbml
    result = Atomizer(quiet_mode=True).atomize_archive(buffer.getvalue())
    assert result.success
    assert result.archive_metadata["manifestMember"] == "manifest.xml"
    assert result.archive_metadata["member"] == "model.xml"


def test_playground_species_extend_honors_update_flag_for_equal_molecule_counts():
    from bionetgen.atomizer.modern import Component, Molecule, Species

    target = Species()
    target_molecule = Molecule("A")
    target_component = Component("site", states=["0"])
    target_component.set_active_state("0")
    target_molecule.add_component(target_component)
    target.add_molecule(target_molecule)

    incoming = Species()
    incoming_molecule = Molecule("A")
    incoming_component = Component("site", states=["P"])
    incoming_component.set_active_state("P")
    incoming_molecule.add_component(incoming_component)
    incoming.add_molecule(incoming_molecule)

    # Playground structures.ts passes `update` through to addStates in the
    # equal-molecule-count branch, so update=False expands state domains while
    # preserving the target's active state.
    target.extend(incoming, update=False)

    assert target_component.states == ["0", "P"]
    assert target_component.active_state == "0"


def test_playground_species_extend_preserves_repeated_component_multiplicity():
    from bionetgen.atomizer.modern import Component, Molecule, Species

    target = Species()
    target_molecule = Molecule("A")
    target_molecule.add_component(Component("site"))
    target.add_molecule(target_molecule)

    incoming = Species()
    incoming_molecule = Molecule("A")
    incoming_molecule.add_component(Component("site", states=["P"]))
    incoming_molecule.add_component(Component("site", states=["U"]))
    incoming.add_molecule(incoming_molecule)

    # The Playground implementation compares component-name Counters and
    # appends the missing repeated site instead of collapsing it by name.
    target.extend(incoming)

    assert [component.name for component in target_molecule.components] == [
        "site",
        "site",
    ]


def test_playground_molecule_extend_updates_last_duplicate_component():
    from bionetgen.atomizer.modern import Component, Molecule

    target = Molecule("A")
    first = Component("site", states=["first"])
    first.set_active_state("first")
    second = Component("site", states=["second"])
    second.set_active_state("second")
    target.add_component(first)
    target.add_component(second)

    incoming = Molecule("A")
    incoming.add_component(Component("site", states=["P"]))

    # The Playground Molecule.extend implementation builds a Map by name;
    # repeated target components therefore resolve to the last occurrence.
    target.extend(incoming)

    assert [component.active_state for component in target.components] == [
        "first",
        "P",
    ]


def test_playground_species_extend_unequal_counts_only_updates_states():
    from bionetgen.atomizer.modern import Component, Molecule, Species

    target = Species()
    target_molecule = Molecule("A")
    target_component = Component("site", bonds=["1"], states=["0"])
    target_component.set_active_state("0")
    target_molecule.add_component(target_component)
    target.add_molecule(target_molecule)

    incoming = Species()
    incoming_molecule = Molecule("A")
    incoming_component = Component("site", bonds=["2"], states=["P"])
    incoming_component.set_active_state("P")
    incoming_molecule.add_component(incoming_component)
    incoming.add_molecule(incoming_molecule)
    incoming.add_molecule(Molecule("B"))

    # Playground structures.ts does not merge bonds in this branch. It passes
    # update through to addState and deep-copies a newly seen molecule.
    target.extend(incoming, update=False)

    assert target_component.bonds == ["1"]
    assert target_component.states == ["0", "P"]
    assert target_component.active_state == "0"
    assert [molecule.name for molecule in target.molecules] == ["A", "B"]


def test_playground_species_extend_uses_order_insensitive_molecule_match_score():
    from bionetgen.atomizer.modern import Component, Molecule, Species

    target = Species()
    broad = Molecule("A")
    broad_a = Component("a", bonds=["1"], states=["0"])
    broad_a.set_active_state("0")
    broad.add_component(broad_a)
    broad.add_component(Component("b", bonds=["2"]))
    broad.add_component(Component("c", bonds=["3"]))
    target.add_molecule(broad)

    narrow = Molecule("A")
    narrow_a = Component("a", bonds=["3"], states=["0"])
    narrow_a.set_active_state("0")
    narrow.add_component(narrow_a)
    target.add_molecule(narrow)

    incoming = Species()
    incoming_molecule = Molecule("A")
    incoming_a = Component("a", bonds=["3"], states=["P"])
    incoming_a.set_active_state("P")
    incoming_molecule.add_component(incoming_a)
    incoming_molecule.add_component(Component("b", bonds=["2"]))
    incoming_molecule.add_component(Component("c", bonds=["1"]))
    incoming.add_molecule(incoming_molecule)
    incoming.add_molecule(Molecule("B"))
    incoming.add_molecule(Molecule("C"))

    # The Playground score counts included bond values, independent of order:
    # [1, 2, 3] against [3, 2, 1] beats the narrower [3] candidate.
    target.extend(incoming)

    assert broad_a.active_state == "P"
    assert narrow_a.active_state == "0"


def test_playground_reaction_classification_is_stoichiometry_aware():
    from bionetgen.atomizer.modern import SBMLReaction, SBMLSpeciesReference
    from bionetgen.atomizer.modern import classify_reaction

    binding = SBMLReaction(
        id="r1",
        name="",
        reversible=False,
        fast=False,
        reactants=[SBMLSpeciesReference("A"), SBMLSpeciesReference("B")],
        products=[SBMLSpeciesReference("D")],
        modifiers=[],
        kinetic_law={"math": "kf*A*B", "mathML": "", "localParameters": []},
    )
    unbinding = SBMLReaction(
        id="r2",
        name="",
        reversible=False,
        fast=False,
        reactants=[SBMLSpeciesReference("D")],
        products=[SBMLSpeciesReference("A"), SBMLSpeciesReference("B")],
        modifiers=[],
        kinetic_law={"math": "kr*D", "mathML": "", "localParameters": []},
    )

    assert classify_reaction(binding).type == "binding"
    assert classify_reaction(binding).reactants == ["A", "B"]
    assert classify_reaction(unbinding).type == "unbinding"
    assert classify_reaction(unbinding).products == ["A", "B"]


def test_playground_parser_preserves_annotations_initial_assignments_and_rates():
    from bionetgen.atomizer.modern import SBMLParser

    model = SBMLParser().parse(SBML_FIXTURE)

    assert model.id == "playground_fixture"
    assert list(model.species) == ["A", "B", "C", "D"]
    assert model.species["A"].initial_amount == 2
    assert model.species["B"].initial_amount_set is False
    assert model.species["A"].annotations[0].resources == ["urn:miriam:uniprot:P12345"]
    assert model.initial_assignments[0].symbol == "B"
    assert model.initial_assignments[0].math == "4"
    assert model.reactions["bind"].kinetic_law["math"] == "kf * A * B"


def test_playground_parser_returns_source_shaped_event_assignment_records():
    from bionetgen.atomizer.modern import SBMLEventAssignment, SBMLParser

    sbml = """<?xml version="1.0"?>
    <sbml xmlns="http://www.sbml.org/sbml/level3/version1/core"
          level="3" version="1">
      <model id="event_assignment_records">
        <listOfEvents>
          <event id="e">
            <trigger formula="time &gt; 0"/>
            <listOfEventAssignments>
              <eventAssignment variable="x" formula="k"/>
            </listOfEventAssignments>
          </event>
        </listOfEvents>
      </model>
    </sbml>
    """

    model = SBMLParser().parse(sbml)
    assignment = model.events[0].assignments[0]

    assert isinstance(assignment, SBMLEventAssignment)
    assert assignment.variable == "x"
    assert assignment.math == "k"
    assert assignment["variable"] == "x"
    assert assignment["math"] == "k"
    assert assignment == ("x", "k")


def test_playground_parser_preserves_compartment_type_reference():
    from bionetgen.atomizer.modern import SBMLParser

    sbml = """<?xml version="1.0"?>
    <sbml xmlns="http://www.sbml.org/sbml/level3/version1/core" level="3" version="1">
      <model id="compartment_type_fixture">
        <listOfCompartments>
          <compartment id="cell" compartmentType="cytosol"/>
        </listOfCompartments>
      </model>
    </sbml>"""

    model = SBMLParser().parse(sbml)

    assert model.compartments["cell"].compartment_type == "cytosol"


def test_playground_parser_preserves_modifier_species_records():
    from bionetgen.atomizer.modern import SBMLParser

    sbml = """<?xml version="1.0"?>
    <sbml xmlns="http://www.sbml.org/sbml/level3/version1/core" level="3" version="1">
      <model id="modifier_fixture">
        <listOfSpecies>
          <species id="A" compartment="cell"/>
          <species id="E" compartment="cell"/>
        </listOfSpecies>
        <listOfReactions>
          <reaction id="r">
            <listOfModifiers>
              <modifierSpeciesReference species="E"/>
            </listOfModifiers>
            <listOfProducts><speciesReference species="A"/></listOfProducts>
          </reaction>
        </listOfReactions>
      </model>
    </sbml>"""

    model = SBMLParser().parse(sbml)

    assert model.reactions["r"].modifiers[0].species == "E"


def test_playground_parser_disambiguates_duplicate_global_parameters():
    """Mirror the reference parser's duplicate-id recovery contract."""

    from bionetgen.atomizer.modern import SBMLParser
    from bionetgen.atomizer.modern.helpers import logger

    sbml = """<?xml version="1.0"?>
    <sbml xmlns="http://www.sbml.org/sbml/level3/version1/core"
          level="3" version="1">
      <model id="duplicate_parameters">
        <listOfParameters>
          <parameter id="k" name="shared_rate" value="2"/>
          <parameter id="k" name="same_value_alias" value="2"/>
          <parameter id="k" name="different_rate" value="3"/>
        </listOfParameters>
      </model>
    </sbml>
    """

    logger.clear()
    logger.setLevel("WARNING")
    logger.setQuietMode(True)
    try:
        model = SBMLParser().parse(sbml)
        messages = logger.getMessagesByLevel("WARNING")
    finally:
        logger.clear()
        logger.setLevel("WARNING")
        logger.setQuietMode(False)

    assert list(model.parameters) == ["k", "k_2"]
    assert model.parameters["k"].value == pytest.approx(2)
    assert model.parameters["k_2"].value == pytest.approx(3)
    duplicate_warnings = [
        warning
        for warning in model.import_warnings
        if warning["category"] == "duplicateParameter"
    ]
    assert len(duplicate_warnings) == 1
    assert (
        'Duplicate parameter id "k" remapped to "k_2"'
        in duplicate_warnings[0]["message"]
    )
    duplicate_messages = [
        message
        for message in messages
        if 'Duplicate parameter id "k" remapped to "k_2"' in message.message
    ]
    assert len(duplicate_messages) == 1
    assert duplicate_messages[0].code == "SBM010"
    assert duplicate_messages[0].message.endswith(
        'Duplicate parameter id "k" remapped to "k_2"'
    )


def test_playground_parser_normalizes_duplicate_parameter_name_aliases_in_math():
    """Reference aliases must follow the canonical parameter through every math field."""

    from bionetgen.atomizer.modern import SBMLParser

    sbml = """<?xml version="1.0"?>
    <sbml xmlns="http://www.sbml.org/sbml/level3/version1/core"
          level="3" version="1">
      <model id="parameter_aliases">
        <listOfParameters>
          <parameter id="k" name="shared_rate" value="2"/>
          <parameter id="k" name="same_value_alias" value="2"/>
          <parameter id="k" name="different_rate" value="3"/>
          <parameter id="rate" name="global_rate" value="5"/>
        </listOfParameters>
        <listOfInitialAssignments>
          <initialAssignment symbol="x" formula="different_rate"/>
        </listOfInitialAssignments>
        <listOfRules>
          <assignmentRule variable="x" formula="shared_rate + different_rate"/>
        </listOfRules>
        <listOfFunctionDefinitions>
          <functionDefinition id="f">
            <math><ci>same_value_alias</ci></math>
          </functionDefinition>
        </listOfFunctionDefinitions>
        <listOfEvents>
          <event id="e">
            <trigger formula="shared_rate &gt; 0"/>
            <delay formula="different_rate"/>
            <listOfEventAssignments>
              <eventAssignment variable="x" formula="same_value_alias"/>
            </listOfEventAssignments>
          </event>
        </listOfEvents>
        <listOfReactions>
          <reaction id="r">
            <kineticLaw formula="shared_rate + same_value_alias + different_rate"/>
          </reaction>
          <reaction id="local_alias_precedence">
            <kineticLaw formula="rate">
              <listOfLocalParameters>
                <localParameter id="local_rate" name="rate" value="7"/>
              </listOfLocalParameters>
            </kineticLaw>
          </reaction>
        </listOfReactions>
      </model>
    </sbml>
    """

    model = SBMLParser().parse(sbml)

    assert model.initial_assignments[0].math == "k_2"
    assert model.rules[0].math == "k + k_2"
    assert model.function_definitions["f"].math == "k"
    assert model.events[0].trigger == "k > 0"
    assert model.events[0].delay == "k_2"
    assert model.events[0].assignments == [("x", "k")]
    assert model.reactions["r"].kinetic_law.math == "k + k + k_2"
    assert model.reactions["local_alias_precedence"].kinetic_law.math == "local_rate"


def test_playground_parser_prefers_exact_parameter_ids_over_display_name_aliases():
    from bionetgen.atomizer.modern import SBMLParser

    sbml = """<?xml version="1.0"?>
    <sbml xmlns="http://www.sbml.org/sbml/level3/version1/core" level="3" version="1">
      <model id="parameter_id_precedence">
        <listOfParameters>
          <parameter id="kscig" value="0.002"/>
          <parameter id="kscig_dash" name="kscig'" value="0.04"/>
        </listOfParameters>
        <listOfReactions>
          <reaction id="r">
            <kineticLaw>
              <math xmlns="http://www.w3.org/1998/Math/MathML">
                <apply><plus/><ci>kscig</ci><ci>kscig_dash</ci></apply>
              </math>
            </kineticLaw>
          </reaction>
        </listOfReactions>
      </model>
    </sbml>
    """

    model = SBMLParser().parse(sbml)

    assert model.reactions["r"].kinetic_law.math == "kscig + kscig_dash"


def test_playground_parser_does_not_alias_parameter_names_over_species_ids():
    from bionetgen.atomizer.modern import SBMLParser

    sbml = """<?xml version="1.0"?>
    <sbml xmlns="http://www.sbml.org/sbml/level3/version1/core" level="3" version="1">
      <model id="symbol_id_precedence">
        <listOfSpecies>
          <species id="Infected" compartment="cell"/>
          <species id="Asymptomatic" compartment="cell"/>
        </listOfSpecies>
        <listOfCompartments>
          <compartment id="cell" size="1"/>
        </listOfCompartments>
        <listOfParameters>
          <parameter id="Infected_0" name="Infected" value="81.218"/>
        </listOfParameters>
        <listOfRules>
          <assignmentRule variable="Infected_0" formula="Infected + Asymptomatic"/>
        </listOfRules>
      </model>
    </sbml>
    """

    model = SBMLParser().parse(sbml)

    assert model.rules[0].math == "Infected + Asymptomatic"


def test_playground_parser_standardizes_parameter_ids_before_formula_aliasing():
    from bionetgen.atomizer.modern import SBMLParser

    sbml = """<?xml version="1.0"?>
    <sbml xmlns="http://www.sbml.org/sbml/level3/version1/core" level="3" version="1">
      <model id="keyword_parameter">
        <listOfParameters>
          <parameter id="time" name="time" value="2"/>
          <parameter id="k" name="k" value="3"/>
        </listOfParameters>
        <listOfReactions>
          <reaction id="r" reversible="false">
            <kineticLaw>
              <listOfLocalParameters>
                <localParameter id="time" name="time" value="5"/>
              </listOfLocalParameters>
              <math xmlns="http://www.w3.org/1998/Math/MathML">
                <apply><plus/><ci>time</ci><ci>k</ci></apply>
              </math>
            </kineticLaw>
          </reaction>
        </listOfReactions>
      </model>
    </sbml>
    """

    model = SBMLParser().parse(sbml)

    assert list(model.parameters) == ["time_id", "k"]
    assert model.parameters["time_id"].id == "time_id"
    reaction = model.reactions["r"]
    assert reaction.kinetic_law is not None
    assert [parameter.id for parameter in reaction.kinetic_law.local_parameters] == [
        "time_id"
    ]
    assert reaction.kinetic_law.math == "time_id + k"


def test_playground_parser_suffixes_duplicate_local_parameter_ids():
    from bionetgen.atomizer.modern import SBMLParser

    sbml = """<?xml version="1.0"?>
    <sbml xmlns="http://www.sbml.org/sbml/level3/version1/core" level="3" version="1">
      <model id="duplicate_local_parameter">
        <listOfReactions>
          <reaction id="r" reversible="false">
            <kineticLaw>
              <listOfLocalParameters>
                <localParameter id="time" name="time" value="5"/>
                <localParameter id="time" name="alternate_time" value="6"/>
              </listOfLocalParameters>
              <math xmlns="http://www.w3.org/1998/Math/MathML">
                <apply><plus/><ci>time</ci><ci>alternate_time</ci></apply>
              </math>
            </kineticLaw>
          </reaction>
        </listOfReactions>
      </model>
    </sbml>
    """

    model = SBMLParser().parse(sbml)
    reaction = model.reactions["r"]
    assert reaction.kinetic_law is not None
    assert [parameter.id for parameter in reaction.kinetic_law.local_parameters] == [
        "time_id",
        "time_id_2",
    ]
    assert reaction.kinetic_law.math == "time_id + time_id_2"


def test_playground_writer_groups_duplicate_seed_patterns():
    from bionetgen.atomizer.modern import (
        Molecule,
        SBMLModel,
        SBMLSpecies,
        SeedSpeciesEntry,
        Species,
        SpeciesCompositionTable,
        write_seed_species,
    )

    structure = Species()
    structure.add_molecule(Molecule("A"))
    seeds = [
        SeedSpeciesEntry(structure.copy(), "1", "cell", "A"),
        SeedSpeciesEntry(structure.copy(), "2", "cell", "B"),
        SeedSpeciesEntry(structure.copy(), "3", "cell", "C"),
        SeedSpeciesEntry(structure.copy(), "4", "cell", "D"),
    ]

    lines, species_to_pattern, pattern_to_id = write_seed_species(
        seeds,
        SpeciesCompositionTable(),
        SBMLModel(
            id="duplicate_seed",
            species={
                "C": SBMLSpecies(id="C", constant=True),
                "D": SBMLSpecies(id="D", constant=True),
            },
        ),
    )

    assert lines == ["@cell:M_A() 1", "@cell:$M_A() 3"]
    assert species_to_pattern == {
        "A": "@cell:M_A()",
        "B": "@cell:M_A()",
        "C": "@cell:M_A()",
        "D": "@cell:M_A()",
    }
    assert pattern_to_id == {
        "@cell:M_A()": "A",
        "$@cell:M_A()": "C",
        "@cell:$M_A()": "C",
    }


def test_playground_parser_reports_model_summary():
    from bionetgen.atomizer.modern import SBMLParser
    from bionetgen.atomizer.modern.helpers import logger

    logger.clear()
    logger.setLevel("INFO")
    logger.setQuietMode(True)
    try:
        model = SBMLParser().parse(SBML_FIXTURE)
        messages = logger.getMessagesByLevel("INFO")
    finally:
        logger.clear()
        logger.setLevel("WARNING")
        logger.setQuietMode(False)

    assert len(model.species) == 4
    assert len(model.reactions) == 2
    assert [(message.code, message.message) for message in messages] == [
        ("SBM004", "Parsed SBML model: 4 species, 2 reactions")
    ]


def test_playground_parser_emits_import_warning_codes_and_counts():
    from bionetgen.atomizer.modern import SBMLParser
    from bionetgen.atomizer.modern.helpers import logger

    sbml = """<?xml version="1.0"?>
    <sbml xmlns="http://www.sbml.org/sbml/level3/version1/core"
          level="3" version="1">
      <model id="warning_fixture">
        <listOfConstraints>
          <constraint><math xmlns="http://www.w3.org/1998/Math/MathML">
            <apply><gt/><ci>A</ci><cn>0</cn></apply>
          </math></constraint>
          <constraint><math xmlns="http://www.w3.org/1998/Math/MathML">
            <apply><gt/><ci>A</ci><cn>1</cn></apply>
          </math></constraint>
        </listOfConstraints>
      </model>
    </sbml>
    """

    logger.clear()
    logger.setLevel("WARNING")
    logger.setQuietMode(True)
    try:
        model = SBMLParser().parse(sbml)
        warnings = logger.getMessagesByLevel("WARNING")
    finally:
        logger.clear()
        logger.setLevel("WARNING")
        logger.setQuietMode(False)

    assert any(warning.category == "units" for warning in model.import_warnings)
    constraint_warnings = [
        warning for warning in model.import_warnings if warning.category == "constraint"
    ]
    assert len(constraint_warnings) == 1
    constraint_messages = [
        message
        for message in warnings
        if message.code == "SBM020" and "constraint" in message.message
    ]
    assert [(message.code, message.message) for message in constraint_messages] == [
        (
            "SBM020",
            "[constraint] 2 SBML constraint element(s) cannot be preserved: "
            "state-dependent constraint cannot be checked during execution (x2)",
        )
    ]


def test_playground_parser_surfaces_fast_and_reaction_conversion_diagnostics():
    from bionetgen.atomizer.modern import SBMLParser

    model = SBMLParser().parse(
        SBML_FIXTURE.replace('fast="false"', 'fast="true" conversionFactor="cf"', 1)
    )

    assert model.reactions["bind"].fast is True
    assert model.reactions["bind"].conversion_factor == "cf"
    assert any(
        warning["category"] == "fastReaction"
        and "ordinary reaction" in warning["message"]
        for warning in model.import_warnings
    )
    assert not any(
        warning["category"] == "conversionFactor" for warning in model.import_warnings
    )


@pytest.mark.parametrize(
    ("level", "spatial_dimensions", "message"),
    [
        (3, 3.5, "BNG3"),
        (2, 7, "SBML Level 2 permits only values 0 through 3"),
        (3, -1, "finite, non-negative"),
    ],
)
def test_spatial_dimension_limit_diagnostic(level, spatial_dimensions, message):
    from bionetgen.atomizer.modern import SBMLParser

    version = 2 if level == 3 else 4
    sbml = f"""<sbml xmlns="http://www.sbml.org/sbml/level{level}/version{version}"
              level="{level}" version="{version}">
      <model id="dimension_limit">
        <listOfCompartments><compartment id="C"
          spatialDimensions="{spatial_dimensions}"/></listOfCompartments>
      </model>
    </sbml>"""

    model = SBMLParser().parse(sbml)
    warning = next(
        warning
        for warning in model.import_warnings
        if warning["category"] == "compartment"
    )

    assert warning["severity"] == "dropped"
    assert message in warning["message"]


def test_level3_fractional_dimension_below_three_keeps_existing_admission():
    from bionetgen.atomizer.modern import SBMLParser

    model = SBMLParser().parse(
        """<sbml xmlns="http://www.sbml.org/sbml/level3/version2/core"
              level="3" version="2">
      <model id="fractional_dimension">
        <listOfCompartments><compartment id="C" spatialDimensions="2.5"/></listOfCompartments>
      </model>
    </sbml>"""
    )

    assert model.compartments["C"].spatial_dimensions == 2.5
    assert not any(
        warning["category"] == "compartment" for warning in model.import_warnings
    )


def test_playground_parser_reports_unsupported_packages_events_and_constraints():
    from bionetgen.atomizer.modern import SBMLParser

    sbml = """<?xml version="1.0"?>
    <sbml xmlns="http://www.sbml.org/sbml/level3/version1/core"
          xmlns:fbc="http://www.sbml.org/sbml/level3/version1/fbc/version3"
          xmlns:layout="http://www.sbml.org/sbml/level3/version1/layout/version1"
          level="3" version="1">
      <model id="unsupported">
        <listOfConstraints>
          <constraint><math xmlns="http://www.w3.org/1998/Math/MathML">
            <apply><gt/><ci>A</ci><cn>0</cn></apply>
          </math></constraint>
        </listOfConstraints>
        <listOfRules>
          <algebraicRule><math formula="x - 1"/></algebraicRule>
        </listOfRules>
        <listOfEvents>
          <event id="dose">
            <trigger><math formula="time &gt; 1"/></trigger>
          </event>
        </listOfEvents>
        <fbc:listOfFluxBounds><fbc:fluxBound id="bound"/></fbc:listOfFluxBounds>
        <layout:layout id="diagram"/>
      </model>
    </sbml>
    """

    model = SBMLParser().parse(sbml)
    warnings = model.import_warnings

    assert any(
        w["category"] == "package:fbc" and w["severity"] == "dropped" for w in warnings
    )
    assert any(
        w["category"] == "package:layout" and w["severity"] == "info" for w in warnings
    )
    assert any(
        w["category"] == "event" and w["severity"] == "dropped" for w in warnings
    )
    assert any(
        w["category"] == "algebraicRule" and w["severity"] == "dropped"
        for w in warnings
    )
    assert any(
        w["category"] == "constraint" and w["severity"] == "dropped" for w in warnings
    )


def test_playground_parser_lowers_distrib_math_symbols_to_seeded_event_calls():
    from bionetgen.atomizer.modern import SBMLParser

    sbml = """<?xml version="1.0"?>
    <sbml xmlns="http://www.sbml.org/sbml/level3/version2/core"
          xmlns:distrib="http://www.sbml.org/sbml/level3/version1/distrib/version1"
          level="3" version="2" distrib:required="true">
      <model id="required_distribution">
        <listOfSpecies>
          <species id="X" initialAmount="0" hasOnlySubstanceUnits="true"/>
        </listOfSpecies>
        <listOfEvents>
          <event id="draw">
            <trigger initialValue="true" persistent="true">
              <math xmlns="http://www.w3.org/1998/Math/MathML">
                <apply><geq/><ci>time</ci><cn>0.5</cn></apply>
              </math>
            </trigger>
            <listOfEventAssignments>
              <eventAssignment variable="X">
                <math xmlns="http://www.w3.org/1998/Math/MathML">
                  <apply>
                    <csymbol definitionURL="http://www.sbml.org/sbml/symbols/distrib/normal">normal</csymbol>
                    <cn>0</cn><cn>1.5</cn>
                  </apply>
                </math>
              </eventAssignment>
            </listOfEventAssignments>
          </event>
        </listOfEvents>
      </model>
    </sbml>
    """

    model = SBMLParser().parse(sbml)

    warning = next(
        warning
        for warning in model.import_warnings
        if warning["category"] == "package:distrib"
    )
    assert warning["severity"] == "info"
    assert "lowered to seeded native event assignments" in warning["message"]
    assert model.events[0].assignments[0].math == "distrib_normal(0, 1.5)"


def test_playground_parser_preserves_mathml_numeric_and_function_semantics():
    from bionetgen.atomizer.modern import SBMLParser

    sbml = """<?xml version="1.0"?>
    <sbml xmlns="http://www.sbml.org/sbml/level3/version1/core"
          xmlns:math="http://www.w3.org/1998/Math/MathML"
          level="3" version="1">
      <model id="mathml">
        <listOfRules>
          <assignmentRule variable="ratio">
            <math:math><math:apply><math:divide/>
              <math:cn type="rational">1<math:sep/>2</math:cn><math:pi/>
            </math:apply></math:math>
          </assignmentRule>
          <assignmentRule variable="call">
            <math:math><math:apply><math:ci>f</math:ci><math:ci>x</math:ci></math:apply></math:math>
          </assignmentRule>
          <assignmentRule variable="clock">
            <math:math><math:apply><math:times/>
              <math:csymbol definitionURL="http://www.sbml.org/sbml/symbols/time">t</math:csymbol>
              <math:cn type="e-notation">2<math:sep/>3</math:cn>
            </math:apply></math:math>
          </assignmentRule>
        </listOfRules>
      </model>
    </sbml>
    """

    model = SBMLParser().parse(sbml)
    rules = {rule.variable: rule.math for rule in model.rules}

    assert rules["ratio"] == "(1 / 2) / 3.141592653589793"
    assert rules["call"] == "f(x)"
    assert rules["clock"] == "time * (2 * 10^(3))"

    assert not any(
        warning.category == "mathml" and "e-notation" in warning.message
        for warning in model.import_warnings
    )


def test_playground_parser_preserves_nonfinite_mathml_constants():
    from bionetgen.atomizer.modern import SBMLParser

    sbml = """<?xml version="1.0"?>
    <sbml xmlns="http://www.sbml.org/sbml/level3/version1/core"
          xmlns:math="http://www.w3.org/1998/Math/MathML"
          level="3" version="1">
      <model id="lossy_mathml">
        <listOfRules>
          <assignmentRule variable="infinite">
            <math:math><math:infinity/></math:math>
          </assignmentRule>
          <assignmentRule variable="factorial_value">
            <math:math><math:apply><math:factorial/><math:ci>x</math:ci></math:apply></math:math>
          </assignmentRule>
        </listOfRules>
      </model>
    </sbml>
    """

    model = SBMLParser().parse(sbml)
    warnings = [
        warning for warning in model.import_warnings if warning.category == "mathml"
    ]

    rules = {rule.variable: rule.math for rule in model.rules}
    assert rules["infinite"] == "exp(1000)"
    assert rules["factorial_value"] == "factorial(x)"
    assert not warnings


def test_infinity_mathml_is_emitted_as_an_exact_nonfinite_expression():
    from bionetgen.atomizer.modern import Atomizer

    xml = """<sbml xmlns="http://www.sbml.org/sbml/level3/version2/core">
      <model id="infinity_math">
        <listOfParameters><parameter id="p" constant="false"/></listOfParameters>
        <listOfRules><assignmentRule variable="p">
          <math xmlns="http://www.w3.org/1998/Math/MathML"><infinity/></math>
        </assignmentRule></listOfRules>
      </model>
    </sbml>"""
    atomizer = Atomizer(atomize=False, quiet_mode=True)
    result = atomizer.atomize(xml)

    assert result.success, result.error
    assert atomizer.model.rules[0].math == "exp(1000)"
    assert "1e20" not in result.bngl
    assert not any(
        warning.category == "mathml" and warning.severity == "dropped"
        for warning in atomizer.model.import_warnings
    )


def test_playground_sct_infers_complexes_and_named_modifications():
    from bionetgen.atomizer.modern import SBMLParser
    from bionetgen.atomizer.modern import build_species_composition_table

    model = SBMLParser().parse(SBML_FIXTURE)
    sct = build_species_composition_table(model, atomize=True)

    assert sct.entries["A"].is_elemental is True
    assert sct.entries["B"].is_elemental is True
    assert sct.entries["D"].is_elemental is False
    assert sct.entries["D"].components == ["A", "B"]
    assert "b1" in {
        component.name
        for molecule in sct.entries["D"].structure.molecules
        for component in molecule.components
    }
    assert sct.entries["C"].is_elemental is False
    assert sct.entries["C"].structure.molecules[0].get_component("phosphorylation")
    assert (
        sct.entries["C"]
        .structure.molecules[0]
        .get_component("phosphorylation")
        .active_state
        == "P"
    )


def test_playground_collision_discriminator_preserves_distinct_species():
    from bionetgen.atomizer.modern import (
        Component,
        Molecule,
        SBMLModel,
        SBMLSpecies,
        Species,
        SpeciesCompositionTable,
        SCTEntry,
        disambiguate_colliding_species,
    )

    def make_species():
        result = Species()
        molecule = Molecule("ERK")
        molecule.add_component(Component("site", states=["P"]))
        result.add_molecule(molecule)
        return result

    entries = OrderedDict(
        [
            (
                "cyto",
                SCTEntry(
                    structure=make_species(),
                    components=["ERK"],
                    sbml_id="cyto",
                    is_elemental=True,
                    modifications={},
                    weight=1,
                    bonds=[],
                ),
            ),
            (
                "nuc",
                SCTEntry(
                    structure=make_species(),
                    components=["ERK"],
                    sbml_id="nuc",
                    is_elemental=True,
                    modifications={},
                    weight=1,
                    bonds=[],
                ),
            ),
        ]
    )
    model = SBMLModel(
        id="m",
        name="m",
        compartments=OrderedDict(),
        species=OrderedDict(
            [
                ("cyto", SBMLSpecies(id="cyto", name="ERK", compartment="cell")),
                ("nuc", SBMLSpecies(id="nuc", name="ERK", compartment="cell")),
            ]
        ),
        parameters=OrderedDict(),
        reactions=OrderedDict(),
        rules=[],
        function_definitions=OrderedDict(),
        events=[],
        initial_assignments=[],
        species_by_compartment=OrderedDict(),
        unit_definitions=OrderedDict(),
    )
    sct = SpeciesCompositionTable(
        entries=entries,
        dependencies=OrderedDict(),
        reverse_dependencies=OrderedDict(),
        sorted_species=["cyto", "nuc"],
        weights=[("cyto", 1), ("nuc", 1)],
    )

    assert disambiguate_colliding_species(sct, model) == 2
    assert (
        sct.entries["cyto"].structure.molecules[0].get_component("__sp").active_state
        == "cyto"
    )
    assert (
        sct.entries["nuc"].structure.molecules[0].get_component("__sp").active_state
        == "nuc"
    )


def test_playground_atomizer_generates_flat_and_atomized_bngl():
    from bionetgen.atomizer.modern import Atomizer

    flat = Atomizer(atomize=False).atomize(SBML_FIXTURE)
    atomized = Atomizer(atomize=True).atomize(SBML_FIXTURE)

    for result in (flat, atomized):
        assert result.success is True
        assert "begin model" in result.bngl
        assert "begin parameters" in result.bngl
        assert "begin seed species" in result.bngl
        assert "begin reaction rules" in result.bngl
        assert "bind" in result.bngl
        assert "phosphorylation" in result.bngl

    assert "A()" in flat.bngl or "M_A" in flat.bngl
    assert "b1" in atomized.bngl
    assert "~P" in atomized.bngl


def test_playground_atomizer_reports_lifecycle_diagnostics():
    from bionetgen.atomizer.modern import Atomizer
    from bionetgen.atomizer.modern.helpers import logger

    logger.clear()
    try:
        result = Atomizer(
            atomize=False,
            log_level="INFO",
            quiet_mode=True,
        ).atomize(SBML_FIXTURE)
        messages = [
            message
            for message in logger.getMessages()
            if message.code.startswith("ATM")
        ]
    finally:
        logger.clear()
        logger.setLevel("WARNING")
        logger.setQuietMode(False)

    assert result.success is True
    assert [(message.code, message.message) for message in messages] == [
        ("ATM003", "Parsing SBML model..."),
        ("ATM004", 'Model "Playground fixture": 4 species, 2 reactions'),
        ("ATM005", "Building species composition table..."),
        ("ATM006", "Found 4 molecule types"),
        ("ATM007", "Found 4 seed species"),
        ("ATM008", "Generating BNGL model..."),
        ("ATM009", "BNGL generation complete"),
    ]


def test_playground_atomizer_result_returns_structured_log_records():
    from bionetgen.atomizer.modern import Atomizer
    from bionetgen.atomizer.modern.helpers import LogMessage, logger

    logger.clear()
    try:
        result = Atomizer(log_level="INFO", quiet_mode=True).atomize(SBML_FIXTURE)
    finally:
        logger.clear()
        logger.setLevel("WARNING")
        logger.setQuietMode(False)

    assert result.success is True
    assert result.log
    assert all(isinstance(message, LogMessage) for message in result.log)
    assert [
        (message.code, message.message)
        for message in result.log
        if message.code.startswith("ATM")
    ] == [
        ("ATM003", "Parsing SBML model..."),
        ("ATM004", 'Model "Playground fixture": 4 species, 2 reactions'),
        ("ATM005", "Building species composition table..."),
        ("ATM006", "Found 4 molecule types"),
        ("ATM007", "Found 4 seed species"),
        ("ATM008", "Generating BNGL model..."),
        ("ATM009", "BNGL generation complete"),
    ]


def test_playground_atomizer_facade_exposes_reference_method_names():
    from bionetgen.atomizer.modern import (
        Atomizer,
        sbmlToBngl,
        sbmlToBnglAtomized,
        sbmlToBnglFlat,
        sbml_to_bngl,
        sbml_to_bngl_atomized,
        sbml_to_bngl_flat,
    )

    method_aliases = {
        "setOptions": "set_options",
        "getOptions": "get_options",
        "flatTranslation": "flat_translation",
        "fullAtomization": "full_atomization",
        "getModel": "get_model",
        "getSCT": "get_sct",
        "getUniProtIds": "get_uniprot_ids",
        "getDatabases": "get_databases",
        "analyzeNaming": "analyze_naming",
        "analyzeReactionPatterns": "analyze_reaction_patterns",
    }
    for reference_name, python_name in method_aliases.items():
        assert getattr(Atomizer, reference_name) is getattr(Atomizer, python_name)

    function_aliases = {
        sbmlToBngl: sbml_to_bngl,
        sbmlToBnglFlat: sbml_to_bngl_flat,
        sbmlToBnglAtomized: sbml_to_bngl_atomized,
    }
    for reference_function, python_function in function_aliases.items():
        assert reference_function is python_function


def test_playground_atomizer_accepts_supported_source_option_spellings():
    from bionetgen.atomizer.modern import Atomizer

    # The TypeScript facade names these options useId, quietMode, logLevel,
    # tEnd, and nSteps.  BNG3 retains its existing snake-case option mapping
    # after accepting the source spellings at the public boundary.
    atomizer = Atomizer(
        useId=True,
        quietMode=True,
        logLevel="INFO",
        tEnd=7,
        nSteps=11,
    )
    options = atomizer.getOptions()

    assert options["use_id"] is True
    assert options["quiet_mode"] is True
    assert options["log_level"] == "INFO"
    assert options["t_end"] == 7
    assert options["n_steps"] == 11
    assert all(
        name not in options
        for name in (
            "useId",
            "namingConventions",
            "quietMode",
            "logLevel",
            "tEnd",
            "nSteps",
        )
    )

    atomizer.setOptions({"useId": False, "tEnd": 3})
    options = atomizer.get_options()
    assert options["use_id"] is False
    assert options["t_end"] == 3


def test_playground_atomizer_uses_source_naming_conventions_option():
    from bionetgen.atomizer.modern import Atomizer, NamingConventions

    conventions = NamingConventions(patterns={("+ _", "+ P"): "Custom"})
    atomizer = Atomizer(namingConventions=conventions, quiet_mode=True)

    assert atomizer.getOptions()["naming_conventions"] is conventions
    result = atomizer.atomize(SBML_FIXTURE)
    analysis = atomizer.analyzeNaming()

    assert result.success is True
    assert analysis["pairClassification"] == {"Custom": [("A", "A_P")]}


def test_playground_atomizer_returns_databases_container_in_result():
    from bionetgen.atomizer.modern import Atomizer, Databases

    atomizer = Atomizer(quiet_mode=True)
    assert isinstance(atomizer.getDatabases(), Databases)

    result = atomizer.atomize(SBML_FIXTURE)

    assert result.success is True
    assert isinstance(result.database, Databases)
    assert result.database is atomizer.getDatabases()
    assert result.database.getRawDatabase() == {}
    assert result.database.getLabelDictionary() == {}
    assert result.database.getTranslator() == {}

    atomizer.clear()
    assert isinstance(atomizer.getDatabases(), Databases)


def test_playground_atomizer_uses_large_flat_fast_path(monkeypatch):
    from bionetgen.atomizer.modern import Atomizer
    from bionetgen.atomizer.modern.helpers import logger

    monkeypatch.setenv("ATOMIZER_LARGE_FASTPATH", "1")
    monkeypatch.setenv("ATOMIZER_FASTPATH_MIN_SPECIES", "1")
    monkeypatch.setenv("ATOMIZER_FASTPATH_MIN_REACTIONS", "999999")
    monkeypatch.setenv("ATOMIZER_FASTPATH_MIN_SBML_CHARS", "999999999")
    logger.clear()
    try:
        result = Atomizer(
            atomize=False,
            log_level="INFO",
            quiet_mode=True,
        ).atomize(SBML_FIXTURE)
        messages = [
            message
            for message in logger.getMessages()
            if message.code.startswith("ATM")
        ]
    finally:
        logger.clear()
        logger.setLevel("WARNING")
        logger.setQuietMode(False)

    assert result.success is True
    assert [(message.code, message.message) for message in messages] == [
        ("ATM003", "Parsing SBML model..."),
        ("ATM004", 'Model "Playground fixture": 4 species, 2 reactions'),
        (
            "ATM011",
            "Large-model flat fast path enabled "
            "(species=4, reactions=2, sbmlChars=2850)",
        ),
    ]
    assert "M_A()" in result.bngl
    assert "ATM005" not in {message.code for message in messages}


def test_playground_math_rewrites_match_writer_contract():
    from bionetgen.atomizer.modern import convert_math_expression

    assert convert_math_expression("pow(x, y)") == "((x)^(y))"
    assert convert_math_expression("sqrt(x)") == "((x)^(1/2))"
    assert convert_math_expression("exp(x)") == "(2.71828182845905^(x))"
    assert convert_math_expression("log(x)") == "ln(x)"
    assert convert_math_expression("log10(x)") == "(ln(x)/2.302585092994046)"
    assert convert_math_expression("abs(x)") == "if(x>=0,x,-(x))"
    assert (
        convert_math_expression("piecewise(v1, c1, v2, c2)")
        == "if(c1, v1, if(c2, v2, piecewise_undefined()))"
    )
    assert convert_math_expression("gt(a, b)") == "(a > b)"
    assert convert_math_expression("pi * exponentiale * true * false") == (
        "3.14159265358979 * 2.71828182845905 * 1 * 0"
    )
    # Issue #128 operators are translated to expressions accepted by BNGL.
    assert convert_math_expression("xor(a,b)") == ("(((a) || (b)) && !((a) && (b)))")
    assert convert_math_expression("factorial(x)") == "factorial(x)"


def test_playground_writer_emits_zero_argument_functions_and_assignment_rules():
    from bionetgen.atomizer.modern import (
        SBMLFunctionDefinition,
        SBMLModel,
        SBMLParameter,
        SBMLRule,
        SBMLSpecies,
        Atomizer,
        build_species_composition_table,
        generate_bngl,
        get_molecule_types,
        get_seed_species,
    )

    model = SBMLModel(
        id="rules",
        name="rules",
        species=OrderedDict(
            [
                (
                    "A",
                    SBMLSpecies(
                        id="A", name="A", initial_amount=1, initial_amount_set=True
                    ),
                )
            ]
        ),
        parameters=OrderedDict([("k", SBMLParameter(id="k", value=2))]),
        function_definitions=OrderedDict(
            [("f", SBMLFunctionDefinition(id="f", name="f", math="k + 1"))]
        ),
        rules=[SBMLRule(type="assignment", variable="v", math="f")],
    )
    sct = build_species_composition_table(model)
    bngl, _ = generate_bngl(
        model, sct, get_molecule_types(sct), get_seed_species(sct, model)
    )

    assert "f() = k + 1" in bngl
    assert "v() = (k + 1)" in bngl


def test_bounded_delay_of_event_parameters_uses_initial_history_only():
    from bionetgen.atomizer.modern.types import (
        SBMLModel,
        SBMLParameter,
        SBMLRule,
        SBMLEvent,
        SBMLEventAssignment,
    )
    from bionetgen.atomizer.modern.writer import (
        _lower_bounded_event_state_delays,
    )

    model = SBMLModel(
        id="bounded-delay",
        parameters=OrderedDict(
            [
                ("Q", SBMLParameter(id="Q", value=0, constant=False)),
                ("R", SBMLParameter(id="R", value=2, constant=False)),
            ]
        ),
        rules=[
            SBMLRule(
                type="assignment",
                variable="S2",
                math="delay(Q, 1) + delay(R, 2)",
            )
        ],
        events=[
            SBMLEvent(
                id="update",
                trigger="geq(time, 0.5)",
                trigger_initial_value=True,
                assignments=[
                    SBMLEventAssignment("Q", "1"),
                    SBMLEventAssignment("R", "3"),
                ],
            )
        ],
    )

    lowered = _lower_bounded_event_state_delays(model, 1.0)

    assert lowered == 2
    assert model.rules[0].math == "0.0 + 2.0"
    assert any(
        warning.get("category") == "delay" and warning.get("severity") == "info"
        for warning in model.import_warnings
    )

    longer_run = SBMLModel(
        id="bounded-delay-longer-run",
        parameters=OrderedDict([("Q", SBMLParameter(id="Q", value=0, constant=False))]),
        rules=[
            SBMLRule(
                type="assignment",
                variable="S2",
                math="delay(Q, 1)",
            )
        ],
        events=[
            SBMLEvent(
                id="update",
                trigger="geq(time, 0.5)",
                trigger_initial_value=True,
                assignments=[SBMLEventAssignment("Q", "1")],
            )
        ],
    )
    assert _lower_bounded_event_state_delays(longer_run, 1.01) == 0
    assert longer_run.rules[0].math == "delay(Q, 1)"

    zero_time_edge = SBMLModel(
        id="bounded-delay-zero-edge",
        parameters=OrderedDict([("Q", SBMLParameter(id="Q", value=0, constant=False))]),
        rules=[SBMLRule(type="assignment", variable="S2", math="delay(Q, 1)")],
        events=[
            SBMLEvent(
                id="update-at-zero",
                trigger="geq(time, 0)",
                trigger_initial_value=False,
                assignments=[SBMLEventAssignment("Q", "1")],
            )
        ],
    )
    assert _lower_bounded_event_state_delays(zero_time_edge, 1.0) == 0
    assert zero_time_edge.rules[0].math == "delay(Q, 1)"


def test_bounded_delay_of_rate_rule_species_uses_initial_history():
    from bionetgen.atomizer.modern.types import (
        SBMLModel,
        SBMLSpecies,
        SBMLRule,
    )
    from bionetgen.atomizer.modern.writer import (
        _lower_bounded_event_state_delays,
    )

    model = SBMLModel(
        id="bounded-species-delay",
        species=OrderedDict(
            [
                (
                    "S",
                    SBMLSpecies(
                        id="S",
                        initial_concentration=2.5,
                        initial_concentration_set=True,
                    ),
                )
            ]
        ),
        rules=[
            SBMLRule(type="rate", variable="S", math="1"),
            SBMLRule(type="assignment", variable="delayed", math="delay(S, 1)"),
        ],
    )

    assert _lower_bounded_event_state_delays(model, 1.0) == 1
    assert model.rules[1].math == "2.5"


def test_bounded_delay_does_not_fold_a_dynamic_delay_length():
    from bionetgen.atomizer.modern.types import (
        SBMLModel,
        SBMLParameter,
        SBMLSpecies,
        SBMLRule,
    )
    from bionetgen.atomizer.modern.writer import (
        _lower_bounded_event_state_delays,
    )

    model = SBMLModel(
        id="dynamic-delay-length",
        species=OrderedDict(
            [
                (
                    "S",
                    SBMLSpecies(
                        id="S",
                        initial_concentration=2.5,
                        initial_concentration_set=True,
                    ),
                )
            ]
        ),
        parameters=OrderedDict(
            [("tau", SBMLParameter(id="tau", value=2, constant=False))]
        ),
        rules=[
            SBMLRule(type="rate", variable="tau", math="0"),
            SBMLRule(type="assignment", variable="delayed", math="delay(S, tau)"),
        ],
    )

    assert _lower_bounded_event_state_delays(model, 1.0) == 0
    assert model.rules[1].math == "delay(S, tau)"


def test_playground_writer_emits_simple_assignment_rules_as_observables():
    from bionetgen.atomizer.modern import (
        SBMLKineticLaw,
        SBMLModel,
        SBMLParameter,
        SBMLReaction,
        SBMLRule,
        SBMLSpecies,
        SBMLSpeciesReference,
        build_species_composition_table,
        generate_bngl,
        get_molecule_types,
        get_seed_species,
    )

    model = SBMLModel(
        id="assignment_observable",
        species=OrderedDict(
            [
                ("A", SBMLSpecies(id="A", name="A", initial_amount=3)),
                ("B", SBMLSpecies(id="B", name="B", initial_amount=4)),
            ]
        ),
        parameters=OrderedDict([("k", SBMLParameter(id="k", value=1))]),
        rules=[SBMLRule(type="assignment", variable="total", math="A + 2 * B")],
        reactions=OrderedDict(
            [
                (
                    "r",
                    SBMLReaction(
                        id="r",
                        reactants=[SBMLSpeciesReference("A")],
                        products=[SBMLSpeciesReference("B")],
                        kinetic_law=SBMLKineticLaw("k * total"),
                    ),
                )
            ]
        ),
    )
    sct = build_species_composition_table(model)
    bngl, _ = generate_bngl(
        model, sct, get_molecule_types(sct), get_seed_species(sct, model)
    )

    assert "Molecules total " in bngl
    assert "Molecules total_amt " in bngl
    assert "total() =" not in bngl
    assert "r: M_A() -> M_B() k * total" in bngl
    cpp = pytest.importorskip("bionetgen._bionetgen_cpp")
    cpp.parse_string(bngl)


def test_playground_writer_inlines_reaction_flux_ids_in_assignment_rules():
    from bionetgen.atomizer.modern import (
        SBMLKineticLaw,
        SBMLModel,
        SBMLParameter,
        SBMLReaction,
        SBMLRule,
        SBMLSpecies,
        SBMLSpeciesReference,
        build_species_composition_table,
        generate_bngl,
        get_molecule_types,
        get_seed_species,
    )

    model = SBMLModel(
        id="reaction_flux_rule",
        species=OrderedDict(
            [
                ("A", SBMLSpecies(id="A", initial_amount=3)),
                ("P", SBMLSpecies(id="P", initial_amount=0)),
            ]
        ),
        parameters=OrderedDict([("k", SBMLParameter(id="k", value=2))]),
        reactions=OrderedDict(
            [
                (
                    "rA",
                    SBMLReaction(
                        id="rA",
                        reactants=[SBMLSpeciesReference("A")],
                        products=[SBMLSpeciesReference("P")],
                        kinetic_law=SBMLKineticLaw("k * A"),
                    ),
                )
            ]
        ),
        rules=[SBMLRule(type="assignment", variable="flux", math="rA")],
    )
    sct = build_species_composition_table(model)
    bngl, _ = generate_bngl(
        model, sct, get_molecule_types(sct), get_seed_species(sct, model)
    )

    assert "flux() = rA" not in bngl
    assert "flux() = (2 * _c_A())" in bngl
    cpp = pytest.importorskip("bionetgen._bionetgen_cpp")
    cpp.parse_string(bngl)


def test_playground_function_inlining_handles_nested_arguments_and_parameters():
    from bionetgen.atomizer.modern import SBMLFunctionDefinition, extend_function

    functions = OrderedDict(
        [
            (
                "square",
                SBMLFunctionDefinition(
                    id="square", name="square", arguments=["x"], math="x * x"
                ),
            )
        ]
    )
    assert extend_function("square(5) + square(a)", {}, functions) == (
        "((5) * (5)) + ((a) * (a))"
    )
    aliased_functions = OrderedDict(
        [
            (
                "square_id",
                SBMLFunctionDefinition(
                    id="square_id", name="square", arguments=["x"], math="x * x"
                ),
            )
        ]
    )
    assert extend_function("square_id(5)", {}, aliased_functions) == "((5) * (5))"
    assert extend_function("k1 * x + k2", {"k1": 10, "k2": "20.5"}, {}) == (
        "10 * x + 20.5"
    )

    zero_argument = OrderedDict(
        [
            (
                "kPlus",
                SBMLFunctionDefinition(id="kPlus", name="kPlus", math="1.5"),
            )
        ]
    )
    assert extend_function("kPlus() * 2", {}, zero_argument) == "(1.5) * 2"


def test_playground_function_inlining_reuses_call_patterns_without_changing_output():
    from bionetgen.atomizer.modern import SBMLFunctionDefinition, extend_function
    from bionetgen.atomizer.modern.writer import _function_call_pattern

    _function_call_pattern.cache_clear()
    definitions = OrderedDict(
        [
            (
                "square",
                SBMLFunctionDefinition(
                    id="square", name="square", arguments=["x"], math="x * x"
                ),
            )
        ]
    )
    expression = "square(square(a)) + square(2)"

    first = extend_function(expression, {}, definitions)
    first_info = _function_call_pattern.cache_info()
    second = extend_function(expression, {}, definitions)
    second_info = _function_call_pattern.cache_info()

    assert first == second == "((((a) * (a))) * (((a) * (a)))) + ((2) * (2))"
    assert first_info.misses > 0
    assert second_info.hits > first_info.hits


def test_extend_function_lookup_cache_ignores_freelist_address_reuse_and_in_place_mutation():
    from bionetgen.atomizer.modern import SBMLFunctionDefinition, extend_function

    def run_temporary(name: str, math_body: str, expr: str) -> str:
        definitions = OrderedDict(
            [
                (
                    name,
                    SBMLFunctionDefinition(
                        id=name, name=name, arguments=["x"], math=math_body
                    ),
                )
            ]
        )
        return extend_function(expr, {}, definitions)

    for index in range(16):
        fn_name = f"temp_fn_{index}"
        assert run_temporary(fn_name, f"x + {index}", f"{fn_name}(a)") == (
            f"((a) + {index})"
        )

    mutable = OrderedDict(
        [
            (
                "f",
                SBMLFunctionDefinition(id="f", name="f", arguments=["x"], math="x + 1"),
            )
        ]
    )
    assert extend_function("f(a)", {}, mutable) == "((a) + 1)"

    mutable["f"] = SBMLFunctionDefinition(
        id="f", name="f", arguments=["x"], math="x * 3"
    )
    assert extend_function("f(a)", {}, mutable) == "((a) * 3)"

    mutable["f"].math = "x - 5"
    assert extend_function("f(a)", {}, mutable) == "((a) - 5)"

    mutable.clear()
    mutable["g"] = SBMLFunctionDefinition(
        id="g", name="g", arguments=["x"], math="x * x"
    )
    assert extend_function("g(2)", {}, mutable) == "((2) * (2))"


def test_playground_function_call_pattern_cache_is_bounded_for_many_names():
    from bionetgen.atomizer.modern import SBMLFunctionDefinition, extend_function
    from bionetgen.atomizer.modern.writer import _function_call_pattern

    _function_call_pattern.cache_clear()
    cache_limit = _function_call_pattern.cache_info().maxsize
    assert cache_limit is not None

    definitions = OrderedDict(
        (
            f"f_{index}",
            SBMLFunctionDefinition(
                id=f"f_{index}", name=f"f_{index}", arguments=["x"], math="x"
            ),
        )
        for index in range(cache_limit + 25)
    )

    assert extend_function("unrelated(x)", {}, definitions) == "unrelated(x)"
    assert _function_call_pattern.cache_info().misses == 0
    # Exercise more active identifiers than fit in the cache. Absent identifiers
    # intentionally bypass matcher compilation.
    for name in definitions:
        assert extend_function(f"{name}(x)", {}, definitions) == "((x))"
    info = _function_call_pattern.cache_info()

    assert info.maxsize == cache_limit
    assert info.currsize <= cache_limit
    assert info.misses > cache_limit


def test_playground_bngl_function_maps_species_compartments_and_saturation_rates():
    from bionetgen.atomizer.modern import bngl_function

    assert (
        bngl_function(
            "Sat(k1, Km)",
            "rxn1",
            ["S1"],
            species_with_conc_functions={"S1"},
            sbml_to_bngl_id={"S1": "S1"},
        )
        == "Sat(k1, Km, S1_amt)"
    )
    assert (
        bngl_function(
            "Sat(k1, Km, S1)",
            "rxn1",
            ["S1"],
            species_with_conc_functions={"S1"},
            sbml_to_bngl_id={"S1": "S1"},
        )
        == "((k1) * Sat(S1_amt, Km, S1_amt))"
    )
    assert (
        bngl_function(
            "Hill(k1, Km, S1, n)",
            "rxn1",
            ["S1"],
            species_with_conc_functions={"S1"},
            sbml_to_bngl_id={"S1": "S1"},
        )
        == "((k1) * (S1_amt)^(n) / ((Km)^(n) + (S1_amt)^(n)))"
    )
    assert bngl_function("k1 * cytosol", "rxn", [], compartments=["cytosol"]) == (
        "k1 * __compartment_cytosol__"
    )
    assert (
        bngl_function("rxn1 * 2", "rxn", [], reaction_dict={"rxn1": "R1_net"})
        == "netflux_R1_net * 2"
    )
    assert (
        bngl_function("piecewise(v1, c1, v2, c2)", "rxn", [])
        == "if(c1, v1, if(c2, v2, piecewise_undefined()))"
    )


def test_playground_writer_preserves_nonlinear_rate_laws_and_amount_observables():
    from bionetgen.atomizer.modern import (
        SBMLCompartment,
        SBMLKineticLaw,
        SBMLModel,
        SBMLParameter,
        SBMLReaction,
        SBMLSpecies,
        SBMLSpeciesReference,
        build_species_composition_table,
        generate_bngl,
        get_molecule_types,
        get_seed_species,
    )

    model = SBMLModel(
        id="rates",
        name="rates",
        compartments=OrderedDict(
            [("cell", SBMLCompartment(id="cell", size=2, spatial_dimensions=3))]
        ),
        species=OrderedDict(
            [
                (
                    "S",
                    SBMLSpecies(
                        id="S",
                        name="S",
                        compartment="cell",
                        initial_amount=10,
                        initial_amount_set=True,
                    ),
                ),
                (
                    "P",
                    SBMLSpecies(id="P", name="P", compartment="cell"),
                ),
            ]
        ),
        parameters=OrderedDict(
            [
                ("kcat", SBMLParameter(id="kcat", value=3)),
                ("Km", SBMLParameter(id="Km", value=2)),
            ]
        ),
        reactions=OrderedDict(
            [
                (
                    "sat",
                    SBMLReaction(
                        id="sat",
                        reactants=[SBMLSpeciesReference("S")],
                        products=[SBMLSpeciesReference("P")],
                        kinetic_law=SBMLKineticLaw("Sat(kcat, Km)"),
                    ),
                )
            ]
        ),
    )
    sct = build_species_composition_table(model)
    bngl, _ = generate_bngl(
        model, sct, get_molecule_types(sct), get_seed_species(sct, model)
    )

    assert "Sat(kcat, Km, S_amt)" in bngl
    assert "Species S_amt" in bngl
    assert "_c_S() = S / __compartment_cell__" in bngl


def test_playground_writer_strips_leading_compartment_factor_from_mass_action():
    from bionetgen.atomizer.modern import (
        SBMLCompartment,
        SBMLKineticLaw,
        SBMLModel,
        SBMLParameter,
        SBMLReaction,
        SBMLSpecies,
        SBMLSpeciesReference,
        build_species_composition_table,
        generate_bngl,
        get_molecule_types,
        get_seed_species,
    )

    model = SBMLModel(
        id="leading_compartment_factor",
        compartments=OrderedDict(
            [("cell", SBMLCompartment(id="cell", size=2, spatial_dimensions=3))]
        ),
        species=OrderedDict(
            [
                (
                    "A",
                    SBMLSpecies(
                        id="A",
                        name="A",
                        compartment="cell",
                        initial_amount=4,
                        initial_amount_set=True,
                    ),
                ),
                ("P", SBMLSpecies(id="P", name="P", compartment="cell")),
            ]
        ),
        parameters=OrderedDict([("k", SBMLParameter(id="k", value=3))]),
        reactions=OrderedDict(
            [
                (
                    "r",
                    SBMLReaction(
                        id="r",
                        reactants=[SBMLSpeciesReference("A")],
                        products=[SBMLSpeciesReference("P")],
                        kinetic_law=SBMLKineticLaw("cell * k * A"),
                    ),
                )
            ]
        ),
    )
    sct = build_species_composition_table(model)
    bngl, _ = generate_bngl(
        model, sct, get_molecule_types(sct), get_seed_species(sct, model)
    )

    reaction_line = next(line for line in bngl.splitlines() if line.startswith("  r:"))
    assert reaction_line.endswith(" k")
    assert "__compartment_cell__ * k" not in reaction_line
    cpp = pytest.importorskip("bionetgen._bionetgen_cpp")
    cpp.parse_string(bngl)


@pytest.mark.parametrize(
    ("rate", "expected"),
    [
        # A law that multiplies by the compartment states the opposite volume
        # dependence of one that divides by it.  ``A`` is concentration-valued,
        # so the concentration reading contributes one ``1/V`` and the law's
        # own ``V`` cancels it: the constant is the source's.
        ("k * A * cell", " k"),
        # A law that divides by the compartment carries one more ``1/V`` than
        # the concentration reading needs.
        ("k * A / cell", " (k) * (__compartment_cell__)**-2"),
    ],
)
def test_playground_writer_strips_internal_compartment_factor_from_mass_action(
    rate, expected
):
    from bionetgen.atomizer.modern import (
        SBMLCompartment,
        SBMLKineticLaw,
        SBMLModel,
        SBMLParameter,
        SBMLReaction,
        SBMLSpecies,
        SBMLSpeciesReference,
        build_species_composition_table,
        generate_bngl,
        get_molecule_types,
        get_seed_species,
    )

    model = SBMLModel(
        id="internal_compartment_factor",
        compartments=OrderedDict(
            [("cell", SBMLCompartment(id="cell", size=2, spatial_dimensions=3))]
        ),
        species=OrderedDict(
            [
                (
                    "A",
                    SBMLSpecies(
                        id="A",
                        name="A",
                        compartment="cell",
                        initial_amount=4,
                        initial_amount_set=True,
                    ),
                ),
                ("P", SBMLSpecies(id="P", name="P", compartment="cell")),
            ]
        ),
        parameters=OrderedDict([("k", SBMLParameter(id="k", value=3))]),
        reactions=OrderedDict(
            [
                (
                    "r",
                    SBMLReaction(
                        id="r",
                        reactants=[SBMLSpeciesReference("A")],
                        products=[SBMLSpeciesReference("P")],
                        kinetic_law=SBMLKineticLaw(rate),
                    ),
                )
            ]
        ),
    )
    sct = build_species_composition_table(model)
    bngl, _ = generate_bngl(
        model, sct, get_molecule_types(sct), get_seed_species(sct, model)
    )

    reaction_line = next(line for line in bngl.splitlines() if line.startswith("  r:"))
    assert reaction_line.endswith(expected)
    # The compartment factor the law names is accounted for by the volume
    # exponent, not left in the rate law as a separate factor.
    assert "__compartment_cell__ * k" not in reaction_line
    cpp = pytest.importorskip("bionetgen._bionetgen_cpp")
    cpp.parse_string(bngl)


def test_playground_writer_splits_reversible_net_rates_by_direction():
    from bionetgen.atomizer.modern import (
        SBMLKineticLaw,
        SBMLModel,
        SBMLParameter,
        SBMLReaction,
        SBMLSpecies,
        SBMLSpeciesReference,
        build_species_composition_table,
        generate_bngl,
        get_molecule_types,
        get_seed_species,
    )

    model = SBMLModel(
        id="reversible_net_rate",
        species=OrderedDict(
            [
                ("A", SBMLSpecies(id="A", name="A", initial_amount=2)),
                ("B", SBMLSpecies(id="B", name="B", initial_amount=0)),
            ]
        ),
        parameters=OrderedDict(
            [
                ("kf", SBMLParameter(id="kf", value=0.5)),
                ("kr", SBMLParameter(id="kr", value=0.25)),
            ]
        ),
        reactions=OrderedDict(
            [
                (
                    "r",
                    SBMLReaction(
                        id="r",
                        reversible=True,
                        reactants=[SBMLSpeciesReference("A")],
                        products=[SBMLSpeciesReference("B")],
                        kinetic_law=SBMLKineticLaw("kf * A - kr * B"),
                    ),
                )
            ]
        ),
    )
    sct = build_species_composition_table(model)
    bngl, _ = generate_bngl(
        model, sct, get_molecule_types(sct), get_seed_species(sct, model)
    )

    assert "r: M_A() <-> M_B() kf, kr" in bngl
    cpp = pytest.importorskip("bionetgen._bionetgen_cpp")
    cpp.parse_string(bngl)


def test_playground_writer_falls_back_for_unsplittable_reversible_nonlinear_rate():
    from bionetgen.atomizer.modern import (
        SBMLKineticLaw,
        SBMLModel,
        SBMLParameter,
        SBMLReaction,
        SBMLSpecies,
        SBMLSpeciesReference,
        build_species_composition_table,
        generate_bngl,
        get_molecule_types,
        get_seed_species,
    )

    model = SBMLModel(
        id="reversible_nonlinear_fallback",
        species=OrderedDict(
            [
                ("A", SBMLSpecies(id="A", name="A", initial_amount=2)),
                ("B", SBMLSpecies(id="B", name="B", initial_amount=0)),
            ]
        ),
        parameters=OrderedDict(
            [
                ("kf", SBMLParameter(id="kf", value=0.5)),
                ("Km", SBMLParameter(id="Km", value=1)),
                ("kr", SBMLParameter(id="kr", value=0.25)),
            ]
        ),
        reactions=OrderedDict(
            [
                (
                    "r",
                    SBMLReaction(
                        id="r",
                        reversible=True,
                        reactants=[SBMLSpeciesReference("A")],
                        products=[SBMLSpeciesReference("B")],
                        kinetic_law=SBMLKineticLaw("kf * A / (Km + A) - kr * B"),
                    ),
                )
            ]
        ),
    )
    sct = build_species_composition_table(model)
    bngl, _ = generate_bngl(
        model, sct, get_molecule_types(sct), get_seed_species(sct, model)
    )

    reaction_line = next(line for line in bngl.splitlines() if line.startswith("  r:"))
    assert " M_A() -> M_B() " in reaction_line
    assert " <-> " not in reaction_line
    assert "kf * _c_A() / (Km + _c_A()) - kr * _c_B()" in reaction_line
    cpp = pytest.importorskip("bionetgen._bionetgen_cpp")
    cpp.parse_string(bngl)


def test_playground_writer_wraps_time_only_rates_in_live_functions():
    from bionetgen.atomizer.modern import (
        SBMLKineticLaw,
        SBMLModel,
        SBMLReaction,
        SBMLSpecies,
        SBMLSpeciesReference,
        build_species_composition_table,
        generate_bngl,
        get_molecule_types,
        get_seed_species,
    )

    model = SBMLModel(
        id="time_only_rate",
        species=OrderedDict([("B", SBMLSpecies(id="B", name="B"))]),
        reactions=OrderedDict(
            [
                (
                    "light",
                    SBMLReaction(
                        id="light",
                        reactants=[],
                        products=[SBMLSpeciesReference("B")],
                        kinetic_law=SBMLKineticLaw("2 + time()"),
                    ),
                )
            ]
        ),
    )

    sct = build_species_composition_table(model)
    bngl, _ = generate_bngl(
        model, sct, get_molecule_types(sct), get_seed_species(sct, model)
    )

    assert "_trate_light() = 2 + time()" in bngl
    assert "light: 0 -> M_B() _trate_light()" in bngl
    cpp = pytest.importorskip("bionetgen._bionetgen_cpp")
    cpp.parse_string(bngl)


def test_playground_writer_reports_missing_kinetic_laws():
    from bionetgen.atomizer.modern import (
        SBMLModel,
        SBMLReaction,
        SBMLSpecies,
        SBMLSpeciesReference,
        build_species_composition_table,
        generate_bngl,
        get_molecule_types,
        get_seed_species,
    )
    from bionetgen.atomizer.modern.helpers import logger

    model = SBMLModel(
        id="missing_kinetic",
        species=OrderedDict(
            [
                ("A", SBMLSpecies(id="A", name="A", initial_amount=1)),
                ("B", SBMLSpecies(id="B", name="B")),
            ]
        ),
        reactions=OrderedDict(
            [
                (
                    "missing",
                    SBMLReaction(
                        id="missing",
                        name="missing",
                        reactants=[SBMLSpeciesReference("A")],
                        products=[SBMLSpeciesReference("B")],
                    ),
                )
            ]
        ),
    )

    sct = build_species_composition_table(model)
    logger.clear()
    logger.setLevel("WARNING")
    logger.setQuietMode(True)
    try:
        bngl, _ = generate_bngl(
            model, sct, get_molecule_types(sct), get_seed_species(sct, model)
        )
        warnings = logger.getMessagesByLevel("WARNING")
    finally:
        logger.clear()
        logger.setLevel("WARNING")
        logger.setQuietMode(False)

    # SBML Level 3 Version 2 Core Sec. 4.11.1 leaves the rate of a reaction
    # without a kinetic law undefined and states that a simulator's choice is
    # not standardized.  Zero is the reading it names that leaves the rest of
    # the mathematical model intact, so the emitted reaction must not carry
    # an invented rate.
    assert "missing: M_A() -> M_B() 0" in bngl
    assert [(message.code, message.message) for message in warnings] == [
        (
            "BNW011",
            "Reaction missing missing kinetic law; using fallback rate 0",
        )
    ]


def test_playground_writer_reports_nonadjacent_transport_reactions():
    from bionetgen.atomizer.modern import (
        SBMLCompartment,
        SBMLKineticLaw,
        SBMLModel,
        SBMLReaction,
        SBMLSpecies,
        SBMLSpeciesReference,
        build_species_composition_table,
        generate_bngl,
        get_molecule_types,
        get_seed_species,
    )
    from bionetgen.atomizer.modern.helpers import logger

    model = SBMLModel(
        id="transport",
        compartments=OrderedDict(
            [
                ("cyto", SBMLCompartment(id="cyto", size=1)),
                ("nuc", SBMLCompartment(id="nuc", size=1)),
            ]
        ),
        species=OrderedDict(
            [
                (
                    "A",
                    SBMLSpecies(id="A", name="A", compartment="cyto", initial_amount=1),
                ),
                ("B", SBMLSpecies(id="B", name="B", compartment="nuc")),
            ]
        ),
        reactions=OrderedDict(
            [
                (
                    "transport",
                    SBMLReaction(
                        id="transport",
                        reactants=[SBMLSpeciesReference("A")],
                        products=[SBMLSpeciesReference("B")],
                        kinetic_law=SBMLKineticLaw("k"),
                    ),
                )
            ]
        ),
    )

    sct = build_species_composition_table(model)
    logger.clear()
    logger.setLevel("INFO")
    logger.setQuietMode(True)
    try:
        bngl, _ = generate_bngl(
            model, sct, get_molecule_types(sct), get_seed_species(sct, model)
        )
        messages = logger.getMessagesByLevel("INFO")
    finally:
        logger.clear()
        logger.setLevel("WARNING")
        logger.setQuietMode(False)

    assert "transport: @cyto:M_A() -> @nuc:M_B() k" in bngl
    assert [(message.code, message.message) for message in messages] == [
        ("BNW004", "Transport reaction transport: B moves from cyto to nuc")
    ]


def test_playground_writer_removes_repeated_site_statistical_factors():
    from bionetgen.atomizer.modern import (
        SBMLKineticLaw,
        SBMLModel,
        SBMLParameter,
        SBMLReaction,
        SBMLSpecies,
        SBMLSpeciesReference,
        build_species_composition_table,
        generate_bngl,
        get_molecule_types,
        get_seed_species,
    )

    model = SBMLModel(
        id="statistical_factor",
        species=OrderedDict(
            [
                ("A", SBMLSpecies(id="A", name="A(x,x)", initial_amount=1)),
                ("B", SBMLSpecies(id="B", name="B", initial_amount=0)),
            ]
        ),
        parameters=OrderedDict([("k", SBMLParameter(id="k", value=1))]),
        reactions=OrderedDict(
            [
                (
                    "r",
                    SBMLReaction(
                        id="r",
                        reactants=[SBMLSpeciesReference("A")],
                        products=[SBMLSpeciesReference("B")],
                        kinetic_law=SBMLKineticLaw("2 * k * A"),
                    ),
                )
            ]
        ),
    )
    sct = build_species_composition_table(model)
    bngl, _ = generate_bngl(
        model, sct, get_molecule_types(sct), get_seed_species(sct, model)
    )

    reaction_line = next(line for line in bngl.splitlines() if line.startswith("  r:"))
    assert reaction_line.endswith(" k")
    assert "2 * k" not in reaction_line
    cpp = pytest.importorskip("bionetgen._bionetgen_cpp")
    cpp.parse_string(bngl)


def test_playground_writer_renames_keyword_colliding_parameters_in_rates():
    from bionetgen.atomizer.modern import (
        SBMLKineticLaw,
        SBMLModel,
        SBMLParameter,
        SBMLReaction,
        SBMLSpecies,
        SBMLSpeciesReference,
        build_species_composition_table,
        generate_bngl,
        get_molecule_types,
        get_seed_species,
    )

    model = SBMLModel(
        id="keyword_parameter",
        species=OrderedDict([("A", SBMLSpecies(id="A", name="A", initial_amount=1))]),
        parameters=OrderedDict([("max", SBMLParameter(id="max", value=2))]),
        reactions=OrderedDict(
            [
                (
                    "r",
                    SBMLReaction(
                        id="r",
                        reactants=[SBMLSpeciesReference("A")],
                        products=[],
                        kinetic_law=SBMLKineticLaw("max*A"),
                    ),
                )
            ]
        ),
    )

    sct = build_species_composition_table(model)
    bngl, _ = generate_bngl(
        model, sct, get_molecule_types(sct), get_seed_species(sct, model)
    )

    assert "max_id 2" in bngl
    assert "r: M_A() -> 0 max_id" in bngl
    cpp = pytest.importorskip("bionetgen._bionetgen_cpp")
    cpp.parse_string(bngl)


def test_playground_writer_curates_nonfinite_parameter_values():
    from bionetgen.atomizer.modern import (
        SBMLModel,
        SBMLParameter,
        SBMLSpecies,
        build_species_composition_table,
        generate_bngl,
        get_molecule_types,
        get_seed_species,
    )

    model = SBMLModel(
        id="nonfinite_parameters",
        species=OrderedDict([("A", SBMLSpecies(id="A", initial_amount=1))]),
        parameters=OrderedDict(
            [
                ("kInf", SBMLParameter(id="kInf", value=float("inf"))),
                ("kNaN", SBMLParameter(id="kNaN", value=float("nan"))),
            ]
        ),
    )
    sct = build_species_composition_table(model)
    bngl, _ = generate_bngl(
        model, sct, get_molecule_types(sct), get_seed_species(sct, model)
    )

    assert "kInf exp(1000)" in bngl
    assert "kNaN sqrt(-1)" in bngl
    assert "1e20" not in bngl
    parameters = bngl.split("begin parameters", 1)[1].split("end parameters", 1)[0]
    assert " inf" not in parameters.lower()
    assert " nan" not in parameters.lower()
    cpp = pytest.importorskip("bionetgen._bionetgen_cpp")
    cpp.parse_string(bngl)


def test_playground_writer_curates_nonfinite_compartment_sizes():
    from bionetgen.atomizer.modern import (
        SBMLCompartment,
        SBMLModel,
        SBMLSpecies,
        build_species_composition_table,
        generate_bngl,
        get_molecule_types,
        get_seed_species,
    )

    model = SBMLModel(
        id="nonfinite_compartment",
        compartments=OrderedDict(
            [("cell", SBMLCompartment(id="cell", size=float("nan")))]
        ),
        species=OrderedDict(
            [
                (
                    "A",
                    SBMLSpecies(
                        id="A",
                        name="A",
                        compartment="cell",
                        initial_amount=1,
                        initial_amount_set=True,
                    ),
                )
            ]
        ),
    )
    sct = build_species_composition_table(model)
    bngl, _ = generate_bngl(
        model, sct, get_molecule_types(sct), get_seed_species(sct, model)
    )

    assert "cell 3 1" in bngl
    assert "nan" not in bngl.lower()
    cpp = pytest.importorskip("bionetgen._bionetgen_cpp")
    cpp.parse_string(bngl)


def test_playground_writer_keys_observables_by_sbml_id_not_display_name():
    from bionetgen.atomizer.modern import (
        SBMLKineticLaw,
        SBMLModel,
        SBMLParameter,
        SBMLReaction,
        SBMLSpecies,
        SBMLSpeciesReference,
        build_species_composition_table,
        generate_bngl,
        get_molecule_types,
        get_seed_species,
    )

    model = SBMLModel(
        id="display_name",
        species=OrderedDict(
            [
                (
                    "S",
                    SBMLSpecies(
                        id="S",
                        name="Substrate",
                        initial_amount=1,
                        initial_amount_set=True,
                    ),
                ),
                ("P", SBMLSpecies(id="P", name="Product")),
            ]
        ),
        parameters=OrderedDict(
            [
                ("kcat", SBMLParameter(id="kcat", value=3)),
                ("Km", SBMLParameter(id="Km", value=2)),
            ]
        ),
        reactions=OrderedDict(
            [
                (
                    "r",
                    SBMLReaction(
                        id="r",
                        reactants=[SBMLSpeciesReference("S")],
                        products=[SBMLSpeciesReference("P")],
                        kinetic_law=SBMLKineticLaw("Sat(kcat,Km)"),
                    ),
                )
            ]
        ),
    )

    sct = build_species_composition_table(model)
    bngl, _ = generate_bngl(
        model, sct, get_molecule_types(sct), get_seed_species(sct, model)
    )

    assert "Species S_amt" in bngl
    assert "Species Substrate_amt" not in bngl
    assert "Sat(kcat, Km, S_amt)" in bngl
    cpp = pytest.importorskip("bionetgen._bionetgen_cpp")
    cpp.parse_string(bngl)


def test_playground_writer_preserves_constant_species_as_fixed_seeds():
    from bionetgen.atomizer.modern import (
        SBMLModel,
        SBMLSpecies,
        build_species_composition_table,
        generate_bngl,
        get_molecule_types,
        get_seed_species,
    )

    model = SBMLModel(
        id="fixed_species",
        species=OrderedDict(
            [
                (
                    "A",
                    SBMLSpecies(
                        id="A",
                        name="A",
                        initial_amount=4,
                        initial_amount_set=True,
                        boundary_condition=True,
                    ),
                )
            ]
        ),
    )
    sct = build_species_composition_table(model)
    bngl, _ = generate_bngl(
        model, sct, get_molecule_types(sct), get_seed_species(sct, model)
    )

    assert "$M_A() 4" in bngl
    cpp = pytest.importorskip("bionetgen._bionetgen_cpp")
    cpp.parse_string(bngl)


def test_playground_writer_folds_expression_seed_amounts_before_emission():
    from bionetgen.atomizer.modern import (
        SBMLCompartment,
        SBMLInitialAssignment,
        SBMLModel,
        SBMLParameter,
        SBMLSpecies,
        build_species_composition_table,
        generate_bngl,
        get_molecule_types,
        get_seed_species,
    )

    model = SBMLModel(
        id="expression_seed",
        compartments=OrderedDict(
            [("cell", SBMLCompartment(id="cell", size=2, spatial_dimensions=3))]
        ),
        species=OrderedDict(
            [
                (
                    "A",
                    SBMLSpecies(
                        id="A",
                        name="A",
                        compartment="cell",
                        initial_amount=0,
                        initial_amount_set=False,
                    ),
                )
            ]
        ),
        parameters=OrderedDict([("k", SBMLParameter(id="k", value=2))]),
        initial_assignments=[SBMLInitialAssignment(symbol="A", math="power(k, 2)")],
    )
    sct = build_species_composition_table(model)
    bngl, _ = generate_bngl(
        model, sct, get_molecule_types(sct), get_seed_species(sct, model)
    )

    assert "@cell:M_A() 8" in bngl
    assert "power(" not in bngl
    cpp = pytest.importorskip("bionetgen._bionetgen_cpp")
    cpp.parse_string(bngl)


def test_playground_writer_resolves_piecewise_initial_assignment_seed_dependencies():
    from bionetgen.atomizer.modern import (
        SBMLCompartment,
        SBMLInitialAssignment,
        SBMLModel,
        SBMLParameter,
        SBMLSpecies,
        build_species_composition_table,
        generate_bngl,
        get_molecule_types,
        get_seed_species,
    )

    model = SBMLModel(
        id="piecewise_seed_dependencies",
        compartments=OrderedDict(
            [("cell", SBMLCompartment(id="cell", size=1, spatial_dimensions=3))]
        ),
        species=OrderedDict(
            (
                species_id,
                SBMLSpecies(
                    id=species_id,
                    name=species_id,
                    compartment="cell",
                    initial_amount=0,
                    initial_amount_set=False,
                ),
            )
            for species_id in ("A", "B")
        ),
        parameters=OrderedDict(
            [
                ("p1", SBMLParameter(id="p1", value=1)),
                ("p2", SBMLParameter(id="p2", value=0)),
            ]
        ),
        initial_assignments=[
            SBMLInitialAssignment(symbol="A", math="((B + 1) * 2)"),
            SBMLInitialAssignment(
                symbol="B", math="if(((p1 == 1) && (p2 == 0)), 3, (1 / 0))"
            ),
        ],
    )
    sct = build_species_composition_table(model)
    bngl, _ = generate_bngl(
        model, sct, get_molecule_types(sct), get_seed_species(sct, model)
    )

    assert "@cell:M_A() 8" in bngl
    assert "@cell:M_B() 3" in bngl


def test_playground_seed_selection_honors_explicit_unset_initial_values():
    from bionetgen.atomizer.modern import (
        SBMLModel,
        SBMLSpecies,
        build_species_composition_table,
        get_molecule_types,
        get_seed_species,
    )

    model = SBMLModel(
        id="explicit_unset_seed",
        species=OrderedDict(
            [
                (
                    "A",
                    SBMLSpecies(
                        id="A",
                        name="A",
                        initial_amount=5,
                        initial_amount_set=False,
                    ),
                ),
                (
                    "B",
                    SBMLSpecies(
                        id="B",
                        name="B",
                        initial_concentration=7,
                        initial_concentration_set=False,
                    ),
                ),
            ]
        ),
    )
    sct = build_species_composition_table(model)
    seeds = get_seed_species(sct, model)

    assert [seed.concentration for seed in seeds] == ["0", "0"]


def test_playground_event_actions_fold_constants_and_retain_unsupported_events():
    from bionetgen.atomizer.modern import SBMLEvent
    from bionetgen.atomizer.modern.events import (
        EventTranslationContext,
        parse_time_threshold,
        synthesize_event_actions,
    )

    assert parse_time_threshold("geq(time, 5)") == "5"
    assert parse_time_threshold("(2 + 3) <= time") == "2 + 3"

    context = EventTranslationContext(
        resolve_species_pattern=lambda variable: (
            "@cell:M_S()" if variable == "S" else None
        ),
        resolve_param=lambda variable: {"k0": 3, "cell": 2}.get(variable),
        is_param=lambda variable: variable == "k",
        method="ode",
        base_t_end=10,
        base_steps=20,
    )
    result = synthesize_event_actions(
        [
            SBMLEvent(
                id="dose",
                trigger="geq(time, 5)",
                delay="1",
                assignments=[("S", "2"), ("k", "k0 + 1")],
            ),
            SBMLEvent(
                id="conditional",
                trigger="geq(S, 3)",
                assignments=[("S", "0")],
            ),
        ],
        context,
    )

    assert result.converted == 1
    assert result.actions_block is not None
    assert 'setConcentration("@cell:M_S()", "2")' in result.actions_block
    assert 'setParameter("k", "4")' in result.actions_block
    assert "t_end=>6" in result.actions_block
    assert result.untranslated[0][0].id == "conditional"
    assert "not a simple time threshold" in result.untranslated[0][1]


def test_playground_event_actions_schedule_time_equality_trigger():
    from bionetgen.atomizer.modern import SBMLEvent
    from bionetgen.atomizer.modern.events import (
        EventTranslationContext,
        synthesize_event_actions,
    )

    context = EventTranslationContext(
        resolve_species_pattern=lambda _variable: None,
        resolve_param=lambda _variable: None,
        is_param=lambda variable: variable == "k",
        base_t_end=10,
        base_steps=20,
    )
    result = synthesize_event_actions(
        [SBMLEvent(id="at_time", trigger="time == 2.5", assignments=[("k", "3")])],
        context,
    )

    assert result.converted == 1
    assert not result.untranslated
    assert result.actions_block is not None
    assert 'setParameter("k", "3")' in result.actions_block
    assert "t_end=>2.5" in result.actions_block


def test_playground_event_actions_set_compartment_volume():
    from bionetgen.atomizer.modern import SBMLEvent
    from bionetgen.atomizer.modern.events import (
        EventTranslationContext,
        synthesize_event_actions,
    )

    context = EventTranslationContext(
        resolve_species_pattern=lambda _variable: None,
        resolve_param=lambda _variable: 2,
        is_param=lambda _variable: False,
        is_compartment=lambda variable: variable == "cell",
        base_t_end=10,
        base_steps=20,
    )
    result = synthesize_event_actions(
        [SBMLEvent(id="resize", trigger="time >= 5", assignments=[("cell", "2")])],
        context,
    )

    assert result.converted == 1
    assert result.actions_block is not None
    assert 'setVolume({target=>"cell", value=>2})' in result.actions_block
    assert 'setParameter("__compartment_cell__", "2")' in result.actions_block


def test_playground_event_actions_use_source_half_up_step_rounding():
    from bionetgen.atomizer.modern import SBMLEvent
    from bionetgen.atomizer.modern.events import (
        EventTranslationContext,
        synthesize_event_actions,
    )

    context = EventTranslationContext(
        resolve_species_pattern=lambda _variable: None,
        resolve_param=lambda _variable: None,
        is_param=lambda variable: variable == "k",
        base_t_end=2,
        base_steps=5,
        method="ssa",
    )
    result = synthesize_event_actions(
        [
            SBMLEvent(
                id="half_step",
                trigger="geq(time, 1)",
                assignments=[("k", "3")],
            )
        ],
        context,
    )

    assert result.actions_block is not None
    assert result.actions_block.count("t_end=>1, n_steps=>3") == 1
    assert "t_start=>1, t_end=>2, n_steps=>3" in result.actions_block


def test_playground_event_actions_fold_time_at_trigger_or_execution_time():
    from bionetgen.atomizer.modern import SBMLEvent
    from bionetgen.atomizer.modern.events import (
        EventTranslationContext,
        synthesize_event_actions,
    )

    context = EventTranslationContext(
        resolve_species_pattern=lambda _variable: None,
        resolve_param=lambda _variable: None,
        is_param=lambda variable: variable in {"trigger_value", "execution_value"},
        base_t_end=8,
        base_steps=16,
    )
    result = synthesize_event_actions(
        [
            SBMLEvent(
                id="trigger_time_value",
                trigger="geq(time, 5)",
                delay="time / 5",
                assignments=[("trigger_value", "time + 2")],
            ),
            SBMLEvent(
                id="execution_time_value",
                trigger="geq(time, 5)",
                delay="1",
                use_values_from_trigger_time=False,
                assignments=[("execution_value", "time + 2")],
            ),
        ],
        context,
    )

    assert result.converted == 2
    assert not result.untranslated
    assert result.actions_block is not None
    assert 'setParameter("trigger_value", "7")' in result.actions_block
    assert 'setParameter("execution_value", "8")' in result.actions_block
    assert "continue=>1" in result.actions_block


def test_playground_event_actions_fold_math_functions_of_known_time():
    from bionetgen.atomizer.modern import SBMLEvent
    from bionetgen.atomizer.modern.events import (
        EventTranslationContext,
        synthesize_event_actions,
    )

    result = synthesize_event_actions(
        [
            SBMLEvent(
                id="cosh_at_time",
                trigger="gt(time, 4.5)",
                delay="1",
                assignments=[("p", "cosh(time)")],
            )
        ],
        EventTranslationContext(
            resolve_species_pattern=lambda _variable: None,
            resolve_param=lambda _variable: None,
            is_param=lambda variable: variable == "p",
            base_t_end=10,
            base_steps=20,
        ),
    )

    assert result.converted == 1
    assert result.actions_block is not None
    assert 'setParameter("p", "45.0141201485")' in result.actions_block


def test_playground_event_actions_resolve_static_species_triggers():
    from bionetgen.atomizer.modern import SBMLEvent
    from bionetgen.atomizer.modern.events import (
        EventTranslationContext,
        synthesize_event_actions,
    )

    result = synthesize_event_actions(
        [
            SBMLEvent(
                id="true_at_start",
                trigger="lt(S, 0.1)",
                trigger_initial_value=False,
                assignments=[("dose", "2")],
            ),
            SBMLEvent(
                id="false_forever",
                trigger="gt(S, 1)",
                trigger_initial_value=False,
                assignments=[("dose", "3")],
            ),
        ],
        EventTranslationContext(
            resolve_species_pattern=lambda _variable: None,
            resolve_param=lambda _variable: None,
            resolve_constant=lambda variable: {"S": 0.05}.get(variable),
            is_param=lambda variable: variable == "dose",
            base_t_end=10,
            base_steps=20,
        ),
    )

    assert result.converted == 1
    assert not result.untranslated
    assert result.actions_block is not None
    assert 'setParameter("dose", "2")' in result.actions_block
    assert 'setParameter("dose", "3")' not in result.actions_block


def test_playground_event_actions_solve_positive_scaled_time_triggers():
    from bionetgen.atomizer.modern import SBMLEvent
    from bionetgen.atomizer.modern.events import (
        EventTranslationContext,
        synthesize_event_actions,
    )

    context = EventTranslationContext(
        resolve_species_pattern=lambda _variable: None,
        resolve_param=lambda variable: {"timeconv": 60}.get(variable),
        is_param=lambda variable: variable == "t5",
        is_compile_time_constant=lambda variable: variable == "timeconv",
        base_t_end=240,
        base_steps=24,
    )
    result = synthesize_event_actions(
        [
            SBMLEvent(
                id="scaled_time",
                trigger="gt((time / timeconv), 3)",
                delay="timeconv * (1 / (time / timeconv))",
                assignments=[("t5", "time / timeconv")],
            )
        ],
        context,
    )

    assert result.converted == 1
    assert result.actions_block is not None
    assert "t_end=>200" in result.actions_block
    assert 'setParameter("t5", "3")' in result.actions_block


def test_playground_event_actions_reject_nonpositive_scaled_time_triggers():
    from bionetgen.atomizer.modern import SBMLEvent
    from bionetgen.atomizer.modern.events import (
        EventTranslationContext,
        synthesize_event_actions,
    )

    result = synthesize_event_actions(
        [
            SBMLEvent(
                id="negative_scale",
                trigger="gt((time / scale), 3)",
                assignments=[("k", "1")],
            )
        ],
        EventTranslationContext(
            resolve_species_pattern=lambda _variable: None,
            resolve_param=lambda variable: {"scale": -2}.get(variable),
            is_param=lambda variable: variable == "k",
            is_compile_time_constant=lambda variable: variable == "scale",
        ),
    )

    assert result.converted == 0
    assert result.untranslated
    assert "positive constant" in result.untranslated[0][1]


def test_playground_atomizer_emits_and_executes_event_actions_and_diagnostics_in_bngl(
    tmp_path,
):
    from bionetgen.atomizer.modern import (
        SBMLEvent,
        SBMLParser,
        build_species_composition_table,
        generate_bngl,
        get_molecule_types,
        get_seed_species,
    )

    model = SBMLParser().parse(SBML_FIXTURE)
    model.events = [
        SBMLEvent(
            id="dose",
            trigger="geq(time, 5)",
            assignments=[("A", "3")],
        ),
        SBMLEvent(
            id="state_dependent",
            trigger="geq(A, 2)",
            assignments=[("A", "0")],
        ),
    ]
    sct = build_species_composition_table(model)
    bngl, _ = generate_bngl(
        model, sct, get_molecule_types(sct), get_seed_species(sct, model)
    )

    assert "begin actions" in bngl
    # "A" denotes a concentration (hasOnlySubstanceUnits="false") in a
    # compartment of size 2, so the event assigns the amount 3 * 2 = 6
    # (SBML Level 3 Version 2 Core Sec. 4.6).
    assert 'setConcentration("@cell:M_A()", "6")' in bngl
    assert "Events NOT simulated" in bngl
    assert "state_dependent" in bngl

    cpp = pytest.importorskip("bionetgen._bionetgen_cpp")
    cpp_model = cpp.parse_string(bngl)
    source_path = tmp_path / "event_model.bngl"
    source_path.write_text(bngl, encoding="utf-8")
    cpp.execute(cpp_model, str(source_path))
    assert (tmp_path / "event_model.gdat").exists()


def test_playground_fixed_time_events_are_not_marked_as_dropped():
    from bionetgen.atomizer.modern import (
        SBMLParser,
        build_species_composition_table,
        generate_bngl,
        get_molecule_types,
        get_seed_species,
    )

    source = SBML_FIXTURE.replace(
        "  </model>",
        """    <listOfEvents>
      <event id="dose">
        <trigger><math xmlns="http://www.w3.org/1998/Math/MathML"><apply><geq/><ci>time</ci><cn>5</cn></apply></math></trigger>
        <listOfEventAssignments>
          <eventAssignment variable="A"><math xmlns="http://www.w3.org/1998/Math/MathML"><cn>3</cn></math></eventAssignment>
        </listOfEventAssignments>
      </event>
    </listOfEvents>
  </model>""",
    )
    model = SBMLParser().parse(source)
    sct = build_species_composition_table(model)
    bngl, _ = generate_bngl(
        model, sct, get_molecule_types(sct), get_seed_species(sct, model)
    )

    event_warnings = [
        warning for warning in model.import_warnings if warning.category == "event"
    ]
    assert len(event_warnings) == 1
    assert event_warnings[0].severity == "info"
    assert "lowered to scheduled BNGL actions" in event_warnings[0].message
    assert "Events NOT simulated" not in bngl


def test_playground_fixed_event_folds_uncontrolled_mutable_parameter():
    from bionetgen.atomizer.modern import (
        SBMLEvent,
        SBMLParameter,
        SBMLParser,
        build_species_composition_table,
        generate_bngl,
        get_molecule_types,
        get_seed_species,
    )

    model = SBMLParser().parse(SBML_FIXTURE)
    model.parameters["event_time"] = SBMLParameter(
        id="event_time", value=5, constant=False
    )
    model.parameters["control_time"] = SBMLParameter(
        id="control_time", value=7, constant=False
    )
    model.events = [
        SBMLEvent(
            id="mutable_but_uncontrolled",
            trigger="geq(time, event_time)",
            assignments=[("A", "3")],
        ),
        SBMLEvent(
            id="parameter_controlled_by_event",
            trigger="geq(time, 1)",
            assignments=[("control_time", "2")],
        ),
        SBMLEvent(
            id="controlled_threshold",
            trigger="geq(time, control_time)",
            assignments=[("A", "4")],
        ),
    ]
    sct = build_species_composition_table(model)
    bngl, _ = generate_bngl(
        model, sct, get_molecule_types(sct), get_seed_species(sct, model)
    )

    # "A" denotes a concentration (hasOnlySubstanceUnits="false") in a
    # compartment of size 2, so the event assigns the amount 3 * 2 = 6
    # (SBML Level 3 Version 2 Core Sec. 4.6).
    assert 'setConcentration("@cell:M_A()", "6")' in bngl
    assert "t_end=>5" in bngl
    assert 'setParameter("control_time", "2")' in bngl
    assert "controlled_threshold" in bngl


def test_playground_algebraic_species_participant_becomes_function_not_reaction_state():
    from bionetgen.atomizer.modern import (
        SBMLParser,
        build_species_composition_table,
        generate_bngl,
        get_molecule_types,
        get_seed_species,
    )

    source = SBML_FIXTURE.replace(
        "    <listOfReactions>",
        """    <listOfRules>
      <assignmentRule variable="A"><math xmlns="http://www.w3.org/1998/Math/MathML"><apply><times/><ci>B</ci><cn>2</cn></apply></math></assignmentRule>
    </listOfRules>
    <listOfReactions>""",
    )
    model = SBMLParser().parse(source)
    sct = build_species_composition_table(model)
    bngl, _ = generate_bngl(
        model, sct, get_molecule_types(sct), get_seed_species(sct, model)
    )

    assert "A() =" in bngl
    assert "M_A() ->" not in bngl
    assert "M_A() +" not in bngl
    assert not any(
        warning.category == "speciesAssignmentRule" and warning.severity == "dropped"
        for warning in model.import_warnings
    )
    assert any(
        warning.category == "speciesAssignmentRule"
        and warning.severity == "info"
        and "Deterministic SBML ODE semantics are preserved" in warning.message
        for warning in model.import_warnings
    )


def test_playground_assignment_function_reads_rate_rule_state_as_amount_observable():
    from bionetgen.atomizer.modern.writer import (
        _rewrite_assignment_rule_references,
        bngl_function,
    )

    assert (
        _rewrite_assignment_rule_references(
            "q + p()", {"q", "p"}, rate_rule_variables={"p"}
        )
        == "q() + p_amt"
    )
    assert (
        bngl_function("p()", assignment_rule_variables={"p"}, rate_rule_variables={"p"})
        == "p_amt"
    )


def test_playground_name_standardization_handles_sbml_symbols_and_keywords():
    from bionetgen.atomizer.modern import standardize_name

    assert standardize_name("time") == "time_id"
    assert standardize_name("A+B") == "AplB"
    assert standardize_name("A/B") == "A_B"
    assert standardize_name("αβ") == "ab"
    assert standardize_name("7 days") == "_7_days"


def test_sbml_comp_models_are_flattened_before_atomizer_import(monkeypatch):
    import builtins

    from bionetgen.atomizer.modern import (
        SBMLParser,
        build_species_composition_table,
        generate_bngl,
        get_molecule_types,
        get_seed_species,
    )

    source = """<sbml xmlns="http://www.sbml.org/sbml/level3/version2/core"
          xmlns:comp="http://www.sbml.org/sbml/level3/version1/comp/version1"
          level="3" version="2" comp:required="true">
      <model id="parent">
        <comp:listOfSubmodels>
          <comp:submodel comp:id="child" comp:modelRef="childModel"/>
        </comp:listOfSubmodels>
      </model>
      <comp:listOfModelDefinitions>
        <comp:modelDefinition id="childModel">
          <listOfCompartments>
            <compartment id="cell" size="1" constant="true"/>
          </listOfCompartments>
          <listOfSpecies>
            <species id="A" compartment="cell" initialAmount="2"
                     hasOnlySubstanceUnits="true" boundaryCondition="false"
                     constant="false"/>
          </listOfSpecies>
          <listOfReactions>
            <reaction id="synthesis" reversible="false">
              <listOfProducts>
                <speciesReference species="A" stoichiometry="1" constant="true"/>
              </listOfProducts>
              <kineticLaw>
                <math xmlns="http://www.w3.org/1998/Math/MathML"><cn>3</cn></math>
              </kineticLaw>
            </reaction>
          </listOfReactions>
        </comp:modelDefinition>
      </comp:listOfModelDefinitions>
    </sbml>"""

    original_import = builtins.__import__

    def import_without_libsbml(name, *args, **kwargs):
        if name == "libsbml":
            raise AssertionError("simple inline comp flattening must not call libSBML")
        return original_import(name, *args, **kwargs)

    monkeypatch.setattr(builtins, "__import__", import_without_libsbml)

    model = SBMLParser().parse(source)

    assert list(model.species) == ["child__A"]
    assert list(model.reactions) == ["child__synthesis"]
    assert not any(
        w.get("category") == "package" and "comp" in w.get("message", "")
        for w in model.import_warnings
    )
    assert any(w.get("category") == "compFlattened" for w in model.import_warnings)
    sct = build_species_composition_table(model)
    bngl, _ = generate_bngl(
        model, sct, get_molecule_types(sct), get_seed_species(sct, model)
    )
    assert "child__A()" in bngl
    assert "child__synthesis" in bngl


def test_sbml_comp_external_models_stay_explicit_without_source_path(monkeypatch):
    import builtins

    from bionetgen.atomizer.modern import SBMLParser

    source = """<sbml xmlns="http://www.sbml.org/sbml/level3/version2/core"
          xmlns:comp="http://www.sbml.org/sbml/level3/version1/comp/version1"
          level="3" version="2" comp:required="true">
      <model id="parent">
        <comp:listOfSubmodels>
          <comp:submodel comp:id="child" comp:modelRef="childModel"/>
        </comp:listOfSubmodels>
      </model>
      <comp:listOfExternalModelDefinitions>
        <comp:externalModelDefinition comp:id="childModel" comp:source="child.xml"
                                      comp:modelRef="childModel"/>
      </comp:listOfExternalModelDefinitions>
    </sbml>"""

    original_import = builtins.__import__

    def import_without_libsbml(name, *args, **kwargs):
        if name == "libsbml":
            raise AssertionError("source-path diagnostics must not need libSBML")
        return original_import(name, *args, **kwargs)

    monkeypatch.setattr(builtins, "__import__", import_without_libsbml)

    model = SBMLParser().parse(source)

    assert not model.species
    assert any(
        warning.get("category") == "compFlattening"
        and "source-relative resolver" in warning.get("message", "")
        for warning in model.import_warnings
    )


def test_sbml_comp_external_models_flatten_with_source_path(tmp_path, monkeypatch):
    import builtins

    from bionetgen.atomizer.modern import Atomizer, SBMLParser

    parent_path = tmp_path / "parent.xml"
    child_path = tmp_path / "child.xml"
    child_path.write_text("""<sbml xmlns="http://www.sbml.org/sbml/level3/version2/core"
            level="3" version="2">
          <model id="childModel">
            <listOfCompartments><compartment id="cell" size="1" constant="true"/></listOfCompartments>
            <listOfSpecies>
              <species id="A" compartment="cell" initialAmount="2"
                       hasOnlySubstanceUnits="true" boundaryCondition="false"
                       constant="false"/>
            </listOfSpecies>
            <listOfReactions>
              <reaction id="synthesis" reversible="false">
                <listOfProducts>
                  <speciesReference species="A" stoichiometry="1" constant="true"/>
                </listOfProducts>
                <kineticLaw>
                  <math xmlns="http://www.w3.org/1998/Math/MathML"><cn>3</cn></math>
                </kineticLaw>
              </reaction>
            </listOfReactions>
          </model>
        </sbml>""")
    parent = """<sbml xmlns="http://www.sbml.org/sbml/level3/version2/core"
        xmlns:comp="http://www.sbml.org/sbml/level3/version1/comp/version1"
        level="3" version="2" comp:required="true">
      <model id="parent">
        <comp:listOfSubmodels>
          <comp:submodel comp:id="child" comp:modelRef="childModel"/>
        </comp:listOfSubmodels>
      </model>
      <comp:listOfExternalModelDefinitions>
        <comp:externalModelDefinition comp:id="childModel" comp:source="child.xml"
                                      comp:modelRef="childModel"/>
      </comp:listOfExternalModelDefinitions>
    </sbml>"""
    parent_path.write_text(parent)

    original_import = builtins.__import__

    def import_without_libsbml(name, *args, **kwargs):
        if name == "libsbml":
            raise AssertionError("simple external comp flattening must not use libSBML")
        return original_import(name, *args, **kwargs)

    monkeypatch.setattr(builtins, "__import__", import_without_libsbml)

    model = SBMLParser().parse(parent, source_path=parent_path)

    assert list(model.species) == ["child__A"], model.import_warnings
    assert list(model.reactions) == ["child__synthesis"]
    assert any(w.get("category") == "compFlattened" for w in model.import_warnings)

    atomized = Atomizer(quiet_mode=True).atomize(parent, source_path=parent_path)
    assert atomized.success
    assert "child__A()" in atomized.bngl


def test_sbml_comp_external_source_cannot_escape_source_directory(
    tmp_path, monkeypatch
):
    import builtins

    from bionetgen.atomizer.modern import SBMLParser

    model_dir = tmp_path / "models"
    model_dir.mkdir()
    parent_path = model_dir / "parent.xml"
    (tmp_path / "child.xml").write_text(
        """<sbml xmlns="http://www.sbml.org/sbml/level3/version2/core"
            level="3" version="2"><model id="childModel"/></sbml>"""
    )
    parent = """<sbml xmlns="http://www.sbml.org/sbml/level3/version2/core"
        xmlns:comp="http://www.sbml.org/sbml/level3/version1/comp/version1"
        level="3" version="2" comp:required="true">
      <model id="parent">
        <comp:listOfSubmodels>
          <comp:submodel comp:id="child" comp:modelRef="childModel"/>
        </comp:listOfSubmodels>
      </model>
      <comp:listOfExternalModelDefinitions>
        <comp:externalModelDefinition comp:id="childModel" comp:source="../child.xml"
                                      comp:modelRef="childModel"/>
      </comp:listOfExternalModelDefinitions>
    </sbml>"""
    parent_path.write_text(parent)

    original_import = builtins.__import__

    def import_without_libsbml(name, *args, **kwargs):
        if name == "libsbml":
            raise AssertionError("path escape checks must not need libSBML")
        return original_import(name, *args, **kwargs)

    monkeypatch.setattr(builtins, "__import__", import_without_libsbml)

    model = SBMLParser().parse(parent, source_path=parent_path)

    assert not model.species
    assert any(
        warning.get("category") == "compFlattening"
        and "outside the source directory" in warning.get("message", "")
        for warning in model.import_warnings
    )


def test_sbml_mathml_implies_lowers_to_bngl_conditional():
    import xml.etree.ElementTree as ET

    from bionetgen.atomizer.modern.parser import _mathml_to_formula

    math = ET.fromstring("""<math xmlns="http://www.w3.org/1998/Math/MathML">
      <apply><implies/><apply><gt/><ci>a</ci><cn>0</cn></apply>
        <apply><gt/><ci>b</ci><cn>0</cn></apply></apply>
    </math>""")

    formula = _mathml_to_formula(math)

    assert formula.startswith("if(")
    assert formula.endswith(", 1)")


def test_playground_parser_scales_declared_units_and_records_audit_warning():
    from bionetgen.atomizer.modern import (
        SBMLParser,
        build_species_composition_table,
        get_seed_species,
    )

    sbml = """<?xml version="1.0"?>
    <sbml xmlns="http://www.sbml.org/sbml/level3/version1/core" level="3" version="1">
      <model id="units" substanceUnits="mmol" volumeUnits="litre">
        <listOfUnitDefinitions>
          <unitDefinition id="mmol"><listOfUnits>
            <unit kind="mole" scale="-3" exponent="1" multiplier="1"/>
          </listOfUnits></unitDefinition>
        </listOfUnitDefinitions>
        <listOfCompartments>
          <compartment id="cell" spatialDimensions="3" size="2" units="litre"/>
        </listOfCompartments>
        <listOfSpecies>
          <species id="A" name="A" compartment="cell" substanceUnits="mmol"
                   initialAmount="3"/>
          <species id="C" name="C" compartment="cell" substanceUnits="mmol"
                   initialConcentration="2"/>
        </listOfSpecies>
        <listOfParameters>
          <parameter id="k" value="4" units="mmol"/>
        </listOfParameters>
      </model>
    </sbml>
    """

    model = SBMLParser().parse(sbml)

    assert model.substance_units == "mmol"
    assert model.volume_units == "litre"
    assert model.parameters["k"].value == pytest.approx(0.004)
    assert model.species["A"].initial_amount == pytest.approx(0.003)
    assert model.species["C"].initial_concentration == pytest.approx(0.002)
    assert model.compartments["cell"].size == pytest.approx(2)
    assert any(w["category"] == "units" for w in model.import_warnings)

    sct = build_species_composition_table(model)
    seeds = {seed.sbml_id: seed.concentration for seed in get_seed_species(sct, model)}
    assert seeds["C"] == "(0.002 * __Avogadro__ * __compartment_cell__)"


def test_playground_parser_extracts_canonical_sbml_multi_as_comment_only():
    from bionetgen.atomizer.modern import (
        SBMLParser,
        build_species_composition_table,
        generate_bngl,
        get_molecule_types,
        get_seed_species,
    )

    sbml = """<?xml version="1.0"?>
    <sbml xmlns="http://www.sbml.org/sbml/level3/version1/core"
          xmlns:multi="http://www.sbml.org/sbml/level3/version1/multi/version1"
          level="3" version="1">
      <model id="multi_fixture">
        <listOfCompartments><compartment id="cell" size="1"/></listOfCompartments>
        <listOfSpecies>
          <species id="AB" name="AB" compartment="cell" multi:speciesType="ABType"
                   initialAmount="1"/>
        </listOfSpecies>
        <multi:listOfSpeciesTypes>
          <multi:bindingSiteSpeciesType id="bindSite" name="bind"/>
          <multi:bindingSiteSpeciesType id="bindSite2" name="bind"/>
          <multi:speciesType id="AType" name="A">
            <multi:listOfSpeciesTypeInstances>
              <multi:speciesTypeInstance id="bind1" speciesType="bindSite" name="bind"/>
            </multi:listOfSpeciesTypeInstances>
          </multi:speciesType>
          <multi:speciesType id="AType2" name="A">
            <multi:listOfSpeciesTypeInstances>
              <multi:speciesTypeInstance id="bind2" speciesType="bindSite2" name="bind"/>
            </multi:listOfSpeciesTypeInstances>
          </multi:speciesType>
          <multi:speciesType id="ABType" name="ABComplex">
            <multi:listOfSpeciesTypeInstances>
              <multi:speciesTypeInstance id="A1" speciesType="AType"/>
              <multi:speciesTypeInstance id="A2" speciesType="AType2"/>
            </multi:listOfSpeciesTypeInstances>
            <multi:listOfSpeciesTypeComponentIndexes>
              <multi:speciesTypeComponentIndex id="bind1_1" component="bind1" identifyingParent="A1"/>
              <multi:speciesTypeComponentIndex id="bind1_2" component="bind2" identifyingParent="A2"/>
            </multi:listOfSpeciesTypeComponentIndexes>
            <multi:listOfInSpeciesTypeBonds>
              <multi:inSpeciesTypeBond bindingSite1="bind1_1" bindingSite2="bind1_2"/>
            </multi:listOfInSpeciesTypeBonds>
          </multi:speciesType>
        </multi:listOfSpeciesTypes>
      </model>
    </sbml>
    """

    model = SBMLParser().parse(sbml)

    assert model.multi_molecule_types == ["A(bind)"]
    assert model.multi_complex_patterns == ["A(bind!1).A(bind!1)"]
    assert model.multi_seed_patterns == ["AB: A(bind!1).A(bind!1)"]
    assert any(w["category"] == "package:multi" for w in model.import_warnings)

    sct = build_species_composition_table(model)
    bngl, _ = generate_bngl(
        model, sct, get_molecule_types(sct), get_seed_species(sct, model)
    )
    assert "#     A(bind)" in bngl
    assert "#     A(bind!1).A(bind!1)" in bngl
    assert "#     AB: A(bind!1).A(bind!1)" in bngl
    assert "not yet fed into the simulated network" in bngl


def test_playground_writer_applies_uniform_sbml_conversion_factor_to_flux():
    from bionetgen.atomizer.modern import (
        SBMLModel,
        SBMLParameter,
        SBMLReaction,
        SBMLSpecies,
        SBMLSpeciesReference,
        build_species_composition_table,
        generate_bngl,
        get_molecule_types,
        get_seed_species,
    )

    model = SBMLModel(
        id="conversion",
        name="conversion",
        species=OrderedDict(
            [
                ("A", SBMLSpecies(id="A", name="A", initial_amount=4)),
                ("P", SBMLSpecies(id="P", name="P")),
            ]
        ),
        parameters=OrderedDict([("cf", SBMLParameter(id="cf", value=2))]),
        reactions=OrderedDict(
            [
                (
                    "r",
                    SBMLReaction(
                        id="r",
                        reactants=[SBMLSpeciesReference("A")],
                        products=[SBMLSpeciesReference("P")],
                        kinetic_law={
                            "math": "k*A",
                            "mathML": "",
                            "localParameters": [],
                        },
                    ),
                )
            ]
        ),
        conversion_factor="cf",
    )

    sct = build_species_composition_table(model)
    bngl, _ = generate_bngl(
        model, sct, get_molecule_types(sct), get_seed_species(sct, model)
    )

    assert "cf 2" in bngl
    assert "2 * (k)" in bngl


def test_playground_writer_reports_mixed_sbml_conversion_factors():
    from bionetgen.atomizer.modern import (
        SBMLModel,
        SBMLParameter,
        SBMLReaction,
        SBMLSpecies,
        SBMLSpeciesReference,
        build_species_composition_table,
        generate_bngl,
        get_molecule_types,
        get_seed_species,
    )

    model = SBMLModel(
        id="mixed_conversion",
        species=OrderedDict(
            [
                ("A", SBMLSpecies(id="A", name="A", conversion_factor="cf_a")),
                ("P", SBMLSpecies(id="P", name="P", conversion_factor="cf_p")),
            ]
        ),
        parameters=OrderedDict(
            [
                ("cf_a", SBMLParameter(id="cf_a", value=2)),
                ("cf_p", SBMLParameter(id="cf_p", value=3)),
            ]
        ),
        reactions=OrderedDict(
            [
                (
                    "r",
                    SBMLReaction(
                        id="r",
                        reactants=[SBMLSpeciesReference("A")],
                        products=[SBMLSpeciesReference("P")],
                        kinetic_law={"math": "k*A", "localParameters": []},
                    ),
                )
            ]
        ),
    )

    sct = build_species_composition_table(model)
    bngl, _ = generate_bngl(
        model, sct, get_molecule_types(sct), get_seed_species(sct, model)
    )

    assert "2 * (k)" not in bngl
    assert any(w["category"] == "conversionFactor" for w in model.import_warnings)
    assert "differing conversionFactors" in bngl


def test_playground_writer_synthesizes_source_sink_rules_for_species_rate_rule():
    from bionetgen.atomizer.modern import (
        SBMLModel,
        SBMLParameter,
        SBMLRule,
        SBMLSpecies,
        build_species_composition_table,
        generate_bngl,
        get_molecule_types,
        get_seed_species,
    )

    model = SBMLModel(
        id="rate_rule",
        species=OrderedDict([("A", SBMLSpecies(id="A", name="A", initial_amount=1))]),
        parameters=OrderedDict([("k", SBMLParameter(id="k", value=0.5))]),
        rules=[SBMLRule(type="rate", variable="A", math="-k*A")],
    )

    sct = build_species_composition_table(model)
    bngl, _ = generate_bngl(
        model, sct, get_molecule_types(sct), get_seed_species(sct, model)
    )

    assert "__rate_rule__A()" in bngl
    assert "__rate_rule_pos__A()" in bngl
    assert "__rate_rule_neg__A()" in bngl
    assert "__rate_rule_A: 0 -> M_A() __rate_rule__A() TotalRate" in bngl
    cpp = pytest.importorskip("bionetgen._bionetgen_cpp")
    cpp.parse_string(bngl)


def test_playground_writer_keeps_boundary_species_with_rate_rules_dynamic():
    from bionetgen.atomizer.modern import (
        SBMLModel,
        SBMLRule,
        SBMLSpecies,
        build_species_composition_table,
        generate_bngl,
        get_molecule_types,
        get_seed_species,
    )

    model = SBMLModel(
        id="boundary_rate_rule",
        species=OrderedDict(
            [
                (
                    "A",
                    SBMLSpecies(
                        id="A",
                        name="A",
                        initial_amount=1,
                        boundary_condition=True,
                        constant=False,
                    ),
                )
            ]
        ),
        rules=[SBMLRule(type="rate", variable="A", math="1")],
    )

    sct = build_species_composition_table(model)
    bngl, _ = generate_bngl(
        model, sct, get_molecule_types(sct), get_seed_species(sct, model)
    )

    assert "M_A() 1" in bngl
    assert "$M_A()" not in bngl
    cpp = pytest.importorskip("bionetgen._bionetgen_cpp")
    cpp.parse_string(bngl)


def test_playground_writer_materializes_non_species_rate_rule_targets():
    from bionetgen.atomizer.modern import (
        SBMLCompartment,
        SBMLModel,
        SBMLParameter,
        SBMLRule,
        build_species_composition_table,
        generate_bngl,
        get_molecule_types,
        get_seed_species,
    )
    from bionetgen.atomizer.modern.helpers import logger

    model = SBMLModel(
        id="synthetic_rate_rule",
        compartments=OrderedDict(
            [("cell", SBMLCompartment(id="cell", size=2, spatial_dimensions=3))]
        ),
        parameters=OrderedDict(
            [
                ("X", SBMLParameter(id="X", value=3)),
                ("k", SBMLParameter(id="k", value=0.5)),
            ]
        ),
        rules=[SBMLRule(type="rate", variable="X", math="-k*X")],
    )

    sct = build_species_composition_table(model)
    logger.clear()
    logger.setLevel("INFO")
    logger.setQuietMode(True)
    try:
        bngl, _ = generate_bngl(
            model, sct, get_molecule_types(sct), get_seed_species(sct, model)
        )
        messages = logger.getMessagesByLevel("INFO")
    finally:
        logger.clear()
        logger.setLevel("WARNING")
        logger.setQuietMode(False)

    pattern = "M___rate_rule_state__X"
    assert "M___rate_rule_state__X()" in bngl
    assert f"@cell:{pattern}() 3" in bngl
    assert f"Species X_amt @cell:{pattern}()" in bngl
    assert "__rate_rule__X() = -k*X_amt" in bngl
    assert f"__rate_rule_X: 0 -> {pattern}@cell() __rate_rule__X() TotalRate" in bngl
    assert [(message.code, message.message) for message in messages] == [
        ("BNW012", "Synthesized 1 rate-rule state species")
    ]
    cpp = pytest.importorskip("bionetgen._bionetgen_cpp")
    cpp.parse_string(bngl)


def test_concentration_output_tracks_rate_ruled_compartment_volume():
    from bionetgen import BioNetGenModel
    from bionetgen.atomizer.modern import Atomizer
    import bionetgen._bionetgen_cpp as cpp
    import numpy as np

    xml = """<sbml xmlns="http://www.sbml.org/sbml/level3/version2/core">
      <model id="dynamic_compartment_concentration">
        <listOfCompartments>
          <compartment id="C" size="1" constant="false"/>
        </listOfCompartments>
        <listOfSpecies>
          <species id="S" compartment="C" initialConcentration="2"
                   hasOnlySubstanceUnits="false" constant="false"/>
        </listOfSpecies>
        <listOfRules>
          <rateRule variable="C">
            <math xmlns="http://www.w3.org/1998/Math/MathML">
              <apply><times/><cn>0.5</cn><ci>C</ci></apply>
            </math>
          </rateRule>
        </listOfRules>
      </model>
    </sbml>"""

    atomized = Atomizer(quiet_mode=True, t_end=3, n_steps=30).atomize(xml)

    assert atomized.success, atomized.error
    assert "_c_S() = S / C_amt" in atomized.bngl
    assert "_c_S() = S / __compartment_C__" not in atomized.bngl
    bngl = atomized.bngl.replace(
        "end functions",
        "  SSTSREF_concentration() = _c_S()\nend functions",
        1,
    )
    result = BioNetGenModel(cpp.parse_string(bngl)).simulate(
        method="ode",
        t_start=0,
        t_end=3,
        n_steps=0,
        sample_times=[0, 3],
        rtol=1e-10,
        atol=1e-14,
    )
    expected = 2 * np.exp(-0.5 * result.time)

    assert np.allclose(
        result.functions["SSTSREF_concentration"], expected, rtol=1e-7, atol=1e-12
    )


def test_zero_dimensional_compartment_does_not_default_to_three_dimensions():
    from bionetgen.atomizer.modern.types import (
        SBMLCompartment,
        SBMLModel,
        SBMLReaction,
    )
    from bionetgen.atomizer.modern.writer import _requires_explicit_compartment_flux

    compartments = [
        (SBMLCompartment(id="C", spatial_dimensions=0), True),
        (SBMLCompartment(id="C"), False),
        (SBMLCompartment(id="C", spatial_dimensions=None), False),
    ]
    for compartment, expected in compartments:
        model = SBMLModel(
            id="compartment_dimensions",
            compartments={"C": compartment},
        )
        reaction = SBMLReaction(id="r", compartment="C")

        assert _requires_explicit_compartment_flux(reaction, model) is expected


@pytest.mark.parametrize("spatial_dimensions", [2.5, 3.5])
def test_fractional_spatial_dimension_is_not_truncated_to_supported_geometry(
    spatial_dimensions,
):
    from bionetgen.atomizer.modern.types import (
        SBMLCompartment,
        SBMLModel,
        SBMLReaction,
    )
    from bionetgen.atomizer.modern.writer import _requires_explicit_compartment_flux

    model = SBMLModel(
        id="fractional_compartment_dimensions",
        compartments={
            "C": SBMLCompartment(id="C", spatial_dimensions=spatial_dimensions)
        },
    )
    reaction = SBMLReaction(id="r", compartment="C")

    assert _requires_explicit_compartment_flux(reaction, model) is True


def test_mass_action_flux_tracks_rate_ruled_compartment_volume():
    from bionetgen import BioNetGenModel
    from bionetgen.atomizer.modern import Atomizer
    import bionetgen._bionetgen_cpp as cpp
    import numpy as np

    xml = """<sbml xmlns="http://www.sbml.org/sbml/level3/version2/core">
      <model id="dynamic_compartment_mass_action">
        <listOfCompartments>
          <compartment id="C" size="1" constant="false" spatialDimensions="3"/>
        </listOfCompartments>
        <listOfSpecies>
          <species id="A" compartment="C" initialAmount="1"
                   hasOnlySubstanceUnits="false" constant="false"/>
          <species id="B" compartment="C" initialAmount="2"
                   hasOnlySubstanceUnits="false" constant="false"/>
          <species id="P" compartment="C" initialAmount="0"
                   hasOnlySubstanceUnits="false" constant="false"/>
        </listOfSpecies>
        <listOfParameters><parameter id="k" value="0.75" constant="true"/></listOfParameters>
        <listOfRules>
          <rateRule variable="C">
            <math xmlns="http://www.w3.org/1998/Math/MathML">
              <apply><times/><cn>-0.1</cn><ci>C</ci></apply>
            </math>
          </rateRule>
        </listOfRules>
        <listOfReactions>
          <reaction id="r" reversible="false">
            <listOfReactants><speciesReference species="A"/><speciesReference species="B"/></listOfReactants>
            <listOfProducts><speciesReference species="P"/></listOfProducts>
            <kineticLaw><math xmlns="http://www.w3.org/1998/Math/MathML">
              <apply><times/><ci>C</ci><ci>k</ci><ci>A</ci><ci>B</ci></apply>
            </math></kineticLaw>
          </reaction>
        </listOfReactions>
      </model>
    </sbml>"""

    atomized = Atomizer(quiet_mode=True, t_end=2, n_steps=20).atomize(xml)

    assert atomized.success, atomized.error
    reaction_line = next(
        line for line in atomized.bngl.splitlines() if line.strip().startswith("r:")
    )
    assert "TotalRate" in reaction_line
    assert "C_amt" in reaction_line
    assert "_c_A()" in reaction_line
    assert "_c_B()" in reaction_line
    bngl = atomized.bngl.replace(
        "end functions",
        "  SSTSREF_A() = A_amt\n  SSTSREF_B() = B_amt\nend functions",
        1,
    )
    times = np.asarray([0.0, 0.5, 1.0, 2.0])
    result = BioNetGenModel(cpp.parse_string(bngl)).simulate(
        method="ode",
        t_start=0,
        t_end=2,
        n_steps=0,
        sample_times=times.tolist(),
        rtol=1e-10,
        atol=1e-14,
    )
    transformed_time = np.expm1(0.1 * times) / 0.1
    ratio = 0.5 * np.exp(-0.75 * transformed_time)
    expected_a = ratio / (1.0 - ratio)
    expected_b = expected_a + 1.0

    assert np.allclose(result.functions["SSTSREF_A"], expected_a, rtol=1e-7, atol=1e-11)
    assert np.allclose(result.functions["SSTSREF_B"], expected_b, rtol=1e-7, atol=1e-11)


def test_assignment_rule_compartment_is_used_for_concentration_laws():
    from bionetgen import BioNetGenModel
    from bionetgen.atomizer.modern import Atomizer
    import bionetgen._bionetgen_cpp as cpp
    import numpy as np

    xml = """<sbml xmlns="http://www.sbml.org/sbml/level3/version2/core">
      <model id="assignment_compartment_mass_action">
        <listOfCompartments>
          <compartment id="C" size="5" constant="false" spatialDimensions="3"/>
        </listOfCompartments>
        <listOfSpecies>
          <species id="A" compartment="C" initialAmount="1"
                   hasOnlySubstanceUnits="false" constant="false"/>
          <species id="B" compartment="C" initialAmount="2"
                   hasOnlySubstanceUnits="false" constant="false"/>
          <species id="P" compartment="C" initialAmount="0"
                   hasOnlySubstanceUnits="false" constant="false"/>
        </listOfSpecies>
        <listOfParameters><parameter id="k" value="0.75" constant="true"/></listOfParameters>
        <listOfRules>
          <assignmentRule variable="C">
            <math xmlns="http://www.w3.org/1998/Math/MathML"><cn>1</cn></math>
          </assignmentRule>
        </listOfRules>
        <listOfReactions>
          <reaction id="r" reversible="false">
            <listOfReactants><speciesReference species="A"/><speciesReference species="B"/></listOfReactants>
            <listOfProducts><speciesReference species="P"/></listOfProducts>
            <kineticLaw><math xmlns="http://www.w3.org/1998/Math/MathML">
              <apply><times/><ci>C</ci><ci>k</ci><ci>A</ci><ci>B</ci></apply>
            </math></kineticLaw>
          </reaction>
        </listOfReactions>
      </model>
    </sbml>"""

    atomized = Atomizer(quiet_mode=True, t_end=1, n_steps=10).atomize(xml)

    assert atomized.success, atomized.error
    assert "_c_A() = A / (1)" in atomized.bngl
    assert "_c_B() = B / (1)" in atomized.bngl
    assert "r: @C:M_A() + @C:M_B() -> @C:M_P()" in atomized.bngl
    reaction_line = next(
        line for line in atomized.bngl.splitlines() if line.strip().startswith("r:")
    )
    assert "TotalRate" in reaction_line
    assert "_c_A()" in reaction_line
    assert "_c_B()" in reaction_line
    assert "__compartment_C__" not in reaction_line
    bngl = atomized.bngl.replace(
        "end functions",
        "  SSTSREF_A() = A_amt\n  SSTSREF_B() = B_amt\nend functions",
        1,
    )
    times = np.asarray([0.0, 0.25, 0.5, 1.0])
    result = BioNetGenModel(cpp.parse_string(bngl)).simulate(
        method="ode",
        t_start=0,
        t_end=1,
        n_steps=0,
        sample_times=times.tolist(),
        rtol=1e-10,
        atol=1e-14,
    )
    ratio = 0.5 * np.exp(-0.75 * times)
    expected_a = ratio / (1.0 - ratio)
    expected_b = expected_a + 1.0

    assert np.allclose(result.functions["SSTSREF_A"], expected_a, rtol=1e-7, atol=1e-11)
    assert np.allclose(result.functions["SSTSREF_B"], expected_b, rtol=1e-7, atol=1e-11)


def test_one_dimensional_compartment_flux_keeps_sbml_volume_factor():
    from bionetgen import BioNetGenModel
    from bionetgen.atomizer.modern import Atomizer
    import bionetgen._bionetgen_cpp as cpp
    import numpy as np

    xml = """<sbml xmlns="http://www.sbml.org/sbml/level3/version2/core">
      <model id="one_dimensional_compartment_mass_action">
        <listOfCompartments>
          <compartment id="C" size="4" constant="true" spatialDimensions="1"/>
        </listOfCompartments>
        <listOfSpecies>
          <species id="A" compartment="C" initialAmount="1"
                   hasOnlySubstanceUnits="false" constant="false"/>
          <species id="B" compartment="C" initialAmount="2"
                   hasOnlySubstanceUnits="false" constant="false"/>
          <species id="P" compartment="C" initialAmount="0"
                   hasOnlySubstanceUnits="false" constant="false"/>
        </listOfSpecies>
        <listOfParameters><parameter id="k" value="9" constant="true"/></listOfParameters>
        <listOfReactions>
          <reaction id="r" reversible="false" compartment="C">
            <listOfReactants><speciesReference species="A"/><speciesReference species="B"/></listOfReactants>
            <listOfProducts><speciesReference species="P"/></listOfProducts>
            <kineticLaw><math xmlns="http://www.w3.org/1998/Math/MathML">
              <apply><times/><ci>C</ci><ci>k</ci><ci>A</ci><ci>B</ci></apply>
            </math></kineticLaw>
          </reaction>
        </listOfReactions>
      </model>
    </sbml>"""

    atomized = Atomizer(quiet_mode=True, t_end=0.5, n_steps=5).atomize(xml)

    assert atomized.success, atomized.error
    reaction_line = next(
        line for line in atomized.bngl.splitlines() if line.strip().startswith("r:")
    )
    assert "TotalRate" in reaction_line
    assert "__compartment_C__" in reaction_line
    bngl = atomized.bngl.replace(
        "end functions",
        "  SSTSREF_A() = A_amt\n  SSTSREF_B() = B_amt\nend functions",
        1,
    )
    times = np.asarray([0.0, 0.1, 0.25, 0.5])
    result = BioNetGenModel(cpp.parse_string(bngl)).simulate(
        method="ode",
        t_start=0,
        t_end=0.5,
        n_steps=0,
        sample_times=times.tolist(),
        rtol=1e-10,
        atol=1e-14,
    )
    ratio = 0.5 * np.exp(-(9.0 / 4.0) * times)
    expected_a = ratio / (1.0 - ratio)
    expected_b = expected_a + 1.0

    assert np.allclose(result.functions["SSTSREF_A"], expected_a, rtol=1e-7, atol=1e-11)
    assert np.allclose(result.functions["SSTSREF_B"], expected_b, rtol=1e-7, atol=1e-11)


def test_playground_parser_preserves_l2_rational_stoichiometry():
    from bionetgen.atomizer.modern import SBMLParser

    sbml = """<?xml version="1.0"?>
    <sbml xmlns="http://www.sbml.org/sbml/level2/version1"
          level="2" version="1">
      <model id="rational_stoichiometry">
        <listOfSpecies>
          <species id="A" compartment="cell"/>
          <species id="B" compartment="cell"/>
        </listOfSpecies>
        <listOfReactions>
          <reaction id="rational" reversible="false">
            <listOfReactants>
              <speciesReference species="A" stoichiometry="1" denominator="2"/>
            </listOfReactants>
            <listOfProducts>
              <speciesReference species="B"/>
            </listOfProducts>
            <kineticLaw formula="k"/>
          </reaction>
        </listOfReactions>
      </model>
    </sbml>
    """

    model = SBMLParser().parse(sbml)

    reference = model.reactions["rational"].reactants[0]
    assert reference.stoichiometry == pytest.approx(0.5)


def test_playground_atomizer_preserves_zero_stoichiometry_and_rejects_unsupported_values():
    from bionetgen.atomizer.modern import (
        SBMLParser,
        build_species_composition_table,
        generate_bngl,
        get_molecule_types,
        get_seed_species,
    )

    sbml = """<?xml version="1.0"?>
    <sbml xmlns="http://www.sbml.org/sbml/level3/version1/core" level="3" version="1">
      <model id="stoich">
        <listOfSpecies>
          <species id="A" name="A" initialAmount="1"/>
          <species id="B" name="B"/>
        </listOfSpecies>
        <listOfRules>
          <rateRule variable="largeRef"><math><cn>1</cn></math></rateRule>
        </listOfRules>
        <listOfReactions>
          <reaction id="fractional" name="fractional">
            <listOfReactants><speciesReference species="A" stoichiometry="0.5"/></listOfReactants>
            <listOfProducts><speciesReference species="B"/></listOfProducts>
            <kineticLaw formula="k"/>
          </reaction>
          <reaction id="zero" name="zero">
            <listOfReactants><speciesReference species="A" stoichiometry="0"/></listOfReactants>
            <listOfProducts><speciesReference species="B"/></listOfProducts>
            <kineticLaw formula="k"/>
          </reaction>
          <reaction id="math" name="math">
            <listOfReactants>
              <speciesReference species="A" stoichiometry="2" constant="true">
                <stoichiometryMath><math><cn>2</cn></math></stoichiometryMath>
              </speciesReference>
            </listOfReactants>
            <listOfProducts><speciesReference species="B"/></listOfProducts>
            <kineticLaw formula="k"/>
          </reaction>
          <reaction id="large" name="large">
            <listOfReactants><speciesReference species="A" stoichiometry="101"/></listOfReactants>
            <listOfProducts><speciesReference species="B"/></listOfProducts>
            <kineticLaw formula="k"/>
          </reaction>
          <reaction id="dynamic_large" name="dynamic_large">
            <listOfReactants><speciesReference id="largeRef" species="A" stoichiometry="101" constant="false"/></listOfReactants>
            <listOfProducts><speciesReference species="B"/></listOfProducts>
            <kineticLaw formula="k"/>
          </reaction>
        </listOfReactions>
      </model>
    </sbml>
    """

    model = SBMLParser().parse(sbml)

    assert model.reactions["fractional"].reactants[0].stoichiometry == pytest.approx(
        0.5
    )
    assert model.reactions["zero"].reactants[0].stoichiometry == 0
    assert model.reactions["math"].reactants[0].variable_stoichiometry is False
    assert model.reactions["math"].reactants[0].stoichiometry == pytest.approx(2)
    assert any(w["category"] == "stoichiometry" for w in model.import_warnings)

    sct = build_species_composition_table(model)
    bngl, _ = generate_bngl(
        model, sct, get_molecule_types(sct), get_seed_species(sct, model)
    )
    assert "fractional:" not in bngl
    assert "zero: 0 -> M_B()" in bngl
    assert "math: M_A() + M_A() -> M_B()" in bngl
    assert "large: M_A()" not in bngl
    assert "large" in bngl and "TotalRate" in bngl
    assert "dynamic_large:" not in bngl
    assert "dynamic_large_consume_A" in bngl
    assert "largeRef_amt" in bngl
    assert any(
        warning["category"] == "stoichiometry"
        and warning["severity"] == "info"
        and "time-varying coefficient" in warning["message"]
        for warning in model.import_warnings
    )


def test_playground_parser_folds_static_species_reference_assignment():
    from bionetgen.atomizer.modern import SBMLParser

    xml = """<sbml xmlns="http://www.sbml.org/sbml/level3/version1/core">
      <model id="static_species_reference">
        <listOfCompartments><compartment id="c" size="1"/></listOfCompartments>
        <listOfSpecies><species id="X" compartment="c" initialAmount="0"/></listOfSpecies>
        <listOfParameters><parameter id="k" value="1"/></listOfParameters>
        <listOfInitialAssignments>
          <initialAssignment symbol="Xref">
            <math xmlns="http://www.w3.org/1998/Math/MathML"><cn>3</cn></math>
          </initialAssignment>
        </listOfInitialAssignments>
        <listOfReactions>
          <reaction id="r">
            <listOfProducts>
              <speciesReference id="Xref" species="X" constant="false"/>
            </listOfProducts>
            <kineticLaw><math xmlns="http://www.w3.org/1998/Math/MathML"><ci>k</ci></math></kineticLaw>
          </reaction>
        </listOfReactions>
      </model>
    </sbml>"""

    model = SBMLParser().parse(xml)
    reference = model.reactions["r"].products[0]

    assert reference.stoichiometry == pytest.approx(3)
    assert reference.variable_stoichiometry is False
    assert not any(w["category"] == "stoichiometry" for w in model.import_warnings)


def test_playground_parser_folds_static_user_function_stoichiometry():
    from bionetgen.atomizer.modern import SBMLParser

    xml = """<sbml xmlns="http://www.sbml.org/sbml/level2/version5">
      <model id="static_function_stoichiometry">
        <listOfCompartments><compartment id="c" size="1"/></listOfCompartments>
        <listOfSpecies>
          <species id="A" compartment="c" initialAmount="1"/>
          <species id="B" compartment="c" initialAmount="0"/>
        </listOfSpecies>
        <listOfParameters><parameter id="p" value="1"/></listOfParameters>
        <listOfFunctionDefinitions>
          <functionDefinition id="multiply">
            <math xmlns="http://www.w3.org/1998/Math/MathML">
              <lambda><bvar><ci>x</ci></bvar><bvar><ci>y</ci></bvar>
                <apply><times/><ci>x</ci><ci>y</ci></apply>
              </lambda>
            </math>
          </functionDefinition>
        </listOfFunctionDefinitions>
        <listOfReactions><reaction id="r">
          <listOfReactants><speciesReference species="A"/></listOfReactants>
          <listOfProducts><speciesReference species="B">
            <stoichiometryMath><math xmlns="http://www.w3.org/1998/Math/MathML">
              <apply><ci>multiply</ci><cn>2</cn><ci>p</ci></apply>
            </math></stoichiometryMath>
          </speciesReference></listOfProducts>
          <kineticLaw formula="1"/>
        </reaction></listOfReactions>
      </model>
    </sbml>"""

    reference = SBMLParser().parse(xml).reactions["r"].products[0]
    assert reference.stoichiometry == pytest.approx(2)
    assert reference.variable_stoichiometry is False


def test_cpp_sbml_writer_aggregates_repeated_species_references(tmp_path):
    cpp = pytest.importorskip("bionetgen._bionetgen_cpp")

    model = cpp.parse_string("""begin parameters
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
    R: A() + A() -> B() + B() + B() + B() k TotalRate
end reaction rules
""")
    network = cpp.generate_network(model, max_iter=10)
    output = tmp_path / "stoichiometry.xml"
    cpp.io.write_sbml(model, network, str(output))

    xml = output.read_text()
    assert '<speciesReference species="S1" constant="true" stoichiometry="2"/>' in xml
    assert '<speciesReference species="S2" constant="true" stoichiometry="4"/>' in xml
    assert xml.count('<speciesReference species="S1"') == 1
    assert xml.count('<speciesReference species="S2"') == 1
    assert 'xmlns="http://www.sbml.org/sbml/level3/version2/core"' in xml

    native = cpp.io.read_sbml(str(output))
    assert native["success"] is True
    assert native["species_count"] == network.num_species
    assert native["reaction_count"] == network.num_reactions


def test_cpp_sbml_writer_uses_sbml_arc_trigonometric_names(tmp_path):
    cpp = pytest.importorskip("bionetgen._bionetgen_cpp")
    model = cpp.parse_string("""begin parameters
    x 0.5
end parameters
begin molecule types
    A()
    B()
end molecule types
begin seed species
    A() 1
end seed species
begin reaction rules
    R: A() -> B() asin(x) TotalRate
end reaction rules
""")
    network = cpp.generate_network(model, max_iter=10)
    output = tmp_path / "arc-trigonometry.xml"
    cpp.io.write_sbml(model, network, str(output))

    xml = output.read_text()
    assert "<arcsin/>" in xml
    assert "<asin/>" not in xml
    native = cpp.io.read_sbml(str(output))
    assert native["success"] is True
    assert native["species_count"] == network.num_species
    assert native["reaction_count"] == network.num_reactions


def test_cpp_sbml_writer_roundtrips_opaque_source_metadata_payload(tmp_path):
    cpp = pytest.importorskip("bionetgen._bionetgen_cpp")
    from bionetgen.atomizer.modern import SBMLParser

    model = cpp.parse_string("""begin parameters
    k 1
end parameters
begin molecule types
    A()
end molecule types
begin seed species
    A() 1
end seed species
begin observables
    Molecules A A()
end observables
""")
    network = cpp.generate_network(model, max_iter=10)
    payload = '{"schemaVersion":1,"model":{"metaid":"meta_model"}}'
    output = tmp_path / "metadata.xml"
    cpp.io.write_sbml(model, network, str(output), source_metadata=payload)

    xml = output.read_text()
    assert "bng:sourceMetadata" in xml
    assert 'encoding="base64"' in xml
    parsed = SBMLParser().parse(xml)
    assert parsed.source_metadata_payload == payload


def test_atomizer_uses_species_level_compartment_prefixes_in_reactions():
    cpp = pytest.importorskip("bionetgen._bionetgen_cpp")
    sbml = """<?xml version="1.0"?>
<sbml xmlns="http://www.sbml.org/sbml/level3/version1/core" level="3" version="1">
  <model id="compartment_transport">
    <listOfCompartments>
      <compartment id="cytoplasm" spatialDimensions="3" size="1" constant="true"/>
      <compartment id="extracellular" spatialDimensions="3" size="1" constant="true"/>
    </listOfCompartments>
    <listOfSpecies>
      <species id="A" compartment="cytoplasm" initialAmount="2"/>
      <species id="B" compartment="cytoplasm" initialAmount="0"/>
      <species id="C" compartment="extracellular" initialAmount="0"/>
    </listOfSpecies>
    <listOfReactions>
      <reaction id="r" reversible="false">
        <listOfReactants><speciesReference species="A"/></listOfReactants>
        <listOfProducts>
          <speciesReference species="B"/>
          <speciesReference species="C"/>
        </listOfProducts>
        <kineticLaw formula="1"/>
      </reaction>
    </listOfReactions>
  </model>
</sbml>
"""
    from bionetgen.atomizer.modern import Atomizer

    result = Atomizer(atomize=False, quiet_mode=True).atomize(sbml)
    assert result.success
    reaction = next(
        line for line in result.bngl.splitlines() if line.strip().startswith("r:")
    )
    assert "@cytoplasm:M_A()" in reaction
    assert "@cytoplasm:M_B()" in reaction
    assert "@extracellular:M_C()" in reaction
    model = cpp.parse_string(result.bngl)
    network = cpp.generate_network(model, max_iter=10)
    assert network.num_species == 3


def test_atomizer_preserves_empty_sbml_reactions_as_zero_effect_rules(tmp_path):
    cpp = pytest.importorskip("bionetgen._bionetgen_cpp")
    from bionetgen.atomizer.modern import Atomizer, SBMLParser

    sbml = """<?xml version="1.0"?>
<sbml xmlns="http://www.sbml.org/sbml/level3/version2/core" level="3" version="2">
  <model id="empty_reaction">
    <listOfCompartments><compartment id="cell" size="1" constant="true"/></listOfCompartments>
    <listOfSpecies><species id="S" compartment="cell" initialAmount="2" hasOnlySubstanceUnits="true"/></listOfSpecies>
    <listOfParameters><parameter id="k" value="2" constant="true"/></listOfParameters>
    <listOfReactions>
      <reaction id="noop" reversible="false">
        <kineticLaw><math xmlns="http://www.w3.org/1998/Math/MathML"><ci>k</ci></math></kineticLaw>
      </reaction>
    </listOfReactions>
  </model>
</sbml>"""

    result = Atomizer(atomize=False, quiet_mode=True).atomize(sbml)
    assert result.success
    assert "0 -> 0" in result.bngl
    parsed = SBMLParser().parse(sbml)
    assert not any(
        warning["category"] == "reactionParticipants"
        for warning in parsed.import_warnings
    )

    model = cpp.parse_string(result.bngl)
    network = cpp.generate_network(model, max_iter=10)
    output = tmp_path / "empty-reaction.xml"
    cpp.io.write_sbml(model, network, str(output))
    written = output.read_text()
    assert '<reaction id="R1" reversible="false">' in written
    assert "<listOfReactants>" not in written
    assert "<listOfProducts>" not in written
    assert not any(
        warning.category == "reactionParticipants"
        for warning in SBMLParser().parse(written).import_warnings
    )


def test_parser_does_not_drop_empty_declared_dynamic_packages():
    from bionetgen.atomizer.modern import SBMLParser
    from bionetgen.atomizer.modern.parser import _flatten_comp_package

    sbml = """<?xml version="1.0"?>
<sbml xmlns="http://www.sbml.org/sbml/level3/version2/core"
      xmlns:comp="http://www.sbml.org/sbml/level3/version1/comp/version1"
      level="3" version="2" comp:required="true">
  <model id="empty_comp_package">
    <listOfCompartments><compartment id="cell" size="1" constant="true"/></listOfCompartments>
    <listOfSpecies><species id="S" compartment="cell" initialAmount="1" hasOnlySubstanceUnits="true"/></listOfSpecies>
  </model>
</sbml>"""

    flattened, failure = _flatten_comp_package(sbml)
    assert flattened == sbml
    assert failure is None
    warnings = SBMLParser().parse(sbml).import_warnings
    package_warning = next(
        warning for warning in warnings if warning["category"] == "package:comp"
    )
    assert package_warning["severity"] == "info"
    assert "core kinetic model is unaffected" in package_warning["message"]


def test_initial_assignment_seed_parenthesizes_concentration_before_volume():
    """A subtraction in an initial assignment must be scaled as a whole."""
    from bionetgen.atomizer.modern import Atomizer

    model = """<sbml xmlns="http://www.sbml.org/sbml/level3/version2/core">
      <model id="paren_seed">
        <listOfCompartments>
          <compartment id="C" size="2" constant="true"/>
        </listOfCompartments>
        <listOfSpecies>
          <species id="S" compartment="C" initialConcentration="0"
                   hasOnlySubstanceUnits="false" boundaryCondition="false" constant="false"/>
        </listOfSpecies>
        <listOfParameters>
          <parameter id="a" value="10" constant="true"/>
          <parameter id="b" value="3" constant="true"/>
        </listOfParameters>
        <listOfInitialAssignments>
          <initialAssignment symbol="S">
            <math xmlns="http://www.w3.org/1998/Math/MathML">
              <apply><minus/><ci> a </ci><ci> b </ci></apply>
            </math>
          </initialAssignment>
        </listOfInitialAssignments>
      </model>
    </sbml>"""
    result = Atomizer(atomize=False, quiet_mode=True).atomize(model)
    assert result.success, result.error
    assert "@C:M_S() 14" in result.bngl, result.bngl[:400]


def test_scientific_notation_seed_amount_is_not_trimmed():
    """Trailing-zero trimming must not corrupt a scientific-notation exponent."""
    from bionetgen.atomizer.modern import Atomizer

    model = """<sbml xmlns="http://www.sbml.org/sbml/level3/version2/core">
      <model id="sci_seed">
        <listOfCompartments>
          <compartment id="C" size="1" constant="true"/>
        </listOfCompartments>
        <listOfSpecies>
          <species id="S" compartment="C" initialAmount="3.534e-10"
                   hasOnlySubstanceUnits="true" boundaryCondition="false" constant="false"/>
        </listOfSpecies>
      </model>
    </sbml>"""
    result = Atomizer(atomize=False, quiet_mode=True).atomize(model)
    assert result.success, result.error
    assert "@C:M_S() 3.534e-10" in result.bngl, result.bngl[:500]


def test_negative_state_dependent_flux_is_not_folded_to_constant_source():
    """A negative flux -n*S must keep its S dependence, not become a source n.

    Folding -n*S by dividing out the reactant gives a negative constant.  The
    old writer reversed the reaction sides and emitted the magnitude as a
    state-independent source, so S grew linearly instead of staying at zero.
    """
    from bionetgen.atomizer.modern import Atomizer

    model = """<sbml xmlns="http://www.sbml.org/sbml/level3/version2/core">
      <model id="neg_flux">
        <listOfCompartments>
          <compartment id="C" size="1" constant="true"/>
        </listOfCompartments>
        <listOfParameters>
          <parameter id="n" value="0.277" constant="true"/>
        </listOfParameters>
        <listOfSpecies>
          <species id="S" compartment="C" initialAmount="0"
                   hasOnlySubstanceUnits="true" boundaryCondition="false" constant="false"/>
        </listOfSpecies>
        <listOfReactions>
          <reaction id="decay" reversible="false">
            <listOfReactants><speciesReference species="S" stoichiometry="1"/></listOfReactants>
            <kineticLaw>
              <math xmlns="http://www.w3.org/1998/Math/MathML">
                <apply><times/><apply><minus/><ci> n </ci></apply><ci> S </ci></apply>
              </math>
            </kineticLaw>
          </reaction>
        </listOfReactions>
      </model>
    </sbml>"""
    result = Atomizer(atomize=False, quiet_mode=True).atomize(model)
    assert result.success, result.error
    assert "0 -> @C:M_S() 0.277" not in result.bngl, result.bngl[:800]
    assert "_c_S()" in result.bngl, result.bngl[:800]


def test_species_names_colliding_after_m_prefix_are_distinct_pools():
    """Species "C" and "M_C" must not collapse into one M_C() pool.

    The writer prefixes "M_" to names lacking it, so both source species map
    to the BNGL molecule M_C(). Detect that collision using written names and
    give each species its own molecule type with a state discriminator.
    """
    from bionetgen.atomizer.modern import Atomizer

    model = """<sbml xmlns="http://www.sbml.org/sbml/level3/version2/core">
      <model id="m_prefix_collision">
        <listOfCompartments>
          <compartment id="C" size="1" constant="true"/>
        </listOfCompartments>
        <listOfSpecies>
          <species id="M_C" compartment="C" initialAmount="1"
                   hasOnlySubstanceUnits="true" boundaryCondition="false" constant="false"/>
          <species id="C" compartment="C" initialAmount="2"
                   hasOnlySubstanceUnits="true" boundaryCondition="false" constant="false"/>
        </listOfSpecies>
      </model>
    </sbml>"""
    result = Atomizer(atomize=False, quiet_mode=True).atomize(model)
    assert result.success, result.error
    assert "M_C__M_C(__sp~M_C)" in result.bngl, result.bngl[:800]
    assert "M_C__C(__sp~C)" in result.bngl, result.bngl[:800]


def test_disambiguate_colliding_species_keeps_shared_molecule_name():
    """Colliding species with identical raw molecule names keep that molecule name."""
    from bionetgen.atomizer.modern import Atomizer

    model = """<sbml xmlns="http://www.sbml.org/sbml/level3/version2/core" level="3" version="2">
      <model id="shared_molecule_collision">
        <listOfCompartments>
          <compartment id="c" spatialDimensions="3" size="1" constant="true"/>
        </listOfCompartments>
        <listOfSpecies>
          <species id="A" name="A" compartment="c" initialAmount="10"
                   hasOnlySubstanceUnits="true" constant="false"/>
          <species id="AP" name="A-P" compartment="c" initialAmount="4"
                   hasOnlySubstanceUnits="true" constant="false" sboTerm="SBO:0000216"/>
          <species id="A0" name="A0" compartment="c" initialAmount="1"
                   hasOnlySubstanceUnits="true" constant="false" sboTerm="SBO:0000330"/>
        </listOfSpecies>
        <listOfParameters>
          <parameter id="kcat" value="0.1" constant="true"/>
          <parameter id="kdp" value="0.05" constant="true"/>
        </listOfParameters>
        <listOfReactions>
          <reaction id="phos" reversible="false">
            <listOfReactants><speciesReference species="A"/></listOfReactants>
            <listOfProducts><speciesReference species="AP"/></listOfProducts>
            <kineticLaw>
              <math xmlns="http://www.w3.org/1998/Math/MathML">
                <apply><times/><ci>kcat</ci><ci>A</ci></apply>
              </math>
            </kineticLaw>
          </reaction>
          <reaction id="dephos" reversible="false">
            <listOfReactants><speciesReference species="AP"/></listOfReactants>
            <listOfProducts><speciesReference species="A0"/></listOfProducts>
            <kineticLaw>
              <math xmlns="http://www.w3.org/1998/Math/MathML">
                <apply><times/><ci>kdp</ci><ci>AP</ci></apply>
              </math>
            </kineticLaw>
          </reaction>
        </listOfReactions>
      </model>
    </sbml>"""
    result = Atomizer(atomize=True, quiet_mode=True).atomize(model)
    assert result.success, result.error
    assert result.structural_inference is not None
    assert result.structural_inference["species"]["A0"]["molecules"] == ["A"]
    assert "A__A0" not in result.bngl


def test_volume_inside_membrane_compartment_parent_is_preserved():
    """A volume enclosed by a 2D membrane must declare that parent in BNGL.

    Dropping the volume->surface parent breaks cross-compartment interaction
    topology, so the C++ network generator rejects otherwise valid binding
    rules between the membrane and the enclosed volume.
    """
    from bionetgen.atomizer.modern import Atomizer

    model = """<sbml xmlns="http://www.sbml.org/sbml/level3/version2/core">
      <model id="nested_compartments">
        <listOfCompartments>
          <compartment id="cyto" size="1" constant="true" spatialDimensions="3" outside="membrane"/>
          <compartment id="extra" size="1" constant="true" spatialDimensions="3"/>
          <compartment id="membrane" size="1" constant="true" spatialDimensions="2" outside="extra"/>
        </listOfCompartments>
        <listOfSpecies>
          <species id="A" compartment="cyto" initialAmount="1"
                   hasOnlySubstanceUnits="true" boundaryCondition="false" constant="false"/>
          <species id="B" compartment="membrane" initialAmount="1"
                   hasOnlySubstanceUnits="true" boundaryCondition="false" constant="false"/>
        </listOfSpecies>
      </model>
    </sbml>"""
    result = Atomizer(atomize=False, quiet_mode=True).atomize(model)
    assert result.success, result.error
    assert "cyto 3 1 membrane" in result.bngl, result.bngl[:600]


def test_tiny_fractional_stoichiometry_is_not_dropped():
    """A nonzero stoichiometry that rounds to zero must be flux-lowered.

    With stoichiometry 1.666e-18 and a flux of ~1e17, the product is a
    meaningful derivative. Rounding the coefficient to an integer count of
    zero (or filtering |coefficient| <= 1e-12) silently drops the reaction.
    """
    from bionetgen.atomizer.modern import Atomizer

    model = """<sbml xmlns="http://www.sbml.org/sbml/level3/version2/core">
      <model id="tiny_stoich">
        <listOfCompartments>
          <compartment id="C" size="1" constant="true"/>
        </listOfCompartments>
        <listOfParameters>
          <parameter id="NA" value="602200000000" constant="true"/>
        </listOfParameters>
        <listOfSpecies>
          <species id="S" compartment="C" initialAmount="0.48"
                   hasOnlySubstanceUnits="true" boundaryCondition="false" constant="false"/>
        </listOfSpecies>
        <listOfReactions>
          <reaction id="tiny" reversible="false">
            <listOfReactants>
              <speciesReference species="S" stoichiometry="1.666111296e-18"/>
            </listOfReactants>
            <kineticLaw>
              <math xmlns="http://www.w3.org/1998/Math/MathML">
                <apply><times/><ci> S </ci><ci> NA </ci></apply>
              </math>
            </kineticLaw>
          </reaction>
        </listOfReactions>
      </model>
    </sbml>"""
    result = Atomizer(atomize=False, quiet_mode=True).atomize(model)
    assert result.success, result.error
    assert "tiny_consume_S" in result.bngl, result.bngl[:800]


def test_initial_assignment_reads_rate_ruled_compartment_initial_size():
    """An initial assignment reading a rate-ruled compartment folds at t=0.

    A rate rule governs the compartment's derivative, not its initial value.
    The declared size is still the compartment's value at t=0, so a parameter
    initial assignment reading it must fold to that constant rather than
    becoming a live function that tracks the compartment over time.
    """
    from bionetgen.atomizer.modern import Atomizer

    model = """<sbml xmlns="http://www.sbml.org/sbml/level3/version2/core">
      <model id="rate_ruled_compartment_initial">
        <listOfCompartments>
          <compartment id="C" size="0.0237" constant="false"/>
        </listOfCompartments>
        <listOfParameters>
          <parameter id="rate" value="0.001" constant="true"/>
          <parameter id="snapshot" value="0" constant="true"/>
        </listOfParameters>
        <listOfSpecies>
          <species id="S" compartment="C" initialAmount="1"
                   hasOnlySubstanceUnits="true" boundaryCondition="false" constant="false"/>
        </listOfSpecies>
        <listOfInitialAssignments>
          <initialAssignment symbol="snapshot">
            <math xmlns="http://www.w3.org/1998/Math/MathML"><ci> C </ci></math>
          </initialAssignment>
        </listOfInitialAssignments>
        <listOfRules>
          <rateRule variable="C">
            <math xmlns="http://www.w3.org/1998/Math/MathML"><ci> rate </ci></math>
          </rateRule>
        </listOfRules>
      </model>
    </sbml>"""
    result = Atomizer(atomize=False, quiet_mode=True).atomize(model)
    assert result.success, result.error
    assert "snapshot 0.0237" in result.bngl, result.bngl[:800]
    assert "snapshot()" not in result.bngl


def test_keyword_renamed_assignment_rule_parameter_unit_scaling():
    """A keyword-renamed assignment-rule parameter keeps its unit scale.

    The parser renames "abs" to "abs_id" in the parameter map but the rule
    keeps the source id. The rule's result factor must be looked up under the
    renamed spelling, otherwise its function returns source coordinates while
    the kinetic law divides by the scale again.
    """
    from bionetgen.atomizer.modern import Atomizer

    model = """<sbml xmlns="http://www.sbml.org/sbml/level3/version2/core">
      <model id="double_scale" substanceUnits="substance" volumeUnits="volume" timeUnits="per_hour">
        <listOfUnitDefinitions>
          <unitDefinition id="substance">
            <listOfUnits><unit kind="mole" exponent="1" scale="-3" multiplier="1"/></listOfUnits>
          </unitDefinition>
          <unitDefinition id="volume">
            <listOfUnits><unit kind="litre" exponent="1" scale="0" multiplier="1"/></listOfUnits>
          </unitDefinition>
          <unitDefinition id="per_hour">
            <listOfUnits><unit kind="second" exponent="-1" scale="0" multiplier="3600"/></listOfUnits>
          </unitDefinition>
        </listOfUnitDefinitions>
        <listOfCompartments>
          <compartment id="C" size="1" constant="true"/>
        </listOfCompartments>
        <listOfParameters>
          <parameter id="k" value="1" constant="true" units="per_hour"/>
          <parameter id="abs" value="1" constant="false" units="per_hour"/>
        </listOfParameters>
        <listOfSpecies>
          <species id="S" compartment="C" initialAmount="1"
                   hasOnlySubstanceUnits="true" boundaryCondition="false" constant="false"/>
        </listOfSpecies>
        <listOfRules>
          <assignmentRule variable="abs">
            <math xmlns="http://www.w3.org/1998/Math/MathML"><ci> k </ci></math>
          </assignmentRule>
        </listOfRules>
        <listOfReactions>
          <reaction id="r" reversible="false">
            <listOfProducts><speciesReference species="S" stoichiometry="1"/></listOfProducts>
            <kineticLaw>
              <math xmlns="http://www.w3.org/1998/Math/MathML">
                <apply><times/><ci>abs</ci><ci>S</ci></apply>
              </math>
            </kineticLaw>
          </reaction>
        </listOfReactions>
      </model>
    </sbml>"""
    result = Atomizer(atomize=False, quiet_mode=True).atomize(model)
    assert result.success, result.error
    rule_line = next(line for line in result.bngl.splitlines() if "abs_id() =" in line)
    rate_line = next(
        line for line in result.bngl.splitlines() if line.strip().startswith("r:")
    )
    # Rule function returns the scaled value; kinetic law divides it back.
    assert rule_line.strip().startswith("abs_id() = (0.00027777777777777778) *"), (
        rule_line,
        rate_line,
    )
    assert "abs_id / 0.00027777777777777778" in rate_line, (rule_line, rate_line)


def test_compartment_factor_shape_counts_multiplicative_and_divisive_uses():
    """A law with one V* and two /V factors has net divisive dependence.

    ``V * k * (A/V) * (B/V)`` reduces to ``k*A*B/V``. Counting only the
    presence of both directions misclassifies it as cancelling ("none") and
    emits a mass-action constant with the wrong power of the volume.
    """
    from bionetgen.atomizer.modern.writer import _compartment_factor_shape

    law = "V * k * (A / V) * (B / V)"
    assert _compartment_factor_shape(law, "V") == "divisive"
    assert _compartment_factor_shape("V * k * A * B", "V") == "multiplicative"
    assert _compartment_factor_shape("k * A * B", "V") == "none"
    assert _compartment_factor_shape("V * k * A / V", "V") == "none"

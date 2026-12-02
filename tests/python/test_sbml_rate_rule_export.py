"""Rate-rule states must not also participate in SBML reactions (20610)."""

import libsbml
import numpy as np
import pytest
import roadrunner
from _extdep import require_extension

from bionetgen.atomizer.modern import Atomizer

cpp = require_extension()


def _source(ordinary_reaction):
    reactions = (
        """<listOfReactions><reaction id="transfer" reversible="false">
      <listOfReactants><speciesReference species="Y" stoichiometry="1" constant="true"/></listOfReactants>
      <listOfProducts><speciesReference species="Z" stoichiometry="1" constant="true"/></listOfProducts>
      <kineticLaw><math xmlns="http://www.w3.org/1998/Math/MathML">
        <apply><times/><cn>0.5</cn><ci>Y</ci></apply>
      </math></kineticLaw>
    </reaction></listOfReactions>"""
        if ordinary_reaction
        else ""
    )
    return f"""<sbml xmlns="http://www.sbml.org/sbml/level3/version2/core"
      level="3" version="2"><model id="rate_rule_state">
      <listOfCompartments><compartment id="cell" size="1" constant="true"/></listOfCompartments>
      <listOfSpecies>
        <species id="X" compartment="cell" initialAmount="2" hasOnlySubstanceUnits="true" boundaryCondition="false" constant="false"/>
        <species id="Y" compartment="cell" initialAmount="3" hasOnlySubstanceUnits="true" boundaryCondition="false" constant="false"/>
        <species id="Z" compartment="cell" initialAmount="0" hasOnlySubstanceUnits="true" boundaryCondition="false" constant="false"/>
      </listOfSpecies>
      <listOfRules><rateRule variable="X">
        <math xmlns="http://www.w3.org/1998/Math/MathML"><apply><minus/><ci>X</ci></apply></math>
      </rateRule></listOfRules>
      {reactions}
    </model></sbml>"""


def _validated_document(text):
    document = libsbml.readSBMLFromString(text)
    document.checkConsistency()
    errors = [
        (document.getError(i).getErrorId(), document.getError(i).getMessage())
        for i in range(document.getNumErrors())
        if document.getError(i).getSeverity() >= libsbml.LIBSBML_SEV_ERROR
    ]
    assert not errors
    return document


@pytest.mark.parametrize(
    "ordinary_reaction", [False, True], ids=["rate-rule-only", "mixed"]
)
def test_rate_rule_export_is_valid_and_preserves_source_execution(
    tmp_path, ordinary_reaction
):
    source = _source(ordinary_reaction)
    _validated_document(source)
    oracle = roadrunner.RoadRunner(source)
    oracle.integrator.setValue("relative_tolerance", 1e-9)
    oracle.integrator.setValue("absolute_tolerance", 1e-12)
    expected = oracle.simulate(0, 2, 21, selections=["time", "X", "Y", "Z"])
    np.testing.assert_allclose(expected[:, 1], 2 * np.exp(-expected[:, 0]), rtol=1e-7)
    result = Atomizer(atomize=False, quiet_mode=True).atomize(source)
    assert result.success, result.error
    model = cpp.parse_string(result.bngl)
    network = cpp.generate_network(model, max_iter=5)
    output = tmp_path / "rate.xml"
    cpp.io.write_sbml(model, network, str(output))
    written_document = _validated_document(output.read_text())
    written = written_document.getModel()
    rate_rules = [r for r in written.getListOfRules() if r.isRate()]
    assert len(rate_rules) == 1
    target = rate_rules[0].getVariable()
    assert written.getNumReactions() == int(ordinary_reaction)
    for reaction in written.getListOfReactions():
        participants = list(reaction.getListOfReactants()) + list(
            reaction.getListOfProducts()
        )
        assert all(p.getSpecies() != target for p in participants)
    consumer = roadrunner.RoadRunner(output.read_text())
    consumer.integrator.setValue("relative_tolerance", 1e-9)
    consumer.integrator.setValue("absolute_tolerance", 1e-12)
    actual = consumer.simulate(0, 2, 21, selections=["time", "X", "Y", "Z"])
    np.testing.assert_allclose(actual, expected, rtol=2e-6, atol=1e-8)


@pytest.mark.parametrize("atomized", [False, True], ids=["flat", "atomized"])
@pytest.mark.parametrize(
    "ordinary_reaction", [False, True], ids=["rate-rule-only", "mixed"]
)
def test_biomodels_atomizer_rate_rule_readback_compares_written_reactions(
    tmp_path, atomized, ordinary_reaction
):
    """The BioModels consumer must accept native rules without duplicate fluxes."""
    from bionetgen import BioNetGenModel
    from scripts.ci.validate_published_biomodels import _validate_mode

    record = _validate_mode(
        _source(ordinary_reaction),
        "rate_rule_readback",
        atomized,
        cpp,
        BioNetGenModel,
        tmp_path,
        False,
        2.0,
        20,
        1e-9,
        1e-12,
    )

    assert record["core_passed"]
    assert record["native_reader"]["reaction_count"] == int(ordinary_reaction)
    assert record["simulation_comparison"]["passed"]
    assert record["source_simulation_comparison"]["passed"]


def test_biomodels_atomizer_readback_rejects_a_dropped_native_reaction(
    tmp_path, monkeypatch
):
    from bionetgen import BioNetGenModel
    from scripts.ci.validate_published_biomodels import _validate_mode

    read_sbml = cpp.io.read_sbml

    def drop_reaction(*args, **kwargs):
        native = dict(read_sbml(*args, **kwargs))
        native["reaction_count"] = 0
        return native

    monkeypatch.setattr(cpp.io, "read_sbml", drop_reaction)
    with pytest.raises(RuntimeError, match="differs from written SBML"):
        _validate_mode(
            _source(True),
            "native_reaction_loss",
            False,
            cpp,
            BioNetGenModel,
            tmp_path,
            False,
            2.0,
            20,
            1e-9,
            1e-12,
        )


@pytest.mark.parametrize("volume_rate", [1, 0])
def test_rate_ruled_compartment_reexport_preserves_dynamic_size(tmp_path, volume_rate):
    """Re-exported SBML links a rate-ruled compartment to its synthetic volume species."""
    libsbml = pytest.importorskip("libsbml")
    roadrunner = pytest.importorskip("roadrunner")
    import numpy as np
    import bionetgen

    doc = libsbml.SBMLDocument(3, 2)
    model = doc.createModel()
    model.setId("volume_rate_rule")
    comp = model.createCompartment()
    comp.setId("V")
    comp.setSize(1)
    comp.setSpatialDimensions(3)
    comp.setConstant(False)
    sp = model.createSpecies()
    sp.setId("S")
    sp.setCompartment("V")
    sp.setInitialConcentration(1)
    sp.setHasOnlySubstanceUnits(False)
    sp.setBoundaryCondition(False)
    sp.setConstant(False)
    for var, val in (("S", 1), ("V", volume_rate)):
        rule = model.createRateRule()
        rule.setVariable(var)
        rule.setMath(libsbml.parseL3Formula(str(val)))

    source = tmp_path / f"source_{volume_rate}.xml"
    exported = tmp_path / f"exported_{volume_rate}.xml"
    libsbml.writeSBMLToFile(doc, str(source))
    bionetgen.from_sbml(str(source)).write_sbml(str(exported))

    out_doc = libsbml.readSBML(str(exported))
    out_doc.checkConsistency()
    errors = [
        out_doc.getError(i).getMessage()
        for i in range(out_doc.getNumErrors())
        if out_doc.getError(i).getSeverity() >= libsbml.LIBSBML_SEV_ERROR
    ]
    assert not errors, errors

    rr = roadrunner.RoadRunner(str(exported))
    rr.integrator.relative_tolerance = 1e-11
    rr.integrator.absolute_tolerance = 1e-12
    end = rr.simulate(0, 1, 3, ["time", "V", "S1", "[S1]", "_c_S", "V_amt"])[-1, 1:]
    np.testing.assert_allclose(
        end,
        [1 + volume_rate, 2 * (1 + volume_rate), 2.0, 2.0, 1 + volume_rate],
        rtol=1e-8,
        atol=1e-9,
    )

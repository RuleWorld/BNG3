"""Verification tests for marpaia/crnt-lean integration (Paths A & B)."""

from __future__ import annotations

import json
import os
from pathlib import Path
import re

import pytest

from _crnt_oracle import analyze_network_data_oracle, shortest_return_walk
from _extdep import require_extension

require_extension()
import bionetgen
from bionetgen import (
    CRNTAnalysisResult,
    CRNTEligibility,
    CRNTLeanCertificate,
    CRNTLeanNetworkPayload,
    CRNTProjectionMap,
    CRNTUnsupportedSemanticsError,
)
from bionetgen.crnt import (
    CRNT_LEAN_CONTRACT_VERSION,
    parse_crnt_lean_analysis,
    verify_crnt_lean_certificate,
)


def _load_model(tmp_path, name: str, source: str):
    path = tmp_path / name
    path.write_text(source, encoding="utf-8")
    return bionetgen.load(path)


def _make_v19_analysis_payload(
    oracle,
    *,
    version: int = CRNT_LEAN_CONTRACT_VERSION,
    acr_species=(),
    has_critical_siphon: bool = False,
    persistence_structural: bool = False,
    persistence_certified: bool = False,
    persistence_single_linkage: bool = False,
    deficiency_one_conditions: bool = False,
    no_positive_periodic_orbit_certified: bool = False,
    sr_sign_consistent: bool = False,
    sr_p_matrix_point_indep: bool = False,
    num_diagonal_drive_species: int = 0,
    gershgorin_stability_margin=None,
    gershgorin_col_stability_margin=None,
    hopf_boundary_margin=None,
) -> dict:
    """Build a canonical crnt-lean Analysis v19 JSON payload matching an oracle."""
    return {
        "version": version,
        "deficiency": oracle.deficiency,
        "numSpecies": oracle.num_species,
        "numComplexes": oracle.num_complexes,
        "numReactions": oracle.num_reactions,
        "numLinkageClasses": oracle.num_linkage_classes,
        "numStrongLinkageClasses": oracle.num_strong_linkage_classes,
        "numTerminalSLC": oracle.num_terminal_slc,
        "stoichRank": oracle.stoich_rank,
        "conservationLawDim": oracle.conservation_law_dim,
        "weaklyReversible": oracle.weakly_reversible,
        "hasSiphon": oracle.has_siphon,
        "minimalSiphons": [list(s) for s in oracle.minimal_siphons],
        "hasCriticalSiphon": has_critical_siphon,
        "persistenceStructural": persistence_structural,
        "persistenceCertified": persistence_certified,
        "persistenceSingleLinkage": persistence_single_linkage,
        "deficiencyOneConditions": deficiency_one_conditions,
        "noPositivePeriodicOrbitCertified": no_positive_periodic_orbit_certified,
        "stoichRankTwo": oracle.stoich_rank == 2,
        "acrSpecies": list(acr_species),
        "srSignConsistent": sr_sign_consistent,
        "srPMatrixPointIndep": sr_p_matrix_point_indep,
        "numDiagonalDriveSpecies": num_diagonal_drive_species,
        "gershgorinStabilityMargin": gershgorin_stability_margin,
        "gershgorinColStabilityMargin": gershgorin_col_stability_margin,
        "hopfBoundaryMargin": hopf_boundary_margin,
    }


REVERSIBLE_BINDING_BNGL = """
begin model
begin parameters
    kon 10.0
    koff 1.0
end parameters
begin molecule types
    A(b)
    B(a)
end molecule types
begin seed species
    A(b) 100
    B(a) 50
end seed species
begin reaction rules
    bind: A(b) + B(a) <-> A(b!1).B(a!1) kon, koff
end reaction rules
end model
"""

IRREVERSIBLE_CYCLE_BNGL = """
begin model
begin parameters
    k1 1.0
    k2 2.0
    k3 3.0
end parameters
begin molecule types
    S0()
    S1()
    S2()
end molecule types
begin seed species
    S0() 100
end seed species
begin reaction rules
    r1: S0() -> S1() k1
    r2: S1() -> S2() k2
    r3: S2() -> S0() k3
end reaction rules
end model
"""

IRREVERSIBLE_CHAIN_BNGL = """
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
    A() 100
end seed species
begin reaction rules
    step1: A() -> B() k1
    step2: B() -> C() k2
end reaction rules
end model
"""

SHINAR_FEINBERG_ACR_BNGL = """
begin model
begin parameters
    k1 1.0
    k2 2.0
end parameters
begin molecule types
    A()
    B()
end molecule types
begin seed species
    A() 10
    B() 10
end seed species
begin reaction rules
    autocat: A() + B() -> B() + B() k1
    revert: B() -> A() k2
end reaction rules
end model
"""

OPEN_BUFFERED_BNGL = """
begin model
begin parameters
    ks 1.0
    kd 0.5
end parameters
begin molecule types
    S()
    A()
end molecule types
begin seed species
    $S() 100
    A() 10
end seed species
begin reaction rules
    synth: S() -> S() + A() ks
    deg: A() -> 0 kd
end reaction rules
end model
"""


@pytest.mark.parametrize(
    "name,source,expected",
    [
        (
            "binding.bngl",
            REVERSIBLE_BINDING_BNGL,
            {
                "num_species": 3,
                "num_complexes": 2,
                "num_reactions": 2,
                "num_linkage_classes": 1,
                "num_strong_linkage_classes": 1,
                "num_terminal_slc": 1,
                "stoich_rank": 1,
                "deficiency": 0,
                "conservation_law_dim": 2,
                "weakly_reversible": True,
                "minimal_siphons": ((0, 2), (1, 2)),
            },
        ),
        (
            "cycle.bngl",
            IRREVERSIBLE_CYCLE_BNGL,
            {
                "num_species": 3,
                "num_complexes": 3,
                "num_reactions": 3,
                "num_linkage_classes": 1,
                "num_strong_linkage_classes": 1,
                "num_terminal_slc": 1,
                "stoich_rank": 2,
                "deficiency": 0,
                "conservation_law_dim": 1,
                "weakly_reversible": True,
                "minimal_siphons": ((0, 1, 2),),
            },
        ),
        (
            "chain.bngl",
            IRREVERSIBLE_CHAIN_BNGL,
            {
                "num_species": 3,
                "num_complexes": 3,
                "num_reactions": 2,
                "num_linkage_classes": 1,
                "num_strong_linkage_classes": 3,
                "num_terminal_slc": 1,
                "stoich_rank": 2,
                "deficiency": 0,
                "conservation_law_dim": 1,
                "weakly_reversible": False,
                "minimal_siphons": ((0,),),
            },
        ),
        (
            "acr.bngl",
            SHINAR_FEINBERG_ACR_BNGL,
            {
                "num_species": 2,
                "num_complexes": 4,
                "num_reactions": 2,
                "num_linkage_classes": 2,
                "num_strong_linkage_classes": 4,
                "num_terminal_slc": 2,
                "stoich_rank": 1,
                "deficiency": 1,
                "conservation_law_dim": 1,
                "weakly_reversible": False,
                "minimal_siphons": ((1,),),
            },
        ),
    ],
)
def test_canonical_crnt_benchmarks_match_exact_oracle(tmp_path, name, source, expected):
    """Exported NetworkData matches hand-derived CRNT invariants via exact oracle."""
    model = _load_model(tmp_path, name, source)
    payload = model.to_crnt_lean_data()
    assert isinstance(payload, CRNTLeanNetworkPayload)
    assert isinstance(payload.projection, CRNTProjectionMap)
    assert isinstance(payload.eligibility, CRNTEligibility)
    assert payload.eligibility.dynamical_claims_valid is True
    assert payload.provenance_digest == model.crn_provenance.network_digest

    # Exact NetworkData schema checks
    nd = payload.network_data
    assert set(nd.keys()) == {"numSpecies", "reactions"}
    assert isinstance(nd["numSpecies"], int)
    for rxn in nd["reactions"]:
        assert set(rxn.keys()) == {"source", "target"}
        assert len(rxn["source"]) == nd["numSpecies"]
        assert len(rxn["target"]) == nd["numSpecies"]
        assert all(isinstance(v, int) and v >= 0 for v in rxn["source"])
        assert all(isinstance(v, int) and v >= 0 for v in rxn["target"])

    oracle = analyze_network_data_oracle(nd)
    for field, val in expected.items():
        assert getattr(oracle, field) == val, f"{name}: {field} mismatch"


def test_constant_species_projection_default_and_override(tmp_path):
    """Constant species ($S) are projected out by default with exact bijection."""
    model = _load_model(tmp_path, "open_buffered.bngl", OPEN_BUFFERED_BNGL)

    by_name = {s.name: s for s in model.species}
    s_const = next(s for s in model.species if s.is_constant)
    s_dyn = next(s for s in model.species if not s.is_constant)
    assert s_dyn.name == "A()"

    # Default: include_constant_species=False
    projected = model.to_crnt_lean_data()
    assert projected.projection.include_constant_species is False
    assert projected.projection.excluded_constant_species == (s_const.index,)
    assert projected.projection.crnt_to_bngl_species == (s_dyn.index,)
    assert projected.projection.bngl_to_crnt_species == {s_dyn.index: 0}
    assert projected.network_data["numSpecies"] == 1
    assert projected.network_data["reactions"] == [
        {"source": [0], "target": [1]},
        {"source": [1], "target": [0]},
    ]
    oracle_dyn = analyze_network_data_oracle(projected.network_data)
    assert oracle_dyn.deficiency == 0
    assert oracle_dyn.weakly_reversible is True
    assert oracle_dyn.minimal_siphons == ()

    # Override: include_constant_species=True
    full = model.to_crnt_lean_data(include_constant_species=True)
    assert full.projection.include_constant_species is True
    assert full.projection.excluded_constant_species == ()
    assert full.network_data["numSpecies"] == len(by_name)
    assert full.projection.crnt_to_bngl_species == tuple(range(len(model.species)))


def test_eligibility_guards_non_mass_action_and_truncated_networks(tmp_path):
    """Non-mass-action and non-converged networks fail strict analyze_crnt()."""
    # 1. Functional / Hill rate law
    non_ma = _load_model(
        tmp_path,
        "hill.bngl",
        """
begin model
begin parameters
    vmax 10.0
    km 5.0
end parameters
begin molecule types
    A()
    B()
end molecule types
begin seed species
    A() 10
end seed species
begin reaction rules
    enz: A() -> B() Sat(vmax, km)
end reaction rules
end model
""",
    )
    payload_nm = non_ma.to_crnt_lean_data()
    assert payload_nm.eligibility.all_mass_action is False
    assert payload_nm.eligibility.non_mass_action_reactions == (0,)
    assert payload_nm.eligibility.dynamical_claims_valid is False

    with pytest.raises(CRNTUnsupportedSemanticsError, match="mass-action"):
        non_ma.analyze_crnt()

    # 2. Truncated (non-converged) network
    poly = _load_model(
        tmp_path,
        "polymer.bngl",
        """
begin model
begin parameters
    k 1.0
end parameters
begin molecule types
    A(l,r)
end molecule types
begin seed species
    A(l,r) 10
end seed species
begin reaction rules
    grow: A(r) + A(l) -> A(r!1).A(l!1) k
end reaction rules
end model
""",
    )
    poly.generate_network(max_iter=1)
    payload_trunc = poly.to_crnt_lean_data()
    assert payload_trunc.eligibility.is_converged is False
    assert payload_trunc.eligibility.dynamical_claims_valid is False

    with pytest.raises(CRNTUnsupportedSemanticsError, match="converged"):
        poly.analyze_crnt()

    # 3. Pruned network (max_agg)
    pruned = _load_model(
        tmp_path,
        "pruned.bngl",
        """
begin model
begin parameters
    k 1.0
end parameters
begin molecule types
    A(l,r)
end molecule types
begin seed species
    A(l,r) 10
end seed species
begin reaction rules
    grow: A(r) + A(l) -> A(r!1).A(l!1) k
end reaction rules
end model
generate_network({max_iter=>10, max_agg=>2})
""",
    )
    payload_pruned = pruned.to_crnt_lean_data()
    assert payload_pruned.eligibility.is_pruned is True
    assert payload_pruned.eligibility.dynamical_claims_valid is False
    with pytest.raises(CRNTUnsupportedSemanticsError, match="pruned"):
        pruned.analyze_crnt()

    # 4. Delayed reaction (delay=tau)
    delayed = _load_model(
        tmp_path,
        "delayed.bngl",
        """
begin model
begin parameters
    k 1.0
    tau 2.0
end parameters
begin molecule types
    A()
    B()
end molecule types
begin seed species
    A() 10
end seed species
begin reaction rules
    r_del: A() -> B() k delay=tau
end reaction rules
end model
""",
    )
    payload_del = delayed.to_crnt_lean_data()
    assert payload_del.eligibility.has_delays is True
    assert payload_del.eligibility.dynamical_claims_valid is False
    with pytest.raises(CRNTUnsupportedSemanticsError, match="delayed"):
        delayed.analyze_crnt()

    # 5. Discrete SBML event
    sbml_path = tmp_path / "event_model.xml"
    sbml_path.write_text(
        """<?xml version="1.0" encoding="UTF-8"?>
<sbml xmlns="http://www.sbml.org/sbml/level3/version2/core" level="3" version="2">
  <model id="ev_model">
    <listOfCompartments>
      <compartment id="C" spatialDimensions="3" size="1" constant="true"/>
    </listOfCompartments>
    <listOfSpecies>
      <species id="A" compartment="C" initialAmount="10" hasOnlySubstanceUnits="true" boundaryCondition="false" constant="false"/>
      <species id="B" compartment="C" initialAmount="0" hasOnlySubstanceUnits="true" boundaryCondition="false" constant="false"/>
    </listOfSpecies>
    <listOfParameters>
      <parameter id="k" value="1" constant="true"/>
    </listOfParameters>
    <listOfReactions>
      <reaction id="r1" reversible="false">
        <listOfReactants><speciesReference species="A" stoichiometry="1" constant="true"/></listOfReactants>
        <listOfProducts><speciesReference species="B" stoichiometry="1" constant="true"/></listOfProducts>
        <kineticLaw><math xmlns="http://www.w3.org/1998/Math/MathML"><apply><times/><ci>k</ci><ci>A</ci></apply></math></kineticLaw>
      </reaction>
    </listOfReactions>
    <listOfEvents>
      <event id="e1" useValuesFromTriggerTime="true">
        <trigger initialValue="true" persistent="true">
          <math xmlns="http://www.w3.org/1998/Math/MathML">
            <apply><gt/><csymbol encoding="text" definitionURL="http://www.sbml.org/sbml/symbols/time">t</csymbol><cn>5</cn></apply>
          </math>
        </trigger>
        <listOfEventAssignments>
          <eventAssignment variable="A"><math xmlns="http://www.w3.org/1998/Math/MathML"><cn>10</cn></math></eventAssignment>
        </listOfEventAssignments>
      </event>
    </listOfEvents>
  </model>
</sbml>
""",
        encoding="utf-8",
    )
    ev_model = bionetgen.from_sbml(sbml_path)
    payload_ev = ev_model.to_crnt_lean_data()
    assert payload_ev.eligibility.has_events is True
    assert payload_ev.eligibility.dynamical_claims_valid is False
    with pytest.raises(CRNTUnsupportedSemanticsError, match="events"):
        ev_model.analyze_crnt()


def test_parse_crnt_lean_analysis_v19_backmaps_acr_and_siphons(tmp_path):
    """Path A parser validates v19 contract and resolves indices back to BNGL species."""
    model = _load_model(tmp_path, "acr.bngl", SHINAR_FEINBERG_ACR_BNGL)
    payload = model.to_crnt_lean_data()
    oracle = analyze_network_data_oracle(payload.network_data)

    by_name = {s.name: s.index for s in model.species}
    a_crnt_idx = payload.projection.bngl_to_crnt_species[by_name["A()"]]

    raw = _make_v19_analysis_payload(
        oracle,
        acr_species=[a_crnt_idx],
        gershgorin_stability_margin=[0, 1],
        gershgorin_col_stability_margin=[-3, 2],
        hopf_boundary_margin=None,
    )
    result = parse_crnt_lean_analysis(
        raw, payload, model.crn_provenance, crnt_lean_revision="deadbeef"
    )
    assert isinstance(result, CRNTAnalysisResult)
    assert result.version == CRNT_LEAN_CONTRACT_VERSION
    assert result.deficiency == 1
    assert result.acr_species == (a_crnt_idx,)
    assert [sp.name for sp in result.acr_bngl_species] == ["A()"]
    assert dict(result.acr_bngl_species[0].provenance.molecule_types) == {"A": 1}
    assert len(result.minimal_siphon_bngl_species) == 1
    assert {sp.name for sp in result.minimal_siphon_bngl_species[0]} == {"B()"}
    assert result.gershgorin_stability_margin == pytest.approx(0.0)
    assert result.gershgorin_col_stability_margin == pytest.approx(-1.5)
    assert result.hopf_boundary_margin is None
    assert result.dynamical_claims_valid is True
    assert result.provenance_digest == model.crn_provenance.network_digest
    assert result.crnt_lean_revision == "deadbeef"

    # Contract mismatch errors: wrong version, wrong numSpecies, out-of-bounds index, bad rational
    bad_ver = dict(raw, version=18)
    with pytest.raises(ValueError, match="version"):
        parse_crnt_lean_analysis(bad_ver, payload, model.crn_provenance)

    bad_sp = dict(raw, numSpecies=99)
    with pytest.raises(ValueError, match="numSpecies"):
        parse_crnt_lean_analysis(bad_sp, payload, model.crn_provenance)

    bad_acr = dict(raw, acrSpecies=[99])
    with pytest.raises(ValueError, match="out of bounds"):
        parse_crnt_lean_analysis(bad_acr, payload, model.crn_provenance)

    bad_rat_zero = dict(raw, gershgorinStabilityMargin=[1, 0])
    with pytest.raises(ValueError, match="zero denominator"):
        parse_crnt_lean_analysis(bad_rat_zero, payload, model.crn_provenance)

    bad_rat_len = dict(raw, hopfBoundaryMargin=[1, 2, 3])
    with pytest.raises(ValueError, match="length 2"):
        parse_crnt_lean_analysis(bad_rat_len, payload, model.crn_provenance)


def test_lean_certificate_codegen_structure_sanitization_and_walks(tmp_path):
    """Path B emits valid crnt-lean certificate with sanitized IDs, walks, and sidecar."""
    model = _load_model(
        tmp_path,
        "complex_names.bngl",
        """
begin model
begin parameters
    kon 10.0
    koff 1.0
end parameters
begin compartments
    EC 3 100
    PM 2 10 EC
end compartments
begin molecule types
    A(b,s~u~p)
    B(a)
end molecule types
begin seed species
    @EC:A(b,s~p) 100
    @PM:B(a) 50
end seed species
begin reaction rules
    bind_pm: @EC:A(b,s~p) + @PM:B(a) <-> @PM:A(b!1,s~p).B(a!1) kon, koff
end reaction rules
end model
""",
    )

    cert = model.to_crnt_lean_certificate(namespace="CRNT.Generated.TestBinding")
    assert isinstance(cert, CRNTLeanCertificate)
    src = cert.lean_source

    # Exact emission order per docs/generated-certificates.md & CodegenExamples.lean
    markers = [
        "import CRNT",
        "set_option backward.isDefEq.respectTransparency false",
        "namespace CRNT.Generated.TestBinding",
        "open CRNT",
        "inductive Species",
        "deriving DecidableEq, Fintype, Repr",
        "fun s => match s with",
        "inductive Rxn",
        "def reaction : Rxn → Reaction Species",
        "source := c0, target := c1",
        "def N : Network Species",
        "decEqR := inferInstance, fintypeR := inferInstance",
        "example : N.numComplexes = 2 := by decide",
        "WeaklyReversible",
        "end CRNT.Generated.TestBinding",
    ]
    positions = [src.find(m) for m in markers]
    assert all(p != -1 for p in positions), f"Missing markers in:\n{src}"
    assert positions == sorted(positions), "Certificate sections out of order"
    assert "Complex.single" not in src
    assert "Finset.univ.image" not in src

    # All emitted Lean identifiers are valid and collision-free
    lean_ident_re = re.compile(r"^[A-Za-z_][A-Za-z0-9_]*$")
    assert len(cert.species_identifiers) == len(model.species)
    assert len(set(cert.species_identifiers.values())) == len(model.species)
    assert all(
        lean_ident_re.match(ident) for ident in cert.species_identifiers.values()
    )

    assert len(cert.complex_identifiers) == len(model.complexes)
    assert len(set(cert.complex_identifiers.values())) == len(model.complexes)
    assert all(
        lean_ident_re.match(ident) for ident in cert.complex_identifiers.values()
    )

    assert len(cert.reaction_identifiers) == len(model.reactions)
    assert len(set(cert.reaction_identifiers.values())) == len(model.reactions)
    assert all(
        lean_ident_re.match(ident) for ident in cert.reaction_identifiers.values()
    )

    # Return-walk proof uses N.reaches_of_walk for weakly reversible network
    assert "N.reaches_of_walk" in src
    assert "by decide" in src

    # Sidecar export writes both .lean and .provenance.json with matching digest
    lean_path = tmp_path / "TestBinding.lean"
    written_lean, written_sidecar = model.write_crnt_lean_certificate(
        lean_path, namespace="CRNT.Generated.TestBinding"
    )
    assert written_lean == lean_path
    assert written_lean.read_text(encoding="utf-8") == src
    assert written_sidecar is not None and written_sidecar.exists()
    sidecar = json.loads(written_sidecar.read_text(encoding="utf-8"))
    assert sidecar["provenance_digest"] == model.crn_provenance.network_digest
    assert sidecar["namespace"] == "CRNT.Generated.TestBinding"
    assert sidecar["species_identifiers"] == {
        str(k): v for k, v in cert.species_identifiers.items()
    }


def test_lean_certificate_cycle_return_walks_match_oracle(tmp_path):
    """3-cycle return walks have length 2 and are verified by the oracle."""
    model = _load_model(tmp_path, "cycle.bngl", IRREVERSIBLE_CYCLE_BNGL)
    payload = model.to_crnt_lean_data()
    oracle = analyze_network_data_oracle(payload.network_data)
    assert oracle.weakly_reversible is True

    cert = model.to_crnt_lean_certificate(namespace="CRNT.Generated.Cycle3")
    assert "WeaklyReversible" in cert.lean_source
    assert "N.reaches_of_walk" in cert.lean_source
    # Verify exact 2-step complex walks against oracle:
    # r1: c0 -> c1 (return c1 -> c2 -> c0), r2: c1 -> c2 (return c2 -> c0 -> c1), r3: c2 -> c0 (return c0 -> c1 -> c2)
    edges = [(0, 1), (1, 2), (2, 0)]
    for u, v in edges:
        rxn_walk = shortest_return_walk(3, edges, v, u)
        assert rxn_walk is not None and len(rxn_walk) == 2
        expected_complexes = ", ".join(f"c{edges[r][1]}" for r in rxn_walk)
        assert (
            f"N.reaches_of_walk c{v} c{u} [{expected_complexes}] (by decide) (by decide)"
            in cert.lean_source
        )

    # Verify non-WR chain does NOT emit a false WeaklyReversible proof
    chain = _load_model(tmp_path, "chain.bngl", IRREVERSIBLE_CHAIN_BNGL)
    chain_cert = chain.to_crnt_lean_certificate(namespace="CRNT.Generated.Chain")
    assert "WeaklyReversible" not in chain_cert.lean_source

    # Verify zero complex emits `fun _ => 0` (open buffered model: 0 <-> A)
    open_buf = _load_model(tmp_path, "open_buf.bngl", OPEN_BUFFERED_BNGL)
    open_cert = open_buf.to_crnt_lean_certificate(namespace="CRNT.Generated.Open")
    assert "fun _ => 0" in open_cert.lean_source
    assert (
        "N.reaches_of_walk c1 c0 [c0] (by decide) (by decide)" in open_cert.lean_source
    )
    assert (
        "N.reaches_of_walk c0 c1 [c1] (by decide) (by decide)" in open_cert.lean_source
    )

    # Verify empty and seed-only models emit valid nomatch reaction function
    seed_only = _load_model(
        tmp_path,
        "seed_only.bngl",
        """
begin model
begin molecule types
    A()
end molecule types
begin seed species
    A() 10
end seed species
end model
""",
    )
    seed_cert = seed_only.to_crnt_lean_certificate(namespace="CRNT.Generated.SeedOnly")
    assert "inductive Rxn : Type" in seed_cert.lean_source
    assert "nomatch r" in seed_cert.lean_source
    assert "example : N.numComplexes = 0 := by decide" in seed_cert.lean_source
    assert "WeaklyReversible" not in seed_cert.lean_source


def test_analyze_crnt_subprocess_bridge_and_non_strict_overrides(tmp_path, monkeypatch):
    """End-to-end subprocess test of analyze_crnt() using an oracle-backed v19 shim."""
    import subprocess
    import sys
    from types import SimpleNamespace

    import bionetgen.crnt as crnt_module

    oracle_dir = str(Path(__file__).resolve().parent)
    shim = tmp_path / "fake_analyze.py"
    shim.write_text(
        f"""import json, sys
sys.path.insert(0, {oracle_dir!r})
from _crnt_oracle import analyze_network_data_oracle

nd = json.loads(sys.stdin.read())
o = analyze_network_data_oracle(nd)
out = {{
    "version": 19,
    "deficiency": o.deficiency,
    "numSpecies": o.num_species,
    "numComplexes": o.num_complexes,
    "numReactions": o.num_reactions,
    "numLinkageClasses": o.num_linkage_classes,
    "numStrongLinkageClasses": o.num_strong_linkage_classes,
    "numTerminalSLC": o.num_terminal_slc,
    "stoichRank": o.stoich_rank,
    "conservationLawDim": o.conservation_law_dim,
    "weaklyReversible": o.weakly_reversible,
    "hasSiphon": o.has_siphon,
    "minimalSiphons": [list(s) for s in o.minimal_siphons],
    "hasCriticalSiphon": False,
    "persistenceStructural": False,
    "persistenceCertified": False,
    "persistenceSingleLinkage": False,
    "deficiencyOneConditions": False,
    "noPositivePeriodicOrbitCertified": False,
    "stoichRankTwo": o.stoich_rank == 2,
    "acrSpecies": [],
    "srSignConsistent": False,
    "srPMatrixPointIndep": False,
    "numDiagonalDriveSpecies": 0,
    "gershgorinStabilityMargin": [0, 1] if o.num_species > 0 else None,
    "gershgorinColStabilityMargin": [0, 1] if o.num_species > 0 else None,
    "hopfBoundaryMargin": [-1, 2] if o.num_species == 3 else None,
}}
print(json.dumps(out))
""",
        encoding="utf-8",
    )

    def run_shim(command, **kwargs):
        assert command == [str(shim.resolve())]
        return subprocess.run([sys.executable, *command], **kwargs)

    # Exercise binary discovery and real stdin/stdout without requiring the OS
    # to treat a Python source file as a native executable.
    monkeypatch.delenv("BNG3_CRNT_LEAN_ROOT", raising=False)
    monkeypatch.setattr(crnt_module, "subprocess", SimpleNamespace(run=run_shim))

    # 1. Strict mode succeeds on reversible binding via analyze_bin
    binding = _load_model(tmp_path, "binding.bngl", REVERSIBLE_BINDING_BNGL)
    res = binding.analyze_crnt(analyze_bin=shim)
    assert res.deficiency == 0
    assert res.weakly_reversible is True
    assert res.dynamical_claims_valid is True
    assert res.gershgorin_stability_margin == pytest.approx(0.0)
    assert res.gershgorin_col_stability_margin == pytest.approx(0.0)
    assert res.hopf_boundary_margin == pytest.approx(-0.5)
    assert len(res.minimal_siphon_bngl_species) == 2

    # 2. Env var discovery via BNG3_CRNT_LEAN_ANALYZE
    monkeypatch.setenv("BNG3_CRNT_LEAN_ANALYZE", str(shim))
    res_env = binding.analyze_crnt()
    assert res_env.deficiency == 0

    # 3. Non-strict override on non-mass-action marks dynamical_claims_valid=False
    sat_model = _load_model(
        tmp_path,
        "sat.bngl",
        """
begin model
begin parameters
    vmax 10.0
    km 5.0
end parameters
begin molecule types
    A()
    B()
end molecule types
begin seed species
    A() 10
end seed species
begin reaction rules
    enz: A() -> B() Sat(vmax, km)
end reaction rules
end model
""",
    )
    res_nm = sat_model.analyze_crnt(allow_non_mass_action=True)
    assert res_nm.deficiency == 0
    assert res_nm.dynamical_claims_valid is False
    assert res_nm.eligibility.all_mass_action is False

    # 4. Non-strict override on truncated network marks dynamical_claims_valid=False
    poly = _load_model(
        tmp_path,
        "poly.bngl",
        """
begin model
begin parameters
    k 1.0
end parameters
begin molecule types
    A(l,r)
end molecule types
begin seed species
    A(l,r) 10
end seed species
begin reaction rules
    grow: A(r) + A(l) -> A(r!1).A(l!1) k
end reaction rules
end model
""",
    )
    poly.generate_network(max_iter=1)
    res_trunc = poly.analyze_crnt(allow_incomplete=True)
    assert res_trunc.dynamical_claims_valid is False
    assert res_trunc.eligibility.is_converged is False


def _live_crnt_lean_configured() -> bool:
    return bool(
        os.environ.get("BNG3_CRNT_LEAN_ROOT")
        or os.environ.get("BNG3_CRNT_LEAN_ANALYZE")
    )


@pytest.mark.parametrize(
    "name,source",
    [
        ("binding.bngl", REVERSIBLE_BINDING_BNGL),
        ("cycle.bngl", IRREVERSIBLE_CYCLE_BNGL),
        ("chain.bngl", IRREVERSIBLE_CHAIN_BNGL),
        ("acr.bngl", SHINAR_FEINBERG_ACR_BNGL),
        ("open.bngl", OPEN_BUFFERED_BNGL),
    ],
)
def test_live_crnt_lean_analyze_matches_exact_oracle(tmp_path, name, source):
    """End-to-end live crnt-lean analyzer matches independent exact oracle."""
    if not _live_crnt_lean_configured():
        return
    model = _load_model(tmp_path, name, source)
    payload = model.to_crnt_lean_data()
    oracle = analyze_network_data_oracle(payload.network_data)
    result = model.analyze_crnt()

    assert result.version == CRNT_LEAN_CONTRACT_VERSION
    assert result.num_species == oracle.num_species
    assert result.num_complexes == oracle.num_complexes
    assert result.num_reactions == oracle.num_reactions
    assert result.num_linkage_classes == oracle.num_linkage_classes
    assert result.num_strong_linkage_classes == oracle.num_strong_linkage_classes
    assert result.num_terminal_slc == oracle.num_terminal_slc
    assert result.stoich_rank == oracle.stoich_rank
    assert result.deficiency == oracle.deficiency
    assert result.conservation_law_dim == oracle.conservation_law_dim
    assert result.weakly_reversible == oracle.weakly_reversible
    assert result.has_siphon == oracle.has_siphon
    assert tuple(sorted(result.minimal_siphons)) == oracle.minimal_siphons


def test_live_crnt_lean_certificate_kernel_verification(tmp_path):
    """End-to-end Lean 4 kernel check of a generated certificate."""
    if not os.environ.get("BNG3_CRNT_LEAN_ROOT"):
        return
    model = _load_model(tmp_path, "cycle.bngl", IRREVERSIBLE_CYCLE_BNGL)
    cert = model.to_crnt_lean_certificate(namespace="CRNT.Generated.LiveCycle")
    verify_crnt_lean_certificate(cert)

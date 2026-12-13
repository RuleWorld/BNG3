"""Validation tests for crnt-lean contract v20, D12 certificates, E3 delay eligibility,
simulation advisories, batch topology screening, and the formal/lean -> crnt-lean bridge.
"""

from __future__ import annotations

import json
import os
from pathlib import Path
import shutil
import subprocess
import sys
from types import SimpleNamespace

import pytest

from _crnt_oracle import analyze_network_data_oracle
from _extdep import require_extension

require_extension()
import bionetgen
import bionetgen.crnt as crnt_module
from bionetgen.crnt import (
    CRNT_LEAN_CONTRACT_VERSION,
    CRNT_LEAN_SUPPORTED_CONTRACT_VERSIONS,
    CRNTSimulationAdvisory,
    analyze_crnt_batch,
    build_crnt_simulation_advisory,
    parse_crnt_lean_analysis,
    verify_crnt_lean_certificate,
)


def _load_model(tmp_path: Path, name: str, source: str):
    path = tmp_path / name
    path.write_text(source, encoding="utf-8")
    return bionetgen.load(path)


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
    A(b) 2000
    B(a) 1500
end seed species
begin reaction rules
    bind: A(b) + B(a) <-> A(b!1).B(a!1) kon, koff
end reaction rules
end model
"""

SCHLOGL_BNGL = """
begin model
begin parameters
    k1 1.0
    k2 1.0
    k3 1.0
    k4 1.0
end parameters
begin molecule types
    A()
end molecule types
begin seed species
    A() 10
end seed species
begin reaction rules
    inflow: 0 <-> A() k1, k2
    autocat: A() + A() <-> A() + A() + A() k3, k4
end reaction rules
end model
"""

MIXED_COPY_BNGL = """
begin model
begin parameters
    kon 1.0
    koff 1.0
end parameters
begin molecule types
    Gene(b)
    TF(a)
end molecule types
begin seed species
    Gene(b) 2
    TF(a) 5000
end seed species
begin reaction rules
    bind: Gene(b) + TF(a) <-> Gene(b!1).TF(a!1) kon, koff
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


def _make_v20_payload(
    oracle,
    *,
    version: int = 20,
    unconditional_wr_persistence: bool | None = None,
    is_conservative: bool = True,
    one_terminal_slc_per_linkage_class: bool = True,
    deficiency_one_hypotheses: bool = True,
    deficiency_one_conditions: bool = True,
    no_positive_periodic_orbit_certified: bool = False,
    sr_p_matrix_point_indep: bool = False,
) -> dict:
    wr_pers = (
        oracle.weakly_reversible
        if unconditional_wr_persistence is None
        else unconditional_wr_persistence
    )
    payload = {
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
        "hasCriticalSiphon": False,
        "persistenceStructural": oracle.weakly_reversible,
        "persistenceCertified": oracle.weakly_reversible and oracle.deficiency == 0,
        "persistenceSingleLinkage": oracle.weakly_reversible
        and oracle.num_linkage_classes == 1,
        "deficiencyOneConditions": deficiency_one_conditions,
        "noPositivePeriodicOrbitCertified": no_positive_periodic_orbit_certified,
        "stoichRankTwo": oracle.stoich_rank == 2,
        "acrSpecies": [],
        "srSignConsistent": False,
        "srPMatrixPointIndep": sr_p_matrix_point_indep,
        "numDiagonalDriveSpecies": 0,
        "gershgorinStabilityMargin": [0, 1] if oracle.num_species > 0 else None,
        "gershgorinColStabilityMargin": [0, 1] if oracle.num_species > 0 else None,
        "hopfBoundaryMargin": [-1, 2] if oracle.num_species == 3 else None,
    }
    if version >= 20:
        payload["unconditionalWRPersistence"] = wr_pers
        payload["isConservative"] = is_conservative
        payload["oneTerminalSLCPerLinkageClass"] = one_terminal_slc_per_linkage_class
        payload["deficiencyOneHypotheses"] = deficiency_one_hypotheses
    return payload


def test_contract_version_constants():
    assert CRNT_LEAN_CONTRACT_VERSION == 20
    assert 19 in CRNT_LEAN_SUPPORTED_CONTRACT_VERSIONS
    assert 20 in CRNT_LEAN_SUPPORTED_CONTRACT_VERSIONS


def test_parse_v20_and_v19_backward_compatibility(tmp_path):
    model = _load_model(tmp_path, "schlogl.bngl", SCHLOGL_BNGL)
    payload = model.to_crnt_lean_data()
    oracle = analyze_network_data_oracle(payload.network_data)

    raw_v20 = _make_v20_payload(
        oracle,
        version=20,
        unconditional_wr_persistence=True,
        is_conservative=False,
        one_terminal_slc_per_linkage_class=True,
        deficiency_one_conditions=False,
        deficiency_one_hypotheses=False,
    )
    res20 = parse_crnt_lean_analysis(
        raw_v20, payload, model.crn_provenance, species=model.species
    )
    assert res20.version == 20
    assert res20.unconditional_wr_persistence is True
    assert res20.is_conservative is False
    assert res20.one_terminal_slc_per_linkage_class is True
    assert res20.deficiency_one_hypotheses is False
    as_dict = res20.to_dict()
    assert as_dict["unconditional_wr_persistence"] is True
    assert as_dict["is_conservative"] is False
    assert as_dict["one_terminal_slc_per_linkage_class"] is True
    assert as_dict["deficiency_one_hypotheses"] is False

    # Legacy v19 payload must still parse cleanly with Optional v20 fields set to None.
    raw_v19 = _make_v20_payload(oracle, version=19)
    res19 = parse_crnt_lean_analysis(
        raw_v19, payload, model.crn_provenance, species=model.species
    )
    assert res19.version == 19
    assert res19.unconditional_wr_persistence is None
    assert res19.is_conservative is None
    assert res19.one_terminal_slc_per_linkage_class is None
    assert res19.deficiency_one_hypotheses is None

    # Unsupported versions and invalid v20 field types must fail closed.
    bad_ver = dict(raw_v20, version=21)
    with pytest.raises(
        ValueError, match="Unsupported crnt-lean Analysis contract version"
    ):
        parse_crnt_lean_analysis(bad_ver, payload, model.crn_provenance)

    bad_bool = dict(raw_v20, isConservative="false")
    with pytest.raises(ValueError, match="isConservative"):
        parse_crnt_lean_analysis(bad_bool, payload, model.crn_provenance)


def test_certificate_emits_unconditional_d12_persistence_proofs(tmp_path):
    # Non-conservative weakly reversible network (Schlogl) still gets full D12 proofs!
    schlogl = _load_model(tmp_path, "schlogl.bngl", SCHLOGL_BNGL)
    cert = schlogl.to_crnt_lean_certificate(namespace="CRNT.Generated.SchloglD12")
    src = cert.lean_source
    assert "theorem weaklyReversible : N.WeaklyReversible := by" in src
    assert "theorem structurallyPersistent : N.StructurallyPersistent :=" in src
    assert "N.weaklyReversible_structurallyPersistent weaklyReversible" in src
    assert (
        "theorem persistenceConjectureStrong : N.PersistenceConjectureStrong :=" in src
    )
    assert "N.persistenceConjectureStrong_unconditional" in src
    assert "N.weaklyReversible_confined_varK_uniform weaklyReversible" in src

    # Opt-out flag suppresses D12 persistence theorems while preserving weaklyReversible.
    cert_wr_only = schlogl.to_crnt_lean_certificate(
        namespace="CRNT.Generated.SchloglWROnly",
        include_unconditional_persistence_proof=False,
    )
    assert (
        "theorem weaklyReversible : N.WeaklyReversible := by"
        in cert_wr_only.lean_source
    )
    assert "structurallyPersistent" not in cert_wr_only.lean_source

    # Non-weakly-reversible network emits neither weaklyReversible nor D12 proofs.
    chain = _load_model(tmp_path, "chain.bngl", IRREVERSIBLE_CHAIN_BNGL)
    chain_cert = chain.to_crnt_lean_certificate(namespace="CRNT.Generated.ChainNoWR")
    assert "weaklyReversible" not in chain_cert.lean_source
    assert "structurallyPersistent" not in chain_cert.lean_source


def test_e3_delay_mass_action_eligibility(tmp_path):
    binding = _load_model(tmp_path, "binding.bngl", REVERSIBLE_BINDING_BNGL)
    elig_plain = binding.to_crnt_lean_data().eligibility
    assert elig_plain.dynamical_claims_valid is True
    assert elig_plain.delay_mass_action_eligible is False

    # Simulate a pure mass-action model with delayed reactions (E3 applies).
    delayed_proxy = SimpleNamespace(
        crn_provenance=binding.crn_provenance,
        reactions=binding.reactions,
        reaction_rules=[SimpleNamespace(has_delay=True)],
        _model=binding._model,
        _algebraic_rules=None,
    )
    elig_delay = crnt_module.compute_crnt_eligibility(delayed_proxy)
    assert elig_delay.has_delays is True
    assert elig_delay.all_mass_action is True
    assert elig_delay.dynamical_claims_valid is False
    assert elig_delay.delay_mass_action_eligible is True
    assert elig_delay.to_dict()["delay_mass_action_eligible"] is True

    # Strict guard refuses delays unless allow_delays=True.
    with pytest.raises(
        bionetgen.CRNTUnsupportedSemanticsError, match="allow_delays=True"
    ):
        crnt_module._check_crnt_eligibility_guards(
            delayed_proxy,
            elig_delay,
            allow_non_mass_action=False,
            allow_incomplete=False,
            allow_delays=False,
        )
    crnt_module._check_crnt_eligibility_guards(
        delayed_proxy,
        elig_delay,
        allow_non_mass_action=False,
        allow_incomplete=False,
        allow_delays=True,
    )


def test_simulation_advisory_classifies_regimes(tmp_path):
    # 1. High-copy reversible binding -> bounded, persistent, monostable, non-oscillatory, ODE safe
    binding = _load_model(tmp_path, "binding.bngl", REVERSIBLE_BINDING_BNGL)
    b_payload = binding.to_crnt_lean_data()
    b_oracle = analyze_network_data_oracle(b_payload.network_data)
    b_res = parse_crnt_lean_analysis(
        _make_v20_payload(
            b_oracle,
            version=20,
            unconditional_wr_persistence=True,
            is_conservative=True,
            no_positive_periodic_orbit_certified=True,
        ),
        b_payload,
        binding.crn_provenance,
        species=binding.species,
    )
    adv_b = build_crnt_simulation_advisory(b_res, binding, copy_number_threshold=100.0)
    assert isinstance(adv_b, CRNTSimulationAdvisory)
    assert adv_b.guaranteed_bounded_and_persistent is True
    assert adv_b.guaranteed_monostable_structural is True
    assert adv_b.non_oscillatory_certified is True
    assert adv_b.multistationarity_screening_needed is False
    assert "ode" in adv_b.recommended_backends
    assert adv_b.low_copy_stochastic_species == ()

    # 2. Low-copy Schlogl -> non-conservative WR still bounded & persistent, multistationarity flagged, SSA
    schlogl = _load_model(tmp_path, "schlogl.bngl", SCHLOGL_BNGL)
    s_payload = schlogl.to_crnt_lean_data()
    s_oracle = analyze_network_data_oracle(s_payload.network_data)
    s_res = parse_crnt_lean_analysis(
        _make_v20_payload(
            s_oracle,
            version=20,
            unconditional_wr_persistence=True,
            is_conservative=False,
            no_positive_periodic_orbit_certified=False,
        ),
        s_payload,
        schlogl.crn_provenance,
        species=schlogl.species,
    )
    adv_s = build_crnt_simulation_advisory(s_res, schlogl, copy_number_threshold=100.0)
    assert adv_s.guaranteed_bounded_and_persistent is True
    assert adv_s.guaranteed_monostable_structural is False
    assert adv_s.multistationarity_screening_needed is True
    assert "ssa" in adv_s.recommended_backends
    assert len(adv_s.low_copy_stochastic_species) == 1

    # 3. Mixed copy-number model -> hybrid partitioning with explicit high/low copy species lists
    mixed = _load_model(tmp_path, "mixed.bngl", MIXED_COPY_BNGL)
    m_payload = mixed.to_crnt_lean_data()
    m_oracle = analyze_network_data_oracle(m_payload.network_data)
    m_res = parse_crnt_lean_analysis(
        _make_v20_payload(m_oracle, version=20, unconditional_wr_persistence=True),
        m_payload,
        mixed.crn_provenance,
        species=mixed.species,
    )
    adv_m = build_crnt_simulation_advisory(m_res, mixed, copy_number_threshold=100.0)
    assert "hybrid" in adv_m.recommended_backends or "pla" in adv_m.recommended_backends
    assert any("TF" in sp for sp in adv_m.stochastic_to_ode_lna_candidates)
    assert any("Gene" in sp for sp in adv_m.low_copy_stochastic_species)
    assert isinstance(adv_m.to_dict(), dict)


def test_analyze_crnt_batch_matches_single_calls(tmp_path, monkeypatch):
    oracle_dir = str(Path(__file__).resolve().parent)
    shim = tmp_path / "fake_batch_analyze.py"
    shim.write_text(
        f"""import json, sys
sys.path.insert(0, {oracle_dir!r})
from _crnt_oracle import analyze_network_data_oracle

def one(nd):
    o = analyze_network_data_oracle(nd)
    return {{
        "version": 20,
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
        "persistenceStructural": o.weakly_reversible,
        "persistenceCertified": o.weakly_reversible and o.deficiency == 0,
        "persistenceSingleLinkage": o.weakly_reversible and o.num_linkage_classes == 1,
        "deficiencyOneConditions": False,
        "noPositivePeriodicOrbitCertified": o.weakly_reversible and o.deficiency == 0,
        "stoichRankTwo": o.stoich_rank == 2,
        "acrSpecies": [],
        "srSignConsistent": False,
        "srPMatrixPointIndep": False,
        "numDiagonalDriveSpecies": 0,
        "gershgorinStabilityMargin": [0, 1] if o.num_species > 0 else None,
        "gershgorinColStabilityMargin": [0, 1] if o.num_species > 0 else None,
        "hopfBoundaryMargin": [-1, 2] if o.num_species == 3 else None,
        "unconditionalWRPersistence": o.weakly_reversible,
        "isConservative": True,
        "oneTerminalSLCPerLinkageClass": True,
        "deficiencyOneHypotheses": False,
    }}

data = json.loads(sys.stdin.read())
if isinstance(data, list):
    print(json.dumps([one(item) for item in data]))
else:
    print(json.dumps(one(data)))
""",
        encoding="utf-8",
    )

    def run_shim(command, **kwargs):
        return subprocess.run([sys.executable, *command], **kwargs)

    monkeypatch.delenv("BNG3_CRNT_LEAN_ROOT", raising=False)
    monkeypatch.setattr(crnt_module, "subprocess", SimpleNamespace(run=run_shim))

    m1 = _load_model(tmp_path, "b.bngl", REVERSIBLE_BINDING_BNGL)
    m2 = _load_model(tmp_path, "s.bngl", SCHLOGL_BNGL)
    m3 = _load_model(tmp_path, "c.bngl", IRREVERSIBLE_CHAIN_BNGL)

    batch = analyze_crnt_batch([m1, m2, m3], analyze_bin=shim)
    assert len(batch) == 3
    for m, res in zip([m1, m2, m3], batch):
        single = m.analyze_crnt(analyze_bin=shim)
        assert res.to_dict() == single.to_dict()


def test_live_crnt_lean_v20_batch_and_d12_certificates(tmp_path):
    """End-to-end live verification against crnt-lean v20 binary and Lean 4 kernel."""
    root = os.environ.get("BNG3_CRNT_LEAN_ROOT")
    if not root:
        return

    binding = _load_model(tmp_path, "binding.bngl", REVERSIBLE_BINDING_BNGL)
    schlogl = _load_model(tmp_path, "schlogl.bngl", SCHLOGL_BNGL)
    chain = _load_model(tmp_path, "chain.bngl", IRREVERSIBLE_CHAIN_BNGL)

    batch = analyze_crnt_batch([binding, schlogl, chain], crnt_lean_root=root)
    assert [r.version for r in batch] == [20, 20, 20]
    assert [r.unconditional_wr_persistence for r in batch] == [True, True, False]
    assert [r.is_conservative for r in batch] == [True, False, True]

    # Live Lean 4 kernel check of non-conservative D12 persistence certificate!
    cert = schlogl.to_crnt_lean_certificate(namespace="CRNT.Generated.LiveSchloglD12")
    verify_crnt_lean_certificate(cert, crnt_lean_root=root)


def test_formal_lean_crnt_export_bridge():
    """Verify formal/lean CRNTBridge.lean emits strict NetworkData JSON matching oracle."""
    if not shutil.which("lake"):
        return
    formal_dir = Path(__file__).resolve().parents[2] / "formal" / "lean"
    bridge = formal_dir / "CRNTBridge.lean"
    assert bridge.is_file(), f"Missing formal/lean bridge: {bridge}"

    proc = subprocess.run(
        ["lake", "env", "lean", "--run", str(bridge)],
        cwd=formal_dir,
        capture_output=True,
        text=True,
        timeout=120,
    )
    assert proc.returncode == 0, proc.stderr or proc.stdout
    records = [
        json.loads(line) for line in proc.stdout.strip().splitlines() if line.strip()
    ]
    assert len(records) >= 2

    for rec in records:
        nd = rec["networkData"]
        n_sp = nd["numSpecies"]
        for rxn in nd["reactions"]:
            assert len(rxn["source"]) == n_sp
            assert len(rxn["target"]) == n_sp
        oracle = analyze_network_data_oracle(nd)
        assert oracle.num_species == n_sp
        assert oracle.num_reactions == len(nd["reactions"])

    # If live crnt-lean is configured, pipe formal/lean JSON into `analyze --strict`!
    crnt_root = os.environ.get("BNG3_CRNT_LEAN_ROOT")
    if crnt_root:
        analyze_bin = Path(crnt_root) / ".lake" / "build" / "bin" / "analyze"
        if analyze_bin.is_file():
            payload = [rec["networkData"] for rec in records]
            res = subprocess.run(
                [str(analyze_bin), "--strict"],
                input=json.dumps(payload),
                capture_output=True,
                text=True,
                timeout=30,
            )
            assert res.returncode == 0, res.stderr
            parsed = json.loads(res.stdout)
            assert len(parsed) == len(records)
            assert all(item["version"] == 20 for item in parsed)

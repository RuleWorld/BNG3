"""Unit tests for the 4 Playground modules ported into BNG3 (#1196):

1. Residual Analysis (analyze_residuals)
2. Posterior Predictive Simulation (posterior_predictive & bayesian_inference extension)
3. MIRIAM Biological Annotations (miriam / annotate_model / export_model)
4. Molecule-Level Mass Balance Validation (check_mass_balance / validate_model / diagnose_model)
"""

from __future__ import annotations

import json
import math

import pytest

from bionetgen.mcp import dispatch_tool, list_tools
from bionetgen.mcp.integrations import (
    UNIPROT_DB,
    annotate_sbml_xml,
    create_uniprot_resolver,
    generate_miriam_block,
    resolve_annotations,
    suggest_miriam_annotations,
)

DECAY_BNGL = """
begin model
begin parameters
  k1 0.25
end parameters
begin molecule types
  A()
end molecule types
begin seed species
  A() 100
end seed species
begin observables
  Molecules A_obs A()
end observables
begin reaction rules
  Decay: A() -> 0 k1
end reaction rules
end model
"""

EGFR_SIGNALING_BNGL = """
begin model
begin parameters
  kf 0.1
  kr 0.05
  kp 0.2
end parameters
begin molecule types
  EGF(r)
  EGFR(L,Y~U~P)
  AKT(S~U~P,ub~0~1)
  ATP()
  UnknownMol(x)
end molecule types
begin seed species
  EGF(r) 50
  EGFR(L,Y~U) 100
  AKT(S~U,ub~0) 50
  ATP() 200
  UnknownMol(x) 10
end seed species
begin observables
  Molecules BoundEGFR EGFR(L!1).EGF(r!1)
  Molecules pEGFR EGFR(Y~P)
end observables
begin reaction rules
  Bind: EGF(r) + EGFR(L) <-> EGF(r!1).EGFR(L!1) kf, kr
  Phos: EGFR(L!+,Y~U) -> EGFR(L!+,Y~P) kp
end reaction rules
end model
"""

COMPLEX_DELETION_BNGL = """
begin model
begin parameters
  kf 0.1
  kdeg 0.05
  ksyn 1.0
end parameters
begin molecule types
  A(b)
  B(a)
end molecule types
begin seed species
  A(b) 100
  B(a) 50
end seed species
begin observables
  Molecules A_obs A()
end observables
begin reaction rules
  Bind: A(b) + B(a) -> A(b!1).B(a!1) kf
  SynthB: 0 -> B(a) ksyn
  DegA: A() -> 0 kdeg
end reaction rules
end model
"""


def test_mcp_exposes_new_ported_tools() -> None:
    tool_names = {t["name"] for t in list_tools(profile="stable")}
    assert {"analyze_residuals", "posterior_predictive", "annotate_model"}.issubset(
        tool_names
    )


def test_analyze_residuals_non_uniform_and_model_driven() -> None:
    # 1. Explicit non-uniform trajectory interpolation (exact piecewise linear match)
    out = dispatch_tool(
        "analyze_residuals",
        {
            "simulation": {
                "times": [0.0, 1.0, 4.0, 10.0],
                "observables": {
                    "A": [10.0, 12.0, 18.0, 30.0],
                    "B": [100.0, 90.0, 60.0, 0.0],
                },
            },
            "experimental_data": [
                {"time": 0.0, "observables": {"A": 10.0, "B": 100.0}},
                {"time": 2.5, "observables": {"A": 15.0, "B": 75.0}},
                {"time": 7.0, "observables": {"A": 24.0, "B": 30.0}},
            ],
        },
    )
    assert out["overall"]["n_points"] == 6
    assert out["overall"]["sse"] == pytest.approx(0.0, abs=1e-12)
    assert out["overall"]["rmse"] == pytest.approx(0.0, abs=1e-12)
    assert out["by_observable"]["A"]["statistics"]["r_squared"] == pytest.approx(
        1.0, abs=1e-12
    )
    assert out["by_observable"]["B"]["statistics"]["r_squared"] == pytest.approx(
        1.0, abs=1e-12
    )
    assert "Good fit" in out["interpretation"]
    assert "approximately symmetric" in out["diagnostics"]["normality_hint"]

    # 2. Model-driven residual analysis against exact analytical decay trajectory
    exact_decay_data = [
        {"time": t, "observables": {"A_obs": 100.0 * math.exp(-0.25 * t)}}
        for t in (0.0, 1.0, 2.5, 4.0)
    ]
    model_out = dispatch_tool(
        "analyze_residuals",
        {
            "code": DECAY_BNGL,
            "experimental_data": exact_decay_data,
            "t_end": 4.0,
            "n_steps": 80,
        },
    )
    assert model_out["overall"]["n_points"] == 4
    assert model_out["overall"]["rmse"] < 0.05
    assert model_out["by_observable"]["A_obs"]["statistics"]["r_squared"] > 0.9999
    assert "Good fit" in model_out["interpretation"]

    # 3. Poor fit and skewed residuals
    poor_out = dispatch_tool(
        "analyze_residuals",
        {
            "simulation": {
                "data": [
                    {"time": 0.0, "X": 10.0},
                    {"time": 1.0, "X": 10.0},
                    {"time": 2.0, "X": 10.0},
                    {"time": 3.0, "X": 10.0},
                    {"time": 4.0, "X": 10.0},
                ]
            },
            "experimental_data": [
                {"time": 0.0, "observables": {"X": 10.0}},
                {"time": 1.0, "observables": {"X": 10.0}},
                {"time": 2.0, "observables": {"X": 10.0}},
                {"time": 3.0, "observables": {"X": 10.0}},
                {"time": 4.0, "observables": {"X": 110.0}},
            ],
        },
    )
    assert poor_out["diagnostics"]["skewness"] > 1.0
    assert "highly skewed" in poor_out["diagnostics"]["normality_hint"]
    assert "Moderate fit" in poor_out["interpretation"]


def test_posterior_predictive_ode_ssa_and_bayesian_integration() -> None:
    particles = [
        {"params": {"k1": 0.15}, "weight": 0.1},
        {"params": {"k1": 0.25}, "weight": 0.5},
        {"params": {"k1": 0.35}, "weight": 0.3},
        {"params": {"k1": 0.45}, "weight": 0.1},
    ]

    # Deterministic ODE posterior predictive
    ppc1 = dispatch_tool(
        "posterior_predictive",
        {
            "code": DECAY_BNGL,
            "particles": particles,
            "n_samples": 30,
            "t_end": 4.0,
            "n_steps": 8,
            "credible_levels": [0.5, 0.9, 0.95],
            "method": "ode",
            "seed": 12345,
            "keep_trajectories": True,
        },
    )
    ppc2 = dispatch_tool(
        "posterior_predictive",
        {
            "code": DECAY_BNGL,
            "particles": particles,
            "n_samples": 30,
            "t_end": 4.0,
            "n_steps": 8,
            "credible_levels": [0.5, 0.9, 0.95],
            "method": "ode",
            "seed": 12345,
            "keep_trajectories": True,
        },
    )
    assert ppc1 == ppc2
    assert ppc1["n_successful"] == 30
    assert ppc1["n_failed"] == 0
    assert len(ppc1["times"]) == 9
    obs = ppc1["observables"]["A_obs"]
    assert len(obs["trajectories"]) == 30
    assert [b["level"] for b in obs["bands"]] == [0.5, 0.9, 0.95]
    # Nested credible bands at t_end
    b50, b90, b95 = obs["bands"]
    assert b95["lower"][-1] <= b90["lower"][-1] <= b50["lower"][-1] <= obs["median"][-1]
    assert obs["median"][-1] <= b50["upper"][-1] <= b90["upper"][-1] <= b95["upper"][-1]

    # SSA mode with multiple replicates
    ssa_ppc = dispatch_tool(
        "posterior_predictive",
        {
            "code": DECAY_BNGL,
            "particles": particles,
            "n_samples": 5,
            "t_end": 2.0,
            "n_steps": 4,
            "method": "ssa",
            "ssa_replicates": 2,
            "seed": 99,
        },
    )
    assert ssa_ppc["n_successful"] == 10
    assert ssa_ppc["n_failed"] == 0
    assert "trajectories" not in ssa_ppc["observables"]["A_obs"]

    # Integrated bayesian_inference with include_posterior_predictive=True
    synth_data = [
        {"time": t, "observables": {"A_obs": 100.0 * math.exp(-0.30 * t)}}
        for t in (0.0, 1.0, 2.0, 4.0)
    ]
    bayes = dispatch_tool(
        "bayesian_inference",
        {
            "code": DECAY_BNGL,
            "priors": [
                {"name": "k1", "distribution": "uniform", "min": 0.1, "max": 0.6}
            ],
            "data": synth_data,
            "n_particles": 16,
            "n_populations": 2,
            "seed": 42,
            "include_posterior_predictive": True,
            "ppc_samples": 12,
            "ppc_n_steps": 8,
        },
    )
    assert len(bayes["particles"]) >= 8
    assert "posterior_predictive" in bayes
    assert bayes["posterior_predictive"]["n_successful"] == 12
    assert "A_obs" in bayes["posterior_predictive"]["observables"]


def test_miriam_annotations_offline_online_fallback_and_sbml() -> None:
    # Static dictionary covers canonical signaling families + small molecules
    assert len(UNIPROT_DB) >= 100

    # Pattern stripping, case-insensitive lookup, Reactome pathway, and GO inference
    egfr_anns = suggest_miriam_annotations("egfr(L,Y~U~P)", components=["L", "Y~U~P"])
    resources = [r for ann in egfr_anns for r in ann["resources"]]
    assert "https://identifiers.org/uniprot:P00533" in resources
    assert "https://identifiers.org/reactome:R-HSA-177929" in resources
    assert "https://identifiers.org/go/GO:0006468" in resources

    # Ubiquitination + phosphorylation GO inference and CHEBI small molecules
    akt_anns = suggest_miriam_annotations("AKT", components=["S~U~P", "ub~0~1"])
    akt_res = [r for ann in akt_anns for r in ann["resources"]]
    assert "https://identifiers.org/uniprot:P31749" in akt_res
    assert "https://identifiers.org/go/GO:0006468" in akt_res
    assert "https://identifiers.org/go/GO:0016567" in akt_res

    atp_anns = suggest_miriam_annotations("ATP")
    assert atp_anns[0]["resources"] == ["https://identifiers.org/chebi/CHEBI:15422"]

    # RDF block generation with XML escaping
    rdf = generate_miriam_block("sp_EGFR", egfr_anns)
    assert "<rdf:RDF" in rdf
    assert 'rdf:about="#sp_EGFR"' in rdf
    assert "<bqbiol:is>" in rdf
    assert "<bqbiol:isPartOf>" in rdf
    assert "<bqbiol:isVersionOf>" in rdf
    assert generate_miriam_block("sp_empty", []) == ""

    # Online UniProt resolver with mocked HTTP + fallback to offline dictionary on error/miss
    def fake_uniprot_get(url: str, timeout: float = 10.0) -> str:
        assert "rest.uniprot.org/uniprotkb/search" in url
        if "NOVELGENE" in url:
            return json.dumps({"results": [{"primaryAccession": "Q99999"}]})
        if "EGFR" in url:
            raise RuntimeError("simulated offline network")
        return json.dumps({"results": []})

    resolver = create_uniprot_resolver(http_get_fn=fake_uniprot_get)
    resolved = resolve_annotations(
        ["NOVELGENE", "EGFR", "UnknownMol"], resolver=resolver
    )
    assert resolved["NOVELGENE"][0]["resources"] == [
        "https://identifiers.org/uniprot:Q99999"
    ]
    assert any(
        "https://identifiers.org/uniprot:P00533" in ann["resources"]
        for ann in resolved["EGFR"]
    )
    assert resolved["UnknownMol"] == []

    # MCP annotate_model and export_model(format="annotations")
    ann_out = dispatch_tool("annotate_model", {"code": EGFR_SIGNALING_BNGL})
    export_ann_out = dispatch_tool(
        "export_model", {"code": EGFR_SIGNALING_BNGL, "format": "annotations"}
    )
    assert ann_out == export_ann_out
    assert ann_out["annotated_count"] == 4
    assert "EGFR" in ann_out["rdf_blocks"]
    assert "GO:0006468" in ann_out["rdf_blocks"]["EGFR"]
    assert "GO:0016567" in ann_out["rdf_blocks"]["AKT"]
    assert "CHEBI:15422" in ann_out["rdf_blocks"]["ATP"]
    assert "UnknownMol" not in ann_out["rdf_blocks"]

    # SBML enrichment via export_model(format="sbml", annotate=True)
    sbml_out = dispatch_tool(
        "export_model",
        {"code": EGFR_SIGNALING_BNGL, "format": "sbml", "annotate": True},
    )
    assert "https://identifiers.org/uniprot:P00533" in sbml_out["content"]
    assert "https://identifiers.org/chebi/CHEBI:15422" in sbml_out["content"]

    # Direct annotate_sbml_xml leaves unknown species untouched
    raw_sbml = '<listOfSpecies><species id="S1" name="UnknownMol(x)"/></listOfSpecies>'
    assert annotate_sbml_xml(raw_sbml, ann_out["annotations"]) == raw_sbml


def test_mass_balance_validation_and_diagnostics() -> None:
    # 1. Balanced model produces zero mass-balance warnings
    bal_val = dispatch_tool("validate_model", {"code": EGFR_SIGNALING_BNGL})
    assert bal_val["valid"] is True
    assert bal_val["mass_balance"] == []
    assert not any(w["code"] == "MASS_BALANCE_IMBALANCE" for w in bal_val["warnings"])

    # 2. Rule-level imbalance detection
    val = dispatch_tool("validate_model", {"code": COMPLEX_DELETION_BNGL})
    assert val["valid"] is True
    assert len(val["mass_balance"]) == 2
    by_rule = {item["ruleName"]: item for item in val["mass_balance"]}
    assert by_rule["SynthB"]["deltas"] == {"B": 1}
    assert "B: 0 -> 1 (+1)" in by_rule["SynthB"]["issue"]
    assert by_rule["DegA"]["deltas"] == {"A": -1}
    assert "A: 1 -> 0 (-1)" in by_rule["DegA"]["issue"]
    assert any(w["code"] == "MASS_BALANCE_IMBALANCE" for w in val["warnings"])

    # 3. Expanded-reaction imbalance catches hidden B destruction when complex A.B is deleted
    val_exp = dispatch_tool(
        "validate_model",
        {"code": COMPLEX_DELETION_BNGL, "check_expanded_reactions": True},
    )
    reaction_issues = [i for i in val_exp["mass_balance"] if i["source"] == "reaction"]
    assert any(
        i["deltas"].get("A") == -1 and i["deltas"].get("B") == -1
        for i in reaction_issues
    )

    # 4. diagnose_model wires both mass_balance and residuals (when experimental_data provided)
    diag = dispatch_tool(
        "diagnose_model",
        {
            "code": DECAY_BNGL,
            "t_end": 4.0,
            "n_steps": 20,
            "experimental_data": [
                {"time": 0.0, "observables": {"A_obs": 100.0}},
                {"time": 2.0, "observables": {"A_obs": 100.0 * math.exp(-0.5)}},
            ],
        },
    )
    assert diag["valid"] is True
    assert len(diag["mass_balance"]) == 1
    assert diag["mass_balance"][0]["ruleName"] == "Decay"
    assert "residuals" in diag
    assert diag["residuals"]["overall"]["rmse"] < 0.05

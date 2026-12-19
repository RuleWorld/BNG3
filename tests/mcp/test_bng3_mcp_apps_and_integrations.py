"""Tests for migrated Playground MCP Apps UI, RuleHub resources, PEtab, and Pathway Commons."""

from __future__ import annotations

import json
from pathlib import Path

from bionetgen.mcp import (
    CONTACT_MAP_APP_URI,
    MCP_APP_MIME_TYPE,
    MCP_APPS_EXTENSION_ID,
    MODEL_STRUCTURE_APP_URI,
    PARAMETER_SCAN_APP_URI,
    SIMULATION_APP_URI,
    VALIDATION_APP_URI,
    dispatch_tool,
    handle_jsonrpc_request,
    list_app_resources,
    read_app_resource,
)
from bionetgen.mcp import integrations as mcp_integrations

BINDING_BNGL = """
begin model
begin parameters
  kf 0.1
  kr 0.05
end parameters
begin molecule types
  A(b,p~u~p)
  B(a)
end molecule types
begin seed species
  A(b,p~u) 100
  B(a) 50
end seed species
begin observables
  Molecules FreeA A(b)
  Molecules Bound A(b!1).B(a!1)
end observables
begin reaction rules
  Bind: A(b) + B(a) <-> A(b!1).B(a!1) kf, kr
  Phos: A(p~u) -> A(p~p) 0.2
end reaction rules
end model
"""


def test_initialize_advertises_apps_and_resources() -> None:
    resp = handle_jsonrpc_request(
        {
            "jsonrpc": "2.0",
            "id": 1,
            "method": "initialize",
            "params": {"protocolVersion": "2026-07-28"},
        }
    )
    assert resp is not None
    res = resp["result"]
    assert res["protocolVersion"] == "2026-07-28"
    assert "resources" in res["capabilities"]
    assert MCP_APPS_EXTENSION_ID in res["capabilities"]["extensions"]


def test_mcp_app_resources_list_and_read_exact_playground_ui() -> None:
    expected_uris = {
        MODEL_STRUCTURE_APP_URI,
        SIMULATION_APP_URI,
        CONTACT_MAP_APP_URI,
        PARAMETER_SCAN_APP_URI,
        VALIDATION_APP_URI,
    }
    app_res = list_app_resources()
    assert {r["uri"] for r in app_res} == expected_uris

    list_resp = handle_jsonrpc_request(
        {"jsonrpc": "2.0", "id": 2, "method": "resources/list", "params": {}}
    )
    assert list_resp is not None
    all_uris = {r["uri"] for r in list_resp["result"]["resources"]}
    assert expected_uris.issubset(all_uris)
    # Bundled RuleHub catalog resources are also listed
    assert any(u.startswith("rulehub://model/") for u in all_uris)

    for uri in expected_uris:
        read_resp = handle_jsonrpc_request(
            {
                "jsonrpc": "2.0",
                "id": 3,
                "method": "resources/read",
                "params": {"uri": uri},
            }
        )
        assert read_resp is not None
        contents = read_resp["result"]["contents"]
        assert len(contents) == 1
        item = contents[0]
        assert item["uri"] == uri
        assert item["mimeType"] == MCP_APP_MIME_TYPE
        assert item["_meta"]["ui"]["prefersBorder"] is True
        assert (
            "<!doctype html>" in item["text"].lower() or "<html" in item["text"].lower()
        )
        assert len(item["text"]) > 100_000


def test_ui_tools_advertise_app_uris_and_emit_playground_result_adapter_shapes() -> (
    None
):
    tools_resp = handle_jsonrpc_request(
        {"jsonrpc": "2.0", "id": 4, "method": "tools/list", "params": {}},
        profile="stable",
    )
    assert tools_resp is not None
    by_name = {t["name"]: t for t in tools_resp["result"]["tools"]}
    assert (
        by_name["parse_bngl"]["_meta"]["ui"]["resourceUri"] == MODEL_STRUCTURE_APP_URI
    )
    assert by_name["simulate"]["_meta"]["ui"]["resourceUri"] == SIMULATION_APP_URI
    assert (
        by_name["get_contact_map"]["_meta"]["ui"]["resourceUri"] == CONTACT_MAP_APP_URI
    )
    assert (
        by_name["parameter_scan"]["_meta"]["ui"]["resourceUri"]
        == PARAMETER_SCAN_APP_URI
    )
    assert by_name["validate_model"]["_meta"]["ui"]["resourceUri"] == VALIDATION_APP_URI
    assert {"import_petab", "search_models", "query_pathway_commons"}.issubset(by_name)

    # 1. parse_bngl -> ModelParsePayload
    parsed = dispatch_tool("parse_bngl", {"code": BINDING_BNGL})
    assert parsed["success"] is True
    assert isinstance(parsed["errors"], list)
    assert isinstance(parsed["model"]["reactionRules"], list)
    assert len(parsed["regulatoryGraph"]["nodes"]) >= 2
    assert len(parsed["influenceGraph"]["nodes"]) == 2

    # 2. simulate -> SimulationPayload
    sim = dispatch_tool(
        "simulate", {"code": BINDING_BNGL, "method": "ode", "t_end": 5.0, "n_steps": 10}
    )
    assert isinstance(sim["headers"], list) and "time" in sim["headers"]
    assert isinstance(sim["data"], list) and len(sim["data"]) == 11

    # 3. get_contact_map -> ContactMapPayload
    cmap = dispatch_tool("get_contact_map", {"code": BINDING_BNGL})
    assert isinstance(cmap["nodes"], list) and len(cmap["nodes"]) >= 5
    assert isinstance(cmap["edges"], list) and len(cmap["edges"]) >= 2
    edge_types = {e["interactionType"] for e in cmap["edges"]}
    assert "binding" in edge_types
    assert "state_change" in edge_types

    # 4. parameter_scan -> ParameterScanPayload
    scan = dispatch_tool(
        "parameter_scan",
        {
            "code": BINDING_BNGL,
            "parameter": "kf",
            "start": 0.05,
            "end": 0.2,
            "steps": 3,
            "t_end": 2.0,
        },
    )
    assert scan["mode"] == "1d"
    assert scan["parameter"] == "kf"
    assert len(scan["xValues"]) == 3
    assert "FreeA" in scan["observables"]

    # 5. validate_model -> ValidationPayload
    val = dispatch_tool("validate_model", {"code": BINDING_BNGL})
    assert val["valid"] is True
    assert val["parseSuccess"] is True
    assert isinstance(val["summary"], dict)
    assert val["summary"]["errors"] == 0
    assert isinstance(val["errors"], list)
    assert isinstance(val["warnings"], list)
    assert isinstance(val["info"], list)


def test_search_models_and_rulehub_resource_read(monkeypatch, tmp_path: Path) -> None:
    call_resp = handle_jsonrpc_request(
        {
            "jsonrpc": "2.0",
            "id": 5,
            "method": "tools/call",
            "params": {
                "name": "search_models",
                "arguments": {"query": "fceri", "limit": 5},
            },
        }
    )
    assert call_resp is not None
    res = call_resp["result"]
    assert res["isError"] is False
    sc = res["structuredContent"]
    assert sc["returned"] >= 1
    first = sc["results"][0]
    assert first["resource_uri"].startswith("rulehub://model/")
    # resource_link content entries emitted alongside text JSON
    assert any(c.get("type") == "resource_link" for c in res["content"])

    # Templates endpoint advertises rulehub://model/{id}
    tmpl_resp = handle_jsonrpc_request(
        {"jsonrpc": "2.0", "id": 6, "method": "resources/templates/list", "params": {}}
    )
    assert tmpl_resp is not None
    assert any(
        t["uriTemplate"] == "rulehub://model/{id}"
        for t in tmpl_resp["result"]["resourceTemplates"]
    )

    # Local RULEHUB_ROOT serves exact model offline
    rel_file = tmp_path / first["path"]
    rel_file.parent.mkdir(parents=True, exist_ok=True)
    rel_file.write_text(BINDING_BNGL, encoding="utf-8")
    monkeypatch.setenv("RULEHUB_ROOT", str(tmp_path))

    read_resp = handle_jsonrpc_request(
        {
            "jsonrpc": "2.0",
            "id": 7,
            "method": "resources/read",
            "params": {"uri": first["resource_uri"]},
        }
    )
    assert read_resp is not None
    item = read_resp["result"]["contents"][0]
    assert item["mimeType"] == "text/x-bngl"
    assert "begin model" in item["text"]
    assert item["_meta"]["rulehub"]["model_id"] == first["id"]


def test_import_petab_inline_tables() -> None:
    params_tsv = "\n".join(
        [
            "parameterId\tparameterScale\tlowerBound\tupperBound\tnominalValue\testimate",
            "kf\tlin\t0.01\t1.0\t0.15\t1",
        ]
    )
    meas_tsv = "\n".join(
        [
            "observableId\tsimulationConditionId\tmeasurement\ttime",
            "FreeA\tc1\t100.0\t0.0",
            "FreeA\tc1\t60.0\t1.0",
            "FreeA\tc1\t52.0\t2.0",
        ]
    )
    out = dispatch_tool(
        "import_petab",
        {
            "code": BINDING_BNGL,
            "petab_parameters": params_tsv,
            "petab_measurements": meas_tsv,
            "max_iterations": 20,
        },
    )
    assert out["n_parameters_estimated"] == 1
    assert out["n_measurements"] == 3
    assert "kf" in out["best_parameters"]


def test_query_pathway_commons_mocked(monkeypatch) -> None:
    def fake_get(url: str, timeout: float = 15.0) -> str:
        if "/graph?" in url:
            return "A\tcontrols-state-change-of\tB\nA\tin-complex-with\tC\n"
        return json.dumps(
            {
                "searchHit": [
                    {
                        "name": "A and B signaling",
                        "dataSource": ["Reactome"],
                        "excerpt": "A binds B in signaling",
                    }
                ]
            }
        )

    monkeypatch.setattr(mcp_integrations, "_http_get_text", fake_get)
    out = dispatch_tool("query_pathway_commons", {"code": BINDING_BNGL})
    assert len(out["confirmed_interactions"]) == 1
    assert out["confirmed_interactions"][0]["source"] == "A"
    assert out["confirmed_interactions"][0]["target"] == "B"
    assert len(out["shared_pathways"]) == 1
    assert out["unknown_molecules"] == []

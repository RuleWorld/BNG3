"""MCP Apps resources and Playground-compatible graph/view payload builders."""

from __future__ import annotations

from functools import lru_cache
import gzip
from pathlib import Path
import re
from typing import Any, Dict, List, Tuple

MCP_APPS_EXTENSION_ID = "io.modelcontextprotocol/ui"
MCP_APP_MIME_TYPE = "text/html;profile=mcp-app"
MCP_APP_RESOURCE_URI_META_KEY = "ui/resourceUri"

MODEL_STRUCTURE_APP_URI = "ui://bngplayground/model-structure.html"
SIMULATION_APP_URI = "ui://bngplayground/simulation.html"
CONTACT_MAP_APP_URI = "ui://bngplayground/contact-map.html"
PARAMETER_SCAN_APP_URI = "ui://bngplayground/parameter-scan.html"
VALIDATION_APP_URI = "ui://bngplayground/validation.html"

_APP_BUNDLE_PATH = Path(__file__).resolve().parent / "assets" / "bng-results.html.gz"

_APP_RESOURCE_META: Dict[str, Any] = {
    "ui": {
        "csp": {
            "connectDomains": [],
            "resourceDomains": [],
            "frameDomains": [],
            "baseUriDomains": [],
        },
        "prefersBorder": True,
    }
}

_APP_RESOURCES: Tuple[Dict[str, Any], ...] = (
    {
        "uri": MODEL_STRUCTURE_APP_URI,
        "name": "bngplayground-model-structure",
        "title": "BioNetGen model structure",
        "description": "Interactive regulatory graph, model inventory, and reaction-rule browser.",
        "mimeType": MCP_APP_MIME_TYPE,
        "_meta": _APP_RESOURCE_META,
    },
    {
        "uri": SIMULATION_APP_URI,
        "name": "bngplayground-simulation-results",
        "title": "BioNetGen simulation results",
        "description": "Interactive trajectory explorer for BioNetGen simulation output.",
        "mimeType": MCP_APP_MIME_TYPE,
        "_meta": _APP_RESOURCE_META,
    },
    {
        "uri": CONTACT_MAP_APP_URI,
        "name": "bngplayground-contact-map",
        "title": "BioNetGen contact map",
        "description": "Interactive contact-map viewer for BioNetGen models.",
        "mimeType": MCP_APP_MIME_TYPE,
        "_meta": _APP_RESOURCE_META,
    },
    {
        "uri": PARAMETER_SCAN_APP_URI,
        "name": "bngplayground-parameter-scan",
        "title": "BioNetGen parameter scan",
        "description": "Interactive response curves and two-parameter heatmaps.",
        "mimeType": MCP_APP_MIME_TYPE,
        "_meta": _APP_RESOURCE_META,
    },
    {
        "uri": VALIDATION_APP_URI,
        "name": "bngplayground-validation",
        "title": "BioNetGen validation report",
        "description": "Model validity, parser diagnostics, warnings, and NFsim compatibility.",
        "mimeType": MCP_APP_MIME_TYPE,
        "_meta": _APP_RESOURCE_META,
    },
)

_APP_RESOURCE_BY_URI: Dict[str, Dict[str, Any]] = {
    item["uri"]: item for item in _APP_RESOURCES
}

_MOL_RE = re.compile(r"([A-Za-z_][A-Za-z0-9_]*)\(([^)]*)\)")


def create_app_tool_meta(resource_uri: str) -> Dict[str, Any]:
    """Build MCP Apps tool metadata binding a tool to its interactive HTML view."""
    return {
        "ui": {"resourceUri": resource_uri},
        MCP_APP_RESOURCE_URI_META_KEY: resource_uri,
    }


def is_app_resource_uri(uri: str) -> bool:
    """Return True if ``uri`` is one of the registered MCP App resources."""
    return uri in _APP_RESOURCE_BY_URI


def list_app_resources() -> List[Dict[str, Any]]:
    """Return descriptors for all interactive MCP App resources."""
    return [
        {
            "uri": item["uri"],
            "name": item["name"],
            "title": item["title"],
            "description": item["description"],
            "mimeType": item["mimeType"],
            "_meta": {
                "ui": {
                    "csp": {k: list(v) for k, v in item["_meta"]["ui"]["csp"].items()},
                    "prefersBorder": True,
                }
            },
        }
        for item in _APP_RESOURCES
    ]


@lru_cache(maxsize=1)
def load_app_bundle() -> str:
    """Decompress and return the bundled single-file Playground MCP App HTML."""
    if not _APP_BUNDLE_PATH.is_file():
        raise FileNotFoundError(
            f"Bundled MCP App UI asset is missing: {_APP_BUNDLE_PATH}"
        )
    with gzip.open(_APP_BUNDLE_PATH, "rt", encoding="utf-8") as handle:
        return handle.read()


def read_app_resource(uri: str) -> Dict[str, Any]:
    """Build a ``resources/read`` response for an MCP App URI."""
    descriptor = _APP_RESOURCE_BY_URI.get(uri)
    if descriptor is None:
        raise KeyError(f"Unknown MCP App resource: {uri}")
    html = load_app_bundle()
    return {
        "contents": [
            {
                "uri": uri,
                "mimeType": MCP_APP_MIME_TYPE,
                "text": html,
                "_meta": descriptor["_meta"],
            }
        ]
    }


def _extract_bonds_and_states(
    pattern: str,
) -> Tuple[Dict[str, List[Tuple[str, str]]], Dict[Tuple[str, str], set]]:
    """Parse molecule(comp~state!bond) tokens from a BNGL species/pattern string."""
    bonds: Dict[str, List[Tuple[str, str]]] = {}
    states: Dict[Tuple[str, str], set] = {}
    for mol_name, body in _MOL_RE.findall(pattern):
        if not body.strip():
            continue
        for raw_comp in body.split(","):
            token = raw_comp.strip()
            if not token:
                continue
            comp_part = token.split("!")[0]
            bond_parts = token.split("!")[1:]
            if "~" in comp_part:
                comp_name, state_name = comp_part.split("~", 1)
                comp_name = comp_name.strip()
                state_name = state_name.strip()
                if state_name and state_name != "?":
                    states.setdefault((mol_name, comp_name), set()).add(state_name)
            else:
                comp_name = comp_part.strip()
            for bond_id in bond_parts:
                b = bond_id.strip()
                if b and b not in ("+", "?"):
                    bonds.setdefault(b, []).append((mol_name, comp_name))
    return bonds, states


def build_contact_map_graph(model: Any) -> Dict[str, Any]:
    """Build Playground-compatible ContactMapViewer ``nodes`` and ``edges``."""
    nodes: List[Dict[str, Any]] = []
    node_ids: set = set()

    for mt_idx, mt in enumerate(model.molecule_types):
        mol_id = f"{mt_idx}"
        node_ids.add(mol_id)
        nodes.append(
            {
                "id": mol_id,
                "label": mt.name,
                "type": "molecule",
                "isGroup": len(mt.components) > 0,
            }
        )
        for c_idx, comp in enumerate(mt.components):
            comp_id = f"{mt_idx}.{c_idx}"
            node_ids.add(comp_id)
            nodes.append(
                {
                    "id": comp_id,
                    "label": comp.name,
                    "type": "component",
                    "parent": mol_id,
                    "isGroup": len(comp.allowed_states) > 0,
                }
            )
            for s_idx, state in enumerate(comp.allowed_states):
                state_id = f"{mt_idx}.{c_idx}.{s_idx}"
                node_ids.add(state_id)
                nodes.append(
                    {
                        "id": state_id,
                        "label": state,
                        "type": "state",
                        "parent": comp_id,
                    }
                )

    comp_lookup: Dict[Tuple[str, str], str] = {}
    state_lookup: Dict[Tuple[str, str, str], str] = {}
    for mt_idx, mt in enumerate(model.molecule_types):
        for c_idx, comp in enumerate(mt.components):
            comp_lookup[(mt.name, comp.name)] = f"{mt_idx}.{c_idx}"
            for s_idx, state in enumerate(comp.allowed_states):
                state_lookup[(mt.name, comp.name, state)] = f"{mt_idx}.{c_idx}.{s_idx}"

    edge_map: Dict[Tuple[str, str, str], Dict[str, Any]] = {}
    for r_idx, rule in enumerate(model.reaction_rules):
        rule_id = f"rule_{r_idx}"
        rule_label = rule.label or f"Rule {r_idx + 1}"
        all_patterns = list(rule.reactant_patterns) + list(rule.product_patterns)
        r_states: Dict[Tuple[str, str], set] = {}
        p_states: Dict[Tuple[str, str], set] = {}

        for pat in rule.reactant_patterns:
            bonds, st = _extract_bonds_and_states(pat)
            for k, v in st.items():
                r_states.setdefault(k, set()).update(v)
            for endpoints in bonds.values():
                if len(endpoints) == 2:
                    a, b = sorted(endpoints)
                    src_id = comp_lookup.get(a)
                    dst_id = comp_lookup.get(b)
                    if src_id and dst_id:
                        key = (src_id, dst_id, "binding")
                        entry = edge_map.setdefault(
                            key,
                            {
                                "from": src_id,
                                "to": dst_id,
                                "interactionType": "binding",
                                "componentPair": [f"{a[0]}.{a[1]}", f"{b[0]}.{b[1]}"],
                                "ruleIds": [],
                                "ruleLabels": [],
                            },
                        )
                        if rule_id not in entry["ruleIds"]:
                            entry["ruleIds"].append(rule_id)
                            entry["ruleLabels"].append(rule_label)

        for pat in rule.product_patterns:
            bonds, st = _extract_bonds_and_states(pat)
            for k, v in st.items():
                p_states.setdefault(k, set()).update(v)
            for endpoints in bonds.values():
                if len(endpoints) == 2:
                    a, b = sorted(endpoints)
                    src_id = comp_lookup.get(a)
                    dst_id = comp_lookup.get(b)
                    if src_id and dst_id:
                        key = (src_id, dst_id, "binding")
                        entry = edge_map.setdefault(
                            key,
                            {
                                "from": src_id,
                                "to": dst_id,
                                "interactionType": "binding",
                                "componentPair": [f"{a[0]}.{a[1]}", f"{b[0]}.{b[1]}"],
                                "ruleIds": [],
                                "ruleLabels": [],
                            },
                        )
                        if rule_id not in entry["ruleIds"]:
                            entry["ruleIds"].append(rule_id)
                            entry["ruleLabels"].append(rule_label)

        for (mol_name, comp_name), before_states in r_states.items():
            after_states = p_states.get((mol_name, comp_name), set())
            for s1 in before_states:
                for s2 in after_states:
                    if s1 != s2:
                        src_id = state_lookup.get((mol_name, comp_name, s1))
                        dst_id = state_lookup.get((mol_name, comp_name, s2))
                        if src_id and dst_id:
                            key = (src_id, dst_id, "state_change")
                            entry = edge_map.setdefault(
                                key,
                                {
                                    "from": src_id,
                                    "to": dst_id,
                                    "interactionType": "state_change",
                                    "ruleIds": [],
                                    "ruleLabels": [],
                                },
                            )
                            if rule_id not in entry["ruleIds"]:
                                entry["ruleIds"].append(rule_id)
                                entry["ruleLabels"].append(rule_label)

        _ = all_patterns

    return {"nodes": nodes, "edges": list(edge_map.values())}


def build_structure_graphs(model: Any) -> Tuple[Dict[str, Any], Dict[str, Any]]:
    """Build Playground-compatible ``regulatoryGraph`` and ``influenceGraph`` dicts."""
    reg_nodes: List[Dict[str, Any]] = []
    reg_edges: List[Dict[str, Any]] = []
    atom_ids: set = set()

    inf_nodes: List[Dict[str, Any]] = []
    inf_edges: List[Dict[str, Any]] = []

    rule_consumes: List[set] = []
    rule_produces: List[set] = []

    for idx, rule in enumerate(model.reaction_rules):
        rule_id = f"rule_{idx}"
        rule_name = rule.label or f"Rule {idx + 1}"
        arrow = "<->" if rule.is_bidirectional else "->"
        expr = f"{' + '.join(rule.reactant_patterns) or '0'} {arrow} {' + '.join(rule.product_patterns) or '0'}"
        reg_nodes.append(
            {"id": rule_id, "type": "rule", "label": rule_name, "details": expr}
        )
        inf_nodes.append(
            {"ruleIndex": idx, "ruleName": rule_name, "ruleExpression": expr}
        )

        r_atoms = {
            p.strip() for p in rule.reactant_patterns if p.strip() and p.strip() != "0"
        }
        p_atoms = {
            p.strip() for p in rule.product_patterns if p.strip() and p.strip() != "0"
        }
        rule_consumes.append(r_atoms)
        rule_produces.append(p_atoms)

        for atom in sorted(r_atoms | p_atoms):
            atom_node_id = f"atom:{atom}"
            if atom_node_id not in atom_ids:
                atom_ids.add(atom_node_id)
                reg_nodes.append({"id": atom_node_id, "type": "atom", "label": atom})
            if atom in r_atoms and atom in p_atoms:
                reg_edges.append(
                    {"from": atom_node_id, "to": rule_id, "edgeType": "modifies"}
                )
            elif atom in r_atoms:
                reg_edges.append(
                    {"from": atom_node_id, "to": rule_id, "edgeType": "consumes"}
                )
            elif atom in p_atoms:
                reg_edges.append(
                    {"from": rule_id, "to": atom_node_id, "edgeType": "produces"}
                )

    for i in range(len(model.reaction_rules)):
        for j in range(len(model.reaction_rules)):
            if i == j:
                continue
            shared_prod = rule_produces[i] & rule_consumes[j]
            shared_comp = rule_consumes[i] & rule_consumes[j]
            act = 1 if shared_prod else 0
            inh = 1 if shared_comp and not shared_prod else 0
            if act or inh:
                reasons: List[str] = []
                if shared_prod:
                    reasons.append(f"produces {', '.join(sorted(shared_prod))}")
                if inh:
                    reasons.append(f"competes for {', '.join(sorted(shared_comp))}")
                inf_edges.append(
                    {
                        "sourceRuleIndex": i,
                        "targetRuleIndex": j,
                        "activation": act,
                        "inhibition": inh,
                        "reasons": reasons,
                    }
                )

    return (
        {"nodes": reg_nodes, "edges": reg_edges},
        {"nodes": inf_nodes, "edges": inf_edges},
    )

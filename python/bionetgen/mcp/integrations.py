"""PEtab import and Pathway Commons MCP tool implementations backed by native BNG3."""

from __future__ import annotations

import csv
import io
import json
from typing import Any, Dict, List, Optional, Tuple
from urllib.parse import urlencode
from urllib.request import Request, urlopen

from bionetgen.mcp.analysis_helpers import fit_parameters_impl
from bionetgen.mcp.miriam import (
    PROCESS_GO,
    REACTOME_PATHWAYS,
    UNIPROT_DB,
    annotate_sbml_xml,
    create_uniprot_resolver,
    generate_miriam_block,
    infer_go_annotations,
    resolve_annotations,
    suggest_miriam_annotations,
)
from bionetgen.mcp.validation import parse_bngl_model, resolve_local_path

_PC2_BASE_URL = "https://www.pathwaycommons.org/pc2"


def _parse_tsv_rows(tsv_text: str) -> List[Dict[str, str]]:
    reader = csv.DictReader(io.StringIO(tsv_text.strip()), delimiter="\t")
    return [
        {str(k).strip(): str(v).strip() for k, v in row.items() if k is not None}
        for row in reader
        if any(str(v or "").strip() for v in row.values())
    ]


def _parse_inline_petab(
    params_tsv: str,
    measurements_tsv: str,
    conditions_tsv: Optional[str] = None,
) -> Tuple[Dict[str, Dict[str, float]], List[Dict[str, Any]], List[str]]:
    warnings: List[str] = []
    param_rows = _parse_tsv_rows(params_tsv)
    meas_rows = _parse_tsv_rows(measurements_tsv)

    if conditions_tsv and conditions_tsv.strip():
        cond_rows = _parse_tsv_rows(conditions_tsv)
        if len(cond_rows) > 1:
            warnings.append(
                f"Parsed {len(cond_rows)} PEtab conditions; inline fit uses baseline condition parameters."
            )

    param_bounds: Dict[str, Dict[str, float]] = {}
    for row in param_rows:
        pid = row.get("parameterId") or row.get("parameter_id") or ""
        if not pid:
            continue
        estimate_flag = row.get("estimate", "1").strip().lower()
        if estimate_flag in ("0", "false", "no"):
            continue
        lb = float(row.get("lowerBound") or row.get("lower_bound") or 1e-6)
        ub = float(row.get("upperBound") or row.get("upper_bound") or 1e3)
        nom = float(
            row.get("nominalValue") or row.get("nominal_value") or (lb + ub) * 0.5
        )
        param_bounds[pid] = {"min": lb, "max": ub, "initial": nom}

    grouped: Dict[float, Dict[str, float]] = {}
    n_measurements = 0
    for row in meas_rows:
        obs_id = row.get("observableId") or row.get("observable_id") or ""
        time_raw = row.get("time")
        meas_raw = row.get("measurement")
        if not obs_id or time_raw in (None, "") or meas_raw in (None, ""):
            continue
        t_val = float(time_raw)
        y_val = float(meas_raw)
        grouped.setdefault(t_val, {})[obs_id] = y_val
        n_measurements += 1

    if n_measurements == 0:
        raise ValueError("PEtab measurements table contains no valid numeric rows.")

    exp_data = [
        {"time": t_val, "observables": vals}
        for t_val, vals in sorted(grouped.items(), key=lambda kv: kv[0])
    ]
    return param_bounds, exp_data, warnings


def import_petab_impl(args: Dict[str, Any]) -> Dict[str, Any]:
    """Import a PEtab v1/v2 problem (YAML path or inline TSV tables) and fit/evaluate."""
    yaml_path = args.get("petab_yaml")
    if yaml_path:
        import bionetgen.petab as petab_mod

        resolved = resolve_local_path(str(yaml_path))
        problem = petab_mod.load_petab(str(resolved))
        eval_res = petab_mod.evaluate_petab_nll(problem)
        return {
            "mode": "native_petab_yaml",
            "yaml_path": str(resolved),
            "n_parameters_estimated": sum(1 for p in problem.parameters if p.estimate),
            "n_measurements": len(problem.measurements),
            "nll": float(eval_res.nll),
            "r_squared": getattr(eval_res, "r_squared", None),
            "petab_warnings": list(getattr(problem, "warnings", [])),
        }

    code = args.get("code")
    params_tsv = args.get("petab_parameters")
    meas_tsv = args.get("petab_measurements")
    if not code or not params_tsv or not meas_tsv:
        raise ValueError(
            "Provide either 'petab_yaml' or ('code', 'petab_parameters', 'petab_measurements')."
        )

    model, _ = parse_bngl_model(code=str(code))
    param_bounds, exp_data, warnings = _parse_inline_petab(
        str(params_tsv),
        str(meas_tsv),
        conditions_tsv=args.get("petab_conditions"),
    )
    if not param_bounds:
        raise ValueError("PEtab parameters table has no parameters with estimate=1.")

    fit_res = fit_parameters_impl(
        model,
        parameters=param_bounds,
        data=exp_data,
        algorithm=str(args.get("algorithm") or "nelder-mead"),
        max_iterations=int(args.get("max_iterations") or 200),
    )
    n_meas = sum(len(pt["observables"]) for pt in exp_data)
    return {
        **fit_res,
        "petab_warnings": warnings,
        "n_parameters_estimated": len(param_bounds),
        "n_measurements": n_meas,
    }


def _http_get_text(url: str, timeout: float = 15.0) -> str:
    req = Request(url, headers={"User-Agent": "bionetgen-mcp/3.0"})
    with urlopen(req, timeout=timeout) as resp:
        return resp.read().decode("utf-8", errors="replace")


def query_pathway_commons_impl(args: Dict[str, Any]) -> Dict[str, Any]:
    """Query Pathway Commons v2 for interactions among molecules in a BNGL model."""
    model, _ = parse_bngl_model(code=args.get("code"), file_path=args.get("file"))
    mol_names = sorted({mt.name for mt in model.molecule_types if mt.name})
    if not mol_names:
        return {
            "summary": "No molecule types declared in BNGL model.",
            "confirmed_interactions": [],
            "missing_interactions": [],
            "shared_pathways": [],
            "unknown_molecules": [],
        }

    # Build model co-occurrence pairs from rules (molecules appearing together in a rule)
    model_pairs: set = set()
    for rule in model.reaction_rules:
        text = " ".join(list(rule.reactant_patterns) + list(rule.product_patterns))
        present = [m for m in mol_names if f"{m}(" in text]
        for i, m1 in enumerate(present):
            for m2 in present[i + 1 :]:
                model_pairs.add(
                    (min(m1.upper(), m2.upper()), max(m1.upper(), m2.upper()))
                )

    query_params = [("kind", "PATHSBETWEEN"), ("format", "SIF")]
    for mol in mol_names[:20]:
        query_params.append(("source", mol))
    sif_url = f"{_PC2_BASE_URL}/graph?{urlencode(query_params)}"

    confirmed: List[Dict[str, str]] = []
    missing: List[Dict[str, str]] = []
    seen_molecules: set = set()
    seen_edges: set = set()

    sif_text = _http_get_text(sif_url)
    mol_upper = {m.upper(): m for m in mol_names}
    for line in sif_text.splitlines():
        parts = line.strip().split("\t")
        if len(parts) < 3:
            continue
        src, itype, dst = parts[0].strip(), parts[1].strip(), parts[2].strip()
        src_u, dst_u = src.upper(), dst.upper()
        if src_u in mol_upper:
            seen_molecules.add(mol_upper[src_u])
        if dst_u in mol_upper:
            seen_molecules.add(mol_upper[dst_u])
        if src_u not in mol_upper or dst_u not in mol_upper or src_u == dst_u:
            continue
        edge_key = (min(src_u, dst_u), max(src_u, dst_u), itype)
        if edge_key in seen_edges:
            continue
        seen_edges.add(edge_key)
        pair_key = (min(src_u, dst_u), max(src_u, dst_u))
        record = {"source": mol_upper[src_u], "type": itype, "target": mol_upper[dst_u]}
        if pair_key in model_pairs:
            confirmed.append(record)
        else:
            missing.append(
                {
                    **record,
                    "suggestion": f"Consider adding a rule for {record['source']} {itype} {record['target']}",
                }
            )

    shared_pathways: List[Dict[str, Any]] = []
    try:
        search_q = urlencode({"q": " ".join(mol_names[:10]), "type": "Pathway"})
        search_raw = _http_get_text(f"{_PC2_BASE_URL}/search.json?{search_q}")
        search_data = json.loads(search_raw)
        for hit in (search_data.get("searchHit") or [])[:15]:
            name = str(hit.get("name") or "").strip()
            if not name:
                continue
            ds_list = hit.get("dataSource") or []
            source = str(ds_list[0]) if ds_list else "PathwayCommons"
            excerpt = f"{name} {hit.get('excerpt') or ''}".upper()
            matched = [m for m in mol_names if m.upper() in excerpt]
            if len(matched) > 1:
                shared_pathways.append(
                    {"name": name, "source": source, "molecules": matched}
                )
    except Exception:
        # Pathway search enrichment is optional if SIF graph succeeded
        pass

    unknown_molecules = [m for m in mol_names if m not in seen_molecules]
    summary = (
        f"Queried {len(mol_names)} model molecule(s) against Pathway Commons: "
        f"{len(confirmed)} confirmed edge(s), {len(missing)} potential missing edge(s), "
        f"{len(shared_pathways)} shared pathway(s)."
    )
    return {
        "summary": summary,
        "confirmed_interactions": confirmed,
        "missing_interactions": missing,
        "shared_pathways": shared_pathways,
        "unknown_molecules": unknown_molecules,
    }


def annotate_model_impl(args: Dict[str, Any]) -> Dict[str, Any]:
    """Generate MIRIAM biological annotations and SBML RDF blocks for a BNGL model."""
    model, _ = parse_bngl_model(code=args.get("code"), file_path=args.get("file"))
    mol_names = [mt.name for mt in model.molecule_types if mt.name]
    mol_components = {
        mt.name: list(mt.components) for mt in model.molecule_types if mt.name
    }

    resolve_online = bool(args.get("resolve_online", False))
    organism = args.get("organism")
    resolver = create_uniprot_resolver() if resolve_online else None

    annotations = resolve_annotations(
        mol_names,
        resolver=resolver,
        organism=str(organism) if organism else None,
        molecule_components=mol_components,
    )
    rdf_blocks = {
        name: generate_miriam_block(f"mol_{name}", anns)
        for name, anns in annotations.items()
        if anns
    }
    return {
        "format": "annotations",
        "molecules": mol_names,
        "observables": [o.name for o in model.observables],
        "annotations": annotations,
        "rdf_blocks": rdf_blocks,
        "annotated_count": sum(1 for anns in annotations.values() if anns),
        "resolved_online": resolve_online,
    }


__all__ = [
    "PROCESS_GO",
    "REACTOME_PATHWAYS",
    "UNIPROT_DB",
    "annotate_model_impl",
    "annotate_sbml_xml",
    "create_uniprot_resolver",
    "generate_miriam_block",
    "import_petab_impl",
    "infer_go_annotations",
    "query_pathway_commons_impl",
    "resolve_annotations",
    "suggest_miriam_annotations",
]

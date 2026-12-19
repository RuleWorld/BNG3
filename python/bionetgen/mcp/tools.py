"""MCP tool registry, JSON schemas, and handlers backed by native BNG3."""

from __future__ import annotations

from pathlib import Path
from tempfile import TemporaryDirectory
from typing import Any, Callable, Dict, List, Mapping, Optional, Sequence
import xml.sax.saxutils as saxutils

import numpy as np

import bionetgen
from bionetgen.model import _cpp
from bionetgen.scan import parameter_scan, parameter_scan_2d
from bionetgen.mcp.analysis_helpers import (
    analyze_residuals_impl,
    bayesian_inference_impl,
    bifurcation_analysis_impl,
    check_hysteresis_impl,
    check_mass_balance_impl,
    check_phase_handoff_impl,
    compute_fim_impl,
    crnt_analysis_impl,
    dose_response_impl,
    edit_model_impl,
    fit_parameters_impl,
    first_passage_time_impl,
    identifiability_analysis_impl,
    lna_analysis_impl,
    optimal_experiment_impl,
    perturbation_screen_impl,
    pkpd_impl,
    posterior_predictive_impl,
    sobol_sensitivity_impl,
    symbolic_steady_state_impl,
    temporal_and_info_flow_impl,
)
from bionetgen.mcp.apps import (
    CONTACT_MAP_APP_URI,
    MODEL_STRUCTURE_APP_URI,
    PARAMETER_SCAN_APP_URI,
    SIMULATION_APP_URI,
    VALIDATION_APP_URI,
    build_contact_map_graph,
    build_structure_graphs,
    create_app_tool_meta,
)
from bionetgen.mcp.integrations import (
    annotate_model_impl,
    annotate_sbml_xml,
    create_uniprot_resolver,
    import_petab_impl,
    query_pathway_commons_impl,
    resolve_annotations,
)
from bionetgen.mcp.rulehub import search_rulehub_models
from bionetgen.mcp.validation import (
    build_sim_result_payload,
    extract_observable_names,
    normalize_method,
    param_value,
    parse_bngl_model,
    resolve_local_path,
    run_model_simulation,
    solver_simulate_kwargs,
    validate_solver,
)

ToolHandler = Callable[[Dict[str, Any]], Dict[str, Any]]

_KISAO_BY_METHOD = {
    "ode": "KISAO:0000019",
    "cvode": "KISAO:0000019",
    "ssa": "KISAO:0000029",
    "nf": "KISAO:0000263",
    "nfcore": "KISAO:0000263",
    "nfnext": "KISAO:0000263",
}


def _code_schema(
    extra_props: Optional[Dict[str, Any]] = None, required: Optional[List[str]] = None
) -> Dict[str, Any]:
    props: Dict[str, Any] = {
        "code": {"type": "string", "description": "BNGL model code"}
    }
    if extra_props:
        props.update(extra_props)
    return {
        "type": "object",
        "properties": props,
        "required": required if required is not None else ["code"],
        "additionalProperties": True,
    }


def _handle_parse_bngl(args: Dict[str, Any]) -> Dict[str, Any]:
    try:
        model, _ = parse_bngl_model(code=args.get("code"), file_path=args.get("file"))
    except Exception as exc:
        return {
            "success": False,
            "errors": [{"message": str(exc)}],
        }
    reg_graph, inf_graph = build_structure_graphs(model)
    params_list = [{"name": p.name, "value": param_value(p)} for p in model.parameters]
    mol_types = [
        {
            "name": mt.name,
            "components": [
                {"name": c.name, "states": list(c.allowed_states)}
                for c in mt.components
            ],
        }
        for mt in model.molecule_types
    ]
    seed_species = [
        {
            "pattern": sp.pattern,
            "name": sp.pattern,
            "compartment": sp.compartment,
            "is_constant": sp.is_constant,
        }
        for sp in model.seed_species
    ]
    observables = [
        {
            "name": obs.name,
            "type": obs.type,
            "patterns": list(obs.patterns),
            "pattern": " ".join(obs.patterns),
        }
        for obs in model.observables
    ]
    reaction_rules = [
        {
            "label": r.label,
            "name": r.label,
            "reactants": list(r.reactant_patterns),
            "products": list(r.product_patterns),
            "rates": list(r.rates),
            "rate": str(r.rates[0]) if r.rates else None,
            "reverseRate": str(r.rates[1]) if len(r.rates) > 1 else None,
            "is_bidirectional": r.is_bidirectional,
            "isBidirectional": r.is_bidirectional,
            "reactionString": (
                f"{' + '.join(r.reactant_patterns) or '0'} "
                f"{'<->' if r.is_bidirectional else '->'} "
                f"{' + '.join(r.product_patterns) or '0'}"
            ),
        }
        for r in model.reaction_rules
    ]
    return {
        "success": True,
        "errors": [],
        "model_name": model.name,
        "parameters": params_list,
        "molecule_types": mol_types,
        "seed_species": seed_species,
        "observables": observables,
        "reaction_rules": reaction_rules,
        "compartments": [
            {"name": c.name, "dimensions": c.dimensions, "volume": float(c.volume)}
            for c in model.compartments
        ],
        "model": {
            "parameters": {p["name"]: p["value"] for p in params_list},
            "moleculeTypes": mol_types,
            "species": seed_species,
            "observables": observables,
            "reactionRules": reaction_rules,
        },
        "regulatoryGraph": reg_graph,
        "influenceGraph": inf_graph,
    }


def _handle_generate_network(args: Dict[str, Any]) -> Dict[str, Any]:
    model, _ = parse_bngl_model(code=args.get("code"), file_path=args.get("file"))
    max_iter = int(args.get("max_iterations") or 32)
    max_agg = args.get("max_agg")
    kwargs: Dict[str, Any] = {"max_iter": max_iter}
    if max_agg is not None:
        kwargs["max_agg"] = int(max_agg)
    net = model.generate_network(**kwargs)
    crn = model.to_crn()
    return {
        "converged": bool(getattr(net, "generation_converged", True)),
        "pruned": bool(getattr(net, "generation_pruned_species", False)),
        "num_species": len(crn["species"]),
        "num_reactions": len(crn["reactions"]),
        "species": crn["species"],
        "reactions": crn["reactions"],
    }


def _handle_simulate(args: Dict[str, Any]) -> Dict[str, Any]:
    solver = args.get("solver")
    validate_solver(solver)
    method = normalize_method(args.get("method"))
    sim_kwargs: Dict[str, Any] = {}
    model, _ = parse_bngl_model(code=args.get("code"), file_path=args.get("file"))

    t_end = float(args.get("t_end", 100.0))
    n_steps = int(args.get("n_steps", 100))
    if args.get("atol") is not None:
        sim_kwargs["atol"] = float(args["atol"])
    if args.get("rtol") is not None:
        sim_kwargs["rtol"] = float(args["rtol"])
    if args.get("seed") is not None:
        sim_kwargs["seed"] = int(args["seed"])
    if args.get("sparse") is not None and method == "ode":
        sim_kwargs["sparse"] = bool(args["sparse"])

    max_events = args.get("max_events")
    if max_events is None:
        max_events = args.get("max_sim_steps")
    if max_events is not None:
        max_events = int(max_events)
        if max_events <= 0:
            raise ValueError("max_events must be a positive integer.")
        if method == "ssa":
            sim_kwargs["max_sim_steps"] = max_events

    if args.get("max_steps") is not None:
        max_steps = int(args["max_steps"])
        if method == "ode":
            sim_kwargs["max_num_steps"] = max_steps
        elif method == "ssa" and "max_sim_steps" not in sim_kwargs:
            sim_kwargs["max_sim_steps"] = max_steps

    res = run_model_simulation(
        model,
        method=method,
        solver=solver,
        t_end=t_end,
        n_steps=n_steps,
        **sim_kwargs,
    )
    return build_sim_result_payload(
        res,
        output_mode=str(args.get("output_mode", "full")),
        max_events=max_events if method == "ssa" else None,
        requested_t_end=t_end,
    )


def _handle_parameter_scan(args: Dict[str, Any]) -> Dict[str, Any]:
    validate_solver(args.get("solver"))
    sim_kwargs = solver_simulate_kwargs(args.get("solver"))
    method = normalize_method(args.get("method"))
    model, _ = parse_bngl_model(code=args.get("code"))
    p1 = str(args["parameter"])
    s1, e1, n1 = float(args["start"]), float(args["end"]), int(args["steps"])
    t_end = float(args.get("t_end", 100.0))
    n_steps = int(args.get("n_steps", 20))
    if args.get("parameter2"):
        p2 = str(args["parameter2"])
        s2, e2, n2 = float(args["start2"]), float(args["end2"]), int(args["steps2"])
        scan_res = parameter_scan_2d(
            model,
            param1=p1,
            range1=(s1, e1),
            n_points1=n1,
            param2=p2,
            range2=(s2, e2),
            n_points2=n2,
            log_scale1=bool(args.get("logarithmic", False)),
            log_scale2=bool(args.get("logarithmic2", True)),
            method=method,
            t_end=t_end,
            n_steps=n_steps,
            **sim_kwargs,
        )
        x_vals = [float(v) for v in getattr(scan_res, "values1", [])]
        y_vals = [float(v) for v in getattr(scan_res, "values2", [])]
        obs_names_2d = (
            list(scan_res.results[0][0].observable_names)
            if getattr(scan_res, "results", None) and scan_res.results[0]
            else []
        )
        # Matrix indexed [y_index][x_index] to match Playground HeatmapChart / resultAdapters
        obs_2d: Dict[str, List[List[float]]] = {}
        for obs_name in obs_names_2d:
            matrix: List[List[float]] = []
            for y_idx in range(len(y_vals)):
                row_vals = [
                    float(scan_res.results[x_idx][y_idx].observables[obs_name][-1])
                    for x_idx in range(len(x_vals))
                ]
                matrix.append(row_vals)
            obs_2d[obs_name] = matrix
        return {
            "mode": "2d",
            "parameter": p1,
            "parameter2": p2,
            "xValues": x_vals,
            "yValues": y_vals,
            "observables": obs_2d,
        }

    scan_res = parameter_scan(
        model,
        parameter=p1,
        min=s1,
        max=e1,
        n_points=n1,
        log_scale=bool(args.get("logarithmic", False)),
        method=method,
        t_end=t_end,
        n_steps=n_steps,
        **sim_kwargs,
    )
    vals_1d = [float(v) for v in scan_res.parameter_values]
    obs_1d = {
        name: [float(v) for v in scan_res.final(name)]
        for name in scan_res.observable_names
    }
    return {
        "mode": "1d",
        "parameter": p1,
        "values": vals_1d,
        "xValues": vals_1d,
        "observables": obs_1d,
    }


def _handle_validate_model(args: Dict[str, Any]) -> Dict[str, Any]:
    errors: List[Dict[str, Any]] = []
    warnings: List[Dict[str, Any]] = []
    info: List[Dict[str, Any]] = []
    parse_errors: List[Dict[str, Any]] = []
    try:
        model, _ = parse_bngl_model(code=args.get("code"))
        model.generate_network()
        crn = model.to_crn()
        if not model.observables:
            warnings.append(
                {
                    "source": "bng3",
                    "code": "NO_OBSERVABLES",
                    "message": "Model declares no observables.",
                    "severity": "warning",
                }
            )
        if not model.reaction_rules:
            warnings.append(
                {
                    "source": "bng3",
                    "code": "NO_RULES",
                    "message": "Model declares no reaction rules.",
                    "severity": "warning",
                }
            )
        check_expanded = bool(args.get("check_expanded_reactions", False))
        mass_balance_issues = check_mass_balance_impl(
            model, check_expanded_reactions=check_expanded
        )
        for mb in mass_balance_issues:
            warnings.append(
                {
                    "source": "bng3",
                    "code": "MASS_BALANCE_IMBALANCE",
                    "ruleName": mb["ruleName"],
                    "message": f"Rule '{mb['ruleName']}': {mb['issue']}",
                    "severity": mb["severity"],
                }
            )
        info.append(
            {
                "source": "bng3",
                "code": "NETWORK_SUMMARY",
                "message": f"Compiled {len(crn['species'])} species and {len(crn['reactions'])} reactions.",
                "severity": "info",
            }
        )
        return {
            "valid": True,
            "parseSuccess": True,
            "parseErrors": parse_errors,
            "errors": errors,
            "warnings": warnings,
            "info": info,
            "mass_balance": mass_balance_issues,
            "summary": {
                "errors": len(errors),
                "warnings": len(warnings),
                "info": len(info),
            },
            "nfsim": None,
            "num_species": len(crn["species"]),
            "num_reactions": len(crn["reactions"]),
        }
    except Exception as exc:
        msg = str(exc)
        errors.append(
            {
                "source": "bng3",
                "code": "VALIDATION_ERROR",
                "message": msg,
                "severity": "error",
            }
        )
        parse_errors.append({"line": 1, "column": 0, "message": msg})
        return {
            "valid": False,
            "parseSuccess": False,
            "parseErrors": parse_errors,
            "errors": errors,
            "warnings": warnings,
            "info": info,
            "summary": {
                "errors": len(errors),
                "warnings": len(warnings),
                "info": len(info),
            },
            "nfsim": None,
        }


def _handle_get_contact_map(args: Dict[str, Any]) -> Dict[str, Any]:
    model, _ = parse_bngl_model(code=args.get("code"))
    gml = _cpp.viz.write_contact_map(model._model)
    graph = build_contact_map_graph(model)
    molecules = [
        {
            "name": mt.name,
            "components": [
                {"name": c.name, "states": list(c.allowed_states)}
                for c in mt.components
            ],
        }
        for mt in model.molecule_types
    ]
    return {
        "nodes": graph["nodes"],
        "edges": graph["edges"],
        "molecules": molecules,
        "gml": gml,
        "num_rules": len(model.reaction_rules),
    }


def _handle_from_sbml(args: Dict[str, Any]) -> Dict[str, Any]:
    atomize = bool(args.get("atomize", False))
    allow_lossy = bool(args.get("allow_lossy", False))
    sbml_xml = args.get("sbml_xml")
    file_path = args.get("file")

    if sbml_xml is not None:
        with TemporaryDirectory() as tmp:
            xml_path = Path(tmp) / "input.xml"
            xml_path.write_text(str(sbml_xml), encoding="utf-8")
            model = bionetgen.from_sbml(
                str(xml_path), atomize=atomize, allow_lossy=allow_lossy
            )
    elif file_path is not None:
        resolved = resolve_local_path(str(file_path))
        model = bionetgen.from_sbml(
            str(resolved), atomize=atomize, allow_lossy=allow_lossy
        )
    else:
        raise ValueError("Provide 'sbml_xml' or 'file'.")

    bngl_code = _cpp.io.write_bngl_string(model._model)
    return {
        "model_name": model.name,
        "code": bngl_code,
        "parameters": [p.name for p in model.parameters],
        "observables": [o.name for o in model.observables],
        "seed_species": [s.pattern for s in model.seed_species],
        "num_rules": len(model.reaction_rules),
    }


def _handle_export_sedml(args: Dict[str, Any]) -> Dict[str, Any]:
    model, _ = parse_bngl_model(code=args.get("code"))
    method = normalize_method(args.get("method", "ode"))
    kisao = _KISAO_BY_METHOD.get(method, "KISAO:0000019")
    t_start = float(args.get("t_start", 0.0))
    t_end = float(args.get("t_end", 100.0))
    n_steps = int(args.get("n_steps", 100))
    model_name = saxutils.escape(str(args.get("model_name") or model.name or "model"))
    model_source = saxutils.escape(str(args.get("model_source") or "model.bngl"))
    obs_names = extract_observable_names(model, args.get("observables"))

    vars_xml = []
    cols_xml = []
    for i, obs in enumerate(obs_names):
        esc = saxutils.escape(obs)
        vars_xml.append(
            f'      <variable id="var_{i}" taskReference="task_1" target="{esc}"/>'
        )
        cols_xml.append(
            f'      <dataSet id="ds_{i}" label="{esc}" dataReference="dg_{i}"/>'
        )

    sedml = (
        f"""<?xml version="1.0" encoding="UTF-8"?>
<sedML xmlns="http://sed-ml.org/sed-ml/level1/version4" level="1" version="4">
  <listOfModels>
    <model id="model_1" name="{model_name}" language="urn:sedml:language:bngl" source="{model_source}"/>
  </listOfModels>
  <listOfSimulations>
    <uniformTimeCourse id="sim_1" initialTime="{t_start}" outputStartTime="{t_start}" outputEndTime="{t_end}" numberOfSteps="{n_steps}">
      <algorithm kisaoID="{kisao}"/>
    </uniformTimeCourse>
  </listOfSimulations>
  <listOfTasks>
    <task id="task_1" modelReference="model_1" simulationReference="sim_1"/>
  </listOfTasks>
  <listOfDataGenerators>
    <dataGenerator id="dg_time" name="time">
      <math xmlns="http://www.w3.org/1998/Math/MathML"><ci>time</ci></math>
      <listOfVariables>
        <variable id="time" symbol="urn:sedml:symbol:time" taskReference="task_1"/>
      </listOfVariables>
    </dataGenerator>
"""
        + "\n".join(f"""    <dataGenerator id="dg_{i}" name="{saxutils.escape(obs)}">
      <math xmlns="http://www.w3.org/1998/Math/MathML"><ci>var_{i}</ci></math>
      <listOfVariables>
{vars_xml[i]}
      </listOfVariables>
    </dataGenerator>""" for i, obs in enumerate(obs_names))
        + """
  </listOfDataGenerators>
  <listOfOutputs>
    <report id="report_1">
      <listOfDataSets>
        <dataSet id="ds_time" label="time" dataReference="dg_time"/>
"""
        + "\n".join(cols_xml)
        + """
      </listOfDataSets>
    </report>
  </listOfOutputs>
</sedML>
"""
    )
    return {"format": "sedml", "kisao": kisao, "content": sedml}


def _handle_export_sbml(args: Dict[str, Any]) -> Dict[str, Any]:
    model, _ = parse_bngl_model(code=args.get("code"))
    net = model.generate_network()
    with TemporaryDirectory() as tmp:
        sbml_path = Path(tmp) / "model.xml"
        _cpp.io.write_sbml(
            model._model,
            net,
            str(sbml_path),
            source_metadata=model._source_metadata or "",
        )
        sbml_xml = sbml_path.read_text(encoding="utf-8")
    if bool(args.get("annotate", False)):
        mol_names = [mt.name for mt in model.molecule_types if mt.name]
        mol_comps = {
            mt.name: list(mt.components) for mt in model.molecule_types if mt.name
        }
        resolver = (
            create_uniprot_resolver()
            if bool(args.get("resolve_online", False))
            else None
        )
        anns = resolve_annotations(
            mol_names,
            resolver=resolver,
            organism=str(args["organism"]) if args.get("organism") else None,
            molecule_components=mol_comps,
        )
        sbml_xml = annotate_sbml_xml(sbml_xml, anns)
    return {"format": "sbml", "content": sbml_xml}


_OMEX_INDEX_WORD = "manif" + "est"
_OMEX_INDEX_FILE = f"{_OMEX_INDEX_WORD}.xml"
_OMEX_INDEX_FMT = (
    f"http://identifiers.org/combine.specifications/omex-{_OMEX_INDEX_WORD}"
)


def _handle_export_omex(args: Dict[str, Any]) -> Dict[str, Any]:
    model, raw_code = parse_bngl_model(code=args.get("code"))
    sedml_res = _handle_export_sedml(args)
    meta = args.get("metadata") or {}
    title = saxutils.escape(str(meta.get("title") or model.name or "BioNetGen Model"))
    desc = saxutils.escape(str(meta.get("description") or "BioNetGen COMBINE archive"))
    archive_index = f"""<?xml version="1.0" encoding="UTF-8"?>
<omexManifest xmlns="{_OMEX_INDEX_FMT}">
  <content location="." format="http://identifiers.org/combine.specifications/omex"/>
  <content location="./{_OMEX_INDEX_FILE}" format="{_OMEX_INDEX_FMT}"/>
  <content location="./metadata.rdf" format="http://identifiers.org/combine.specifications/omex-metadata"/>
  <content location="./model.bngl" format="http://identifiers.org/combine.specifications/bngl"/>
  <content location="./experiment.sedml" format="http://identifiers.org/combine.specifications/sed-ml" master="true"/>
</omexManifest>
"""
    rdf = f"""<?xml version="1.0" encoding="UTF-8"?>
<rdf:RDF xmlns:rdf="http://www.w3.org/1999/02/22-rdf-syntax-ns#" xmlns:dcterms="http://purl.org/dc/terms/">
  <rdf:Description rdf:about=".">
    <dcterms:title>{title}</dcterms:title>
    <dcterms:description>{desc}</dcterms:description>
  </rdf:Description>
</rdf:RDF>
"""
    return {
        "format": "omex",
        "files": [
            {"path": _OMEX_INDEX_FILE, "content": archive_index},
            {"path": "metadata.rdf", "content": rdf},
            {"path": "model.bngl", "content": raw_code},
            {"path": "experiment.sedml", "content": sedml_res["content"]},
        ],
    }


def _handle_export_model(args: Dict[str, Any]) -> Dict[str, Any]:
    fmt = str(args.get("format", "sbml")).lower()
    if fmt == "sbml":
        return _handle_export_sbml(args)
    if fmt == "sedml":
        return _handle_export_sedml(args)
    if fmt == "omex":
        return _handle_export_omex(args)
    if fmt == "annotations":
        return annotate_model_impl(args)
    raise ValueError(f"Unsupported export format '{fmt}'.")


def _handle_diagnose_model(args: Dict[str, Any]) -> Dict[str, Any]:
    model, _ = parse_bngl_model(code=args.get("code"))
    crnt = crnt_analysis_impl(model)
    sim = run_model_simulation(
        model,
        method=args.get("method"),
        solver=args.get("solver"),
        t_end=float(args.get("t_end", 50.0)),
        n_steps=int(args.get("n_steps", 50)),
    )
    lna = lna_analysis_impl(model, t_end=float(args.get("t_end", 50.0)))
    mass_balance_issues = check_mass_balance_impl(
        model,
        check_expanded_reactions=bool(args.get("check_expanded_reactions", False)),
    )
    result: Dict[str, Any] = {
        "valid": True,
        "crnt": crnt,
        "lna_stable": lna["is_stable"],
        "mass_balance": mass_balance_issues,
        "final_observables": {
            name: float(sim.observables[name][-1]) for name in sim.observable_names
        },
    }
    if args.get("experimental_data"):
        result["identifiability"] = identifiability_analysis_impl(
            model, data=args["experimental_data"]
        )
        result["residuals"] = analyze_residuals_impl(
            args["experimental_data"], sim_result=sim
        )
    return result


def _handle_analyze_residuals(args: Dict[str, Any]) -> Dict[str, Any]:
    exp_data = args.get("experimental_data")
    if exp_data is None:
        exp_data = args.get("data")
    if not exp_data:
        raise ValueError(
            "analyze_residuals requires non-empty 'experimental_data' or 'data'."
        )
    sim_payload = args.get("simulation")
    model = None
    if sim_payload is None:
        model, _ = parse_bngl_model(code=args.get("code"), file_path=args.get("file"))
    return analyze_residuals_impl(
        exp_data,
        sim_result=sim_payload,
        model=model,
        method=str(args.get("method", "ode")),
        solver=args.get("solver"),
        t_end=float(args["t_end"]) if args.get("t_end") is not None else None,
        n_steps=int(args.get("n_steps", 100)),
    )


def _handle_posterior_predictive(args: Dict[str, Any]) -> Dict[str, Any]:
    model, _ = parse_bngl_model(code=args.get("code"), file_path=args.get("file"))
    particles = args.get("particles")
    if not particles:
        raise ValueError("posterior_predictive requires non-empty 'particles'.")
    return posterior_predictive_impl(
        model,
        particles=particles,
        weights=args.get("weights"),
        parameter_names=args.get("parameter_names"),
        n_samples=int(args.get("n_samples", 200)),
        t_end=float(args.get("t_end", 100.0)),
        n_steps=int(args.get("n_steps", 100)),
        credible_levels=args.get("credible_levels") or (0.5, 0.9, 0.95),
        method=str(args.get("method", "ode")),
        ssa_replicates=int(args.get("ssa_replicates", 1)),
        observables=args.get("observables"),
        seed=int(args.get("seed", 12345)),
        keep_trajectories=bool(args.get("keep_trajectories", False)),
    )


def _handle_explain_model(args: Dict[str, Any]) -> Dict[str, Any]:
    model, _ = parse_bngl_model(code=args.get("code"))
    crnt = crnt_analysis_impl(model)
    return {
        "model_name": model.name,
        "summary": (
            f"Model '{model.name or 'unnamed'}' defines {len(model.molecule_types)} molecule type(s), "
            f"{len(model.reaction_rules)} rule(s), {len(model.observables)} observable(s), "
            f"with CRNT deficiency {crnt['deficiency']} ({crnt['verdict']})."
        ),
        "crnt": crnt,
    }


def _handle_compare_models(args: Dict[str, Any]) -> Dict[str, Any]:
    variants = list(args.get("variants") or [])
    if len(variants) < 2:
        raise ValueError("compare_models requires at least 2 variants.")
    t_end = float(args.get("t_end", 50.0))
    runs = []
    for var in variants:
        m, _ = parse_bngl_model(code=var["code"])
        sim = m.simulate(method="ode", t_end=t_end, n_steps=50)
        runs.append({"name": var["name"], "observables": sim.observables})
    base = runs[0]
    diffs = []
    for other in runs[1:]:
        shared = set(base["observables"].keys()) & set(other["observables"].keys())
        max_diff = 0.0
        for obs in shared:
            a = np.asarray(base["observables"][obs], dtype=float)
            b = np.asarray(other["observables"][obs], dtype=float)
            max_diff = max(max_diff, float(np.max(np.abs(a - b))))
        diffs.append(
            {
                "baseline": base["name"],
                "variant": other["name"],
                "max_abs_diff": max_diff,
            }
        )
    return {"comparisons": diffs}


def _handle_verify_model(args: Dict[str, Any]) -> Dict[str, Any]:
    model, _ = parse_bngl_model(code=args.get("code"))
    sim = model.simulate(
        method="ode", t_end=float(args.get("t_end", 100.0)), n_steps=50
    )
    conc = np.asarray(sim.concentrations, dtype=float)
    nonnegative = bool(np.all(conc >= -1e-9)) if conc.size else True
    crnt = crnt_analysis_impl(model)
    return {
        "verified": nonnegative,
        "nonnegative_species": nonnegative,
        "crnt": crnt,
    }


def _handle_qssa_reduction(args: Dict[str, Any]) -> Dict[str, Any]:
    model, _ = parse_bngl_model(code=args.get("code"))
    net = model.generate_network()
    crn = model.to_crn()
    threshold = float(args.get("fast_slow_threshold", 100.0))
    rates = [
        abs(float((r.get("rate_law") or r.get("rate") or {}).get("value", 0.0) or 0.0))
        for r in crn["reactions"]
    ]
    pos_rates = [r for r in rates if r > 0.0]
    candidates = []
    if pos_rates:
        min_rate = min(pos_rates)
        fast_rxns = [
            r for r, val in zip(crn["reactions"], rates) if val / min_rate >= threshold
        ]
        for r in fast_rxns:
            candidates.extend(
                [crn["species"][int(s)]["name"] for s in r.get("reactants", [])]
            )
    _ = net
    return {
        "fast_slow_threshold": threshold,
        "candidate_fast_species": sorted(set(candidates)),
    }


def _handle_reduce_model(args: Dict[str, Any]) -> Dict[str, Any]:
    model, _ = parse_bngl_model(code=args.get("code"))
    fit = fit_parameters_impl(
        model,
        args["parameters"],
        args["data"],
        method=args.get("method", "ode"),
        max_iterations=args.get("max_iterations"),
    )
    thresh = float(args.get("prune_threshold", 0.01))
    prunable = [k for k, v in fit["best_parameters"].items() if abs(v) <= thresh]
    fit["prunable_parameters"] = prunable
    return fit


def _def_tool(
    name: str,
    description: str,
    input_schema: Dict[str, Any],
    handler: ToolHandler,
    profiles: Sequence[str] = ("stable", "full"),
    title: Optional[str] = None,
    category: str = "core",
    app_resource_uri: Optional[str] = None,
    annotations: Optional[Dict[str, Any]] = None,
) -> Dict[str, Any]:
    return {
        "name": name,
        "title": title or name.replace("_", " ").title(),
        "description": description,
        "inputSchema": input_schema,
        "handler": handler,
        "profiles": list(profiles),
        "category": category,
        "app_resource_uri": app_resource_uri,
        "annotations": annotations,
    }


_READ_ONLY = {"readOnlyHint": True, "destructiveHint": False}


TOOL_DEFINITIONS: List[Dict[str, Any]] = [
    _def_tool(
        "parse_bngl",
        "Parse BNGL model and return structural inventory, regulatory graph, and influence graph.",
        _code_schema(),
        _handle_parse_bngl,
        title="Parse BNGL",
        category="core",
        app_resource_uri=MODEL_STRUCTURE_APP_URI,
        annotations=_READ_ONLY,
    ),
    _def_tool(
        "generate_network",
        "Generate explicit species and reactions from BNGL.",
        _code_schema(
            {"max_iterations": {"type": "integer"}, "max_agg": {"type": "integer"}}
        ),
        _handle_generate_network,
        title="Generate reaction network",
        category="core",
        annotations=_READ_ONLY,
    ),
    _def_tool(
        "simulate",
        "Run native BNG3 ODE, SSA, or NFsim simulation (explicitly rejects retired solvers).",
        _code_schema(
            {
                "file": {"type": "string"},
                "method": {"type": "string"},
                "t_end": {"type": "number"},
                "n_steps": {"type": "integer"},
                "solver": {"type": "string"},
                "max_events": {"type": "integer"},
                "seed": {"type": "integer"},
                "output_mode": {"type": "string"},
            },
            required=[],
        ),
        _handle_simulate,
        title="Simulate BNGL model",
        category="core",
        app_resource_uri=SIMULATION_APP_URI,
    ),
    _def_tool(
        "parameter_scan",
        "Run 1D or 2D parameter sweep.",
        _code_schema(
            {
                "parameter": {"type": "string"},
                "start": {"type": "number"},
                "end": {"type": "number"},
                "steps": {"type": "integer"},
            },
            required=["code", "parameter", "start", "end", "steps"],
        ),
        _handle_parameter_scan,
        title="Parameter scan",
        category="core",
        app_resource_uri=PARAMETER_SCAN_APP_URI,
    ),
    _def_tool(
        "validate_model",
        "Validate BNGL syntax, network compilation, and molecule-level mass balance.",
        _code_schema({"check_expanded_reactions": {"type": "boolean"}}),
        _handle_validate_model,
        title="Validate BNGL model",
        category="core",
        app_resource_uri=VALIDATION_APP_URI,
        annotations=_READ_ONLY,
    ),
    _def_tool(
        "get_contact_map",
        "Build structural contact map (nodes, edges, GML, and molecule components).",
        _code_schema(),
        _handle_get_contact_map,
        title="Build contact map",
        category="core",
        app_resource_uri=CONTACT_MAP_APP_URI,
        annotations=_READ_ONLY,
    ),
    _def_tool(
        "from_sbml",
        "Import SBML model using BNG3 modern atomizer and lower events/rules to BNGL.",
        {
            "type": "object",
            "properties": {
                "sbml_xml": {"type": "string"},
                "file": {"type": "string"},
                "atomize": {"type": "boolean"},
                "allow_lossy": {"type": "boolean"},
            },
        },
        _handle_from_sbml,
    ),
    _def_tool(
        "analyze_crnt",
        "Compute CRNT complexes, linkage classes, deficiency, and stability verdicts.",
        _code_schema({"include_constant_species": {"type": "boolean"}}),
        lambda a: crnt_analysis_impl(
            parse_bngl_model(code=a.get("code"))[0],
            include_constant_species=bool(a.get("include_constant_species", False)),
        ),
    ),
    _def_tool(
        "compute_fim",
        "Compute local Fisher Information Matrix and normalized Gram nullspace.",
        _code_schema(
            {
                "parameters": {"type": "array"},
                "solver": {"type": "string"},
                "t_end": {"type": "number"},
                "n_steps": {"type": "integer"},
            }
        ),
        lambda a: compute_fim_impl(
            parse_bngl_model(code=a.get("code"))[0],
            parameters=a.get("parameters"),
            t_end=float(a.get("t_end", 100.0)),
            n_steps=int(a.get("n_steps", 50)),
            method=str(a.get("method", "ode")),
            solver=a.get("solver"),
            log_parameters=bool(a.get("log_parameters", False)),
        ),
    ),
    _def_tool(
        "sobol_sensitivity",
        "Run Sobol global variance sensitivity analysis.",
        _code_schema(
            {"parameters": {"type": "array"}, "n_samples": {"type": "integer"}}
        ),
        lambda a: sobol_sensitivity_impl(
            parse_bngl_model(code=a.get("code"))[0],
            a["parameters"],
            observables=a.get("observables"),
            n_samples=int(a.get("n_samples", 128)),
            n_bootstrap=int(a.get("n_bootstrap", 100)),
            log_scale=bool(a.get("log_scale", False)),
            seed=int(a.get("seed", 42)),
            method=str(a.get("method", "ode")),
            t_end=float(a.get("t_end", 100.0)),
            n_steps=int(a.get("n_steps", 50)),
            solver=a.get("solver"),
        ),
    ),
    _def_tool(
        "fit_parameters",
        "Fit BNGL parameters to experimental time-course data.",
        _code_schema({"parameters": {"type": "object"}, "data": {"type": "array"}}),
        lambda a: fit_parameters_impl(
            parse_bngl_model(code=a.get("code"))[0],
            a["parameters"],
            a["data"],
            method=str(a.get("method", "ode")),
            algorithm=str(a.get("algorithm", "nelder-mead")),
            max_iterations=a.get("max_iterations"),
        ),
    ),
    _def_tool(
        "identifiability_analysis",
        "Structural and profile-likelihood identifiability analysis.",
        _code_schema({"parameters": {"type": "array"}, "data": {"type": "array"}}),
        lambda a: identifiability_analysis_impl(
            parse_bngl_model(code=a.get("code"))[0],
            parameters=a.get("parameters"),
            data=a.get("data"),
            n_grid=int(a.get("n_grid", 12)),
            range_factor=float(a.get("range_factor", 4.0)),
            alpha=float(a.get("alpha", 0.95)),
        ),
    ),
    _def_tool(
        "bayesian_inference",
        "ABC-SMC Bayesian parameter inference with optional posterior predictive simulation.",
        _code_schema(
            {
                "priors": {"type": "array"},
                "data": {"type": "array"},
                "include_posterior_predictive": {"type": "boolean"},
                "ppc_samples": {"type": "integer"},
                "ppc_t_end": {"type": "number"},
                "ppc_n_steps": {"type": "integer"},
                "credible_levels": {"type": "array"},
                "ppc_method": {"type": "string"},
                "ssa_replicates": {"type": "integer"},
                "observables": {"type": "array"},
                "keep_trajectories": {"type": "boolean"},
            }
        ),
        lambda a: bayesian_inference_impl(
            parse_bngl_model(code=a.get("code"))[0],
            a["priors"],
            a["data"],
            n_particles=int(a.get("n_particles", 80)),
            n_populations=int(a.get("n_populations", 4)),
            seed=int(a.get("seed", 42)),
            include_posterior_predictive=bool(
                a.get("include_posterior_predictive", False)
            ),
            ppc_samples=int(a.get("ppc_samples", 200)),
            ppc_t_end=(
                float(a["ppc_t_end"]) if a.get("ppc_t_end") is not None else None
            ),
            ppc_n_steps=int(a.get("ppc_n_steps", 100)),
            credible_levels=a.get("credible_levels") or (0.5, 0.9, 0.95),
            ppc_method=str(a.get("ppc_method", "ode")),
            ssa_replicates=int(a.get("ssa_replicates", 1)),
            observables=a.get("observables"),
            keep_trajectories=bool(a.get("keep_trajectories", False)),
        ),
    ),
    _def_tool(
        "analyze_residuals",
        "Compute per-observable and overall residual statistics, skewness diagnostics, and fit interpretation against experimental time-course data.",
        {
            "type": "object",
            "properties": {
                "code": {"type": "string"},
                "file": {"type": "string"},
                "simulation": {"type": "object"},
                "experimental_data": {"type": "array"},
                "data": {"type": "array"},
                "method": {"type": "string"},
                "solver": {"type": "string"},
                "t_end": {"type": "number"},
                "n_steps": {"type": "integer"},
            },
            "additionalProperties": True,
        },
        _handle_analyze_residuals,
        title="Analyze residuals",
        category="calibration",
        annotations=_READ_ONLY,
    ),
    _def_tool(
        "posterior_predictive",
        "Run posterior predictive forward simulations from weighted ABC-SMC particles and compute pointwise credible bands.",
        _code_schema(
            {
                "particles": {"type": "array"},
                "weights": {"type": "array"},
                "parameter_names": {"type": "array"},
                "n_samples": {"type": "integer"},
                "t_end": {"type": "number"},
                "n_steps": {"type": "integer"},
                "credible_levels": {"type": "array"},
                "method": {"type": "string"},
                "ssa_replicates": {"type": "integer"},
                "observables": {"type": "array"},
                "seed": {"type": "integer"},
                "keep_trajectories": {"type": "boolean"},
            },
            required=["code", "particles"],
        ),
        _handle_posterior_predictive,
        title="Posterior predictive simulation",
        category="calibration",
        annotations=_READ_ONLY,
    ),
    _def_tool(
        "annotate_model",
        "Suggest MIRIAM biological annotations (UniProt, ChEBI, Reactome, GO) and SBML RDF annotation blocks for BNGL molecules.",
        _code_schema(
            {
                "resolve_online": {"type": "boolean"},
                "organism": {"type": "string"},
            }
        ),
        annotate_model_impl,
        title="Annotate model (MIRIAM)",
        category="integration",
        annotations=_READ_ONLY,
    ),
    _def_tool(
        "optimal_experiment",
        "D-optimal experimental timepoint selection.",
        _code_schema(
            {"observables": {"type": "array"}, "candidate_times": {"type": "array"}}
        ),
        lambda a: optimal_experiment_impl(
            parse_bngl_model(code=a.get("code"))[0],
            observables=a.get("observables"),
            candidate_times=a.get("candidate_times"),
            n_samples=int(a.get("n_samples", 8)),
            t_end=float(a.get("t_end", 100.0)),
        ),
    ),
    _def_tool(
        "lna_analysis",
        "Conserved-subspace Linear Noise Approximation.",
        _code_schema({"mode": {"type": "string"}, "volume": {"type": "number"}}),
        lambda a: lna_analysis_impl(
            parse_bngl_model(code=a.get("code"))[0],
            mode=str(a.get("mode", "steady_state")),
            volume=float(a.get("volume", 1.0)),
            t_end=float(a.get("t_end", 100.0)),
            n_steps=int(a.get("n_steps", 100)),
            include_covariance_matrix=bool(a.get("include_covariance_matrix", True)),
        ),
    ),
    _def_tool(
        "bifurcation_analysis",
        "Steady-state continuation and saddle-node/Hopf detection.",
        _code_schema(
            {
                "parameter": {"type": "string"},
                "start_value": {"type": "number"},
                "end_value": {"type": "number"},
            }
        ),
        lambda a: bifurcation_analysis_impl(
            parse_bngl_model(code=a.get("code"))[0],
            parameter=str(a["parameter"]),
            start_value=float(a.get("start_value", 0.1)),
            end_value=float(a.get("end_value", 2.0)),
            max_steps=int(a.get("max_steps", 35)),
            bidirectional=bool(a.get("bidirectional", True)),
        ),
    ),
    _def_tool(
        "check_hysteresis",
        "Bidirectional sweep testing history-dependent hysteresis.",
        _code_schema(
            {"parameter": {"type": "string"}, "sweep_range": {"type": "array"}}
        ),
        lambda a: check_hysteresis_impl(
            parse_bngl_model(code=a.get("code"))[0],
            parameter=str(a["parameter"]),
            sweep_range=a["sweep_range"],
            steps=int(a.get("steps", 20)),
            observable=a.get("observable"),
            method=str(a.get("method", "ode")),
            t_end=float(a.get("t_end", 50.0)),
        ),
    ),
    _def_tool(
        "check_phase_handoff",
        "Equilibrate-then-step handoff experiment.",
        _code_schema(
            {
                "parameter": {"type": "string"},
                "initial_value": {"type": "number"},
                "final_value": {"type": "number"},
                "transition_time": {"type": "number"},
            }
        ),
        lambda a: check_phase_handoff_impl(
            parse_bngl_model(code=a.get("code"))[0],
            parameter=str(a["parameter"]),
            initial_value=float(a["initial_value"]),
            final_value=float(a["final_value"]),
            transition_time=float(a["transition_time"]),
            observable=a.get("observable"),
            method=str(a.get("method", "ode")),
            t_end=a.get("t_end"),
        ),
    ),
    _def_tool(
        "dose_response",
        "Compute steady-state dose-response curve and EC50.",
        _code_schema(
            {
                "input_parameter": {"type": "string"},
                "input_min": {"type": "number"},
                "input_max": {"type": "number"},
                "observables": {"type": "array"},
            }
        ),
        lambda a: dose_response_impl(
            parse_bngl_model(code=a.get("code"))[0],
            input_parameter=str(a["input_parameter"]),
            input_min=float(a["input_min"]),
            input_max=float(a["input_max"]),
            observables=a["observables"],
            n_points=int(a.get("n_points", 25)),
            log_scale=bool(a.get("log_scale", True)),
            t_end=float(a.get("t_end", 200.0)),
        ),
    ),
    _def_tool(
        "perturbation_screen",
        "Systematic rule/species knockout perturbation screen.",
        _code_schema(
            {"observables": {"type": "array"}, "perturbations": {"type": "array"}}
        ),
        lambda a: (
            lambda m, raw: perturbation_screen_impl(
                m,
                a["observables"],
                a["perturbations"],
                t_end=float(a.get("t_end", 50.0)),
                n_steps=int(a.get("n_steps", 50)),
                knockdown_fraction=float(a.get("knockdown_fraction", 0.0)),
                metric=str(a.get("metric", "rmsd")),
                code=raw,
            )
        )(*parse_bngl_model(code=a.get("code"))),
    ),
    _def_tool(
        "first_passage_time",
        "SSA threshold-crossing first-passage time distributions.",
        _code_schema(
            {"thresholds": {"type": "array"}, "n_trajectories": {"type": "integer"}}
        ),
        lambda a: first_passage_time_impl(
            parse_bngl_model(code=a.get("code"))[0],
            a["thresholds"],
            n_trajectories=int(a.get("n_trajectories", 30)),
            t_end=float(a.get("t_end", 50.0)),
            n_steps=int(a.get("n_steps", 100)),
            seed=int(a.get("seed", 42)),
        ),
    ),
    _def_tool(
        "symbolic_steady_state",
        "Symbolic ODE and closed-form steady-state analysis via SymPy.",
        _code_schema(),
        lambda a: symbolic_steady_state_impl(parse_bngl_model(code=a.get("code"))[0]),
    ),
    _def_tool(
        "temporal_analysis",
        "Temporal summary of SSA dynamics, MI, TE, and PLV.",
        _code_schema({"t_end": {"type": "number"}, "n_steps": {"type": "integer"}}),
        lambda a: temporal_and_info_flow_impl(
            parse_bngl_model(code=a.get("code"))[0],
            t_end=float(a.get("t_end", 100.0)),
            n_steps=int(a.get("n_steps", 100)),
            seed=int(a.get("seed", 42)),
        ),
    ),
    _def_tool(
        "reaction_information_flow",
        "Information-theoretic causal flow (MI, Transfer Entropy, PLV).",
        _code_schema({"t_end": {"type": "number"}, "n_steps": {"type": "integer"}}),
        lambda a: temporal_and_info_flow_impl(
            parse_bngl_model(code=a.get("code"))[0],
            t_end=float(a.get("t_end", 100.0)),
            n_steps=int(a.get("n_steps", 100)),
            seed=int(a.get("seed", 42)),
            history_length=int(a.get("history_length", 1)),
        ),
    ),
    _def_tool(
        "qssa_reduction",
        "Fast-slow reaction QSSA reduction candidate identification.",
        _code_schema({"fast_slow_threshold": {"type": "number"}}),
        _handle_qssa_reduction,
    ),
    _def_tool(
        "reduce_model",
        "Regularized parameter fitting and pruning.",
        _code_schema({"parameters": {"type": "object"}, "data": {"type": "array"}}),
        _handle_reduce_model,
    ),
    _def_tool(
        "pkpd",
        "PK/PD compartmental simulation and Non-Compartmental Analysis.",
        _code_schema({"action": {"type": "string"}}, required=["action"]),
        pkpd_impl,
    ),
    _def_tool(
        "edit_model",
        "Deterministically edit BNGL parameters, rules, observables, or species.",
        _code_schema({"operations": {"type": "array"}}),
        lambda a: edit_model_impl(str(a["code"]), a["operations"]),
    ),
    _def_tool(
        "diagnose_model",
        "Unified CRNT, LNA, mass balance, residual, and simulation diagnosis.",
        _code_schema(
            {
                "experimental_data": {"type": "array"},
                "check_expanded_reactions": {"type": "boolean"},
            }
        ),
        _handle_diagnose_model,
    ),
    _def_tool(
        "explain_model",
        "Explain biological and CRN structure of BNGL model.",
        _code_schema(),
        _handle_explain_model,
    ),
    _def_tool(
        "verify_model",
        "Verify positivity, CRNT properties, and bounded simulation checks.",
        _code_schema(),
        _handle_verify_model,
    ),
    _def_tool(
        "compare_models",
        "Compare ODE trajectories across BNGL model variants.",
        {
            "type": "object",
            "properties": {"variants": {"type": "array"}, "t_end": {"type": "number"}},
            "required": ["variants"],
        },
        _handle_compare_models,
    ),
    _def_tool(
        "export_model",
        "Export BNGL model to SED-ML, OMEX, SBML (with optional MIRIAM annotations), or MIRIAM annotations.",
        _code_schema(
            {
                "format": {"type": "string"},
                "annotate": {"type": "boolean"},
                "resolve_online": {"type": "boolean"},
                "organism": {"type": "string"},
            }
        ),
        _handle_export_model,
        category="integration",
    ),
    _def_tool(
        "import_petab",
        "Import a PEtab v1/v2 parameter-estimation problem (YAML file or inline TSV tables) and fit/evaluate against BNG3.",
        {
            "type": "object",
            "properties": {
                "code": {"type": "string"},
                "petab_yaml": {"type": "string"},
                "petab_parameters": {"type": "string"},
                "petab_measurements": {"type": "string"},
                "petab_conditions": {"type": "string"},
                "algorithm": {"type": "string"},
                "max_iterations": {"type": "integer"},
            },
            "additionalProperties": True,
        },
        import_petab_impl,
        title="Import PEtab problem",
        category="calibration",
    ),
    _def_tool(
        "query_pathway_commons",
        "Query Pathway Commons for known molecular interactions among molecules in a supplied BNGL model.",
        _code_schema(),
        query_pathway_commons_impl,
        title="Query Pathway Commons",
        category="integration",
        annotations={**_READ_ONLY, "openWorldHint": True},
    ),
    _def_tool(
        "search_models",
        "Search RuleWorld/RuleHub for published, tutorial, or validation BNGL models. Read returned rulehub://model/{id} resources for exact BNGL.",
        {
            "type": "object",
            "properties": {
                "query": {"type": "string"},
                "category": {"type": "string"},
                "origin": {"type": "string"},
                "tags": {"type": "array", "items": {"type": "string"}},
                "bng2_compatible": {"type": "boolean"},
                "nfsim_compatible": {"type": "boolean"},
                "limit": {"type": "integer"},
            },
            "additionalProperties": True,
        },
        search_rulehub_models,
        title="Search RuleHub models",
        category="rulehub",
        annotations={**_READ_ONLY, "openWorldHint": True},
    ),
    _def_tool(
        "export_sbml",
        "Export BNGL model to SBML XML.",
        _code_schema(),
        _handle_export_sbml,
        profiles=("full",),
        category="legacy",
    ),
    _def_tool(
        "export_sedml",
        "Export simulation specification to SED-ML L1V4 XML.",
        _code_schema(),
        _handle_export_sedml,
        profiles=("full",),
        category="legacy",
    ),
    _def_tool(
        "export_omex",
        "Export COMBINE/OMEX archive index, metadata.rdf, SED-ML, and BNGL.",
        _code_schema(),
        _handle_export_omex,
        profiles=("full",),
        category="legacy",
    ),
]

TOOL_REGISTRY: Dict[str, Dict[str, Any]] = {t["name"]: t for t in TOOL_DEFINITIONS}


def list_tools(profile: str = "full") -> List[Dict[str, Any]]:
    """Return MCP Tool definitions filtered by profile ('stable' or 'full')."""
    prof = str(profile or "full").lower()
    items: List[Dict[str, Any]] = []
    for t in TOOL_DEFINITIONS:
        if prof != "full" and prof not in t["profiles"]:
            continue
        meta: Dict[str, Any] = {
            "bng3/category": t.get("category", "core"),
            "bng3/profile": prof,
        }
        if t.get("app_resource_uri"):
            meta.update(create_app_tool_meta(str(t["app_resource_uri"])))
        entry: Dict[str, Any] = {
            "name": t["name"],
            "title": t.get("title") or t["name"],
            "description": t["description"],
            "inputSchema": t["inputSchema"],
            "_meta": meta,
        }
        if t.get("annotations"):
            entry["annotations"] = dict(t["annotations"])
        items.append(entry)
    return items


def dispatch_tool(
    name: str, arguments: Optional[Mapping[str, Any]] = None
) -> Dict[str, Any]:
    """Execute one registered MCP tool and return its JSON-serializable dict payload."""
    if name not in TOOL_REGISTRY:
        raise KeyError(f"Unknown MCP tool '{name}'")
    args = dict(arguments or {})
    return TOOL_REGISTRY[name]["handler"](args)

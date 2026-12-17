"""Native PEtab v1 import and benchmark negative log-likelihood evaluation.

Implements PEtab v1 (Schmiester et al., 2021, PLOS Comp Biol) YAML problem
specification and TSV table loading (parameters, conditions, observables,
measurements, optional visualization) and exact negative log-likelihood
evaluation on BNG3 models via the native C++ ODE engine.
"""

from __future__ import annotations

import ast
import math
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any, Mapping

import numpy as np
import yaml

import _bionetgen_cpp as _cpp


class PEtabError(ValueError):
    """Base error for PEtab parsing or evaluation failures."""


class PEtabUnsupportedError(PEtabError):
    """Raised when a PEtab problem uses an unsupported extension or option."""


_VALID_SCALES = frozenset({"lin", "log", "log10"})
_VALID_NOISE_DISTRIBUTIONS = frozenset({"normal", "laplace"})


@dataclass(frozen=True)
class PEtabParameter:
    parameter_id: str
    parameter_scale: str = "lin"
    lower_bound: float = -math.inf
    upper_bound: float = math.inf
    nominal_value: float = 1.0
    estimate: bool = True
    prior_type: str = ""
    prior_parameters: str = ""


@dataclass(frozen=True)
class PEtabObservable:
    observable_id: str
    observable_formula: str
    observable_transformation: str = "lin"
    noise_formula: str = "1.0"
    noise_distribution: str = "normal"


@dataclass(frozen=True)
class PEtabCondition:
    condition_id: str
    condition_name: str = ""
    overrides: dict[str, float | str] = field(default_factory=dict)


@dataclass(frozen=True)
class PEtabMeasurement:
    observable_id: str
    simulation_condition_id: str
    time: float
    measurement: float
    preequilibration_condition_id: str = ""
    observable_parameters: tuple[str, ...] = ()
    noise_parameters: tuple[str, ...] = ()


@dataclass
class PEtabProblem:
    parameters: list[PEtabParameter]
    conditions: dict[str, PEtabCondition]
    observables: dict[str, PEtabObservable]
    measurements: list[PEtabMeasurement]
    visualization_rows: list[dict[str, str]] = field(default_factory=list)
    warnings: list[str] = field(default_factory=list)


@dataclass
class PEtabResidual:
    observable_id: str
    simulation_condition_id: str
    preequilibration_condition_id: str
    time: float
    measurement: float
    simulated: float
    sigma: float
    residual: float
    nll: float


@dataclass
class PEtabEvaluationResult:
    nll: float
    chi2: float
    residuals: list[PEtabResidual]
    simulated_by_condition: dict[tuple[str, str], dict[str, np.ndarray]]


def _parse_tsv(text: str) -> list[dict[str, str]]:
    lines = [
        ln.rstrip("\r")
        for ln in text.splitlines()
        if ln.strip() and not ln.lstrip().startswith("#")
    ]
    if len(lines) < 2:
        return []
    delim = "\t" if "\t" in lines[0] else None
    headers = [h.strip() for h in lines[0].split(delim)]
    rows: list[dict[str, str]] = []
    for raw in lines[1:]:
        cols = [c.strip() for c in raw.split(delim)]
        row = {
            headers[i]: (cols[i] if i < len(cols) else "") for i in range(len(headers))
        }
        rows.append(row)
    return rows


def _parse_semicolon_list(raw: str) -> tuple[str, ...]:
    s = raw.strip()
    if not s:
        return ()
    return tuple(part.strip() for part in s.split(";") if part.strip())


def _safe_eval_expr(expr: str, env: Mapping[str, float]) -> float:
    """Evaluate a restricted arithmetic/math expression against numeric symbols."""
    normalized = expr.strip().replace("^", "**")
    tree = ast.parse(normalized, mode="eval")
    funcs = {
        "exp": math.exp,
        "log": math.log,
        "ln": math.log,
        "log10": math.log10,
        "sqrt": math.sqrt,
        "abs": abs,
        "min": min,
        "max": max,
        "sin": math.sin,
        "cos": math.cos,
        "pow": pow,
    }

    def _visit(node: ast.AST) -> float:
        if isinstance(node, ast.Expression):
            return _visit(node.body)
        if isinstance(node, ast.Constant) and isinstance(node.value, (int, float)):
            return float(node.value)
        if isinstance(node, ast.Name):
            if node.id in env:
                return float(env[node.id])
            raise PEtabError(f"Unknown symbol '{node.id}' in PEtab formula '{expr}'")
        if isinstance(node, ast.UnaryOp):
            val = _visit(node.operand)
            if isinstance(node.op, ast.UAdd):
                return +val
            if isinstance(node.op, ast.USub):
                return -val
            raise PEtabUnsupportedError(f"Unsupported unary operator in '{expr}'")
        if isinstance(node, ast.BinOp):
            left = _visit(node.left)
            right = _visit(node.right)
            if isinstance(node.op, ast.Add):
                return left + right
            if isinstance(node.op, ast.Sub):
                return left - right
            if isinstance(node.op, ast.Mult):
                return left * right
            if isinstance(node.op, ast.Div):
                return left / right
            if isinstance(node.op, ast.Pow):
                return left**right
            raise PEtabUnsupportedError(f"Unsupported binary operator in '{expr}'")
        if isinstance(node, ast.Call) and isinstance(node.func, ast.Name):
            fname = node.func.id
            if fname in funcs:
                args = [_visit(a) for a in node.args]
                return float(funcs[fname](*args))
            raise PEtabUnsupportedError(
                f"Unsupported function '{fname}' in PEtab formula '{expr}'"
            )
        raise PEtabUnsupportedError(f"Unsupported syntax in PEtab formula '{expr}'")

    return _visit(tree)


def _scale_to_linear(value: float, scale: str) -> float:
    if scale == "lin":
        return value
    if scale == "log":
        return math.exp(value)
    if scale == "log10":
        return 10.0**value
    raise PEtabUnsupportedError(f"Unsupported parameterScale '{scale}'")


def _transform_value(value: float, scale: str) -> float:
    if scale == "lin":
        return value
    if scale == "log":
        if value <= 0.0:
            raise PEtabError(f"Cannot apply log transformation to non-positive {value}")
        return math.log(value)
    if scale == "log10":
        if value <= 0.0:
            raise PEtabError(
                f"Cannot apply log10 transformation to non-positive {value}"
            )
        return math.log10(value)
    raise PEtabUnsupportedError(f"Unsupported observableTransformation '{scale}'")


def _compute_point_nll(
    simulated: float,
    measurement: float,
    sigma: float,
    obs_scale: str,
    noise_dist: str,
) -> tuple[float, float]:
    """Compute exact PEtab v1 point negative log-likelihood and normalized residual."""
    if not math.isfinite(sigma) or sigma <= 0.0:
        raise PEtabError(
            f"Noise standard deviation sigma must be positive, got {sigma}"
        )
    y_t = _transform_value(simulated, obs_scale)
    m_t = _transform_value(measurement, obs_scale)
    residual = (y_t - m_t) / sigma

    if noise_dist == "normal":
        nll = 0.5 * math.log(2.0 * math.pi * sigma * sigma) + 0.5 * residual * residual
        if obs_scale == "log":
            nll += math.log(measurement)
        elif obs_scale == "log10":
            nll += math.log(measurement * math.log(10.0))
        return nll, residual

    if noise_dist == "laplace":
        if obs_scale == "lin":
            nll = math.log(2.0 * sigma) + abs(residual)
        elif obs_scale == "log":
            nll = math.log(2.0 * sigma * measurement) + abs(residual)
        else:  # log10
            nll = math.log(2.0 * sigma * measurement * math.log(10.0)) + abs(residual)
        return nll, residual

    raise PEtabUnsupportedError(f"Unsupported noiseDistribution '{noise_dist}'")


def _lookup_file(files: Mapping[str, str], ref: str) -> str:
    if ref in files:
        return files[ref]
    ref_name = Path(ref).name
    for k, v in files.items():
        if Path(k).name == ref_name:
            return v
    raise PEtabError(f"Referenced PEtab file '{ref}' not found")


def load_petab_from_strings(
    files: Mapping[str, str],
    yaml_filename: str | None = None,
) -> PEtabProblem:
    """Load a PEtab v1 problem from an in-memory mapping of filename -> contents."""
    if yaml_filename is None:
        yaml_candidates = [k for k in files if k.lower().endswith((".yaml", ".yml"))]
        if not yaml_candidates:
            raise PEtabError("No PEtab YAML problem file found in provided files")
        yaml_filename = yaml_candidates[0]

    yaml_spec = yaml.safe_load(_lookup_file(files, yaml_filename))
    if not isinstance(yaml_spec, dict):
        raise PEtabError("PEtab YAML problem specification must be a mapping")

    fmt_version = yaml_spec.get("format_version", 1)
    if str(fmt_version).strip() not in {"1", "1.0"}:
        raise PEtabUnsupportedError(
            f"Unsupported PEtab format_version '{fmt_version}'; only PEtab v1 is supported"
        )

    if yaml_spec.get("extensions"):
        raise PEtabUnsupportedError(
            f"Unsupported PEtab extensions declared: {yaml_spec['extensions']}"
        )

    param_file = yaml_spec.get("parameter_file")
    if not param_file:
        raise PEtabError("PEtab YAML specification missing required 'parameter_file'")

    parameters: list[PEtabParameter] = []
    for row in _parse_tsv(_lookup_file(files, str(param_file))):
        pid = row.get("parameterId", "").strip()
        if not pid:
            continue
        scale = (row.get("parameterScale") or "lin").strip().lower()
        if scale not in _VALID_SCALES:
            raise PEtabUnsupportedError(
                f"Unsupported parameterScale '{scale}' for parameter '{pid}'"
            )
        parameters.append(
            PEtabParameter(
                parameter_id=pid,
                parameter_scale=scale,
                lower_bound=float(row.get("lowerBound") or "-inf"),
                upper_bound=float(row.get("upperBound") or "inf"),
                nominal_value=float(row.get("nominalValue") or "1.0"),
                estimate=str(row.get("estimate", "1")).strip()
                not in {"0", "false", "False"},
                prior_type=row.get(
                    "objectivePriorType", row.get("priorType", "")
                ).strip(),
                prior_parameters=row.get(
                    "objectivePriorParameters", row.get("priorParameters", "")
                ).strip(),
            )
        )

    problems_list = yaml_spec.get("problems") or []
    if not isinstance(problems_list, list) or not problems_list:
        raise PEtabError(
            "PEtab YAML specification must contain a non-empty 'problems' list"
        )
    if len(problems_list) > 1:
        raise PEtabUnsupportedError(
            "Multiple sub-problems in a single PEtab YAML file are not supported"
        )
    sub = problems_list[0]

    conditions: dict[str, PEtabCondition] = {}
    for cfile in sub.get("condition_files") or []:
        for row in _parse_tsv(_lookup_file(files, str(cfile))):
            cid = row.get("conditionId", "").strip()
            if not cid:
                continue
            cname = row.get("conditionName", "").strip()
            overrides: dict[str, float | str] = {}
            for k, v in row.items():
                if k in {"conditionId", "conditionName"} or v == "":
                    continue
                try:
                    overrides[k] = float(v)
                except ValueError:
                    overrides[k] = v
            conditions[cid] = PEtabCondition(
                condition_id=cid, condition_name=cname, overrides=overrides
            )

    observables: dict[str, PEtabObservable] = {}
    for ofile in sub.get("observable_files") or []:
        for row in _parse_tsv(_lookup_file(files, str(ofile))):
            oid = row.get("observableId", "").strip()
            if not oid:
                continue
            scale = (row.get("observableTransformation") or "lin").strip().lower()
            if scale not in _VALID_SCALES:
                raise PEtabUnsupportedError(
                    f"Unsupported observableTransformation '{scale}' for '{oid}'"
                )
            noise_dist = (row.get("noiseDistribution") or "normal").strip().lower()
            if noise_dist not in _VALID_NOISE_DISTRIBUTIONS:
                raise PEtabUnsupportedError(
                    f"Unsupported noiseDistribution '{noise_dist}' for '{oid}'"
                )
            observables[oid] = PEtabObservable(
                observable_id=oid,
                observable_formula=(row.get("observableFormula") or oid).strip(),
                observable_transformation=scale,
                noise_formula=(row.get("noiseFormula") or "1.0").strip(),
                noise_distribution=noise_dist,
            )

    measurements: list[PEtabMeasurement] = []
    for mfile in sub.get("measurement_files") or []:
        for row in _parse_tsv(_lookup_file(files, str(mfile))):
            oid = row.get("observableId", "").strip()
            cid = row.get("simulationConditionId", "").strip()
            if not oid or not cid:
                continue
            raw_time = row.get("time", "").strip()
            if raw_time.lower() in {"inf", "+inf", "infinity"}:
                raise PEtabUnsupportedError(
                    "Infinite steady-state measurement time ('inf') is not yet supported"
                )
            measurements.append(
                PEtabMeasurement(
                    observable_id=oid,
                    simulation_condition_id=cid,
                    time=float(raw_time),
                    measurement=float(row.get("measurement", "nan")),
                    preequilibration_condition_id=row.get(
                        "preequilibrationConditionId", ""
                    ).strip(),
                    observable_parameters=_parse_semicolon_list(
                        row.get("observableParameters", "")
                    ),
                    noise_parameters=_parse_semicolon_list(
                        row.get("noiseParameters", "")
                    ),
                )
            )

    vis_rows: list[dict[str, str]] = []
    for vfile in sub.get("visualization_files") or []:
        vis_rows.extend(_parse_tsv(_lookup_file(files, str(vfile))))

    return PEtabProblem(
        parameters=parameters,
        conditions=conditions,
        observables=observables,
        measurements=measurements,
        visualization_rows=vis_rows,
    )


def load_petab(yaml_path: str | Path) -> PEtabProblem:
    """Load a PEtab v1 problem from a YAML specification file on disk."""
    path = Path(yaml_path)
    base_dir = path.parent
    yaml_text = path.read_text(encoding="utf-8")
    yaml_spec = yaml.safe_load(yaml_text)
    if not isinstance(yaml_spec, dict):
        raise PEtabError(f"Invalid PEtab YAML specification: {path}")

    files: dict[str, str] = {path.name: yaml_text}
    refs: list[str] = []
    if yaml_spec.get("parameter_file"):
        refs.append(str(yaml_spec["parameter_file"]))
    for sub in yaml_spec.get("problems") or []:
        for key in (
            "condition_files",
            "measurement_files",
            "observable_files",
            "visualization_files",
        ):
            for item in sub.get(key) or []:
                refs.append(str(item))
    for ref in refs:
        fpath = base_dir / ref
        if not fpath.exists():
            raise PEtabError(f"Missing PEtab table '{ref}' referenced by {path}")
        files[ref] = fpath.read_text(encoding="utf-8")

    return load_petab_from_strings(files, yaml_filename=path.name)


def _apply_param_overrides(
    model: Any,
    param_values: Mapping[str, float],
    strict_keys: set[str] | None = None,
) -> None:
    known = {p.name for p in model.parameters}
    for name, val in param_values.items():
        fval = float(val)
        if math.isnan(fval):
            continue
        if name in known:
            model.set_parameter(name, fval)
        elif strict_keys and name in strict_keys:
            raise PEtabUnsupportedError(
                f"Condition override '{name}' is not a BNGL parameter (species-level "
                "condition overrides are not yet supported)"
            )


def _resolve_condition_params(
    base_params: Mapping[str, float],
    condition: PEtabCondition | None,
) -> tuple[dict[str, float], set[str]]:
    resolved = dict(base_params)
    overridden_keys: set[str] = set()
    if condition is None:
        return resolved, overridden_keys
    for k, v in condition.overrides.items():
        if isinstance(v, (int, float)):
            fval = float(v)
            if math.isnan(fval):
                # PEtab v1: NaN in conditions table means retain model/pre-equilibrated value
                resolved.pop(k, None)
                continue
            resolved[k] = fval
            overridden_keys.add(k)
        elif isinstance(v, str) and v.lower() == "nan":
            resolved.pop(k, None)
        elif isinstance(v, str) and v in resolved:
            resolved[k] = float(resolved[v])
            overridden_keys.add(k)
        else:
            raise PEtabError(
                f"Cannot resolve condition override '{k}={v}' in condition '{condition.condition_id}'"
            )
    return resolved, overridden_keys


def evaluate_nll(
    problem: PEtabProblem,
    bngl_source: str,
    parameter_overrides: Mapping[str, float] | None = None,
    *,
    parameters_in_scaled_space: bool = False,
    preequilibration_t_end: float = 1e4,
    atol: float = 1e-10,
    rtol: float = 1e-8,
) -> PEtabEvaluationResult:
    """Evaluate exact PEtab v1 negative log-likelihood on a BNGL model."""
    base_params: dict[str, float] = {}
    scale_by_id: dict[str, str] = {}
    for p in problem.parameters:
        if p.prior_type and p.prior_type.lower() not in {
            "uniform",
            "parameterscaleuniform",
        }:
            raise PEtabUnsupportedError(
                f"Unsupported non-uniform objectivePriorType '{p.prior_type}' for parameter '{p.parameter_id}'"
            )
        base_params[p.parameter_id] = float(p.nominal_value)
        scale_by_id[p.parameter_id] = p.parameter_scale

    if parameter_overrides:
        for pid, val in parameter_overrides.items():
            if parameters_in_scaled_space and pid in scale_by_id:
                base_params[pid] = _scale_to_linear(float(val), scale_by_id[pid])
            else:
                base_params[pid] = float(val)

    # Group measurements by (preequilibrationConditionId, simulationConditionId)
    groups: dict[tuple[str, str], list[PEtabMeasurement]] = {}
    for m in problem.measurements:
        key = (m.preequilibration_condition_id, m.simulation_condition_id)
        groups.setdefault(key, []).append(m)

    simulated_by_condition: dict[tuple[str, str], dict[str, np.ndarray]] = {}
    residuals: list[PEtabResidual] = []
    total_nll = 0.0
    total_chi2 = 0.0

    for (pre_id, sim_id), meas_list in groups.items():
        if sim_id not in problem.conditions:
            raise PEtabError(f"Unknown simulationConditionId '{sim_id}'")
        if pre_id and pre_id not in problem.conditions:
            raise PEtabError(f"Unknown preequilibrationConditionId '{pre_id}'")

        sim_params, sim_override_keys = _resolve_condition_params(
            base_params, problem.conditions[sim_id]
        )
        unique_times = sorted({m.time for m in meas_list})
        if unique_times and unique_times[0] < 0.0:
            raise PEtabError(
                f"Negative measurement time {unique_times[0]} is not supported"
            )
        t_max = max(unique_times) if unique_times else 0.0

        # Parse fresh model and generate network for this condition pair
        model = _cpp.parse_string(bngl_source)

        t_offset = 0.0
        continue_sim = False
        if pre_id:
            pre_params, pre_override_keys = _resolve_condition_params(
                base_params, problem.conditions[pre_id]
            )
            _apply_param_overrides(model, pre_params, pre_override_keys)
            net = _cpp.generate_network(model)
            pre_res = _cpp.simulate_ode(
                model,
                net,
                t_end=float(preequilibration_t_end),
                n_steps=20,
                t_start=0.0,
                rtol=rtol,
                atol=atol,
                steady_state=True,
                steady_state_tol=1e-9,
            )
            t_offset = float(pre_res["time"][-1])
            continue_sim = True

            # Apply simulation condition parameters on the same network/session
            _apply_param_overrides(model, sim_params, sim_override_keys)
        else:
            _apply_param_overrides(model, sim_params, sim_override_keys)
            net = _cpp.generate_network(model)

        sample_times = [t_offset] + [t_offset + t for t in unique_times if t > 0.0]
        sim_res = _cpp.simulate_ode(
            model,
            net,
            t_end=t_offset + max(t_max, 1e-12),
            n_steps=max(len(sample_times) - 1, 1),
            t_start=t_offset,
            rtol=rtol,
            atol=atol,
            sample_times=sample_times,
            continue_simulation=continue_sim,
        )
        sim_times = np.asarray(sim_res["time"], dtype=float) - t_offset
        obs_dict = sim_res["observables"]
        obs_names = list(obs_dict.keys())

        cond_obs: dict[str, np.ndarray] = {"time": sim_times}
        for name in obs_names:
            cond_obs[name] = np.asarray(obs_dict[name], dtype=float)
        simulated_by_condition[(pre_id, sim_id)] = cond_obs

        for m in meas_list:
            if m.observable_id not in problem.observables:
                raise PEtabError(f"Unknown observableId '{m.observable_id}'")
            obs_def = problem.observables[m.observable_id]

            env: dict[str, float] = dict(sim_params)
            env["time"] = m.time
            for name in obs_names:
                env[name] = float(np.interp(m.time, sim_times, cond_obs[name]))

            for idx, raw_op in enumerate(m.observable_parameters, start=1):
                val = (
                    float(sim_params[raw_op]) if raw_op in sim_params else float(raw_op)
                )
                env[f"observableParameter{idx}_{obs_def.observable_id}"] = val

            for idx, raw_np in enumerate(m.noise_parameters, start=1):
                val = (
                    float(sim_params[raw_np]) if raw_np in sim_params else float(raw_np)
                )
                env[f"noiseParameter{idx}_{obs_def.observable_id}"] = val

            sim_val = _safe_eval_expr(obs_def.observable_formula, env)
            noise_env = dict(env)
            noise_env[obs_def.observable_id] = sim_val
            sigma = _safe_eval_expr(obs_def.noise_formula, noise_env)
            pt_nll, pt_res = _compute_point_nll(
                sim_val,
                m.measurement,
                sigma,
                obs_def.observable_transformation,
                obs_def.noise_distribution,
            )
            total_nll += pt_nll
            total_chi2 += pt_res * pt_res
            residuals.append(
                PEtabResidual(
                    observable_id=m.observable_id,
                    simulation_condition_id=sim_id,
                    preequilibration_condition_id=pre_id,
                    time=m.time,
                    measurement=m.measurement,
                    simulated=sim_val,
                    sigma=sigma,
                    residual=pt_res,
                    nll=pt_nll,
                )
            )

    return PEtabEvaluationResult(
        nll=total_nll,
        chi2=total_chi2,
        residuals=residuals,
        simulated_by_condition=simulated_by_condition,
    )

"""Schema validation, retired solver guards, and BNGL parsing helpers for BNG3 MCP."""

from __future__ import annotations

import os
import tempfile
from pathlib import Path
from typing import Any, Dict, List, Optional, Sequence, Set, Tuple

import bionetgen
from bionetgen import BioNetGenModel

RETIRED_SOLVERS: Set[str] = {"rosenbrock23", "rk45", "webgpu_rk4"}
SUPPORTED_SOLVERS: Set[str] = {
    "auto",
    "cvode",
    "cvode_auto",
    "cvode_sparse",
    "cvode_jac",
    "rk4",
    "euler",
}
SUPPORTED_METHODS: Set[str] = {
    "ode",
    "ssa",
    "nf",
    "nfcore",
    "nfnext",
    "pla",
    "psa",
    "default",
}


def validate_solver(solver: Optional[str]) -> str:
    """Validate ODE solver name, failing explicitly on retired legacy solvers."""
    if solver is None:
        return "cvode"
    key = str(solver).strip().lower()
    if key in RETIRED_SOLVERS:
        raise ValueError(
            f"Retired legacy solver '{solver}' is not supported in BNG3; "
            f"use one of {sorted(SUPPORTED_SOLVERS)}."
        )
    if key not in SUPPORTED_SOLVERS:
        raise ValueError(
            f"Unsupported solver '{solver}'; expected one of {sorted(SUPPORTED_SOLVERS)}."
        )
    return key


def normalize_method(method: Optional[str]) -> str:
    """Normalize simulation method."""
    if method is None or str(method).strip().lower() == "default":
        return "ode"
    key = str(method).strip().lower()
    if key not in SUPPORTED_METHODS:
        raise ValueError(
            f"Unsupported simulation method '{method}'; expected one of {sorted(SUPPORTED_METHODS)}."
        )
    return key


def solver_simulate_kwargs(solver: Optional[str]) -> Dict[str, Any]:
    """Map validated CVODE solver option onto BioNetGenModel.simulate kwargs."""
    key = validate_solver(solver)
    if key == "cvode_sparse":
        return {"sparse": True}
    if key in {"auto", "cvode", "cvode_auto", "cvode_jac"}:
        return {"sparse": False}
    raise ValueError(
        f"UNSUPPORTED_SOLVER: solver '{key}' is only supported for direct ODE simulation, "
        "not CVODE-only scan/sensitivity workflows."
    )


def run_model_simulation(
    model: BioNetGenModel,
    *,
    method: Optional[str] = None,
    solver: Optional[str] = None,
    t_end: float = 100.0,
    n_steps: int = 100,
    **sim_kwargs: Any,
) -> Any:
    """Execute simulation, dispatching explicit RK4/Euler solvers without CVODE fallback."""
    solver_key = validate_solver(solver)
    method_key = normalize_method(method)
    if solver_key in {"rk4", "euler"}:
        if method_key != "ode":
            raise ValueError(
                f"UNSUPPORTED_SOLVER: solver '{solver_key}' requires method='ode', got '{method_key}'."
            )
        from bionetgen.model import SimResult

        if model._network is None:
            model.generate_network()
        raw = bionetgen._native_cpp.simulate_ode(
            model._model,
            model._network,
            t_end=float(t_end),
            n_steps=int(n_steps),
            method=solver_key,
            rtol=float(sim_kwargs.get("rtol", 1e-8)),
            atol=float(sim_kwargs.get("atol", 1e-8)),
            max_num_steps=int(sim_kwargs.get("max_num_steps", 0)),
            sparse=False,
            fresh_from_initial_state=True,
        )
        if isinstance(raw, dict):
            raw.setdefault("backend", f"native:{solver_key}")
        return SimResult(raw)

    merged_kwargs = {**solver_simulate_kwargs(solver_key), **sim_kwargs}
    return model.simulate(
        method=method_key,
        t_end=float(t_end),
        n_steps=int(n_steps),
        **merged_kwargs,
    )


def parse_bngl_model(
    code: Optional[str] = None, file_path: Optional[str] = None
) -> Tuple[BioNetGenModel, str]:
    """Parse BNGL either from source string or bounded workspace file path."""
    if file_path is not None:
        resolved = resolve_local_path(str(file_path))
        text = resolved.read_text(encoding="utf-8")
        model = bionetgen.load(str(resolved))
        return model, text
    if code is None or not str(code).strip():
        raise ValueError("Provide non-empty 'code' or 'file'.")
    text = str(code)
    cpp_model = bionetgen._native_cpp.parse_string(text)
    return BioNetGenModel(cpp_model), text


def resolve_local_path(file_path: str) -> Path:
    """Resolve and verify an input file path within workspace or temp boundaries."""
    resolved = Path(file_path).resolve()
    cwd = Path(os.getcwd()).resolve()
    allowed_roots = [
        cwd,
        Path("/tmp").resolve(),
        Path("/private/tmp").resolve(),
        Path(tempfile.gettempdir()).resolve(),
    ]
    if not any(resolved == root or root in resolved.parents for root in allowed_roots):
        raise PermissionError(
            f"Access denied: path '{file_path}' resolves outside allowed workspace/temp roots."
        )
    if not resolved.exists() or not resolved.is_file():
        raise FileNotFoundError(f"Input file not found: {file_path}")
    return resolved


def param_value(param_obj: Any) -> float:
    """Extract numeric float value from a C++ Parameter object."""
    if param_obj.value is not None:
        return float(param_obj.value)
    return float(param_obj.expression.evaluate({}, 0.0))


def build_sim_result_payload(
    sim_result: Any,
    output_mode: str = "full",
    max_events: Optional[int] = None,
    requested_t_end: Optional[float] = None,
) -> Dict[str, Any]:
    """Convert BioNetGenModel.simulate result into JSON-serializable MCP payload."""
    times = [float(t) for t in sim_result.time]
    obs_names = list(sim_result.observable_names)
    data_rows: List[Dict[str, float]] = []
    for i, t in enumerate(times):
        row: Dict[str, float] = {"time": t}
        for name in obs_names:
            row[name] = float(sim_result.observables[name][i])
        data_rows.append(row)

    stopped_early = False
    stop_reason: Optional[str] = None
    if (
        max_events is not None
        and requested_t_end is not None
        and times
        and times[-1] < float(requested_t_end) - 1e-12
    ):
        stopped_early = True
        stop_reason = "max_events_reached"

    payload: Dict[str, Any] = {
        "headers": ["time", *obs_names],
        "time": times,
        "observables": {
            name: [float(v) for v in sim_result.observables[name]] for name in obs_names
        },
        "data": data_rows,
        "n_steps": len(times) - 1 if times else 0,
        "backend": str(getattr(sim_result, "backend", "native") or "native"),
        "stopped_early": stopped_early,
    }
    if stop_reason is not None:
        payload["stop_reason"] = stop_reason
        payload["max_events"] = int(max_events) if max_events is not None else None

    if (
        output_mode != "observables_only"
        and getattr(sim_result, "concentrations", None) is not None
    ):
        conc = sim_result.concentrations
        if hasattr(conc, "tolist"):
            payload["species_data"] = conc.tolist()
    return payload


def extract_observable_names(
    model: BioNetGenModel, requested: Optional[Sequence[str]] = None
) -> List[str]:
    """Return validated observable names for a model."""
    available = [obs.name for obs in model.observables]
    if not requested:
        return available
    missing = [name for name in requested if name not in available]
    if missing:
        raise ValueError(f"Unknown observable(s): {missing}; available: {available}")
    return list(requested)

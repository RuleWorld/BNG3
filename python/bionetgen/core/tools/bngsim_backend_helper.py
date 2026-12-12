"""Compatibility shim for PyBioNetGen's bngsim_backend_helper API."""

from __future__ import annotations

import math
import os
from dataclasses import dataclass
from typing import Any

from bionetgen.core.exc import BNGSimError
from bionetgen.core.tools.bngsim_bridge import (
    BngsimDirectJob,
    FORMAT_BNG_XML,
    FORMAT_NET,
    execute_bngsim_direct_job,
)

NETWORK_METHOD_ALIASES = {
    "cvode": "ode",
    "ode": "ode",
    "ssa": "ssa",
    "psa": "psa",
    "rm": "rm",
}
NF_METHOD_ALIASES = {"nf": "nf", "nfsim": "nf", "nf_reject": "nf"}
NETWORK_FREE_METHODS = frozenset({"nf", "rm"})
ARTIFACT_FORMAT_ALIASES = {
    "net": FORMAT_NET,
    ".net": FORMAT_NET,
    "bng-xml": FORMAT_BNG_XML,
    "bng_xml": FORMAT_BNG_XML,
    "xml": FORMAT_BNG_XML,
    ".xml": FORMAT_BNG_XML,
}


@dataclass(frozen=True)
class BackendHelperJob:
    artifact_path: str
    artifact_format: str
    method: str
    simulation_options: dict[str, Any]
    output_dir: str
    output_root: str
    backend_flags: dict[str, Any]


def _as_number(value: Any, default: float | None = None):
    if value is None or isinstance(value, bool):
        return default
    try:
        number = float(value)
    except (TypeError, ValueError, OverflowError):
        return default
    if not math.isfinite(number):
        return default
    return number


def _as_int(value: Any, default: int | None = None):
    if value is None or isinstance(value, bool):
        return default
    if isinstance(value, int):
        return value
    number = _as_number(value)
    if number is None or not number.is_integer():
        return default
    return int(number)


def _require_finite_number(name: str, raw: Any, default: float | None = None) -> float:
    if raw is None:
        if default is not None:
            return default
        raise BNGSimError(f"Invalid {name}: expected a finite number, got None")
    if isinstance(raw, bool):
        raise BNGSimError(f"Invalid {name}: expected a finite number, got {raw!r}")
    try:
        value = float(raw)
    except (TypeError, ValueError, OverflowError) as exc:
        raise BNGSimError(
            f"Invalid {name}: expected a finite number, got {raw!r}"
        ) from exc
    if not math.isfinite(value):
        raise BNGSimError(f"Invalid {name}: expected a finite number, got {raw!r}")
    return value


def _require_int_option(name: str, raw: Any, minimum: int) -> int:
    if isinstance(raw, bool):
        raise BNGSimError(
            f"Invalid {name}: expected an integer >= {minimum}, got {raw!r}"
        )
    if isinstance(raw, int):
        if raw < minimum:
            raise BNGSimError(
                f"Invalid {name}: expected an integer >= {minimum}, got {raw!r}"
            )
        return raw
    try:
        value = float(raw)
    except (TypeError, ValueError, OverflowError) as exc:
        raise BNGSimError(
            f"Invalid {name}: expected an integer >= {minimum}, got {raw!r}"
        ) from exc
    if not math.isfinite(value) or not value.is_integer() or int(value) < minimum:
        raise BNGSimError(
            f"Invalid {name}: expected an integer >= {minimum}, got {raw!r}"
        )
    return int(value)


def _parse_nf_param_flags(param: Any) -> dict[str, Any]:
    if not isinstance(param, str):
        return {}
    toks = param.strip().strip('"').strip("'").split()
    out: dict[str, Any] = {}
    i = 0
    while i < len(toks):
        tok = toks[i]
        if tok in ("-ogf", "--ogf"):
            out["print_functions"] = 1
        elif tok in ("-gml", "--gml", "-globalMoleculeLimit"):
            if i + 1 < len(toks):
                gml = _as_int(toks[i + 1])
                if gml is not None:
                    out["gml"] = gml
                i += 1
        i += 1
    return out


def _normalize_method(method: Any) -> str:
    method_name = str(method or "").strip().lower()
    if method_name in NETWORK_METHOD_ALIASES:
        return NETWORK_METHOD_ALIASES[method_name]
    if method_name in NF_METHOD_ALIASES:
        return NF_METHOD_ALIASES[method_name]
    raise BNGSimError(f"Unsupported BNGsim backend method: {method!r}")


def _normalize_artifact_format(raw_format: Any, artifact_path: str) -> str:
    if raw_format is not None:
        fmt = ARTIFACT_FORMAT_ALIASES.get(str(raw_format).strip().lower())
        if fmt is None:
            raise BNGSimError(
                f"Unsupported BNGsim backend artifact format: {raw_format!r}"
            )
        return fmt
    ext = os.path.splitext(artifact_path)[1].lower()
    fmt = ARTIFACT_FORMAT_ALIASES.get(ext)
    if fmt is None:
        raise BNGSimError(
            f"Could not infer BNGsim backend artifact format from {artifact_path!r}"
        )
    return fmt


def _output_dir_and_root(payload: dict[str, Any]) -> tuple[str, str]:
    output_prefix = payload.get("output_prefix") or payload.get("output_path_root")
    if output_prefix:
        output_prefix = os.path.abspath(str(output_prefix))
        output_dir = os.path.dirname(output_prefix) or os.getcwd()
        output_root = os.path.basename(output_prefix)
        return output_dir, output_root
    output_dir = os.path.abspath(str(payload.get("output_dir") or os.getcwd()))
    output_root = payload.get("output_root")
    if not output_root:
        artifact_path = str(
            payload.get("artifact_path") or payload.get("input_path") or ""
        )
        output_root = os.path.splitext(os.path.basename(artifact_path))[0]
    return output_dir, str(output_root)


def load_backend_job(payload: dict[str, Any]) -> BackendHelperJob:
    artifact_path = payload.get("artifact_path") or payload.get("input_path")
    if not artifact_path:
        raise BNGSimError("BNGsim backend job is missing artifact_path")
    artifact_path = os.path.abspath(str(artifact_path))
    method = _normalize_method(payload.get("method"))
    method_override = (
        os.environ.get("BIONETGEN_BNGSIM_BACKEND_METHOD", "").strip().lower()
    )
    if method_override == "rm" and method == "nf":
        method = "rm"
    artifact_format = _normalize_artifact_format(
        payload.get("artifact_format") or payload.get("input_format"), artifact_path
    )
    output_dir, output_root = _output_dir_and_root(payload)
    sim_options = dict(
        payload.get("simulation_options") or payload.get("options") or {}
    )
    backend_flags = dict(payload.get("backend_flags") or {})
    return BackendHelperJob(
        artifact_path=artifact_path,
        artifact_format=artifact_format,
        method=method,
        simulation_options=sim_options,
        output_dir=output_dir,
        output_root=output_root,
        backend_flags=backend_flags,
    )


def direct_job_from_backend_job(job: BackendHelperJob) -> BngsimDirectJob:
    opts = dict(job.simulation_options)
    t_start = _require_finite_number("t_start", opts.pop("t_start", None), 0.0)
    t_end = _require_finite_number("t_end", opts.pop("t_end", None), 100.0)
    if t_end < t_start:
        raise BNGSimError(
            f"Invalid time span: t_end ({t_end}) must be >= t_start ({t_start})"
        )
    if job.method in NETWORK_FREE_METHODS and t_start != 0.0:
        shifted_t_end = t_end - t_start
        if not math.isfinite(shifted_t_end):
            raise BNGSimError(
                f"Invalid time span: shifted t_end ({shifted_t_end}) is not finite"
            )
        t_end = shifted_t_end
        t_start = 0.0
    sample_times = opts.pop("sample_times", None)
    raw_n_points = opts.pop("n_points", None)
    raw_n_steps = opts.pop("n_steps", opts.pop("n_output_steps", None))
    n_points = (
        None
        if raw_n_points is None
        else _require_int_option("n_points", raw_n_points, 1)
    )
    n_steps = (
        None if raw_n_steps is None else _require_int_option("n_steps", raw_n_steps, 0)
    )
    if sample_times:
        if isinstance(sample_times, (str, bytes)):
            raise BNGSimError(
                f"Invalid sample_times: expected a sequence of finite numbers, got {sample_times!r}"
            )
        try:
            raw_times = list(sample_times)
        except TypeError as exc:
            raise BNGSimError(
                f"Invalid sample_times: expected a sequence of finite numbers, got {sample_times!r}"
            ) from exc
        validated_times = [
            _require_finite_number("sample_times entry", t) for t in raw_times
        ]
        sample_times = [float(t_start)] + validated_times
        opts["sample_times"] = sample_times
        n_points = len(sample_times)
    elif n_points is None:
        n_points = (n_steps if n_steps is not None else 100) + 1
    return BngsimDirectJob(
        input_path=job.artifact_path,
        input_format=job.artifact_format,
        method=job.method,
        t_span=(float(t_start), float(t_end)),
        n_points=int(n_points),
        output_dir=job.output_dir,
        output_root=job.output_root,
        bngsim_options=opts,
    )


def execute_backend_payload(payload: dict[str, Any]) -> dict[str, Any]:
    job = load_backend_job(payload)
    return execute_bngsim_direct_job(direct_job_from_backend_job(job))


def serve(socket_path: str) -> int:
    raise BNGSimError(
        "BNG3 does not provide the PyBioNetGen bngsim backend helper server"
    )


def main(argv: list[str] | None = None) -> int:
    raise BNGSimError("BNG3 does not provide the PyBioNetGen bngsim backend helper CLI")

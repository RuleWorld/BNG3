"""Opt-in LANL BNGsim backend introspection and optional Python package bridge.

Native BNG3 solvers remain the strict default (ADR 0003). BNGsim is strictly
opt-in via ``backend="bngsim"`` (or ``BIONETGEN_FINITE_BACKEND=bngsim``).

Execution order when ``backend="bngsim"`` is requested:
1. Compiled C++ adapter (``BUILD_BNGSIM_ADAPTER=ON``), in-memory with zero
   ``.net`` serialization.
2. Optional installed LANL Python ``bngsim`` package (``pip install bngsim``),
   validated by the exact same fail-closed semantic lowering check
   (``_cpp.check_bngsim_lowering``) and runtime option guards before
   constructing a temporary ``.net`` handoff.
3. Otherwise fail closed with an explicit ``RuntimeError`` — never silently
   fall back to native solvers.
"""

from __future__ import annotations

import importlib
import math
import os
import warnings
from collections.abc import Iterable
from pathlib import Path
from tempfile import TemporaryDirectory
from typing import Any, Optional

import numpy as np

_FINITE_AUTO_ALIASES = frozenset({"", "auto", "automatic"})
_FINITE_NATIVE_ALIASES = frozenset({"native", "bng3", "default"})
_FINITE_BNGSIM_ALIASES = frozenset({"bngsim", "bng_sim", "bng-sim"})
_NF_ALLOWED_ALIASES = frozenset(
    {
        "",
        "auto",
        "automatic",
        "native",
        "bng3",
        "default",
        "nf",
        "nfsim",
        "nfcore",
        "nfnext",
    }
)


def normalize_finite_backend(backend: Optional[str]) -> str:
    """Normalize a finite-network backend selector to 'auto', 'native', or 'bngsim'."""
    effective = backend
    if effective is None:
        effective = os.environ.get("BIONETGEN_FINITE_BACKEND", "auto")
    if not isinstance(effective, str):
        raise TypeError("backend must be a string")
    key = effective.strip().lower()
    if key in _FINITE_AUTO_ALIASES:
        return "auto"
    if key in _FINITE_NATIVE_ALIASES:
        return "native"
    if key in _FINITE_BNGSIM_ALIASES:
        return "bngsim"
    raise ValueError(
        f"Unknown backend: {effective!r}. Use 'auto', 'native', or 'bngsim'."
    )


def validate_nf_backend(backend: Optional[str], method: str) -> bool:
    """Validate backend selector for network-free methods.

    Returns True when BNGsim's bundled NFsim/RuleMonkey engine was explicitly
    selected (``backend="bngsim"``), False for native BNG3 network-free engines.
    """
    if backend is None:
        return False
    if not isinstance(backend, str):
        raise TypeError("backend must be a string")
    key = backend.strip().lower()
    if key in _FINITE_BNGSIM_ALIASES:
        if method in ("nf", "nfsim", "rm", "rulemonkey"):
            return True
        raise ValueError(f"backend='bngsim' is not valid for method={method!r}")
    if key not in _NF_ALLOWED_ALIASES:
        raise ValueError(
            f"Unknown backend: {backend!r} for method={method!r}. "
            "Use 'auto', 'native', or 'bngsim'."
        )
    return False


def _import_python_bngsim() -> Optional[Any]:
    """Return the optional installed LANL ``bngsim`` module if usable, else None."""
    try:
        mod = importlib.import_module("bngsim")
    except ImportError:
        return None
    model_cls = getattr(mod, "Model", None)
    sim_cls = getattr(mod, "Simulator", None)
    if model_cls is None or not hasattr(model_cls, "from_net") or sim_cls is None:
        return None
    return mod


def _cpp_module():
    from bionetgen.model import _cpp

    return _cpp


def bngsim_capabilities() -> dict[str, Any]:
    """Return structured capability metadata for the optional BNGsim backend."""
    cpp = _cpp_module()
    cpp_caps = (
        dict(cpp.bngsim_capabilities())
        if cpp is not None and hasattr(cpp, "bngsim_capabilities")
        else {
            "available": False,
            "version": "unavailable",
            "supports_ode": False,
            "supports_ssa": False,
            "supports_psa": False,
            "supports_pla": False,
        }
    )
    cpp_available = bool(cpp_caps.get("available", False))
    py_mod = _import_python_bngsim()
    py_available = py_mod is not None
    py_version = (
        str(getattr(py_mod, "__version__", "unknown")) if py_available else None
    )

    if cpp_available:
        return {
            "available": True,
            "provider": "cpp",
            "cpp_adapter": True,
            "python_package": py_available,
            "version": str(cpp_caps.get("version", "unknown")),
            "python_version": py_version,
            "supports_ode": bool(cpp_caps.get("supports_ode", False)),
            "supports_ssa": bool(cpp_caps.get("supports_ssa", False)),
            "supports_psa": bool(cpp_caps.get("supports_psa", False)),
            "supports_pla": bool(cpp_caps.get("supports_pla", False)),
        }
    if py_available:
        return {
            "available": True,
            "provider": "python",
            "cpp_adapter": False,
            "python_package": True,
            "version": py_version or "unknown",
            "python_version": py_version,
            "supports_ode": True,
            "supports_ssa": True,
            "supports_psa": True,
            "supports_pla": False,
        }
    return {
        "available": False,
        "provider": None,
        "cpp_adapter": False,
        "python_package": False,
        "version": "unavailable",
        "python_version": None,
        "supports_ode": False,
        "supports_ssa": False,
        "supports_psa": False,
        "supports_pla": False,
    }


def bngsim_available() -> bool:
    """Return True if BNGsim is available via C++ adapter or optional Python package."""
    return bool(bngsim_capabilities()["available"])


def bngsim_version() -> str:
    """Return the active BNGsim revision/version or 'unavailable'."""
    return str(bngsim_capabilities()["version"])


def _parse_non_negative_int(value: Any, name: str) -> int:
    """Validate and convert an integer option, rejecting bools, non-finite, fractional, and negative values."""
    if isinstance(value, (bool, np.bool_)):
        raise RuntimeError(
            f"BNGsim adapter rejected {name}: {name} must be a non-negative integer"
        )
    if isinstance(value, (int, np.integer)):
        val_i = int(value)
    elif isinstance(value, (float, np.floating)):
        val_f = float(value)
        if not math.isfinite(val_f) or not val_f.is_integer():
            raise RuntimeError(
                f"BNGsim adapter rejected {name}: {name} must be a finite non-negative integer"
            )
        val_i = int(val_f)
    else:
        raise RuntimeError(
            f"BNGsim adapter rejected {name}: {name} must be a finite non-negative integer"
        )
    if val_i < 0:
        raise RuntimeError(
            f"BNGsim adapter rejected {name}: {name} must be non-negative"
        )
    return val_i


def _materialize_sample_times(
    sample_times: Optional[Iterable[float]],
) -> list[float]:
    """Materialize an optional 1D iterable of sample times into a list of floats."""
    if sample_times is None:
        return []
    if isinstance(sample_times, (str, bytes, bytearray)):
        raise RuntimeError(
            "BNGsim adapter rejected sample_times: sample_times must be a 1D iterable of finite numbers"
        )
    if isinstance(sample_times, np.ndarray):
        if sample_times.ndim != 1 or sample_times.dtype == np.bool_:
            raise RuntimeError(
                "BNGsim adapter rejected sample_times: sample_times must be a 1D iterable of finite numbers"
            )
    try:
        items = list(sample_times)
    except TypeError as exc:
        raise RuntimeError(
            "BNGsim adapter rejected sample_times: sample_times must be a 1D iterable of finite numbers"
        ) from exc
    result: list[float] = []
    for item in items:
        if isinstance(item, (bool, np.bool_)):
            raise RuntimeError(
                "BNGsim adapter rejected sample_times: sample_times must contain finite numbers, not booleans"
            )
        try:
            result.append(float(item))
        except (TypeError, ValueError) as exc:
            raise RuntimeError(
                "BNGsim adapter rejected sample_times: sample_times must contain finite numbers"
            ) from exc
    return result


def _validate_runtime_options(
    *,
    method: str,
    n_species: int,
    stop_if: str,
    sparse: bool,
    check_product_scale: float,
    steady_state: bool,
    steady_state_tol: float,
    sample_times: Optional[Iterable[float]],
    max_sim_steps: int,
    output_step_interval: int,
    batch_size: int,
    psa_poplevel: float = 100.0,
    max_num_steps: int = 0,
) -> None:
    """Mirror cpp/engine/BngsimBackend.cpp fail-closed runtime option checks."""
    sample_times_list = _materialize_sample_times(sample_times)
    if sample_times_list:
        prev_t: float | None = None
        for t_val in sample_times_list:
            if not math.isfinite(t_val):
                raise RuntimeError(
                    "BNGsim adapter rejected sample_times: all sample_times must be finite"
                )
            if prev_t is not None and t_val < prev_t:
                raise RuntimeError(
                    "BNGsim adapter rejected sample_times: sample_times must be non-decreasing"
                )
            prev_t = t_val

    if method == "ode":
        _parse_non_negative_int(max_num_steps, "max_num_steps")
        check_scale_f = float(check_product_scale)
        if not math.isfinite(check_scale_f) or check_scale_f < 0.0:
            raise RuntimeError(
                "BNGsim adapter rejected check_product_scale: value must be finite and non-negative"
            )
        if steady_state:
            if n_species == 0:
                raise RuntimeError(
                    "BNGsim adapter rejected steady_state: empty-state steady-state truncation differs; "
                    "native stops at the first non-initial output point while BNGsim returns the full algebraic-only grid"
                )
            steady_state_tol_f = float(steady_state_tol)
            if not math.isfinite(steady_state_tol_f) or steady_state_tol_f <= 0.0:
                raise RuntimeError(
                    "BNGsim adapter rejected steady_state_tol: a finite positive tolerance is required to match native semantics"
                )
    elif method in ("ssa", "psa"):
        if method == "psa":
            if not math.isfinite(float(psa_poplevel)) or float(psa_poplevel) <= 1.0:
                raise RuntimeError(
                    "BNGsim adapter rejected poplevel: BNGsim PSA requires finite poplevel > 1 "
                    "(use method='ssa' for exact unscaled SSA)"
                )
        batch_size_i = _parse_non_negative_int(batch_size, "batch_size")
        if batch_size_i > 0:
            raise RuntimeError(
                "BNGsim backend does not support batch_size; use backend='native' or 'auto'"
            )
        if stop_if:
            raise RuntimeError(
                "BNGsim adapter rejected stop_if: native event stop expressions are not supported"
            )
        max_sim_steps_i = _parse_non_negative_int(max_sim_steps, "max_sim_steps")
        if max_sim_steps_i > 0:
            label = "PSA" if method == "psa" else "SSA"
            raise RuntimeError(
                f"BNGsim adapter rejected max_sim_steps: BNGsim {label} has no reaction-event cap"
            )
        output_step_interval_i = _parse_non_negative_int(
            output_step_interval, "output_step_interval"
        )
        if output_step_interval_i > 0 and not sample_times_list:
            raise RuntimeError(
                "BNGsim adapter rejected output_step_interval: event-indexed output is not represented by TimeSpec"
            )
    else:
        raise RuntimeError(
            f"BNGsim backend does not yet support method='{method}'; native fallback required"
        )


def _convert_python_bngsim_result(
    bngsim_result: Any,
    *,
    expected_observable_names: list[str],
    expected_sample_times: Optional[Iterable[float]],
) -> dict[str, Any]:
    """Convert a LANL Python ``bngsim.Result`` into BNG3's SimResult raw dict."""
    time_arr = np.asarray(bngsim_result.time, dtype=float)
    expected_times = _materialize_sample_times(expected_sample_times)
    if expected_times and len(time_arr) != len(expected_times):
        raise RuntimeError(
            "BNGsim adapter rejected sample_times: BNGsim result length did not match requested sample_times"
        )

    raw_species = getattr(bngsim_result, "species", None)
    conc_arr = (
        np.asarray(raw_species, dtype=float)
        if raw_species is not None
        else np.empty((len(time_arr), 0), dtype=float)
    )
    if conc_arr.ndim == 1:
        conc_arr = conc_arr.reshape(len(time_arr), -1)

    observables: dict[str, np.ndarray] = {}
    raw_obs = getattr(bngsim_result, "observables", None)
    obs_names = list(
        getattr(bngsim_result, "observable_names", expected_observable_names)
    )
    if isinstance(raw_obs, dict):
        for name in obs_names:
            if name in raw_obs:
                observables[name] = np.asarray(raw_obs[name], dtype=float)
    elif raw_obs is not None and obs_names:
        obs_arr = np.asarray(raw_obs, dtype=float)
        if obs_arr.ndim == 1:
            obs_arr = obs_arr.reshape(len(time_arr), -1)
        if obs_arr.shape[1] != len(obs_names):
            raise RuntimeError(
                "BNGsim result conversion failed: observable column count mismatch"
            )
        for idx, name in enumerate(obs_names):
            observables[str(name)] = np.array(obs_arr[:, idx], dtype=float, copy=True)

    return {
        "time": time_arr,
        "concentrations": conc_arr,
        "observables": observables,
        "backend": "bngsim",
        "construction_path": "python-bngsim",
    }


def simulate_via_python_bngsim(
    cpp_model: Any,
    cpp_network: Any,
    *,
    method: str,
    t_start: float,
    t_end: float,
    n_steps: int,
    rtol: float,
    atol: float,
    seed: Optional[int],
    max_step: float,
    steady_state: bool,
    steady_state_tol: float,
    stop_if: str,
    sample_times: Optional[Iterable[float]],
    max_sim_steps: int,
    output_step_interval: int,
    sparse: bool,
    check_product_scale: float,
    batch_size: int,
    psa_poplevel: float = 100.0,
    max_num_steps: int = 0,
) -> dict[str, Any]:
    """Run ODE, SSA, or PSA via an installed LANL Python ``bngsim`` package.

    Caller must have already passed ``_cpp.check_bngsim_lowering``. Fails
    closed on any unsupported option or solver failure; never falls back.
    """
    bngsim_mod = _import_python_bngsim()
    if bngsim_mod is None:
        raise RuntimeError(
            "BNGsim backend unavailable: build without BUILD_BNGSIM_ADAPTER "
            "and optional Python 'bngsim' package is not installed"
        )

    cpp = _cpp_module()
    if cpp is None or not hasattr(cpp, "io") or not hasattr(cpp.io, "write_net"):
        raise RuntimeError(
            "BNGsim Python bridge unavailable: BNG3 native NET exporter is missing"
        )

    sample_times_list = _materialize_sample_times(sample_times)

    _validate_runtime_options(
        method=method,
        n_species=int(getattr(cpp_network, "num_species", 0)),
        stop_if=stop_if,
        sparse=sparse,
        check_product_scale=check_product_scale,
        steady_state=steady_state,
        steady_state_tol=steady_state_tol,
        sample_times=sample_times_list,
        max_sim_steps=max_sim_steps,
        output_step_interval=output_step_interval,
        batch_size=batch_size,
        psa_poplevel=psa_poplevel,
        max_num_steps=max_num_steps,
    )

    run_kwargs: dict[str, Any] = {}
    if sample_times_list:
        run_kwargs["sample_times"] = sample_times_list
    else:
        t_start_f = float(t_start)
        t_end_f = float(t_end)
        if not (math.isfinite(t_start_f) and math.isfinite(t_end_f)):
            raise RuntimeError(
                "BNGsim adapter rejected time span: t_start and t_end must be finite"
            )
        if t_end_f < t_start_f:
            raise RuntimeError(
                "BNGsim adapter rejected time span: t_end must be >= t_start"
            )
        n_steps_i = _parse_non_negative_int(n_steps, "n_steps")
        run_kwargs["t_span"] = (t_start_f, t_end_f)
        run_kwargs["n_points"] = n_steps_i + 1

    if method == "ode":
        rtol_f = float(rtol)
        atol_f = float(atol)
        max_step_f = float(max_step)
        if not math.isfinite(rtol_f) or rtol_f <= 0.0:
            raise RuntimeError(
                "BNGsim adapter rejected rtol: a finite positive relative tolerance is required"
            )
        if not math.isfinite(atol_f) or atol_f <= 0.0:
            raise RuntimeError(
                "BNGsim adapter rejected atol: a finite positive absolute tolerance is required"
            )
        if not math.isfinite(max_step_f) or max_step_f < 0.0:
            raise RuntimeError(
                "BNGsim adapter rejected max_step: a finite non-negative max_step is required"
            )
        run_kwargs["rtol"] = rtol_f
        run_kwargs["atol"] = atol_f
        if max_step_f > 0.0:
            run_kwargs["max_step_size"] = max_step_f
        max_num_steps_i = _parse_non_negative_int(max_num_steps, "max_num_steps")
        if max_num_steps_i > 0:
            run_kwargs["max_steps"] = max_num_steps_i
        if sparse:
            run_kwargs["force_sparse_linear_solver"] = True
        else:
            run_kwargs["force_dense_linear_solver"] = True
        if steady_state:
            run_kwargs["steady_state"] = True
            run_kwargs["steady_state_tol"] = float(steady_state_tol)
    elif method in ("ssa", "psa"):
        if seed is not None:
            seed_i = _parse_non_negative_int(seed, "seed")
            if seed_i > 0:
                run_kwargs["seed"] = seed_i

    model_options = getattr(cpp_model, "options", {}) or {}
    if model_options.get("BNG3AbsoluteFluxRules"):
        raise RuntimeError(
            "BNGsim Python bridge rejected absolute-flux reactions: "
            "BNG3AbsoluteFluxRules require the compiled C++ BNGsim adapter"
        )

    with TemporaryDirectory(prefix="bng3-bngsim-py-") as tmpdir:
        net_path = str(Path(tmpdir) / "network.net")
        cpp.io.write_net(cpp_model, cpp_network, net_path)
        bngsim_model = bngsim_mod.Model.from_net(net_path)

    if method == "psa":
        sim = bngsim_mod.Simulator(
            bngsim_model, method="psa", poplevel=float(psa_poplevel)
        )
    else:
        sim = bngsim_mod.Simulator(bngsim_model, method=method)

    try:
        raw_result = sim.run(**run_kwargs)
    except Exception as exc:
        raise RuntimeError(f"BNGsim numerical failure ({method}): {exc}") from exc

    expected_obs = [obs.name for obs in getattr(cpp_model, "observables", [])]
    converted = _convert_python_bngsim_result(
        raw_result,
        expected_observable_names=expected_obs,
        expected_sample_times=sample_times_list,
    )
    if method == "ode" and stop_if:
        times_arr = np.asarray(converted["time"], dtype=float)
        obs_dict = converted.get("observables", {})
        param_env = {
            p.name: float(p.value) for p in getattr(cpp_model, "parameters", [])
        }
        expr_py = (
            str(stop_if).replace("^", "**").replace("&&", " and ").replace("||", " or ")
        )
        stop_row = len(times_arr)
        for row_idx in range(len(times_arr)):
            env: dict[str, Any] = dict(param_env)
            env["time"] = float(times_arr[row_idx])
            env["t"] = float(times_arr[row_idx])
            for obs_name, obs_vals in obs_dict.items():
                env[obs_name] = float(obs_vals[row_idx])
            try:
                val = eval(expr_py, {"__builtins__": {}}, env)  # noqa: S307
            except Exception as exc:
                raise RuntimeError(
                    f"BNGsim adapter rejected stop_if: could not evaluate '{stop_if}': {exc}"
                ) from exc
            if bool(val):
                stop_row = row_idx + 1
                break
        if stop_row < len(times_arr):
            converted["time"] = np.asarray(converted["time"])[:stop_row]
            if (
                "concentrations" in converted
                and converted["concentrations"] is not None
            ):
                converted["concentrations"] = np.asarray(converted["concentrations"])[
                    :stop_row
                ]
            for obs_name in list(obs_dict.keys()):
                obs_dict[obs_name] = np.asarray(obs_dict[obs_name])[:stop_row]
    if method == "ode" and float(check_product_scale) > 0.0:
        check_scale_f = float(check_product_scale)
        conc = (
            converted.get("concentrations")
            if isinstance(converted, dict)
            else getattr(converted, "concentrations", None)
        )
        if conc is not None and np.any(np.asarray(conc) > check_scale_f):
            warnings.warn(
                f"BNGsim ODE concentration exceeded check_product_scale ({check_scale_f})",
                RuntimeWarning,
                stacklevel=2,
            )
    return converted


def simulate_nf_via_python_bngsim(
    cpp_model: Any,
    *,
    method: str,
    t_start: float,
    t_end: float,
    n_steps: int,
    sample_times: Optional[Iterable[float]] = None,
    seed: Optional[int] = None,
) -> dict[str, Any]:
    """Run NFsim or RuleMonkey through BNGsim's bundled NfsimSession / RuleMonkeySession."""
    bngsim_mod = _import_python_bngsim()
    if bngsim_mod is None:
        try:
            bngsim_mod = importlib.import_module("bngsim")
        except ImportError:
            bngsim_mod = None
    if bngsim_mod is None:
        raise RuntimeError(
            "backend='bngsim' requested, but the optional 'bngsim' package is not available"
        )
    is_rm = method in ("rm", "rulemonkey")
    cls_name = "RuleMonkeySession" if is_rm else "NfsimSession"
    session_cls = getattr(bngsim_mod, cls_name, None)
    if session_cls is None:
        raise RuntimeError(
            f"BNGsim backend does not expose {cls_name} for method={method!r}"
        )

    sample_times_list = [float(t) for t in sample_times] if sample_times else None
    cpp = _cpp_module()
    with TemporaryDirectory(prefix="bng3-bngsim-nf-") as tmpdir:
        xml_path = str(Path(tmpdir) / "model.xml")
        cpp.io.write_xml(cpp_model, xml_path)
        with session_cls(xml_path) as sess:
            init_kwargs: dict[str, Any] = {}
            if seed is not None:
                seed_i = _parse_non_negative_int(seed, "seed")
                if seed_i > 0:
                    init_kwargs["seed"] = seed_i
            sess.initialize(**init_kwargs)
            sim_kwargs: dict[str, Any] = {
                "t_start": float(t_start),
                "t_end": float(t_end),
                "n_points": int(n_steps) + 1,
            }
            if sample_times_list is not None:
                sim_kwargs["sample_times"] = sample_times_list
            try:
                raw_result = sess.simulate(**sim_kwargs)
            except Exception as exc:
                raise RuntimeError(
                    f"BNGsim numerical failure ({method}): {exc}"
                ) from exc

    expected_obs = [obs.name for obs in getattr(cpp_model, "observables", [])]
    return _convert_python_bngsim_result(
        raw_result,
        expected_observable_names=expected_obs,
        expected_sample_times=sample_times_list,
    )


__all__ = [
    "bngsim_available",
    "bngsim_capabilities",
    "bngsim_version",
    "normalize_finite_backend",
    "simulate_nf_via_python_bngsim",
    "simulate_via_python_bngsim",
    "validate_nf_backend",
]

"""Parameter scan helpers for BioNetGen models."""

from __future__ import annotations

from concurrent.futures import ProcessPoolExecutor
from dataclasses import dataclass
import importlib
import math
import operator
from pathlib import Path
import sys
from typing import Any, Mapping, Optional

import numpy as np

from bionetgen.model import BioNetGenModel, load
from bionetgen.result import SimResult


def _coerce_model(model_or_path) -> BioNetGenModel:
    if isinstance(model_or_path, BioNetGenModel):
        return model_or_path
    if isinstance(model_or_path, (str, Path)):
        return load(model_or_path)
    raise TypeError("Expected a BioNetGenModel or a BNGL file path")


def _validate_parameter(model: BioNetGenModel, name: str) -> None:
    if not isinstance(name, str) or not name:
        raise ValueError("Parameter name must be a non-empty string")
    try:
        parameter = model.get_parameter(name)
    except (KeyError, RuntimeError) as exc:
        raise ValueError(f"Unknown parameter {name!r}") from exc
    if parameter.value is None:
        raise ValueError(f"Parameter {name!r} does not have a numeric value")


def _scan_values(*, values=None, min=None, max=None, n_points=None, log_scale=False):
    if values is not None:
        resolved = np.asarray(values, dtype=float)
        if resolved.ndim != 1:
            raise ValueError("Scan values must be one-dimensional")
        if resolved.size == 0:
            raise ValueError("Scan values must not be empty")
        if not np.all(np.isfinite(resolved)):
            raise ValueError("Scan values must be finite")
        return resolved

    if min is None or max is None or n_points is None:
        raise ValueError("Provide either values or min/max/n_points")

    try:
        count = operator.index(n_points)
    except TypeError as exc:
        raise TypeError("n_points must be a positive integer") from exc
    if isinstance(n_points, bool) or count <= 0:
        raise ValueError("n_points must be a positive integer")

    lower = float(min)
    upper = float(max)
    if not np.isfinite(lower) or not np.isfinite(upper):
        raise ValueError("Scan bounds must be finite")
    if log_scale and (lower <= 0.0 or upper <= 0.0):
        raise ValueError("Log-scale scan bounds must be positive")
    if log_scale:
        if count == 1:
            return np.asarray([lower], dtype=float)
        log_lo = math.log(lower)
        log_hi = math.log(upper)
        values_out = np.empty(count, dtype=float)
        values_out[0] = lower
        values_out[-1] = upper
        denom = float(count - 1)
        for i in range(1, count - 1):
            alpha = i / denom
            values_out[i] = math.exp((1.0 - alpha) * log_lo + alpha * log_hi)
        return values_out
    if count == 1:
        return np.asarray([lower], dtype=float)
    values_out = np.empty(count, dtype=float)
    values_out[0] = lower
    values_out[-1] = upper
    denom = float(count - 1)
    for i in range(1, count - 1):
        alpha = i / denom
        values_out[i] = (1.0 - alpha) * lower + alpha * upper
    return values_out


def _simulation_kwargs(
    *,
    method: str,
    t_end: float,
    n_steps: int,
    t_start: float,
    rtol: float,
    atol: float,
    seed: int,
    pla_config: str,
    psa_poplevel: float,
    verbose: bool,
    max_step: float,
    steady_state: bool,
    steady_state_tol: Optional[float],
    stop_if: str,
    sample_times,
    max_sim_steps: int,
    output_step_interval: int,
    sparse: bool,
    check_product_scale: float,
    backend: Optional[str] = None,
) -> dict[str, Any]:
    kwargs: dict[str, Any] = {
        "method": method,
        "t_end": t_end,
        "n_steps": n_steps,
        "t_start": t_start,
        "rtol": rtol,
        "atol": atol,
        "seed": seed,
        "pla_config": pla_config,
        "psa_poplevel": psa_poplevel,
        "verbose": verbose,
        "max_step": max_step,
        "steady_state": steady_state,
        "steady_state_tol": steady_state_tol,
        "stop_if": stop_if,
        "sample_times": sample_times,
        "max_sim_steps": max_sim_steps,
        "output_step_interval": output_step_interval,
        "sparse": sparse,
        "check_product_scale": check_product_scale,
    }
    if backend is not None:
        kwargs["backend"] = backend
    return kwargs


def _serialize_model_for_worker(model: BioNetGenModel) -> dict[str, Any]:
    """Serialize the live in-memory model state for parallel worker processes."""
    if getattr(model, "_native_bngir_v02_only", False):
        return {
            "kind": "bngir_v02",
            "document": model.to_bngir(version="0.2"),
            "source_path": model.source_path,
            "source_metadata": getattr(model, "_source_metadata", ""),
            "algebraic_rules": list(getattr(model, "_algebraic_rules", [])),
        }
    return {
        "kind": "bngl",
        "bngl": model._serialize_bngl_for_worker(),
        "source_path": model.source_path,
        "source_metadata": getattr(model, "_source_metadata", ""),
        "algebraic_rules": list(getattr(model, "_algebraic_rules", [])),
    }


def _load_model_in_worker(model_spec) -> BioNetGenModel:
    if isinstance(model_spec, Mapping):
        kind = model_spec.get("kind")
        if kind == "bngir_v02":
            from bionetgen.bngir import from_bngir

            return from_bngir(model_spec["document"], native=True)
        if kind == "bngl":
            from bionetgen.model import _cpp

            source_path = model_spec.get("source_path") or ""
            try:
                cpp_model = _cpp.parse_string(
                    model_spec["bngl"], source_path=source_path
                )
            except TypeError:
                cpp_model = _cpp.parse_string(model_spec["bngl"])
            return BioNetGenModel(
                cpp_model,
                source_path=model_spec.get("source_path"),
                source_metadata=model_spec.get("source_metadata") or "",
                algebraic_rules=model_spec.get("algebraic_rules") or [],
            )
    return load(model_spec)


def _worker_scan_single(payload):
    model_spec, updates, sim_kwargs = payload
    model = _load_model_in_worker(model_spec)
    for name, value in updates.items():
        model.set_parameter(name, float(value))
    model._network = None
    return model.simulate(**sim_kwargs)


def _scan_runtime_identity() -> dict[str, Optional[str]]:
    """Return the files backing the package and native engine in this process."""
    package = importlib.import_module("bionetgen")
    model_module = importlib.import_module("bionetgen.model")
    scan_module = importlib.import_module("bionetgen.scan")
    native_module = getattr(model_module, "_cpp", None)
    return {
        "package": str(Path(package.__file__).resolve()),
        "model": str(Path(model_module.__file__).resolve()),
        "scan": str(Path(scan_module.__file__).resolve()),
        "native": (
            str(Path(native_module.__file__).resolve())
            if native_module is not None and getattr(native_module, "__file__", None)
            else None
        ),
    }


def _initialize_scan_worker(expected_identity: dict[str, Optional[str]]) -> None:
    """Bind spawned workers to the exact Python and native files used by parent.

    Spawned interpreters rebuild ``sys.path`` from their parent. When a second
    checkout appears earlier on that path, they can import its Python package
    while the caller used an installed wheel. Put the caller's package and
    extension locations first, then reload only BNG3 modules before accepting
    the worker.
    """
    current_identity = _scan_runtime_identity()
    if current_identity == expected_identity:
        return

    package_file = Path(expected_identity["package"])
    native_file = expected_identity.get("native")
    if native_file is None:
        raise RuntimeError("parallel scan requires a loaded BNG3 native extension")
    expected_native = str(Path(native_file).resolve())
    loaded_native = sys.modules.get("bionetgen._bionetgen_cpp")
    if loaded_native is None:
        loaded_native = sys.modules.get("_bionetgen_cpp")
    loaded_native_file = getattr(loaded_native, "__file__", None)
    if loaded_native_file is not None:
        loaded_native_file = str(Path(loaded_native_file).resolve())
    current_native = current_identity.get("native")
    if current_native is not None and current_native != expected_native:
        loaded_native_file = current_native
    if loaded_native_file is not None and loaded_native_file != expected_native:
        raise RuntimeError(
            "parallel scan worker already loaded a different BNG3 native "
            f"extension: {loaded_native_file} (expected {expected_native}); "
            "refusing to reload pybind11 modules in this process"
        )

    package_root = str(package_file.parent.parent)
    native_dir = str(Path(native_file).parent)
    preferred_paths = [package_root]
    if native_dir != package_root:
        preferred_paths.append(native_dir)
    normalized_preferred = {str(Path(path).resolve()) for path in preferred_paths}
    sys.path[:] = preferred_paths + [
        path
        for path in sys.path
        if str(Path(path or ".").resolve()) not in normalized_preferred
    ]

    keep_native = loaded_native is not None and loaded_native_file == expected_native
    for module_name in tuple(sys.modules):
        if (
            module_name == "bionetgen"
            or module_name.startswith("bionetgen.")
            or module_name == "_bionetgen_cpp"
        ):
            if keep_native and module_name == "bionetgen._bionetgen_cpp":
                continue
            if keep_native and module_name == "_bionetgen_cpp":
                continue
            del sys.modules[module_name]

    package = importlib.import_module("bionetgen")
    package_native_dir = str(Path(native_dir).resolve())
    if package_native_dir not in package.__path__:
        package.__path__.insert(0, package_native_dir)
    if keep_native:
        package._bionetgen_cpp = loaded_native
        sys.modules.setdefault("bionetgen._bionetgen_cpp", loaded_native)

    actual_identity = _scan_runtime_identity()
    if actual_identity != expected_identity:
        raise RuntimeError(
            "parallel scan worker loaded a different BNG3 runtime: "
            f"expected {expected_identity!r}, got {actual_identity!r}"
        )


def _simulate_serial(
    model: BioNetGenModel, updates: Mapping[str, float], sim_kwargs: dict[str, Any]
) -> SimResult:
    original_network = getattr(model, "_network", None)
    original_continuation_network = getattr(model, "_continuation_network", None)
    original_network_from_continuation = getattr(
        model, "_network_from_continuation", False
    )
    original_simulation_has_run = getattr(model, "_simulation_has_run", False)
    original_nf_continuation = getattr(model, "_nf_continuation", None)
    original_overrides = dict(getattr(model, "_parameter_overrides", {}))
    cpp_model = getattr(model, "_model", None)
    snapshot = (
        cpp_model.snapshot_parameters()
        if cpp_model is not None and hasattr(cpp_model, "snapshot_parameters")
        else None
    )
    original_values = {}
    if snapshot is None:
        for name in updates:
            original_values[name] = model.get_parameter(name).value
    try:
        # Detach any active/pending continuation session so the isolated scan
        # point cannot mutate or clear the caller's trajectory state.
        model._network = None
        model._continuation_network = None
        model._network_from_continuation = False
        model._simulation_has_run = False
        model._nf_continuation = None
        for name, value in updates.items():
            model.set_parameter(name, float(value))
        model._network = None
        return model.simulate(**sim_kwargs)
    finally:
        if snapshot is not None:
            cpp_model.restore_parameters(snapshot)
        else:
            for name, original_value in original_values.items():
                if original_value is not None:
                    model.set_parameter(name, float(original_value))
        model._parameter_overrides = original_overrides
        model._network = original_network
        model._continuation_network = original_continuation_network
        model._network_from_continuation = original_network_from_continuation
        model._simulation_has_run = original_simulation_has_run
        model._nf_continuation = original_nf_continuation


def _interp_within_support(result: SimResult, t: float, observable: str) -> float:
    """Interpolate observable at time ``t`` within ``result.time`` support.

    Returns ``np.nan`` when ``t`` lies outside ``[result.time[0], result.time[-1]]``
    (or when ``result.time`` is empty) rather than silently extending endpoint values.
    """
    obs_values = np.asarray(result.observables[observable], dtype=float)
    times = np.asarray(result.time, dtype=float)
    query = float(t)
    if times.size == 0 or not np.isfinite(query):
        return float("nan")
    if query < times[0] or query > times[-1]:
        return float("nan")
    return float(np.interp(query, times, obs_values, left=np.nan, right=np.nan))


def _validate_dataframe_column_names(
    axis_names: list[str], observable_names: list[str]
) -> None:
    """Reject column name collisions between scan axes, ``time``, and observables."""
    seen: dict[str, str] = {}
    for axis in axis_names:
        if axis in seen:
            raise ValueError(
                f"Column name collision in to_dataframe(): scan axis {axis!r} "
                f"duplicates {seen[axis]}"
            )
        if axis == "time":
            raise ValueError(
                "Column name collision in to_dataframe(): scan axis 'time' "
                "conflicts with the 'time' column"
            )
        seen[axis] = "scan axis"
    seen["time"] = "time column"
    for observable in observable_names:
        if observable in seen:
            raise ValueError(
                f"Column name collision in to_dataframe(): observable {observable!r} "
                f"conflicts with {seen[observable]} {observable!r}"
            )
        seen[observable] = "observable"


@dataclass
class ScanResult:
    parameter_name: str
    parameter_values: np.ndarray
    results: list[SimResult]
    simulation_kwargs: dict[str, Any]
    source_path: Optional[str] = None

    @property
    def time(self) -> np.ndarray:
        return self.results[0].time if self.results else np.array([])

    @property
    def observable_names(self) -> list[str]:
        return self.results[0].observable_names if self.results else []

    def final(self, observable: str) -> np.ndarray:
        return np.asarray(
            [result.observables[observable][-1] for result in self.results], dtype=float
        )

    def at_time(self, t: float, observable: str) -> np.ndarray:
        """Interpolate ``observable`` at time ``t`` for each scan trajectory.

        Uses each trajectory's recorded time support ``[time[0], time[-1]]``;
        returns ``np.nan`` for trajectories whose recorded grid does not cover ``t``.
        """
        return np.asarray(
            [_interp_within_support(result, t, observable) for result in self.results],
            dtype=float,
        )

    def to_dataframe(self):
        import pandas as pd

        if not self.results:
            return pd.DataFrame()

        _validate_dataframe_column_names([self.parameter_name], self.observable_names)

        # ⚡ Bolt: Vectorize dataframe creation to avoid O(N^2) overhead
        # Pre-compute column arrays using np.concatenate instead of building frames in loops
        lengths = [len(result.time) for result in self.results]
        data = {
            self.parameter_name: np.repeat(self.parameter_values, lengths),
            "time": np.concatenate(
                [np.asarray(result.time, dtype=float) for result in self.results]
            ),
        }
        for observable in self.observable_names:
            data[observable] = np.concatenate(
                [
                    np.asarray(result.observables[observable], dtype=float)
                    for result in self.results
                ]
            )
        return pd.DataFrame(data)

    def plot(self, observable: str, show: bool = True, **kwargs):
        import matplotlib.pyplot as plt

        fig, ax = plt.subplots()
        ax.plot(self.parameter_values, self.final(observable), marker="o", **kwargs)
        ax.set_xlabel(self.parameter_name)
        ax.set_ylabel(observable)
        ax.set_title(f"Parameter scan: {observable}")
        if show:
            plt.show()
        return fig, ax

    def _repr_html_(self) -> str:
        from bionetgen.display import render_scan_result_html

        return render_scan_result_html(self)


@dataclass
class ScanResult2D:
    parameter1_name: str
    values1: np.ndarray
    parameter2_name: str
    values2: np.ndarray
    results: list[list[SimResult]]
    simulation_kwargs: dict[str, Any]
    source_path: Optional[str] = None

    @property
    def observable_names(self) -> list[str]:
        return (
            self.results[0][0].observable_names
            if self.results and self.results[0]
            else []
        )

    @property
    def time(self) -> np.ndarray:
        return (
            self.results[0][0].time
            if self.results and self.results[0]
            else np.array([])
        )

    def final(self, observable: str) -> np.ndarray:
        return np.asarray(
            [
                [result.observables[observable][-1] for result in row]
                for row in self.results
            ],
            dtype=float,
        )

    def at_time(self, t: float, observable: str) -> np.ndarray:
        """Interpolate ``observable`` at time ``t`` across the 2D scan grid.

        Uses each trajectory's recorded time support ``[time[0], time[-1]]``;
        returns ``np.nan`` for trajectories whose recorded grid does not cover ``t``.
        """
        return np.asarray(
            [
                [_interp_within_support(result, t, observable) for result in row]
                for row in self.results
            ],
            dtype=float,
        )

    def to_dataframe(self):
        import pandas as pd

        if not self.results or not self.results[0]:
            return pd.DataFrame()

        _validate_dataframe_column_names(
            [self.parameter1_name, self.parameter2_name], self.observable_names
        )

        # ⚡ Bolt: Vectorize dataframe creation to avoid O(N^2) overhead
        # Pre-compute column arrays using np.concatenate instead of building frames in loops
        num_results1 = len(self.values1)
        num_results2 = len(self.values2)

        flat_results = [res for row in self.results for res in row]
        lengths = [len(res.time) for res in flat_results]
        time_concat = np.concatenate(
            [np.asarray(res.time, dtype=float) for res in flat_results]
        )

        data = {
            self.parameter1_name: np.repeat(
                np.repeat(self.values1, num_results2), lengths
            ),
            self.parameter2_name: np.repeat(
                np.tile(self.values2, num_results1), lengths
            ),
            "time": time_concat,
        }
        for observable in self.observable_names:
            data[observable] = np.concatenate(
                [
                    np.asarray(res.observables[observable], dtype=float)
                    for res in flat_results
                ]
            )
        return pd.DataFrame(data)

    def plot_heatmap(self, observable: str, show: bool = True, **kwargs):
        import matplotlib.pyplot as plt

        fig, ax = plt.subplots()
        heatmap = self.final(observable)
        image = ax.imshow(
            heatmap,
            origin="lower",
            aspect="auto",
            **kwargs,
        )
        ax.set_xlabel(self.parameter2_name)
        ax.set_ylabel(self.parameter1_name)
        ax.set_title(f"Parameter scan: {observable}")
        fig.colorbar(image, ax=ax)
        ax.set_xticks(range(len(self.values2)))
        ax.set_xticklabels(
            [f"{value:.3g}" for value in self.values2], rotation=45, ha="right"
        )
        ax.set_yticks(range(len(self.values1)))
        ax.set_yticklabels([f"{value:.3g}" for value in self.values1])
        fig.tight_layout()
        if show:
            plt.show()
        return fig, ax

    def _repr_html_(self) -> str:
        from bionetgen.display import render_scan_grid_html

        return render_scan_grid_html(self)


def parameter_scan(
    model_or_path,
    parameter: str,
    *,
    values=None,
    min=None,
    max=None,
    n_points: Optional[int] = None,
    log_scale: bool = False,
    method: str = "ode",
    t_end: float = 100.0,
    n_steps: int = 100,
    t_start: float = 0.0,
    rtol: float = 1e-8,
    atol: float = 1e-12,
    seed: int = 0,
    pla_config: str = "",
    psa_poplevel: float = 100.0,
    verbose: bool = False,
    max_step: float = 0.0,
    steady_state: bool = False,
    steady_state_tol: Optional[float] = None,
    stop_if: str = "",
    sample_times=None,
    max_sim_steps: int = 0,
    output_step_interval: int = 0,
    sparse: bool = False,
    check_product_scale: float = 0.0,
    backend: Optional[str] = None,
    parallel: int = 0,
) -> ScanResult:
    model = _coerce_model(model_or_path)
    _validate_parameter(model, parameter)
    scan_values = _scan_values(
        values=values, min=min, max=max, n_points=n_points, log_scale=log_scale
    )
    sim_kwargs = _simulation_kwargs(
        method=method,
        t_end=t_end,
        n_steps=n_steps,
        t_start=t_start,
        rtol=rtol,
        atol=atol,
        seed=seed,
        pla_config=pla_config,
        psa_poplevel=psa_poplevel,
        verbose=verbose,
        max_step=max_step,
        steady_state=steady_state,
        steady_state_tol=steady_state_tol,
        stop_if=stop_if,
        sample_times=sample_times,
        max_sim_steps=max_sim_steps,
        output_step_interval=output_step_interval,
        sparse=sparse,
        check_product_scale=check_product_scale,
        backend=backend,
    )

    if parallel and parallel > 1:
        model_spec = _serialize_model_for_worker(model)
        payloads = [
            (model_spec, {parameter: float(value)}, sim_kwargs) for value in scan_values
        ]
        with ProcessPoolExecutor(
            max_workers=parallel,
            initializer=_initialize_scan_worker,
            initargs=(_scan_runtime_identity(),),
        ) as executor:
            results = list(executor.map(_worker_scan_single, payloads))
    else:
        results = [
            _simulate_serial(model, {parameter: float(value)}, sim_kwargs)
            for value in scan_values
        ]

    return ScanResult(
        parameter_name=parameter,
        parameter_values=np.asarray(scan_values, dtype=float),
        results=results,
        simulation_kwargs=sim_kwargs,
        source_path=model.source_path,
    )


def parameter_scan_2d(
    model_or_path,
    parameter1: str,
    values1,
    parameter2: str,
    values2,
    *,
    method: str = "ode",
    t_end: float = 100.0,
    n_steps: int = 100,
    t_start: float = 0.0,
    rtol: float = 1e-8,
    atol: float = 1e-12,
    seed: int = 0,
    pla_config: str = "",
    psa_poplevel: float = 100.0,
    verbose: bool = False,
    max_step: float = 0.0,
    steady_state: bool = False,
    steady_state_tol: Optional[float] = None,
    stop_if: str = "",
    sample_times=None,
    max_sim_steps: int = 0,
    output_step_interval: int = 0,
    sparse: bool = False,
    check_product_scale: float = 0.0,
    backend: Optional[str] = None,
    parallel: int = 0,
) -> ScanResult2D:
    model = _coerce_model(model_or_path)
    _validate_parameter(model, parameter1)
    _validate_parameter(model, parameter2)
    if parameter1 == parameter2:
        raise ValueError("Two-dimensional scans require two distinct parameters")
    values1 = np.asarray(values1, dtype=float)
    values2 = np.asarray(values2, dtype=float)
    if values1.ndim != 1 or values2.ndim != 1:
        raise ValueError("Scan grids must be one-dimensional")
    if values1.size == 0 or values2.size == 0:
        raise ValueError("Scan grids must not be empty")
    if not np.all(np.isfinite(values1)) or not np.all(np.isfinite(values2)):
        raise ValueError("Scan grids must be finite")

    sim_kwargs = _simulation_kwargs(
        method=method,
        t_end=t_end,
        n_steps=n_steps,
        t_start=t_start,
        rtol=rtol,
        atol=atol,
        seed=seed,
        pla_config=pla_config,
        psa_poplevel=psa_poplevel,
        verbose=verbose,
        max_step=max_step,
        steady_state=steady_state,
        steady_state_tol=steady_state_tol,
        stop_if=stop_if,
        sample_times=sample_times,
        max_sim_steps=max_sim_steps,
        output_step_interval=output_step_interval,
        sparse=sparse,
        check_product_scale=check_product_scale,
        backend=backend,
    )

    if parallel and parallel > 1:
        model_spec = _serialize_model_for_worker(model)
        payloads = [
            (
                model_spec,
                {parameter1: float(value1), parameter2: float(value2)},
                sim_kwargs,
            )
            for value1 in values1
            for value2 in values2
        ]
        with ProcessPoolExecutor(
            max_workers=parallel,
            initializer=_initialize_scan_worker,
            initargs=(_scan_runtime_identity(),),
        ) as executor:
            flat_results = list(executor.map(_worker_scan_single, payloads))
    else:
        flat_results = []
        for value1 in values1:
            row = []
            for value2 in values2:
                row.append(
                    _simulate_serial(
                        model,
                        {parameter1: float(value1), parameter2: float(value2)},
                        sim_kwargs,
                    )
                )
            flat_results.append(row)

    if parallel and parallel > 1:
        rows = []
        index = 0
        for _ in values1:
            row = []
            for _ in values2:
                row.append(flat_results[index])
                index += 1
            rows.append(row)
    else:
        rows = flat_results

    return ScanResult2D(
        parameter1_name=parameter1,
        values1=np.asarray(values1, dtype=float),
        parameter2_name=parameter2,
        values2=np.asarray(values2, dtype=float),
        results=rows,
        simulation_kwargs=sim_kwargs,
        source_path=model.source_path,
    )


__all__ = [
    "ScanResult",
    "ScanResult2D",
    "parameter_scan",
    "parameter_scan_2d",
]

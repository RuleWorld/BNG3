"""Local sensitivity analysis for BioNetGen models."""

from __future__ import annotations

from concurrent.futures import ProcessPoolExecutor
from dataclasses import dataclass
import math
from typing import Optional, Sequence

import numpy as np

from bionetgen.model import BioNetGenModel
from bionetgen.result import SimResult
from bionetgen.scan import (
    _coerce_model,
    _initialize_scan_worker,
    _scan_runtime_identity,
    _serialize_model_for_worker,
    _simulation_kwargs,
    _simulate_serial,
    _validate_parameter,
    _worker_scan_single,
)


def _default_parameter_names(model: BioNetGenModel) -> list[str]:
    return [parameter.name for parameter in model.parameters]


def _default_observable_names(model: BioNetGenModel) -> list[str]:
    return [observable.name for observable in model.observables]


def _final_values(result: SimResult, observable_names: Sequence[str]) -> np.ndarray:
    return np.asarray(
        [result.observables[name][-1] for name in observable_names], dtype=float
    )


def _values_at_time(
    result: SimResult, observable_names: Sequence[str], target_time: float
) -> np.ndarray:
    times = np.asarray(result.time, dtype=float)
    if times.size == 0:
        return np.full(len(observable_names), np.nan, dtype=float)
    if math.isclose(float(times[-1]), target_time, rel_tol=1e-12, abs_tol=1e-12):
        return _final_values(result, observable_names)
    return np.asarray(
        [
            float(
                np.interp(
                    target_time,
                    times,
                    np.asarray(result.observables[name], dtype=float),
                )
            )
            for name in observable_names
        ],
        dtype=float,
    )


def _aligned_triplet_values(
    model: BioNetGenModel,
    parameter_name: str,
    plus_value: float,
    minus_value: float,
    baseline: SimResult,
    plus_result: SimResult,
    minus_result: SimResult,
    observable_names: Sequence[str],
    sim_kwargs: dict,
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Ensure baseline, +delta, and -delta are compared at a common time."""
    t_base = float(baseline.time[-1])
    t_plus = float(plus_result.time[-1])
    t_minus = float(minus_result.time[-1])
    if math.isclose(t_plus, t_base, rel_tol=1e-12, abs_tol=1e-12) and math.isclose(
        t_minus, t_base, rel_tol=1e-12, abs_tol=1e-12
    ):
        return (
            _final_values(baseline, observable_names),
            _final_values(plus_result, observable_names),
            _final_values(minus_result, observable_names),
        )

    if sim_kwargs.get("steady_state") and not sim_kwargs.get("stop_if"):
        t_common = max(t_base, t_plus, t_minus)
        t_start = float(sim_kwargs.get("t_start", 0.0))
        if t_common > t_start:
            eval_kwargs = {
                **sim_kwargs,
                "steady_state": False,
                "t_end": t_common,
                "n_steps": 1,
                "sample_times": None,
            }
            base_eval = (
                baseline
                if math.isclose(t_base, t_common, rel_tol=1e-12, abs_tol=1e-12)
                else _simulate_serial(model, {}, eval_kwargs)
            )
            plus_eval = (
                plus_result
                if math.isclose(t_plus, t_common, rel_tol=1e-12, abs_tol=1e-12)
                else _simulate_serial(model, {parameter_name: plus_value}, eval_kwargs)
            )
            minus_eval = (
                minus_result
                if math.isclose(t_minus, t_common, rel_tol=1e-12, abs_tol=1e-12)
                else _simulate_serial(model, {parameter_name: minus_value}, eval_kwargs)
            )
            return (
                _final_values(base_eval, observable_names),
                _final_values(plus_eval, observable_names),
                _final_values(minus_eval, observable_names),
            )

    t_common = min(t_base, t_plus, t_minus)
    return (
        _values_at_time(baseline, observable_names, t_common),
        _values_at_time(plus_result, observable_names, t_common),
        _values_at_time(minus_result, observable_names, t_common),
    )


@dataclass
class SensitivityResult:
    parameter_names: list[str]
    observable_names: list[str]
    matrix: np.ndarray
    baseline: SimResult

    def rank(self, observable: str) -> list[tuple[str, float]]:
        if observable not in self.observable_names:
            raise KeyError(observable)
        column = self.observable_names.index(observable)
        values = self.matrix[:, column]
        pairs = list(zip(self.parameter_names, values.tolist()))
        return sorted(
            pairs,
            key=lambda item: (
                math.isnan(item[1]),
                -abs(item[1]) if not math.isnan(item[1]) else 0.0,
            ),
        )

    def to_dataframe(self):
        import pandas as pd

        seen = {"parameter"}
        for name in self.observable_names:
            if name in seen:
                raise ValueError(
                    f"Column name collision in to_dataframe(): observable {name!r} "
                    "conflicts with existing column"
                )
            seen.add(name)
        frame = pd.DataFrame(
            self.matrix, index=self.parameter_names, columns=self.observable_names
        )
        frame.index.name = "parameter"
        return frame.reset_index()

    def plot(self, show: bool = True, **kwargs):
        import matplotlib.pyplot as plt

        fig, ax = plt.subplots()
        image = ax.imshow(self.matrix, aspect="auto", origin="lower", **kwargs)
        ax.set_xticks(range(len(self.observable_names)))
        ax.set_xticklabels(self.observable_names, rotation=45, ha="right")
        ax.set_yticks(range(len(self.parameter_names)))
        ax.set_yticklabels(self.parameter_names)
        ax.set_xlabel("Observable")
        ax.set_ylabel("Parameter")
        ax.set_title("Sensitivity matrix")
        fig.colorbar(image, ax=ax)
        fig.tight_layout()
        if show:
            plt.show()
        return fig, ax


def _relative_central_sensitivity(
    nominal_param: float,
    nominal_value: float,
    plus_value: float,
    minus_value: float,
    delta_f: float,
    *,
    plus_param: Optional[float] = None,
    minus_param: Optional[float] = None,
) -> float:
    """Compute scale-invariant log-sensitivity ((plus - minus) / y0) / rel_step."""
    y0 = float(nominal_value)
    plus_f = float(plus_value)
    minus_f = float(minus_value)
    if (
        nominal_param == 0.0
        or y0 == 0.0
        or not math.isfinite(y0)
        or not math.isfinite(plus_f)
        or not math.isfinite(minus_f)
    ):
        return np.nan
    rel_step = (
        (float(plus_param) - float(minus_param)) / float(nominal_param)
        if plus_param is not None and minus_param is not None
        else (2.0 * delta_f)
    )
    if not math.isfinite(rel_step) or rel_step == 0.0:
        return np.nan
    diff = plus_f - minus_f
    rel_diff = diff / y0 if math.isfinite(diff) else (plus_f / y0 - minus_f / y0)
    return rel_diff / rel_step


def _worker_sensitivity_single(payload):
    source_path, updates, sim_kwargs = payload
    return _worker_scan_single((source_path, updates, sim_kwargs))


def sensitivity_analysis(
    model_or_path,
    parameters: Optional[Sequence[str]] = None,
    observables: Optional[Sequence[str]] = None,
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
    delta: float = 0.01,
    parallel: int = 0,
) -> SensitivityResult:
    model = _coerce_model(model_or_path)
    if isinstance(parameters, (str, bytes)):
        raise TypeError(
            "parameters must be a sequence of parameter names, not a string"
        )
    if isinstance(observables, (str, bytes)):
        raise TypeError(
            "observables must be a sequence of observable names, not a string"
        )
    parameter_names = (
        _default_parameter_names(model) if parameters is None else list(parameters)
    )
    observable_names = (
        _default_observable_names(model) if observables is None else list(observables)
    )
    if not parameter_names:
        raise ValueError("At least one parameter is required")
    if not observable_names:
        raise ValueError("At least one observable is required")
    for parameter_name in parameter_names:
        _validate_parameter(model, parameter_name)
        nominal = model.get_parameter(parameter_name).value
        if nominal is None or not math.isfinite(float(nominal)):
            raise ValueError(
                f"Parameter {parameter_name!r} does not have a finite numeric value"
            )
    known_observables = set(_default_observable_names(model))
    for observable_name in observable_names:
        if observable_name not in known_observables:
            raise KeyError(observable_name)
    if (
        isinstance(delta, bool)
        or not np.isfinite(float(delta))
        or float(delta) <= 0.0
        or float(delta) >= 1.0
    ):
        raise ValueError("delta must be finite and strictly between 0 and 1")
    delta_f = float(delta)
    if (1.0 + delta_f) == 1.0 or (1.0 - delta_f) == 1.0:
        raise ValueError("delta is below float64 relative precision (1 + delta == 1)")
    for parameter_name in parameter_names:
        nominal_f = float(model.get_parameter(parameter_name).value)
        if nominal_f != 0.0:
            plus_v = nominal_f * (1.0 + delta_f)
            minus_v = nominal_f * (1.0 - delta_f)
            if not math.isfinite(plus_v) or not math.isfinite(minus_v):
                raise ValueError(
                    f"Perturbed value for parameter {parameter_name!r} overflows "
                    "finite float64 range"
                )
            if plus_v == minus_v:
                raise ValueError(
                    f"Perturbed values for parameter {parameter_name!r} are "
                    "indistinguishable in float64 precision"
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

    baseline = _simulate_serial(model, {}, sim_kwargs)
    matrix = np.zeros((len(parameter_names), len(observable_names)), dtype=float)

    if parallel and parallel > 1:
        model_spec = _serialize_model_for_worker(model)
        payloads = []
        for parameter_name in parameter_names:
            nominal = model.get_parameter(parameter_name).value
            if nominal is None or not math.isfinite(float(nominal)):
                raise ValueError(
                    f"Parameter {parameter_name!r} does not have a finite numeric value"
                )
            plus_value = float(nominal) * (1.0 + delta)
            minus_value = float(nominal) * (1.0 - delta)
            payloads.append((model_spec, {parameter_name: plus_value}, sim_kwargs))
            payloads.append((model_spec, {parameter_name: minus_value}, sim_kwargs))

        with ProcessPoolExecutor(
            max_workers=parallel,
            initializer=_initialize_scan_worker,
            initargs=(_scan_runtime_identity(),),
        ) as executor:
            perturbed_results = list(executor.map(_worker_sensitivity_single, payloads))

        for parameter_index, parameter_name in enumerate(parameter_names):
            nominal = model.get_parameter(parameter_name).value
            if nominal is None or not math.isfinite(float(nominal)):
                raise ValueError(
                    f"Parameter {parameter_name!r} does not have a finite numeric value"
                )
            plus_value = float(nominal) * (1.0 + delta)
            minus_value = float(nominal) * (1.0 - delta)
            plus_result = perturbed_results[2 * parameter_index]
            minus_result = perturbed_results[2 * parameter_index + 1]
            eval_base, plus_values, minus_values = _aligned_triplet_values(
                model,
                parameter_name,
                plus_value,
                minus_value,
                baseline,
                plus_result,
                minus_result,
                observable_names,
                sim_kwargs,
            )
            for observable_index, nominal_value in enumerate(eval_base):
                matrix[parameter_index, observable_index] = (
                    _relative_central_sensitivity(
                        float(nominal),
                        float(nominal_value),
                        float(plus_values[observable_index]),
                        float(minus_values[observable_index]),
                        delta_f,
                        plus_param=plus_value,
                        minus_param=minus_value,
                    )
                )
        return SensitivityResult(parameter_names, observable_names, matrix, baseline)

    for parameter_index, parameter_name in enumerate(parameter_names):
        nominal = model.get_parameter(parameter_name).value
        if nominal is None or not math.isfinite(float(nominal)):
            raise ValueError(
                f"Parameter {parameter_name!r} does not have a finite numeric value"
            )
        plus_value = float(nominal) * (1.0 + delta)
        minus_value = float(nominal) * (1.0 - delta)
        plus_result = _simulate_serial(model, {parameter_name: plus_value}, sim_kwargs)
        minus_result = _simulate_serial(
            model, {parameter_name: minus_value}, sim_kwargs
        )
        eval_base, plus_values, minus_values = _aligned_triplet_values(
            model,
            parameter_name,
            plus_value,
            minus_value,
            baseline,
            plus_result,
            minus_result,
            observable_names,
            sim_kwargs,
        )
        for observable_index, nominal_value in enumerate(eval_base):
            matrix[parameter_index, observable_index] = _relative_central_sensitivity(
                float(nominal),
                float(nominal_value),
                float(plus_values[observable_index]),
                float(minus_values[observable_index]),
                delta_f,
                plus_param=plus_value,
                minus_param=minus_value,
            )

    return SensitivityResult(parameter_names, observable_names, matrix, baseline)


__all__ = ["SensitivityResult", "sensitivity_analysis"]

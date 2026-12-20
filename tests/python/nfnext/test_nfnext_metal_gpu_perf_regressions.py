"""Focused regression tests for NFnext GPU pipeline caching, unary min-heap, and graph kernel fast paths."""

from __future__ import annotations

import math

import numpy as np
import pytest

import bionetgen
import bionetgen._bionetgen_cpp as cpp


def _usable_gpu_backend() -> str | None:
    for entry in bionetgen.gpu_backend_capabilities():
        if entry.get("available") and "nfnext_graph_corpus" in entry.get(
            "implemented_routes", []
        ):
            return str(entry["name"])
    return None


def _run_cpu_ensemble(
    source: str,
    obs_names: list[str],
    t_end: float,
    n_runs: int = 40,
    seed_base: int = 4300,
) -> dict[str, tuple[float, float]]:
    model = cpp.parse_string(source)
    samples: dict[str, list[float]] = {name: [] for name in obs_names}
    for i in range(n_runs):
        res = cpp.simulate_nfnext(model, [0.0, t_end], seed=seed_base + i)
        for name in obs_names:
            samples[name].append(float(res["observables"][name][-1]))
    out: dict[str, tuple[float, float]] = {}
    for name, vals in samples.items():
        arr = np.asarray(vals, dtype=float)
        mean = float(arr.mean())
        se = float(arr.std(ddof=1) / math.sqrt(len(arr))) if len(arr) > 1 else 0.0
        out[name] = (mean, se)
    return out


def _assert_close(
    mean: float, se: float, expected: float, z_max: float = 4.5, min_tol: float = 2.5
) -> None:
    tol = max(z_max * se, min_tol)
    assert abs(mean - expected) <= tol, (
        f"mean={mean:.3f} +/- {se:.3f} deviates from expected={expected:.3f} "
        f"(tol={tol:.3f})"
    )


def test_metal_nfnext_heap_pipeline_cache_and_direct_obs_parity() -> None:
    """Verify GPU unary min-heap, cached pipelines, and O(1) create/direct-obs parity."""
    backend = _usable_gpu_backend()
    if backend is None:
        pytest.skip("No NFnext GPU backend available")

    # 1. Unary-state min-heap deterministic replay across repeated calls (pipeline cache) + CPU parity.
    unary_src = """begin model
begin parameters
  k01 1.2
  k10 0.8
  k12 1.5
  k20 0.9
end parameters
begin molecule types
  R(s~0~1~2)
end molecule types
begin seed species
  R(s~0) 150
end seed species
begin observables
  Molecules R0 R(s~0)
  Molecules R1 R(s~1)
  Molecules R2 R(s~2)
end observables
begin reaction rules
  R(s~0) -> R(s~1) k01
  R(s~1) -> R(s~0) k10
  R(s~1) -> R(s~2) k12
  R(s~2) -> R(s~0) k20
end reaction rules
end model"""
    m_u = cpp.parse_string(unary_src)
    r1 = cpp.simulate_nfnext_gpu(
        m_u,
        sample_times=[0.0, 2.0],
        batch_size=128,
        seed=4242,
        mode="unary",
        backend=backend,
    )
    r2 = cpp.simulate_nfnext_gpu(
        m_u,
        sample_times=[0.0, 2.0],
        batch_size=128,
        seed=4242,
        mode="unary",
        backend=backend,
    )
    assert np.array_equal(r1["event_counts"], r2["event_counts"])
    for k in ("R0", "R1", "R2"):
        assert np.array_equal(r1["observables"][k], r2["observables"][k])
    cpu_u = _run_cpu_ensemble(
        unary_src, ["R0", "R1", "R2"], 2.0, n_runs=40, seed_base=4300
    )
    for k in ("R0", "R1", "R2"):
        g_vals = np.asarray(r1["observables"][k], dtype=float)[:, -1]
        g_se = float(g_vals.std(ddof=1) / math.sqrt(len(g_vals)))
        _assert_close(
            float(g_vals.mean()), max(g_se, cpu_u[k][1]), cpu_u[k][0], min_tol=2.5
        )

    # 2. Graph kernel: O(1) Create + direct match-list dynamic observable (logistic growth).
    dyn_src = """begin model
begin parameters
  K 400
  r 0.6
end parameters
begin molecule types
  E()
end molecule types
begin seed species
  E() 80
end seed species
begin observables
  Molecules Etot E()
end observables
begin reaction rules
  E() -> E() + E() r*(K-Etot())/K
end reaction rules
end model"""
    m_d = cpp.parse_string(dyn_src)
    gd1 = cpp.simulate_nfnext_gpu(
        m_d,
        sample_times=[0.0, 3.0],
        batch_size=128,
        seed=5151,
        mode="graph",
        backend=backend,
    )
    gd2 = cpp.simulate_nfnext_gpu(
        m_d,
        sample_times=[0.0, 3.0],
        batch_size=128,
        seed=5151,
        mode="graph",
        backend=backend,
    )
    assert np.array_equal(gd1["event_counts"], gd2["event_counts"])
    assert np.array_equal(gd1["observables"]["Etot"], gd2["observables"]["Etot"])
    cpu_d = _run_cpu_ensemble(dyn_src, ["Etot"], 3.0, n_runs=40, seed_base=5200)
    gd_vals = np.asarray(gd1["observables"]["Etot"], dtype=float)[:, -1]
    gd_se = float(gd_vals.std(ddof=1) / math.sqrt(len(gd_vals)))
    _assert_close(
        float(gd_vals.mean()),
        max(gd_se, cpu_d["Etot"][1]),
        cpu_d["Etot"][0],
        min_tol=4.0,
    )

"""Regression tests for Round-3 Domain-3 (ENG) audit fixes (ENG-NEW-1..4)."""

from __future__ import annotations

import math
import os
import shutil
import subprocess
from pathlib import Path

import pytest

from bionetgen import _bionetgen_cpp as cpp

REPO_ROOT = Path(__file__).resolve().parents[2]


def _find_bng_cpp() -> Path:
    env_path = os.environ.get("BNG_CPP")
    candidates = []
    if env_path:
        candidates.append(Path(env_path))
    candidates.extend(
        [
            REPO_ROOT / "build" / "cpp" / "bng_cpp.exe",
            REPO_ROOT / "build" / "cpp" / "bng_cpp",
            REPO_ROOT / "build" / "bng_cpp.exe",
            REPO_ROOT / "build" / "bng_cpp",
        ]
    )
    for candidate in candidates:
        if candidate.is_file():
            return candidate
    found = shutil.which("bng_cpp")
    assert found is not None, "bng_cpp CLI binary not found"
    return Path(found)


# ---------------------------------------------------------------------------
# ENG-NEW-1: Affine time-triggered events in pure SSA and zero-species ODE
# ---------------------------------------------------------------------------


@pytest.mark.parametrize(
    "trigger",
    [
        "3.0 * time >= 0.9",
        "time / 0.1 >= 3.0",
        "49 * time >= 1.0",
        "49 * time > 1.0",
    ],
)
def test_eng_new_1_ssa_affine_time_trigger_ulp_rounding(trigger: str) -> None:
    """Non-dyadic affine time triggers must fire exactly once in pure SSA."""
    bngl = f"""\
begin model
begin parameters
  k 0.0
  fired 0.0
end parameters
begin molecule types
  A()
  B()
end molecule types
begin seed species
  A() 100
  B() 0
end seed species
begin observables
  Molecules A A()
  Molecules B B()
end observables
begin functions
  f_fired() = fired
end functions
begin reaction rules
  A() -> B() k
end reaction rules
begin bng3_events version 1
  event "e1"
    trigger: {trigger}
    initial_value: true
    persistent: true
    use_values_from_trigger_time: true
    assignment: k = 5.0
    assignment: fired = fired + 1.0
  end event
end bng3_events
end model
"""
    model = cpp.parse_string(bngl)
    net = cpp.generate_network(model)
    ode_res = cpp.simulate_ode(model, net, t_end=2.0, n_steps=20)
    ssa_res = cpp.simulate_ssa(model, net, t_end=2.0, n_steps=20, seed=42)

    assert ode_res["functions"]["f_fired"][-1] == pytest.approx(1.0)
    assert ssa_res["functions"]["f_fired"][-1] == pytest.approx(1.0)
    assert ssa_res["observables"]["A"][-1] < 20.0


@pytest.mark.parametrize("trigger", ["49 * time >= 1.0", "3.0 * time >= 0.9"])
def test_eng_new_1_zero_species_ode_affine_time_trigger_ulp_rounding(
    trigger: str,
) -> None:
    """Zero-species ODE must not drop affine triggers on 1-ULP under-rounding,
    including when an output grid point coincides with the rounded root (0.3)."""
    bngl = f"""\
begin model
begin parameters
  p 0.0
end parameters
begin functions
  fp() = p
end functions
begin bng3_events version 1
  event "e1"
    trigger: {trigger}
    initial_value: true
    persistent: true
    use_values_from_trigger_time: true
    assignment: p = p + 1.0
  end event
end bng3_events
end model
"""
    model = cpp.parse_string(bngl)
    net = cpp.generate_network(model)
    res = cpp.simulate_ode(model, net, t_end=2.0, n_steps=20)
    assert res["functions"]["fp"][0] == pytest.approx(0.0)
    assert res["functions"]["fp"][-1] == pytest.approx(1.0)


# ---------------------------------------------------------------------------
# ENG-NEW-2: PLA and PSA fail closed on dynamic compartment volumes
# ---------------------------------------------------------------------------


def test_eng_new_2_pla_and_psa_fail_closed_on_dynamic_compartment_volume() -> None:
    """PLA and PSA must reject time-dependent compartment volumes instead of
    silently freezing the initial volume V(0)."""
    bngl = """\
begin model
begin parameters
  V0 1.0
end parameters
begin compartments
  c 3 V0+100*time
end compartments
begin molecule types
  A()
  B()
end molecule types
begin seed species
  @c:A() 100
  @c:B() 0
end seed species
begin observables
  Molecules A A()
  Molecules B B()
end observables
begin reaction rules
  @c:A() + @c:A() -> @c:B() 1.0
end reaction rules
end model
"""
    model = cpp.parse_string(bngl)
    net = cpp.generate_network(model)

    ode_res = cpp.simulate_ode(model, net, t_end=1.0, n_steps=10)
    assert ode_res["observables"]["A"][-1] > 15.0

    with pytest.raises(RuntimeError, match="dynamic.*compartment"):
        cpp.simulate_pla(model, net, t_end=1.0, n_steps=10, seed=42)

    with pytest.raises(RuntimeError, match="dynamic.*compartment"):
        cpp.simulate_psa(model, net, t_end=1.0, n_steps=10, seed=42)


def test_eng_new_2_pla_and_psa_accept_static_compartment_volume() -> None:
    """Static parameter-expression compartment volumes remain supported in PLA and PSA."""
    bngl = """\
begin model
begin parameters
  V0 2.0
  scale 5.0
end parameters
begin compartments
  c 3 V0*scale
end compartments
begin molecule types
  A()
  B()
end molecule types
begin seed species
  @c:A() 100
  @c:B() 0
end seed species
begin observables
  Molecules A A()
  Molecules B B()
end observables
begin reaction rules
  @c:A() + @c:A() -> @c:B() 0.1
end reaction rules
end model
"""
    model = cpp.parse_string(bngl)
    net = cpp.generate_network(model)
    r_pla = cpp.simulate_pla(model, net, t_end=1.0, n_steps=5, seed=42)
    r_psa = cpp.simulate_psa(model, net, t_end=1.0, n_steps=5, seed=42)
    assert len(r_pla["time"]) == 6
    assert len(r_psa["time"]) == 6


# ---------------------------------------------------------------------------
# ENG-NEW-3: GPU Batch SSA and NFnext GPU VMs must not swallow NaN in min/max
# ---------------------------------------------------------------------------


@pytest.mark.parametrize(
    "expr",
    [
        "min(sqrt(-1.0 - A), 5.0)",
        "min(5.0, sqrt(-1.0 - A))",
        "max(sqrt(-1.0 - A), 5.0)",
        "max(5.0, sqrt(-1.0 - A))",
    ],
)
def test_eng_new_3_gpu_vms_reject_nan_in_min_max(expr: str) -> None:
    """Batch SSA GPU and NFnext GPU VMs must reject NaN operands in min()/max()."""
    backend = cpp.default_gpu_backend()

    bngl = f"""\
begin model
begin molecule types
  A()
  B()
end molecule types
begin seed species
  A() 100
  B() 0
end seed species
begin observables
  Molecules A A()
  Molecules B B()
end observables
begin functions
  f() = {expr}
end functions
begin reaction rules
  A() -> B() f()
end reaction rules
end model
"""
    model = cpp.parse_string(bngl)
    net = cpp.generate_network(model)

    if backend not in ("metal", "cuda"):
        with pytest.raises(RuntimeError):
            cpp.simulate_batch_ssa_gpu(
                model, net, t_end=0.5, n_steps=5, batch_size=32, base_seed=42
            )
        return

    with pytest.raises(RuntimeError, match="invalid|non-finite"):
        cpp.simulate_batch_ssa_gpu(
            model, net, t_end=0.5, n_steps=5, batch_size=32, base_seed=42
        )

    with pytest.raises(RuntimeError, match="invalid|non-finite"):
        cpp.simulate_nfnext_gpu(
            model, [0.0, 0.5], seed=42, batch_size=32, backend=backend, mode="graph"
        )


def test_eng_new_3_gpu_vms_allow_finite_min_max() -> None:
    """Finite min()/max() expressions continue to run accurately on GPU VMs."""
    backend = cpp.default_gpu_backend()

    bngl = """\
begin model
begin molecule types
  A()
  B()
end molecule types
begin seed species
  A() 100
  B() 0
end seed species
begin observables
  Molecules A A()
  Molecules B B()
end observables
begin functions
  f() = min(max(0.01 * A, 0.5), 2.0)
end functions
begin reaction rules
  A() -> B() f()
end reaction rules
end model
"""
    model = cpp.parse_string(bngl)
    net = cpp.generate_network(model)
    if backend not in ("metal", "cuda"):
        with pytest.raises(RuntimeError):
            cpp.simulate_batch_ssa_gpu(
                model, net, t_end=0.5, n_steps=5, batch_size=64, base_seed=42
            )
        return
    r_batch = cpp.simulate_batch_ssa_gpu(
        model, net, t_end=0.5, n_steps=5, batch_size=64, base_seed=42
    )
    r_nf = cpp.simulate_nfnext_gpu(
        model, [0.0, 0.5], seed=42, batch_size=64, backend=backend, mode="graph"
    )
    assert 40.0 < float(r_batch["observable_means"]["A"][-1]) < 80.0
    assert 40.0 < float(r_nf["observables"]["A"][:, -1].mean()) < 80.0


# ---------------------------------------------------------------------------
# ENG-NEW-4: Interactive console `load <file>` updates sourcePath
# ---------------------------------------------------------------------------


def test_eng_new_4_console_load_updates_source_path(tmp_path: Path) -> None:
    """Loading a model in --console must update sourcePath so output prefixes
    and model-relative TFUN files resolve against the loaded model."""
    bng_cpp = _find_bng_cpp()

    model_dir = tmp_path / "model_dir"
    run_dir = tmp_path / "run_dir"
    model_dir.mkdir()
    run_dir.mkdir()

    # Linear TFUN from (0, 1) to (1, 2): integral_0^1 r(t) dt = 1.5
    (model_dir / "rate.tfun").write_text(
        "# t val\n0.0 1.0\n1.0 2.0\n", encoding="utf-8"
    )
    model_path = model_dir / "my_model.bngl"
    model_path.write_text(
        """\
begin model
begin molecule types
  A()
  B()
end molecule types
begin seed species
  A() 100
  B() 0
end seed species
begin observables
  Molecules A A()
  Molecules B B()
end observables
begin functions
  r() = tfun('rate.tfun', time)
end functions
begin reaction rules
  A() -> B() r()
end reaction rules
end model
""",
        encoding="utf-8",
    )

    script = (
        f"load {model_path}\n"
        "generate_network({overwrite=>1})\n"
        'simulate({method=>"ode",t_end=>1,n_steps=>4})\n'
        "quit\n"
    )
    proc = subprocess.run(
        [str(bng_cpp), "--console"],
        cwd=run_dir,
        input=script,
        capture_output=True,
        text=True,
        check=False,
    )
    assert proc.returncode == 0, f"stderr: {proc.stderr}"
    assert "ERROR:" not in proc.stderr
    assert not (run_dir / "..net").exists()
    assert not (run_dir / "..gdat").exists()

    gdat_path = model_dir / "my_model.gdat"
    net_path = model_dir / "my_model.net"
    assert net_path.is_file()
    assert gdat_path.is_file()

    rows = [
        line.split()
        for line in gdat_path.read_text(encoding="utf-8").splitlines()
        if line.strip() and not line.lstrip().startswith("#")
    ]
    assert len(rows) == 5
    final_a = float(rows[-1][1])
    assert final_a == pytest.approx(100.0 * math.exp(-1.5), rel=1e-4)


def test_eng_new_4_console_load_switches_output_prefix_from_initial_model(
    tmp_path: Path,
) -> None:
    """Loading modelB after starting console with modelA must write modelB outputs,
    not overwrite modelA outputs."""
    bng_cpp = _find_bng_cpp()

    model_a = tmp_path / "modelA.bngl"
    model_b = tmp_path / "modelB.bngl"
    run_dir = tmp_path / "run_dir"
    run_dir.mkdir()

    simple_bngl = """\
begin model
begin molecule types
  A()
  B()
end molecule types
begin seed species
  A() 10
  B() 0
end seed species
begin observables
  Molecules A A()
end observables
begin reaction rules
  A() -> B() 1.0
end reaction rules
end model
"""
    model_a.write_text(simple_bngl, encoding="utf-8")
    model_b.write_text(simple_bngl, encoding="utf-8")

    proc = subprocess.run(
        [str(bng_cpp), "--console", str(model_a)],
        cwd=run_dir,
        input=f"load {model_b}\ngenerate_network({{overwrite=>1}})\nquit\n",
        capture_output=True,
        text=True,
        check=False,
    )
    assert proc.returncode == 0, f"stderr: {proc.stderr}"
    assert "ERROR:" not in proc.stderr
    assert (tmp_path / "modelB.net").is_file()
    assert not (tmp_path / "modelA.net").exists()
    assert not (run_dir / "modelA.net").exists()

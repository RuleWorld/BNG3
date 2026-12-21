"""Cross-Engine Feature-Matrix Gate (PR-blocking).

Runs a curated 1-feature-per-model BNGL probe suite explicitly across all four
BNG3 simulation engines (`ode`, `ssa`, `nfcore`, `nfnext`) with NO silent
fallback, and checks every (probe, engine) outcome against
``provenance/engine_parity_allowlist.json``.

Two-way ratchet:
  - If a (probe, engine) fails/refuses and is NOT listed in the allowlist -> FAIL.
  - If a (probe, engine) IS listed in the allowlist and NOW PASSES -> FAIL
    (forcing removal from the allowlist to lock in the newly closed gap).
"""

from __future__ import annotations

import json
import os
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any

import pytest

import bionetgen

REPO_ROOT = Path(__file__).resolve().parents[2]
ALLOWLIST_PATH = REPO_ROOT / "provenance" / "engine_parity_allowlist.json"
ENGINES = ("ode", "ssa", "nfcore", "nfnext")


@dataclass(frozen=True)
class FeatureProbe:
    probe_id: str
    description: str
    bngl: str
    t_end: float = 0.5
    n_steps: int = 2
    sim_kwargs: dict[str, Any] = field(default_factory=dict)
    extra_files: dict[str, str] = field(default_factory=dict)
    env: dict[str, str] = field(default_factory=dict)
    two_leg_continuation: bool = False


PROBES: tuple[FeatureProbe, ...] = (
    FeatureProbe(
        probe_id="elementary_state_change",
        description="Unimolecular site state change",
        bngl="""begin model
begin parameters
  k 0.5
end parameters
begin molecule types
  A(s~u~p)
end molecule types
begin seed species
  A(s~u) 40
end seed species
begin observables
  Molecules Ap A(s~p)
end observables
begin reaction rules
  A(s~u) -> A(s~p) k
end reaction rules
end model
""",
    ),
    FeatureProbe(
        probe_id="elementary_binding_unbinding",
        description="Reversible bimolecular binding and unbinding",
        bngl="""begin model
begin parameters
  kf 0.01
  kr 0.5
end parameters
begin molecule types
  A(b)
  B(b)
end molecule types
begin seed species
  A(b) 30
  B(b) 30
end seed species
begin observables
  Molecules AB A(b!1).B(b!1)
end observables
begin reaction rules
  A(b) + B(b) <-> A(b!1).B(b!1) kf, kr
end reaction rules
end model
""",
    ),
    FeatureProbe(
        probe_id="zero_order_synthesis_degradation",
        description="Zero-order synthesis and first-order degradation",
        bngl="""begin model
begin parameters
  ks 10.0
  kd 0.5
end parameters
begin molecule types
  A()
end molecule types
begin seed species
  A() 20
end seed species
begin observables
  Molecules At A()
end observables
begin reaction rules
  0 -> A() ks
  A() -> 0 kd
end reaction rules
end model
""",
    ),
    FeatureProbe(
        probe_id="symmetric_homodimerization",
        description="Homodimerization with symmetry factor",
        bngl="""begin model
begin parameters
  kf 0.01
  kr 0.5
end parameters
begin molecule types
  A(b)
end molecule types
begin seed species
  A(b) 40
end seed species
begin observables
  Species AA A(b!1).A(b!1)
end observables
begin reaction rules
  A(b) + A(b) <-> A(b!1).A(b!1) kf, kr
end reaction rules
end model
""",
    ),
    FeatureProbe(
        probe_id="delete_molecules",
        description="DeleteMolecules keyword on bonded complex",
        bngl="""begin model
begin parameters
  kd 0.5
end parameters
begin molecule types
  A(b)
  B(b)
end molecule types
begin seed species
  A(b!1).B(b!1) 30
end seed species
begin observables
  Molecules A_obs A()
  Molecules B_obs B()
end observables
begin reaction rules
  A(b!1) -> 0 kd DeleteMolecules
end reaction rules
end model
""",
    ),
    FeatureProbe(
        probe_id="move_connected",
        description="MoveConnected compartment relocation of complex",
        bngl="""begin model
begin parameters
  kt 1.0
end parameters
begin compartments
  EC 3 10
  PM 2 1 EC
  CP 3 10 PM
end compartments
begin molecule types
  A(b)
  B(b)
end molecule types
begin seed species
  A(b!1)@PM.B(b!1)@CP 20
end seed species
begin observables
  Molecules A_ec A()@EC
end observables
begin reaction rules
  A(b!1)@PM.B(b!1)@CP -> A(b!1)@EC.B(b!1)@EC kt MoveConnected
end reaction rules
end model
""",
    ),
    FeatureProbe(
        probe_id="rate_law_sat",
        description="Built-in Sat(kcat, Km) rate law",
        bngl="""begin model
begin parameters
  kcat 2.0
  Km 25.0
end parameters
begin molecule types
  S()
  P()
end molecule types
begin seed species
  S() 50
  P() 0
end seed species
begin observables
  Molecules Pt P()
end observables
begin reaction rules
  S() -> P() Sat(kcat, Km)
end reaction rules
end model
""",
    ),
    FeatureProbe(
        probe_id="rate_law_mm",
        description="Built-in MM(kcat, Km) rate law",
        bngl="""begin model
begin parameters
  kcat 2.0
  Km 25.0
end parameters
begin molecule types
  S()
  E()
  P()
end molecule types
begin seed species
  S() 50
  E() 20
  P() 0
end seed species
begin observables
  Molecules Pt P()
end observables
begin reaction rules
  S() + E() -> P() + E() MM(kcat, Km)
end reaction rules
end model
""",
    ),
    FeatureProbe(
        probe_id="rate_law_hill",
        description="Built-in Hill(Vmax, Kh, n) rate law",
        bngl="""begin model
begin parameters
  Vmax 2.0
  Kh 25.0
  n 2
end parameters
begin molecule types
  S()
  P()
end molecule types
begin seed species
  S() 50
  P() 0
end seed species
begin observables
  Molecules Pt P()
end observables
begin reaction rules
  S() -> P() Hill(Vmax, Kh, n)
end reaction rules
end model
""",
    ),
    FeatureProbe(
        probe_id="rate_law_totalrate",
        description="TotalRate modifier on rule",
        bngl="""begin model
begin parameters
  k 2.0
end parameters
begin molecule types
  A(s~u~p)
end molecule types
begin seed species
  A(s~u) 40
end seed species
begin observables
  Molecules Ap A(s~p)
end observables
begin reaction rules
  A(s~u) -> A(s~p) k TotalRate
end reaction rules
end model
""",
    ),
    FeatureProbe(
        probe_id="rate_law_global_function",
        description="Observable-dependent global function rate law",
        bngl="""begin model
begin parameters
  k 0.5
end parameters
begin molecule types
  A(s~u~p)
end molecule types
begin seed species
  A(s~u) 40
end seed species
begin observables
  Molecules Au A(s~u)
  Molecules Ap A(s~p)
end observables
begin functions
  rate_f() = k * (1 + Ap / 40)
end functions
begin reaction rules
  A(s~u) -> A(s~p) rate_f()
end reaction rules
end model
""",
    ),
    FeatureProbe(
        probe_id="rate_law_local_function",
        description="Molecule/complex-scoped local function rate law",
        bngl="""begin model
begin parameters
  k 0.5
end parameters
begin molecule types
  A(b,s~u~p)
  B(b)
end molecule types
begin seed species
  A(b!1,s~u).B(b!1) 30
end seed species
begin observables
  Molecules B_in_c B()
  Molecules Ap A(s~p)
end observables
begin functions
  local_rate(x) = k * (1 + B_in_c(x))
end functions
begin reaction rules
  %x:A(s~u) -> %x:A(s~p) local_rate(x)
end reaction rules
end model
""",
    ),
    FeatureProbe(
        probe_id="rate_law_math_builtins",
        description="Math builtins (exp, ln, sqrt, sin, cos, abs, min, max, if, floor, ceil, tanh)",
        bngl="""begin model
begin parameters
  k 0.5
end parameters
begin molecule types
  A(s~u~p)
end molecule types
begin seed species
  A(s~u) 40
end seed species
begin observables
  Molecules Au A(s~u)
  Molecules Ap A(s~p)
end observables
begin functions
  math_rate() = if(Au > 0, k * min(2.0, max(0.1, abs(cos(0.1)) + tanh(0.2) + 0.01 * floor(Au) + 0.001 * ceil(Ap))), 0)
end functions
begin reaction rules
  A(s~u) -> A(s~p) math_rate()
end reaction rules
end model
""",
    ),
    FeatureProbe(
        probe_id="rate_law_math_builtins_variadic",
        description="Variadic math builtins (sum, avg, rint)",
        bngl="""begin model
begin parameters
  k 0.5
end parameters
begin molecule types
  A(s~u~p)
end molecule types
begin seed species
  A(s~u) 40
end seed species
begin observables
  Molecules Au A(s~u)
  Molecules Ap A(s~p)
end observables
begin functions
  math_rate() = k * (0.1 + 0.01 * rint(avg(Au, Ap, 10)) + 0.001 * sum(1.0, 2.0, 3.0))
end functions
begin reaction rules
  A(s~u) -> A(s~p) math_rate()
end reaction rules
end model
""",
    ),
    FeatureProbe(
        probe_id="rate_law_arrhenius_plain",
        description="Arrhenius rate law without energy patterns",
        bngl="""begin model
begin parameters
  phi 0.5
  Ea 1.0
end parameters
begin molecule types
  A(s~u~p)
end molecule types
begin seed species
  A(s~u) 40
end seed species
begin observables
  Molecules Ap A(s~p)
end observables
begin reaction rules
  A(s~u) <-> A(s~p) Arrhenius(phi, Ea)
end reaction rules
end model
""",
    ),
    FeatureProbe(
        probe_id="rate_law_arrhenius_energy_state",
        description="Arrhenius state change with energy patterns",
        bngl="""begin model
begin parameters
  phi 0.5
  Ea 1.0
  dG -1.0
end parameters
begin molecule types
  A(s~u~p)
end molecule types
begin seed species
  A(s~u) 40
end seed species
begin observables
  Molecules Ap A(s~p)
end observables
begin energy patterns
  A(s~p) dG
end energy patterns
begin reaction rules
  A(s~u) <-> A(s~p) Arrhenius(phi, Ea)
end reaction rules
end model
""",
    ),
    FeatureProbe(
        probe_id="rate_law_arrhenius_energy_bind",
        description="Arrhenius binding with energy patterns",
        bngl="""begin model
begin parameters
  phi 0.5
  Ea 2.0
  dG -1.0
end parameters
begin molecule types
  A(b)
  B(b)
end molecule types
begin seed species
  A(b) 30
  B(b) 30
end seed species
begin observables
  Molecules AB A(b!1).B(b!1)
end observables
begin energy patterns
  A(b!1).B(b!1) dG
end energy patterns
begin reaction rules
  A(b) + B(b) <-> A(b!1).B(b!1) Arrhenius(phi, Ea)
end reaction rules
end model
""",
    ),
    FeatureProbe(
        probe_id="rate_law_arrhenius_barrier",
        description="Arrhenius state change with barrier patterns (general energy gate enabled)",
        env={"BNG_NFSIM_GENERAL_ENERGY": "1"},
        bngl="""begin model
begin parameters
  phi 0.5
  Ea 1.0
  dB 0.5
end parameters
begin molecule types
  A(s~u~p)
end molecule types
begin seed species
  A(s~u) 40
end seed species
begin observables
  Molecules Ap A(s~p)
end observables
begin barrier patterns
  A(s~u) -> A(s~p) dB
end barrier patterns
begin reaction rules
  A(s~u) <-> A(s~p) Arrhenius(phi, Ea)
end reaction rules
end model
""",
    ),
    FeatureProbe(
        probe_id="rate_law_arrhenius_driven",
        description="Arrhenius state change with driven_by() reservoir work (general energy gate enabled)",
        env={"BNG_NFSIM_GENERAL_ENERGY": "1"},
        bngl="""begin model
begin parameters
  phi 0.5
  Ea 1.0
  dMu 1.0
end parameters
begin molecule types
  A(s~u~p)
end molecule types
begin seed species
  A(s~u) 40
end seed species
begin observables
  Molecules Ap A(s~p)
end observables
begin reaction rules
  A(s~u) <-> A(s~p) Arrhenius(phi, Ea) driven_by(dMu)
end reaction rules
end model
""",
    ),
    FeatureProbe(
        probe_id="rate_law_arrhenius_synthesis_energy",
        description="Arrhenius synthesis with energy patterns (known NFnext lowering gap)",
        bngl="""begin model
begin parameters
  phi 0.5
  Ea 1.0
  dG -0.5
end parameters
begin molecule types
  A()
end molecule types
begin seed species
  A() 20
end seed species
begin observables
  Molecules At A()
end observables
begin energy patterns
  A() dG
end energy patterns
begin reaction rules
  0 <-> A() Arrhenius(phi, Ea)
end reaction rules
end model
""",
    ),
    FeatureProbe(
        probe_id="tfun_inline_linear_obs",
        description="Inline linear tfun driven by observable",
        bngl="""begin model
begin parameters
  k 1.0
end parameters
begin molecule types
  A()
  B()
end molecule types
begin seed species
  A() 40
  B() 0
end seed species
begin observables
  Molecules A_obs A()
  Molecules B_obs B()
end observables
begin functions
  rf() = tfun([0, 20, 40], [0.2, 1.0, 2.0], A_obs)
end functions
begin reaction rules
  A() -> B() rf()
end reaction rules
end model
""",
    ),
    FeatureProbe(
        probe_id="tfun_inline_step_obs",
        description="Inline step tfun driven by observable",
        bngl="""begin model
begin parameters
  k 1.0
end parameters
begin molecule types
  A()
  B()
end molecule types
begin seed species
  A() 40
  B() 0
end seed species
begin observables
  Molecules A_obs A()
  Molecules B_obs B()
end observables
begin functions
  rf() = tfun([0, 20, 40], [0.2, 1.0, 2.0], A_obs, method=>"step")
end functions
begin reaction rules
  A() -> B() rf()
end reaction rules
end model
""",
    ),
    FeatureProbe(
        probe_id="tfun_file_obs",
        description="File-backed tfun resolved via source_path driven by observable",
        extra_files={"rates.tfun": "0 0.2\n20 1.0\n40 2.0\n"},
        bngl="""begin model
begin parameters
  k 1.0
end parameters
begin molecule types
  A()
  B()
end molecule types
begin seed species
  A() 40
  B() 0
end seed species
begin observables
  Molecules A_obs A()
  Molecules B_obs B()
end observables
begin functions
  rf() = tfun("rates.tfun", A_obs)
end functions
begin reaction rules
  A() -> B() rf()
end reaction rules
end model
""",
    ),
    FeatureProbe(
        probe_id="tfun_inline_time",
        description="Inline tfun driven by simulation clock time()",
        bngl="""begin model
begin parameters
  k 1.0
end parameters
begin molecule types
  A()
  B()
end molecule types
begin seed species
  A() 40
  B() 0
end seed species
begin observables
  Molecules B_obs B()
end observables
begin functions
  rf() = tfun([0, 0.25, 0.5], [0.2, 1.0, 2.0], time)
end functions
begin reaction rules
  A() -> B() rf()
end reaction rules
end model
""",
    ),
    FeatureProbe(
        probe_id="compartments_3d_2d_binding",
        description="Multi-compartment 3D/2D receptor-ligand binding",
        bngl="""begin model
begin parameters
  kf 0.1
  kr 0.5
end parameters
begin compartments
  EC 3 10
  PM 2 1 EC
  CP 3 10 PM
end compartments
begin molecule types
  L(r)
  R(l)
end molecule types
begin seed species
  @EC:L(r) 30
  @PM:R(l) 30
end seed species
begin observables
  Molecules LR L(r!1).R(l!1)
end observables
begin reaction rules
  L(r)@EC + R(l)@PM <-> L(r!1)@EC.R(l!1)@PM kf, kr
end reaction rules
end model
""",
    ),
    FeatureProbe(
        probe_id="compartments_transport",
        description="Compartment transport between adjacent 3D compartments",
        bngl="""begin model
begin parameters
  kt 1.0
end parameters
begin compartments
  EC 3 10
  PM 2 1 EC
  CP 3 10 PM
end compartments
begin molecule types
  A()
end molecule types
begin seed species
  @EC:A() 40
end seed species
begin observables
  Molecules A_cp @CP:A()
end observables
begin reaction rules
  @EC:A() <-> @CP:A() kt, kt
end reaction rules
end model
""",
    ),
    FeatureProbe(
        probe_id="population_type_and_map",
        description="Population molecule type with simple population map",
        bngl="""begin model
begin parameters
  k 0.5
end parameters
begin molecule types
  A()
  P_A() population
end molecule types
begin seed species
  A() 30
  P_A() 30
end seed species
begin observables
  Molecules A_obs A()
  Molecules P_obs P_A()
end observables
begin population maps
  A() -> P_A() k
end population maps
begin reaction rules
  P_A() -> A() k
end reaction rules
end model
""",
    ),
    FeatureProbe(
        probe_id="delay_constant_rule",
        description="Constant rule delay (delay=tau)",
        bngl="""begin model
begin parameters
  k 1.0
end parameters
begin molecule types
  A()
  B()
end molecule types
begin seed species
  A() 40
  B() 0
end seed species
begin observables
  Molecules B_obs B()
end observables
begin reaction rules
  A() -> B() k delay=0.1
end reaction rules
end model
""",
    ),
    FeatureProbe(
        probe_id="delay_expression_obs",
        description="Constant-lag delay(obs, tau) in rate expression",
        bngl="""begin model
begin parameters
  k 0.5
end parameters
begin molecule types
  A()
  B()
end molecule types
begin seed species
  A() 40
  B() 0
end seed species
begin observables
  Molecules A_obs A()
  Molecules B_obs B()
end observables
begin functions
  df() = k * (1 + delay(A_obs, 0.1) / 40)
end functions
begin reaction rules
  A() -> B() df()
end reaction rules
end model
""",
    ),
    FeatureProbe(
        probe_id="option_equilibrate",
        description="Equilibration phase before sampling (equilibrate=0.2)",
        sim_kwargs={"equilibrate": 0.2},
        bngl="""begin model
begin parameters
  kf 2.0
  kr 1.0
end parameters
begin molecule types
  A()
  B()
end molecule types
begin seed species
  A() 50
  B() 0
end seed species
begin observables
  Molecules A_obs A()
end observables
begin reaction rules
  A() <-> B() kf, kr
end reaction rules
end model
""",
    ),
    FeatureProbe(
        probe_id="option_traversal_limit",
        description="Classic NFsim universal traversal limit (traversal_limit=2)",
        sim_kwargs={"traversal_limit": 2},
        bngl="""begin model
begin parameters
  k 0.5
end parameters
begin molecule types
  A(s~u~p)
end molecule types
begin seed species
  A(s~u) 30
end seed species
begin observables
  Molecules Ap A(s~p)
end observables
begin reaction rules
  A(s~u) -> A(s~p) k
end reaction rules
end model
""",
    ),
    FeatureProbe(
        probe_id="option_continuation",
        description="Two-leg continuation (continue_simulation=True)",
        two_leg_continuation=True,
        bngl="""begin model
begin parameters
  k 0.5
end parameters
begin molecule types
  A(s~u~p)
end molecule types
begin seed species
  A(s~u) 40
end seed species
begin observables
  Molecules Ap A(s~p)
end observables
begin reaction rules
  A(s~u) -> A(s~p) k
end reaction rules
end model
""",
    ),
    FeatureProbe(
        probe_id="observables_species_quantifier",
        description="Species and Molecules observables with stoichiometric quantifier",
        bngl="""begin model
begin parameters
  kf 0.01
  kr 0.5
end parameters
begin molecule types
  A(b)
end molecule types
begin seed species
  A(b) 40
end seed species
begin observables
  Molecules A_all A()
  Species A_dimer A()==2
end observables
begin reaction rules
  A(b) + A(b) <-> A(b!1).A(b!1) kf, kr
end reaction rules
end model
""",
    ),
    FeatureProbe(
        probe_id="high_seed_count",
        description="High seed particle count (>1M) verifying auto particle budget",
        t_end=0.0001,
        n_steps=1,
        bngl="""begin model
begin parameters
  k 1e-6
end parameters
begin molecule types
  A(s~u~p)
end molecule types
begin seed species
  A(s~u) 1050000
end seed species
begin observables
  Molecules Ap A(s~p)
end observables
begin reaction rules
  A(s~u) -> A(s~p) k
end reaction rules
end model
""",
    ),
)


def _run_probe_on_engine(probe: FeatureProbe, engine: str, tmp_path: Path) -> tuple[bool, str]:
    probe_dir = tmp_path / f"{probe.probe_id}_{engine}"
    probe_dir.mkdir(parents=True, exist_ok=True)
    for fname, content in probe.extra_files.items():
        (probe_dir / fname).write_text(content, encoding="utf-8")
    bngl_path = probe_dir / f"{probe.probe_id}.bngl"
    bngl_path.write_text(probe.bngl, encoding="utf-8")

    saved_env: dict[str, str | None] = {}
    for k, v in probe.env.items():
        saved_env[k] = os.environ.get(k)
        os.environ[k] = v
    try:
        model = bionetgen.load(str(bngl_path))
        kwargs = dict(probe.sim_kwargs)
        if engine != "ode":
            kwargs.setdefault("seed", 17)
        if probe.two_leg_continuation:
            r1 = model.simulate(
                method=engine,
                t_start=0.0,
                t_end=probe.t_end * 0.5,
                n_steps=probe.n_steps,
                **kwargs,
            )
            r2 = model.simulate(
                method=engine,
                t_start=probe.t_end * 0.5,
                t_end=probe.t_end,
                n_steps=probe.n_steps,
                continue_simulation=True,
                **kwargs,
            )
            res = r2
            assert len(r1.time) >= 2
        else:
            res = model.simulate(
                method=engine,
                t_end=probe.t_end,
                n_steps=probe.n_steps,
                **kwargs,
            )
        if engine == "nfnext":
            assert res.backend == "nfnext", f"expected backend='nfnext', got {res.backend!r}"
        elif engine == "nfcore":
            assert res.backend == "nfsim", f"expected backend='nfsim', got {res.backend!r}"
        assert len(res.time) >= 2
        return True, ""
    except Exception as exc:
        return False, f"{type(exc).__name__}: {exc}"
    finally:
        for k, prev in saved_env.items():
            if prev is None:
                os.environ.pop(k, None)
            else:
                os.environ[k] = prev


def test_cross_engine_feature_matrix_ratchet(tmp_path: Path):
    """Verify every (probe, engine) outcome matches provenance/engine_parity_allowlist.json."""
    assert ALLOWLIST_PATH.is_file(), f"Missing allowlist: {ALLOWLIST_PATH}"
    allowlist_doc = json.loads(ALLOWLIST_PATH.read_text(encoding="utf-8"))
    allowlist: dict[tuple[str, str], dict[str, Any]] = {}
    for entry in allowlist_doc.get("expected_unsupported", []):
        key = (entry["probe_id"], entry["engine"])
        assert key not in allowlist, f"Duplicate allowlist entry: {key}"
        allowlist[key] = entry

    probe_ids = {p.probe_id for p in PROBES}
    stale_keys = [k for k in allowlist if k[0] not in probe_ids or k[1] not in ENGINES]
    assert not stale_keys, f"Stale allowlist entries referencing unknown probe/engine: {stale_keys}"

    unexpected_failures: list[str] = []
    unexpected_passes: list[str] = []

    for probe in PROBES:
        for engine in ENGINES:
            ok, err = _run_probe_on_engine(probe, engine, tmp_path)
            is_allowlisted = (probe.probe_id, engine) in allowlist
            if not ok and not is_allowlisted:
                unexpected_failures.append(f"[{probe.probe_id} / {engine}] FAILED: {err}")
            elif ok and is_allowlisted:
                unexpected_passes.append(
                    f"[{probe.probe_id} / {engine}] NOW PASSES! Remove from "
                    f"provenance/engine_parity_allowlist.json to lock in the win."
                )

    messages: list[str] = []
    if unexpected_failures:
        messages.append(
            "Unexpected engine failures (fix or explicitly allowlist):\n  "
            + "\n  ".join(unexpected_failures)
        )
    if unexpected_passes:
        messages.append(
            "Allowlisted gaps now pass (ratchet: remove from allowlist):\n  "
            + "\n  ".join(unexpected_passes)
        )
    assert not messages, "\n\n".join(messages)

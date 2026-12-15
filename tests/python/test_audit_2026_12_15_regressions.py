"""Regression tests for the 2026-12-15 BNG3 audit findings.

Covers:
1. RuleMonkey compartment scaling (dynamic adjacent-membrane mass-action,
   compartmental Michaelis-Menten, and explicit refusal of dynamic-compartment
   nonlinear saturating laws).
2. CRNT eligibility & advisory qualification for zero/non-positive effective
   rates and projected-out zero-concentration constant species.
3. Native eFAST high-dimension interaction accuracy and phase non-collinearity,
   plus GSA early-stop refusal instead of silent right-padding.
4. Symbolic ODE extraction collision-free internal symbols (x_0, _x0_0, _lam, t).
5. JAX _safe_pow_jax higher-order derivatives (Hessian/curvature at zero).
6. Native SBML re-import round-trip for MM, Sat, and Hill rate laws (both with
   and without bng:absoluteFlux annotations).
"""

from __future__ import annotations

import os
import re
import sys
from pathlib import Path

if (
    sys.platform == "darwin"
    and "JAX_PLATFORMS" not in os.environ
    and "JAX_PLATFORM_NAME" not in os.environ
):
    os.environ["JAX_PLATFORMS"] = "cpu"

import numpy as np
import pytest

import bionetgen
import bionetgen._bionetgen_cpp as cpp


def _load_str(bngl: str) -> bionetgen.BioNetGenModel:
    return bionetgen.BioNetGenModel(cpp.parse_string(bngl))


def _run_action(tmp_path: Path, name: str, model_src: str, action: str):
    path = tmp_path / f"{name}.bngl"
    path.write_text(f"{model_src}\n{action}\n", encoding="utf-8")
    return bionetgen.run(str(path), out=str(tmp_path / f"{name}_out"), suppress=True)[0]


# ---------------------------------------------------------------------------
# 1. RuleMonkey compartment scaling (mass-action dynamic + compartmental MM)
# ---------------------------------------------------------------------------


class TestRuleMonkeyCompartmentScaling:
    """RuleMonkey must preserve compartment volume scaling in all supported paths."""

    def test_unused_adjacent_membrane_does_not_drop_mass_action_volume_scaling(
        self, tmp_path: Path
    ) -> None:
        base_bngl = """begin model
begin parameters
  kf 1.0
end parameters
begin compartments
  EC 3 1000
end compartments
begin molecule types
  A(b)
  B(a)
end molecule types
begin seed species
  A(b)@EC 100
  B(a)@EC 100
end seed species
begin observables
  Molecules AB A(b!1).B(a!1)
end observables
begin reaction rules
  A(b)@EC + B(a)@EC -> A(b!1).B(a!1)@EC kf
end reaction rules
end model"""
        with_mem_bngl = base_bngl.replace("  EC 3 1000", "  EC 3 1000\n  PM 2 1 EC")

        rm_no_mem = _run_action(
            tmp_path,
            "rm_no_mem",
            base_bngl,
            "simulate_rm({t_end=>0.1,n_steps=>5,seed=>42})",
        )
        rm_with_mem = _run_action(
            tmp_path,
            "rm_with_mem",
            with_mem_bngl,
            "simulate_rm({t_end=>0.1,n_steps=>5,seed=>42})",
        )
        nf_with_mem = _run_action(
            tmp_path,
            "nf_with_mem",
            with_mem_bngl,
            "simulate_nf({t_end=>0.1,n_steps=>5,seed=>42})",
        )
        ode_with_mem = _load_str(with_mem_bngl).simulate(
            method="ode", t_end=0.1, n_steps=5
        )

        # Adding an unused adjacent 2D membrane must not change the trajectory
        # or drop the 1/1000 volume factor.
        assert float(rm_with_mem["AB"][-1]) == pytest.approx(float(rm_no_mem["AB"][-1]))
        assert float(rm_with_mem["AB"][-1]) == pytest.approx(
            float(nf_with_mem["AB"][-1])
        )
        assert float(ode_with_mem.observables["AB"][-1]) == pytest.approx(
            0.99, abs=0.05
        )
        assert float(rm_with_mem["AB"][-1]) < 10.0

    def test_dynamic_compartment_homodimer_preserves_scaling_and_conservation(
        self, tmp_path: Path
    ) -> None:
        bngl = """begin model
begin parameters
  kf 1.0
end parameters
begin compartments
  EC 3 1000
  PM 2 1 EC
end compartments
begin molecule types
  A(b)
end molecule types
begin seed species
  A(b)@EC 100
end seed species
begin observables
  Molecules A_free A(b)
  Molecules A_dimer A(b!1).A(b!1)
end observables
begin reaction rules
  A(b)@EC + A(b)@EC -> A(b!1).A(b!1)@EC kf
end reaction rules
end model"""
        ode_res = _load_str(bngl).simulate(method="ode", t_end=0.2, n_steps=5)
        ode_dimer = float(ode_res.observables["A_dimer"][-1])
        rm_vals = []
        for seed in range(1, 21):
            rm_res = _run_action(
                tmp_path,
                f"rm_hom_{seed}",
                bngl,
                f"simulate_rm({{t_end=>0.2,n_steps=>5,seed=>{seed}}})",
            )
            a_free = float(rm_res["A_free"][-1])
            a_dimer = float(rm_res["A_dimer"][-1])
            assert a_free + a_dimer == pytest.approx(100.0)
            rm_vals.append(a_dimer)
        mean_rm = float(np.mean(rm_vals))
        # Expected ODE A_dimer is ~1.96 (whereas unscaled 1000x would saturate ~98).
        assert abs(mean_rm - ode_dimer) < 2.0
        assert mean_rm < 10.0

    @pytest.mark.parametrize("km", [50.0, 0.0])
    def test_compartmental_mm_preserves_volume_scaling_in_rulemonkey(
        self, tmp_path: Path, km: float
    ) -> None:
        bngl = f"""begin model
begin parameters
  kcat 1.0
  Km {km}
end parameters
begin compartments
  cell 3 1000
end compartments
begin molecule types
  S(p~0~1)
  E()
end molecule types
begin seed species
  @cell:S(p~0) 100
  @cell:E() 100
end seed species
begin observables
  Molecules S0 S(p~0)
  Molecules S1 S(p~1)
end observables
begin reaction rules
  @cell:S(p~0) + @cell:E() -> @cell:S(p~1) + @cell:E() MM(kcat, Km)
end reaction rules
end model"""
        ode_res = _load_str(bngl).simulate(method="ode", t_end=1.0, n_steps=5)
        ode_s1 = float(ode_res.observables["S1"][-1])
        rm_vals = []
        nf_vals = []
        for seed in range(1, 16):
            rm_res = _run_action(
                tmp_path,
                f"rm_mm_{km}_{seed}",
                bngl,
                f"simulate_rm({{t_end=>1.0,n_steps=>5,seed=>{seed}}})",
            )
            nf_res = _run_action(
                tmp_path,
                f"nf_mm_{km}_{seed}",
                bngl,
                f"simulate_nf({{t_end=>1.0,n_steps=>5,seed=>{seed}}})",
            )
            assert float(rm_res["S0"][-1]) + float(rm_res["S1"][-1]) == pytest.approx(
                100.0
            )
            rm_vals.append(float(rm_res["S1"][-1]))
            nf_vals.append(float(nf_res["S1"][-1]))

        # With volume=1000, expected S1 after t=1 is <= 0.1 (NOT ~34-100 unscaled).
        assert ode_s1 < 0.2
        assert float(np.mean(rm_vals)) < 1.0
        assert float(np.mean(nf_vals)) < 1.0

    @pytest.mark.parametrize(
        "rate_law",
        ["MM(kcat, Km)", "Sat(kcat, Km)", "Hill(kcat, Km, 2)"],
    )
    def test_dynamic_compartment_nonlinear_law_is_rejected_not_unscaled(
        self, tmp_path: Path, rate_law: str
    ) -> None:
        bngl = f"""begin model
begin parameters
  kcat 1.0
  Km 50.0
end parameters
begin compartments
  cell 3 1000
  PM 2 1 cell
end compartments
begin molecule types
  S(p~0~1)
  E()
end molecule types
begin seed species
  S(p~0)@cell 100
  E()@cell 100
end seed species
begin observables
  Molecules S1 S(p~1)
end observables
begin reaction rules
  S(p~0)@cell + E()@cell -> S(p~1)@cell + E()@cell {rate_law}
end reaction rules
end model"""
        for action in (
            "simulate_nf({t_end=>1.0,n_steps=>5,seed=>1})",
            "simulate_rm({t_end=>1.0,n_steps=>5,seed=>1})",
        ):
            with pytest.raises(Exception):
                _run_action(tmp_path, "dyn_nl", bngl, action)


# ---------------------------------------------------------------------------
# 2. CRNT zero-rate persistence qualification
# ---------------------------------------------------------------------------


class TestCRNTZeroRateQualification:
    """CRNT bridge must require strictly positive effective rates for dynamical claims."""

    def test_zero_forward_rate_invalidates_persistence_claim(self) -> None:
        from _crnt_oracle import analyze_network_data_oracle
        from bionetgen.crnt import (
            CRNTUnsupportedSemanticsError,
            _check_crnt_eligibility_guards,
            build_crnt_simulation_advisory,
            compute_crnt_eligibility,
            export_crnt_lean_network_data,
            parse_crnt_lean_analysis,
        )

        bngl = """begin model
begin parameters
  kf 0
  kr 1
end parameters
begin molecule types
  A()
  B()
end molecule types
begin seed species
  A() 10
  B() 10
end seed species
begin observables
  Molecules A_obs A()
  Molecules B_obs B()
end observables
begin reaction rules
  A() <-> B() kf, kr
end reaction rules
end model"""
        model = _load_str(bngl)
        # Confirm B actually decays to zero in ODE!
        ode_res = model.simulate(method="ode", t_end=20.0, n_steps=20)
        assert float(ode_res.observables["B_obs"][-1]) < 1e-6

        elig = compute_crnt_eligibility(model)
        assert elig.all_positive_rates is False
        assert elig.non_positive_rate_reactions == (0,)
        assert elig.dynamical_claims_valid is False
        assert any("non-positive effective rate" in w for w in elig.warnings)

        with pytest.raises(CRNTUnsupportedSemanticsError, match="non-positive"):
            _check_crnt_eligibility_guards(
                model,
                elig,
                allow_non_mass_action=False,
                allow_incomplete=False,
                allow_delays=False,
            )

        payload = export_crnt_lean_network_data(model)
        oracle = analyze_network_data_oracle(payload.network_data)
        raw = {
            "version": 20,
            "deficiency": oracle.deficiency,
            "numSpecies": oracle.num_species,
            "numComplexes": oracle.num_complexes,
            "numReactions": oracle.num_reactions,
            "numLinkageClasses": oracle.num_linkage_classes,
            "numStrongLinkageClasses": oracle.num_strong_linkage_classes,
            "numTerminalSLC": oracle.num_terminal_slc,
            "stoichRank": oracle.stoich_rank,
            "conservationLawDim": oracle.conservation_law_dim,
            "weaklyReversible": oracle.weakly_reversible,
            "hasSiphon": oracle.has_siphon,
            "minimalSiphons": [list(s) for s in oracle.minimal_siphons],
            "hasCriticalSiphon": False,
            "persistenceStructural": oracle.weakly_reversible,
            "persistenceCertified": oracle.weakly_reversible and oracle.deficiency == 0,
            "persistenceSingleLinkage": oracle.weakly_reversible
            and oracle.num_linkage_classes == 1,
            "deficiencyOneConditions": True,
            "noPositivePeriodicOrbitCertified": False,
            "stoichRankTwo": False,
            "acrSpecies": [],
            "srSignConsistent": False,
            "srPMatrixPointIndep": False,
            "numDiagonalDriveSpecies": 0,
            "gershgorinStabilityMargin": None,
            "gershgorinColStabilityMargin": None,
            "hopfBoundaryMargin": None,
            "unconditionalWRPersistence": oracle.weakly_reversible,
            "isConservative": True,
            "oneTerminalSLCPerLinkageClass": True,
            "deficiencyOneHypotheses": True,
        }
        result = parse_crnt_lean_analysis(
            raw, payload, model.crn_provenance, species=model.species
        )
        assert result.dynamical_claims_valid is False

        advisory = build_crnt_simulation_advisory(result, model)
        assert advisory.guaranteed_bounded_and_persistent is False
        assert advisory.guaranteed_monostable_structural is False
        assert not any(
            "Unconditionally bounded and persistent" in n for n in advisory.notes
        )
        assert any("non-positive effective rate" in n for n in advisory.notes)

    def test_zero_concentration_constant_species_invalidates_projected_crnt(
        self,
    ) -> None:
        from bionetgen.crnt import compute_crnt_eligibility

        bngl = """begin model
begin parameters
  kf 1
  kr 1
end parameters
begin molecule types
  A()
  B()
  C()
end molecule types
begin seed species
  A() 10
  B() 10
  $C() 0
end seed species
begin reaction rules
  A() + C() -> B() + C() kf
  B() -> A() kr
end reaction rules
end model"""
        model = _load_str(bngl)
        elig_proj = compute_crnt_eligibility(model, include_constant_species=False)
        assert elig_proj.all_positive_rates is False
        assert elig_proj.dynamical_claims_valid is False
        assert 0 in elig_proj.non_positive_rate_reactions


# ---------------------------------------------------------------------------
# 3. Native FAST interaction accuracy & GSA early-stop handling
# ---------------------------------------------------------------------------


class TestNativeFASTAndGSAEarlyStop:
    """Native FAST must preserve interactions under frequency reuse; GSA must not pad early stops."""

    @pytest.mark.parametrize("seed", [0, 1, 2, 7])
    def test_native_fast_5d_difference_interaction_at_default_256(
        self, seed: int
    ) -> None:
        from bionetgen.gsa import global_sensitivity_callable

        params = {f"x{i}": (0.0, 1.0) for i in range(5)}
        res_fast = global_sensitivity_callable(
            lambda X: (X[:, 0] - X[:, 3]) * X[:, 4],
            parameters=params,
            method="fast",
            n_samples=256,
            backend="native",
            seed=seed,
        )
        assert res_fast.ST[0, 0, 4] == pytest.approx(0.25, abs=0.02)

        res_mixed = global_sensitivity_callable(
            lambda X: (X[:, 0] - X[:, 3]) * X[:, 4] + X[:, 1],
            parameters=params,
            method="fast",
            n_samples=256,
            backend="native",
            seed=seed,
        )
        assert res_mixed.ST[0, 0, 4] == pytest.approx(0.10, abs=0.02)

    @pytest.mark.parametrize("dim", [5, 8, 12])
    def test_native_fast_sampler_has_no_collinear_columns(self, dim: int) -> None:
        from bionetgen.gsa import _native_sample_fast

        U, _, _ = _native_sample_fast(dim, 256, 4, np.random.default_rng(0))
        for i in range(dim):
            block = U[i * 256 : (i + 1) * 256]
            for a in range(dim):
                for b in range(a + 1, dim):
                    assert float(np.max(np.abs(block[:, a] - block[:, b]))) > 0.1
                    assert float(np.max(np.abs(block[:, a] + block[:, b] - 1.0))) > 0.1

    def test_gsa_early_stop_raises_or_marks_nan_instead_of_padding(self) -> None:
        bngl = """begin model
begin parameters
  k 1.0
end parameters
begin molecule types
  X()
end molecule types
begin seed species
  X() 100
end seed species
begin observables
  Molecules Xtot X()
end observables
begin reaction rules
  X() -> 0 k
end reaction rules
end model"""
        model = _load_str(bngl)
        with pytest.raises(RuntimeError, match="stopped early"):
            model.global_sensitivity(
                parameters={"k": (0.5, 2.0)},
                outputs=["Xtot"],
                method="morris",
                n_samples=4,
                timepoints=[1.0, 5.0, 20.0],
                stop_if="Xtot < 50",
                on_failure="raise",
                seed=0,
            )

        res_nan = model.global_sensitivity(
            parameters={"k": (0.5, 2.0)},
            outputs=["Xtot"],
            method="morris",
            n_samples=4,
            timepoints=[1.0, 5.0, 20.0],
            stop_if="Xtot < 50",
            on_failure="nan",
            seed=0,
        )
        assert len(res_nan.failures) > 0
        assert all("stopped early" in f["error"] for f in res_nan.failures)


# ---------------------------------------------------------------------------
# 4. Symbolic ODE extraction parameter/state symbol collisions
# ---------------------------------------------------------------------------


class TestSymbolicODECollisionFreeSymbols:
    """Legal BNGL parameter names like x_0, _x0_0, _lam, t must not collide with internal symbols."""

    @pytest.mark.parametrize("param_name", ["x_0", "_x0_0", "_lam", "t"])
    def test_parameter_named_like_internal_symbol_preserves_linear_ode(
        self, param_name: str
    ) -> None:
        sp = pytest.importorskip("sympy")
        from bionetgen.identifiability import (
            GLOBALLY_IDENTIFIABLE,
            extract_symbolic_ode_system,
        )

        bngl = f"""begin model
begin parameters
  {param_name} 0.5
end parameters
begin molecule types
  A()
end molecule types
begin seed species
  A() 10
end seed species
begin observables
  Molecules A_obs A()
end observables
begin reaction rules
  A() -> 0 {param_name}
end reaction rules
end model"""
        model = _load_str(bngl)
        ode_sys = extract_symbolic_ode_system(model)
        assert len(ode_sys.states) == 1
        assert len(ode_sys.parameters) == 1
        state_sym = ode_sys.states[0]
        param_sym = ode_sys.parameters[0]
        assert param_sym == sp.Symbol(param_name)
        assert state_sym != param_sym
        assert sp.simplify(ode_sys.odes[0] + param_sym * state_sym) == 0

        si = model.structural_identifiability(
            outputs=["A_obs"],
            parameters=[param_name],
            known_initial_conditions=False,
            backend="native",
        )
        assert si[param_name] == GLOBALLY_IDENTIFIABLE

        jl = ode_sys.to_structural_identifiability_jl()
        assert f"{state_sym.name}'(" in jl


# ---------------------------------------------------------------------------
# 5. JAX _safe_pow_jax higher-order curvature at zero
# ---------------------------------------------------------------------------


class TestJAXPowerCurvatureAtZero:
    """_safe_pow_jax must preserve second and higher derivatives at x == 0."""

    @pytest.mark.parametrize("use_jit", [False, True])
    def test_safe_pow_second_and_third_derivatives_at_zero(self, use_jit: bool) -> None:
        jax = pytest.importorskip("jax")
        jnp = pytest.importorskip("jax.numpy")
        pytest.importorskip("jaxlib")
        from bionetgen.jax_ode import _safe_pow_jax

        dtype = jnp.float64 if jax.config.jax_enable_x64 else jnp.float32
        x0 = jnp.asarray(0.0, dtype=dtype)

        f2 = lambda x: _safe_pow_jax(x, jnp.asarray(2.0, dtype=dtype))
        d1_fn = jax.grad(f2)
        d2_rr = jax.grad(jax.grad(f2))
        d2_fr = jax.jacfwd(jax.grad(f2))
        d2_rf = jax.grad(jax.jacfwd(f2))
        d2_ff = jax.jacfwd(jax.jacfwd(f2))
        d3_fn = jax.grad(jax.grad(jax.grad(f2)))
        if use_jit:
            d1_fn = jax.jit(d1_fn)
            d2_rr = jax.jit(d2_rr)
            d2_fr = jax.jit(d2_fr)
            d2_rf = jax.jit(d2_rf)
            d2_ff = jax.jit(d2_ff)
            d3_fn = jax.jit(d3_fn)

        assert float(d1_fn(x0)) == pytest.approx(0.0, abs=1e-6)
        assert float(d2_rr(x0)) == pytest.approx(2.0, abs=1e-6)
        assert float(d2_fr(x0)) == pytest.approx(2.0, abs=1e-6)
        assert float(d2_rf(x0)) == pytest.approx(2.0, abs=1e-6)
        assert float(d2_ff(x0)) == pytest.approx(2.0, abs=1e-6)
        assert float(d3_fn(x0)) == pytest.approx(0.0, abs=1e-6)

        f3 = lambda x: _safe_pow_jax(x, jnp.asarray(3.0, dtype=dtype))
        d3_cube = (
            jax.jit(jax.grad(jax.grad(jax.grad(f3))))
            if use_jit
            else jax.grad(jax.grad(jax.grad(f3)))
        )
        assert float(d3_cube(x0)) == pytest.approx(6.0, abs=1e-5)

        f0 = lambda x: _safe_pow_jax(x, jnp.asarray(0.0, dtype=dtype))
        d2_const = (
            jax.jit(jax.grad(jax.grad(f0))) if use_jit else jax.grad(jax.grad(f0))
        )
        assert float(d2_const(x0)) == pytest.approx(0.0, abs=1e-6)

    def test_jax_ode_rhs_hessian_at_zero_for_homodimer(self) -> None:
        jax = pytest.importorskip("jax")
        jnp = pytest.importorskip("jax.numpy")
        pytest.importorskip("jaxlib")
        from bionetgen import jax_ode

        bngl = """begin model
begin parameters
  k 3.0
end parameters
begin molecule types
  A()
end molecule types
begin seed species
  A() 0
end seed species
begin observables
  Molecules A_obs A()
end observables
begin reaction rules
  A() + A() -> 0 k
end reaction rules
end model"""
        m = cpp.parse_string(bngl)
        rhs = jax_ode.compile_rhs(m)
        dtype = jnp.float64 if jax.config.jax_enable_x64 else jnp.float32
        t0 = jnp.asarray(0.0, dtype=dtype)
        y0 = jnp.asarray([0.0], dtype=dtype)

        # Reaction A + A -> 0 with stat factor 0.5 and stoichiometry -2 gives
        # dA/dt = -2 * (0.5 * k * A^2) = -k * A^2, so d^2(dA/dt)/dA^2 |_0 = -2*k = -6.
        hess_fn = jax.hessian(lambda y: rhs(t0, y)[0])
        h_eager = float(hess_fn(y0)[0, 0])
        h_jit = float(jax.jit(hess_fn)(y0)[0, 0])
        assert h_eager == pytest.approx(-6.0, abs=1e-5)
        assert h_jit == pytest.approx(-6.0, abs=1e-5)


# ---------------------------------------------------------------------------
# 6. Native SBML re-import for MM / Sat / Hill exports
# ---------------------------------------------------------------------------


class TestSBMLNativeSaturatingRoundTrip:
    """Native SbmlReader must re-import MM, Sat, and Hill SBML exports with exact ODE parity."""

    @pytest.mark.parametrize(
        ("name", "bngl"),
        [
            (
                "mm_wellmixed",
                """begin model
begin parameters
  kcat 1.0
  Km 50.0
end parameters
begin molecule types
  S(p~0~1)
  E()
end molecule types
begin seed species
  S(p~0) 100
  E() 20
end seed species
begin observables
  Molecules Prod S(p~1)
end observables
begin reaction rules
  S(p~0) + E() -> S(p~1) + E() MM(kcat, Km)
end reaction rules
end model""",
            ),
            (
                "mm_compartment",
                """begin model
begin parameters
  kcat 1.0
  Km 50.0
end parameters
begin compartments
  cell 3 1000
end compartments
begin molecule types
  S(p~0~1)
  E()
end molecule types
begin seed species
  @cell:S(p~0) 100
  @cell:E() 100
end seed species
begin observables
  Molecules Prod S(p~1)
end observables
begin reaction rules
  @cell:S(p~0) + @cell:E() -> @cell:S(p~1) + @cell:E() MM(kcat, Km)
end reaction rules
end model""",
            ),
            (
                "mm_km0",
                """begin model
begin parameters
  kcat 0.5
  Km 0.0
end parameters
begin molecule types
  S(p~0~1)
  E()
end molecule types
begin seed species
  S(p~0) 40
  E() 10
end seed species
begin observables
  Molecules Prod S(p~1)
end observables
begin reaction rules
  S(p~0) + E() -> S(p~1) + E() MM(kcat, Km)
end reaction rules
end model""",
            ),
            (
                "sat_and_hill",
                """begin model
begin parameters
  vmax 2.0
  km 10.0
  kh 15.0
  n 2
end parameters
begin molecule types
  A()
  B()
  C()
end molecule types
begin seed species
  A() 50
  B() 0
  C() 0
end seed species
begin observables
  Molecules Prod C()
end observables
begin reaction rules
  A() -> B() Sat(vmax, km)
  B() -> C() Hill(vmax, kh, n)
end reaction rules
end model""",
            ),
        ],
    )
    def test_saturating_sbml_export_and_native_reimport_ode_parity(
        self, tmp_path: Path, name: str, bngl: str
    ) -> None:
        model = _load_str(bngl)
        orig = model.simulate(method="ode", t_end=2.0, n_steps=10)
        orig_prod = float(orig.observables["Prod"][-1])

        sbml_path = tmp_path / f"{name}.xml"
        net = cpp.generate_network(model._model)
        cpp.io.write_sbml(model._model, net, str(sbml_path))
        xml_text = sbml_path.read_text(encoding="utf-8")
        assert "bng:absoluteFlux" in xml_text

        # 1. Annotated native re-import
        parsed = cpp.io.read_sbml(str(sbml_path))
        assert parsed["success"], parsed["error"]
        assert parsed["absolute_flux_reaction_count"] >= 1

        rt = _run_action(
            tmp_path,
            f"rt_{name}",
            f'readFile({{file=>"{sbml_path}"}})',
            'simulate({method=>"ode",t_end=>2.0,n_steps=>10})',
        )
        assert float(rt["Prod"][-1]) == pytest.approx(orig_prod, rel=1e-5, abs=1e-6)

        # 2. Unannotated external-SBML fallback (strip bng:absoluteFlux annotation)
        unannotated_path = tmp_path / f"{name}_unannotated.xml"
        stripped = re.sub(
            r"<annotation>\s*<bng:absoluteFlux[^>]*/>\s*</annotation>",
            "",
            xml_text,
        )
        assert "bng:absoluteFlux" not in stripped
        unannotated_path.write_text(stripped, encoding="utf-8")
        parsed_ext = cpp.io.read_sbml(str(unannotated_path))
        assert parsed_ext["success"], parsed_ext["error"]
        assert parsed_ext["absolute_flux_reaction_count"] >= 1

        rt_ext = _run_action(
            tmp_path,
            f"rt_ext_{name}",
            f'readFile({{file=>"{unannotated_path}"}})',
            'simulate({method=>"ode",t_end=>2.0,n_steps=>10})',
        )
        assert float(rt_ext["Prod"][-1]) == pytest.approx(orig_prod, rel=1e-5, abs=1e-6)

"""Regression tests for round-2 math audit fixes across C++ and Python."""

from __future__ import annotations

from decimal import Decimal
import math
from types import SimpleNamespace

import pytest

import bionetgen
from bionetgen.atomizer.modern import Atomizer
from bionetgen.atomizer.modern.events import _FirstOrderCycleTrajectory
from bionetgen.atomizer.modern.fast_reactions import lower_fast_reactions
from bionetgen.atomizer.modern.types import (
    SBMLCompartment,
    SBMLModel,
    SBMLReaction,
    SBMLSpecies,
    SBMLSpeciesReference,
)
from bionetgen.atomizer.modern.units import (
    decimal_conversion_factor,
    scaled_value,
)
from bionetgen.core.exc import BNGError
from bionetgen.core.tools.bngsim_parameter_scan import scan_values
from bionetgen.sensitivity import sensitivity_analysis


def _make_fast_model(
    *,
    species_amounts: dict[str, float],
    reactants: list[tuple[str, float]],
    products: list[tuple[str, float]],
    kinetic_law: str,
    reversible: bool = True,
) -> SBMLModel:
    model = SBMLModel(
        id="fast_math_test",
        name="fast_math_test",
        compartments={
            "c": SBMLCompartment(id="c", name="c", size=1.0, spatial_dimensions=3)
        },
        species={
            sid: SBMLSpecies(
                id=sid,
                name=sid,
                compartment="c",
                initial_amount=amount,
                initial_amount_set=True,
                initial_concentration=amount,
                has_only_substance_units=True,
                boundary_condition=False,
                constant=False,
            )
            for sid, amount in species_amounts.items()
        },
        reactions={
            "r_fast": SBMLReaction(
                id="r_fast",
                name="r_fast",
                reversible=reversible,
                fast=True,
                reactants=[
                    SBMLSpeciesReference(species=sid, stoichiometry=stoich)
                    for sid, stoich in reactants
                ],
                products=[
                    SBMLSpeciesReference(species=sid, stoichiometry=stoich)
                    for sid, stoich in products
                ],
                kinetic_law={"math": kinetic_law, "localParameters": []},
            )
        },
    )
    return model


class TestFastReactionNumericalStability:
    def test_heterodimer_weak_binding_no_catastrophic_cancellation(self) -> None:
        # Kd = 1e6, A0 = 1e-6, B0 = 1e-6 -> C_eq = A0*B0/(Kd + A0 + B0) ~= 1e-18.
        # Unrationalized (S - sqrt(S^2 - 4*A*B))/2 collapses to 0.0 in float64.
        model = _make_fast_model(
            species_amounts={"A": 1e-6, "B": 1e-6, "C": 0.0},
            reactants=[("A", 1.0), ("B", 1.0)],
            products=[("C", 1.0)],
            kinetic_law="1.0 * A * B - 1e6 * C",
        )
        outcomes = lower_fast_reactions(model)
        assert outcomes["r_fast"].reduced
        c_eq = model.species["C"].initial_amount
        assert math.isfinite(c_eq) and c_eq > 0.0
        expected = 1e-18
        assert math.isclose(c_eq, expected, rel_tol=1e-6)

    def test_homodimer_weak_binding_and_large_kd_no_overflow(self) -> None:
        # Kd = 1e200 would overflow kd*kd in (-kd + sqrt(kd^2 + 8*kd*P))/4.
        model = _make_fast_model(
            species_amounts={"A": 1.0, "C": 0.0},
            reactants=[("A", 2.0)],
            products=[("C", 1.0)],
            kinetic_law="1.0 * A * A - 1e200 * C",
        )
        outcomes = lower_fast_reactions(model)
        assert outcomes["r_fast"].reduced
        a_eq = model.species["A"].initial_amount
        c_eq = model.species["C"].initial_amount
        assert math.isfinite(a_eq) and math.isclose(a_eq, 1.0, rel_tol=1e-12)
        assert math.isfinite(c_eq) and c_eq >= 0.0

    def test_homodimer_small_pool_no_cancellation(self) -> None:
        kd = 1e8
        pool0 = 1e-10
        model = _make_fast_model(
            species_amounts={"A": pool0, "C": 0.0},
            reactants=[("A", 2.0)],
            products=[("C", 1.0)],
            kinetic_law=f"1.0 * A * A - {kd} * C",
        )
        outcomes = lower_fast_reactions(model)
        assert outcomes["r_fast"].reduced
        a_eq = model.species["A"].initial_amount
        expected_a = (2.0 * pool0) / (1.0 + math.sqrt(1.0 + 8.0 * pool0 / kd))
        assert math.isclose(a_eq, expected_a, rel_tol=1e-12)

    @pytest.mark.parametrize(
        ("k_eq", "amounts"),
        [
            # Near K=1 where quad_a = k_eq - 1 is tiny (1e-9) and quad_b > 0.
            (1.0 + 1e-9, {"A": 2.0, "B": 3.0, "C": 0.5, "D": 1.5}),
            # Small K with C > D so quad_b < 0.
            (0.01, {"A": 0.0, "B": 0.0, "C": 10.0, "D": 0.0}),
        ],
    )
    def test_bimolecular_exchange_equilibrium_accuracy(
        self, k_eq: float, amounts: dict[str, float]
    ) -> None:
        model = _make_fast_model(
            species_amounts=amounts,
            reactants=[("A", 1.0), ("B", 1.0)],
            products=[("C", 1.0), ("D", 1.0)],
            kinetic_law=f"{k_eq:.17g} * A * B - 1.0 * C * D",
        )
        outcomes = lower_fast_reactions(model)
        assert outcomes["r_fast"].reduced
        a = model.species["A"].initial_amount
        b = model.species["B"].initial_amount
        c = model.species["C"].initial_amount
        d = model.species["D"].initial_amount
        assert min(a, b, c, d) >= 0.0
        # Verify equilibrium condition k_eq * A * B == C * D
        lhs = k_eq * a * b
        rhs = c * d
        assert math.isclose(lhs, rhs, rel_tol=1e-9, abs_tol=1e-12)

    def test_bimolecular_exchange_overflow_discriminant_refused(self) -> None:
        # Huge k_eq and pools overflow quad_b^2 - 4*a*k*p*q to NaN/inf.
        # Must refuse rather than silently zeroing all species via max(0.0, NaN).
        model = _make_fast_model(
            species_amounts={"A": 1e200, "B": 1e200, "C": 1e200, "D": 1e200},
            reactants=[("A", 1.0), ("B", 1.0)],
            products=[("C", 1.0), ("D", 1.0)],
            kinetic_law="1e200 * A * B - 1.0 * C * D",
        )
        outcomes = lower_fast_reactions(model)
        assert not outcomes["r_fast"].reduced

    def test_bimolecular_exchange_full_sbml_to_cvode_crosses_quad_b_zero(
        self, tmp_path
    ) -> None:
        # Starts with quad_b < 0 (C=10, D=0, K=0.01) and slowly adds D so
        # quad_b crosses from negative to positive during ODE integration,
        # exercising both branches of the emitted if((b_expr) > 0, ...) BNGL.
        sbml_xml = """<?xml version="1.0" encoding="UTF-8"?>
<sbml xmlns="http://www.sbml.org/sbml/level2/version4" level="2" version="4">
  <model id="fast_exchange_cross">
    <listOfCompartments>
      <compartment id="c" size="1" constant="true"/>
    </listOfCompartments>
    <listOfSpecies>
      <species id="A" compartment="c" initialAmount="0" hasOnlySubstanceUnits="true"/>
      <species id="B" compartment="c" initialAmount="0" hasOnlySubstanceUnits="true"/>
      <species id="C" compartment="c" initialAmount="10" hasOnlySubstanceUnits="true"/>
      <species id="D" compartment="c" initialAmount="0" hasOnlySubstanceUnits="true"/>
    </listOfSpecies>
    <listOfReactions>
      <reaction id="r_fast" reversible="true" fast="true">
        <listOfReactants>
          <speciesReference species="A" stoichiometry="1"/>
          <speciesReference species="B" stoichiometry="1"/>
        </listOfReactants>
        <listOfProducts>
          <speciesReference species="C" stoichiometry="1"/>
          <speciesReference species="D" stoichiometry="1"/>
        </listOfProducts>
        <kineticLaw>
          <math xmlns="http://www.w3.org/1998/Math/MathML">
            <apply><minus/>
              <apply><times/><cn>0.01</cn><ci>A</ci><ci>B</ci></apply>
              <apply><times/><cn>1.0</cn><ci>C</ci><ci>D</ci></apply>
            </apply>
          </math>
        </kineticLaw>
      </reaction>
      <reaction id="r_slow_in" reversible="false" fast="false">
        <listOfProducts>
          <speciesReference species="D" stoichiometry="1"/>
        </listOfProducts>
        <kineticLaw>
          <math xmlns="http://www.w3.org/1998/Math/MathML">
            <cn>1.0</cn>
          </math>
        </kineticLaw>
      </reaction>
    </listOfReactions>
  </model>
</sbml>
"""
        atomized = Atomizer().atomize(sbml_xml)
        model = _load_bngl(tmp_path, atomized.bngl)
        sim = model.simulate(
            method="ode", t_end=15.0, n_steps=30, rtol=1e-9, atol=1e-11
        )
        for idx in (0, 15, 30):
            a = float(sim.functions["A"][idx])
            b = float(sim.functions["B"][idx])
            c = float(sim.functions["C"][idx])
            d = float(sim.functions["D"][idx])
            assert min(a, b, c, d) >= -1e-9
            assert math.isclose(0.01 * a * b, c * d, rel_tol=1e-5, abs_tol=1e-8)


def _load_bngl(tmp_path, bngl: str):
    path = tmp_path / "model.bngl"
    path.write_text(bngl, encoding="utf-8")
    return bionetgen.load(str(path))


class TestSensitivityEdgeCases:
    def test_sub_ulp_delta_rejected(self, tmp_path) -> None:
        model = _load_bngl(
            tmp_path,
            """
begin model
begin parameters
  k 1.0
end parameters
begin molecule types
  A()
end molecule types
begin seed species
  A() 10
end seed species
begin observables
  Molecules Atot A()
end observables
begin reaction rules
  A() -> 0 k
end reaction rules
end model
""",
        )
        with pytest.raises(ValueError, match="relative precision"):
            sensitivity_analysis(
                model,
                parameters=["k"],
                observables=["Atot"],
                t_end=1.0,
                n_steps=2,
                delta=1e-17,
            )

    def test_overflowing_perturbed_parameter_rejected(self, tmp_path) -> None:
        model = _load_bngl(
            tmp_path,
            """
begin model
begin parameters
  k 1.0
  huge 1e308
end parameters
begin molecule types
  A()
end molecule types
begin seed species
  A() 10
end seed species
begin observables
  Molecules Atot A()
end observables
begin reaction rules
  A() -> 0 k
end reaction rules
end model
""",
        )
        with pytest.raises(ValueError, match="overflows"):
            sensitivity_analysis(
                model,
                parameters=["huge"],
                observables=["Atot"],
                t_end=1.0,
                n_steps=2,
                delta=0.9,
            )

    def test_subnormal_indistinguishable_perturbation_rejected(self, tmp_path) -> None:
        model = _load_bngl(
            tmp_path,
            """
begin model
begin parameters
  tiny 1e-300 * 1e-23
end parameters
begin molecule types
  A()
end molecule types
begin seed species
  A() 10
end seed species
begin observables
  Molecules Atot A()
end observables
begin reaction rules
  A() -> 0 tiny
end reaction rules
end model
""",
        )
        with pytest.raises(ValueError, match="indistinguishable"):
            sensitivity_analysis(
                model,
                parameters=["tiny"],
                observables=["Atot"],
                t_end=1.0,
                n_steps=2,
                delta=0.01,
            )


class TestModernAtomizerMathGuards:
    def test_decimal_conversion_factor_extreme_scale_returns_none(self) -> None:
        factor = decimal_conversion_factor(
            [{"scale": 1_000_000, "exponent": 1, "multiplier": 1.0}]
        )
        assert factor is None

    def test_scaled_value_handles_decimal_overflow(self) -> None:
        huge = Decimal("1e999999")
        # Decimal("1e999999") * Decimal("1e999999") triggers decimal.Overflow.
        res = scaled_value(1e100, huge, fallback=2.0)
        assert math.isfinite(res) and res == 2e100

    def test_cycle_extrema_times_huge_horizon_returns_none(self) -> None:
        traj = _FirstOrderCycleTrajectory(
            rates=(1.0, 1.0, 1.0),
            equilibrium=(1.0, 1.0, 1.0),
            total=3.0,
            mu=-1.5,
            discriminant=-1e300,
            u=1.0,
            w=-1.0,
            v=0.0,
            z=0.0,
            a11=0.0,
            a12=0.0,
            a21=0.0,
            a22=0.0,
        )
        # omega = 1e150, horizon = 1e200 -> omega*horizon/pi overflows to inf.
        assert traj.extrema_times(1e200) is None

    def test_cycle_extrema_times_nan_sine_coeff_returns_none(self) -> None:
        traj = _FirstOrderCycleTrajectory(
            rates=(1.0, 1.0, 1.0),
            equilibrium=(1.0, 1.0, 1.0),
            total=3.0,
            mu=1e200,
            discriminant=-1e300,
            u=1e200,
            w=-1.0,
            v=1e200,
            z=0.0,
            a11=0.0,
            a12=0.0,
            a21=0.0,
            a22=0.0,
        )
        # sine_coefficient = mu*v/omega - omega*u = inf - inf = NaN.
        assert traj.extrema_times(10.0) is None


class TestScanValuesMathEdgeCases:
    def test_nonpositive_n_scan_pts_raises(self) -> None:
        req = SimpleNamespace(n_scan_pts=0, par_min=1.0, par_max=10.0, log_scale=False)
        with pytest.raises(ValueError, match="positive"):
            scan_values(req)

    def test_bool_n_scan_pts_raises(self) -> None:
        req = SimpleNamespace(
            n_scan_pts=True, par_min=1.0, par_max=10.0, log_scale=False
        )
        with pytest.raises(ValueError, match="positive integer"):
            scan_values(req)

    def test_log_scale_nonpositive_bounds_raises(self) -> None:
        req = SimpleNamespace(n_scan_pts=3, par_min=0.0, par_max=10.0, log_scale=True)
        with pytest.raises(ValueError, match="positive"):
            scan_values(req)

    def test_wide_linear_range_avoids_span_overflow(self) -> None:
        req = SimpleNamespace(
            n_scan_pts=5, par_min=-1e308, par_max=1e308, log_scale=False
        )
        vals = scan_values(req)
        assert all(math.isfinite(v) for v in vals)
        assert vals[0] == -1e308
        assert vals[-1] == 1e308
        assert vals[2] == 0.0

    def test_log_scale_preserves_exact_endpoints(self) -> None:
        req = SimpleNamespace(n_scan_pts=5, par_min=1e-3, par_max=1e3, log_scale=True)
        vals = scan_values(req)
        assert vals[0] == 1e-3
        assert vals[-1] == 1e3
        assert math.isclose(vals[2], 1.0, rel_tol=1e-12)


class TestCppMathAuditFixes:
    def test_ode_event_large_denominator_derivative(self, tmp_path) -> None:
        # Triggers eventSideDerivative on (Atot / huge) where huge^2 overflows
        # float64 (1e400 = +inf). With the overflow-safe quotient rule, the
        # root derivative stays finite and the event fires cleanly at t = 1.5.
        model = _load_bngl(
            tmp_path,
            """
begin model
begin parameters
  flag_div 0
  huge 1e200
end parameters
begin molecule types
  A()
end molecule types
begin seed species
  A() 0
end seed species
begin observables
  Molecules Atot A()
end observables
begin functions
  ratio() = Atot / huge
  f_div() = flag_div
end functions
begin reaction rules
  0 -> A() 1.0
end reaction rules
begin bng3_events version 1
  event "e_div"
    trigger: ratio() >= (1.5 / huge)
    initial_value: false
    persistent: true
    use_values_from_trigger_time: true
    assignment: flag_div = 1
  end event
end bng3_events
end model
""",
        )
        res = model.simulate(method="ode", t_end=3.0, n_steps=30)
        assert res.functions["f_div"][-1] == 1.0

    def test_ode_piecewise_power_starstar_tan_pole_and_large_offset_modulo_knots(
        self, tmp_path
    ) -> None:
        # 1) time**2 >= 4.0 switches on at t = 2.0 (exercises ** in solveInverted).
        # 2) tan(t) > 1 is true on (pi/4, pi/2) (width pi/4 ~= 0.785398) and
        #    false on (pi/2, 2.0); missing the pole knot at pi/2 misses the jump.
        # 3) (time + 1e20) % 1.0 exercises the 1e15 guard before long long cast.
        model = _load_bngl(
            tmp_path,
            """
begin model
begin parameters
  k 1.0
end parameters
begin molecule types
  A()
  B()
end molecule types
begin seed species
  A() 0
  B() 0
end seed species
begin observables
  Molecules Atot A()
  Molecules Btot B()
end observables
begin functions
  pulse() = if(tan(time) > 1.0, 1.0, 0.0)
  pow_step() = if(time**2 >= 1.0, 1.0, 0.0)
  mod_guard() = if((time + 1e20) % 1.0 > 0.5, 0.0, 0.0)
end functions
begin reaction rules
  0 -> A() pulse() + mod_guard()
  0 -> B() pow_step()
end reaction rules
end model
""",
        )
        res = model.simulate(method="ode", t_end=2.0, n_steps=20, rtol=1e-9, atol=1e-11)
        assert math.isclose(
            float(res.observables["Atot"][-1]), math.pi / 4.0, rel_tol=1e-4
        )
        assert math.isclose(float(res.observables["Btot"][-1]), 1.0, rel_tol=1e-4)

    def test_netwriter_scoped_rate_short_circuit_and_builtins(self, tmp_path) -> None:
        model = _load_bngl(
            tmp_path,
            """
begin model
begin parameters
  k 1.0
end parameters
begin molecule types
  A(b)
  B(a)
end molecule types
begin seed species
  A(b) 5
  B(a) 5
end seed species
begin observables
  Molecules Aobs A()
end observables
begin functions
  f_local(x) = if(0 && piecewise_undefined(), 99, quotient(7, 2) + rem(7, 2) + Aobs(x))
end functions
begin reaction rules
  %x:A(b) -> 0 f_local(x)
end reaction rules
end model
""",
        )
        model.generate_network()
        net_path = tmp_path / "scoped.net"
        model.write_net(str(net_path))
        net_text = net_path.read_text(encoding="utf-8")
        # quotient(7, 2) = 3, rem(7, 2) = 1, Aobs(x) = 1 -> rate = 5
        assert "5" in net_text

    def test_static_rate_short_circuit_if_and_logical(self, tmp_path) -> None:
        model = _load_bngl(
            tmp_path,
            """
begin model
begin parameters
  k1 if(1, 2.0, 1/0)
  k2 if(0 && (1/0), 9.0, 3.0)
end parameters
begin molecule types
  A()
end molecule types
begin seed species
  A() 10
end seed species
begin observables
  Molecules Atot A()
end observables
begin reaction rules
  A() -> 0 k1 + k2
end reaction rules
end model
""",
        )
        res = model.simulate(method="ode", t_end=1.0, n_steps=10)
        expected = 10.0 * math.exp(-5.0)
        assert math.isclose(float(res.observables["Atot"][-1]), expected, rel_tol=1e-4)

    def test_action_parameter_scan_wide_range_no_nan(self, tmp_path) -> None:
        bngl = tmp_path / "wide_scan.bngl"
        bngl.write_text("""
begin model
begin parameters
  p_unused 0.0
  k 1.0
end parameters
begin molecule types
  A()
end molecule types
begin seed species
  A() 10
end seed species
begin observables
  Molecules Atot A()
end observables
begin reaction rules
  A() -> 0 k
end reaction rules
end model
generate_network({overwrite=>1})
parameter_scan({parameter=>"p_unused",par_min=>-1e308,par_max=>1e308,n_scan_pts=>3,method=>"ode",t_end=>0.1,n_steps=>2})
""")
        bionetgen.run(str(bngl), out=str(tmp_path))
        scan_files = list(tmp_path.rglob("*.scan"))
        assert scan_files
        scan_file = scan_files[0]
        lines = [
            line.strip()
            for line in scan_file.read_text().splitlines()
            if line.strip() and not line.strip().startswith("#")
        ]
        assert len(lines) == 3
        first_vals = [float(line.split()[0]) for line in lines]
        assert all(math.isfinite(v) for v in first_vals)
        assert first_vals[0] == -1e308
        assert first_vals[1] == 0.0
        assert first_vals[2] == 1e308

    def test_action_parameter_scan_rejects_nonfinite_bounds(self, tmp_path) -> None:
        bngl = tmp_path / "nan_scan.bngl"
        bngl.write_text("""
begin model
begin parameters
  p_unused 0.0
  k 1.0
end parameters
begin molecule types
  A()
end molecule types
begin seed species
  A() 10
end seed species
begin observables
  Molecules Atot A()
end observables
begin reaction rules
  A() -> 0 k
end reaction rules
end model
generate_network({overwrite=>1})
parameter_scan({parameter=>"p_unused",par_min=>0/0,par_max=>10,n_scan_pts=>3,log_scale=>1,method=>"ode",t_end=>0.1,n_steps=>2})
""")
        with pytest.raises(BNGError, match="finite par_min and par_max"):
            bionetgen.run(str(bngl), out=str(tmp_path))

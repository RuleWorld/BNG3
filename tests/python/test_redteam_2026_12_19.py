"""Regression tests from daily red-team pass 2026-12-19."""

from __future__ import annotations

import math

import pytest

import bionetgen
from bionetgen import identifiability, petab
from bionetgen.identifiability import (
    GLOBALLY_IDENTIFIABLE,
    NON_IDENTIFIABLE,
    UnsupportedModelError,
)


def _load_bngl(tmp_path, name: str, text: str):
    path = tmp_path / name
    path.write_text(text, encoding="utf-8")
    return bionetgen.load(str(path))


def test_identifiability_default_parameters_expands_derived_parameters(tmp_path):
    """RT-2026-12-19-01: Default parameters=None must expand derived BNGL parameters."""
    # Exact analytical solution: B(t) = 20*k1 * (1 - exp(-3*k1*t)).
    # Both initial slope (60*k1^2) and asymptote (20*k1) uniquely identify k1.
    bngl = """
begin model
begin parameters
  k1 0.5
  k2 3 * k1
  A0 20 * k1
end parameters
begin molecule types
  A()
  B()
end molecule types
begin seed species
  A() A0
end seed species
begin observables
  Molecules Btot B()
end observables
begin reaction rules
  A() -> B() k2
end reaction rules
end model
"""
    model = _load_bngl(tmp_path, "derived_ident.bngl", bngl)
    res = identifiability.structural_identifiability(model)

    assert res.parameter_names == ["k1"]
    assert res["k1"] == GLOBALLY_IDENTIFIABLE
    assert str(res.symbolic_odes.odes[0]) in {"-3*k1*x_0", "-3*x_0*k1"}
    x0 = res.symbolic_odes.states[0]
    assert str(res.symbolic_odes.initial_conditions[x0]) == "20*k1"


def test_identifiability_default_parameters_product_derived_volume_and_nonrational_guard(
    tmp_path,
):
    """RT-2026-12-19-01: Derived products, compartment volumes, and non-rational guards under parameters=None."""
    bngl_prod = """
begin model
begin parameters
  k1 0.2
  k2 0.5
  k_prod k1 * k2
end parameters
begin molecule types
  X()
end molecule types
begin seed species
  X() 100
end seed species
begin observables
  Molecules Xobs X()
end observables
begin reaction rules
  X() -> 0 k_prod
end reaction rules
end model
"""
    res_prod = identifiability.structural_identifiability(
        _load_bngl(tmp_path, "derived_prod.bngl", bngl_prod)
    )
    assert res_prod.parameter_names == ["k1", "k2"]
    assert res_prod["k1"] == NON_IDENTIFIABLE
    assert res_prod["k2"] == NON_IDENTIFIABLE
    assert any(str(c) in {"k1*k2", "k2*k1"} for c in res_prod.identifiable_combinations)

    bngl_vol = """
begin model
begin parameters
  V0 2.0
  V2 3 * V0
  kf 0.5
end parameters
begin compartments
  CP 3 V2
end compartments
begin molecule types
  A(b)
  B(a)
end molecule types
begin seed species
  A(b)@CP 10
  B(a)@CP 10
end seed species
begin observables
  Molecules AB A(b!1).B(a!1)
end observables
begin reaction rules
  A(b)@CP + B(a)@CP -> A(b!1)@CP.B(a!1)@CP kf
end reaction rules
end model
"""
    res_vol = identifiability.structural_identifiability(
        _load_bngl(tmp_path, "derived_vol.bngl", bngl_vol)
    )
    assert res_vol.parameter_names == ["V0", "kf"]
    assert res_vol["V0"] == NON_IDENTIFIABLE
    assert res_vol["kf"] == NON_IDENTIFIABLE
    assert res_vol.symbolic_odes.compartment_volumes["CP"].equals(
        3 * res_vol.symbolic_odes.parameters[0]
    )

    bngl_nonrat = """
begin model
begin parameters
  a 1.0
  k1 exp(a)
end parameters
begin molecule types
  A()
end molecule types
begin seed species
  A() 100
end seed species
begin observables
  Molecules Aobs A()
end observables
begin reaction rules
  A() -> 0 k1
end reaction rules
end model
"""
    with pytest.raises(UnsupportedModelError, match="exp"):
        identifiability.structural_identifiability(
            _load_bngl(tmp_path, "derived_nonrat.bngl", bngl_nonrat)
        )


def test_petab_v1_preequilibration_does_not_leak_overrides_into_simulation_condition():
    """RT-2026-12-19-02: Pre-equilibration overrides must not leak into empty sim_cond cells."""
    # Baseline: k_prod=1.0, k_deg=0.5.
    # pre_c overrides k_prod=10.0 -> steady state A_ss = 20.0.
    # sim_c leaves k_prod empty -> reverts to baseline k_prod=1.0.
    # Exact A(2) = 2.0 + (20.0 - 2.0) * exp(-0.5 * 2.0) = 2.0 + 18.0 * exp(-1.0).
    bngl = """
begin model
begin parameters
  k_prod 1.0
  k_deg 0.5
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
begin reaction rules
  0 -> A() k_prod
  A() -> 0 k_deg
end reaction rules
end model
"""
    exact_a2 = 2.0 + 18.0 * math.exp(-1.0)
    files = {
        "problem.yaml": (
            "format_version: 1\n"
            "parameter_file: parameters.tsv\n"
            "problems:\n"
            "  - condition_files: [conditions.tsv]\n"
            "    measurement_files: [measurements.tsv]\n"
            "    observable_files: [observables.tsv]\n"
        ),
        "parameters.tsv": (
            "parameterId\tparameterScale\tlowerBound\tupperBound\tnominalValue\testimate\n"
            "k_deg\tlin\t0.01\t10.0\t0.5\t1\n"
        ),
        "conditions.tsv": "conditionId\tk_prod\npre_c\t10.0\nsim_c\t\n",
        "observables.tsv": (
            "observableId\tobservableFormula\tobservableTransformation\tnoiseFormula\tnoiseDistribution\n"
            "obs_A\tAtot\tlin\t1.0\tnormal\n"
        ),
        "measurements.tsv": (
            "observableId\tpreequilibrationConditionId\tsimulationConditionId\ttime\tmeasurement\n"
            f"obs_A\tpre_c\tsim_c\t2.0\t{exact_a2:.12g}\n"
        ),
    }
    prob = petab.load_petab_from_strings(files)
    res = petab.evaluate_nll(prob, bngl)
    assert res.residuals[0].simulated == pytest.approx(exact_a2, rel=1e-5, abs=1e-5)
    assert res.chi2 == pytest.approx(0.0, abs=1e-6)


def test_petab_v1_preequilibration_nan_retains_pre_value_and_empty_restores_derived_formula():
    """RT-2026-12-19-02: NaN retains preequilibrated parameter while empty restores derived formula."""
    bngl = """
begin model
begin parameters
  k_base 1.0
  k_prod 2.0 * k_base
  k_deg 0.5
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
begin reaction rules
  0 -> A() k_prod
  A() -> 0 k_deg
end reaction rules
end model
"""
    # pre_c sets k_prod=10.0 directly -> A_ss = 20.0.
    # sim_restore leaves k_prod empty and sets k_base=2.0 -> derived formula k_prod=2*k_base=4.0!
    # Exact A(2) = 8.0 + (20.0 - 8.0) * exp(-1.0) = 8.0 + 12.0 * exp(-1.0).
    # sim_keep sets k_prod=NaN -> retains preequilibrated k_prod=10.0 -> A(2) = 20.0.
    exact_restore = 8.0 + 12.0 * math.exp(-1.0)
    exact_keep = 20.0
    files = {
        "problem.yaml": (
            "format_version: 1\n"
            "parameter_file: parameters.tsv\n"
            "problems:\n"
            "  - condition_files: [conditions.tsv]\n"
            "    measurement_files: [measurements.tsv]\n"
            "    observable_files: [observables.tsv]\n"
        ),
        "parameters.tsv": (
            "parameterId\tparameterScale\tlowerBound\tupperBound\tnominalValue\testimate\n"
            "k_deg\tlin\t0.01\t10.0\t0.5\t1\n"
        ),
        "conditions.tsv": (
            "conditionId\tk_base\tk_prod\n"
            "pre_c\t1.0\t10.0\n"
            "sim_restore\t2.0\t\n"
            "sim_keep\t2.0\tNaN\n"
        ),
        "observables.tsv": (
            "observableId\tobservableFormula\tobservableTransformation\tnoiseFormula\tnoiseDistribution\n"
            "obs_A\tAtot\tlin\t1.0\tnormal\n"
        ),
        "measurements.tsv": (
            "observableId\tpreequilibrationConditionId\tsimulationConditionId\ttime\tmeasurement\n"
            f"obs_A\tpre_c\tsim_restore\t2.0\t{exact_restore:.12g}\n"
            f"obs_A\tpre_c\tsim_keep\t2.0\t{exact_keep:.12g}\n"
        ),
    }
    prob = petab.load_petab_from_strings(files)
    res = petab.evaluate_nll(prob, bngl)
    by_cond = {r.simulation_condition_id: r.simulated for r in res.residuals}
    assert by_cond["sim_restore"] == pytest.approx(exact_restore, rel=1e-5, abs=1e-5)
    assert by_cond["sim_keep"] == pytest.approx(exact_keep, rel=1e-5, abs=1e-5)


def test_petab_v1_and_v2_preequilibration_resets_simulation_time_clock_to_zero():
    """RT-2026-12-19-03: Simulation phase after preequilibration must start at time=0."""
    # During preequilibration: k_prod=0 -> steady state A_ss = 0.
    # During simulation (t >= 0, k_prod=1):
    #   for t in [0, 1): inp = 1.0 -> A(t) = 2 * (1 - exp(-0.5 * t))
    #   for t >= 1:      inp = 2.0 -> A(t) = 4 + (A(1) - 4) * exp(-0.5 * (t - 1))
    # If preequilibration leaves time shifted by t_offset >= 1, A(0.5) doubles to 0.8848!
    bngl = """
begin model
begin parameters
  k_prod 1.0
  k_deg 0.5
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
  inp() = k_prod * (1 + if(time >= 1.0, 1.0, 0.0))
end functions
begin reaction rules
  0 -> A() inp()
  A() -> 0 k_deg
end reaction rules
end model
"""
    exact_t05 = 2.0 * (1.0 - math.exp(-0.25))
    a1 = 2.0 * (1.0 - math.exp(-0.5))
    exact_t15 = 4.0 + (a1 - 4.0) * math.exp(-0.25)

    # PEtab v1
    files_v1 = {
        "problem.yaml": (
            "format_version: 1\n"
            "parameter_file: parameters.tsv\n"
            "problems:\n"
            "  - condition_files: [conditions.tsv]\n"
            "    measurement_files: [measurements.tsv]\n"
            "    observable_files: [observables.tsv]\n"
        ),
        "parameters.tsv": (
            "parameterId\tparameterScale\tlowerBound\tupperBound\tnominalValue\testimate\n"
            "k_deg\tlin\t0.01\t10.0\t0.5\t1\n"
        ),
        "conditions.tsv": "conditionId\tk_prod\npre_c\t0.0\nsim_c\t1.0\n",
        "observables.tsv": (
            "observableId\tobservableFormula\tobservableTransformation\tnoiseFormula\tnoiseDistribution\n"
            "obs_A\tAtot\tlin\t1.0\tnormal\n"
        ),
        "measurements.tsv": (
            "observableId\tpreequilibrationConditionId\tsimulationConditionId\ttime\tmeasurement\n"
            f"obs_A\tpre_c\tsim_c\t0.5\t{exact_t05:.12g}\n"
            f"obs_A\tpre_c\tsim_c\t1.5\t{exact_t15:.12g}\n"
        ),
    }
    res_v1 = petab.evaluate_nll(petab.load_petab_from_strings(files_v1), bngl)
    by_t_v1 = {r.time: r.simulated for r in res_v1.residuals}
    assert by_t_v1[0.5] == pytest.approx(exact_t05, rel=1e-4, abs=1e-4)
    assert by_t_v1[1.5] == pytest.approx(exact_t15, rel=1e-4, abs=1e-4)

    # PEtab v2
    files_v2 = {
        "problem.yaml": (
            'format_version: "2.0.0"\n'
            "parameter_files: [parameters.tsv]\n"
            "condition_files: [conditions.tsv]\n"
            "experiment_files: [experiments.tsv]\n"
            "observable_files: [observables.tsv]\n"
            "measurement_files: [measurements.tsv]\n"
        ),
        "parameters.tsv": (
            "parameterId\tlowerBound\tupperBound\tnominalValue\testimate\n"
            "k_deg\t0.01\t10.0\t0.5\t1\n"
        ),
        "conditions.tsv": (
            "conditionId\ttargetId\ttargetValue\n"
            "pre_c\tk_prod\t0.0\n"
            "sim_c\tk_prod\t1.0\n"
        ),
        "experiments.tsv": (
            "experimentId\ttime\tconditionId\n" "e1\t-inf\tpre_c\n" "e1\t0.0\tsim_c\n"
        ),
        "observables.tsv": (
            "observableId\tobservableFormula\tnoiseFormula\tnoiseDistribution\n"
            "obs_A\tAtot\t1.0\tnormal\n"
        ),
        "measurements.tsv": (
            "observableId\texperimentId\ttime\tmeasurement\n"
            f"obs_A\te1\t0.5\t{exact_t05:.12g}\n"
            f"obs_A\te1\t1.5\t{exact_t15:.12g}\n"
        ),
    }
    res_v2 = petab.evaluate_nll(petab.load_petab_from_strings(files_v2), bngl)
    by_t_v2 = {r.time: r.simulated for r in res_v2.residuals}
    assert by_t_v2[0.5] == pytest.approx(exact_t05, rel=1e-4, abs=1e-4)
    assert by_t_v2[1.5] == pytest.approx(exact_t15, rel=1e-4, abs=1e-4)


def test_petab_v1_and_v2_formulas_resolve_bngl_model_and_derived_parameters():
    """RT-2026-12-19-04: observableFormula and noiseFormula must see BNGL model & derived parameters."""
    bngl = """
begin model
begin parameters
  k_base 1.0
  scale_derived 3.0 * k_base
  sigma_bngl 0.25
  k_deg 0.5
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
begin reaction rules
  0 -> A() k_base
  A() -> 0 k_deg
end reaction rules
end model
"""
    # Condition c1 overrides k_base=2.0 -> scale_derived = 6.0, A(2) = 4*(1 - exp(-1)).
    # observableFormula = scale_derived * Atot, noiseFormula = sigma_bngl.
    a2 = 4.0 * (1.0 - math.exp(-1.0))
    expected_sim = 6.0 * a2
    expected_sigma = 0.25

    files_v1 = {
        "problem.yaml": (
            "format_version: 1\n"
            "parameter_file: parameters.tsv\n"
            "problems:\n"
            "  - condition_files: [conditions.tsv]\n"
            "    measurement_files: [measurements.tsv]\n"
            "    observable_files: [observables.tsv]\n"
        ),
        "parameters.tsv": (
            "parameterId\tparameterScale\tlowerBound\tupperBound\tnominalValue\testimate\n"
            "k_deg\tlin\t0.01\t10.0\t0.5\t1\n"
        ),
        "conditions.tsv": "conditionId\tk_base\nc1\t2.0\n",
        "observables.tsv": (
            "observableId\tobservableFormula\tobservableTransformation\tnoiseFormula\tnoiseDistribution\n"
            "obs_A\tscale_derived * Atot\tlin\tsigma_bngl\tnormal\n"
        ),
        "measurements.tsv": (
            "observableId\tsimulationConditionId\ttime\tmeasurement\n"
            f"obs_A\tc1\t2.0\t{expected_sim:.12g}\n"
        ),
    }
    res_v1 = petab.evaluate_nll(petab.load_petab_from_strings(files_v1), bngl)
    assert res_v1.residuals[0].simulated == pytest.approx(expected_sim, rel=1e-5)
    assert res_v1.residuals[0].sigma == pytest.approx(expected_sigma, rel=1e-12)
    assert res_v1.chi2 == pytest.approx(0.0, abs=1e-6)

    # PEtab v2 with mapping alias for a BNGL model parameter
    files_v2 = {
        "problem.yaml": (
            'format_version: "2.0.0"\n'
            "parameter_files: [parameters.tsv]\n"
            "condition_files: [conditions.tsv]\n"
            "experiment_files: [experiments.tsv]\n"
            "mapping_files: [mappings.tsv]\n"
            "observable_files: [observables.tsv]\n"
            "measurement_files: [measurements.tsv]\n"
        ),
        "parameters.tsv": (
            "parameterId\tlowerBound\tupperBound\tnominalValue\testimate\n"
            "k_deg\t0.01\t10.0\t0.5\t1\n"
        ),
        "conditions.tsv": "conditionId\ttargetId\ttargetValue\nc1\tk_base\t2.0\n",
        "experiments.tsv": "experimentId\ttime\tconditionId\ne1\t0.0\tc1\n",
        "mappings.tsv": "petabEntityId\tmodelEntityId\npe_scale\tscale_derived\n",
        "observables.tsv": (
            "observableId\tobservableFormula\tnoiseFormula\tnoiseDistribution\n"
            "obs_A\tpe_scale * Atot\tsigma_bngl\tnormal\n"
        ),
        "measurements.tsv": (
            "observableId\texperimentId\ttime\tmeasurement\n"
            f"obs_A\te1\t2.0\t{expected_sim:.12g}\n"
        ),
    }
    res_v2 = petab.evaluate_nll(petab.load_petab_from_strings(files_v2), bngl)
    assert res_v2.residuals[0].simulated == pytest.approx(expected_sim, rel=1e-5)
    assert res_v2.residuals[0].sigma == pytest.approx(expected_sigma, rel=1e-12)
    assert res_v2.chi2 == pytest.approx(0.0, abs=1e-6)

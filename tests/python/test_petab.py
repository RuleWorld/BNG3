"""Tests for native PEtab import and exact NLL benchmark evaluation (#1166)."""

from __future__ import annotations

import math
from pathlib import Path
import pytest

from bionetgen import petab

DECAY_BNGL = """
begin model
begin parameters
  k_deg 0.25
  A0 100.0
end parameters
begin molecule types
  A()
end molecule types
begin seed species
  A() A0
end seed species
begin observables
  Molecules obs_A A()
end observables
begin reaction rules
  A() -> 0 k_deg
end reaction rules
end model
"""

PRODUCTION_DECAY_BNGL = """
begin model
begin parameters
  k_prod 10.0
  k_deg 0.5
end parameters
begin molecule types
  A()
end molecule types
begin seed species
  A() 0.0
end seed species
begin observables
  Molecules obs_A A()
end observables
begin reaction rules
  0 -> A() k_prod
  A() -> 0 k_deg
end reaction rules
end model
"""


def _write_problem(tmp_path: Path, files: dict[str, str]) -> Path:
    for name, content in files.items():
        (tmp_path / name).write_text(content, encoding="utf-8")
    return tmp_path / "problem.yaml"


def test_petab_single_condition_normal_lin_exact_nll(tmp_path: Path):
    k = 0.25
    a0 = 100.0
    sigma = 2.0
    times = [0.0, 1.0, 2.0, 4.0]
    exact = [a0 * math.exp(-k * t) for t in times]
    meas = [exact[0], exact[1] + 1.0, exact[2] - 1.5, exact[3] + 0.5]

    meas_rows = [
        "observableId\tsimulationConditionId\ttime\tmeasurement\tnoiseParameters"
    ]
    for t, m in zip(times, meas):
        meas_rows.append(f"obs_A\tc1\t{t}\t{m:.12g}\t{sigma}")

    yaml_path = _write_problem(
        tmp_path,
        {
            "problem.yaml": (
                "format_version: 1\n"
                "parameter_file: parameters.tsv\n"
                "problems:\n"
                "  - condition_files:\n"
                "      - conditions.tsv\n"
                "    measurement_files:\n"
                "      - measurements.tsv\n"
                "    observable_files:\n"
                "      - observables.tsv\n"
            ),
            "parameters.tsv": (
                "parameterId\tparameterScale\tlowerBound\tupperBound\tnominalValue\testimate\n"
                "k_deg\tlog10\t0.01\t10.0\t0.25\t1\n"
            ),
            "conditions.tsv": "conditionId\tA0\nc1\t100.0\n",
            "observables.tsv": (
                "observableId\tobservableFormula\tobservableTransformation\tnoiseFormula\tnoiseDistribution\n"
                "obs_A\tobs_A\tlin\tnoiseParameter1_obs_A\tnormal\n"
            ),
            "measurements.tsv": "\n".join(meas_rows) + "\n",
        },
    )

    prob = petab.load_petab(yaml_path)
    assert len(prob.parameters) == 1
    assert prob.parameters[0].parameter_scale == "log10"
    assert len(prob.conditions) == 1
    assert len(prob.measurements) == 4

    res = petab.evaluate_nll(prob, DECAY_BNGL)
    expected_nll = sum(
        0.5 * math.log(2.0 * math.pi * sigma**2) + 0.5 * ((y - m) / sigma) ** 2
        for y, m in zip(exact, meas)
    )
    assert res.nll == pytest.approx(expected_nll, rel=1e-5, abs=1e-5)
    assert len(res.residuals) == 4


def test_petab_log_and_laplace_noise_models(tmp_path: Path):
    k = 0.25
    a0 = 100.0
    sigma = 0.1
    t = 2.0
    y = a0 * math.exp(-k * t)
    m = y * 1.05

    for obs_scale, noise_dist in [
        ("log", "normal"),
        ("log10", "normal"),
        ("lin", "laplace"),
        ("log", "laplace"),
        ("log10", "laplace"),
    ]:
        files = {
            "problem.yaml": (
                "format_version: 1\n"
                "parameter_file: parameters.tsv\n"
                "problems:\n"
                "  - condition_files:\n"
                "      - conditions.tsv\n"
                "    measurement_files:\n"
                "      - measurements.tsv\n"
                "    observable_files:\n"
                "      - observables.tsv\n"
            ),
            "parameters.tsv": (
                "parameterId\tparameterScale\tlowerBound\tupperBound\tnominalValue\testimate\n"
                "k_deg\tlin\t0.01\t10.0\t0.25\t1\n"
            ),
            "conditions.tsv": "conditionId\tA0\nc1\t100.0\n",
            "observables.tsv": (
                "observableId\tobservableFormula\tobservableTransformation\tnoiseFormula\tnoiseDistribution\n"
                f"obs_A\tobs_A\t{obs_scale}\t{sigma}\t{noise_dist}\n"
            ),
            "measurements.tsv": (
                "observableId\tsimulationConditionId\ttime\tmeasurement\n"
                f"obs_A\tc1\t{t}\t{m:.12g}\n"
            ),
        }
        prob = petab.load_petab_from_strings(files)
        res = petab.evaluate_nll(prob, DECAY_BNGL)

        if noise_dist == "normal" and obs_scale == "log":
            expected = (
                0.5 * math.log(2.0 * math.pi * sigma**2)
                + math.log(m)
                + 0.5 * ((math.log(y) - math.log(m)) / sigma) ** 2
            )
        elif noise_dist == "normal" and obs_scale == "log10":
            expected = (
                0.5 * math.log(2.0 * math.pi * sigma**2)
                + math.log(m * math.log(10.0))
                + 0.5 * ((math.log10(y) - math.log10(m)) / sigma) ** 2
            )
        elif noise_dist == "laplace" and obs_scale == "lin":
            expected = math.log(2.0 * sigma) + abs(y - m) / sigma
        elif noise_dist == "laplace" and obs_scale == "log":
            expected = (
                math.log(2.0 * sigma * m) + abs(math.log(y) - math.log(m)) / sigma
            )
        else:  # laplace + log10
            expected = (
                math.log(2.0 * sigma * m * math.log(10.0))
                + abs(math.log10(y) - math.log10(m)) / sigma
            )

        assert res.nll == pytest.approx(
            expected, rel=1e-5, abs=1e-5
        ), f"Mismatch for {obs_scale}/{noise_dist}"


def test_petab_multi_condition_and_preequilibration():
    # Pre-equilibration with k_prod=10, k_deg=0.5 -> steady state A* = 20.0
    # Then simulation condition sets k_prod=0.0, k_deg=0.5 -> A(t) = 20 * exp(-0.5*t)
    files = {
        "problem.yaml": (
            "format_version: 1\n"
            "parameter_file: parameters.tsv\n"
            "problems:\n"
            "  - condition_files:\n"
            "      - conditions.tsv\n"
            "    measurement_files:\n"
            "      - measurements.tsv\n"
            "    observable_files:\n"
            "      - observables.tsv\n"
        ),
        "parameters.tsv": (
            "parameterId\tparameterScale\tlowerBound\tupperBound\tnominalValue\testimate\n"
            "k_deg\tlin\t0.01\t10.0\t0.5\t1\n"
        ),
        "conditions.tsv": (
            "conditionId\tk_prod\n" "pre\t10.0\n" "washout\t0.0\n" "boost\t20.0\n"
        ),
        "observables.tsv": (
            "observableId\tobservableFormula\tobservableTransformation\tnoiseFormula\tnoiseDistribution\n"
            "obs_A\tobs_A\tlin\t1.0\tnormal\n"
        ),
        "measurements.tsv": (
            "observableId\tpreequilibrationConditionId\tsimulationConditionId\ttime\tmeasurement\n"
            f"obs_A\tpre\twashout\t2.0\t{20.0 * math.exp(-1.0):.12g}\n"
            f"obs_A\t\tboost\t2.0\t{40.0 * (1.0 - math.exp(-1.0)):.12g}\n"
        ),
    }
    prob = petab.load_petab_from_strings(files)
    res = petab.evaluate_nll(prob, PRODUCTION_DECAY_BNGL)
    # Exact measurements -> squared residual ~ 0, NLL = 2 * 0.5 * log(2*pi*1^2)
    expected = 2.0 * 0.5 * math.log(2.0 * math.pi)
    assert res.nll == pytest.approx(expected, rel=1e-4, abs=1e-4)


def test_petab_rejects_unsupported_extensions():
    bad_version = {
        "problem.yaml": "format_version: 3\nparameter_file: parameters.tsv\n",
        "parameters.tsv": "parameterId\tparameterScale\tlowerBound\tupperBound\tnominalValue\testimate\n",
    }
    with pytest.raises(petab.PEtabUnsupportedError, match="format_version"):
        petab.load_petab_from_strings(bad_version)

    bad_noise = {
        "problem.yaml": (
            "format_version: 1\n"
            "parameter_file: parameters.tsv\n"
            "problems:\n"
            "  - condition_files:\n"
            "      - conditions.tsv\n"
            "    measurement_files:\n"
            "      - measurements.tsv\n"
            "    observable_files:\n"
            "      - observables.tsv\n"
        ),
        "parameters.tsv": "parameterId\tparameterScale\tlowerBound\tupperBound\tnominalValue\testimate\nk_deg\tlin\t0.1\t1\t0.25\t1\n",
        "conditions.tsv": "conditionId\nc1\n",
        "observables.tsv": (
            "observableId\tobservableFormula\tobservableTransformation\tnoiseFormula\tnoiseDistribution\n"
            "obs_A\tobs_A\tlin\t1.0\tpoisson\n"
        ),
        "measurements.tsv": "observableId\tsimulationConditionId\ttime\tmeasurement\nobs_A\tc1\t1.0\t50.0\n",
    }
    with pytest.raises(petab.PEtabUnsupportedError, match="noiseDistribution"):
        petab.load_petab_from_strings(bad_noise)


def test_petab_log10_parameter_override_and_observable_parameters():
    # k_deg = 10^(-0.30103) ~= 0.5, observableFormula = observableParameter1_obs_A * obs_A + observableParameter2_obs_A
    k = 0.5
    scale = 2.0
    offset = 5.0
    t = 2.0
    y = scale * (100.0 * math.exp(-k * t)) + offset

    files = {
        "problem.yaml": (
            "format_version: 1\n"
            "parameter_file: parameters.tsv\n"
            "problems:\n"
            "  - condition_files:\n"
            "      - conditions.tsv\n"
            "    measurement_files:\n"
            "      - measurements.tsv\n"
            "    observable_files:\n"
            "      - observables.tsv\n"
        ),
        "parameters.tsv": (
            "parameterId\tparameterScale\tlowerBound\tupperBound\tnominalValue\testimate\n"
            "k_deg\tlog10\t0.01\t10.0\t0.25\t1\n"
            "scale_p\tlin\t0.1\t10.0\t2.0\t1\n"
        ),
        "conditions.tsv": "conditionId\tA0\nc1\t100.0\n",
        "observables.tsv": (
            "observableId\tobservableFormula\tobservableTransformation\tnoiseFormula\tnoiseDistribution\n"
            "obs_A\tobservableParameter1_obs_A * obs_A + observableParameter2_obs_A\tlin\t1.0\tnormal\n"
        ),
        "measurements.tsv": (
            "observableId\tsimulationConditionId\ttime\tmeasurement\tobservableParameters\n"
            f"obs_A\tc1\t{t}\t{y:.12g}\tscale_p;{offset}\n"
        ),
    }
    prob = petab.load_petab_from_strings(files)
    res = petab.evaluate_nll(
        prob,
        DECAY_BNGL,
        parameter_overrides={"k_deg": math.log10(k)},
        parameters_in_scaled_space=True,
    )
    assert res.chi2 == pytest.approx(0.0, abs=1e-6)
    assert res.nll == pytest.approx(0.5 * math.log(2.0 * math.pi), rel=1e-5)


def test_petab_proportional_noise_power_op_nan_condition_and_prior_guard():
    # Verify noiseFormula referencing observableId (scaled_A), '^' power operator,
    # and NaN condition override (keep baseline value).
    k = 0.25
    t = 1.0
    raw_a = 100.0 * math.exp(-k * t)
    sim_val = (2.0 * raw_a) ** 1.0
    sigma = 0.1 * sim_val + 0.5
    meas = sim_val + sigma

    files = {
        "problem.yaml": (
            "format_version: 1\n"
            "parameter_file: parameters.tsv\n"
            "problems:\n"
            "  - condition_files:\n"
            "      - conditions.tsv\n"
            "    measurement_files:\n"
            "      - measurements.tsv\n"
            "    observable_files:\n"
            "      - observables.tsv\n"
        ),
        "parameters.tsv": (
            "parameterId\tparameterScale\tlowerBound\tupperBound\tnominalValue\testimate\n"
            "k_deg\tlin\t0.01\t10.0\t0.25\t1\n"
            "A0\tlin\t1.0\t500.0\t100.0\t0\n"
        ),
        "conditions.tsv": "conditionId\tA0\nc1\tNaN\n",
        "observables.tsv": (
            "observableId\tobservableFormula\tobservableTransformation\tnoiseFormula\tnoiseDistribution\n"
            "scaled_A\t(2.0 * obs_A)^1\tlin\t0.1 * scaled_A + 0.5\tnormal\n"
        ),
        "measurements.tsv": (
            "observableId\tsimulationConditionId\ttime\tmeasurement\n"
            f"scaled_A\tc1\t{t}\t{meas:.12g}\n"
        ),
    }
    prob = petab.load_petab_from_strings(files)
    res = petab.evaluate_nll(prob, DECAY_BNGL)
    expected_nll = 0.5 * math.log(2.0 * math.pi * sigma * sigma) + 0.5
    assert res.residuals[0].simulated == pytest.approx(sim_val, rel=1e-5)
    assert res.residuals[0].sigma == pytest.approx(sigma, rel=1e-5)
    assert res.nll == pytest.approx(expected_nll, rel=1e-5)

    # Non-uniform prior must raise PEtabUnsupportedError rather than silently omitting prior
    prior_files = dict(files)
    prior_files["parameters.tsv"] = (
        "parameterId\tparameterScale\tlowerBound\tupperBound\tnominalValue\testimate\tobjectivePriorType\tobjectivePriorParameters\n"
        "k_deg\tlin\t0.01\t10.0\t0.25\t1\tnormal\t0.25;0.1\n"
    )
    prob_prior = petab.load_petab_from_strings(prior_files)
    with pytest.raises(petab.PEtabUnsupportedError, match="objectivePriorType"):
        petab.evaluate_nll(prob_prior, DECAY_BNGL)

    # Unknown non-parameter condition override must raise PEtabUnsupportedError
    bad_cond = dict(files)
    bad_cond["conditions.tsv"] = "conditionId\tNotAParam\nc1\t42.0\n"
    prob_bad_cond = petab.load_petab_from_strings(bad_cond)
    with pytest.raises(petab.PEtabUnsupportedError, match="NotAParam"):
        petab.evaluate_nll(prob_bad_cond, DECAY_BNGL)


def test_petab_v2_flat_yaml_long_conditions_and_bngl_model_file(tmp_path: Path):
    # PEtab v2.0.0 flat YAML with BNGL model_files, long-format conditions with expression targetValue
    k_base = 0.25
    k_eff = 2.0 * k_base  # 0.5
    a0 = 80.0
    sigma = 1.5
    times = [0.0, 1.0, 3.0]
    exact = [a0 * math.exp(-k_eff * t) for t in times]
    meas = [exact[0], exact[1] + 0.75, exact[2] - 0.5]

    meas_rows = ["observableId\texperimentId\ttime\tmeasurement\tnoiseParameters"]
    for t, m in zip(times, meas):
        meas_rows.append(f"obs_A\texp1\t{t}\t{m:.12g}\t{sigma}")

    yaml_path = _write_problem(
        tmp_path,
        {
            "decay.bngl": DECAY_BNGL,
            "problem.yaml": (
                'format_version: "2.0.0"\n'
                "model_files:\n"
                "  m_decay:\n"
                "    location: decay.bngl\n"
                "    language: bngl\n"
                "parameter_files:\n"
                "  - parameters.tsv\n"
                "condition_files:\n"
                "  - conditions.tsv\n"
                "experiment_files:\n"
                "  - experiments.tsv\n"
                "observable_files:\n"
                "  - observables.tsv\n"
                "measurement_files:\n"
                "  - measurements.tsv\n"
            ),
            "parameters.tsv": (
                "parameterId\tlowerBound\tupperBound\tnominalValue\testimate\n"
                "k_base\t0.01\t10.0\t0.25\t1\n"
            ),
            "conditions.tsv": (
                "conditionId\ttargetId\ttargetValue\n"
                "c_fast\tA0\t80.0\n"
                "c_fast\tk_deg\t2.0 * k_base\n"
            ),
            "experiments.tsv": (
                "experimentId\ttime\tconditionId\n" "exp1\t0\tc_fast\n"
            ),
            "observables.tsv": (
                "observableId\tobservableFormula\tnoiseFormula\tnoiseDistribution\n"
                "obs_A\tobs_A\tnoiseParameter1_obs_A\tnormal\n"
            ),
            "measurements.tsv": "\n".join(meas_rows) + "\n",
        },
    )

    prob = petab.load_petab(yaml_path)
    assert prob.format_version == "2.0.0"
    assert "m_decay" in prob.models
    assert prob.models["m_decay"].language == "bngl"
    assert "exp1" in prob.experiments

    # Evaluate without explicitly passing bngl_source (auto-resolved from model_files)
    res = petab.evaluate_nll(prob)
    expected_nll = sum(
        0.5 * math.log(2.0 * math.pi * sigma**2) + 0.5 * ((y - m) / sigma) ** 2
        for y, m in zip(exact, meas)
    )
    assert res.nll == pytest.approx(expected_nll, rel=1e-5, abs=1e-5)
    assert len(res.residuals) == 3
    assert res.residuals[0].experiment_id == "exp1"


def test_petab_v2_noise_distributions_log_normal_and_log_laplace():
    k = 0.25
    a0 = 100.0
    sigma = 0.1
    t = 2.0
    y = a0 * math.exp(-k * t)
    m = y * 1.08

    for noise_dist in ("normal", "log-normal", "laplace", "log-laplace"):
        files = {
            "problem.yaml": (
                'format_version: "2.0.0"\n'
                "parameter_files:\n"
                "  - parameters.tsv\n"
                "observable_files:\n"
                "  - observables.tsv\n"
                "measurement_files:\n"
                "  - measurements.tsv\n"
            ),
            "parameters.tsv": (
                "parameterId\tlowerBound\tupperBound\tnominalValue\testimate\n"
                "k_deg\t0.01\t10.0\t0.25\t1\n"
            ),
            "observables.tsv": (
                "observableId\tobservableFormula\tnoiseFormula\tnoiseDistribution\n"
                f"obs_A\tobs_A\t{sigma}\t{noise_dist}\n"
            ),
            "measurements.tsv": (
                "observableId\ttime\tmeasurement\n" f"obs_A\t{t}\t{m:.12g}\n"
            ),
        }
        prob = petab.load_petab_from_strings(files)
        res = petab.evaluate_nll(prob, DECAY_BNGL)

        if noise_dist == "normal":
            expected = (
                0.5 * math.log(2.0 * math.pi * sigma**2) + 0.5 * ((y - m) / sigma) ** 2
            )
        elif noise_dist == "log-normal":
            expected = (
                0.5 * math.log(2.0 * math.pi * sigma**2)
                + math.log(m)
                + 0.5 * ((math.log(y) - math.log(m)) / sigma) ** 2
            )
        elif noise_dist == "laplace":
            expected = math.log(2.0 * sigma) + abs(y - m) / sigma
        else:  # log-laplace
            expected = (
                math.log(2.0 * sigma * m) + abs(math.log(y) - math.log(m)) / sigma
            )

        assert res.nll == pytest.approx(
            expected, rel=1e-5, abs=1e-5
        ), f"Mismatch for v2 noiseDistribution={noise_dist}"


def test_petab_v2_multi_period_experiment_with_preequilibration_and_pulse():
    # Period -inf (pre): k_prod=10, k_deg=0.5 -> steady state A* = 20.0
    # Period t=0 (washout): k_prod=0.0 -> A(t) = 20 * exp(-0.5*t) on [0, 2]
    # Period t=2 (pulse + deg_fast): k_prod=20.0, k_deg=0.5 -> A(t) = 40 + (A(2) - 40)*exp(-0.5*(t-2)) on [2, 4]
    a0 = 20.0
    a1 = 20.0 * math.exp(-0.5 * 1.0)
    a2 = 20.0 * math.exp(-0.5 * 2.0)
    a3 = 40.0 + (a2 - 40.0) * math.exp(-0.5 * 1.0)
    a4 = 40.0 + (a2 - 40.0) * math.exp(-0.5 * 2.0)
    # Baseline (no experimentId): k_prod=10, k_deg=0.5 from A(0)=0 -> A(2) = 20*(1 - exp(-1))
    a_base2 = 20.0 * (1.0 - math.exp(-1.0))

    files = {
        "problem.yaml": (
            'format_version: "2.0.0"\n'
            "parameter_files:\n"
            "  - parameters.tsv\n"
            "condition_files:\n"
            "  - conditions.tsv\n"
            "experiment_files:\n"
            "  - experiments.tsv\n"
            "observable_files:\n"
            "  - observables.tsv\n"
            "measurement_files:\n"
            "  - measurements.tsv\n"
        ),
        "parameters.tsv": (
            "parameterId\tlowerBound\tupperBound\tnominalValue\testimate\n"
            "k_deg\t0.01\t10.0\t0.5\t1\n"
        ),
        "conditions.tsv": (
            "conditionId\ttargetId\ttargetValue\n"
            "pre\tk_prod\t10.0\n"
            "washout\tk_prod\t0.0\n"
            "pulse\tk_prod\t20.0\n"
            "keep_deg\tk_deg\t0.5\n"
        ),
        "experiments.tsv": (
            "experimentId\ttime\tconditionId\n"
            "e_pulse\t-inf\tpre\n"
            "e_pulse\t0\twashout\n"
            "e_pulse\t2.0\tpulse\n"
            "e_pulse\t2.0\tkeep_deg\n"
        ),
        "observables.tsv": (
            "observableId\tobservableFormula\tnoiseFormula\tnoiseDistribution\n"
            "obs_A\tobs_A\t1.0\tnormal\n"
        ),
        "measurements.tsv": (
            "observableId\texperimentId\ttime\tmeasurement\n"
            f"obs_A\te_pulse\t0.0\t{a0:.12g}\n"
            f"obs_A\te_pulse\t1.0\t{a1:.12g}\n"
            f"obs_A\te_pulse\t2.0\t{a2:.12g}\n"
            f"obs_A\te_pulse\t3.0\t{a3:.12g}\n"
            f"obs_A\te_pulse\t4.0\t{a4:.12g}\n"
            f"obs_A\t\t2.0\t{a_base2:.12g}\n"
        ),
    }
    prob = petab.load_petab_from_strings(files)
    res = petab.evaluate_nll(prob, PRODUCTION_DECAY_BNGL)
    assert res.chi2 == pytest.approx(0.0, abs=1e-5)
    expected_nll = 6.0 * 0.5 * math.log(2.0 * math.pi)
    assert res.nll == pytest.approx(expected_nll, rel=1e-4, abs=1e-4)


def test_petab_v2_mapping_table_aliasing():
    # Map PEtab entity IDs to BNGL parameter & observable names
    k = 0.4
    a0 = 50.0
    t = 2.0
    y = 2.0 * a0 * math.exp(-k * t)

    files = {
        "problem.yaml": (
            'format_version: "2.0.0"\n'
            "parameter_files:\n"
            "  - parameters.tsv\n"
            "condition_files:\n"
            "  - conditions.tsv\n"
            "experiment_files:\n"
            "  - experiments.tsv\n"
            "mapping_files:\n"
            "  - mapping.tsv\n"
            "observable_files:\n"
            "  - observables.tsv\n"
            "measurement_files:\n"
            "  - measurements.tsv\n"
        ),
        "mapping.tsv": (
            "petabEntityId\tmodelEntityId\tname\n"
            "rate_decay\tk_deg\tDecay rate\n"
            "init_A\tA0\tInitial A\n"
            "signal_A\tobs_A\tSpecies A observable\n"
            "note_only\t\tAnnotation only\n"
        ),
        "parameters.tsv": (
            "parameterId\tlowerBound\tupperBound\tnominalValue\testimate\n"
            "rate_decay\t0.01\t10.0\t0.4\t1\n"
        ),
        "conditions.tsv": ("conditionId\ttargetId\ttargetValue\n" "c1\tinit_A\t50.0\n"),
        "experiments.tsv": "experimentId\ttime\tconditionId\ne1\t0\tc1\n",
        "observables.tsv": (
            "observableId\tobservableFormula\tnoiseFormula\tnoiseDistribution\n"
            "scaled_A\t2.0 * signal_A\t1.0\tnormal\n"
        ),
        "measurements.tsv": (
            "observableId\texperimentId\ttime\tmeasurement\n"
            f"scaled_A\te1\t{t}\t{y:.12g}\n"
        ),
    }
    prob = petab.load_petab_from_strings(files)
    assert prob.mappings["rate_decay"] == "k_deg"
    assert "note_only" not in prob.mappings

    res = petab.evaluate_nll(prob, DECAY_BNGL)
    assert res.residuals[0].simulated == pytest.approx(y, rel=1e-5)
    assert res.chi2 == pytest.approx(0.0, abs=1e-6)


def test_petab_v2_multi_model_routing():
    # Two models sharing k_deg = 0.5
    t = 2.0
    y_decay = 100.0 * math.exp(-0.5 * t)
    y_prod = 20.0 * (1.0 - math.exp(-0.5 * t))

    files = {
        "problem.yaml": (
            'format_version: "2.0.0"\n'
            "model_files:\n"
            "  m_decay:\n"
            "    location: decay.bngl\n"
            "    language: bngl\n"
            "  m_prod:\n"
            "    location: prod.bngl\n"
            "    language: bngl\n"
            "parameter_files:\n"
            "  - parameters.tsv\n"
            "observable_files:\n"
            "  - observables.tsv\n"
            "measurement_files:\n"
            "  - measurements.tsv\n"
        ),
        "decay.bngl": DECAY_BNGL,
        "prod.bngl": PRODUCTION_DECAY_BNGL,
        "parameters.tsv": (
            "parameterId\tlowerBound\tupperBound\tnominalValue\testimate\n"
            "k_deg\t0.01\t10.0\t0.5\t1\n"
        ),
        "observables.tsv": (
            "observableId\tobservableFormula\tnoiseFormula\tnoiseDistribution\n"
            "obs_A\tobs_A\t1.0\tnormal\n"
        ),
        "measurements.tsv": (
            "observableId\tmodelId\ttime\tmeasurement\n"
            f"obs_A\tm_decay\t{t}\t{y_decay:.12g}\n"
            f"obs_A\tm_prod\t{t}\t{y_prod:.12g}\n"
        ),
    }
    prob = petab.load_petab_from_strings(files)
    res = petab.evaluate_nll(prob)
    assert len(res.residuals) == 2
    assert res.chi2 == pytest.approx(0.0, abs=1e-5)


def test_petab_v2_strict_validation_and_unsupported_guards():
    base_v2 = {
        "problem.yaml": (
            'format_version: "2.0.0"\n'
            "parameter_files:\n"
            "  - parameters.tsv\n"
            "observable_files:\n"
            "  - observables.tsv\n"
            "measurement_files:\n"
            "  - measurements.tsv\n"
        ),
        "parameters.tsv": (
            "parameterId\tlowerBound\tupperBound\tnominalValue\testimate\n"
            "k_deg\t0.01\t10.0\t0.25\t1\n"
        ),
        "observables.tsv": (
            "observableId\tobservableFormula\tnoiseFormula\tnoiseDistribution\n"
            "obs_A\tobs_A\t1.0\tnormal\n"
        ),
        "measurements.tsv": "observableId\ttime\tmeasurement\nobs_A\t1.0\t50.0\n",
    }

    # Non-uniform priorDistribution in v2 must raise PEtabUnsupportedError
    prior_v2 = dict(base_v2)
    prior_v2["parameters.tsv"] = (
        "parameterId\tlowerBound\tupperBound\tnominalValue\testimate\tpriorDistribution\tpriorParameters\n"
        "k_deg\t0.01\t10.0\t0.25\t1\tnormal\t0.25;0.1\n"
    )
    prob_prior = petab.load_petab_from_strings(prior_v2)
    with pytest.raises(petab.PEtabUnsupportedError, match="prior"):
        petab.evaluate_nll(prob_prior, DECAY_BNGL)

    # Non-lin parameterScale in v2 is disallowed (parameterScale was removed in v2)
    scale_v2 = dict(base_v2)
    scale_v2["parameters.tsv"] = (
        "parameterId\tparameterScale\tlowerBound\tupperBound\tnominalValue\testimate\n"
        "k_deg\tlog10\t0.01\t10.0\t0.25\t1\n"
    )
    with pytest.raises(petab.PEtabUnsupportedError, match="parameterScale"):
        petab.load_petab_from_strings(scale_v2)

    # SBML model_files without explicit BNGL source raises PEtabUnsupportedError
    sbml_v2 = dict(base_v2)
    sbml_v2["problem.yaml"] = (
        'format_version: "2.0.0"\n'
        "model_files:\n"
        "  m_sbml:\n"
        "    location: model.xml\n"
        "    language: sbml\n"
        "parameter_files:\n"
        "  - parameters.tsv\n"
        "observable_files:\n"
        "  - observables.tsv\n"
        "measurement_files:\n"
        "  - measurements.tsv\n"
    )
    sbml_v2["model.xml"] = "<sbml/>"
    prob_sbml = petab.load_petab_from_strings(sbml_v2)
    with pytest.raises(petab.PEtabUnsupportedError, match="language"):
        petab.evaluate_nll(prob_sbml)

    # Wide-format conditions.tsv missing targetId in v2 must raise PEtabError
    bad_cond_v2 = dict(base_v2)
    bad_cond_v2["problem.yaml"] = (
        'format_version: "2.0.0"\n'
        "parameter_files:\n"
        "  - parameters.tsv\n"
        "condition_files:\n"
        "  - conditions.tsv\n"
        "observable_files:\n"
        "  - observables.tsv\n"
        "measurement_files:\n"
        "  - measurements.tsv\n"
    )
    bad_cond_v2["conditions.tsv"] = "conditionId\tA0\nc1\t100.0\n"
    with pytest.raises(petab.PEtabError, match="targetId"):
        petab.load_petab_from_strings(bad_cond_v2)

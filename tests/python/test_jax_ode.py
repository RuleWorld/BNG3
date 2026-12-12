"""Numerical contracts for the optional JAX ODE backend."""

import os
import sys
from pathlib import Path

# On Darwin (macOS), the experimental jax-metal plugin is incompatible with
# recent StableHLO bytecode (error code 22). Default to CPU unless explicitly overridden.
if (
    sys.platform == "darwin"
    and "JAX_PLATFORMS" not in os.environ
    and "JAX_PLATFORM_NAME" not in os.environ
):
    os.environ["JAX_PLATFORMS"] = "cpu"

import numpy as np
import pytest

jax = pytest.importorskip("jax")
pytest.importorskip("jaxlib")

from bionetgen import _bionetgen_cpp as cpp
from bionetgen import jax_ode
from bionetgen.model import BioNetGenModel


def _model(rule, seeds="A() 20\nB() 0", extra="", rate="0.2"):
    return cpp.parse_string(f"""begin model
begin parameters
k {rate}
end parameters
begin molecule types
A()
B()
end molecule types
begin seed species
{seeds}
end seed species
{extra}
begin reaction rules
{rule}
end reaction rules
end model
""")


@pytest.mark.parametrize("seeds,state", [("A() 3", [3.0]), ("", [])])
def test_no_reaction_network_has_zero_rhs_and_constant_trajectory(seeds, state):
    model = _model("", seeds=seeds)
    network = cpp.generate_network(model)
    assert network.num_reactions == 0
    assert network.num_species == len(state)

    rhs = jax_ode.compile_rhs(model)
    np.testing.assert_array_equal(
        rhs(0.0, jax.numpy.asarray(state)), np.zeros(len(state))
    )
    result = jax_ode.simulate_jax_ode(model, t_end=1.0, n_steps=4)
    np.testing.assert_array_equal(result["concentrations"], np.tile(state, (5, 1)))


def test_rate_overflowing_jax_state_dtype_is_rejected():
    model = _model("A() -> B() k", rate="1e50")
    rhs = jax_ode.compile_rhs
    if jax.config.read("jax_enable_x64"):
        derivative = rhs(model)(0.0, jax.numpy.array([20.0, 0.0]))
        assert np.isfinite(np.asarray(derivative)).all()
    else:
        with pytest.raises(ValueError, match="rate constants.*JAX.*dtype range"):
            rhs(model)


def test_rate_underflowing_jax_state_dtype_is_rejected():
    model = _model("A() -> B() k", rate="1e-50")
    if jax.config.read("jax_enable_x64"):
        actual = np.asarray(
            jax_ode.compile_rhs(model)(0.0, jax.numpy.array([20.0, 0.0]))
        )
        np.testing.assert_allclose(actual, [-2e-49, 2e-49], rtol=1e-12, atol=0)
    else:
        with pytest.raises(ValueError, match="rate constants.*JAX.*dtype range"):
            jax_ode.compile_rhs(model)


@pytest.mark.parametrize(
    "rule,seeds,state,expected",
    [
        ("A() -> B() k", "A() 20\nB() 0", [20.0, 0.0], [-4.0, 4.0]),
        # The compiled coefficient includes the identical-reactant factor 1/2.
        ("A() + A() -> B() k", "A() 20\nB() 0", [20.0, 0.0], [-80.0, 40.0]),
        ("A() -> B() k TotalRate", "A() 20\nB() 0", [20.0, 0.0], [-4.0, 4.0]),
        ("A() -> B() k", "$A() 20\nB() 0", [20.0, 0.0], [0.0, 4.0]),
        ("0 -> A() k", "A() 0\nB() 0", [0.0, 0.0], [0.2, 0.0]),
        ("A() -> 0 k", "A() 20\nB() 0", [-2.0, 0.0], [0.4, 0.0]),
    ],
)
def test_rhs_matches_analytic_and_native(rule, seeds, state, expected):
    model = _model(rule, seeds)
    network = cpp.generate_network(model)
    rhs = jax_ode.compile_rhs(model)
    actual = np.asarray(rhs(0.0, jax.numpy.asarray(state)))
    np.testing.assert_allclose(actual, expected, rtol=1e-6, atol=1e-6)
    native = cpp._validation_ode_rhs(model, network, 0.0, state)
    np.testing.assert_allclose(actual, native, rtol=1e-6, atol=1e-6)


def test_absolute_flux_metadata_omits_reactant_population_factor():
    model = cpp.parse_string("""setOption("BNG3AbsoluteFluxRules", "r")
begin model
begin parameters
k 0.2
end parameters
begin molecule types
A()
B()
end molecule types
begin seed species
A() 20
B() 0
end seed species
begin reaction rules
r: A() -> B() k TotalRate
end reaction rules
end model""")
    network = cpp.generate_network(model)
    actual = np.asarray(jax_ode.compile_rhs(model)(0.0, jax.numpy.asarray([20.0, 0.0])))
    np.testing.assert_allclose(actual, [-0.2, 0.2], rtol=1e-6, atol=1e-6)
    native = cpp._validation_ode_rhs(model, network, 0.0, [20.0, 0.0])
    np.testing.assert_allclose(actual, native, rtol=1e-6, atol=1e-6)


def test_generated_species_and_trajectory_match_analytic_and_native():
    path = Path(__file__).resolve().parents[2] / "models" / "isomerization.bngl"
    model = cpp.parse_file(str(path))
    network = cpp.generate_network(model)
    assert network.num_species == 2  # one seed species; the other is generated
    result = jax_ode.simulate_jax_ode(model, t_end=10.0, n_steps=100)
    time = result["time"]
    concentrations = result["concentrations"]
    assert time.shape == (101,)
    assert concentrations.shape == (101, 2)
    b = (20.0 / 6.0) * (1.0 - np.exp(-1.2 * time))
    np.testing.assert_allclose(concentrations[:, 0], 20.0 - b, rtol=1e-5, atol=1e-5)
    np.testing.assert_allclose(concentrations[:, 1], b, rtol=1e-5, atol=1e-5)
    np.testing.assert_allclose(concentrations.sum(axis=1), 20.0, atol=1e-4)
    native = cpp.simulate_ode(model, network, t_end=10.0, n_steps=100)
    np.testing.assert_allclose(time, native["time"], rtol=1e-6, atol=1e-6)
    np.testing.assert_allclose(
        concentrations, native["concentrations"], rtol=1e-5, atol=1e-5
    )


def test_public_model_wrapper():
    model = BioNetGenModel(_model("A() -> B() k"))
    rhs = jax_ode.compile_rhs(model)
    np.testing.assert_allclose(rhs(0.0, jax.numpy.array([20.0, 0.0])), [-4.0, 4.0])


@pytest.mark.parametrize(
    ("enable_x64", "dividend", "divisor"),
    [
        (False, 134_213_656, 5),
        (False, 134_213_648, 3),
        (True, 72_057_594_037_927_616, 5),
        (True, 72_057_594_037_917_968, 3),
        (True, 72_057_594_037_917_968, -3),
        (True, 18_000_000_000_000_002, 3),
    ],
)
def test_runtime_quotient_rounds_exact_truncated_integer(enable_x64, dividend, divisor):
    # Form the exact integer before casting to the runtime precision. A
    # runtime-fed observable keeps quotient out of the constant evaluator.
    dtype = np.float64 if enable_x64 else np.float32
    truncated = dividend // abs(divisor) * (1 if divisor > 0 else -1)
    expected = float(dtype(truncated))
    extra = (
        "begin observables\nMolecules count A()\nend observables\n"
        f"begin functions\nf() 8 + (quotient(count,{divisor}) - ({expected:.0f}))"
        "\nend functions"
    )
    with jax.enable_x64(enable_x64):
        rhs = jax_ode.compile_rhs(_model("0 -> B() f()", extra=extra))
        state = jax.numpy.asarray([dividend, 0], dtype=dtype)
        np.testing.assert_array_equal(jax.jit(rhs)(0.0, state), [0.0, 8.0])


def test_jax_ode_functional_rates_supported():
    rule = "A() -> B() f()"
    extra = "begin observables\nMolecules count A()\nend observables\nbegin functions\nf() k*count\nend functions"
    model = _model(rule, extra=extra)
    rhs = jax_ode.compile_rhs(model)
    # k=0.2, count=10 -> f=2.0 -> flux = 2.0 * 10 = 20.0
    np.testing.assert_allclose(rhs(0.0, jax.numpy.array([10.0, 0.0])), [-20.0, 20.0])
    res = jax_ode.simulate_jax_ode(model, t_end=1.0, n_steps=100)
    # Analytic: A(t) = A0 / (1 + k*A0*t) = 20 / (1 + 0.2*20*1) = 20 / 5 = 4.0
    np.testing.assert_allclose(res["concentrations"][-1, 0], 4.0, rtol=1e-3)


def test_solver_method_is_not_silently_ignored():
    with pytest.raises(ValueError, match="method"):
        jax_ode.simulate_jax_ode(_model("A() -> B() k"), t_end=1.0, method="cvode")


@pytest.mark.parametrize(
    "t_end,n_steps", [(0.0, 1), (-1.0, 1), (float("nan"), 1), (1.0, 0)]
)
def test_invalid_time_grid_rejected(t_end, n_steps):
    with pytest.raises(ValueError):
        jax_ode.simulate_jax_ode(_model("A() -> B() k"), t_end=t_end, n_steps=n_steps)


def test_noninteger_step_count_rejected():
    with pytest.raises(TypeError, match="n_steps"):
        jax_ode.simulate_jax_ode(_model("A() -> B() k"), t_end=1.0, n_steps=1.5)


def test_jax_ode_differentiation_rate_constants():
    """Verify automatic differentiation of trajectory w.r.t. rate constants."""
    model = _model("A() -> B() k", seeds="A() 20\nB() 0", rate="0.5")

    def loss(k_val):
        res = jax_ode.simulate_jax_ode(
            model,
            t_end=1.0,
            n_steps=100,
            rate_constants=jax.numpy.atleast_1d(k_val),
            return_jax=True,
        )
        # Final B concentration: B(t) = 20 * (1 - exp(-k * t))
        return res["concentrations"][-1, 1]

    grad_fn = jax.grad(loss)
    k_test = 0.5
    computed_grad = float(grad_fn(k_test))
    # Analytical derivative: dB/dk = 20 * t * exp(-k * t) at t=1.0
    expected_grad = 20.0 * 1.0 * np.exp(-k_test * 1.0)
    np.testing.assert_allclose(computed_grad, expected_grad, rtol=1e-3, atol=1e-3)


def test_jax_ode_differentiation_initial_state():
    """Verify automatic differentiation of trajectory w.r.t. initial state."""
    model = _model("A() -> B() k", seeds="A() 20\nB() 0", rate="0.3")

    def loss(y0):
        res = jax_ode.simulate_jax_ode(
            model,
            t_end=2.0,
            n_steps=100,
            initial_state=y0,
            return_jax=True,
        )
        return res["concentrations"][-1, 1]

    grad_fn = jax.grad(loss)
    y0_init = jax.numpy.array([20.0, 5.0])
    computed_grad = np.asarray(grad_fn(y0_init))

    # Analytical: B(t) = A0 * (1 - exp(-k*t)) + B0
    # dB/dA0 = 1 - exp(-k*t)
    # dB/dB0 = 1.0
    expected_grad = np.array([1.0 - np.exp(-0.3 * 2.0), 1.0])
    np.testing.assert_allclose(computed_grad, expected_grad, rtol=1e-3, atol=1e-3)


def test_jax_ode_custom_rate_constants_and_state():
    """Verify simulation with custom overridden rate constants and initial state."""
    model = _model("A() -> B() k", seeds="A() 20\nB() 0", rate="0.1")
    res = jax_ode.simulate_jax_ode(
        model,
        t_end=5.0,
        n_steps=50,
        initial_state=np.array([10.0, 0.0]),
        rate_constants=np.array([0.4]),
    )
    time = res["time"]
    conc = res["concentrations"]
    expected_b = 10.0 * (1.0 - np.exp(-0.4 * time))
    np.testing.assert_allclose(conc[:, 1], expected_b, rtol=1e-4, atol=1e-4)
    np.testing.assert_allclose(conc[:, 0] + conc[:, 1], 10.0, atol=1e-4)


@pytest.mark.parametrize(
    "t_start,t_end", [(-1.0, 5.0), (5.0, 5.0), (6.0, 5.0), (float("nan"), 5.0)]
)
def test_invalid_t_start_rejected(t_start, t_end):
    model = _model("A() -> B() k")
    with pytest.raises(ValueError):
        jax_ode.simulate_jax_ode(model, t_end=t_end, t_start=t_start, n_steps=10)


def test_jax_ode_nonzero_t_start_trajectory():
    """Verify integration starting from t_start > 0 matches analytical law."""
    model = _model("A() -> B() k", seeds="A() 10\nB() 5", rate="0.3")
    t_start = 2.0
    t_end = 6.0
    n_steps = 40
    res = jax_ode.simulate_jax_ode(model, t_end=t_end, t_start=t_start, n_steps=n_steps)
    time = res["time"]
    assert time[0] == t_start
    assert time[-1] == t_end
    assert len(time) == n_steps + 1
    # Analytical: A(t) = A(t_start) * exp(-k * (t - t_start))
    # B(t) = B(t_start) + A(t_start) * (1 - exp(-k * (t - t_start)))
    dt = time - t_start
    expected_a = 10.0 * np.exp(-0.3 * dt)
    expected_b = 5.0 + 10.0 * (1.0 - np.exp(-0.3 * dt))
    conc = res["concentrations"]
    np.testing.assert_allclose(conc[:, 0], expected_a, rtol=1e-5, atol=1e-5)
    np.testing.assert_allclose(conc[:, 1], expected_b, rtol=1e-5, atol=1e-5)
    np.testing.assert_allclose(conc[:, 0] + conc[:, 1], 15.0, atol=1e-5)


def test_jax_ode_continuation_protocol():
    """Verify piecewise continuation trajectory matches continuous single run."""
    model = _model("A() -> B() k", seeds="A() 25\nB() 0", rate="0.25")
    # Single continuous run from 0 to 5.0 (100 steps, dt = 0.05)
    res_full = jax_ode.simulate_jax_ode(model, t_end=5.0, t_start=0.0, n_steps=100)

    # Phase 1: 0 to 2.0 (40 steps, dt = 0.05)
    res_phase1 = jax_ode.simulate_jax_ode(model, t_end=2.0, t_start=0.0, n_steps=40)
    # Phase 2: 2.0 to 5.0 (60 steps, dt = 0.05), starting from Phase 1 final state
    res_phase2 = jax_ode.simulate_jax_ode(
        model,
        t_end=5.0,
        t_start=2.0,
        n_steps=60,
        initial_state=res_phase1["concentrations"][-1],
    )

    # Verify Phase 1 matches first 41 points of continuous run
    np.testing.assert_allclose(
        res_phase1["concentrations"],
        res_full["concentrations"][:41],
        rtol=1e-6,
        atol=1e-6,
    )
    # Verify Phase 2 matches points 40..100 of continuous run
    np.testing.assert_allclose(
        res_phase2["concentrations"],
        res_full["concentrations"][40:],
        rtol=1e-6,
        atol=1e-6,
    )


def test_jax_ode_continuation_with_rate_parameter_intervention():
    """Verify continuation under an intervention/rate change matches piecewise law."""
    model = _model("A() -> B() k", seeds="A() 20\nB() 0", rate="0.1")
    # Phase 1: k = 0.1 for t in [0.0, 2.0]
    res1 = jax_ode.simulate_jax_ode(
        model, t_end=2.0, t_start=0.0, n_steps=40, rate_constants=np.array([0.1])
    )
    # Phase 2: rate jumped to k = 0.5 for t in [2.0, 4.0]
    res2 = jax_ode.simulate_jax_ode(
        model,
        t_end=4.0,
        t_start=2.0,
        n_steps=40,
        initial_state=res1["concentrations"][-1],
        rate_constants=np.array([0.5]),
    )
    # Analytical piecewise solution
    t1 = res1["time"]
    t2 = res2["time"]
    a_phase1_expected = 20.0 * np.exp(-0.1 * t1)
    a2_init = 20.0 * np.exp(-0.1 * 2.0)
    a_phase2_expected = a2_init * np.exp(-0.5 * (t2 - 2.0))

    np.testing.assert_allclose(
        res1["concentrations"][:, 0], a_phase1_expected, rtol=1e-5, atol=1e-5
    )
    np.testing.assert_allclose(
        res2["concentrations"][:, 0], a_phase2_expected, rtol=1e-5, atol=1e-5
    )


@pytest.mark.parametrize(
    "inactive,active_slope",
    [("ln(k)", 0.5), ("1/k", -0.25), ("sqrt(k)", 0.5 / np.sqrt(2))],
)
def test_conditional_rate_masks_inactive_singular_gradients(inactive, active_slope):
    model = _model(
        "0 -> A() f()",
        seeds="A() 0",
        rate="0",
        extra=f"begin functions\nf() = if(k>1,{inactive},2+k)\nend functions",
    )
    jnp = jax.numpy

    def endpoint(k):
        result = jax_ode.simulate_jax_ode(
            model,
            t_end=1,
            n_steps=8,
            parameters=jnp.atleast_1d(k),
            return_jax=True,
        )
        return result["concentrations"][-1, 0]

    value, grad = jax.value_and_grad(endpoint)(0.0)
    assert float(value) == pytest.approx(2.0)
    assert float(grad) == pytest.approx(1.0)
    assert float(jax.jvp(endpoint, (0.0,), (1.0,))[1]) == pytest.approx(1.0)
    for k, expected in [(0.0, 1.0), (2.0, active_slope)]:
        assert float(jax.jit(jax.grad(endpoint))(k)) == pytest.approx(expected)
    batched_grad = jax.grad(lambda ks: jax.vmap(endpoint)(ks).sum())
    np.testing.assert_allclose(
        batched_grad(jnp.array([0.0, 2.0])), [1, active_slope], rtol=1e-6
    )


def test_conditional_rate_normalizes_boolean_and_numeric_branch_types():
    model = _model("0 -> A() if(k, k>0, 2)", seeds="A() 0", rate="1")
    rhs = jax_ode.compile_rhs(model)
    np.testing.assert_array_equal(rhs(0.0, jax.numpy.array([0.0])), [1.0])


@pytest.mark.parametrize("override", ["parameters", "rate_constants"])
@pytest.mark.parametrize("values", [[0.2], [0.2, 0.9, 1], [[0.2, 0.9]], 0.2])
def test_jax_ode_checks_override_vector_shape(override, values):
    model = cpp.parse_string("""begin model
begin parameters
kx 0.1
ky 0.9
end parameters
begin molecule types
A()
B()
end molecule types
begin seed species
A() 1
B() 1
end seed species
begin reaction rules
A() -> 0 kx
B() -> 0 ky
end reaction rules
end model
""")
    rhs = jax_ode.compile_rhs(model, parameters={"kx": 0.2})
    np.testing.assert_allclose(rhs(0.0, jax.numpy.ones(2)), [-0.2, -0.9])
    with pytest.raises(ValueError, match=rf"{override} must have shape"):
        jax_ode.compile_rhs(model, **{override: values})


@pytest.mark.parametrize("rule", ["A() -> B() k", "A() -> B() k*(1+time())"])
def test_jax_ode_checks_concrete_rate_override_dtype(rule):
    model = _model(rule, seeds="A() 1e30\nB() 0")
    n = np.finfo(np.asarray(jax.numpy.asarray(0.0)).dtype)
    for nonrepresentable in (float(n.tiny) / 100, np.inf, np.nan):
        with pytest.raises(ValueError, match="rate_constants"):
            jax_ode.compile_rhs(model, rate_constants=[nonrepresentable])


def test_jax_ode_checks_concrete_parameter_and_initial_state_override_dtype():
    model = _model("A() -> B() k")
    for parameters in ({"k": np.inf}, [np.inf]):
        with pytest.raises(ValueError, match="finite parameter"):
            jax_ode.compile_rhs(model, parameters=parameters)
    with pytest.raises(ValueError, match="finite initial_state"):
        jax_ode.simulate_jax_ode(model, t_end=1, initial_state=[20.0, np.inf])
    with pytest.raises(ValueError, match="initial_state must have shape"):
        jax_ode.simulate_jax_ode(model, t_end=1, initial_state=[20.0])

"""Regression tests for Domain 8 audit findings (PY-1 through PY-10)."""

from __future__ import annotations

import base64
import contextlib
import math
import re

import numpy as np
import pytest

import bionetgen
from bionetgen import _bionetgen_cpp as cpp


@contextlib.contextmanager
def _jax_x64(jax):
    prev = jax.config.jax_enable_x64
    jax.config.update("jax_enable_x64", True)
    try:
        yield
    finally:
        jax.config.update("jax_enable_x64", prev)


# ---------------------------------------------------------------------------
# PY-1: Compound unit-declared seed expressions in JAX ODE
# ---------------------------------------------------------------------------


def test_py1_unit_declared_compound_seed_scales_and_volume_gradient():
    jax = pytest.importorskip("jax")
    from bionetgen.jax_ode import simulate_jax_ode

    bngl = """setOption("NumberPerQuantityUnit", 1000.0)
begin model
begin units
  substanceUnits = molecule
  volumeUnits = L
  timeUnits = s
end units
begin parameters
  V1 2.0 [L]
  k 1.0 [1/s]
  A0 1.0 [M]
end parameters
begin compartments
  c1 3 V1
end compartments
begin molecule types
  A()
  B()
end molecule types
begin seed species
  @c1:A() 2*A0 [M]
end seed species
begin observables
  Molecules A_obs A()
  Molecules B_obs B()
end observables
begin reaction rules
  R1: @c1:A() -> @c1:B() k
end reaction rules
end model
"""
    model = bionetgen.BioNetGenModel(cpp.parse_string(bngl))

    with _jax_x64(jax):
        base = simulate_jax_ode(model, t_end=1.0, n_steps=50)
        override = simulate_jax_ode(
            model, t_end=1.0, n_steps=50, parameters={"A0": 1.0, "V1": 2.0}
        )
        cpp_res = model.simulate(method="ode", t_end=1.0, n_steps=50)

        # Initial count = 2 * 1.0 [M] * 2.0 [L] * 1000 [molecules/mol] = 4000
        np.testing.assert_allclose(base["concentrations"][0], [4000.0, 0.0], rtol=1e-12)
        np.testing.assert_allclose(
            override["concentrations"][0], [4000.0, 0.0], rtol=1e-12
        )
        np.testing.assert_allclose(
            override["concentrations"][-1, 0],
            cpp_res.observables["A_obs"][-1],
            rtol=1e-5,
        )

        # Differentiate final A(t=1) = (2 * A0 * 1000 * V1) * exp(-k * t) wrt V1 and A0
        def final_a_wrt_v1(v1):
            return simulate_jax_ode(
                model, t_end=1.0, n_steps=50, parameters={"V1": v1}, return_jax=True
            )["concentrations"][-1, 0]

        def final_a_wrt_a0(a0):
            return simulate_jax_ode(
                model, t_end=1.0, n_steps=50, parameters={"A0": a0}, return_jax=True
            )["concentrations"][-1, 0]

        grad_v1 = float(jax.grad(final_a_wrt_v1)(2.0))
        grad_a0 = float(jax.grad(final_a_wrt_a0)(1.0))
        assert np.isfinite(grad_v1)
        assert np.isfinite(grad_a0)
        assert grad_v1 == pytest.approx(2000.0 * math.exp(-1.0), rel=1e-4)
        assert grad_a0 == pytest.approx(4000.0 * math.exp(-1.0), rel=1e-4)


def test_py1_eval_snapshot_expr_f64_supports_all_ops_and_builtins():
    from bionetgen.jax_ode import _eval_snapshot_expr_f64

    params = {0: 4.0, 1: 2.0}
    fns = {
        0: {
            "arguments": ["x"],
            "expression": {
                "kind": "binary",
                "operator": "add",
                "arguments": [
                    {"kind": "local_ref", "name": "x"},
                    {"kind": "number", "value": 1.0},
                ],
            },
        }
    }
    expr = {
        "kind": "binary",
        "operator": "divide",
        "arguments": [
            {
                "kind": "binary",
                "operator": "multiply",
                "arguments": [
                    {
                        "kind": "builtin_call",
                        "builtin": "sqrt",
                        "arguments": [
                            {"kind": "parameter_ref", "symbol": {"index": 0}}
                        ],
                    },
                    {
                        "kind": "function_ref",
                        "symbol": {"index": 0},
                        "arguments": [
                            {"kind": "parameter_ref", "symbol": {"index": 1}}
                        ],
                    },
                ],
            },
            {
                "kind": "unary",
                "operator": "plus",
                "arguments": [
                    {
                        "kind": "binary",
                        "operator": "power",
                        "arguments": [
                            {"kind": "number", "value": 2.0},
                            {"kind": "number", "value": 1.0},
                        ],
                    }
                ],
            },
        ],
    }
    # (sqrt(4) * (2 + 1)) / (+(2^1)) = (2 * 3) / 2 = 3.0
    assert _eval_snapshot_expr_f64(expr, params, fns) == pytest.approx(3.0)


# ---------------------------------------------------------------------------
# PY-2: Tight-binding MM at Km == 0 and NaN-free jax.grad
# ---------------------------------------------------------------------------


def test_py2_mm_tight_binding_km_zero_and_grad():
    jax = pytest.importorskip("jax")
    from bionetgen.jax_ode import simulate_jax_ode

    bngl = """begin model
begin parameters
  kcat 2.0
  Km 0.0
  S0 5.0
  E0 2.0
end parameters
begin molecule types
  S()
  E()
  P()
end molecule types
begin seed species
  S() S0
  E() E0
end seed species
begin observables
  Molecules S_obs S()
  Molecules P_obs P()
end observables
begin reaction rules
  R1: S() + E() -> P() + E() MM(kcat, Km)
end reaction rules
end model
"""
    model = bionetgen.BioNetGenModel(cpp.parse_string(bngl))
    cpp_res = model.simulate(method="ode", t_end=1.0, n_steps=50)

    with _jax_x64(jax):
        jax_res = simulate_jax_ode(model, t_end=1.0, n_steps=200)

        # Analytic tight-binding limit (Km=0):
        # S(t) drops linearly at rate kcat*E0=4 until S=E0=2 at t*=0.75,
        # then decays exponentially dS/dt = -kcat*S -> S(1) = 2 * exp(-0.5)
        analytic_s1 = 2.0 * math.exp(-0.5)
        assert cpp_res.observables["S_obs"][-1] == pytest.approx(analytic_s1, rel=1e-4)
        assert jax_res["concentrations"][-1, 0] == pytest.approx(analytic_s1, rel=1e-3)
        assert jax_res["concentrations"][-1, 0] == pytest.approx(
            cpp_res.observables["S_obs"][-1], rel=1e-3
        )

        # Analytic dS(1)/dkcat = -2 * exp(-0.5)
        def s_final(kcat_val):
            return simulate_jax_ode(
                model,
                t_end=1.0,
                n_steps=200,
                parameters={"kcat": kcat_val},
                return_jax=True,
            )["concentrations"][-1, 0]

        grad_kcat = float(jax.grad(s_final)(2.0))
        assert np.isfinite(grad_kcat)
        assert grad_kcat == pytest.approx(-analytic_s1, rel=2e-2)

        # Km > 0 forward parity and finite-difference-verified gradient
        def s_final_km_pos(kcat_val, km_val):
            return simulate_jax_ode(
                model,
                t_end=1.0,
                n_steps=200,
                parameters={"kcat": kcat_val, "Km": km_val},
                return_jax=True,
            )["concentrations"][-1, 0]

        g_kcat_pos, g_km_pos = jax.grad(s_final_km_pos, argnums=(0, 1))(2.0, 1.5)
        assert np.isfinite(float(g_kcat_pos))
        assert np.isfinite(float(g_km_pos))
        eps = 1e-5
        fd_kcat = (
            float(s_final_km_pos(2.0 + eps, 1.5))
            - float(s_final_km_pos(2.0 - eps, 1.5))
        ) / (2 * eps)
        fd_km = (
            float(s_final_km_pos(2.0, 1.5 + eps))
            - float(s_final_km_pos(2.0, 1.5 - eps))
        ) / (2 * eps)
        assert float(g_kcat_pos) == pytest.approx(fd_kcat, rel=1e-3)
        assert float(g_km_pos) == pytest.approx(fd_km, rel=1e-3)


def test_py2_mm_4arg_and_3arg_zero_denominator_grad_is_finite():
    jax = pytest.importorskip("jax")
    jnp = jax.numpy
    from bionetgen.jax_ode import _eval_mm_tight_binding, _safe_div_jax

    with _jax_x64(jax):
        # 4-arg tight binding at Km=0 across St > Et, St == Et, St < Et, and St == Et == 0
        for st, et in [(5.0, 2.0), (2.0, 2.0), (1.0, 2.0), (0.0, 0.0)]:

            def fn(kc, km, s, e):
                return _eval_mm_tight_binding(kc, km, s, e, jnp.float64)

            val = float(fn(2.0, 0.0, st, et))
            assert val == pytest.approx(2.0 * min(st, et))
            grads = jax.grad(fn, argnums=(0, 1, 2, 3))(2.0, 0.0, st, et)
            assert all(np.isfinite(float(g)) for g in grads)

        # 3-arg / 2-arg safe division at Km == 0 and S == 0 must not yield NaN gradients
        def mm_simple(vmax, km, s):
            return _safe_div_jax(vmax * s, km + s, jnp.float64)

        assert float(mm_simple(2.0, 0.0, 0.0)) == 0.0
        grads_zero = jax.grad(mm_simple, argnums=(0, 1, 2))(2.0, 0.0, 0.0)
        assert all(np.isfinite(float(g)) for g in grads_zero)


# ---------------------------------------------------------------------------
# PY-3: Seed species editing on compartmentalized $ and suffix @comp seeds
# ---------------------------------------------------------------------------


def test_py3_seed_species_edits_preserve_constant_and_handle_suffix_compartments(
    tmp_path,
):
    bngl = """begin model
begin parameters
  k 0.5
end parameters
begin compartments
  c1 3 1.0
  c2 3 2.0
end compartments
begin molecule types
  A()
  B()
  C()
end molecule types
begin seed species
  B()@c1 20
  $C()@c1 30
end seed species
begin observables
  Molecules A_c1 @c1:A()
  Molecules A_c2 @c2:A()
  Molecules B_c1 @c1:B()
  Molecules B_c2 @c2:B()
  Molecules C_c2 @c2:C()
end observables
begin reaction rules
  R1: @c1:A() -> @c1:B() k
  R2: @c2:A() -> @c2:B() k
  R3: @c2:C() -> @c2:B() k
end reaction rules
end model
"""
    path = tmp_path / "comp_seeds.bngl"
    path.write_text(bngl, encoding="utf-8")
    m = bionetgen.load(path)

    # Add compartmentalized constant seed, edit amount, move compartment, then remove
    m.add_seed_species("A()", 10, compartment="c1", constant=True)
    m.set_seed_species_amount("A()", 25, compartment="c1")
    res1 = m.simulate(method="ode", t_end=2.0, n_steps=10)
    # A() in c1 must stay constant at 25 because $ was preserved
    assert res1.observables["A_c1"][0] == pytest.approx(25.0)
    assert res1.observables["A_c1"][-1] == pytest.approx(25.0)

    # Move constant seed to c2 using explicit @c1:$A() notation
    m.move_species_to_compartment("@c1:$A()", "c2")
    res2 = m.simulate(method="ode", t_end=2.0, n_steps=10)
    assert res2.observables["A_c1"][0] == pytest.approx(0.0)
    assert res2.observables["A_c2"][0] == pytest.approx(25.0)
    assert res2.observables["A_c2"][-1] == pytest.approx(25.0)

    m.remove_seed_species("A()", compartment="c2")
    res3 = m.simulate(method="ode", t_end=1.0, n_steps=5)
    assert res3.observables["A_c2"][0] == pytest.approx(0.0)

    # Edit, move, and remove suffix-compartment seed B()@c1
    m.set_seed_species_amount("B()", 50, compartment="c1")
    m.set_seed_species_amount("B()@c1", 60)
    m.move_species_to_compartment("B()@c1", "c2")
    res4 = m.simulate(method="ode", t_end=1.0, n_steps=5)
    assert res4.observables["B_c1"][0] == pytest.approx(0.0)
    assert res4.observables["B_c2"][0] == pytest.approx(60.0)
    m.remove_seed_species("B()", compartment="c2")

    # Edit and move constant suffix-compartment seed $C()@c1, preserving $
    m.set_seed_species_amount("C()", 40, compartment="c1")
    m.move_species_to_compartment("C()", "c2", from_compartment="c1")
    res5 = m.simulate(method="ode", t_end=2.0, n_steps=10)
    assert res5.observables["C_c2"][0] == pytest.approx(40.0)
    assert res5.observables["C_c2"][-1] == pytest.approx(40.0)


# ---------------------------------------------------------------------------
# PY-4: BondsXML.resolve_xml multi-bond components
# ---------------------------------------------------------------------------


def test_py4_multibond_component_roundtrip_via_bngmodel(tmp_path):
    bngl = """begin model
begin molecule types
  A(b)
  B(a)
end molecule types
begin seed species
  A(b!1!2).B(a!1).B(a!2) 10
end seed species
begin observables
  Molecules Complex A(b!1!2).B(a!1).B(a!2)
end observables
end model
"""
    path = tmp_path / "multibond.bngl"
    path.write_text(bngl, encoding="utf-8")
    bm = bionetgen.bngmodel(str(path))
    rendered = str(bm)
    assert "![" not in rendered
    assert "A(b!1!2).B(a!1).B(a!2)" in rendered
    # Must re-parse cleanly through C++ BNGL parser
    reparsed = cpp.parse_string(rendered)
    assert len(reparsed.seed_species) == 1


# ---------------------------------------------------------------------------
# PY-5: BioNetGenModel.reactions / to_crn() TotalRate homodimer factor
# ---------------------------------------------------------------------------


def test_py5_totalrate_homodimer_crn_factor():
    bngl = """begin model
begin parameters
  k1 0.2
  k2 0.3
end parameters
begin molecule types
  A()
  B()
  C()
end molecule types
begin seed species
  A() 10
end seed species
begin reaction rules
  R_tot: A() + A() -> B() k1 TotalRate
  R_ma:  A() + A() -> C() k2
end reaction rules
end model
"""
    m = bionetgen.BioNetGenModel(cpp.parse_string(bngl))
    by_rule = {rxn.rate_law.rule_name: rxn.rate_law for rxn in m.reactions}
    assert by_rule["R_tot"].type == "total_rate"
    assert by_rule["R_tot"].factor == pytest.approx(1.0)
    assert by_rule["R_ma"].type == "mass_action"
    assert by_rule["R_ma"].factor == pytest.approx(0.5)

    crn = m.to_crn()
    crn_by_rule = {r["rate_law"]["rule_name"]: r["rate_law"] for r in crn["reactions"]}
    assert crn_by_rule["R_tot"]["factor"] == pytest.approx(1.0)
    assert crn_by_rule["R_ma"]["factor"] == pytest.approx(0.5)


# ---------------------------------------------------------------------------
# PY-6: ScanResult2D._repr_html_() SVG heatmap y-orientation
# ---------------------------------------------------------------------------


def test_py6_heatmap_svg_row0_aligns_with_bottom_ymin_tick():
    from bionetgen.display import _heatmap_svg

    # values[row=0] corresponds to y_values[0] = 10 (min -> darkest/blueish),
    # values[row=1] corresponds to y_values[1] = 100 (max -> warmest/reddish).
    x_values = np.array([1.0, 2.0])
    y_values = np.array([10.0, 100.0])
    grid = np.array([[10.0, 10.0], [100.0, 100.0]])

    svg = _heatmap_svg(grid, x_values, y_values, x_label="x", y_label="y", title="Test")
    # Extract colored cell rects (excluding background white rect)
    rects = re.findall(
        r'<rect x="([0-9.]+)" y="([0-9.]+)" width="[^"]+" height="[^"]+" fill="(rgb\([^)]+\))" />',
        svg,
    )
    assert len(rects) == 4
    # In _heatmap_svg: fraction=0 -> rgb(33,222,172), fraction=1 -> rgb(213,102,52)
    low_y_positions = [float(y) for _, y, fill in rects if fill == "rgb(33,222,172)"]
    high_y_positions = [float(y) for _, y, fill in rects if fill == "rgb(213,102,52)"]
    assert low_y_positions and high_y_positions
    # SVG y increases downward: y_min (10 -> low value) must be at the BOTTOM (larger SVG y)
    # and y_max (100 -> high value) must be at the TOP (smaller SVG y).
    assert min(low_y_positions) > max(high_y_positions)

    # Confirm tick '10' is also below tick '100'
    ticks = dict(re.findall(r'<text x="62" y="([0-9.]+)"[^>]*>([^<]+)</text>', svg))
    tick_by_label = {label: float(y) for y, label in ticks.items()}
    assert tick_by_label["10"] > tick_by_label["100"]

    # End-to-end check through parameter_scan_2d -> ScanResult2D._repr_html_()
    scan_bngl = """begin model
begin parameters
  A0 10.0
  k 0.1
end parameters
begin molecule types
  A()
  B()
end molecule types
begin seed species
  A() A0
end seed species
begin observables
  Molecules Atot A()
end observables
begin reaction rules
  R1: A() -> B() k
end reaction rules
end model
"""
    scan_model = bionetgen.BioNetGenModel(cpp.parse_string(scan_bngl))
    scan2d = bionetgen.parameter_scan_2d(
        scan_model,
        parameter1="A0",
        values1=[10.0, 100.0],
        parameter2="k",
        values2=[0.01, 0.02],
        t_end=0.1,
        n_steps=2,
    )
    html = scan2d._repr_html_()
    b64_match = re.search(r"data:image/svg\+xml;base64,([A-Za-z0-9+/=]+)", html)
    assert b64_match is not None
    embedded_svg = base64.b64decode(b64_match.group(1)).decode("utf-8")
    html_rects = re.findall(
        r'<rect x="([0-9.]+)" y="([0-9.]+)" width="[^"]+" height="[^"]+" fill="(rgb\([^)]+\))" />',
        embedded_svg,
    )
    assert len(html_rects) == 4

    # Cells with larger A0=100 have higher red channel (warmer) and must sit at smaller SVG y (top)
    def _red(rgb_str: str) -> int:
        return int(rgb_str[4:-1].split(",")[0])

    top_y = min(float(y) for _, y, _ in html_rects)
    bot_y = max(float(y) for _, y, _ in html_rects)
    top_reds = [_red(fill) for _, y, fill in html_rects if float(y) == top_y]
    bot_reds = [_red(fill) for _, y, fill in html_rects if float(y) == bot_y]
    assert min(top_reds) > max(bot_reds)


# ---------------------------------------------------------------------------
# PY-7: bionetgen.run() and CLI `run --input` accept nfcore and nfnext
# ---------------------------------------------------------------------------


@pytest.mark.parametrize("method", ["nfcore", "nfnext"])
def test_py7_run_and_cli_input_accept_nfcore_and_nfnext(tmp_path, method):
    from click.testing import CliRunner
    from bionetgen.cli import main

    bngl = """begin model
begin parameters
  k 1.0
end parameters
begin molecule types
  A()
  B()
end molecule types
begin seed species
  A() 50
end seed species
begin observables
  Molecules A_obs A()
  Molecules B_obs B()
end observables
begin reaction rules
  R1: A() -> B() k
end reaction rules
end model
"""
    model_path = tmp_path / "decay.bngl"
    model_path.write_text(bngl, encoding="utf-8")

    # 1. Modern bionetgen.run(path, method=...)
    sim_kw = bionetgen.run(model_path, method=method, t_end=1.0, n_steps=5, seed=7)
    assert sim_kw.observables["A_obs"][0] == pytest.approx(50.0)
    assert sim_kw.observables["A_obs"][-1] < 50.0

    # 2. Modern bionetgen.run(path, method, t_end, n_steps) positional
    sim_pos = bionetgen.run(model_path, method, 1.0, 5, seed=7)
    assert sim_pos.observables["A_obs"][0] == pytest.approx(50.0)

    # 3. Legacy file-runner bionetgen.run(path, out=..., method=...)
    out_dir = tmp_path / f"out_{method}"
    bng_res = bionetgen.run(
        model_path, out=out_dir, method=method, t_end=1.0, n_steps=5, seed=7
    )
    assert len(bng_res.gdats) >= 1

    # 4. CLI `bionetgen run --input <path> --method <method>`
    cli_out = tmp_path / f"cli_{method}"
    runner = CliRunner()
    cli_res = runner.invoke(
        main,
        [
            "run",
            "--input",
            str(model_path),
            "--method",
            method,
            "-o",
            str(cli_out),
            "-t",
            "1.0",
            "-n",
            "5",
            "--seed",
            "7",
        ],
    )
    assert cli_res.exit_code == 0, cli_res.output


# ---------------------------------------------------------------------------
# PY-8: RuleBlock.consolidate_rules handles _reverse__ and _reverse_
# ---------------------------------------------------------------------------


def test_py8_consolidate_rules_recombines_reversible_rules(tmp_path):
    from bionetgen.modelapi.blocks import RuleBlock
    from bionetgen.modelapi.structs import Rule

    bngl = """begin model
begin parameters
  kf 1.0
  kr 0.2
end parameters
begin molecule types
  A()
  B()
end molecule types
begin seed species
  A() 10
end seed species
begin reaction rules
  R1: A() <-> B() kf, kr
end reaction rules
end model
"""
    path = tmp_path / "rev.bngl"
    path.write_text(bngl, encoding="utf-8")
    bm = bionetgen.bngmodel(str(path))
    assert list(bm.rules.items.keys()) == ["R1"]
    rule = bm.rules["R1"]
    assert rule.bidirectional is True
    assert rule.rate_constants == ["kf", "kr"]
    rendered = str(bm)
    assert "<->" in rendered
    assert "_reverse__" not in rendered
    reparsed = cpp.parse_string(rendered)
    assert len(reparsed.reaction_rules) == 1
    assert reparsed.reaction_rules[0].is_bidirectional is True

    # Legacy single-underscore `_reverse_` prefix must also still consolidate
    rb = RuleBlock()
    rb.add_item(("R_leg", Rule("R_leg", rate_constants=("kf",))))
    rb.add_item(("_reverse_R_leg", Rule("_reverse_R_leg", rate_constants=("kr",))))
    rb.consolidate_rules()
    assert list(rb.items.keys()) == ["R_leg"]
    assert rb.items["R_leg"].bidirectional is True
    assert rb.items["R_leg"].rate_constants == ["kf", "kr"]


# ---------------------------------------------------------------------------
# PY-9: .net parser spaced expressions and attribute parameter assignment
# ---------------------------------------------------------------------------


def test_py9_network_parser_spaced_expressions_and_param_assignment(tmp_path):
    from bionetgen.network.network import Network
    from bionetgen.network.structs import NetworkParameter

    net_text = """begin parameters
  1 k1 0.5 # base rate
  2 k2 2 * k1 # derived spaced expr
end parameters
begin species
  1 A() 2 * 50
  2 B() 0
end species
begin reactions
  1 1 2 Sat(k1, k2) # saturation rate
  2 2 1 2 * k1 # reverse spaced rate
end reactions
begin groups
  1 A_tot 1
end groups
"""
    net_path = tmp_path / "spaced.net"
    net_path.write_text(net_text, encoding="utf-8")

    net = Network(str(net_path))
    assert net.parameters["k1"].value == "0.5"
    assert net.parameters["k2"].value == "2 * k1"
    assert list(net.species.items.values())[0].count == "2 * 50"

    rxns = list(net.reactions.items.values())
    assert rxns[0].rate_constant == "Sat(k1, k2)"
    assert rxns[1].rate_constant == "2 * k1"

    # Attribute-style parameter update must mutate NetworkParameter in place
    net.parameters.k1 = 3.5
    net.parameters.k2 = "4 * k1"
    assert isinstance(net.parameters["k1"], NetworkParameter)
    assert isinstance(net.parameters["k2"], NetworkParameter)
    assert net.parameters["k1"].value == 3.5
    assert net.parameters["k2"].value == "4 * k1"

    serialized = str(net)
    assert "k1 3.5" in serialized
    assert "k2 4 * k1" in serialized
    assert "Sat(k1, k2)" in serialized


# ---------------------------------------------------------------------------
# PY-10: active_blocks deduplication, Rule RuleMod default, Pattern/Component __eq__
# ---------------------------------------------------------------------------


def test_py10_active_blocks_no_duplicates_and_rule_mod_isolation(tmp_path):
    from bionetgen.modelapi.structs import Rule

    bngl = """begin model
begin parameters
  k 1.0
end parameters
begin molecule types
  A()
  B()
end molecule types
begin seed species
  A() 10
end seed species
begin observables
  Molecules A_obs A()
end observables
begin reaction rules
  R1: A() -> B() k
end reaction rules
end model
"""
    path = tmp_path / "simple.bngl"
    path.write_text(bngl, encoding="utf-8")
    bm = bionetgen.bngmodel(str(path))
    before = list(bm.active_blocks)
    _ = str(bm)
    _ = str(bm)
    _ = str(bm)
    assert bm.active_blocks == before
    assert len(bm.active_blocks) == len(set(bm.active_blocks))

    # Rule default RuleMod must not be shared across instances
    r1 = Rule("r1", rate_constants=("k1",))
    r2 = Rule("r2", rate_constants=("k2",))
    assert r1.rule_mod is not r2.rule_mod
    r1.rule_mod.add_modifier("DeleteMolecules")
    r1.rule_mod.type = "DeleteMolecules"
    assert r2.rule_mod.modifiers == []
    assert r2.rule_mod.type is None


def test_py10_component_molecule_pattern_structural_equality():
    from bionetgen.modelapi.pattern import Component, Molecule, Pattern

    def make_comp(name, state=None, states=None, bonds=None):
        c = Component()
        c.name = name
        c.state = state
        c.states = list(states or [])
        c.bonds = list(bonds or [])
        return c

    # Component.__eq__ must compare actual states and bond values
    assert make_comp("s", states=["U", "P"]) != make_comp("s", states=["X", "Y"])
    assert make_comp("s", states=["U", "P"]) == make_comp("s", states=["P", "U"])
    assert make_comp("b", bonds=["+"]) != make_comp("b", bonds=["?"])
    assert make_comp("b", bonds=["1"]) != make_comp("b", bonds=["2"])
    assert make_comp("b", bonds=[1, 2]) == make_comp("b", bonds=["2", "1"])

    # Molecule.__eq__ must respect component multiplicities
    m_uup = Molecule(
        name="A",
        components=[
            make_comp("b", state="u"),
            make_comp("b", state="u"),
            make_comp("b", state="p"),
        ],
    )
    m_upp = Molecule(
        name="A",
        components=[
            make_comp("b", state="u"),
            make_comp("b", state="p"),
            make_comp("b", state="p"),
        ],
    )
    assert m_uup != m_upp

    # Pattern.__eq__ must respect molecule multiplicities
    p_aab = Pattern(
        molecules=[Molecule(name="A"), Molecule(name="A"), Molecule(name="B")]
    )
    p_abb = Pattern(
        molecules=[Molecule(name="A"), Molecule(name="B"), Molecule(name="B")]
    )
    assert p_aab != p_abb

    # Pattern.__eq__ must respect bond connectivity and support bond relabeling isomorphism
    p_ab_1 = Pattern(
        molecules=[
            Molecule(name="A", components=[make_comp("b", bonds=["1"])]),
            Molecule(name="B", components=[make_comp("a", bonds=["1"])]),
        ]
    )
    p_ab_2 = Pattern(
        molecules=[
            Molecule(name="B", components=[make_comp("a", bonds=["2"])]),
            Molecule(name="A", components=[make_comp("b", bonds=["2"])]),
        ]
    )
    assert p_ab_1 == p_ab_2

    # Different bond topologies with identical molecule multisets must not be equal
    p_aa_bb = Pattern(
        molecules=[
            Molecule(name="A", components=[make_comp("b", bonds=["1"])]),
            Molecule(name="A", components=[make_comp("b", bonds=["1"])]),
            Molecule(name="B", components=[make_comp("a", bonds=["2"])]),
            Molecule(name="B", components=[make_comp("a", bonds=["2"])]),
        ]
    )
    p_ab_ab = Pattern(
        molecules=[
            Molecule(name="A", components=[make_comp("b", bonds=["1"])]),
            Molecule(name="B", components=[make_comp("a", bonds=["1"])]),
            Molecule(name="A", components=[make_comp("b", bonds=["2"])]),
            Molecule(name="B", components=[make_comp("a", bonds=["2"])]),
        ]
    )
    assert p_aa_bb != p_ab_ab

    # Distinct component names bound to different partners must not be equal
    p_abc_1 = Pattern(
        molecules=[
            Molecule(
                name="A",
                components=[make_comp("b", bonds=["1"]), make_comp("c", bonds=["2"])],
            ),
            Molecule(name="B", components=[make_comp("a", bonds=["1"])]),
            Molecule(name="C", components=[make_comp("a", bonds=["2"])]),
        ]
    )
    p_abc_2 = Pattern(
        molecules=[
            Molecule(
                name="A",
                components=[make_comp("b", bonds=["1"]), make_comp("c", bonds=["2"])],
            ),
            Molecule(name="B", components=[make_comp("a", bonds=["2"])]),
            Molecule(name="C", components=[make_comp("a", bonds=["1"])]),
        ]
    )
    assert p_abc_1 != p_abc_2

    # Identical symmetric components bound to B and C ARE isomorphic
    p_sym_1 = Pattern(
        molecules=[
            Molecule(
                name="A",
                components=[make_comp("b", bonds=["1"]), make_comp("b", bonds=["2"])],
            ),
            Molecule(name="B", components=[make_comp("a", bonds=["1"])]),
            Molecule(name="C", components=[make_comp("a", bonds=["2"])]),
        ]
    )
    p_sym_2 = Pattern(
        molecules=[
            Molecule(
                name="A",
                components=[make_comp("b", bonds=["1"]), make_comp("b", bonds=["2"])],
            ),
            Molecule(name="B", components=[make_comp("a", bonds=["2"])]),
            Molecule(name="C", components=[make_comp("a", bonds=["1"])]),
        ]
    )
    assert p_sym_1 == p_sym_2

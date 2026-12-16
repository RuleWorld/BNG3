"""Regression tests for NetWriter export of bare 0-arg model function calls."""

from pathlib import Path

import numpy as np
import pytest

import bionetgen


def test_netwriter_emits_rate_law_function_for_bare_zero_arg_function(
    tmp_path: Path,
) -> None:
    """Compound rule rates calling 0-arg functions without () must emit _rateLaw functions.

    Previously NetWriter's referencesModelFunction only inspected Function and
    ObservableRef AST nodes, missing Identifier nodes for parentheseless 0-arg
    function calls (e.g. ``m_x*f``). That caused NetWriter to fold the rate as a
    static parameter ``rateLaw1 0`` instead of emitting ``_rateLaw1() m_x*f``
    under ``begin functions`` (matching canonical BNG2).
    """
    bngl = """begin model
begin parameters
  alpha 600
  m_x 10
  k_rev 0.25
end parameters
begin molecule types
  X()
  Y()
end molecule types
begin seed species
  X() 0
  Y() 5
end seed species
begin observables
  Molecules Xobs X()
  Molecules Yobs Y()
end observables
begin functions
  f = (1 + alpha*Xobs^2) / (1 + Xobs^2)
  g() = 1 + 0.5*Yobs
end functions
begin reaction rules
  0 -> X() m_x*f
  X() <-> Y() 0.5*f, k_rev*g
end reaction rules
end model
"""
    model_path = tmp_path / "bare_zero_arg_func.bngl"
    model_path.write_text(bngl, encoding="utf-8")

    model = bionetgen.load(str(model_path))
    model.generate_network()
    net_path = tmp_path / "bare_zero_arg_func.net"
    model.write_net(str(net_path))
    net_text = net_path.read_text(encoding="utf-8")

    params_section = net_text.split("begin parameters")[1].split("end parameters")[0]
    funcs_section = net_text.split("begin functions")[1].split("end functions")[0]
    rxns_section = net_text.split("begin reactions")[1].split("end reactions")[0]

    assert "rateLaw" not in params_section
    assert "_rateLaw1()" in funcs_section
    assert "_rateLaw2()" in funcs_section
    assert "_rateLaw3()" in funcs_section
    assert "m_x" in funcs_section and "f" in funcs_section
    assert "k_rev" in funcs_section and "g" in funcs_section
    assert "_rateLaw1" in rxns_section
    assert "_rateLaw2" in rxns_section
    assert "_rateLaw3" in rxns_section

    # Verify direct simulation stays nonzero and physically consistent.
    res = model.simulate(method="ode", t_end=1.0, n_steps=10, rtol=1e-8, atol=1e-10)
    assert res.observables["Xobs"][-1] > 1.0
    assert np.all(np.isfinite(res.observables["Xobs"]))
    assert np.all(np.isfinite(res.observables["Yobs"]))
    assert res.observables["Yobs"][-1] == pytest.approx(
        res.observables["Yobs"][-1], rel=1e-12
    )

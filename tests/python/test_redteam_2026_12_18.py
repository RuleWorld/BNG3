"""Regression tests for daily red-team pass 2026-12-18."""

import os
import tempfile

import numpy as np
import pytest

import bionetgen


def _load_bngl(tmp_path, name, content):
    path = tmp_path / name
    path.write_text(content, encoding="utf-8")
    return bionetgen.load(str(path)), path


def test_psa_delayed_completion_updates_downstream_propensities(tmp_path):
    """Delayed completions in PSA must recompute downstream reaction propensities.

    When A depletes before t=tau and B arrives via A -> B (delay=tau), B -> C
    must see the updated B population immediately instead of staying frozen at
    a stale zero propensity.
    """
    bngl = """
begin model
begin parameters
  k1 20.0
  k2 5.0
  tau 1.0
end parameters
begin molecule types
  A()
  B()
  C()
end molecule types
begin seed species
  A() 10
  B() 0
  C() 0
end seed species
begin observables
  Molecules A_obs A()
  Molecules B_obs B()
  Molecules C_obs C()
end observables
begin reaction rules
  A() -> B() k1 delay=tau
  B() -> C() k2
end reaction rules
end model
"""
    model, _ = _load_bngl(tmp_path, "psa_delay_cascade.bngl", bngl)
    res_ode = model.simulate(
        method="ode", t_end=4.0, n_steps=40, atol=1e-10, rtol=1e-10
    )
    res_psa = model.simulate(method="psa", t_end=4.0, n_steps=40, seed=42)

    # By t=4 (3 seconds after B arrives with rate k2=5), exp(-15) ~ 3e-7:
    # all 10 molecules must have converted to C in both ODE and PSA.
    assert float(res_ode.observables["C_obs"][-1]) == pytest.approx(10.0, abs=1e-4)
    assert float(res_psa.observables["A_obs"][-1]) == pytest.approx(0.0, abs=1e-9)
    assert float(res_psa.observables["B_obs"][-1]) == pytest.approx(0.0, abs=1e-9)
    assert float(res_psa.observables["C_obs"][-1]) == pytest.approx(10.0, abs=1e-9)


@pytest.mark.parametrize("method", ["pla", "psa"])
def test_pla_and_psa_preserve_delayed_completions_across_continue(tmp_path, method):
    """PLA and PSA must persist in-flight delayed completions across continue=>1.

    A -> B (k=1, delay=1) starting from A(0)=200 has ~79 molecules in-flight at
    t=0.5. Continuing from t=0.5 to t=10.0 must deliver all in-flight molecules
    so total mass A(10) + B(10) == 200 is conserved (matching ODE and SSA).
    """
    bngl = f"""
begin model
begin parameters
  k 1.0
  tau 1.0
end parameters
begin molecule types
  A()
  B()
end molecule types
begin seed species
  A() 200
  B() 0
end seed species
begin observables
  Molecules A_obs A()
  Molecules B_obs B()
end observables
begin reaction rules
  A() -> B() k delay=tau
end reaction rules
end model
begin actions
  simulate({{method=>"{method}",t_end=>0.5,n_steps=>5,seed=>42}})
  simulate({{method=>"{method}",t_end=>10.0,n_steps=>19,continue=>1,seed=>42}})
end actions
"""
    bngl_path = tmp_path / f"{method}_delay_continue.bngl"
    bngl_path.write_text(bngl, encoding="utf-8")
    res = bionetgen.run(str(bngl_path), out=str(tmp_path))[0]

    # At t=0.5, some A molecules have been consumed into the delay queue (B is still 0).
    assert float(res["A_obs"][5]) < 170.0
    assert float(res["B_obs"][5]) == pytest.approx(0.0, abs=1e-9)

    # By t=10.0, all A and all in-flight delayed completions have finished:
    # exact mass conservation requires A(10) + B(10) == 200.
    total_end = float(res["A_obs"][-1]) + float(res["B_obs"][-1])
    assert total_end == pytest.approx(200.0, abs=1e-6)
    assert float(res["B_obs"][-1]) > 195.0

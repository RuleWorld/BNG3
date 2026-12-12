"""Regression tests for the 2026-12-10 code bug and logic audit."""

from __future__ import annotations

import pytest

import bionetgen


def test_non_integer_factorial_raises_consistently_across_engines(tmp_path):
    """Inline factorial(At/2) with At=5 must fail in ODE, SSA, PLA, and PSA.

    Previously CompiledRateLaw::evaluate silently truncated 2.5! to 2! in ODE
    and SSA while ast::Expression::evaluate threw std::domain_error in PLA,
    PSA, and user-defined functions.
    """
    bngl = """\
begin model
begin parameters
  k 0.1
end parameters
begin molecule types
  A()
  B()
end molecule types
begin seed species
  A() 5
  B() 0
end seed species
begin observables
  Molecules At A()
  Molecules Bt B()
end observables
begin reaction rules
  A() -> B() k * factorial(At / 2)
end reaction rules
end model
"""
    model_path = tmp_path / "fact_nonint.bngl"
    model_path.write_text(bngl, encoding="utf-8")

    for method in ("ode", "ssa", "pla", "psa"):
        with pytest.raises(Exception, match="factorial"):
            bionetgen.run(
                str(model_path),
                out=str(tmp_path / f"out_{method}"),
                suppress=True,
                method=method,
                t_end=1.0,
                n_steps=5,
            )


def test_jax_ssa_reports_negative_population_distinct_from_overflow(monkeypatch):
    """JAX SSA must report negative species population as ValueError, not OverflowError."""
    pytest.importorskip("jax")
    import numpy as np

    from bionetgen import _bionetgen_cpp as cpp
    from bionetgen import jax_ssa

    bngl = """\
begin model
begin parameters
  k 10.0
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
  Molecules At A()
  Molecules Bt B()
end observables
begin reaction rules
  0 -> B() k
end reaction rules
end model
"""
    model = cpp.parse_string(bngl)
    orig_flatten = jax_ssa.cpp.jax_ssa_flatten

    def _underflowing_flatten(m, net, *args, **kwargs):
        flat = dict(orig_flatten(m, net, *args, **kwargs))
        # Zero-order reaction with positive rate k=10 whose stoichiometry consumes
        # species 0 (initial count 0), exercising the negative-population guard.
        flat["react_change_offsets"] = np.array([0, 1], dtype=np.int32)
        flat["react_change_species"] = np.array([0], dtype=np.int32)
        return flat

    monkeypatch.setattr(jax_ssa.cpp, "jax_ssa_flatten", _underflowing_flatten)
    with pytest.raises(ValueError, match="negative species population"):
        jax_ssa.simulate(model, batch_size=2, t_end=1.0, base_seed=7, n_steps=5)

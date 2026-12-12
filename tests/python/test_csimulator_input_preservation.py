import ctypes
from types import SimpleNamespace

import numpy as np
import pytest

import bionetgen
from bionetgen.core.exc import BNGCompileError, BNGSimulatorError
from bionetgen.simulator.csimulator import CSimWrapper, CSimulator


def test_unsupported_csimulator_preserves_caller_actions():
    model = bionetgen.bngmodel(
        "begin model\nbegin parameters\nk 1\nend parameters\nend model\n"
        "begin actions\ngenerate_network({overwrite=>1})\nend actions\n"
    )
    before = str(model.actions)
    assert "generate_network" in before

    with pytest.raises(BNGCompileError):
        CSimulator(model)

    assert str(model.actions) == before


def test_csim_wrapper_simulate_timepoint_grid_and_validation() -> None:
    """CSimWrapper.simulate must build an exact linspace grid and reject bad inputs."""
    captured: dict[str, object] = {}

    class _FakeLib:
        def simulate(self, ntpts, tpts_ptr, _ns, _sp, _np, _pp):
            arr = np.ctypeslib.as_array(
                ctypes.cast(tpts_ptr, ctypes.POINTER(ctypes.c_double)),
                shape=(ntpts,),
            ).copy()
            captured["timepoints"] = arr
            raise RuntimeError("sentinel stop after capturing timepoints")

    wrapper = CSimWrapper.__new__(CSimWrapper)
    wrapper.lib = _FakeLib()
    wrapper.return_struct = SimpleNamespace(from_address=lambda addr: addr)
    wrapper.num_spec_init = 1
    wrapper.num_params = 1
    wrapper.species_init = np.array([1.0], dtype=np.float64)
    wrapper.parameters = np.array([1.0], dtype=np.float64)

    with pytest.raises(RuntimeError, match="sentinel stop"):
        wrapper.simulate(t_start=0.0, t_end=1.0, n_steps=np.int64(10))

    tpts = captured["timepoints"]
    assert isinstance(tpts, np.ndarray)
    assert len(tpts) == 11
    np.testing.assert_allclose(tpts, np.linspace(0.0, 1.0, 11), rtol=0, atol=1e-15)

    for bad_kwargs in (
        {"t_start": 0.0, "t_end": 1.0, "n_steps": 0},
        {"t_start": 0.0, "t_end": 1.0, "n_steps": -5},
        {"t_start": 0.0, "t_end": 1.0, "n_steps": True},
        {"t_start": 2.0, "t_end": 1.0, "n_steps": 5},
        {"t_start": float("nan"), "t_end": 1.0, "n_steps": 5},
        {"t_start": 0.0, "t_end": float("inf"), "n_steps": 5},
        {"t_start": True, "t_end": 1.0, "n_steps": 5},
        {"t_start": 0.0, "t_end": "bad", "n_steps": 5},
    ):
        with pytest.raises(BNGSimulatorError):
            wrapper.simulate(**bad_kwargs)

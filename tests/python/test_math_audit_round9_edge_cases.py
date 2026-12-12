"""Regression tests for round-9 math audit fixes across C++ and Python."""

from __future__ import annotations

from pathlib import Path
import math

import pytest

import bionetgen
from bionetgen import _bionetgen_cpp as cpp


def _load_bngl(tmp_path: Path, bngl: str, name: str = "model.bngl"):
    path = tmp_path / name
    path.write_text(bngl, encoding="utf-8")
    return bionetgen.load(str(path))


class TestNetWriterScopedAvgOverflow:
    """Verify NetWriter::evaluateScopedRateExpression avoids avg() overflow."""

    def test_scoped_avg_large_values_does_not_overflow_to_inf(
        self, tmp_path: Path
    ) -> None:
        bngl = """
begin model
begin parameters
    big 1e308
end parameters
begin molecule types
    A(s~0~1)
end molecule types
begin seed species
    A(s~0) 10
end seed species
begin observables
    Molecules A0 A(s~0)
end observables
begin functions
    f(x) = avg(big, big) + 0 * A0(x)
end functions
begin reaction rules
    %x::A(s~0) -> %x::A(s~1) f(x)
end reaction rules
end model
"""
        model = _load_bngl(tmp_path, bngl, "scoped_avg.bngl")
        network = model.generate_network()
        net_path = tmp_path / "scoped_avg.net"
        cpp.io.write_net(model._model, network, str(net_path))
        net_text = net_path.read_text(encoding="utf-8")
        assert "inf" not in net_text.lower()
        assert "nan" not in net_text.lower()
        # The folded scoped rate constant should be finite ~1e308.
        rate_lines = [
            line.strip()
            for line in net_text.splitlines()
            if "rateLaw" in line or "1e+308" in line.lower() or "1e308" in line.lower()
        ]
        assert rate_lines, f"Expected finite folded 1e308 rate in .net:\n{net_text}"


class TestNfnextGpuDynamicRateFloat32Guard:
    """Verify GPU VM bytecode rejects constants that overflow/underflow float32."""

    @pytest.mark.parametrize("const_expr", ["1e40", "1e-50"])
    def test_dynamic_rate_unrepresentable_float32_constant_refused(
        self, tmp_path: Path, const_expr: str
    ) -> None:
        bngl = f"""
begin model
begin parameters
    c {const_expr}
end parameters
begin molecule types
    A(s~0~1)
end molecule types
begin seed species
    A(s~0) 5
end seed species
begin observables
    Molecules A0 A(s~0)
end observables
begin functions
    dyn_rate() = (A0 * c) / c
end functions
begin reaction rules
    A(s~0) -> A(s~1) dyn_rate()
end reaction rules
end model
"""
        model = _load_bngl(tmp_path, bngl, f"gpu_const_{const_expr}.bngl")
        backend = cpp.default_gpu_backend()
        # GPU backend must refuse unrepresentable float32 constants rather than
        # silently turning them into inf or 0.0f inside the GPU VM.
        with pytest.raises(RuntimeError) as exc_info:
            cpp.simulate_nfnext_gpu(
                model._model,
                [0.0, 1.0],
                seed=1,
                batch_size=1,
                backend=backend if backend != "none" else "metal",
                mode="graph",
            )
        if backend != "none":
            assert "float32" in str(exc_info.value).lower()


class TestNfsimDorRuleMonkeyZeroWeightSelection:
    """Verify DOR RuleMonkey weighted selection never fires zero-weight species."""

    def test_dor_local_function_zero_weight_species_never_reacts(
        self, tmp_path: Path
    ) -> None:
        bngl = """
begin model
begin parameters
    k_on 1.0
end parameters
begin molecule types
    A(b, tag~0~1)
    B(a)
end molecule types
begin seed species
    A(b, tag~0) 5
    A(b, tag~1) 5
    B(a) 5
end seed species
begin observables
    Molecules Tag0 A(tag~0)
    Molecules Tag1 A(tag~1)
    Molecules Bound0 A(b!+, tag~0)
    Molecules Bound1 A(b!+, tag~1)
end observables
begin functions
    active(x) = if(Tag1(x) > 0, k_on, 0)
end functions
begin reaction rules
    %x::A(b) + B(a) -> %x::A(b!1).B(a!1) active(x)
end reaction rules
end model
"""
        model = _load_bngl(tmp_path, bngl, "dor_zero_weight.bngl")
        res = model.simulate(method="nf", t_end=2.0, n_steps=10, seed=42)
        bound0 = res.observables["Bound0"]
        bound1 = res.observables["Bound1"]
        assert all(math.isfinite(v) for v in bound0)
        assert all(math.isfinite(v) for v in bound1)
        assert max(bound0) == 0.0
        assert bound1[-1] > 0.0

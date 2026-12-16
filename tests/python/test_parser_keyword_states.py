"""Regression tests for Issue #1121: keyword component/state labels in BNGL and .net."""

from pathlib import Path

import numpy as np
import pytest

import bionetgen


@pytest.mark.parametrize(
    ("state_a", "state_b"),
    [
        ("true", "false"),
        ("time", "exp"),
        ("if", "sum"),
        ("ode", "ssa"),
        ("species", "end"),
        ("sparse", "method"),
        ("2true", "0exp"),
        ("Sat", "MM"),
    ],
)
def test_keyword_component_and_state_labels_bngl_and_net_roundtrip(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch, state_a: str, state_b: str
) -> None:
    """Keyword tokens work as state labels and component names in BNGL and readFile(.net)."""
    bngl = f"""begin model
begin parameters
  k 1
end parameters
begin molecule types
  A(s~{state_a}~{state_b},true~{state_a}~{state_b},false~{state_a}~{state_b})
end molecule types
begin seed species
  A(s~{state_b},true~{state_b},false~{state_a}) 100
end seed species
begin observables
  Molecules A_b A(s~{state_b})
  Molecules A_a A(s~{state_a})
end observables
begin reaction rules
  A(s~{state_b}) -> A(s~{state_a}) k
end reaction rules
end model
generate_network({{overwrite=>1}})
"""
    model_path = tmp_path / "m.bngl"
    model_path.write_text(bngl, encoding="utf-8")

    monkeypatch.chdir(tmp_path)
    model = bionetgen.load(str(model_path))
    res = model.simulate(t_end=2.0, n_steps=10)
    expected_b = 100.0 * np.exp(-2.0)
    assert res.observables["A_b"][0] == pytest.approx(100.0)
    assert res.observables["A_b"][-1] == pytest.approx(expected_b, rel=1e-4)
    assert res.observables["A_a"][-1] == pytest.approx(100.0 - expected_b, rel=1e-4)

    # Export .net via generate_network and reload through readFile + simulate
    model.execute()
    net_path = tmp_path / "m.net"
    assert net_path.exists()

    read_bngl = tmp_path / "read_net.bngl"
    read_bngl.write_text(
        f'readFile({{file=>"{net_path.as_posix()}"}})\n'
        'simulate({method=>"ode",suffix=>"ode",t_end=>2,n_steps=>10})\n',
        encoding="utf-8",
    )
    bionetgen.load(str(read_bngl)).execute()
    gdat_files = list(tmp_path.glob("*_ode.gdat"))
    assert gdat_files, f"Expected *_ode.gdat output in {list(tmp_path.iterdir())}"
    lines = [
        line.strip()
        for line in gdat_files[0].read_text(encoding="utf-8").splitlines()
        if line.strip() and not line.strip().startswith("#")
    ]
    last_cols = [float(x) for x in lines[-1].split()]
    assert last_cols[1] == pytest.approx(expected_b, rel=1e-4)
    assert last_cols[2] == pytest.approx(100.0 - expected_b, rel=1e-4)


def test_frohlich_style_egfr_ub_boolean_states_and_double_colon_compartments(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """Frohlich 2023-style EGFR(ub~false~true) and @PM::/@CP::$ prefixes load and simulate."""
    bngl = """begin model
begin parameters
  k_ub 0.5
end parameters
begin compartments
  EC 3 100
  PM 2 10 EC
  CP 3 1 PM
end compartments
begin molecule types
  EGFR(KD,Tyr~p~u,rtkf,ub~false~true)
  RAFi(raf)
end molecule types
begin seed species
  @PM::EGFR(KD,Tyr~u,rtkf,ub~false) 10
  @CP::$RAFi(raf) 1
end seed species
begin observables
  Molecules EGFR_ub_false @PM::EGFR(ub~false)
  Molecules EGFR_ub_true @PM::EGFR(ub~true)
  Molecules RAFi_const @CP::RAFi()
end observables
begin reaction rules
  @PM::EGFR(ub~false) -> @PM::EGFR(ub~true) k_ub
end reaction rules
end model
generate_network({overwrite=>1})
"""
    model_path = tmp_path / "frohlich_snippet.bngl"
    model_path.write_text(bngl, encoding="utf-8")

    monkeypatch.chdir(tmp_path)
    model = bionetgen.load(str(model_path))
    res = model.simulate(t_end=2.0, n_steps=10)
    assert res.observables["EGFR_ub_false"][0] == pytest.approx(10.0)
    assert res.observables["EGFR_ub_true"][-1] == pytest.approx(
        10.0 * (1.0 - np.exp(-1.0)), rel=1e-4
    )
    assert res.observables["RAFi_const"][-1] == pytest.approx(1.0)

    # Verify .net readFile path with @PM::EGFR(...,ub~false)
    model.execute()
    net_path = tmp_path / "frohlich_snippet.net"
    assert net_path.exists()
    read_bngl = tmp_path / "read_frohlich.bngl"
    read_bngl.write_text(
        f'readFile({{file=>"{net_path.as_posix()}"}})\n'
        'simulate({method=>"ode",suffix=>"ode",t_end=>2,n_steps=>10})\n',
        encoding="utf-8",
    )
    bionetgen.load(str(read_bngl)).execute()
    assert list(tmp_path.glob("*_ode.gdat"))

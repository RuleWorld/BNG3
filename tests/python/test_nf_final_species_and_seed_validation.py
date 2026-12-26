"""Unit tests for network-free final_species output, NFnext max_sim_steps, and seed validation."""

from pathlib import Path

import pytest

import bionetgen

NF_BINDING_BNGL = """\
begin model
begin parameters
  kon   0.002
  koff  0.05
end parameters
begin molecule types
  L(r)
  R(l)
end molecule types
begin seed species
  L(r)  50
  R(l)  50
end seed species
begin observables
  Molecules Bonds L(r!1).R(l!1)
end observables
begin reaction rules
  bind: L(r) + R(l) <-> L(r!1).R(l!1)  kon, koff
end reaction rules
end model
"""


def _load_text(text: str, tmp_path: Path, name: str = "model.bngl"):
    p = tmp_path / name
    p.write_text(text, encoding="utf-8")
    return bionetgen.load(str(p))


@pytest.mark.parametrize("method", ["nf", "nfnext", "nfcore"])
def test_nf_include_final_species_and_save_species(tmp_path: Path, method: str) -> None:
    m = _load_text(NF_BINDING_BNGL, tmp_path, "nf_bind.bngl")
    r_default = m.simulate(method=method, t_end=10.0, n_steps=2, seed=7)
    assert r_default.final_species is None
    with pytest.raises(ValueError, match="include_final_species=True"):
        r_default.save_species(tmp_path / "missing.species")

    kwargs = {
        "method": method,
        "t_end": 50.0,
        "n_steps": 5,
        "seed": 7,
        "include_final_species": True,
    }
    if method in {"nf", "nfnext"}:
        kwargs["max_sim_steps"] = 2_000_000
    r = m.simulate(**kwargs)
    assert r.final_species is not None
    assert len(r.final_species) > 0
    total_l = sum(sp.count("L(") * cnt for sp, cnt in r.final_species.items())
    total_r = sum(sp.count("R(") * cnt for sp, cnt in r.final_species.items())
    assert total_l == 50
    assert total_r == 50

    out_file = tmp_path / f"final_{method}.species"
    r.save_species(out_file)
    assert out_file.exists()
    assert out_file.read_text(encoding="utf-8").strip()


def test_nfcore_rejects_max_sim_steps(tmp_path: Path) -> None:
    m = _load_text(NF_BINDING_BNGL, tmp_path, "nf_bind.bngl")
    with pytest.raises(
        ValueError, match="max_sim_steps.*only for method='ode' or method='ssa'"
    ):
        m.simulate(method="nfcore", t_end=10.0, n_steps=2, max_sim_steps=100)


@pytest.mark.parametrize(
    ("bad_seed", "match"),
    [
        ("A(b)", "missing"),
        ("A(b,s)", "state"),
        ("A(b!+,s~u)", "wildcard"),
    ],
)
def test_invalid_seed_species_rejected_during_network_generation(
    tmp_path: Path, bad_seed: str, match: str
) -> None:
    bngl = f"""\
begin model
begin molecule types
  A(b,s~u~p)
end molecule types
begin seed species
  {bad_seed}  10
end seed species
begin observables
  Molecules Atot A()
end observables
begin reaction rules
  A(s~u) -> A(s~p) 1.0
end reaction rules
end model
"""
    m = _load_text(bngl, tmp_path, "bad_seed.bngl")
    with pytest.raises(RuntimeError, match=match):
        m.generate_network()

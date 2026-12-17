"""Seam-matched parity tests for Python and MATLAB exporter projection and stoichiometry."""

from __future__ import annotations

import importlib.util
import math
import re
from pathlib import Path

import numpy as np
import pytest

import bionetgen
from bionetgen import _bionetgen_cpp as cpp


def _load_exported_python(py_path: Path, module_name: str):
    spec = importlib.util.spec_from_file_location(module_name, py_path)
    assert spec is not None and spec.loader is not None, f"Failed to load {py_path}"
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def _split_top_level_sum(expr: str) -> list[tuple[int, str]]:
    """Split a linear combination of terms like '-a + 2*b - c' into (sign, term)."""
    text = expr.strip()
    if not text or text == "0":
        return []
    terms: list[tuple[int, str]] = []
    i = 0
    n = len(text)
    sign = 1
    while i < n:
        while i < n and text[i].isspace():
            i += 1
        if i >= n:
            break
        if text[i] == "+":
            sign = 1
            i += 1
        elif text[i] == "-":
            sign = -1
            i += 1
        while i < n and text[i].isspace():
            i += 1
        start = i
        depth = 0
        while i < n:
            ch = text[i]
            if ch in "([":
                depth += 1
            elif ch in ")]":
                depth -= 1
            elif depth == 0 and ch in "+-":
                break
            i += 1
        chunk = text[start:i].strip()
        if chunk:
            terms.append((sign, chunk))
        sign = 1
    return terms


def _parse_python_observables(py_code: str) -> list[dict[int, int]]:
    body = py_code.split("def calc_observables(", 1)[1].split("return observables", 1)[
        0
    ]
    groups: list[dict[int, int]] = []
    for line in body.splitlines():
        m = re.match(r"^\s*observables\[(\d+)\]\s*=\s*(.+?)(?:\s*#.*)?$", line)
        if not m:
            continue
        idx = int(m.group(1))
        assert idx == len(groups)
        rhs = m.group(2).strip()
        entries: dict[int, int] = {}
        for sign, term in _split_top_level_sum(rhs):
            tm = re.fullmatch(r"(?:(\d+)\s*\*\s*)?species\[(\d+)\]", term)
            assert tm, f"Unexpected Python observable term: {term!r}"
            weight = sign * (int(tm.group(1)) if tm.group(1) else 1)
            sp_idx = int(tm.group(2))
            entries[sp_idx] = entries.get(sp_idx, 0) + weight
        groups.append({k: v for k, v in entries.items() if v != 0})
    return groups


def _parse_matlab_observables(m_code: str) -> list[dict[int, int]]:
    body = m_code.split("function observables = calc_observables(", 1)[1].split(
        "\nend\n", 1
    )[0]
    groups: list[dict[int, int]] = []
    for line in body.splitlines():
        m = re.match(r"^\s*observables\((\d+)\)\s*=\s*(.+?);\s*(?:%.*)?$", line)
        if not m:
            continue
        idx = int(m.group(1)) - 1
        assert idx == len(groups)
        rhs = m.group(2).strip()
        entries: dict[int, int] = {}
        for sign, term in _split_top_level_sum(rhs):
            tm = re.fullmatch(r"(?:(\d+)\s*\*\s*)?species\((\d+)\)", term)
            assert tm, f"Unexpected MATLAB observable term: {term!r}"
            weight = sign * (int(tm.group(1)) if tm.group(1) else 1)
            sp_idx = int(tm.group(2)) - 1
            entries[sp_idx] = entries.get(sp_idx, 0) + weight
        groups.append({k: v for k, v in entries.items() if v != 0})
    return groups


def _parse_python_stoich(
    py_code: str, is_dde: bool
) -> tuple[dict[int, dict[int, int]], dict[int, dict[tuple[int, int], int]]]:
    marker = "def dydt_dde(" if is_dde else "def dydt("
    body = py_code.split(marker, 1)[1].split("return Dspecies", 1)[0]
    imm: dict[int, dict[int, int]] = {}
    delayed: dict[int, dict[tuple[int, int], int]] = {}
    for line in body.splitlines():
        m = re.match(r"^\s*Dspecies\[(\d+)\]\s*=\s*(.+?)(?:\s*#.*)?$", line)
        if not m:
            continue
        sp_idx = int(m.group(1))
        rhs = m.group(2).strip()
        sp_imm: dict[int, int] = {}
        sp_del: dict[tuple[int, int], int] = {}
        for sign, term in _split_top_level_sum(rhs):
            rm = re.fullmatch(r"(?:(\d+)\s*\*\s*)?ratelaws\[(\d+)\]", term)
            if rm:
                coeff = sign * (int(rm.group(1)) if rm.group(1) else 1)
                rxn_idx = int(rm.group(2))
                sp_imm[rxn_idx] = sp_imm.get(rxn_idx, 0) + coeff
                continue
            dm = re.fullmatch(
                r"(?:(\d+)\s*\*\s*)?delayed_ratelaws\[(\d+)\]\[(\d+)\]", term
            )
            assert dm, f"Unexpected Python Dspecies term: {term!r}"
            coeff = sign * (int(dm.group(1)) if dm.group(1) else 1)
            lag_idx = int(dm.group(2))
            rxn_idx = int(dm.group(3))
            key = (lag_idx, rxn_idx)
            sp_del[key] = sp_del.get(key, 0) + coeff
        sp_imm = {k: v for k, v in sp_imm.items() if v != 0}
        sp_del = {k: v for k, v in sp_del.items() if v != 0}
        if sp_imm:
            imm[sp_idx] = sp_imm
        if sp_del:
            delayed[sp_idx] = sp_del
    return imm, delayed


def _parse_matlab_stoich(
    m_code: str, is_dde: bool
) -> tuple[dict[int, dict[int, int]], dict[int, dict[tuple[int, int], int]]]:
    marker = (
        "function Dspecies = calc_species_deriv_dde("
        if is_dde
        else "function Dspecies = calc_species_deriv("
    )
    body = m_code.split(marker, 1)[1].split("\nend\n", 1)[0]
    imm: dict[int, dict[int, int]] = {}
    delayed: dict[int, dict[tuple[int, int], int]] = {}
    for line in body.splitlines():
        m = re.match(r"^\s*Dspecies\((\d+)\)\s*=\s*(.+?);\s*(?:%.*)?$", line)
        if not m:
            continue
        sp_idx = int(m.group(1)) - 1
        rhs = m.group(2).strip()
        sp_imm: dict[int, int] = {}
        sp_del: dict[tuple[int, int], int] = {}
        for sign, term in _split_top_level_sum(rhs):
            rm = re.fullmatch(r"(?:(\d+)\s*\*\s*)?ratelaws\((\d+)\)", term)
            if rm:
                coeff = sign * (int(rm.group(1)) if rm.group(1) else 1)
                rxn_idx = int(rm.group(2)) - 1
                sp_imm[rxn_idx] = sp_imm.get(rxn_idx, 0) + coeff
                continue
            dm = re.fullmatch(
                r"(?:(\d+)\s*\*\s*)?delayed_ratelaws\((\d+),\s*(\d+)\)", term
            )
            assert dm, f"Unexpected MATLAB Dspecies term: {term!r}"
            coeff = sign * (int(dm.group(1)) if dm.group(1) else 1)
            rxn_idx = int(dm.group(2)) - 1
            lag_idx = int(dm.group(3)) - 1
            key = (lag_idx, rxn_idx)
            sp_del[key] = sp_del.get(key, 0) + coeff
        sp_imm = {k: v for k, v in sp_imm.items() if v != 0}
        sp_del = {k: v for k, v in sp_del.items() if v != 0}
        if sp_imm:
            imm[sp_idx] = sp_imm
        if sp_del:
            delayed[sp_idx] = sp_del
    return imm, delayed


def test_python_export_execution_rhs_and_observables_parity(tmp_path: Path) -> None:
    """Emitted Python dydt, calc_observables, and simulate match analytic values and native ODE."""
    source = """setOption("SpeciesObservables","CountUnique")
begin model
begin parameters
  V_ec 2.0
  V_pm 1.0
  V_cp 1.0
  k_dim 0.4
  k_split 0.5
  k_dec 0.25
end parameters
begin compartments
  EC 3 V_ec
  PM 2 V_pm EC
  CP 3 V_cp PM
end compartments
begin molecule types
  A(b)
  X()
  Y()
end molecule types
begin seed species
  @EC:A(b) 10.0
  @CP:A(b) 3.0
  @CP:X() 4.0
  @CP:Y() 0.0
end seed species
begin observables
  Molecules A_mol A()
  Molecules Dimer_pairs A(b!1).A(b!1)
  Species A_species_uniq A() A(b!1).A(b!1)
  Molecules A_ec @EC:A()
  Molecules A_cp @CP:A()
  Molecules XY_tot X() Y()
end observables
begin reaction rules
  dimerize: A(b)@EC + A(b)@EC -> A(b!1).A(b!1)@EC k_dim
  split_x: X()@CP -> Y()@CP + Y()@CP k_split
  decay_cp: A(b)@CP -> 0 k_dec
end reaction rules
end model
"""
    model = cpp.parse_string(source)
    network = cpp.generate_network(model)

    bngl_path = tmp_path / "proj_ode.bngl"
    bngl_path.write_text(
        source
        + "\nbegin actions\n"
        + "  generate_network({overwrite=>1})\n"
        + "  writeCPYfile({t_start=>0,t_end=>2,n_steps=>20,atol=>1e-12,rtol=>1e-10})\n"
        + "  writeMfile({t_start=>0,t_end=>2,n_steps=>20,atol=>1e-12,rtol=>1e-10})\n"
        + "end actions\n",
        encoding="utf-8",
    )
    bionetgen.load(str(bngl_path)).execute()

    py_path = tmp_path / "proj_ode_pyode.py"
    m_path = tmp_path / "proj_ode.m"
    mod = _load_exported_python(py_path, "proj_ode_pyode")

    # Map generated species indices using species_names and distinct initial amounts
    sp_strings = list(mod.species_names)
    y0 = list(mod.default_y0)
    idx_a_ec = next(
        i
        for i, (s, amt) in enumerate(zip(sp_strings, y0))
        if "A(b)" in s and "!" not in s and amt == 10.0
    )
    idx_aa_ec = next(i for i, s in enumerate(sp_strings) if "!" in s and "A(" in s)
    idx_a_cp = next(
        i
        for i, (s, amt) in enumerate(zip(sp_strings, y0))
        if "A(b)" in s and "!" not in s and amt == 3.0
    )
    idx_x_cp = next(i for i, s in enumerate(sp_strings) if "X()" in s)
    idx_y_cp = next(i for i, s in enumerate(sp_strings) if "Y()" in s)

    # 1) Direct probe of calc_observables and dydt on nonzero state vector
    probe = np.zeros(mod.N_SPECIES, dtype=float)
    probe[idx_a_ec] = 6.0
    probe[idx_aa_ec] = 2.5
    probe[idx_a_cp] = 1.5
    probe[idx_x_cp] = 3.0
    probe[idx_y_cp] = 4.0

    params = mod.default_parameters.copy()
    exprs = mod.calc_expressions(params, 0.0)
    obs_probe = mod.calc_observables(probe, exprs)

    # Expected observables:
    # - A_mol (Molecules, CountAll): 1*6.0 + 2*2.5 + 1*1.5 = 12.5
    # - Dimer_pairs (Molecules, CountAll, automorphisms=2): 2*2.5 = 5.0
    # - A_species_uniq (Species, CountUnique): 1*6.0 + 1*2.5 + 1*1.5 = 10.0
    # - A_ec (@EC:A()): 1*6.0 + 2*2.5 = 11.0
    # - A_cp (@CP:A()): 1*1.5 = 1.5
    # - XY_tot: 3.0 + 4.0 = 7.0
    obs_names = list(mod.observable_names)
    expected_obs_probe = {
        "A_mol": 12.5,
        "Dimer_pairs": 5.0,
        "A_species_uniq": 10.0,
        "A_ec": 11.0,
        "A_cp": 1.5,
        "XY_tot": 7.0,
    }
    for name, expected_val in expected_obs_probe.items():
        np.testing.assert_allclose(
            obs_probe[obs_names.index(name)], expected_val, rtol=1e-12, atol=1e-12
        )

    # Expected RHS on probe:
    # - dimerize rate = 0.5 * (k_dim / V_ec) * [A_ec]^2 = 0.5 * (0.4 / 2.0) * 36 = 3.6
    #   d[A_ec]/dt = -2 * 3.6 = -7.2, d[AA_ec]/dt = +3.6
    # - split_x rate = k_split * [X_cp] = 0.5 * 3.0 = 1.5
    #   d[X_cp]/dt = -1.5, d[Y_cp]/dt = +2 * 1.5 = +3.0
    # - decay_cp rate = k_dec * [A_cp] = 0.25 * 1.5 = 0.375
    #   d[A_cp]/dt = -0.375
    rhs_probe = mod.dydt(probe, 0.0, params)
    np.testing.assert_allclose(rhs_probe[idx_a_ec], -7.2, rtol=1e-12, atol=1e-12)
    np.testing.assert_allclose(rhs_probe[idx_aa_ec], 3.6, rtol=1e-12, atol=1e-12)
    np.testing.assert_allclose(rhs_probe[idx_a_cp], -0.375, rtol=1e-12, atol=1e-12)
    np.testing.assert_allclose(rhs_probe[idx_x_cp], -1.5, rtol=1e-12, atol=1e-12)
    np.testing.assert_allclose(rhs_probe[idx_y_cp], 3.0, rtol=1e-12, atol=1e-12)

    # 2) Trajectory parity against closed-form analytic solutions AND BNG3 native ODE
    times = np.linspace(0.0, 2.0, 21)
    t_out, _, obs_out = mod.simulate(times)
    np.testing.assert_allclose(t_out, times)

    k_eff = 0.4 / 2.0
    a_ec_exact = 10.0 / (1.0 + k_eff * 10.0 * times)
    aa_ec_exact = 0.5 * (10.0 - a_ec_exact)
    a_cp_exact = 3.0 * np.exp(-0.25 * times)
    x_cp_exact = 4.0 * np.exp(-0.5 * times)
    y_cp_exact = 8.0 * (1.0 - np.exp(-0.5 * times))

    expected_trajs = {
        "A_mol": 10.0 + a_cp_exact,
        "Dimer_pairs": 2.0 * aa_ec_exact,
        "A_species_uniq": a_ec_exact + aa_ec_exact + a_cp_exact,
        "A_ec": np.full_like(times, 10.0),
        "A_cp": a_cp_exact,
        "XY_tot": x_cp_exact + y_cp_exact,
    }
    native = cpp.simulate_ode(
        model, network, t_end=2.0, n_steps=20, atol=1e-12, rtol=1e-10
    )
    for name, expected_traj in expected_trajs.items():
        col = obs_names.index(name)
        np.testing.assert_allclose(obs_out[:, col], expected_traj, rtol=1e-7, atol=1e-8)
        np.testing.assert_allclose(
            obs_out[:, col], native["observables"][name], rtol=1e-6, atol=1e-7
        )

    # 3) Cross-exporter structural parity with MATLAB
    py_code = py_path.read_text(encoding="utf-8")
    m_code = m_path.read_text(encoding="utf-8")
    assert _parse_python_observables(py_code) == _parse_matlab_observables(m_code)
    assert _parse_python_stoich(py_code, is_dde=False) == _parse_matlab_stoich(
        m_code, is_dde=False
    )


def test_net_indexed_groups_python_and_matlab_parity(tmp_path: Path) -> None:
    """Loading a .net with weighted and empty groups exports equivalent Python and MATLAB."""
    net_path = tmp_path / "weighted_groups.net"
    net_path.write_text(
        """begin parameters
  1 k 1
end parameters
begin species
  1 A() 10
  2 B() 5
  3 C() 7
end species
begin reactions
  1 1 2 k
end reactions
begin groups
  1 G 1,2*2
  2 EmptyGroup
end groups
""",
        encoding="utf-8",
    )

    driver = tmp_path / "export_net.bngl"
    driver.write_text(
        f'readFile({{file=>"{net_path.as_posix()}"}})\n'
        'writeCPYfile({prefix=>"net_proj",t_start=>0,t_end=>1,n_steps=>10,atol=>1e-12,rtol=>1e-10})\n'
        'writeMfile({prefix=>"net_proj",t_start=>0,t_end=>1,n_steps=>10,atol=>1e-12,rtol=>1e-10})\n',
        encoding="utf-8",
    )
    bionetgen.load(str(driver)).execute()

    py_path = tmp_path / "net_proj_pyode.py"
    m_path = tmp_path / "net_proj.m"
    mod = _load_exported_python(py_path, "net_proj_pyode")

    assert list(mod.observable_names) == ["G", "EmptyGroup"]

    # Probe calc_observables directly
    exprs = mod.calc_expressions(mod.default_parameters, 0.0)
    obs_probe = mod.calc_observables(np.array([10.0, 5.0, 7.0]), exprs)
    np.testing.assert_allclose(obs_probe, [20.0, 0.0], rtol=1e-12, atol=1e-12)

    # Analytic trajectory: A(t)=10*exp(-t), B(t)=5+10*(1-exp(-t)), G(t)=30-10*exp(-t)
    times = np.linspace(0.0, 1.0, 11)
    _, y_out, obs_out = mod.simulate(times)
    np.testing.assert_allclose(y_out[:, 0], 10.0 * np.exp(-times), rtol=1e-7, atol=1e-8)
    np.testing.assert_allclose(
        y_out[:, 1], 5.0 + 10.0 * (1.0 - np.exp(-times)), rtol=1e-7, atol=1e-8
    )
    np.testing.assert_allclose(
        y_out[:, 2], np.full_like(times, 7.0), rtol=1e-12, atol=1e-12
    )
    np.testing.assert_allclose(
        obs_out[:, 0], 30.0 - 10.0 * np.exp(-times), rtol=1e-7, atol=1e-8
    )
    np.testing.assert_allclose(obs_out[:, 1], np.zeros_like(times), rtol=0, atol=1e-12)

    # Structural parity between Python and MATLAB calc_observables & calc_species_deriv
    py_code = py_path.read_text(encoding="utf-8")
    m_code = m_path.read_text(encoding="utf-8")
    py_groups = _parse_python_observables(py_code)
    m_groups = _parse_matlab_observables(m_code)
    assert py_groups == [{0: 1, 1: 2}, {}]
    assert m_groups == py_groups
    assert _parse_python_stoich(py_code, is_dde=False) == _parse_matlab_stoich(
        m_code, is_dde=False
    )


def test_ode_catalyst_cancellation_and_dde_cross_exporter_structural_parity(
    tmp_path: Path,
) -> None:
    """Python and MATLAB emit identical stoichiometry (including catalyst cancellation) and observables."""
    # 1) Multi-reaction ODE with catalyst cancellation and fixed species
    ode_source = """begin model
begin parameters
  k1 0.2
  k2 0.3
  k_cat 0.5
  k_fix 0.1
end parameters
begin molecule types
  A()
  B()
  C()
  Cat()
  Fix()
end molecule types
begin seed species
  A() 8
  B() 0
  C() 0
  Cat() 3
  $Fix() 2
end seed species
begin observables
  Molecules A_obs A()
  Molecules B_obs B()
  Molecules C_obs C()
  Molecules Cat_obs Cat()
end observables
begin reaction rules
  A() + A() -> B() k1
  B() -> C() + C() k2
  Cat() -> Cat() k_cat
  Cat() + A() -> Cat() + C() k_fix
  Fix() -> Fix() + C() k_fix
end reaction rules
end model
"""
    ode_bngl = tmp_path / "cat_ode.bngl"
    ode_bngl.write_text(
        ode_source
        + "\nbegin actions\n"
        + "  generate_network({overwrite=>1})\n"
        + "  writeCPYfile({t_start=>0,t_end=>2,n_steps=>10})\n"
        + "  writeMfile({t_start=>0,t_end=>2,n_steps=>10})\n"
        + "end actions\n",
        encoding="utf-8",
    )
    bionetgen.load(str(ode_bngl)).execute()

    ode_py_code = (tmp_path / "cat_ode_pyode.py").read_text(encoding="utf-8")
    ode_m_code = (tmp_path / "cat_ode.m").read_text(encoding="utf-8")
    ode_mod = _load_exported_python(tmp_path / "cat_ode_pyode.py", "cat_ode_pyode")

    ode_py_imm, ode_py_del = _parse_python_stoich(ode_py_code, is_dde=False)
    ode_m_imm, ode_m_del = _parse_matlab_stoich(ode_m_code, is_dde=False)
    assert ode_py_imm == ode_m_imm
    assert ode_py_del == ode_m_del == {}
    assert _parse_python_observables(ode_py_code) == _parse_matlab_observables(
        ode_m_code
    )

    # Catalyst Cat() and fixed $Fix() must have identically zero RHS
    sp_names = list(ode_mod.species_names)
    idx_cat = next(i for i, s in enumerate(sp_names) if "Cat()" in s)
    idx_fix = next(i for i, s in enumerate(sp_names) if "Fix()" in s)
    assert idx_cat not in ode_py_imm
    assert idx_fix not in ode_py_imm
    rhs = ode_mod.dydt(np.ones(ode_mod.N_SPECIES), 0.0, ode_mod.default_parameters)
    assert rhs[idx_cat] == 0.0
    assert rhs[idx_fix] == 0.0

    # 2) Consuming + non-consuming multi-delay DDE with delayed catalyst cancellation
    dde_source = """begin model
begin parameters
  tau1 1.0
  tau2 1.5
  k1 0.4
  k2 0.3
  k3 0.2
  k_cat 0.5
end parameters
begin molecule types
  G()
  M()
  A()
  B()
  C()
  CatNC()
end molecule types
begin seed species
  G() 2
  A() 10
  CatNC() 5
end seed species
begin observables
  Molecules G_obs G()
  Molecules M_obs M()
  Molecules A_obs A()
  Molecules B_obs B()
  Molecules C_obs C()
  Molecules CatNC_obs CatNC()
end observables
begin reaction rules
  G() -> G() + M() k1 delay=tau1 NonConsuming
  A() -> B() + B() k2 delay=tau2
  B() -> C() k3
  CatNC() -> CatNC() k_cat delay=tau1 NonConsuming
end reaction rules
end model
"""
    dde_model = cpp.parse_string(dde_source)
    dde_net = cpp.generate_network(dde_model)

    dde_bngl = tmp_path / "multi_dde.bngl"
    dde_bngl.write_text(
        dde_source
        + "\nbegin actions\n"
        + "  generate_network({overwrite=>1})\n"
        + "  writeCPYfile({t_start=>0,t_end=>4,n_steps=>20,atol=>1e-12,rtol=>1e-10})\n"
        + "  writeMfile({t_start=>0,t_end=>4,n_steps=>20,atol=>1e-12,rtol=>1e-10})\n"
        + "end actions\n",
        encoding="utf-8",
    )
    bionetgen.load(str(dde_bngl)).execute()

    dde_py_code = (tmp_path / "multi_dde_pyode.py").read_text(encoding="utf-8")
    dde_m_code = (tmp_path / "multi_dde.m").read_text(encoding="utf-8")
    dde_mod = _load_exported_python(tmp_path / "multi_dde_pyode.py", "multi_dde_pyode")

    # Cross-exporter structural parity for DDE stoichiometry and observable projections
    assert _parse_python_observables(dde_py_code) == _parse_matlab_observables(
        dde_m_code
    )
    dde_py_imm, dde_py_del = _parse_python_stoich(dde_py_code, is_dde=True)
    dde_m_imm, dde_m_del = _parse_matlab_stoich(dde_m_code, is_dde=True)
    assert dde_py_imm == dde_m_imm
    assert dde_py_del == dde_m_del

    # Verify non-consuming catalyst cancellation for G and CatNC
    dde_sp = list(dde_mod.species_names)
    idx_g = next(i for i, s in enumerate(dde_sp) if "G()" in s)
    idx_cat_nc = next(i for i, s in enumerate(dde_sp) if "CatNC()" in s)
    assert idx_g not in dde_py_imm and idx_g not in dde_py_del
    assert idx_cat_nc not in dde_py_imm and idx_cat_nc not in dde_py_del

    # Execute Python DDE and verify against analytic M(t), A(t), and native ODE
    times = np.linspace(0.0, 4.0, 21)
    _, _, obs_dde = dde_mod.simulate(times)
    native_dde = cpp.simulate_ode(
        dde_model, dde_net, t_end=4.0, n_steps=20, atol=1e-12, rtol=1e-10
    )
    for col, name in enumerate(dde_mod.observable_names):
        np.testing.assert_allclose(
            obs_dde[:, col], native_dde["observables"][name], rtol=1e-4, atol=1e-5
        )
    expected_m = np.where(times <= 1.0, 0.0, 2.0 * 0.4 * (times - 1.0))
    np.testing.assert_allclose(obs_dde[:, 1], expected_m, rtol=1e-5, atol=1e-6)
    np.testing.assert_allclose(
        obs_dde[:, 5], np.full_like(times, 5.0), rtol=1e-12, atol=1e-12
    )

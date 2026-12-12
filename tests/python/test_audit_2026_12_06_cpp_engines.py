"""Regression tests for Wave B C++ fixes from the 2026-12-06 Hlavacek-style audit."""

from __future__ import annotations

import concurrent.futures
import math
import os
import subprocess
from pathlib import Path

import pytest

import bionetgen
from bionetgen import _bionetgen_cpp as cpp


def _bng_cpp_path() -> Path:
    configured = os.environ.get("BNG_CPP")
    if configured:
        binary = Path(configured)
        assert binary.is_file(), f"BNG_CPP does not point to a binary: {binary}"
        return binary.resolve()

    repo_root = Path(__file__).resolve().parents[2]
    for directory in (
        Path(cpp.__file__).resolve().parent,
        repo_root / "build" / "cpp",
        repo_root / "build" / "cpp" / "Release",
    ):
        for name in ("bng_cpp", "bng_cpp.exe"):
            candidate = directory / name
            if candidate.is_file():
                return candidate
    pytest.fail(
        "bng_cpp executable not found beside the extension, in build/cpp, or via BNG_CPP"
    )


def test_a01_01_nfnext_negative_constant_base_power() -> None:
    """A01-01: (-2)^A_obs must not invert sign in NFnext."""
    bngl = """begin model
begin parameters
  kneg -2
end parameters
begin molecule types
  A()
  B()
end molecule types
begin seed species
  A() 2
  B() 0
end seed species
begin observables
  Molecules A_obs A()
  Molecules B_obs B()
end observables
begin functions
  r1() = (-2)^A_obs
  r2() = kneg^A_obs
end functions
begin reaction rules
  0 -> B() r1() + r2()
end reaction rules
end model"""
    m = bionetgen.BioNetGenModel(cpp.parse_string(bngl))
    res = m.simulate(method="nfnext", t_end=1.0, n_steps=5, seed=7)
    # r1() + r2() = 4 + 4 = 8 -> E[B(1)] = 8; before fix it was -4 + -4 = -8 -> 0
    assert float(res.observables["B_obs"][-1]) > 0.0


def test_a01_03_inline_triple_minus_not_stripped() -> None:
    """A01-03: Inline '---' in expressions must not silently turn into +5."""
    bngl = """begin model
begin parameters
  a ---5
end parameters
begin molecule types
  A()
end molecule types
begin seed species
  A() 1
end seed species
begin observables
  Molecules A_obs A()
end observables
begin reaction rules
end reaction rules
end model"""
    with pytest.raises((cpp.ParseError, RuntimeError, ValueError)):
        cpp.parse_string(bngl)


def test_a02_01_per_reactant_match_once_no_bleed() -> None:
    """A02-01 / BUG-A20-01: {MatchOnce} on reactant 1 must not smear onto reactant 2."""
    bngl = """begin model
begin parameters
  k 1.0
end parameters
begin molecule types
  A(a)
  B(b,s~0~1)
  C()
end molecule types
begin seed species
  A(a!1).A(a!1) 10
  B(b!1,s~0).B(b!1,s~0) 10
  C() 0
end seed species
begin observables
  Molecules C_obs C()
end observables
begin reaction rules
  {MatchOnce}A(a!+) + B(b!+,s~0) -> A(a!+) + B(b!+,s~1) + C() k
end reaction rules
end model"""
    m = cpp.parse_string(bngl)
    net = cpp.generate_network(m)
    rhs = cpp._validation_ode_rhs(m, net, 0.0, [10.0, 10.0, 0.0, 0.0, 0.0])
    # 10 A-dimers (MatchOnce -> 10) * 20 B(s~0) sites (not MatchOnce -> 20) * k=1 = 200/s
    assert float(rhs[2]) == pytest.approx(200.0, rel=1e-9)


def test_a02_05_multiple_include_reactants_disjunctive_or() -> None:
    """A02-05: Multiple include_reactants on same index must be OR, not AND."""
    bngl = """begin model
begin parameters
  k 1.0
end parameters
begin molecule types
  A(b)
  B(a)
  C(a)
  P()
end molecule types
begin seed species
  A(b!1).B(a!1) 10
  A(b!1).C(a!1) 10
  P() 0
end seed species
begin observables
  Molecules P_obs P()
end observables
begin reaction rules
  A(b!+) -> A(b!+) + P() k include_reactants(1, B()) include_reactants(1, C())
end reaction rules
end model"""
    m = bionetgen.BioNetGenModel(cpp.parse_string(bngl))
    res = m.simulate(method="ode", t_end=1.0, n_steps=5)
    assert float(res.observables["P_obs"][-1]) == pytest.approx(20.0, rel=1e-4)


def test_a05_001_hill_resynthesis_independent_of_n_steps() -> None:
    """A05-001: Smooth Hill (n>=1) must stay independent of n_steps across depletion/resynthesis."""
    bngl = """begin model
begin parameters
  Vmax 10.0
  Kh 1.0
  n 2.0
  ksyn 2.0
end parameters
begin molecule types
  S()
  P()
end molecule types
begin seed species
  S() 0
  P() 0
end seed species
begin observables
  Molecules S_obs S()
  Molecules P_obs P()
end observables
begin reaction rules
  0 -> S() if(time > 1.0, ksyn, 0)
  S() -> P() Hill(Vmax, Kh, n)
end reaction rules
end model"""
    m = bionetgen.BioNetGenModel(cpp.parse_string(bngl))
    r1 = m.simulate(method="ode", t_end=3.0, n_steps=6)
    r2 = m.simulate(method="ode", t_end=3.0, n_steps=60)
    assert float(r1.observables["P_obs"][-1]) == pytest.approx(
        float(r2.observables["P_obs"][-1]), rel=1e-3
    )
    assert float(r1.observables["P_obs"][-1]) > 0.5


def test_a06_007_psa_prefactor_scaled_sat() -> None:
    """A06-007: PSA must not crash on prefactor-scaled 2*Sat(Vmax, Km)."""
    bngl = """begin model
begin parameters
  Vmax 5.0
  Km 2.0
end parameters
begin molecule types
  S()
  P()
end molecule types
begin seed species
  S() 50
  P() 0
end seed species
begin observables
  Molecules P_obs P()
end observables
begin reaction rules
  S() -> P() 2*Sat(Vmax, Km)
end reaction rules
end model"""
    m = bionetgen.BioNetGenModel(cpp.parse_string(bngl))
    res = m.simulate(method="psa", t_end=2.0, n_steps=10, seed=42)
    assert float(res.observables["P_obs"][-1]) > 0.0


def test_a09_01_totalrate_consistent_between_engine_and_net() -> None:
    """A09-01: TotalRate compartment rules stay consistent between NetWriter and OdeIntegrator."""
    bngl = """begin model
begin parameters
  V 10.0
  k0 2.0
  k2 3.0
end parameters
begin compartments
  CP 3 V
end compartments
begin molecule types
  A()
  B()
  C()
end molecule types
begin seed species
  A()@CP 5
  B()@CP 7
  C()@CP 0
end seed species
begin observables
  Molecules C_obs C()@CP
end observables
begin reaction rules
  R0: 0 -> C()@CP k0 TotalRate
  R2: A()@CP + B()@CP -> C()@CP k2 TotalRate
end reaction rules
end model"""
    m = cpp.parse_string(bngl)
    net = cpp.generate_network(m)
    rhs = cpp._validation_ode_rhs(m, net, 0.0, [5.0, 7.0, 0.0])
    # Per documented BNG3 TotalRate contract (test_engine_network_factor_agreement):
    # R0 = k0 = 2.0, R2 = k2 * A * B = 3 * 5 * 7 = 105.0 -> dC/dt = 107.0
    assert float(rhs[2]) == pytest.approx(107.0, rel=1e-9)


def test_a10_01_bifurcate_rejects_nf_method_instead_of_silent_ode(
    tmp_path: Path,
) -> None:
    """A10-01: bifurcate({method=>'nf'}) must not silently fall through to CVODE ODE."""
    bngl = """begin model
begin parameters
  k 1.0
end parameters
begin molecule types
  A()
end molecule types
begin seed species
  A() 10
end seed species
begin observables
  Molecules A_obs A()
end observables
begin reaction rules
  A() -> 0 k
end reaction rules
end model
bifurcate({parameter=>"k", par_min=>0.5, par_max=>2.0, n_scan_pts=>3, t_end=>1, method=>"nf"})
"""
    model_path = tmp_path / "bif_nf.bngl"
    model_path.write_text(bngl, encoding="utf-8")
    proc = subprocess.run(
        [str(_bng_cpp_path()), "--outdir", str(tmp_path), str(model_path)],
        capture_output=True,
        text=True,
        timeout=20,
    )
    assert proc.returncode != 0


def test_a11_03_exporters_handle_quotient_rem_and_t_call(tmp_path: Path) -> None:
    """A01-08 / A11-03: Python exporter emits valid executable code for quotient/rem/t()."""
    bngl = """begin model
begin parameters
  a 7
  b 3
end parameters
begin molecule types
  A()
  B()
end molecule types
begin seed species
  A() 10
  B() 0
end seed species
begin observables
  Molecules B_obs B()
end observables
begin functions
  r() = quotient(a, b) + rem(a, b) + 0.1 * t()
end functions
begin reaction rules
  A() -> B() r()
end reaction rules
end model
generate_network({overwrite=>1})
writeCPYfile()
"""
    model_path = tmp_path / "qrem.bngl"
    model_path.write_text(bngl, encoding="utf-8")
    proc = subprocess.run(
        [str(_bng_cpp_path()), "--outdir", str(tmp_path), str(model_path)],
        capture_output=True,
        text=True,
        timeout=20,
    )
    assert proc.returncode == 0, proc.stderr + proc.stdout
    py_files = list(tmp_path.glob("*_pyode.py"))
    assert py_files, "writeCPYfile did not produce *_pyode.py"
    code = py_files[0].read_text(encoding="utf-8")
    compile(code, str(py_files[0]), "exec")


def test_a12_05_native_sbml_reader_dynamic_compartment_assignment_rule(
    tmp_path: Path,
) -> None:
    """A12-05: Native SbmlReader must not silently freeze assignmentRule compartment size."""
    sbml = """<?xml version="1.0" encoding="UTF-8"?>
<sbml xmlns="http://www.sbml.org/sbml/level3/version2/core" level="3" version="2">
  <model id="dyn_comp">
    <listOfCompartments>
      <compartment id="c" spatialDimensions="3" size="1.0" constant="false"/>
    </listOfCompartments>
    <listOfSpecies>
      <species id="A" compartment="c" initialConcentration="2.0" hasOnlySubstanceUnits="false" boundaryCondition="false" constant="false"/>
    </listOfSpecies>
    <listOfRules>
      <assignmentRule variable="c">
        <math xmlns="http://www.w3.org/1998/Math/MathML">
          <apply><plus/><cn>1.0</cn><csymbol encoding="text" definitionURL="http://www.sbml.org/sbml/symbols/time">time</csymbol></apply>
        </math>
      </assignmentRule>
    </listOfRules>
    <listOfReactions>
      <reaction id="loss" reversible="false">
        <listOfReactants><speciesReference species="A" constant="true"/></listOfReactants>
        <kineticLaw><math xmlns="http://www.w3.org/1998/Math/MathML"><ci>A</ci></math></kineticLaw>
      </reaction>
    </listOfReactions>
  </model>
</sbml>"""
    xml_path = tmp_path / "dyn_comp.xml"
    xml_path.write_text(sbml, encoding="utf-8")
    res = cpp.io.read_sbml(str(xml_path), True)
    assert not res["success"]
    assert "assignmentRule targeting compartment 'c'" in res["error"]
    assert res["document_structure"] == {"species_count": 1, "reaction_count": 1}


def test_a17_02_net_code_injection_blocked_in_python_exporter(tmp_path: Path) -> None:
    """A17-02: Untrusted .net identifiers/expressions cannot inject Python statements."""
    net = """begin parameters
    1 k1 1.0; __import__('os').system('echo PWNED')
end parameters
begin species
    1 A() 10
    2 B() 0
end species
begin reactions
    1 1 2 k1
end reactions
begin groups
    1 A_obs 1
end groups
"""
    net_path = tmp_path / "evil.net"
    net_path.write_text(net, encoding="utf-8")
    bngl = f"""begin actions
readFile({{file=>"{net_path.name}"}})
writeCPYfile()
end actions
"""
    bngl_path = tmp_path / "run.bngl"
    bngl_path.write_text(bngl, encoding="utf-8")
    proc = subprocess.run(
        [str(_bng_cpp_path()), "--outdir", str(tmp_path), str(bngl_path)],
        capture_output=True,
        text=True,
        timeout=20,
    )
    # Must either reject the malicious .net or produce a file with no injected __import__
    py_files = list(tmp_path.glob("*_pyode.py"))
    if proc.returncode == 0 and py_files:
        assert "__import__" not in py_files[0].read_text(encoding="utf-8")


def test_a18_01_and_a18_02_concurrent_netgen_and_nfsim_no_segfault() -> None:
    """A18-01 & A18-02: Concurrent generate_network and simulate_nf must not crash."""
    bngl = """begin model
begin parameters
  kf 0.1
  kr 0.05
end parameters
begin molecule types
  A(b,s~0~1)
  B(a)
end molecule types
begin seed species
  A(b,s~0) 30
  B(a) 30
end seed species
begin observables
  Molecules Bound A(b!+)
end observables
begin reaction rules
  A(b) + B(a) <-> A(b!1).B(a!1) kf, kr
  A(s~0) -> A(s~1) 0.2
end reaction rules
end model"""

    def run_netgen(i: int) -> int:
        m = cpp.parse_string(bngl)
        net = cpp.generate_network(m)
        return int(net.num_species)

    def run_nfsim(i: int) -> float:
        m = cpp.parse_string(bngl)
        res = cpp.simulate_nf(m, t_end=0.5, n_steps=5, seed=i + 1, require_direct=True)
        return float(res["observables"]["Bound"][-1])

    with concurrent.futures.ThreadPoolExecutor(max_workers=4) as ex:
        net_counts = list(ex.map(run_netgen, range(8)))
        nf_vals = list(ex.map(run_nfsim, range(8)))
    assert all(c == net_counts[0] and c > 0 for c in net_counts)
    assert all(math.isfinite(v) and v >= 0.0 for v in nf_vals)


def test_a18_05_simulate_nf_rejects_cross_model_continuation_capsule() -> None:
    """A18-05: simulate_nf must reject a _continuation capsule from a different Model."""
    bngl1 = """begin model
begin molecule types
  A()
end molecule types
begin seed species
  A() 10
end seed species
begin observables
  Molecules A_obs A()
end observables
begin reaction rules
  A() -> 0 1.0
end reaction rules
end model"""
    bngl2 = """begin model
begin molecule types
  B()
end molecule types
begin seed species
  B() 50
end seed species
begin observables
  Molecules B_obs B()
end observables
begin reaction rules
  B() -> 0 0.5
end reaction rules
end model"""
    m1 = cpp.parse_string(bngl1)
    m2 = cpp.parse_string(bngl2)
    r1 = cpp.simulate_nf(m1, t_end=0.5, n_steps=5, seed=1, retain_state=True)
    cap = r1.get("_continuation")
    assert cap is not None
    with pytest.raises((ValueError, RuntimeError)):
        cpp.simulate_nf(m2, t_end=1.0, n_steps=5, seed=2, continuation=cap)


def test_a19_bug_01_nfsim_complex_zero_allows_bimolecular_reactions(
    tmp_path: Path,
) -> None:
    """A19-BUG-01: simulate({method=>'nf', complex=>0}) must not block 100% of bimolecular rules."""
    bngl = """begin model
begin parameters
  kf 0.1
end parameters
begin molecule types
  A(b)
  B(a)
end molecule types
begin seed species
  A(b) 50
  B(a) 50
end seed species
begin observables
  Molecules Bound A(b!+)
end observables
begin reaction rules
  A(b) + B(a) -> A(b!1).B(a!1) kf
end reaction rules
end model
simulate({method=>"nf", t_end=>1.0, n_steps=>10, complex=>0, seed=>7})
"""
    model_path = tmp_path / "c0.bngl"
    model_path.write_text(bngl, encoding="utf-8")
    proc = subprocess.run(
        [str(_bng_cpp_path()), "--outdir", str(tmp_path), str(model_path)],
        capture_output=True,
        text=True,
        timeout=20,
    )
    assert proc.returncode == 0, proc.stderr + proc.stdout
    gdat = (tmp_path / "c0.gdat").read_text(encoding="utf-8").strip().splitlines()
    last_bound = float(gdat[-1].split()[1])
    assert last_bound > 5.0


def test_bug_a20_03_delete_molecules_ring_no_2x_inflation() -> None:
    """BUG-A20-03: DeleteMolecules on a 2-bond ring must not inflate rate 2x."""
    bngl = """begin model
begin parameters
  k 1.0
end parameters
begin molecule types
  A(b,b)
  B(a,a)
end molecule types
begin seed species
  A(b!1,b!2).B(a!1,a!2) 10
end seed species
begin observables
  Molecules A_obs A()
  Molecules B_obs B()
end observables
begin reaction rules
  A(b!1).B(a!1) -> B(a) k DeleteMolecules
end reaction rules
end model"""
    m = cpp.parse_string(bngl)
    net = cpp.generate_network(m)
    # Only 1 reaction with rate k (not 2*k) for deleting the unique A in the ring
    rhs = cpp._validation_ode_rhs(m, net, 0.0, [10.0, 0.0])
    assert abs(float(rhs[0])) == pytest.approx(10.0, rel=1e-9)

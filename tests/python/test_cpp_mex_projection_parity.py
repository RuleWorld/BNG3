"""Compiled and executed parity tests for CppExportWriter and MexWriter projection."""

from __future__ import annotations

import shutil
import subprocess
from pathlib import Path

import numpy as np
import pytest
from _extdep import require_extension

require_extension()
import bionetgen
from bionetgen import _bionetgen_cpp as cpp

ROOT = Path(__file__).resolve().parents[2]

MEX_SHIM_HEADER = """#ifndef MEX_SHIM_H
#define MEX_SHIM_H
#include <stdio.h>
#include <stdlib.h>
typedef enum { mxREAL = 0 } mxComplexity;
typedef struct { double *data; size_t m, n; } mxArray;
#define mexPrintf printf
#define mexErrMsgTxt(msg) do { fprintf(stderr, "%s\\n", msg); exit(3); } while (0)
mxArray *mxCreateDoubleMatrix(size_t m, size_t n, mxComplexity c);
double *mxGetPr(const mxArray *a);
size_t mxGetNumberOfElements(const mxArray *a);
void *mxMalloc(size_t n);
void mxFree(void *p);
#endif
"""


def _find_sundials() -> tuple[Path, Path, list[Path]] | None:
    build = ROOT / "build" / "_deps" / "sundials-build"
    include = ROOT / "build" / "_deps" / "sundials-src" / "include"
    if not include.is_dir():
        cache = ROOT / "build" / "CMakeCache.txt"
        if cache.is_file():
            for line in cache.read_text(encoding="utf-8", errors="ignore").splitlines():
                if line.startswith("FETCHCONTENT_SOURCE_DIR_SUNDIALS:PATH="):
                    cand = Path(line.split("=", 1)[1].strip()) / "include"
                    if cand.is_dir():
                        include = cand
                        break
    libs = [
        build / "src/cvode/libsundials_cvode.a",
        build / "src/nvector/serial/libsundials_nvecserial.a",
        build / "src/sunnonlinsol/fixedpoint/libsundials_sunnonlinsolfixedpoint.a",
        build / "src/sunlinsol/dense/libsundials_sunlinsoldense.a",
        build / "src/sunlinsol/spgmr/libsundials_sunlinsolspgmr.a",
        build / "src/sunmatrix/dense/libsundials_sunmatrixdense.a",
        build / "src/sundials/libsundials_core.a",
    ]
    if (
        not (build / "include").is_dir()
        or not include.is_dir()
        or not all(lib.is_file() for lib in libs)
    ):
        return None
    return build, include, libs


def _fmt_vec(values: list[float]) -> str:
    return ", ".join(f"{float(v):.17g}" for v in values)


def _maybe_compile_and_run_cpp_export(
    cwd: Path,
    header_name: str,
    timepoints: list[float],
    species_init: list[float],
    parameters: list[float],
) -> tuple[np.ndarray, np.ndarray] | None:
    gpp = shutil.which("g++")
    sundials = _find_sundials()
    if gpp is None or sundials is None:
        return None
    build, include, libs = sundials

    harness = f"""#include "{header_name}"
#include <iomanip>
#include <iostream>
int main() {{
    vector<double> tp = {{{_fmt_vec(timepoints)}}};
    vector<double> si = {{{_fmt_vec(species_init)}}};
    vector<double> pa = {{{_fmt_vec(parameters)}}};
    const Result r = simulate(tp, si, pa);
    if (r.status != 0) {{
        std::cerr << "simulate status=" << r.status << "\\n";
        return 2;
    }}
    std::cout << std::setprecision(17);
    std::cout << r.species.size() << " " << r.observables.size() << " " << tp.size() << "\\n";
    for (size_t i = 0; i < r.species.size(); ++i) {{
        for (size_t j = 0; j < r.species[i].size(); ++j) {{
            if (j) std::cout << ",";
            std::cout << r.species[i][j];
        }}
        std::cout << "\\n";
    }}
    for (size_t i = 0; i < r.observables.size(); ++i) {{
        for (size_t j = 0; j < r.observables[i].size(); ++j) {{
            if (j) std::cout << ",";
            std::cout << r.observables[i][j];
        }}
        std::cout << "\\n";
    }}
    return 0;
}}
"""
    (cwd / "cpp_harness.cpp").write_text(harness, encoding="utf-8")
    binary = cwd / "cpp_harness"
    comp = subprocess.run(
        [
            gpp,
            "-std=c++17",
            "-pthread",
            "-I.",
            f"-I{include}",
            f"-I{build / 'include'}",
            "cpp_harness.cpp",
            *(str(lib) for lib in libs),
            "-lm",
            "-o",
            str(binary),
        ],
        cwd=cwd,
        capture_output=True,
        text=True,
    )
    assert comp.returncode == 0, f"C++ export compile failed:\n{comp.stderr}"
    run = subprocess.run([str(binary)], cwd=cwd, capture_output=True, text=True)
    assert run.returncode == 0, f"C++ export run failed:\n{run.stdout}\n{run.stderr}"

    lines = [line.strip() for line in run.stdout.strip().splitlines()]
    n_sp, n_obs, n_t = (int(tok) for tok in lines[0].split())
    sp = np.array([[float(x) for x in lines[1 + i].split(",")] for i in range(n_sp)]).T
    obs = np.array(
        [[float(x) for x in lines[1 + n_sp + i].split(",")] for i in range(n_obs)]
    ).T
    assert sp.shape == (n_t, n_sp)
    assert obs.shape == (n_t, n_obs)
    return sp, obs


def _maybe_compile_and_run_mex_shim(
    cwd: Path,
    mex_c_name: str,
    timepoints: list[float],
    species_init: list[float],
    parameters: list[float],
) -> tuple[np.ndarray, np.ndarray] | None:
    gpp = shutil.which("g++")
    if gpp is None:
        return None

    (cwd / "mex.h").write_text(MEX_SHIM_HEADER, encoding="utf-8")
    harness = f"""#include "mex.h"
#include <iomanip>
#include <iostream>
extern "C" {{
#include "{mex_c_name}"
}}
mxArray *mxCreateDoubleMatrix(size_t m, size_t n, mxComplexity) {{
    mxArray *a = (mxArray*)malloc(sizeof(mxArray));
    a->m = m; a->n = n; a->data = (double*)calloc(m * n, sizeof(double));
    return a;
}}
double *mxGetPr(const mxArray *a) {{ return a->data; }}
size_t mxGetNumberOfElements(const mxArray *a) {{ return a->m * a->n; }}
void *mxMalloc(size_t n) {{ return malloc(n); }}
void mxFree(void *p) {{ free(p); }}
int main() {{
    double tp[] = {{{_fmt_vec(timepoints)}}};
    double si[] = {{{_fmt_vec(species_init)}}};
    double pa[] = {{{_fmt_vec(parameters)}}};
    mxArray a0 = {{tp, 1, {len(timepoints)}}};
    mxArray a1 = {{si, 1, {len(species_init)}}};
    mxArray a2 = {{pa, 1, {len(parameters)}}};
    const mxArray *in[3] = {{&a0, &a1, &a2}};
    mxArray *out[2] = {{nullptr, nullptr}};
    mexFunction(2, out, 3, in);
    if (!out[0] || !out[1]) return 2;
    std::cout << std::setprecision(17);
    std::cout << out[0]->m << " " << out[1]->m << " " << out[0]->n << "\\n";
    for (size_t j = 0; j < out[0]->n; ++j) {{
        for (size_t i = 0; i < out[0]->m; ++i) {{
            if (i) std::cout << ",";
            std::cout << out[0]->data[j * out[0]->m + i];
        }}
        std::cout << "\\n";
    }}
    for (size_t j = 0; j < out[1]->n; ++j) {{
        for (size_t i = 0; i < out[1]->m; ++i) {{
            if (i) std::cout << ",";
            std::cout << out[1]->data[j * out[1]->m + i];
        }}
        std::cout << "\\n";
    }}
    return 0;
}}
"""
    (cwd / "mex_harness.cpp").write_text(harness, encoding="utf-8")
    binary = cwd / "mex_harness"
    comp = subprocess.run(
        [gpp, "-std=c++17", "-w", "-I.", "mex_harness.cpp", "-lm", "-o", str(binary)],
        cwd=cwd,
        capture_output=True,
        text=True,
    )
    assert comp.returncode == 0, f"MEX shim compile failed:\n{comp.stderr}"
    run = subprocess.run([str(binary)], cwd=cwd, capture_output=True, text=True)
    assert run.returncode == 0, f"MEX shim run failed:\n{run.stdout}\n{run.stderr}"

    lines = [line.strip() for line in run.stdout.strip().splitlines()]
    n_sp, n_obs, n_t = (int(tok) for tok in lines[0].split())
    sp = np.array([[float(x) for x in lines[1 + j].split(",")] for j in range(n_t)])
    obs = np.array(
        [[float(x) for x in lines[1 + n_t + j].split(",")] for j in range(n_t)]
    )
    assert sp.shape == (n_t, n_sp)
    assert obs.shape == (n_t, n_obs)
    return sp, obs


def _maybe_compile_and_run_octave_mex(
    cwd: Path,
    mex_c_name: str,
    timepoints: list[float],
    species_init: list[float],
    parameters: list[float],
) -> tuple[np.ndarray, np.ndarray] | None:
    mkoctfile = shutil.which("mkoctfile")
    octave = shutil.which("octave")
    if mkoctfile is None or octave is None:
        return None
    func_name = Path(mex_c_name).stem
    comp = subprocess.run(
        [mkoctfile, "--mex", mex_c_name],
        cwd=cwd,
        capture_output=True,
        text=True,
    )
    assert (
        comp.returncode == 0
    ), f"mkoctfile --mex failed:\n{comp.stdout}\n{comp.stderr}"
    eval_code = (
        f"addpath('{cwd}'); "
        f"tp = [{_fmt_vec(timepoints)}]; "
        f"si = [{_fmt_vec(species_init)}]; "
        f"pa = [{_fmt_vec(parameters)}]; "
        f"[sp, obs] = {func_name}(tp, si, pa); "
        f"dlmwrite('{cwd}/oct_sp.csv', sp', 'precision', '%.17g'); "
        f"dlmwrite('{cwd}/oct_obs.csv', obs', 'precision', '%.17g');"
    )
    run = subprocess.run(
        [octave, "--no-gui", "--quiet", "--eval", eval_code],
        cwd=cwd,
        capture_output=True,
        text=True,
    )
    assert run.returncode == 0, f"Octave MEX run failed:\n{run.stdout}\n{run.stderr}"
    sp = np.atleast_2d(np.loadtxt(cwd / "oct_sp.csv", delimiter=","))
    obs = np.atleast_2d(np.loadtxt(cwd / "oct_obs.csv", delimiter=","))
    return sp, obs


def test_cpp_and_mex_compartments_dimer_countunique_analytic_parity(
    tmp_path: Path,
) -> None:
    """Compiled C++ CVODE and MEX exports match analytic laws and native ODE."""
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
    bngl_path = tmp_path / "proj_ode.bngl"
    bngl_path.write_text(
        source
        + "\nbegin actions\n"
        + "  generate_network({overwrite=>1})\n"
        + "  writeCPPfile({t_start=>0,t_end=>2,n_steps=>20,atol=>1e-12,rtol=>1e-10})\n"
        + "  writeMEXfile({t_start=>0,t_end=>2,n_steps=>20,atol=>1e-10,rtol=>1e-8,stiff=>0})\n"
        + "end actions\n",
        encoding="utf-8",
    )
    bionetgen.load(str(bngl_path)).execute()

    model = cpp.parse_string(source)
    network = cpp.generate_network(model)
    timepoints = list(np.linspace(0.0, 2.0, 21))
    species_init = list(network.species_initial_amounts)
    parameters = [2.0, 1.0, 1.0, 0.4, 0.5, 0.25]

    native = cpp.simulate_ode(
        model, network, t_end=2.0, n_steps=20, atol=1e-12, rtol=1e-10
    )
    obs_names = ["A_mol", "Dimer_pairs", "A_species_uniq", "A_ec", "A_cp", "XY_tot"]
    native_obs = np.column_stack([native["observables"][name] for name in obs_names])

    t = np.array(timepoints)
    a_ec_exact = 10.0 / (1.0 + 2.0 * t)
    aa_ec_exact = 0.5 * (10.0 - a_ec_exact)
    a_cp_exact = 3.0 * np.exp(-0.25 * t)
    x_exact = 4.0 * np.exp(-0.5 * t)
    y_exact = 8.0 * (1.0 - np.exp(-0.5 * t))
    expected_obs = np.column_stack(
        [
            a_ec_exact + 2.0 * aa_ec_exact + a_cp_exact,
            2.0 * aa_ec_exact,
            a_ec_exact + aa_ec_exact + a_cp_exact,
            a_ec_exact + 2.0 * aa_ec_exact,
            a_cp_exact,
            x_exact + y_exact,
        ]
    )

    cpp_res = _maybe_compile_and_run_cpp_export(
        tmp_path, "proj_ode_cvode.h", timepoints, species_init, parameters
    )
    if cpp_res is not None:
        _, cpp_obs = cpp_res
        np.testing.assert_allclose(cpp_obs, expected_obs, rtol=1e-7, atol=1e-8)
        np.testing.assert_allclose(cpp_obs, native_obs, rtol=1e-7, atol=1e-8)

    mex_res = _maybe_compile_and_run_mex_shim(
        tmp_path, "proj_ode_mex.c", timepoints, species_init, parameters
    )
    if mex_res is not None:
        _, mex_obs = mex_res
        np.testing.assert_allclose(mex_obs, expected_obs, rtol=1e-6, atol=1e-7)
        np.testing.assert_allclose(mex_obs, native_obs, rtol=1e-6, atol=1e-7)

    oct_res = _maybe_compile_and_run_octave_mex(
        tmp_path, "proj_ode_mex.c", timepoints, species_init, parameters
    )
    if oct_res is not None:
        _, oct_obs = oct_res
        np.testing.assert_allclose(oct_obs, expected_obs, rtol=1e-6, atol=1e-7)


def test_cpp_and_mex_catalyst_cancellation_analytic_parity(tmp_path: Path) -> None:
    """Catalyst zero-net stoichiometry cancels cleanly in compiled C++ and MEX exports."""
    source = """begin model
begin parameters
  k 0.3
end parameters
begin molecule types
  E()
  S()
  P()
end molecule types
begin seed species
  E() 2.0
  S() 10.0
  P() 0.0
end seed species
begin observables
  Molecules E_obs E()
  Molecules S_obs S()
  Molecules P_obs P()
end observables
begin reaction rules
  cat: E() + S() -> E() + P() k
end reaction rules
end model
begin actions
  generate_network({overwrite=>1})
  writeCPPfile({t_start=>0,t_end=>2,n_steps=>20,atol=>1e-12,rtol=>1e-10})
  writeMEXfile({t_start=>0,t_end=>2,n_steps=>20,atol=>1e-10,rtol=>1e-8,stiff=>0})
end actions
"""
    bngl_path = tmp_path / "cat_ode.bngl"
    bngl_path.write_text(source, encoding="utf-8")
    bionetgen.load(str(bngl_path)).execute()

    timepoints = list(np.linspace(0.0, 2.0, 21))
    species_init = [2.0, 10.0, 0.0]
    parameters = [0.3]
    t = np.array(timepoints)
    expected_obs = np.column_stack(
        [
            np.full_like(t, 2.0),
            10.0 * np.exp(-0.6 * t),
            10.0 * (1.0 - np.exp(-0.6 * t)),
        ]
    )

    cpp_res = _maybe_compile_and_run_cpp_export(
        tmp_path, "cat_ode_cvode.h", timepoints, species_init, parameters
    )
    if cpp_res is not None:
        _, cpp_obs = cpp_res
        np.testing.assert_allclose(cpp_obs, expected_obs, rtol=1e-7, atol=1e-8)

    mex_res = _maybe_compile_and_run_mex_shim(
        tmp_path, "cat_ode_mex.c", timepoints, species_init, parameters
    )
    if mex_res is not None:
        _, mex_obs = mex_res
        np.testing.assert_allclose(mex_obs, expected_obs, rtol=1e-6, atol=1e-7)

    oct_res = _maybe_compile_and_run_octave_mex(
        tmp_path, "cat_ode_mex.c", timepoints, species_init, parameters
    )
    if oct_res is not None:
        _, oct_obs = oct_res
        np.testing.assert_allclose(oct_obs, expected_obs, rtol=1e-6, atol=1e-7)


def test_cpp_and_mex_net_indexed_and_empty_groups_analytic_parity(
    tmp_path: Path,
) -> None:
    """Compiled C++ and MEX exports preserve .net indexed weighted and empty groups."""
    net_path = tmp_path / "net_idx.net"
    net_path.write_text(
        """begin parameters
  1 k1 0.5
end parameters
begin species
  1 A() 10.0
  2 B() 0.0
end species
begin reactions
  1 1 2 k1
end reactions
begin groups
  1 WeightedAB 2*1,3*2
  2 EmptyGroup
end groups
""",
        encoding="utf-8",
    )
    bngl_path = tmp_path / "net_idx.bngl"
    bngl_path.write_text(
        f'readFile({{file=>"{net_path}"}})\n'
        "writeCPPfile({t_start=>0,t_end=>2,n_steps=>20,atol=>1e-12,rtol=>1e-10})\n"
        "writeMEXfile({t_start=>0,t_end=>2,n_steps=>20,atol=>1e-10,rtol=>1e-8,stiff=>0})\n",
        encoding="utf-8",
    )
    bionetgen.load(str(bngl_path)).execute()

    timepoints = list(np.linspace(0.0, 2.0, 21))
    species_init = [10.0, 0.0]
    parameters = [0.5]
    t = np.array(timepoints)
    a = 10.0 * np.exp(-0.5 * t)
    b = 10.0 * (1.0 - np.exp(-0.5 * t))
    expected_obs = np.column_stack([2.0 * a + 3.0 * b, np.zeros_like(t)])

    cpp_res = _maybe_compile_and_run_cpp_export(
        tmp_path, "net_idx_cvode.h", timepoints, species_init, parameters
    )
    if cpp_res is not None:
        _, cpp_obs = cpp_res
        np.testing.assert_allclose(cpp_obs, expected_obs, rtol=1e-7, atol=1e-8)

    mex_res = _maybe_compile_and_run_mex_shim(
        tmp_path, "net_idx_mex.c", timepoints, species_init, parameters
    )
    if mex_res is not None:
        _, mex_obs = mex_res
        np.testing.assert_allclose(mex_obs, expected_obs, rtol=1e-6, atol=1e-7)

    oct_res = _maybe_compile_and_run_octave_mex(
        tmp_path, "net_idx_mex.c", timepoints, species_init, parameters
    )
    if oct_res is not None:
        _, oct_obs = oct_res
        np.testing.assert_allclose(oct_obs, expected_obs, rtol=1e-6, atol=1e-7)

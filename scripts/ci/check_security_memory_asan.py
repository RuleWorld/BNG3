#!/usr/bin/env python3
"""Run security, memory-safety, and UB regression checks against an ASan+UBSan bng_cpp binary."""

from __future__ import annotations

import argparse
import os
from pathlib import Path
import subprocess
import sys
import tempfile

SANITIZER_MARKERS = (
    "AddressSanitizer",
    "UndefinedBehaviorSanitizer",
    "runtime error:",
    "SUMMARY: Sanitizer",
)


def _run_case(
    bng_cpp: Path,
    workdir: Path,
    args: list[str],
    *,
    expect_ok: bool | None = None,
    timeout: int = 20,
) -> subprocess.CompletedProcess[str]:
    env = dict(os.environ)
    env.setdefault("ASAN_OPTIONS", "detect_leaks=0:halt_on_error=1:abort_on_error=1")
    env.setdefault("UBSAN_OPTIONS", "print_stacktrace=1:halt_on_error=1")
    proc = subprocess.run(
        [str(bng_cpp), *args],
        cwd=workdir,
        env=env,
        capture_output=True,
        text=True,
        timeout=timeout,
        check=False,
    )
    combined = f"{proc.stdout}\n{proc.stderr}"
    if proc.returncode < 0:
        raise AssertionError(
            f"signal crash (rc={proc.returncode}) for args={args}:\n{combined[-1000:]}"
        )
    for marker in SANITIZER_MARKERS:
        if marker in combined:
            raise AssertionError(
                f"sanitizer violation ({marker}) for args={args}:\n{combined[-1000:]}"
            )
    if expect_ok is True and proc.returncode != 0:
        raise AssertionError(
            f"expected success (rc=0), got rc={proc.returncode} for args={args}:\n{combined[-1000:]}"
        )
    if expect_ok is False and proc.returncode == 0:
        raise AssertionError(
            f"expected rejection (rc!=0), got rc=0 for args={args}:\n{combined[-1000:]}"
        )
    return proc


def run_all_checks(bng_cpp: Path) -> int:
    with tempfile.TemporaryDirectory(prefix="bng3_asan_sec_") as tmp:
        root = Path(tmp)

        # 1. MEM-01: Out-of-bounds species index in .net must fail cleanly (no heap OOB).
        d1 = root / "mem01_net_oob"
        d1.mkdir()
        (d1 / "bad.net").write_text(
            "begin parameters\n  1 k 1.0\nend parameters\n"
            "begin species\n  1 A() 10\nend species\n"
            "begin reactions\n  1 999999 1 k\nend reactions\n"
            "begin groups\n  1 Atot 1\nend groups\n",
            encoding="utf-8",
        )
        (d1 / "driver.bngl").write_text(
            'readFile({file=>"bad.net"})\n' "simulate_ode({t_end=>1,n_steps=>5})\n",
            encoding="utf-8",
        )
        _run_case(bng_cpp, d1, ["driver.bngl"], expect_ok=False)

        # 2. MEM-02: Unsorted / NaN Tfun table must fail cleanly without OOB.
        d2 = root / "mem02_tfun"
        d2.mkdir()
        (d2 / "bad.tfun").write_text("# t val\n2.0 1.0\n1.0 2.0\n", encoding="utf-8")
        (d2 / "m.bngl").write_text(
            "begin model\n"
            "begin molecule types\n  A()\nend molecule types\n"
            "begin seed species\n  A() 10\nend seed species\n"
            "begin observables\n  Molecules Atot A()\nend observables\n"
            "begin functions\n  f() = tfun('bad.tfun', time)\nend functions\n"
            "begin reaction rules\n  A() -> 0 f()\nend reaction rules\n"
            "end model\n"
            "generate_network({overwrite=>1})\n"
            'simulate({method=>"ode",t_end=>1,n_steps=>5})\n',
            encoding="utf-8",
        )
        _run_case(bng_cpp, d2, ["m.bngl"], expect_ok=False)

        # 3. MEM-03a: Deeply nested expression (>256 depth) must fail cleanly without stack overflow.
        d3 = root / "mem03_expr_depth"
        d3.mkdir()
        nested = "(" * 350 + "1" + ")" * 350
        (d3 / "deep.bngl").write_text(
            f"begin model\nbegin parameters\n  k {nested}\nend parameters\n"
            "begin molecule types\n  A()\nend molecule types\n"
            "begin seed species\n  A() 1\nend seed species\n"
            "end model\n",
            encoding="utf-8",
        )
        _run_case(bng_cpp, d3, ["deep.bngl"], expect_ok=False)

        # 4. MEM-03b: Deeply nested XML/SBML (>512 depth) must fail cleanly without stack overflow.
        d4 = root / "mem03_xml_depth"
        d4.mkdir()
        deep_xml = "<a/>"
        deep_xml = "<a>" * 600 + "</a>" * 600
        (d4 / "deep.xml").write_text(deep_xml, encoding="utf-8")
        (d4 / "m.bngl").write_text(
            'readFile({file=>"deep.xml"})\n',
            encoding="utf-8",
        )
        _run_case(bng_cpp, d4, ["m.bngl"], expect_ok=False)

        # 5. SEC-02: Output path traversal via prefix="../escape" must be blocked.
        d5 = root / "sec02_outdir"
        sub = d5 / "work"
        sub.mkdir(parents=True)
        (sub / "escape.bngl").write_text(
            "begin model\n"
            "begin parameters\n  k 1\nend parameters\n"
            "begin molecule types\n  A()\nend molecule types\n"
            "begin seed species\n  A() 10\nend seed species\n"
            "begin observables\n  Molecules Atot A()\nend observables\n"
            "begin reaction rules\n  A() -> 0 k\nend reaction rules\n"
            "end model\n"
            "generate_network({overwrite=>1})\n"
            'writeNetwork({prefix=>"../escaped",overwrite=>1})\n',
            encoding="utf-8",
        )
        _run_case(bng_cpp, sub, ["--outdir", str(sub), "escape.bngl"], expect_ok=False)
        assert not (d5 / "escaped.net").exists(), "path traversal wrote outside outdir"

        # 6. MEM-05: Negative n_steps must be rejected cleanly.
        d6 = root / "mem05_neg_steps"
        d6.mkdir()
        (d6 / "neg.bngl").write_text(
            "begin model\n"
            "begin parameters\n  k 1\nend parameters\n"
            "begin molecule types\n  A()\nend molecule types\n"
            "begin seed species\n  A() 10\nend seed species\n"
            "begin observables\n  Molecules Atot A()\nend observables\n"
            "begin reaction rules\n  A() -> 0 k\nend reaction rules\n"
            "end model\n"
            "generate_network({overwrite=>1})\n"
            'simulate({method=>"ode",t_end=>1,n_steps=>-10})\n',
            encoding="utf-8",
        )
        _run_case(bng_cpp, d6, ["neg.bngl"], expect_ok=False)

        # 8. L2-11-01: Flat binary expression chain (1+1+...+1) must fail cleanly without stack overflow.
        d8 = root / "l2_11_01_flat_chain"
        d8.mkdir()
        flat_chain = "+".join(["1"] * 2000)
        (d8 / "flat.bngl").write_text(
            f"begin model\nbegin parameters\n  k {flat_chain}\nend parameters\n"
            "begin molecule types\n  A()\nend molecule types\n"
            "begin seed species\n  A() 1\nend seed species\n"
            "end model\n",
            encoding="utf-8",
        )
        _run_case(bng_cpp, d8, ["flat.bngl"], expect_ok=False)

        # 9. L2-11-02: Large observable weight sum in SBML must not trigger UBSan signed int overflow.
        d9 = root / "l2_11_02_sbml_overflow"
        d9.mkdir()
        (d9 / "overflow.xml").write_text(
            '<?xml version="1.0" encoding="UTF-8"?>\n'
            '<sbml xmlns="http://www.sbml.org/sbml/level2/version4" level="2" version="4">\n'
            '  <model id="ovf">\n'
            '    <listOfCompartments><compartment id="c" size="1"/></listOfCompartments>\n'
            '    <listOfSpecies><species id="S1" compartment="c" initialAmount="1" name="A()"/></listOfSpecies>\n'
            '    <listOfParameters><parameter id="O1" constant="false"/></listOfParameters>\n'
            '    <listOfRules><assignmentRule variable="O1">\n'
            '      <math xmlns="http://www.w3.org/1998/Math/MathML">\n'
            "        <apply><plus/>\n"
            "          <apply><times/><cn>2000000000</cn><ci>S1</ci></apply>\n"
            "          <apply><times/><cn>2000000000</cn><ci>S1</ci></apply>\n"
            "        </apply>\n"
            "      </math>\n"
            "    </assignmentRule></listOfRules>\n"
            "  </model>\n"
            "</sbml>\n",
            encoding="utf-8",
        )
        (d9 / "driver.bngl").write_text(
            'readFile({file=>"overflow.xml"})\n', encoding="utf-8"
        )
        _run_case(bng_cpp, d9, ["driver.bngl"], expect_ok=True)

        # 10. L2-11-05: Cyclic compartment parent hierarchy must fail cleanly without hanging.
        d10 = root / "l2_11_05_comp_cycle"
        d10.mkdir()
        (d10 / "cycle.bngl").write_text(
            "begin model\n"
            "begin compartments\n  C1 3 1 C2\n  C2 2 1 C1\nend compartments\n"
            "begin molecule types\n  A()\nend molecule types\n"
            "begin seed species\n  @C1:A() 1\nend seed species\n"
            "end model\n",
            encoding="utf-8",
        )
        _run_case(bng_cpp, d10, ["cycle.bngl"], expect_ok=False)

        # 11. L2-11-08: Tfun table with NaN value must fail cleanly (not silently drop rows).
        d11 = root / "l2_11_08_tfun_nan"
        d11.mkdir()
        (d11 / "nan.tfun").write_text(
            "# t val\n0.0 1.0\n0.5 nan\n1.0 2.0\n", encoding="utf-8"
        )
        (d11 / "m.bngl").write_text(
            "begin model\n"
            "begin molecule types\n  A()\nend molecule types\n"
            "begin seed species\n  A() 10\nend seed species\n"
            "begin observables\n  Molecules Atot A()\nend observables\n"
            "begin functions\n  f() = tfun('nan.tfun', time)\nend functions\n"
            "begin reaction rules\n  A() -> 0 f()\nend reaction rules\n"
            "end model\n"
            "generate_network({overwrite=>1})\n"
            'simulate({method=>"ode",t_end=>1,n_steps=>5})\n',
            encoding="utf-8",
        )
        _run_case(bng_cpp, d11, ["m.bngl"], expect_ok=False)

        # 12. L2-11-04: generate_hybrid_model --outdir confinement bypass must be blocked.
        d12 = root / "l2_11_04_hybrid_outdir"
        sub12 = d12 / "work"
        sub12.mkdir(parents=True)
        (sub12 / "hyb.bngl").write_text(
            "begin model\n"
            "begin parameters\n  k 1\n  kr 100\nend parameters\n"
            "begin molecule types\n  A()\nend molecule types\n"
            "begin seed species\n  A() 10\nend seed species\n"
            "begin population maps\n  A() -> Apop() kr\nend population maps\n"
            "begin reaction rules\n  A() -> 0 k\nend reaction rules\n"
            "end model\n"
            'generate_hybrid_model({prefix=>"../escaped_hyb",overwrite=>1})\n',
            encoding="utf-8",
        )
        _run_case(bng_cpp, sub12, ["--outdir", str(sub12), "hyb.bngl"], expect_ok=False)
        assert not (
            d12 / "escaped_hyb_hpp.bngl"
        ).exists(), "hybrid path traversal wrote outside outdir"

        # 13. Positive semantic smoke under ASan+UBSan: eBNGL |Aut(P)|, asymmetric homodimer,
        # explicit bond cardinality, compartments, ODE+SSA+PLA+PSA+NFnext.
        d7 = root / "sem_smoke"
        d7.mkdir()
        (d7 / "smoke.bngl").write_text(
            "begin model\n"
            "begin parameters\n"
            "  k 0.5\n"
            "  G_dim -2.0\n"
            "  Ea 1.0\n"
            "  phi 0.5\n"
            "end parameters\n"
            "begin molecule types\n"
            "  A(b,s~0~1~2)\n"
            "end molecule types\n"
            "begin seed species\n"
            "  A(b,s~0) 20\n"
            "end seed species\n"
            "begin observables\n"
            "  Molecules A0 A(s~0)\n"
            "  Molecules Dimer A(b!1).A(b!1)\n"
            "end observables\n"
            "begin energy patterns\n"
            "  A(b!1).A(b!1) G_dim\n"
            "end energy patterns\n"
            "begin reaction rules\n"
            "  A(b,s~0) + A(b,s~0) <-> A(b!1,s~0).A(b!1,s~0) Arrhenius(phi, Ea)\n"
            "  A(b,s~0) + A(b,s~0) -> A(b,s~1) + A(b,s~2) k\n"
            "end reaction rules\n"
            "end model\n"
            "generate_network({overwrite=>1})\n"
            'simulate({method=>"ode",t_end=>1,n_steps=>5})\n'
            'simulate({method=>"ssa",t_end=>1,n_steps=>5,seed=>42})\n'
            'simulate({method=>"pla",t_end=>1,n_steps=>5,seed=>42})\n'
            'simulate({method=>"psa",t_end=>1,n_steps=>5,seed=>42})\n'
            'simulate({method=>"nf",t_end=>1,n_steps=>5,seed=>42})\n',
            encoding="utf-8",
        )
        _run_case(bng_cpp, d7, ["smoke.bngl"], expect_ok=True)

        # 14. L3-11-01a: Deep 2,000-function dependency chain must fail cleanly (no stack overflow).
        d14 = root / "l3_11_01_deep_fn_chain"
        d14.mkdir()
        fn_lines = ["  f0() = 1"] + [
            f"  f{i}() = f{i - 1}() + 1" for i in range(1, 2000)
        ]
        (d14 / "deep_fn.bngl").write_text(
            "begin model\n"
            "begin molecule types\n  A()\nend molecule types\n"
            "begin seed species\n  A() 1\nend seed species\n"
            "begin observables\n  Molecules Atot A()\nend observables\n"
            "begin functions\n" + "\n".join(fn_lines) + "\nend functions\n"
            "begin reaction rules\n  A() -> 0 f1999()\nend reaction rules\n"
            "end model\n"
            "generate_network({overwrite=>1})\n"
            'simulate({method=>"ode",t_end=>1,n_steps=>2})\n',
            encoding="utf-8",
        )
        _run_case(bng_cpp, d14, ["deep_fn.bngl"], expect_ok=False)

        # 15. L3-11-01b: 28-level binary function DAG (2^28 blowup) must fail cleanly (no DoS hang).
        d15 = root / "l3_11_01_dag_fn"
        d15.mkdir()
        dag_lines = ["  g0() = 1"] + [
            f"  g{i}() = g{i - 1}() + g{i - 1}()" for i in range(1, 29)
        ]
        (d15 / "dag_fn.bngl").write_text(
            "begin model\n"
            "begin molecule types\n  A()\nend molecule types\n"
            "begin seed species\n  A() 1\nend seed species\n"
            "begin observables\n  Molecules Atot A()\nend observables\n"
            "begin functions\n" + "\n".join(dag_lines) + "\nend functions\n"
            "begin reaction rules\n  A() -> 0 g28()\nend reaction rules\n"
            "end model\n"
            "generate_network({overwrite=>1})\n"
            'simulate({method=>"ode",t_end=>1,n_steps=>2})\n',
            encoding="utf-8",
        )
        _run_case(bng_cpp, d15, ["dag_fn.bngl"], expect_ok=False)

        # 16. L3-11-02: generate_hybrid_model(suffix=>"../escape") --outdir bypass must be blocked.
        d16 = root / "l3_11_02_hybrid_suffix"
        sub16 = d16 / "work"
        sub16.mkdir(parents=True)
        (sub16 / "hyb_suf.bngl").write_text(
            "begin model\n"
            "begin parameters\n  k 1\n  kr 100\nend parameters\n"
            "begin molecule types\n  A()\nend molecule types\n"
            "begin seed species\n  A() 10\nend seed species\n"
            "begin population maps\n  A() -> Apop() kr\nend population maps\n"
            "begin reaction rules\n  A() -> 0 k\nend reaction rules\n"
            "end model\n"
            'generate_hybrid_model({suffix=>"../escaped_suf",overwrite=>1})\n',
            encoding="utf-8",
        )
        _run_case(
            bng_cpp, sub16, ["--outdir", str(sub16), "hyb_suf.bngl"], expect_ok=False
        )
        assert not any(
            d16.glob("*escaped_suf*")
        ), "hybrid suffix traversal wrote outside outdir"

        # 17. L3-11-03: Symlink inside --outdir pointing outside must be blocked.
        d17 = root / "l3_11_03_symlink_escape"
        sub17 = d17 / "work"
        outside17 = d17 / "outside"
        sub17.mkdir(parents=True)
        outside17.mkdir(parents=True)
        (sub17 / "link").symlink_to(outside17)
        (sub17 / "sym.bngl").write_text(
            "begin model\n"
            "begin parameters\n  k 1\nend parameters\n"
            "begin molecule types\n  A()\nend molecule types\n"
            "begin seed species\n  A() 10\nend seed species\n"
            "begin observables\n  Molecules Atot A()\nend observables\n"
            "begin reaction rules\n  A() -> 0 k\nend reaction rules\n"
            "end model\n"
            "generate_network({overwrite=>1})\n"
            'writeNetwork({prefix=>"link/escaped_sym",overwrite=>1})\n',
            encoding="utf-8",
        )
        _run_case(bng_cpp, sub17, ["--outdir", str(sub17), "sym.bngl"], expect_ok=False)
        assert not (
            outside17 / "escaped_sym.net"
        ).exists(), "symlink escape wrote outside outdir"

        # 18. L3-11-05: Cyclic zero-delay Zeno bng3_events cascade must fail cleanly (no hang).
        d18 = root / "l3_11_05_zeno"
        d18.mkdir()
        (d18 / "zeno.bngl").write_text(
            "begin model\n"
            "begin molecule types\n  A()\nend molecule types\n"
            "begin seed species\n  A() 1\nend seed species\n"
            "begin observables\n  Molecules Atot A()\nend observables\n"
            "begin reaction rules\n  A() -> A() 0\nend reaction rules\n"
            "begin bng3_events version 1\n"
            '  event "E1"\n'
            "    trigger: Atot >= 1\n"
            "    initial_value: false\n"
            "    persistent: true\n"
            "    use_values_from_trigger_time: true\n"
            "    assignment: Atot = 0\n"
            "  end event\n"
            '  event "E2"\n'
            "    trigger: Atot < 1\n"
            "    initial_value: true\n"
            "    persistent: true\n"
            "    use_values_from_trigger_time: true\n"
            "    assignment: Atot = 2\n"
            "  end event\n"
            "end bng3_events\n"
            "end model\n"
            'simulate({method=>"ode",t_end=>1,n_steps=>5})\n',
            encoding="utf-8",
        )
        zeno_proc = _run_case(bng_cpp, d18, ["zeno.bngl"], expect_ok=False)
        zeno_err = zeno_proc.stderr.lower()
        assert (
            "syntax errors" not in zeno_err and "net export" not in zeno_err
        ), f"zeno test did not reach runtime cascade guard: {zeno_proc.stderr}"

        # 19. L3-11-06: RK4/Euler max_step=>1e-300 must fail cleanly (no UBSan size_t overflow).
        d19 = root / "l3_11_06_rk4_maxstep"
        d19.mkdir()
        (d19 / "rk4.bngl").write_text(
            "begin model\n"
            "begin parameters\n  k 1\nend parameters\n"
            "begin molecule types\n  A()\nend molecule types\n"
            "begin seed species\n  A() 10\nend seed species\n"
            "begin observables\n  Molecules Atot A()\nend observables\n"
            "begin reaction rules\n  A() -> 0 k\nend reaction rules\n"
            "end model\n"
            "generate_network({overwrite=>1})\n"
            'simulate({method=>"ode",stepper=>"rk4",t_end=>1,n_steps=>5,max_step=>1e-300})\n',
            encoding="utf-8",
        )
        _run_case(bng_cpp, d19, ["rk4.bngl"], expect_ok=False)

        # 20. L3-11-07: writeMDL huge seed (1e20) must fail cleanly (no UBSan int overflow).
        d20 = root / "l3_11_07_mdl_overflow"
        d20.mkdir()
        (d20 / "mdl.bngl").write_text(
            "begin model\n"
            "begin molecule types\n  A()\nend molecule types\n"
            "begin seed species\n  A() 1e20\nend seed species\n"
            "begin observables\n  Molecules Atot A()\nend observables\n"
            "begin reaction rules\n  A() -> 0 1\nend reaction rules\n"
            "end model\n"
            "generate_network({overwrite=>1})\n"
            "writeMDL({})\n",
            encoding="utf-8",
        )
        _run_case(bng_cpp, d20, ["mdl.bngl"], expect_ok=False)

        # 21. L3-11-08: n_steps=>1e15 must fail cleanly (no OOM/UBSan overflow).
        d21 = root / "l3_11_08_huge_nsteps"
        d21.mkdir()
        (d21 / "nsteps.bngl").write_text(
            "begin model\n"
            "begin parameters\n  k 1\nend parameters\n"
            "begin molecule types\n  A()\nend molecule types\n"
            "begin seed species\n  A() 10\nend seed species\n"
            "begin observables\n  Molecules Atot A()\nend observables\n"
            "begin reaction rules\n  A() -> 0 k\nend reaction rules\n"
            "end model\n"
            "generate_network({overwrite=>1})\n"
            'simulate({method=>"ode",t_end=>1,n_steps=>1e15})\n',
            encoding="utf-8",
        )
        _run_case(bng_cpp, d21, ["nsteps.bngl"], expect_ok=False)

        # 22. L3-11-09: bng_cpp --parallel -1 must fail cleanly (no negative wraparound).
        d22 = root / "l3_11_09_parallel_neg"
        d22.mkdir()
        (d22 / "ok.bngl").write_text(
            "begin model\n"
            "begin molecule types\n  A()\nend molecule types\n"
            "begin seed species\n  A() 1\nend seed species\n"
            "end model\n",
            encoding="utf-8",
        )
        _run_case(bng_cpp, d22, ["--parallel", "-1", "ok.bngl"], expect_ok=False)

        # 23. L3-11-10: distrib_poisson(0) and distrib_poisson(1e30) in bng3_events must run cleanly (no UBSan).
        d23 = root / "l3_11_10_poisson"
        d23.mkdir()
        (d23 / "pois.bngl").write_text(
            "begin model\n"
            "begin molecule types\n  A()\n  B()\nend molecule types\n"
            "begin seed species\n  A() 10\n  B() 10\nend seed species\n"
            "begin observables\n  Molecules Atot A()\n  Molecules Btot B()\nend observables\n"
            "begin reaction rules\n  A() -> 0 0\nend reaction rules\n"
            "begin bng3_events version 1\n"
            '  event "E_zero"\n'
            "    trigger: time >= 0.25\n"
            "    initial_value: false\n"
            "    persistent: true\n"
            "    use_values_from_trigger_time: true\n"
            "    assignment: Atot = distrib_poisson(0)\n"
            "  end event\n"
            '  event "E_large"\n'
            "    trigger: time >= 0.5\n"
            "    initial_value: false\n"
            "    persistent: true\n"
            "    use_values_from_trigger_time: true\n"
            "    assignment: Btot = distrib_poisson(1e30)\n"
            "  end event\n"
            "end bng3_events\n"
            "end model\n"
            'simulate({method=>"ode",t_end=>1,n_steps=>4})\n',
            encoding="utf-8",
        )
        _run_case(bng_cpp, d23, ["pois.bngl"], expect_ok=True)

    print(
        "PASS: all 22 ASan+UBSan security, memory-safety, and semantic CLI checks passed"
    )
    return 0


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--bng-cpp", type=Path, required=True)
    args = parser.parse_args()
    if not args.bng_cpp.is_file():
        print(f"ERROR: bng_cpp binary not found: {args.bng_cpp}", file=sys.stderr)
        return 2
    return run_all_checks(args.bng_cpp.resolve())


if __name__ == "__main__":
    raise SystemExit(main())

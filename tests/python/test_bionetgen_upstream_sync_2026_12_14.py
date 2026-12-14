"""Regression tests for RuleWorld/bionetgen upstream sync (#376, #377, #378, #380)."""

from __future__ import annotations

import shutil
import subprocess
from pathlib import Path

import pytest

import bionetgen

REPO = Path(__file__).resolve().parents[2]


def _run_bngl(tmp_path: Path, name: str, bngl: str):
    path = tmp_path / f"{name}.bngl"
    path.write_text(bngl, encoding="utf-8")
    return bionetgen.run(str(path), out=str(tmp_path / f"{name}_out"), suppress=True)


def test_local_function_argument_shadowing_and_swap_issue_376(tmp_path):
    """Issue #376: child function argument bindings shadow outer variables without collision."""
    bngl = """
begin model
begin parameters
    x 10
    y 2
end parameters
begin molecule types
    A()
    B()
end molecule types
begin seed species
    A() 100
    B() 0
end seed species
begin observables
    Molecules A_obs A()
    Molecules B_obs B()
end observables
begin functions
    inner(x) = x + 1
    swapped(x, y) = 10 * x + y
    rate_shadow() = inner(3) + swapped(y, x)
end functions
begin reaction rules
    A() -> B() rate_shadow()
end reaction rules
end model
generate_network({overwrite=>1})
simulate({method=>"ode",t_end=>0.01,n_steps=>1})
"""
    result = _run_bngl(tmp_path, "issue376", bngl)
    net_files = list((tmp_path / "issue376_out").glob("*.net"))
    assert net_files, "expected generated .net file"
    # inner(3) = 4; swapped(y=2, x=10) = 10*2 + 10 = 30; total = 34
    # With A(0) = 100 and rate 34, A(0.01) = 100 * exp(-0.34) ~= 71.177
    a_final = float(result[0]["A_obs"][-1])
    assert abs(a_final - 100.0 * (2.718281828459045 ** (-0.34))) < 1e-2


def test_logical_and_evaluates_to_one_issue_377(tmp_path):
    """Issue #377: logical && evaluates to 1 for truthy operands, not the last operand."""
    bngl = """
begin model
begin parameters
    v_and2 2&&3
    v_and3 2&&3&&4
    v_and0 2&&0
    v_or   0||4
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
end model
generate_network({overwrite=>1})
"""
    _run_bngl(tmp_path, "issue377", bngl)
    net_files = list((tmp_path / "issue377_out").glob("*.net"))
    assert net_files
    net_text = net_files[0].read_text(encoding="utf-8")
    values = {}
    in_params = False
    for line in net_text.splitlines():
        s = line.strip()
        if s == "begin parameters":
            in_params = True
            continue
        if s == "end parameters":
            break
        if in_params and s and not s.startswith("#"):
            parts = s.split()
            if len(parts) >= 3:
                values[parts[1]] = float(parts[2])
    assert values["v_and2"] == pytest.approx(1.0)
    assert values["v_and3"] == pytest.approx(1.0)
    assert values["v_and0"] == pytest.approx(0.0)
    assert values["v_or"] == pytest.approx(1.0)


def test_simulate_nf_sample_times_with_equal_t_end_issue_378(tmp_path):
    """Issue #378: simulate_nf does not duplicate t_end when sample_times ends at t_end."""
    bngl = """
begin model
begin parameters
    k 1.0
end parameters
begin molecule types
    A()
    B()
end molecule types
begin seed species
    A() 20
    B() 0
end seed species
begin observables
    Molecules A_obs A()
    Molecules B_obs B()
end observables
begin reaction rules
    A() -> B() k
end reaction rules
end model
simulate_nf({t_end=>2,sample_times=>[0,1,2],seed=>1})
"""
    result = _run_bngl(tmp_path, "issue378", bngl)
    times = [float(t) for t in result[0]["time"]]
    assert times == pytest.approx([0.0, 1.0, 2.0])


def test_perl2_prepare_nfsim_sample_times_issue_378():
    """Issue #378: mirrored legacy/perl/Perl2/BNGAction.pm normalizes sample_times."""
    perl_lib = REPO / "legacy" / "perl" / "Perl2"
    bng_action_text = (perl_lib / "BNGAction.pm").read_text(encoding="utf-8")
    assert "sub _prepare_nfsim_sample_times" in bng_action_text
    perl = shutil.which("perl")
    if perl is None:
        return
    script = (
        "use strict; use warnings; use BNGModel; "
        "my ($te, $rel, $err) = BNGModel::_prepare_nfsim_sample_times([0, 1, 2, 3, 2], 0, 2); "
        "die $err if $err; "
        "print qq($te:@$rel\\n);"
    )
    proc = subprocess.run(
        [perl, f"-I{perl_lib}", "-e", script],
        capture_output=True,
        text=True,
        check=True,
    )
    assert proc.stdout.strip() == "2:0 1 2"


def test_valueless_parameter_declaration_rejected_issue_380(tmp_path):
    """Issue #380: parameter declaration without whitespace+value is rejected cleanly."""
    bngl = """
begin model
begin parameters
    kon12
end parameters
begin molecule types
    A()
end molecule types
begin seed species
    A() 1
end seed species
end model
"""
    path = tmp_path / "issue380.bngl"
    path.write_text(bngl, encoding="utf-8")
    with pytest.raises(Exception, match="Invalid parameter declaration|missing value"):
        bionetgen.run(str(path), out=str(tmp_path / "issue380_out"), suppress=True)

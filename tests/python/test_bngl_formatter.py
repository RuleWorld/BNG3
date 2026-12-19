"""Tests for canonical BNGL pretty-formatter with comment preservation (#1172)."""

from __future__ import annotations

from pathlib import Path
import subprocess

from bionetgen import _bionetgen_cpp as cpp

MESSY_BNGL = """\r
# Top-level header comment\r
\r
\r
begin model\r
  begin parameters\r
    kf    0.1   # forward rate\r
    k_reverse_long   0.05   # reverse rate\r
    # derived parameter\r
    k_sum   kf + k_reverse_long\r
  end parameters\r
\r
\r
  begin compartments\r
    EC 3 100\r
    PM 2 10 EC\r
    CP 3 50 PM\r
  end compartments\r
\r
  begin molecule types\r
    A(b,s~u~p)\r
    B(a)\r
  end molecule types\r
\r
  begin seed species\r
    @CP:A(b,s~u)   100   # initial A\r
    @CP:B(a)  50\r
  end seed species\r
\r
  begin observables\r
    Molecules   BoundAB   A(b!1).B(a!1)\r
    Species     FreeA     A(b,s~u)\r
  end observables\r
\r
  begin reaction rules\r
    Bind:   A(b) + B(a)   <->   A(b!1).B(a!1)   kf, k_reverse_long   # binding\r
    Phosph: A(s~u) -> A(s~p) k_sum\r
  end reaction rules\r
end model\r
\r
generate_network({overwrite=>1})\r
simulate({method=>"ode",t_end=>10,n_steps=>20})\r
"""


def test_format_bngl_preserves_comments_and_is_idempotent():
    formatted = cpp.io.format_bngl(MESSY_BNGL)
    assert "\r" not in formatted
    assert "\n\n\n" not in formatted
    assert formatted.endswith("\n")
    assert "# Top-level header comment" in formatted
    assert "# forward rate" in formatted
    assert "# reverse rate" in formatted
    assert "# derived parameter" in formatted
    assert "# initial A" in formatted
    assert "# binding" in formatted

    # Idempotence: format(format(src)) == format(src)
    formatted_twice = cpp.io.format_bngl(formatted)
    assert formatted_twice == formatted


def test_format_bngl_preserves_parsed_semantics():
    formatted = cpp.io.format_bngl(MESSY_BNGL)
    m_orig = cpp.parse_string(MESSY_BNGL)
    m_fmt = cpp.parse_string(formatted)

    assert len(m_orig.parameters) == len(m_fmt.parameters)
    assert len(m_orig.compartments) == len(m_fmt.compartments)
    assert len(m_orig.molecule_types) == len(m_fmt.molecule_types)
    assert len(m_orig.seed_species) == len(m_fmt.seed_species)
    assert len(m_orig.observables) == len(m_fmt.observables)
    assert len(m_orig.reaction_rules) == len(m_fmt.reaction_rules)

    net_orig = cpp.generate_network(m_orig)
    net_fmt = cpp.generate_network(m_fmt)
    assert net_orig.num_species == net_fmt.num_species
    assert net_orig.num_reactions == net_fmt.num_reactions


def test_format_bngl_quoted_hash_and_line_continuations():
    src = """begin model
begin parameters
  k1 1.0
end parameters
begin molecule types
  A(b)
  B(a)
end molecule types
begin seed species
  A(b) 10
  B(a) 10
end seed species
begin reaction rules
  R1: A(b) + B(a) -> \\
      A(b!1).B(a!1) k1
end reaction rules
end model
writeFile({suffix=>"#keep_hash"})
"""
    formatted = cpp.io.format_bngl(src)
    assert '"#keep_hash"' in formatted
    assert "\\\n" in formatted
    assert cpp.io.format_bngl(formatted) == formatted
    # Must still parse cleanly
    model = cpp.parse_string(formatted)
    assert len(model.reaction_rules) == 1


def test_format_bngl_options_and_empty_input():
    assert cpp.io.format_bngl("") == ""
    assert cpp.io.format_bngl("   \n\t\n") == ""

    stripped = cpp.io.format_bngl(MESSY_BNGL, preserve_comments=False)
    assert "# Top-level header comment" not in stripped
    assert "# forward rate" not in stripped
    assert cpp.io.format_bngl(stripped, preserve_comments=False) == stripped

    indented4 = cpp.io.format_bngl(MESSY_BNGL, indent_size=4, align_columns=False)
    assert "    kf 0.1" in indented4
    assert (
        cpp.io.format_bngl(indented4, indent_size=4, align_columns=False) == indented4
    )


def test_format_bngl_idempotent_across_repo_bngl_corpus():
    repo_root = Path(__file__).resolve().parents[2]
    bngl_files = sorted(repo_root.glob("tests/**/*.bngl"))[:25]
    assert bngl_files, "Expected .bngl corpus fixtures under tests/"
    checked = 0
    for path in bngl_files:
        try:
            src = path.read_text(encoding="utf-8")
        except UnicodeDecodeError:
            continue
        fmt1 = cpp.io.format_bngl(src)
        fmt2 = cpp.io.format_bngl(fmt1)
        assert fmt2 == fmt1, f"Formatter not idempotent on {path}"
        checked += 1
    assert checked > 0


def test_format_bngl_modifiers_and_cli(tmp_path: Path):
    src = """begin model
begin parameters
vmax 1.5
km 0.2
end parameters
begin molecule types
A()
B()
end molecule types
begin seed species
A() 10
end seed species
begin reaction rules
R_mm: A() -> B() MM(vmax,km) DeleteMolecules # michaelis-menten
R_cont: A() -> \\
  B() Sat(vmax,km)
end reaction rules
end model
"""
    formatted = cpp.io.format_bngl(src)
    assert "MM(vmax,km)" in formatted
    assert "DeleteMolecules" in formatted
    assert "Sat(vmax,km)" in formatted
    assert "# michaelis-menten" in formatted
    assert cpp.io.format_bngl(formatted) == formatted
    model = cpp.parse_string(formatted)
    assert len(model.reaction_rules) == 2

    repo_root = Path(__file__).resolve().parents[2]
    cli = repo_root / "build" / "cpp" / "bng_cpp"
    if cli.is_file():
        in_file = tmp_path / "sample.bngl"
        in_file.write_text(src, encoding="utf-8")
        proc = subprocess.run(
            [str(cli), "--format", str(in_file)],
            capture_output=True,
            text=True,
            check=False,
        )
        assert proc.returncode == 0
        assert proc.stdout == formatted

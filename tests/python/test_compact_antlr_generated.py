"""Guard: committed ANTLR C++ sources keep their compact static tables.

scripts/compact_antlr_generated.py shrinks the hosted WASM modules by storing
the serialized ATN as int16_t and name tables as const char* lists. Re-running
ANTLR silently reverts that; this check fails until the script is reapplied.
"""

import subprocess
import sys
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parents[2]
SCRIPT = REPO_ROOT / "scripts" / "compact_antlr_generated.py"


def test_generated_parser_tables_are_compacted():
    result = subprocess.run(
        [sys.executable, str(SCRIPT), "--check"],
        capture_output=True,
        text=True,
        check=False,
    )
    assert result.returncode == 0, result.stderr


def test_compaction_rewrites_fresh_antlr_output(tmp_path):
    sys.path.insert(0, str(SCRIPT.parent))
    try:
        from compact_antlr_generated import compact
    finally:
        sys.path.pop(0)
    fresh = (
        "namespace {\n\nstruct S final {\n"
        "  antlr4::atn::SerializedATNView serializedATN;\n};\n\n"
        "void init() {\n  auto d = make(\n    std::vector<std::string>{\n"
        '      "A", "B"\n    },\n    std::vector<std::string>{\n      ""\n    }\n  );\n'
        "  static const int32_t serializedATNSegment[] = {\n\t4,0,-1\n  };\n"
        "  staticData->serializedATN = antlr4::atn::SerializedATNView(serializedATNSegment, "
        "sizeof(serializedATNSegment) / sizeof(serializedATNSegment[0]));\n}\n}\n"
    )
    out = compact(fresh)
    assert "static const int16_t serializedATNSegment[]" in out
    assert "std::vector<int32_t> serializedATNStorage;" in out
    assert "SerializedATNView(staticData->serializedATNStorage)" in out
    assert out.count("bng3AntlrNames({") == 2
    assert "std::vector<std::string>{" not in out
    assert compact(out) == out

#!/usr/bin/env python3
"""Compact ANTLR4 C++ static tables in BNG3's generated lexer/parser sources.

ANTLR 4.13 emits each serialized ATN as a ``static const int32_t`` array and
each vocabulary/rule-name table as a ``std::vector<std::string>{...}``
initializer list.  In the hosted WASM modules that costs ~150 KB of data
(every ATN value fits in 16 bits) plus ~20 KB of per-element string
construction code per module.

This rewrite is behavior-preserving:

* ATN values are stored as ``int16_t`` (C++ rejects any narrowing literal, so
  an out-of-range value is a compile error) and widened once into an
  ``std::vector<int32_t>`` owned by the generator's static data, keeping
  ``getSerializedATN()`` valid for the process lifetime.
* Name tables are built from ``std::initializer_list<const char*>`` (the
  generated names contain no embedded NULs), yielding identical strings.

Run after regenerating ``cpp/parser/generated`` with ANTLR; the script is
idempotent and ``--check`` fails if a file still needs compaction.
"""

from __future__ import annotations

import argparse
import re
import sys
from pathlib import Path

GENERATED_DIR = Path(__file__).resolve().parents[1] / "cpp" / "parser" / "generated"
TARGETS = ("BNGLexer.cpp", "BNGParser.cpp")

HELPER = (
    "std::vector<std::string> bng3AntlrNames(std::initializer_list<const char*> names) {\n"
    "  return std::vector<std::string>(names.begin(), names.end());\n"
    "}\n"
    "\n"
)
VIEW_DECL = "  antlr4::atn::SerializedATNView serializedATN;\n"
STORAGE_DECL = "  std::vector<int32_t> serializedATNStorage;\n"
ATN_ARRAY_OLD = "static const int32_t serializedATNSegment[] = {"
ATN_ARRAY_NEW = "static const int16_t serializedATNSegment[] = {"
VIEW_ASSIGN_OLD = (
    "  staticData->serializedATN = antlr4::atn::SerializedATNView(serializedATNSegment, "
    "sizeof(serializedATNSegment) / sizeof(serializedATNSegment[0]));\n"
)
VIEW_ASSIGN_NEW = (
    "  staticData->serializedATNStorage.assign(std::begin(serializedATNSegment), "
    "std::end(serializedATNSegment));\n"
    "  staticData->serializedATN = antlr4::atn::SerializedATNView(staticData->serializedATNStorage);\n"
)
NAMES_BLOCK = re.compile(r"std::vector<std::string>\{\n(.*?)\n    \}(,?)\n", re.S)


def compact(text: str) -> str:
    """Return ``text`` with ATN and name tables compacted (idempotent)."""
    if ATN_ARRAY_NEW in text:
        return text
    for needle in (ATN_ARRAY_OLD, VIEW_ASSIGN_OLD, VIEW_DECL, "namespace {\n"):
        if text.count(needle) != 1:
            raise ValueError(f"expected exactly one occurrence of {needle!r}")
    if "\\0" in text or "\\x00" in text:
        raise ValueError(
            "embedded NUL escapes are not supported by const char* name tables"
        )
    text = text.replace(ATN_ARRAY_OLD, ATN_ARRAY_NEW)
    text = text.replace(VIEW_ASSIGN_OLD, VIEW_ASSIGN_NEW)
    text = text.replace(VIEW_DECL, STORAGE_DECL + VIEW_DECL)
    text = text.replace("namespace {\n", "namespace {\n\n" + HELPER, 1)
    text, count = NAMES_BLOCK.subn(
        lambda m: f"bng3AntlrNames({{\n{m.group(1)}\n    }}){m.group(2)}\n", text
    )
    if count == 0:
        raise ValueError("no std::vector<std::string> name tables found")
    return text


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument(
        "--check", action="store_true", help="fail if any file needs compaction"
    )
    parser.add_argument("--dir", type=Path, default=GENERATED_DIR)
    args = parser.parse_args(argv)
    stale = []
    for name in TARGETS:
        path = args.dir / name
        original = path.read_bytes().decode("utf-8")
        updated = compact(original)
        if updated == original:
            continue
        if args.check:
            stale.append(name)
        else:
            path.write_bytes(updated.encode("utf-8"))
            print(f"compacted {path}")
    if stale:
        print(
            f"needs compaction: {', '.join(stale)} (run {Path(__file__).name})",
            file=sys.stderr,
        )
        return 1
    return 0


if __name__ == "__main__":
    raise SystemExit(main())

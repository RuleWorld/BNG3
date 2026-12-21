#!/usr/bin/env python3
"""Code-to-Matrix Refusal Inventory Check for NFnext.

Statically extracts:
  1. Every ``refuse(...)`` message template in ``cpp/nfnext/src/from_bng.cpp``.
  2. Every NFcore-only option in ``ActionDispatch.cpp`` (``hasNfcoreOnlyControl``
     and ``runNfnextSimulation``'s ``nfcoreOnlyOption`` rejection list).

Verifies 1-to-1 correspondence against ``provenance/nfnext-refusal-inventory.json``
and confirms every referenced ``capability_id`` exists in
``provenance/capability-matrix.yml``.

Fails CI (<5s, no native build required) if:
  - A new ``refuse(...)`` or NFcore-only fallback option is added in C++ without
    being explicitly classified in ``provenance/nfnext-refusal-inventory.json``.
  - An inventoried refusal or fallback option is removed from C++ without
    removing it from ``provenance/nfnext-refusal-inventory.json`` (ratchet).
  - Any ``capability_id`` does not exist in ``provenance/capability-matrix.yml``.
"""

from __future__ import annotations

import argparse
import json
import re
import sys
from pathlib import Path
from typing import Any

REPO_ROOT = Path(__file__).resolve().parents[2]
FROM_BNG_CPP = REPO_ROOT / "cpp" / "nfnext" / "src" / "from_bng.cpp"
ACTION_DISPATCH_CPP = REPO_ROOT / "cpp" / "actions" / "ActionDispatch.cpp"
CAPABILITY_MATRIX = REPO_ROOT / "provenance" / "capability-matrix.yml"
INVENTORY_PATH = REPO_ROOT / "provenance" / "nfnext-refusal-inventory.json"

VALID_CATEGORIES = {
    "validation_error",
    "runtime_guard",
    "known_gap",
    "nfcore_cli_only",
    "feature_gate",
}


def extract_refusals(from_bng_path: Path) -> list[str]:
    """Extract sorted unique literal templates from all refuse(...) calls."""
    src = from_bng_path.read_text(encoding="utf-8")
    calls = re.findall(r"\brefuse\s*\(([^;]+?)\)\s*;", src, re.S)
    templates: set[str] = set()
    for call_body in calls:
        lits = re.findall(r'"([^"]*)"', call_body)
        if lits:
            templates.add("".join(lits))
        else:
            templates.add(f"<dynamic:{call_body.strip()}>")
    return sorted(templates)


def extract_action_dispatch_nfcore_controls(action_dispatch_path: Path) -> dict[str, list[str]]:
    """Extract NFcore-only option lists from ActionDispatch.cpp."""
    src = action_dispatch_path.read_text(encoding="utf-8")

    def _extract_brace_strings(anchor_regex: str) -> list[str]:
        m = re.search(anchor_regex, src, re.S)
        if not m:
            raise RuntimeError(f"Could not locate pattern {anchor_regex!r} in {action_dispatch_path}")
        return sorted(set(re.findall(r'"([^"]+)"', m.group(1))))

    routing_opts = _extract_brace_strings(
        r"hasNfcoreOnlyControl\s*=\s*\[&\]\(\)\s*\{.*?for\s*\(\s*const\s+char\*\s+opt\s*:\s*\{([^}]+)\}"
    )
    reject_opts = _extract_brace_strings(
        r"for\s*\(\s*const\s+char\*\s+nfcoreOnlyOption\s*:\s*\{([^}]+)\}"
    )
    return {
        "hasNfcoreOnlyControl_options": routing_opts,
        "runNfnextSimulation_rejected_options": reject_opts,
    }


def load_capability_ids(matrix_path: Path) -> set[str]:
    """Load valid capability IDs from provenance/capability-matrix.yml."""
    data = json.loads(matrix_path.read_text(encoding="utf-8"))
    return {row["id"] for row in data.get("rows", []) if isinstance(row, dict) and "id" in row}


def check_inventory(
    from_bng_path: Path = FROM_BNG_CPP,
    action_dispatch_path: Path = ACTION_DISPATCH_CPP,
    capability_matrix_path: Path = CAPABILITY_MATRIX,
    inventory_path: Path = INVENTORY_PATH,
) -> list[str]:
    """Return a list of human-readable error strings (empty means PASS)."""
    errors: list[str] = []
    if not inventory_path.is_file():
        return [f"Missing inventory file: {inventory_path}"]

    inv: dict[str, Any] = json.loads(inventory_path.read_text(encoding="utf-8"))
    valid_cap_ids = load_capability_ids(capability_matrix_path)

    live_refusals = set(extract_refusals(from_bng_path))
    inv_refusals_list = inv.get("refusals", [])
    inv_refusals: dict[str, dict[str, Any]] = {}
    for entry in inv_refusals_list:
        tpl = entry.get("template")
        if not isinstance(tpl, str):
            errors.append(f"Inventory refusal entry missing string 'template': {entry!r}")
            continue
        if tpl in inv_refusals:
            errors.append(f"Duplicate refusal template in inventory: {tpl!r}")
        inv_refusals[tpl] = entry
        cat = entry.get("category")
        if cat not in VALID_CATEGORIES:
            errors.append(f"Invalid category {cat!r} for refusal {tpl!r}")
        cap_id = entry.get("capability_id")
        if cap_id not in valid_cap_ids:
            errors.append(f"Unknown capability_id {cap_id!r} for refusal {tpl!r}")

    untracked_refusals = sorted(live_refusals - set(inv_refusals))
    stale_refusals = sorted(set(inv_refusals) - live_refusals)
    for tpl in untracked_refusals:
        errors.append(
            f"Untracked refuse() in from_bng.cpp (add to {inventory_path.name}): {tpl!r}"
        )
    for tpl in stale_refusals:
        errors.append(
            f"Stale refusal in {inventory_path.name} no longer present in from_bng.cpp (remove it): {tpl!r}"
        )

    live_controls = extract_action_dispatch_nfcore_controls(action_dispatch_path)
    for section in ("hasNfcoreOnlyControl_options", "runNfnextSimulation_rejected_options"):
        live_set = set(live_controls[section])
        inv_entries = inv.get(section, [])
        inv_map: dict[str, dict[str, Any]] = {}
        for entry in inv_entries:
            opt = entry.get("option")
            if not isinstance(opt, str):
                errors.append(f"Inventory {section} entry missing string 'option': {entry!r}")
                continue
            if opt in inv_map:
                errors.append(f"Duplicate option {opt!r} in {section}")
            inv_map[opt] = entry
            cat = entry.get("category")
            if cat not in VALID_CATEGORIES:
                errors.append(f"Invalid category {cat!r} for {section} option {opt!r}")
            cap_id = entry.get("capability_id")
            if cap_id not in valid_cap_ids:
                errors.append(f"Unknown capability_id {cap_id!r} for {section} option {opt!r}")

        for opt in sorted(live_set - set(inv_map)):
            errors.append(
                f"Untracked {section} option in ActionDispatch.cpp (add to {inventory_path.name}): {opt!r}"
            )
        for opt in sorted(set(inv_map) - live_set):
            errors.append(
                f"Stale {section} option in {inventory_path.name} no longer in ActionDispatch.cpp (remove it): {opt!r}"
            )

    return errors


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check", action="store_true", default=True, help="Verify inventory matches source")
    parser.add_argument("--inventory", type=Path, default=INVENTORY_PATH)
    args = parser.parse_args(argv)

    errors = check_inventory(inventory_path=args.inventory)
    if errors:
        print("NFnext refusal & fallback inventory check FAILED:", file=sys.stderr)
        for err in errors:
            print(f"  - {err}", file=sys.stderr)
        return 1

    live_refusals = extract_refusals(FROM_BNG_CPP)
    live_controls = extract_action_dispatch_nfcore_controls(ACTION_DISPATCH_CPP)
    print(
        f"NFnext refusal inventory PASS: {len(live_refusals)} refuse() templates, "
        f"{len(live_controls['hasNfcoreOnlyControl_options'])} routing controls, "
        f"{len(live_controls['runNfnextSimulation_rejected_options'])} rejected options accounted for."
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())

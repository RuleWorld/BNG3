"""Whole-repo contracts on `.github/workflows/*.yml`.

Two classes of defect live here, and both are the same shape: an *instrument
that reports success while measuring something else*.

1. **Duplicate YAML mapping keys.** PyYAML resolves them last-wins and says
   nothing. A workflow that wires a parity gate under a key it already used
   parses cleanly, `grep` finds both the intended module and the module that
   actually runs, and the gate is off. This happened once already in
   `parity.yml`; `tests/validation/test_parity_workflow_wiring.py` covers that
   one file. This module covers *every* workflow, because a duplicate key is
   invisible to any tool that does not raise on it.

2. **Vacuous pytest selectors.** `pytest -k "..."` that matches nothing exits
   5. Collecting selectors before the test matrix distinguishes stale or empty
   selections from broken collection. Every `-k`/`-m` a workflow passes is
   collected here and must select at least one test.

Neither check is a text search. A duplicate key cannot be seen by grepping,
and a selector's reachability cannot be seen by reading it.
"""

from __future__ import annotations

import re
import shlex
import subprocess
import sys
from pathlib import Path

import pytest
import yaml

from tests.workflow_yaml import (
    REPO,
    parse_workflow,
    parse_workflow_or_none,
    workflow_files,
)

VALIDATION_INI = "tests/validation/pytest.ini"

# --------------------------------------------------------------------------
# 1. Duplicate mapping keys
# --------------------------------------------------------------------------


def test_no_workflow_contains_duplicate_yaml_keys():
    """Every workflow must parse with no duplicate key at any depth.

    The failure this guards is silent by construction: the duplicate key is
    dropped by the loader, so a grep for the intended wiring still succeeds and
    the executed command belongs to the *other* module.
    """
    assert workflow_files(), "no workflows found; the check would be vacuous"
    offenders = []
    for path in workflow_files():
        try:
            parse_workflow(path)
        except yaml.constructor.ConstructorError as exc:
            offenders.append(
                f"{path.relative_to(REPO)}: {exc.problem} at {exc.problem_mark}"
            )
    assert not offenders, "duplicate YAML keys:\n" + "\n".join(offenders)


@pytest.mark.parametrize("path", workflow_files(), ids=lambda p: p.name)
def test_workflow_parses_and_declares_jobs(path: Path):
    """Each workflow must parse under the strict loader and define jobs."""
    doc = parse_workflow_or_none(path)
    assert doc is not None, (
        f"{path.name} does not parse; the cause is reported by "
        "test_no_workflow_contains_duplicate_yaml_keys"
    )
    assert isinstance(doc, dict), f"{path.name} did not parse to a mapping"
    assert doc.get("jobs"), f"{path.name} defines no jobs"


def test_biomodels_workflow_consumes_verified_no_sbml_as_negative_control():
    workflow = parse_workflow(REPO / ".github" / "workflows" / "sbml-conformance.yml")
    job = workflow["jobs"]["curated-biomodels"]
    steps = job["steps"]
    step = next(
        item
        for item in steps
        if item.get("name")
        == "Consume verified no-SBML archive evidence as a negative control"
    )

    assert (
        step["if"] == "inputs.biomodels_only_id == '' || inputs.biomodels_stage_replay"
    )
    assert "verified_non_sbml_archive_ids" in step["run"]
    assert "--source-bundle-receipt" in step["run"]
    assert "--offline" in step["run"]
    assert 'get("status") != "unsupported"' in step["run"]
    assert 'get("core_passed") is not False' in step["run"]
    assert 'get("modes")' in step["run"]
    assert 'get("harness_error_records") != 0' in step["run"]
    assert '"BIOMODELS_STAGE_REPLAY"' in step["run"]
    assert "BIOMD0000001075" in step["run"]


def test_biomodels_stage_replay_is_separate_from_positive_smoke():
    workflow = parse_workflow(REPO / ".github" / "workflows" / "sbml-conformance.yml")
    triggers = workflow.get("on", workflow.get(True))
    inputs = triggers["workflow_dispatch"]["inputs"]
    assert inputs["biomodels_stage_replay"]["type"] == "boolean"
    assert inputs["biomodels_stage_replay"]["default"] is False
    steps = workflow["jobs"]["curated-biomodels"]["steps"]
    input_guard = next(
        index
        for index, item in enumerate(steps)
        if item.get("name") == "Validate curated BioModels lane inputs"
    )
    source_install = next(
        index
        for index, item in enumerate(steps)
        if item.get("name") == "Install the pinned runtime and exact-source package"
    )
    assert input_guard < source_install
    assert "BIOMODELS_STAGE_REPLAY" in steps[input_guard]["env"]
    assert "BIOMODELS_ONLY_ID" in steps[input_guard]["env"]
    assert "exit 2" in steps[input_guard]["run"]
    replay = next(
        item
        for item in steps
        if item.get("name") == "Replay bounded BioModels stage-timeout cohort"
    )
    assert "--replay-cohort" in replay["run"]
    assert "--model-timeout 180" in replay["run"]
    assert "--jobs 3" in replay["run"]
    assert "partial_run" in replay["run"]
    assert 'report.get("core_passed") is not False' in replay["run"]
    assert 'report.get("supported_surface_passed") is not False' in replay["run"]
    assert 'status_counts["timeout"]' in replay["run"]
    assert 'status_counts["failed"]' in replay["run"]
    smoke = next(
        item
        for item in steps
        if item.get("name") == "Run one-model flat and atomized BioModels smoke"
    )
    assert "biomodels_stage_replay" in smoke["if"]
    assert "--artifacts-dir" in smoke["run"]
    full = next(
        item
        for item in steps
        if item.get("name") == "Run full flat and atomized BioModels corpus"
    )
    assert "biomodels_stage_replay" in full["if"]


# --------------------------------------------------------------------------
# 2. Vacuous pytest selectors
# --------------------------------------------------------------------------


def _logical_commands(run: str) -> list[str]:
    """Split a shell step into individual commands, joining `\\` continuations."""
    joined = run.replace("\\\n", " ")
    out = []
    for raw in joined.splitlines():
        line = raw.strip()
        if not line or line.startswith("#"):
            continue
        out.append(line)
    return out


def _pytest_argv(command: str) -> list[str] | None:
    """Return the pytest argv if this command invokes pytest, else None.

    Handles `VAR=v pytest ...` prefixes and both `pytest` and
    `python -m pytest` spellings.
    """
    try:
        tokens = shlex.split(command)
    except ValueError:
        return None
    while tokens and re.match(r"^[A-Za-z_][A-Za-z0-9_]*=", tokens[0]):
        tokens = tokens[1:]
    if not tokens:
        return None
    if tokens[0] == "pytest":
        return tokens[1:]
    if tokens[:3] == ["python", "-m", "pytest"]:
        return tokens[3:]
    return None


def _selectors(argv: list[str]) -> list[tuple[str, str]]:
    out = []
    for i, tok in enumerate(argv):
        if tok in ("-k", "-m") and i + 1 < len(argv):
            out.append((tok, argv[i + 1]))
        elif tok.startswith("-k=") or tok.startswith("-m="):
            out.append((tok[:2], tok[2:]))
    return out


def workflow_pytest_invocations() -> list[dict]:
    """Every pytest command any workflow runs, parsed out of the YAML."""
    found = []
    for path in workflow_files():
        doc = parse_workflow_or_none(path)
        if not isinstance(doc, dict):
            continue
        for job_name, job in (doc.get("jobs") or {}).items():
            if not isinstance(job, dict):
                continue
            for step in job.get("steps") or []:
                if not isinstance(step, dict) or "run" not in step:
                    continue
                for command in _logical_commands(step["run"]):
                    argv = _pytest_argv(command)
                    if argv is None:
                        continue
                    found.append(
                        {
                            "workflow": path.name,
                            "job": job_name,
                            "step": step.get("name") or "<unnamed>",
                            "argv": argv,
                            "selectors": _selectors(argv),
                        }
                    )
    return found


def _collection_args(argv: list[str]) -> tuple[list[str], list[str]]:
    """Split a workflow argv into (test targets, passthrough config args)."""
    targets: list[str] = []
    passthrough: list[str] = []
    i = 0
    while i < len(argv):
        tok = argv[i]
        if tok in ("-c", "--rootdir", "-n", "-p"):
            passthrough += [tok, argv[i + 1]] if i + 1 < len(argv) else [tok]
            i += 2
            continue
        if tok.startswith("-"):
            # skip the selector and its value
            if tok in ("-k", "-m") and i + 1 < len(argv):
                i += 2
                continue
            if tok.startswith(("-k=", "-m=")):
                i += 1
                continue
            if tok in ("--bng-cpp", "--cov", "--cov-report", "--tb", "-q", "-v", "-s"):
                i += 2 if tok in ("--bng-cpp", "--cov", "--cov-report", "--tb") else 1
                continue
            if tok.startswith(("--ignore=", "--tb=", "--cov=")):
                i += 1
                continue
            i += 1
            continue
        targets.append(tok)
        i += 1
    return targets, passthrough


@pytest.mark.parametrize(
    "invocation",
    [
        pytest.param(
            inv,
            id=f"{inv['workflow']}-{inv['job']}-"
            + "_".join(f"{flag}{value}" for flag, value in inv["selectors"]),
        )
        for inv in workflow_pytest_invocations()
        if inv["selectors"]
    ],
)
def test_workflow_pytest_selector_collects_at_least_one_test(invocation):
    """A `-k`/`-m` in a workflow must select at least one test.

    `pytest -k "renamed_test"` selects nothing and exits 5. This guard
    reports that separately from collection errors. It collects from the tree
    the workflow checks out and fails on a zero count.

    Two failures are distinguished deliberately, because conflating them is
    how a check starts lying:

    * **VACUOUS** -- the selector is well-formed and selects nothing. This is
      the defect this exists to catch.
    * **COULD NOT VERIFY** -- collection itself failed, e.g. the job running
      this check lacks the dependency the test module imports. That is not
      evidence the selector is vacuous, and saying so would be a false
      positive; but it is also not a pass, so it fails loudly instead.
    """
    targets, passthrough = _collection_args(invocation["argv"])
    assert targets, f"selector with no test target: {invocation['argv']}"

    cmd = [sys.executable, "-m", "pytest", *passthrough, *targets]
    for flag, value in invocation["selectors"]:
        cmd += [flag, value]
    cmd += ["--collect-only", "-q"]

    where = f"{invocation['workflow']}::{invocation['job']}::{invocation['step']}"
    try:
        proc = subprocess.run(
            cmd, cwd=REPO, capture_output=True, text=True, timeout=120
        )
    except subprocess.TimeoutExpired:
        pytest.fail(
            f"COULD NOT VERIFY {where}: selector collection timed out after 120s.\n"
            f"$ {' '.join(cmd)}",
            pytrace=False,
        )
    collected = [
        line
        for line in proc.stdout.splitlines()
        if "::" in line and not line.startswith(("=", "-", " "))
    ]

    if proc.returncode == 0 and collected:
        return

    # pytest exit 5 is "no tests collected" -- the one unambiguous signal that
    # a selector matched nothing. Every other non-zero code means collection
    # itself broke (2 interrupted, 3 internal, 4 usage), which is *not* evidence
    # of vacuity. Treating those as VACUOUS would be a check that invents the
    # defect it is meant to find.
    if proc.returncode == 5 or (proc.returncode == 0 and not collected):
        pytest.fail(
            f"VACUOUS SELECTOR: {where} selects zero tests with "
            f"{invocation['selectors']} over {targets} (pytest exit "
            f"{proc.returncode}). The selection runs no tests.\n"
            f"$ {' '.join(cmd)}\n{proc.stdout[-1500:]}",
            pytrace=False,
        )

    pytest.fail(
        f"COULD NOT VERIFY {where}: pytest exited {proc.returncode} after "
        f"collecting {len(collected)} node id(s). This is a collection error, "
        f"not evidence that the selector is vacuous -- most often the job "
        f"running this check is missing a dependency the test module imports.\n"
        f"$ {' '.join(cmd)}\n{proc.stdout[-1500:]}\n{proc.stderr[-1500:]}",
        pytrace=False,
    )


def test_the_selector_check_itself_is_not_vacuous():
    """The vacuity check must actually have selectors to check.

    Without this, deleting every `-k`/`-m` from every workflow would turn this
    module green rather than loud -- the same failure mode it exists to catch.
    """
    invocations = workflow_pytest_invocations()
    selected = [i for i in invocations if i["selectors"]]
    assert selected, "no workflow passes a -k/-m selector; the check below is inert"
    assert len(invocations) >= 5, (
        f"only {len(invocations)} pytest invocations found across all workflows; "
        "the extractor has probably stopped recognising the real spellings"
    )


def _workflow_triggers(doc: dict) -> dict:
    """Return workflow events across PyYAML's YAML 1.1 `on` key spelling."""
    value = doc.get("on", doc.get(True, {}))
    return value if isinstance(value, dict) else {}


def _path_filter_matches(path: str, patterns: list[str]) -> bool:
    """Apply ordered GitHub path globs (`*` stays within a path segment)."""
    included = False
    for pattern in patterns:
        negative = pattern.startswith("!")
        glob = pattern[1:] if negative else pattern
        if re.fullmatch(_github_glob_regex(glob), path):
            included = not negative
    return included


def _github_glob_regex(pattern: str) -> str:
    """Translate the GitHub `*`, `**`, and `?` path wildcards to a regex."""
    pieces = ["^"]
    index = 0
    while index < len(pattern):
        char = pattern[index]
        if char == "*":
            if pattern[index : index + 2] == "**":
                if pattern[index + 2 : index + 3] == "/":
                    # GitHub's **/ also matches zero directory levels.
                    pieces.append("(?:.*/)?")
                    index += 3
                    continue
                pieces.append(".*")
                index += 2
                continue
            pieces.append("[^/]*")
        elif char == "?":
            pieces.append("[^/]")
        else:
            pieces.append(re.escape(char))
        index += 1
    pieces.append("$")
    return "".join(pieces)


@pytest.mark.parametrize(
    ("path", "patterns", "expected"),
    [
        ("tests/test_one.py", ["tests/*"], True),
        ("tests/nested/test_one.py", ["tests/*"], False),
        ("tests/nested/test_one.py", ["tests/**"], True),
        (
            "tests/private/allowed.py",
            ["tests/**", "!tests/private/**", "tests/private/allowed.py"],
            True,
        ),
        ("tests/private/denied.py", ["tests/**", "!tests/private/**"], False),
    ],
)
def test_github_path_globs_respect_segment_depth_and_order(
    path: str, patterns: list[str], expected: bool
):
    assert _path_filter_matches(path, patterns) is expected


@pytest.mark.parametrize(
    ("workflow", "required_events"),
    [
        ("ci.yml", {"pull_request", "push", "workflow_dispatch"}),
        ("parity.yml", {"pull_request", "push", "schedule", "workflow_dispatch"}),
        ("formal.yml", {"pull_request", "push", "schedule", "workflow_dispatch"}),
        ("sbml-conformance.yml", {"pull_request", "schedule", "workflow_dispatch"}),
    ],
)
def test_required_validation_workflows_keep_their_expected_triggers(
    workflow: str, required_events: set[str]
):
    """A removed event silently removes the gate for every change on that lane."""
    path = REPO / ".github" / "workflows" / workflow
    triggers = _workflow_triggers(parse_workflow(path))
    missing = required_events - set(triggers)
    assert not missing, f"{workflow} is missing required trigger(s): {sorted(missing)}"


@pytest.mark.parametrize(
    ("workflow", "job"),
    [
        ("ci.yml", "lint"),
        ("parity.yml", "bng2-parity"),
        ("parity.yml", "nfsim-parity"),
        ("formal.yml", "lean-kernel"),
        ("sbml-conformance.yml", "conformance"),
    ],
)
def test_pull_request_path_filters_cover_every_explicit_pytest_file(
    workflow: str, job: str
):
    """An explicitly run test must be able to trigger its own workflow.

    Path-filtered workflows can otherwise skip when a selected regression test
    changes by itself, even though the workflow still names and runs that test
    whenever some unrelated source path happens to trigger it.
    """
    path = REPO / ".github" / "workflows" / workflow
    doc = parse_workflow(path)
    assert job in (doc.get("jobs") or {}), f"{workflow} lacks protected job {job!r}"
    triggers = _workflow_triggers(doc)
    pull_request = triggers.get("pull_request") or {}
    patterns = pull_request.get("paths")
    if not patterns:
        return

    commands = []
    for step in doc.get("jobs", {}).get(job, {}).get("steps") or []:
        if isinstance(step, dict) and isinstance(step.get("run"), str):
            commands.extend(_logical_commands(step["run"]))
    invoked = set()
    for command in commands:
        argv = _pytest_argv(command)
        if argv is None:
            continue
        for target in argv:
            target = target.split("::", 1)[0]
            if target.startswith("tests/") and target.endswith(".py"):
                invoked.add(target)

    assert invoked, f"{workflow}:{job} has no explicit pytest files to protect"
    uncovered = sorted(
        target for target in invoked if not _path_filter_matches(target, patterns)
    )
    assert not uncovered, (
        f"{workflow}:{job} runs test files that cannot trigger its pull_request "
        f"path filter: {uncovered}"
    )


# --------------------------------------------------------------------------
# 3. Retired runner labels
# --------------------------------------------------------------------------

# Runner labels GitHub documents for *public* repositories, from
# docs.github.com "GitHub-hosted runners reference". A label outside this set
# is not merely deprecated: GitHub never schedules it, so the job queues
# forever. `macos-13` cost this repo a run that sat 35/36-complete for two days.
PUBLIC_RUNNER_LABELS = frozenset(
    {
        "ubuntu-slim",
        "ubuntu-latest",
        "ubuntu-22.04",
        "ubuntu-24.04",
        "ubuntu-26.04",
        "ubuntu-22.04-arm",
        "ubuntu-24.04-arm",
        "ubuntu-26.04-arm",
        "windows-latest",
        "windows-2022",
        "windows-2025",
        "windows-11-arm",
        "windows-11-vs2026-arm64",
        "macos-latest",
        "macos-14",
        "macos-15",
        "macos-15-intel",
        "macos-26",
        "macos-26-intel",
        "macos-26-arm64",
    }
)

SELF_HOSTED_RUNNER_LABELS = {
    ("gpu-device-qualification.yml:cuda-device", label)
    for label in ("self-hosted", "linux", "x64", "cuda")
}


def _runner_labels() -> list[tuple[str, str]]:
    """Every concrete runner label a workflow asks for, with its job."""
    found = []
    for path in workflow_files():
        doc = parse_workflow_or_none(path)
        if not isinstance(doc, dict):
            continue
        for job_name, job in (doc.get("jobs") or {}).items():
            if not isinstance(job, dict):
                continue
            runs_on = job.get("runs-on")
            if isinstance(runs_on, str):
                found.append((f"{path.name}:{job_name}", runs_on))
            elif isinstance(runs_on, list):
                for label in runs_on:
                    found.append((f"{path.name}:{job_name}", str(label)))
            matrix = (job.get("strategy") or {}).get("matrix") or {}
            for entry in matrix.get("include") or []:
                if isinstance(entry, dict) and isinstance(entry.get("os"), str):
                    found.append((f"{path.name}:{job_name}", entry["os"]))
    return found


def test_no_workflow_requests_a_retired_runner_label():
    """A job pinned to a retired image queues forever and never runs.

    Unlike most workflow mistakes this fails *open*: the run is created, the
    other jobs pass, and one job sits in `queued` indefinitely, so the run
    never reports a conclusion. That is precisely the 2026-09-29 stall.
    """
    offenders = [
        f"{where} -> {label!r}"
        for where, label in _runner_labels()
        # `${{ matrix.os }}` is indirect: its concrete values are collected from
        # `strategy.matrix.include[].os` above and checked there.
        if "${{" not in label
        and label not in PUBLIC_RUNNER_LABELS
        and (where, label) not in SELF_HOSTED_RUNNER_LABELS
    ]
    assert not offenders, (
        "retired or unknown runner labels; GitHub will never schedule these "
        "jobs and the containing run will never finish:\n  "
        + "\n  ".join(offenders)
        + "\nSee docs.github.com/en/actions/reference/runners/github-hosted-runners"
    )


def test_cuda_device_workflow_is_manual_and_retains_receipts():
    """The hardware-only job is gated by dispatch and uses its runner contract."""
    path = REPO / ".github" / "workflows" / "gpu-device-qualification.yml"
    workflow = parse_workflow(path)
    triggers = workflow.get("on", workflow.get(True))
    job = workflow["jobs"]["cuda-device"]
    dependency_install = next(
        step for step in job["steps"] if "pip install" in step.get("run", "")
    )

    assert list(triggers) == ["workflow_dispatch"]
    assert job["runs-on"] == ["self-hosted", "linux", "x64", "cuda"]
    assert all(
        package in dependency_install["run"].split()
        for package in ("numpy", "scipy", "pytest")
    )
    upload = next(
        step
        for step in job["steps"]
        if step.get("uses") == "actions/upload-artifact@v4"
    )
    assert upload["if"] == "always()"
    assert upload["with"]["retention-days"] == 90


def test_jax_ci_job_covers_all_dedicated_jax_test_files():
    """Every dedicated JAX test module must run in both float32 and float64 JAX CI steps.

    ``python-test`` does not install JAX, so any ``test_*jax*.py`` file omitted
    from ``jax-test`` is silently skipped in every PR check.
    """
    workflow = parse_workflow(REPO / ".github" / "workflows" / "ci.yml")
    steps = workflow["jobs"]["python-jax"]["steps"]
    expected = sorted(
        str(p.relative_to(REPO))
        for p in (REPO / "tests" / "python").glob("test_*jax*.py")
    )
    assert expected, "no dedicated JAX test files found"

    for step_name in (
        "Test JAX float32 ODE and vectorized SSA",
        "Test JAX float64 ODE and vectorized SSA",
    ):
        step = next(item for item in steps if item.get("name") == step_name)
        covered: set[str] = set()
        for command in _logical_commands(step["run"]):
            argv = _pytest_argv(command)
            if argv is None:
                continue
            targets, _ = _collection_args(argv)
            for target in targets:
                path_part = target.split("::", 1)[0]
                if any(ch in path_part for ch in "*?["):
                    covered.update(
                        str(p.relative_to(REPO)) for p in REPO.glob(path_part)
                    )
                else:
                    covered.add(path_part)
        missing = [p for p in expected if p not in covered]
        assert (
            not missing
        ), f"ci.yml jax-test step {step_name!r} omits dedicated JAX test file(s): {missing}"

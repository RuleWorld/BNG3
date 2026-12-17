"""The parity workflow must actually run the parity modules.

`tests/validation/test_parity_nfsim.py` and
`tests/validation/test_parity_nfsim_seed.py` are selected by path in
`parity.yml`. Their selection is invisible to a Python suite: nothing fails
when a module stops being collected, and the job reports green having tested
less than it did.

This file checks the wiring itself. It exists because the wiring was wrong once
already, and the failure was invisible by construction:

    - name: Run direct/XML NFsim construction checks
    - name: Run NFsim seed-state parity contracts
      shell: bash
      run: |
        ... tests/validation/test_parity_nfsim_seed.py ...
      shell: bash
      run: |
        ... tests/validation/test_parity_nfsim.py -m "nf and not slow" ...

A new step had been inserted between an existing `- name:` and its `shell:`/`run:`,
producing one mapping with two `shell:` keys and two `run:` keys. YAML resolves
duplicate keys by keeping the LAST, so the parsed result silently became:

  * a step named "Run direct/XML NFsim construction checks" with no `run` at all
    (a step GitHub Actions cannot execute), and
  * a step named "Run NFsim seed-state parity contracts" whose body ran the OLD
    module, so the new module was collected by nothing.

`yaml.safe_load` does not raise on duplicate keys. It accepts the file, returns a
plausible structure, and drops the first value of each pair without a word. That
is why this file asserts on the PARSED structure rather than on the text, and why
it also refuses duplicate keys explicitly.
"""

from __future__ import annotations

import re
import shlex
from pathlib import Path

import pytest
import yaml

REPO = Path(__file__).resolve().parents[2]
PARITY_WORKFLOW = REPO / ".github" / "workflows" / "parity.yml"

# The modules the nfsim-parity job is supposed to execute.
PARITY_MODULES = (
    "tests/validation/test_parity_nfsim.py",
    "tests/validation/test_parity_nfsim_seed.py",
    "tests/validation/test_nfsim_physical_unimolecular.py",
)


class _StrictLoader(yaml.SafeLoader):
    """SafeLoader that refuses duplicate mapping keys instead of dropping them.

    PyYAML keeps the last value for a repeated key and reports nothing. That is
    the whole defect: a step can lose its `run:` and the file still parses.
    """


def _reject_duplicate_keys(loader, node, deep=False):
    mapping = {}
    for key_node, value_node in node.value:
        key = loader.construct_object(key_node, deep=deep)
        if key in mapping:
            raise AssertionError(
                f"duplicate YAML key {key!r} at line {key_node.start_mark.line + 1}; "
                "PyYAML would silently keep only the last value"
            )
        mapping[key] = loader.construct_object(value_node, deep=deep)
    return mapping


_StrictLoader.add_constructor(
    yaml.resolver.BaseResolver.DEFAULT_MAPPING_TAG, _reject_duplicate_keys
)


def _parse_workflow() -> dict:
    """Parse parity.yml, failing with the duplicate-key cause if there is one.

    Called inside each test rather than from a fixture, so a malformed workflow
    reports as one clean failure per test instead of a fixture ERROR plus a
    cascade. A fixture that calls `pytest.fail` makes every dependent test ERROR
    under pytest, which buries the single message that matters.
    """
    text = PARITY_WORKFLOW.read_text(encoding="utf-8")
    try:
        return yaml.load(text, Loader=_StrictLoader)
    except AssertionError as exc:
        pytest.fail(str(exc), pytrace=False)


def test_parity_workflow_has_no_duplicate_yaml_keys():
    """Duplicate keys are the mechanism that broke this wiring once already.

    Asserted as its own test so the failure names the cause rather than
    surfacing as a confusing downstream symptom about a missing `run:`.
    """
    _parse_workflow()


def test_every_parity_job_step_is_executable():
    """Every step in the parity jobs must carry `run` or `uses`.

    A `- name:` with neither is a step GitHub Actions cannot run. It is accepted
    by the YAML parser, so nothing else in CI would notice.
    """
    parity_workflow = _parse_workflow()

    for job_name, job in parity_workflow["jobs"].items():
        for index, step in enumerate(job.get("steps", [])):
            if "run" not in step and "uses" not in step:
                pytest.fail(
                    f"{PARITY_WORKFLOW.name}: job {job_name!r} step {index} "
                    f"({step.get('name')!r}) has neither 'run' nor 'uses'"
                )


def test_parity_jobs_checkout_the_declared_source_commit():
    """PR parity evidence must come from the PR source head, not its merge ref."""
    parity_workflow = _parse_workflow()
    exact_source = "${{ github.event.pull_request.head.sha || github.sha }}"

    for job_name, job in parity_workflow["jobs"].items():
        for index, step in enumerate(job.get("steps", [])):
            if step.get("uses", "").startswith("actions/checkout@"):
                ref = (step.get("with") or {}).get("ref")
                assert ref == exact_source, (
                    f"{PARITY_WORKFLOW.name}: job {job_name!r} checkout step "
                    f"{index} uses {ref!r}; parity must test {exact_source!r}"
                )

    for job_name, step_name in (
        ("bng2-parity", "Verify installed BNG3 package and native identity"),
        ("nfsim-parity", "Report installed BNG3 package and native identities"),
    ):
        job = parity_workflow["jobs"][job_name]
        step = next(item for item in job["steps"] if item.get("name") == step_name)
        assert "--require-source-head" in step["run"]
        assert (step.get("env") or {}).get("BNG3_SOURCE_REVISION") == exact_source


def test_nfsim_parity_job_runs_every_parity_module():
    """Each parity module must appear in some step's command.

    `parity.yml` selects modules by path, so a module that is not named is not
    collected -- and nothing reports that. Asserting the module appears in a
    *parsed* step body is what makes this catch the duplicate-key case, where
    the text contained the module but the executed command did not.
    """
    parity_workflow = _parse_workflow()

    commands = "\n".join(
        str(step.get("run", ""))
        for step in parity_workflow["jobs"]["nfsim-parity"]["steps"]
    )
    for module in PARITY_MODULES:
        assert module in commands, (
            f"{module} is not run by any step of parity.yml:nfsim-parity; a "
            "parity module no job collects is a gate that reports green "
            "without testing anything"
        )


def test_each_parity_module_is_run_by_a_step_named_for_what_it_runs():
    """A step's name must describe the command it actually executes.

    Directly targeted at the observed failure: a step named
    "Run NFsim seed-state parity contracts" was executing the other module's
    command. A mismatch here is how a reader (and a reviewer) ends up believing
    the wrong gate ran.
    """
    parity_workflow = _parse_workflow()

    steps = parity_workflow["jobs"]["nfsim-parity"]["steps"]
    for step in steps:
        run = str(step.get("run", ""))
        if "test_parity_nfsim_seed.py" not in run:
            continue
        name = str(step.get("name", ""))
        assert "seed" in name.lower(), (
            f"the step running test_parity_nfsim_seed.py is named {name!r}, "
            "which does not identify it"
        )


def test_physical_unimolecular_oracle_control_runs_with_both_locked_oracles():
    steps = _parse_workflow()["jobs"]["nfsim-parity"]["steps"]
    step = next(
        (
            item
            for item in steps
            if item.get("name") == "Run physical NFsim source-law controls"
        ),
        None,
    )
    assert step is not None
    assert "test_nfsim_physical_unimolecular.py" in step["run"]
    assert "set -euo pipefail" in step["run"]
    assert step.get("continue-on-error", False) is False
    env = step.get("env", {})
    assert env.get("BNG2_PERL", "").endswith("/oracle-bionetgen/bng2/BNG2.pl")
    assert env.get("BNGPATH", "").endswith("/oracle-bionetgen/bng2")
    assert env.get("NFSIM_BIN", "").endswith("/oracle-nfsim/build/NFsim")


def test_release_graph_observables_acceptance_is_an_explicit_locked_oracle_step():
    steps = _parse_workflow()["jobs"]["nfsim-parity"]["steps"]
    step = next(
        (
            item
            for item in steps
            if item.get("name") == "Release graph observables acceptance"
        ),
        None,
    )
    assert step is not None
    assert "set -euo pipefail" in step["run"]
    assert (
        "test_release_graph_observables_symmetric_homodimer_multiplicity" in step["run"]
    )
    assert step.get("continue-on-error", False) is False
    env = step.get("env", {})
    assert env.get("BNG2_PERL", "").endswith("/oracle-bionetgen/bng2/BNG2.pl")
    assert env.get("BNGPATH", "").endswith("/oracle-bionetgen/bng2")
    assert env.get("NFSIM_BIN", "").endswith("/oracle-nfsim/build/NFsim")


def test_release_graph_identity_and_obligation_record_consume_named_evidence():
    workflow = _parse_workflow()
    parity_steps = workflow["jobs"]["bng2-parity"]["steps"]
    identity = next(
        item
        for item in parity_steps
        if item.get("name") == "Release graph identity acceptance"
    )
    assert "test_graph_identity_contract.py" in identity["run"]
    assert "--junitxml" in identity["run"]
    assert identity.get("env", {}).get("BNG3_GRAPH_IDENTITY_EVIDENCE_DIR")
    assert "--junitxml" in identity["run"]

    identity_artifact = next(
        item
        for item in parity_steps
        if item.get("name") == "Retain release graph identity evidence"
    )
    assert "issue142-release-graph-identity-" in identity_artifact["with"]["name"]

    nfsim_steps = workflow["jobs"]["nfsim-parity"]["steps"]
    observables = next(
        item
        for item in nfsim_steps
        if item.get("name") == "Release graph observables acceptance"
    )
    assert (
        "test_release_graph_observables_symmetric_homodimer_multiplicity"
        in observables["run"]
    )
    assert observables.get("env", {}).get("BNG3_GRAPH_OBSERVABLES_EVIDENCE_DIR")
    observables_artifact = next(
        item
        for item in nfsim_steps
        if item.get("name") == "Retain release graph observables evidence"
    )
    assert "issue142-release-graph-observables-" in observables_artifact["with"]["name"]

    record_job = workflow["jobs"]["release-obligation-142"]
    assert record_job["name"] == "release-obligation-142"
    assert set(record_job["needs"]) == {"bng2-parity", "nfsim-parity"}
    record_run = next(
        item
        for item in record_job["steps"]
        if item.get("name") == "Consume and record Issue 142 release obligations"
    )
    assert "record_issue142_release.py" in record_run["run"]
    assert "--identity-evidence" in record_run["run"]
    assert "--observables-evidence" in record_run["run"]
    assert "--source-revision" in record_run["run"]
    downloads = [item.get("uses", "") for item in record_job["steps"]]
    assert sum("actions/download-artifact@v4" == action for action in downloads) == 2


def test_parity_workflow_env_still_pins_the_strict_oracle_flag():
    """`BNG3_CI_STRICT_ORACLES` is what turns a missing oracle into a failure.

    Losing it would silently convert every oracle-gated parity step into a
    skip. Asserted here because the flag is a single line that no behavioural
    test would notice missing, and `test_parity_nfsim_seed.py` depends on the
    strict-mode behaviour being reachable.
    """
    text = PARITY_WORKFLOW.read_text(encoding="utf-8")
    assert re.search(
        r'^\s*BNG3_CI_STRICT_ORACLES:\s*"1"\s*$', text, re.MULTILINE
    ), "parity.yml no longer sets BNG3_CI_STRICT_ORACLES=1; oracle-gated parity steps would skip instead of failing"


def test_orchestrated_steps_keep_their_shell_before_their_run():
    """Guard the shape of the defect: `shell:` must not follow a foreign `- name:`.

    The edit that introduced the bug placed a new `- name:` between an existing
    name and its body. Requiring each step's `shell:` to appear before its
    `run:` keeps the two attached to the same step under a plain text read,
    which is how the mistake is visible without a YAML parse.
    """
    lines = PARITY_WORKFLOW.read_text(encoding="utf-8").splitlines()
    for index, line in enumerate(lines):
        if not re.match(r"^\s+- name:", line):
            continue
        indent = len(line) - len(line.lstrip())
        window = lines[index + 1 : index + 12]
        body = []
        for candidate in window:
            stripped = candidate.strip()
            if not stripped:
                continue
            if len(candidate) - len(candidate.lstrip()) <= indent:
                break
            body.append((len(candidate) - len(candidate.lstrip()), stripped))
        keys = [
            text
            for _, text in body
            if text.split(":")[0] in {"shell", "run", "uses", "env"}
        ]
        if "run" in keys and "shell" in keys:
            assert keys.index("shell") < keys.index("run"), (
                f"step at {PARITY_WORKFLOW.name}:{index + 1} has 'run:' before "
                "'shell:'; a new '- name:' inserted between them would split "
                "the step in two"
            )


@pytest.mark.parametrize(
    "step_name,node,report",
    [
        (
            "Run all Tier-NF native ensembles (scheduled)",
            "test_nf_vs_native",
            "nfsim-tier-nf.xml",
        ),
        (
            "Measure Tier-P direct/XML outcomes (scheduled)",
            "test_tierp_direct_path_outcome_is_measured_and_attributed",
            "nfsim-tier-p.xml",
        ),
    ],
)
def test_scheduled_nfsim_steps_select_complete_contracts(step_name, node, report):
    steps = _parse_workflow()["jobs"]["nfsim-parity"]["steps"]
    step = next((item for item in steps if item.get("name") == step_name), None)
    assert step is not None, f"missing scheduled NFsim contract: {node}"
    assert step["if"] == (
        "(success() || failure()) && "
        "(github.event_name == 'schedule' || github.event_name == 'workflow_dispatch')"
    )
    # Check the executed pytest arguments, not a comment or a step label.
    commands = step["run"].replace("\\\n", " ").splitlines()
    pytest_commands = [shlex.split(line) for line in commands if "pytest " in line]
    assert len(pytest_commands) == 1
    arguments = pytest_commands[0]
    assert f"tests/validation/test_parity_nfsim.py::{node}" in arguments
    assert not {"-k", "-m", "--deselect"} & set(arguments)
    assert "--runxfail" not in arguments
    assert any(arg.endswith(report) for arg in arguments)
    assert step.get("continue-on-error", False) is False
    assert "set -euo pipefail" in step["run"]


def test_scheduled_nfsim_reports_are_retained_on_failure():
    steps = _parse_workflow()["jobs"]["nfsim-parity"]["steps"]
    upload = next(
        (
            step
            for step in steps
            if step.get("name") == "Upload NFsim qualification evidence"
        ),
        None,
    )
    assert upload is not None
    assert upload["if"] == "always()"
    assert upload["uses"].startswith("actions/upload-artifact@")
    paths = upload["with"]["path"]
    assert "nfsim-tier-*.xml" in paths
    assert "build/validation/direct_path_sweep.json" in paths


def test_historical_nfsim_failure_evidence_is_retained_without_masking_failure():
    job = _parse_workflow()["jobs"]["nfsim-source-validation"]
    run = next(
        step
        for step in job["steps"]
        if step.get("name") == "Run the source NFsim validation framework"
    )
    assert "set -euo pipefail" in run["run"]
    assert '2>&1 | tee "$RUNNER_TEMP/nfsim-historical-validation.log"' in run["run"]
    assert run.get("continue-on-error", False) is False

    upload = next(
        step
        for step in job["steps"]
        if step.get("name") == "Retain NFsim historical validation evidence"
    )
    assert upload["if"] == "always()"
    assert upload["uses"].startswith("actions/upload-artifact@")
    paths = upload["with"]["path"]
    for path in (
        "nfsim-historical-validation.log",
        "oracle-nfsim/validate/basicModels/v42.bngl",
        "oracle-nfsim/validate/basicModels/v42.xml",
        "oracle-nfsim/validate/basicModels/v42_nf.gdat",
        "oracle-nfsim/validate/basicModels/v43.bngl",
        "oracle-nfsim/validate/basicModels/v43.xml",
        "oracle-nfsim/validate/basicModels/v43_nf.gdat",
    ):
        assert path in paths


def test_historical_nfsim_prepares_xml_before_native_consumer(tmp_path):
    """Direct NF execution need not write the XML the upstream validator reads."""
    import json
    import os
    import subprocess
    import sys

    validation = tmp_path / "oracle-nfsim" / "validate"
    models = validation / "basicModels"
    models.mkdir(parents=True)
    source = """begin model
begin molecule types
  A()
end molecule types
begin seed species
  $A() 5
end seed species
begin observables
  Molecules Atot A()
end observables
end model
simulate_nf({t_end=>1,n_steps=>1})
"""
    (models / "v1.bngl").write_text(source)
    (models / "r1.txt").write_text("NFSIM ONLY: source export\n-sim 1 -oSteps 1")
    # This is the upstream consumer boundary: XML must exist before the
    # validator starts, without relying on simulate_nf's incidental outputs.
    (validation / "validate.py").write_text(
        "from pathlib import Path\n"
        "import sys, xml.etree.ElementTree as ET\n"
        "p = Path(sys.argv[1]) / 'basicModels' / 'v1.xml'\n"
        "assert p.is_file(), 'missing native NFsim input XML'\n"
        "tree = ET.parse(p)\n"
        "assert any(e.get('name') == 'A' for e in tree.iter())\n"
    )
    job = _parse_workflow()["jobs"]["nfsim-source-validation"]
    command = next(
        s["run"]
        for s in job["steps"]
        if s.get("name") == "Run the source NFsim validation framework"
    )
    # This contract job validates workflow wiring without building the native
    # extension, so stand in for the writer the preparation step imports.
    stub = tmp_path / "stub"
    package = stub / "bionetgen"
    package.mkdir(parents=True)
    (package / "__init__.py").write_text("from . import _bionetgen_cpp\n")
    (package / "_bionetgen_cpp.py").write_text(
        "from pathlib import Path\n"
        "\n"
        "class _IO:\n"
        "    @staticmethod\n"
        "    def write_xml_string(model):\n"
        "        return '<model><species name=\"A\"/></model>'\n"
        "\n"
        "io = _IO()\n"
        "\n"
        "def parse_file(path):\n"
        "    if not Path(path).is_file():\n"
        "        raise FileNotFoundError(path)\n"
        "    return path\n"
    )
    root = Path(__file__).resolve().parents[2]
    env = dict(os.environ, RUNNER_TEMP=str(tmp_path))
    env["PATH"] = str(Path(sys.executable).parent) + os.pathsep + env["PATH"]
    env["PYTHONPATH"] = os.pathsep.join(
        (str(stub), str(root / "python"), str(root / "build/cpp"))
    )
    result = subprocess.run(
        ["bash", "-c", command], env=env, text=True, capture_output=True
    )
    assert result.returncode == 0, result.stdout + result.stderr
    assert (models / "v1.bngl").read_text() == source
    assert not (models / "v1.gdat").exists(), "preparation must not execute actions"
    prepared = json.loads((models / "prepared-xml.json").read_text())
    assert [entry["xml"] for entry in prepared] == ["v1.xml"]


def test_issue160_diagnostic_controls_run_without_claiming_release_acceptance():
    workflow = yaml.safe_load(
        (
            Path(__file__).resolve().parents[2]
            / ".github/workflows/issue-acceptance.yml"
        ).read_text()
    )
    steps = workflow["jobs"]["issue-160"]["steps"]
    name = "Run Issue 160 diagnostic controls (not capability acceptance)"
    step = next(s for s in steps if s.get("name") == name)
    build_index = next(i for i, s in enumerate(steps) if s.get("id") == "build_native")
    assert steps.index(step) > build_index
    assert "steps.build_native.outcome == 'success'" in step["if"]
    assert not step.get("continue-on-error", False)
    assert ".venv/bin/python -m pytest" in step["run"]
    assert "--confcutdir=tests/validation/release/cases/issue-160" in step["run"]
    assert (
        "tests/validation/release/cases/issue-160/test_sbml_semantic_families.py"
        in step["run"]
    )
    assert step["env"]["PYTHONPATH"] == "python:build/cpp:."
    assert "--junitxml=" in step["run"]
    assert not any(
        s.get("name") == name for s in _parse_workflow()["jobs"]["oracle-lock"]["steps"]
    )


def test_corpus_tier_p_shards_and_issue181_consumer_are_wired():
    workflow = _parse_workflow()
    shards = workflow["jobs"]["corpus-tier-p"]
    assert shards["needs"] == "oracle-lock"
    assert shards["strategy"]["fail-fast"] is False
    assert shards["strategy"]["matrix"]["shard"] == [0, 1, 2, 3]

    commands = "\n".join(step.get("run", "") for step in shards["steps"])
    for token in (
        "libroadrunner",
        "scipy",
        "run_network",
        "NFsim",
        "tests.validation.conformance",
        "--corpus-tier p",
        "--shard-index",
        "--shard-count 4",
        "--simulate",
        "--net-reload",
        "--case-timeout 180",
        "--bng2-network-sha256",
        "--nfsim-root",
        "--nfsim-binary",
        "--nfsim-sha256",
    ):
        assert token in commands

    upload = next(
        step
        for step in shards["steps"]
        if step.get("uses", "").startswith("actions/upload-artifact@")
    )
    assert upload["if"] == "always()"
    assert upload["with"]["name"].endswith("-shard-${{ matrix.shard }}")

    consumer = workflow["jobs"]["issue-181-corpus"]
    assert consumer["needs"] == ["corpus-tier-p"]
    assert (
        consumer["if"]
        == "always() && (github.event_name != 'pull_request' || !github.event.pull_request.draft)"
    )
    download = next(
        step
        for step in consumer["steps"]
        if step.get("uses", "").startswith("actions/download-artifact@")
    )
    assert download["if"] == "always()"
    assert "bng3-corpus-tier-p-" in download["with"]["pattern"]
    record = next(
        step
        for step in consumer["steps"]
        if step.get("name") == "Record exact-revision corpus acceptance"
    )
    assert "--case-report" in record["run"]
    assert "corpus_release_checks.py" in record["run"]

    integrated = workflow["jobs"]["integrated-semantic-validation"]
    assert "issue-181-corpus" in integrated["needs"]


def test_s6_receipts_are_consumed_from_the_producer_run_and_contract_tested():
    workflow = _parse_workflow()
    integrated = workflow["jobs"]["integrated-semantic-validation"]
    queue_step = next(
        step
        for step in integrated["steps"]
        if step.get("name")
        == "Build exact-revision issue and provenance evidence queue"
    )
    assert '[[ -d "$RUNNER_TEMP/bng3-s6-receipts" ]]' in queue_step["run"]
    assert "--s6-simulate-receipt-dir" in queue_step["run"]
    assert '"${s6_args[@]}"' in queue_step["run"]

    contract_job = workflow["jobs"]["oracle-lock"]
    ci_contracts = next(
        step
        for step in contract_job["steps"]
        if step.get("name") == "Run CI contract tests"
    )
    assert (
        "tests/validation/test_s6_simulate_receipt_consumer.py" in ci_contracts["run"]
    )


def test_s6_simulate_option_acceptance_runs_with_locked_bng2_and_retains_receipts():
    job = _parse_workflow()["jobs"]["integrated-semantic-validation"]
    step = next(
        (
            item
            for item in job["steps"]
            if item.get("name") == "Run S6 simulate-option acceptance"
        ),
        None,
    )
    assert step is not None
    assert (
        "tests/validation/release/cases/sprint-s6-simulate-options/test_simulate_options.py"
        in step["run"]
    )
    assert "--bng-cpp build/cpp/bng_cpp" in step["run"]
    assert step["env"]["BNG3_CI_STRICT_ORACLES"] == "1"
    assert step["env"]["BNG2_PERL"].endswith("/oracle-bionetgen/bng2/BNG2.pl")
    assert step["env"]["BNGPATH"].endswith("/oracle-bionetgen/bng2")

    upload = next(
        (
            item
            for item in job["steps"]
            if item.get("name") == "Upload S6 simulate-option receipts"
        ),
        None,
    )
    assert upload is not None
    assert upload["if"] == "always()"
    assert upload["uses"].startswith("actions/upload-artifact@")
    assert "bng3-s6-receipts/*.json" in upload["with"]["path"]


def test_delay_release_receipt_is_recorded_and_consumed_in_parity_queue():
    workflow = _parse_workflow()
    integrated = workflow["jobs"]["integrated-semantic-validation"]
    record_step = next(
        step
        for step in integrated["steps"]
        if step.get("name")
        == "Validate independent issue-475 delayed semantics release acceptance"
    )
    assert "scripts/ci/record_delay_release.py" in record_step["run"]
    assert (
        '--output "$RUNNER_TEMP/bng3-delay-release/report.json"' in record_step["run"]
    )

    queue_step = next(
        step
        for step in integrated["steps"]
        if step.get("name")
        == "Build exact-revision issue and provenance evidence queue"
    )
    assert '[[ -s "$RUNNER_TEMP/bng3-delay-release/report.json" ]]' in queue_step["run"]
    assert '--report "$RUNNER_TEMP/bng3-delay-release/report.json"' in queue_step["run"]
    assert '"${delay_args[@]}"' in queue_step["run"]

    contract_job = workflow["jobs"]["oracle-lock"]
    ci_contracts = next(
        step
        for step in contract_job["steps"]
        if step.get("name") == "Run CI contract tests"
    )
    assert (
        "tests/validation/test_issue_473_475_release_records.py" in ci_contracts["run"]
    )


def test_hybrid_execution_step_runs_full_suite_with_locked_oracles():
    """The #150 execution step must not silently lose oracles or narrow its suite.

    The receipt/consumer guard below proves the report is recorded and replayed.
    It does not prove the producing step actually ran the complete hybrid suite
    against the pinned independent oracles. A dropped env var, a removed
    ``-c tests/validation/pytest.ini``, an added ``-k``/``--deselect`` filter or a
    missing junit artifact would all still leave the receipt step green while
    the scientific evidence was reduced. Assert on the parsed step structure.
    """
    workflow = _parse_workflow()
    steps = workflow["jobs"]["nfsim-parity"]["steps"]
    step = next(
        item
        for item in steps
        if item.get("name") == "Run hybrid particle-population parity and conservation"
    )
    run = step["run"]
    assert "tests/validation/test_hybrid_execution.py" in run
    assert "-c tests/validation/pytest.ini" in run
    assert "--junitxml=" in run
    tokens = shlex.split(run)
    assert not {"-k", "--deselect", "--runxfail"} & set(tokens)
    assert step.get("continue-on-error", False) is False

    env = step.get("env", {})
    assert env.get("BNG2_PERL", "").endswith("/oracle-bionetgen/bng2/BNG2.pl")
    assert env.get("NFSIM_BIN", "").endswith("/oracle-nfsim/build/NFsim")
    assert env.get("BNG3_CI_STRICT_ORACLES") == "1"
    assert env.get("BNG3_HYBRID_EVIDENCE_DIR", "").endswith("/release-hybrid-evidence")

    upload = next(
        item
        for item in steps
        if item.get("name") == "Upload hybrid particle-population evidence"
    )
    assert upload["uses"].startswith("actions/upload-artifact@")
    assert upload["if"] == "always()"
    assert upload["with"].get("if-no-files-found") == "error"
    assert "release-hybrid-evidence" in upload["with"]["path"]


def test_hybrid_release_receipt_is_recorded_and_consumed_in_parity_queue():
    workflow = _parse_workflow()
    nfsim_parity = workflow["jobs"]["nfsim-parity"]
    record_step = next(
        step
        for step in nfsim_parity["steps"]
        if step.get("name")
        == "Validate independent issue-150 hybrid release acceptance"
    )
    assert "--require-complete" in record_step["run"]
    assert "scripts/ci/record_hybrid_release.py" in record_step["run"]
    assert (
        '--output "${{ runner.temp }}/release-hybrid-evidence/issue-150-release-report.json"'
        in record_step["run"]
    )

    integrated = workflow["jobs"]["integrated-semantic-validation"]
    download_step = next(
        step
        for step in integrated["steps"]
        if step.get("name")
        == "Download Issue 150 hybrid release report for issue queue"
    )
    assert download_step["uses"].startswith("actions/download-artifact@")
    assert "release-hybrid-" in download_step["with"]["name"]
    assert download_step["with"]["path"] == "${{ runner.temp }}/bng3-hybrid-release"

    queue_step = next(
        step
        for step in integrated["steps"]
        if step.get("name")
        == "Build exact-revision issue and provenance evidence queue"
    )
    assert "bng3-hybrid-release" in queue_step["run"]
    assert "issue-150-release-report.json" in queue_step["run"]
    assert '"${hybrid_args[@]}"' in queue_step["run"]

    contract_job = workflow["jobs"]["oracle-lock"]
    ci_contracts = next(
        step
        for step in contract_job["steps"]
        if step.get("name") == "Run CI contract tests"
    )
    assert "tests/validation/test_issue_150_release_record.py" in ci_contracts["run"]


def test_issue147_release_receipt_is_recorded_and_consumed_in_parity_queue():
    workflow = _parse_workflow()
    nfsim_parity = workflow["jobs"]["nfsim-parity"]
    record_step = next(
        step
        for step in nfsim_parity["steps"]
        if step.get("name")
        == "Validate independent issue-147 NFnext lowering release acceptance"
    )
    assert "scripts/ci/record_issue147_release.py" in record_step["run"]
    assert (
        '--output "${{ runner.temp }}/release-issue-147-evidence/issue-147-release-report.json"'
        in record_step["run"]
    )

    integrated = workflow["jobs"]["integrated-semantic-validation"]
    download_step = next(
        step
        for step in integrated["steps"]
        if step.get("name")
        == "Download Issue 147 NFnext lowering report for issue queue"
    )
    assert download_step["uses"].startswith("actions/download-artifact@")
    assert "release-issue-147-" in download_step["with"]["name"]
    assert download_step["with"]["path"] == "${{ runner.temp }}/bng3-issue-147-release"

    queue_step = next(
        step
        for step in integrated["steps"]
        if step.get("name")
        == "Build exact-revision issue and provenance evidence queue"
    )
    assert "bng3-issue-147-release" in queue_step["run"]
    assert "issue-147-release-report.json" in queue_step["run"]
    assert "--issue147-release-record" in queue_step["run"]
    assert '"${issue147_args[@]}"' in queue_step["run"]

    contract_job = workflow["jobs"]["oracle-lock"]
    ci_contracts = next(
        step
        for step in contract_job["steps"]
        if step.get("name") == "Run CI contract tests"
    )
    assert "tests/validation/test_issue_147_release_record.py" in ci_contracts["run"]


def test_jax_release_receipt_is_recorded_in_ci_workflow():
    ci_workflow = yaml.safe_load(
        (REPO / ".github/workflows/ci.yml").read_text(encoding="utf-8")
    )
    jax_job = ci_workflow["jobs"]["python-jax"]
    record_step = next(
        step
        for step in jax_job["steps"]
        if step.get("name") == "Validate independent issue-473 JAX release acceptance"
    )
    assert "scripts/ci/record_jax_release.py" in record_step["run"]
    assert '--output "$RUNNER_TEMP/bng3-jax-release/report.json"' in record_step["run"]

    upload_step = next(
        step
        for step in jax_job["steps"]
        if step.get("name") == "Upload issue-473 JAX release report"
    )
    assert upload_step["uses"].startswith("actions/upload-artifact@")
    assert (
        upload_step["with"]["path"] == "${{ runner.temp }}/bng3-jax-release/report.json"
    )


def test_upstream_history_job_checks_all_pins_and_retains_the_report():
    job = _parse_workflow()["jobs"]["upstream-reconciliation-history"]
    steps = job["steps"]
    checkout = next(
        step for step in steps if "checkout_oracle.py" in step.get("run", "")
    )
    command = next(
        step["run"]
        for step in steps
        if "validate_reconciliation_tests.py" in step.get("run", "")
    )
    upload = next(step for step in steps if "upload-artifact" in step.get("uses", ""))
    for source in ("bionetgen", "nfsim", "pybionetgen"):
        assert source in checkout["run"]
        assert f'--{source} "$RUNNER_TEMP/reconciliation/{source}"' in command
    assert "--history-report" in command
    assert upload["if"] == "always()"
    assert upload["with"]["path"] == "${{ runner.temp }}/reconciliation-history.json"


def test_issue152_energy_protocol_case_runs_with_locked_strict_oracles():
    """The #152 release case must stay wired into the nfsim-parity job.

    Its checks cover source-linked real-model fixtures, canonical energy and
    fail-closed extension refusals. A dropped step, relaxed strict-oracle mode
    or a narrowing filter would leave the case green having tested less.
    """
    workflow = _parse_workflow()
    steps = workflow["jobs"]["nfsim-parity"]["steps"]
    step = next(
        (
            item
            for item in steps
            if item.get("name")
            == "Run Issue 152 energy and protocol release acceptance"
        ),
        None,
    )
    assert step is not None
    run = step["run"]
    assert "tests/validation/release/cases/issue-152/" in run
    assert "--junitxml=" in run
    tokens = shlex.split(run)
    assert not {"-k", "--deselect", "--runxfail"} & set(tokens)
    assert step.get("continue-on-error", False) is False
    assert step.get("env", {}).get("BNG3_CI_STRICT_ORACLES") == "1"

    upload = next(
        (
            item
            for item in steps
            if item.get("name") == "Retain Issue 152 energy and protocol evidence"
        ),
        None,
    )
    assert upload is not None
    assert upload["uses"].startswith("actions/upload-artifact@")
    assert upload["if"] == "always()"
    assert upload["with"].get("if-no-files-found") == "error"


def test_nfnext_ensemble_rng_isolation_step_is_wired():
    """The #176 bounded ensemble-isolation check must not silently disappear."""
    workflow = _parse_workflow()
    steps = workflow["jobs"]["nfsim-parity"]["steps"]
    step = next(
        (
            item
            for item in steps
            if item.get("name")
            == "Check NFnext ensemble RNG and state isolation (#176)"
        ),
        None,
    )
    assert step is not None
    run = step["run"]
    assert "tests/python/nfnext/test_nfnext_ensemble_rng_isolation.py" in run
    tokens = shlex.split(run)
    assert "--noconftest" in tokens
    assert not {"-k", "--deselect", "--runxfail"} & set(tokens)


def test_issue_queue_upload_retains_bngir_receipts():
    workflow = yaml.load(PARITY_WORKFLOW.read_text(), Loader=_StrictLoader)
    upload = next(
        step
        for job in workflow["jobs"].values()
        for step in job["steps"]
        if step.get("name") == "Upload issue queue and provenance observations"
    )
    assert upload["if"] == "always()"
    paths = upload["with"]["path"].splitlines()
    for directory in ("bng3-bngir-roundtrip-release", "bng3-issue-155-release"):
        assert "${{ runner.temp }}/" + directory + "/" in paths


def test_release_records_are_consumed_by_exact_revision_issue_queue():
    """Every live issue release record must reach the closure evidence queue.

    The release records are produced in sibling jobs (nfsim-parity,
    pybionetgen-compat, migration-docs) and the #156 EQ record is uploaded from
    the integrated job. A producer that uploads but never feeds the queue lets
    a green CI run claim more verified acceptance than it actually consumed.
    """
    workflow = _parse_workflow()
    integrated = workflow["jobs"]["integrated-semantic-validation"]
    for dependency in ("pybionetgen-compat", "migration-docs"):
        assert dependency in integrated["needs"]
    assert (
        integrated["if"]
        == "always() && (github.event_name != 'pull_request' || !github.event.pull_request.draft)"
    )

    steps = integrated["steps"]
    download = next(
        (
            item
            for item in steps
            if item.get("name")
            == "Download release records for the exact-revision issue queue"
        ),
        None,
    )
    assert download is not None
    assert download["uses"].startswith("actions/download-artifact@")
    assert download["if"] == "always()"
    assert download.get("continue-on-error") is True
    # actions/download-artifact@v4 accepts a single glob. A newline-separated
    # list matched zero artifacts and hid sibling receipts from the queue.
    patterns = download["with"]["pattern"]
    assert "\n" not in patterns
    assert patterns == "issue*-*"

    eq_download = next(
        (
            item
            for item in steps
            if item.get("name")
            == "Download EQ catalogue for the exact-revision issue queue"
        ),
        None,
    )
    assert eq_download is not None
    assert eq_download["with"]["pattern"] == "eq-catalogue-*"
    assert "\n" not in eq_download["with"]["pattern"]

    queue = next(
        (
            item
            for item in steps
            if item.get("name")
            == "Build exact-revision issue and provenance evidence queue"
        ),
        None,
    )
    assert queue is not None
    run = queue["run"]
    for record in (
        "issue-176-release-report.json",
        "issue-152-release-report.json",
        "issue-178-release-report.json",
        "issue174-benchmark-record.json",
        "issue-171.json",
        "issue-172.json",
        "issue-186.json",
        "eq-catalogue-*/report.json",
    ):
        assert record in run
    assert '"${release_report_args[@]}"' in run


def test_bngsim_adapter_oracle_excludes_broken_vendored_nfsim_teardown():
    """The BNGSIM adapter oracle must not load its unused vendored NFsim .so.

    The pinned BNGSIM oracle's vendored NFsim shared library registers a static
    std::queue destructor that double-frees at glibc interpreter exit. With the
    BNGSIM-enabled BNG3 extension loaded, that abort returned exit 134 after
    the route checks passed, skipping the NFnext contract build and all of the
    receipts produced downstream. Only BNGSIM's finite ODE/SSA routes are used
    by the adapter, so the unused vendored NFsim component is excluded while
    the pinned source revision and ODE/SSA semantics are preserved.
    """
    workflow = _parse_workflow()
    job = workflow["jobs"]["nfsim-parity"]
    step = next(
        item
        for item in job["steps"]
        if item.get("name") == "Checkout and build locked BNGSIM oracle"
    )
    assert "-DBNGSIM_BUILD_PYTHON=OFF" in step["run"]
    assert "-DBNGSIM_BUILD_NFSIM=OFF" in step["run"]


def test_reconciliation_pins_deltas_and_acceptance_are_consumed_in_parity_queue():
    workflow = _parse_workflow()
    integrated = workflow["jobs"]["integrated-semantic-validation"]
    assert "upstream-reconciliation-history" in integrated["needs"]
    steps = integrated["steps"]
    downloads = {
        step.get("name"): step
        for step in steps
        if step.get("uses", "").startswith("actions/download-artifact@")
    }
    assert (
        downloads["Download upstream reconciliation pins and behavior reports"]["with"][
            "name"
        ]
        == "upstream-reconciliation-history"
    )
    assert (
        downloads["Download reconciliation behavior and JUnit artifacts"]["with"][
            "pattern"
        ]
        == "reconciliation-*"
    )
    queue = next(
        step
        for step in steps
        if step.get("name")
        == "Build exact-revision issue and provenance evidence queue"
    )
    run = queue["run"]
    assert "scripts/ci/record_reconciliation_deltas.py" in run
    assert "scripts/ci/record_reconciliation_release.py" in run
    assert "reconciliation-history.json" in run
    assert "reconciliation-acceptance.json" in run
    assert '"${reconciliation_args[@]}"' in run


def test_issue471_bng2_probe_receipts_are_wired_in_bng2_parity():
    workflow = _parse_workflow()
    step = next(
        item
        for item in workflow["jobs"]["bng2-parity"]["steps"]
        if item.get("name")
        == "Record exact-revision Issue 471 BNG2 oracle consumer receipts"
    )
    assert "scripts/ci/record_issue471_bng2_probe_receipts.py" in step["run"]
    assert "scripts/ci/record_issue471_analytic_receipts.py" in step["run"]
    assert "scripts/ci/record_issue471_crn_receipt.py" in step["run"]

    nfsim_steps = {
        item.get("name"): item for item in workflow["jobs"]["nfsim-parity"]["steps"]
    }
    net3_step = nfsim_steps["Build locked BNG2 Network3 oracle"]
    assert "make -C" in net3_step["run"]
    assert "oracle-bionetgen/bng2/bin/run_network" in net3_step["run"]
    bngsim_step = nfsim_steps[
        "Record exact-revision Issue 471 BNGsim oracle consumer receipt"
    ]
    assert "scripts/ci/record_issue471_bngsim_receipt.py" in bngsim_step["run"]
    integrated = next(
        item
        for item in workflow["jobs"]["integrated-semantic-validation"]["steps"]
        if item.get("name")
        == "Build exact-revision issue and provenance evidence queue"
    )
    assert "issue471-*-receipts-*" in integrated["run"]

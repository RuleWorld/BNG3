"""End-to-end stdio subprocess & atomizer event tests for BNG3 Scientific MCP."""

from __future__ import annotations

import json
import os
from pathlib import Path
import subprocess
import sys

import pytest

import bionetgen

WORKTREE_ROOT = Path(__file__).resolve().parents[2]

GATED_RATEOF_EVENT_SBML = """<?xml version="1.0" encoding="UTF-8"?>
<sbml xmlns="http://www.sbml.org/sbml/level3/version2/core" level="3" version="2">
  <model id="gated_rateof_event_model">
    <listOfCompartments>
      <compartment id="C" size="1" constant="true"/>
    </listOfCompartments>
    <listOfSpecies>
      <species id="S1" compartment="C" initialAmount="10" hasOnlySubstanceUnits="true" boundaryCondition="false" constant="false"/>
      <species id="S2" compartment="C" initialAmount="0" hasOnlySubstanceUnits="true" boundaryCondition="false" constant="false"/>
    </listOfSpecies>
    <listOfParameters>
      <parameter id="k1" value="0.2" constant="true"/>
      <parameter id="Trigger_Lockdown" value="0" constant="true"/>
      <parameter id="ModelValue_14" value="0" constant="true"/>
      <parameter id="ModelValue_5" value="2.0" constant="true"/>
      <parameter id="ModelValue_15" value="3.0" constant="true"/>
      <parameter id="ModelValue_6" value="1.0" constant="true"/>
      <parameter id="ModelValue_17" value="4.0" constant="true"/>
      <parameter id="k_mod" value="1.0" constant="false"/>
      <parameter id="Peak_Time" value="0.0" constant="false"/>
    </listOfParameters>
    <listOfInitialAssignments>
      <initialAssignment symbol="ModelValue_14">
        <math xmlns="http://www.w3.org/1998/Math/MathML">
          <ci>Trigger_Lockdown</ci>
        </math>
      </initialAssignment>
    </listOfInitialAssignments>
    <listOfReactions>
      <reaction id="decay" reversible="false">
        <listOfReactants><speciesReference species="S1" stoichiometry="1" constant="true"/></listOfReactants>
        <listOfProducts><speciesReference species="S2" stoichiometry="1" constant="true"/></listOfProducts>
        <kineticLaw>
          <math xmlns="http://www.w3.org/1998/Math/MathML">
            <apply><times/><ci>k1</ci><ci>k_mod</ci><ci>S1</ci></apply>
          </math>
        </kineticLaw>
      </reaction>
    </listOfReactions>
    <listOfEvents>
      <event id="lockdown_start" useValuesFromTriggerTime="true">
        <trigger initialValue="true" persistent="true">
          <math xmlns="http://www.w3.org/1998/Math/MathML">
            <apply>
              <and/>
              <apply><eq/><ci>ModelValue_14</ci><cn>1</cn></apply>
              <apply>
                <gt/>
                <csymbol encoding="text" definitionURL="http://www.sbml.org/sbml/symbols/time">time</csymbol>
                <apply>
                  <plus/>
                  <apply><times/><ci>ModelValue_5</ci><ci>ModelValue_15</ci></apply>
                  <apply><times/><ci>ModelValue_6</ci><ci>ModelValue_17</ci></apply>
                </apply>
              </apply>
            </apply>
          </math>
        </trigger>
        <listOfEventAssignments>
          <eventAssignment variable="k_mod">
            <math xmlns="http://www.w3.org/1998/Math/MathML"><cn>0.5</cn></math>
          </eventAssignment>
        </listOfEventAssignments>
      </event>
      <event id="peak_rate_event" useValuesFromTriggerTime="true">
        <trigger initialValue="true" persistent="true">
          <math xmlns="http://www.w3.org/1998/Math/MathML">
            <apply>
              <lt/>
              <apply>
                <csymbol encoding="text" definitionURL="http://www.sbml.org/sbml/symbols/rateOf">rateOf</csymbol>
                <ci>S1</ci>
              </apply>
              <cn>0</cn>
            </apply>
          </math>
        </trigger>
        <listOfEventAssignments>
          <eventAssignment variable="Peak_Time">
            <math xmlns="http://www.w3.org/1998/Math/MathML">
              <csymbol encoding="text" definitionURL="http://www.sbml.org/sbml/symbols/time">time</csymbol>
            </math>
          </eventAssignment>
        </listOfEventAssignments>
      </event>
    </listOfEvents>
  </model>
</sbml>
"""

DECAY_BNGL = """
begin model
begin parameters
  k1 0.25
end parameters
begin molecule types
  A()
end molecule types
begin seed species
  A() 100
end seed species
begin observables
  Molecules A_obs A()
end observables
begin reaction rules
  Decay: A() -> 0 k1
end reaction rules
end model
"""

COLLINEAR_BNGL = """
begin model
begin parameters
  k1 0.2
  k2 0.5
  k_unused 1.0
end parameters
begin molecule types
  A()
end molecule types
begin seed species
  A() 100
end seed species
begin observables
  Molecules A_obs A()
end observables
begin reaction rules
  Decay: A() -> 0 k1*k2
end reaction rules
end model
"""

BIRTH_DEATH_BNGL = """
begin model
begin parameters
  kp 40.0
  kd 0.5
end parameters
begin molecule types
  A()
  B()
end molecule types
begin seed species
  A() 10
  $B() 50
end seed species
begin observables
  Molecules A_obs A()
end observables
begin reaction rules
  Birth: 0 -> A() kp
  Death: A() -> 0 kd
end reaction rules
end model
"""

SCHLOGL_BNGL = """
begin model
begin parameters
  k1 12.0
  k2 6.0
  k3 0.25
  k4 2.8
end parameters
begin molecule types
  X()
end molecule types
begin seed species
  X() 0.1
end seed species
begin observables
  Molecules X_obs X()
end observables
begin reaction rules
  R1: X() + X() -> X() + X() + X() k1
  R2: X() + X() + X() -> X() + X() k2
  R3: 0 -> X() k3
  R4: X() -> 0 k4
end reaction rules
end model
"""


class McpStdioClient:
    """Real subprocess JSON-RPC 2.0 MCP stdio client supporting newline and Content-Length."""

    def __init__(self, framing: str = "newline") -> None:
        self.framing = framing
        self._next_id = 1
        env = dict(os.environ)
        pythonpath_parts = [str(WORKTREE_ROOT / "python")]
        build_cpp = WORKTREE_ROOT / "build" / "cpp"
        if build_cpp.is_dir():
            pythonpath_parts.append(str(build_cpp))
        if env.get("PYTHONPATH"):
            pythonpath_parts.append(env["PYTHONPATH"])
        env["PYTHONPATH"] = os.pathsep.join(pythonpath_parts)
        self.proc = subprocess.Popen(
            [sys.executable, "-m", "bionetgen.mcp", "--profile", "full"],
            stdin=subprocess.PIPE,
            stdout=subprocess.PIPE,
            stderr=subprocess.PIPE,
            env=env,
        )

    def _send(self, payload: dict) -> None:
        assert self.proc.stdin is not None
        raw = json.dumps(payload).encode("utf-8")
        if self.framing == "content-length":
            self.proc.stdin.write(
                f"Content-Length: {len(raw)}\r\n\r\n".encode("ascii") + raw
            )
        else:
            self.proc.stdin.write(raw + b"\n")
        self.proc.stdin.flush()

    def _recv(self) -> dict:
        assert self.proc.stdout is not None
        if self.framing == "content-length":
            headers = {}
            while True:
                line = self.proc.stdout.readline()
                if not line:
                    raise RuntimeError("Unexpected EOF from MCP stdout")
                stripped = line.decode("ascii").strip()
                if not stripped:
                    break
                k, v = stripped.split(":", 1)
                headers[k.strip().lower()] = v.strip()
            body = self.proc.stdout.read(int(headers["content-length"]))
            return json.loads(body.decode("utf-8"))
        line = self.proc.stdout.readline()
        if not line:
            raise RuntimeError("Unexpected EOF from MCP stdout")
        return json.loads(line.decode("utf-8"))

    def request(self, method: str, params: dict | None = None) -> dict:
        req_id = self._next_id
        self._next_id += 1
        msg = {"jsonrpc": "2.0", "id": req_id, "method": method}
        if params is not None:
            msg["params"] = params
        self._send(msg)
        resp = self._recv()
        assert resp["id"] == req_id
        return resp

    def call_tool(self, name: str, arguments: dict) -> tuple[dict, bool]:
        resp = self.request("tools/call", {"name": name, "arguments": arguments})
        res = resp["result"]
        return res["structuredContent"], bool(res["isError"])

    def close(self) -> None:
        if self.proc.stdin:
            self.proc.stdin.close()
        self.proc.wait(timeout=10)


def test_from_sbml_fail_closed_and_allow_lossy_modes(tmp_path: Path) -> None:
    inactive_path = tmp_path / "inactive.xml"
    inactive_path.write_text(GATED_RATEOF_EVENT_SBML, encoding="utf-8")
    # Strict default rejects untranslated rateOf() events fail-closed
    with pytest.raises(Exception):
        bionetgen.from_sbml(str(inactive_path))
    # Explicit allow_lossy=True succeeds via the unified C++20 atomizer
    model = bionetgen.from_sbml(str(inactive_path), allow_lossy=True)
    assert len(model.observables) > 0
    assert len(model.seed_species) >= 2


@pytest.mark.parametrize("framing", ["newline", "content-length"])
def test_mcp_stdio_initialize_tools_list_and_retired_solvers(framing: str) -> None:
    client = McpStdioClient(framing=framing)
    try:
        init = client.request(
            "initialize", {"clientInfo": {"name": "pytest", "version": "1.0"}}
        )
        assert init["result"]["serverInfo"]["name"] == "bionetgen-mcp"

        tools_resp = client.request("tools/list")
        names = {t["name"] for t in tools_resp["result"]["tools"]}
        expected = {
            "parse_bngl",
            "generate_network",
            "simulate",
            "parameter_scan",
            "validate_model",
            "get_contact_map",
            "from_sbml",
            "analyze_crnt",
            "compute_fim",
            "sobol_sensitivity",
            "fit_parameters",
            "identifiability_analysis",
            "bayesian_inference",
            "optimal_experiment",
            "lna_analysis",
            "bifurcation_analysis",
            "check_hysteresis",
            "check_phase_handoff",
            "dose_response",
            "perturbation_screen",
            "first_passage_time",
            "symbolic_steady_state",
            "temporal_analysis",
            "reaction_information_flow",
            "export_model",
            "export_sbml",
            "export_sedml",
            "export_omex",
            "edit_model",
            "diagnose_model",
            "explain_model",
            "verify_model",
            "compare_models",
            "pkpd",
            "analyze_residuals",
            "posterior_predictive",
            "annotate_model",
        }
        assert expected.issubset(names)

        # Retired solvers MUST fail explicitly rather than falling back silently to CVODE
        for retired in ("rosenbrock23", "rk45", "webgpu_rk4"):
            payload, is_err = client.call_tool(
                "simulate", {"code": DECAY_BNGL, "solver": retired, "t_end": 5.0}
            )
            assert is_err is True
            assert "Retired legacy solver" in payload["error"]
    finally:
        client.close()


def test_mcp_stdio_scientific_workflows(tmp_path: Path) -> None:
    client = McpStdioClient(framing="newline")
    try:
        client.request("initialize", {})

        # 1. Core simulation + max_events PR #300 stop
        sim_out, err = client.call_tool(
            "simulate",
            {
                "code": BIRTH_DEATH_BNGL,
                "method": "ssa",
                "t_end": 100.0,
                "n_steps": 50,
                "max_events": 8,
                "seed": 7,
            },
        )
        assert not err
        assert sim_out["stopped_early"] is True
        assert sim_out["stop_reason"] == "max_events_reached"

        # 2. LNA analysis: birth-death Fano = 1 and fixed $B variance = 0
        lna_out, err = client.call_tool(
            "lna_analysis", {"code": BIRTH_DEATH_BNGL, "mode": "steady_state"}
        )
        assert not err
        assert lna_out["is_stable"] is True
        assert lna_out["is_covariance_psd"] is True
        assert lna_out["steady_state"][0] == pytest.approx(80.0, rel=1e-2)
        assert lna_out["fano_factors"][0] == pytest.approx(1.0, rel=1e-2)
        assert lna_out["variances"][1] == pytest.approx(0.0, abs=1e-10)

        # 3. FIM analysis: collinear k1*k2 and unused k_unused
        fim_out, err = client.call_tool(
            "compute_fim",
            {
                "code": COLLINEAR_BNGL,
                "parameters": ["k1", "k2", "k_unused"],
                "t_end": 10.0,
                "n_steps": 20,
            },
        )
        assert not err
        assert fim_out["rank"] == 1
        assert "k_unused" in fim_out["unidentifiable_parameters"]
        assert len(fim_out["nullspace_vectors"]) == 2

        # 4. Bifurcation analysis on real BNGL Schlogl model
        bif_out, err = client.call_tool(
            "bifurcation_analysis",
            {
                "code": SCHLOGL_BNGL,
                "parameter": "k4",
                "start_value": 2.0,
                "end_value": 3.6,
                "max_steps": 25,
            },
        )
        assert not err
        assert bif_out["has_bistability"] is True
        assert bif_out["has_saddle_node"] is True

        # 5. CRNT + Symbolic steady state + Sobol + Fit + Export
        crnt_out, err = client.call_tool("analyze_crnt", {"code": DECAY_BNGL})
        assert not err
        assert crnt_out["deficiency"] == 0

        sym_out, err = client.call_tool(
            "symbolic_steady_state", {"code": BIRTH_DEATH_BNGL}
        )
        assert not err
        assert len(sym_out["steady_state_solutions"]) >= 1

        sobol_out, err = client.call_tool(
            "sobol_sensitivity",
            {
                "code": DECAY_BNGL,
                "parameters": [{"name": "k1", "min": 0.1, "max": 0.5}],
                "n_samples": 32,
                "n_bootstrap": 20,
                "t_end": 5.0,
                "n_steps": 10,
            },
        )
        assert not err
        assert "k1" in json.dumps(sobol_out)

        sedml_out, err = client.call_tool(
            "export_model", {"code": DECAY_BNGL, "format": "sedml", "method": "ssa"}
        )
        assert not err
        assert "KISAO:0000029" in sedml_out["content"]

        omex_out, err = client.call_tool(
            "export_model", {"code": DECAY_BNGL, "format": "omex"}
        )
        assert not err
        assert {f["path"] for f in omex_out["files"]} >= {
            "manifest.xml",
            "metadata.rdf",
            "model.bngl",
            "experiment.sedml",
        }

        sbml_path = tmp_path / "gated_rateof.xml"
        sbml_path.write_text(GATED_RATEOF_EVENT_SBML, encoding="utf-8")
        # Default allow_lossy=False fails closed on untranslated rateOf() events
        _, strict_err = client.call_tool("from_sbml", {"file": str(sbml_path)})
        assert strict_err is True
        sbml_out, err = client.call_tool(
            "from_sbml", {"file": str(sbml_path), "allow_lossy": True}
        )
        assert not err
        assert len(sbml_out["observables"]) > 0
        assert "begin model" in sbml_out["code"]

        # 6. Additional scientific workflows (dose_response, handoff, hysteresis, FPT, opt exp, fit/UQ, IT, edit, diagnose, pkpd, compare)
        dr_out, err = client.call_tool(
            "dose_response",
            {
                "code": DECAY_BNGL,
                "input_parameter": "k1",
                "input_min": 0.05,
                "input_max": 1.0,
                "observables": ["A_obs"],
                "n_points": 6,
                "t_end": 5.0,
            },
        )
        assert not err
        assert len(dr_out["doses"]) == 6

        ph_out, err = client.call_tool(
            "check_phase_handoff",
            {
                "code": DECAY_BNGL,
                "parameter": "k1",
                "initial_value": 0.1,
                "final_value": 0.5,
                "transition_time": 2.0,
                "t_end": 2.0,
            },
        )
        assert not err
        assert ph_out["handoff_continuity_error"] == pytest.approx(0.0, abs=1e-9)

        hys_out, err = client.call_tool(
            "check_hysteresis",
            {
                "code": SCHLOGL_BNGL,
                "parameter": "k4",
                "sweep_range": [2.0, 3.6],
                "steps": 8,
                "t_end": 20.0,
            },
        )
        assert not err
        assert "max_hysteresis_gap" in hys_out

        ps_out, err = client.call_tool(
            "perturbation_screen",
            {
                "code": DECAY_BNGL,
                "observables": ["A_obs"],
                "perturbations": ["rule_knockout"],
                "t_end": 5.0,
                "n_steps": 10,
            },
        )
        assert not err
        assert len(ps_out["perturbations"]) == 1

        fpt_out, err = client.call_tool(
            "first_passage_time",
            {
                "code": DECAY_BNGL,
                "thresholds": [
                    {"observable": "A_obs", "value": 60.0, "direction": "below"}
                ],
                "n_trajectories": 10,
                "t_end": 10.0,
                "n_steps": 40,
            },
        )
        assert not err
        assert fpt_out["thresholds"][0]["crossing_probability"] > 0.5

        oe_out, err = client.call_tool(
            "optimal_experiment",
            {
                "code": DECAY_BNGL,
                "candidate_times": [1.0, 2.0, 4.0, 8.0],
                "n_samples": 2,
            },
        )
        assert not err
        assert len(oe_out["recommended_times"]) == 2

        synth_data = [
            {
                "time": t_val,
                "observables": {
                    "A_obs": 100.0 * (2.718281828459045 ** (-0.35 * t_val))
                },
            }
            for t_val in (0.0, 1.0, 2.0, 4.0)
        ]
        fit_out, err = client.call_tool(
            "fit_parameters",
            {
                "code": DECAY_BNGL,
                "parameters": {"k1": {"min": 0.05, "max": 1.0, "initial": 0.2}},
                "data": synth_data,
            },
        )
        assert not err
        assert fit_out["best_parameters"]["k1"] == pytest.approx(0.35, abs=0.01)

        id_out, err = client.call_tool(
            "identifiability_analysis",
            {"code": DECAY_BNGL, "parameters": ["k1"], "data": synth_data, "n_grid": 5},
        )
        assert not err
        assert "practical_profiles" in id_out

        bayes_out, err = client.call_tool(
            "bayesian_inference",
            {
                "code": DECAY_BNGL,
                "priors": [
                    {"name": "k1", "distribution": "uniform", "min": 0.1, "max": 0.7}
                ],
                "data": synth_data,
                "n_particles": 20,
                "n_populations": 2,
            },
        )
        assert not err
        assert 0.1 <= bayes_out["posterior"]["k1"]["mean"] <= 0.7
        assert len(bayes_out["particles"]) >= 10

        res_out, err = client.call_tool(
            "analyze_residuals",
            {"code": DECAY_BNGL, "experimental_data": synth_data, "t_end": 4.0},
        )
        assert not err
        assert res_out["overall"]["n_points"] == 4

        ppc_out, err = client.call_tool(
            "posterior_predictive",
            {
                "code": DECAY_BNGL,
                "particles": bayes_out["particles"],
                "n_samples": 10,
                "t_end": 4.0,
                "n_steps": 8,
            },
        )
        assert not err
        assert ppc_out["n_successful"] == 10
        assert "A_obs" in ppc_out["observables"]

        ann_out, err = client.call_tool("annotate_model", {"code": DECAY_BNGL})
        assert not err
        assert ann_out["format"] == "annotations"

        rif_out, err = client.call_tool(
            "reaction_information_flow",
            {"code": BIRTH_DEATH_BNGL, "t_end": 10.0, "n_steps": 30},
        )
        assert not err
        assert rif_out["num_bins"] == 31

        edit_out, err = client.call_tool(
            "edit_model",
            {
                "code": DECAY_BNGL,
                "operations": [{"action": "set_parameter", "name": "k1", "value": 0.9}],
            },
        )
        assert not err
        assert "k1 0.9" in edit_out["code"]

        diag_out, err = client.call_tool(
            "diagnose_model", {"code": DECAY_BNGL, "t_end": 5.0}
        )
        assert not err
        assert diag_out["valid"] is True

        val_out, err = client.call_tool("validate_model", {"code": DECAY_BNGL})
        assert not err
        assert val_out["valid"] is True

        cm_out, err = client.call_tool("get_contact_map", {"code": DECAY_BNGL})
        assert not err
        assert len(cm_out["molecules"]) == 1

        cmp_out, err = client.call_tool(
            "compare_models",
            {
                "variants": [
                    {"name": "base", "code": DECAY_BNGL},
                    {"name": "edited", "code": edit_out["code"]},
                ],
                "t_end": 5.0,
            },
        )
        assert not err
        assert cmp_out["comparisons"][0]["max_abs_diff"] > 1.0

        pk_out, err = client.call_tool(
            "pkpd", {"action": "compute_metrics", "dose": 100.0}
        )
        assert not err
        assert pk_out["cmax"] == pytest.approx(100.0, rel=1e-2)
    finally:
        client.close()


def test_mcp_path_confinement_and_solver_dispatch() -> None:
    from bionetgen.mcp.validation import parse_bngl_model, resolve_local_path

    # 1. Path confinement rejects paths outside cwd / temp boundaries
    for disallowed in ("/etc/hosts", "/etc/bng3_disallowed_probe.bngl"):
        with pytest.raises(PermissionError, match="Access denied"):
            resolve_local_path(disallowed)
        with pytest.raises(PermissionError, match="Access denied"):
            parse_bngl_model(file_path=disallowed)

    client = McpStdioClient(framing="newline")
    try:
        client.request("initialize", {})

        # MCP tools reject out-of-workspace file paths
        for tool_name in ("simulate", "from_sbml"):
            err_payload, is_err = client.call_tool(tool_name, {"file": "/etc/hosts"})
            assert is_err is True
            assert "Access denied" in err_payload["error"]

        # 2. Explicit rk4 and euler run C++ OdeIntegrator RK4/Euler (distinct from CVODE)
        cvode_out, err = client.call_tool(
            "simulate",
            {"code": DECAY_BNGL, "solver": "cvode", "t_end": 2.0, "n_steps": 10},
        )
        assert not err
        euler_out, err = client.call_tool(
            "simulate",
            {"code": DECAY_BNGL, "solver": "euler", "t_end": 2.0, "n_steps": 10},
        )
        assert not err
        rk4_out, err = client.call_tool(
            "simulate",
            {"code": DECAY_BNGL, "solver": "rk4", "t_end": 2.0, "n_steps": 10},
        )
        assert not err
        # Exact 10-step forward Euler for k1=0.25, dt=0.2: 100 * (1 - 0.05)^10 = 59.87369392383789
        assert euler_out["backend"] == "native:euler"
        assert euler_out["observables"]["A_obs"][-1] == pytest.approx(
            100.0 * (0.95**10), rel=1e-9
        )
        assert rk4_out["backend"] == "native:rk4"
        assert (
            abs(
                euler_out["observables"]["A_obs"][-1]
                - cvode_out["observables"]["A_obs"][-1]
            )
            > 0.5
        )
        assert rk4_out["observables"]["A_obs"][-1] == pytest.approx(
            cvode_out["observables"]["A_obs"][-1], rel=1e-4
        )

        # rk4/euler fail explicitly when paired with SSA or CVODE-only parameter_scan
        ssa_rk4, is_err = client.call_tool(
            "simulate",
            {"code": DECAY_BNGL, "method": "ssa", "solver": "rk4", "t_end": 1.0},
        )
        assert is_err is True
        assert "UNSUPPORTED_SOLVER" in ssa_rk4["error"]

        scan_rk4, is_err = client.call_tool(
            "parameter_scan",
            {
                "code": DECAY_BNGL,
                "solver": "rk4",
                "parameter": "k1",
                "start": 0.1,
                "end": 0.5,
                "steps": 3,
            },
        )
        assert is_err is True
        assert "UNSUPPORTED_SOLVER" in scan_rk4["error"]
    finally:
        client.close()


def test_mcp_stdio_malformed_framing_returns_parse_error() -> None:
    import io
    from bionetgen.mcp.server import serve_stdio

    # Malformed newline JSON, bad Content-Length, negative Content-Length, truncated body, then valid ping
    raw_in = (
        b"{not valid json\n"
        b"Content-Length: abc\r\n\r\n"
        b"Content-Length: -5\r\n\r\n"
        b'{"jsonrpc":"2.0","id":42,"method":"ping"}\n'
    )
    out_buf = io.BytesIO()
    serve_stdio(in_stream=io.BytesIO(raw_in), out_stream=out_buf)
    payloads = []
    stream = io.BytesIO(out_buf.getvalue())
    from bionetgen.mcp.server import _read_message

    while True:
        item = _read_message(stream)
        if item is None:
            break
        payloads.append(item[0])

    assert len(payloads) == 4
    assert payloads[0]["error"]["code"] == -32700
    assert payloads[1]["error"]["code"] == -32700
    assert payloads[2]["error"]["code"] == -32700
    assert payloads[3] == {"jsonrpc": "2.0", "id": 42, "result": {}}

    # Truncated Content-Length short read emits -32700 cleanly without crashing
    trunc_out = io.BytesIO()
    serve_stdio(
        in_stream=io.BytesIO(b'Content-Length: 100\r\n\r\n{"jsonrpc":"2.0"'),
        out_stream=trunc_out,
    )
    trunc_stream = io.BytesIO(trunc_out.getvalue())
    trunc_msg, _ = _read_message(trunc_stream)
    assert trunc_msg["error"]["code"] == -32700

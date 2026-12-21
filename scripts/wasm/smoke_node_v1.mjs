#!/usr/bin/env node
/**
 * ABI v1 (0x00010000) Node/WASM smoke verification for bng3_finite, bng3_nf, and bng3_interchange.
 *
 * Usage:
 *   node scripts/wasm/smoke_node_v1.mjs \
 *     [--finite <bng3_finite.mjs>] [--nf <bng3_nf.mjs>] [--interchange <bng3_interchange.mjs>] [--manifest <bng3-wasm-manifest.json>]
 */
import assert from "node:assert/strict";
import { createHash } from "node:crypto";
import fs from "node:fs";
import path from "node:path";
import { pathToFileURL } from "node:url";

const args = process.argv.slice(2);
let nfPath = null;
let finitePath = null;
let interchangePath = null;
let manifestPath = null;

for (let i = 0; i < args.length; i++) {
  if (args[i] === "--nf" && i + 1 < args.length) nfPath = path.resolve(args[++i]);
  else if (args[i] === "--finite" && i + 1 < args.length) finitePath = path.resolve(args[++i]);
  else if (args[i] === "--interchange" && i + 1 < args.length) interchangePath = path.resolve(args[++i]);
  else if (args[i] === "--manifest" && i + 1 < args.length) manifestPath = path.resolve(args[++i]);
}

assert.ok(nfPath || finitePath || interchangePath, "Pass at least one of --nf, --finite, or --interchange");

const encoder = new TextEncoder();
const decoder = new TextDecoder("utf-8");

function createHelper(mod) {
  function callJson(ctx, obj) {
    const payload = encoder.encode(JSON.stringify(obj));
    const reqPtr = mod._bng_host_alloc(payload.length);
    const respPtr = mod._bng_host_alloc(4);
    assert.ok(reqPtr !== 0 && respPtr !== 0, "bng_host_alloc failed");
    try {
      mod.HEAPU8.set(payload, reqPtr);
      const rc = mod._bng_host_call(ctx, reqPtr, payload.length, respPtr);
      assert.equal(rc, 0, `bng_host_call failed rc=${rc}`);
      const handle = mod.HEAPU32[respPtr >>> 2];
      assert.ok(handle !== 0, "zero response handle");
      return handle;
    } finally {
      mod._bng_host_free(reqPtr);
      mod._bng_host_free(respPtr);
    }
  }

  function readBufferBytes(ctx, resp, idx) {
    const sizePtr = mod._bng_host_alloc(4);
    try {
      const rc = mod._bng_host_buffer_size(ctx, resp, idx, sizePtr);
      assert.equal(rc, 0, `buffer_size(${idx}) failed rc=${rc}`);
      const size = mod.HEAPU32[sizePtr >>> 2];
      if (size === 0) return new Uint8Array(0);
      const dstPtr = mod._bng_host_alloc(size);
      try {
        const crc = mod._bng_host_copy(ctx, resp, idx, 0, dstPtr, size);
        assert.equal(crc, 0, `copy(${idx}) failed rc=${crc}`);
        return new Uint8Array(mod.HEAPU8.slice(dstPtr, dstPtr + size));
      } finally {
        mod._bng_host_free(dstPtr);
      }
    } finally {
      mod._bng_host_free(sizePtr);
    }
  }

  function readJson(ctx, resp) {
    return JSON.parse(decoder.decode(readBufferBytes(ctx, resp, 0)));
  }

  function readFloat64(ctx, resp, idx) {
    const bytes = readBufferBytes(ctx, resp, idx);
    assert.equal(bytes.byteLength % 8, 0);
    return new Float64Array(bytes.buffer, bytes.byteOffset, bytes.byteLength / 8);
  }

  function readU32(ctx, resp, idx) {
    const bytes = readBufferBytes(ctx, resp, idx);
    assert.equal(bytes.byteLength % 4, 0);
    return new Uint32Array(bytes.buffer, bytes.byteOffset, bytes.byteLength / 4);
  }

  function readFiringLog(ctx, resp, idx, expectedRows) {
    const bytes = readBufferBytes(ctx, resp, idx);
    assert.equal(bytes.byteLength, expectedRows * 16, "firing_log stride must be 16B");
    const view = new DataView(bytes.buffer, bytes.byteOffset, bytes.byteLength);
    const entries = [];
    for (let i = 0; i < expectedRows; i++) {
      const off = i * 16;
      entries.push({
        time: view.getFloat64(off, true),
        reaction_index: view.getUint32(off + 8, true),
        rule_index: view.getUint32(off + 12, true),
      });
    }
    return entries;
  }

  function runOp(ctx, obj) {
    const h = callJson(ctx, obj);
    try {
      const meta = readJson(ctx, h);
      const bufs = {};
      for (const desc of meta.buffers || []) {
        if (desc.dtype === "f64_le") {
          bufs[desc.name] = readFloat64(ctx, h, desc.index);
        } else if (desc.dtype === "u32_le") {
          bufs[desc.name] = readU32(ctx, h, desc.index);
        } else if (desc.dtype === "f64_u32_pairs") {
          bufs[desc.name] = readFiringLog(ctx, h, desc.index, desc.rows);
        } else if (desc.dtype === "utf8") {
          bufs[desc.name] = decoder.decode(readBufferBytes(ctx, h, desc.index));
        }
      }
      return { meta, bufs };
    } finally {
      assert.equal(mod._bng_host_release(ctx, h), 0);
    }
  }

  return { runOp };
}

let manifest = null;
if (manifestPath) {
  manifest = JSON.parse(fs.readFileSync(manifestPath, "utf-8"));
  assert.equal(manifest.abi_version, 0x00010000);
  assert.ok(manifest.bng3_commit && manifest.bng3_commit.length > 0);
  assert.ok(manifest.emsdk_version && manifest.emsdk_version.length > 0);
  for (const [name, entry] of Object.entries(manifest.modules)) {
    const dir = path.dirname(manifestPath);
    for (const part of ["js", "wasm"]) {
      const fileBytes = fs.readFileSync(path.join(dir, entry[part].path));
      const actualSha = createHash("sha256").update(fileBytes).digest("hex");
      assert.equal(actualSha, entry[part].sha256, `${name}.${part} sha256 mismatch`);
      assert.equal(fileBytes.length, entry[part].bytes, `${name}.${part} bytes mismatch`);
    }
  }
  console.log(`[smoke v1] Manifest verified (${manifest.emsdk_version}, commit=${manifest.bng3_commit.slice(0, 8)})`);
}

if (nfPath) {
  const createNf = (await import(pathToFileURL(nfPath).href)).default;
  const nfMod = await createNf();
  assert.equal(nfMod._bng_host_abi(), 0x00010000);
  const ctx = nfMod._bng_host_open();
  assert.ok(ctx !== 0);
  const { runOp } = createHelper(nfMod);

  const hello = runOp(ctx, { op: "hello" }).meta;
  assert.equal(hello.ok, true);
  assert.equal(hello.module_kind, "bng3_nf");
  if (manifest) {
    assert.equal(hello.bng3_commit, manifest.bng3_commit, "bng3_nf commit mismatch vs manifest");
  }
  assert.equal(hello.provenance.network_free, true);
  assert.equal(hello.provenance.engine_core, "nfcore");
  assert.equal(hello.provenance.xml_bypassed, true);
  assert.equal(hello.provenance.fallback_used, false);

  const polymerModel = `
begin model
begin parameters
  kp 0.01
  km 0.1
end parameters
begin molecule types
  A(l,r)
end molecule types
begin seed species
  A(l,r) 50
end seed species
begin observables
  Molecules FreeEnds A(l)
  Molecules Bonds A(l!+)
end observables
begin reaction rules
  A(r) + A(l) <-> A(r!1).A(l!1) kp, km
end reaction rules
end model
`;
  const run1 = runOp(ctx, {
    op: "nf_run",
    bngl_source: polymerModel,
    t_start: 0,
    t_end: 5,
    n_steps: 10,
    seed: 42,
    utl: 5,
    gml: 10000,
    cb: true,
  });
  assert.equal(run1.meta.ok, true, JSON.stringify(run1.meta));
  assert.equal(run1.meta.provenance.network_free, true);
  assert.equal(run1.meta.provenance.engine_core, "nfcore");
  assert.equal(run1.meta.provenance.xml_bypassed, true);
  assert.equal(run1.meta.provenance.fallback_used, false);
  assert.equal(run1.meta.provenance.seed, 42);
  assert.equal(run1.meta.sample_count, 11);
  assert.equal(run1.bufs.time.length, 11);
  assert.equal(run1.bufs.observables.length, 22);

  const run2 = runOp(ctx, {
    op: "nf_run",
    bngl_source: polymerModel,
    t_start: 0,
    t_end: 5,
    n_steps: 10,
    seed: 42,
    utl: 5,
    gml: 10000,
    cb: true,
  });
  assert.deepEqual([...run1.bufs.observables], [...run2.bufs.observables], "Seeded NFsim must be deterministic");

  const rejStop = runOp(ctx, {
    op: "nf_run",
    bngl_source: polymerModel,
    t_end: 1,
    n_steps: 5,
    stop_if: "FreeEnds < 10",
  });
  assert.equal(rejStop.meta.ok, false);
  assert.equal(rejStop.meta.status, "unsupported");

  const tfunModel = `
begin model
begin functions
  f(x) = tfun('external.tfun', x)
end functions
begin molecule types
  A()
end molecule types
begin seed species
  A() 10
end seed species
begin reaction rules
  A() -> 0 f(time)
end reaction rules
end model
`;
  const rejTfun = runOp(ctx, {
    op: "nf_run",
    bngl_source: tfunModel,
    t_end: 1,
    n_steps: 5,
  });
  assert.equal(rejTfun.meta.ok, false);
  assert.equal(rejTfun.meta.status, "unsupported");
  assert.equal(rejTfun.meta.error.code, "HOST_FS_UNSUPPORTED");

  // NFnext engine inside bng3_nf WASM (explicit engine='nfnext' and engine='auto')
  const satModel = `
begin model
begin parameters
  kcat 2.0
  Km 25.0
end parameters
begin molecule types
  S()
  P()
end molecule types
begin seed species
  S() 100
  P() 0
end seed species
begin observables
  Molecules St S()
  Molecules Pt P()
end observables
begin reaction rules
  S() -> P() Sat(kcat, Km)
end reaction rules
end model
`;
  const nfnextRun = runOp(ctx, {
    op: "nf_run",
    engine: "nfnext",
    bngl_source: satModel,
    t_start: 0,
    t_end: 2,
    n_steps: 4,
    seed: 42,
    equil: 0.2,
  });
  assert.equal(nfnextRun.meta.ok, true, JSON.stringify(nfnextRun.meta));
  assert.equal(nfnextRun.meta.provenance.engine_core, "nfnext");
  assert.equal(nfnextRun.meta.provenance.network_free, true);
  assert.equal(nfnextRun.meta.sample_count, 5);
  assert.equal(nfnextRun.bufs.time.length, 5);
  assert.equal(nfnextRun.bufs.observables.length, 10);
  for (let i = 0; i < 5; i++) {
    assert.equal(
      nfnextRun.bufs.observables[i] + nfnextRun.bufs.observables[5 + i],
      100,
      "NFnext WASM must conserve S + P == 100",
    );
  }

  const autoRun = runOp(ctx, {
    op: "nf_run",
    engine: "auto",
    bngl_source: satModel,
    t_start: 0,
    t_end: 1,
    n_steps: 2,
    seed: 7,
  });
  assert.equal(autoRun.meta.ok, true, JSON.stringify(autoRun.meta));
  assert.equal(autoRun.meta.provenance.engine_core, "nfnext");

  const rejUtl = runOp(ctx, {
    op: "nf_run",
    engine: "nfnext",
    bngl_source: polymerModel,
    t_end: 1,
    n_steps: 2,
    utl: 3,
  });
  assert.equal(rejUtl.meta.ok, false);
  assert.equal(rejUtl.meta.status, "unsupported");

  nfMod._bng_host_close(ctx);
  console.log("[smoke v1] bng3_nf ALL CHECKS PASSED");
}

if (finitePath) {
  const createFinite = (await import(pathToFileURL(finitePath).href)).default;
  const finiteMod = await createFinite();
  assert.equal(finiteMod._bng_host_abi(), 0x00010000);
  const ctx = finiteMod._bng_host_open();
  assert.ok(ctx !== 0);
  const { runOp } = createHelper(finiteMod);

  const hello = runOp(ctx, { op: "hello" }).meta;
  assert.equal(hello.ok, true);
  assert.equal(hello.module_kind, "bng3_finite");
  if (manifest) {
    assert.equal(hello.bng3_commit, manifest.bng3_commit, "bng3_finite commit mismatch vs manifest");
  }
  assert.equal(hello.provenance.network_free, false);
  assert.ok(hello.capabilities.includes("session_parameter_scan"));

  // 1. Mixed SSA -> ODE with continue=>1 boundary dedup + record_firings + suffix
  const abSource = `
begin model
begin parameters
  k 1.0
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
begin reaction rules
  r_decay: A() -> B() k
end reaction rules
end model
begin actions
  generate_network({overwrite=>1})
  saveParameters("p0")
  saveConcentrations("c0")
  simulate({method=>"ssa",t_end=>1,n_steps=>10,seed=>7})
  setParameter("k", 2.0)
  simulate({method=>"ode",t_start=>1,t_end=>2,n_steps=>10,continue=>1})
end actions
`;

  const opened = runOp(ctx, {
    op: "session_open",
    bngl_source: abSource,
    source_name: "ab_mixed.bngl",
  });
  assert.equal(opened.meta.ok, true, JSON.stringify(opened.meta));
  const sh = opened.meta.session_handle;
  assert.ok(sh > 0);

  const ran = runOp(ctx, {
    op: "session_run_actions",
    session_handle: sh,
    mode: "authored",
    record_firings: true,
  });
  assert.equal(ran.meta.ok, true, JSON.stringify(ran.meta));
  assert.equal(ran.meta.provenance.network_free, false);
  assert.equal(ran.meta.provenance.phases_executed, 2);
  assert.equal(ran.meta.provenance.truncated, false);
  // Boundary deduplication: 11 rows (phase 0) + 10 rows (phase 1 with continue=>1) = 21
  assert.equal(ran.meta.sample_count, 21);
  assert.equal(ran.bufs.time.length, 21);
  assert.equal(ran.meta.phases[0].row_start, 0);
  assert.equal(ran.meta.phases[0].row_count, 11);
  assert.equal(ran.meta.phases[0].suffix, "");
  assert.equal(ran.meta.phases[1].row_start, 11);
  assert.equal(ran.meta.phases[1].row_count, 10);
  assert.equal(ran.meta.phases[1].continue, true);
  assert.ok(Array.isArray(ran.bufs.firing_log) && ran.bufs.firing_log.length > 0);
  assert.equal(ran.bufs.firing_log[0].reaction_index, 0);
  assert.equal(ran.bufs.firing_log[0].rule_index, 0);
  assert.ok(Array.isArray(ran.meta.reaction_labels) && ran.meta.reaction_labels.length === 1);
  assert.ok(ran.meta.terminal_state);
  assert.equal(ran.meta.terminal_state.species_concentrations.length, 2);

  // 2. session_eval_observable with matching_species_indices & weights
  const evalObs = runOp(ctx, {
    op: "session_eval_observable",
    session_handle: sh,
    pattern: "A()",
  });
  assert.equal(evalObs.meta.ok, true);
  assert.equal(evalObs.meta.matching_species_count, 1);
  assert.equal(evalObs.meta.matching_species_indices.length, 1);
  assert.equal(evalObs.meta.matching_species_weights.length, 1);

  // 3. steady_state stopping
  const ssModel = `
begin model
begin parameters
  k 10.0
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
begin reaction rules
  A() -> B() k
end reaction rules
end model
`;
  const ssOpen = runOp(ctx, { op: "session_open", bngl_source: ssModel });
  assert.equal(ssOpen.meta.ok, true);
  const ssRun = runOp(ctx, {
    op: "session_run_actions",
    session_handle: ssOpen.meta.session_handle,
    mode: "one_phase",
    phase_options: {
      solver: "cvode",
      t_end: 100,
      n_steps: 100,
      steady_state: true,
      steady_state_tol: 1e-4,
    },
  });
  assert.equal(ssRun.meta.ok, true, JSON.stringify(ssRun.meta));
  assert.equal(ssRun.meta.status, "stopped");
  assert.equal(ssRun.meta.provenance.truncation_reason, "steady_state");

  // 4. session_parameter_scan (1D)
  const scanRes = runOp(ctx, {
    op: "session_parameter_scan",
    session_handle: ssOpen.meta.session_handle,
    parameters: [{ name: "k", values: [0.5, 1.0, 2.0] }],
    mode: "one_phase",
    phase_options: { solver: "cvode", t_end: 1.0, n_steps: 10 },
  });
  assert.equal(scanRes.meta.ok, true, JSON.stringify(scanRes.meta));
  assert.equal(scanRes.meta.dimensions, 1);
  assert.equal(scanRes.meta.point_count, 3);
  assert.equal(scanRes.bufs.scan_grid.length, 3);
  assert.equal(scanRes.bufs.observables.length, 6);
  assert.equal(scanRes.bufs.scan_status.length, 3);
  assert.ok(scanRes.bufs.observables[0] > scanRes.bufs.observables[2]); // A(k=0.5) > A(k=2.0)

  // 5. PR #300 cap test: cap Phase 1 SSA mid-run -> Phase 2 ODE must NOT start
  const cappedModel = `
begin model
begin parameters
  k 1.0
end parameters
begin molecule types
  A()
  B()
end molecule types
begin seed species
  A() 1000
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
begin actions
  generate_network({overwrite=>1})
  simulate({method=>"ssa",t_end=>1,n_steps=>10,seed=>11,max_events=>25})
  simulate({method=>"ode",t_start=>1,t_end=>2,n_steps=>10,continue=>1})
end actions
`;
  const capOpen = runOp(ctx, { op: "session_open", bngl_source: cappedModel });
  assert.equal(capOpen.meta.ok, true);
  const capRun = runOp(ctx, {
    op: "session_run_actions",
    session_handle: capOpen.meta.session_handle,
    mode: "authored",
  });
  assert.equal(capRun.meta.ok, true, JSON.stringify(capRun.meta));
  assert.equal(capRun.meta.provenance.truncated, true);
  assert.equal(capRun.meta.provenance.truncation_reason, "maxEvents");
  assert.equal(capRun.meta.provenance.phases_executed, 1);
  assert.ok(capRun.meta.provenance.last_valid_time > 0 && capRun.meta.provenance.last_valid_time < 1.0);

  // 6. session_export_text: .net + JSON graph exports
  const netExp = runOp(ctx, {
    op: "session_export_text",
    session_handle: sh,
    format: "net",
  });
  assert.equal(netExp.meta.ok, true, JSON.stringify(netExp.meta));
  assert.ok(netExp.meta.text.includes("begin reactions"));

  for (const gfmt of ["contactmap", "regulatory", "rinf", "reaction_network", "process"]) {
    const gExp = runOp(ctx, {
      op: "session_export_text",
      session_handle: sh,
      format: gfmt,
      output_format: "json",
    });
    assert.equal(gExp.meta.ok, true, `${gfmt} JSON export failed: ${JSON.stringify(gExp.meta)}`);
    const parsedGraph = JSON.parse(gExp.meta.text);
    assert.equal(typeof parsedGraph, "object");
  }

  assert.equal(finiteMod._bng_host_release(ctx, sh), 0);
  assert.equal(finiteMod._bng_host_release(ctx, ssOpen.meta.session_handle), 0);
  assert.equal(finiteMod._bng_host_release(ctx, capOpen.meta.session_handle), 0);
  finiteMod._bng_host_close(ctx);
  console.log("[smoke v1] bng3_finite ALL CHECKS PASSED");
}

if (interchangePath) {
  const createInterchange = (await import(pathToFileURL(interchangePath).href)).default;
  const intMod = await createInterchange();
  assert.equal(intMod._bng_host_abi(), 0x00010000);
  const ctx = intMod._bng_host_open();
  assert.ok(ctx !== 0);
  const { runOp } = createHelper(intMod);

  const hello = runOp(ctx, { op: "hello" }).meta;
  assert.equal(hello.ok, true);
  assert.equal(hello.module_kind, "bng3_interchange");
  if (manifest) {
    assert.equal(hello.bng3_commit, manifest.bng3_commit, "bng3_interchange commit mismatch vs manifest");
  }
  assert.equal(hello.provenance.engine_core, "interchange");
  assert.ok(hello.capabilities.includes("sbml_to_bngl"));
  assert.ok(hello.capabilities.includes("bngl_to_export"));
  assert.ok(hello.capabilities.includes("analyze"));

  const decayModel = `
begin model
begin parameters
  k1 0.25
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
begin reaction rules
  R1: A() -> B() k1
end reaction rules
end model
`;

  let sbmlXml = "";
  for (const fmt of ["bngl", "net", "ode", "sbml", "sbml_multi", "sedml", "omex"]) {
    const exp = runOp(ctx, {
      op: "bngl_to_export",
      bngl_source: decayModel,
      format: fmt,
    });
    assert.equal(exp.meta.ok, true, `${fmt} export failed: ${JSON.stringify(exp.meta)}`);
    assert.ok(exp.bufs.text && exp.bufs.text.length > 0);
    if (fmt === "omex") {
      assert.ok(Array.isArray(exp.meta.files) && exp.meta.files.length >= 3);
    }
    if (fmt === "sbml") sbmlXml = exp.meta.text;
  }

  const imported = runOp(ctx, { op: "sbml_to_bngl", sbml_xml: sbmlXml });
  assert.equal(imported.meta.ok, true, JSON.stringify(imported.meta));
  assert.ok(imported.meta.bngl_source.includes("begin model"));

  const compRes = runOp(ctx, {
    op: "sbml_to_bngl",
    sbml_xml: `<?xml version="1.0" encoding="UTF-8"?><sbml xmlns="http://www.sbml.org/sbml/level3/version1/core" xmlns:comp="http://www.sbml.org/sbml/level3/version1/comp/version1" level="3" version="1" comp:required="true"><model id="c"><comp:listOfSubmodels><comp:submodel comp:id="s1" comp:modelRef="sub"/></comp:listOfSubmodels></model><comp:listOfModelDefinitions><comp:modelDefinition id="sub"><listOfCompartments><compartment id="cell" spatialDimensions="3" size="1" constant="true"/></listOfCompartments><listOfSpecies><species id="X" compartment="cell" initialAmount="5" hasOnlySubstanceUnits="true" boundaryCondition="false" constant="false"/></listOfSpecies></comp:modelDefinition></comp:listOfModelDefinitions></sbml>`,
  });
  assert.equal(compRes.meta.ok, true, JSON.stringify(compRes.meta));
  assert.ok(compRes.meta.bngl_source.includes("begin model"));

  const multiRes = runOp(ctx, {
    op: "sbml_to_bngl",
    sbml_xml: `<?xml version="1.0" encoding="UTF-8"?><sbml xmlns="http://www.sbml.org/sbml/level3/version1/core" xmlns:multi="http://www.sbml.org/sbml/level3/version1/multi/version1" level="3" version="1" multi:required="true"><model id="m_multi"><multi:listOfSpeciesTypes><multi:speciesType multi:id="st_A" multi:name="A"/></multi:listOfSpeciesTypes><listOfCompartments><compartment id="c" spatialDimensions="3" size="1" constant="true" multi:isType="false"/></listOfCompartments><listOfSpecies><species id="S1" compartment="c" initialAmount="10" hasOnlySubstanceUnits="true" boundaryCondition="false" constant="false" multi:speciesType="st_A"/></listOfSpecies></model></sbml>`,
  });
  assert.equal(multiRes.meta.ok, true, JSON.stringify(multiRes.meta));
  assert.ok(multiRes.meta.bngl_source.includes("begin molecule types"));

  const eventsRes = runOp(ctx, {
    op: "sbml_to_bngl",
    sbml_xml: `<?xml version="1.0" encoding="UTF-8"?><sbml xmlns="http://www.sbml.org/sbml/level3/version2/core" level="3" version="2"><model id="m_ev"><listOfParameters><parameter id="k" value="1" constant="false"/></listOfParameters><listOfEvents><event id="e1" useValuesFromTriggerTime="true"><trigger initialValue="true" persistent="true"><math xmlns="http://www.w3.org/1998/Math/MathML"><apply><geq/><csymbol definitionURL="http://www.sbml.org/sbml/symbols/time">time</csymbol><cn>2</cn></apply></math></trigger><listOfEventAssignments><eventAssignment variable="k"><math xmlns="http://www.w3.org/1998/Math/MathML"><cn>5</cn></math></eventAssignment></listOfEventAssignments></event></listOfEvents></model></sbml>`,
  });
  assert.equal(eventsRes.meta.ok, true, JSON.stringify(eventsRes.meta));
  assert.ok(eventsRes.meta.bngl_source.includes("setParameter"));

  const rejFbc = runOp(ctx, {
    op: "sbml_to_bngl",
    sbml_xml: `<?xml version="1.0" encoding="UTF-8"?><sbml xmlns="http://www.sbml.org/sbml/level3/version1/core" xmlns:fbc="http://www.sbml.org/sbml/level3/version1/fbc/version2" level="3" version="1" fbc:required="false"><model id="f"><fbc:listOfObjectives fbc:activeObjective="obj"><fbc:objective fbc:id="obj" fbc:type="maximize"/></fbc:listOfObjectives></model></sbml>`,
  });
  assert.equal(rejFbc.meta.ok, false);
  assert.equal(rejFbc.meta.status, "unsupported");
  assert.equal(rejFbc.meta.error.code, "UNSUPPORTED_SBML_PACKAGE");
  assert.deepEqual(rejFbc.meta.unsupported_packages, ["fbc"]);

  const checks = [
    { analysis: "crnt", bngl_source: decayModel },
    { analysis: "fim", bngl_source: decayModel },
    { analysis: "flux", bngl_source: decayModel },
    {
      analysis: "bifurcation_stability",
      bngl_source: decayModel,
      options: { parameter_name: "k1", param_min: 0.1, param_max: 0.5, num_steps: 5 },
    },
    { analysis: "network_metrics", bngl_source: decayModel },
    { analysis: "lna", bngl_source: decayModel },
    {
      analysis: "lna",
      bngl_source: decayModel,
      options: { time_course: true, t_end: 4.0, n_steps: 4 },
    },
    {
      analysis: "nca",
      options: { times: [0, 1, 2, 4, 6], concentrations: [100, 77.88, 60.65, 36.79, 22.31], dose: 1000 },
    },
    {
      analysis: "fit_parameters",
      bngl_source: decayModel,
      options: {
        parameter_names: ["k1"],
        observable_names: ["A_obs"],
        time_points: [0, 1, 2, 4],
        observed_values: [[100], [70.47], [49.66], [24.66]],
        lower_bounds: [0.05],
        upper_bounds: [1.0],
        initial_guess: [0.5],
        max_evaluations: 80,
      },
    },
    {
      analysis: "profile_likelihood",
      bngl_source: decayModel,
      options: {
        parameter_names: ["k1"],
        observable_names: ["A_obs"],
        time_points: [0, 1, 2],
        observed_values: [[100], [77.88], [60.65]],
        lower_bounds: [0.1],
        upper_bounds: [0.5],
        mle_params: [0.25],
        num_grid_points: 5,
        max_evaluations: 30,
      },
    },
    {
      analysis: "abc_smc",
      bngl_source: decayModel,
      options: {
        parameter_names: ["k1"],
        observable_names: ["A_obs"],
        time_points: [0, 1, 2],
        observed_values: [[100], [77.88], [60.65]],
        lower_bounds: [0.05],
        upper_bounds: [0.8],
        num_particles: 20,
        max_populations: 2,
        max_evaluations_per_pop: 80,
      },
    },
    {
      analysis: "sobol",
      bngl_source: decayModel,
      options: {
        parameter_names: ["k1"],
        lower_bounds: [0.1],
        upper_bounds: [0.5],
        observable: "A_obs",
        t_end: 2,
        n_steps: 5,
        base_samples: 8,
        num_bootstrap: 10,
      },
    },
    {
      analysis: "temporal_it",
      options: {
        series: [[1, 0], [0.5, 1], [0, 0.5], [0.5, 0], [1, 0.5], [0.5, 1]],
        channel_names: ["X", "Y"],
        num_time_bins: 6,
      },
    },
    { analysis: "conservation_laws", bngl_source: decayModel },
    { analysis: "stiffness", bngl_source: decayModel },
  ];
  for (const c of checks) {
    const res = runOp(ctx, { op: "analyze", ...c });
    assert.equal(res.meta.ok, true, `${c.analysis} failed: ${JSON.stringify(res.meta)}`);
    assert.ok(res.meta.result && typeof res.meta.result === "object");
  }

  intMod._bng_host_close(ctx);
  console.log("[smoke v1] bng3_interchange ALL CHECKS PASSED");
}

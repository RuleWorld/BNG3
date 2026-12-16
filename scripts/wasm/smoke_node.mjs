#!/usr/bin/env node
/**
 * B0 Node/WASM smoke test + link/size/imports/exports receipt generator.
 *
 * Usage:
 *   node scripts/wasm/smoke_node.mjs <path/to/bng3_host_wasm.mjs> [--receipt <out.json>]
 */
import assert from "node:assert/strict";
import { createHash } from "node:crypto";
import fs from "node:fs";
import path from "node:path";
import { pathToFileURL } from "node:url";
import { gzipSync } from "node:zlib";

const args = process.argv.slice(2);
if (args.length < 1) {
  console.error("Usage: smoke_node.mjs <bng3_host_wasm.mjs> [--receipt <receipt.json>]");
  process.exit(2);
}

const modulePath = path.resolve(args[0]);
const wasmPath = modulePath.replace(/\.mjs$/, ".wasm");
let receiptPath = null;
for (let i = 1; i < args.length; i++) {
  if (args[i] === "--receipt" && i + 1 < args.length) {
    receiptPath = path.resolve(args[++i]);
  }
}

assert.ok(fs.existsSync(modulePath), `Missing JS loader: ${modulePath}`);
assert.ok(fs.existsSync(wasmPath), `Missing WASM binary: ${wasmPath}`);

const jsBytes = fs.readFileSync(modulePath);
const wasmBytes = fs.readFileSync(wasmPath);
const wasmMod = new WebAssembly.Module(wasmBytes);
const wasmImports = WebAssembly.Module.imports(wasmMod).map((imp) => ({
  module: imp.module,
  name: imp.name,
  kind: imp.kind,
}));
const wasmExports = WebAssembly.Module.exports(wasmMod).map((exp) => ({
  name: exp.name,
  kind: exp.kind,
}));

const beforeFiles = new Set(fs.readdirSync(process.cwd()));

const createModule = (await import(pathToFileURL(modulePath).href)).default;
const mod = await createModule();

const encoder = new TextEncoder();
const decoder = new TextDecoder("utf-8");

function callJson(ctx, obj) {
  const payload = encoder.encode(JSON.stringify(obj));
  const reqPtr = mod._bng_host_alloc(payload.length);
  const respHandlePtr = mod._bng_host_alloc(4);
  assert.ok(reqPtr !== 0 && respHandlePtr !== 0, "WASM allocation failed");
  try {
    mod.HEAPU8.set(payload, reqPtr);
    const rc = mod._bng_host_call(ctx, reqPtr, payload.length, respHandlePtr);
    assert.equal(rc, 0, `bng_host_call failed with rc=${rc}`);
    const handle = mod.HEAPU32[respHandlePtr >>> 2];
    assert.ok(handle !== 0, "bng_host_call returned zero response handle");
    return handle;
  } finally {
    mod._bng_host_free(reqPtr);
    mod._bng_host_free(respHandlePtr);
  }
}

function readBufferBytes(ctx, resp, bufferIdx) {
  const sizePtr = mod._bng_host_alloc(4);
  try {
    const rc = mod._bng_host_buffer_size(ctx, resp, bufferIdx, sizePtr);
    assert.equal(rc, 0, `bng_host_buffer_size(${bufferIdx}) failed with rc=${rc}`);
    const size = mod.HEAPU32[sizePtr >>> 2];
    if (size === 0) return new Uint8Array(0);
    const dstPtr = mod._bng_host_alloc(size);
    try {
      const crc = mod._bng_host_copy(ctx, resp, bufferIdx, 0, dstPtr, size);
      assert.equal(crc, 0, `bng_host_copy(${bufferIdx}) failed with rc=${crc}`);
      // Copy out of WASM heap into JS-owned ArrayBuffer (never retain heap views).
      return new Uint8Array(mod.HEAPU8.slice(dstPtr, dstPtr + size));
    } finally {
      mod._bng_host_free(dstPtr);
    }
  } finally {
    mod._bng_host_free(sizePtr);
  }
}

function readJson(ctx, resp) {
  const bytes = readBufferBytes(ctx, resp, 0);
  return JSON.parse(decoder.decode(bytes));
}

function readFloat64(ctx, resp, bufferIdx) {
  const bytes = readBufferBytes(ctx, resp, bufferIdx);
  assert.equal(bytes.byteLength % 8, 0, "f64 buffer byteLength must be multiple of 8");
  return new Float64Array(bytes.buffer, bytes.byteOffset, bytes.byteLength / 8);
}

// --- Execute smoke checks ---
const abi = mod._bng_host_abi();
assert.equal(abi, 0x00000001, `Expected ABI 0x00000001, got ${abi}`);

const ctx = mod._bng_host_open();
assert.ok(ctx !== 0, "bng_host_open returned 0");

// 1. Hello handshake + stale handle check
const helloHandle = callJson(ctx, { op: "hello" });
const hello = readJson(ctx, helloHandle);
assert.equal(hello.status, "complete");
assert.equal(hello.target, "wasm32-emscripten");
assert.deepEqual(hello.supportedMethods, ["cvode"]);
assert.equal(mod._bng_host_release(ctx, helloHandle), 0);
assert.equal(mod._bng_host_release(ctx, helloHandle), -2, "double release must return -2");

// 2. Analytic A -> B via CVODE
const abSource = [
  "begin model",
  "begin parameters",
  "  k 1.0",
  "end parameters",
  "begin molecule types",
  "  A()",
  "  B()",
  "end molecule types",
  "begin seed species",
  "  A() 100",
  "  B() 0",
  "end seed species",
  "begin observables",
  "  Molecules A_obs A()",
  "  Molecules B_obs B()",
  "end observables",
  "begin reaction rules",
  "  A() -> B() k",
  "end reaction rules",
  "end model",
  "",
].join("\n");

const abHandle = callJson(ctx, {
  op: "smoke_run",
  sourceName: "ab_decay.bngl",
  method: "cvode",
  tStart: 0.0,
  tEnd: 2.0,
  nSteps: 20,
  rtol: 1e-9,
  atol: 1e-12,
  source: abSource,
});
const abMeta = readJson(ctx, abHandle);
assert.equal(abMeta.status, "complete", `A->B failed: ${JSON.stringify(abMeta)}`);
assert.equal(abMeta.method, "cvode");
assert.equal(abMeta.generationConverged, true);
assert.equal(abMeta.generationPrunedSpecies, false);
assert.equal(abMeta.speciesCount, 2);
assert.equal(abMeta.reactionCount, 1);
assert.equal(abMeta.observableCount, 2);
assert.equal(abMeta.sampleCount, 21);
assert.equal(abMeta.reachedRequestedEnd, true);

const times = readFloat64(ctx, abHandle, 1);
const species = readFloat64(ctx, abHandle, 2);
const obs = readFloat64(ctx, abHandle, 3);
assert.equal(times.length, 21);
assert.equal(species.length, 42);
assert.equal(obs.length, 42);
assert.ok(Math.abs(times[times.length - 1] - 2.0) <= 1e-12);

let maxErrA = 0;
let maxErrB = 0;
let maxConsErr = 0;
for (let i = 0; i < times.length; i++) {
  const t = times[i];
  const aRef = 100.0 * Math.exp(-t);
  const bRef = 100.0 * (1.0 - Math.exp(-t));
  const aObs = obs[0 * 21 + i];
  const bObs = obs[1 * 21 + i];
  const errA = Math.abs(aObs - aRef);
  const errB = Math.abs(bObs - bRef);
  const consErr = Math.abs(aObs + bObs - 100.0);
  maxErrA = Math.max(maxErrA, errA);
  maxErrB = Math.max(maxErrB, errB);
  maxConsErr = Math.max(maxConsErr, consErr);
  assert.ok(errA <= 1e-8 + 1e-6 * Math.abs(aRef), `A(t=${t}) err=${errA}`);
  assert.ok(errB <= 1e-8 + 1e-6 * Math.abs(bRef), `B(t=${t}) err=${errB}`);
  assert.ok(consErr <= 1e-8, `conservation(t=${t}) err=${consErr}`);
}
assert.equal(mod._bng_host_release(ctx, abHandle), 0);

// 3. Real parse error
const parseErrHandle = callJson(ctx, {
  op: "smoke_run",
  sourceName: "broken.bngl",
  source: "begin model\nbegin reaction rules\n  A( -> ???\nend model\n",
});
const parseErr = readJson(ctx, parseErrHandle);
assert.equal(parseErr.status, "failed");
assert.equal(parseErr.stage, "parse");
assert.equal(parseErr.errorCode, "PARSE_ERROR");
assert.equal(mod._bng_host_release(ctx, parseErrHandle), 0);

// 4. Explicit unsupported option (method + host I/O)
const unsupMethodHandle = callJson(ctx, {
  op: "smoke_run",
  method: "nfsim",
  source: abSource,
});
const unsupMethod = readJson(ctx, unsupMethodHandle);
assert.equal(unsupMethod.status, "unsupported");
assert.equal(unsupMethod.errorCode, "UNSUPPORTED_METHOD");
assert.equal(mod._bng_host_release(ctx, unsupMethodHandle), 0);

const unsupIoHandle = callJson(ctx, {
  op: "smoke_run",
  method: "cvode",
  saveProgress: true,
  source: abSource,
});
const unsupIo = readJson(ctx, unsupIoHandle);
assert.equal(unsupIo.status, "unsupported");
assert.equal(unsupIo.errorCode, "UNSUPPORTED_HOST_IO");
assert.equal(mod._bng_host_release(ctx, unsupIoHandle), 0);

// 5. Invalid numeric option
const badNumHandle = callJson(ctx, {
  op: "smoke_run",
  method: "cvode",
  tStart: 5.0,
  tEnd: 1.0,
  source: abSource,
});
const badNum = readJson(ctx, badNumHandle);
assert.equal(badNum.status, "failed");
assert.equal(badNum.errorCode, "INVALID_NUMERIC_OPTION");
assert.equal(mod._bng_host_release(ctx, badNumHandle), 0);

// 6. Simple release cycle (10 open/call/release/close iterations)
for (let i = 0; i < 10; i++) {
  const h = callJson(ctx, { op: "hello" });
  assert.equal(mod._bng_host_release(ctx, h), 0);
}

mod._bng_host_close(ctx);
assert.equal(mod._bng_host_release(ctx, 1), -1, "closed context must return -1");

// 7. No ambient simulation files created in CWD
const afterFiles = new Set(fs.readdirSync(process.cwd()));
assert.deepEqual([...afterFiles].sort(), [...beforeFiles].sort(), "Unexpected files created in CWD");

const jsGzipBytes = gzipSync(jsBytes, { level: 9 }).length;
const wasmGzipBytes = gzipSync(wasmBytes, { level: 9 }).length;

const receipt = {
  schemaVersion: "0.1.0",
  profile: "hosted-finite-b0",
  abi,
  bng3Version: hello.bng3Version,
  nodeVersion: process.version,
  artifacts: {
    loader: {
      file: path.basename(modulePath),
      bytes: jsBytes.length,
      gzipBytes: jsGzipBytes,
      sha256: createHash("sha256").update(jsBytes).digest("hex"),
    },
    wasm: {
      file: path.basename(wasmPath),
      bytes: wasmBytes.length,
      gzipBytes: wasmGzipBytes,
      sha256: createHash("sha256").update(wasmBytes).digest("hex"),
    },
    combinedGzipBytes: jsGzipBytes + wasmGzipBytes,
  },
  wasmImports,
  wasmExports,
  smokeMetrics: {
    abMaxErrA: maxErrA,
    abMaxErrB: maxErrB,
    abMaxConservationErr: maxConsErr,
    finalTime: times[times.length - 1],
    sampleCount: times.length,
    speciesCount: abMeta.speciesCount,
    reactionCount: abMeta.reactionCount,
  },
  unresolvedPortability: [
    "threads: OdeIntegrator::integrateBatchSSA guarded under BNG3_HOSTED_PROFILE (explicitly rejected)",
    "filesystem: NetworkGenerator::generate(path), OdeIntegrator::writeOutputFiles, TfunReader file reads unreachable; save_progress/print_net/netfile/binary_output explicitly rejected",
    "ida_dae: sundials_ida_static excluded and OdeIntegrator::integrateIda guarded under BNG3_HOSTED_PROFILE (explicitly rejected)",
    "nfsim_nfnext: nfsim_core and bng_nfnext excluded from finite hosted closure",
  ],
};

console.log(
  `[wasm smoke] ALL CHECKS PASSED | wasm=${wasmBytes.length}B (gzip=${wasmGzipBytes}B) | loader+wasm gzip=${jsGzipBytes + wasmGzipBytes}B | maxErrA=${maxErrA.toExponential(3)} | maxConsErr=${maxConsErr.toExponential(3)}`
);

if (receiptPath) {
  fs.mkdirSync(path.dirname(receiptPath), { recursive: true });
  fs.writeFileSync(receiptPath, JSON.stringify(receipt, null, 2) + "\n", "utf-8");
  console.log(`[wasm smoke] Wrote receipt: ${receiptPath}`);
}

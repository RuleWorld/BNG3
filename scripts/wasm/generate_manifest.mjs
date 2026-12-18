#!/usr/bin/env node
/**
 * Generate bng3-wasm-manifest.json for built Emscripten/WASM BNG3 modules.
 *
 * Usage:
 *   node scripts/wasm/generate_manifest.mjs \
 *     [--finite <path/to/bng3_finite.mjs>] \
 *     [--nf <path/to/bng3_nf.mjs>] \
 *     [--interchange <path/to/bng3_interchange.mjs>] \
 *     --out <path/to/bng3-wasm-manifest.json>
 */
import assert from "node:assert/strict";
import { execFileSync } from "node:child_process";
import { createHash } from "node:crypto";
import fs from "node:fs";
import path from "node:path";
import { fileURLToPath } from "node:url";
import { gzipSync } from "node:zlib";

const __dirname = path.dirname(fileURLToPath(import.meta.url));
const repoRoot = path.resolve(__dirname, "../..");

function parseArgs(argv) {
  const out = {};
  for (let i = 0; i < argv.length; i++) {
    const a = argv[i];
    if (a === "--nf" && i + 1 < argv.length) out.nf = path.resolve(argv[++i]);
    else if (a === "--finite" && i + 1 < argv.length) out.finite = path.resolve(argv[++i]);
    else if (a === "--interchange" && i + 1 < argv.length) out.interchange = path.resolve(argv[++i]);
    else if (a === "--out" && i + 1 < argv.length) out.out = path.resolve(argv[++i]);
    else if (a === "--emcc-version" && i + 1 < argv.length) out.emccVersion = argv[++i];
    else if (a === "--commit" && i + 1 < argv.length) out.commit = argv[++i];
  }
  return out;
}

function detectGitCommit() {
  try {
    return execFileSync("git", ["-C", repoRoot, "rev-parse", "HEAD"], {
      encoding: "utf-8",
    }).trim();
  } catch {
    return "unknown";
  }
}

function detectEmccVersion() {
  try {
    const out = execFileSync("emcc", ["--version"], { encoding: "utf-8" });
    const firstLine = out.split(/\r?\n/)[0] || "";
    const match = firstLine.match(/\)\s+([^\s(]+)/);
    return match ? match[1] : firstLine.trim();
  } catch {
    return "unknown";
  }
}

function detectBng3Version() {
  try {
    const cmakeText = fs.readFileSync(path.join(repoRoot, "CMakeLists.txt"), "utf-8");
    const m = cmakeText.match(/set\(BNG3_VERSION_STRING\s+"([^"]+)"\)/);
    return m ? m[1] : "3.0.0a1";
  } catch {
    return "3.0.0a1";
  }
}

function digestPair(mjsPath) {
  const wasmPath = mjsPath.replace(/\.mjs$/, ".wasm");
  assert.ok(fs.existsSync(mjsPath), `Missing .mjs file: ${mjsPath}`);
  assert.ok(fs.existsSync(wasmPath), `Missing .wasm file: ${wasmPath}`);
  const jsBuf = fs.readFileSync(mjsPath);
  const wasmBuf = fs.readFileSync(wasmPath);
  return {
    js: {
      path: path.basename(mjsPath),
      sha256: createHash("sha256").update(jsBuf).digest("hex"),
      bytes: jsBuf.length,
      gzip_bytes: gzipSync(jsBuf, { level: 9 }).length,
    },
    wasm: {
      path: path.basename(wasmPath),
      sha256: createHash("sha256").update(wasmBuf).digest("hex"),
      bytes: wasmBuf.length,
      gzip_bytes: gzipSync(wasmBuf, { level: 9 }).length,
    },
  };
}

const args = parseArgs(process.argv.slice(2));
if (!args.out || (!args.nf && !args.finite && !args.interchange)) {
  console.error(
    "Usage: generate_manifest.mjs [--finite <bng3_finite.mjs>] [--nf <bng3_nf.mjs>] [--interchange <bng3_interchange.mjs>] --out <bng3-wasm-manifest.json>"
  );
  process.exit(2);
}

const versionsJson = JSON.parse(
  fs.readFileSync(path.join(__dirname, "versions.json"), "utf-8")
);

const modules = {};
if (args.finite) {
  const d = digestPair(args.finite);
  modules.bng3_finite = {
    js: d.js,
    wasm: d.wasm,
    capabilities: [
      "hello",
      "session_open",
      "session_validate",
      "session_update",
      "session_generate_network",
      "session_run_actions",
      "session_resume",
      "session_parameter_scan",
      "session_eval_observable",
      "session_export_text",
    ],
    initial_memory: 33554432,
    maximum_memory: 268435456,
  };
}

if (args.nf) {
  const d = digestPair(args.nf);
  modules.bng3_nf = {
    js: d.js,
    wasm: d.wasm,
    capabilities: ["hello", "nf_run"],
    initial_memory: 33554432,
    maximum_memory: 536870912,
  };
}

if (args.interchange) {
  const d = digestPair(args.interchange);
  modules.bng3_interchange = {
    js: d.js,
    wasm: d.wasm,
    capabilities: ["hello", "sbml_to_bngl", "bngl_to_export", "analyze"],
    initial_memory: 33554432,
    maximum_memory: 268435456,
  };
}

const manifest = {
  schema_version: "1.0.0",
  bng3_version: detectBng3Version(),
  bng3_commit: args.commit || detectGitCommit(),
  abi_version: 0x00010000,
  emsdk_version: args.emccVersion || detectEmccVersion(),
  ci_emsdk_pin: versionsJson?.emscripten?.ciPin || "6.0.10",
  sundials_tag: versionsJson?.dependencies?.sundials?.tag || "v7.6.0",
  antlr4_version: versionsJson?.dependencies?.antlr4?.tag || "4.13.2",
  built_at: new Date().toISOString(),
  modules,
};

fs.mkdirSync(path.dirname(args.out), { recursive: true });
fs.writeFileSync(args.out, JSON.stringify(manifest, null, 2) + "\n", "utf-8");
console.log(`[wasm manifest] Wrote ${args.out}`);
for (const [k, v] of Object.entries(modules)) {
  console.log(
    `  ${k}: js=${v.js.bytes}B (gzip=${v.js.gzip_bytes}B), wasm=${v.wasm.bytes}B (gzip=${v.wasm.gzip_bytes}B), wasm_sha256=${v.wasm.sha256}`
  );
}

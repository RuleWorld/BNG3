# ADR 0005: Hosted Finite Engine Profile and Shared WebAssembly Runtime

Status: Proposed (B0 feasibility and smoke baseline)

## Context

BioNetGen 3 (BNG3) and BioNetGen Playground (`RuleWorld/bngplayground`) currently execute BNGL through separate stacks: BNG3 owns the canonical C++ parser, compiler, rule-network generator, and finite solvers, while Playground maintains a TypeScript parser/expander/simulator alongside separate third-party WebAssembly builds. Maintaining two independent BNGL execution semantics causes drift in stoichiometry, rate laws, continuation state, and solver behavior.

This ADR establishes the architecture for making BNG3 the single upstream owner of BNGL execution semantics for both browser and Node/MCP hosts without duplicating C++ semantics in TypeScript or compromising native BNG3 builds.

## Decisions

### 1. Upstream Semantic Ownership

- **BNG3 is the upstream owner of BNGL execution semantics** (parsing, compilation, rule-network generation, and finite ODE/SSA execution).
- Playground remains the editor, visualizer, client, and analysis/UI orchestrator.
- Any remaining TypeScript execution path in Playground is an explicit, attributed, time-bounded compatibility route—never a scientific oracle and never a silent mid-run fallback when BNG3 is selected.

### 2. Shared Immutable WebAssembly Artifact

- BNG3 builds a single-threaded, bounded **hosted profile** via Emscripten as a modular ES module (`ENVIRONMENT=web,worker,node`).
- Both Playground's dedicated browser worker and Node worker threads (for the initial MCP release) consume **the exact same immutable WASM bytes** pinned by digest and ABI version.
- No pthreads, `SharedArrayBuffer` (COOP/COEP), dynamic loading, or implicit host filesystem I/O are required.

### 3. Finite Hosted Profile Scope

The hosted profile compiles only the minimal finite dependency closure:

- **Included**: `nauty`, `bng_units`, `bng_core`, `bng_ast`, `bng_parser` (ANTLR4 C++ runtime + pre-generated parser), `bng_compile`, `bng_hosted_core` (`NetworkGenerator`, `NetworkRulePlan`, `LegacyNetworkRuleKernel`, `ObservableProjection`, `EventClock`, `OdeIntegrator` CVODE/SSA paths, and `NetWriter` pure unit/rate helpers), and serial `SUNDIALS` CVODE (dense + SPGMR linear solvers, fixed-point nonlinear solver, 64-bit `sunindextype`).
- **Explicitly excluded** (compile-guarded or not linked; never approximated):
  - `nfsim_core` and `bng_nfnext` (network-free simulation has its own qualification gate)
  - `sundials_ida_static` (DAE/algebraic rules)
  - `BatchSsa`, `GpuSsaBackend` (Metal/CUDA), and `std::thread` / `Threads::Threads`
  - `ActionDispatch`, `Console`, `BatchRunner`, `SbmlReader` / `TinyXML`, and implicit filesystem I/O (`save_progress`, `print_net`, `netfile`, `readFile`, `writeFile`, file-backed `tfun`)
  - `pybind11` and CLI executables
- Strict floating-point flags (`-fno-fast-math`), explicit C++ exception handling (`-fexceptions`), and bounded WebAssembly heap (`INITIAL_MEMORY` / `MAXIMUM_MEMORY`) are mandatory.

### 4. Narrow Versioned C ABI

The host bridge exposes a narrow versioned C ABI (no C++ ABI, no Embind class graph, no virtual-filesystem `.gdat` round-trip, no stdio scraping):

```c
uint32_t bng_host_abi(void);
uint32_t bng_host_open(void);
int32_t  bng_host_call(uint32_t ctx, const uint8_t *req, uint32_t len,
                       uint32_t *response);
int32_t  bng_host_buffer_size(uint32_t ctx, uint32_t response, uint32_t buffer,
                              uint32_t *out_size);
int32_t  bng_host_copy(uint32_t ctx, uint32_t response, uint32_t buffer,
                       uint32_t offset, uint8_t *dst, uint32_t n);
int32_t  bng_host_release(uint32_t ctx, uint32_t handle);
void     bng_host_close(uint32_t ctx);
```

- Buffer `0` carries UTF-8 JSON metadata, diagnostics, provenance, and dimensions.
- Buffers `1..N` carry contiguous little-endian IEEE 754 `f64` arrays (time grid, column-major species concentrations, column-major observables).
- Handles use generation tracking internally so stale, zero, or mistyped handles are rejected deterministically.
- Semantic failures (parse, compile, capability, limit, non-finite values) are returned as structured JSON payloads without relying on `stderr`.

### 5. Initial Budgets and Non-Goals for B0

- **Target budgets to ratify at B0/B1**: extra loader + WASM <= 2 MiB gzipped; bounded worker heap (<= 256 MiB peak on desktop corpus); no eager main-bundle download.
- **B0 non-goals**: no production release artifact, no cross-repo default toggles, no full action protocol executor (deferred to B2), and no claim that all BNG3 features are browser-supported.

## Unresolved Portability Items and Next Steps

1. **Threads (`std::thread` / `std::async`)**: isolated to `OdeIntegrator::integrateBatchSSA`; guarded under `BNG3_HOSTED_PROFILE` to fail explicitly. Single-trajectory execution is single-threaded.
2. **Filesystem (`std::filesystem` / `std::fstream`)**: `NetworkGenerator::generate(path)`, `OdeIntegrator::writeOutputFiles`, and `TfunReader::read(path)` remain unreachable in hosted execution; B1/B2 will extract pure in-memory action execution and later support hashed in-memory file maps.
3. **IDA (DAE / algebraic rules)**: guarded under `BNG3_HOSTED_PROFILE` to fail explicitly; linking `sundials_ida_static` is deferred until algebraic-rule qualification.
4. **NFsim / NFnext**: excluded from the finite hosted profile; any future network-free WASM module will be built and qualified independently.
5. **Fallback if WASM linking or memory budgets fail**: keep the same C ABI and contract, emit inspect/network as dev-only evidence if solver linking fails, or run native BNG3 under a bounded Node worker/process boundary rather than splitting semantics.

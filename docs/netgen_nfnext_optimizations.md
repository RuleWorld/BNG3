# Network Generation & NFnext Optimization Ledger

Daily profile-guided optimization ledger strictly scoped to BNG3's unique performance surfaces:
1. **Network Generation & Pattern Matching** (`cpp/engine/`, `cpp/ast/`, `cpp/core/`)
2. **Network-Free `NFnext`** (`cpp/nfnext/`)

---

## 2026-12-16 — Network Generation & Pattern Matching Pass (3 Optimizations)

- **Branch**: `perf/daily-netgen-nfnext-2026-12-16`
- **Base**: `main` (`6402d637`)
- **Hardware**: Apple M5 Pro, 15 CPU cores, 24 GiB RAM (macOS)
- **Build configuration**: Identical Release builds (`cmake -B build -G Ninja -DCMAKE_BUILD_TYPE=Release`) in isolated baseline and candidate worktrees
- **Methodology**: Per-model warmup (1 run each) followed by interleaved A/B/A/B timing (5 reps per model, 3 reps on `e7_gen`, alternating order per rep), measuring `NetworkGenerator::generateNative` total time (`BNG_NG_TIMING=1`) and verifying byte-identical `.net` outputs.

### Accepted Optimizations

1. **`977aa5ed` — `perf(netgen): eliminate redundant graph copies and hash churn in product splitting`** (`cpp/ast/ReactionRule.cpp`)
   - Moved `componentGraph` into `products.emplace_back(std::move(componentGraph))` instead of copying an lvalue `PatternGraph` (which previously deep-cloned every product graph a second time).
   - Replaced `std::set<Node*>` and per-component `std::unordered_map<Node*, Node*>` in `splitIntoSpeciesGraphsImpl` with dense temporary node indices (`0..N-1`, saving and restoring original indices on both source and cloned nodes) and flat `std::vector` visited/clone arrays.
   - Reserved `clones` and hoisted source-clone lookups out of the inner edge loop in `cloneGraphIntoTarget`.
   - Individual interleaved gain vs baseline: **+5.8% to +20.0%** across all 10 models.

2. **`ad6ff0a6` — `perf(core): replace Ullmann std::map matrix with flat dense rows and lazy stack`** (`cpp/core/Ullmann.hpp`, `cpp/core/Ullmann.cpp`, `tests/cpp/test_ullmann.cpp`)
   - Replaced `ullmann_M_t` (`std::map<Node*, node_container_t*>`) and eager `pa * pa` heap allocations in `UllmannBase` with flat `std::vector<node_container_t>` rows indexed by deterministic `rowOrder` (`0..pa-1`).
   - Added immediate early exit in `build_M0()` when any pattern node has zero compatible targets, and lazily initialized `ga_out_adj`/`ga_in_adj` (dense `Ga` adjacency lists with safe index save/restore for `&Ga == &Gb` self-automorphism calls) and `M_vec` only when `M0` and initial refinement succeed.
   - Replaced `std::map::find` and `vector::erase` in `refine_M()` with O(1) dense array indexing and order-preserving in-place compaction.
   - Added focused regression test in `tests/cpp/test_ullmann.cpp` covering empty pattern, infeasible `M0` early exit, and `&Ga == &Gb` self-automorphism aliasing.
   - Cumulative interleaved gain (Opt 1 + Opt 2) vs baseline: **+23.1% to +79.0%** across all benchmarked models.

3. **`21c01106` — `perf(core): add NodeType/StateType pointer fast paths and speed up BNG2/label serialization`** (`cpp/core/BNGcore.hpp`, `cpp/core/NodeType.cpp`, `cpp/core/Node.cpp`, `cpp/core/PatternGraph.cpp`)
   - Added pointer-identity fast paths (`this == &type2`) to `NodeType::operator==`, `NodeType::less`, `NodeType::operator<`, `StateType::operator==` (also eliminating two `std::string` value copies from `get_label()`), and `compareNodeTypesStrict` (with `NodeType::has_parent_type()`).
   - Deduplicated `PatternGraph::get_BNG2_string()` overloads, removed the redundant full-graph `Node::less` sort over component/bond nodes before filtering root molecules, skipped sorting for single-molecule species, lazily cached sorted component lists per root molecule during multi-molecule sorting, and replaced `std::stringstream` with direct `std::string` assembly in `get_BNG2_string` and `get_label`.

### Interleaved A/B/A/B Results (Cumulative vs Baseline `6402d637`)

| Model | Class | Species / Rxns | Baseline (ms) | Candidate (ms) | Speedup | `.net` vs Baseline | `BNG2.pl` Oracle |
|---|---|---:|---:|---:|---:|---|---|
| `tlbr_gen` | Small / polyvalent | 19 / 29 | 7.97 | 4.72 | **+40.7%** (1.69x) | Byte-EXACT | MATCH (19/29) |
| `blbr_gen` | Medium / polyvalent | 20 / 92 | 54.32 | 26.25 | **+51.7%** (2.07x) | Byte-EXACT | MATCH (20/92) |
| `Motivating_cBNGL` | Compartmental | 78 / 354 | 34.98 | 24.29 | **+30.5%** (1.44x) | Byte-EXACT | MATCH (78/354) |
| `egfr_net_gen` | Large signaling | 356 / 3,749 | 588.10 | 327.46 | **+44.3%** (1.80x) | Byte-EXACT | MATCH (356/3,749) |
| `fceri_ji_gen` | Large signaling | 354 / 3,680 | 481.85 | 257.71 | **+46.5%** (1.87x) | Byte-EXACT | N/A (Perl error)* |
| `e5_gen` | Combinatorial multisite | 1,026 / 7,680 | 559.91 | 343.29 | **+38.7%** (1.63x) | Byte-EXACT | MATCH (1,026/7,680) |
| `e6_gen` | Large combinatorial | 4,098 / 36,864 | 2,983.97 | 1,968.74 | **+34.0%** (1.52x) | Byte-EXACT | — |
| `e7_gen` | Very large combinatorial | 16,386 / 172,032 | 13,268.60 | 8,354.95 | **+37.0%** (1.59x) | Byte-EXACT | — |
| `isingspin_localfcn` | Local functions | 64 / 496 | 741.14 | 293.94 | **+60.3%** (2.52x) | Byte-EXACT | MATCH (64/496) |
| `isingspin_energy` | Energy / Arrhenius | 64 / 480 | 563.86 | 166.71 | **+70.4%** (3.38x) | Byte-EXACT | MATCH (64/480) |

\* `fceri_ji_gen.bngl` exits nonzero under legacy `BNG2.pl`; BNG3 candidate output is byte-identical to BNG3 baseline.

### Verification Summary
- **C++ CTest**: `936/936` passed (100%, 0 failures).
- **Python `tests/python`**: `5,400` passed, `28` skipped, `2` xfailed, `0` regressions (the 3 environment-specific failures—`test_b18_jax_ssa_never_fires_zero_propensity_or_goes_negative`, `test_generated_notebooks_execute_in_qualified_kernel`, and `test_formal_lean_crnt_export_bridge`—reproduced identically on unmodified `origin/main`).
- **Diff hygiene**: `git diff --check` clean.

### Rejected / Deferred Experiments
- None rejected on this pass.
- **Next alternating focus**: `NFnext` (`cpp/nfnext/`) was baselined at ~6.29s on the receptor-enzyme model (`t_end=1000`, `seed=17`) and is queued as the primary target for the next daily pass so neither surface starves.

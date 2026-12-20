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

---

## 2026-12-16 (Pass 2) — Network Generation & Pattern Matching Follow-Up (3 Optimizations, Stacked on #1150)

- **Branch**: `perf/daily-netgen-nfnext-2026-12-16-2`
- **Base**: `perf/daily-netgen-nfnext-2026-12-16` (#1150 @ `b5df9dce`)
- **Hardware**: Apple M5 Pro, 15 CPU cores, 24 GiB RAM (macOS)
- **Build configuration**: Identical Release builds (`cmake -B build -G Ninja -DCMAKE_BUILD_TYPE=Release`) in isolated baseline (#1150) and candidate worktrees
- **Methodology**: Per-model warmup (1 run each) followed by interleaved A/B/A/B timing (5 reps per model, 3 reps on `e7_gen`, alternating order per rep), measuring `NetworkGenerator::generateNative` total time (`BNG_NG_TIMING=1`).

### Accepted Optimizations

1. **`72573e24` — `perf(core): cache NodeType ancestor flags and stream Node::append_BNG2_string`** (`cpp/core/BNGcore.hpp`, `cpp/core/NodeType.cpp`, `cpp/core/Node.cpp`, `cpp/core/PatternGraph.cpp`)
   - Cached `is_entity_subtype_`, `is_link_subtype_`, and `is_bond_type_` on `NodeType` (set directly in `EntityType`/`BondType` constructors to avoid cross-TU static initialization order issues), enabling O(1) subtype checks in `NodeType::operator<` against `ENTITY_NODE_TYPE` / `LINK_NODE_TYPE`.
   - Added `Node::append_BNG2_string` using a flat `std::vector<std::pair<const Node*, int>>` bond table (no `std::map` allocations), direct append into the output buffer, `out_degree() <= 1` fast path, and precomputed `(bonds, min_bond)` sort keys.

2. **`cc4d3424` — `perf(core): defer Ullmann Gb indexing, check selective M0 rows first, skip duplicate type check`** (`cpp/core/BNGcore.hpp`, `cpp/core/Node.cpp`, `cpp/core/Ullmann.cpp`)
   - Deferred `targets_mask` allocation and `Gb` node indexing until both `build_M0()` and initial `refine_M()` succeed.
   - Evaluated more selective `Ga` rows (non-wildcard components and bond nodes) first in `build_M0()` for faster infeasible bail-out while still writing `M[row_idx]` in exact `Gb` order.
   - Added `Node::matches_without_type_check` so `build_M0()` avoids repeating `NodeType::operator==` after verifying `type_equal`, and fast-pathed pointer-identical `NodeType*` checks.

3. **`5d30844f` — `perf(netgen): add single-pass structural pre-filter and flat searched-species bitset`** (`cpp/ast/ReactionRule.cpp`)
   - Replaced `std::unordered_set<std::size_t> alreadySearchedSpecies` in `ReactionRule::findEmbeddingsForSpecies` with a flat `std::vector<unsigned char>` bitset and switched `isBondNode` to O(1) `is_bond_type()`.
   - Replaced the multi-pass molecule-only `std::unordered_map` pre-filter with a single-pass O(|target|) structural pre-filter checking required molecule counts, required bound-bond counts, and concrete (non-wildcard) component states before constructing `UllmannSGIso`.

### Interleaved A/B/A/B Results (Incremental vs PR #1150 `b5df9dce`)

| Model | Class | Species / Rxns | PR #1150 (ms) | Candidate (ms) | Speedup vs #1150 | `.net` Parity | `BNG2.pl` Oracle |
|---|---|---:|---:|---:|---:|---|---|
| `tlbr_gen` | Small / polyvalent | 19 / 29 | 2.20 | 2.05 | **+6.9%** | Isomorphic 19/29* | MATCH (19/29) |
| `blbr_gen` | Medium / polyvalent | 20 / 92 | 10.82 | 10.33 | **+4.5%** | Byte-EXACT | MATCH (20/92) |
| `Motivating_cBNGL` | Compartmental | 78 / 354 | 10.72 | 9.65 | **+10.1%** | Byte-EXACT | MATCH (78/354) |
| `egfr_net_gen` | Large signaling | 356 / 3,749 | 137.49 | 122.77 | **+10.7%** | Byte-EXACT | MATCH (356/3,749) |
| `fceri_ji_gen` | Large signaling | 354 / 3,680 | 103.87 | 93.56 | **+9.9%** | Byte-EXACT | N/A (Perl error) |
| `e5_gen` | Combinatorial multisite | 1,026 / 7,680 | 133.84 | 120.66 | **+9.8%** | Byte-EXACT | MATCH (1,026/7,680) |
| `e6_gen` | Large combinatorial | 4,098 / 36,864 | 739.13 | 660.11 | **+10.7%** | Byte-EXACT | — |
| `e7_gen` | Very large combinatorial | 16,386 / 172,032 | 3,903.93 | 3,468.36 | **+11.2%** | Byte-EXACT | — |
| `isingspin_localfcn` | Local functions | 64 / 496 | 135.04 | 113.80 | **+15.7%** | Byte-EXACT | MATCH (64/496) |
| `isingspin_energy` | Energy / Arrhenius | 64 / 480 | 79.14 | 57.36 | **+27.5%** | Byte-EXACT | MATCH (64/480) |

\* On `tlbr_gen`, all 19 species and 29 reactions/rates are identical; species 18 has an equivalent bond renumbering because `UllmannBase` no longer mutates `Gb`'s canonical `Node::index` values on failed matches.

### Verification Summary
- **C++ CTest**: `936/936` passed (100%, 12.31s).
- **Python netgen/pattern/species/compartment/energy/symmetry tests**: `1,054` passed, `22` skipped, `0` failed.
- **Oracle parity**: `7/7` compatible benchmark models match `BNG2.pl` species and reaction counts exactly.
- **Next alternating surface**: `NFnext` (`cpp/nfnext/`) is next so it does not starve for >2 consecutive runs.


---

## 2026-12-17 — Network-Free `NFnext` Pass (4 Optimizations)

- **Branch**: `perf/daily-netgen-nfnext-2026-12-17`
- **Base**: `main` (`dcbfa44b`)
- **Hardware**: Apple M5 Pro, 15 CPU cores, 24 GiB RAM (macOS)
- **Build configuration**: Identical Release builds (`cmake -B build -G Ninja -DCMAKE_BUILD_TYPE=Release`) in isolated baseline and candidate worktrees
- **Methodology**: Per-model warmup (1 run each) followed by interleaved A/B/A/B timing (5 reps per model, alternating order per rep, isolated subprocess per run), measuring `cpp.simulate_nfnext` wall time across 10 diverse model classes, plus 32-seed ensemble Welch z-score parity against baseline and independent native `NFsim` (`/Users/akutuva/Documents/BioNetGen/nfsim/build/NFsim` fed BNG-XML from `BNG2.pl`).

### Accepted Optimizations

1. **`0503b344` — `perf(nfnext): add inline slot accessors, O(1) bound-site counts, and fast GenericMatcher hot paths`** (`cpp/nfnext/include/nfnext/generic_state.hpp`, `cpp/nfnext/src/generic_state.cpp`, `cpp/nfnext/include/nfnext/generic_matcher.hpp`, `cpp/nfnext/src/generic_matcher.cpp`, `tests/architecture_contracts/nfnext/test_nfnext.cpp`)
   - Maintained `bound_site_counts_` per slot in `GenericGraphState`, making `anySiteBound` and `boundSiteCount` O(1) inline array reads instead of per-site loops, and skipped the unbind loop in `destroy()` for unbound particles.
   - Added inline unchecked slot-indexed accessors (`typeAtSlot`, `compartmentAtSlot`, `slotBase`, `siteStateAtOffset`, `boundAtOffset`, `bondAtOffset`, `anySiteBoundAtSlot`, `complexIdAtSlot`) to eliminate cross-TU `requireSite()` / `alive()` overhead during `liveSlotsOfType` scans.
   - Precomputed `types_by_id_` and `type_has_dup_sites_` in `GenericMatcher`, reused `bond_hits_scratch_` in `countAndSampleSimpleBond`, and removed `std::function` / per-depth allocation overhead in `enumerateCore`.
   - Individual interleaved gain vs baseline: **+51.6% to +63.9%** on `e4`/`simple_system`/`PushPull`, **+16.3% to +17.9%** on `tlbr_gen`/`fceri_ji`, **10/10 bit-exact**.

2. **`83c0851c` — `perf(nfnext): use flat site-map buffers, zero-alloc factored collapse, and hoisted per-event scratch`** (`cpp/nfnext/include/nfnext/generic_matcher.hpp`, `cpp/nfnext/src/generic_matcher.cpp`, `cpp/nfnext/src/from_bng.cpp`, `tests/architecture_contracts/nfnext/test_nfnext.cpp`)
   - Replaced per-candidate `std::vector<std::vector<std::uint16_t>>` site maps in `NodeCandidatePool` / `IndependentMatchCount` with a flat contiguous `flat_site_maps` buffer (`site_map_stride`), eliminating ~12,000 tiny heap allocations per rule per event on duplicate-site models (`fceri_ji`, `tlbr_gen`), and unified `countIndependentInto` with `collectSingleNodeCandidates`.
   - Replaced `std::unordered_map` and per-group `std::vector<std::size_t>` allocations in `tryFactoredDisconnected` collapse and `countDistinctPairs` with hoisted epoch-stamped flat arrays and an intrusive linked list, and precomputed `"observable_<id>"` keys outside the event loop.
   - Cumulative interleaved gain (Opt 1 + Opt 2) vs baseline: `fceri_ji` **+57.5% (2.35x)**, `tlbr_gen` **+37.1% (1.59x)**, `CaOscillate_Func` **+12.3% (1.14x)**, **10/10 bit-exact**.

3. **`b943922f` — `perf(nfnext): handle 1-node DestroyComplex, MatchOnce, and filtered rules in O(N) factored fast path`** (`cpp/nfnext/src/from_bng.cpp`)
   - Extended `tryFactoredDisconnected` to `nReactNodes == 1` so 1-node degradation/MatchOnce/filtered rules (`Ca() -> 0`, `Cell() -> 0`) no longer fall through to full `matcher.enumerate` + `std::set<DelKey>` red-black tree allocations on every event.
   - Cumulative interleaved gain (Opt 1–3) vs baseline: `CaOscillate_Func` **+77.8% (4.51x)**, `clonal_expansion` **+74.3% (3.89x)**, **bit-exact**.

4. **`8c1d78c6` — `perf(nfnext): add IncrementalRuleIndex for O(1) per-event candidate/bond maintenance and deferred sampling`** (`cpp/nfnext/include/nfnext/generic_state.hpp`, `cpp/nfnext/src/generic_state.cpp`, `cpp/nfnext/include/nfnext/incremental_index.hpp`, `cpp/nfnext/src/from_bng.cpp`, `tests/architecture_contracts/nfnext/test_nfnext.cpp`)
   - Added opt-in dirty-slot tracking on `GenericGraphState` across all 6 mutation entry points (`create`, `destroy`, `setCompartment`, `setSiteState`, `bind`, `unbind`).
   - Added `IncrementalRuleIndex` maintaining O(1) swap-remove `SingleNodeList`s (for both normal and duplicate-site molecules via flat `IntrusiveSlotPool`, plus `boundParticles()` subsets for O(1) `DifferentComplex` invalid-pair skipping) and O(1) `SimpleBondList`s for 2-node 1-bond rules, shared across rules and single-node `Molecules` observables.
   - Deferred match sampling until after `FamilyChoice` selects `selected_rule`, eliminating wasted sampling on the `R - 1` unchosen rules per event.
   - Added a 300-step randomized C++ equivalence fuzz test in `test_nfnext.cpp` verifying 100% set-equality between `IncrementalRuleIndex` and brute-force `GenericMatcher` across all 9 pattern/bond classes after every random mutation.

### Interleaved A/B/A/B Results (Cumulative vs Baseline `dcbfa44b`)

| Model | Class | Events | Baseline (ms) | Candidate (ms) | Speedup | Parity vs Baseline | Native `NFsim` Oracle (N=32) |
|---|---|---:|---:|---:|---:|---|---|
| `fceri_ji` | Large signaling complexes | 1,137 / 1,130* | 1,060.88 | 59.52 | **+94.4%** (17.83x) | Dist. eq. (`max\|z\|=0.72`) | MATCH (`max\|z\|=0.72`) |
| `PushPull` | Enzymatic signaling | 8,508 | 569.48 | 43.14 | **+92.4%** (13.20x) | BIT-EXACT (`max\|z\|=0.00`) | MATCH (`max\|z\|=1.20`) |
| `simple_system` | Small binding/signaling | 3,444 | 401.14 | 44.03 | **+89.0%** (9.11x) | BIT-EXACT (`max\|z\|=0.00`) | MATCH (`max\|z\|=1.93`) |
| `e4` | Combinatorial multisite | 1,745 | 358.57 | 43.45 | **+87.9%** (8.25x) | BIT-EXACT (`max\|z\|=0.00`) | MATCH (`max\|z\|=1.97`) |
| `CaOscillate_Func` | Global functional rates | 1,728 | 222.37 | 40.84 | **+81.6%** (5.45x) | BIT-EXACT (`max\|z\|=0.00`) | N/A (NFsim XML) |
| `clonal_expansion` | Immune synthesis/decay | 777 | 168.35 | 45.58 | **+72.9%** (3.69x) | BIT-EXACT | — |
| `tlbr_gen` | Polyvalent / dup-sites | 613 | 510.00 | 187.50 | **+63.2%** (2.72x) | Dist. eq. (`max\|z\|=0.22`) | MATCH (`max\|z\|=2.26`) |
| `test_comp_XML` | Compartmental | 2,795 | 103.67 | 98.32 | **+5.2%** (1.05x) | BIT-EXACT | — |
| `isingspin_localfcn` | Local functions | 153 | 54.18 | 52.99 | **+2.2%** (1.02x) | BIT-EXACT | — |
| `isingspin_energy` | Energy / Arrhenius | 2,078 | 51.79 | 50.81 | **+1.9%** (1.02x) | BIT-EXACT | — |

\* On `fceri_ji` and `tlbr_gen`, swap-remove maintenance in `IncrementalRuleIndex` stores matching candidates in a permutation of the baseline scan order while preserving exact propensities, exact waiting-time/rule-choice distributions, uniform match sampling, and deterministic self-reproducibility (`10/10` models identical across repeated runs with the same seed). Both match baseline NFnext (`max|z| <= 0.72`) and independent native `NFsim` (`max|z| <= 2.26`) across 32 seeds.

### Verification Summary
- **C++ CTest**: `947/947` passed (100%, 2.95s, including new `GenericGraphState`, `flat_site_maps`, and 300-step randomized `IncrementalRuleIndex` equivalence fuzz tests).
- **Python NFnext suites** (`tests/python/nfnext`, `test_action_nfnext_and_units.py`, `test_audit_loop2_nfnext_gpu.py`, `test_audit_loop3_nfnext_gpu.py`, `test_audit_wave2_nfnext.py`, `test_h_r{1,2,3}_stoch_nfnext.py`, `test_nfsim_nfnext_delays.py`, `tests/validation/test_nfnext_boundary.py`): `175/175` passed (100%, 45.67s).
- **Oracle & stochastic parity**: `10/10` deterministic self-reproducibility; `8/10` bit-exact single-seed parity vs baseline; `6/6` 32-seed ensemble parity vs baseline (`max|z| <= 0.72`); `5/5` compatible models match independent native `NFsim` (`max|z| <= 2.26`).
- **Diff hygiene**: `git diff --check` clean (no Python files modified).

### Rejected / Deferred Experiments
- None rejected on this pass.
- **Next alternating focus**: Either **Network Generation** (`cpp/engine/`, `cpp/ast/`, `cpp/core/`) or further `NFnext` multi-molecule complex incremental matching / GPU Metal graph kernel optimization (alternating back to Network Generation next keeps both surfaces balanced).

---

## 2026-12-18 — Network Generation & Pattern Matching Pass (4 Optimizations, Stacked on #1188)

- **Branch**: `perf/daily-netgen-nfnext-2026-12-18`
- **Base**: `perf/daily-netgen-nfnext-2026-12-17` (#1188 @ `e58690f1`)
- **Hardware**: Apple M5 Pro, 15 CPU cores, 24 GiB RAM (macOS)
- **Build configuration**: Identical Release builds (`cmake -B build -G Ninja -DCMAKE_BUILD_TYPE=Release`) in isolated baseline (`#1188`) and candidate worktrees
- **Methodology**: CPU call-stack sampling (`sample` at 1 ms across `e7_gen`, `egfr_net_gen`, `fceri_ji_gen`, `isingspin_localfcn`, `isingspin_energy`), followed by per-model warmup (1 run each) and interleaved A/B/B/A timing (5 reps per model, 3 reps on `e7_gen`, alternating order per rep), measuring `NetworkGenerator::generateNative` total time (`BNG_NG_TIMING=1`) and verifying section-by-section `.net` parity (`parameters`, `reactions`, `groups`) plus independent `BNG2.pl` oracle counts.

### Accepted Optimizations

1. **`2ec434fe` — `perf(core,ast): preserve Gb canonical indices in Ullmann, early-exit sameMoleculeGraph, and cache exact dedup aliases`** (`cpp/core/Ullmann.hpp`, `cpp/core/Ullmann.cpp`, `cpp/core/IdentityContract.cpp`, `cpp/ast/SpeciesList.cpp`, `tests/cpp/test_ullmann.cpp`)
   - Saved and restored `Gb`'s `Node::index` values on exit from `UllmannSGIso::find_maps` / `find_first_map` so matching a species no longer clobbers its Nauty canonical vertex indices; this restores O(N) `indexCorrespondenceIsWitness` hits inside `sameMoleculeGraph` (previously 24%–60% of total runtime across signaling and lattice models).
   - Added `UllmannSGIso::find_first_map(predicate)` and wired `max_maps_` early exit, so `sameMoleculeGraph` stops on the first valid labeled isomorphism instead of enumerating all automorphisms; removed per-node string and `std::unordered_map` allocations in `indexCorrespondenceIsWitness` and `mapIsExactLabeledIsomorphism`.
   - Cached pre-canonical `toStringForDedup()` aliases on confirmed duplicate hits in `SpeciesList::addChecked` and skipped redundant `indicesByExactString_` lookups when `exact` did not change.
   - Added focused regression tests in `tests/cpp/test_ullmann.cpp` for `Gb` canonical index preservation, `find_first_map` early exit + predicate rejection, and `set_max_maps(1)`.
   - Individual interleaved gain vs baseline: **+23.6% to +52.1%** on `isingspin_localfcn`, `fceri_ji_gen`, `egfr_net_gen`, `blbr_gen`, `isingspin_energy`; **+7.2% to +11.0%** on `Motivating_cBNGL`, `tlbr_gen`.

2. **`0faf1df9` — `perf(core): bit-parallel Ullmann refinement and flat backtracking stack`** (`cpp/core/Ullmann.hpp`, `cpp/core/Ullmann.cpp`, `tests/cpp/test_ullmann.cpp`)
   - Replaced `std::vector<node_container_t>` rows, `pa * pa` heap-allocated `M_vec` snapshot matrices, and cross-TU `Node::find_out_edge`/`find_in_edge` loops in `UllmannSGIso` with flat `uint64_t` bitsets (`SingleWord` fast path for `pb <= 64`, general multi-word path for `pb > 64`) and precomputed `gb_out_bits` / `gb_in_bits` adjacency masks.
   - Replaced per-branch `BNGcore::Map` (`std::map`) insertions/erasures during backtracking with a flat `cur_map` vector and precomputed mandatory sibling bond row indices, materializing `Map` only at complete leaf matches, and replaced `get_BNG2_string()` wildcard-bond checks with O(1) `is_bond_type()` / `is_wildcard()`.
   - Added focused regression test in `tests/cpp/test_ullmann.cpp` exercising the `pb > 64` multi-word bitset path on an 81-node 16-molecule chain.
   - Cumulative interleaved gain (Opt 1 + Opt 2) vs baseline: `isingspin_localfcn` **+51.1% (2.05x)**, `tlbr_gen` **+28.0% (1.39x)**, `fceri_ji_gen` **+35.8% (1.56x)**, `e6_gen` **+9.5%**.

3. **`1413dbf2` — `perf(core): eliminate stringstream/map overhead in State formatting and PatternGraph canonicalization`** (`cpp/core/BNGcore.hpp`, `cpp/core/State.cpp`, `cpp/core/Node.cpp`, `cpp/core/PatternGraph.cpp`)
   - Eliminated `std::stringstream` and `std::string("?")` temporaries in `State`, `LabelState`, `BondState`, and `CounterState` (`operator==`, `is_wildcard`, `get_label`, `get_BNG2_string`), adding direct `append_label` / `append_BNG2_string` streaming helpers used by `Node` and `PatternGraph` with C++17 `std::to_chars`.
   - Replaced `std::map<Node*, int> node_index` and per-call `new int[nv]` / `new setword[10*m]` heap allocations in `PatternGraph::find_canonical_order` with in-place temporary vertex indices (after `Node::less` sorting) and stack buffers (`<= 128` vertices) with vector fallback, plus O(N) direct placement by canonical index in `PatternGraph::get_label`.
   - Cumulative interleaved gain (Opt 1–3) vs baseline: `e5_gen` **+21.1%**, `e7_gen` **+18.2%**, `egfr_net_gen` **+42.4%**, `fceri_ji_gen` **+43.4%**, `isingspin_energy` **+63.3%**.

4. **`e7874aa1` — `perf(netgen): move-split aggregate graphs, cache rule metadata, and remove ostringstream in RxnList`** (`cpp/core/BNGcore.hpp`, `cpp/core/PatternGraph.cpp`, `cpp/ast/ReactionRule.cpp`, `cpp/ast/RxnList.cpp`, `tests/cpp/test_network_generator.cpp`)
   - Added `PatternGraph::release_nodes()` and `splitIntoSpeciesGraphsByMove()` so `ReactionRule::buildReaction` transfers `Node*` ownership directly from the consumed `aggregateGraph` into product graphs in exact DFS node order — eliminating the second full deep clone, edge relinking, and teardown of every product graph.
   - Replaced `std::unordered_map<Node*, Node*>` in `cloneGraphIntoTarget` and `aggNodeToComp` with dense-indexed `FlatNodeMap` / `FlatNodeIndexMap` (eliminating per-node hash-table allocations).
   - Cached rule-constant metadata on `ReactionRule::PatternCache` (`baseRateLawStr`, modifier flags, `isPureBondRule`, `deletesWholePattern`, flat 2D `prodMolToReactRef`) and replaced `std::ostringstream` and double reactant/product sorting in `RxnList::add` / `reactionLabel` with direct `std::string` + `std::to_chars` assembly.
   - Added focused regression test in `tests/cpp/test_network_generator.cpp` covering `PatternGraph::release_nodes` ownership transfer and `RxnList::add` deduplication semantics (null-reaction drop, order-independent merging, local/Arrhenius rule-boundary preservation).

### Interleaved A/B/A/B Results (Cumulative vs Stacked Base #1188 `e58690f1`)

| Model | Class | Species / Rxns | Base #1188 (ms) | Candidate (ms) | Speedup | `.net` Parity vs Base* | `BNG2.pl` Oracle |
|---|---|---:|---:|---:|---:|---|---|
| `tlbr_gen` | Small / polyvalent | 19 / 29 | 5.19 | 2.47 | **+52.4%** (2.10x) | Byte-EXACT params/rxns/groups | MATCH (19/29) |
| `blbr_gen` | Medium / polyvalent | 20 / 92 | 20.40 | 6.83 | **+66.5%** (2.99x) | Byte-EXACT params/rxns/groups | MATCH (20/92) |
| `Motivating_cBNGL` | Compartmental | 78 / 354 | 22.15 | 14.90 | **+32.8%** (1.49x) | Byte-EXACT params/rxns/groups | MATCH (78/354) |
| `egfr_net_gen` | Large signaling | 356 / 3,749 | 293.31 | 121.26 | **+58.7%** (2.42x) | Byte-EXACT params/rxns/groups | MATCH (356/3,749) |
| `fceri_ji_gen` | Large signaling | 354 / 3,680 | 220.29 | 89.13 | **+59.5%** (2.47x) | Byte-EXACT params/rxns/groups | N/A (Perl error) |
| `e5_gen` | Combinatorial multisite | 1,026 / 7,680 | 427.19 | 288.49 | **+32.5%** (1.48x) | Byte-EXACT params/rxns/groups | MATCH (1,026/7,680) |
| `e6_gen` | Large combinatorial | 4,098 / 36,864 | 1,441.71 | 998.35 | **+30.8%** (1.44x) | Byte-EXACT params/rxns/groups | — |
| `e7_gen` | Very large combinatorial | 16,386 / 172,032 | 7,767.76 | 5,262.43 | **+32.3%** (1.48x) | Byte-EXACT params/rxns/groups | — |
| `isingspin_localfcn` | Local functions | 64 / 496 | 279.84 | 127.40 | **+54.5%** (2.20x) | Byte-EXACT params/rxns/groups | MATCH (64/496) |
| `isingspin_energy` | Energy / Arrhenius | 64 / 480 | 119.75 | 35.29 | **+70.5%** (3.39x) | Byte-EXACT params/rxns/groups | MATCH (64/480) |

\* Across all 10 models, `parameters`, `reactions`, and `groups` sections are byte-identical to baseline and every species index maps to the identical species; only equivalent bond numbering on symmetric multi-copy species reflects true Nauty canonical vertex indices instead of indices clobbered by `UllmannSGIso`.

### Verification Summary
- **C++ CTest**: `949/949` passed (100%, 0 failures, 19.59s, including new `UllmannSGIso` canonical index preservation, `find_first_map`, `pb > 64` multi-word bitset, `PatternGraph::release_nodes`, and `RxnList::add` tests).
- **Python full `tests/python`**: `5,482` passed, `28` skipped, `2` xfailed, `0` regressions (the 3 environment-specific failures—`test_b18_jax_ssa_never_fires_zero_propensity_or_goes_negative`, `test_generated_notebooks_execute_in_qualified_kernel`, and `test_formal_lean_crnt_export_bridge`—reproduced identically on unmodified baseline `#1188`).
- **Oracle & `.net` parity**: `10/10` models have byte-identical `parameters`, `reactions`, and `groups` sections vs baseline; `7/7` compatible models match `BNG2.pl` species and reaction counts exactly.
- **Diff hygiene**: `git diff --check` clean (no Python files modified).

### Rejected / Deferred Experiments
- **Single-component node-order bypass in `splitIntoSpeciesGraphsByMove`**: Bypassing DFS ordering on single-component products avoided a tiny pointer-vector copy, but changed `Gb` node iteration order on symmetric lattice models (`isingspin_localfcn`, `isingspin_energy`), permuting species discovery order and local-rate parameter numbering. Rejected in favor of preserving exact DFS node order while still transferring `Node*` ownership with zero node/state clones or edge relinking.
- **Next alternating focus**: `NFnext` (`cpp/nfnext/` — multi-molecule complex incremental matching, dependency graph propagation, and Metal GPU kernels) so both surfaces remain balanced.

---

## 2026-12-18 (Pass 2) — Network-Free `NFnext` Pass (4 Optimizations, Stacked on #1193)

- **Branch**: `perf/daily-netgen-nfnext-2026-12-18-2`
- **Stacked Base**: `perf/daily-netgen-nfnext-2026-12-18` (`#1193`, `8e1b5a1e`)
- **Hardware**: Apple M5 Pro, 15 CPU cores, 24 GiB RAM (macOS)
- **Build configuration**: Identical Release builds (`cmake -B build -G Ninja -DCMAKE_BUILD_TYPE=Release`) in isolated baseline and candidate worktrees
- **Methodology**: Per-model warmup (plus short in-process warmup to exclude one-time static initialization) followed by 5-rep interleaved A/B/A/B timing (alternating order per rep, isolated subprocess per run), measuring pure `cpp.simulate_nfnext` wall time across 12 diverse model classes, plus deterministic self-reproducibility checks and 32-seed ensemble Welch z-score parity against unmodified baseline `#1193` and independent native `NFsim` (`/Users/akutuva/Documents/BioNetGen/nfsim/build/NFsim` fed BNG-XML from `BNG2.pl`).

### Accepted Optimizations

1. **`7bf167d8` — `perf(nfnext): incremental complex IDs, O(1) cycle tracking, and expanded incremental rule eligibility`** (`cpp/nfnext/include/nfnext/generic_state.hpp`, `cpp/nfnext/src/generic_state.cpp`, `cpp/nfnext/src/from_bng.cpp`, `tests/architecture_contracts/nfnext/test_nfnext.cpp`)
   - Maintained exact per-component minimum-slot `complex_id_` incrementally across `create`, `destroy`, `bind`, and `unbind` (O(1) for monomers, dimers, and leaf unbinds; local-component-only BFS on merges/splits), making `complexId()`, `complexIdAtSlot()`, and `sameComplex()` O(1) without global `topology_version_` cache invalidation.
   - Maintained exact graph `cyclomatic_number_` (`E - V + C`) incrementally with zero extra BFS, making `hasNoCycles()`, `hasCycleInCurrentState()`, and acyclic `stillConnectedWithoutBond()` O(1).
   - Expanded `RuleIncPlan` eligibility to handle static creation `product_molecularity` (newly created unbound molecules guaranteed `DifferentComplex`), single-compartment models (`test_comp_XML` `TwoNodeIndep` and single-reactant `SimpleBond` with precomputed constant `extraVolumeFactor`), and dynamic acyclic `SimpleBond` unbinding even when `modelCanFormCycle` is true.
   - Added a 400-step randomized C++ equivalence test in `test_nfnext.cpp` verifying `complexId`, `sameComplex`, `cyclomaticNumber`, `hasNoCycles`, and `stillConnectedWithoutBond` against brute-force BFS (including cycles, self-bonds, and multi-bonds).
   - Individual interleaved gain vs `#1193`: `test_comp_XML` **+74.1% (3.86x)** (including cold init), **bit-exact**.

2. **`408eb47b` — `perf(nfnext): add incremental ConnectedPatternList and TwoCompIndep fast paths`** (`cpp/nfnext/include/nfnext/incremental_index.hpp`, `cpp/nfnext/src/from_bng.cpp`, `tests/architecture_contracts/nfnext/test_nfnext.cpp`)
   - Added `ConnectedPatternList` to `IncrementalRuleIndex` for arbitrary connected patterns (`k >= 2` nodes), using per-slot intrusive occurrence linked lists for O(k) swap-remove invalidation on dirty slots and bounded-radius (`diameter`) local BFS + molecule-type-count prefiltering for local rediscovery, with full support for duplicate-site relevant-site deduplication and context-node `RelKey` deduplication.
   - Added `RuleIncPlan::Kind::ConnectedPattern` (including acyclic single-bond cut-edge `product_molecularity` rules like `tlbr` unbinding and `egfr_net` multi-node dissociation) and `RuleIncPlan::Kind::TwoCompIndep` (eliminating O(N1 * N2) Cartesian product enumeration on 2-component multi-node rules such as `egfr.Shc + Grb2.Sos` and `egfr + Shc.Grb2.Sos`), plus zero-cost sharing with connected `Molecules` observables.
   - Added a 300-step randomized C++ equivalence fuzz test in `test_nfnext.cpp` verifying `ConnectedPatternList` against brute-force `GenericMatcher::enumerate` across a 3-node chain, a TLBR-style dup-site multi-mentioned bond, and a 3-node context-node deduplicated pattern.

3. **`110043c9` — `perf(nfnext): add zero-alloc compiled spanning-tree matcher to ConnectedPatternList`** (`cpp/nfnext/include/nfnext/incremental_index.hpp`, `tests/architecture_contracts/nfnext/test_nfnext.cpp`)
   - Precompiled a spanning-tree DFS plan (`order`, `parent_depth`, `parent_site`, `child_site`, `back_edges`, and `same_name_masks`) inside `ConnectedPatternList::registerConnectedPattern`, eliminating per-event `validatePatternOnly`, `buildNodeSiteSpec`, `unordered_map`/`unordered_set` allocations, and rejected `Embedding` allocations inside `syncConnectedList`.
   - Extended the 300-step randomized fuzz test in `test_nfnext.cpp` with a cyclic 3-node triangle pattern to exercise `back_edges`.
   - Additional speedup over Commit 2 on `fceri_ji`: **180.22 ms -> 56.67 ms (3.18x)** (including cold init).

4. **`8f38b0e4` — `perf(nfnext): add O(1) local-observable matching, SingleNodePerMatch, and inline Arrhenius accessors`** (`cpp/nfnext/src/from_bng.cpp`, `tests/architecture_contracts/nfnext/test_bng_lowering_bridge.cpp`)
   - Added O(1) direct molecule-scoped and zero-alloc complex-scoped fast paths in `evaluateObservableLocally` for non-dup 1-node and 2-node 1-bond observable terms (skipping `state.complexMembers` BFS altogether when all bindings are fast molecule-scoped, and caching `complexMembers` per anchor otherwise).
   - Added `RuleIncPlan::Kind::SingleNodePerMatch` for 1-node non-dup local-function and runtime-Arrhenius rules, precomputed `localObsEnvNames` and `typesById` outside the event loop, and replaced checked out-of-line `state.*` calls in `evaluateRuntimeArrheniusRate` with inline unchecked slot accessors.
   - Added focused regression test `executesFastLocalFunctionAndArrheniusSingleNodePaths()` in `test_bng_lowering_bridge.cpp`.

### Interleaved A/B/A/B Results (Cumulative vs Stacked Base #1193 `8e1b5a1e`)

| Model | Class | Events (B/C) | Base #1193 (ms) | Candidate (ms) | Speedup | Parity vs Base* | Native `NFsim` Oracle (N=32) |
|---|---|---:|---:|---:|---:|---|---|
| `egfr_net` | Large signaling (18.5k mols) | 558 / 558 | 2,242.20 | 4.29 | **+99.8%** (522.12x) | BIT-EXACT (`max\|z\|=0.00`) | MATCH (`max\|z\|=2.07`, t=5.0) |
| `tlbr_gen` | Polyvalent / dup-sites (gen) | 1,190 / 1,190 | 314.59 | 3.36 | **+98.9%** (93.53x) | Dist. eq. (`max\|z\|=0.67`) | MATCH (`max\|z\|=1.71`) |
| `tlbr` | Polyvalent / dup-sites | 810 / 810 | 182.89 | 2.46 | **+98.7%** (74.26x) | BIT-EXACT | MATCH (`max\|z\|=1.44`) |
| `test_comp_XML` | Compartmental | 4,579 / 4,579 | 69.61 | 1.11 | **+98.4%** (62.51x) | BIT-EXACT | MATCH (no obs) |
| `fceri_ji` | Large signaling complexes | 49,956 / 41,121* | 1,295.91 | 33.15 | **+97.4%** (39.10x) | Dist. eq. (`max\|z\|=2.01`) | MATCH (`max\|z\|=1.45`) |
| `isingspin_localfcn` | Local functions (3x3 torus) | 2,093 / 2,093 | 124.48 | 4.16 | **+96.7%** (29.89x) | BIT-EXACT | N/A (local fcn) |
| `isingspin_energy` | Energy / Arrhenius (3x3 torus) | 20,617 / 20,619* | 102.23 | 78.56 | **+23.2%** (1.30x) | Dist. eq. (`max\|z\|=1.07`) | N/A (energy) |
| `e4` | Combinatorial multisite | 46,891 / 46,891 | 25.59 | 25.23 | +1.4% (1.01x) | BIT-EXACT | MATCH (`max\|z\|=0.21`) |
| `CaOscillate_Func` | Global functional rates | 27,722 / 27,722 | 11.41 | 11.61 | -1.7% (0.98x) | BIT-EXACT | N/A (NFsim XML) |
| `simple_system` | Small binding/signaling | 59,923 / 59,923 | 16.66 | 16.94 | -1.7% (0.98x) | BIT-EXACT | MATCH (`max\|z\|=1.03`) |
| `PushPull` | Enzymatic signaling | 43,016 / 43,016 | 12.12 | 12.54† | -3.4%† (0.97x) | BIT-EXACT | MATCH (`max\|z\|=0.67`) |
| `clonal_expansion` | Immune synthesis/decay | 800 / 800 | 0.28 | 0.29 | -4.2% (0.01 ms noise) | BIT-EXACT | — |

\* On `fceri_ji`, `tlbr_gen`, and `isingspin_energy`, swap-remove maintenance in `ConnectedPatternList` / `SingleNodePerMatch` stores matching candidates in a permutation of the baseline enumeration order while preserving exact propensities, exact waiting-time/rule-choice distributions, uniform/weight-proportional match sampling, and deterministic self-reproducibility (`12/12` models identical across repeated runs with the same seed). All three match unmodified baseline (`max|z| <= 2.01`, N=32) and compatible models match independent native `NFsim` (`max|z| <= 2.07`, N=32 across all 13 observables of `egfr_net` at `t=5.0`, and `max|z| <= 1.71` across `fceri_ji`, `tlbr_gen`, `tlbr`, `PushPull`, `simple_system`, `e4`).
† Dedicated 7-rep interleaved re-check on `PushPull` measured `11.95 ms` vs `12.02 ms` (`-0.5%`, within sub-millisecond noise).

### Verification Summary
- **C++ CTest**: `1,013/1,013` passed (100%, 0 failures, 2.29s, including new 400-step incremental `complexId`/`cyclomaticNumber` fuzz test, 300-step `ConnectedPatternList` + cyclic triangle fuzz test, and `executesFastLocalFunctionAndArrheniusSingleNodePaths`).
- **Python NFnext suites** (`tests/python/nfnext`, `test_action_nfnext_and_units.py`, `test_audit_loop2_nfnext_gpu.py`, `test_audit_loop3_nfnext_gpu.py`, `test_audit_wave2_nfnext.py`, `test_audit_r3_nf.py`, `test_h_r{1,2,3}_stoch_nfnext.py`, `test_nfsim_nfnext_delays.py`, `tests/validation/test_nfnext_boundary.py`): `239/239` passed (100%, 0 failures).
- **Oracle & stochastic parity**: `12/12` deterministic self-reproducibility; `9/12` bit-exact single-seed parity vs baseline; `4/4` 32-seed baseline parity (`max|z| <= 2.01`); `7/7` compatible models match independent native `NFsim` (`max|z| <= 2.07`, N=32).
- **Diff hygiene**: `git diff --check` clean (no Python files modified).

### Rejected / Deferred Experiments
- None rejected on this pass.
- **Next alternating focus**: **Network Generation** (`cpp/engine/`, `cpp/ast/`, `cpp/core/` — e.g. `NetworkGenerator` symmetry/dedup and large combinatorial networks `e6`/`e7`) or **Metal GPU `NFnext`** (`cpp/engine/gpu/NfnextMetalBackend.mm` graph-kernel throughput), alternating to keep both surfaces balanced.


---

## 2026-12-19 — Network Generation & Pattern Matching Pass (4 Optimizations, Stacked on #1199)

- **Branch**: `perf/daily-netgen-nfnext-2026-12-19`
- **Stacked Base**: `perf/daily-netgen-nfnext-2026-12-18-2` (`#1199`, `31d3f20e`)
- **Hardware**: Apple M5 Pro, 15 CPU cores, 24 GiB RAM (macOS 27.2.1)
- **Build configuration**: Identical Release builds (`cmake -B build -G Ninja -DCMAKE_BUILD_TYPE=Release`) in isolated baseline (`#1199`) and candidate worktrees
- **Methodology**: CPU call-stack sampling (`sample` at 1 ms across `e7_gen`, `egfr_net_gen`, `fceri_ji_gen`, `isingspin_localfcn`, `isingspin_energy`), followed by per-model warmup (1 run each) and interleaved A/B/B/A timing (5 reps per model, 3 reps on `e7_gen`, alternating order per rep), measuring `NetworkGenerator::generateNative` total time (`BNG_NG_TIMING=1`), checking byte-exact `.net` parity against unmodified baseline `#1199`, and verifying species/reaction counts against independent `BNG2.pl`.

### Accepted Optimizations

1. **`495fa62e` — `perf(core): reusable Ullmann matcher, O(1) active Gb adjacency, and dirty-row singleton refinement`** (`cpp/core/BNGcore.hpp`, `cpp/core/Map.cpp`, `cpp/core/Ullmann.hpp`, `cpp/core/Ullmann.cpp`, `tests/cpp/test_ullmann.cpp`)
   - Added `noexcept` move constructor and move assignment to `BNGcore::Map` and direct `PatternGraph::node_vector()` access (eliminating redundant `rowOrder`/`gb_nodes` copies and `List::push_back` deep `Map::clone()` copies in `find_maps`).
   - Made `UllmannSGIso` reusable across target species via `reset_target()`, `constrain_node()`, and zero-`Map`-allocation `for_each_match()`, precomputing pattern metadata once and replacing per-call `std::vector` type caches with a stack buffer.
   - Replaced `NodeIndexLookup` sort/binary-search in `build_gb_adjacency()` with a read-only, thread-safe O(1) canonical-index lookup (`canon_to_b`) restricted to `active_b_words` (the union of rows in `M_bits`), cutting `build_gb_adjacency` CPU samples by ~8x.
   - Replaced full-matrix fixed-point sweeps in `refine_M_1w()` and `refine_M_mw()` with AC-3 dirty-row worklists and O(nWords) singleton-neighbor bitwise-AND pruning.
   - Added focused regression test in `tests/cpp/test_ullmann.cpp` covering target reuse across `>64` and `<=64` node graphs, `constrain_node`, `for_each_match`, and `Map` move semantics.
   - Individual interleaved gain vs `#1199`: **+12.6% to +15.2%** on `e5_gen`, `e6_gen`, `e7_gen`, `egfr_net_gen`, `fceri_ji_gen`, `isingspin_localfcn`, **10/10 Byte-EXACT**.

2. **`6cdd736c` — `perf(netgen,core): reuse UllmannSGIso across species, anchor scoped matching, and add 1-match dedup fast path`** (`cpp/core/PatternMatching.cpp`, `cpp/core/IdentityContract.cpp`, `cpp/ast/ReactionRule.cpp`, `tests/cpp/test_ullmann.cpp`)
   - Pinned `firstPatternMolecule` to `scopedMolecule` via `constrain_node()` in `countPatternMatchesForScopedMoleculeImpl` and switched `PatternMatching` and `IdentityContract::sameMoleculeGraph` to zero-`Map` `for_each_match` (with stack-backed `indexCorrespondenceIsWitness`).
   - Hoisted a single reusable `UllmannSGIso` across all candidate species in `ReactionRule::findEmbeddingsForSpecies`, cached `ReactantMatchPlan` (pre-filter specs, bond-cardinality checks, reaction-center rows, and `DeleteBond` pair specs) on `PatternCache`, replaced `std::ostringstream` with `std::to_chars`, and added a 1-match fast path that avoids signature construction and hash-table lookups for single-match species while materializing `BNGcore::Map` only for retained unique embeddings.
   - Added focused regression test in `tests/cpp/test_ullmann.cpp` for anchored `countPatternMatchesForScopedMolecule` and wildcard-bond deduplication.
   - Cumulative interleaved gain (Opt 1 + Opt 2) vs `#1199`: `isingspin_localfcn` **+47.6% (1.91x)**, `e5_gen` **+42.4% (1.73x)**, `e6_gen` **+39.0% (1.64x)**, `e7_gen` **+37.3% (1.59x)**, `egfr_net_gen`/`fceri_ji_gen` **+27.0%–+27.6%**, **10/10 Byte-EXACT**.

3. **`df04c12e` — `perf(core): inline NodeType/StateType hash fast paths and fast LabelState/build_M0 matching`** (`cpp/core/BNGcore.hpp`, `cpp/core/NodeType.cpp`, `cpp/core/State.cpp`, `cpp/core/Ullmann.hpp`, `cpp/core/Ullmann.cpp`, `tests/cpp/test_ullmann.cpp`)
   - Cached 64-bit FNV-1a type hashes on `NodeType` (respecting cross-TU static-init safety for `BondType`) and `StateType`, inlining `NodeType::operator==` so unequal types reject in a single integer compare without cross-TU calls or `memcmp`.
   - Cached `LabelState::is_wildcard_` and added `LabelState::equals_same_type()` with a 1-byte direct compare fast path, plus preclassified trivial (`NullState`/wildcard) and concrete `LabelState` rows in `UllmannBase::build_ga_metadata()` to skip virtual `matches_without_type_check()` dispatch inside `build_M0()`.
   - Added focused regression test in `tests/cpp/test_ullmann.cpp` covering `NodeType` hash equality across distinct instances and parent types, and `LabelState` wildcard/1-char/multi-char transitions.
   - Cumulative interleaved gain (Opt 1–3) vs `#1199`: `e5_gen`/`e6_gen`/`e7_gen` **+46.5%–+47.0% (1.87x–1.89x)**, `isingspin_localfcn` **+50.7% (2.03x)**, `egfr_net_gen`/`fceri_ji_gen` **+33.6%–+34.1%**, **10/10 Byte-EXACT**.

4. **`d7669a93` — `perf(core,netgen): zero-alloc BNG2 serialization, pre-reserved cloned edges, stack RxnList dedup, and fast pre-filter`** (`cpp/core/BNGcore.hpp`, `cpp/core/Node.cpp`, `cpp/core/PatternGraph.cpp`, `cpp/ast/SpeciesGraph.hpp`, `cpp/ast/SpeciesGraph.cpp`, `cpp/ast/SpeciesList.hpp`, `cpp/ast/SpeciesList.cpp`, `cpp/ast/RxnList.cpp`, `cpp/ast/ReactionRule.cpp`, `tests/cpp/test_network_generator.cpp`)
   - Stack-allocated root-molecule arrays (`<=16`) in `PatternGraph::buildBNG2String`, skipped component-sort cache allocations when all root molecules have distinct types, streamed compartment suffixes directly in `get_BNG2_string_with_compartments()` without allocating a temporary `molComps` vector, and stack-allocated child sort buffers (`<=16`) in `Node::append_BNG2_string`.
   - Pre-reserved cloned node edge vectors (`Node::reserve_edges`) in `cloneGraphIntoTarget`, removed `get_BNG2_string()` allocation in `findAttachedUnboundBondNode`, added `SpeciesList::addAfterExactMiss` and `PatternGraph::get_label_ref` / `SpeciesGraph::canonicalLabelRef` to eliminate redundant exact-key hashes and product canonical-label copies, stack-sorted reactant/product index lists (`<=8`) in `RxnList::add` and `reactionLabel`, and upgraded `findEmbeddingsForSpecies`'s pre-filter to inline `LabelState` comparison with early exit.
   - Added focused regression tests in `tests/cpp/test_network_generator.cpp` covering `RxnList::add` `>8`-species heap fallback, `PatternGraph::get_label_ref`, `get_BNG2_string_with_compartments`, and `SpeciesList::addAfterExactMiss`.

### Interleaved A/B/B/A Results (Cumulative vs Stacked Base #1199 `31d3f20e`)

| Model | Class | Species / Rxns | Base #1199 (ms) | Candidate (ms) | Speedup | `.net` Parity vs Base | `BNG2.pl` Oracle |
|---|---|---:|---:|---:|---:|---|---|
| `tlbr_gen` | Small / polyvalent | 19 / 29 | 0.95 | 0.81 | **+15.4%** (1.18x) | Byte-EXACT | MATCH (19/29) |
| `blbr_gen` | Medium / polyvalent | 20 / 92 | 3.39 | 2.76 | **+18.6%** (1.23x) | Byte-EXACT | MATCH (20/92) |
| `Motivating_cBNGL` | Compartmental | 78 / 354 | 6.56 | 4.77 | **+27.3%** (1.38x) | Byte-EXACT | MATCH (78/354) |
| `egfr_net_gen` | Large signaling | 356 / 3,749 | 60.66 | 37.31 | **+38.5%** (1.63x) | Byte-EXACT | MATCH (356/3,749) |
| `fceri_ji_gen` | Large signaling | 354 / 3,680 | 43.58 | 26.89 | **+38.3%** (1.62x) | Byte-EXACT | N/A (Perl error)* |
| `e5_gen` | Combinatorial multisite | 1,026 / 7,680 | 88.86 | 42.90 | **+51.7%** (2.07x) | Byte-EXACT | MATCH (1,026/7,680) |
| `e6_gen` | Large combinatorial | 4,098 / 36,864 | 485.95 | 230.06 | **+52.7%** (2.11x) | Byte-EXACT | — |
| `e7_gen` | Very large combinatorial | 16,386 / 172,032 | 2,599.71 | 1,266.69 | **+51.3%** (2.05x) | Byte-EXACT | — |
| `isingspin_localfcn` | Local functions | 64 / 496 | 48.82 | 23.35 | **+52.2%** (2.09x) | Byte-EXACT | MATCH (64/496) |
| `isingspin_energy` | Energy / Arrhenius | 64 / 480 | 16.57 | 14.13 | **+14.7%** (1.17x) | Byte-EXACT | MATCH (64/480) |

\* `fceri_ji_gen.bngl` exits nonzero under legacy `BNG2.pl`; BNG3 candidate output is byte-identical to BNG3 baseline `#1199`.

### Verification Summary
- **C++ CTest**: `1,016/1,016` passed (100%, 0 failures, 13.15s, including new `UllmannSGIso` reuse/anchor/move, anchored `PatternMatching`, `NodeType`/`LabelState` hash/comparison, `RxnList` `>8`-species fallback, and `SpeciesList::addAfterExactMiss` tests).
- **Python full `tests/python`**: `6,222` passed, `28` skipped, `2` xfailed, `0` regressions (the 3 environment-specific failures—`test_b18_jax_ssa_never_fires_zero_propensity_or_goes_negative`, `test_generated_notebooks_execute_in_qualified_kernel`, and `test_formal_lean_crnt_export_bridge`—reproduced identically on unmodified baseline `#1199`).
- **Oracle & `.net` parity**: `10/10` models are byte-identical to baseline `#1199`; `7/7` compatible models match independent `BNG2.pl` species and reaction counts exactly.
- **Diff hygiene**: `git diff --check` clean (no Python files modified).

### Rejected / Deferred Experiments
- None rejected on this pass.
- **Next alternating focus**: `NFnext` (`cpp/nfnext/` and Metal GPU `cpp/engine/gpu/NfnextMetalBackend.mm`) so both surfaces remain balanced.

---

## 2026-12-19 (Pass 2) — Network-Free `NFnext` CPU & Metal GPU Pass (4 Optimizations, Stacked on #1210)

- **Branch**: `perf/daily-netgen-nfnext-2026-12-19-2`
- **Stacked Base**: `perf/daily-netgen-nfnext-2026-12-19` (`#1210`, `d0ee471b`)
- **Hardware**: Apple M5 Pro, 15 CPU cores, 24 GiB RAM (macOS Darwin 27.2.0, Apple clang 21.0.0)
- **Build configuration**: Identical Release builds (`cmake -B build -G Ninja -DCMAKE_BUILD_TYPE=Release`) in isolated baseline (`#1210`) and candidate worktrees
- **Methodology**: CPU call-stack sampling (`sample` at 1 ms across `e4`, `PushPull`, `CaOscillate_Func`, `fceri_ji`, `ANx_noActivity`, `isingspin_energy`) and Metal GPU batch-scaling profiling (`batch_size = 1, 32, 256`), followed by per-model warmup and 5-rep interleaved A/B/A/B timing (3 inner runs per rep on CPU, isolated subprocess per rep, alternating order per rep) across 12 CPU `NFnext` models and 6 Metal GPU `NFnext` models (1 unary + 5 graph), plus 32-seed Welch z-score parity against independent native `NFsim` (`/Users/akutuva/Documents/BioNetGen/nfsim/build/NFsim` fed BNG-XML from `BNG2.pl`).

### Accepted Optimizations

1. **`d9d438fa` — `perf(nfnext): add zero-alloc applyTransformationDirect and lean event-loop dispatch`** (`cpp/nfnext/include/nfnext/transformation.hpp`, `cpp/nfnext/src/transformation.cpp`, `cpp/nfnext/src/from_bng.cpp`, `tests/architecture_contracts/nfnext/test_nfnext.cpp`)
   - Added O(1) direct molecule-type lookup in `typeFor` and zero-allocation `applyTransformationDirect` (fast 1-op paths + stack-array multi-op pre-validation up to 16 ops without `std::set`, `std::map`, `MutationSet`, or `MatchEmbedding` heap allocations, preserving all `StaleEmbeddingError`/`TransformationError` checks and falling back to full transactional copy for rare complex aliasing).
   - Replaced `std::unordered_map<ObservableId, double> currentObservableValues` with an epoch-stamped flat `StepObsCache`, precomputed static per-rule flags (`ruleIsPopOnly`, `ruleHasSimplePopEffect`, `ruleNeedsTransport`, `ruleHasSetComp`, `ruleHasCreatedInherit`), eliminated per-event `matches`/`matchWeights` teardown-rebuild churn on incremental rules, and added stack-sampled `sampleIncMatchFast` (`std::array<ParticleId, 2>`) for zero-allocation common events.
   - Added focused regression test in `test_nfnext.cpp` covering single-op, multi-op, created-molecule capture, and error semantics.
   - Individual interleaved gain vs `#1210`: **+20.1% to +62.1%** across `test_comp_XML` (2.64x), `simple_system` (2.09x), `PushPull` (2.06x), `isingspin_energy` (1.75x), `clonal_expansion` (1.70x), `CaOscillate_Func` (1.52x), `e4` (1.47x), `fceri_ji` (1.27x), `poly` (1.25x); **12/12 BIT-EXACT**.

2. **`50ccf7e8` — `perf(nfnext): add slot-indexed FunctionEnvironment and zero-memset FunctionVM evaluation`** (`cpp/nfnext/include/nfnext/function_vm.hpp`, `cpp/nfnext/src/from_bng.cpp`, `tests/architecture_contracts/nfnext/test_nfnext.cpp`)
   - Backed `FunctionEnvironment` with a dense `std::vector<double> slot_values_` and layout generation ID so `CompiledFunction` resolves `Op::Symbol` via O(1) array indexing (`slotValues[instruction.slot]`) when evaluated against the matching layout (with exact string-lookup fallback on cross-environment evaluation or parameter shadowing), and removed the 2,048-byte zero-initialization `memset` of `stack` on every VM call.
   - Pre-resolved `obsEnvSlots` and `localObsEnvSlots` in `from_bng.cpp` for O(1) `setSlot()` observable updates without string formatting or hash lookups.
   - Added focused regression test in `test_nfnext.cpp` covering `setSlot`, cross-environment fallback, and parameter-shadowing layout invalidation.
   - Additional incremental gain over Commit 1: `CaOscillate_Func` **8.79 ms -> 4.93 ms (+43.9%, 2.63x cumulative)**, `isingspin_localfcn` **1.06 ms -> 0.68 ms (+35.8%, 1.54x cumulative)**, **12/12 BIT-EXACT**.

3. **`b37fab48` — `perf(nfnext): add radius-bounded per-slot weight cache for local Arrhenius and local-function rules`** (`cpp/nfnext/src/from_bng.cpp`, `tests/architecture_contracts/nfnext/test_bng_lowering_bridge.cpp`)
   - Added an exact radius-bounded incremental per-slot weight cache for `SingleNodePerMatch` rules (static local Arrhenius rules with `R = maxEnergyPatternRadius` and global-obs-free molecule-scoped fast local-function rules with `R = 1`), invalidating only particle slots within post-mutation graph distance `<= R` of `state.dirtySlots()` before `incIndex.sync` and hoisting `singleNodeArrEmb` to eliminate per-particle `Embedding` allocations on cache misses.
   - Extended `executesFastLocalFunctionAndArrheniusSingleNodePaths()` in `test_bng_lowering_bridge.cpp` with dynamic bond-formation invalidation coverage.
   - Cumulative gain: `isingspin_energy` **+43.5% (1.77x steady-state)**, `isingspin_localfcn` **+51.8% (2.07x)**, **12/12 BIT-EXACT**.

4. **`23f0cf6d` — `perf(nfnext,gpu): cache Metal pipelines, add O(log N) unary heap, and optimize Metal graph kernel`** (`cpp/engine/gpu/NfnextMetalBackend.mm`, `tests/python/nfnext/test_nfnext_metal_gpu_perf_regressions.py`)
   - Cached `MTLDevice`, `MTLCommandQueue`, and compiled unary/graph `MTLComputePipelineState`s in a mutex-protected `MetalRuntimeCache` and moved GPU-only state/scratch buffers to `MTLResourceStorageModePrivate` with SIMD-width (`pipeline.threadExecutionWidth`) threadgroup sizing.
   - Replaced the O(`numParticles`) per-event linear scan in `nfnext_unary_state_batch` with a 100% bit-exact O(log N) binary min-heap keyed by `(nextTime, particle)`.
   - Eliminated 2.3 KB of dynamically-indexed thread-private stack arrays (`typeHighWater[256]`, `ruleProps[256]`, `obsValues[64]`) in `nfnext_graph_batch`, switched `mlCounts` to coalesced `[mlIdx * batchSize + trajectory]` layout, added CSR per-type match-list dispatch (`typeMlOffsets`/`typeMlIndices`), O(1) `molType` lookup + dead-slot early exit in `refreshMolecule`, O(1) `Create` free-slot bypass (`typeLiveCount == hw`), `dynamicObsMask` + O(1) match-list-backed `Molecules` observables, and O(1) `mB` zero-bond early exit + lower-degree BFS start in `areInSameComplex`.
   - Added focused regression test `test_metal_nfnext_heap_pipeline_cache_and_direct_obs_parity` in `tests/python/nfnext/test_nfnext_metal_gpu_perf_regressions.py`.

### Interleaved A/B/A/B Results — CPU `NFnext` (5 reps × 3 inner runs vs Base `#1210` `d0ee471b`)

| Model | Class | Events | Base `#1210` (ms) | Candidate (ms) | Speedup | Parity vs Base | Native `NFsim` Oracle (N=32) |
|---|---|---:|---:|---:|---:|---|---|
| `CaOscillate_Func` | Global functional rates | 30,756 | 12.67 | 4.63 | **+63.5%** (2.74x) | BIT-EXACT | N/A (NFsim XML) |
| `test_comp_XML` | Compartmental | 18,215 | 3.83 | 1.47 | **+61.7%** (2.61x) | BIT-EXACT | — |
| `simple_system` | Small binding/signaling | 121,432 | 29.89 | 14.38 | **+51.9%** (2.08x) | BIT-EXACT | MATCH (`max\|z\|=1.79`) |
| `isingspin_localfcn` | Local functions (3x3 torus) | 467 | 1.04 | 0.50 | **+51.8%** (2.07x) | BIT-EXACT | N/A (local fcn) |
| `PushPull` | Enzymatic signaling | 88,146 | 23.98 | 11.87 | **+50.5%** (2.02x) | BIT-EXACT | MATCH (`max\|z\|=0.44`) |
| `clonal_expansion` | Immune synthesis/decay | 777 | 0.19 | 0.10 | **+48.6%** (1.94x) | BIT-EXACT | — |
| `isingspin_energy` | Energy / Arrhenius (3x3 torus) | 10,488 | 39.92 | 22.55 | **+43.5%** (1.77x) | BIT-EXACT | N/A (energy) |
| `e4` | Combinatorial multisite | 94,184 | 45.52 | 29.91 | **+34.3%** (1.52x) | BIT-EXACT | MATCH (`max\|z\|=2.67`) |
| `fceri_ji` | Large signaling complexes | 42,588 | 33.90 | 26.40 | **+22.1%** (1.28x) | BIT-EXACT | MATCH (`max\|z\|=1.46`) |
| `poly` | Polymerization / cut-edges | 3,370 | 2.30 | 1.80 | **+21.8%** (1.28x) | BIT-EXACT | MATCH (`max\|z\|=0.49`) |
| `tlbr` | Polyvalent / dup-sites | 3,104 | 7.45 | 6.84 | **+8.3%** (1.09x) | BIT-EXACT | MATCH (`max\|z\|=2.10`) |
| `egfr_net_perf` | Large signaling (18.5k mols) | 4,042 | 14.18 | 13.21 | **+6.9%** (1.07x) | BIT-EXACT | MATCH (`max\|z\|=2.48`) |

### Interleaved A/B/A/B Results — Metal GPU `NFnext` (5 reps vs Base `#1210` `d0ee471b`)

| Model | Kernel Mode | Batch | Events (traj 0) | Base `#1210` (ms) | Candidate (ms) | Speedup | Parity vs Base | Native `NFsim` Oracle (B=64 vs N=32) |
|---|---|---:|---:|---:|---:|---:|---|---|
| `clonal_expansion` | `graph` | 256 | 777 | 294.92 | 12.44 | **+95.8%** (23.71x) | BIT-EXACT | — |
| `poly` | `graph` | 256 | 3,031 | 1,749.54 | 87.86 | **+95.0%** (19.91x) | BIT-EXACT | MATCH (`max\|z\|=0.24`) |
| `unary_4state` | `unary` | 512 | 5,535 | 63.51 | 13.34 | **+79.0%** (4.76x) | BIT-EXACT | — |
| `e4` | `graph` | 256 | 93,672 | 4,939.86 | 4,011.26 | **+18.8%** (1.23x) | BIT-EXACT | MATCH (`max\|z\|=2.76`) |
| `PushPull` | `graph` | 256 | 42,866 | 792.03 | 654.90 | **+17.3%** (1.21x) | BIT-EXACT | MATCH (`max\|z\|=0.98`) |
| `simple_system` | `graph` | 256 | 60,949 | 937.07 | 903.25 | **+3.6%** (1.04x) | BIT-EXACT | MATCH (`max\|z\|=0.24`) |

### Verification Summary
- **C++ CTest**: `1,016/1,016` passed (100%, 0 failures, 2.20s, including new `applyTransformationDirect`, slot-indexed `FunctionEnvironment`/`FunctionVM`, and dynamic bond-formation per-slot weight cache invalidation tests).
- **Python NFnext & Metal GPU suites** (`tests/python/nfnext`, `tests/python/test_*nfnext*.py`, `tests/python/test_audit_r3_nf.py`, `tests/validation/test_nfnext_boundary.py`): `240/240` passed (100%, 0 failures, 22.80s, including new `test_metal_nfnext_heap_pipeline_cache_and_direct_obs_parity`).
- **Oracle & parity**: `18/18` CPU + Metal GPU benchmark models are **100% BIT-EXACT** to unmodified baseline `#1210`; `7/7` compatible CPU models (`max|z| <= 2.67`, 47 observables) and `4/4` compatible Metal GPU models (`max|z| <= 2.76`, 15 observables) match independent native `NFsim`.
- **Diff & formatting hygiene**: `git diff --check` clean; `black --check tests/python/nfnext/test_nfnext_metal_gpu_perf_regressions.py` clean.

### Rejected / Deferred Experiments
- **Metal `nfnext_graph_batch` register-local site cache & touched-molecule array (`cState[8]`, `cBondMol[8]`, `cBondSite[8]`, `smallMol[8]`, `smallMask[8]`)**: Although bit-exact and passing all 38 Metal GPU tests, adding 160 bytes of dynamically-indexed local arrays caused Apple Silicon GPU register spilling and regressed `simple_system` (`-22.8%`) and `PushPull` (`-10.8%`). Reverted cleanly while retaining `simdWidth` threadgroup sizing and the zero-register `alive == 0` early exit in `refreshMolecule`.
- **Next alternating focus**: **Network Generation & Pattern Matching** (`cpp/engine/`, `cpp/ast/`, `cpp/core/`) to keep both surfaces balanced.

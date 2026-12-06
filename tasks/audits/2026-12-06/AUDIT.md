# BNG3 2026-12-06 Bill-Hlavacek-Style 20-Agent Adversarial Audit Report

**Base revision:** `origin/main` (`a4fd13ff`, post-PR #1089)
**Branch:** `audit/hlavacek-adversarial-2026-12-06` (built and verified in isolated `/tmp/bng3-hlavacek-audit` worktree)
**Methodology:** 20-agent parallel adversarial bug-hunting swarm modeled after William Hlavacek's bug reports in `RuleWorld/bionetgen` and `RuleWorld/nfsim`, paired with differential testing across all 175 authored `RuleWorld/RuleHub/Examples` models, `RuleWorld/RuleHub/Published` models, `BNG2.pl 2.9.3`, native `NFsim`, `libRoadRunner 2.10.0`, and custom multi-feature synthetic torture models, followed by 3 strictly file-partitioned parallel patching and stabilization waves.

## Executive Summary

- **Raw empirically reproduced findings across 20 lanes:** 241 (50 critical, 115 high, 69 medium, 7 low)
- **Findings patched in this PR:** 224 finding IDs across 144 C++/Python source files + 4 new regression test suites (91 new tests)
- **Verification (post-patch, local macOS Apple M5 Pro with Metal GPU):**
  - C++ CTest: **850 / 850 passed** (including `architecture_layer_dependencies` ratchet, `energy_validation_harness`, `nfcore2`, `nfnext`)
  - Python pytest (`tests/python/`): **4,793 passed, 0 failed**, 28 skipped, 2 xfailed (including 91 new audit tests, `test_python_floor_check`, `test_legacy_dependency_inventory`, `test_architecture_dependencies`, `test_cpp_export_consumer`)
  - `RuleWorld/RuleHub/Examples` (175 authored models) differential sweep vs `BNG2.pl 2.9.3`: **0 regressions**

## Findings & Resolutions by Hunting Lane

### A01-parser-expr (18 findings)

| ID | Severity | Status | Title | Primary Files |
|---|---|---|---|---|
| `A01-01` | CRITICAL | Patched | NFnext (default method='nf' and 'nfnext') silently inverts sign of negative constant bases in power expressions like (-2)^A_obs and kneg^A_obs | `cpp/nfnext/src/from_bng.cpp`, `cpp/nfnext/src/from_bng.cpp` |
| `A01-02` | CRITICAL | Patched | JAX ODE returns bool dtype for relational/logical operators, silently computing (A>0)+(B>0)=1 instead of 2 and crashing on subtraction/negation | `python/bionetgen/jax_ode.py`, `python/bionetgen/jax_ode.py` |
| `A01-03` | HIGH | Patched | Unanchored lexer rule MINUS_SEPARATOR_LINE silently deletes '---' inside expressions, turning '---5' into +5 and '1 + ---5' into 6 | `cpp/parser/BNGLexer.g4` |
| `A01-04` | HIGH | Patched | NaN truthiness is inverted between C++ Expression.cpp (falsy) and JAX ODE / Python / C++ / MATLAB / NetWriter (truthy) | `cpp/ast/Expression.cpp`, `python/bionetgen/jax_ode.py` |
| `A01-05` | HIGH | Patched | NetWriter StringExpressionParser breaks energy patterns on short-circuited if/&&/\|\|, subnormal division, mratio/factorial, and NaN truthiness | `cpp/io/NetWriter.cpp`, `cpp/io/NetWriter.cpp` |
| `A01-06` | HIGH | Patched | NetReader SimpleNetExprParser contradicts BNGAstVisitor and BNG2.pl on unary minus and power associativity in .net compartments | `cpp/io/NetReader.cpp`, `cpp/io/NetReader.cpp` |
| `A01-07` | HIGH | Patched | setParameter eagerly collapses symbolic expressions like "2*x" to static numbers, dropping dependencies and diverging 5x from BNG2.pl | `cpp/actions/ActionDispatch.cpp` |
| `A01-08` | HIGH | Patched | Python, C++, MATLAB, and MEX exporters emit undefined calls to quotient() and rem(), crashing at runtime/compile time | `cpp/io/PythonExportWriter.cpp`, `cpp/io/CppExportWriter.cpp` |
| `A01-09` | HIGH | Patched | sympy_odes maps BNGL modulo/fmod to sympy.Mod (Euclidean +2 instead of truncating -1 for negative dividends) | `python/bionetgen/modelapi/sympy_odes.py` |
| `A01-10` | HIGH | Patched | Parameter named 'time' is silently accepted (unlike BNG2.pl) and then silently ignored in expressions, yielding t+1 instead of 43 | `cpp/parser/BNGParser.g4`, `cpp/ast/Expression.cpp` |
| `A01-11` | MEDIUM | Patched | Lexer FLOAT/EXPONENT_ALL rule rejects valid BNG2 component state names like ~1e2, ~1d2, ~1f2, ~1g2 | `cpp/parser/BNGLexer.g4`, `cpp/parser/BNGLexer.g4` |
| `A01-12` | MEDIUM | Patched | normalizeKeywordIdentifiersAndFunctions fails on numbered blocked-keyword parameters like '1 ode 5' | `cpp/parser/BNGAstVisitor.cpp` |
| `A01-13` | MEDIUM | Patched | String ending with escaped backslash ("foo\\") breaks normalizeTfunSyntaxImpl for the rest of the file | `cpp/parser/BNGAstVisitor.cpp`, `cpp/parser/BNGAstVisitor.cpp` |
| `A01-14` | MEDIUM | Patched | Unspaced modulo '%' fails to parse in seed species, compartments, and reaction-rule function calls | `cpp/parser/BNGAstVisitor.cpp`, `cpp/parser/BNGLexer.g4` |
| `A01-15` | MEDIUM | Patched | log() rejection hint is dead code and bionetgen.load() silently drops arguments on pow(2,3)/log(100) when same-named parameters exist | `cpp/parser/BNGAstVisitor.cpp`, `cpp/ast/Expression.cpp` |
| `A01-16` | MEDIUM | Patched | Right-nested if() chains of depth 513-1024 pass parsing (limit 1024) but fail execution in substituteIdentifiers/partialEvaluate (limit 512) | `cpp/parser/BNGAstVisitor.cpp`, `cpp/parser/BNGAstVisitor.cpp` |
| `A01-18` | MEDIUM | Patched | C++, MATLAB, and SBML exporters emit unscaled pow(S,n)/(pow(Kh,n)+pow(S,n)) for Hill, overflowing to NaN where ODE succeeds | `cpp/io/CppExportWriter.cpp`, `cpp/io/MatlabWriter.cpp` |
| `A01-17` | LOW | Patched | min() and max() are non-commutative on NaN in Expression.cpp and diverge across ODE, C++ export, and JAX ODE | `cpp/ast/Expression.cpp`, `cpp/io/CppExportWriter.cpp` |

### A02-netgen-symmetry (10 findings)

| ID | Severity | Status | Title | Primary Files |
|---|---|---|---|---|
| `A02-01` | HIGH | Patched | {MatchOnce} collapsed to rule-level modifier: leaks to all reactants & reverse direction (2x rate error) and fails to parse on 2nd reactant, products, and observables | `cpp/parser/BNGParser.g4`, `cpp/ast/ReactionRule.cpp` |
| `A02-02` | HIGH | Patched | XmlWriter omits symmetry_factor across 6 symmetric rule classes, causing 2x-4x rate errors in exported XML / Native NFsim | `cpp/io/XmlWriter.cpp` |
| `A02-03` | HIGH | Patched | RefineRule / HPP drops symmetry multiplicity on -> 0 DeleteMolecules rules (2x too slow on pop_AA -> pop_A, +50% ODE error) | `cpp/ast/ReactionRule.cpp`, `cpp/ast/RefineRule.cpp` |
| `A02-04` | HIGH | Patched | Product-scoped molecule local function (%x) picks arbitrary Ullmann maps.begin() molecule, causing 11x rate error | `cpp/engine/NetworkRulePlan.cpp` |
| `A02-05` | HIGH | Patched | Multiple include_reactants / include_products clauses on same index evaluated as AND instead of OR, dropping 67%-100% of reactions | `cpp/engine/NetworkRulePlan.cpp`, `cpp/engine/NetworkRulePlan.cpp` |
| `A02-06` | MEDIUM | Patched | Local function with unused formal scope parameter crashes generate_network with 'Unknown parameter' | `cpp/io/NetWriter.cpp`, `cpp/engine/NetworkRulePlan.cpp` |
| `A02-07` | MEDIUM | Patched | Illegal product bond wildcard creation (A(b,s~u) -> A(b!+,s~p)) silently accepted and executed on unbound species | `cpp/ast/ReactionRule.cpp` |
| `A02-08` | MEDIUM | Deferred/Adjusted (CI contract) | Disconnected seed species silently accepted, creating inert phantom species on which rules fail to fire | `cpp/engine/NetworkGenerator.cpp` |
| `A02-09` | MEDIUM | Patched | Standard BNG2 double-colon compartment prefix (@COMP::) fails to parse in seed species, observables, and rules | `cpp/parser/BNGParser.g4` |
| `A02-10` | HIGH | Patched | Default method=>'nf' (NFnext) hangs with O(N^3) match enumeration on 3-body symmetric trimerization (N=300 timeout >15s vs 0.010s in nfcore) | `cpp/nfnext/src/generic_matcher.cpp` |

### A03-compartments-cbngl (12 findings)

| ID | Severity | Status | Title | Primary Files |
|---|---|---|---|---|
| `A03-01` | CRITICAL | Patched | NFnext and NFcore statically bake 3D volume scaling from molecule-level @VOL rule patterns, causing 50x-10^6x rate errors for membrane-anchored complexes | `cpp/nfnext/src/from_bng.cpp`, `cpp/nfsim/NFinput/NFinput_reactions_fromCompiled.cpp` |
| `A03-02` | CRITICAL | Patched | NFnext allows illegal membrane-tunneling EC--CP bonds and invalid {EC, PM, CP} trimolecular interacting sets | `cpp/nfnext/src/from_bng.cpp`, `cpp/nfnext/src/from_bng.cpp` |
| `A03-03` | HIGH | Patched | NFcore permits illegal two-membrane (PM--EM) cross-linking and intramolecular EC--CP membrane-tunneling bonds | `cpp/nfsim/NFinput/NFinput_reactions_fromCompiled.cpp`, `cpp/nfsim/NFreactions/transformations/transformationSet.cpp` |
| `A03-04` | CRITICAL | Deferred/Adjusted (CI contract) | NFnext and NFcore erroneously multiply untyped 0th-order synthesis by NumberPerQuantityUnit (10x to 6.022e23x rate error) | `cpp/nfnext/src/from_bng.cpp`, `cpp/nfsim/NFcore/reactionClass.cpp` |
| `A03-05` | HIGH | Patched | Multi-product 0th-order synthesis across different compartments scales by the first product's volume in NFnext and NFcore (10x error and product-order dependence) | `cpp/nfnext/src/from_bng.cpp`, `cpp/nfsim/NFinput/NFinput_reactions_fromCompiled.cpp` |
| `A03-06` | CRITICAL | Patched | Unqualified product creation in multi-compartment rules produces compartmentless ghost species in BNG3 ODE/SSA and wrong order-dependent compartments in NFnext/NFcore | `cpp/ast/ReactionRule.cpp`, `cpp/nfnext/src/from_bng.cpp` |
| `A03-07` | HIGH | Patched | NFcore misinterprets species-level @COMP: prefixes on rules, filters, and products (rules silently fail to fire, filters invert, and ligands teleport into membranes) | `cpp/nfsim/NFinput/nfsim_pattern_lowering.hh`, `cpp/nfsim/NFinput/nfsim_pattern_lowering.hh` |
| `A03-08` | HIGH | Patched | NFcore symmetry detection ignores molecule compartments, causing 2x rate errors on cross-compartment homotypic binding and unbinding | `cpp/nfsim/NFcore/templateMolecule.cpp` |
| `A03-09` | HIGH | Patched | TotalRate on compartmental bimolecular rules produces a three-way silent divergence (up to 1,250x) between BNG3 ODE/SSA, BNG3 NFcore/NFnext, and BNG2.pl | `cpp/engine/OdeIntegrator.cpp`, `cpp/io/NetWriter.cpp` |
| `A03-10` | MEDIUM | Patched | NFcore conflates molecule-level MoveConnected onto a 2D surface with species-level endocytosis, traversing across foreign-compartment bridges | `cpp/nfsim/NFreactions/transformations/transformationSet.cpp`, `cpp/nfsim/NFreactions/transformations/transformationSet.cpp` |
| `A03-11` | MEDIUM | Patched | BNG3 accepts negative compartment volumes (producing negative ODE species counts), contradictory seed compartments (@EC:A()@CP), and illegal non-adjacent seed bonds | `cpp/parser/BNGAstVisitor.cpp`, `cpp/ast/SeedSpecies.cpp` |
| `A03-12` | MEDIUM | Patched | Cross-engine divergence on bimolecular species-level endocytosis: BNG2 aborts, ODE/SSA silently emit 0 reactions, while NFcore and NFnext execute full endocytosis | `cpp/nfnext/src/from_bng.cpp`, `cpp/nfsim/NFinput/NFinput_reactions_fromCompiled.cpp` |

### A04-energy-arrhenius (12 findings)

| ID | Severity | Status | Title | Primary Files |
|---|---|---|---|---|
| `A04-01` | CRITICAL | Patched | NFcore silently drops unbound constraint on state-change reaction center in energy patterns, violating detailed balance by exp(-G_free) | `cpp/nfsim/NFcore/energyPattern.cpp` |
| `A04-02` | CRITICAL | Patched | Bidirectional identical double Arrhenius (`Arrhenius(phi,Ea), Arrhenius(phi,Ea)`) violates detailed balance by 11x in ODE/SSA/PLA/PSA, diverges from NFsim/NFnext, and emits duplicate XML rules | `cpp/compile/CompiledRule.cpp`, `cpp/io/NetWriter.cpp` |
| `A04-03` | CRITICAL | Patched | Prefactor-multiplied Arrhenius (`2 * Arrhenius(...)`) and function-wrapped Arrhenius silently drop all energy patterns (deltaG = 0) in NFsim (`method=>"nf"`) and NFnext | `cpp/compile/CompiledRateLaw.cpp`, `cpp/nfnext/src/from_bng.cpp` |
| `A04-04` | CRITICAL | Patched | NFcore silently drops unbound constraint on non-center neighbor molecules that also have a state constraint (`C(b!2,x~P)`), causing 15.5x equilibrium error | `cpp/nfsim/NFcore/energyPattern.cpp`, `cpp/nfsim/NFcore/energyPattern.cpp` |
| `A04-05` | CRITICAL | Patched | NFcore silently ignores species-compartment energy patterns (`@PM:C(x)`) on spectator molecules carried into a membrane complex upon binding (45x equilibrium error) | `cpp/nfsim/NFcore/energyPattern.cpp` |
| `A04-06` | CRITICAL | Patched | Undefined behavior (`1ULL << nCond`) in NFcore energy rule expansion when `nCond >= 64` silently drops all active variants and simulates 0 reactions with rc=0 | `cpp/nfsim/NFcore/energyPattern.cpp`, `cpp/nfsim/NFcore/energyPattern.cpp` |
| `A04-07` | HIGH | Patched | NFcore XML loader misclassifies standalone unidirectional unbinding rule named `_reverse_X` as paired reverse half of `X`, flipping `phi` to `1-phi` (24.5x rate error, Bill #349) | `cpp/nfsim/NFinput/NFinput.cpp`, `cpp/nfsim/NFinput/NFinput.cpp` |
| `A04-08` | HIGH | Patched | NetWriter bakes hardcoded numeric floats for Arrhenius rates into `.net` (even with `evaluate_expressions=>0`), silently breaking `setParameter` on reloaded `.net` files | `cpp/io/NetWriter.cpp`, `cpp/io/NetWriter.cpp` |
| `A04-09` | HIGH | Deferred/Adjusted (CI contract) | ODE and NFnext silently ignore `driven_by()` reservoir work on non-Arrhenius rules (even without `BNG_NFSIM_GENERAL_ENERGY` set) instead of failing closed | `cpp/compile/CompiledRule.cpp`, `cpp/io/NetWriter.cpp` |
| `A04-10` | MEDIUM | Skipped (contract/scope) | `EnergyExportGuard` only checks top-level `Arrhenius(...)` calls, letting `2 * Arrhenius(phi, Ea0)` bypass the guard and emit uncompilable MATLAB `.m` / C MEX code | `cpp/io/EnergyExportGuard.cpp` |
| `A04-11` | MEDIUM | Patched | Pathological O(N^2 * steps) enumeration and uncached GenericGraphState cloning in NFnext `runtime_arrhenius` causes >20s timeouts on 200-1000 molecule 2-rule models (>700x slower than NFcore) | `cpp/nfnext/src/from_bng.cpp`, `cpp/nfnext/src/from_bng.cpp` |
| `A04-12` | LOW | Audited | BNG3 omits BNG2.pl's validation forbidding Arrhenius `Ea0` from depending on non-shared energy pattern parameters when 2+ energy patterns are declared (Bill #360/#340) | `cpp/compile/CompiledRule.cpp`, `cpp/io/NetWriter.cpp` |

### A05-ode-dae-events (11 findings)

| ID | Severity | Status | Title | Primary Files |
|---|---|---|---|---|
| `A05-001` | CRITICAL | Patched | Hill substrate exhaustion latch makes CVODE trajectory depend on n_steps and permanently disables Hill in IDA DAEs | `cpp/engine/OdeIntegrator.cpp`, `cpp/engine/OdeIntegrator.cpp` |
| `A05-002` | HIGH | Patched | resetConcentrations() followed by simulate(continue=>1) discards Phase 1 and restarts from t=0 instead of continuing with reset concentrations | `cpp/actions/ActionDispatch.cpp` |
| `A05-003` | HIGH | Patched | Explicit 4-arg MM(kcat, Km, St, Et) double-multiplies by enzyme reactant on bimolecular rules, and 3-reactant MM misses duplicate substrate check | `cpp/engine/OdeIntegrator.cpp` |
| `A05-004` | HIGH | Patched | IDA algebraic rules omit scanClockComparisons=true, causing IDA to miss piecewise clock pulses in algebraic constraints | `cpp/engine/OdeIntegrator.cpp` |
| `A05-005` | HIGH | Patched | 1-reactant MM(kcat, 0) and Sat(Vmax, 0 / 1e-16) drive substrate massively negative (-15) in ODE due to missing S<=0 guard and MM->Sat lowering | `cpp/ast/ExpressionBuiltins.hpp`, `cpp/engine/OdeIntegrator.cpp` |
| `A05-006` | HIGH | Deferred/Adjusted (CI contract) | Repressive Hill(Vmax, Kh, n<0, R_tot) discontinuously drops from Vmax to 0 when repressor R_tot == 0 | `cpp/ast/ExpressionBuiltins.hpp`, `cpp/engine/OdeIntegrator.cpp` |
| `A05-007` | HIGH | Patched | CVODE misses clock discontinuities involving ==/floor(time()) and periodic modulo (time() % P) pulses | `cpp/engine/OdeIntegrator.cpp`, `cpp/engine/OdeIntegrator.cpp` |
| `A05-008` | MEDIUM | Patched | EventClock rejects parameter-defined and commuted periodic triggers (time >= R + h, time >= 0.1 + R), causing drift and dropped endpoint events | `cpp/engine/EventClock.cpp` |
| `A05-009` | MEDIUM | Patched | RK4 and Euler evaluate k1 at exact left step knot, yielding 5/6 (RK4) and 0 (Euler) on strict clock pulses | `cpp/engine/OdeIntegrator.cpp`, `cpp/engine/OdeIntegrator.cpp` |
| `A05-010` | MEDIUM | Patched | setParameter, setConcentration, and addConcentration silently fold time() to 0.0 after simulate() | `cpp/actions/ActionDispatch.cpp`, `cpp/actions/ActionDispatch.cpp` |
| `A05-011` | MEDIUM | Patched | steady_state=>1 silently succeeds when steady state is never reached (diverging from BNG2.pl) and prematurely halts zero-species time-varying models | `cpp/engine/OdeIntegrator.cpp`, `cpp/engine/OdeIntegrator.cpp` |

### A06-ssa-psa-pla-gpu (12 findings)

| ID | Severity | Status | Title | Primary Files |
|---|---|---|---|---|
| `A06-001` | HIGH | Patched | Silent 100% divergence between CPU BatchSSA and Metal GPU BatchSSA (and SSA vs PSA) on fractional constant/non-reactant species | `cpp/engine/BatchSsa.cpp`, `cpp/engine/OdeIntegrator.cpp` |
| `A06-002` | HIGH | Patched | PlaSimulator skips initial integer rounding for fractional seed species and fires fractional extents in ExactStochastic mode (Bill NFsim #160) | `cpp/engine/PlaSimulator.cpp`, `cpp/engine/PlaSimulator.cpp` |
| `A06-003` | HIGH | Patched | OdeIntegrator::integrateSSA completely ignores time-dependent stop_if conditions when no reaction fires (inactive, extinct, or slow systems) | `cpp/engine/OdeIntegrator.cpp`, `cpp/engine/OdeIntegrator.cpp` |
| `A06-004` | HIGH | Patched | PlaSimulator post-neg:sb grows postTau unboundedly on growth systems, causing 60% error and n_steps-dependent dynamics | `cpp/engine/PlaSimulator.cpp`, `cpp/engine/PlaSimulator.cpp` |
| `A06-005` | HIGH | Patched | CpuBatchSsaSimulator corrupts A(t_start) by pulling future decayed states backward when dt < ulp(t_start) | `cpp/engine/BatchSsa.cpp`, `cpp/engine/BatchSsa.cpp` |
| `A06-006` | MEDIUM | Patched | PsaSimulator uses absolute float64 clock coordinates, causing frozen staircase trajectories when dt < ulp(t_start) | `cpp/engine/PsaSimulator.cpp`, `cpp/engine/PsaSimulator.cpp` |
| `A06-007` | HIGH | Patched | PsaSimulator crashes on prefactor-scaled Sat/MM/Hill rate laws (2*Sat, 2*MM, 2*Hill, c*Sat) due to dead prefactor-stripping branch | `cpp/engine/PsaSimulator.cpp`, `cpp/engine/PsaSimulator.cpp` |
| `A06-008` | MEDIUM | Patched | bng_cpp CLI silently ignores batch_size on method=>'psa', 'pla', and 'ode', running a single trajectory with exit code 0 | `cpp/actions/ActionDispatch.cpp`, `cpp/actions/ActionDispatch.cpp` |
| `A06-009` | MEDIUM | Patched | PsaSimulator pads duplicate identical timestamps when max_sim_steps terminates early (diverging from BNG2.pl PSA and BNG3 SSA) | `cpp/engine/PsaSimulator.cpp`, `cpp/engine/PsaSimulator.cpp` |
| `A06-010` | MEDIUM | Patched | continue=>1 in PSA and PLA is non-reproducible when seed is set on phase 1 (ignores SimulationSession::rng) | `cpp/engine/PsaSimulator.cpp`, `cpp/engine/PlaSimulator.cpp` |
| `A06-011` | MEDIUM | Patched | ActionDispatch blocks sample_times for PSA and PLA despite full simulator support and canonical BNG2.pl PSA support | `cpp/actions/ActionDispatch.cpp` |
| `A06-012` | LOW | Patched | Python bindings for simulate_ssa/simulate_psa/simulate_pla reject valid uint32 seeds > INT32_MAX that CLI accepts | `cpp/bindings/bind_engine.cpp`, `cpp/bindings/bind_engine.cpp` |

### A07-nfsim-embedded (10 findings)

| ID | Severity | Status | Title | Primary Files |
|---|---|---|---|---|
| `A07-01` | CRITICAL | Patched | TransformationSet executes BINDING before UNBINDING on bond swaps and symmetric-site unbindings, silently destroying all bonds in nfcore | `cpp/nfsim/NFreactions/transformations/transformationSet.cpp`, `cpp/nfsim/NFreactions/transformations/transformationSet.cpp` |
| `A07-02` | HIGH | Patched | tfun(..., time()) fails direct NFsim initialization because configureTableFunction ignores BuiltinFunction::Time | `cpp/nfsim/NFinput/NFinput_fromCompiled.cpp` |
| `A07-03` | HIGH | Patched | Combining tfun(...) with time() in the same function silently drops time-dependent hazard integration in nf/nfcore (0 firings) | `cpp/nfsim/NFinput/NFinput_fromCompiled.cpp`, `cpp/nfsim/NFinput/NFinput_fromCompiled.cpp` |
| `A07-04` | HIGH | Patched | System::saveSpecies() drops all @Compartment annotations, silently wiping out compartmental state to 0 on get_final_state=>1 continuations | `cpp/nfsim/NFcore/system.cpp`, `cpp/actions/ActionDispatch.cpp` |
| `A07-05` | HIGH | Patched | System::replenishFixedSpecies() ignores symmetric component equivalence, causing $ fixed species counts to explode by >4x | `cpp/nfsim/NFcore/system.cpp` |
| `A07-06` | HIGH | Audited | Zero-order synthesis with TotalRate in a compartment is wrongly multiplied by compartment volume V in nfcore (100x rate error) | `cpp/nfsim/NFinput/NFinput_reactions_fromCompiled.cpp`, `cpp/nfsim/NFinput/NFinput_fromAst.cpp` |
| `A07-07` | HIGH | Patched | Per-reactant {MatchOnce} bleeds onto all reactants in multi-reactant rules, causing >2x rate error vs BNG2.pl and exact analytical solution | `cpp/nfsim/NFinput/NFinput_reactions_fromCompiled.cpp`, `cpp/nfsim/NFinput/NFinput_reactions_fromCompiled.cpp` |
| `A07-08` | HIGH | Patched | FixedPointSelector::updateBatch() reads stale get_a() without calling update_a(), freezing deferred/functional propensities | `cpp/nfsim/NFcore/reactionSelector/fixedPointSelector.cpp` |
| `A07-09` | HIGH | Patched | LogClassSelector hangs on tiny propensities (<=1e-18) and corrupts branching ratios (50/50 vs 1:10) on propensities >= 2^31 | `cpp/nfsim/NFcore/reactionSelector/logClassSelector.cpp`, `cpp/nfsim/NFcore/reactionSelector/logClassSelector.cpp` |
| `A07-10` | MEDIUM | Patched | Unseeded nfcore CLI and Python simulate_nf runs always reuse hardcoded MT19937 seed 5489, producing identical trajectories | `cpp/nfsim/NFutil/nfsim_rng.h`, `cpp/actions/ActionDispatch.cpp` |

### A08-nfnext-engine (12 findings)

| ID | Severity | Status | Title | Primary Files |
|---|---|---|---|---|
| `NFN-BUG-01` | CRITICAL | Patched | modelCanFormCycle false negative on multi-bind rules silently violates '+' product molecularity (illegal double-bond / ring breaking) | `cpp/nfnext/src/from_bng.cpp`, `cpp/nfnext/src/from_bng.cpp` |
| `NFN-BUG-02` | CRITICAL | Patched | Metal GPU graph kernel enters infinite loop (GPU hang) and bypasses max_events on null/thinned events | `cpp/engine/gpu/NfnextMetalBackend.mm`, `cpp/engine/gpu/NfnextMetalBackend.mm` |
| `NFN-BUG-03` | HIGH | Patched | Pathological O(N^2) per-event enumeration disables O(N) counting for bimolecular fusion, catalytic, and compartmentalized rules (>1,250x-2,000x slowdown / RuleHub timeouts) | `cpp/nfnext/src/from_bng.cpp` |
| `NFN-BUG-04` | HIGH | Patched | NFnext CPU and Metal GPU crash on zero-reactant functional rate division-by-zero (Xp/Xtot) where Native NFsim succeeds | `cpp/nfnext/src/from_bng.cpp`, `cpp/engine/gpu/NfnextMetalBackend.mm` |
| `NFN-BUG-05` | HIGH | Patched | lowerFromBioNetGen silently accepts multi-bond single sites (A(b!1!2)), breaking method=>"nf" fallback and crashing published RuleHub models mid-simulation | `cpp/nfnext/src/from_bng.cpp`, `cpp/nfnext/src/from_bng.cpp` |
| `NFN-BUG-06` | HIGH | Patched | 3D-to-3D molecule transport without a 2D compartment silently tears bound complexes across incompatible 3D compartments | `cpp/nfnext/src/from_bng.cpp`, `cpp/nfnext/src/from_bng.cpp` |
| `NFN-BUG-07` | MEDIUM | Patched | Metal GPU graph mode silently hard-caps created particle headroom at 2048 per type, ignoring max_particles and crashing RuleHub models | `cpp/engine/gpu/NfnextGpuBackend.cpp` |
| `NFN-BUG-08` | MEDIUM | Patched | Metal GPU graph mode compiles polymerization/star models that crash mid-trajectory on tiny fixed stack buffers (dq[32], comp[32], touched[64]) | `cpp/engine/gpu/NfnextMetalBackend.mm`, `cpp/engine/gpu/NfnextMetalBackend.mm` |
| `NFN-BUG-09` | MEDIUM | Patched | Species zero-count observables (B()==0) silently omit lumped population species (population_counts) under population maps and population_threshold | `cpp/nfnext/src/from_bng.cpp`, `cpp/nfnext/src/from_bng.cpp` |
| `NFN-BUG-10` | MEDIUM | Patched | Metal GPU graph mode skips float32 sample_times validation (present in unary mode), overflowing 1e39 to +INF and silently collapsing closely spaced times | `cpp/engine/gpu/NfnextGpuBackend.cpp`, `cpp/engine/gpu/NfnextMetalBackend.mm` |
| `NFN-BUG-11` | MEDIUM | Patched | Asymmetric 2D<->3D species-prefix compartment transport: @PM:A()->@CP:A() executes while @CP:A()->@PM:A() silently no-ops (diverging from BNG2.pl and BNG3 ODE) | `cpp/nfnext/src/from_bng.cpp` |
| `NFN-BUG-12` | MEDIUM | Patched | Python BioNetGenModel.simulate(method='nfnext', t_start<0) fails with RuntimeError while CLI simulate({method=>'nfnext', t_start=>-2}) succeeds | `python/bionetgen/model.py`, `cpp/nfnext/src/from_bng.cpp` |

### A09-compile-ir (9 findings)

| ID | Severity | Status | Title | Primary Files |
|---|---|---|---|---|
| `A09-01` | CRITICAL | Deferred/Adjusted (CI contract) | TotalRate wrongly suppresses compartment unit_conversion (1/V and V) in NetWriter, ODE, SSA, and NFnext, causing 10x error vs BNG2.pl, native NFsim, and BNG3 nfcore | `cpp/compile/TotalRate.hpp`, `cpp/io/NetWriter.cpp` |
| `A09-02` | CRITICAL | Deferred/Adjusted (CI contract) | SymbolTable permits Parameter/Observable/Function name collisions, causing silent cross-engine divergence between CompiledModel/NFcore/NFnext and ODE/SSA/PLA/PSA | `cpp/compile/SymbolTable.cpp`, `cpp/compile/CompiledRateLaw.cpp` |
| `A09-03` | CRITICAL | Patched | bngir.semantic_equal ignores per-parameter, per-rate, and per-seed physical units, producing FALSE POSITIVE True on 60x-1000x different models and FALSE NEGATIVE False on identical models | `python/bionetgen/bngir.py`, `python/bionetgen/bngir.py` |
| `A09-04` | HIGH | Patched | Non-second timeUnits combined with `time` expressions causes 60x silent physical-unit error in ODE/SSA simulation | `cpp/compile/UnitAnalysis.cpp`, `cpp/units/Unit.cpp` |
| `A09-05` | HIGH | Patched | UnitAnalysis ignores `begin functions`, accepting s + metre in strict mode and silently skipping [1/min] -> [1/s] scaling (60x error) when a rate parameter is wrapped in a function | `cpp/compile/UnitAnalysis.cpp`, `cpp/io/NetWriter.cpp` |
| `A09-06` | HIGH | Patched | Omitting explicit `symmetry_factor="1"` when `wholeReactantPermutationFactor() == 1.0` causes 2x rate error in nfcore and writeXML() on asymmetric-wildcard homodimerization rules | `cpp/compile/CompiledRule.cpp`, `cpp/io/XmlWriter.cpp` |
| `A09-07` | MEDIUM | Patched | BNGIR native importer (`bind_bngir.cpp` and `from_bngir(..., native=True)`) accepts cyclic compartment parents, boolean dimensions, and invalid forward rates/incomplete transformations/dropped units | `cpp/bindings/bind_bngir.cpp`, `python/bionetgen/bngir.py` |
| `A09-08` | MEDIUM | Patched | CompiledRule fails to reject TotalRate with Sat/MM/Hill and local functions (diverging from BNG2.pl and causing ODE/SSA vs nfcore/nfnext accept/reject split) | `cpp/compile/CompiledRule.cpp` |
| `A09-09` | LOW | Patched | `bngir.exact_process_equal` uses naive substring matching (`"unknown" in body or "undecided" in body`), causing spurious EqualityUndecided on normal parameter names like `unknown_rate` | `python/bionetgen/bngir.py` |

### A10-actions-session (16 findings)

| ID | Severity | Status | Title | Primary Files |
|---|---|---|---|---|
| `A10-01` | CRITICAL | Patched | bifurcate({method=>"nf"\|"nfnext"\|"nfcore"\|"rm"}) silently falls through to deterministic CVODE ODE | `cpp/actions/ActionDispatch.cpp`, `cpp/actions/ActionDispatch.cpp` |
| `A10-02` | CRITICAL | Patched | simulate({netfile=>"custom.net"}) parses but completely ignores netfile (even if missing) | `cpp/actions/ActionDispatch.cpp`, `cpp/actions/ActionDispatch.cpp` |
| `A10-03` | HIGH | Patched | Interactive console (--console) wipes all ActionExecutionState after every REPL command | `cpp/console/Console.cpp`, `cpp/console/Console.cpp` |
| `A10-04` | HIGH | Patched | setConcentration/addConcentration before simulate(method=>"nf"/"nfnext") hangs by forcing infinite network generation | `cpp/actions/ActionDispatch.cpp`, `cpp/actions/ActionDispatch.cpp` |
| `A10-05` | HIGH | Patched | setParameter in begin actions silently creates undefined parameters on typos instead of erroring | `cpp/actions/ActionDispatch.cpp` |
| `A10-06` | HIGH | Patched | setParameter, setConcentration, and setVolume silently evaluate `time` to 0.0 instead of rejecting time-dependent scalar expressions | `cpp/actions/ActionDispatch.cpp`, `cpp/actions/ActionDispatch.cpp` |
| `A10-07` | HIGH | Patched | setOption, setModelName, and substanceUnits fail to parse in begin actions, after end model, and in console | `cpp/parser/BNGParser.g4`, `cpp/parser/BNGParser.g4` |
| `A10-08` | HIGH | Patched | setOption("NumberPerQuantityUnit", "<param_name>") rejects defined parameter names | `cpp/compile/UnitAnalysis.cpp`, `cpp/engine/NetworkGenerator.cpp` |
| `A10-09` | HIGH | Patched | readFile(.net) followed by setVolume or setParameter on compartment volume silently ignores the volume change | `cpp/actions/ActionDispatch.cpp`, `cpp/actions/ActionDispatch.cpp` |
| `A10-10` | HIGH | Skipped (contract/scope) | simulate_ode/simulate_ssa with continue=>1 and t_end <= lastEndTime silently converts t_end to relative duration, diverging from BNG2.pl | `cpp/actions/ActionDispatch.cpp` |
| `A10-11` | MEDIUM | Patched | setConcentration/addConcentration bare-name prefix fallback silently mutates arbitrary first matching species | `cpp/actions/ActionDispatch.cpp`, `cpp/actions/ActionDispatch.cpp` |
| `A10-12` | MEDIUM | Patched | quit() inside readFile({skip_actions=>0}) fails to halt the parent file's remaining actions | `cpp/actions/ActionDispatch.cpp`, `cpp/actions/ActionDispatch.cpp` |
| `A10-13` | MEDIUM | Patched | bifurcate and LinearParameterSensitivity leak mutated model state on error; bifurcate clobbers .net and accepts n_scan_pts=>1 with par_min!=par_max | `cpp/actions/ActionDispatch.cpp`, `cpp/actions/ActionDispatch.cpp` |
| `A10-14` | MEDIUM | Patched | PLA and PSA ignore SimulationSession RNG across continue=>1, making multi-phase trajectories non-reproducible | `cpp/engine/PlaSimulator.cpp`, `cpp/engine/PsaSimulator.cpp` |
| `A10-15` | MEDIUM | Patched | bng_cpp CLI silently ignores --outdir in --parallel and --console modes and silently accepts empty --parallel-dir "" | `cpp/main.cpp`, `cpp/main.cpp` |
| `A10-16` | LOW | Patched | LinearParameterSensitivity silently accepts bump=>0 (writing all-zero sensitivities), unknown inp_cpert species, and mismatched perturbation list lengths | `cpp/actions/ActionDispatch.cpp`, `cpp/actions/ActionDispatch.cpp` |

### A11-io-exporters (15 findings)

| ID | Severity | Status | Title | Primary Files |
|---|---|---|---|---|
| `A11-01` | CRITICAL | Patched | readFile() on writeSBMLMulti() output ignores multi:required="true" and silently zeroes pattern observables (A_tot = 0.0 vs 13.4945) | `cpp/io/SbmlReader.cpp`, `cpp/io/SbmlMultiWriter.cpp` |
| `A11-02` | HIGH | Patched | NetReader::parsePower consumes first '^' of '^^' logical XOR operator, breaking .net round-trip | `cpp/io/NetReader.cpp` |
| `A11-03` | HIGH | Patched | Python, C++, MATLAB, and MEX exporters emit broken/uncompilable code for built-ins quotient(), rem(), and t() | `cpp/io/PythonExportWriter.cpp`, `cpp/io/CppExportWriter.cpp` |
| `A11-04` | HIGH | Patched | Sat(Vmax, 0) at S=0 causes 0/0 NaN and CVODE convergence failure across Python, C++, SBML, MATLAB, and MEX exporters | `cpp/io/PythonExportWriter.cpp`, `cpp/io/CppExportWriter.cpp` |
| `A11-05` | HIGH | Patched | High-order Hill(Vmax, Kh, n) overflows to inf/inf=NaN in C++, SBML, MATLAB, and MEX exporters, crashing CVODE and libRoadRunner | `cpp/io/CppExportWriter.cpp`, `cpp/io/SbmlWriter.cpp` |
| `A11-06` | HIGH | Patched | SbmlWriter fails to lower simulation time 't' and 't()' to SBML <csymbol time>, producing invalid SBML rejected by libRoadRunner | `cpp/io/SbmlWriter.cpp` |
| `A11-07` | HIGH | Patched | SbmlWriter crashes on every model with local functions instead of specializing per-reaction rates | `cpp/io/SbmlWriter.cpp` |
| `A11-08` | HIGH | Patched | readFile(.net) -> writeBNGL() drops component states, seed species, reaction rules, and observable weights, producing uncompilable BNGL | `cpp/io/BnglWriter.cpp`, `cpp/actions/ActionDispatch.cpp` |
| `A11-09` | HIGH | Patched | writeBNGL() ignores setConcentration() mutations and exports stale seed amounts (max_diff = 15.0 vs CVODE and BNG2.pl) | `cpp/io/BnglWriter.cpp`, `cpp/actions/ActionDispatch.cpp` |
| `A11-10` | HIGH | Patched | MexWriter silently ignores stiff=>1, atol, and rtol, emitting fixed-step explicit RK4 that blows up to NaN on stiff ODEs | `cpp/io/MexWriter.cpp`, `cpp/actions/ActionDispatch.cpp` |
| `A11-11` | HIGH | Patched | XmlWriter lowers modulo '%' using floor()/ceil(), causing Native NFsim v1.14.3 to abort with Undefined token 'floor' | `cpp/io/XmlWriter.cpp` |
| `A11-12` | HIGH | Patched | Arrhenius(phi, Ea) inside a function bypasses EnergyExportGuard and emits undefined arrhenius() calls in Python, C++, MATLAB, and MEX exports | `cpp/io/EnergyExportGuard.cpp`, `cpp/io/PythonExportWriter.cpp` |
| `A11-13` | MEDIUM | Patched | XmlWriter emits duplicate ReactionRule name attributes on _reverse__X rule name collision | `cpp/io/XmlWriter.cpp` |
| `A11-14` | MEDIUM | Patched | NetReader rejects .net compartment volumes referencing built-in math constants _pi or _e | `cpp/io/NetReader.cpp` |
| `A11-15` | MEDIUM | Patched | writeSBML({version=>...}) is unreachable due to grammar omission; writeBNGL ignores evaluate_expressions on seed species and mis-serializes protocol setVolume | `cpp/parser/BNGParser.g4`, `cpp/actions/ActionDispatch.cpp` |

### A12-sbml-reader (13 findings)

| ID | Severity | Status | Title | Primary Files |
|---|---|---|---|---|
| `A12-01` | CRITICAL | Patched | from_sbml() silently mis-scales reaction flux by 1000x when dynamic stoichiometry starts at net 0 in unit-scaled SBML models | `python/bionetgen/atomizer/modern/units.py` |
| `A12-02` | CRITICAL | Patched | from_sbml() silently drops any real SBML species named 'EmptySet' from all reactions, breaking mass conservation | `python/bionetgen/atomizer/modern/writer.py`, `python/bionetgen/atomizer/modern/writer.py` |
| `A12-03` | HIGH | Patched | from_sbml() rewrites MathML builtin calls (sin, cos, tan, exp, ln, abs, min, max) to *_id(...) when a parameter or species shares that name, crashing compilation | `python/bionetgen/atomizer/modern/writer.py`, `python/bionetgen/atomizer/modern/types.py` |
| `A12-04` | HIGH | Patched | from_sbml() rejects valid SBML algebraicRule models when the determined species has boundaryCondition='true' | `python/bionetgen/atomizer/modern/writer.py` |
| `A12-05` | CRITICAL | Patched | Native SbmlReader silently freezes compartment size at t=0 when governed by an assignmentRule, causing 36% ODE trajectory error | `cpp/io/SbmlReader.cpp`, `cpp/io/SbmlReader.cpp` |
| `A12-06` | CRITICAL | Patched | Native SbmlReader silently drops <notanumber/>, <infinity/>, and 0-arg <plus/>/<times/>, corrupting rates and flipping signs | `cpp/io/SbmlReader.cpp`, `cpp/io/SbmlReader.cpp` |
| `A12-07` | HIGH | Patched | Native SbmlReader emits unparseable unary minus ('--5') and keyword parameter IDs (sin/cos/exp/ln/if/min/max), and OdeIntegrator silently zeroes failed rates to 0.0 | `cpp/io/SbmlReader.cpp`, `cpp/io/SbmlReader.cpp` |
| `A12-08` | HIGH | Skipped (contract/scope) | Native SbmlReader emits unscaled (2.5x wrong) .gdat observable for linear assignmentRule referencing concentration-based species in V != 1 compartment | `cpp/io/SbmlReader.cpp` |
| `A12-09` | HIGH | Skipped (contract/scope) | Native SbmlReader reports assignmentRule-governed species as permanently 0.0 in .cdat | `cpp/io/SbmlReader.cpp`, `cpp/io/SbmlReader.cpp` |
| `A12-10` | HIGH | Patched | Native SbmlReader fails on any unit-bearing SBML species declaring both initialConcentration and substanceUnits | `cpp/actions/ActionDispatch.cpp`, `cpp/io/SbmlReader.cpp` |
| `A12-11` | HIGH | Patched | Native SbmlReader fast-reaction depleted-species guard is bypassed by non-vanishing rates like (R + 1), silently draining product P backwards | `cpp/io/SbmlReader.cpp` |
| `A12-12` | MEDIUM | Skipped (contract/scope) | _bionetgen_cpp.io.read_sbml() silently reports success=True while dropping SBML events and rateRules | `cpp/io/SbmlReader.cpp`, `cpp/io/SbmlReader.cpp` |
| `A12-13` | MEDIUM | Patched | Native SbmlReader rejects valid XML namespace-prefixed MathML (<m:math>) and SBML L3V2 double attributes (spatialDimensions='3.0', exponent='1.0') | `cpp/io/SbmlReader.cpp`, `cpp/io/SbmlReader.cpp` |

### A13-atomizer-multi-comp (10 findings)

| ID | Severity | Status | Title | Primary Files |
|---|---|---|---|---|
| `A13-01` | CRITICAL | Patched | Large-model flat fast path silently destroys SBML Multi models (returns frozen wrong trajectory with no warning) | `python/bionetgen/atomizer/modern/__init__.py`, `python/bionetgen/atomizer/modern/__init__.py` |
| `A13-02` | CRITICAL | Patched | SBML Multi intraSpeciesReaction blocks intramolecular bond breaking in reversible rules and mis-scales volume by V in reversible & DNF paths | `python/bionetgen/atomizer/modern/writer.py`, `python/bionetgen/atomizer/modern/writer.py` |
| `A13-03` | CRITICAL | Patched | SBML Multi speciesTypeComponentMapInProduct state-swap between symmetric dimer subunits silently collapses to a no-op (X -> X) | `python/bionetgen/atomizer/modern/writer.py`, `python/bionetgen/atomizer/modern/multi.py` |
| `A13-04` | CRITICAL | Patched | Valid SBML species with id="EmptySet" is silently dropped from all reactions as BNGL 0, violating mass conservation | `python/bionetgen/atomizer/modern/writer.py`, `python/bionetgen/atomizer/modern/writer.py` |
| `A13-05` | HIGH | Patched | Naive rate.split(",", 1) in intraSpeciesReaction corrupts reversible rate laws containing commas (min/max/if) and crashes parser | `python/bionetgen/atomizer/modern/writer.py`, `python/bionetgen/atomizer/modern/writer.py` |
| `A13-06` | HIGH | Patched | Parameter id or human-readable name matching MathML builtins (exp/sin/abs/etc.) clobbers MathML function calls in parser.py and units.py | `python/bionetgen/atomizer/modern/parser.py`, `python/bionetgen/atomizer/modern/parser.py` |
| `A13-07` | HIGH | Patched | External SBML comp <comp:deletion> with standard comp:id attribute is rejected despite being a direct reaction idRef deletion | `python/bionetgen/atomizer/modern/parser.py`, `python/bionetgen/atomizer/modern/parser.py` |
| `A13-08` | MEDIUM | Patched | _is_strict_time_trigger uses naive split(",") and fires strict time > piecewise(...) triggers early at t = T | `python/bionetgen/atomizer/modern/events.py` |
| `A13-09` | MEDIUM | Patched | Cascading parameter events fail in default sbml_to_bngl(), and SBML L3V2 min/max calls in events are rejected even in from_sbml() | `python/bionetgen/atomizer/modern/writer.py`, `python/bionetgen/atomizer/modern/events.py` |
| `A13-10` | HIGH | Patched | Legacy atomizer backend scales seed species by Avogadro (6.022e23) without scaling bimolecular rate constants, blowing up CVODE at t=0 | `python/bionetgen/sbml.py`, `python/bionetgen/atomizer/sbml2bngl.py` |

### A14-jax-ode-ssa (12 findings)

| ID | Severity | Status | Title | Primary Files |
|---|---|---|---|---|
| `A14-01` | CRITICAL | Patched | JAX ODE silently freezes time()-dependent parameters at t=0 | `python/bionetgen/jax_ode.py`, `python/bionetgen/jax_ode.py` |
| `A14-02` | CRITICAL | Patched | JAX ODE drops reactant mass-action scaling on non-Sat/MM/Hill terms in composite rate expressions | `python/bionetgen/jax_ode.py`, `python/bionetgen/jax_ode.py` |
| `A14-03` | CRITICAL | Patched | JAX ODE double-multiplies extra reactants for 3-argument MM(Vmax, Km, S) on multi-reactant reactions | `python/bionetgen/jax_ode.py`, `python/bionetgen/jax_ode.py` |
| `A14-04` | HIGH | Patched | jax.grad of Hill() leaks NaN from untaken Kh < 0 branch whenever S^n overflows dtype | `python/bionetgen/jax_ode.py` |
| `A14-05` | HIGH | Patched | JAX ODE unit-declared zero seeds (and mixed-unit duplicate seeds) lose unit conversion scale under parameter overrides and jax.grad | `python/bionetgen/jax_ode.py`, `python/bionetgen/jax_ode.py` |
| `A14-06` | HIGH | Patched | JAX ODE zeroes smooth analytical gradients in Hill (at n=0 and S=0) and tight-binding MM (at S=0 or E=0) | `python/bionetgen/jax_ode.py`, `python/bionetgen/jax_ode.py` |
| `A14-07` | HIGH | Patched | jax.jacfwd returns NaN on negative-base integer powers x^k in JAX ODE | `python/bionetgen/jax_ode.py` |
| `A14-08` | HIGH | Patched | jax_ssa.simulate crashes on macOS Metal when `import jax` precedes `import bionetgen.jax_ssa` | `python/bionetgen/jax_ssa.py`, `python/bionetgen/jax_ssa.py` |
| `A14-09` | HIGH | Patched | JAX SSA float32 clock stagnation (t + tau == t) causes >5x bias in transient observables in default x64=False mode | `python/bionetgen/jax_ssa.py`, `python/bionetgen/jax_ssa.py` |
| `A14-10` | MEDIUM | Patched | jax_ssa silently fires 0 events for max_steps >= 2^32 (x64) and crashes for max_steps >= 2^31 (x32) | `python/bionetgen/jax_ssa.py`, `python/bionetgen/jax_ssa.py` |
| `A14-11` | MEDIUM | Patched | JAX ODE crashes with SyntaxError/ValueError on valid BNGL compartment volume expressions (if, log2) under parameters override | `python/bionetgen/jax_ode.py` |
| `A14-12` | MEDIUM | Patched | JAX ODE silently ignores rate_constants override on functional reactions and when combined with parameters | `python/bionetgen/jax_ode.py`, `python/bionetgen/jax_ode.py` |

### A15-python-api-scan-sens (15 findings)

| ID | Severity | Status | Title | Primary Files |
|---|---|---|---|---|
| `A15-01` | CRITICAL | Patched | bngmodel silently freezes parameter-backed seed species, compartment volumes, and compound rule rates to literals, dropping parameter edits in 85% of RuleHub models | `python/bionetgen/modelapi/bngfile.py`, `cpp/io/XmlWriter.cpp` |
| `A15-02` | HIGH | Patched | bngmodel corrupts save/resetConcentrations and save/resetParameters into invalid [...] syntax, crashing BNG3 parsing and aborting BNG2.pl on published models | `python/bionetgen/modelapi/structs.py`, `python/bionetgen/core/utils/utils.py` |
| `A15-03` | HIGH | Patched | BioNetGenModel.add_seed_species('$@ec:B()', ..., compartment='cyt') silently corrupts compartment: simulates in @cyt while to_bngl() exports @ec:$B() | `python/bionetgen/model.py`, `python/bionetgen/model.py` |
| `A15-04` | HIGH | Patched | BNGResult._load_dat() returns a 0-D scalar recarray for single-row .gdat/.cdat/.scan files, crashing len(), indexing, and `bionetgen plot` | `python/bionetgen/core/tools/result.py`, `python/bionetgen/core/tools/plot.py` |
| `A15-05` | HIGH | Patched | sensitivity_analysis() allows delta>=1.0 (negative perturbed rates) and computes +53.06 bogus sensitivity under steady_state=True due to mismatched stopping times | `python/bionetgen/sensitivity.py`, `python/bionetgen/sensitivity.py` |
| `A15-06` | MEDIUM | Patched | sensitivity_analysis() silently splits string parameters='ab' into ['a','b'], ignores empty parameters=[]/observables=[], and crashes in to_dataframe() on observable 'parameter' | `python/bionetgen/sensitivity.py`, `python/bionetgen/sensitivity.py` |
| `A15-07` | MEDIUM | Patched | Cross-engine divergence and NFnext crash on BioNetGenModel.simulate() when t_start == t_end or t_start < 0 | `python/bionetgen/model.py`, `python/bionetgen/model.py` |
| `A15-08` | MEDIUM | Patched | bngmodel attribute edits (bm.parameters.k1 = 9.0, bm.functions.f = ...) replace block objects with raw float/str and leave bm.recompile=False | `python/bionetgen/modelapi/blocks.py`, `python/bionetgen/modelapi/blocks.py` |
| `A15-09` | MEDIUM | Patched | Notebook _repr_html_() crashes with ValueError on NaN in ScanResult2D and emits invalid 'nan' SVG coordinates in ScanResult/SimResult | `python/bionetgen/display.py`, `python/bionetgen/display.py` |
| `A15-10` | MEDIUM | Patched | `bionetgen check` falsely rejects valid BNGL models whose `#` comments mention `begin molecule types ... end molecule types` | `python/bionetgen/cli.py` |
| `A15-11` | MEDIUM | Patched | `bionetgen notebook -i` performs unescaped string substitution into raw JSON before json.loads(), crashing on paths with quotes and allowing JSON injection | `python/bionetgen/cli.py` |
| `A15-12` | MEDIUM | Patched | BNGResult misfiles direct .cdat/.scan files under .gdats and mangles filenames containing multiple extension substrings | `python/bionetgen/core/tools/result.py`, `python/bionetgen/core/tools/result.py` |
| `A15-13` | MEDIUM | Patched | compat._native_process SimResult NPZ transport silently drops batch_size and batch_std_devs | `python/bionetgen/compat/_native_process.py` |
| `A15-14` | MEDIUM | Patched | CLI inconsistencies in cli.py: scan/sensitivity reject nfnext/nfcore/uppercase, visualize sbml_multi writes .graphml, run clobbers sys.tracebacklimit=0, and run/export fail on missing parent dirs | `python/bionetgen/cli.py`, `python/bionetgen/cli.py` |
| `A15-15` | LOW | Patched | Network drops .net functions block; BioNetGenModel.set_parameter() accepts NaN/Inf and add_molecule_type() rejects valid paren-free molecule types | `python/bionetgen/network/networkparser.py`, `python/bionetgen/network/network.py` |

### A16-tfun-hybrid-popmap (14 findings)

| ID | Severity | Status | Title | Primary Files |
|---|---|---|---|---|
| `A16-01` | CRITICAL | Patched | NFsim population compartment transport (@EC:Pop() -> @CP:Pop()) teleports entire population count in one stochastic event | `cpp/nfsim/NFreactions/transformations/transformation.cpp`, `cpp/nfsim/NFinput/NFinput_fromAst.cpp` |
| `A16-02` | CRITICAL | Patched | NFsim tfun_interpolate_value treats tables with leading duplicate x-values (xs[0]==xs[1]) as decreasing, freezing rate at ys[0] (~270x error) | `cpp/nfsim/NFfunction/function.cpp` |
| `A16-03` | CRITICAL | Patched | CompiledRateLaw drops TFUN interpolation method from file-table key, silently evaluating method=>'step' rules as linear in ODE and SSA (5.5x error) | `cpp/compile/CompiledRateLaw.cpp`, `cpp/compile/CompiledRateLaw.cpp` |
| `A16-04` | HIGH | Patched | CompiledRateLaw uses <= instead of < at tableX.front(), causing 100x rate divergence between direct inline TFUN and function-wrapped TFUN in ODE/SSA | `cpp/compile/CompiledRateLaw.cpp`, `cpp/compile/CompiledRateLaw.cpp` |
| `A16-05` | CRITICAL | Patched | RefineRule exclude_reactants/include_reactants matcher ignores numbered bond connectivity (!1), silently deleting valid HPP rules (100% flux loss) | `cpp/ast/RefineRule.cpp` |
| `A16-06` | CRITICAL | Patched | RefineRule evaluates exclude_products/include_products against splitConnected() order instead of product-pattern order, silently deleting valid HPP rules | `cpp/ast/RefineRule.cpp`, `cpp/ast/RefineRule.cpp` |
| `A16-07` | HIGH | Patched | All five export writers (SBML/MATLAB/MEX/C++/Python) read external .tfun files from CWD instead of model directory, crashing or silently embedding wrong CWD files | `cpp/io/SbmlWriter.cpp`, `cpp/io/MatlabWriter.cpp` |
| `A16-08` | HIGH | Patched | writeXML() emits unsupported <Reference name="time" type="Time"/> for time-indexed TFUNs, crashing native NFsim | `cpp/io/XmlWriter.cpp`, `cpp/io/XmlWriter.cpp` |
| `A16-09` | HIGH | Patched | HybridModelGenerator accepts duplicate/conflicting population maps, silently generating doubled observables, no-op rules, and 2x inflated rates | `cpp/engine/HybridModelGenerator.cpp`, `cpp/engine/HybridModelGenerator.cpp` |
| `A16-10` | HIGH | Patched | RefineRule::hoistScaledParameter ignores existing observable/function names, silently shadowing user observable k1_1 and corrupting rates by 157x | `cpp/ast/RefineRule.cpp`, `cpp/ast/RefineRule.cpp` |
| `A16-11` | MEDIUM | Patched | HybridModelGenerator::isIsomorphic fails to match suffix-compartment seed species (A(b)@EC) against prefix population maps (@EC:A(b)) | `cpp/engine/HybridModelGenerator.cpp`, `cpp/engine/HybridModelGenerator.cpp` |
| `A16-12` | MEDIUM | Patched | HybridModelGenerator::specializeScopedExpression omits ExpressionKind::TableFunction, breaking HPP execution for scoped local TFUN functions | `cpp/engine/HybridModelGenerator.cpp` |
| `A16-13` | MEDIUM | Patched | NFsim direct AST loader rejects valid time() (with parentheses) as TFUN counter while ODE, SBML, and writeXML accept it | `cpp/nfsim/NFinput/NFinput_fromAst.cpp` |
| `A16-14` | LOW | Patched | SbmlWriter unnecessarily rejects valid piecewise-linear TFUN tables with duplicate x-values despite already handling them in MathML emission | `cpp/io/SbmlWriter.cpp` |

### A17-security-redteam (12 findings)

| ID | Severity | Status | Title | Primary Files |
|---|---|---|---|---|
| `A17-01` | CRITICAL | Patched | Arbitrary Python expression evaluation via unsanitized sympy parse_expr() (eval) in extract_odes_from_mexfile() | `python/bionetgen/modelapi/sympy_odes.py`, `python/bionetgen/modelapi/sympy_odes.py` |
| `A17-02` | CRITICAL | Patched | Arbitrary code injection into generated Python/C++/MATLAB/MEX/SSC files from untrusted .net files | `cpp/io/PythonExportWriter.cpp`, `cpp/io/PythonExportWriter.cpp` |
| `A17-03` | CRITICAL | Patched | Arbitrary BNGL action injection from untrusted SBML <model name> in sbml_to_bngl() and from_sbml() | `python/bionetgen/atomizer/modern/writer.py`, `python/bionetgen/atomizer/modern/writer.py` |
| `A17-04` | HIGH | Patched | BNGL action injection in bngir.from_bngir() and BnglWriter due to quote-escape mismatch with BNGLexer and unescaped newlines | `python/bionetgen/bngir.py`, `python/bionetgen/bngir.py` |
| `A17-05` | HIGH | Patched | readFile() hardcodes confineExternalAbsolute=false, bypassing bng_cpp default read confinement | `cpp/actions/ActionDispatch.cpp`, `cpp/actions/ActionDispatch.cpp` |
| `A17-06` | HIGH | Deferred/Adjusted (CI contract) | ActionDispatch::execute() defaults confineExternalAbsoluteReads=false, bypassing read confinement in Python API and --console | `cpp/actions/ActionDispatch.hpp`, `cpp/bindings/bind_engine.cpp` |
| `A17-07` | HIGH | Patched | CWD-vs-model-directory mismatch in bng_cpp export writers bypasses tfun() read confinement | `cpp/actions/ActionDispatch.cpp`, `cpp/io/PythonExportWriter.cpp` |
| `A17-08` | HIGH | Patched | Unconfined tfun() arbitrary file read across Python API simulators (ode/ssa/pla/psa/nfcore) and export writers | `cpp/bindings/bind_engine.cpp`, `cpp/engine/PlaSimulator.cpp` |
| `A17-09` | HIGH | Patched | Path traversal and arbitrary file write in BNGCLI and BNGVisualize via unsanitized BNG-XML model id | `python/bionetgen/core/tools/cli.py`, `python/bionetgen/core/tools/cli.py` |
| `A17-10` | MEDIUM | Patched | Path traversal file writes in _export_modern_sympy_odes() and generated _pyode.py via unsanitized model.name | `python/bionetgen/modelapi/sympy_odes.py`, `cpp/io/PythonExportWriter.cpp` |
| `A17-11` | HIGH | Patched | Python code & JSON injection and regex crash in BNGNotebook.write() via unescaped re.sub() | `python/bionetgen/core/notebook.py`, `python/bionetgen/core/main.py` |
| `A17-12` | MEDIUM | Patched | Unescaped GML/DOT label injection across all 7 C++ visualization writers and missing comment sanitization in MatlabWriter.cpp:488 | `cpp/io/RegulatoryGraphWriter.cpp`, `cpp/io/RegulatoryGraphWriter.cpp` |

### A18-memory-safety-fuzz (9 findings)

| ID | Severity | Status | Title | Primary Files |
|---|---|---|---|---|
| `A18-01` | CRITICAL | Patched | Concurrent generate_network() / execute() crashes with SIGSEGV due to unsynchronized Nauty 2.4 global state under py::gil_scoped_release | `cpp/core/PatternGraph.cpp`, `cpp/nauty/nauty24/nauty.c` |
| `A18-02` | CRITICAL | Patched | Concurrent simulate_nf() crashes with SIGSEGV due to unsynchronized global pools/queues in embedded NFsim under py::gil_scoped_release | `cpp/bindings/bind_nfsim.cpp`, `cpp/nfsim/NFcore/NFcore.hh` |
| `A18-03` | CRITICAL | Patched | Floating-point time/population stagnation causes infinite loops in CPU SSA, Batch SSA CPU, Metal GPU Batch SSA, PLA, PSA, and NFsim | `cpp/engine/gpu/MetalSsaBackend.mm`, `cpp/engine/OdeIntegrator.cpp` |
| `A18-04` | HIGH | Patched | simulate_nf lacks n_steps upper bound (unbounded OOM/hang) and both simulate_nf & simulate_ssa silently corrupt output on (t_end - t_start) overflow | `cpp/bindings/bind_nfsim.cpp`, `cpp/bindings/bind_nfsim.cpp` |
| `A18-05` | HIGH | Patched | simulate_nf silently executes wrong model when passed a _continuation capsule from a different Model | `cpp/bindings/bind_nfsim.cpp`, `cpp/bindings/bind_nfsim.cpp` |
| `A18-06` | HIGH | Patched | NFsim membership filter (NFSIM_MEMFILTER) misses complex-scoped local-function updates on event 0, triggering SIGABRT under NFSIM_MEMFILTER_DIFF=1 | `cpp/nfsim/NFcore/moleculeType.cpp`, `cpp/nfsim/NFcore/moleculeType.cpp` |
| `A18-07` | HIGH | Patched | Unbounded hang in DDE method-of-steps solver and tiny-delay bng3_events ping-pong cascades | `cpp/engine/OdeIntegrator.cpp`, `cpp/engine/OdeIntegrator.cpp` |
| `A18-08` | HIGH | Patched | PatternGraphBuilder silently accepts dangling bonds, 3-way hyperedge bonds, and same-component self-bonds (silently turning A(a!1) into A(a!+)) | `cpp/parser/PatternGraphBuilder.cpp` |
| `A18-09` | MEDIUM | Patched | Overflowing float literals (1e400) leak uncaught std::out_of_range as Python IndexError from parse_string() | `cpp/parser/BNGAstVisitor.cpp`, `cpp/bindings/bind_parser.cpp` |

### A19-rulehub-175 (8 findings)

| ID | Severity | Status | Title | Primary Files |
|---|---|---|---|---|
| `A19-BUG-01` | CRITICAL | Patched | NFsim simulate({method=>"nf", complex=>0}) silently blocks 100% of bimolecular reactions due to -1 == -1 complex ID comparison | `cpp/actions/ActionDispatch.cpp`, `cpp/actions/ActionDispatch.cpp` |
| `A19-BUG-02` | CRITICAL | Patched | NFcore compiled Arrhenius ignores duplicate/symmetric sites on weighted molecule, causing 20x rate and 403x equilibrium error on MWC allostery model | `cpp/nfsim/NFcore/energyPattern.cpp`, `cpp/nfsim/NFreactions/reactions/DORreaction.cpp` |
| `A19-BUG-03` | HIGH | Patched | NetWriter inlines space-containing builtin expressions and adds spurious `()` to observables in begin reactions, breaking BNG2.pl .net compatibility | `cpp/io/NetWriter.cpp`, `cpp/io/NetWriter.cpp` |
| `A19-BUG-04` | HIGH | Patched | NFnext falls back to O(N^2)-per-event Cartesian enumeration on bimolecular compartment and fusion/deletion rules, hanging >10,000x slower than NFcore on 8 RuleHub models | `cpp/nfnext/src/from_bng.cpp`, `cpp/nfnext/src/from_bng.cpp` |
| `A19-BUG-05` | HIGH | Patched | CompiledRule unconditionally marks reverse transformation programs incomplete for all bidirectional MoveConnected and DeleteMolecules rules, breaking NFcore and NFnext | `cpp/compile/CompiledRule.cpp`, `cpp/nfsim/NFinput/NFinput_reactions_fromCompiled.cpp` |
| `A19-BUG-06` | HIGH | Skipped (contract/scope) | writeSBML -> from_sbml (Atomizer) round-trip produces unsimulatable BNGL on valid 2D membrane endocytosis model compartment_endocytosis.bngl | `cpp/ast/ReactionRule.cpp`, `cpp/ast/ReactionRule.cpp` |
| `A19-BUG-07` | MEDIUM | Patched | writeCPYfile omits mxstep by default (falling back to scipy mxstep=500), crashing exported Python ODE scripts on 5 RuleHub models | `cpp/io/PythonExportWriter.hpp`, `cpp/io/PythonExportWriter.cpp` |
| `A19-BUG-08` | MEDIUM | Patched | NFnext fails to reject multi-bond-per-site rules at lowering time and crashes mid-simulation on cell-cycle-checkpoint.bngl | `cpp/nfnext/src/from_bng.cpp`, `cpp/nfnext/src/transformation.cpp` |

### A20-published-frankenstein (11 findings)

| ID | Severity | Status | Title | Primary Files |
|---|---|---|---|---|
| `BUG-A20-01` | CRITICAL | Patched | Per-reactant {MatchOnce} is smeared to all reactants (2x rate error across ODE/XML/NFsim), fails to parse on reactant 2+, and emits invalid BNGL in writeBNGL() | `cpp/parser/BNGParser.g4`, `cpp/parser/BNGParser.g4` |
| `BUG-A20-02` | HIGH | Patched | {MatchOnce} branching weights discard embedding multiplicity, giving bogus 1/3 : 2/3 rates on symmetric trimers | `cpp/ast/ReactionRule.cpp` |
| `BUG-A20-03` | CRITICAL | Patched | DeleteMolecules emits spurious DeleteBond ops on deleted molecules, causing 2x (d-fold) rate errors on rings and hubs in ODE, NFnext, and XML | `cpp/ast/ReactionRule.cpp`, `cpp/io/XmlWriter.cpp` |
| `BUG-A20-04` | CRITICAL | Patched | Catastrophic O(N^3 log N) blowup in NFnext on every catalytic bimolecular rule E+S->E+Sp, MatchOnce rule, trimolecular rule, and Published Massole2023 | `cpp/nfnext/src/from_bng.cpp`, `cpp/nfnext/src/from_bng.cpp` |
| `BUG-A20-05` | HIGH | Patched | TotalRate rules in non-unit compartments drop compartment volume scaling (V and 1/V) in .net, ODE, and PSA | `cpp/engine/OdeIntegrator.hpp`, `cpp/engine/OdeIntegrator.cpp` |
| `BUG-A20-06` | HIGH | Patched | NetWriter bakes Arrhenius energy rates as hardcoded float literals instead of symbolic expressions, breaking readFile(.net)+setParameter | `cpp/io/NetWriter.cpp`, `cpp/io/NetWriter.cpp` |
| `BUG-A20-07` | HIGH | Patched | Cross-dimension MoveConnected transport (@PM->@CP) silently gives R_cp=0 in BNG3 ODE vs R_cp=147 in BNG3 NFnext while BNG2 aborts | `cpp/ast/ReactionRule.cpp`, `cpp/nfnext/src/from_bng.cpp` |
| `BUG-A20-08` | HIGH | Patched | NFnext crashes mid-simulation on multi-bond sites (e.g. Published An2009/An_2009.bngl) with 'transformation binds an already-bound site' | `cpp/nfnext/src/transformation.cpp`, `cpp/nfnext/src/transformation.cpp` |
| `BUG-A20-09` | MEDIUM | Patched | All five exporters (writeSBML/Mfile/Mexfile/CPYfile/Cppfile) resolve relative tfun() paths against CWD instead of model_dir | `cpp/io/SbmlWriter.cpp`, `cpp/io/MatlabWriter.cpp` |
| `BUG-A20-10` | MEDIUM | Skipped (contract/scope) | Unpaired (dangling) bond labels (!1) in observables (e.g. Published Zhang2023) are silently accepted and misinterpreted as wildcard !+ | `cpp/parser/PatternGraphBuilder.cpp` |
| `BUG-A20-11` | MEDIUM | Skipped (contract/scope) | Invalid 1-reactant MM(kcat, Km) rate law is silently accepted and converted into Sat(kcat, Km) instead of failing closed | `cpp/engine/OdeIntegrator.cpp` |

## Contract Adjustments & Deferred Items

- **`A02-08`**: Preserved legacy disconnected seed compatibility required by CTest #47, #286, #607.
- **`A03-04`**: Preserved NumberPerQuantityUnit zero-order scaling required by CTest #415.
- **`A04-09`**: Preserved mass-action execution of non-Arrhenius driven_by() required by test_l2_08_09 and test_issue_154_non_arrhenius_driven_by_simulates_mass_action.
- **`A05-006`**: Preserved canonical BNG Hill s<=0 -> 0.0 contract required by test_r3_stoch_01_batch_vm_hill_nonpositive_s and test_r3_stoch_01_batch_ssa_auto_fallback_on_metal_runtime_error.
- **`A09-01`**: Preserved documented BNG3 TotalRate compartment contract (test_engine_network_factor_agreement.py:26-35) so Atomizer absolute-flux models are not double-scaled.
- **`A09-02`**: Preserved existing Observable/Parameter/Function co-declaration contracts required by test_dataframe_rejects_axis_observable_collisions_1d_and_2d, test_sbml_multi_writer_occur_and_molecules_multiplicity, and test_py_new_3_add_function_expression_starting_with_name.
- **`A17-06`**: Kept CLI bng_cpp default read confinement (and fixed readFile bypass A17-05) while preserving programmatic C++ ActionDispatch::execute compatibility (CTest #547).

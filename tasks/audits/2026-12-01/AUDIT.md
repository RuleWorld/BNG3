# BNG3 Adversarial Bug Audit — 1 December 2026

- **Audited Commit**: [`58422c13319f971ff6dac40945300d1a7ac737e1`](https://github.com/RuleWorld/BNG3/commit/58422c13319f971ff6dac40945300d1a7ac737e1) (`origin/main`, immediately following PR #1076)
- **Methodology**: Single-round, 8-way parallel adversarial audit spanning all C++ and Python subsystems, followed by deduplication and independent coordinator re-verification of all 19 Critical findings.
- **Verification Environment**: macOS arm64 (Apple M5 Pro with live Metal GPU), Python 3.14, native `_bionetgen_cpp` & `bng_cpp` compiled from audited HEAD, independent oracles: `roadrunner 2.10.0`, `libsbml 5.21.1`, `scipy 1.18.0`, `jax 0.11.2`, Perl BNG2 (`legacy/perl/BNG2.pl`), and exact analytic CME/ODE solutions. All reproducers run in isolated temporary directories.

## Executive Summary

| Subsystem | Critical | High | Medium | Low | Total |
|---|---:|---:|---:|---:|---:|
| 1. Parser, AST, Pattern Matching, Core Graph & Units | 2 | 6 | 2 | 0 | **10** |
| 2. Compiler, Rate Laws, Energy BNG, NetGen & HPP | 2 | 5 | 2 | 0 | **9** |
| 3. Deterministic Solvers (ODE/DAE), Events, Delays, Actions & CLI | 2 | 5 | 2 | 1 | **10** |
| 4. Stochastic Solvers (SSA, BatchSSA, PLA, PSA) & GPU Backends | 2 | 4 | 3 | 0 | **9** |
| 5. Embedded NFsim (`NFcore`) & `NFnext` | 4 | 6 | 0 | 0 | **10** |
| 6. C++ I/O Writers/Readers & pybind11 Bindings | 1 | 7 | 1 | 0 | **9** |
| 7. SBML Atomizer (`python/bionetgen/atomizer/`) | 4 | 4 | 2 | 0 | **10** |
| 8. Python API, JAX Backends, BNGIR, Compat, ModelAPI & CLI | 2 | 4 | 4 | 0 | **10** |
| **Total (Deduplicated)** | **19** | **41** | **16** | **1** | **77** |

- **76 / 77** findings are **empirically reproduced** against the live build and independent oracles; **1 / 77** (`F19`, C++-internal `evaluateRateString`) is **code-verified**.
- One overlapping finding (`UnitAnalysis` ignoring `TotalRate`, independently caught in both Parser/Units and Compiler/NetGen slices) was merged into `F08`.

## Index of All Findings

| ID | Severity | Status | Subsystem | Summary | Primary Location |
|---|---|---|---|---|---|
| `F01` | Critical | Reproduced | Parser/Core | `BondState::operator==` wildcard mutates `!?` bonds into `!+` in `Node::get_BNG2_string()` | `cpp/core/Node.cpp:298-327` |
| `F02` | Critical | Reproduced | Parser/Core | `Node::less` violates strict weak ordering on concrete vs `?` states (C++ UB & broken canonicalization) | `cpp/core/Node.cpp:165-178` |
| `F03` | High | Reproduced | Parser/Core | Scoped local functions ignore species-level prefix compartments (`@COMP:`) on observables | `cpp/core/PatternMatching.cpp:159-175` |
| `F04` | High | Reproduced | Parser/AST | `Expression::getDependencies()` omits `"t"`, breaking event propagation and delay validation when parameter is named `t` | `cpp/ast/Expression.cpp:1108-1118` |
| `F05` | High | Reproduced | Parser/AST | `{MatchOnce}` parsed as whole-rule modifier instead of per-pattern attribute | `cpp/parser/BNGParser.g4:239-256` |
| `F06` | High | Reproduced | AST/Refine | `RefineRule.cpp` filter matcher ignores bond connectivity in `exclude_reactants`/`include_reactants` | `cpp/ast/RefineRule.cpp:1828-1932` |
| `F07` | High | Reproduced | Parser | `visitCompartment_def` mis-indexes `ctx->STRING()` on labeled compartments | `cpp/parser/BNGAstVisitor.cpp:2893-2901` |
| `F08` | High | Reproduced | Units | `UnitAnalysis.cpp` omits `&&`/`||`/`^^` (strict-mode bypass) and ignores `TotalRate` | `cpp/compile/UnitAnalysis.cpp:167-225,387-494` |
| `F09` | Medium | Reproduced | Units | `UnitAnalysis.cpp` hardcodes `second` for `time` and rejects `2^0.5` on dimensionless base | `cpp/compile/UnitAnalysis.cpp:362-365,468-485` |
| `F10` | Medium | Reproduced | Parser | Parser parity gaps: 1-rate `<->` duplicates rate; `A(b)==1` syntax error; param `species` breaks lowercase `species` obs | `cpp/parser/BNGAstVisitor.cpp:762,3129` |
| `F11` | Critical | Reproduced | Energy/NetGen | Bidirectional rule with two identical `Arrhenius` rates violates detailed balance in Network/ODE/HPP | `cpp/io/NetWriter.cpp:3249-3272` |
| `F12` | Critical | Reproduced | Energy/Compile | Time-dependent parameters in energy/barrier patterns and `Arrhenius` silently folded at `t=0` | `cpp/compile/CompiledModel.cpp:787-865` |
| `F13` | High | Reproduced | NetGen | Product-side molecule-local scope evaluates observable on arbitrary `maps.begin()` embedding | `cpp/engine/NetworkRulePlan.cpp:1512-1524` |
| `F14` | High | Reproduced | HPP | `HybridModelGenerator::isIsomorphic` ignores species compartments, leaving suffix seeds unmapped (`@c1:A(b)@c1`) | `cpp/engine/HybridModelGenerator.cpp:172-218` |
| `F15` | High | Reproduced | HPP | `HybridModelGenerator` skips specializing user local functions on population reactants, crashing NFsim | `cpp/engine/HybridModelGenerator.cpp:923-957` |
| `F16` | High | Reproduced | HPP/Energy | `RefineRule::expandRule` fails to split prefactor-wrapped bidirectional `Arrhenius` rules, halving `K_eq` | `cpp/ast/RefineRule.cpp:607-638` |
| `F17` | High | Reproduced | NetGen | Subsequent `generate_network` actions ignore their own `max_iter`/`max_agg`/`max_stoich` options | `cpp/engine/NetworkGenerator.cpp:25-175` |
| `F18` | Medium | Reproduced | Energy/Compile | Prefactor-wrapped `Arrhenius` rules bypass `CompiledRule` `TotalRate` & second-rate validation guards | `cpp/compile/CompiledRule.cpp:512-538` |
| `F19` | Medium | Code-Verified | Compile | `evaluateRateString` corrupts scientific-notation exponents (`1e-5 * k` → `-5 * k`) | `cpp/compile/CompiledRateLaw.cpp:955-979` |
| `F20` | Critical | Reproduced | Actions | `readFile(skip_actions=>0)` rebuilds `NetworkGenerator` before restoring outer actions, corrupting outer options | `cpp/actions/ActionDispatch.cpp:5586-5601` |
| `F21` | Critical | Reproduced | ODE/Units | `OdeIntegrator::compile()` omits physical-unit `bridgeFactor` on dynamic compartments & delayed reactions (`10^21×` error) | `cpp/engine/OdeIntegrator.cpp:1280-1348` |
| `F22` | High | Reproduced | ODE/Events | `pruneNonPersistentEvents()` wrongly cancels simultaneous `persistent=false` non-affine strict-inequality events | `cpp/engine/OdeIntegrator.cpp:5565-5595` |
| `F23` | High | Reproduced | DAE/Events | `correctAlgebraicState()` tests raw unscaled residual before row-equilibration, breaking small-scaled DAE & cascades | `cpp/engine/OdeIntegrator.cpp:1011-1048` |
| `F24` | High | Reproduced | ODE | Explicit 4-arg `MM(kcat, Km, St, Et)` on 2-reactant rule double-multiplies by enzyme reactant `E` | `cpp/engine/OdeIntegrator.cpp:2482-2490` |
| `F25` | High | Reproduced | DDE | `delay(p, tau)` linearly interpolates coarse snapshots for time-dependent parameter `p` (>16% error at `rtol=1e-12`) | `cpp/engine/OdeIntegrator.cpp:3950-3960,4090` |
| `F26` | High | Reproduced | ODE/Events | Zero-species (`nSpecies_==0`) ODE drops non-affine triggers and `continue=>1` `setParameter` intervention triggers | `cpp/engine/OdeIntegrator.cpp:6477-6657` |
| `F27` | Medium | Reproduced | ODE/IO | `writeOutputFiles()` writes headerless files and drops `t_start` row on `continue=>1` with new `suffix`/`prefix` | `cpp/engine/OdeIntegrator.cpp:7248-7333` |
| `F28` | Medium | Reproduced | CLI/Console | Interactive console (`bng_cpp -i`) bricks permanently after any failed action and drops state between commands | `cpp/console/Console.cpp:183-200` |
| `F29` | Low | Reproduced | CLI | Native CLI silently ignores `--outdir` when combined with `--parallel` | `cpp/main.cpp:202-212` |
| `F30` | Critical | Reproduced | SSA/PSA | Event-free SBML `rateRule` channels bypass `analyzeHybridSsa()` (and ignored by PSA), freezing negative/nonlinear drift | `cpp/engine/OdeIntegrator.cpp:5227-5236` |
| `F31` | Critical | Reproduced | GPU/Metal | `MetalSsaBackend.mm` leaks all `MTLBuffer`s/pipeline/device (~78 MB/call) under Objective-C++ MRR | `cpp/engine/gpu/MetalSsaBackend.mm:611-725,920` |
| `F32` | High | Reproduced | GPU/BatchSSA | `checkedFloat32Constant` allows subnormal float32 constants in functional VM, flushed to `0.0f` on Metal GPU | `cpp/engine/BatchSsa.cpp:193-205` |
| `F33` | High | Reproduced | PSA | `PsaSimulator` ignores `K` and substrate arg on zero-order `Sat(...)` (2× error & accepts invalid 2-arg `Sat`) | `cpp/engine/PsaSimulator.cpp:770-774,1131` |
| `F34` | High | Reproduced | GPU/PSA | `FlattenedReactionNetwork` & `PsaSimulator` round fractional non-participating constant species to integers (~49% error) | `cpp/engine/BatchSsa.cpp:873-877` |
| `F35` | High | Reproduced | PLA/PSA | `PlaSimulator`/`PsaSimulator` skip negative/`NaN` initial validation; PSA fabricates phantom products from `NaN` | `cpp/engine/PsaSimulator.cpp:1094-1108,1467` |
| `F36` | Medium | Reproduced | PSA | `PsaSimulator` emits duplicate non-increasing timestamps when `max_sim_steps` terminates early | `cpp/engine/PsaSimulator.cpp:1673-1700` |
| `F37` | Medium | Reproduced | PSA | `PsaSimulator` rejects prefactor-multiplied `2 * Sat(50, 20)` by skipping `stripTypedRateLawPrefactor()` | `cpp/engine/PsaSimulator.cpp:696-757` |
| `F38` | Medium | Reproduced | BatchSSA | Zero-species `batch_size>0` bypasses `integrateBatchSSA()`; `CpuBatchSsaSimulator` omits `batch_size`/`t_end` validation | `cpp/engine/OdeIntegrator.cpp:6477; BatchSsa.cpp:1053` |
| `F39` | Critical | Reproduced | NFcore | `BasicRxnClass::remove`/`DORRxnClass::remove` remove only 1 of N `MappingSet`s → dangling pointers & infinite phantom firings | `cpp/nfsim/NFreactions/reactions/reaction.cpp:1005` |
| `F40` | Critical | Reproduced | NFcore | `TemplateMolecule::compare` clears `isMatchedTo` mid-match on `connectedTo` (`if (head)` vs `if (isRealHead)`) | `cpp/nfsim/NFcore/templateMolecule.cpp:1913,1993` |
| `F41` | High | Reproduced | NFcore | `perComplexRateFactorSum` collapses molecule-scoped pure catalysts to 1 arbitrary match per complex (`0` vs `500`) | `cpp/nfsim/NFcore/reactionClass.cpp:283-290` |
| `F42` | High | Reproduced | NFcore | Bimolecular binding omits species-level compartment check, illegally fusing two distinct 2D membranes | `cpp/nfsim/NFreactions/transformations/transformationSet.cpp:1830` |
| `F43` | High | Reproduced | NFcore | Elementary zero-order `TotalRate` synthesis rules still receive compartment volume scaling (`V`-fold error) | `cpp/nfsim/NFinput/NFinput_reactions_fromCompiled.cpp:4062` |
| `F44` | Critical | Reproduced | NFnext | `modelCanFormCycle` misses multi-bond ring creation across `DifferentComplex` reactants, bypassing `+` unbinding checks | `cpp/nfnext/src/from_bng.cpp:5469-5499` |
| `F45` | Critical | Reproduced | NFnext | `violatesTransportHierarchy` falsely rejects valid 3D→3D transmembrane transport & accepts illegal 2D→3D direct EC–CP bonds | `cpp/nfnext/src/from_bng.cpp:5437-5465` |
| `F46` | High | Reproduced | NFnext | `evaluateObservableLocally` checks membership anywhere instead of root-matched embeddings (2× double-count & wrong values) | `cpp/nfnext/src/from_bng.cpp:4798-4837` |
| `F47` | High | Reproduced | NFnext | `populationCombinationFactor` unconditionally divides by `stoich!` (`k!`-fold error on asymmetric population rules) | `cpp/nfnext/src/from_bng.cpp:4971-4989` |
| `F48` | High | Reproduced | NFnext | Species-scoped (`%x::`) pure-context catalyst rules skip `reactantMatchOnce` (`m`-fold over-counting) | `cpp/nfnext/src/from_bng.cpp:2072-2081` |
| `F49` | Critical | Reproduced | IO/SBML | `SbmlReader` drops parens on `<times/>` & unary `<minus/>` (`1/(k1*k2)` → `(1/k1)*k2`, 25× error) | `cpp/io/SbmlReader.cpp:455-467` |
| `F50` | High | Reproduced | IO/SBML | `SbmlReader` lowers n-ary `<lt/>`/`<leq/>`/`<gt/>`/`<geq/>`/`<eq/>` to invalid chained binary comparisons | `cpp/io/SbmlReader.cpp:468-476` |
| `F51` | High | Reproduced | IO/SBML | `SbmlReader` clobbers dynamic `<assignmentRule>` compartments with static `t=0` size in kinetic laws | `cpp/io/SbmlReader.cpp:1077-1085,1720` |
| `F52` | High | Reproduced | IO/Net | `NetWriter` annihilates compound rate laws referencing time-dependent parameters to `rateLaw1 = 0` | `cpp/io/NetWriter.cpp:2225-2249` |
| `F53` | High | Reproduced | IO/Bindings | Code exporters (`Python`/`Matlab`/`Cpp`/`Mex`) & `jax_ode_flatten` freeze dynamic compartment volumes at `t=0` | `cpp/io/PythonExportWriter.cpp:574; bind_engine.cpp:713` |
| `F54` | High | Reproduced | IO/SBML | `SbmlWriter` emits invalid `<ci> time </ci>` instead of `<csymbol>` when reaction rate law is bare `time` | `cpp/io/SbmlWriter.cpp:2336-2434` |
| `F55` | High | Reproduced | IO/SBML | `SbmlWriter` observable IDs collide with `default` compartment & `param_*`/`func_*` IDs (RoadRunner hijacks compartment) | `cpp/io/SbmlWriter.cpp:504-584,1548-1588` |
| `F56` | High | Reproduced | IO/SBML-Multi | `SbmlMultiWriter` suffers lexical variable capture when lifting globals in nested parameterized `<functionDefinition>`s | `cpp/io/SbmlMultiWriter.cpp:891-913,945` |
| `F57` | Medium | Reproduced | IO/Export | Code exporters (`Python`/`Cpp`/`Mex`) emit unqualified `factorial()` (Python `NameError` / C++ compile error) | `cpp/io/PythonExportWriter.cpp:242-251` |
| `F58` | Critical | Reproduced | Atomizer | Reversible cross-compartment reactions mis-scale reverse rate by `V_reactant/V_product` & skip multi-comp product guard | `python/bionetgen/atomizer/modern/writer.py:3050,3400,4014` |
| `F59` | Critical | Reproduced | Atomizer | Event lowering unconditionally aliases SBML species/parameter `T` or `t` to simulation `time` | `python/bionetgen/atomizer/modern/events.py:3144,5006` |
| `F60` | Critical | Reproduced | Atomizer | Observable `_amt` name collision makes native events read & mutate wrong species (`S1` vs `S1_amt`) | `python/bionetgen/atomizer/modern/writer.py:6754,11615` |
| `F61` | Critical | Reproduced | Atomizer/API | `from_sbml()` bakes default `t_end=10` into DDE delay folding & pure-time events, corrupting `simulate(t_end > 10)` | `python/bionetgen/sbml.py:82; writer.py:5177; events.py:5074` |
| `F62` | High | Reproduced | Atomizer | `_strip_compartment_rate_factors()` regex-corrupts parenthesized sums & strips multiple compartment factors | `python/bionetgen/atomizer/modern/writer.py:2842-2889` |
| `F63` | High | Reproduced | Atomizer | `affine_trajectory()` silently folds `delay(S1, tau)` to constant for dynamic compartments & nonlinear `algebraicRule` | `python/bionetgen/atomizer/modern/writer.py:4870-4945` |
| `F64` | High | Reproduced | Atomizer | `units.py` omits `standardize_name()` fallback for `initialAssignments` & `eventAssignments` (1000× unit error) | `python/bionetgen/atomizer/modern/units.py:558-571` |
| `F65` | High | Reproduced | Atomizer/Multi | SBML Multi `feature_count_specs` hardcodes `fixed_count` on overlapping `speciesFeature` value sets (halves rate) | `python/bionetgen/atomizer/modern/multi.py:5041-5063` |
| `F66` | Medium | Reproduced | Atomizer | Large-model flat fast path silently zeroes negative `initialAmount` / `initialConcentration` | `python/bionetgen/atomizer/modern/__init__.py:312-348` |
| `F67` | Medium | Reproduced | Atomizer | MathML `arccot(0)` lowered to `atan(1/(0))` and falsely rejected as literal division by zero | `python/bionetgen/atomizer/modern/math_builtins.py:314-319` |
| `F68` | Critical | Reproduced | JAX ODE | `_eval_snapshot_expr_f64` checks wrong operator strings, destroying unit/volume seed scaling under `parameters=` (2000×) | `python/bionetgen/jax_ode.py:125-165,252-280` |
| `F69` | Critical | Reproduced | JAX ODE | Composite rate `k0 + Sat/Hill(...)` drops `mass_action_factors` on `k0`, producing negative concentrations | `python/bionetgen/jax_ode.py:491-581,1445-1480` |
| `F70` | High | Reproduced | Python API | `simulate() -> set_parameter() -> write_sbml/net/matlab/simulate_batch_ssa()` poisons initial state with old final state | `python/bionetgen/model.py:563-579,1385-1403` |
| `F71` | High | Reproduced | BNGIR | `from_bngir(..., native=True)` strips symbolic compartment `volume_expression`, freezing volume across `set_parameter()` | `python/bionetgen/bngir.py:3931-3975` |
| `F72` | High | Reproduced | Python API | `_format_action_bngl` emits unparseable `setVolume("cell", 4.0)`, crashing topology edits & parallel scans | `python/bionetgen/model.py:947-960` |
| `F73` | High | Reproduced | JAX ODE | Unvalidated non-dict `parameters` / `rate_constants` silently corrupt rates via JAX OOB index clamping | `python/bionetgen/jax_ode.py:783,850,1245` |
| `F74` | Medium | Reproduced | JAX ODE | `MM(kcat, Km)` produces `NaN` gradient via `jax.grad` at `Km = 0` despite finite smooth derivative | `python/bionetgen/jax_ode.py:495-497,513-515` |
| `F75` | Medium | Reproduced | Python API | Seed topology edits fail on `@cell:$A()` and suffix `B()@cell` (and `BnglWriter` emits `@cell:B()@cell`) | `python/bionetgen/model.py:705-754` |
| `F76` | Medium | Reproduced | ModelAPI | `BondsXML.resolve_xml` appends `[ibond + 1]` nested list on multi-bond sites → invalid `A(b!1![2])` | `python/bionetgen/modelapi/xmlparsers.py:136-143` |
| `F77` | Medium | Reproduced | Compat/CLI | `nfcore`/`nfnext` rejected by `bionetgen.run` & `bngcli run -i`; single-row `.gdat` crashes `BNGResult` | `python/bionetgen/__init__.py:27; core/tools/result.py:231` |

---

## Section 1: Parser, AST, Pattern Matching, Core Graph & Units

### F01. `BondState::operator==` wildcard semantics silently corrupts `!?` bonds into `!+` during `Node::get_BNG2_string()` serialization
- **Severity**: Critical | **Category**: Semantic Correctness / Silent Data Loss | **Status**: Reproduced
- **Location**: `cpp/core/Node.cpp:298-327` (`BNGcore::Node::get_BNG2_string`), `cpp/core/State.cpp:120-131` (`LabelState::operator==`), `cpp/core/PatternGraph.cpp:921`, `cpp/ast/RefineRule.cpp:1267,1391,1897`
- **Root Cause**: `BondState` inherits `LabelState::operator==`, which treats `"?"` as a wildcard comparing equal to **every** state (`BondState("?") == BOUND_STATE` is `true`). In `Node::get_BNG2_string()`, a `!?` wildcard bond node has `in_degree() == 1 < 2` and satisfies `get_state() == BOUND_STATE`, so it always takes the `!+` branch and makes the `!?` branch at line 323 unreachable dead code. Any pipeline serializing a `PatternGraph` containing `!?` (such as `RefineRule.cpp` / `generate_hybrid_model`) silently mutates `b!?` ("bound or unbound") into `b!+` ("must be bound").
- **Minimal Reproducer**:
```python
import tempfile, os, bionetgen
bngl = """begin model
begin parameters
  k 1.0
end parameters
begin molecule types
  A(b, s~u~p)
  B(a)
end molecule types
begin seed species
  A(b, s~u) 100
  A(b!1, s~u).B(a!1) 100
end seed species
begin observables
  Molecules Ap A(b!?, s~p)
end observables
begin reaction rules
  R1: A(b!?, s~u) -> A(b!?, s~p) k
end reaction rules
begin population maps
  B(a) -> PopB()
end population maps
end model
generate_hybrid_model({overwrite=>1, safe=>1})
"""
with tempfile.TemporaryDirectory() as td:
    p = os.path.join(td, "m.bngl")
    open(p, "w").write(bngl)
    bionetgen.run(p, out=td)
    print(open(os.path.join(td, "m_hpp.bngl")).read())
```
- **Observed vs Expected**: Observed `R1_v1: A%t0(b%t1!+,s%t3~u) -> A%t0(b%t1!+,s%t3~p) k` (`Ap(∞) = 100`). Expected `b!?` preserved (`Ap(∞) = 200`).
- **Suggested Fix Direction**: Check `get_state().is_wildcard()` (or exact equality helper distinct from wildcard-matching `operator==`) before comparing against `BOUND_STATE`/`UNBOUND_STATE` across `Node.cpp`, `PatternGraph.cpp:921`, and `RefineRule.cpp`.

### F02. `Node::less` and `Node::get_BNG2_string` comparator violate strict weak ordering on patterns mixing concrete and wildcard (`?`) states (C++ UB & broken canonicalization)
- **Severity**: Critical | **Category**: Crash/UB/Memory / Semantic Correctness | **Status**: Reproduced
- **Location**: `cpp/core/Node.cpp:165-178` (`Node::less`), `cpp/core/Node.cpp:364-365`, `cpp/core/PatternGraph.cpp:656, 698-704` (`find_canonical_order`)
- **Root Cause**: Both `Node::less` and the `std::sort` lambda in `Node::get_BNG2_string` guard `state.less(...)` with `if (a->get_state() == b->get_state())`. Because `LabelState::operator==` returns `true` whenever either state is `"?"`, concrete states `"a"` and `"c"` are both equivalent to `"?"`, yet `"a" < "c"` — violating transitivity of equivalence (strict weak ordering precondition of `std::sort`/`std::stable_sort`, C++ UB). In `find_canonical_order`, `Node::less(prev_node, curr_node)` also returns `false` between concrete and wildcard nodes, placing them in the same Nauty color cell and breaking canonicalization.
- **Minimal Reproducer**:
```python
import tempfile, os, bionetgen
bngl = """begin model
begin parameters
  k 1.0
end parameters
begin molecule types
  A(b~a~b~c,b~a~b~c,b~a~b~c)
  D()
end molecule types
begin seed species
  A(b~a,b~b,b~c) 10
  D() 10
end seed species
begin reaction rules
  R1: A(b~c,b~?,b~a) -> A(b~c,b~?,b~b) k
  R2: A(b~a,b~?,b~c) -> A(b~b,b~?,b~c) k
  R3: A(b~?,b~c,b~a) -> A(b~?,b~c,b~b) k
end reaction rules
begin population maps
  D() -> PopD()
end population maps
end model
generate_hybrid_model({overwrite=>1, safe=>1})
"""
with tempfile.TemporaryDirectory() as td:
    p = os.path.join(td, "m.bngl")
    open(p, "w").write(bngl)
    bionetgen.run(p, out=td)
    print(open(os.path.join(td, "m_hpp.bngl")).read())
```
- **Observed vs Expected**: Three isomorphic reactant patterns produce three distinct "canonical" orderings (`~c,~?,~a`, `~a,~?,~c`, `~?,~a,~c`). Expected identical canonical ordering and distinct Nauty color cells for `~?`, `~a`, and `~c`.
- **Suggested Fix Direction**: Compare directly via `if (s1.less(s2)) return true; if (s2.less(s1)) return false;` instead of calling wildcard-matching `operator==`.

### F03. Scoped local functions silently ignore species-level prefix compartments (`@COMP:`) on observables
- **Severity**: High | **Category**: Semantic Correctness | **Status**: Reproduced
- **Location**: `cpp/core/PatternMatching.cpp:159-175`, `cpp/engine/NetworkRulePlan.cpp:199-218` (`evaluateRuntimeObservableCount`)
- **Root Cause**: `countPatternMatchesForScopedMolecule` discards `species.getCompartment()` and delegates directly to the raw `PatternGraph` overload without checking `patternSpecies.isCompartmentPrefix()`. Because `PatternGraphBuilder.cpp:125-128` intentionally does not copy species-level prefix compartments onto molecule nodes, local functions evaluating `@PM:B()(x)` match species in **all** compartments.
- **Minimal Reproducer**:
```python
import tempfile, os, math, bionetgen
bngl = """begin model
begin compartments
  EC 3 10
  PM 2 1 EC
  CP 3 10 PM
end compartments
begin molecule types
  A(b, s~u~p)
  B(a)
end molecule types
begin seed species
  @PM:A(b!1, s~u).B(a!1)@CP 10
  @EC:A(b!1, s~u).B(a!1)@EC 10
end seed species
begin observables
  Molecules B_in_PM @PM:B()
  Molecules Ap A(s~p)
end observables
begin functions
  rate_pm(x) = B_in_PM(x)
end functions
begin reaction rules
  %x::A(s~u) -> %x::A(s~p) rate_pm(x)
end reaction rules
end model
generate_network({overwrite=>1})
simulate({method=>"ode", t_end=>1, n_steps=>1})
"""
with tempfile.TemporaryDirectory() as td:
    p = os.path.join(td, "m.bngl")
    open(p, "w").write(bngl)
    res = bionetgen.run(p, out=td)
    print("Observed Ap(1):", res[0][-1][2], "Expected:", 10*(1 - math.exp(-1)))
```
- **Observed vs Expected**: Observed `Ap(1) = 12.6424` (2× too large; `@EC` species also got `rate_pm(x) = 1`). Expected `6.3212`.
- **Suggested Fix Direction**: Pass the candidate species' compartment (or `ast::SpeciesGraph`) into `evaluateRuntimeObservableCount` and check `pattern.isCompartmentPrefix() && species.getCompartment() != pattern.getCompartment()`.

### F04. `Expression::getDependencies()` unconditionally omits `"t"`, silently dropping event propagation and time-dependent delay checks when a user parameter is named `t`
- **Severity**: High | **Category**: Semantic Correctness | **Status**: Reproduced
- **Location**: `cpp/ast/Expression.cpp:1108-1118` (`Expression::getDependencies`), consumers at `cpp/engine/OdeIntegrator.cpp:472`, `cpp/parser/BNGAstVisitor.cpp:3153,3185`
- **Root Cause**: `Expression::getDependencies()` strips both `"time"` and `"t"`, even though BNG3 explicitly allows user parameters named `t`. Thus `OdeIntegrator::eventDependentParameterNames_` never propagates an event modifying parameter `t` to dependent parameter `k = 2.0 * t`, and `BNGAstVisitor` fails to detect time-dependent `delay=t` when `t = time + 1.0`.
- **Minimal Reproducer**:
```python
import tempfile, os, bionetgen
for var in ["t", "u"]:
    bngl = f"""begin model
begin parameters
  {var} 0.0
  k 2.0 * {var}
end parameters
begin molecule types
  A()
  B()
end molecule types
begin seed species
  A() 10
end seed species
begin observables
  Molecules Aobs A()
  Molecules Bobs B()
end observables
begin reaction rules
  A() -> B() k
end reaction rules
begin bng3_events version 1
  event "e1"
    trigger: time >= 1.0
    initial_value: true
    persistent: true
    use_values_from_trigger_time: true
    assignment: {var} = 5.0
  end event
end bng3_events
end model
simulate({{method=>"ode", t_end=>2, n_steps=>2}})
"""
    with tempfile.TemporaryDirectory() as td:
        p = os.path.join(td, "m.bngl")
        open(p, "w").write(bngl)
        print(var, bionetgen.run(p, out=td)[0][-1])
```
- **Observed vs Expected**: Observed `param=t`: `(2.0, 10.0, 0.0)` (zero reaction). Expected `(2.0, 0.000454, 9.999546)` matching `param=u`; also `delay=t` with `t = time + 1.0` should be rejected instead of silently freezing at `1.0`.
- **Suggested Fix Direction**: Do not strip `"t"` inside context-free `Expression::getDependencies()`; let callers check `parameters.contains("t")` where needed.

### F05. `{MatchOnce}` is parsed as a whole-rule modifier rather than a per-pattern attribute, halving rates on multi-reactant rules and rejecting valid BNG2 syntax
- **Severity**: High | **Category**: Semantic Correctness / Parser | **Status**: Reproduced
- **Location**: `cpp/parser/BNGParser.g4:239-243, 252-256`, `cpp/parser/BNGAstVisitor.cpp:3113-3120`, `cpp/ast/ReactionRule.cpp`
- **Root Cause**: `BNGParser.g4:254` only accepts `{MatchOnce}` once before the entire `reactant_patterns` list and stores it as a rule-wide modifier. Consequently `{MatchOnce}A(b) + B(a)` suppresses multiplicity on **both** `A(b)` and `B(a)`, while `A(b) + {MatchOnce}B(a)` and `Molecules M_once {MatchOnce}A(b)` fail to parse.
- **Minimal Reproducer**:
```python
import tempfile, os, subprocess, bionetgen
bngl = """begin model
begin parameters
  k 1.0
end parameters
begin molecule types
  A(b,b)
  B(a,a)
end molecule types
begin seed species
  A(b,b) 10
  B(a,a) 10
end seed species
begin reaction rules
  R1: {MatchOnce}A(b) + B(a) -> A(b!1).B(a!1) k
end reaction rules
end model
generate_network({overwrite=>1, max_iter=>1})
"""
with tempfile.TemporaryDirectory() as td:
    p = os.path.join(td, "m.bngl"); open(p, "w").write(bngl)
    bionetgen.run(p, out=td)
    print(open(os.path.join(td, "m.net")).read().split("begin reactions")[1].split("end reactions")[0].strip())
```
- **Observed vs Expected**: Observed BNG3 emits `1 1,2 3 k #R1` (factor 1). Expected (Perl BNG2): `1 1,2 3 2*k #R1` (factor 2), and `A(b) + {MatchOnce}B(a)` / `Molecules M_once {MatchOnce}A(b)` parse cleanly.
- **Suggested Fix Direction**: Attach optional `{MatchOnce}` per `species_def` in `BNGParser.g4`, store `matchOnce_` on `ast::SpeciesGraph`, and honor it per-pattern during rule matching and observable projection.

### F06. `RefineRule.cpp`'s hand-rolled filter matcher ignores bond connectivity in `exclude_reactants`/`include_reactants`, silently deleting valid population rules in `generate_hybrid_model`
- **Severity**: High | **Category**: Semantic Correctness / Silent Data Loss | **Status**: Reproduced
- **Location**: `cpp/ast/RefineRule.cpp:1828-1932` (`molSpecMatchesNode` in `restrictRule`)
- **Root Cause**: `RefineRule.cpp` evaluates `include_reactants`/`exclude_reactants`/`include_products`/`exclude_products` via an ad-hoc string splitter rather than subgraph isomorphism. At lines 1905–1907, for an explicit bond index (`A(b!1).B(a!1)`), it only checks `boundCount > 0` on `A(b)` and `B(a)` independently without checking whether they are bonded to each other.
- **Minimal Reproducer**:
```python
import tempfile, os, bionetgen
bngl = """begin model
begin parameters
  k 1.0
end parameters
begin molecule types
  A(b,s~u~p)
  B(a)
  C(a,d)
end molecule types
begin seed species
  A(b!1,s~u).C(a!1,d!2).B(a!2) 10
end seed species
begin reaction rules
  R1: A(s~u) -> A(s~p) k exclude_reactants(1,A(b!1).B(a!1))
end reaction rules
begin population maps
  A(b!1,s~u).C(a!1,d!2).B(a!2) -> PopACB() k
end population maps
end model
generate_hybrid_model({overwrite=>1, safe=>1})
"""
with tempfile.TemporaryDirectory() as td:
    p = os.path.join(td, "m.bngl"); open(p, "w").write(bngl)
    bionetgen.run(p, out=td)
    print(open(os.path.join(td, "m_hpp.bngl")).read().split("begin reaction rules")[1].split("end reaction rules")[0])
```
- **Observed vs Expected**: Observed `PopACB() -> ...` is completely deleted (`Ap(t) = 0` forever). Expected (Perl BNG2 & normal network gen): emits `R1_v2: PopACB() -> A(b!1,s~p).B(a!2).C(a!1,d!2) k`.
- **Suggested Fix Direction**: Replace `molSpecMatchesNode` with parsed `SpeciesGraph` + `bng::core::patternMatchesSpecies(...)`.

### F07. `BNGAstVisitor::visitCompartment_def` mis-indexes `ctx->STRING()` on labeled compartments, corrupting compartment names and parents
- **Severity**: High | **Category**: Parser / Silent Data Loss | **Status**: Reproduced
- **Location**: `cpp/parser/BNGAstVisitor.cpp:2893-2901` vs `cpp/parser/BNGParser.g4:418-420`
- **Root Cause**: `compartment_def : (STRING COLON)? STRING INT expression STRING?;` has an optional `(STRING COLON)` label prefix, but `visitCompartment_def` never checks `ctx->COLON() != nullptr`, indexing `names.front()` as the compartment name and `names.back()` as the parent. Thus `c1: EC 3 100` parses as compartment `c1` with parent `EC`.
- **Minimal Reproducer**:
```python
import bionetgen
m = bionetgen.bngmodel("""begin model
begin compartments
  c1: EC 3 100
  c2: PM 2 10 EC
end compartments
begin molecule types
  A()
end molecule types
begin seed species
  @EC:A() 10
end seed species
begin reaction rules
  A() -> 0 0
end reaction rules
end model""")
print(m.compartments)
```
- **Observed vs Expected**: Observed `c1 3 100 EC` and `c2 2 10 EC` (compilation fails with unknown compartment `EC`). Expected `EC 3 100` and `PM 2 10 EC`.
- **Suggested Fix Direction**: Offset by `nameIdx = (ctx->COLON() != nullptr) ? 1u : 0u`.

### F08. `UnitAnalysis.cpp` omits logical binary operators (`&&`, `||`, `^^`) — bypassing `units=strict` — and ignores `TotalRate`
- **Severity**: High | **Category**: Semantic Correctness / Unit Analysis | **Status**: Reproduced
- **Location**: `cpp/compile/UnitAnalysis.cpp:167-225` (`Analyzer::run`), `cpp/compile/UnitAnalysis.cpp:387-494` (`Analyzer::binaryUnit`)
- **Root Cause**:
  1. `binaryUnit` lacks branches for `&&`, `||`, `^^` and returns `{unit = nullopt, hasKnownOperand = true, hasUnknownOperand = false}`. Multiplying a boolean condition by an invalid unit — e.g. `k (time > t1 && time < t2) * bogus` (`bogus` in `[metre]`) — silently bypasses both strict-mode completeness and reaction-rate checks, and `if(t1 && c1, k1, k2)` bypasses dimensionless condition checking.
  2. `Analyzer::run` checks every rule rate against `concentration^(1-molecularity)/time` without checking `compile::isTotalRateRule(rule)`. In BNG2/BNG3, elementary `TotalRate` omits compartment volume conversion (`1/V^(n-1)`), so `k` has pure count-basis dimensions `item^(1-n)/time` (or `item/time` for absolute flux). `units=strict` therefore **rejects** valid `item^-1 * s^-1` and **accepts** invalid `L * item^-1 * s^-1` while ODE omits `1/V`.
- **Minimal Reproducer**:
```python
import tempfile, os, bionetgen
bngl_and = """setOption("units", "strict")
begin model
begin parameters
  t1 1 [s]
  t2 5 [s]
  bogus 0.1 [metre]
  k (time > t1 && time < t2) * bogus
end parameters
begin molecule types
  A()
end molecule types
begin seed species
  A() 10 [item]
end seed species
begin reaction rules
  A() -> 0 k
end reaction rules
end model
simulate({method=>"ode", t_end=>1, n_steps=>1})
"""
bngl_tr = lambda u: f"""setOption("units", "strict")
begin model
begin parameters
  V 10.0 [L]
  k 1.0 [{u}]
end parameters
begin compartments
  c 3 V
end compartments
begin molecule types
  A()
  B()
  P()
end molecule types
begin seed species
  @c:A() 10 [item]
  @c:B() 10 [item]
end seed species
begin reaction rules
  R1: @c:A() + @c:B() -> @c:P() k TotalRate
end reaction rules
end model
simulate({{method=>"ode", t_end=>1, n_steps=>1}})
"""
for name, src in [("and_metre_bypass", bngl_and), ("TR_item_inv_s", bngl_tr("item^-1*s^-1")), ("TR_L_per_item_s", bngl_tr("L*item^-1*s^-1"))]:
    with tempfile.TemporaryDirectory() as td:
        p = os.path.join(td, "m.bngl"); open(p, "w").write(src)
        try:
            bionetgen.run(p, out=td, suppress=True); print(name, "PASSED")
        except Exception as e:
            print(name, "ERROR:", e)
```
- **Observed vs Expected**: Observed `and_metre_bypass` PASSED (`metre` accepted as rate under `units=strict`!), `TR_item_inv_s` ERROR, `TR_L_per_item_s` PASSED. Expected `and_metre_bypass` rejected, `TR_item_inv_s` accepted, `TR_L_per_item_s` rejected.
- **Suggested Fix Direction**: Handle `&&`, `||`, `^^` in `binaryUnit` (requiring dimensionless operands, returning `dimensionless`), and check `isTotalRateRule(rule)` in `Analyzer::run` to expect pure count-basis units (`lengthExponent = 0`, or flux `item/time` for absolute flux).

### F09. `UnitAnalysis.cpp` hardcodes `second` for `time` (ignoring `timeUnits`) and falsely rejects fractional literal exponents on dimensionless bases (`2^0.5`)
- **Severity**: Medium | **Category**: Unit Analysis | **Status**: Reproduced
- **Location**: `cpp/compile/UnitAnalysis.cpp:362-365`, `cpp/compile/UnitAnalysis.cpp:468-485`
- **Root Cause**: `expressionUnit` hardcodes `second` for `time`/`TIME` instead of consulting `model_.getUnitDefaults()["timeUnits"]` (so `time > tau` with `timeUnits min` fails), and `binaryUnit` enforces integer literal exponents on `^` without checking `!lhs.unit->isDimensionless()` (so `(2^0.5) * k0` fails even though `(2^p) * k0` with `p = 0.5` passes).
- **Minimal Reproducer**:
```python
import tempfile, os, bionetgen
for name, src in [
    ("timeUnits_min", 'setOption("units","permissive")\nbegin units\n timeUnits min\nend units\nbegin model\nbegin parameters\n tau 5 [min]\n k1 0.1 [1/min]\n k2 0.2 [1/min]\n k if(time > tau, k1, k2)\nend parameters\nbegin molecule types\n A()\nend molecule types\nbegin seed species\n A() 10 [item]\nend seed species\nbegin reaction rules\n A() -> 0 k\nend reaction rules\nend model\nsimulate({method=>"ode",t_end=>1,n_steps=>1})\n'),
    ("dimless_pow", 'setOption("units","strict")\nbegin model\nbegin parameters\n k0 1.0 [1/s]\n k (2^0.5) * k0\nend parameters\nbegin molecule types\n A()\nend molecule types\nbegin seed species\n A() 10 [item]\nend seed species\nbegin reaction rules\n A() -> 0 k\nend reaction rules\nend model\nsimulate({method=>"ode",t_end=>1,n_steps=>1})\n'),
]:
    with tempfile.TemporaryDirectory() as td:
        p = os.path.join(td, "m.bngl"); open(p, "w").write(src)
        try:
            bionetgen.run(p, out=td, suppress=True); print(name, "PASSED")
        except Exception as e:
            print(name, "ERROR:", e)
```
- **Observed vs Expected**: Observed both fail (`cannot combine differently scaled units 'second' and 'min'`; `unit exponents must be signed integers`). Expected both pass cleanly.
- **Suggested Fix Direction**: Resolve `time` (and `time()`) via `model_.getUnitDefaults()["timeUnits"]`, and return `dimensionless` immediately for `^` when both operands are dimensionless.

### F10. Parser parity gaps: single-rate `<->` silently duplicates forward rate; observable count filters fail on component patterns; parameter `species` breaks lowercase `species` observable type
- **Severity**: Medium | **Category**: Parser / Semantic Correctness | **Status**: Reproduced
- **Location**: `cpp/parser/BNGAstVisitor.cpp:762, 3129-3132`, `cpp/ast/ReactionRule.cpp:3062`, `cpp/parser/BNGParser.g4:239-243`
- **Root Cause**: (a) Non-Arrhenius `A() <-> B() k` is not rejected in `visitReaction_rule_def`, so `ReactionRule.cpp:3062` silently fabricates a reverse rate equal to `k`. (b) `BNGParser.g4:241` restricts `==`, `>=`, `<`, `<=` count filters to empty-paren `STRING()`, rejecting `Species S_eq1 A(b)==1`. (c) Defining parameter `species` causes `normalizeKeywordIdentifiersAndFunctions` to mangle lowercase `species` observable type tokens into `__bng3_kw_species`.
- **Minimal Reproducer**:
```python
import tempfile, os, bionetgen
cases = {
  "bidir_1rate": "begin model\nbegin parameters\n k 1.0\nend parameters\nbegin molecule types\n A()\n B()\nend molecule types\nbegin seed species\n A() 10\nend seed species\nbegin reaction rules\n R1: A() <-> B() k\nend reaction rules\nend model\ngenerate_network({overwrite=>1})\n",
  "obs_comp_filter": "begin model\nbegin molecule types\n A(b)\nend molecule types\nbegin seed species\n A(b) 10\nend seed species\nbegin observables\n Species S_eq1 A(b)==1\nend observables\nbegin reaction rules\n A(b) -> 0 0\nend reaction rules\nend model\ngenerate_network({overwrite=>1})\n",
  "param_species": "begin model\nbegin parameters\n species 2.0\nend parameters\nbegin molecule types\n A()\nend molecule types\nbegin seed species\n A() 10\nend seed species\nbegin observables\n species Aobs A()\nend observables\nbegin reaction rules\n A() -> 0 species\nend reaction rules\nend model\nsimulate({method=>\"ode\",t_end=>1,n_steps=>1})\n",
}
for name, src in cases.items():
    with tempfile.TemporaryDirectory() as td:
        p = os.path.join(td, "m.bngl"); open(p, "w").write(src)
        try:
            bionetgen.run(p, out=td, suppress=True); print(name, "OK")
        except Exception as e:
            print(name, "ERROR:", e)
```
- **Observed vs Expected**: Observed (a) silently emits reverse reaction with rate `k` (Perl BNG2 errors), (b) syntax error (Perl BNG2 accepts), (c) `unsupported observable type '__bng3_kw_species'`.
- **Suggested Fix Direction**: Reject non-Arrhenius `<->` with `<2` rates; expand `BNGParser.g4:241` to `((EQUALS | GT | GTE | LT | LTE) INT)?`; unmangle/skip leading observable type tokens in `normalizeKeywordIdentifiersAndFunctions`.

---

## Section 2: Compiler, Rate Laws, Energy BNG, Network Generation & Hybrid Model Generator

### F11. Bidirectional rule with two identical `Arrhenius` rate laws violates detailed balance in Network/ODE/HPP
- **Severity**: Critical | **Category**: Semantic Correctness / Numerical/Math | **Status**: Reproduced
- **Location**: `cpp/compile/CompiledRule.cpp:517-528`, `cpp/io/NetWriter.cpp:3249-3272`, `cpp/engine/OdeIntegrator.cpp:1701-1704`, `cpp/ast/RefineRule.cpp:607-638`
- **Root Cause**: `CompiledRule.cpp:517-528` accepts a bidirectional rule with two identical Arrhenius expressions (`Arrhenius(phi, Ea0), Arrhenius(phi, Ea0)`), but `NetWriter.cpp`, `OdeIntegrator.cpp`, and `RefineRule.cpp` all assume `rates.size() > 1` means the reverse rate is already direction-specific and skip flipping `phi` to `1 - phi`. The reverse rate becomes `exp(-(Ea0 + phi*(-dG)))`, giving `kf/kr = exp(-2*phi*dG)` instead of `exp(-dG)` whenever `phi != 0.5`. NFsim flips `phi -> 1 - phi` and reaches the true Boltzmann equilibrium.
- **Minimal Reproducer**:
```python
import tempfile, os, bionetgen
bngl = """begin model
begin parameters
  phi 0.2
  Ea0 1.0
  Gf -2.0
end parameters
begin molecule types
  A(s~u~p)
end molecule types
begin seed species
  A(s~u) 100
end seed species
begin observables
  Molecules Au A(s~u)
  Molecules Ap A(s~p)
end observables
begin energy patterns
  A(s~p) Gf
end energy patterns
begin reaction rules
  R1: A(s~u) <-> A(s~p) Arrhenius(phi, Ea0), Arrhenius(phi, Ea0)
end reaction rules
end model
generate_network({overwrite=>1})
simulate({method=>"ode", t_end=>100, n_steps=>10})
"""
with tempfile.TemporaryDirectory() as d:
    p = os.path.join(d, "test.bngl"); open(p, "w").write(bngl)
    res = bionetgen.run(p, out=d, suppress=True)
    print("ODE last:", float(res["test"]["Au"][-1]), float(res["test"]["Ap"][-1]))
```
- **Observed vs Expected**: Observed `Au = 31.0026, Ap = 68.9974` (`kf/kr = exp(0.8)`). Expected (detailed balance & NFsim): `Au = 11.9203, Ap = 88.0797` (`kf/kr = exp(2.0)`).
- **Suggested Fix Direction**: Consistently flip `phi -> 1 - phi` on the reverse direction for identical dual-Arrhenius rules across `NetWriter.cpp`, `OdeIntegrator.cpp`, and `RefineRule.cpp` (or reject the dual-Arrhenius form uniformly in `CompiledRule.cpp`).

### F12. Time-dependent parameters in energy patterns, barrier patterns, and `Arrhenius` arguments are silently constant-folded at `t = 0`
- **Severity**: Critical | **Category**: Numerical/Math / Silent Data Loss | **Status**: Reproduced
- **Location**: `cpp/compile/CompiledModel.cpp:787-807, 838-865`, `cpp/io/NetWriter.cpp:2987-2991` (related to `F52`)
- **Root Cause**: `CompiledModel.cpp` `isStatic`/`isStaticBarrier` checks reject `Kind::TimeRef` but never check `parameter->timeDependent` on `ParameterRef` (violating the fail-closed contract for time-dependent barrier patterns). Likewise, `NetWriter.cpp:2987` `hasRuntimeDeps` only checks literal `time`/`t` identifiers, folding time-dependent parameters in `energy patterns`, `barrier patterns`, or `Arrhenius(phi, Ea_t)` to `# ConstantExpression` numbers evaluated at `t = 0`.
- **Minimal Reproducer**:
```python
import tempfile, os, bionetgen
bngl = """begin model
begin parameters
  phi 0.5
  Ea0 1.0
  G_t -2.0 + 0.4 * time
end parameters
begin molecule types
  A(s~u~p)
end molecule types
begin seed species
  A(s~u) 100
end seed species
begin observables
  Molecules Au A(s~u)
  Molecules Ap A(s~p)
end observables
begin energy patterns
  A(s~p) G_t
end energy patterns
begin reaction rules
  R1: A(s~u) <-> A(s~p) Arrhenius(phi, Ea0)
end reaction rules
end model
generate_network({overwrite=>1})
simulate({method=>"ode", t_end=>10, n_steps=>10})
"""
with tempfile.TemporaryDirectory() as d:
    p = os.path.join(d, "test.bngl"); open(p, "w").write(bngl)
    res = bionetgen.run(p, out=d, suppress=True)
    print("t=10:", float(res["test"]["Au"][-1]), float(res["test"]["Ap"][-1]))
```
- **Observed vs Expected**: Observed `Ap(10) = 88.0787` (frozen at `G_t(0) = -2.0`). Expected `Ap(10)` decreases toward `~12` as `G_t(t)` rises to `+2.0`; time-dependent barrier patterns must fail closed.
- **Suggested Fix Direction**: Treat `CompiledParameter::timeDependent` as non-static in `CompiledModel.cpp` and check `model.getParameters().expressionIsTimeDependent(expr)` in `NetWriter.cpp`.

### F13. Product-side molecule-local scope evaluates local observable on an arbitrary first embedding (`maps.begin()`) instead of the mapped molecule
- **Severity**: High | **Category**: Semantic Correctness | **Status**: Reproduced
- **Location**: `cpp/engine/NetworkRulePlan.cpp:1512-1524` (`hooks.productLocalRateFingerprint`)
- **Root Cause**: For product-side molecule-local scopes (`A(b) + B(b) -> A(b!1)%x.B(b!1) f_prod(x)`), `productLocalRateFingerprint` re-matches `scopePattern` against `productGraph` with `UllmannSGIso` and blindly selects `maps.begin()`, ignoring which reactant molecule was actually transformed. When multiple copies of the pattern exist in the product complex, the rate evaluates on the wrong molecule and depends on arbitrary syntactic seed molecule ordering.
- **Minimal Reproducer**:
```python
import tempfile, os, bionetgen
bngl = """begin model
begin molecule types
  A(b, c, s~u~p)
  B(b)
end molecule types
begin seed species
  A(b, c!1, s~u).A(b, c!1, s~p) 100
  B(b) 100
end seed species
begin observables
  Molecules IsP A(s~p)
end observables
begin functions
  f_prod(x) = 1.0 + 100.0 * IsP(x)
end functions
begin reaction rules
  R1: A(b) + B(b) -> A(b!1)%x.B(b!1) f_prod(x)
end reaction rules
end model
generate_network({overwrite=>1})
"""
with tempfile.TemporaryDirectory() as d:
    p = os.path.join(d, "test.bngl"); open(p, "w").write(bngl)
    bionetgen.run(p, out=d, suppress=True)
    print(open(os.path.join(d, "test.net")).read())
```
- **Observed vs Expected**: Observed reaction 3 (binding `B` to the free `A(s~p)` subunit) receives rate `1` instead of `101` (101× too slow) because `maps.begin()` matched the already-bound `A(s~u).B` subunit first.
- **Suggested Fix Direction**: Pass the actual transformed product molecule node(s) from `ReactionRule::applyRule` instead of rediscovering `%x` via `UllmannSGIso` + `maps.begin()`.

### F14. `HybridModelGenerator::isIsomorphic` ignores species-level compartments, leaving suffix-compartment seeds unmapped and emitting malformed double compartments
- **Severity**: High | **Category**: Semantic Correctness / Export/Round-Trip | **Status**: Reproduced
- **Location**: `cpp/engine/HybridModelGenerator.cpp:172-218, 528-563`
- **Root Cause**: Unlike `countMatches` (lines 253–259), `isIsomorphic` runs `UllmannSGIso(graph1, graph2)` without propagating species-level `comp1`/`comp2` onto molecule nodes. Because suffix notation (`A(b)@c1`) populates molecule compartments while prefix notation (`@c1:A(b)`) does not, `isIsomorphic("A(b)@c1", "@c1:A(b)")` falsely returns `false`, emitting `@c1:A(b)@c1 100` alongside `@c1:PopA() 0` and stranding all mass.
- **Minimal Reproducer**:
```python
import tempfile, os, bionetgen
bngl = """begin model
begin parameters
  k 0.01
  V 1.0
end parameters
begin compartments
  c1 3 V
end compartments
begin molecule types
  A(b)
  B(b)
end molecule types
begin seed species
  A(b)@c1 100
  B(b)@c1 50
end seed species
begin reaction rules
  R1: A(b)@c1 + B(b)@c1 -> A(b!1)@c1.B(b!1)@c1 k
end reaction rules
begin population maps
  @c1:A(b) -> PopA() 0
end population maps
end model
generate_hybrid_model({suffix=>"hpp", overwrite=>1})
"""
with tempfile.TemporaryDirectory() as d:
    p = os.path.join(d, "h.bngl"); open(p, "w").write(bngl)
    bionetgen.run(p, out=d, suppress=True)
    print(open(os.path.join(d, "h_hpp.bngl")).read())
```
- **Observed vs Expected**: Observed emits `@c1:A(b)@c1 100` and `@c1:PopA() 0` (simulation frozen at `AB_obs = 0.0`). Expected `@c1:PopA() 100` (`AB_obs(2) = 38.73`).
- **Suggested Fix Direction**: Propagate `comp1`/`comp2` onto empty molecule-node compartments inside `HybridModelGenerator::isIsomorphic`, matching `countMatches`.

### F15. `HybridModelGenerator` never specializes user-defined local functions on population reactants, breaking NFsim execution
- **Severity**: High | **Category**: Semantic Correctness / Export/Round-Trip | **Status**: Reproduced
- **Location**: `cpp/engine/HybridModelGenerator.cpp:923-957` (`specializeScopedExpression`)
- **Root Cause**: The parser represents user local function calls `f_fwd(x)` as `ExpressionKind::ObservableRef`. `specializeScopedExpression` returns early at lines 942–949 for `ObservableRef` after checking only `model_.getObservables()`, rendering the `model_.getFunctions()` specialization loop at lines 952–1014 unreachable dead code. Unspecialized `%x:PopABu() -> %x:PopABp() f_fwd(x)` is emitted, immediately failing NFsim initialization.
- **Minimal Reproducer**:
```python
import tempfile, os, bionetgen
bngl = """begin model
begin parameters
  kf 1.0
end parameters
begin molecule types
  A(b, s~u~p)
  B(b)
end molecule types
begin seed species
  A(b!1, s~u).B(b!1) 100
end seed species
begin observables
  Molecules HasB B()
end observables
begin functions
  f_fwd(x) = kf * (1 + 10 * HasB(x))
end functions
begin population maps
  A(b!1, s~u).B(b!1) -> PopABu() 1
  A(b!1, s~p).B(b!1) -> PopABp() 1
end population maps
begin reaction rules
  R1: %x:A(s~u) -> %x:A(s~p) f_fwd(x)
end reaction rules
end model
generate_hybrid_model({suffix=>"hpp", overwrite=>1})
"""
with tempfile.TemporaryDirectory() as d:
    p = os.path.join(d, "test.bngl"); open(p, "w").write(bngl)
    bionetgen.run(p, out=d, suppress=True)
    hp = os.path.join(d, "test_hpp.bngl")
    open(hp, "a").write('\nsimulate({method=>"nf", t_end=>10, n_steps=>10, seed=>42})\n')
    bionetgen.run(hp, out=d, suppress=True)
```
- **Observed vs Expected**: Observed NFsim crashes with `local functions cannot scope population reactants`. Expected `f_fwd(x)` specialized on `PopABu()` to `_R1_local1 = (kf * (1 + (10 * 1)))` and executes cleanly.
- **Suggested Fix Direction**: Move the `model_.getFunctions()` specialization lookup ahead of the `ExpressionKind::ObservableRef` early return.

### F16. `RefineRule::expandRule` fails to split prefactor-wrapped bidirectional `Arrhenius` rules, halving `K_eq` and violating detailed balance in HPP
- **Severity**: High | **Category**: Semantic Correctness / Numerical/Math | **Status**: Reproduced
- **Location**: `cpp/ast/RefineRule.cpp:607-638` (`expandRule`)
- **Root Cause**: `RefineRule.cpp:607-615` detects single-rate bidirectional Arrhenius rules only when the top-level AST node is a bare `Arrhenius(...)` call. Prefactor-wrapped `k0 * Arrhenius(phi, Ea0)` skips bidirectional splitting, emitting `<->` on every refined child rule so `A.B` dissociates through **both** `R1_v1` and `R1_v2` at 2× rate.
- **Minimal Reproducer**:
```python
import tempfile, os, bionetgen
bngl_base = """begin model
begin parameters
  phi 0.5
  Ea0 3.0
  Gb -2.0
  k0 2.0
end parameters
begin molecule types
  A(b, c)
  B(b)
  C(c)
end molecule types
begin seed species
  A(b, c) 100
  A(b, c!1).C(c!1) 10
  B(b) 100
end seed species
begin observables
  Molecules A_free A(b, c)
  Molecules AB A(b!1, c).B(b!1)
end observables
begin energy patterns
  A(b!1).B(b!1) Gb
end energy patterns
begin reaction rules
  R1: A(b) + B(b) <-> A(b!1).B(b!1) k0 * Arrhenius(phi, Ea0)
end reaction rules
"""
with tempfile.TemporaryDirectory() as d:
    hp_src = os.path.join(d, "h.bngl")
    open(hp_src, "w").write(bngl_base + "begin population maps\n A(b, c) -> PopA() 1000\nend population maps\nend model\ngenerate_hybrid_model({suffix=>\"hpp\", overwrite=>1})\n")
    bionetgen.run(hp_src, out=d, suppress=True)
    hp = os.path.join(d, "h_hpp.bngl")
    open(hp, "a").write("\ngenerate_network({overwrite=>1})\nsimulate({method=>\"ode\", t_end=>100, n_steps=>10})\n")
    r = bionetgen.run(hp, out=d, suppress=True)["h_hpp"]
    print("HPP:", float(r["A_free"][-1]), float(r["AB"][-1]))
```
- **Observed vs Expected**: Observed HPP `A_free = 11.4785, AB = 88.5215` (`K_eq = 0.5 * exp(2)`). Expected `A_free = 10.1768, AB = 89.8232` (`K_eq = exp(2)`).
- **Suggested Fix Direction**: Recursively detect inner `Arrhenius(...)` calls and rewrite `phi -> 1 - phi` when splitting the reverse direction in `RefineRule.cpp:607-638`.

### F17. Subsequent `generate_network` actions silently ignore their own `max_iter`, `max_agg`, `max_stoich`, `check_iso`, and `prune_zero_rates` options
- **Severity**: High | **Category**: Silent Data Loss / Semantic Correctness | **Status**: Reproduced
- **Location**: `cpp/engine/NetworkGenerator.cpp:25-175`, `cpp/actions/ActionDispatch.cpp:5777`
- **Root Cause**: Every option parser in `NetworkGenerator.cpp` scans `document_.protocol().actions` and returns the **first** `generate_network` action's option value; `ActionDispatch.cpp:5777` calls `generator.generate({})` without passing the currently executing action's options.
- **Minimal Reproducer**:
```python
import tempfile, os, bionetgen
bngl = """begin model
begin parameters
  k 1.0
end parameters
begin molecule types
  A(b, c)
end molecule types
begin seed species
  A(b, c) 100
end seed species
begin reaction rules
  R1: A(b) + A(c) -> A(b!1).A(c!1) k
end reaction rules
end model
generate_network({max_agg=>2, overwrite=>1})
generate_network({max_agg=>4, overwrite=>1})
"""
with tempfile.TemporaryDirectory() as d:
    p = os.path.join(d, "test.bngl"); open(p, "w").write(bngl)
    bionetgen.run(p, out=d, suppress=True)
    print(open(os.path.join(d, "test.net")).read().split("begin species")[1].split("end species")[0].strip())
```
- **Observed vs Expected**: Observed 2 species (second `max_agg=>4` ignored). Expected 4 species (monomer through tetramer).
- **Suggested Fix Direction**: Pass explicit `GenerateNetworkOptions` resolved from the active `ProtocolAction` in `ActionDispatch.cpp` into `NetworkGenerator::generate`.

### F18. Prefactor-wrapped `Arrhenius` rules bypass `CompiledRule` validation guards (`TotalRate` and second rate law)
- **Severity**: Medium | **Category**: Semantic Correctness | **Status**: Reproduced
- **Location**: `cpp/compile/CompiledRule.cpp:512-538` (`RuleCompiler::run`)
- **Root Cause**: `CompiledRule.cpp:512-516` only inspects top-level `rl.kind == RateLawKind::ArrheniusEnergy`. Wrapping `k0 * Arrhenius(phi, Ea0)` gives `RateLawKind::Expression`, bypassing both the `"TotalRate keyword is not compatible with Arrhenius"` error (breaking detailed balance by `2*V`) and the incompatible second-rate-law check.
- **Minimal Reproducer**:
```python
import tempfile, os, bionetgen
bngl = """begin model
begin parameters
  phi 0.5
  Ea0 1.0
  Gf -2.0
  V 10.0
  k0 1.0
end parameters
begin compartments
  c 3 V
end compartments
begin molecule types
  A(b)
end molecule types
begin seed species
  @c:A(b) 100
end seed species
begin reaction rules
  R1: @c:A(b) + @c:A(b) <-> @c:A(b!1).A(b!1) k0 * Arrhenius(phi, Ea0) TotalRate
end reaction rules
end model
generate_network({overwrite=>1})
"""
with tempfile.TemporaryDirectory() as d:
    p = os.path.join(d, "t.bngl"); open(p, "w").write(bngl)
    bionetgen.run(p, out=d, suppress=True)
    print("Compiled without error:", open(os.path.join(d, "t.net")).read().split("begin reactions")[1].split("end reactions")[0].strip())
```
- **Observed vs Expected**: Observed compiles and runs with missing `0.5 / V` factor. Expected compile-time rejection matching bare `Arrhenius(phi, Ea0) TotalRate`.
- **Suggested Fix Direction**: Traverse `rl.resolvedExpression()` (including zero-arg `FunctionRef`s) to detect any nested `BuiltinFunction::Arrhenius`.

### F19. `bng::compile::evaluateRateString` corrupts scientific-notation exponents (`1e-5 * k`, `1e+5 * k`)
- **Severity**: Medium | **Category**: Numerical/Math | **Status**: Code-Verified
- **Location**: `cpp/compile/CompiledRateLaw.cpp:955-979` (`evaluateRateString`)
- **Root Cause**: When splitting top-level `+`/`-` operators at lines 959–962, the scanner does not skip `+`/`-` immediately following a scientific-notation exponent marker (`e`/`E`/`d`/`D` after a digit or `.`). Thus `"1e-5 * k"` splits into `evaluateRateString("1e") - evaluateRateString("5 * k")` = `0.0 - 5*k = -5*k`, and `"1e+5 * k"` evaluates to `5*k`. `evaluateRateString` is exported (`CompiledRateLaw.hpp:287`) and used as a fallback evaluator in `OdeIntegrator.cpp:2975`, `PlaSimulator.cpp:597`, and `PsaSimulator.cpp:875`.
- **Observed vs Expected**: `evaluateRateString("1e-5 * k", k=10)` returns `-50.0` instead of `1e-4`.
- **Suggested Fix Direction**: Skip `+`/`-` when `i > 1`, `s[i-1]` is `e`/`E`/`d`/`D`, and `s[i-2]` is an ASCII digit or `.`.

---

## Section 3: Deterministic Solvers (ODE/DAE), Events, Delays, Actions & Native CLI

### F20. `readFile(..., skip_actions=>0)` corrupts the outer compiled protocol, causing subsequent outer actions to silently execute with the included file's compiled options
- **Severity**: Critical | **Category**: State Corruption / Semantic Correctness | **Status**: Reproduced
- **Location**: `cpp/actions/ActionDispatch.cpp:5586-5601` (`executeActionsWithState`)
- **Root Cause**: `ReadFileActionGuard` swaps `model.getActions()` with `includedActions` and restores the outer actions in its destructor, but line 5600 executes `generator = engine::NetworkGenerator(model);` **before** the guard destructs. `generator.document().protocol().actions` therefore compiles `includedActions` instead of the outer actions, so subsequent outer actions at index `i` read the included file's compiled `setParameterOptionsAt(i)` and `simulationOptionsAt(i)`.
- **Minimal Reproducer**:
```python
import tempfile, os, subprocess
bng = "/Users/akutuva/Documents/BioNetGen/BNG3/build/cpp/bng_cpp"
with tempfile.TemporaryDirectory() as d:
    open(os.path.join(d, "sub.bngl"), "w").write("""begin model
begin parameters
  k 1.0
end parameters
begin molecule types
  A()
end molecule types
begin seed species
  A() 0
end seed species
begin observables
  Molecules A A()
end observables
begin reaction rules
  0 -> A() k
end reaction rules
end model
begin actions
  generate_network()
  setParameter("k", 999.0)
end actions
""")
    outer = os.path.join(d, "outer.bngl")
    open(outer, "w").write("""begin actions
  readFile({file=>"sub.bngl", skip_actions=>0})
  setParameter("k", 2.0)
  simulate({method=>"ode", t_end=>10.0, n_steps=>2, suffix=>"outer"})
end actions
""")
    subprocess.run([bng, "--outdir", d, outer], check=True)
    print(open(os.path.join(d, "outer_outer.gdat")).read())
```
- **Observed vs Expected**: Observed `A(10.0) = 9990.0` (silently applied `k = 999.0` from `sub.bngl`). Expected `A(10.0) = 20.0` (`k = 2.0`).
- **Suggested Fix Direction**: Scope `ReadFileActionGuard` in an inner `{ ... }` block so outer `model.getActions()` is restored before rebuilding `generator`.

### F21. `OdeIntegrator::compile()` omits physical-unit `bridgeFactor` for dynamic compartments and delayed compartmental reactions (`10^21×` error & broken mass conservation)
- **Severity**: Critical | **Category**: Numerical/Math / Semantic Correctness | **Status**: Reproduced
- **Location**: `cpp/engine/OdeIntegrator.cpp:1280-1348` (`computeUnitConversionForRxn`)
- **Root Cause**: `OdeIntegrator::compile()` duplicates dynamic-volume conversion logic from `NetWriter::dynamicCompartmentConversionImpl` but completely omits the physical-unit `bridgeFactor` when `unitMode != Off`. Bimolecular `[uM^-1*s^-1]` in `[fL]` is off by `10^21×`; zero-order `[uM*s^-1]` in `[fL]` is off by `602.214×`; delayed compartmental reactions apply unit conversion to reactant consumption (`initiationFlux`) but drop it on product completion (`completionFlux`), destroying mass conservation.
- **Minimal Reproducer**:
```python
import tempfile, os, _bionetgen_cpp as cpp
from bionetgen.model import BioNetGenModel
base = """begin model
setOption("units","strict")
setOption("NumberPerQuantityUnit","6.02214076e23")
begin parameters
  V_c 1.0 [fL]
  kf 1.0 [uM^-1*s^-1]
  tau 0.5 [s]
end parameters
begin compartments
  c 3 V_c [fL]
end compartments
begin molecule types
  A()
  B()
  C()
end molecule types
begin seed species
  @c:A() 100
  @c:B() 100
end seed species
begin observables
  Molecules A A()
  Molecules C C()
end observables
begin reaction rules
  {rule}
end reaction rules
{extra}
end model
"""
with tempfile.TemporaryDirectory() as d:
    for name, rule, extra in [
        ("static", "@c:A() + @c:B() -> @c:C() kf", ""),
        ("event_t100", "@c:A() + @c:B() -> @c:C() kf", 'begin bng3_events version 1\n event "later"\n trigger: time >= 100\n initial_value: true\n persistent: true\n use_values_from_trigger_time: true\n assignment: V_c = 2.0\n end event\nend bng3_events'),
        ("delayed", "@c:A() + @c:B() -> @c:C() kf delay=tau", ""),
    ]:
        p = os.path.join(d, f"{name}.bngl"); open(p, "w").write(base.format(rule=rule, extra=extra))
        r = BioNetGenModel(cpp.parse_file(p)).simulate(method="ode", t_end=1.0, n_steps=2)
        print(name, "A(1)=", r.observables["A"][-1], "C(1)=", r.observables["C"][-1])
```
- **Observed vs Expected**: Observed `static`: `C(1) = 14.2407`; `event_t100`: `C(1) = 1.66e-20` (`10^21×` wrong); `delayed`: `A(1) = 85.759`, `C(1) = -1.88e-20` (expected `C(1) = 7.666`).
- **Suggested Fix Direction**: Reuse `NetWriter::dynamicUnitConversionExpression` (or apply identical `bridgeFactor` scaling) in `OdeIntegrator::compile()` including `historicalVolumeRefs`.

### F22. `pruneNonPersistentEvents()` wrongly cancels simultaneous `persistent=false` strict-inequality events with non-affine triggers
- **Severity**: High | **Category**: Semantic Correctness | **Status**: Reproduced
- **Location**: `cpp/engine/OdeIntegrator.cpp:5565-5595, 6126`
- **Root Cause**: When two events trigger simultaneously on a non-affine strict inequality (`A > 2 + 0.1*time*time`), `applyDueEvents` handles root-tolerance overshoot via `triggerHoldsAtRightLimitWithDerivatives`, but `pruneNonPersistentEvents` omits that check (falling back to `triggerHolds == false`), silently deleting the lower-priority `persistent=false` event even though its trigger is strictly rising.
- **Minimal Reproducer**:
```python
import tempfile, os, _bionetgen_cpp as cpp
from bionetgen.model import BioNetGenModel
bngl = """begin model
begin parameters
  k 1.0
end parameters
begin molecule types
  A()
  B()
  C()
  D()
end molecule types
begin seed species
  A() 0
  B() 10
  C() 0
  D() 0
end seed species
begin observables
  Molecules A A()
  Molecules C C()
  Molecules D D()
end observables
begin reaction rules
  B() -> A() k
end reaction rules
begin bng3_events version 1
  event "e1_high"
    trigger: A > 2 + 0.1*time*time
    initial_value: true
    persistent: true
    use_values_from_trigger_time: true
    priority: 10
    assignment: C = 1
  end event
  event "e2_low_nonpersistent"
    trigger: A > 2 + 0.1*time*time
    initial_value: true
    persistent: false
    use_values_from_trigger_time: true
    priority: 5
    assignment: D = 1
  end event
end bng3_events
end model
"""
with tempfile.TemporaryDirectory() as d:
    p = os.path.join(d, "t.bngl"); open(p, "w").write(bngl)
    r = BioNetGenModel(cpp.parse_file(p)).simulate(method="ode", t_end=5.0, n_steps=5)
    print("C(5)=", r.observables["C"][-1], "D(5)=", r.observables["D"][-1])
```
- **Observed vs Expected**: Observed `C = 1.0, D = 0.0`. Expected (SBML L3V2 §4.12.2 / RoadRunner): `C = 1.0, D = 1.0`.
- **Suggested Fix Direction**: Check `triggerHoldsAtRightLimitWithDerivatives` inside `pruneNonPersistentEvents` when `justRose && continuousRates != nullptr`.

### F23. `correctAlgebraicState()` tests raw unscaled residual norm before Jacobian row-equilibration, leaving small-scaled DAE constraints unsolved at `t = 0` and breaking event cascades
- **Severity**: High | **Category**: Numerical/Math / Semantic Correctness | **Status**: Reproduced
- **Location**: `cpp/engine/OdeIntegrator.cpp:1011-1048, 6105, 9096`
- **Root Cause**: `correctAlgebraicState` checks `norm(residual) <= tolerance` against the raw unscaled residual before computing and row-equilibrating the Jacobian. For small-scaled nonsingular constraints (`1e-15 * (Z - 2*X) = 0`), it exits immediately without solving, leaving `Z(0) = 0` instead of `20` and preventing post-event algebraic updates from firing cascading events (`Z >= 90`).
- **Minimal Reproducer**:
```python
import tempfile, os, _bionetgen_cpp as cpp
from bionetgen.model import BioNetGenModel
bngl = """begin model
begin parameters
  k 0.1
end parameters
begin molecule types
  X()
  Z()
  Flag()
end molecule types
begin seed species
  X() 10
  Z() 0
  Flag() 0
end seed species
begin observables
  Molecules X X()
  Molecules Z Z()
  Molecules Flag Flag()
end observables
begin reaction rules
  X() -> 0 k
end reaction rules
begin bng3_events version 1
  event "e_bump_X"
    trigger: time >= 2.0
    initial_value: true
    persistent: true
    use_values_from_trigger_time: true
    assignment: X = 50
  end event
  event "e_on_Z"
    trigger: Z >= 90
    initial_value: true
    persistent: true
    use_values_from_trigger_time: true
    assignment: Flag = 1
  end event
end bng3_events
end model
"""
with tempfile.TemporaryDirectory() as d:
    p = os.path.join(d, "dae.bngl"); open(p, "w").write(bngl)
    bm = BioNetGenModel(cpp.parse_file(p))
    bm._algebraic_rules = [("Z", "1e-15 * (Z - 2 * X)")]
    r = bm.simulate(method="ode", t_end=5.0, n_steps=5)
    print("Z(0)=", r.observables["Z"][0], "Flag(5)=", r.observables["Flag"][-1])
```
- **Observed vs Expected**: Observed `Z(0) = 0.0`, `Flag(5) = 0.0`. Expected `Z(0) = 20.0`, `Flag(5) = 1.0`.
- **Suggested Fix Direction**: Test convergence on row-equilibrated residuals (`|r_i| / rowScale_i`) and/or Newton step norm instead of raw residual norm.

### F24. Explicit 4-argument `MM(kcat, Km, St, Et)` on a 2-reactant rule double-multiplies by the enzyme reactant
- **Severity**: High | **Category**: Numerical/Math / Semantic Correctness | **Status**: Reproduced
- **Location**: `cpp/engine/OdeIntegrator.cpp:2482-2490` (`OdeIntegrator::compile`)
- **Root Cause**: The 4-argument `MM(kcat, Km, St, Et)` branch constructs the full enzyme-scaled flux and then loops `for (ri = 1; ri < crxn.reactantIndices.size(); ++ri)` multiplying by `reactantReference(ri)`, multiplying `S + E -> P + E MM(kcat, Km, S, E)` by `E` a second time.
- **Minimal Reproducer**:
```python
import tempfile, os, _bionetgen_cpp as cpp
from bionetgen.model import BioNetGenModel
tpl = """begin model
begin parameters
  kcat 1.0
  Km 10.0
end parameters
begin molecule types
  S()
  E()
  P()
end molecule types
begin seed species
  S() 100
  E() 10
  P() 0
end seed species
begin observables
  Molecules S S()
  Molecules E E()
  Molecules P P()
end observables
begin reaction rules
  S() + E() -> P() + E() {rate}
end reaction rules
end model
"""
with tempfile.TemporaryDirectory() as d:
    for label, rate in [("MM_4arg", "MM(kcat, Km, S, E)"), ("MM_2arg", "MM(kcat, Km)")]:
        p = os.path.join(d, f"{label}.bngl"); open(p, "w").write(tpl.format(rate=rate))
        print(label, BioNetGenModel(cpp.parse_file(p)).simulate(method="ode", t_end=0.1, n_steps=1).observables["P"][-1])
```
- **Observed vs Expected**: Observed `MM_4arg: P(0.1) = 8.9635` (9.95× too large). Expected `0.900541` (matching `MM_2arg`).
- **Suggested Fix Direction**: Do not multiply by `reactantReference(1)` in the explicit 4-argument `MM(...)` branch.

### F25. `delay(p, tau)` linearly interpolates coarse parameter history for time-dependent parameters instead of evaluating `p(t - tau)` (>16% error at `rtol=1e-12`)
- **Severity**: High | **Category**: Numerical/Math | **Status**: Reproduced
- **Location**: `cpp/engine/OdeIntegrator.cpp:3950-3960, 4090-4093`
- **Root Cause**: `evaluateExpressionWithHistoryPrepared` looks up `p` in linearly interpolated `historyParametersAt(clampedTime)` before evaluating `p`'s time-dependent expression directly. When CVODE takes a large step in the pre-history window (e.g., `t = 0 -> 1` while `dB/dt = 0`), `p(s) = s^2` is approximated by the secant line `s`, introducing permanent `O(h^2)` error unaffected by tightening `rtol`/`atol`.
- **Minimal Reproducer**:
```python
import tempfile, os, _bionetgen_cpp as cpp
from bionetgen.model import BioNetGenModel
bngl = """begin model
begin parameters
  p time * time
end parameters
begin molecule types
  B()
end molecule types
begin seed species
  B() 0
end seed species
begin observables
  Molecules B B()
end observables
begin functions
  f() = delay(p, 1.0)
end functions
begin reaction rules
  0 -> B() f()
end reaction rules
end model
"""
with tempfile.TemporaryDirectory() as d:
    p = os.path.join(d, "m.bngl"); open(p, "w").write(bngl)
    b = BioNetGenModel(cpp.parse_file(p)).simulate(method="ode", t_end=2.0, n_steps=2, rtol=1e-12, atol=1e-14).observables["B"][-1]
    print(f"B(2.0)={b:.10f} expected={1/3:.10f}")
```
- **Observed vs Expected**: Observed `B(2.0) = 0.387282` (16.2% error). Expected `0.3333333333` (inline `delay(time*time, 1.0)` gives `0.3333333333`).
- **Suggested Fix Direction**: Evaluate time-dependent (non-event-assigned) parameters directly at `currentTime` inside `evaluateExpressionWithHistoryPrepared`.

### F26. Zero-species (`nSpecies_ == 0`) ODE event solver silently drops non-affine time triggers and ignores `setParameter` intervention triggers on `continue=>1`
- **Severity**: High | **Category**: Semantic Correctness | **Status**: Reproduced
- **Location**: `cpp/engine/OdeIntegrator.cpp:5662-5666, 6477-6657` (related to `F38`)
- **Root Cause**: The `nSpecies_ == 0` branch delegates trigger detection to `nextSsaTimeTriggerTime`, which skips non-affine conjuncts (`time >= 2 + 0.1*time*time`), and skips startup/intervention event evaluation when `options.continueSimulation == true`.
- **Minimal Reproducer**:
```python
import tempfile, os, _bionetgen_cpp as cpp
from bionetgen.model import BioNetGenModel
with tempfile.TemporaryDirectory() as d:
    p1 = os.path.join(d, "z1.bngl")
    open(p1, "w").write('begin model\nbegin parameters\n p 1.0\nend parameters\nbegin functions\n f_p() = p\nend functions\nbegin bng3_events version 1\n event "e"\n trigger: time >= 2 + 0.1*time*time\n initial_value: true\n persistent: true\n use_values_from_trigger_time: true\n assignment: p = 99.0\n end event\nend bng3_events\nend model\n')
    print("Non-affine:", BioNetGenModel(cpp.parse_file(p1)).simulate(method="ode", t_end=5.0, n_steps=5).functions["f_p"])
    p2 = os.path.join(d, "z2.bngl")
    open(p2, "w").write('begin model\nbegin parameters\n a 10.0\n p 1.0\nend parameters\nbegin functions\n f_p() = p\nend functions\nbegin bng3_events version 1\n event "e"\n trigger: time >= a\n initial_value: true\n persistent: true\n use_values_from_trigger_time: true\n assignment: p = 99.0\n end event\nend bng3_events\nend model\n')
    bm = BioNetGenModel(cpp.parse_file(p2)); bm.simulate(method="ode", t_end=2.0, n_steps=2); bm.set_parameter("a", 1.0)
    print("Continue:", bm.simulate(method="ode", t_start=2.0, t_end=4.0, n_steps=2, continue_simulation=True).functions["f_p"])
```
- **Observed vs Expected**: Observed both remain `[1.0, ...]`. Expected `99.0` for `t >= 2.764` in (a) and `[99.0, 99.0, 99.0]` in (b).
- **Suggested Fix Direction**: Share the CVODE rootfinding/continuation path via a dummy fixed variable or add non-affine rootfinding and intervention trigger checks to the `nSpecies_ == 0` branch.

### F27. `writeOutputFiles()` and `writeSpeciesStatsFile()` write headerless files and drop the `t_start` row when `continue=>1` uses a new `suffix` or `prefix`
- **Severity**: Medium | **Category**: Silent Data Loss / Export/Round-Trip | **Status**: Reproduced
- **Location**: `cpp/engine/OdeIntegrator.cpp:7248-7333, 7376-7406`
- **Root Cause**: Unlike `writeBinaryOutputFiles` (`OdeIntegrator.cpp:7411`), `writeOutputFiles` checks only `append` without `&& std::filesystem::exists(path)`. Writing a `continue=>1` phase to a new `suffix`/`prefix` omits the `# time ...` header and drops `step = 0` (`t = t_start`).
- **Minimal Reproducer**:
```python
import tempfile, os, subprocess
bng = "/Users/akutuva/Documents/BioNetGen/BNG3/build/cpp/bng_cpp"
with tempfile.TemporaryDirectory() as d:
    p = os.path.join(d, "cont.bngl")
    open(p, "w").write('begin model\nbegin parameters\n k 0.5\nend parameters\nbegin molecule types\n A()\nend molecule types\nbegin seed species\n A() 10\nend seed species\nbegin observables\n Molecules A A()\nend observables\nbegin reaction rules\n A() -> 0 k\nend reaction rules\nend model\nbegin actions\n generate_network()\n simulate({method=>"ode",t_end=>2,n_steps=>2,suffix=>"p1"})\n setConcentration("A()",100)\n simulate({method=>"ode",t_end=>4,n_steps=>2,continue=>1,suffix=>"p2"})\nend actions\n')
    subprocess.run([bng, "--outdir", d, p], check=True)
    print(open(os.path.join(d, "cont_p2.gdat")).read())
```
- **Observed vs Expected**: Observed headerless 2-row file starting at `t=3.0`. Expected `# time A` header and initial row `t=2.0, A=100.0`.
- **Suggested Fix Direction**: Guard append mode with `const bool appendFile = append && std::filesystem::exists(path);`.

### F28. Interactive console (`bng_cpp -i`) permanently bricks after any failed action, re-executes pre-existing file actions, and discards stateful actions between commands
- **Severity**: Medium | **Category**: State Corruption / CLI | **Status**: Reproduced
- **Location**: `cpp/console/Console.cpp:183-200` (`Console::handleCommand`)
- **Root Cause**: `handleCommand` appends parsed commands to `model->getActions()` without clearing pre-existing actions and clears `getActions()` only after `ActionDispatch::execute` returns normally. Any thrown exception leaves the failing action queued forever, breaking every subsequent command; creating a fresh `ActionExecutionState` per command also drops `setConcentration`/`saveConcentrations`/`continue=>1` state.
- **Minimal Reproducer**:
```python
import tempfile, os, subprocess
bng = "/Users/akutuva/Documents/BioNetGen/BNG3/build/cpp/bng_cpp"
with tempfile.TemporaryDirectory() as d:
    p = os.path.join(d, "m.bngl")
    open(p, "w").write("begin model\nbegin parameters\n k 1.0\nend parameters\nbegin molecule types\n A()\nend molecule types\nbegin seed species\n A() 10\nend seed species\nbegin reaction rules\n A() -> 0 k\nend reaction rules\nend model\n")
    r = subprocess.run([bng, "-i", p], input='setConcentration("Bogus()", 1)\nsetParameter("k", 5)\nshow parameters\nquit\n', capture_output=True, text=True, cwd=d)
    print(r.stdout, r.stderr)
```
- **Observed vs Expected**: Observed `setParameter("k", 5)` fails with `Bogus()` error and `k` remains `1`. Expected failed command discarded and `k = 5`.
- **Suggested Fix Direction**: Clear `model->getActions()` on load and inside a RAII guard around `ActionDispatch::execute`, and persist `ActionExecutionState` across REPL commands.

### F29. Native CLI silently ignores `--outdir` when combined with `--parallel`
- **Severity**: Low | **Category**: CLI | **Status**: Reproduced
- **Location**: `cpp/main.cpp:202-212` (`main`)
- **Root Cause**: `--parallel N` sets `options.outputRoot = parallelDirectory` (`--parallel-dir`) and ignores `outputDirectory` (`--outdir`), silently writing to `/tmp/bng-cpp-parallel-...` without creating `--outdir` or warning.
- **Observed vs Expected**: Exit code `0`, `--outdir` directory never created. Expected either use `outputDirectory` as fallback when `--parallel-dir` is empty or reject combining `--outdir` and `--parallel`.
- **Suggested Fix Direction**: Fall back `options.outputRoot = parallelDirectory.empty() ? outputDirectory : parallelDirectory` and reject passing both.

---

## Section 4: Stochastic Solvers (SSA, BatchSSA, PLA, PSA) & GPU Backends

### F30. Event-free SBML `rateRule` channels bypass `analyzeHybridSsa()` (and are ignored by `PsaSimulator`), silently freezing negative/nonlinear `rateRule`s and turning continuous parameter `rateRule`s into Poisson jump processes
- **Severity**: Critical | **Category**: Semantic Correctness | **Status**: Reproduced
- **Location**: `cpp/engine/OdeIntegrator.cpp:5227-5236` (`analyzeHybridSsa`), `cpp/engine/PsaSimulator.cpp:606-627, 1289-1297`
- **Root Cause**: `analyzeHybridSsa()` returns early with `hasRateRuleChannels = false` whenever `nativeEvents_.empty()`. For any SBML model with a `rateRule` and no native `bng3_events`, SSA and `CpuBatchSsaSimulator` treat the Atomizer-emitted `0 -> X expr TotalRate` channel as a discrete Gillespie propensity: negative `rateRule`s (`dX/dt = -10` or `-0.5*X`) are clamped to `0.0` (silently freezing `X`), nonlinear `rateRule`s run with wrong kinetics instead of failing closed, and positive parameter `rateRule`s (`dk/dt = 1`) turn into Poisson jump processes (biasing `E[A(t)]` by 2.58×). `PsaSimulator` never checks `isRateRuleChannel` at all.
- **Minimal Reproducer**:
```python
import tempfile, pathlib, numpy as np, _bionetgen_cpp as cpp
from bionetgen.sbml import sbml_to_bngl
sbml_neg = """<?xml version="1.0" encoding="UTF-8"?>
<sbml xmlns="http://www.sbml.org/sbml/level3/version2/core" level="3" version="2">
  <model id="rr_neg">
    <listOfCompartments><compartment id="C" spatialDimensions="3" size="1" constant="true"/></listOfCompartments>
    <listOfSpecies>
      <species id="X" compartment="C" initialAmount="100" hasOnlySubstanceUnits="true" boundaryCondition="true" constant="false"/>
      <species id="Y" compartment="C" initialAmount="100" hasOnlySubstanceUnits="true" boundaryCondition="false" constant="false"/>
    </listOfSpecies>
    <listOfRules><rateRule variable="X"><math xmlns="http://www.w3.org/1998/Math/MathML"><cn>-10</cn></math></rateRule></listOfRules>
    <listOfReactions><reaction id="R1" reversible="false">
      <listOfReactants><speciesReference species="Y" stoichiometry="1" constant="true"/></listOfReactants>
      <kineticLaw><math xmlns="http://www.w3.org/1998/Math/MathML"><apply><times/><cn>0.5</cn><ci>Y</ci></apply></math></kineticLaw>
    </reaction></listOfReactions>
  </model>
</sbml>"""
with tempfile.TemporaryDirectory() as d:
    p = pathlib.Path(d) / "rr_neg.xml"; p.write_text(sbml_neg)
    m = cpp.parse_string(sbml_to_bngl(str(p))); net = cpp.generate_network(m)
    print("ODE X:", cpp.simulate_ode(m, net, t_end=2.0, n_steps=4)["observables"]["X"])
    print("SSA X:", cpp.simulate_ssa(m, net, t_end=2.0, n_steps=4, seed=42)["observables"]["X"])
    print("PSA X:", cpp.simulate_psa(m, net, t_end=2.0, n_steps=4, poplevel=10, seed=42)["observables"]["X"])
```
- **Observed vs Expected**: Observed SSA, BatchSSA-CPU, and PSA all return `X = [100, 100, 100, 100, 100]` (frozen). Expected `[100, 95, 90, 85, 80]` (matching ODE & RoadRunner), and fail-closed on unsupported nonlinear/discrete-coupled `rateRule`s.
- **Suggested Fix Direction**: Remove the `if (nativeEvents_.empty()) return plan;` early exit in `analyzeHybridSsa()` and fail closed on `isRateRuleChannel` in `PsaSimulator::compile()`.

### F31. `MetalSsaBackend.mm` leaks all GPU `MTLBuffer`s, pipeline state, library, command queue, and `MTLDevice` on every call under Objective-C++ Manual Retain-Release
- **Severity**: Critical | **Category**: Crash/UB/Memory | **Status**: Reproduced
- **Location**: `cpp/engine/gpu/MetalSsaBackend.mm:611-725, 920-928, 1154`, `cpp/CMakeLists.txt:206`
- **Root Cause**: `MetalSsaBackend.mm` is compiled under Objective-C++ MRR (no `-fobjc-arc`). Every `newCommandQueue`, `newLibraryWithSource:`, `newFunctionWithName:`, `newComputePipelineStateWithFunction:`, `newBufferWithBytes:`, `newBufferWithLength:`, and `MTLCreateSystemDefaultDevice()` returns a +1 retained object that `@autoreleasepool` does not free. `MetalSimulatorImpl` has no destructor and `MetalSsaBackend::run` never releases its 7 per-run buffers.
- **Minimal Reproducer**:
```python
import os, gc, subprocess, _bionetgen_cpp as cpp
m = cpp.parse_string("begin model\nbegin molecule types\nA()\nB()\nend molecule types\nbegin seed species\nA() 100\nB() 0\nend seed species\nbegin observables\nMolecules A A()\nend observables\nbegin reaction rules\nA() -> B() 1.0\nend reaction rules\nend model")
net = cpp.generate_network(m)
rss = lambda: int(subprocess.check_output(["ps", "-o", "rss=", "-p", str(os.getpid())]).decode().strip()) / 1024.0
for i in range(1, 11):
    res = cpp.simulate_batch_ssa_gpu(m, net, batch_size=50000, t_end=1.0, n_steps=100, base_seed=i, backend="metal")
    del res; gc.collect()
    print(f"Call {i:2d}: {rss():.1f} MB")
```
- **Observed vs Expected**: Observed monotonic leak of ~78 MB/call (`27.2 MB -> 831.4 MB` in 10 calls). Expected bounded RSS.
- **Suggested Fix Direction**: Enable `-fobjc-arc` for `MetalSsaBackend.mm` in `cpp/CMakeLists.txt` or add RAII release wrappers and `~MetalSimulatorImpl()`.

### F32. `BatchVmCompiler::checkedFloat32Constant` permits subnormal float32 constants in functional rates, which Metal GPU silently flushes to `0.0f`
- **Severity**: High | **Category**: Numerical/Math | **Status**: Reproduced
- **Location**: `cpp/engine/BatchSsa.cpp:193-205` (compare `cpp/engine/BatchSsa.cpp:989-995`)
- **Root Cause**: Unlike mass-action rate constants (which reject subnormal float32 `< float::min()`), `checkedFloat32Constant` only rejects underflow all the way to `0.0f`, allowing subnormal constants (`1e-40`) into GPU VM bytecode. Metal flushes subnormals to `0.0f`, silently freezing reactions.
- **Minimal Reproducer**:
```python
import numpy as np, _bionetgen_cpp as cpp
bngl = """begin model
begin parameters
  k_sub 1e-40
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
  Molecules ObsA A()
end observables
begin functions
  rate_fn() = (k_sub * exp(80.0 + 0 * ObsA)) * exp(12.1034 + 0 * ObsA)
end functions
begin reaction rules
  A() -> B() rate_fn()
end reaction rules
end model"""
m = cpp.parse_string(bngl); net = cpp.generate_network(m)
print("GPU:", np.round(cpp.simulate_batch_ssa_gpu(m, net, batch_size=500, t_end=1.0, n_steps=2, base_seed=42, backend="metal")["observable_means"]["ObsA"], 2))
print("CPU:", np.round(cpp.simulate_batch_ssa_cpu(m, net, batch_size=500, t_end=1.0, n_steps=2, base_seed=42)["observable_means"]["ObsA"], 2))
```
- **Observed vs Expected**: Observed Metal GPU `[100.0, 100.0, 100.0]` vs CPU `[100.0, 60.79, 36.81]` (exact `[100, 60.65, 36.79]`). Expected fail closed to CPU.
- **Suggested Fix Direction**: Reject `0 < std::abs(value) < std::numeric_limits<float>::min()` in `checkedFloat32Constant`.

### F33. `PsaSimulator` silently ignores `K` and explicit substrate arguments on zero-order `Sat(...)` reactions (2× wrong rate & accepts invalid 2-arg `Sat`)
- **Severity**: High | **Category**: Semantic Correctness | **Status**: Reproduced
- **Location**: `cpp/engine/PsaSimulator.cpp:770-774, 1131-1157`
- **Root Cause**: `PsaSimulator::compile()` omits the `detectedKind == Saturation && argExprs.size() != 1 && reactantIndices.empty()` guard (present in `OdeIntegrator.cpp:2406-2410`). `computeScaledTypedPropensity` computes `nDenom = min(args.size()-1, 0) = 0` and returns `statFactor * args[0]`, dropping `K` and `ObsB` and also accepting invalid `0 -> A() Sat(50, 50)`.
- **Minimal Reproducer**:
```python
import numpy as np, _bionetgen_cpp as cpp
bngl = "begin model\nbegin molecule types\nA()\nB()\nend molecule types\nbegin seed species\nA() 0\nB() 50\nend seed species\nbegin observables\nMolecules ObsA A()\nMolecules ObsB B()\nend observables\nbegin reaction rules\n 0 -> A() Sat(50, 50, ObsB)\nend reaction rules\nend model"
m = cpp.parse_string(bngl); net = cpp.generate_network(m)
print("ODE:", cpp.simulate_ode(m, net, t_end=1.0, n_steps=2)["observables"]["ObsA"][-1])
print("PSA:", np.mean([cpp.simulate_psa(m, net, t_end=1.0, n_steps=2, poplevel=10, seed=s)["observables"]["ObsA"][-1] for s in range(1, 101)]))
```
- **Observed vs Expected**: Observed PSA mean `49.98` vs exact/ODE `25.00` (2× too high).
- **Suggested Fix Direction**: Match `OdeIntegrator.cpp:2406-2410` so zero-order `Sat` with `argExprs.size() != 1` falls through to functional expression evaluation.

### F34. `FlattenedReactionNetwork` (GPU Batch SSA) and `PsaSimulator` silently round fractional non-participating constant species to integers, corrupting observable-dependent rates
- **Severity**: High | **Category**: Silent Data Loss | **Status**: Reproduced
- **Location**: `cpp/engine/BatchSsa.cpp:873-877`, `cpp/engine/PsaSimulator.cpp:1467-1470`
- **Root Cause**: Unlike `OdeIntegrator::integrateSSA` (`OdeIntegrator.cpp:10035`), both `FlattenedReactionNetwork` and `PsaSimulator` unconditionally round all species amounts, turning `$C() 0.4` into `0`.
- **Minimal Reproducer**:
```python
import numpy as np, _bionetgen_cpp as cpp
bngl = "begin model\nbegin molecule types\nA()\nB()\nC()\nend molecule types\nbegin seed species\nA() 100\nB() 0\n$C() 0.4\nend seed species\nbegin observables\nMolecules ObsA A()\nMolecules ObsC C()\nend observables\nbegin functions\nrate_fn() = 1.0 + ObsC\nend functions\nbegin reaction rules\nA() -> B() rate_fn()\nend reaction rules\nend model"
m = cpp.parse_string(bngl); net = cpp.generate_network(m)
print("CPU:", cpp.simulate_batch_ssa_cpu(m, net, batch_size=500, t_end=1.0, n_steps=2, base_seed=42)["observable_means"]["ObsA"][-1])
print("GPU:", cpp.simulate_batch_ssa_gpu(m, net, batch_size=500, t_end=1.0, n_steps=2, base_seed=42, backend="metal")["observable_means"]["ObsA"][-1])
print("PSA:", np.mean([cpp.simulate_psa(m, net, t_end=1.0, n_steps=2, poplevel=10, seed=s)["observables"]["ObsA"][-1] for s in range(1, 101)]))
```
- **Observed vs Expected**: Observed GPU `36.70` / PSA `36.77` vs exact/ODE/CPU `24.66` (~49% error).
- **Suggested Fix Direction**: In `PsaSimulator`, only round species participating in reactions; in `FlattenedReactionNetwork`, fail closed to CPU if any non-participating species has fractional initial count.

### F35. `PlaSimulator` and `PsaSimulator` do not validate initial species counts, silently accepting negative/`NaN` values — and `PsaSimulator` fabricates phantom product molecules from `NaN` reactants
- **Severity**: High | **Category**: Numerical/Math | **Status**: Reproduced
- **Location**: `cpp/engine/PlaSimulator.cpp:1032-1035`, `cpp/engine/PsaSimulator.cpp:1094-1108, 1467-1470, 1589-1632`
- **Root Cause**: Neither simulator checks finite non-negative initial counts. In `PsaSimulator`, `NaN` bypasses all `<= 0.0` guards, causing `selectNextRxn()` to fire reaction `0` and increment products by `+1` on every output interval.
- **Minimal Reproducer**:
```python
import _bionetgen_cpp as cpp
bngl = "begin model\nbegin parameters\nbad ln(-1)\nend parameters\nbegin molecule types\nA()\nB()\nend molecule types\nbegin seed species\nA() bad\nB() 0\nend seed species\nbegin observables\nMolecules ObsA A()\nMolecules ObsB B()\nend observables\nbegin reaction rules\nA() -> B() 1.0\nend reaction rules\nend model"
m = cpp.parse_string(bngl); net = cpp.generate_network(m)
print("PLA:", cpp.simulate_pla(m, net, t_end=1.0, n_steps=2, seed=42)["observables"])
print("PSA:", cpp.simulate_psa(m, net, t_end=1.0, n_steps=2, poplevel=10, seed=42)["observables"])
```
- **Observed vs Expected**: Observed PLA returns `NaN`; PSA fabricates `ObsB = [0., 1., 2.]`. Expected error matching SSA (`requires finite non-negative initial species counts`).
- **Suggested Fix Direction**: Validate `std::isfinite(amt) && amt >= 0.0` in both simulators and guard `!std::isfinite(rate)` in `computeScaledElementaryPropensity`.

### F36. `PsaSimulator` emits duplicate non-increasing timestamps when `max_sim_steps` terminates a trajectory early
- **Severity**: Medium | **Category**: Semantic Correctness | **Status**: Reproduced
- **Location**: `cpp/engine/PsaSimulator.cpp:1673-1700`
- **Root Cause**: When `max_sim_steps` stops early at `t < tEnd`, lines 1695–1700 pad remaining rows by repeatedly pushing `result.timePoints.back()`, producing duplicate timestamps `[0.0, 5.685e-3, 5.685e-3, ...]` instead of stopping at termination time like SSA.
- **Suggested Fix Direction**: Remove the duplicate-timestamp padding loop on `hitMaxSteps`.

### F37. `PsaSimulator` rejects prefactor-multiplied `Sat`/`MM`/`Hill` rules (`2 * Sat(50, 20)`) because `typedKind` is `Expression`, skipping `stripTypedRateLawPrefactor()`
- **Severity**: Medium | **Category**: Semantic Correctness | **Status**: Reproduced
- **Location**: `cpp/engine/PsaSimulator.cpp:696-757`
- **Root Cause**: When `CompiledRateLaw::compile()` returns `RateLawKind::Expression`, `typedKind.has_value()` is `true`, so the `else` branch calling `stripTypedRateLawPrefactor()` is skipped and PSA throws `Function 'Sat' expects 3 argument(s)`, whereas ODE and SSA succeed.
- **Suggested Fix Direction**: Run `stripTypedRateLawPrefactor()` before the `typedKind` check and fall through whenever `typedKind` is `Expression`.

### F38. Zero-species models with `batch_size > 0` bypass `integrateBatchSSA()`, and `CpuBatchSsaSimulator` lacks `batch_size > 0` / `t_end >= t_start` validation
- **Severity**: Medium | **Category**: API/Binding | **Status**: Reproduced
- **Location**: `cpp/engine/OdeIntegrator.cpp:6208-6218, 6477-6520`, `cpp/engine/BatchSsa.cpp:1053-1057, 1196-1200`
- **Root Cause**: `nSpecies_ == 0` runs before the `batchSize > 0` dispatch at line 6776, so 0-species batched SSA ignores `batch_size` (returning `batch_size: 0`) or crashes on event parameter assignments. Separately, `CpuBatchSsaSimulator` does not validate `batchSize > 0` or finite `tEnd >= tStart`, silently returning backwards time grids `[5., 3., 1.]` and `NaN` means.
- **Suggested Fix Direction**: Guard the `nSpecies_ == 0` branch with `options.batchSize == 0`, and add `batchSize >= 1` / finite `tEnd >= tStart` checks in `CpuBatchSsaSimulator`.

---

## Section 5: Embedded NFsim (`NFcore`) & `NFnext`

### F39. NFcore: Orphaned `MappingSet`s & use-after-destroy phantom firings in `BasicRxnClass::remove` and `DORRxnClass::remove`
- **Severity**: Critical | **Category**: Crash/UB/Memory & State Corruption | **Status**: Reproduced
- **Location**: `cpp/nfsim/NFreactions/reactions/reaction.cpp:1005-1012` (`BasicRxnClass::remove`), `cpp/nfsim/NFreactions/reactions/DORreaction.cpp:325-339` (`DORRxnClass::remove`), `cpp/nfsim/NFcore/NFcore.hh:2181-2236`
- **Root Cause**: When a molecule participates in a reaction via multiple `MappingSet`s (`{id1, id2}` in `m->rxnListMappings`), both `remove()` implementations remove only `*mappingIds->begin()` via `getRxnListMappingId(rxnIndex)` and then clear the entire set with `NOT_IN_RXN`. All remaining `MappingSet`s stay permanently leaked in `ReactantList`/`ReactantTree` with dangling pointers to the destroyed/recycled `Molecule`, firing indefinitely after zero valid reactants remain.
- **Minimal Reproducer**:
```python
import tempfile, os, bionetgen
bngl = """begin model
begin parameters
  kd 1000.0
  kp 10.0
end parameters
begin molecule types
  A(b,b,c~u~p)
  P()
end molecule types
begin seed species
  A(b!1,b,c~u).A(b!1,b!2,c~u).A(b!2,b,c~u) 50
  P() 0
end seed species
begin observables
  Molecules Amid A(b!+,b!+)
  Molecules Ptot P()
end observables
begin reaction rules
  A(b!1,c~u).A(b!1,c~u) -> A(b!1,c~p).A(b!1,c~p) + P() kp
  A(b!+,b!+) -> 0 kd DeleteMolecules
end reaction rules
end model"""
with tempfile.TemporaryDirectory() as d:
    p = os.path.join(d, "m.bngl"); open(p, "w").write(bngl)
    m = bionetgen.load(p)
    for meth in ["ode", "nfnext", "nfcore"]:
        kw = dict(method=meth, t_end=2.0, n_steps=4)
        if meth != "ode": kw["seed"] = 1
        r = m.simulate(**kw)
        print(meth, "Amid(2)=", r.observables["Amid"][-1], "Ptot(2)=", r.observables["Ptot"][-1])
```
- **Observed vs Expected**: Observed NFcore `Amid = 0.0, Ptot = 888.0` (and `3376.0` for DOR local-function variant). Expected `Ptot ≈ 1.0` (ODE `1.0`, NFnext `0.0`).
- **Suggested Fix Direction**: Loop `while (m->getRxnListMappingId(rxnIndex) >= 0)` removing every mapping ID and calling `deleteRxnListMappingId(rxnIndex, id)` in both `BasicRxnClass::remove` and `DORRxnClass::remove`.

### F40. NFcore: `TemplateMolecule::compare` wipes `isMatchedTo` mid-match on disjoint (`connectedTo`) patterns, violating subgraph injectivity
- **Severity**: Critical | **Category**: Semantic Correctness | **Status**: Reproduced
- **Location**: `cpp/nfsim/NFcore/templateMolecule.cpp:1502-1515, 1913, 1966, 1993-2001`
- **Root Cause**: Line 1503 defines `isRealHead` to distinguish the outermost disjoint match from nested `connectedTo` calls, yet lines 1913, 1966, and 1993 still check `if (head)`. When `connectedTo[0]` succeeds, it wipes `isMatchedTo = 0` for every molecule in the complex so `connectedTo[1]` illegally re-matches the exact same single molecule.
- **Minimal Reproducer**:
```python
import tempfile, os, bionetgen
bngl = """begin model
begin parameters
  k 2.0
end parameters
begin molecule types
  X(s,r~u~p)
  S(x,a1)
  A(s,p~u~p,q~u~p)
end molecule types
begin seed species
  X(s!1,r~u).S(x!1,a1!2).A(s!2,p~u,q~u) 100
end seed species
begin observables
  Molecules X_p X(r~p)
end observables
begin reaction rules
  X(r~u).A(p~u).A(q~u) -> X(r~p).A(p~u).A(q~u) k
end reaction rules
end model"""
with tempfile.TemporaryDirectory() as d:
    p = os.path.join(d, "m.bngl"); open(p, "w").write(bngl)
    m = bionetgen.load(p)
    for meth in ["ode", "nfnext", "nfcore"]:
        kw = dict(method=meth, t_end=2.0, n_steps=4)
        if meth != "ode": kw["seed"] = 1
        print(meth, float(m.simulate(**kw).observables["X_p"][-1]))
```
- **Observed vs Expected**: Observed NFcore `X_p = 96.0`. Expected `0.0` (ODE/SSA/NFnext all `0.0`; complex has only one `A`).
- **Suggested Fix Direction**: Replace `if (head)` with `if (isRealHead)` at lines 1913, 1966, and 1993, and verify backtracking across multiple `connectedTo` peers.

### F41. NFcore: `perComplexRateFactorSum` drops nonzero molecule-scoped local function matches on pure-context catalysts
- **Severity**: High | **Category**: Semantic Correctness | **Status**: Reproduced
- **Location**: `cpp/nfsim/NFcore/reactionClass.cpp:283-290`, `cpp/nfsim/NFreactions/reactions/DORreaction.cpp:780-782`, `cpp/nfsim/NFreactions/reactions/reaction.cpp:73-86, 146-167`
- **Root Cause**: `contextCountsPerComplex[i]` is set unconditionally for pure-context reactants even when a DOR reactant carries a molecule-scoped local function (`%x`). `perComplexRateFactorSum` deduplicates by complex ID, keeping only the arbitrary first `MappingSet` and discarding all others. If the first molecule evaluates to `0.0`, propensity collapses to `0.0`.
- **Minimal Reproducer**:
```python
import tempfile, os, bionetgen
bngl = """begin model
begin parameters
  kp 10.0
end parameters
begin molecule types
  A(b,p~u~p)
  B(a,a)
  P()
end molecule types
begin seed species
  A(b!1,p~p).B(a!1,a!2).A(b!2,p~u) 50
  P() 0
end seed species
begin observables
  Molecules Au A(p~u)
  Molecules Ptot P()
end observables
begin functions
  f(x) = kp * Au(x)
end functions
begin reaction rules
  B(a!1).A(b!1)%x -> B(a!1).A(b!1) + P() f(x)
end reaction rules
end model"""
with tempfile.TemporaryDirectory() as d:
    p = os.path.join(d, "m.bngl"); open(p, "w").write(bngl)
    m = bionetgen.load(p)
    for meth in ["ode", "ssa", "nfnext", "nfcore"]:
        kw = dict(method=meth, t_end=1.0, n_steps=5)
        if meth != "ode": kw["seed"] = 1
        print(meth, float(m.simulate(**kw).observables["Ptot"][-1]))
```
- **Observed vs Expected**: Observed NFcore `Ptot = 0.0`. Expected `~500.0` (ODE `500.0`, SSA `507.0`, NFnext `474.0`).
- **Suggested Fix Direction**: Only enable `contextCountsPerComplex` on pure-context DOR reactants when all local function scopes on that reactant are species-scoped rather than molecule-scoped.

### F42. NFcore: Bimolecular binding omits species-level compartment check, illegally fusing two distinct 2D membranes
- **Severity**: High | **Category**: Semantic Correctness | **Status**: Reproduced
- **Location**: `cpp/nfsim/NFreactions/transformations/transformationSet.cpp:1830, 2034-2085`, `cpp/nfsim/NFcore/reactionClass.cpp:864-896`
- **Root Cause**: `TransformationSet::checkProductFilters` early-returns `true` when `productFilters.empty() && !hasMoveTransformFlag`. Bimolecular binding without transport (`A(b)@CP + B(a)@CP -> A(b!1)@CP.B(a!1)@CP`) never checks enclosing complexes' 2D membrane anchors, illegally fusing `R@PM.A@CP` and `E@EM.B@CP` into an impossible species anchored in two membranes.
- **Minimal Reproducer**:
```python
import tempfile, os, bionetgen
bngl = """begin model
begin parameters
  k 1.0
end parameters
begin compartments
  EC 3 10
  PM 2 1 EC
  CP 3 1 PM
  EM 2 1 CP
  EN 3 1 EM
end compartments
begin molecule types
  R(a)
  A(r,b)
  E(b)
  B(e,a)
end molecule types
begin seed species
  R(a!1)@PM.A(r!1,b)@CP 50
  E(b!1)@EM.B(e!1,a)@CP 50
end seed species
begin observables
  Molecules Illegal_AB A(b!1).B(a!1)
end observables
begin reaction rules
  A(b)@CP + B(a)@CP -> A(b!1)@CP.B(a!1)@CP k
end reaction rules
end model"""
with tempfile.TemporaryDirectory() as d:
    p = os.path.join(d, "m.bngl"); open(p, "w").write(bngl)
    m = bionetgen.load(p)
    for meth in ["ode", "ssa", "nfnext", "nfcore"]:
        kw = dict(method=meth, t_end=1.0, n_steps=5)
        if meth != "ode": kw["seed"] = 1
        print(meth, float(m.simulate(**kw).observables["Illegal_AB"][-1]))
```
- **Observed vs Expected**: Observed NFcore `Illegal_AB = 49.0`. Expected `0.0` (ODE/SSA/NFnext all `0.0`).
- **Suggested Fix Direction**: Validate species-level compartment compatibility across reactant complexes before firing multi-reactant rules in compartmentalized models.

### F43. NFcore: Elementary zero-order `TotalRate` synthesis rules still receive compartment volume scaling (`V`-fold rate error)
- **Severity**: High | **Category**: Numerical/Math | **Status**: Reproduced
- **Location**: `cpp/nfsim/NFinput/NFinput_reactions_fromCompiled.cpp:4062-4063`, `cpp/nfsim/NFinput/NFinput_fromAst.cpp:6093-6094`, `cpp/nfsim/NFinput/NFinput.cpp:5063-5072`, `cpp/nfsim/NFcore/reactionClass.cpp:573-585`
- **Root Cause**: All three NFsim loaders omit `!TotalRate` on the zero-order (`0 -> C()@CP ks TotalRate`) branch and call `applyZeroOrderVolumeScaling`, multiplying `BasicRxnClass::baseRate` by `V_CP`.
- **Minimal Reproducer**:
```python
import tempfile, os, numpy as np, bionetgen
bngl = "begin model\nbegin parameters\n ks 10.0\nend parameters\nbegin compartments\n CP 3 10\nend compartments\nbegin molecule types\n C()\nend molecule types\nbegin seed species\n C()@CP 0\nend seed species\nbegin observables\n Molecules Ctot C()\nend observables\nbegin reaction rules\n 0 -> C()@CP ks TotalRate\nend reaction rules\nend model"
with tempfile.TemporaryDirectory() as d:
    p = os.path.join(d, "m.bngl"); open(p, "w").write(bngl)
    m = bionetgen.load(p)
    print("ODE   :", float(m.simulate(method="ode", t_end=1.0, n_steps=5).observables["Ctot"][-1]))
    print("NFcore:", np.mean([float(m.simulate(method="nfcore", t_end=1.0, n_steps=5, seed=s).observables["Ctot"][-1]) for s in range(1, 16)]))
```
- **Observed vs Expected**: Observed NFcore mean `96.73` (`10 * V_CP = 100.0`, 10× error). Expected `10.0` (ODE `10.0`, SSA `9.80`, NFnext `8.87`).
- **Suggested Fix Direction**: Guard `applyZeroOrderVolumeScaling` with `!totalRateFlag` in all loaders and inside `ReactionClass::applyZeroOrderVolumeScaling`.

### F44. NFnext: `modelCanFormCycle` misses multi-bond ring formation across `DifferentComplex` reactants, bypassing `+` product molecularity checks
- **Severity**: Critical | **Category**: Semantic Correctness | **Status**: Reproduced
- **Location**: `cpp/nfnext/src/from_bng.cpp:5469-5499, 5676, 7250`
- **Root Cause**: `modelCanFormCycle` inspects each `Bind` action between existing reactant nodes independently against `DifferentComplex`. Simultaneous double-bond binding (`A(b,c) + B(a,d) -> A(b!1,c!2).B(a!1,d!2)`) satisfies `diffComplex == true` for each individual `Bind`, leaving `modelCanFormCycle == false` and skipping `stillConnectedWithoutBond` during unbinding.
- **Minimal Reproducer**:
```python
import tempfile, os, bionetgen
bngl = """begin model
begin parameters
  kf 0.1
  kr 2.0
end parameters
begin molecule types
  A(b,c)
  B(a,d)
end molecule types
begin seed species
  A(b,c) 50
  B(a,d) 50
end seed species
begin observables
  Species SingleBound A(b,c!1).B(a,d!1)
end observables
begin reaction rules
  A(b,c) + B(a,d) -> A(b!1,c!2).B(a!1,d!2) kf
  A(b!1).B(a!1) -> A(b) + B(a) kr
end reaction rules
end model"""
with tempfile.TemporaryDirectory() as d:
    p = os.path.join(d, "m.bngl"); open(p, "w").write(bngl)
    m = bionetgen.load(p)
    for meth in ["ode", "ssa", "nfcore", "nfnext"]:
        kw = dict(method=meth, t_end=2.0, n_steps=5)
        if meth != "ode": kw["seed"] = 1
        print(meth, float(m.simulate(**kw).observables["SingleBound"][-1]))
```
- **Observed vs Expected**: Observed NFnext `SingleBound = 42.6` (mean over 15 seeds). Expected `0.0` (ODE/SSA/NFcore all `0.0`).
- **Suggested Fix Direction**: Track reactant connected components with union-find across all `Bind` actions in a rule (or set `modelCanFormCycle = true` when a rule has `>= 2` `Bind` actions forming a cycle).

### F45. NFnext: `violatesTransportHierarchy` both falsely rejects valid transmembrane 3D→3D transport and falsely accepts illegal 2D→3D transport
- **Severity**: Critical | **Category**: Semantic Correctness | **Status**: Reproduced
- **Location**: `cpp/nfnext/src/from_bng.cpp:5437-5465` (`violatesTransportHierarchy`)
- **Root Cause**: In the non-`MoveConnected` branch: (1) for 3D→3D moves (`A()@EC -> A()@CP`), line 5452 rejects if *any* member in the complex is in a separated 3D volume, falsely rejecting valid transmembrane complexes `L@EC.R@PM.A@CP`; (2) lines 5441–5446 execute `if (!is3DMove && !is2DMove) continue;`, completely skipping validation on 2D→3D moves (`A()@PM -> A()@CP`) and illegally creating direct `L@EC–A@CP` bonds with no intervening 2D surface.
- **Minimal Reproducer**:
```python
import tempfile, os, bionetgen
bngl_valid = "begin model\nbegin parameters\n k 1.0\nend parameters\nbegin compartments\n EC 3 10\n PM 2 1 EC\n CP 3 1 PM\nend compartments\nbegin molecule types\n L(r)\n R(l,a)\n A(r)\nend molecule types\nbegin seed species\n L(r!1)@EC.R(l!1,a!2)@PM.A(r!2)@EC 100\nend seed species\nbegin observables\n Molecules A_CP A()@CP\nend observables\nbegin reaction rules\n A()@EC -> A()@CP k\nend reaction rules\nend model"
bngl_illegal = "begin model\nbegin parameters\n k 1.0\nend parameters\nbegin compartments\n EC 3 10\n PM 2 1 EC\n CP 3 1 PM\nend compartments\nbegin molecule types\n L(r)\n A(r)\nend molecule types\nbegin seed species\n L(r!1)@EC.A(r!1)@PM 100\nend seed species\nbegin observables\n Molecules Illegal L(r!1)@EC.A(r!1)@CP\nend observables\nbegin reaction rules\n A()@PM -> A()@CP k\nend reaction rules\nend model"
for name, src, obs in [("Valid 3D->3D", bngl_valid, "A_CP"), ("Illegal 2D->3D", bngl_illegal, "Illegal")]:
    with tempfile.TemporaryDirectory() as d:
        p = os.path.join(d, "m.bngl"); open(p, "w").write(src)
        m = bionetgen.load(p)
        print(name, "ODE:", float(m.simulate(method="ode", t_end=2.0, n_steps=5).observables[obs][-1]),
              "NFnext:", float(m.simulate(method="nfnext", t_end=2.0, n_steps=5, seed=1).observables[obs][-1]))
```
- **Observed vs Expected**: Valid 3D→3D: NFnext `0.0` vs ODE `86.47` (NFcore `87.13`). Illegal 2D→3D: NFnext `84.0` vs ODE/NFcore `0.0`.
- **Suggested Fix Direction**: Reuse the exact post-reaction component topology validator (lines 5372–5433) for all molecule transport moves regardless of source/destination dimension.

### F46. NFnext: `evaluateObservableLocally` violates molecule-scoped local observable root semantics
- **Severity**: High | **Category**: Semantic Correctness | **Status**: Reproduced
- **Location**: `cpp/nfnext/src/from_bng.cpp:4798-4837` (lines 4806–4812)
- **Root Cause**: When `moleculeScope == true`, `evaluateObservableLocally` counts any embedding where `anchor` appears *anywhere* in `lm.particles()` instead of requiring `lm.particles().front() == anchor` (the head molecule of the observable pattern). This causes non-head patterns (`BAp = B(a!1,p~p).A(b!1)` on `A%x`) to evaluate to `1` instead of `0`, and double-counts symmetric patterns (`AA = A(b!1).A(b!1)`).
- **Minimal Reproducer**:
```python
import tempfile, os, numpy as np, bionetgen
bngl = """begin model
begin parameters
  k0 0.5
end parameters
begin molecule types
  A(b,p~u~p)
  B(a,p~u~p)
end molecule types
begin seed species
  A(b!1,p~u).B(a!1,p~p) 100
end seed species
begin observables
  Molecules BAp B(a!1,p~p).A(b!1)
  Molecules Ap A(p~p)
end observables
begin functions
  f_mol(x) = k0 * (1 + 4*BAp(x))
end functions
begin reaction rules
  A(p~u)%x -> A(p~p)%x f_mol(x)
end reaction rules
end model"""
with tempfile.TemporaryDirectory() as d:
    p = os.path.join(d, "m.bngl"); open(p, "w").write(bngl)
    m = bionetgen.load(p)
    print("ODE:", float(m.simulate(method="ode", t_end=1.0, n_steps=5).observables["Ap"][-1]))
    print("NFnext:", np.mean([float(m.simulate(method="nfnext", t_end=1.0, n_steps=5, seed=s).observables["Ap"][-1]) for s in range(1, 21)]))
```
- **Observed vs Expected**: Observed NFnext `92.00 +/- 0.42` vs ODE `39.35` (SSA `41.05`, NFcore `38.25`; 125σ divergence). Symmetric `AA(x)` on trimer gives `125.60` vs ODE `102.06` (26σ).
- **Suggested Fix Direction**: Require `!lm.particles().empty() && lm.particles().front() == anchor` and divide only by head-fixing automorphisms.

### F47. NFnext: `populationCombinationFactor` unconditionally divides by `stoich!`, causing `k!`-fold error on asymmetric multi-copy population rules
- **Severity**: High | **Category**: Numerical/Math | **Status**: Reproduced
- **Location**: `cpp/nfnext/src/from_bng.cpp:4971-4989, 6804-6814`
- **Root Cause**: `populationCombinationFactor` always computes `n*(n-1)*.../(stoich!)` regardless of whether reactant slots are interchangeable under the rule's actions. For catalytic/asymmetric `PA() + PA() -> PA() + PB() k`, the true propensity is `k * n * (n - 1)` (ordered pairs), not `k * n * (n - 1) / 2`.
- **Minimal Reproducer**:
```python
import tempfile, os, numpy as np, bionetgen
bngl = "begin model\nbegin parameters\n k 0.005\nend parameters\nbegin molecule types\n A()\n B()\nend molecule types\nbegin population types\n PA()\n PB()\nend population types\nbegin seed species\n PA() 100\n PB() 0\nend seed species\nbegin observables\n Molecules PAtot PA()\nend observables\nbegin reaction rules\n PA() + PA() -> PA() + PB() k\nend reaction rules\nend model"
with tempfile.TemporaryDirectory() as d:
    p = os.path.join(d, "m.bngl"); open(p, "w").write(bngl)
    m = bionetgen.load(p)
    print("ODE   :", float(m.simulate(method="ode", t_end=1.0, n_steps=5).observables["PAtot"][-1]))
    print("NFnext:", np.mean([float(m.simulate(method="nfnext", t_end=1.0, n_steps=5, seed=s).observables["PAtot"][-1]) for s in range(1, 26)]))
```
- **Observed vs Expected**: Observed NFnext `PAtot(1) = 80.24 +/- 0.72` (exact 2× slower rate). Expected `66.67` (ODE `66.67`, SSA `66.76`, NFcore `67.16`).
- **Suggested Fix Direction**: Compute the falling factorial and divide only by interchangeable-slot symmetry factors (`g!` per interchangeable group + `symmetry_divisor`).

### F48. NFnext: Species-scoped (`%x::`) pure-context catalyst rules skip `reactantMatchOnce`, causing `m`-fold propensity over-counting
- **Severity**: High | **Category**: Semantic Correctness | **Status**: Reproduced
- **Location**: `cpp/nfnext/src/from_bng.cpp:2042-2082` (lines 2072–2081)
- **Root Cause**: `addDirection` skips setting `reactantMatchOnce[pi] = true` whenever `direction.localScopes` has *any* scope on pattern `pi`, without distinguishing `LocalScopeKind::Species` (`%x::`, identical across all embeddings in a complex) from `LocalScopeKind::Molecule` (`%x`).
- **Minimal Reproducer**:
```python
import tempfile, os, numpy as np, bionetgen
bngl = """begin model
begin parameters
  kp 1.0
end parameters
begin molecule types
  A(b)
  B(a,a)
  P()
end molecule types
begin seed species
  A(b!1).B(a!1,a!2).A(b!2) 50
  P() 0
end seed species
begin observables
  Molecules Atot A()
  Molecules Ptot P()
end observables
begin functions
  f(x) = kp * (1 + Atot(x))
end functions
begin reaction rules
  %x::B(a!1).A(b!1) -> B(a!1).A(b!1) + P() f(x)
end reaction rules
end model"""
with tempfile.TemporaryDirectory() as d:
    p = os.path.join(d, "m.bngl"); open(p, "w").write(bngl)
    m = bionetgen.load(p)
    print("ODE   :", float(m.simulate(method="ode", t_end=1.0, n_steps=5).observables["Ptot"][-1]))
    print("NFnext:", np.mean([float(m.simulate(method="nfnext", t_end=1.0, n_steps=5, seed=s).observables["Ptot"][-1]) for s in range(1, 26)]))
```
- **Observed vs Expected**: Observed NFnext `305.92 +/- 3.45` (2× over-count). Expected `150.0` (ODE `150.0`, SSA `153.40`, NFcore `149.24`).
- **Suggested Fix Direction**: Only skip `reactantMatchOnce[pi] = true` when pattern `pi` carries a `LocalScopeKind::Molecule` scope.

---

## Section 6: C++ I/O Writers/Readers & pybind11 Bindings

### F49. `SbmlReader` drops parentheses on MathML `<times/>` and unary `<minus/>`, corrupting operator precedence (`1/(k1*k2)` → `(1/k1)*k2`, 25× error)
- **Severity**: Critical | **Category**: Semantic Correctness | **Status**: Reproduced
- **Location**: `cpp/io/SbmlReader.cpp:455-467` (`mathExpression`)
- **Root Cause**: `<times/>` returns unparenthesized `join(args, "*")` and unary `<minus/>` returns unparenthesized `"-" + args[0]`. Enclosing `<divide/>` and `<power/>` concatenate those strings verbatim, lowering `1/(k1*k2)` to `(1/k1*k2)` = `(1/k1)*k2`, `(a*b)^2` to `(a*b^2)`, and `(-x)^2` to `(-x^2)`.
- **Minimal Reproducer**:
```python
import tempfile, os, bionetgen, roadrunner
sbml_xml = """<?xml version="1.0" encoding="UTF-8"?>
<sbml xmlns="http://www.sbml.org/sbml/level3/version2/core" level="3" version="2">
  <model id="prec_bug" substanceUnits="item" timeUnits="second" extentUnits="item">
    <listOfCompartments><compartment id="C" spatialDimensions="3" size="1" constant="true"/></listOfCompartments>
    <listOfSpecies>
      <species id="A" compartment="C" initialAmount="10" hasOnlySubstanceUnits="true" boundaryCondition="false" constant="false"/>
      <species id="B" compartment="C" initialAmount="0" hasOnlySubstanceUnits="true" boundaryCondition="false" constant="false"/>
    </listOfSpecies>
    <listOfParameters><parameter id="k1" value="2" constant="true"/><parameter id="k2" value="5" constant="true"/></listOfParameters>
    <listOfReactions><reaction id="R1" reversible="false">
      <listOfReactants><speciesReference species="A" stoichiometry="1" constant="true"/></listOfReactants>
      <listOfProducts><speciesReference species="B" stoichiometry="1" constant="true"/></listOfProducts>
      <kineticLaw><math xmlns="http://www.w3.org/1998/Math/MathML">
        <apply><times/><apply><divide/><cn>1</cn><apply><times/><ci>k1</ci><ci>k2</ci></apply></apply><ci>A</ci></apply>
      </math></kineticLaw>
    </reaction></listOfReactions>
  </model>
</sbml>"""
print("RoadRunner:", roadrunner.RoadRunner(sbml_xml).simulate(0, 1, 11)[-1])
with tempfile.TemporaryDirectory() as td:
    xp = os.path.join(td, "m.xml"); open(xp, "w").write(sbml_xml)
    bp = os.path.join(td, "run.bngl"); open(bp, "w").write(f'readFile({{file=>"{xp}"}})\nsimulate({{method=>"ode",t_end=>1,n_steps=>10}})\n')
    print("BNG3:", list(bionetgen.run(bp, out=td, suppress=True).cdats.values())[0][-1])
```
- **Observed vs Expected**: Observed `A(1) = 0.820850` (rate `2.5*A`, 25× error). Expected (RoadRunner / exact): `A(1) = 9.048374` (rate `0.1*A`).
- **Suggested Fix Direction**: Wrap multi-arg `<times/>` and unary `<minus/>` in `parenthesized(...)`.

### F50. `SbmlReader` lowers n-ary MathML relational operators (`<lt/>`, `<leq/>`, `<gt/>`, `<geq/>`, `<eq/>`) into invalid chained binary comparisons
- **Severity**: High | **Category**: Semantic Correctness | **Status**: Reproduced
- **Location**: `cpp/io/SbmlReader.cpp:468-476` (`mathExpression`)
- **Root Cause**: MathML `<lt/>(0, x, 2)` means `(0 < x) && (x < 2)`, but `SbmlReader.cpp:473-475` emits `(0<x<2)`. In BNGL's left-associative evaluator, `(0 < 5) < 2` evaluates `1 < 2 = 1` (true) instead of `0` (false).
- **Minimal Reproducer**: `<piecewise><piece><cn>2</cn><apply><lt/><cn>0</cn><ci>x</ci><cn>2</cn></apply></piece><otherwise><cn>0</cn></otherwise></piecewise>` with `x = 5`, `A(0) = 10` imported via `readFile`.
- **Observed vs Expected**: Observed `A(1) = 1.353353` (rate = `2`). Expected (RoadRunner): `A(1) = 10.0` (rate = `0`).
- **Suggested Fix Direction**: Emit pairwise conjunctions `((a op b) && (b op c) && ...)` when relational operators have `args.size() > 2`.

### F51. `SbmlReader` clobbers dynamic `<assignmentRule>` compartments with static initial `size` in kinetic laws
- **Severity**: High | **Category**: Semantic Correctness | **Status**: Reproduced
- **Location**: `cpp/io/SbmlReader.cpp:1077-1085, 1720-1727`
- **Root Cause**: `lowerSbmlReactionRate()` maps every `compId` in `result.compartmentSizes` to its static `t = 0` numeric size inside `idSubs`, overwriting `<assignmentRule variable="C">1 + time</assignmentRule>` with `1.0` in kinetic laws and downstream rules.
- **Observed vs Expected**: For `C(t) = 1 + t`, `rate = k * C * A`, `A(0) = 10`: Observed `A(1) = 3.678794` (`10*exp(-1)`). Expected (RoadRunner / exact): `A(1) = 2.231325` (`10*exp(-1.5)`).
- **Suggested Fix Direction**: Track assignment-rule-driven compartment IDs and map them to `compId + "()"` rather than static `compSize`.

### F52. `NetWriter` silently annihilates compound rate laws referencing time-dependent parameters to `rateLaw1 = 0`
- **Severity**: High | **Category**: Silent Data Loss / Export/Round-Trip | **Status**: Reproduced
- **Location**: `cpp/io/NetWriter.cpp:2225-2249` (`NetWriter::buildDerivedRateParams`)
- **Root Cause**: `isDynamicRateExpression` checks for direct `time` identifiers but never checks `model.getParameters().isTimeDependent(ident)`. For `p = 1 + time` and rule `A() -> B() 2 * p`, `NetWriter` tries to statically fold `2 * p`, fails, and silently emits `3 rateLaw1 0` in the `.net` file. Re-importing `.net` zeroes the reaction completely.
- **Observed vs Expected**: Native ODE `A(2) = 0.033546` (`100*exp(-8)`). `.net` round-trip `A(2) = 100.0` (reaction completely zeroed).
- **Suggested Fix Direction**: Check `model.getParameters().isTimeDependent(current.name())` inside `referencesSimulationTime()` in `buildDerivedRateParams()`.

### F53. Code exporters (`PythonExportWriter`, `MatlabWriter`, `CppExportWriter`, `MexWriter`) and `jax_ode_flatten` silently freeze dynamic compartment volumes at `t = 0`
- **Severity**: High | **Category**: Numerical/Math / Semantic Correctness | **Status**: Reproduced
- **Location**: `cpp/io/PythonExportWriter.cpp:574-579`, `cpp/io/MatlabWriter.cpp:671-676`, `cpp/io/CppExportWriter.cpp:586-591`, `cpp/io/MexWriter.cpp:536-541`, `cpp/bindings/bind_engine.cpp:713-726`
- **Root Cause**: All four code exporters and `jax_ode_flatten` call only `NetWriter::computeUnitConversionFactor(...)` (evaluated statically at `t = 0`) instead of `NetWriter::dynamicUnitConversionExpression(...)`, silently freezing dynamic compartment volumes (`C 3 1 + time`) in bimolecular/zero-order reactions.
- **Observed vs Expected**: For `A@C + A@C -> B@C k=0.1`, `A(0)=10`, `V(t) = 1 + t`: Native ODE `A(2) = 4.765054`. Exported Python and JAX ODE both give `A(2) = 3.333355` (30% error; with `k=1.0`, JAX ODE diverges to `-inf`).
- **Suggested Fix Direction**: Multiply by `NetWriter::dynamicUnitConversionExpression(...)` in all four code exporters and either propagate dynamic volume expressions or fail closed in `jax_ode_flatten`.

### F54. `SbmlWriter` emits invalid `<ci> time </ci>` instead of `<csymbol>` when a reaction rate law is bare `time`
- **Severity**: High | **Category**: Export/Round-Trip / Semantic Correctness | **Status**: Reproduced
- **Location**: `cpp/io/SbmlWriter.cpp:2336-2434` (`SbmlWriter::rateLawToMathML`)
- **Root Cause**: `hasExpressionRate` is `false` when `rateExpr->kind() == ExpressionKind::Identifier`, routing bare `A() -> B() time` to the elementary mass-action `else` branch which emits `<ci> time </ci>` instead of `<csymbol definitionURL="http://www.sbml.org/sbml/symbols/time"> time </csymbol>`.
- **Observed vs Expected**: `libSBML` error `10215`; `RoadRunner` fails to load (`symbol 'time' is not physically stored`). Expected valid SBML simulating `A(2) = 13.5335`.
- **Suggested Fix Direction**: Route bare `time` (and non-parameter identifiers) through `exprToMathML(*rateExpr, ...)` or handle `time`/observables/compartments in the `else` branch.

### F55. `SbmlWriter` observable ID allocation collides with implicit `default` compartment and disambiguated `param_*` / `func_*` IDs
- **Severity**: High | **Category**: Export/Round-Trip / Semantic Correctness | **Status**: Reproduced
- **Location**: `cpp/io/SbmlWriter.cpp:504-584, 1548-1588`
- **Root Cause**: `computeObservableGroups()` allocates `group.sbmlId` prior to `computeSymbolIds()` using a partial `usedIds` set that omits `"default"` and omits disambiguated `param_*`/`func_*` IDs. An observable named `default` collides with `<compartment id="default"/>` (causing RoadRunner's `<assignmentRule variable="default">` to hijack compartment volume!), and parameter `S1` + observable `param_S1` emit duplicate `id="param_S1"` (`libSBML` error `10301`).
- **Observed vs Expected**: `Molecules default A()` produces `libSBML` error `10301` and corrupted RoadRunner trajectory `[S1=1.0, S2=6.39]` vs exact `[13.53, 86.47]`. `S1` param + `param_S1` obs fails to load in RoadRunner.
- **Suggested Fix Direction**: Allocate observable `sbmlId`s inside `computeSymbolIds()` using the single shared `used` set.

### F56. `SbmlMultiWriter` suffers lexical variable capture when lifting globals in nested parameterized `<functionDefinition>`s
- **Severity**: High | **Category**: Semantic Correctness | **Status**: Reproduced
- **Location**: `cpp/io/SbmlMultiWriter.cpp:891-913, 945-955`
- **Root Cause**: When outer `f(k) = f2(k)` has a formal parameter `k` shadowing global `k` used by inner `f2(y) = y + k`, `bound.count("k") != 0` suppresses lifting global `k` into `f`'s `<bvar>` list, and `rewriteMultiExprCalls` rewrites `f2(k)` to `f2(k, k)` — capturing `f`'s local argument `k` instead of global `k`.
- **Observed vs Expected**: Native ODE `f(1) = 1 + 100 = 101` (`A(0.01) = 3.642`). Exported SBML Multi evaluates `f(1) = f2(1, 1) = 2` (50.5× error).
- **Suggested Fix Direction**: Allocate a fresh non-colliding `<bvar>` name (e.g. `__bng_global_k`) whenever a callee's lifted global collides with a caller's formal argument.

### F57. Code exporters (`PythonExportWriter`, `CppExportWriter`, `MexWriter`) emit unqualified `factorial()`, causing Python `NameError` and C/C++ compile errors
- **Severity**: Medium | **Category**: Export/Round-Trip | **Status**: Reproduced
- **Location**: `cpp/io/PythonExportWriter.cpp:242-251`, `cpp/io/CppExportWriter.cpp:211-220`, `cpp/io/MexWriter.cpp:214-223`
- **Root Cause**: All three exporters omit `factorial` from their built-in math mappings, emitting bare `factorial(...)` which raises `NameError` in Python and fails to compile in C/C++.
- **Suggested Fix Direction**: Emit `math.gamma((x) + 1.0)` (or integer-domain helper) in Python and `tgamma((x) + 1.0)` in C/C++.

---

## Section 7: SBML Atomizer (`python/bionetgen/atomizer/`)

### F58. Reversible cross-compartment reactions mis-scale the reverse rate constant by `V_reactant / V_product` and bypass the multi-compartment guard for multi-compartment products
- **Severity**: Critical | **Category**: Semantic Correctness | **Status**: Reproduced
- **Location**: `python/bionetgen/atomizer/modern/writer.py:3050-3075, 3400-3406, 3593, 3699, 4014-4044, 4115-4125`
- **Root Cause**: (1) When lowering the reverse half of `@c1:A1 <-> @c2:A2`, `_reaction_compartment_id(reaction, model)` always inspects `reaction.reactants` (forward compartment `c1`) instead of the active direction's reactants (`c2`), scaling the reverse rate constant by `V_c1 / V_c2`. (2) Line 4019 checks only `len(reactant_compartments) > 1`, bypassing `TotalRate` for reversible reactions with multi-compartment products (`@c1:A <-> @c1:B + @c2:C`).
- **Minimal Reproducer**:
```python
import tempfile, os, bionetgen, roadrunner
xml = """<?xml version="1.0" encoding="UTF-8"?>
<sbml xmlns="http://www.sbml.org/sbml/level3/version2/core" level="3" version="2">
  <model id="simple_transport">
    <listOfCompartments>
      <compartment id="c1" spatialDimensions="3" size="2.0" constant="true"/>
      <compartment id="c2" spatialDimensions="3" size="5.0" constant="true"/>
    </listOfCompartments>
    <listOfSpecies>
      <species id="A1" compartment="c1" initialConcentration="10.0" hasOnlySubstanceUnits="false" boundaryCondition="false" constant="false"/>
      <species id="A2" compartment="c2" initialConcentration="0.0" hasOnlySubstanceUnits="false" boundaryCondition="false" constant="false"/>
    </listOfSpecies>
    <listOfReactions><reaction id="R_trans" reversible="true">
      <listOfReactants><speciesReference species="A1" stoichiometry="1" constant="true"/></listOfReactants>
      <listOfProducts><speciesReference species="A2" stoichiometry="1" constant="true"/></listOfProducts>
      <kineticLaw><math xmlns="http://www.w3.org/1998/Math/MathML">
        <apply><minus/><apply><times/><cn>0.3</cn><ci>A1</ci><ci>c1</ci></apply><apply><times/><cn>0.1</cn><ci>A2</ci><ci>c2</ci></apply></apply>
      </math></kineticLaw>
    </reaction></listOfReactions>
  </model>
</sbml>"""
rr = roadrunner.RoadRunner(xml); rr.timeCourseSelections = ["time", "A1", "A2"]
print("RR :", rr.simulate(0, 5, 11)[-1])
with tempfile.TemporaryDirectory() as td:
    p = os.path.join(td, "m.xml"); open(p, "w").write(xml)
    res = bionetgen.from_sbml(p).simulate(method="ode", t_end=5.0, n_steps=10)
    print("BNG:", res.observables["A1"][-1], res.observables["A2"][-1])
```
- **Observed vs Expected**: Emits `0.3, 0.04` instead of `0.3, 0.1`. Observed `A1(5) = 5.5768, A2(5) = 14.4232` vs RoadRunner `A1(5) = 7.0300, A2(5) = 12.9700` (>2× steady-state error).
- **Suggested Fix Direction**: Pass the active direction's `reactants` into `_reaction_compartment_id` and `_reaction_volume_expression`, and also check `reaction.reversible and len(product_compartments) > 1` at line 4019.

### F59. Event lowering unconditionally aliases any SBML species or parameter named `T` or `t` to simulation `time`
- **Severity**: Critical | **Category**: Semantic Correctness | **Status**: Reproduced
- **Location**: `python/bionetgen/atomizer/modern/events.py:3144-3146, 3297, 3435, 3504, 3541, 3590, 3634-3658, 3981, 4603, 4789, 5006, 5040, 5055`
- **Root Cause**: 15 places in `events.py` check `node.id.lower() in {"time", "t"}` before checking declared SBML symbols, even though `parser.py:1061` always translates `<csymbol time>` to canonical `time`. Any species/parameter named `T` or `t` is silently rewritten to simulation `time` in event triggers, assignments, delays, and priorities.
- **Minimal Reproducer**: SBML species `T` (`initialAmount=10.0`), event at `time >= 2.0` assigning `S1 = T + 1.0`.
- **Observed vs Expected**: Emits `assignment: S1_amt = time + 1.0` → Observed `S1 = 3.0` vs RoadRunner `S1 = 11.0`. Trigger `T + S2 > 2.0` with `T = 0` falsely fires (`S1 = 42.0` vs RoadRunner `0.0`).
- **Suggested Fix Direction**: Only treat canonical `"time"` (never bare `"t"`/`"T"` when declared as an SBML symbol) as the simulation clock across `events.py`.

### F60. Observable `_amt` name collision causes native events to silently read and mutate the wrong species
- **Severity**: Critical | **Category**: Silent Data Loss / State Corruption | **Status**: Reproduced
- **Location**: `python/bionetgen/atomizer/modern/writer.py:6754-6755, 6980-6981, 11572, 11615, 11654`
- **Root Cause**: When an SBML model defines both species `S1` and `S1_amt`, `write_observables` omits the `S1_amt` alias for `S1`, yet `resolve_native_state` unconditionally maps `S1` to `observable=f"{base}_amt"` — causing events targeting `S1` to silently read and overwrite `S1_amt`.
- **Observed vs Expected**: Event at `t = 1` with `Out = S1; S1 = 99` (initial `S1 = 10, S1_amt = 2`): Observed `S1 = 10, S1_amt = 99, Out = 2` vs RoadRunner `S1 = 99, S1_amt = 2, Out = 10`.
- **Suggested Fix Direction**: Pass the explicit `species_id -> amount_observable_name` map built in `write_observables` into `resolve_native_state`.

### F61. `bionetgen.from_sbml()` bakes its default `t_end=10` horizon into DDE delay folding and pure-time event extraction, silently corrupting `model.simulate(t_end > 10)`
- **Severity**: Critical | **Category**: API/Binding / Semantic Correctness | **Status**: Reproduced
- **Location**: `python/bionetgen/sbml.py:82`, `python/bionetgen/atomizer/modern/writer.py:5177-5200` (`fold_bounded_delays`), `python/bionetgen/atomizer/modern/events.py:5074-5128` (`_pure_time_trigger_crossings`)
- **Root Cause**: `sbml.py:82` passes default `t_end=10` to `Atomizer`. `fold_bounded_delays` permanently folds any `delay(expr, tau)` with `tau >= 10` to constant `expr(0)` (bypassing native DDE), and `_pure_time_trigger_crossings` drops all crossings of periodic triggers (`sin(time) > 0.5`) past `t = 10`.
- **Observed vs Expected**: (a) `delay(S1, 12.0)` simulated to `t = 20`: Observed `S2(20) = 20.0` vs exact `13.4166` (49% error). (b) `sin(time) > 0.5` simulated to `t = 20`: Observed `S1(20) = 2.0` vs RoadRunner `4.0`.
- **Suggested Fix Direction**: Disable horizon-bounded delay erasure when `native_dae_runtime=True` and no explicit `t_end` was passed; record any baked event horizon and re-lower or fail closed if `simulate(t_end=...)` exceeds it.

### F62. `_strip_compartment_rate_factors()` regex-corrupts parenthesized sub-expressions and strips multiple compartment factors indiscriminately
- **Severity**: High | **Category**: Semantic Correctness / Numerical/Math | **Status**: Reproduced
- **Location**: `python/bionetgen/atomizer/modern/writer.py:2842-2889, 2915-3002`
- **Root Cause**: Global `re.sub` patterns delete `* c` inside additive sub-expressions (`k * A * (2 + 3 * c)` → `k * A * (2 + 3)`) and strip all occurrences of `c` in `k * A * c * c` or `(k * A / c) / c` while `_compartment_factor_shape` tracks only `{-1, 0, +1}`.
- **Observed vs Expected**: At `t = 2.0` (`c = 5, k = 0.1, A(0) = 20`): `k*A*(2+3*c)` gives `A = 7.36` vs RR `10.13`; `k*A*c*c` gives `A = 16.37` vs RR `7.36` (5× too slow); `(k*A/c)/c` is 5× too fast.
- **Suggested Fix Direction**: Replace regex stripping with AST-level extraction of at most one outer multiplicative factor of `c`.

### F63. `affine_trajectory()` silently folds `delay(S1, tau)` to a constant when `S1` is in a dynamic compartment or governed by a nonlinear `algebraicRule`
- **Severity**: High | **Category**: Semantic Correctness | **Status**: Reproduced
- **Location**: `python/bionetgen/atomizer/modern/writer.py:4844-4947` (lines 4870, 4884–4885, 4926–4929)
- **Root Cause**: (1) `target_rules` filters by `rule.variable == target`, which never includes `algebraicRule`s (`rule.variable == ""`), making the algebraic guard dead code. (2) Early returns on `boundary_condition` / `not found` execute before checking whether `S1` (`hasOnlySubstanceUnits="false"`) lives in a non-constant compartment.
- **Observed vs Expected**: Dynamic compartment `c(t) = 1 + t`: Observed `S3(3) = 6.0` vs exact `4.1972` (43% error). Nonlinear `algebraicRule` `S1^2 - 4*S2 = 0`: Observed `S3(3) = 6.0` vs exact `7.5949`.
- **Suggested Fix Direction**: Reject any `target` appearing in any `algebraicRule.math` and move the dynamic-compartment guard above lines 4884 and 4926.

### F64. `units.py` omits `standardize_name()` fallback for `initialAssignments` and `eventAssignments`, causing 1000× unit-scale errors on BNGL-keyword identifiers
- **Severity**: High | **Category**: Semantic Correctness / Numerical/Math | **Status**: Reproduced
- **Location**: `python/bionetgen/atomizer/modern/units.py:498, 558-571` (`apply_unit_scaling`)
- **Root Cause**: Unlike `model.rules` (lines 553–556), `initial_assignments` and `event.assignments` look up `coordinate_factors` only by raw SBML ID (`"abs"`), missing standardized keys (`"abs_id"`) and leaving them unscaled (`result_factor = 1.0`).
- **Observed vs Expected**: Parameter `abs` in `[mmole]` assigned via `initialAssignment` (`2000`): Observed `S1(5) = 10000.0` vs RoadRunner `10.0` (1000× error); same for `eventAssignment` (`15002.0` vs `17.0`).
- **Suggested Fix Direction**: Apply `coordinate_factors.get(raw, coordinate_factors.get(standardize_name(raw), 1.0))` uniformly across `initial_assignments`, `event.assignments`, and `conversion_factor_scale`.

### F65. SBML Multi `feature_count_specs` hardcodes `fixed_count` when `speciesFeature` value sets overlap, silently halving reaction rates
- **Severity**: High | **Category**: Semantic Correctness | **Status**: Reproduced
- **Location**: `python/bionetgen/atomizer/modern/multi.py:5041-5063` (`_parse_multi_package_complete`)
- **Root Cause**: `fixed_count = detail["occur"]` is set whenever `sum(item["occur"]) >= max_occur` without checking whether the feature elements' allowed value sets are mutually disjoint. Adding a redundant overlapping `sf2 (occur=1, values={p, u})` alongside `sf1 (occur=1, values={p})` on `max_occur=2` hardcodes `sf1 = 1` even on species `(p, p)` where `sf1 = 2`.
- **Observed vs Expected**: Without `sf2`: `A_pp(1) = 1.3534` (`10*exp(-2)`). With overlapping `sf2`: `A_pp(1) = 3.6788` (`10*exp(-1)`, rate halved).
- **Suggested Fix Direction**: Require pairwise disjoint value sets across `same_feat_details` (and no `or`/`not` sublists) before setting `fixed_count`.

### F66. Large-model flat fast path silently zeroes negative `initialAmount` / `initialConcentration` values
- **Severity**: Medium | **Category**: Silent Data Loss / Semantic Correctness | **Status**: Reproduced
- **Location**: `python/bionetgen/atomizer/modern/__init__.py:312-348` (`_initial_amount_expression`)
- **Root Cause**: For flat models with `>= 800` reactions / `>= 1500` species / `>= 5 MB`, `_initial_amount_expression` guards with `amount > 0` and `concentration > 0`, clamping negative initial values to `"0"`.
- **Observed vs Expected**: 800-reaction model with `Sneg` (`initialAmount=-2.0`): Observed `Sneg = 0.0` vs RoadRunner `-2.0`.
- **Suggested Fix Direction**: Check `species.initial_amount_set` / `species.initial_concentration_set` with `math.isfinite(...)` instead of `> 0`.

### F67. MathML `arccot(0)` is lowered to `atan(1/(0))` and falsely rejected as a literal division by zero
- **Severity**: Medium | **Category**: Numerical/Math / Semantic Correctness | **Status**: Reproduced
- **Location**: `python/bionetgen/atomizer/modern/math_builtins.py:314-319`
- **Root Cause**: Lowering `arccot(x)` as `atan(1/(x))` raises `ZeroDivisionError` / triggers `_contains_static_zero_divisor` on valid SBML `arccot(0) = pi/2`.
- **Observed vs Expected**: Observed `BioNetGenError: SBML contains a literal division by zero`. Expected (RoadRunner): `S1(2) = pi = 3.141593`.
- **Suggested Fix Direction**: Lower `arccot(x)` with an explicit `x == 0` guard returning `pi/2` (and handle `x == 0` in static `evaluate`).

---

## Section 8: Python API, JAX Backends, BNGIR, Compat, ModelAPI & CLI

### F68. `jax_ode.py`: Wrong AST operator names in `_eval_snapshot_expr_f64` silently destroy unit/volume scaling for unit-aware seed species under `parameters=` overrides (2000× error)
- **Severity**: Critical | **Category**: Numerical/Math / Semantic Correctness | **Status**: Reproduced
- **Location**: `python/bionetgen/jax_ode.py:125-165, 252-280`
- **Root Cause**: `_eval_snapshot_expr_f64` checks symbolic operator strings `"+"`, `"-"`, `"*"`, `"/"`, `"^"`, `"**"`, whereas `_compiled_snapshot` emits `"plus"`, `"negate"`, `"add"`, `"subtract"`, `"multiply"`, `"divide"`, `"power"`. Any expression in a unit-aware seed (`@cell:A() c0*scale [uM]`) raises `ValueError`, silently swallowed at line 255 as `raw_val = 0.0`, which drops both unit conversion and compartment-volume differentiation whenever `parameters=` is passed.
- **Minimal Reproducer**:
```python
import tempfile, os, bionetgen
from bionetgen.jax_ode import simulate_jax_ode
bngl = """setOption("NumberPerQuantityUnit", 100)
begin model
begin parameters
  c0 2.0 [uM]
  scale 3.0
  V 5.0 [L]
  k 0.5 [1/s]
end parameters
begin compartments
  cell 3 V
end compartments
begin molecule types
  A()
  B()
end molecule types
begin seed species
  @cell:A() c0*scale [uM]
end seed species
begin reaction rules
  A()@cell -> B()@cell k
end reaction rules
end model"""
with tempfile.TemporaryDirectory() as td:
    p = os.path.join(td, "m.bngl"); open(p, "w").write(bngl)
    m = bionetgen.load(p)
    print("default :", simulate_jax_ode(m, t_end=1.0, n_steps=10)["concentrations"][0, 0])
    print("override:", simulate_jax_ode(m, t_end=1.0, n_steps=10, parameters={"c0": 2.0})["concentrations"][0, 0])
```
- **Observed vs Expected**: Observed `default = 0.003`, `override (same c0=2.0) = 6.0` (2000× error). Expected `0.003` in both.
- **Suggested Fix Direction**: Match canonical snapshot operator names (`"add"`, `"multiply"`, etc., plus builtins/args) in `_eval_snapshot_expr_f64` and stop swallowing exceptions as `0.0`.

### F69. `jax_ode.py`: Composite rate expressions combining mass-action terms with `Sat`/`MM`/`Hill` produce wrong ODEs and unphysical negative concentrations
- **Severity**: Critical | **Category**: Numerical/Math / Semantic Correctness | **Status**: Reproduced
- **Location**: `python/bionetgen/jax_ode.py:491-581, 1445-1480`
- **Root Cause**: For `A() -> B() k0 + Sat(Vmax, Km)`, native C++ ODE multiplies the entire expression by `A` (`(k0 + Vmax/(Km+A)) * A`). In JAX ODE, `jax_ode_flatten` marks the reaction `absolute_flux = True`, skipping outer `mass_action_factors`, while `_eval_expr` multiplies by `A` only inside `Sat`/`MM`/`Hill`. Thus `k0` is never multiplied by `A`, giving `dA/dt|_{A=0} = -k0 < 0` and negative concentrations.
- **Minimal Reproducer**:
```python
import tempfile, os, bionetgen, _bionetgen_cpp as cpp
from bionetgen.jax_ode import simulate_jax_ode
bngl = "begin model\nbegin parameters\n Vmax 10.0\n Km 2.0\n k0 0.5\nend parameters\nbegin molecule types\n A()\n B()\nend molecule types\nbegin seed species\n A() 10.0\nend seed species\nbegin reaction rules\n R1: A() -> B() k0 + Sat(Vmax, Km)\nend reaction rules\nend model"
with tempfile.TemporaryDirectory() as td:
    p = os.path.join(td, "m.bngl"); open(p, "w").write(bngl)
    m = bionetgen.load(p); net = cpp.generate_network(m._model)
    print("C++ ODE:", cpp.simulate_ode(m._model, net, t_end=2.0, n_steps=100)["concentrations"][-1])
    print("JAX ODE:", simulate_jax_ode(m, t_end=2.0, n_steps=1000)["concentrations"][-1])
```
- **Observed vs Expected**: Observed JAX `A(2) = -0.06285` (negative!) vs C++ ODE `+0.007057`. For `k0 + Hill(Vmax, Km, 2)`: JAX `1.284` vs C++ `0.584` (>2× error).
- **Suggested Fix Direction**: Only set `absolute_flux = True` for pure top-level `Sat`/`MM`/`Hill` (or evaluate per-substrate form and apply `mass_action_factors` uniformly).

### F70. `model.py`: `simulate()` → `set_parameter()` → `write_net()` / `write_sbml()` / `write_matlab()` / `simulate_batch_ssa()` silently poisons initial species concentrations with the old simulation's final state
- **Severity**: High | **Category**: State Corruption / Silent Data Loss | **Status**: Reproduced
- **Location**: `python/bionetgen/model.py:563-579, 1385-1403, 1542-1543, 2370-2426`
- **Root Cause**: `set_parameter()` after a run saves `self._continuation_network` and clears `self._network`. Subsequent `generate_network()` unconditionally calls `_cpp.continue_simulation_from(self._continuation_network, self._network)`, overwriting initial seed species with the depleted previous endpoint. `simulate_batch_ssa()`, `write_net()`, `write_sbml()`, `write_matlab()`, and `write_latex()` call `generate_network()` without clearing continuation state.
- **Observed vs Expected**: After `m.simulate(t_end=10)` then `m.set_parameter("k", 0.5)`: `simulate_batch_ssa` starts at `A(0) = 0.0` (instead of `100.0`) and `write_sbml` writes `initialAmount = 0.00454` (instead of `100.0`).
- **Suggested Fix Direction**: Only apply `_cpp.continue_simulation_from(...)` inside `simulate(..., continue_simulation=True)` rather than unconditionally inside `generate_network()`.

### F71. `bngir.py`: `from_bngir(..., native=True)` silently strips symbolic compartment `volume_expression`, freezing compartment volumes across `set_parameter()` and `parameter_scan()`
- **Severity**: High | **Category**: Silent Data Loss / Semantic Correctness | **Status**: Reproduced
- **Location**: `python/bionetgen/bngir.py:3931-3975` (`from_bngir`)
- **Root Cause**: `from_bngir(..., native=True)` strips `"volume_expression"` before calling `_cpp._model_from_bngir_v02` (freezing the C++ compartment at its numeric `t=0` value) and stashes it on a Python-only attribute solely to pass the `to_bngir` round-trip check. Calling `set_parameter("V0", 10.0)` or running parallel `parameter_scan` then simulates with the stale volume.
- **Observed vs Expected**: For `cell 3 V0*scale` (`V0=2, scale=3`) updated to `V0=10`: Observed native BNGIR `B(2) = 3.846` (stale `V=6`) vs original `B(2) = 2.000` (`V=30`).
- **Suggested Fix Direction**: Pass symbolic `volume_expression` into `_cpp._model_from_bngir_v02` or fail closed in `_validate_native_v02`.

### F72. `model.py`: `_format_action_bngl` emits unparseable `setVolume("cell", 4.0)` syntax, crashing all topology edits and parallel parameter scans on models containing `setVolume` actions
- **Severity**: High | **Category**: Export/Round-Trip / API/Binding | **Status**: Reproduced
- **Location**: `python/bionetgen/model.py:947-960, 1020, 2342`
- **Root Cause**: `_format_action_bngl` formats `setVolume` positionally as `setVolume("cell", 4.0)`, which BNG3's grammar rejects (only `setVolume({target=>"cell", value=>4.0})` is valid). Every topology edit (`add_parameter`, etc.) and parallel `parameter_scan` crashes on any model with `setVolume`.
- **Observed vs Expected**: Observed `ValueError: BNGL syntax errors ... mismatched input ',' expecting ')'`. Expected hash-argument `setVolume({target=>"cell", value=>4.0})`.
- **Suggested Fix Direction**: Remove `"setvolume"` from the positional 2-arg set at `model.py:951`.

### F73. `jax_ode.py`: Unvalidated non-dict `parameters` / `rate_constants` arrays silently corrupt rates via JAX out-of-bounds index clamping
- **Severity**: High | **Category**: Silent Data Loss / API/Binding | **Status**: Reproduced
- **Location**: `python/bionetgen/jax_ode.py:783-784, 850-851, 1245-1246`
- **Root Cause**: Sequence/array inputs for `parameters` or `rate_constants` are converted with `jnp.asarray(...)` without length/ndim validation. JAX silently clamps out-of-bounds indexing (`arr[1]` → `arr[0]`) and broadcasts length-1 arrays, so `parameters=[1.0]` on a 2-parameter model silently overwrites `k2` with `1.0`.
- **Observed vs Expected**: Observed succeeds silently with `A(1) = 13.5335` (`100*exp(-2)`). Expected `ValueError` on shape mismatch.
- **Suggested Fix Direction**: Assert `arr.ndim == 1 and arr.shape[0] == expected_len` in `_resolve_params_jax`, `_compile_mass_action_rhs`, and `_compile_dynamic_rhs`.

### F74. `jax_ode.py`: `MM(kcat, Km)` produces `NaN` gradient via `jax.grad` at `Km = 0` despite finite smooth derivative
- **Severity**: Medium | **Category**: Numerical/Math | **Status**: Reproduced
- **Location**: `python/bionetgen/jax_ode.py:495-497, 513-515` (`_eval_expr`)
- **Root Cause**: JAX differentiates both branches of `jnp.where(b >= 0.0, 0.5*(b+q), 2.0*St*Km/(q-b))`. At `Km = 0` with `St > Et`, `q - b = 0`, causing `0/0` in the untaken false branch and returning `NaN` from `jax.grad` despite finite derivative `-kcat * Et / (St - Et) = -0.5`.
- **Suggested Fix Direction**: Apply the standard JAX double-`where` guard to `(q - b)` and `(Km + S)`.

### F75. `model.py`: Seed species topology edits fail on valid compartmentalized constant species (`@cell:$A()`) and suffix-compartment species (`B()@cell`)
- **Severity**: Medium | **Category**: Semantic Correctness / API/Binding | **Status**: Reproduced
- **Location**: `python/bionetgen/model.py:705-754, 1216-1260`
- **Root Cause**: `_split_seed_line` checks `startswith("$")` before parsing `@comp:` (failing on `@cell:$A()`), and leaves suffix `@cell` attached (while `BnglWriter` also duplicates `@cell:B()@cell`). Both cause `set_seed_species_amount` / `remove_seed_species` / `move_species_to_compartment` to raise `ValueError: no seed species ...`.
- **Suggested Fix Direction**: Parse `$` both before and after `@comp::?`, normalize trailing `@comp` suffixes, and avoid duplicating `@comp` in `BnglWriter`.

### F76. `modelapi/xmlparsers.py`: `BondsXML.resolve_xml` appends `[ibond + 1]` (a nested list) for multi-bond sites, corrupting BNGL serialization to `A(b!1![2])`
- **Severity**: Medium | **Category**: Export/Round-Trip / Silent Data Loss | **Status**: Reproduced
- **Location**: `python/bionetgen/modelapi/xmlparsers.py:136-143`
- **Root Cause**: Line 139 calls `.append([ibond + 1])` instead of `.append(ibond + 1)`, emitting invalid `A(b!1![2])` on multi-bond sites loaded via `bionetgen.bngmodel(...)` and crashing round-trip `load()`.
- **Suggested Fix Direction**: Change `.append([ibond + 1])` to `.append(ibond + 1)` at `xmlparsers.py:139`.

### F77. `__init__.py`, `compat/runner.py`, `cli.py`, and `core/tools/result.py`: `nfcore`/`nfnext` rejected by `bionetgen.run` & `bngcli run -i`; single-row `.gdat` crashes `BNGResult`
- **Severity**: Medium | **Category**: API/Binding / Crash | **Status**: Reproduced
- **Location**: `python/bionetgen/__init__.py:27`, `python/bionetgen/compat/runner.py:358-367`, `python/bionetgen/cli.py:92, 194`, `python/bionetgen/core/tools/result.py:231-232`
- **Root Cause**: (a) `_MODERN_METHODS` and `compat/runner.py:358` omit `"nfcore"` and `"nfnext"` even though `BioNetGenModel.simulate()` and Click `bngcli run --method` accept them. (b) `BNGResult._load_dat` calls `np.loadtxt` without `ndmin=1`, storing a 0-D scalar `recarray` on single-row `.gdat` files (e.g., `stop_if` at `t=0`) so `len(res[0])` raises `TypeError`.
- **Suggested Fix Direction**: Add `"nfcore"` and `"nfnext"` to `_MODERN_METHODS` and `compat/runner.py:358`; pass `ndmin=1` to `np.loadtxt` at `result.py:232`.

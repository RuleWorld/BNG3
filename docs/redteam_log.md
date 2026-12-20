# BNG3 Daily Red-Team Ledger

Persistent log of daily adversarial bug-hunting and bug-fixing passes across `RuleWorld/BNG3`.

---

## 2026-12-17

- **Base**: `origin/main` (`6402d637`) — fresh stack (`PREV_PR=none`)
- **Branch**: `fix/daily-redteam-2026-12-17`
- **Hunted lanes**:
  - **Lane 3**: Compartments & cBNGL (3D/2D volume scaling, surface/volume transport, `@COMP:` vs suffix compartments, membrane-anchored complexes across ODE/SSA/PLA/PSA/NFcore/NFnext/writeSBML)
  - **Lane 2**: Network Generation, Symmetry & Pattern Matching (symmetry factors, `MatchOnce`, `DeleteMolecules`, `MoveConnected`, `include_reactants`/`exclude_products`, local functions, polyvalent bonds, bond rewiring)
  - **Targeted Lane 1**: Action state machine (`saveConcentrations`/`resetConcentrations`/`setConcentration`/`addConcentration`/`setVolume`/`parameter_scan`/`bifurcate`, expressions/builtins)
- **Open PRs deduplicated against**: #1137 (IDA Jacobian), #1139 (NFsim mratio/factorial), #1140/#1147–#1149 (PLA/PSA/NFsim/NFnext delays), #1142 (Euler/RK4 DAE), #1143 (JAX TFUN), #1144 (BNGsim adapter), #1145 (CP1252 parser), #1146/#1151 (exporter refactor), #1150/#1152 (netgen/NFnext perf), #1153–#1157 (WASM/interchange/MCP/atomizer), #1158 (CI).

### Fixed Bugs

1. **RT-2026-12-17-01 (High — `cpp/nfnext/src/from_bng.cpp`)**: NFnext silently teleports molecules across compartments and fails to match cross-compartment reactants when a non-prefix multi-molecule pattern annotates only a subset of its molecules.
   - **Minimal reproducers**:
     - Binding: `A(b)@PM + B(a) -> A(b!1)@PM.B(a!1) k` with `A@PM`, `B@EC`, `B@PM`, `B@CP` (and homodimer `A(b)@PM + A(b) -> A(b!1)@PM.A(b!1) k`).
     - Dissociation: `A(b!1)@PM.B(a!1) -> A(b)@PM + B(a) k` with `A(b!1)@PM.B(a!1)@EC` and `A(b!1)@PM.B(a!1)@CP`.
   - **Independent oracle comparison**:
     - `BNG2.pl` and BNG3 `ODE` agree to `0.00e+00`: in binding, `B` counts remain conserved (`B_pm=B_ec=B_cp=400.0`) and cross-compartment complexes form (`AB_pm=225.6, AB_ec_pm=61.2, AB_cp_pm=113.0`); in dissociation, `AB_pm_any` decays from `800.0` to `294.3` (`B_ec_free=252.8, B_cp_free=252.8`).
     - Before fix, `NFnext` (default `method=>"nf"`) teleported `B` into `@PM` (`B_pm=574.0, B_ec=336.0, B_cp=290.0, AB_ec_pm=0.0, AB_cp_pm=0.0`) and fired zero dissociations (`AB_pm_any=800.0, B_ec_free=0.0, B_cp_free=0.0`).
   - **Root cause**: `extractSpeciesCompartment` infers `pat.compartmentId()` from annotated molecules even when `pat.compartmentIsPrefix() == false`, and `Pattern::resolve()` populates `molecule.compartmentId` from `pat.compartment_`. Both `appendPattern()` and `effectiveMolComp()` in `cpp/nfnext/src/from_bng.cpp` inherited that inferred pattern compartment onto unannotated molecules in non-prefix patterns, adding spurious compartment constraints on reactants and emitting spurious `ActionKind::SetCompartment` transport actions on products.
   - **Fix commit**: `18109483` (`fix(nfnext): preserve wildcard molecule compartments in non-prefix patterns`).
   - **Regression tests**:
     - `tests/python/test_redteam_2026_12_17.py::test_nfnext_wildcard_product_preserves_molecule_compartments`
     - `tests/python/test_redteam_2026_12_17.py::test_nfnext_wildcard_reactant_matches_cross_compartment_complexes`

2. **RT-2026-12-17-02 (Medium — `cpp/actions/ActionDispatch.cpp`)**: Calling `saveConcentrations()` before `simulate({method=>"nf"})` unconditionally invokes `ensureNetwork()`, forcing subsequent `simulate({method=>"nf"})` calls onto NFcore and breaking `continue=>1`.
   - **Minimal reproducer**: `saveConcentrations("init")` followed by `simulate({method=>"nf",t_end=>2,n_steps=>4,seed=>42})` and `simulate({method=>"nf",t_end=>4,n_steps=>4,seed=>42,continue=>1})`.
   - **Independent oracle / cross-path comparison**: Without the leading `saveConcentrations("init")`, `simulate({method=>"nf"})` routes to NFnext and succeeds on `continue=>1` (9 rows, `t=0..4`). With `saveConcentrations("init")`, `ensureNetwork()` populated `network`, triggering the `network.has_value()` NFcore fallback guard and failing with `NFsim does not support 'continue' option`.
   - **Root cause**: `setConcentration` and `addConcentration` already checked `hasUpcomingNetworkFreeAction(actionsToExecute, loopIdx + 1)` to avoid calling `ensureNetwork()` before network-free runs, but `saveConcentrationsByLabel` lacked the same guard.
   - **Fix commit**: `675bd477` (`fix(actions): avoid forcing ensureNetwork on saveConcentrations before NFsim`).
   - **Regression tests**:
     - `tests/python/test_redteam_2026_12_17.py::test_save_concentrations_before_nf_does_not_break_nf_continue`
     - `tests/python/test_redteam_2026_12_17.py::test_save_and_reset_concentrations_before_nf_restores_seed_without_netgen`

### Deferred / Reproduced Only

- None.

### Probed / Clean Surfaces

- **cBNGL ODE vs `BNG2.pl`** (all passed to `<= 1e-12`): 3D/2D volume scaling, surface/volume synthesis & trimolecular scaling, `@EC:A() -> @CP:A()` with and without `MoveConnected`, bidirectional `MoveConnected`, compartment wildcard rules, 3-compartment membrane-anchored complexes (`L@EC.R@PM.S@CP`), cross-compartment `DeleteMolecules`, 5-compartment hierarchy (`EC->PM->CP->NM->NU`), sibling organelles (`EM1/EN1`, `EM2/EN2`), algebraic compartment volume expressions updated via `setParameter`, `setVolume` across ODE/SSA/PLA/PSA/NF, compartment observables (`Species`/`Molecules`, `@COMP:`/`@COMP::`/suffix, stoichiometric quantifiers), compartment functional rates, compartment `include_reactants`/`exclude_reactants`, compartment-specific Arrhenius energy patterns.
- **Netgen, Symmetry & Pattern Matching vs `BNG2.pl`** (all passed to `<= 1e-9`): bivalent homodimer + ring closure symmetry, 4-member ring `A-B-A-B` symmetry, head-to-tail dimer/ring symmetry, trimolecular identical reactants, asymmetric state change / deletion / filters / compartments / `{MatchOnce}` / 2-arg local functions on identical reactant patterns, `include_reactants`/`exclude_reactants`/`include_products`/`exclude_products` (forward & bidirectional, multi-pattern, index 2 bond patterns), `DeleteMolecules` (partial, homodimer, 4-molecule hub, double bond, bidirectional), intramolecular `.` vs intermolecular `+`, bond rewiring/partner exchange, polyvalent double bonds, duplicate rule summing, `max_agg`, `max_stoich` hash, `Sat`/`MM`/`Hill` rates, `%tag` local functions (1-arg and 2-arg, bidirectional).
- **Cross-backend & Independent Oracles**: `writeSBML()` -> `libRoadRunner` on cBNGL/symmetry/functional/`if()`/`Sat`/`Hill`/fixed-species (all `< 6e-6`), `NetWriter` -> `readFile(.net)` -> ODE round-trip (`0.00e+00`), `writeXML()` -> native `NFsim` on local functions & compartments, `parameter_scan` & `bifurcate` vs `BNG2.pl`, NFnext/NFcore/SSA/PLA/PSA parity on cBNGL and Netgen models.
- **Documented BNG3 contracts verified (not bugs)**: `TotalRate` omitting compartment volume scaling (`A09-01`), `{MatchOnce}` proportional multiplicity weighting across distinct products, molecule-level `!+` wildcard enforcement (#1135), `R1-ODE-07` / `R2-ODE-10` `resetConcentrations()` session and `t_start` reset semantics.

---

## 2026-12-20

- **Base**: `origin/fix/daily-redteam-2026-12-20-df` (`707e29d8`) — stacked on `#1214`
- **Branch**: `fix/daily-redteam-2026-12-20`
- **Hunted lanes**:
  - **Lane 6**: SBML Atomizer Import/Export & Round-Tripping (`cpp/atomizer/`, `cpp/io/SbmlWriter*`, `cpp/io/SbmlMultiWriter*` vs `libRoadRunner`, `libsbml`, and analytical oracles)
  - **Lane 1**: Parser, Lexer, Expressions & Actions (`cpp/parser/`, `cpp/ast/Expression.cpp`, `cpp/actions/` vs `BNG2.pl` and analytical oracles)
  - **Targeted Lane 5**: Stochastic & Network-Free Solvers (SSA, NFnext, NFcore, RuleMonkey, HPP vs ODE and native `NFsim`)
- **Open PRs deduplicated against**: #1214 (base: piecewise dense Jacobian in `OdeIntegrator`), #1213/#1212/#1211/#1210/#1199/#1193 (NetGen/NFnext perf), #1209 (WASM host ABI), #1207 (lint/CI), #1206 (FIM JSON), #1204 (`fix/daily-redteam-2026-12-19`: `identifiability.py`, `petab.py`, `to_chars_compat.hpp`), #1203 (`XppOdeWriter`, `ResolvedExpressionMathML`, `NetReader`, `BpslEvaluator`), #1200 (`cpp/analysis/*`), #1190 (`fix/daily-redteam-2026-12-18`: PLA/PSA delays, `PythonExportWriter`, `jax_ode`).

### Fixed Bugs

1. **RT-2026-12-20-01 (High — `cpp/atomizer/events.cpp`)**: Mixed fixed-time/scheduled SBML events and state-dependent SBML events split across imperative `begin actions` and native `begin bng3_events` silently drop `t=0` event cascades and invert priority ordering at shared execution timestamps.
   - **Minimal reproducers**:
     - `t=0` cascade: `E1` (`S1 > 5`, `initialValue="false"`, firing at `t = 0`) sets `S2 = 10`; `E2` (`S2 > 5`, `initialValue="true"`) sets `S3 = 42`.
     - Shared-time priority inversion: `E_time` (`time >= 1.0`, `priority = 1`) sets `S2 = 10` while `E_state` (`S1 < 6.065306597126334`, `priority = 10`, `useValuesFromTriggerTime="false"`, crossing at `t = 1.0`) sets `S2 = S2 * 3` (initial `S2 = 1`).
   - **Independent oracle comparison (`libRoadRunner` 2.10.0)**:
     - Cascade: `libRoadRunner` yields `S3 = 42.0`; BNG3 before fix yielded `S3 = 0.0` (100% error) because imperative `setConcentration("S2", "10")` ran before `simulate()`, hiding the `false -> true` edge of `S2 > 5` from `bng3_events`.
     - Priority: `libRoadRunner` yields `S2 = 10.0` (`E_state` executes first at priority 10 setting `S2 = 3`, then `E_time` executes second at priority 1 setting `S2 = 10`); BNG3 before fix executed imperative `E_time` first and `E_state` second, yielding `S2 = 30.0` (200% error).
   - **Root cause**: `cpp/atomizer/events.cpp` kept scheduled imperative `setConcentration`/`setParameter` actions alongside `begin bng3_events` even when a scheduled event fired at `t = 0` or carried an explicit `<priority>`, causing imperative actions to execute before native `bng3_events` initialization or out of priority order.
   - **Fix commit**: `6e090c13` (`fix(atomizer): unify mixed scheduled and native SBML events in native runtime`).
   - **Regression tests**:
     - `tests/python/test_redteam_2026_12_20.py::test_sbml_cascading_t0_event_into_state_event`
     - `tests/python/test_redteam_2026_12_20.py::test_sbml_mixed_time_and_state_event_priority_ordering`

2. **RT-2026-12-20-02 (High — `cpp/atomizer/events.cpp`)**: Simultaneous fixed-time SBML events with read-after-write hazards silently fold stale pre-priority values into static imperative `setConcentration`/`setParameter` actions.
   - **Minimal reproducer**: Two events at `time >= 1`: `E_high` (`priority = 10`) sets `S1 = S1 * 3`, `E_low` (`priority = 1`) sets `S1 = S1 + 10` (both `useValuesFromTriggerTime="false"` and `"true"`), followed by `E_later` at `time >= 2` setting `S1 = S1 * 2` (with initial `S1 = 1`).
   - **Independent oracle comparison (`libRoadRunner` 2.10.0)**:
     - With `useValuesFromTriggerTime="false"`: `libRoadRunner` yields `S1(1.5) = 13.0`, `S1(2.5) = 26.0`; BNG3 before fix folded both against `S1(0)=1` and emitted `setConcentration(S1, "3"); setConcentration(S1, "11")`, yielding `11.0` and `6.0`.
     - With `useValuesFromTriggerTime="true"`: `libRoadRunner` yields `S1(1.5) = 11.0`, `S1(2.5) = 22.0`; BNG3 before fix recorded `scheduled_values` in XML order rather than priority order, so `E_later` folded against `3.0` instead of `11.0`, yielding `S1(2.5) = 6.0`.
   - **Root cause**: `synthesize_event_actions` folded simultaneous fixed-time event RHS expressions against strictly earlier `scheduled_values` (`et < time_value`) prior to priority sorting and recorded simultaneous writes in declaration order.
   - **Fix commit**: `84d36ff6` (`fix(atomizer): defer simultaneous execution-time SBML events with read-after-write hazards`).
   - **Regression tests**:
     - `tests/python/test_redteam_2026_12_20.py::test_sbml_simultaneous_fixed_time_events_eval_at_exec_time[false]`
     - `tests/python/test_redteam_2026_12_20.py::test_sbml_simultaneous_fixed_time_events_eval_at_exec_time[true]`

3. **RT-2026-12-20-03 (Medium-High — `cpp/parser/BNGAstVisitor.cpp`, `cpp/parser/ParseBngl.hpp`, direct `species_def()` callers)**: BNG3 rejects dozens of `BNG2.pl`-valid molecule, compartment, and observable names colliding with BNGL lexer keywords (`min`, `max`, `if`, `sin`, `time`, `ode`, `type`, `model`, `species`, `rules`, `end`, `delay`, `tfun`, etc.), and `normalizeTfunSyntax` mis-rewrites a molecule named `tfun(a)` as a `TFUN(...)` rate-law call.
   - **Minimal reproducers**: Models declaring molecules `min(a)`/`tfun(a)`/`end(a)`, compartments `min`/`end`/`delay` (including parent compartments and `setConcentration("@min:type(a)", 20)`), and observables `ode`/`min`/`end` (including references inside `begin functions`).
   - **Independent oracle comparison (`BNG2.pl` + closed-form ODE)**: Across a 50-keyword differential sweep against `BNG2.pl`, BNG3 previously failed on 39 molecule names, 46 compartment names, and 47 observable names where `BNG2.pl` succeeded; after the fix, `BNG2=OK / BNG3=FAIL` dropped to `0` across all 5 roles (`mol`, `comp`, `obs`, `param`, `func`) and ODE trajectories match exact analytical solutions to `< 1e-5`.
   - **Root cause**: `normalizeKeywordIdentifiersAndFunctions` only scanned `begin parameters` and `begin functions`, `normalizeTfunSyntaxImpl` rewrote `tfun(...)` without checking whether `tfun` was declared as a molecule type, `parseBlockTransition`/`isBlockBoundary` mistook `end <dim> <vol>` inside `begin compartments` for a block terminator, and direct `BNGParser::species_def()`/`observable_pattern()` re-parsers in `OdeIntegrator`, `NFinput_fromAst`, `ActionDispatch`, `InMemoryActionExecutor`, `BngsimAdapter`, `PopulationMappingRule`, and `HybridModelGenerator` re-parsed unmangled pattern strings without mangling keyword molecule/compartment tokens.
   - **Fix commit**: `1e52ba88` (`fix(parser): allow BNG2-valid keyword names for molecules, compartments, and observables`).
   - **Regression tests**:
     - `tests/python/test_redteam_2026_12_20.py::test_parser_accepts_bng2_keyword_molecule_names` (10 cases)
     - `tests/python/test_redteam_2026_12_20.py::test_parser_accepts_bng2_keyword_compartment_names` (10 cases)
     - `tests/python/test_redteam_2026_12_20.py::test_parser_accepts_bng2_keyword_observable_names` (10 cases)
     - `tests/python/test_redteam_2026_12_20.py::test_parser_keyword_observable_in_function_and_rule`
     - `tests/python/test_redteam_2026_12_20.py::test_parser_keyword_parent_compartment_and_set_concentration`

4. **RT-2026-12-20-04 (Medium-High — `cpp/parser/BNGAstVisitor.cpp`)**: BNG3 rejects 21 `BNG2.pl`-valid parameter names colliding with structural, rate-law, action, or rule-modifier BNGL keywords (`Species`, `Molecules`, `DeleteMolecules`, `MoveConnected`, `MatchOnce`, `include_reactants`, `Sat`, `Hill`, `Arrhenius`, `simulate`, `setParameter`, etc.), and naive keyword mangling in reaction rules would clobber trailing rule modifiers sharing the same name.
   - **Minimal reproducers**: Parameters named `Species`/`Molecules` alongside `Species`/`Molecules` observables, and `DeleteMolecules`/`MoveConnected`/`TotalRate` alongside `A(b!1).B(a!1) -> B(a) DeleteMolecules DeleteMolecules`.
   - **Independent oracle comparison (`BNG2.pl` + closed-form ODE)**: `BNG2.pl` accepted all 21 structural/modifier/rate-law/action parameter names and produced exact trajectories; after the fix, `BNG2=OK / BNG3=FAIL` is `0` across all 43 tested structural keywords and all trajectories match analytical/`BNG2.pl` solutions to `< 1e-5`.
   - **Root cause**: `isBlockedParamKeyword` used an incomplete hardcoded lowercase list instead of checking whether `BNGParser::param_name()` accepts the identifier, and `ScanBlock::ReactionRules` mangled the entire post-product tail instead of splitting `rate_law` from trailing `rule_modifiers*`.
   - **Fix commit**: `92765f9a` (`fix(parser): support parameter names colliding with structural BNGL keywords`).
   - **Regression tests**:
     - `tests/python/test_redteam_2026_12_20.py::test_parser_structural_keyword_param_with_observables`
     - `tests/python/test_redteam_2026_12_20.py::test_parser_rule_modifier_keyword_param_with_modifier`
     - `tests/python/test_redteam_2026_12_20.py::test_parser_rate_law_and_action_keyword_params` (7 cases)

### Deferred / Reproduced Only

- None.

### Probed / Clean Surfaces

- **Lane 6 — SBML Atomizer Import & Export vs `libRoadRunner`, `libsbml`, & analytical oracles**:
  - Events (`<= 1e-7`): `useValuesFromTriggerTime="false"` with delay, `persistent="false"` cancellation and 3x re-triggering, `initialValue="false"` with delay, re-entrant delayed events (2 instances in flight), execution-time dynamic priority with delay, high-priority event cancelling low-priority `persistent="false"` event, simultaneous event swaps (`S1<->S2`, `k1<->k2`), dynamic compartment volume + concentration species + event, simultaneous compartment-size + concentration assignment, `speciesReference` stoichiometry event assignment, event + `conversionFactor`, event jump preserved in `delay()` history.
  - Rules, `initialAssignment`, MathML, fast reactions & units (`<= 1e-9`): `rateRule` on concentration species in dynamic compartment, `assignmentRule` overriding compartment size at `t=0` and reverse-order chains, `initialAssignment` on compartment/stoichiometry/concentration species, `delay()` on composite/concentration/state-dependent `tau`/`csymbol time`, `rateOf()` in `rateRule` & `assignmentRule`, `csymbol avogadro`, 0-arg `functionDefinition` and param shadowing species ID, 0D compartments, autocatalytic & fractional stoichiometries, `constant="true"` species in reactions, `kineticLaw` referencing `speciesReference` ID, `fast` reactions (unimolecular, bimolecular nonlinear, homodimer `2A<->B`, 2 coupled fast chain, concentration species in non-unit compartment; fast+event explicitly refused), unit normalization (`mmol`/`mL`/`min`/`item`/`uL`; mixed incompatible units explicitly refused).
  - SBML `comp`, `multi`, `arrays` packages vs `libsbml` `CompFlatteningConverter` + `libRoadRunner`: `timeConversionFactor` & `extentConversionFactor`, `replacedElement` with `conversionFactor`, `replacedBy`, `ports`, `deletion` (reactions and events via `metaIdRef`), 2-level nested submodels, `delay()` & `rateOf()` with `timeConversionFactor`, hand-crafted SBML-multi `subListOfSpeciesFeatures` (`relation="or"`), 1D & 2D arrays with arithmetic indices, `<vector>` `initialAssignment`, arrayed events & `rateRule`s.
  - SBML Export (`writeSBML` & `writeSBMLMulti`, `0` `libsbml` errors, `<= 1e-8` vs `libRoadRunner` / round-trip): `TotalRate` homodimers & compartments, `Sat`/`MM`/`Hill`, `tfun` (linear & step), local functions, derived compartment volumes, time-dependent parameters, post-`setParameter`/`setVolume`/`setConcentration` state, `Species` count-filter observables, multi-arg `min`/`max`/`sum`/`avg`/`sign`/`floor`/`ceil`/`rem`/`quotient`/`rint`/trig/hyperbolic/modulo/XOR/`log2`/factorial, `bng3_events` export (L2 and L3V2 with delay/priority/`initialValue=false`/param assignments), `writeSBMLMulti` round-trip on single-compartment 3D & wildcards (clean refusals on energy patterns, `mratio`, `DeleteMolecules`, non-ground `Species` obs).
- **Lane 1 — Parser, Expressions & Actions vs `BNG2.pl`** (`<= 1e-11`): `setParameter` (derived params, expressions, seed species, compartment volume), `saveParameters`/`resetParameters`, `setConcentration`/`addConcentration` (complexes, compartments, generated species, fixed `$` species, symbolic vs numeric overrides, post-`setParameter`), `saveConcentrations`/`resetConcentrations` (named labels + `setParameter`), `setVolume` + `continue=>1`, `parameter_scan` (`reset_conc=>0/1`, `log_scale=>1`, `par_scan_vals`, compartment volume scan), `bifurcate`, `quit()`, `stop_if` + `print_on_stop`, `sample_times`, `substanceUnits("Concentration")`, `readFile(.net)` + `setParameter` + `simulate`, `writeModel({evaluate_expressions=>1})`, `Sat`/`MM`, zero-arg functions without parens, parameter named `t`.
- **Targeted Lane 5 — Stochastic & NFsim vs ODE & native `NFsim`**: SSA, NFnext, NFcore, RuleMonkey, and HPP (`generate_hybrid_model`) parity on 2-arg local functions, `DeleteMolecules`, `include_reactants`/`exclude_reactants`, `{MatchOnce}`, `Arrhenius` energy rules (compartments & homodimer symmetry), fixed `$Species`, `MoveConnected`, zero-order compartmental synthesis, `setParameter`/`setConcentration`/`setVolume` + `continue=>1` in NFsim, `equil`, SSA `stop_if`, and HPP basic/homodimer/functional-rate.

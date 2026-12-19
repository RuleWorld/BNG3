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

## 2026-12-19

- **Base**: `origin/fix/daily-redteam-2026-12-19-df` (`decf5336`) — stacked on `#1202`
- **Branch**: `fix/daily-redteam-2026-12-19`
- **Hunted lanes**:
  - **Lane 9**: ASan / UBSan Native C++ Fuzzing (`build-asan` with `-fsanitize=address,undefined -fno-omit-frame-pointer`: full CTest, core pytest suites under ASan/UBSan, structured & mutational fuzzing of `bng_cpp` and `_bionetgen_cpp` across BNGL, `.net`, BNG-XML, SBML, TFUN, BNGIR, NFcore/NFnext, PLA/PSA, RuleMonkey, HPP, exporters, and math builtins)
  - **Lane 8**: Python API, CLI & Bindings (`identifiability.py`, `petab.py`, `bngir.py`, `modelapi/sympy_odes.py`, `modelapi/bngmodel`, `gsa.py`, `scan.py`, `sensitivity.py`, `cli.py`, `model.py`, `compat/runner.py`, `simulator/`, `crnt.py`)
- **Open PRs deduplicated against**: #1203 (XppOdeWriter, ResolvedExpressionMathML, NetReader, BpslEvaluator), #1202 (SBML atomizer delay constant-folding, stack base), #1201/#1199 (NFnext & C++ atomizer perf), #1200 (C++ analysis math), #1198 (Playground analysis/MCP ports), #1193 (netgen/core perf), #1190 (2026-12-18 red-team pass: PLA/PSA delays, PythonExportWriter, jax_ode).

### Fixed Bugs

1. **RT-2026-12-19-01 (High — `python/bionetgen/identifiability.py`)**: `extract_symbolic_ode_system()` and `structural_identifiability()` with default `parameters=None` include derived BNGL parameters (e.g., `k2 = 3 * k1`, `A0 = 20 * k1`, `k_prod = k1 * k2`, `V2 = 3 * V0`, `k1 = exp(a)`) as independent free symbols instead of symbolically expanding them in terms of free parameters, causing base parameters to disappear from the ODEs and be falsely classified as `non_identifiable` (and silently bypassing non-rational derived-parameter guards).
   - **Minimal reproducers**:
     - `k1 0.5`, `k2 3 * k1`, `A0 20 * k1`, `A() A0`, `A() -> B() k2` with default `structural_identifiability(model)`.
     - `k1 0.2`, `k2 0.5`, `k_prod k1 * k2`, `X() -> 0 k_prod` and `V0 2.0`, `V2 3 * V0`, `CP 3 V2` and `a 1.0`, `k1 exp(a)` with default `parameters=None`.
   - **Independent oracle comparison**: Exact analytical solution `B(t) = 20*k1*(1 - exp(-3*k1*t))` uniquely determines `k1` (`globally_identifiable`). Before fix, `structural_identifiability(model)` returned `k1: non_identifiable`, `k2: globally_identifiable`, `A0: globally_identifiable`, and silently accepted `k1 = exp(a)` instead of raising `UnsupportedModelError`.
   - **Root cause**: When `parameters is None`, `target_param_names` defaulted to `[p.name for p in model.parameters]`, placing every derived parameter into `target_param_set` so `raw_fixed` was empty and derived expressions were never substituted.
   - **Fix commit**: `533a5285` (`fix(identifiability): expand derived parameters by default instead of treating them as independent targets`).
   - **Regression tests**:
     - `tests/python/test_redteam_2026_12_19.py::test_identifiability_default_parameters_expands_derived_parameters`
     - `tests/python/test_redteam_2026_12_19.py::test_identifiability_default_parameters_product_derived_volume_and_nonrational_guard`

2. **RT-2026-12-19-02 (High — `python/bionetgen/petab.py`)**: In PEtab v1 `evaluate_nll()` with `preequilibrationConditionId`, BNGL parameter overrides applied during preequilibration (`pre_id`) permanently leak into the simulation condition (`sim_id`) whenever a parameter overridden in `pre_id` is absent from `parameters.tsv` and left empty in `sim_id` (and derived parameter formulas overwritten in `pre_id` are never restored).
   - **Minimal reproducer**: `0 -> A() k_prod (1.0)`, `A() -> 0 k_deg (0.5)`; `pre_c` sets `k_prod = 10.0` (`A_ss = 20.0`), `sim_c` leaves `k_prod` empty (nominal `1.0`), measured at `t = 2.0` (plus derived `k_prod = 2 * k_base` with empty vs `NaN`).
   - **Independent oracle comparison**: Exact analytical trajectory `A(2.0) = 2.0 + 18.0 * exp(-1.0) = 8.62182994` (and `8.0 + 12.0 * exp(-1.0) = 12.41455329` for derived restore). Before fix, `petab.evaluate_nll()` returned `20.00000000` (`+132%` error).
   - **Root cause**: `_apply_param_overrides(model, pre_params, pre_override_keys)` mutated `model` in-place; transitioning to `sim_id` only updated keys present in `sim_params` without restoring `model.snapshot_parameters()` first.
   - **Fix commit**: `d4488ba4` (`fix(petab): restore baseline model parameters after PEtab v1 preequilibration`).
   - **Regression tests**:
     - `tests/python/test_redteam_2026_12_19.py::test_petab_v1_preequilibration_does_not_leak_overrides_into_simulation_condition`
     - `tests/python/test_redteam_2026_12_19.py::test_petab_v1_preequilibration_nan_retains_pre_value_and_empty_restores_derived_formula`

3. **RT-2026-12-19-03 (High — `python/bionetgen/petab.py`)**: In both PEtab v1 (`preequilibrationConditionId`) and PEtab v2 (`time = -inf` preequilibration), `evaluate_nll()` continues the simulation phase from `t_start = t_offset` (where `t_offset` is the preequilibration elapsed time, up to `1e4`) instead of resetting `time` to `0.0`, causing time-dependent rate laws (`time`, `tfun(..., time)`, etc.) to evaluate at `t_offset + t` rather than `t`.
   - **Minimal reproducer**: `inp() = k_prod * (1 + if(time >= 1.0, 1.0, 0.0))`, `0 -> A() inp()`, `A() -> 0 0.5`; preequilibrate at `k_prod = 0.0`, then simulate at `k_prod = 1.0` to `t = 0.5` and `t = 1.5` in both PEtab v1 and PEtab v2.
   - **Independent oracle comparison**: Exact analytical solution at `t = 0.5` is `2*(1 - exp(-0.25)) = 0.44239843`. Before fix, both PEtab v1 and v2 returned `0.88479686` (`+100%` error) because `time` started at `t_offset >= 1.0`.
   - **Root cause**: `evaluate_nll()` and `_evaluate_nll_v2()` left `t_offset = float(pre_res["time"][-1])` and ran the simulation phase with `continue_simulation=True` from `t_offset` instead of transferring preequilibrated species amounts via `_cpp.continue_simulation_from(net, net)` and resetting the ODE clock via `_cpp.reset_simulation(net)`.
   - **Fix commit**: `19bfa810` (`fix(petab): reset simulation time clock to zero after PEtab v1 and v2 preequilibration`).
   - **Regression test**:
     - `tests/python/test_redteam_2026_12_19.py::test_petab_v1_and_v2_preequilibration_resets_simulation_time_clock_to_zero`

4. **RT-2026-12-19-04 (High — `python/bionetgen/petab.py`)**: PEtab v1 and v2 `evaluate_nll()` fail with `PEtabError: Unknown symbol '<param>'` whenever `observableFormula` or `noiseFormula` references a BNGL model parameter (including derived model parameters or PEtab v2 mapped aliases) not repeated in `parameters.tsv` or `conditions.tsv`.
   - **Minimal reproducer**: BNGL model with `k_base 1.0`, `scale_derived 3.0 * k_base`, `sigma_bngl 0.25`, condition `k_base = 2.0`, `observableFormula = scale_derived * Atot` (or mapped `pe_scale * Atot` in v2), `noiseFormula = sigma_bngl`.
   - **Independent oracle comparison**: Exact analytical simulated value is `6.0 * 4.0 * (1 - exp(-1.0)) = 15.17089341` with `sigma = 0.25`. Before fix, both PEtab v1 and v2 raised `PEtabError: Unknown symbol 'scale_derived'`.
   - **Root cause**: Formula evaluation `env` was populated exclusively from `sim_params` / `current_params` rather than merging evaluated BNGL model parameters (`_model_param_env(model)`).
   - **Fix commit**: `a89e4d41` (`fix(petab): expose evaluated BNGL model parameters to PEtab observable and noise formulas`).
   - **Regression test**:
     - `tests/python/test_redteam_2026_12_19.py::test_petab_v1_and_v2_formulas_resolve_bngl_model_and_derived_parameters`

### Deferred / Reproduced Only

- **BNGIR v0.2 stoichiometric count-relation observables on non-bare patterns (`python/bionetgen/bngir.py:1666-1678`)**: Valid canonical BNGL observable filters such as `Species Dim A(b!+)==2`, `Species TwoPhos A(s~p)==2`, `Species GeqOne A(s~p)>=1`, `Species CompA @CP:A(b)==1`, and `Species ComplexOne A(b!1).B(a!1)==1` are accepted by `BNG2.pl` (`rc=0`), BNG3's native parser/netgen/ODE, and BNGIR v0.1 (`0.0` round-trip diff), but `to_bngir(..., version="0.2")` and `semantic_equal()` reject them with `ValueError: count relation '==' requires a bare molecule pattern`. Deferred without altering behavior because an existing unit test (`tests/python/test_bngir_structural_helpers.py::test_v02_refuses_sited_count_relation_patterns`) explicitly asserts that rejection, requiring a maintainer contract decision on relaxing that v0.2 schema rule.

### Probed / Clean Surfaces

- **Lane 9 ASan + UBSan (`build-asan`, `-fsanitize=address,undefined -fno-omit-frame-pointer`)**:
  - Full C++ CTest under ASan+UBSan: **1010/1010 passed** (`0` sanitizer errors).
  - Core pytest suites under ASan+UBSan (`DYLD_INSERT_LIBRARIES=libclang_rt.asan_osx_dynamic.dylib`): **181/181 passed** (`0` sanitizer errors) across `test_audit_2026_12_01_nf`, `test_audit_2026_12_07_nfsim_rnf`, `test_audit_loop2_nfcore`, `test_audit_loop3_nfcore`, `test_audit_loop2_ode_events`, `test_audit_loop2_writers_sbml`, `test_native_events`, and `test_delayed_simulation_api`.
  - Structured & mutational fuzzing of `bng_cpp` (3 waves: extreme float/int counts & seeds across ODE/SSA/PLA/PSA/NFcore/NFnext/RuleMonkey, malformed `pla_config`/`poplevel`, math builtins `rem`/`quotient`/`factorial`/`mratio`/`rint`/`pow`/`if`/`tfun`, malformed `.net`/`.tfun` files, compartment cycles/zero-volume, HPP, all exporters & `visualize`, cyclic params/funcs, and 120 random byte/token-mutated BNGL files): **0 crashes / 0 ASan / 0 UBSan hits**.
  - Structured & mutational fuzzing of `_bionetgen_cpp` pybind11 bindings under ASan+UBSan (`convert_bng_xml_to_bngl` on 75 mutated BNG-XML inputs, `io.read_sbml`/`parse_sbml_ir`/`read_from_string_with_diagnostics`/`mathml_to_formula_xml` on 67 mutated SBML inputs, `_model_from_bngir_v02`, `analysis.network_metrics_adjacency`, mismatched `(model, network)` solver calls, `simulate_batch_ssa_cpu`, `viz.*`, `evaluate_math_builtin`, `evaluate_real_root`, `evaluate_static_arithmetic`, `io.format_bngl`): **0 crashes / 0 ASan / 0 UBSan hits**.
- **Lane 8 Python API, CLI & Bindings**:
  - `bionetgen.modelapi.sympy_odes.export_sympy_odes`: derivative parity vs native ODE (`<= 1e-5` rel) on nested & reverse-order user functions, `Sat`/`Hill`/`MM`, `if`/`min`/`max`/`&&`/`||`/`^^`/`!`/`rint`/`rem`/`quotient`/`factorial`/`mratio`, 2-arg local functions, `TotalRate` homodimers, and reverse-order derived parameters.
  - `bionetgen.modelapi.bngmodel` & `bionetgen.run` / `compat.runner` & `setup_simulator("libRR")`: round-trip & mutation parity (`<= 2.2e-7`) across compartments, modifiers, `MoveConnected`, local functions, `delay=`/`NonConsuming`, `Arrhenius`, `{MatchOnce}`, `Sat`/`MM`/`Hill`, `tfun`, and `include_products`/`exclude_products`.
  - `BioNetGenModel.set_parameter`, `set_seed_species_amount`, `add_reaction_rule`/`remove_reaction_rule`, `move_species_to_compartment`: cache invalidation & export parity (`0.00e+00` ODE/NF/`to_bngl`/`to_bngir`, `<= 3.2e-6` `write_sbml` -> `libRoadRunner`).
  - `parameter_scan`, `parameter_scan_2d`, `sensitivity_analysis`, `global_sensitivity` (Sobol & Morris): exact analytical & serial-vs-parallel parity including derived parameters, compartment volumes, and formula restoration after scanning derived parameters.
  - `bionetgen.bngir` v0.1/v0.2 round-trip & `semantic_equal`: verified on compartments, `DeleteMolecules`, `MoveConnected`, `{MatchOnce}`, `NonConsuming`, fixed species, energy patterns, and 2-arg local functions.
  - `bionetgen.cli`: verified `check`, `run`, `export`, `info`, `scan`, `sensitivity`, `visualize`, `notebook`.

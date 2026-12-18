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

## 2026-12-18

- **Base**: `origin/fix/daily-redteam-2026-12-18-df` (`95558586`) — stacked on `#1189`
- **Branch**: `fix/daily-redteam-2026-12-18`
- **Hunted lanes**:
  - **Lane 7**: Exporters & Cross-Backend Serialization (`PythonExportWriter`, `MatlabWriter`, `CppExportWriter`, `MexWriter`, `NetWriter`/`NetReader`, `SbmlWriter`, `XmlWriter`, and `python/bionetgen/jax_ode.py`)
  - **Lane 4 & non-NFnext Lane 5**: ODE/DAE/IDA analytical Jacobians, Euler/RK4 DAE manifold projection, `delay()` / `delay=tau` across ODE/SSA/PLA/PSA, and time-indexed `tfun` discontinuities
- **Open PRs deduplicated against**: #1189 (native event trigger piecewise-constant parameter factors, stack base), #1188 (NFnext perf), #1187 (MCP server), #1185 (C++ atomizer), #1161 (WASM Host ABI v1).

### Fixed Bugs

1. **RT-2026-12-18-01 (High — `cpp/engine/PsaSimulator.cpp`)**: `PsaSimulator::flushDueCompletions()` calls `rebuildPropensityTotals()` (which only re-sums the stale `a[]` array) without recomputing dependent reaction propensities `a[j]` and scaling factors `s[j]` after delayed completions modify species populations.
   - **Minimal reproducer**: `A() -> B() 20.0 delay=1.0`, `B() -> C() 5.0` starting from `A(0)=10`, simulated to `t_end=4.0` with `method=>"psa"`.
   - **Independent oracle comparison**: Exact analytical solution, native ODE, SSA, and PLA all yield `A(4)=0.0, B(4)=0.0, C(4)=10.0`. Before fix, PSA froze `B -> C` at zero propensity after `A` depleted and produced `B(4)=10.0, C(4)=0.0`.
   - **Root cause**: `flushDueCompletions()` updated `c[]` and called `rebuildPropensityTotals()` directly instead of re-evaluating `evalPropensity(jrxn, s[jrxn])` across `rxnUpdateRxn_[completedRxn]` for every completed reaction.
   - **Fix commit**: `4d70e45d` (`fix(psa): recompute dependent propensities after delayed reaction completions`).
   - **Regression test**: `tests/python/test_redteam_2026_12_18.py::test_psa_delayed_completion_updates_downstream_propensities`.

2. **RT-2026-12-18-02 (High — `cpp/engine/SimulationSession.hpp`, `cpp/engine/PlaSimulator.cpp`, `cpp/engine/PsaSimulator.cpp`, `cpp/engine/OdeIntegrator.cpp`)**: PLA and PSA store pending delayed reaction completions in a local stack priority queue and never persist or restore them via `network_.simulationSession`, silently losing all in-flight mass across `continue=>1`.
   - **Minimal reproducer**: `A() -> B() 1.0 delay=1.0` starting from `A(0)=200`, `simulate({method=>"pla"|"psa",t_end=>0.5,n_steps=>5,seed=>42})` followed by `simulate({method=>"pla"|"psa",t_end=>10.0,n_steps=>19,continue=>1,seed=>42})`.
   - **Independent oracle comparison**: Exact mass conservation requires `A(10) + B(10) = 200` (satisfied by ODE DDE to `4e-8` and SSA `continue=>1`). Before fix, both PLA and PSA dropped all 88 in-flight molecules at `t=0.5`, leaving `A(10) + B(10) = 112.0`.
   - **Root cause**: `PlaSimulator::simulate` and `PsaSimulator::simulate` already snapshotted/replaced `SimulationSession` for RNG state, but kept `pendingCompletions` local instead of serializing them (with multiplicity `count`) into `SimulationSession::pendingCompletions`.
   - **Fix commit**: `866167b8` (`fix(pla,psa): persist pending delayed completions across continue=>1`).
   - **Regression tests**: `tests/python/test_redteam_2026_12_18.py::test_pla_and_psa_preserve_delayed_completions_across_continue[pla|psa]`.

3. **RT-2026-12-18-03 (High — `cpp/io/PythonExportWriter.cpp`)**: `writeCPYfile()` emits runtime helper function definitions (`_bng_truthy`, `_bng_min`, `_bng_max`, etc.) before rendering reaction `delay=` expressions, causing exported Python DDE scripts whose `delay=` uses any helper builtin to crash with `NameError`.
   - **Minimal reproducer**: `A() -> B() k delay=if(flag, min(t1, t2), max(t1, t2))` exported via `writeCPYfile()`.
   - **Independent oracle comparison**: Native ODE DDE matches the analytical delayed exponential (`B(t) = 10*(1 - exp(-0.5*(t-1)))` for `t > 1`). Before fix, executing the exported `*_pyode.py` crashed with `NameError: name '_bng_truthy' is not defined` (and omitted `_bng_min`/`_bng_max`).
   - **Root cause**: `lagExprs` were rendered via `renderExprToPython(expandedDelay, ..., helpers)` after the `if (helpers.need...)` helper-emission block had already written to `py`.
   - **Fix commit**: `08803cbc` (`fix(io): emit Python export helpers referenced by reaction delay expressions`).
   - **Regression test**: `tests/python/test_redteam_2026_12_18.py::test_python_dde_export_emits_helpers_used_in_delay_expression`.

4. **RT-2026-12-18-04 (High — `cpp/io/PythonExportWriter.cpp`)**: Exported Python ODE/DDE scripts do not split integration at time-indexed `tfun(..., time, method=>"step")` discontinuity knots, causing adaptive SciPy integrators (`odeint` / `solve_ivp`) to step completely over narrow step pulses.
   - **Minimal reproducer**: `src() = tfun([0.0, 1.0, 1.05, 10.0], [0.0, 100.0, 0.0, 0.0], time, method=>"step")`, `0 -> A() src()`, exported with `writeCPYfile({t_end=>10,n_steps=>10,stiff=>1|0})`.
   - **Independent oracle comparison**: Exact analytical integral is `5.0`, and native CVODE yields `5.000000`. Before fix, exported Python scripts produced `0.0` for both `stiff=1` and `stiff=0`.
   - **Root cause**: `PythonExportWriter` recorded `_bng_tfun` table arrays in `calc_ratelaws` without collecting time-indexed step jump knots or splitting `simulate()` into smooth sub-intervals with left-limit right endpoints.
   - **Fix commit**: `2122e91d` (`fix(io): split Python ODE/DDE export integration at step-TFUN discontinuity knots`).
   - **Regression tests**: `tests/python/test_redteam_2026_12_18.py::test_python_export_respects_tfun_step_discontinuity_knots[1|0]`.

5. **RT-2026-12-18-05 (High — `python/bionetgen/jax_ode.py`)**: JAX ODE TFUN fails with `FileNotFoundError` on model-relative TFUN file paths and integrates across time-indexed `method=>"step"` discontinuity knots without splitting RK4 steps or using left-limits, causing severe numerical errors.
   - **Minimal reproducers**:
     - Relative file: `tfun('pulse.tfun', time, method=>"step")` inside a `.bngl` loaded from a non-CWD directory.
     - Narrow pulse: `tfun([0.0, 1.0, 1.05, 10.0], [0.0, 100.0, 0.0, 0.0], time, method=>"step")` with `t_end=10, n_steps=10`.
     - Grid-aligned jump: `tfun([2.0, 4.0], [3.0, 7.0], time, method=>"step")` with `t_end=5, n_steps=50`.
   - **Independent oracle comparison**: Native CVODE and exact analytical integrals give `5.0` (relative file), `5.0` (narrow pulse), and `19.0` (grid-aligned jump). Before fix, `simulate_jax_ode` raised `FileNotFoundError` on relative files, produced `33.3333` (`+567%` error) on the narrow pulse, and produced `19.0667` (`+0.067` error) on the grid-aligned jump.
   - **Root cause**: `_eval_expr` only checked `os.path.exists(tfun_path)` relative to CWD instead of `model.source_path`'s directory, and `simulate_jax_ode` ran a uniform `lax.scan` RK4 loop whose `k4` stage evaluated post-jump values at step boundaries and skipped interior sub-interval pulses.
   - **Fix commit**: `47ebee44` (`fix(jax): resolve relative TFUN files and split RK4 steps at step-TFUN knots`).
   - **Regression tests**:
     - `tests/python/test_redteam_2026_12_18.py::test_jax_ode_resolves_relative_tfun_file_from_model_directory`
     - `tests/python/test_redteam_2026_12_18.py::test_jax_ode_respects_step_tfun_discontinuity_knots_and_left_limit`

### Deferred / Reproduced Only

- **Step-TFUN knot splitting in MATLAB (`MatlabWriter.cpp`), C++ (`CppExportWriter.cpp`), and MEX (`MexWriter.cpp`) exporters**: Inspected generated outputs for narrow step-TFUN pulses; like `PythonExportWriter` prior to `2122e91d`, those three exporters embed the TFUN table arrays without explicit step-knot breakpoints. Deferred to a follow-up pass to keep this PR focused (5 verified fixes) and because MATLAB/MEX execution oracles are not installed locally for end-to-end runtime verification.

### Probed / Clean Surfaces

- **ODE Analytical Jacobians & Dense vs Sparse/GMRES CVODE** (`cpp/engine/OdeIntegrator.cpp`): `pow(A, B)` with state-dependent exponent, `A^1.5 + sqrt(A)` from `A(0)=0`, homodimer multiplicity functional rates (`Molecules` vs `Species`), stiff Robertson with `TotalRate` functional rates, `Sat`/`Hill`/`min`/`max`/`if`/`mratio`/`factorial` — all dense vs sparse agreed to `<= 1.01e-8`.
- **DAE Algebraic Rules across IDA (dense & sparse), RK4, and Euler** (`cpp/engine/OdeIntegrator.cpp`): nonlinear time-varying quadratic DAE (`Z^2 + Z - X - 1 - 0.5*t = 0`), negative algebraic variable (`Z = X - 5`), coupled 2-variable nonlinear DAE — all satisfied algebraic residual `<= 9.3e-12` and matched IDA dense within solver order tolerances.
- **SBML Export (`writeSBML`) vs `libRoadRunner`**: `rint`/`quotient`/`rem`/`factorial`/`^` associativity, inline linear & step `tfun`, `Sat`/`Hill`/`MM` (4-arg), nested logical `&&`/`!`/`^^`/`if` — all passed `<= 1.2e-8`.
- **`.net` Round-Trip (`NetWriter` -> `NetReader` -> ODE)**: consuming & catalytic `NonConsuming` delayed reactions, observable-indexed step `tfun`, `2^3^2` & `-2^2`, `Sat`/`Hill`/`MM`, compartments + `TotalRate` — all passed `<= 5e-13`.
- **XML Export (`writeXML`) vs Native `NFsim`**: bidirectional `%tag` local function and bivalent homodimer symmetry — both ran cleanly and matched BNG3 NF trajectories.
- **Delayed Reaction Edge Cases**: fixed species `$A` with `delay=tau` (ODE/SSA/PLA/PSA), compartment volume scaling with `delay=tau` (ODE exact `50/7` & `40.0`, SSA/PLA/PSA 30-run ensemble means consistent), ODE & SSA `continue=>1` with both `delay=tau` and `delay(expr, tau)`, fail-closed rejection of `delay(x, tau)` in PLA/PSA and consuming `NonConsuming` negative net stoichiometry.
- **JAX ODE**: observable-indexed linear `tfun` (`1.73e-4` vs native ODE) and math builtins (`rint`, `quotient`, `rem`, `2^3^2`, `-2^2`, `factorial`, `mratio`: `5.51e-6` vs native ODE).


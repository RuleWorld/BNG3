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

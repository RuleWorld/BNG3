# BNG3 Adversarial Bug Sweep Report (2026-12-01 — 8-Way Parallel Single-Round Audit)

- **Audited commit**: `ede8c8f2` (`origin/main` / source-identical `756a40fb`)
- **Methodology**: Single-round, 8-way parallel adversarial audit across non-overlapping subsystems of `RuleWorld/BNG3`. Every auditor worked strictly from source code and independent runtime verification against `build/cpp/_bionetgen_cpp`, `build/cpp/bng_cpp`, `libsbml 5.21.1`, `roadrunner 2.10.0`, `jax 0.11.2`, exact analytical solutions, conservation laws, and cross-engine parity (ODE / SSA / PLA / PSA / NFsim / NFnext / Metal GPU / JAX). Prior audit reports (`tasks/audits/`), `CHANGELOG.md`, and `docs/CURRENT_PROGRESS.md` were excluded from auditor context to prevent anchoring or duplication bias.
- **Triage & Independent Verification**: All findings were reviewed for deduplication, cross-domain interactions, and alignment with `docs/DECISIONS.md` and existing tests; critical/high findings were independently re-executed by the coordinator (catching one nuanced BNG2.pl precedence convention in `PARSE-1` and cross-linking it with `NetWriter` and `SbmlReader`).
- **Resolution Status**: **81 of 83 findings fully FIXED** and **2 findings PARTIALLY FIXED** (`PARSE-1` and `PARSE-12`, where the remaining sub-parts require regenerating `cpp/parser/generated/` with ANTLR 4.13.2 CLI, which is not installed locally: chained unary `--2`/`!!1`, stoichiometric qualifiers on non-empty observable patterns `A(x~p)==1`, and Fortran-float-colliding state names `~1e2`). Every fix is covered by dedicated regression suites in `tests/python/test_audit_2026_12_01_*.py`.

## Executive Summary

| Domain | Prefix | Scope | Critical | High | Medium | Total | Dynamic / Static |
|---|---|---|---:|---:|---:|---:|---|
| 1 | `PARSE` | `cpp/parser/`, `cpp/ast/`, `cpp/core/`, `cpp/units/` | 3 | 8 | 1 | 12 | 12 / 0 |
| 2 | `COMP` | `cpp/compile/`, `cpp/compile/energy/` | 0 | 8 | 2 | 10 | 9 / 1 |
| 3 | `ENG` | `cpp/engine/` (incl. `gpu/`), `cpp/actions/`, `cpp/cli/`, `cpp/console/` | 0 | 6 | 3 | 9 | 9 / 0 |
| 4 | `IO` | `cpp/io/`, `cpp/bindings/` | 3 | 7 | 1 | 11 | 11 / 0 |
| 5 | `NF` | `cpp/nfnext/`, `cpp/nfsim/` | 4 | 6 | 0 | 10 | 10 / 0 |
| 6 | `ATOM-PARSE` | Atomizer SBML parser, core IR, multi, comp, arrays, units, archive | 3 | 5 | 2 | 10 | 10 / 0 |
| 7 | `ATOM-LOWER` | Atomizer BNGL writer, events, delays, fast reactions, `sbml.py` | 5 | 5 | 1 | 11 | 11 / 0 |
| 8 | `PY` | Python API, BNGIR, JAX ODE/SSA, scan/sensitivity, CLI, compat, `modelapi` | 1 | 5 | 4 | 10 | 10 / 0 |
| **Total** | | **All maintained C++ & Python subsystems** | **19** | **50** | **14** | **83** | **82 / 1** |

### Key Cross-Domain Interactions Noted During Triage
- **`PARSE-1` × `COMP-9` × `IO` (`SbmlReader`)**: Canonical BNG2.pl (noted in `tests/python/test_audit_wave1_writers.py:135`) evaluates `-2^2` as `(-2)^2 = +4` and `2^3^2` as `(2^3)^2 = 64`, which `cpp/parser/BNGParser.g4` currently mirrors — **however**, `cpp/io/NetWriter.cpp:80-81, 232` (`StringExpressionParser`) implements the opposite convention (`-2^2 = -4`, `2^3^2 = 512`), creating an internal precedence contradiction inside BNG3. Additionally, `SbmlReader::mathExpression` currently relies on `BNGParser`'s `-x^2 == (-x)^2` binding when omitting parentheses on unary `<minus/>` inside `<power/>`; any harmonization of `^` precedence must update `BNGParser`, `NetWriter::StringExpressionParser`, `CompiledRateLaw::evaluateRateString` (`COMP-9`), and `SbmlReader` together.
- **GPU workstream (`DECISIONS.md` item 17 / `#474`)**: `[ENG-2]` (zero-propensity rule firing on Metal/CUDA NFnext) and `[ENG-3]` (unbounded MRR GPU/host memory leak on Metal) were dynamically verified on Apple Metal hardware and are directly actionable under `#474`.

---

## Domain 1 (`PARSE`): BNGL Parser, AST, Expression Evaluation, Graph Core & Units

### [PARSE-1] Grammar defects in unary/equality precedence and internal exponentiation precedence contradiction between `BNGParser` and `NetWriter`
- **Severity**: High
- **Verification**: `[VERIFIED DYNAMICALLY]`
- **Location**:
  - `cpp/parser/BNGParser.g4:347-366, 647-669` (`equality_expr`, `rate_law_eq_expr`, `power_expr`, `unary_expr`, `rate_law_pow_expr`, `rate_law_unary_expr`)
  - `cpp/parser/BNGAstVisitor.cpp:2308-2311, 2379-2382` (`buildPower`, `buildRateLawPower`)
  - `cpp/io/NetWriter.cpp:80-81, 232` (`StringExpressionParser`)
- **Root Cause**:
  1. `unary_expr : (PLUS | MINUS | EMARK | TILDE)? primary_expr;` is non-recursive, rejecting valid chained unary operators such as `--2`, `!!1`, `-+2`.
  2. `equality_expr` (`BNGParser.g4:647-653`) and `rate_law_eq_expr` (`BNGParser.g4:347-349`) collapse `<, <=, >, >=` and `==, !=` into one left-associative precedence tier instead of binding relational operators tighter than equality operators.
  3. While `BNGParser.g4` binds unary `-` tighter than `^` and makes `^` left-associative (`-2^2 == +4`, `2^3^2 == 64`, matching canonical BNG2.pl per `tests/python/test_audit_wave1_writers.py:135`), `cpp/io/NetWriter.cpp:80-81, 232` (`StringExpressionParser`) explicitly implements right-associative `^` with lower unary precedence (`-2^2 == -4`, `2^3^2 == 512`), causing BNG3's own expression parsers to contradict one another on identical BNGL expressions (e.g., `exp(-x^2)` evaluates to `exp(+4)` in `BNGParser` vs `exp(-4)` in `NetWriter::StringExpressionParser`).
- **Reproducer**:
```bash
PYTHONPATH=python:build/cpp python3 -c '
import _bionetgen_cpp as cpp
for s, extra in [("-2^2",""), ("exp(-x^2)","x 2"), ("2^3^2",""), ("0 == 1 < 0",""), ("--2","")]:
    bngl = f"begin model\nbegin parameters\n{extra}\nres {s}\nend parameters\nend model\n"
    try:
        m = cpp.parse_string(bngl)
        p = m.get_parameter("res")
        print(s, "->", p.value, "ast=", p.expression.to_string())
    except Exception as e:
        print(s, "-> ERROR:", e)
'
```
- **Observed vs Expected**:
  - `0 == 1 < 0` -> `0.0` (`((0 == 1) < 0)`), expected `1.0` (`(0 == (1 < 0))`).
  - `--2` -> `BNGL syntax errors in <string>: 1 error(s)`, expected `2.0`.
  - `-2^2` -> `4.0` (`((-2) ^ 2)`) and `2^3^2` -> `64.0` (`((2 ^ 3) ^ 2)`), contradicting `NetWriter::StringExpressionParser` (`-4.0` and `512.0`).
- **Impact**: Mixed relational/equality expressions silently evaluate to wrong booleans; chained unary operators fail to parse; `^`/unary precedence diverges between `BNGParser` and `NetWriter`.

### [PARSE-2] `Node::get_BNG2_string()` silently corrupts `!?` wildcard bonds into `!+` (bound-only), corrupting `generate_hybrid_model` rules and pattern serialization
- **Severity**: Critical
- **Verification**: `[VERIFIED DYNAMICALLY]`
- **Location**:
  - `cpp/core/Node.cpp:298-327` (`Node::get_BNG2_string`)
  - `cpp/core/State.cpp:120-131` (`LabelState::operator==`)
  - `cpp/core/PatternGraph.cpp:921-947` (`PatternGraph::computeFingerprint`)
- **Root Cause**: `BondState` inherits `LabelState::operator==`, which returns `true` whenever either operand is `"?"`. Therefore `BondState("?") == BOUND_STATE` is `true`. In `Node::get_BNG2_string`, every `!?` bond node has `in_degree == 1 < 2` and satisfies `get_state() == BOUND_STATE`, so it is serialized as `"!+"` and the `"!?"` branch is unreachable dead code. The exact same bug exists in `PatternGraph::computeFingerprint()` (`PatternGraph.cpp:921-947`), making line 946 (`sig += "!?";`) unreachable.
- **Reproducer**:
```bash
PYTHONPATH=python:build/cpp python3 -c '
import tempfile, os, _bionetgen_cpp as cpp
bngl = """begin model
begin parameters
  k 1.0
end parameters
begin molecule types
  A(b)
  B(a)
  P()
  L() population
end molecule types
begin seed species
  A(b) 100
  A(b!1).B(a!1) 100
  P() 100
end seed species
begin population maps
  P() -> L()
end population maps
begin reaction rules
  r1: A(b!?) + P() -> P() k DeleteMolecules
end reaction rules
end model
generate_hybrid_model({overwrite=>1, execute=>0})
"""
m = cpp.parse_string(bngl)
print("AST reactant_patterns:", m.reaction_rules[0].reactant_patterns)
with tempfile.TemporaryDirectory() as td:
    p = os.path.join(td, "t.bngl")
    open(p, "w").write(bngl)
    m2 = cpp.parse_file(p)
    cpp.execute(m2, p)
    for line in open(os.path.join(td, "t_hpp.bngl")).read().splitlines():
        if "r1" in line: print("HPP rule:", line.strip())
'
```
- **Observed vs Expected**:
  - Observed: `AST reactant_patterns: ['A(b!+)', 'P()']` and generated hybrid model rule `r1_v1: A(b!+) + L() -> L() k DeleteMolecules`.
  - Expected: `['A(b!?)', 'P()']` and `r1_v1: A(b!?) + L() -> L() k DeleteMolecules`.
- **Impact**: `generate_hybrid_model` (`RefineRule.cpp:382`), `PopulationMappingRule.cpp:465-469`, and Python `ReactionRule` pattern strings silently turn `!?` (bound-or-unbound) into `!+` (must-be-bound), dropping unbound species from refined rules.

### [PARSE-3] Compartment-prefixed observables (`@COMP:pattern`) silently ignore compartment filtering inside local functions (`%x::`)
- **Severity**: Critical
- **Verification**: `[VERIFIED DYNAMICALLY]`
- **Location**: `cpp/core/PatternMatching.cpp:159-170` (`countPatternMatches`, `countPatternMatchesForScopedMolecule`)
- **Root Cause**: Unlike `patternMatchesSpecies` (`PatternMatching.cpp:121-129`), `countPatternMatchesForScopedMolecule(patternSpecies, species, scopedMolecule)` (`PatternMatching.cpp:164-170`) immediately discards `species.getCompartment()` and forwards to `countPatternMatchesForScopedMolecule(patternSpecies, species.getGraph(), scopedMolecule)`. Because `PatternGraphBuilder` does not attach species-level `@COMP:` prefixes to individual molecule nodes (`PatternGraphBuilder.cpp:125-128`), compartment-prefixed observable patterns match species in *all* compartments when evaluated as local-function arguments.
- **Reproducer**:
```bash
PYTHONPATH=python:build/cpp python3 -c '
import _bionetgen_cpp as cpp
bngl = """begin model
begin compartments
  EC 3 100
  PM 2 10 EC
  CP 3 100 PM
end compartments
begin molecule types
  A(b, s~u~p)
end molecule types
begin seed species
  @EC:A(b!1, s~u).A(b!1, s~p) 10
  @CP:A(b!1, s~u).A(b!1, s~p) 10
end seed species
begin observables
  Molecules P_CP @CP:A(s~p)
  Molecules EC_pp @EC:A(b!1, s~p).A(b!1, s~p)
  Molecules CP_pp @CP:A(b!1, s~p).A(b!1, s~p)
end observables
begin functions
  rate_fn(x) = P_CP(x)
end functions
begin reaction rules
  %x::A(s~u) -> %x::A(s~p) rate_fn(x)
end reaction rules
end model
"""
m = cpp.parse_string(bngl)
net = cpp.generate_network(m)
ode = cpp.simulate_ode(m, net, t_end=1.0, n_steps=5)
print("EC_pp(1)=", ode["observables"]["EC_pp"][-1], "CP_pp(1)=", ode["observables"]["CP_pp"][-1])
'
```
- **Observed vs Expected**:
  - Observed: `EC_pp(1) = 12.642410793490665`, `CP_pp(1) = 12.642410793490665`. (Replacing `@CP:A(s~p)` with `A(s~p)@CP` yields `EC_pp(1) = 0.0`.)
  - Expected: `EC_pp(1) = 0.0`, `CP_pp(1) = 12.642410793490665`.
- **Impact**: Silent cross-compartment rate leakage in compartmentalized models using local functions with prefix-compartment observables.

### [PARSE-4] Unbounded recursion in `UnitParser` causes SIGSEGV stack overflow on deeply nested unit parentheses (bypasses `validateNestingDepth`)
- **Severity**: Critical
- **Verification**: `[VERIFIED DYNAMICALLY]`
- **Location**:
  - `cpp/units/Unit.cpp:240-312` (`UnitParser::parseFactor`, `UnitParser::parseProduct`)
  - `cpp/parser/BNGAstVisitor.cpp:1487, 1876-1885, 2646, 3522-3523` (`normalizeUnitSyntax`, `validateNestingDepth`, `parseModelSource`)
- **Root Cause**: `normalizeBNGLSource` runs `normalizeUnitSyntax` before `validateNestingDepth`, rewriting `[unit_expr]` into quoted `setOption("__bng3_unit_parameter:k", "unit_expr")`. `validateNestingDepth` skips quoted strings, allowing arbitrarily deep parentheses to reach `UnitParser::parseFactor() -> parseProduct() -> parseFactor()`, which has no recursion depth limit.
- **Reproducer**:
```bash
PYTHONPATH=python:build/cpp python3 -c '
import _bionetgen_cpp as cpp
u = "(" * 50000 + "s" + ")" * 50000
cpp.parse_string(f"begin model\nbegin parameters\n  k 1.0 [{u}]\nend parameters\nend model\n")
'
```
- **Observed vs Expected**:
  - Observed: Process crashes with `SIGSEGV` (exit code `-11`).
  - Expected: Clean `std::runtime_error` / `UnitParseResult` error rejecting excessive nesting depth.
- **Impact**: Memory-safety / DoS crash on crafted or malformed BNGL unit annotations (and via `begin units` / `Model.define_unit`).

### [PARSE-5] `parseModelSource` does not check ANTLR lexer errors, silently dropping invalid characters (e.g., Unicode minus `−5` becomes `+5.0`)
- **Severity**: High
- **Verification**: `[VERIFIED DYNAMICALLY]`
- **Location**: `cpp/parser/BNGAstVisitor.cpp:3525-3536` (`parseModelSource`)
- **Root Cause**: Unlike `parseExpressionImpl` (`BNGAstVisitor.cpp:2453-2461`), `parseModelSource` does not register a `LexerErrorFlag` error listener on `BNGLexer`. ANTLR4's default lexer error recovery logs `token recognition error` to stderr, drops the offending character, and continues without incrementing `parser.getNumberOfSyntaxErrors()`.
- **Reproducer**:
```bash
PYTHONPATH=python:build/cpp python3 -c '
import _bionetgen_cpp as cpp
m = cpp.parse_string("begin model\nbegin parameters\n  k \u22125\n  k2 5`+1\nend parameters\nend model\n")
print("k =", m.get_parameter("k").value, "k2 =", m.get_parameter("k2").value)
'
```
- **Observed vs Expected**:
  - Observed: Parses with no exception; `k = 5.0` (sign silently flipped), `k2 = 6.0`.
  - Expected: Raises `ParseError`.
- **Impact**: Copy-pasted Unicode minus signs (`−`) or stray invalid characters silently flip signs/values instead of failing to parse.

### [PARSE-6] `PatternGraphBuilder` silently drops undeclared components, ignores molecule-level bond wildcards (`!+`/`!?`), and accepts dangling/hyperbond indices
- **Severity**: High
- **Verification**: `[VERIFIED DYNAMICALLY]`
- **Location**: `cpp/parser/PatternGraphBuilder.cpp:158-216` (`buildPatternGraph`)
- **Root Cause**:
  1. Lines 159-162: `if (componentType == nullptr) continue;` silently drops undeclared components, widening the pattern instead of erroring.
  2. `moleculePattern->pattern_bond_wildcard()` (`BNGParser.g4:170, 179-182`, e.g., `A(b)!+`) is parsed but never inspected by `buildPatternGraph`, silently discarding molecule-level bond constraints.
  3. Lines 185-195: `bondNodesById` never validates that each bond ID has exactly 2 endpoints; dangling bond `A(b!1)` becomes a degree-1 `BOUND_STATE` node identical to `A(b!+)`, and 3-way hyperbonds (`A(b!1).B(a!1).C(a!1)`) are silently accepted.
- **Reproducer**:
```bash
PYTHONPATH=python:build/cpp python3 -c '
import _bionetgen_cpp as cpp
m1 = cpp.parse_string("begin model\nbegin molecule types\n  A(x~u~p)\nend molecule types\nbegin seed species\n  A(x~u) 100\nend seed species\nbegin reaction rules\n  A(typo~p) -> 0 1.0\nend reaction rules\nend model")
print("typo rule ->", m1.reaction_rules[0].reactant_patterns, "rxns=", cpp.generate_network(m1).num_reactions)
m2 = cpp.parse_string("begin model\nbegin molecule types\n  A(b,c)\n  B(a)\nend molecule types\nbegin seed species\n  A(b,c) 100\n  A(b,c!1).B(a!1) 100\nend seed species\nbegin reaction rules\n  A(b)!+ -> 0 1.0 DeleteMolecules\nend reaction rules\nend model")
print("A(b)!+ ->", m2.reaction_rules[0].reactant_patterns, "rxns=", cpp.generate_network(m2).num_reactions)
m3 = cpp.parse_string("begin model\nbegin molecule types\n  A(b)\n  B(a)\nend molecule types\nbegin seed species\n  A(b) 100\n  A(b!1).B(a!1) 100\nend seed species\nbegin reaction rules\n  A(b!1) -> 0 1.0 DeleteMolecules\nend reaction rules\nend model")
print("A(b!1) ->", m3.reaction_rules[0].reactant_patterns, "rxns=", cpp.generate_network(m3).num_reactions)
'
```
- **Observed vs Expected**:
  - `A(typo~p) -> 0`: Observed `reactant=['A()']`, `rxns=1` (degrades `A(x~u)`). Expected: validation error.
  - `A(b)!+ -> 0`: Observed `reactant=['A(b)']`, `rxns=2` (degrades unbound `A(b,c)`). Expected: `rxns=1` or explicit unsupported error.
  - `A(b!1) -> 0`: Observed `reactant=['A(b!+)']`, `rxns=1`. Expected: dangling bond error.
- **Impact**: Component-name typos silently widen reaction rules; molecule-level bond wildcards are silently dropped; malformed bonds silently change semantics.

### [PARSE-7] `Node::less` and `PatternGraph` comparators violate C++ strict weak ordering on wildcard states (`~?`/`!?`), scrambling canonical ordering and merging Nauty color cells
- **Severity**: High
- **Verification**: `[VERIFIED DYNAMICALLY]`
- **Location**:
  - `cpp/core/Node.cpp:165-178, 358-400` (`Node::less`, `Node::get_BNG2_string`)
  - `cpp/core/PatternGraph.cpp:318, 356-365, 656, 698-705` (`PatternGraph::get_BNG2_string`, `PatternGraph::find_canonical_order`)
  - `cpp/core/State.cpp:120-131` (`LabelState::operator==`)
- **Root Cause**: `Node::less` tests `node1->get_state() == node2->get_state()` before calling `get_state().less(...)`. Because `LabelState::operator==` treats `"?"` as equal to every state, equivalence is non-transitive (`"a" == "?"`, `"?" == "c"`, `"a" != "c"`), causing C++ UB in `std::sort`/`std::stable_sort`. In `PatternGraph::find_canonical_order` (`PatternGraph.cpp:698-705`), `Node::less(prev_node, curr_node) == false` sets `ptn[v_index-1] = 1`, placing concrete states like `b~a` and `b~c` into the same Nauty color cell whenever a `b~?` node sits between them.
- **Reproducer**:
```bash
PYTHONPATH=python:build/cpp python3 -c '
import _bionetgen_cpp as cpp
m = cpp.parse_string("""begin model
begin molecule types
  A(b~a~b~c,b~a~b~c,b~a~b~c,b~a~b~c)
end molecule types
begin reaction rules
  r1: A(b~?,b~a,b~?,b~c) -> 0 1.0
  r2: A(b~a,b~?,b~c,b~?) -> 0 1.0
end reaction rules
end model""")
print("r1:", m.reaction_rules[0].reactant_patterns[0])
print("r2:", m.reaction_rules[1].reactant_patterns[0])
states = ["~c"]*3 + ["~?"]*3 + ["~a"]*4
m2 = cpp.parse_string("begin model\nbegin molecule types\n  A(" + ",".join(["b~a~b~c"]*10) + ")\nend molecule types\nbegin reaction rules\n  A(" + ",".join("b"+s for s in states) + ") -> 0 1.0\nend reaction rules\nend model\n")
print("10-comp:", m2.reaction_rules[0].reactant_patterns[0])
'
```
- **Observed vs Expected**:
  - Observed: `r1: A(b~?,b~a,b~?,b~c)` vs `r2: A(b~a,b~?,b~c,b~?)`; `10-comp: A(b~c,b~c,b~c,b~?,b~?,b~?,b~a,b~a,b~a,b~a)` (`~c` sorted before `~a`).
  - Expected: Deterministic strict-weak-ordering canonical serialization and distinct Nauty color cells for concrete vs wildcard states.
- **Impact**: C++ UB in `std::sort`, non-canonical serialization of identical patterns, and broken Nauty color-cell partitioning on wildcard-containing graphs.

### [PARSE-8] Labeled compartment declarations (`label: COMP dim vol [parent]`) corrupt compartment name and parent
- **Severity**: High
- **Verification**: `[VERIFIED DYNAMICALLY]`
- **Location**: `cpp/parser/BNGAstVisitor.cpp:2893-2901` (`BNGAstVisitor::visitCompartment_def`)
- **Root Cause**: `BNGParser.g4:418-420` defines `compartment_def : (STRING COLON)? STRING INT expression STRING?;`. All `STRING` tokens land in `ctx->STRING()`, but `visitCompartment_def` unconditionally reads `names.front()` as `compName` and `names.back()` (when `names.size() > 1`) as `parentName`, without checking `ctx->COLON() != nullptr`.
- **Reproducer**:
```bash
PYTHONPATH=python:build/cpp python3 -c '
import _bionetgen_cpp as cpp
m = cpp.parse_string("begin model\nbegin compartments\n  c1: EC 3 100\n  c2: PM 2 10 EC\nend compartments\nend model")
for c in m.compartments:
    print(c.name, c.dimension, c.volume, repr(c.parent))
'
```
- **Observed vs Expected**:
  - Observed: `c1 3 100.0 'EC'` and `c2 2 10.0 'EC'` (`PM` dropped; labels became compartment names; `EC` became `c1`'s parent).
  - Expected: `EC 3 100.0 ''` and `PM 2 10.0 'EC'`.
- **Impact**: Any BNGL file using labeled compartment declarations silently builds a corrupt compartment hierarchy.

### [PARSE-9] `ParameterList::expressionIsTimeDependent()` misclassifies all constant built-in math functions as time-dependent, falsely rejecting constant reaction delays
- **Severity**: High
- **Verification**: `[VERIFIED DYNAMICALLY]`
- **Location**:
  - `cpp/ast/ParameterList.cpp:84-119` (`ParameterList::expressionIsTimeDependent`)
  - `cpp/parser/BNGAstVisitor.cpp:3185-3189` (`BNGAstVisitor::visitReaction_rule_def`)
- **Root Cause**: `ParameterList::expressionIsTimeDependent` unconditionally returns `true` for every `ExpressionKind::Function` node (line 102) without checking whether the function is a pure mathematical builtin (`sqrt`, `exp`, `ln`, `abs`, `sin`, `min`, `max`, etc.) with time-independent arguments. `visitReaction_rule_def:3186` therefore rejects constant `delay=tau` parameters using math builtins, and `visitCompartment_def:2958` falsely marks constant volumes like `V = sqrt(100)` as `volumeTimeDependent`.
- **Reproducer**:
```bash
PYTHONPATH=python:build/cpp python3 -c '
import _bionetgen_cpp as cpp
cpp.parse_string("begin model\nbegin parameters\n  tau sqrt(4)\n  k 1.0\nend parameters\nbegin molecule types\n  A()\n  B()\nend molecule types\nbegin seed species\n  A() 10\nend seed species\nbegin reaction rules\n  A() -> B() k delay=tau\nend reaction rules\nend model")
'
```
- **Observed vs Expected**:
  - Observed: `RuntimeError: Reaction delay must be constant during a run and cannot depend on time`.
  - Expected: Accepted cleanly with constant delay `tau = 2.0`.
- **Impact**: Valid constant-delay models whose delay parameter uses math builtins are falsely rejected.

### [PARSE-10] Block-order-dependent AST evaluation silently misassigns seed species compartments and rejects valid models when blocks appear out of canonical order
- **Severity**: High
- **Verification**: `[VERIFIED DYNAMICALLY]`
- **Location**: `cpp/parser/BNGAstVisitor.cpp:2925, 3014-3026, 3151-3194` (`visitCompartment_def`, `visitSeed_species_def`, `visitReaction_rule_def`)
- **Root Cause**:
  1. `visitSeed_species_def` calls `inferCompartment(currentModel_->getCompartments())` during visitation. If `begin seed species` precedes `begin compartments`, `inferCompartment` returns `""` and line 3025 falls back to `extractTrailingCompartment`, grabbing `@CP` instead of 2D surface `@PM`.
  2. `visitCompartment_def` eagerly evaluates the volume expression against `getParameters()` (line 2925) instead of deferring to `refreshParameterDependentCompartments()`, throwing `Unknown parameter` if `compartments` precedes `parameters`.
  3. `visitReaction_rule_def` eagerly validates `delay=tau` against `getParameters()` (line 3152), failing if `reaction rules` precedes `parameters`.
- **Reproducer**:
```bash
PYTHONPATH=python:build/cpp python3 -c '
import _bionetgen_cpp as cpp
m = cpp.parse_string("""begin model
begin molecule types\n  A(b)\n  B(a)\nend molecule types
begin seed species\n  A(b!1)@PM.B(a!1)@CP 10\nend seed species
begin compartments\n  EC 3 100\n  PM 2 10 EC\n  CP 3 10 PM\nend compartments
end model""")
net = cpp.generate_network(m)
print("seed comp:", m.seed_species[0].compartment, "species:", net.species_names)
'
```
- **Observed vs Expected**:
  - Observed: `seed comp: CP`, `species: ['@CP::A(b!1)@PM.B(a!1)']`.
  - Expected: `seed comp: PM`, `species: ['@PM::A(b!1).B(a!1)@CP']`.
- **Impact**: Silently assigns transmembrane/surface complexes to the wrong 3D compartment when `seed species` precedes `compartments`, and rejects valid block orderings.

### [PARSE-11] Source pre-normalizers silently misalign seed units, expand integer-state transitions from comments, and leak `__bng3_kw_` mangling
- **Severity**: High
- **Verification**: `[VERIFIED DYNAMICALLY]`
- **Location**: `cpp/parser/BNGAstVisitor.cpp:633-773, 1226-1253, 1296-1297, 1471-1503, 3073` (`normalizeKeywordIdentifiersAndFunctions`, `maximumIntegerState`, `normalizeUnitSyntax`, `visitObservable_def`)
- **Root Cause**:
  1. `normalizeUnitSyntax` increments `seedIndex` once per physical line (line 1502), whereas `seed_species_block` allows multiple entries per line, shifting `[unit]` onto the wrong species; block-header checks (lines 1471-1479) also fail to strip `#` comments (`begin parameters # comment`).
  2. `maximumIntegerState` scans raw source without stripping `#` comments; a comment containing `~99` causes `A(s~^[0]) -> A(s~--)` on `A(s~0~1~2)` to expand into 99 invalid rules.
  3. When a parameter is named `species`, `normalizeKeywordIdentifiersAndFunctions` rewrites lowercase `species ObsA A()` to `__bng3_kw_species ObsA A()`, and `visitObservable_def` (line 3073) does not call `unmangleKeywordIdent()`.
- **Reproducer**:
```bash
PYTHONPATH=python:build/cpp python3 -c '
import _bionetgen_cpp as cpp
m = cpp.parse_string("begin model\nbegin molecule types\n  A()\n  B()\n  C()\nend molecule types\nbegin seed species\n  A() 10  B() 20\n  C() 30 [uM]\nend seed species\nend model")
print("seed units:", [(s.pattern, s.unit) for s in m.seed_species])
m2 = cpp.parse_string("begin model\nbegin molecule types\n  A(s~0~1~2)\nend molecule types\nbegin seed species\n  A(s~2) 10\nend seed species\n# note: ~99\nbegin reaction rules\n  A(s~^[0]) -> A(s~--) 1.0\nend reaction rules\nend model")
print("expanded rule count:", len(m2.reaction_rules))
m3 = cpp.parse_string("begin model\nbegin parameters\n  species 5\nend parameters\nbegin molecule types\n  A()\nend molecule types\nbegin observables\n  species ObsA A()\nend observables\nend model")
print("obs type:", repr(m3.observables[0].type))
'
```
- **Observed vs Expected**:
  - Seed units: `[('A()', ''), ('B()', 'uM'), ('C()', '')]` vs expected `[('A()', ''), ('B()', ''), ('C()', 'uM')]`.
  - Rule count: `99` vs expected `2`.
  - Observable type: `'__bng3_kw_species'` vs expected `'species'`.
- **Impact**: Silent wrong-species unit assignment, comments breaking valid models, and leaked keyword mangling.

### [PARSE-12] Lexer & grammar defects reject valid BNGL: `%` modulo without spaces (and inside `bng3_events`), stoichiometric observable qualifiers on non-empty patterns, `!-` explicit unbound bonds, and state names matching Fortran `FLOAT`
- **Severity**: Medium
- **Verification**: `[VERIFIED DYNAMICALLY]`
- **Location**:
  - `cpp/parser/BNGLexer.g4:255-261, 302-303, 313` (`MOLECULE_TAG_TOKEN` vs `MOD`, `EXPONENT_ALL`)
  - `cpp/parser/BNGParser.g4:131-134, 203-208, 239-243` (`state_name`, `bond_spec`, `observable_pattern`)
  - `cpp/parser/BNGAstVisitor.cpp:2749, 2757, 2760, 2765` (`visitEvent_def`)
- **Root Cause**:
  1. `MOLECULE_TAG_TOKEN` precedes `MOD: '%'`, so `10%3`/`a%b` fails to lex. Worse, `visitEvent_def` re-parses `ctx->expression()->getText()`, stripping spaces around `%` and turning valid `assignment: res = a % b` into unparseable `a%b`.
  2. `observable_pattern` rejects `==, >=, <, <=` on non-empty component patterns (`A(x~p)==1`).
  3. `bond_spec` omits `EMARK MINUS`, rejecting standard explicit unbound `A(b!-)`.
  4. `EXPONENT_ALL` lexes valid state names like `~1e2`, `~2d1`, `~1f0`, `~1g2` as `FLOAT`, rejected by `state_name`.
- **Reproducer**:
```bash
PYTHONPATH=python:build/cpp python3 -c '
import _bionetgen_cpp as cpp
for name, src in [
    ("10%3", "begin model\nbegin parameters\n  r 10%3\nend parameters\nend model\n"),
    ("event a % b", "begin model\nbegin parameters\n a 10\n b 3\n res 0\nend parameters\nbegin bng3_events version 1\n event \"e1\"\n  trigger: time >= 0.5\n  initial_value: true\n  persistent: true\n  use_values_from_trigger_time: true\n  assignment: res = a % b\n end event\nend bng3_events\nend model\n"),
    ("obs A(x~p)==1", "begin model\nbegin molecule types\n A(x~u~p)\nend molecule types\nbegin observables\n Species O A(x~p)==1\nend observables\nend model\n"),
    ("bond A(b!-)", "begin model\nbegin molecule types\n A(b)\nend molecule types\nbegin reaction rules\n A(b!-) -> 0 1.0\nend reaction rules\nend model\n"),
    ("state ~1e2", "begin model\nbegin molecule types\n A(s~0~1e2)\nend molecule types\nend model\n"),
]:
    try:
        cpp.parse_string(src); print(name, "-> OK")
    except Exception as e:
        print(name, "-> ERROR:", str(e).splitlines()[0])
'
```
- **Observed vs Expected**: All 5 fail with syntax/parse errors; all 5 are valid BNGL constructs.
- **Impact**: Breaks modulo in `bng3_events` even with spaces, and rejects valid BNGL patterns, explicit unbound wildcards, and alphanumeric state names.

---

## Domain 2 (`COMP`): Network Generation, Rule Compilation & Energy BNG

### [COMP-1] `wholeReactantPermutationFactor()` drops `0.5` symmetry factor on 4 classes of symmetric rules, doubling NFsim and BNG-XML rates
- **Severity**: High
- **Verification**: `[VERIFIED DYNAMICALLY]`
- **Location**: `cpp/compile/CompiledRule.hpp:130-237` (`CompiledRuleDirection::wholeReactantPermutationFactor`)
- **Root Cause**: `wholeReactantPermutationFactor()` (consumed by `NFinput_reactions_fromCompiled.cpp:3436, 3801` and `XmlWriter.cpp:2395`) bails out and returns `1.0` in four valid symmetric cases:
  1. **Symmetric compartment transport** (lines 153–202): compares `(moleculeType, effectiveCompartment)` multisets of surviving reactants vs non-added products (`EC` vs `CP`).
  2. **Symmetric product filters** (lines 135–137): unconditionally returns `1.0` if any filter has `filter.products == true`, even when symmetric across interchangeable reactants.
  3. **Differently ordered identical multi-molecule reactant patterns** (lines 207–226): `patternsInterchangeable` requires identical molecule array order (`A.B + B.A` returns `1.0`).
  4. **Unbonded multi-molecule synthesized products** (lines 141–147): returns `1.0` whenever an `AddMolecule` targets a product pattern with `> 1` molecules even when disjoint from the symmetric reactants.
- **Reproducer**:
```bash
PYTHONPATH=python:build/cpp python3 -c "
import _bionetgen_cpp as cpp, numpy as np
cases = [
('sym_state_transport', 'begin model\nbegin parameters\n  k 0.005\nend parameters\nbegin compartments\n  EC 3 1.0\n  PM 2 1.0 EC\n  CP 3 1.0 PM\nend compartments\nbegin molecule types\n  A(s~u~p)\nend molecule types\nbegin seed species\n  A(s~u)@EC 200\nend seed species\nbegin observables\n  Molecules Ap A(s~p)@CP\nend observables\nbegin reaction rules\n  R1: A(s~u)@EC + A(s~u)@EC -> A(s~p)@CP + A(s~p)@CP k\nend reaction rules\nend model', 'Ap'),
('sym_state_prod_filter', 'begin model\nbegin parameters\n  k 0.005\nend parameters\nbegin molecule types\n  A(s~u~p)\n  B()\nend molecule types\nbegin seed species\n  A(s~u) 200\nend seed species\nbegin observables\n  Molecules Ap A(s~p)\nend observables\nbegin reaction rules\n  R1: A(s~u) + A(s~u) -> A(s~p) + A(s~p) k exclude_products(1, B()) exclude_products(2, B())\nend reaction rules\nend model', 'Ap'),
('reordered_complex_state', 'begin model\nbegin parameters\n  k 0.005\nend parameters\nbegin molecule types\n  A(b,s~u~p)\n  B(a)\nend molecule types\nbegin seed species\n  A(b!1,s~u).B(a!1) 200\nend seed species\nbegin observables\n  Molecules Ap A(s~p)\nend observables\nbegin reaction rules\n  R1: A(b!1,s~u).B(a!1) + B(a!2).A(b!2,s~u) -> A(b!1,s~p).B(a!1) + B(a!2).A(b!2,s~p) k\nend reaction rules\nend model', 'Ap'),
('sym_synth_complex', 'begin model\nbegin parameters\n  k 0.005\nend parameters\nbegin molecule types\n  A(s~u~p)\n  C(x)\n  D(y)\nend molecule types\nbegin seed species\n  A(s~u) 200\nend seed species\nbegin observables\n  Molecules CD C(x!1).D(y!1)\nend observables\nbegin reaction rules\n  R1: A(s~u) + A(s~u) -> A(s~p) + A(s~p) + C(x!1).D(y!1) k\nend reaction rules\nend model', 'CD'),
]
for name, bngl, obs in cases:
    m = cpp.parse_string(bngl); net = cpp.generate_network(m)
    ode = cpp.simulate_ode(m, net, t_end=0.5, n_steps=10)['observables'][obs][-1]
    nf  = np.mean([cpp.simulate_nf(m, t_end=0.5, n_steps=10, seed=s)['observables'][obs][-1] for s in range(1, 81)])
    print(f'{name}: ODE={ode:.2f}, NFsim={nf:.2f}')
"
```
- **Observed vs Expected**:
  - `sym_state_transport`, `sym_state_prod_filter`, `reordered_complex_state`: Observed `NFsim = 100.12` (2× rate) vs Expected `ODE = 66.67` (`SSA = 66.15`).
  - `sym_synth_complex`: Observed `NFsim = 50.06` (2× rate) vs Expected `ODE = 33.33` (`SSA = 33.08`).
- **Impact**: Silent 2× kinetic error in NFsim and exported BNG-XML for all four symmetric rule classes.

### [COMP-2] Time-dependent parameters and `time()` calls in energy/barrier patterns are silently frozen at `t = 0`
- **Severity**: High
- **Verification**: `[VERIFIED DYNAMICALLY]`
- **Location**: `cpp/compile/CompiledModel.cpp:787-807, 838-865` (`CompiledModel::CompiledModel`)
- **Root Cause**: Both `isStatic` (for `energyFactors_`) and `isStaticBarrier` (for `barrierFactors_`) fail to check `ParameterRef` pointing to a time-dependent parameter (`model.getParameters().isTimeDependent(...)`) and `BuiltinCall` with `BuiltinFunction::Time` (`time()`), `Delay`, or `TableFunction`. Dynamic expressions are silently evaluated at `t = 0.0` into `compiled.evaluatedValue` with no diagnostic.
- **Reproducer**:
```bash
BNG_NFSIM_GENERAL_ENERGY=1 PYTHONPATH=python:build/cpp python3 -c "
import _bionetgen_cpp as cpp
for kind, expr in [('energy', 'p_dyn'), ('energy', 'time()'), ('barrier', 'p_dyn'), ('barrier', 'time()')]:
    ep = f'ep1: A(s~p) {expr}' if kind == 'energy' else 'ep1: A(s~p) -2.0'
    bp = f'begin barrier patterns\n  bp1: A(s~u) <-> A(s~p) {expr}\nend barrier patterns\n' if kind == 'barrier' else ''
    bngl = f'begin model\nbegin parameters\n  p_dyn 1.0 + 10.0*time\n  Ea0 0.0\n  phi 0.5\nend parameters\nbegin molecule types\n  A(s~u~p)\nend molecule types\nbegin seed species\n  A(s~u) 100\nend seed species\nbegin observables\n  Molecules Ap A(s~p)\nend observables\nbegin energy patterns\n  {ep}\nend energy patterns\n{bp}begin reaction rules\n  R1: A(s~u) <-> A(s~p) Arrhenius(phi, Ea0)\nend reaction rules\nend model'
    m = cpp.parse_string(bngl); cpp.generate_network(m)
    nf = cpp.simulate_nf(m, t_end=1.0, n_steps=2, seed=1)
    print(f'{kind}({expr}): SILENTLY FROZEN -> NFsim Ap={nf[\"observables\"][\"Ap\"]}')
"
```
- **Observed vs Expected**: Observed: silently accepted and frozen at `t = 0` (`p_dyn -> 1.0`, `time() -> 0.0`). Expected: fail closed with `barrier pattern energy must be statically evaluable` (matching bare `time`) / unset `evaluatedValue` for dynamic energy patterns.
- **Impact**: Silently freezes time-varying free energies and activation barriers at `t = 0` in both ODE and NFsim.

### [COMP-3] `validateUnconditionalBarrierTransition()` ignores product-side context constraints and accepts unbound `!-` on state centers, leaking barriers onto non-matching reactions
- **Severity**: High
- **Verification**: `[VERIFIED DYNAMICALLY]`
- **Location**: `cpp/compile/energy/BarrierCompiler.cpp:114-122, 140-238` (`hasBoundConstraintOnStateCenter`, `validateUnconditionalBarrierTransition`)
- **Root Cause**:
  1. For `AddBond`, `DeleteBond`, and `ChangeState`, lines 154–233 inspect only `flatReactants` and never inspect `products` for concrete state or non-wildcard bond constraints. A product-side spectator constraint (`A(b,c!?) + B(a) <-> A(b!1,c!+).B(a!1) Eb`) passes validation, strips `c!+`, and leaks `Eb` onto reactions where `c` is unbound.
  2. For `ChangeState`, `hasBoundConstraintOnStateCenter()` permits `!-` (explicitly unbound), allowing `A(s~u) <-> A(s~p) Eb` to leak onto bound state changes `A(s~u!1).B(a!1) <-> A(s~p!1).B(a!1)`.
- **Reproducer**:
```bash
BNG_NFSIM_GENERAL_ENERGY=1 PYTHONPATH=python:build/cpp python3 -c "
import _bionetgen_cpp as cpp, os
bngl = '''begin model
begin parameters
  Ea0 0.0
  phi 0.5
  dG -2.0
  Eb 5.0
end parameters
begin molecule types
  A(b~u~p,c~u~p)
  B(a)
end molecule types
begin seed species
  A(b~u,c~u) 100
  B(a) 100
end seed species
begin observables
  Molecules AB A(b!1).B(a!1)
end observables
begin energy patterns
  ep1: A(b!1).B(a!1) dG
end energy patterns
begin barrier patterns
  bp1: A(b,c!?) + B(a) <-> A(b!1,c!+).B(a!1) Eb
end barrier patterns
begin reaction rules
  R1: A(b) + B(a) <-> A(b!1).B(a!1) Arrhenius(phi, Ea0)
end reaction rules
end model'''
m = cpp.parse_string(bngl); net = cpp.generate_network(m)
cpp.io.write_net(m, net, '/tmp/bng3_bp_repro.net')
for line in open('/tmp/bng3_bp_repro.net'):
    if 'Rate' in line: print(line.strip())
os.remove('/tmp/bng3_bp_repro.net')
"
```
- **Observed vs Expected**: Observed: `R1Rate_1 = 0.0183156` (`exp(-4)`) instead of `2.71828` (`exp(+1)`) — a 148× rate error. Expected: fail closed with `barrier pattern with context constraint on 'A.c' is not supported`.
- **Impact**: Silently corrupts Arrhenius rates by `exp(-Eb)` in both ODE and NFsim whenever context constraints appear on the product side of a barrier pattern.

### [COMP-4] `collectLocalScopes()` misclassifies `@Comp:%x:Pattern` as molecule-local scope instead of species-local scope
- **Severity**: High
- **Verification**: `[VERIFIED DYNAMICALLY]`
- **Location**: `cpp/compile/CompiledRule.cpp:208-257` (`collectLocalScopes`)
- **Root Cause**: Single-colon species scope detection at lines 239–243 requires `cursor == leadingPatternStart`. For compartment-prefixed `@EC:%x:A(s~u)`, `@EC:` precedes `%x:`, so `cursor != leadingPatternStart` and the scope is misclassified as `LocalScopeKind::Molecule` instead of `Species`, restricting local observable evaluation to `A` alone instead of the matched complex `A.B`.
- **Reproducer**:
```bash
PYTHONPATH=python:build/cpp python3 -c "
import _bionetgen_cpp as cpp, math
for label, rule_str in [('double_colon', 'R1: @EC:%x::A(s~u) -> @EC:%x::A(s~p) f(x)'), ('single_colon', 'R1: @EC:%x:A(s~u) -> @EC:%x:A(s~p) f(x)')]:
    bngl = f'begin model\nbegin parameters\n  k 1.0\nend parameters\nbegin compartments\n  EC 3 1.0\nend compartments\nbegin molecule types\n  A(s~u~p,b)\n  B(a)\nend molecule types\nbegin seed species\n  @EC:A(s~u,b!1).B(a!1) 100\nend seed species\nbegin observables\n  Molecules B_obs B()\n  Molecules Ap A(s~p)\nend observables\nbegin functions\n  f(x) = k * B_obs(x)\nend functions\nbegin reaction rules\n  {rule_str}\nend reaction rules\nend model'
    m = cpp.parse_string(bngl); net = cpp.generate_network(m)
    ode = cpp.simulate_ode(m, net, t_end=1.0, n_steps=5)['observables']['Ap'][-1]
    nf = cpp.simulate_nf(m, t_end=1.0, n_steps=5, seed=1)['observables']['Ap'][-1]
    print(f'{label}: ODE={ode:.2f}, NFsim={nf:.2f}')
"
```
- **Observed vs Expected**: Observed for `@EC:%x:A(s~u)`: `ODE=0.00, NFsim=0.00`. Expected: `ODE=63.21`, `NFsim≈63` (matching `@EC:%x::A(s~u)` and `%x:A(s~u)`).
- **Impact**: Silently zeroes out compartmentalized rules using standard single-colon species-local scope syntax across ODE and NFsim.

### [COMP-5] `ResolvedExpression::evaluate()` silently returns `0.0` for all 12 `distrib_*` builtins and `Hybrid`
- **Severity**: High
- **Verification**: `[VERIFIED DYNAMICALLY]`
- **Location**: `cpp/compile/CompiledRateLaw.cpp:104-117, 587-780` (`builtinFunction`, `ResolvedExpression::evaluate`)
- **Root Cause**: `builtinFunction()` maps `hybrid` and all 12 `distrib_*` names to non-`Unknown` `BuiltinFunction` values, so `fullyResolved()` returns `true`, but `ResolvedExpression::evaluate()` lacks `case` handlers for all 13 and falls through to `default: return 0.0;`. When combined with an observable, time, or function, `OdeIntegrator` routes to `CompiledRateLaw::evaluate()` and silently zeroes the rate instead of throwing `Unsupported function`.
- **Reproducer**:
```bash
PYTHONPATH=python:build/cpp python3 -c "
import _bionetgen_cpp as cpp
for expr in ['distrib_normal(10.0, 1.0)', 'distrib_normal(10.0, 1.0) + 0*A_tot', 'Hybrid(1.0, 2.0) + 0*A_tot']:
    bngl = f'begin model\nbegin molecule types\n  A()\n  B()\nend molecule types\nbegin seed species\n  A() 100\nend seed species\nbegin observables\n  Molecules A_tot A()\n  Molecules B_tot B()\nend observables\nbegin reaction rules\n  R1: A() -> B() {expr}\nend reaction rules\nend model'
    try:
        m = cpp.parse_string(bngl); net = cpp.generate_network(m)
        print(expr, '-> SILENT B_tot=', cpp.simulate_ode(m, net, t_end=1.0, n_steps=5)['observables']['B_tot'])
    except Exception as e:
        print(expr, '-> Rejected:', e)
"
```
- **Observed vs Expected**: Bare `distrib_normal(...)` raises `Unsupported function`, whereas `distrib_normal(...) + 0*A_tot` and `Hybrid(...) + 0*A_tot` silently succeed with `B_tot = [0, 0, 0, 0, 0, 0]`. Expected: fail closed consistently.
- **Impact**: Unsupported distribution / hybrid rate laws combined with observables or time silently stall reactions at zero flux.

### [COMP-6] `Pattern::toPatternGraph()` drops explicit per-molecule compartments under prefix compartments and drops `%label` tags on sites without explicit bonds
- **Severity**: High
- **Verification**: `[VERIFIED DYNAMICALLY]`
- **Location**: `cpp/compile/PatternDescriptor.cpp:293-297, 329-367` (`Pattern::toPatternGraph`)
- **Root Cause**:
  1. Lines 293–297 skip `moleculeNode->set_compartment(compartment)` whenever `compartmentIsPrefix_` is `true`, even if `molecule.compartment` is explicitly set (e.g. `@PM:A(b!1)@EC.A(b!1)@CP`). `XmlWriter.cpp:2776-2785` uses `toPatternGraph()` to compute observable `automorphisms`, doubling `automorphisms` from `1` to `2`.
  2. Lines 329–338 `continue` early when `site.bondConstraints.empty()`, skipping line 366 (`componentNode->set_label_tag(site.label)`).
- **Reproducer**:
```bash
PYTHONPATH=python:build/cpp python3 -c "
import _bionetgen_cpp as cpp, os
bngl = '''begin model
begin compartments
  EC 3 1.0
  PM 2 1.0 EC
  CP 3 1.0 PM
end compartments
begin molecule types
  A(b)
end molecule types
begin seed species
  @PM:A(b!1)@EC.A(b!1)@CP 10
end seed species
begin observables
  Molecules Cross_pref @PM:A(b!1)@EC.A(b!1)@CP
  Molecules Cross_nopref A(b!1)@EC.A(b!1)@CP
end observables
end model'''
m = cpp.parse_string(bngl); cpp.io.write_xml(m, '/tmp/bng3_aut_repro.xml')
for line in open('/tmp/bng3_aut_repro.xml'):
    if 'automorphisms' in line: print(line.rstrip())
os.remove('/tmp/bng3_aut_repro.xml')
"
```
- **Observed vs Expected**: `Cross_pref` emits `automorphisms="2"` vs `Cross_nopref` `automorphisms="1"`. Expected: both `automorphisms="1"`.
- **Impact**: Halves BNG-XML / NFsim-XML observable counts for cross-compartment complexes carrying a prefix compartment.

### [COMP-7] Bidirectional `ChangeState` inversion produces literal `"?"` target state with `transformationsComplete = true`, crashing NFsim and corrupting `.net` species
- **Severity**: High
- **Verification**: `[VERIFIED DYNAMICALLY]`
- **Location**: `cpp/compile/CompiledRule.cpp:721-737` (`detail::RuleCompiler::run`)
- **Root Cause**: When inverting forward `ChangeState` for a bidirectional rule (`A(s) <-> A(s~p)` or `A(s~?) <-> A(s~p)`), `sourceState()` returns `"?"` (non-empty), bypassing `if (inverse.newState.empty()) reverse.transformationsComplete = false;`.
- **Reproducer**:
```bash
PYTHONPATH=python:build/cpp python3 -c "
import _bionetgen_cpp as cpp
bngl = 'begin model\nbegin parameters\n  kf 1.0\n  kr 0.5\nend parameters\nbegin molecule types\n  A(s~u~p)\nend molecule types\nbegin seed species\n  A(s~u) 100\nend seed species\nbegin observables\n  Molecules Ap A(s~p)\nend observables\nbegin reaction rules\n  R1: A(s) <-> A(s~p) kf, kr\nend reaction rules\nend model'
m = cpp.parse_string(bngl); net = cpp.generate_network(m)
print('species:', net.species_names)
cpp.simulate_nf(m, t_end=1.0, n_steps=5, seed=1)
"
```
- **Observed vs Expected**: Observed: generates bogus species `A(s~?)` and crashes NFsim with `Error! '? is not a recognized possible state for 's' in MoleculeType: 'A'`. Expected: compile diagnostic rejecting ambiguous reverse state change.
- **Impact**: Produces corrupt wildcard species in network generation and crashes NFsim at initialization.

### [COMP-8] `UnitAnalysis` hardcodes `time` to `second`, omits seed unit-scale check (1000× silent error), and drops units on logical operators (`&&`/`||`/`^^`)
- **Severity**: High
- **Verification**: `[VERIFIED DYNAMICALLY]`
- **Location**: `cpp/compile/UnitAnalysis.cpp:141-150, 362-365, 398-493` (`Analyzer::run`, `Analyzer::expressionUnit`, `Analyzer::binaryUnit`)
- **Root Cause**:
  1. Lines 362–365 hardcode `time` to `"second"` instead of `model_.getUnitDefaults()["timeUnits"]`, rejecting valid `time + t0 [minute]` under `timeUnits = minute`.
  2. Lines 141–150 omit `std::abs(*conversion.factor - 1.0) > 1e-12` on seed species, letting `A0 = 1.0 [mmol]` pass strict validation for `A()@C A0 [mole]` without rescaling (1000× error).
  3. Lines 398–493 omit `&&`, `||`, `^^`, `and`, `or`, `xor`, returning `unit = nullopt` and bypassing strict rate-unit checks through multiplication.
- **Reproducer**:
```bash
PYTHONPATH=python:build/cpp python3 -c "
import _bionetgen_cpp as cpp
m2 = cpp.parse_string('''setOption(\"units\", \"strict\")
setOption(\"NumberPerQuantityUnit\", \"1000\")
begin model
begin units
  timeUnits = second
  substanceUnits = mole
  volumeUnits = litre
  unit mmol = 1e-3 * mole
end units
begin compartments
  C 3 1.0 [litre]
end compartments
begin parameters
  A0 1.0 [mmol]
  k 1.0 [1/second]
end parameters
begin molecule types
  A()
  B()
end molecule types
begin seed species
  A()@C A0 [mole]
end seed species
begin observables
  Molecules A_tot A()@C
end observables
begin reaction rules
  R1: A()@C -> B()@C k
end reaction rules
end model''')
net2 = cpp.generate_network(m2)
print('Seed 1 mmol as [mole]: ODE A_tot(0)=', cpp.simulate_ode(m2, net2, t_end=0.1, n_steps=1)['observables']['A_tot'][0], '(true=1.0)')
"
```
- **Observed vs Expected**: Observed: `ODE A_tot(0) = 1000.0` (1000× error) silently accepted in strict mode; `timeUnits = minute` rejects `time + t0 [minute]`; `(1<2)&&(2<3) * k_bad [second]` silently accepted as 1st-order rate. Expected: strict unit checking enforces `timeUnits`, rejects seed scale mismatches, and types logical ops as `dimensionless`.
- **Impact**: Breaks strict-mode unit safety in both directions (false rejections and silent 1000× / dimensional errors).

### [COMP-9] `evaluateRateString()` corrupts scientific notation (`2*1e-5`), spaced unary minus (`2 * -3`), and unary plus (`2*+3`)
- **Severity**: Medium
- **Verification**: `[CODE-PROVEN STATICALLY]`
- **Location**: `cpp/compile/CompiledRateLaw.cpp:924-1021` (`bng::compile::evaluateRateString`)
- **Root Cause**: Exported fallback rate evaluator (`OdeIntegrator.cpp:2975`, `PlaSimulator.cpp:597`, `PsaSimulator.cpp:875`) splits binary `+`/`-` at lines 959–962 via `s[i] == '+' || (s[i] == '-' && i > 0 && s[i-1] != '*' && ...)`. It does not skip exponent signs after `e`/`E` (`"2*1e-5"` splits into `evaluateRateString("2*1e") - 5` = `-5.0`), splits on spaced unary minus (`"2 * -3"` -> `0 - 3 = -3.0`), and splits on any unary plus (`"2*+3"` -> `0 + 3 = 3.0`).
- **Reproducer**: Direct C++ call `bng::compile::evaluateRateString("2*1e-5", [](const std::string&){ return 0.0; })`.
- **Observed vs Expected**: Returns `-5.0` instead of `2e-5` (and `-3.0` instead of `-6.0` for `"2 * -3"`, `3.0` instead of `6.0` for `"2*+3"`).
- **Impact**: Any rate string falling through to `evaluateRateString()` with scientific notation or unary signs silently evaluates to wrong/negative values.

### [COMP-10] `parseFilter()` does not validate filter `patternIndex` bounds, causing silent ODE vs NFsim divergence
- **Severity**: Medium
- **Verification**: `[VERIFIED DYNAMICALLY]`
- **Location**: `cpp/compile/CompiledRule.cpp:111-182` (`parseFilter`)
- **Root Cause**: `parseFilter()` verifies `rawIndex >= 1` but never checks `filter.patternIndex < reactantPatterns.size()` (or `productPatterns.size()`) after pattern compilation.
- **Reproducer**:
```bash
PYTHONPATH=python:build/cpp python3 -c "
import _bionetgen_cpp as cpp
m = cpp.parse_string('begin model\nbegin parameters\n  k 1.0\nend parameters\nbegin molecule types\n  A()\n  B()\nend molecule types\nbegin seed species\n  A() 100\nend seed species\nbegin observables\n  Molecules B_tot B()\nend observables\nbegin reaction rules\n  R1: A() -> B() k include_reactants(5, A())\nend reaction rules\nend model')
net = cpp.generate_network(m)
print('ODE B_tot:', cpp.simulate_ode(m, net, t_end=1.0, n_steps=2)['observables']['B_tot'][-1])
try:
    cpp.simulate_nf(m, t_end=1.0, n_steps=2, seed=1)
except Exception as e:
    print('NFsim:', e)
"
```
- **Observed vs Expected**: Observed: `ODE B_tot = 63.21` (filter silently ignored) while `NFsim` raises `reactant filter pattern index is out of range`. Expected: compile-time `InvalidModel` diagnostic across all backends.
- **Impact**: Out-of-bounds `include_reactants`/`exclude_reactants`/`include_products`/`exclude_products` typos silently become no-ops in network generation/ODE.

---

## Domain 3 (`ENG`): C++ Simulation Engines (ODE/SSA/PLA/PSA/GPU), Actions & CLI

### [ENG-1] CVODE and IDA spuriously fire or double-fire unrelated events near their threshold on root returns
- **Severity**: High
- **Verification**: `[VERIFIED DYNAMICALLY]` (cross-checked against `roadrunner`)
- **Location**: `cpp/engine/OdeIntegrator.cpp:8704-8729, 9628-9651` (`OdeIntegrator::integrateCvode`, `OdeIntegrator::integrateIda`)
- **Root Cause**: When handling `CV_ROOT_RETURN` / `IDA_ROOT_RETURN`, both solvers check non-reported `other` event groups against `lastRootValues_[other]`. While `value > tolerance` requires `previous <= -tolerance`, the `std::abs(value) <= tolerance` branch unconditionally calls `triggerCrossedAtRoot(...)` without checking `previous`. Whenever any unrelated event fires while another event's root is within `1e-9 * (1 + |previous|)` of zero with positive derivative, an event that started `true` (`initial_value: true`) spuriously fires, and an event that already fired at `t=0` (`initial_value: false`) fires a second time.
- **Reproducer**:
```python
import tempfile, os, subprocess, pathlib
bngl = """begin model
begin parameters
  k 1.0
end parameters
begin molecule types
  X()
  Y()
  Z()
end molecule types
begin seed species
  X() 5.0
  Y() 0.0
  Z() 0.0
end seed species
begin observables
  Molecules X_obs X()
  Molecules Y_obs Y()
  Molecules Z_obs Z()
end observables
begin reaction rules
  0 -> X() k
end reaction rules
begin bng3_events version 1
  event "ev1"
    trigger: time >= 1e-10
    initial_value: true
    persistent: true
    use_values_from_trigger_time: true
    assignment: Y_obs = 1
  end event
  event "ev2"
    trigger: X_obs >= 5.0
    initial_value: true
    persistent: true
    use_values_from_trigger_time: true
    assignment: Z_obs = 1
  end event
end bng3_events
end model
begin actions
  generate_network({overwrite=>1})
  simulate({method=>"ode", t_end=>1.0, n_steps=>2})
end actions"""
with tempfile.TemporaryDirectory() as d:
    p = pathlib.Path(d) / "repro.bngl"; p.write_text(bngl)
    subprocess.run([os.path.abspath("./build/cpp/bng_cpp"), str(p)], cwd=d, check=True)
    print((pathlib.Path(d) / "repro.gdat").read_text())
```
- **Observed vs Expected**: Observed: `Z_obs = [0.0, 1.0, 1.0]` (`ev2` spuriously fires; with `initial_value: false` and `Z_obs = Z_obs + 1`, `Z_obs = [1.0, 2.0, 2.0]`). Expected: `Z_obs = [0.0, 0.0, 0.0]` (matching SBML L3V2 Core §4.12.2 and `roadrunner`).
- **Impact**: Silent corruption of multi-event ODE/DAE trajectories whenever an event fires near another trigger's threshold.

### [ENG-2] NFnext Metal and CUDA GPU kernels fire zero-propensity rules when `pick` underflows or flushes to zero
- **Severity**: High
- **Verification**: `[VERIFIED DYNAMICALLY]` (Metal GPU); `[CODE-PROVEN STATICALLY]` (CUDA)
- **Location**: `cpp/engine/gpu/NfnextMetalBackend.mm:101-107, 264, 1175-1186, 1578` (`scheduleForState`, `nfnext_graph_batch`), `cpp/engine/gpu/NfnextCudaBackend.cu:98-104, 1108-1119`
- **Root Cause**: Rule selection checks `if (cum >= pick) { selectedRule = r; break; }` without guarding `ruleProps[r] > 0.0f` (unlike `MetalSsaBackend.mm:452`), initializes `selectedRule = params.numRules - 1u` instead of `lastPositive`, and `NfnextMetalBackend.mm:264, 1578` compiles shaders with `options:nil` (fast-math flush-to-zero enabled). When another rule has a small normal float32 rate (`2e-38`), `pick = rng.next_float01() * total` flushes/underflows to `0.0f`, matching a leading zero-rate rule (`ruleProps[0] == 0.0f`).
- **Reproducer**:
```python
import numpy as np, _bionetgen_cpp as b
m = b.parse_string("""begin model
begin parameters
  k0 0.0
  k1 2e-38
end parameters
begin molecule types
  A(s~u~p, b)
  B(a)
end molecule types
begin seed species
  A(s~u, b) 1
  B(a) 1
end seed species
begin observables
  Molecules Ap A(s~p)
end observables
begin reaction rules
  A(s~u) -> A(s~p) k0
  A(b) + B(a) -> A(b!1).B(a!1) k1
end reaction rules
end model""")
res = b.simulate_nfnext_gpu(m, [0.0, 1e38], batch_size=256, seed=42, backend="metal", mode="graph")
print("Zero-rate rule fired in", int(np.sum(res["observables"]["Ap"][:, -1] > 0)), "/", len(res["observables"]["Ap"]))
```
- **Observed vs Expected**: Observed: `128 / 256` trajectories execute the `k0 = 0.0` rule. Expected: `0 / 256`.
- **Impact**: Violates stochastic kinetics and conservation invariants on GPU (`#474`) by firing zero-propensity rules.

### [ENG-3] Unbounded GPU and host memory leak in `MetalSsaBackend.mm` and `NfnextMetalBackend.mm` (compiled without Obj-C ARC)
- **Severity**: High
- **Verification**: `[VERIFIED DYNAMICALLY]`
- **Location**: `cpp/engine/gpu/MetalSsaBackend.mm:611-725, 920-928` (`MetalSimulatorImpl`, `MetalSsaBackend::run`), `cpp/engine/gpu/NfnextMetalBackend.mm:207-213, 256-306, 1570-1630`
- **Root Cause**: Both `.mm` files are compiled without `-fobjc-arc` (Manual Retain-Release). `MTLCreateSystemDefaultDevice()`, `[device newCommandQueue]`, `[device newLibraryWithSource:...]`, `[library newFunctionWithName:]`, `[device newComputePipelineStateWithFunction:...]`, and every `[device newBufferWithLength:...]` / `[device newBufferWithBytes:...]` return `+1` retained objects that are not freed by `@autoreleasepool`. `MetalSimulatorImpl` has no destructor, `MetalSsaBackend::run()` leaks 7 per-batch `MTLBuffer`s per call, and `NfnextMetalBackend.mm` contains zero `release` calls across the entire file.
- **Reproducer**:
```python
import os, subprocess, gc, _bionetgen_cpp as b
m = b.parse_string("""begin model
begin parameters
  k 1.0
end parameters
begin molecule types
  A(s~u~p, b)
  B(a)
end molecule types
begin seed species
  A(s~u, b) 50
  B(a) 50
end seed species
begin observables
  Molecules Au A(s~u)
  Molecules Ap A(s~p)
end observables
begin reaction rules
  A(s~u) -> A(s~p) k
  A(b) + B(a) -> A(b!1).B(a!1) k
end reaction rules
end model""")
for i in range(6):
    res = b.simulate_nfnext_gpu(m, [0.0, 0.25, 0.5, 0.75, 1.0], batch_size=10000, seed=1+i, backend="metal", mode="graph")
    del res; gc.collect()
print(subprocess.check_output(["vmmap", "--summary", str(os.getpid())], text=True))
```
- **Observed vs Expected**: Observed: after 6 calls to `simulate_nfnext_gpu`, `IOAccelerator` holds `239.9M` (81 unreleased GPU buffers) and physical footprint reaches `979.4M`; 10 calls to `simulate_batch_ssa_gpu` grow `ru_maxrss` from `23.4 MB` to `263.8 MB`. Expected: flat steady-state memory footprint.
- **Impact**: Repeated Metal GPU simulations (scans, MCMC, benchmarks under `#474`) exhaust unified GPU/host memory and OOM-crash.

### [ENG-4] `OdeIntegrator::eventSideDerivative` returns `0.0` for `time()` calls and parameterized exponents, causing impossible events to fire
- **Severity**: High
- **Verification**: `[VERIFIED DYNAMICALLY]`
- **Location**: `cpp/engine/OdeIntegrator.cpp:5767-5797` (`OdeIntegrator::eventSideDerivative`)
- **Root Cause**:
  1. The `ExpressionKind::Function` branch omits `isClockSymbol(expression.name())`, differentiating `time()` to `0.0` instead of `1.0`.
  2. The `^`/`**` branch only differentiates literal `Number` exponents; any parameter exponent (e.g. `(1 + time)^n` with `n=2`) returns `0.0`.
  When a strict trigger starts at root `0` at `t_start`, `triggerSurface` computes the wrong positive derivative and spuriously fires an event whose trigger is false for all $t \ge 0$.
- **Reproducer**:
```python
import tempfile, os, subprocess, pathlib
bngl = """begin model
begin parameters
  k 0.5
end parameters
begin molecule types
  X()
  Y()
end molecule types
begin seed species
  X() 0.0
  Y() 0.0
end seed species
begin observables
  Molecules X_obs X()
  Molecules Y_obs Y()
end observables
begin reaction rules
  0 -> X() k
end reaction rules
begin bng3_events version 1
  event "never_true"
    trigger: X_obs > time()
    initial_value: true
    persistent: true
    use_values_from_trigger_time: true
    assignment: Y_obs = 1
  end event
end bng3_events
end model
begin actions
  generate_network({overwrite=>1})
  simulate({method=>"ode", t_end=>2.0, n_steps=>4})
end actions"""
with tempfile.TemporaryDirectory() as d:
    p = pathlib.Path(d) / "repro.bngl"; p.write_text(bngl)
    subprocess.run([os.path.abspath("./build/cpp/bng_cpp"), str(p)], cwd=d, check=True)
    print((pathlib.Path(d) / "repro.gdat").read_text())
```
- **Observed vs Expected**: Observed: `Y_obs = [0.0, 1.0, 1.0, 1.0, 1.0]` for both `X_obs > time()` and `X_obs > (1 + time)^n`. Expected: `Y_obs = [0.0, 0.0, 0.0, 0.0, 0.0]`.
- **Impact**: Spurious firing of mathematically false event triggers involving `time()` or parameter exponents.

### [ENG-5] SSA double-fires events triggered via cascade from `initial_value: false` events at `t = t_start`
- **Severity**: High
- **Verification**: `[VERIFIED DYNAMICALLY]`
- **Location**: `cpp/engine/OdeIntegrator.cpp:10146-10186` (`OdeIntegrator::integrateSSA`)
- **Root Cause**: `integrateSSA` snapshots `holdsAtStartList` and `queuedAtStart` before calling `applyDueEvents(opts.tStart, ...)` for `initial_value: false` events. When an `initial_value: false` event cascades into `ev2`, `ev2` executes and sets `triggerRoseAt_[ev2] = opts.tStart`. The subsequent right-limit loop (lines 10167-10178) omits the `triggerRoseAt_[index] >= opts.tStart` guard present in CVODE (line 7997), queuing and executing `ev2` a second time at `t_start`.
- **Reproducer**:
```python
import tempfile, os, subprocess, pathlib
bngl = """begin model
begin parameters
  k 0.0
end parameters
begin molecule types
  X()
  Y()
end molecule types
begin seed species
  X() 0
  Y() 0
end seed species
begin observables
  Molecules X_obs X()
  Molecules Y_obs Y()
end observables
begin reaction rules
  X() -> X() k
end reaction rules
begin bng3_events version 1
  event "ev1"
    trigger: time >= 0
    initial_value: false
    persistent: true
    use_values_from_trigger_time: true
    assignment: X_obs = 10
  end event
  event "ev2"
    trigger: X_obs >= 10
    initial_value: true
    persistent: true
    use_values_from_trigger_time: true
    assignment: Y_obs = Y_obs + 1
  end event
end bng3_events
end model
begin actions
  generate_network({overwrite=>1})
  simulate({method=>"ssa", t_end=>1.0, n_steps=>2, seed=>42})
end actions"""
with tempfile.TemporaryDirectory() as d:
    p = pathlib.Path(d) / "repro.bngl"; p.write_text(bngl)
    subprocess.run([os.path.abspath("./build/cpp/bng_cpp"), str(p)], cwd=d, check=True)
    print((pathlib.Path(d) / "repro.gdat").read_text())
```
- **Observed vs Expected**: Observed: SSA outputs `Y_obs = [1.0, 2.0, 2.0]`. Expected: `Y_obs = [1.0, 1.0, 1.0]` (matching ODE CVODE and SBML L3V2 Core §4.12.7).
- **Impact**: Breaks ODE/SSA event parity and silently duplicates cascaded startup event assignments in SSA.

### [ENG-6] `OdeIntegrator::correctAlgebraicState` crashes with NaN on strictly positive algebraic rules when $0 < Z < 6.05 \times 10^{-6}$
- **Severity**: High
- **Verification**: `[VERIFIED DYNAMICALLY]`
- **Location**: `cpp/engine/OdeIntegrator.cpp:1010-1027` (`OdeIntegrator::correctAlgebraicState`)
- **Root Cause**: Centered finite-difference Jacobian perturbation uses `h = std::cbrt(DBL_EPSILON) * std::max(1.0, std::abs(state[species])) ≈ 6.055e-6` with no relative step or one-sided fallback. For strictly positive algebraic species with $0 < Z < 6.055 \times 10^{-6}$, `state[species] - h < 0` exits the real domain of `sqrt`/`ln`/`log10`/fractional powers and throws `"algebraic residual is not finite"`.
- **Reproducer**:
```python
import _bionetgen_cpp as b
m = b.parse_string("begin model\nbegin parameters\n  k 1e-3\nend parameters\nbegin molecule types\n  X()\n  Z()\nend molecule types\nbegin seed species\n  X() 1e-3\n  Z() 2e-6\nend seed species\nbegin observables\n  Molecules X_obs X()\n  Molecules Z_obs Z()\nend observables\nbegin reaction rules\n  0 -> X() k\nend reaction rules\nend model")
b.simulate_ode(m, b.generate_network(m), t_end=1.0, n_steps=4, algebraic_rules=[("Z_obs", "sqrt(Z_obs) - X_obs")])
```
- **Observed vs Expected**: Observed: `RuntimeError: algebraic residual is not finite` at `t = 0`. Expected: converges cleanly to $Z(t) = X(t)^2 > 0$.
- **Impact**: Sub-micromolar DAE/SBML algebraic-rule models with `sqrt`/`log`/power constraints crash at startup.

### [ENG-7] `OdeIntegrator::outputTimes` fails to pin the final timestamp to `t_end`, breaking `continue=>1` with explicit `t_start`
- **Severity**: Medium
- **Verification**: `[VERIFIED DYNAMICALLY]`
- **Location**: `cpp/engine/OdeIntegrator.cpp:4295-4302, 6231-6236, 6409` (`OdeIntegrator::outputTimes`, `OdeIntegrator::integrate`)
- **Root Cause**: `outputTimes` computes `options.tStart + step * dt` for `step == options.nSteps` without pinning to `options.tEnd`. For non-dyadic `n_steps` on large horizons (`t_end=1e6, n_steps=7`), `7 * (1e6 / 7.0)` overshoots `1e6` by `+1.164e-10`, violating the `1e-10` check `std::abs(working.currentTime - options.tStart) > 1e-10` in a subsequent `simulate({t_start=>1e6, continue=>1})`.
- **Reproducer**:
```python
import tempfile, os, subprocess, pathlib
bngl = """begin model
begin parameters
  k 1e-6
end parameters
begin molecule types
  X()
end molecule types
begin seed species
  X() 0
end seed species
begin observables
  Molecules X_obs X()
end observables
begin reaction rules
  0 -> X() k
end reaction rules
end model
begin actions
  generate_network({overwrite=>1})
  simulate({method=>"ode", t_start=>0, t_end=>1e6, n_steps=>7})
  simulate({method=>"ode", t_start=>1e6, t_end=>2e6, n_steps=>7, continue=>1})
end actions"""
with tempfile.TemporaryDirectory() as d:
    p = pathlib.Path(d) / "repro.bngl"; p.write_text(bngl)
    r = subprocess.run([os.path.abspath("./build/cpp/bng_cpp"), str(p)], cwd=d, capture_output=True, text=True)
    print("rc:", r.returncode, "stderr:", r.stderr)
```
- **Observed vs Expected**: Observed: exits 1 (`continue_simulation requires a prior successful run ending at t_start`). Expected: Phase 1 ends at exact `1e6` and Phase 2 succeeds.
- **Impact**: Long-horizon multi-phase protocols fail spuriously based on `n_steps` rounding.

### [ENG-8] `PlaSimulator` and `PsaSimulator` never populate `OdeResult::functions`
- **Severity**: Medium
- **Verification**: `[VERIFIED DYNAMICALLY]`
- **Location**: `cpp/engine/PlaSimulator.cpp:1639-1655` (`PlaSimulator::simulate`), `cpp/engine/PsaSimulator.cpp:1702-1709` (`PsaSimulator::simulate`)
- **Root Cause**: Neither `PlaSimulator` nor `PsaSimulator` evaluates or populates `result.functions`, unlike `OdeIntegrator` (ODE/SSA). Python and C++ API callers receive `functions=None`.
- **Reproducer**:
```python
import _bionetgen_cpp as b
m = b.parse_string("begin model\nbegin parameters\n  k 1.0\nend parameters\nbegin molecule types\n  A()\n  B()\nend molecule types\nbegin seed species\n  A() 100\n  B() 0\nend seed species\nbegin observables\n  Molecules A_obs A()\n  Molecules B_obs B()\nend observables\nbegin functions\n  ratio() = B_obs / (A_obs + B_obs)\nend functions\nbegin reaction rules\n  A() -> B() k\nend reaction rules\nend model")
net = b.generate_network(m)
print("ode:", b.simulate_ode(m, net, t_end=1.0, n_steps=4).get("functions") is not None)
print("pla:", b.simulate_pla(m, net, t_end=1.0, n_steps=4, seed=42).get("functions"))
print("psa:", b.simulate_psa(m, net, t_end=1.0, n_steps=4, poplevel=10, seed=42).get("functions"))
```
- **Observed vs Expected**: Observed: `ode: True`, `pla: None`, `psa: None`. Expected: populated `functions` dict matching ODE/SSA.
- **Impact**: Breaks common backend result contract (`DECISIONS.md` item 3) for PLA/PSA API users.

### [ENG-9] Interactive console permanently wedges after any failed command and silently runs pre-existing file actions on the first command
- **Severity**: Medium
- **Verification**: `[VERIFIED DYNAMICALLY]`
- **Location**: `cpp/console/Console.cpp:183-200` (`Console::handleCommand`)
- **Root Cause**: `Console::handleCommand` appends parsed actions onto `model->getActions()` without clearing pre-existing file actions first, and only clears `model->getActions()` after `ActionDispatch::execute` returns normally (not on exception). A single error permanently wedges the session because every subsequent command re-executes the failed action first.
- **Reproducer**:
```python
import tempfile, os, subprocess, pathlib
bngl = """begin model
begin parameters
  k 1.0
  secret 10.0
end parameters
begin molecule types
  A()
end molecule types
begin seed species
  A() 10
end seed species
begin reaction rules
  A() -> 0 k
end reaction rules
end model
begin actions
  setParameter("secret", 999)
end actions"""
with tempfile.TemporaryDirectory() as d:
    p = pathlib.Path(d) / "c.bngl"; p.write_text(bngl)
    cmds = 'setParameter("k", 5)\nshow parameters\nsetParameter("bad", 1/0)\nsetParameter("k", 3)\nshow parameters\nquit\n'
    r = subprocess.run([os.path.abspath("./build/cpp/bng_cpp"), "--console", str(p)], cwd=d, input=cmds, capture_output=True, text=True)
    print(r.stdout, r.stderr)
```
- **Observed vs Expected**: Observed: first command silently sets `secret = 999`; after `1/0` fails, valid `setParameter("k", 3)` fails with the old `1/0` error and leaves `k = 5`. Expected: isolated per-command action queue cleared on both success and failure.
- **Impact**: Interactive `--console` sessions break permanently on any typo/runtime error and unexpectedly trigger file-level actions.

---

## Domain 4 (`IO`): C++ IO Writers/Readers & pybind11 Bindings

### [IO-1] `SbmlReader::mathExpression` omits parentheses around `<times/>`, silently corrupting operator precedence on SBML import
- **Severity**: Critical
- **Verification**: `[VERIFIED DYNAMICALLY]`
- **Location**: `cpp/io/SbmlReader.cpp:455-465` (`mathExpression`)
- **Root Cause**: `mathExpression` wraps `plus`, `divide`, `power`, and binary `minus` in `parenthesized(...)`, but returns unparenthesized `join(args, "*")` for `<times/>`. Inside a `<divide/>` denominator (`k / (a * b)`) it emits `(k/a*b)` which parses as `(k / a) * b`; inside `<power/>` (`(a * b)^2`) it emits `(a*b^2)` which parses as `a * (b^2)`.
- **Reproducer**:
```bash
PYTHONPATH=python:build/cpp python3 - <<'EOF'
import os, tempfile, numpy as np, _bionetgen_cpp as cpp
m = cpp.parse_string("begin model\nbegin parameters\n  k 10.0\n  a 2.0\n  b 5.0\nend parameters\nbegin molecule types\n  A()\nend molecule types\nbegin seed species\n  A() 100\nend seed species\nbegin observables\n  Molecules A_tot A()\nend observables\nbegin functions\n  rate_f() = k / (a * b)\nend functions\nbegin reaction rules\n  A() -> 0 rate_f()\nend reaction rules\nend model")
net = cpp.generate_network(m)
with tempfile.TemporaryDirectory() as d:
    p = os.path.join(d, "m.xml"); cpp.io.write_sbml(m, net, p)
    m_act = cpp.parse_string(f'readFile({{file=>"{p}"}})\ngenerate_network({{overwrite=>1}})\nsimulate({{method=>"ode",t_end=>1.0,n_steps=>10}})\n')
    cpp.execute(m_act, os.path.join(d, "run.bngl"))
    gdat = [f for f in os.listdir(d) if f.endswith(".gdat")][0]
    val = float(open(os.path.join(d, gdat)).read().strip().splitlines()[-1].split()[1])
    print("Analytical:", 100 * np.exp(-1.0), "SbmlReader:", val)
EOF
```
- **Observed vs Expected**: Observed: `SbmlReader` gives `A(1) = 3.36e-9` (evaluated `(10/2)*5 = 25` instead of `10/(2*5) = 1`, 10 orders of magnitude off). Expected: `36.787944` (matching analytical, BNG3 ODE, and RoadRunner).
- **Impact**: Silent severe corruption of any SBML model imported via C++ `SbmlReader` containing division by a product or powers of products.

### [IO-2] All four ODE code-export writers (`PythonExportWriter`, `MatlabWriter`, `MexWriter`, `CppExportWriter`) silently ignore dynamic compartment volumes, freezing `V(t)` at `t = 0`
- **Severity**: Critical
- **Verification**: `[VERIFIED DYNAMICALLY]`
- **Location**: `cpp/io/PythonExportWriter.cpp:574-579`, `cpp/io/MatlabWriter.cpp:671-676`, `cpp/io/MexWriter.cpp:536-541`, `cpp/io/CppExportWriter.cpp:586-591` (`write`)
- **Root Cause**: All four code exporters call only static `NetWriter::computeUnitConversionFactor(...)` (evaluated at `t = 0`) and never call `NetWriter::dynamicUnitConversionExpression(...)`.
- **Reproducer**:
```bash
PYTHONPATH=python:build/cpp python3 - <<'EOF'
import os, tempfile, importlib.util, numpy as np, _bionetgen_cpp as cpp
bngl = """begin model
begin parameters
  k 0.5
end parameters
begin compartments
  C 3 1.0 + 2.0 * time
end compartments
begin molecule types
  A(b)
end molecule types
begin seed species
  @C:A(b) 20
end seed species
begin observables
  Molecules FreeA A(b)
end observables
begin reaction rules
  @C:A(b) + @C:A(b) -> @C:A(b!1).A(b!1) k
end reaction rules
end model
generate_network({overwrite=>1})
writeCPYfile()
writeMfile()
writeMexfile()
writeCPPfile()"""
m = cpp.parse_string(bngl); net = cpp.generate_network(m)
res_ode = cpp.simulate_ode(m, net, t_end=5.0, n_steps=50)
with tempfile.TemporaryDirectory() as d:
    cpp.execute(m, os.path.join(d, "dyn.bngl"))
    spec = importlib.util.spec_from_file_location("dyn_pyode", os.path.join(d, "dyn_pyode.py"))
    mod = importlib.util.module_from_spec(spec); spec.loader.exec_module(mod)
    _, _, obs = mod.simulate(np.linspace(0.0, 5.0, 51))
    print(f"Analytical: {1/(1/20 + 0.25*np.log(11)):.6f} | BNG3 ODE: {res_ode['observables']['FreeA'][-1]:.6f} | Python export: {obs[-1, 0]:.6f}")
EOF
```
- **Observed vs Expected**: Observed: Python export gives `FreeA(5) = 0.392156` (4× error) and all 4 generated files omit `1 / (1 + 2*t)`. Expected: `1.539708` (matching analytical & BNG3 ODE).
- **Impact**: Every exported Python, MATLAB, MEX, and C++ ODE solver produces wrong trajectories for dynamic-compartment models.

### [IO-3] Use-after-free in `bind_model` (`Model.reaction_rules` and `Model.barrier_patterns`) exposes dangling raw pointers into reallocated `std::vector` storage across `execute(readFile)`
- **Severity**: Critical
- **Verification**: `[VERIFIED DYNAMICALLY]`
- **Location**: `cpp/bindings/bind_model.cpp:252-254, 261-263` (`bind_model`)
- **Root Cause**: `Model.reaction_rules` and `Model.barrier_patterns` bind `const std::vector<T>&` with `py::return_value_policy::reference_internal`, which binds each element as a raw pointer `&vec[i]` tied only to `Model`'s lifetime. When `execute(model, ...)` runs `readFile(...)`, replacing `reactionRules_` / `barrierPatterns_` frees the old backing vector while Python still holds live element wrappers pointing to freed heap memory.
- **Reproducer**:
```bash
PYTHONPATH=python:build/cpp python3 - <<'EOF'
import os, tempfile, _bionetgen_cpp as cpp
with tempfile.TemporaryDirectory() as d:
    other = os.path.join(d, "other.bngl")
    open(other, "w").write("begin model\nbegin parameters\n  k 1.0\nend parameters\nbegin molecule types\n  X()\n  Y()\nend molecule types\nbegin seed species\n  X() 10\nend seed species\nbegin reaction rules\n  R1: X() -> Y() k\n  R2: Y() -> X() k\n  R3: X() -> 0 k\n  R4: 0 -> X() k\nend reaction rules\nend model\n")
    m = cpp.parse_string(f'begin model\nbegin parameters\n  k 1.0\nend parameters\nbegin molecule types\n  A()\n  B()\nend molecule types\nbegin seed species\n  A() 10\nend seed species\nbegin reaction rules\n  OrigRule: A() -> B() k\nend reaction rules\nend model\nreadFile({{file=>"{other}"}})\n')
    r0 = m.reaction_rules[0]
    cpp.execute(m, os.path.join(d, "main.bngl"))
    print("After execute:", repr(r0.rule_name), r0.reactant_patterns)
EOF
```
- **Observed vs Expected**: Observed: reads freed heap memory, printing `r0.rule_name == ''` and throwing `ValueError: vector` (`std::length_error` from corrupted vector size) or segfaulting. Expected: return value copies or safe owning wrappers so handles never dangle.
- **Impact**: Memory safety violation (heap use-after-free / SIGSEGV) triggerable from safe Python code.

### [IO-4] `MdlWriter`, `SscWriter`, and `detail::lowerParticleReaction` silently export time-dependent parameters as `0` and freeze dynamic compartment volumes at `t = 0`
- **Severity**: High
- **Verification**: `[VERIFIED DYNAMICALLY]`
- **Location**: `cpp/io/MdlWriter.cpp:89-95, 110`, `cpp/io/SscWriter.cpp:38-41, 59-62, 104-107, 134`, `cpp/io/NetWriter.cpp:4584-4611, 4839-4877`
- **Root Cause**:
  1. `expressionUsesUnsupportedParticleRateFeature` rejects `time` in the rate AST directly, but does not inspect referenced `begin parameters` expressions (`k_time 1.0 + time`). `MdlWriter`/`SscWriter` then emit `param.getValue()`, which is `0`, silently disabling the reaction.
  2. Both writers use static `NetWriter::computeUnitConversionFactor(...)` without checking `dynamicUnitConversionExpression(...)`, freezing `V(t)` at `V(0)`.
- **Reproducer**:
```bash
PYTHONPATH=python:build/cpp python3 - <<'EOF'
import os, tempfile, _bionetgen_cpp as cpp
bngl = """begin model
begin parameters
  k_static 6.0
  k_time 1.0 + time
end parameters
begin compartments
  C 3 1.0 + 2.0 * time
end compartments
begin molecule types
  A(b)
  B()
end molecule types
begin seed species
  @C:A(b) 100
end seed species
begin reaction rules
  @C:A(b) + @C:A(b) -> @C:A(b!1).A(b!1) k_static
  @C:A(b) -> @C:B() k_time
end reaction rules
end model
generate_network({overwrite=>1})
writeMdl()
writeSSC()"""
with tempfile.TemporaryDirectory() as d:
    cpp.execute(cpp.parse_string(bngl), os.path.join(d, "dyn.bngl"))
    print(open(os.path.join(d, "dyn.mdl")).read())
EOF
```
- **Observed vs Expected**: Observed: succeeds with `k_time = 0` and frozen rate `3`. Expected: explicit unsupported error rather than silent zeroing/freezing.
- **Impact**: Exported MCell MDL and SSC models silently disable time-dependent reactions and corrupt dynamic-volume rates.

### [IO-5] `SbmlWriter::rateLawToMathML` ignores parsed `effectiveRateExpr` and mishandles bare `time` rates, emitting invalid SBML with undeclared `<ci>` symbols
- **Severity**: High
- **Verification**: `[VERIFIED DYNAMICALLY]`
- **Location**: `cpp/io/SbmlWriter.cpp:2261-2287, 2336-2446` (`SbmlWriter::rateLawToMathML`)
- **Root Cause**:
  1. Line 2336 checks `rateExpr.has_value()` instead of `effectiveRateExpr.has_value()`, so compound rates parsed from `.net` (`k1+k2`) fall through to bare-symbol sanitization (`<ci> k1_k2 </ci>`).
  2. Line 2336–2337 excludes `ExpressionKind::Identifier`, sending bare `time` (`A() -> B() time`) to the bare-symbol branch which emits `<ci> time </ci>` instead of `<csymbol ...> time </csymbol>`.
- **Reproducer**:
```bash
PYTHONPATH=python:build/cpp python3 - <<'EOF'
import os, tempfile, libsbml, roadrunner, _bionetgen_cpp as cpp
m = cpp.parse_string("begin model\nbegin molecule types\n  A()\n  B()\nend molecule types\nbegin seed species\n  A() 100\nend seed species\nbegin reaction rules\n  A() -> B() time\nend reaction rules\nend model")
with tempfile.TemporaryDirectory() as d:
    p = os.path.join(d, "t.xml"); cpp.io.write_sbml(m, cpp.generate_network(m), p)
    doc = libsbml.readSBMLFromFile(p); doc.checkConsistency()
    print("libSBML errors:", doc.getNumErrors(libsbml.LIBSBML_SEV_ERROR))
    try: roadrunner.RoadRunner(p)
    except Exception as ex: print("RoadRunner:", ex)
EOF
```
- **Observed vs Expected**: Observed: emits `<ci> time </ci>` / `<ci> k1_k2 </ci>`, failing `libsbml` consistency and RoadRunner loading. Expected: `<csymbol ...> time </csymbol>` and `<apply><plus/><ci> k1 </ci><ci> k2 </ci></apply>`.
- **Impact**: Produces schema-invalid SBML rejected by `libsbml` and RoadRunner.

### [IO-6] `SbmlWriter::computeObservableGroups` omits `"default"` compartment and collision-renamed parameter IDs from `usedIds`, producing duplicate SBML IDs (SBML rule 10301)
- **Severity**: High
- **Verification**: `[VERIFIED DYNAMICALLY]`
- **Location**: `cpp/io/SbmlWriter.cpp:548-584, 1548-1589` (`computeSymbolIds`, `computeObservableGroups`)
- **Root Cause**: `computeObservableGroups` allocates observable parameter IDs before `computeSymbolIds` without reserving `"default"` (emitted as `<compartment id="default"/>`) or disambiguated parameter IDs (`param_S1` when a parameter is named `S1`).
- **Reproducer**:
```bash
PYTHONPATH=python:build/cpp python3 - <<'EOF'
import os, tempfile, libsbml, _bionetgen_cpp as cpp
for name, bngl in [
    ("obs_default", "begin model\nbegin molecule types\n  A()\nend molecule types\nbegin seed species\n  A() 10\nend seed species\nbegin observables\n  Molecules default A()\nend observables\nend model"),
    ("obs_param_S1", "begin model\nbegin parameters\n  S1 1.0\nend parameters\nbegin molecule types\n  A()\n  B()\nend molecule types\nbegin seed species\n  A() 10\nend seed species\nbegin observables\n  Molecules param_S1 A()\nend observables\nbegin reaction rules\n  A() -> B() S1\nend reaction rules\nend model"),
]:
    with tempfile.TemporaryDirectory() as d:
        m = cpp.parse_string(bngl); p = os.path.join(d, f"{name}.xml")
        cpp.io.write_sbml(m, cpp.generate_network(m), p)
        doc = libsbml.readSBMLFromFile(p); doc.checkConsistency()
        print(name, [doc.getError(i).getMessage().strip() for i in range(doc.getNumErrors()) if doc.getError(i).getSeverity() >= libsbml.LIBSBML_SEV_ERROR])
EOF
```
- **Observed vs Expected**: Observed: libSBML rule 10301 duplicate-ID errors (`'default'` and `'param_S1'`). Expected: unified collision-free SBML ID allocation.
- **Impact**: Produces invalid SBML rejected by libSBML and RoadRunner.

### [IO-7] `NetWriter` emits uncompacted whitespace inside compound arguments of space-separated `Sat`/`MM`/`Hill` rate laws, breaking `.net` round-trip
- **Severity**: High
- **Verification**: `[VERIFIED DYNAMICALLY]`
- **Location**: `cpp/io/NetWriter.cpp:4162-4170, 4736-4758` (`NetWriter::write`, `detail::parseRateLawExpression`)
- **Root Cause**: `NetWriter::write` outputs `Sat k1 (K1 + K2)` with internal spaces; `parseRateLawExpression` splits arguments by whitespace (`iss >> tok`), fragmenting `(K1 + K2)` into broken tokens `"(K1"`, `"+"`, `"K2)"`.
- **Reproducer**:
```bash
PYTHONPATH=python:build/cpp python3 - <<'EOF'
import os, tempfile, _bionetgen_cpp as cpp
m = cpp.parse_string("begin model\nbegin parameters\n  k1 1.0\n  K1 2.0\n  K2 3.0\nend parameters\nbegin molecule types\n  A()\n  B()\nend molecule types\nbegin seed species\n  A() 100\nend seed species\nbegin reaction rules\n  A() -> B() Sat(k1, K1 + K2)\nend reaction rules\nend model")
with tempfile.TemporaryDirectory() as d:
    p = os.path.join(d, "sat.net"); cpp.io.write_net(m, cpp.generate_network(m), p)
    cpp.execute(cpp.parse_string(f'readFile({{file=>"{p}"}})\nsimulate({{method=>"ode",t_end=>1.0,n_steps=>10}})\n'), os.path.join(d, "run.bngl"))
EOF
```
- **Observed vs Expected**: Observed: `RuntimeError: ODE failed to evaluate functional rate coefficient for reaction 1: Unknown parameter '(K1'`. Expected: clean `.net` round-trip.
- **Impact**: Breaks `.net` round-tripping for any `Sat`/`MM`/`Hill` reaction with a compound argument expression.

### [IO-8] `PythonExportWriter`, `CppExportWriter`, and `MexWriter` fail to lower BNGL built-in `factorial()`, causing runtime `NameError` in Python and compile errors in C++/C
- **Severity**: High
- **Verification**: `[VERIFIED DYNAMICALLY]`
- **Location**: `cpp/io/PythonExportWriter.cpp:242-251`, `cpp/io/CppExportWriter.cpp:211-220`, `cpp/io/MexWriter.cpp:214-223` (`renderExpression`)
- **Root Cause**: All three writers omit `factorial` from their math-lowering tables and emit bare `factorial(...)`, which is undefined in generated Python (`math` is not star-imported) and undefined in C `<math.h>` / C++ `<cmath>`.
- **Reproducer**:
```bash
PYTHONPATH=python:build/cpp python3 - <<'EOF'
import os, tempfile, importlib.util, _bionetgen_cpp as cpp
bngl = """begin model
begin parameters
  k 0.1
end parameters
begin molecule types
  A()
  B()
end molecule types
begin seed species
  A() 100
end seed species
begin functions
  f() = k * factorial(3)
end functions
begin reaction rules
  A() -> B() f()
end reaction rules
end model
generate_network({overwrite=>1})
writeCPYfile()
writeCPPfile()
writeMexfile()"""
with tempfile.TemporaryDirectory() as d:
    cpp.execute(cpp.parse_string(bngl), os.path.join(d, "fac.bngl"))
    spec = importlib.util.spec_from_file_location("fac_pyode", os.path.join(d, "fac_pyode.py"))
    mod = importlib.util.module_from_spec(spec); spec.loader.exec_module(mod)
    mod.simulate([0.0, 1.0])
EOF
```
- **Observed vs Expected**: Observed: Python raises `NameError: name 'factorial' is not defined`; C++/MEX headers fail compilation (`undeclared identifier 'factorial'`). Expected: lower to `math.gamma((x) + 1.0)` / `tgamma((x) + 1.0)`.
- **Impact**: Valid BNGL models using `factorial()` export broken Python, C++, and MEX ODE code.

### [IO-9] `NetReader::parse` silently corrupts `.net` compartment declarations whose volume expression contains spaces
- **Severity**: High
- **Verification**: `[VERIFIED DYNAMICALLY]`
- **Location**: `cpp/io/NetReader.cpp:475-545` (`NetReader::parse`)
- **Root Cause**: `NetReader::parse` reads `volTok = nextToken()` and `parentTok = nextToken()`, stopping at the first whitespace unless `(` starts the token. `1 C 3 2 * V0` is silently truncated to volume `2` with bogus parent `"*"`.
- **Reproducer**:
```bash
PYTHONPATH=python:build/cpp python3 - <<'EOF'
import os, tempfile, _bionetgen_cpp as cpp
with tempfile.TemporaryDirectory() as d:
    p = os.path.join(d, "comp.net")
    open(p, "w").write("begin parameters\n  1 V0 2.0\nend parameters\nbegin compartments\n  1 C 3 2 * V0\nend compartments\nbegin species\n  1 @C:A() 10\nend species\n")
    cpp.execute(cpp.parse_string(f'readFile({{file=>"{p}"}})\nwriteModel()\n'), os.path.join(d, "comp.bngl"))
    print(open([os.path.join(d, f) for f in os.listdir(d) if f.endswith(".bngl")][0]).read())
EOF
```
- **Observed vs Expected**: Observed: emits `C 3 2 *` (volume halved from `4` to `2`, bogus parent `*`). Expected: full volume expression `2 * V0` with no parent.
- **Impact**: Silent compartment volume and hierarchy corruption when importing `.net` files.

### [IO-10] `SbmlMultiWriter::computeParameterizedFunctionExtraGlobals` omits compartments from `knownGlobals`, emitting invalid SBML `<functionDefinition>` (SBML rule 10215)
- **Severity**: High
- **Verification**: `[VERIFIED DYNAMICALLY]`
- **Location**: `cpp/io/SbmlMultiWriter.cpp:864-880` (`computeParameterizedFunctionExtraGlobals`)
- **Root Cause**: `knownGlobals` omits `model.getCompartments()`, even though lines 1302–1305 look up `localSymbols.compartments` when emitting `<bvar>`s. Any parameterized function referencing a compartment (`scale(x) = x / C`) emits `<ci> C </ci>` inside `<lambda>` without a matching `<bvar>`.
- **Reproducer**:
```bash
PYTHONPATH=python:build/cpp python3 - <<'EOF'
import os, tempfile, libsbml, _bionetgen_cpp as cpp
bngl = """begin model
begin parameters
  k 1.0
end parameters
begin compartments
  C 3 2.0
end compartments
begin molecule types
  A()
  B()
end molecule types
begin seed species
  @C:A() 10
end seed species
begin functions
  scale(x) = x / C
  r() = scale(k)
end functions
begin reaction rules
  @C:A() -> @C:B() r()
end reaction rules
end model
writeSBMLMulti()"""
with tempfile.TemporaryDirectory() as d:
    cpp.execute(cpp.parse_string(bngl), os.path.join(d, "m.bngl"))
    doc = libsbml.readSBMLFromFile([os.path.join(d, f) for f in os.listdir(d) if f.endswith(".xml")][0])
    doc.checkConsistency()
    print([(doc.getError(i).getErrorId(), doc.getError(i).getShortMessage()) for i in range(doc.getNumErrors()) if doc.getError(i).getSeverity() >= libsbml.LIBSBML_SEV_ERROR])
EOF
```
- **Observed vs Expected**: Observed: libSBML error `10215`. Expected: 0 validation errors (`C` passed as `<bvar>`).
- **Impact**: Exported SBML-Multi files fail SBML Core validation whenever a parameterized function references a compartment.

### [IO-11] `CppExportWriter` generates non-conformant C++11+ `check_flag(void*, char*, int)`, logs pointer address `errflag` instead of `*errflag`, and falls through dimension-validation checks into OOB indexing
- **Severity**: Medium
- **Verification**: `[VERIFIED DYNAMICALLY]`
- **Location**: `cpp/io/CppExportWriter.cpp:831-850, 922-932, 990-1044` (`CppExportWriter::write`)
- **Root Cause**:
  1. Emits `int check_flag(void *flagvalue, char *funcname, int opt)` (non-`const` `char*`) called with string literals — ill-formed under ISO C++11+ (`clang++ -std=c++17 -pedantic-errors` fails).
  2. Logs `<< errflag` (pointer address) instead of `<< *errflag`.
  3. Checks `timepoints.size() < 2`, `species_init.size() != __N_SPECIES__`, and `parameters.size() != __N_PARAMETERS__` without returning, immediately falling through into OOB indexing (`timepoints[0]`, `species_init[i]`, `parameters.data()`).
- **Reproducer**: Generate `m_cvode.h` via `writeCPPfile()` and compile with `clang++ -std=c++17 -pedantic-errors -fsyntax-only`.
- **Observed vs Expected**: Observed: `clang++` exits nonzero (`ISO C++11 does not allow conversion from string literal to 'char *'`); error path prints pointer address; invalid input sizes read out of bounds. Expected: `const char*`, `*errflag`, and early `return` on size mismatch.
- **Impact**: Exported C++ CVODE headers fail strict C++11+ compilation and exhibit UB on invalid vector sizes.

---

## Domain 5 (`NF`): Network-Free Simulation Engines (`cpp/nfnext/`, `cpp/nfsim/`)

### [NF-1] NFsim `replenishFixedSpecies()` corrupts `Species` observables and crashes with count underflow on constant (`$`) seed species (and fails to reject self-bonded fixed seeds)
- **Severity**: Critical
- **Verification**: `[VERIFIED DYNAMICALLY]`
- **Location**:
  - `cpp/nfsim/NFcore/system.cpp:2093-2160` (`System::replenishFixedSpecies`)
  - `cpp/nfsim/NFcore/moleculeType.cpp:447-495` (`addMoleculeToRunningSystem`, `removeMoleculeFromRunningSystem`)
  - `cpp/nfsim/NFinput/NFinput_fromCompiled.cpp:1590-1616` (`addSpeciesFromCompiledWithOverrides`)
- **Root Cause**:
  1. `replenishFixedSpecies()` uses `addMoleculeToRunningSystem` / `removeMoleculeFromRunningSystem`, which only update per-molecule `MoleculesObservable`s and never register/unregister the molecule's `Complex` in `allComplexes` or `speciesObservables`. Each replenishment permanently decrements `Species` observables by 1 until count underflow throws an exception.
  2. `addSpeciesFromCompiledWithOverrides()` guards fixed seeds with `if (molecules.size() != 1 || population) return false;` without checking `!bonds.empty()`, accepting self-bonded fixed seeds (`$A(x!1,y!1)`) as unbound fixed specs and spawning spurious unbound molecules.
- **Reproducer**:
```bash
PYTHONPATH=python:build/cpp python3 -c '
import _bionetgen_cpp as b
m = b.parse_string("begin model\nbegin parameters\n  k 1.0\nend parameters\nbegin molecule types\n  A(x)\n  B(x)\nend molecule types\nbegin seed species\n  $A(x) 20\n  B(x) 0\nend seed species\nbegin observables\n  Species A_spec A(x)\nend observables\nbegin reaction rules\n  A(x) -> B(x) k\nend reaction rules\nend model")
print(b.simulate_nf(m, t_end=1.0, n_steps=5, seed=1)["observables"]["A_spec"])
b.simulate_nf(m, t_end=2.0, n_steps=4, seed=1)
'
```
- **Observed vs Expected**: Observed: `A_spec` drifts `[20, 16, 12, 8, 5, 1]` at `t_end=1.0` and crashes at `t_end=2.0` with `RuntimeError: Observable count underflow for observable 'A_spec'`. Expected: `A_spec` stays `20.0` throughout (matching ODE and NFnext).
- **Impact**: Silent observable drift followed by hard crash in any NFsim model combining `$` fixed species with `Species` observables.

### [NF-2] NFsim `LocalFunction::refreshTypeIIValues()` iterates over `typeII_mol` instead of `typeI_mol`, leaving mixed global+local functional rates frozen at `t = 0`
- **Severity**: Critical
- **Verification**: `[VERIFIED DYNAMICALLY]`
- **Location**: `cpp/nfsim/NFfunction/localFunction.cpp:687-698` (`LocalFunction::refreshTypeIIValues`)
- **Root Cause**: When a global observable referenced by a `LocalFunction` changes, `refreshTypeIIValues()` iterates over `typeII_mol` (observable molecule types) instead of `typeI_mol` (DOR carrier molecule types — contrast with `refreshObservableCounter()` at line 873). Any Type-I molecule in a complex lacking a Type-II molecule is never visited and remains stuck at its `t = 0` rate.
- **Reproducer**:
```bash
PYTHONPATH=python:build/cpp python3 -c '
import numpy as np, _bionetgen_cpp as b
m = b.parse_string("""begin model
begin parameters
  k0 0.01
end parameters
begin molecule types
  A(b,p~0~1)
  B(a)
  G(s~0~1)
end molecule types
begin seed species
  A(b!1,p~0).B(a!1) 40
  A(b,p~0) 40
  G(s~0) 100
end seed species
begin observables
  Molecules B_obs B()
  Molecules G1 G(s~1)
  Molecules A1_free A(b,p~1)
end observables
begin functions
  mixed_rate(x) = k0 * (1 + G1) * (1 + 3 * B_obs(x))
end functions
begin reaction rules
  G(s~0) -> G(s~1) 2.0
  %x:A(p~0) -> %x:A(p~1) mixed_rate(x)
end reaction rules
end model""")
net = b.generate_network(m)
ode = b.simulate_ode(m, net, t_end=1.5, n_steps=5)["observables"]["A1_free"][-1]
nf = np.mean([b.simulate_nf(m, t_end=1.5, n_steps=5, seed=s)["observables"]["A1_free"][-1] for s in range(1, 81)])
nfn = np.mean([b.simulate_nfnext(m, sample_times=[0.0, 1.5], seed=s)["observables"]["A1_free"][-1] for s in range(1, 81)])
print(f"A1_free: ODE={ode:.3f} | NFsim={nf:.3f} | NFnext={nfn:.3f}")
'
```
- **Observed vs Expected**: Observed: `NFsim = 0.575 +/- 0.083` (stuck at `t=0` rate). Expected: `ODE = 25.860`, `NFnext = 26.238 +/- 0.331` (~45× larger).
- **Impact**: Local functions combining global and local observables suffer arbitrarily large kinetic errors in NFsim.

### [NF-3] NFsim omits general within-pattern reaction-center symmetry factors, causing 2×–3× rate errors on symmetric ring closures, symmetric state changes, cyclic complexes, and multi-bond unbinding
- **Severity**: Critical
- **Verification**: `[VERIFIED DYNAMICALLY]`
- **Location**:
  - `cpp/nfsim/NFinput/NFinput_reactions_fromCompiled.cpp:3080-3082, 3432-3441, 3800-3802` (`isSymmetricTwoMoleculeUnbinding`, `addSymmetricCompiledDirection`, `lowerDirection`)
  - `cpp/nfsim/NFcore/reactionClass.cpp:231-264` (`ReactionClass::ReactionClass`)
- **Root Cause**: `lowerDirection()` only applies `wholeReactantPermutationFactor()` (cross-reactant swaps across `+`), and legacy `ReactionClass` only detects 2-reactant binding / 1-reactant unbinding (`0.5`). `addSymmetricCompiledDirection()` rejects `AddBond`, ignores `bondMutations.size() > 1`, and ignores symmetric multi-site single-molecule state changes (`A(p~0,p~0) -> A(p~1,p~1)`).
- **Reproducer**:
```bash
PYTHONPATH=python:build/cpp python3 -c '
import numpy as np, _bionetgen_cpp as b
cases = [
    ("SymRingClosure_DupSites", "A(b,b)", "A(b!1,b).A(b!1,b) 100", "Species Out A(b!1,b!2).A(b!1,b!2)", "A(b!1,b).A(b!1,b) -> A(b!1,b!2).A(b!1,b!2) 0.5"),
    ("SymDimerDoubleState", "A(b,p~0~1)", "A(b!1,p~0).A(b!1,p~0) 100", "Species Out A(b!1,p~1).A(b!1,p~1)", "A(b!1,p~0).A(b!1,p~0) -> A(b!1,p~1).A(b!1,p~1) 0.5"),
    ("SymTrimer3Fold", "A(x,y,p~0~1)", "A(x!1,y!3,p~0).A(x!2,y!1,p~0).A(x!3,y!2,p~0) 100", "Species Out A(x!1,y!3,p~1).A(x!2,y!1,p~1).A(x!3,y!2,p~1)", "A(x!1,y!3,p~0).A(x!2,y!1,p~0).A(x!3,y!2,p~0) -> A(x!1,y!3,p~1).A(x!2,y!1,p~1).A(x!3,y!2,p~1) 0.5"),
    ("SingleMolSymDoubleState", "A(p~0~1,p~0~1)", "A(p~0,p~0) 100", "Molecules Out A(p~1,p~1)", "A(p~0,p~0) -> A(p~1,p~1) 0.5"),
]
for name, mt, seed, obs, rule in cases:
    m = b.parse_string(f"begin model\nbegin molecule types\n{mt}\nend molecule types\nbegin seed species\n{seed}\nend seed species\nbegin observables\n{obs}\nend observables\nbegin reaction rules\n{rule}\nend reaction rules\nend model")
    ode = b.simulate_ode(m, b.generate_network(m), t_end=1.0, n_steps=2)["observables"]["Out"][-1]
    nf = np.mean([b.simulate_nf(m, t_end=1.0, n_steps=2, seed=s)["observables"]["Out"][-1] for s in range(1, 151)])
    nfn = np.mean([b.simulate_nfnext(m, sample_times=[0.0, 1.0], seed=s)["observables"]["Out"][-1] for s in range(1, 151)])
    print(f"{name:24s}: ODE={ode:6.2f} | NFsim={nf:6.2f} | NFnext={nfn:6.2f}")
'
```
- **Observed vs Expected**:
  - `SymRingClosure_DupSites`, `SymRingClosure_Distinct`, `SymDimerDoubleState`: NFsim `63.3–63.4` (2× rate) vs ODE `39.35` / NFnext `39.0–39.2`.
  - `SymDoubleUnbind_Dup`, `SingleMolSymDoubleState`: NFsim `126.79` (2× rate) vs ODE `78.69` / NFnext `78.41`.
  - `SymTrimer3Fold`: NFsim `77.47` (3× rate) vs ODE `39.35` / NFnext `39.21`.
- **Impact**: Symmetric intramolecular ring closures, cooperative symmetric oligomer transitions, and multi-site modifications run at `|Aut|`× the true physical rate in NFsim.

### [NF-4] NFnext mixed particle+population rules with ≥2 identical population reactants either silently drop to zero propensity or double-divide by `m!`
- **Severity**: Critical
- **Verification**: `[VERIFIED DYNAMICALLY]`
- **Location**: `cpp/nfnext/src/from_bng.cpp:2139-2151, 4854-4855, 4923-4932, 4971-4984, 7078, 7093`
- **Root Cause**:
  1. **Zero propensity (no filters/local scopes)**: `addDirection()` records `[0, 1]` in `pattern.interchangeable`, causing `isSimpleLumpedPopulationReactant()` to return `false` and fall through to particle enumeration, which finds `0` lumped `PopA` particles.
  2. **0.5× rate (with local scopes or product/asymmetric filters)**: `pattern.interchangeable` stays empty and `rule.symmetry_divisor = 2.0`, so `mixedLumped` runs, `populationCombinationFactor()` computes `N*(N-1)/2` (already dividing by `2!`), and lines `7078`/`7093` divide by `symmetry_divisor = 2.0` a second time.
- **Reproducer**:
```bash
PYTHONPATH=python:build/cpp python3 -c '
import numpy as np, _bionetgen_cpp as b
for name, rule in [("NoFilter", "PopA() + PopA() + B(p~0) -> B(p~1) k"), ("ExcludeProducts", "PopA() + PopA() + B(p~0) -> B(p~1) k exclude_products(1,C())")]:
    m = b.parse_string(f"begin model\nbegin parameters\n  k 0.001\n  kmap 1000\nend parameters\nbegin molecule types\n  A()\n  B(p~0~1)\n  C()\nend molecule types\nbegin population types\n  PopA()\nend population types\nbegin seed species\n  A() 0\n  PopA() 40\n  B(p~0) 50\nend seed species\nbegin observables\n  Molecules B1 B(p~1)\nend observables\nbegin population maps\n  A() -> PopA() kmap\nend population maps\nbegin reaction rules\n  {rule}\nend reaction rules\nend model")
    ode = b.simulate_ode(m, b.generate_network(m), t_end=1.0, n_steps=4)["observables"]["B1"][-1]
    nfn = [b.simulate_nfnext(m, sample_times=[0.0, 1.0], seed=s)["observables"]["B1"][-1] for s in range(1, 101)]
    print(f"{name:16s}: ODE={ode:.3f} | NFnext={np.mean(nfn):.3f}")
'
```
- **Observed vs Expected**: `NoFilter`: NFnext `0.000` vs ODE `12.484`; `ExcludeProducts`: NFnext `9.330` (0.5× rate, >18 SE off) vs ODE `12.484`.
- **Impact**: Hybrid particle-population models with homomultimeric population reactants silently stall or run `m!`× too slow in NFnext.

### [NF-5] NFsim silently disables partner-replacement rules (`A(b!1).B(a!1) -> A(b!1).C(a!1) + B(a)` / `DeleteMolecules`) by adding `addEmptyComponent` to an already-bound reactant site
- **Severity**: High
- **Verification**: `[VERIFIED DYNAMICALLY]`
- **Location**: `cpp/nfsim/NFinput/NFinput_reactions_fromCompiled.cpp:3920-3931` (`lowerDirection`)
- **Root Cause**: When creating a product bond between an existing reactant molecule (`A`) and a newly created molecule (`C`), line 3925 unconditionally calls `existingTemplate->addEmptyComponent(existingName)`, imposing an unbound constraint on a site that simultaneously requires a bond to `B(a)` in the reactant pattern, making the template unsatisfiable.
- **Reproducer**:
```bash
PYTHONPATH=python:build/cpp python3 -c '
import _bionetgen_cpp as b
m = b.parse_string("begin model\nbegin parameters\n  k 1.0\nend parameters\nbegin molecule types\n  A(b)\n  B(a)\n  C(a)\nend molecule types\nbegin seed species\n  A(b!1).B(a!1) 100\nend seed species\nbegin observables\n  Molecules AC A(b!1).C(a!1)\nend observables\nbegin reaction rules\n  A(b!1).B(a!1) -> A(b!1).C(a!1) + B(a) k\nend reaction rules\nend model")
print("ODE:", b.simulate_ode(m, b.generate_network(m), t_end=2.0, n_steps=2)["observables"]["AC"][-1])
print("NFsim:", b.simulate_nf(m, t_end=2.0, n_steps=2, seed=1)["observables"]["AC"][-1])
print("NFnext:", b.simulate_nfnext(m, sample_times=[0.0, 2.0], seed=1)["observables"]["AC"][-1])
'
```
- **Observed vs Expected**: Observed: NFsim `AC = 0.0` (total propensity zero). Expected: `ODE = 86.466`, `NFnext = 86.030`.
- **Impact**: Partner-replacement rules silently never fire in NFsim.

### [NF-6] NFsim silently rejects species-level prefix compartment transport (`@EC:A() -> @CP:A()` and 2D-to-2D surface endocytosis `@PM:R() -> @EM:R()`) as 100% null events
- **Severity**: High
- **Verification**: `[VERIFIED DYNAMICALLY]`
- **Location**: `cpp/nfsim/NFinput/NFinput_reactions_fromCompiled.cpp:3829-3852` (`lowerDirection`), `cpp/nfsim/NFreactions/transformations/transformationSet.cpp:1955-2085` (`passesProductFilters`)
- **Root Cause**: `lowerDirection()` passes only `hasModifier(rule, ModifierKind::MoveConnected)` to `addMoveTransform`, ignoring species-level prefix transport syntax (`@SRC:pattern -> @DST:pattern`), and lacks cBNGL 2D-to-2D surface-transport compartment remapping (`PM->EM`, `EC->EN`, `CP->CP`). Bound cargo remains in the original compartment, failing `passesProductFilters` (`volumes.size() > 1` / `!surfaces[0]->adjacent(vol)`) on 100% of events.
- **Reproducer**:
```bash
PYTHONPATH=python:build/cpp python3 -c '
import _bionetgen_cpp as b
m = b.parse_string("begin model\nbegin parameters\n  kt 0.5\nend parameters\nbegin compartments\n  EC 3 10\n  PM 2 2 EC\n  CP 3 5 PM\n  EM 2 1 CP\n  EN 3 1 EM\nend compartments\nbegin molecule types\n  L(r)\n  R(l)\nend molecule types\nbegin seed species\n  @PM:R(l!1)@PM.L(r!1)@EC 100\nend seed species\nbegin observables\n  Molecules LR_endo @EM:R(l!1)@EM.L(r!1)@EN\nend observables\nbegin reaction rules\n  @PM:R() -> @EM:R() kt\nend reaction rules\nend model")
print("ODE:", b.simulate_ode(m, b.generate_network(m), t_end=2.0, n_steps=4)["observables"]["LR_endo"][-1])
print("NFsim:", b.simulate_nf(m, t_end=2.0, n_steps=4, seed=1)["observables"]["LR_endo"][-1])
print("NFnext:", b.simulate_nfnext(m, sample_times=[0.0, 2.0], seed=1)["observables"]["LR_endo"][-1])
'
```
- **Observed vs Expected**: Observed: NFsim `LR_endo = 0.00`. Expected: `ODE = 63.21`, `NFnext = 62.76`.
- **Impact**: Standard cBNGL species-level transport and endocytosis rules silently fail to move bound complexes in NFsim.

### [NF-7] NFsim applies invalid null-event rejection thinning to nonlinear rate laws (`TotalRate`, `Sat`, `Hill`), causing 2×–11× rate errors on homodimers and ring unbinding
- **Severity**: High
- **Verification**: `[VERIFIED DYNAMICALLY]`
- **Location**: `cpp/nfsim/NFcore/reactionClass.cpp:319-324` (`requiresFilteredReactantCounts`), `cpp/nfsim/NFreactions/reactions/reaction.cpp:305-319, 567-596, 667-692, 1079-1083`
- **Root Cause**: Null-event rejection thinning in `fire()` is only exact for linear mass-action propensities (`p * k * N == k * (p * N)`), not nonlinear laws (`TotalRate`, `Sat`, `Hill`, `MM`). `requiresFilteredReactantCounts()` ignores molecularity rejections (self-binding on homodimers, ring unbinding violating `+` product molecularity), scaling rates down by `p_valid` (`0.5×` on `N=2` homodimer `TotalRate`, `0.1×` on 90% ring unbinding).
- **Reproducer**:
```bash
PYTHONPATH=python:build/cpp python3 -c '
import numpy as np, _bionetgen_cpp as b
m2 = b.parse_string("begin model\nbegin molecule types\n  A(x,y)\n  B(x,y)\nend molecule types\nbegin seed species\n  A(x!1,y!2).B(x!1,y!2) 90\n  A(x!1,y).B(x!1,y) 10\nend seed species\nbegin observables\n  Species FreeA A(x,y)\nend observables\nbegin reaction rules\n  A(x!1).B(x!1) -> A(x) + B(x) Hill(5.0, 1.0, 2)\nend reaction rules\nend model")
print("ODE:", b.simulate_ode(m2, b.generate_network(m2), t_end=1.0, n_steps=2)["observables"]["FreeA"][-1])
print("NFsim:", np.mean([b.simulate_nf(m2, t_end=1.0, n_steps=2, seed=s)["observables"]["FreeA"][-1] for s in range(1, 201)]))
'
```
- **Observed vs Expected**: Observed: `Hill` ring unbinding NFsim `0.430` vs ODE `4.904` (11.2× too low); `Sat` NFsim `0.415` vs ODE `4.417` (10.3× too low); `N=2` homodimer `TotalRate` NFsim `0.380` vs exact `0.6321`. Expected: exact nonlinear propensities evaluated on valid matches only.
- **Impact**: Saturating (`Sat`, `Hill`) and `TotalRate` rules run up to 11× too slow in NFsim on cyclic complexes or low-copy homodimers.

### [NF-8] NFnext overcounts unmodified context molecules/bonds inside the same reactant pattern by a factor of `N` relative to ODE, SSA, and NFsim
- **Severity**: High
- **Verification**: `[VERIFIED DYNAMICALLY]`
- **Location**: `cpp/nfnext/src/from_bng.cpp:6573-6633, 7244-7289` (`ruleRelevantSites`, `deduplicateByRelevantSites`, `countAndSampleSimpleBond`)
- **Root Cause**: When a single reactant pattern includes an unmodified context molecule (`A(b!1,p~0).B(a!1) -> A(b!1,p~1).B(a!1)` or `A(p~0).B() -> A(p~1).B()`), `deduplicateByRelevantSites()` includes all matched particles and all pattern bonds (even unmodified context bonds) in the deduplication key, and `countAndSampleSimpleBond()` counts every `(A, B)` bond hit. A complex with `N` context `B`s fires at rate `N * k` instead of `1 * k`.
- **Reproducer**:
```bash
PYTHONPATH=python:build/cpp python3 -c '
import numpy as np, _bionetgen_cpp as b
m = b.parse_string("begin model\nbegin molecule types\n  A(b,b,p~0~1)\n  B(a)\nend molecule types\nbegin seed species\n  A(b!1,b!2,p~0).B(a!1).B(a!2) 100\nend seed species\nbegin observables\n  Species Ap A(p~1)\nend observables\nbegin reaction rules\n  A(b!1,p~0).B(a!1) -> A(b!1,p~1).B(a!1) 0.5\nend reaction rules\nend model")
print("ODE:", b.simulate_ode(m, b.generate_network(m), t_end=1.0, n_steps=2)["observables"]["Ap"][-1])
print("NFsim:", np.mean([b.simulate_nf(m, t_end=1.0, n_steps=2, seed=s)["observables"]["Ap"][-1] for s in range(1, 51)]))
print("NFnext:", np.mean([b.simulate_nfnext(m, sample_times=[0.0, 1.0], seed=s)["observables"]["Ap"][-1] for s in range(1, 51)]))
'
```
- **Observed vs Expected**: Observed: `NFnext = 62.82` (`2*k`; and `77.76` = `3*k` for 3 context `B`s) vs `ODE = 39.35`, `SSA = 39.51`, `NFsim = 39.09`.
- **Impact**: NFnext diverges by an unbounded factor of `N` from ODE, SSA, and NFsim on rules conditioning a reaction center on an unmodified context molecule in the same complex.

### [NF-9] NFnext `reconcilePopulationThresholds()` teleports compartmentalized particles into compartment `0` and silently breaks non-equivalent population maps
- **Severity**: High
- **Verification**: `[VERIFIED DYNAMICALLY]`
- **Location**: `cpp/nfnext/src/from_bng.cpp:4146-4195, 6645` (`reconcilePopulationThresholds`)
- **Root Cause**: Checks only whether the map pattern specifies a compartment (`if (node.compartment || ...)`), not `!model.compartments.empty()`. Collects particles across all compartments into `{population_type, std::nullopt}` before `t=0` and recreates them unconditionally in compartment `0` via `state.create(particle_type, 0)`.
- **Reproducer**:
```bash
PYTHONPATH=python:build/cpp python3 -c '
import _bionetgen_cpp as b
m = b.parse_string("begin model\nbegin parameters\n  k 0.5\n  kmap 1000\nend parameters\nbegin compartments\n  C1 3 1\n  M  2 1 C1\n  C2 3 1 M\nend compartments\nbegin molecule types\n  A()\n  B()\nend molecule types\nbegin population types\n  PopA()\nend population types\nbegin seed species\n  @C2:A() 50\n  @C1:B() 0\n  @C2:B() 0\nend seed species\nbegin observables\n  Molecules A_c1 @C1:A()\n  Molecules B_c1 @C1:B()\nend observables\nbegin population maps\n  A() -> PopA() kmap\nend population maps\nbegin reaction rules\n  @C1:A() -> @C1:B() k\n  @C2:A() -> @C2:B() k\nend reaction rules\nend model")
r5 = b.simulate_nfnext(m, sample_times=[0.0, 1.0, 2.0], seed=1, population_threshold=5)
print("A_c1:", r5["observables"]["A_c1"], "B_c1:", r5["observables"]["B_c1"])
'
```
- **Observed vs Expected**: Observed: `A_c1 = [0, 5, 5]`, `B_c1 = [0, 2, 5]` (molecules teleported across membrane `M` from `@C2` into `@C1`). Expected: `A_c1 = [0, 0, 0]`, `B_c1 = [0, 0, 0]` (or explicit refusal on compartmentalized models).
- **Impact**: Silently violates membrane isolation and per-compartment mass conservation when `population_threshold > 0`.

### [NF-10] NFsim `MoleculesObservable` uses boolean `TemplateMolecule::compare()`, silently undercounting multi-molecule disconnected patterns (`A().B()`, `A().A()`)
- **Severity**: High
- **Verification**: `[VERIFIED DYNAMICALLY]`
- **Location**: `cpp/nfsim/NFcore/observable.cpp:401-428, 470-550` (`MoleculesObservable::isObservable`, `MoleculesObservable::isObservableMembers`)
- **Root Cause**: Calls boolean `templateMolecules[t]->compare(mol)` (`0`/`1`) instead of counting all distinct embeddings rooted at `mol`. When one root molecule has multiple matches for another disconnected pattern molecule in the same complex, NFsim counts at most `1` per root molecule.
- **Reproducer**:
```bash
PYTHONPATH=python:build/cpp python3 -c '
import _bionetgen_cpp as b
m = b.parse_string("begin model\nbegin molecule types\n  A(x,y)\nend molecule types\nbegin seed species\n  A(x!1,y!2).A(x!2,y!3).A(x!3,y!1) 10\nend seed species\nbegin observables\n  Molecules A_pair A().A()\nend observables\nbegin reaction rules\nend reaction rules\nend model")
print("ODE:", b.simulate_ode(m, b.generate_network(m), t_end=1.0, n_steps=1)["observables"]["A_pair"][0])
print("NFsim:", b.simulate_nf(m, t_end=1.0, n_steps=1, seed=1)["observables"]["A_pair"][0])
print("NFnext:", b.simulate_nfnext(m, sample_times=[0.0, 1.0], seed=1)["observables"]["A_pair"][0])
'
```
- **Observed vs Expected**: Observed: `NFsim = 30.0` vs `ODE = 60.0` / `NFnext = 60.0` (and `20.0` vs `30.0` for `A().B()` on `A(x!1,y!2).B(a!1).B(a!2)`).
- **Impact**: Silently undercounts disconnected `Molecules` observables and any functional rates referencing them in NFsim.

---

## Domain 6 (`ATOM-PARSE`): Atomizer SBML Parser, Core IR, Multi, Comp, Arrays, Units & Archive

### [ATOM-PARSE-1] `decimal_conversion_factor` truncates non-integer SBML L3 unit exponents with `int()`, causing massive silent rate/value corruption
- **Severity**: Critical
- **Verification**: `[VERIFIED DYNAMICALLY]`
- **Location**: `python/bionetgen/atomizer/modern/units.py:73-88, 346-350` (`decimal_conversion_factor`, `apply_unit_scaling`)
- **Root Cause**: SBML L3 allows `double` unit exponents (`0.5`, `-0.5`, `1.5`). `unit_conversion_factor` computes the exact float (`0.0316227766...` for `scale="-3" exponent="0.5"`), which formulas divide by, whereas `decimal_conversion_factor` truncates `int(0.5)` to `0` and returns `Decimal(1)` instead of `None`. `scaled_value` therefore leaves the parameter value unscaled (`2.0`) while rewriting every referencing formula to `k / 0.0316227766...`.
- **Reproducer**:
```python
import math, tempfile, os, roadrunner, bionetgen
from bionetgen.atomizer.modern import Atomizer

sbml = """<?xml version="1.0" encoding="UTF-8"?>
<sbml xmlns="http://www.sbml.org/sbml/level3/version2/core" level="3" version="2">
  <model id="frac_unit" substanceUnits="mole" volumeUnits="litre" timeUnits="second">
    <listOfUnitDefinitions><unitDefinition id="sqrt_mL"><listOfUnits><unit kind="litre" exponent="0.5" scale="-3" multiplier="1"/></listOfUnits></unitDefinition></listOfUnitDefinitions>
    <listOfCompartments><compartment id="C" spatialDimensions="3" size="1" units="litre" constant="true"/></listOfCompartments>
    <listOfSpecies><species id="A" compartment="C" initialConcentration="10" hasOnlySubstanceUnits="false" boundaryCondition="false" constant="false"/></listOfSpecies>
    <listOfParameters><parameter id="k" value="2" units="sqrt_mL" constant="true"/></listOfParameters>
    <listOfReactions><reaction id="R1" reversible="false"><listOfReactants><speciesReference species="A" stoichiometry="1" constant="true"/></listOfReactants><kineticLaw><math xmlns="http://www.w3.org/1998/Math/MathML"><apply><times/><ci>k</ci><ci>A</ci></apply></math></kineticLaw></reaction></listOfReactions>
  </model>
</sbml>"""
rr = roadrunner.RoadRunner(sbml).simulate(0, 1, 11)
res = Atomizer({"actions": 'generate_network({overwrite=>1})\nsimulate({method=>"ode",t_end=>1,n_steps=>10})'}).atomize(sbml)
with tempfile.TemporaryDirectory() as d:
    p = os.path.join(d, "m.bngl"); open(p, "w").write(res.bngl)
    g = bionetgen.run(p, out=d, suppress=True)[0]
    print("RR:", rr[-1, 1], "Analytic:", 10 * math.exp(-2), "BNG3:", g["A"][-1])
```
- **Observed vs Expected**: Observed: `BNG3 A(1.0) = 6.10863e-11` (31.6× rate inflation, 11 orders of magnitude trajectory error). Expected: `1.353353` (matching RoadRunner & analytic `10*exp(-2)`).
- **Impact**: Silent catastrophic numerical corruption on any SBML L3 model using fractional unit exponents.

### [ATOM-PARSE-2] Standardized parameter IDs (`BNGL_LEXER_KEYWORDS`) desync `model.parameters` keys from raw SBML SIds across `units.py` and `parser.py`
- **Severity**: Critical
- **Verification**: `[VERIFIED DYNAMICALLY]`
- **Location**:
  - `python/bionetgen/atomizer/modern/units.py:558-571` (`apply_unit_scaling`)
  - `python/bionetgen/atomizer/modern/parser.py:2018-2023, 4956-4965, 5793-5800, 5858-5870`
- **Root Cause**: `_parse_xml_parameters` stores keyword-colliding SBML SIds (`sum`, `t`, `time`, `min`, `max`, `abs`, `seed`, `type`, `model`, `species`, `param`, `priority`, etc.) under `standardize_name(raw_id)` (`<id>_id`), while `initial_assignments`, `rules`, `events`, and `conversion_factor` keep raw SIds. Downstream lookups fail to normalize:
  1. `units.py:560, 570` skip unit scaling on `initialAssignment`s and `eventAssignment`s while kinetic laws divide by the factor (`1000×` rate error).
  2. `parser.py:4958` leaks overridden `value` attributes into `static_symbols` during stoichiometry folding (`3×` error).
  3. `parser.py:5797, 5861` skip parameter `initialAssignment` and constant `assignmentRule` folding.
  4. `parser.py:2020` fails to expand `rateOf` with keyword-named `conversionFactor` (`unresolved expression symbol: rateOf`).
- **Reproducer**:
```python
import tempfile, os, roadrunner, bionetgen
from bionetgen.atomizer.modern import Atomizer

sbml_u = """<?xml version="1.0" encoding="UTF-8"?>
<sbml xmlns="http://www.sbml.org/sbml/level3/version2/core" level="3" version="2">
  <model id="kw_units" substanceUnits="mole" volumeUnits="litre" timeUnits="second">
    <listOfUnitDefinitions><unitDefinition id="mmol"><listOfUnits><unit kind="mole" exponent="1" scale="-3" multiplier="1"/></listOfUnits></unitDefinition></listOfUnitDefinitions>
    <listOfCompartments><compartment id="C" spatialDimensions="3" size="1" units="litre" constant="true"/></listOfCompartments>
    <listOfSpecies><species id="A" compartment="C" initialConcentration="10" hasOnlySubstanceUnits="false" boundaryCondition="false" constant="false"/></listOfSpecies>
    <listOfParameters><parameter id="sum" units="mmol" constant="true"/></listOfParameters>
    <listOfInitialAssignments><initialAssignment symbol="sum"><math xmlns="http://www.w3.org/1998/Math/MathML"><cn>2</cn></math></initialAssignment></listOfInitialAssignments>
    <listOfReactions><reaction id="R1" reversible="false"><listOfReactants><speciesReference species="A" stoichiometry="1" constant="true"/></listOfReactants><kineticLaw><math xmlns="http://www.w3.org/1998/Math/MathML"><apply><times/><ci>sum</ci><ci>A</ci></apply></math></kineticLaw></reaction></listOfReactions>
  </model>
</sbml>"""
rr = roadrunner.RoadRunner(sbml_u).simulate(0, 1, 11)
res = Atomizer({"actions": 'generate_network({overwrite=>1})\nsimulate({method=>"ode",t_end=>1,n_steps=>10})'}).atomize(sbml_u)
with tempfile.TemporaryDirectory() as d:
    p = os.path.join(d, "m.bngl"); open(p, "w").write(res.bngl)
    g = bionetgen.run(p, out=d, suppress=True)[0]
    print("IA+units: RR A(1)=", rr[-1, 1], "BNG3 A(1)=", g["A"][-1])
```
- **Observed vs Expected**: Observed: `initialAssignment` + `mmol` gives `6.58e-17` vs RR `1.35335`; `eventAssignment` + `mmol` gives `-1.80e-17` vs RR `2.23130`; stoichiometry folding gives `3.9347` vs RR `11.8041`; `rateOf` with `conversionFactor="sum"` fails compilation.
- **Impact**: Silently corrupts simulation dynamics or breaks compilation on valid SBML models using common keyword-colliding parameter IDs.

### [ATOM-PARSE-3] Large-model flat fast path (`>= 800` reactions / `>= 1500` species / `>= 5 MB`) silently drops all species `initialAssignment`s and negative initial values
- **Severity**: Critical
- **Verification**: `[VERIFIED DYNAMICALLY]`
- **Location**: `python/bionetgen/atomizer/modern/__init__.py:312-415` (`_should_use_large_flat_fast_path`, `_initial_amount_expression`, `_build_large_flat_artifacts`)
- **Root Cause**: Enabled by default (`ATOMIZER_LARGE_FASTPATH=1`), `_build_large_flat_artifacts` bypasses `get_seed_species` and calls `_initial_amount_expression(source_species)` without `model.initial_assignments`, silently dropping every species `<initialAssignment>`. Lines 332 and 339 also check `amount > 0` / `concentration > 0`, silently zeroing negative initial species values.
- **Reproducer**:
```python
import roadrunner
from bionetgen.atomizer.modern import Atomizer

rxns = "\n".join(f'<reaction id="R{i}" reversible="false"><listOfReactants><speciesReference species="D" stoichiometry="1" constant="true"/></listOfReactants><kineticLaw><math xmlns="http://www.w3.org/1998/Math/MathML"><cn>0</cn></math></kineticLaw></reaction>' for i in range(800))
sbml = f'<?xml version="1.0" encoding="UTF-8"?><sbml xmlns="http://www.sbml.org/sbml/level3/version2/core" level="3" version="2"><model id="large_fastpath"><listOfCompartments><compartment id="C" spatialDimensions="3" size="1" constant="true"/></listOfCompartments><listOfSpecies><species id="A" compartment="C" initialAmount="1" hasOnlySubstanceUnits="true" boundaryCondition="false" constant="false"/><species id="D" compartment="C" initialAmount="1" hasOnlySubstanceUnits="true" boundaryCondition="false" constant="false"/></listOfSpecies><listOfInitialAssignments><initialAssignment symbol="A"><math xmlns="http://www.w3.org/1998/Math/MathML"><cn>42</cn></math></initialAssignment></listOfInitialAssignments><listOfReactions>{rxns}</listOfReactions></model></sbml>'
print("RR A(0):", roadrunner.RoadRunner(sbml).simulate(0, 1, 2)[0, 1], "| BNG3 seed:", [l.strip() for l in Atomizer().atomize(sbml).bngl.splitlines() if "@C:M_A()" in l and "Species" not in l])
```
- **Observed vs Expected**: Observed: `BNG3 seed: ['@C:M_A() 1']` (`success=True`, zero warnings) vs RR `42.0`. Expected: `@C:M_A() 42`.
- **Impact**: Large BioModels / genome-scale SBML models silently lose all species initial assignments and negative initial conditions.

### [ATOM-PARSE-4] Parameter display `name` aliases silently hijack exact SBML SIds (species, functions, reactions, speciesReferences) in formulas
- **Severity**: High
- **Verification**: `[VERIFIED DYNAMICALLY]`
- **Location**: `python/bionetgen/atomizer/modern/parser.py:4166-4179, 6112-6120, 6214-6227` (`_parse_xml_model`, `_parse_xml_parameters`, `_parse_xml_kinetic_law`)
- **Root Cause**: Registers parameter display `name` attributes as formula rewrite aliases. Global stripping omits `functionDefinition`, `reaction`, and `speciesReference` IDs; `_parse_xml_kinetic_law` builds `local_aliases` without stripping ANY entity IDs (not even species or compartments).
- **Reproducer**:
```python
import roadrunner
from bionetgen.atomizer.modern import SBMLParser
sbml = '<?xml version="1.0" encoding="UTF-8"?><sbml xmlns="http://www.sbml.org/sbml/level3/version2/core" level="3" version="2"><model id="m"><listOfCompartments><compartment id="C" spatialDimensions="3" size="1" constant="true"/></listOfCompartments><listOfSpecies><species id="A" compartment="C" initialAmount="10" hasOnlySubstanceUnits="true" boundaryCondition="false" constant="false"/></listOfSpecies><listOfReactions><reaction id="R1" reversible="false"><listOfReactants><speciesReference species="A" stoichiometry="1" constant="true"/></listOfReactants><kineticLaw><math xmlns="http://www.w3.org/1998/Math/MathML"><apply><times/><ci>k1</ci><ci>A</ci></apply></math><listOfLocalParameters><localParameter id="k1" name="A" value="0.5"/></listOfLocalParameters></kineticLaw></reaction></listOfReactions></model></sbml>'
print("Parsed R1.math:", SBMLParser().parse(sbml).reactions["R1"].kinetic_law.math, "| RR A(1):", roadrunner.RoadRunner(sbml).simulate(0, 1, 11)[-1, 1])
```
- **Observed vs Expected**: Observed: `R1.math` rewritten to `k1 * k1` (`A(1) = 9.75` vs RR `6.0653`); global `name="R1"` hijacks reaction IDs (`B(1) = 99.0` vs RR `3.9347`); global `name="rate_fn"` hijacks function calls (compile failure). Expected: `<ci>` resolves strictly by SBML SId.
- **Impact**: Silently rewrites SBML formulas to the wrong symbol whenever a parameter's human-readable `name` matches another SId.

### [ATOM-PARSE-5] Nested calls to the same user-defined function (`f(f(x))`) are falsely rejected as recursive in `_evaluate_static_arithmetic` and `_lower_simple_algebraic_parameters`
- **Severity**: High
- **Verification**: `[VERIFIED DYNAMICALLY]`
- **Location**: `python/bionetgen/atomizer/modern/parser.py:1566-1574, 2510-2515` (`_evaluate_static_arithmetic`, `_lower_simple_algebraic_parameters`)
- **Root Cause**: Both functions push `function_key` onto `function_stack` *while evaluating call arguments*, instead of only while evaluating the function body. Non-recursive nested calls `inc(inc(1))` hit the cycle guard and abort.
- **Reproducer**: `<initialAssignment symbol="srB">` with `inc(inc(1))` where `inc(x) = x + 1` (true stoichiometry `3`).
- **Observed vs Expected**: Observed: `srB` remains `1` (`B(1) = 3.9347` vs RR `11.8041`), compartment `IA` stays `1.0` instead of `4.0`, and `<algebraicRule>inc(inc(p)) - A = 0</algebraicRule>` fails to lower. Expected: `inc(inc(1)) == 3`.
- **Impact**: Valid non-recursive function compositions fail static folding and linear algebraic-rule lowering.

### [ATOM-PARSE-6] Non-finite SBML attributes (`INF`, `-INF`, `NaN`) on compartments, species, stoichiometries, and local parameters are silently replaced with finite defaults, defeating parser guards
- **Severity**: High
- **Verification**: `[VERIFIED DYNAMICALLY]`
- **Location**: `python/bionetgen/atomizer/modern/parser.py:5968-5969, 6028-6031, 6129, 6208`
- **Root Cause**: Uses `_float(val, default)` (which replaces `INF`/`NaN` with finite defaults `3`/`1`/`0`) instead of `_declared_value`, rendering the explicit non-finite diagnostic guards at `parser.py:4436` and `parser.py:4477` unreachable dead code.
- **Reproducer**: Parse SBML with `spatialDimensions="NaN" size="NaN"` and `stoichiometry="INF"`.
- **Observed vs Expected**: Observed: `dims=3, size=1, stoich=1` with zero dropped/error warnings. Expected: non-finite values preserved so guards emit `dropped` diagnostics.
- **Impact**: Silently fabricates valid finite models from invalid `INF`/`NaN` SBML attributes.

### [ATOM-PARSE-7] SBML Multi parser hardcodes Level 3 Version 1 Core namespace, rejecting all valid SBML Level 3 Version 2 Multi documents
- **Severity**: High
- **Verification**: `[VERIFIED DYNAMICALLY]`
- **Location**: `python/bionetgen/atomizer/modern/multi.py:21, 2729, 2831, 2865, 2923, 2933, 3131, 4088-4091`
- **Root Cause**: Hardcodes `CORE_V1_NAMESPACE = "http://www.sbml.org/sbml/level3/version1/core"` and asserts exact equality everywhere, rejecting valid L3V2 Core documents using `multi:v1` (0 errors in `libsbml`).
- **Reproducer**: Pass any valid L3V2 Multi XML document to `parse_multi_package(sbml)`.
- **Observed vs Expected**: Observed: `libSBML errors: []`, `BNG3 executable: False` (`expected "http://www.sbml.org/sbml/level3/version1/core"`). Expected: `executable: True`.
- **Impact**: Rejects all valid SBML L3V2 Multi documents.

### [ATOM-PARSE-8] SBML Multi validator wrongly rejects three valid SBML Multi constructs (unqualified `metaid`/`sboTerm`, `subListOfSpeciesFeatures relation="and"` with `occur="1"`, and intramolecular same-type `inSpeciesTypeBond`)
- **Severity**: High
- **Verification**: `[VERIFIED DYNAMICALLY]`
- **Location**: `python/bionetgen/atomizer/modern/multi.py:1290-1302, 2865-2885, 4280-4288`
- **Root Cause**:
  1. Rejects unqualified Core `SBase` attributes (`metaid`, `sboTerm`) on Multi elements (requiring Core namespace prefix).
  2. Inverts SBML Multi rule `multi-21215` (`occur > 1 => relation == "and"`) into `if sub_relation == "and" and not has_occur_gt_1`, rejecting valid `relation="and"` over `occur="1"` features.
  3. Rejects intramolecular bonds between two distinct `speciesTypeInstance`s (`c1`, `c2`) sharing the same `bindingSiteSpeciesType` (e.g., disulfide bond between two `Cys` sites), whereas `multi-20804` only forbids binding an instance to itself.
- **Observed vs Expected**: All three pass `libsbml.checkConsistency()` with 0 errors but fail `parse_multi_package()` with `executable=False`.
- **Impact**: Rejects annotated SBML Multi exports, valid `relation="and"` feature groups, and intramolecular same-type binding loops.

### [ATOM-PARSE-9] SBML `arrays` flattener ignores `localParameter` shadowing of global constant parameters inside `<selector>` index / `<sum>` bound expressions
- **Severity**: Medium
- **Verification**: `[VERIFIED DYNAMICALLY]`
- **Location**: `python/bionetgen/atomizer/modern/arrays.py:2339-2388` (`flatten_arrays_sbml`)
- **Root Cause**: Passes unmodified global `const_scalars` into `_flatten_scalar_math_container` for reaction `<kineticLaw>` math, ignoring reaction `localParameter`s shadowing a global constant parameter.
- **Observed vs Expected**: With global `k=0` and local `k=1`, `<selector><ci>rate</ci><ci>k</ci></selector>` flattens to `<ci>rate_0</ci>` instead of `<ci>rate_1</ci>`.
- **Impact**: Silently selects the wrong array element in arrayed SBML models with shadowed local parameter names.

### [ATOM-PARSE-10] COMBINE/OMEX archive extractor parses but ignores `master="true"` in `manifest.xml`
- **Severity**: Medium
- **Verification**: `[VERIFIED DYNAMICALLY]`
- **Location**: `python/bionetgen/atomizer/modern/archive.py:150-191, 297-306` (`_manifest_sbml_locations`, `_extract_sbml_from_zip`)
- **Root Cause**: Parses the `master` attribute from `<content>` entries but appends all SBML entries in document order without prioritizing `master="true"`, selecting `manifest_locations[0]`.
- **Observed vs Expected**: In an archive listing `sub.xml (master="false")` before `main.xml (master="true")`, selects `sub.xml` instead of `main.xml`.
- **Impact**: Multi-file COMBINE/OMEX archives silently import the wrong SBML model when a dependency precedes the master model.

---

## Domain 7 (`ATOM-LOWER`): Atomizer BNGL Writer, Events, Delays, Fast Reactions & `sbml.py`

### [ATOM-LOWER-1] SBML species/parameters named `T` or `t` are silently hijacked as simulation `time` in native event lowering
- **Severity**: Critical
- **Verification**: `[VERIFIED DYNAMICALLY]`
- **Location**: `python/bionetgen/atomizer/modern/events.py:3144-3146` (`_native_continuous_expression`), plus 15 additional sites (`3297`, `3435`, `3504`, `3541`, `3590`, `3634`, `3638`, `3654`, `3658`, `3981`, `4603`, `4789`, `5006`, `5040`, `5055`)
- **Root Cause**: Checks `if node.id.lower() in {"time", "t"}:` before consulting `context.resolve_native_state(node.id)` or `context.is_compile_time_constant(node.id)`. In SBML, `T` and `t` are legal user species/parameter IDs, never simulation time.
- **Reproducer**:
```bash
PYTHONPATH=python:build/cpp python3 - <<'EOF'
import tempfile, os, libsbml, roadrunner, bionetgen
doc = libsbml.SBMLDocument(3, 2); m = doc.createModel()
c = m.createCompartment(); c.setId("C"); c.setSize(1.0); c.setConstant(True); c.setSpatialDimensions(3)
for sid, val in (("T", 100.0), ("D", 0.0), ("S1", 0.0)):
    s = m.createSpecies(); s.setId(sid); s.setCompartment("C"); s.setInitialConcentration(val)
    s.setHasOnlySubstanceUnits(False); s.setBoundaryCondition(False); s.setConstant(False)
r = m.createReaction(); r.setId("r1"); r.setReversible(False)
r.createReactant().setSpecies("T"); r.getReactant(0).setStoichiometry(1); r.getReactant(0).setConstant(True)
r.createProduct().setSpecies("D"); r.getProduct(0).setStoichiometry(1); r.getProduct(0).setConstant(True)
r.createKineticLaw().setMath(libsbml.parseL3Formula("0.5 * T"))
ev = m.createEvent(); ev.setId("e1"); ev.setUseValuesFromTriggerTime(True)
tr = ev.createTrigger(); tr.setInitialValue(True); tr.setPersistent(True); tr.setMath(libsbml.parseL3Formula("time >= 2"))
ev.createEventAssignment().setVariable("S1"); ev.getEventAssignment(0).setMath(libsbml.parseL3Formula("T + 1"))
with tempfile.NamedTemporaryFile("w", suffix=".xml", delete=False) as f:
    f.write(libsbml.writeSBMLToString(doc)); path = f.name
try:
    rr_end = roadrunner.RoadRunner(path).simulate(0, 5, 51, selections=["time", "[S1]"])[-1, 1]
    bng_end = bionetgen.from_sbml(path, t_end=5, n_steps=50).simulate(method="ode", t_end=5, n_steps=50).observables["S1_amt"][-1]
    print(f"BNG3={bng_end:.6g} vs RR={rr_end:.6g}")
finally:
    os.unlink(path)
EOF
```
- **Observed vs Expected**: Observed: `assignment: S1_amt = time + 1` -> `S1(5) = 3.0` (and `trigger: 2 * T <= 80` -> `0.0`). Expected: RoadRunner `37.7879` (and `10.0`).
- **Impact**: Silent catastrophic corruption of event triggers and assignments in any SBML model with species/parameter `T` or `t`.

### [ATOM-LOWER-2] Double negation in `_native_value_expression` / `_native_term_expression` turns subtraction into addition in event assignments
- **Severity**: Critical
- **Verification**: `[VERIFIED DYNAMICALLY]`
- **Location**: `python/bionetgen/atomizer/modern/events.py:4525, 4583-4584, 4593, 4698-4706` (`_native_term_expression`, `_native_value_expression`)
- **Root Cause**: `_native_term_expression` already applies `sign == -1` to the returned term, and `_native_value_expression` negates it a second time (`" - " + term` / `f"-({term})"`).
- **Reproducer**: SBML `distrib` event assignment `10 - normal(3, 1e-6)` and `normal(10, 1e-6) - 5`.
- **Observed vs Expected**: Observed: emits `10 - -(distrib_normal(3, 1e-6))` -> `13.0` (expected `7.0`) and `distrib_normal(10, 1e-6) - -5` -> `15.0` (expected `5.0`).
- **Impact**: Silently flips subtraction to addition on any term routed through `_native_term_expression`.

### [ATOM-LOWER-3] `_native_term_expression` omits `target.volume_observable` scaling on constant terms in dynamic compartments
- **Severity**: Critical
- **Verification**: `[VERIFIED DYNAMICALLY]`
- **Location**: `python/bionetgen/atomizer/modern/events.py:4523-4532` (`_native_term_expression`)
- **Root Cause**: Folded numeric constant terms in `_native_term_expression` return `_format_number(value)` without multiplying by `target.volume_observable` (unlike `distrib_*`, `time`, and symbol terms in the same function).
- **Reproducer**: Dynamic compartment `C(0)=2, dC/dt=0.5`, concentration species `S1`, event at `t=2` assigning `10 + normal(1, 1e-6)`.
- **Observed vs Expected**: Observed: emits `10 + (distrib_normal(1, 1e-6)) * C_amt` -> `S1_amt = 13.0, [S1](4) = 3.25`. Expected: `S1_amt = 33.0, [S1](4) = 8.25`.
- **Impact**: Silent unit-mixing error on additive `distrib` event assignments in dynamic compartments.

### [ATOM-LOWER-4] Delayed `useValuesFromTriggerTime="true"` event assigning both compartment size and species concentration uses post-event volume, violating SBML Test Suite 01779
- **Severity**: High
- **Verification**: `[VERIFIED DYNAMICALLY]`
- **Location**: `python/bionetgen/atomizer/modern/events.py:5360-5399` (`_lower_native_event`, `needs_exec_volume_scale`)
- **Root Cause**: In `needs_exec_volume_scale`, lines 5372 and 5394–5399 substitute `assigned_comp_snap.get(target.volume_observable, ...)` (the event's newly assigned compartment value `4`) instead of pre-event `C_amt` (`2`), contradicting SBML Test Suite 01779, RoadRunner, and BNG3's own `delay=None` and `uvtt=False` paths.
- **Observed vs Expected**: Observed (`delay=1.0, uvtt=True`, `C: 2 -> 4`, `S1 = 3`): `S1_amt = 12.0, [S1] = 3.0`. Expected (RoadRunner & BNG3 non-delayed/`uvtt=False`): `S1_amt = 6.0, [S1] = 1.5` (2× error).
- **Impact**: Silent 2× concentration/amount error on delayed `uvtt=true` events simultaneously resizing a compartment and assigning a species in it.

### [ATOM-LOWER-5] `_pure_time_trigger_crossings` drops falling edges and skips `persistent="false"` cancellation whenever an event has a dynamic delay
- **Severity**: High
- **Verification**: `[VERIFIED DYNAMICALLY]`
- **Location**: `python/bionetgen/atomizer/modern/events.py:5112-5128, 5172-5213` (`_pure_time_trigger_crossings`, `_lower_native_event`)
- **Root Cause**: Replaces finite window `(time >= 1) && (time <= 2)` with monotone `time >= 1` (dropping the falling edge at `t=2`). When `event.delay` is state-dependent (`0.5 * S1`), `delay_seconds` remains `0.0`, skipping the `persistent="false"` filter at line 5112; at runtime `time >= 1` never turns false so cancellation never happens.
- **Observed vs Expected**: Observed: BNG3 fires at `t=2.95` giving `S2(5) = 99.0`. Expected (RoadRunner): cancelled at `t=2.0`, `S2(5) = 0.0`.
- **Impact**: Violates SBML `persistent="false"` semantics for non-monotone pure-time triggers paired with dynamic delays.

### [ATOM-LOWER-6] Import-time horizon baking (`t_end=10` default in `from_sbml`) silently corrupts `delay(x, tau)` (`tau >= 10`) and drops periodic pure-time event crossings when simulating beyond `t = 10`
- **Severity**: Critical
- **Verification**: `[VERIFIED DYNAMICALLY]`
- **Location**: `python/bionetgen/sbml.py:82`, `python/bionetgen/atomizer/modern/writer.py:4523, 5177-5200, 10754`, `python/bionetgen/atomizer/modern/events.py:5074-5128, 5208`
- **Root Cause**: `from_sbml(path)` defaults to `t_end=10`. `_lower_bounded_event_state_delays` permanently folds `delay(x, tau >= 10)` to literal `x(0)`, and `_pure_time_trigger_crossings` truncates periodic trigger crossings at `t = 10`, with no guard when the user later runs `model.simulate(t_end=20)`.
- **Observed vs Expected**: `delay(S1, 12)` simulated to `t=20`: Observed `20.0` vs exact `52.3039` (>60% error). Periodic `sin(time) >= 0.5` simulated to `t=20`: Observed `2` firings vs RoadRunner `4`.
- **Impact**: Standard `from_sbml(path).simulate(t_end=T)` silently corrupts delayed and periodic-event models whenever `T > 10`.

### [ATOM-LOWER-7] `_lower_bounded_event_state_delays` discards time-dependent `initialAssignment` pre-simulation history (`t <= 0`) required by SBML L3V2 Core §3.4.8
- **Severity**: High
- **Verification**: `[VERIFIED DYNAMICALLY]`
- **Location**: `python/bionetgen/atomizer/modern/writer.py:4546-4560, 5179-5200, 5283-5301` (`_lower_bounded_event_state_delays`)
- **Root Cause**: For `duration >= t_end`, `fold_bounded_delays` substitutes `time -> 0` instead of evaluating pre-simulation history at `t - tau`. Additionally, lines 5283–5301 unconditionally overwrite non-species `initialAssignment`s containing `time` with their `t = 0` constant even when `delay` calls were not folded (`lowered == 0`).
- **Observed vs Expected**: With `IA(p) = time + 5`: `delay(p, 12) + 20` gives `250.0` vs exact `180.0`; `delay(p + S1, 2) + 10` gives `164.2554` vs exact `162.2554`.
- **Impact**: Violates SBML L3V2 Core §3.4.8 pre-simulation delay history semantics.

### [ATOM-LOWER-8] Synthetic `<id>_amt` observable collisions silently hijack SBML parameters, rate-rule parameters, and event target species
- **Severity**: Critical
- **Verification**: `[VERIFIED DYNAMICALLY]`
- **Location**: `python/bionetgen/atomizer/modern/writer.py:4308-4332, 6755-6760, 11293, 11614-11619`
- **Root Cause**:
  1. Species `S1` + parameter `S1_amt`: `write_observables` emits `Species S1_amt` colliding with parameter `S1_amt`, turning `0.5 * S1` into `S1^2` (`0.1923` vs RR `0.4104`).
  2. Rate-ruled parameter `p` + parameter `p_amt`: `generate_bngl` unconditionally emits `Species p_amt`, turning `dp/dt = -p_amt * p` into `-p^2` (`0.1923` vs RR `1.8394`).
  3. Two species `S1` and `S1_amt` + event targeting `S1`: `write_observables` skips synthetic `S1_amt` for `S1`, but `resolve_native_state("S1")` still hardcodes `f"{base}_amt"` (`"S1_amt"`), causing events targeting `S1` to overwrite species `S1_amt` instead (`S1=5, S1_amt=99` vs RR `S1=99, S1_amt=2`).
- **Impact**: Silent trajectory corruption and wrong-species event mutation whenever `<X>` coexists with `<X>_amt`.

### [ATOM-LOWER-9] Multiple silent semantic bugs in `fast_reactions.py` QSSA lowering (autocatalytic zero-rate, ignored `model.conversionFactor`, ignored slow-reaction `variable_stoichiometry`, unstable sign, and dangling `reaction.id`)
- **Severity**: High
- **Verification**: `[VERIFIED DYNAMICALLY]`
- **Location**: `python/bionetgen/atomizer/modern/fast_reactions.py:1435-1459, 1564-1861` (`_reduce_to_completion`, `_reduce_to_balance`, `_slow_invariant_expression`)
- **Root Cause**:
  1. `_reduce_to_completion` transfers all `R` to `P` for autocatalytic `k * R * P` even when `P(0) == 0` (exact fixed point: BNG3 `[0, 10]` vs StiffRR `[10, 0]`).
  2. `_reduce_to_balance` ignores `model.conversionFactor`, violating mass conservation (BNG3 total mass `4.696` vs exact `3.0`).
  3. `_slow_invariant_expression` ignores `variable_stoichiometry` on slow reactions, freezing event-varying stoichiometry at `t=0` (BNG3 `[1.433, 2.866, 1.701]` vs StiffRR `[0.841, 1.681, 1.417]`).
  4. `_reduce_to_balance` projects onto unstable/repelling equilibria (`A -> B` with rate `B - 2*A`) instead of refusing.
  5. `_reduce_to_balance` deletes fast reactions referenced by `reaction.id`, causing `simulate()` to crash with `unresolved expression symbol`.
- **Impact**: Silent violation of mass conservation and wrong trajectories on SBML fast reactions.

### [ATOM-LOWER-10] `_substitute_formal_arguments` rewrites MathML builtin function callees when a `<functionDefinition>` formal parameter shares their name
- **Severity**: Medium
- **Verification**: `[VERIFIED DYNAMICALLY]`
- **Location**: `python/bionetgen/atomizer/modern/writer.py:905-907, 956-982` (`_formal_pattern`, `_substitute_formal_arguments`)
- **Root Cause**: `_formal_pattern` matches whole words without negative lookahead `(?!\s*\()`, rewriting both formal parameter `exp` and builtin call `exp(x)` in `lambda(exp, x, exp * exp(x))` into invalid `(0.1) * (0.1)((0.2 * _c_S1()))`.
- **Observed vs Expected**: Observed: `ParseError: BNGL syntax errors in <string>: 4 error(s)`. Expected: matches RoadRunner (`S1(2) = 1.25069`).
- **Impact**: Valid SBML `<functionDefinition>`s with formal arguments named `exp`, `log`, `sin`, `max`, `min`, etc. fail import.

### [ATOM-LOWER-11] `from_sbml` (native events) and `sbml_to_bngl` (scheduled actions) contradict each other by 33% on rate-ruled concentration species across a discrete compartment volume event
- **Severity**: High
- **Verification**: `[VERIFIED DYNAMICALLY]`
- **Location**: `python/bionetgen/atomizer/modern/writer.py:13571-13669` (`resolve_compartment_volume_rescales`) vs `python/bionetgen/atomizer/modern/events.py:5432-5486` (`_lower_native_event`)
- **Root Cause**: When a concentration species `S1` (`hasOnlySubstanceUnits="false"`) has a `<rateRule>` (`d[S1]/dt = 1`) and an event jumps `C: 2 -> 4` at `t=2`, `sbml_to_bngl` injects `setConcentration` rescaling (`S1_amt(5) = 24.0, [S1](5) = 6.0`), whereas `from_sbml` (and RoadRunner) keeps `S1_amt` continuous across the jump (`S1_amt(5) = 18.0, [S1](5) = 4.5`).
- **Observed vs Expected**: Two BNG3 entrypoints for the exact same SBML model disagree by 33%, with `sbml_to_bngl` diverging from RoadRunner.
- **Impact**: Inconsistent scientific results depending on which BNG3 SBML API entrypoint is used.

---

## Domain 8 (`PY`): Python API, BNGIR, JAX ODE/SSA, Scan/Sensitivity, CLI & Compat

### [PY-1] Unit-declared seed species with compound expressions silently lose unit/compartment conversion scales and have zero gradient wrt compartment volume in JAX ODE
- **Severity**: Critical
- **Verification**: `[VERIFIED DYNAMICALLY]`
- **Location**: `python/bionetgen/jax_ode.py:125-165, 246-282` (`_eval_snapshot_expr_f64`, `_extract_ode_data`)
- **Root Cause**: `_eval_snapshot_expr_f64` checks symbolic op strings `"+"`, `"-"`, `"*"`, `"/"`, `"^"`, whereas `_cpp._compiled_snapshot` emits `"plus"`, `"negate"`, `"add"`, `"subtract"`, `"multiply"`, `"divide"`, `"power"`. `_extract_ode_data` wraps `_eval_snapshot_expr_f64` in `except Exception: raw_val = 0.0`, silently swallowing `ValueError: unsupported binary op 'multiply'` and leaving `seed_unit_scales[si] = 1.0` and `seed_volume_compartments[si] = ""`. Passing `parameters={...}` then omits the `NPQ * V` scale (2000×–1.2e24× error) and yields `0.0` gradient wrt volume.
- **Reproducer**:
```python
import jax, bionetgen
from bionetgen import _bionetgen_cpp as cpp
from bionetgen.jax_ode import simulate_jax_ode
jax.config.update("jax_enable_x64", True)

m = bionetgen.BioNetGenModel(cpp.parse_string('setOption("NumberPerQuantityUnit", 1000.0)\nbegin model\nbegin units\n  substanceUnits = molecule\n  volumeUnits = L\n  timeUnits = s\nend units\nbegin parameters\n  V1 2.0 [L]\n  k 1.0 [1/s]\n  A0 1.0 [M]\nend parameters\nbegin compartments\n  c1 3 V1\nend compartments\nbegin molecule types\n  A()\n  B()\nend molecule types\nbegin seed species\n  @c1:A() 2*A0 [M]\nend seed species\nbegin reaction rules\n  R1: @c1:A() -> @c1:B() k\nend reaction rules\nend model'))
print("base:", simulate_jax_ode(m, t_end=1.0, n_steps=50)["concentrations"][0],
      "override:", simulate_jax_ode(m, t_end=1.0, n_steps=50, parameters={"A0": 1.0, "V1": 2.0})["concentrations"][0])
print("grad(V1):", float(jax.grad(lambda v1: simulate_jax_ode(m, t_end=1.0, n_steps=50, parameters={"V1": v1}, return_jax=True)["concentrations"][-1, 0])(2.0)))
```
- **Observed vs Expected**: Observed: `override t=0: [2., 0.]` (vs base `[4000., 0.]`, 2000× off) and `grad(V1) = 0.0`. Expected: `[4000., 0.]` and `grad(V1) = 735.7589`.
- **Impact**: Silent catastrophic scale corruption and zero volume gradients in differentiable JAX ODE simulation for unit-aware models with compound seed expressions.

### [PY-2] `MM` rate law in JAX ODE halts prematurely at `Km == 0` and produces `NaN` gradients under `jax.grad`
- **Severity**: High
- **Verification**: `[VERIFIED DYNAMICALLY]`
- **Location**: `python/bionetgen/jax_ode.py:491-518` (`_eval_expr`)
- **Root Cause**: Both 2-arg and 4-arg tight-binding `MM` implementations compute `S = jnp.where(b >= 0.0, 0.5*(b+q), 2.0*St*Km/(q-b))` and `(kcat*Et*S)/(Km+S)` guarded by `Km + S != 0.0`. At `Km == 0`: (1) for `St < Et`, `S = 0` triggers the `0.0` guard instead of exact tight-binding rate `kcat * St`, halting substrate consumption at `S = Et`; (2) for `St >= Et`, the unselected branch `2*St*Km/(q-b)` evaluates `0/0 = NaN`, poisoning `jax.grad` with `NaN` via `jnp.where` reverse-mode AD.
- **Reproducer**: Run `simulate_jax_ode` and `jax.grad(..., parameters={"kcat": kc})` on `S() + E() -> P() + E() MM(kcat, Km)` with `Km=0.0, S0=5.0, E0=2.0, kcat=2.0` (`JAX_PLATFORMS=cpu`).
- **Observed vs Expected**: Observed: `jax final S(1) = 2.0` vs C++ `1.21306`, and `grad(kcat) = nan`. Expected: `1.21306` and finite `grad(kcat) = -1.2134`.
- **Impact**: Wrong trajectories and `NaN` gradients whenever `Km` hits `0` (tight-binding limit or box-constrained optimization).

### [PY-3] `BioNetGenModel` seed-species editing methods fail on compartmentalized constant (`$`) seeds and suffix-compartment (`B()@c`) seeds
- **Severity**: High
- **Verification**: `[VERIFIED DYNAMICALLY]`
- **Location**: `python/bionetgen/model.py:705-719, 1216, 1224, 1244` (`_split_seed_line`, `remove_seed_species`, `set_seed_species_amount`, `move_species_to_compartment`)
- **Root Cause**: `_cpp.io.write_bngl_string` emits `@c1:$A() 10` and `@c1:B()@c1 20`, but `_split_seed_line` checks `startswith("$")` only before stripping `@comp:` and never strips trailing `@comp`, yielding `"$A()"` / `"B()@c1"`. Even a seed just added via `m.add_seed_species("A()", 10, compartment="c1", constant=True)` cannot be edited, removed, or moved.
- **Observed vs Expected**: Observed: raises `ValueError: no seed species 'A()' in compartment 'c1'`. Expected: locates and updates/removes/moves the seed cleanly while preserving `$`.
- **Impact**: Breaks programmatic topology editing for all compartmentalized boundary (`$`) and suffix-compartment seed species.

### [PY-4] `BondsXML.resolve_xml` corrupts multi-bond components into invalid BNGL syntax (`A(b!1![2])`)
- **Severity**: High
- **Verification**: `[VERIFIED DYNAMICALLY]`
- **Location**: `python/bionetgen/modelapi/xmlparsers.py:136-143` (`BondsXML.resolve_xml`)
- **Root Cause**: Line 139 appends a nested 1-element list `[ibond + 1]` instead of `ibond + 1` to `self.bonds_dict[bond_partner_1]`, serializing `A(b!1!2)` as unparseable `A(b!1![2])`.
- **Observed vs Expected**: Observed: `str(bionetgen.bngmodel(path))` emits `A(b!1![2]).B(a!1).B(a!2)` and fails re-parsing (`ParseError: no viable alternative at input '!['`). Expected: `A(b!1!2).B(a!1).B(a!2)`.
- **Impact**: Corrupts any multivalent multi-bonded model loaded through `bionetgen.bngmodel`.

### [PY-5] `BioNetGenModel.reactions` / `to_crn()` reports wrong `CRNRateLaw.factor` (2× off) for `TotalRate` homodimer reactions
- **Severity**: High
- **Verification**: `[VERIFIED DYNAMICALLY]`
- **Location**: `python/bionetgen/model.py:372-380` (`BioNetGenModel.reactions`)
- **Root Cause**: Computes `CRNRateLaw.factor` from raw `network.reaction_factors[index]` (`0.5` for `A + A -> B`) instead of `flat["effective_stat_factors"]` (`1.0` under `TotalRate`).
- **Observed vs Expected**: Observed: `CRNRateLaw.factor = 0.5` while `effective_stat_factors = [1.0]` and ODE executes `1.0 * k * A^2`. Expected: `1.0`.
- **Impact**: Downstream CRN API consumers (`DECISIONS.md` item 9 / `crnt-lean`) receive rate factors off by $m!$ for `TotalRate` homo-multimers.

### [PY-6] `ScanResult2D._repr_html_()` renders SVG heatmaps vertically inverted relative to their y-axis ticks
- **Severity**: High
- **Verification**: `[VERIFIED DYNAMICALLY]`
- **Location**: `python/bionetgen/display.py:181-186, 215-233` (`_heatmap_svg`)
- **Root Cause**: `y_map` places `values1[0]` (`y_min`) at the bottom and `values1[-1]` (`y_max`) at the top, but the cell loop draws `row_index = 0` at `margin_top` (top) and `row_index = rows - 1` at the bottom.
- **Observed vs Expected**: Observed: `y-tick '100'` at top sits next to `Atot ≈ 10` cells, and `y-tick '10'` at bottom sits next to `Atot ≈ 100` cells. Expected: `y_pos = margin_top + (rows - 1 - row_index) * cell_height` (matching `plot_heatmap`'s `origin="lower"`).
- **Impact**: Every 2D parameter scan rendered in Jupyter notebooks displays an inverted y-axis dependence.

### [PY-7] `bionetgen.run()` and `bionetgen run --input` reject `"nfcore"` and `"nfnext"` despite `model.simulate()` and CLI `--method` advertising them
- **Severity**: Medium
- **Verification**: `[VERIFIED DYNAMICALLY]`
- **Location**: `python/bionetgen/__init__.py:27, 167-174`, `python/bionetgen/compat/runner.py:358-367`, `python/bionetgen/cli.py:88-96, 194-212`
- **Root Cause**: `_MODERN_METHODS` in `__init__.py` and `compat/runner.py` omits `"nfcore"` and `"nfnext"`, rejecting values accepted by Click's `--method` Choice and `BioNetGenModel.simulate`.
- **Observed vs Expected**: Observed: `ValueError: unsupported simulation method 'nfcore'` / CLI exit 1. Expected: dispatches cleanly to `model.simulate(method=...)`.
- **Impact**: Users cannot select `nfcore` or `nfnext` via `bionetgen.run()` or `bionetgen run --input`.

### [PY-8] `RuleBlock.consolidate_rules` fails to recombine reversible (`<->`) rules from BNG3's XML exporter due to `_reverse_` vs `_reverse__` prefix mismatch
- **Severity**: Medium
- **Verification**: `[VERIFIED DYNAMICALLY]`
- **Location**: `python/bionetgen/modelapi/blocks.py:598-625` (`RuleBlock.consolidate_rules`)
- **Root Cause**: BNG3's C++ XML writer names reverse rules `_reverse__<name>` (two underscores), whereas `consolidate_rules` strips single-underscore `_reverse_`, looking up `"_R1"` instead of `"R1"`.
- **Observed vs Expected**: Observed: `rule keys: ['R1', '_reverse__R1']` with `bidirectional=False`. Expected: consolidated single bidirectional rule `R1: A() <-> B() kf,kr`.
- **Impact**: Breaks `bngmodel` round-tripping and bidirectional rule inspection for every `<->` rule.

### [PY-9] `.net` parser truncates spaced parameter/rate expressions, and attribute-style parameter assignment crashes `Network` serialization
- **Severity**: Medium
- **Verification**: `[VERIFIED DYNAMICALLY]`
- **Location**: `python/bionetgen/network/networkparser.py:52-55, 90-94`, `python/bionetgen/network/blocks.py:62-77`
- **Root Cause**: `parse_network` splits on whitespace without `maxsplit`, truncating `2 * k1` to `'2'` and `Sat(k1, k2)` to `'Sat(k1,'`. `NetworkBlock.__setattr__` replaces `self.items[name]` with a bare `float`, causing `str(net)` to raise `AttributeError: 'float' object has no attribute 'print_line'`.
- **Impact**: Corrupts `.net` models with spaced expressions and crashes when editing parameters on `Network` objects.

### [PY-10] `modelapi` state-corruption and broken structural equality (`bngmodel.active_blocks`, `Rule` shared default `RuleMod`, `Pattern`/`Component.__eq__`)
- **Severity**: Medium
- **Verification**: `[VERIFIED DYNAMICALLY]`
- **Location**: `python/bionetgen/modelapi/model.py:217-220`, `python/bionetgen/modelapi/structs.py:394`, `python/bionetgen/modelapi/pattern.py:299-320, 455-463, 633-655`
- **Root Cause**:
  1. `bngmodel.__str__` compares display names (`"reaction rules"`) against attribute keys (`"rules"`), duplicating entries in `active_blocks` on every `str(bm)` call.
  2. `Rule.__init__` uses mutable default `rule_mod=RuleMod()`, sharing modifier mutations across all rules constructed without an explicit `rule_mod`.
  3. `Component.__eq__` compares only list lengths (not state names or bond values) and `Pattern.__eq__` ignores molecule multiplicities and bond connectivity (`Component(s~U~P) == Component(s~X~Y)` and `Pattern(A.A.B) == Pattern(A.B.B)` both return `True`).
- **Impact**: Silent cross-rule modifier leakage, false-positive structural equality, and unbounded `active_blocks` growth.

---

## Summary of Audited & Cleared Subsystems (Verified Not Bugs)
To prevent redundant follow-up audits, the following areas were dynamically probed and verified clean:
- **Parser/AST/Core**: forward parameter refs & cycle detection; function argument shadowing & `time` vs `t`; duplicate function rejection; `Species`/`Molecules` homodimers, self-loops, multibonds; Nauty canonicalization up to `n=80`; `TFUN` linear/step interpolation; `UnitSystem` dimensional algebra.
- **Compiler/Energy**: repeated identical components `A(b,b)` symmetry factors; `drivenArrheniusRate` detailed balance with `driven_by` & compartments; `Sat`/`MM`/`Hill` with observables & compartments; `_pi`/`_e`/`_Na` constants; bidirectional ring-closing & bond-swapping rewrites.
- **C++ Engines/Actions**: `setParameter` dependent propagation; `setVolume` updates; ODE/CPU-SSA/Metal-SSA/PSA/PLA homodimer & unsorted trimolecular parity; dynamic `delay(x, tau)` negative-tau fail-closed; `NonConsuming` negative-stoich rejection; `BatchRunner` async-signal-safe `fork()`.
- **IO/Bindings**: `SbmlWriter` `TotalRate`/`$A`/homodimers/2D-3D/`Sat`/`MM`/`Hill`/dynamic compartments vs `roadrunner`; `NetWriter` -> `readFile` round-trip for `$A`/dynamic compartments/local functions; `XmlWriter` XML escaping & `MoveConnected`; `bind_engine` GIL release/acquire & input validation.
- **NFsim/NFnext**: `DeleteMolecules`, `exclude_reactants`/`include_reactants`, `{MatchOnce}`, time-dependent inhomogeneous hazards in NFsim, `arrDeltaGCache` per-step clearing, `GenericGraphState` bidirectional bond invariants, `FunctionVM` short-circuit `if(...)`.
- **Atomizer Parser/Lowering**: COMBINE zip-slip/zip-bomb protection (`archive.py`); MathML builtins (`arccot`, `log`, `quotient`, `rem`, `factorial`, `implies`, n-ary ops); SBML `comp` `replacedElement` with conversion factors; standard `initialValue=false`, `persistent=false` (constant delay), `xor`/disjunctive triggers, priority tie-breaking, and standard QSSA linear/bimolecular/homodimer/coupled-chain fast reactions vs `roadrunner`.
- **Python API/JAX/BNGIR**: JAX ODE mass-action/homodimer/compartments/`TotalRate`/`Sat`/`Hill`/`t_start != 0`/rate+assignment rules & gradients; JAX SSA core propensities & fail-closed functional/delay rejection; `parameter_scan` serial vs `parallel=2` isolation; BNGIR v0.1/v0.2 round-trips & `semantic_equal`.

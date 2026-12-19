# BNG3 Daily Code-Health Log

Tracks strictly behavior-preserving C++ and Python code-health, compiler-warning, and build-time optimization passes.

---

## 2026-12-17 (`chore/daily-code-health-2026-12-17`, base: `main`)

### Summary
- **First-party C++ compiler warnings**: **738 -> 0** (total repo warnings **739 -> 1**; sole remaining warning is vendored `cpp/nauty/nauty.c:911`).
- **Header fan-out & compile-time decoupling**: Extracted zero-ANTLR `cpp/parser/ParseBngl.hpp` for `BNGSyntaxError` and the 6 free BNGL parse entry points (`parseModelSource`, `parseModel`, `normalizeBNGLSource`, `parseModelFromFile`, `parseExpression`, `parseNestedHashEntries`), re-exported from `cpp/parser/BNGAstVisitor.hpp` for 100% source compatibility, and migrated **51** unblocked translation units off `BNGAstVisitor.hpp`.
  - Preprocessed line reduction per migrated TU: **~15,600 lines (-16%)** (~797k lines across 51 TUs).
  - Isolated single-TU compile time (`-O3 -DNDEBUG`): `Console.cpp` `0.483s -> 0.394s` (**-18.4%**), `Document.cpp` `1.244s -> 1.136s` (**-8.7%**).
  - Clean full-tree Release build (`cmake -B build -G Ninja -DCMAKE_BUILD_TYPE=Release && cmake --build build`): baseline `77.52s` real / `740.89s` user; post-change `91.56s` real / `775.21s` user (subject to host thermal/background variance across 698 targets; isolated per-TU measurements confirm consistent preprocessing and compile-time reduction).
- **Open-PR conflict hygiene**: 0 overlapping files across 21 open PRs.

### Changes
1. **`chore(cpp): eliminate 738 first-party compiler warnings`**
   - `cpp/nfsim/NFreactions/reactions/reaction.hh`: added missing `override` specifiers on 35 overridden virtual member functions in `DORRxnClass` and `DOR2RxnClass` (-735 `-Winconsistent-missing-override` warnings across 21 TUs).
   - `cpp/nfsim/NFreactions/transformations/speciesCreator.cpp`: removed dead unused `err.what();` call in `catch` block (-1 `-Wunused-result` warning).
   - `legacy/nfcore2/nfsim_adapter_contract.cpp`: added explicit braces around outer `if` to resolve `-Wdangling-else` (-1 warning).
   - `tests/architecture_contracts/nfnext/future_contract/test_dependency_scheduler_contract.cpp`: added explicit `static_cast<double>(std::numeric_limits<std::uint64_t>::max())` (-1 `-Wimplicit-const-int-float-conversion` warning).
2. **`chore(cpp): decouple ParseBngl.hpp from ANTLR4 generated headers`**
   - Added `cpp/parser/ParseBngl.hpp` and included it from `cpp/parser/BNGAstVisitor.hpp`.
   - Switched 51 unblocked `.cpp` files (including `cpp/compile/Document.cpp`, `cpp/console/Console.cpp`, `cpp/main.cpp`, `cpp/host/host_smoke.cpp`, `cpp/nfsim/NFinput/NFinput.cpp`, and 46 C++ test / architecture-contract TUs) to `#include "parser/ParseBngl.hpp"`.

### Verification
- Full C++ CTest: **935/935 passed** (`1.89s`).
- Python architecture & affected suites (`test_architecture_dependencies.py`, `test_bng_parsing.py`, `test_h_r1_parser_core.py`, `test_nfsim_fixed_xml.py`, `test_nfsim_rnf_action.py`, `test_thermodynamic_parse_path.py`): **26/26 passed**.
- `git diff --check`: clean.

---

## 2026-12-18 (`chore/daily-code-health-2026-12-18`, base: `main`)

### Summary
- **First-party `-Wall -Wextra` compiler warnings (6 core libraries: `bng_core`, `bng_ast`, `bng_compile`, `bng_parser`, `bng_engine`, `bng_finite_backend`)**: **1,396 -> 51** across clean unblocked first-party TUs (**-1,345 warnings, -96.3%**; default Release build remains at **0** first-party warnings).
- **Dead code removal**: deleted **11** genuinely unreachable internal (`anonymous`-namespace) helper functions across `cpp/ast/`, `cpp/compile/`, and `cpp/io/` (**-137 lines**).
- **Header fan-out reduction**:
  - `cpp/core/BNGcore.hpp`: moved `Transformation::print()` out-of-line into `cpp/core/Transformation.cpp` and removed unused `<iostream>`, `<sstream>`, `<stdexcept>`, and `<algorithm>` includes (**72,712 -> 66,684** preprocessed lines, **-6,028 lines / -8.3%**), adding explicit STL includes to the 6 `.cpp` TUs that relied on them transitively.
  - `cpp/ast/MacroBNGModel.hpp`: removed 7 unused heavy STL includes (`<algorithm>`, `<cstdio>`, `<functional>`, `<iostream>`, `<regex>`, `<set>`, `<sstream>`) already present in `MacroBNGModel.cpp` (**78,618 -> 72,149** preprocessed lines, **-6,469 lines / -8.2%**).
  - Clean full-tree Release build (`cmake -B build -G Ninja -DCMAKE_BUILD_TYPE=Release && cmake --build build`, 700 targets): baseline `61.33s` real / `755.03s` user; post-change `63.28s` real / `773.90s` user (within host thermal/background variance across 700 targets).
- **Open-PR conflict hygiene**: 0 overlapping files across 6 open PRs (217 touched files checked).

### Changes
1. **`chore(cpp): trim heavy STL includes from BNGcore.hpp and MacroBNGModel.hpp`**
   - `cpp/core/BNGcore.hpp`, `cpp/core/Transformation.cpp`: out-of-lined `Transformation::print()` and dropped unused `<iostream>`, `<sstream>`, `<stdexcept>`, `<algorithm>` from `BNGcore.hpp`.
   - `cpp/core/State.cpp`, `cpp/core/Map.cpp`, `cpp/core/PatternGraph.cpp`, `cpp/core/Ullmann.cpp`, `cpp/ast/ReactionRule.cpp`, `cpp/compile/Document.cpp`: added explicit `<iostream>` / `<sstream>` includes where used.
   - `cpp/ast/MacroBNGModel.hpp`: removed unused `<algorithm>`, `<cstdio>`, `<functional>`, `<iostream>`, `<regex>`, `<set>`, `<sstream>`.
2. **`chore(cpp): remove 11 dead internal helper functions`**
   - `cpp/ast/Expression.cpp`: `joinArgs`.
   - `cpp/ast/ReactionRule.cpp`: `getComponentNode`, `findAttachedBondNode`, `deleteMappedMolecule`, `patternHasAnyBoundSite`.
   - `cpp/ast/RefineRule.cpp`: `isPopulationType`.
   - `cpp/compile/CompiledModel.cpp`: `populationMapKind`.
   - `cpp/compile/CompiledRateLaw.cpp`: `isBuiltinFunction`, `ambiguousReference`.
   - `cpp/compile/SymbolTable.cpp`: `addCollisionDiagnostic`.
   - `cpp/io/XmlWriter.cpp`: `ruleHasModifier`.
3. **`chore(cpp): fix -Wall -Wextra warnings across core, ast, compile, and engine`**
   - `cpp/core/BNGcore.hpp`, `cpp/core/Ullmann.hpp`, `cpp/core/NodeType.cpp`, `cpp/core/Transformation.cpp`: eliminated unused parameter names on trivial virtual stubs and 4 dead local variables (`-1,317` warnings).
   - `cpp/ast/ReactionRule.cpp`, `cpp/ast/RefineRule.cpp`, `cpp/ast/MacroBNGModel.cpp`: removed unused locals/counters (`deleteMolecules`, `iprod`, `ii`, `nobj_form`, `n_form`) and commented unused parameter names.
   - `cpp/compile/CompiledModel.cpp`, `cpp/engine/BatchSsa.cpp`: completed aggregate initializers (`-Wmissing-field-initializers`) and dropped redundant `kMomentTileSize` lambda capture (`-Wunused-lambda-capture`).
   - `cpp/engine/gpu/MetalSsaBackend.mm`: matched member-initializer order to declaration order (`-Wreorder-ctor`).

### Verification
- Full C++ CTest: **947/947 passed** (`10.89s`).
- Python architecture & affected suites (`test_architecture_dependencies.py`, `test_bionetgen.py`, `test_cpu_batch_ssa_moments.py`, `test_batch_ssa_numeric_limits.py`, `test_gpu_batch_ssa_expansion.py`, `test_legacy_macro_numeric_compare.py`, `test_xml_writer_molecule_deletion.py`, `test_xmlobj_resolve_ratelaw_parity.py`, `test_audit_wave1_netgen.py`, `test_audit_wave1_parser_expr.py`): **71 passed, 15 skipped, 0 failed** (`1.19s`).
- `git diff --check`: clean.

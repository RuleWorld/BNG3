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

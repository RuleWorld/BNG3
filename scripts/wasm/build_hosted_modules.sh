#!/usr/bin/env bash
set -euo pipefail

# Build BNG3 ABI v1 Emscripten/WASM modules (bng3_finite and/or bng3_nf), run Node
# ABI/smoke checks, and emit bng3-wasm-manifest.json.
#
# Environment overrides:
#   OUT_DIR            Build root (default: out/hosted-wasm)
#   DIST_DIR           Artifact bundle output dir (default: ${OUT_DIR}/dist)
#   BUILD_FINITE=1|0       Build bng3_finite if host_finite.cpp exists (default: 1)
#   BUILD_NF=1|0           Build bng3_nf if host_nf.cpp exists (default: 1)
#   BUILD_INTERCHANGE=1|0  Build bng3_interchange if host_interchange.cpp exists (default: 1)
#   CMAKE_EXTRA_ARGS   Additional CMake args (e.g., cached FetchContent dirs)

ROOT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"
OUT_DIR="${OUT_DIR:-${ROOT_DIR}/out/hosted-wasm}"
DIST_DIR="${DIST_DIR:-${OUT_DIR}/dist}"
BUILD_FINITE="${BUILD_FINITE:-1}"
BUILD_NF="${BUILD_NF:-1}"
BUILD_INTERCHANGE="${BUILD_INTERCHANGE:-1}"

EXTRA_ARGS=()
if [[ -n "${CMAKE_EXTRA_ARGS:-}" ]]; then
  # shellcheck disable=SC2206
  EXTRA_ARGS=(${CMAKE_EXTRA_ARGS})
fi

# Auto-use repo-local cached _deps when present and not overridden.
if [[ -z "${FETCHCONTENT_SOURCE_DIR_ANTLR4_RUNTIME:-}" ]] && \
   [[ -d "${ROOT_DIR}/build/_deps/antlr4_runtime-src" ]]; then
  EXTRA_ARGS+=(-DFETCHCONTENT_SOURCE_DIR_ANTLR4_RUNTIME="${ROOT_DIR}/build/_deps/antlr4_runtime-src")
fi
if [[ -z "${FETCHCONTENT_SOURCE_DIR_SUNDIALS:-}" ]] && \
   [[ -d "${ROOT_DIR}/build/_deps/sundials-src" ]]; then
  EXTRA_ARGS+=(-DFETCHCONTENT_SOURCE_DIR_SUNDIALS="${ROOT_DIR}/build/_deps/sundials-src")
fi

COMMON_FLAGS=(
  -G Ninja
  -DCMAKE_BUILD_TYPE=Release
  -DBNG3_BUILD_HOSTED=ON
  -DBUILD_PYTHON_BINDINGS=OFF
  -DBUILD_CLI=OFF
  -DBUILD_TESTS=OFF
  -DBUILD_NFSIM_CLI=OFF
  -DBUILD_BNGSIM_ADAPTER=OFF
  -DBNG3_ENABLE_METAL=OFF
  -DBNG3_ENABLE_CUDA=OFF
  -DNFSIM_ENABLE_LTO=OFF
  -DBNG3_WASM_ENABLE_LTO=${BNG3_WASM_ENABLE_LTO:-ON}
  -DBNG3_WASM_NATIVE_EXCEPTIONS=${BNG3_WASM_NATIVE_EXCEPTIONS:-ON}
  -DBNG3_WASM_OPT_LEVEL=${BNG3_WASM_OPT_LEVEL:--Oz}
)

echo "=== [WASM] Configure Emscripten hosted build ==="
emcc --version | head -n 2
emcmake cmake -S "${ROOT_DIR}" -B "${OUT_DIR}/wasm" "${COMMON_FLAGS[@]}" ${EXTRA_ARGS[@]+"${EXTRA_ARGS[@]}"}

mkdir -p "${DIST_DIR}"
MANIFEST_ARGS=()
SMOKE_ARGS=()

if [[ "${BUILD_FINITE}" == "1" ]] && [[ -f "${ROOT_DIR}/cpp/host/host_finite.cpp" ]]; then
  echo "=== [WASM] Building bng3_finite ==="
  cmake --build "${OUT_DIR}/wasm" --target bng3_finite
  cp "${OUT_DIR}/wasm/cpp/host/bng3_finite.mjs" "${DIST_DIR}/bng3_finite.mjs"
  cp "${OUT_DIR}/wasm/cpp/host/bng3_finite.wasm" "${DIST_DIR}/bng3_finite.wasm"
  MANIFEST_ARGS+=(--finite "${DIST_DIR}/bng3_finite.mjs")
  SMOKE_ARGS+=(--finite "${DIST_DIR}/bng3_finite.mjs")
fi

if [[ "${BUILD_NF}" == "1" ]] && [[ -f "${ROOT_DIR}/cpp/host/host_nf.cpp" ]]; then
  echo "=== [WASM] Building bng3_nf ==="
  cmake --build "${OUT_DIR}/wasm" --target bng3_nf
  cp "${OUT_DIR}/wasm/cpp/host/bng3_nf.mjs" "${DIST_DIR}/bng3_nf.mjs"
  cp "${OUT_DIR}/wasm/cpp/host/bng3_nf.wasm" "${DIST_DIR}/bng3_nf.wasm"
  MANIFEST_ARGS+=(--nf "${DIST_DIR}/bng3_nf.mjs")
  SMOKE_ARGS+=(--nf "${DIST_DIR}/bng3_nf.mjs")
fi

if [[ "${BUILD_INTERCHANGE}" == "1" ]] && [[ -f "${ROOT_DIR}/cpp/host/host_interchange.cpp" ]]; then
  echo "=== [WASM] Building bng3_interchange ==="
  cmake --build "${OUT_DIR}/wasm" --target bng3_interchange
  cp "${OUT_DIR}/wasm/cpp/host/bng3_interchange.mjs" "${DIST_DIR}/bng3_interchange.mjs"
  cp "${OUT_DIR}/wasm/cpp/host/bng3_interchange.wasm" "${DIST_DIR}/bng3_interchange.wasm"
  MANIFEST_ARGS+=(--interchange "${DIST_DIR}/bng3_interchange.mjs")
  SMOKE_ARGS+=(--interchange "${DIST_DIR}/bng3_interchange.mjs")
fi

node "${ROOT_DIR}/scripts/wasm/generate_manifest.mjs" \
  "${MANIFEST_ARGS[@]}" \
  --out "${DIST_DIR}/bng3-wasm-manifest.json"

node "${ROOT_DIR}/scripts/wasm/smoke_node_v1.mjs" \
  "${SMOKE_ARGS[@]}" \
  --manifest "${DIST_DIR}/bng3-wasm-manifest.json"

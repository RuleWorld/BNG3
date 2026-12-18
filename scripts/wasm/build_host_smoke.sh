#!/usr/bin/env bash
set -euo pipefail

# Build and run BNG3 B0 hosted finite smoke on native and Emscripten/Node,
# and emit a link/size/imports/exports receipt JSON.
#
# Environment overrides:
#   OUT_DIR   Build root (default: out/hosted-smoke)
#   SKIP_NATIVE=1  Skip native build/smoke
#   SKIP_WASM=1    Skip Emscripten WASM build/smoke
#   CMAKE_EXTRA_ARGS  Additional CMake args (e.g., cached FetchContent dirs)

ROOT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"
OUT_DIR="${OUT_DIR:-${ROOT_DIR}/out/hosted-smoke}"
EXTRA_ARGS=()
if [[ -n "${CMAKE_EXTRA_ARGS:-}" ]]; then
  # shellcheck disable=SC2206
  EXTRA_ARGS=(${CMAKE_EXTRA_ARGS})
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
)

if [[ "${SKIP_NATIVE:-0}" != "1" ]]; then
  echo "=== [B0] Native hosted smoke ==="
  cmake -S "${ROOT_DIR}" -B "${OUT_DIR}/native" "${COMMON_FLAGS[@]}" ${EXTRA_ARGS[@]+"${EXTRA_ARGS[@]}"}
  cmake --build "${OUT_DIR}/native" --target bng3_host_smoke_native
  "${OUT_DIR}/native/cpp/host/bng3_host_smoke_native"
fi

if [[ "${SKIP_WASM:-0}" != "1" ]]; then
  echo "=== [B0] Emscripten WASM hosted smoke ==="
  emcc --version | head -n 2
  emcmake cmake -S "${ROOT_DIR}" -B "${OUT_DIR}/wasm" "${COMMON_FLAGS[@]}" ${EXTRA_ARGS[@]+"${EXTRA_ARGS[@]}"}
  cmake --build "${OUT_DIR}/wasm" --target bng3_host_wasm
  node "${ROOT_DIR}/scripts/wasm/smoke_node.mjs" \
    "${OUT_DIR}/wasm/cpp/host/bng3_host_wasm.mjs" \
    --receipt "${OUT_DIR}/wasm/host-smoke-receipt.json"
fi

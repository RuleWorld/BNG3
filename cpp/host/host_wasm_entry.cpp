// Shared entry unit for Emscripten WASM module builds (bng3_finite, bng3_nf).
// All exported C ABI symbols live in the module libraries and are retained via
// EXPORTED_FUNCTIONS in cmake/HostedProfile.cmake.
int main() {
    return 0;
}

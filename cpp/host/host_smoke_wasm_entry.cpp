// Empty entry unit for Emscripten WASM module build; all exported C ABI symbols
// live in bng3_host_smoke_lib (host_smoke.cpp) and are retained via
// EXPORTED_FUNCTIONS in cmake/HostedProfile.cmake.
int main() {
    return 0;
}

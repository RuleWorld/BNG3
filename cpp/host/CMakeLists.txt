# cpp/host/CMakeLists.txt — B0 hosted finite smoke (native + Emscripten/WASM)

add_library(bng3_host_smoke_lib STATIC
    host_smoke.cpp
)
target_include_directories(bng3_host_smoke_lib PUBLIC
    ${CMAKE_CURRENT_SOURCE_DIR}
    ${CMAKE_SOURCE_DIR}/cpp
)
target_link_libraries(bng3_host_smoke_lib PUBLIC
    bng_hosted_core
)
target_compile_definitions(bng3_host_smoke_lib PRIVATE
    BNG3_VERSION_STRING="${BNG3_VERSION_STRING}"
)

if(EMSCRIPTEN)
    add_executable(bng3_host_wasm
        host_smoke_wasm_entry.cpp
    )
    target_link_libraries(bng3_host_wasm PRIVATE
        bng3_host_smoke_lib
    )
    bng3_configure_wasm_executable(bng3_host_wasm)
else()
    add_executable(bng3_host_smoke_native
        host_smoke_main.cpp
    )
    target_link_libraries(bng3_host_smoke_native PRIVATE
        bng3_host_smoke_lib
    )
endif()

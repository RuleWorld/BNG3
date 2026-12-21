# cpp/host/CMakeLists.txt — Hosted BNG3 C ABI targets (native + Emscripten/WASM)

if(BNG3_BUILD_HOSTED)
    # Legacy B0 smoke target (kept for compatibility)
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
        BNG3_GIT_COMMIT="${BNG3_GIT_COMMIT}"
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
endif()

# =============================================================================
# bng3_finite (ABI v1 finite + InMemoryActionExecutor WASM / library target)
# =============================================================================
if(EXISTS "${CMAKE_CURRENT_SOURCE_DIR}/host_finite.cpp")
    add_library(bng3_finite_lib STATIC
        host_finite.cpp
    )
    target_include_directories(bng3_finite_lib PUBLIC
        ${CMAKE_CURRENT_SOURCE_DIR}
        ${CMAKE_SOURCE_DIR}/cpp
    )
    if(BNG3_BUILD_HOSTED)
        target_link_libraries(bng3_finite_lib PUBLIC
            bng_hosted_core
        )
    else()
        target_link_libraries(bng3_finite_lib PUBLIC
            bng_engine
        )
    endif()
    target_compile_definitions(bng3_finite_lib PRIVATE
        BNG3_VERSION_STRING="${BNG3_VERSION_STRING}"
        BNG3_GIT_COMMIT="${BNG3_GIT_COMMIT}"
    )

    if(EMSCRIPTEN)
        add_executable(bng3_finite
            host_wasm_entry.cpp
        )
        target_link_libraries(bng3_finite PRIVATE
            bng3_finite_lib
        )
        bng3_configure_wasm_executable(bng3_finite
            INITIAL_MEMORY 4194304
            MAXIMUM_MEMORY 268435456
        )
    endif()
endif()

# =============================================================================
# bng3_nf (ABI v1 network-free NFcore WASM / library target)
# =============================================================================
if(EXISTS "${CMAKE_CURRENT_SOURCE_DIR}/host_nf.cpp")
    add_library(bng3_nf_lib STATIC
        host_nf.cpp
    )
    target_include_directories(bng3_nf_lib PUBLIC
        ${CMAKE_CURRENT_SOURCE_DIR}
        ${CMAKE_SOURCE_DIR}/cpp
    )
    if(BNG3_BUILD_HOSTED)
        target_link_libraries(bng3_nf_lib PUBLIC
            nfsim_hosted_core
            bng_nfnext
            bng_parser
            bng_compile
            bng_ast
            bng_core
            nauty
        )
    else()
        target_link_libraries(bng3_nf_lib PUBLIC
            nfsim_core
            bng_nfnext
            bng_parser
            bng_compile
            bng_ast
            bng_core
            nauty
        )
    endif()
    target_compile_definitions(bng3_nf_lib PRIVATE
        BNG3_VERSION_STRING="${BNG3_VERSION_STRING}"
        BNG3_GIT_COMMIT="${BNG3_GIT_COMMIT}"
    )

    if(EMSCRIPTEN)
        add_executable(bng3_nf
            host_wasm_entry.cpp
        )
        target_link_libraries(bng3_nf PRIVATE
            bng3_nf_lib
        )
        bng3_configure_wasm_executable(bng3_nf
            INITIAL_MEMORY 4194304
            MAXIMUM_MEMORY 536870912
        )
    endif()
endif()

# =============================================================================
# bng3_interchange (ABI v1 SBML/SED-ML/OMEX/XPP interchange + analyzers WASM)
# =============================================================================
if(EXISTS "${CMAKE_CURRENT_SOURCE_DIR}/host_interchange.cpp")
    add_library(bng3_interchange_lib STATIC
        host_interchange.cpp
    )
    target_include_directories(bng3_interchange_lib PUBLIC
        ${CMAKE_CURRENT_SOURCE_DIR}
        ${CMAKE_SOURCE_DIR}/cpp
    )
    if(BNG3_BUILD_HOSTED)
        target_link_libraries(bng3_interchange_lib PUBLIC
            bng_interchange_hosted_core
        )
    else()
        target_link_libraries(bng3_interchange_lib PUBLIC
            bng_analysis
            bng_engine
        )
    endif()
    target_compile_definitions(bng3_interchange_lib PRIVATE
        BNG3_VERSION_STRING="${BNG3_VERSION_STRING}"
        BNG3_GIT_COMMIT="${BNG3_GIT_COMMIT}"
    )
    if(COMMAND bng3_apply_hosted_wasm_size_flags)
        bng3_apply_hosted_wasm_size_flags(bng3_interchange_lib)
    endif()
    if(COMMAND bng3_apply_hosted_wasm_no_rtti)
        bng3_apply_hosted_wasm_no_rtti(bng3_interchange_lib)
    endif()

    if(EMSCRIPTEN)
        add_executable(bng3_interchange
            host_wasm_entry.cpp
        )
        target_link_libraries(bng3_interchange PRIVATE
            bng3_interchange_lib
        )
        bng3_configure_wasm_executable(bng3_interchange
            INITIAL_MEMORY 4194304
            MAXIMUM_MEMORY 268435456
        )
        if(COMMAND bng3_apply_hosted_wasm_size_flags)
            bng3_apply_hosted_wasm_size_flags(bng3_interchange)
        endif()
    endif()
endif()

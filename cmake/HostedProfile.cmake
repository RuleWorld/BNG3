# cmake/HostedProfile.cmake
#
# Bounded, single-threaded hosted finite profile for native and Emscripten/WASM
# builds of BNG3 (see docs/adr/0005-hosted-engine.md).

include_guard(GLOBAL)

set(BNG3_HOSTED_INITIAL_MEMORY "33554432" CACHE STRING
    "Initial WebAssembly linear memory in bytes (default 32 MiB)")
set(BNG3_HOSTED_MAXIMUM_MEMORY "268435456" CACHE STRING
    "Maximum WebAssembly linear memory in bytes (default 256 MiB)")
set(BNG3_HOSTED_STACK_SIZE "2097152" CACHE STRING
    "WebAssembly stack size in bytes (default 2 MiB)")

function(bng3_apply_hosted_compile_flags target_name)
    target_compile_definitions(${target_name} PUBLIC BNG3_HOSTED_PROFILE=1)
    if(EMSCRIPTEN)
        target_compile_options(${target_name} PUBLIC
            -fno-fast-math
            -fexceptions
        )
    elseif(CMAKE_CXX_COMPILER_ID MATCHES "Clang|GNU")
        target_compile_options(${target_name} PUBLIC
            -fno-fast-math
        )
    endif()
endfunction()

function(bng3_configure_wasm_executable target_name)
    if(NOT EMSCRIPTEN)
        message(FATAL_ERROR "bng3_configure_wasm_executable requires EMSCRIPTEN")
    endif()

    cmake_parse_arguments(ARG "" "INITIAL_MEMORY;MAXIMUM_MEMORY;STACK_SIZE" "" ${ARGN})
    if(NOT ARG_INITIAL_MEMORY)
        set(ARG_INITIAL_MEMORY "${BNG3_HOSTED_INITIAL_MEMORY}")
    endif()
    if(NOT ARG_MAXIMUM_MEMORY)
        set(ARG_MAXIMUM_MEMORY "${BNG3_HOSTED_MAXIMUM_MEMORY}")
    endif()
    if(NOT ARG_STACK_SIZE)
        set(ARG_STACK_SIZE "${BNG3_HOSTED_STACK_SIZE}")
    endif()

    set_target_properties(${target_name} PROPERTIES
        SUFFIX ".mjs"
        OUTPUT_NAME "${target_name}"
    )

    set(_exported_functions
        "_bng_host_abi"
        "_bng_host_open"
        "_bng_host_call"
        "_bng_host_buffer_size"
        "_bng_host_copy"
        "_bng_host_release"
        "_bng_host_close"
        "_bng_host_alloc"
        "_bng_host_free"
    )
    list(JOIN _exported_functions "," _exported_functions_csv)

    target_link_options(${target_name} PRIVATE
        "-fexceptions"
        "-fno-fast-math"
        "-sMODULARIZE=1"
        "-sEXPORT_ES6=1"
        "-sENVIRONMENT=web,worker,node"
        "-sALLOW_MEMORY_GROWTH=1"
        "-sINITIAL_MEMORY=${ARG_INITIAL_MEMORY}"
        "-sMAXIMUM_MEMORY=${ARG_MAXIMUM_MEMORY}"
        "-sSTACK_SIZE=${ARG_STACK_SIZE}"
        "-sFILESYSTEM=0"
        "-sEXIT_RUNTIME=0"
        "-sASSERTIONS=0"
        "-sNO_DYNAMIC_EXECUTION=1"
        "-sEXPORTED_FUNCTIONS=${_exported_functions_csv}"
        "-sEXPORTED_RUNTIME_METHODS=HEAPU8,HEAPU32,HEAPF64"
    )
endfunction()

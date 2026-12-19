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

option(BNG3_WASM_ENABLE_LTO "Enable LTO for hosted WASM targets" ON)
option(BNG3_WASM_NATIVE_EXCEPTIONS
    "Use native WebAssembly exceptions (-fwasm-exceptions) for hosted Emscripten builds"
    ON)
set(BNG3_WASM_OPT_LEVEL "-Oz" CACHE STRING
    "Optimization flag for hosted WASM targets (-Os or -Oz)")

function(bng3_apply_hosted_compile_flags target_name)
    target_compile_definitions(${target_name} PUBLIC BNG3_HOSTED_PROFILE=1)
    if(EMSCRIPTEN)
        target_compile_options(${target_name} PUBLIC
            -fno-fast-math
        )
        if(BNG3_WASM_NATIVE_EXCEPTIONS)
            target_compile_options(${target_name} PUBLIC
                $<$<COMPILE_LANGUAGE:CXX>:-fwasm-exceptions>
            )
        else()
            target_compile_options(${target_name} PUBLIC
                $<$<COMPILE_LANGUAGE:CXX>:-fexceptions>
            )
        endif()
    elseif(CMAKE_CXX_COMPILER_ID MATCHES "Clang|GNU")
        target_compile_options(${target_name} PUBLIC
            -fno-fast-math
        )
    endif()
endfunction()

function(bng3_apply_hosted_wasm_size_flags target_name)
    if(EMSCRIPTEN)
        target_compile_options(${target_name} PRIVATE ${BNG3_WASM_OPT_LEVEL})
        if(BNG3_WASM_NATIVE_EXCEPTIONS)
            target_compile_options(${target_name} PRIVATE
                $<$<COMPILE_LANGUAGE:CXX>:-fwasm-exceptions>
            )
        endif()
        get_target_property(_target_type ${target_name} TYPE)
        if(BNG3_WASM_ENABLE_LTO)
            target_compile_options(${target_name} PRIVATE -flto)
            if(_target_type STREQUAL "EXECUTABLE")
                target_link_options(${target_name} PRIVATE ${BNG3_WASM_OPT_LEVEL} -flto)
            endif()
        else()
            if(_target_type STREQUAL "EXECUTABLE")
                target_link_options(${target_name} PRIVATE ${BNG3_WASM_OPT_LEVEL})
            endif()
        endif()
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

    if(BNG3_WASM_NATIVE_EXCEPTIONS)
        set(_wasm_exception_flag "-fwasm-exceptions")
    else()
        set(_wasm_exception_flag "-fexceptions")
    endif()

    target_link_options(${target_name} PRIVATE
        "${_wasm_exception_flag}"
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
    if(BNG3_WASM_NATIVE_EXCEPTIONS AND BNG3_WASM_ENABLE_LTO)
        # Ensure wasm-ld LTO codegen runs WasmEH preparation even on Emscripten
        # toolchains (e.g., 6.0.x) that omit -mllvm -wasm-enable-eh on link.
        target_link_options(${target_name} PRIVATE "-Wl,-mllvm,-wasm-enable-eh")
    endif()
    if(NOT target_name STREQUAL "bng3_interchange")
        bng3_apply_hosted_wasm_size_flags(${target_name})
    endif()
endfunction()

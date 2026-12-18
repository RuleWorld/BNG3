cmake_minimum_required(VERSION 3.14)
project(BioNetGen VERSION 3.0.0 LANGUAGES C CXX)
set(BNG3_VERSION_STRING "3.0.0a1")

find_package(Git QUIET)
set(BNG3_GIT_COMMIT "unknown")
if(GIT_FOUND AND EXISTS "${CMAKE_SOURCE_DIR}/.git")
    execute_process(
        COMMAND "${GIT_EXECUTABLE}" rev-parse HEAD
        WORKING_DIRECTORY "${CMAKE_SOURCE_DIR}"
        OUTPUT_VARIABLE _bng3_git_commit
        OUTPUT_STRIP_TRAILING_WHITESPACE
        ERROR_QUIET
    )
    if(_bng3_git_commit)
        set(BNG3_GIT_COMMIT "${_bng3_git_commit}")
    endif()
endif()

option(BNG3_BUILD_HOSTED "Build hosted finite profile (native and Emscripten/WASM)" OFF)

if(EMSCRIPTEN)
    # Hosted Emscripten builds are single-threaded with explicit C++ exception
    # handling and strict IEEE-754 floating-point semantics across all compiled
    # dependencies (including ANTLR4 and SUNDIALS).
    add_compile_options(-fno-fast-math)
    add_compile_options($<$<COMPILE_LANGUAGE:CXX>:-fexceptions>)
endif()

if(BNG3_BUILD_HOSTED AND NOT BUILD_CLI AND NOT BUILD_PYTHON_BINDINGS AND NOT BUILD_TESTS AND NOT BUILD_NFSIM_CLI)
    set(BNG3_HOSTED_ONLY TRUE)
else()
    set(BNG3_HOSTED_ONLY FALSE)
endif()

if(NOT BNG3_HOSTED_ONLY)
    find_package(Threads REQUIRED)
endif()

if(MINGW OR CMAKE_COMPILER_IS_GNUCXX)
    set(CMAKE_EXE_LINKER_FLAGS "${CMAKE_EXE_LINKER_FLAGS} -static-libgcc -static-libstdc++" CACHE STRING "" FORCE)
    set(CMAKE_SHARED_LINKER_FLAGS "${CMAKE_SHARED_LINKER_FLAGS} -static-libgcc -static-libstdc++" CACHE STRING "" FORCE)
endif()

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED True)
set(CMAKE_POSITION_INDEPENDENT_CODE ON)
set(FETCHCONTENT_UPDATES_DISCONNECTED ON)

option(BUILD_PYTHON_BINDINGS "Build pybind11 Python module" ON)
option(BUILD_CLI "Build bng_cpp command-line executable" ON)
option(BUILD_NFSIM_CLI "Build NFsim command-line executable" OFF)
option(BUILD_TESTS "Build C++ tests" ON)
option(BUILD_BNGSIM_ADAPTER
    "Build optional direct GeneratedNetwork to BNGsim adapter"
    OFF)
set(BNGSIM_INCLUDE_DIR "" CACHE PATH
    "BNGsim include directory for the optional direct adapter")
set(BNGSIM_LIBRARY "" CACHE FILEPATH
    "BNGsim library for the optional direct adapter")
option(NFSIM_ENABLE_LTO
    "Enable release link-time optimization when supported by the toolchain"
    ON)

# The compact NFsim energy path benefits from link-time optimization, but the
# option must remain safe on compilers and platforms without a working IPO
# implementation. Probe the complete C/C++ toolchain before applying Release
# IPO properties to the embedded NFsim library and its consumers.
set(NFSIM_IPO_SUPPORTED FALSE)
if(NFSIM_ENABLE_LTO)
    if(CMAKE_CXX_COMPILER_ID MATCHES "Clang" AND UNIX AND NOT APPLE)
        # Clang's Linux driver emits LLVM-bitcode members for this static
        # archive, while several legacy test executables link it through the
        # system GNU linker without IPO enabled.  CheckIPOSupported only
        # probes a single IPO consumer and cannot detect that mixed-consumer
        # failure, so fail closed for this toolchain combination.
        message(STATUS "BNG3 release LTO disabled: Linux Clang static-archive consumers are not link-safe")
    else()
        include(CheckIPOSupported)
        check_ipo_supported(
            RESULT NFSIM_IPO_RESULT
            OUTPUT NFSIM_IPO_ERROR
            LANGUAGES C CXX)
        if(NFSIM_IPO_RESULT)
            set(NFSIM_IPO_SUPPORTED TRUE)
            message(STATUS "BNG3 release LTO enabled")
        else()
            message(STATUS "BNG3 release LTO disabled: ${NFSIM_IPO_ERROR}")
        endif()
    endif()
endif()

include(FetchContent)

# --- Catch2 (Tests) ---
if(BUILD_TESTS)
    if(EXISTS "${CMAKE_SOURCE_DIR}/build/_deps/catch2-src/CMakeLists.txt")
        set(FETCHCONTENT_SOURCE_DIR_CATCH2 "${CMAKE_SOURCE_DIR}/build/_deps/catch2-src")
    endif()
    FetchContent_Declare(
        Catch2
        GIT_REPOSITORY https://github.com/catchorg/Catch2.git
        GIT_TAG        v3.4.0
    )
    FetchContent_MakeAvailable(Catch2)
endif()

# --- ANTLR4 C++ Runtime ---
if(EXISTS "${CMAKE_SOURCE_DIR}/build/_deps/antlr4_runtime-src/runtime/Cpp/CMakeLists.txt")
    set(FETCHCONTENT_SOURCE_DIR_ANTLR4_RUNTIME "${CMAKE_SOURCE_DIR}/build/_deps/antlr4_runtime-src")
endif()

FetchContent_Declare(
    antlr4_runtime
    GIT_REPOSITORY https://github.com/antlr/antlr4.git
    GIT_TAG        4.13.2
    SOURCE_SUBDIR  runtime/Cpp
)

set(ANTLR4_INSTALL ON CACHE INTERNAL "")
set(ANTLR4_WITH_LIBCXX OFF CACHE INTERNAL "")
set(ANTLR_BUILD_CPP_TESTS OFF CACHE INTERNAL "")
set(ANTLR_BUILD_STATIC ON CACHE INTERNAL "")
set(ANTLR_BUILD_SHARED OFF CACHE INTERNAL "")

FetchContent_MakeAvailable(antlr4_runtime)

if(MSVC)
    if(TARGET antlr4_static)
        target_compile_options(antlr4_static PRIVATE /FIchrono)
    endif()
    if(TARGET antlr4_shared)
        target_compile_options(antlr4_shared PRIVATE /FIchrono)
    endif()
endif()

# --- SUNDIALS (CVODE solver) ---
if(EXISTS "${CMAKE_SOURCE_DIR}/build/_deps/sundials-src/CMakeLists.txt")
    set(FETCHCONTENT_SOURCE_DIR_SUNDIALS "${CMAKE_SOURCE_DIR}/build/_deps/sundials-src")
endif()

FetchContent_Declare(
    sundials
    GIT_REPOSITORY https://github.com/LLNL/sundials.git
    GIT_TAG        v7.6.0
    GIT_SUBMODULES ""
)

set(BUILD_CVODE ON CACHE INTERNAL "")
set(BUILD_CVODES OFF CACHE INTERNAL "")
if(BNG3_HOSTED_ONLY)
    set(BUILD_IDA OFF CACHE INTERNAL "")
else()
    set(BUILD_IDA ON CACHE INTERNAL "")
endif()
set(BUILD_IDAS OFF CACHE INTERNAL "")
set(BUILD_KINSOL OFF CACHE INTERNAL "")
set(BUILD_ARKODE OFF CACHE INTERNAL "")
set(BUILD_SHARED_LIBS OFF CACHE INTERNAL "")
set(BUILD_STATIC_LIBS ON CACHE INTERNAL "")
set(BUILD_TESTING OFF CACHE INTERNAL "")
set(EXAMPLES_ENABLE OFF CACHE INTERNAL "")
set(EXAMPLES_ENABLE_C OFF CACHE INTERNAL "")
set(EXAMPLES_INSTALL OFF CACHE INTERNAL "")
set(SUNDIALS_INDEX_SIZE 64 CACHE INTERNAL "")

FetchContent_MakeAvailable(sundials)

# BNGsim remains an evaluated, opt-in solver candidate. Do not make the
# authoritative BNG3 build depend on its external shared library.
if(BUILD_BNGSIM_ADAPTER)
    if(NOT BNGSIM_INCLUDE_DIR OR NOT EXISTS "${BNGSIM_INCLUDE_DIR}/bngsim/model_builder.hpp")
        message(FATAL_ERROR
            "BUILD_BNGSIM_ADAPTER requires BNGSIM_INCLUDE_DIR containing bngsim/model_builder.hpp")
    endif()
    if(NOT BNGSIM_LIBRARY OR NOT EXISTS "${BNGSIM_LIBRARY}")
        message(FATAL_ERROR
            "BUILD_BNGSIM_ADAPTER requires BNGSIM_LIBRARY pointing to a built BNGsim library")
    endif()

    add_library(bngsim_external UNKNOWN IMPORTED GLOBAL)
    set_target_properties(bngsim_external PROPERTIES
        IMPORTED_LOCATION "${BNGSIM_LIBRARY}"
        INTERFACE_INCLUDE_DIRECTORIES "${BNGSIM_INCLUDE_DIR}")
endif()

# --- ExprTk: REMOVED (WO-3b, 2026-09-17) ---
# NFsim used to parse and evaluate function/rate-law strings with ExprTk,
# giving BNG3 two expression engines for one language. NFsim now goes through
# bng::parser::parseExpression + bng::ast::Expression like every other
# backend; see cpp/nfsim/NFfunction/nfsim_funcparser.h. Removing this
# FetchContent block also drops a network dependency from a cold configure.

# --- pybind11 ---
if(BUILD_PYTHON_BINDINGS)
    if(EXISTS "${CMAKE_SOURCE_DIR}/build/_deps/pybind11-src/CMakeLists.txt")
        set(FETCHCONTENT_SOURCE_DIR_PYBIND11 "${CMAKE_SOURCE_DIR}/build/_deps/pybind11-src")
    endif()
    FetchContent_Declare(
        pybind11
        GIT_REPOSITORY https://github.com/pybind/pybind11.git
        GIT_TAG        v2.13.6
    )
    FetchContent_MakeAvailable(pybind11)
endif()

# Enable testing after FetchContent
if(BUILD_TESTS)
    enable_testing()
    include(CTest)
endif()

# C++ source
add_subdirectory(cpp)

function(_bng3_record_ipo target output)
    if(TARGET ${target})
        get_target_property(value ${target} INTERPROCEDURAL_OPTIMIZATION_RELEASE)
        if(value STREQUAL "value-NOTFOUND")
            set(value FALSE)
        endif()
    else()
        set(value NOT_BUILT)
    endif()
    set(${output} "${value}" PARENT_SCOPE)
endfunction()

_bng3_record_ipo(nfsim_core BNG3_NFSIM_CORE_IPO)
_bng3_record_ipo(bng_cpp BNG3_BNG_CPP_IPO)
_bng3_record_ipo(_bionetgen_cpp BNG3_PYTHON_IPO)
_bng3_record_ipo(NFsim BNG3_NFSIM_CLI_IPO)
if(EXISTS "${CMAKE_CURRENT_SOURCE_DIR}/tests/cpp/lto_contract.in")
    configure_file(
        ${CMAKE_CURRENT_SOURCE_DIR}/tests/cpp/lto_contract.in
        ${CMAKE_BINARY_DIR}/bng3_lto_contract.txt
        @ONLY)
endif()

# Tests
if(BUILD_TESTS AND EXISTS ${CMAKE_CURRENT_SOURCE_DIR}/tests/cpp/CMakeLists.txt)
    add_subdirectory(tests/cpp)
    add_subdirectory(tests/energy)
    add_subdirectory(tests/architecture_contracts)
    if(EXISTS ${CMAKE_CURRENT_SOURCE_DIR}/tests/host/CMakeLists.txt)
        add_subdirectory(tests/host)
    endif()
endif()

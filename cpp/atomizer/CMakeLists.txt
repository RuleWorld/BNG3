add_library(bng_atomizer STATIC
    ir.cpp
    xml_dom.cpp
    math_expr.cpp
    math_builtins.cpp
    mathml.cpp
    units.cpp
    metadata.cpp
    annotation.cpp
    archive.cpp
    comp_flattener.cpp
    parser.cpp
    arrays.cpp
    fast_reactions.cpp
    multi.cpp
    structures.cpp
    bng_xml.cpp
    core.cpp
    rulifier.cpp
    events_actions.cpp
    events.cpp
    writer_math.cpp
    writer_multi.cpp
    writer.cpp
    atomizer.cpp
)

target_compile_features(bng_atomizer PUBLIC cxx_std_20)
set_target_properties(bng_atomizer PROPERTIES
    CXX_STANDARD 20
    CXX_STANDARD_REQUIRED ON
    CXX_EXTENSIONS OFF
    POSITION_INDEPENDENT_CODE ON
)

target_include_directories(bng_atomizer PUBLIC
    ${CMAKE_CURRENT_SOURCE_DIR}/..
)

target_link_libraries(bng_atomizer PUBLIC
    bng_tinyxml
)

if(MSVC)
    target_compile_options(bng_atomizer PRIVATE /bigobj)
endif()

if(COMMAND bng3_apply_hosted_compile_flags AND BNG3_BUILD_HOSTED)
    bng3_apply_hosted_compile_flags(bng_atomizer)
    if(COMMAND bng3_apply_hosted_wasm_size_flags)
        bng3_apply_hosted_wasm_size_flags(bng_atomizer)
    endif()
    if(COMMAND bng3_apply_hosted_wasm_no_rtti)
        bng3_apply_hosted_wasm_no_rtti(bng_atomizer)
    endif()
endif()

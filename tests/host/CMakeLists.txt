include(Catch)

if(TARGET bng3_finite_lib)
    add_executable(test_host_finite test_host_finite.cpp)
    target_include_directories(test_host_finite PRIVATE
        ${CMAKE_SOURCE_DIR}/cpp
        ${CMAKE_SOURCE_DIR}/cpp/host
    )
    target_link_libraries(test_host_finite PRIVATE
        Catch2::Catch2WithMain
        bng3_finite_lib
    )
    catch_discover_tests(test_host_finite TEST_PREFIX "host::")
endif()

if(TARGET bng3_nf_lib)
    add_executable(test_host_nf test_host_nf.cpp)
    target_include_directories(test_host_nf PRIVATE
        ${CMAKE_SOURCE_DIR}/cpp
        ${CMAKE_SOURCE_DIR}/cpp/host
    )
    target_link_libraries(test_host_nf PRIVATE
        Catch2::Catch2WithMain
        bng3_nf_lib
    )
    catch_discover_tests(test_host_nf TEST_PREFIX "host::")
endif()

if(TARGET bng3_interchange_lib)
    add_executable(test_host_interchange test_host_interchange.cpp)
    target_include_directories(test_host_interchange PRIVATE
        ${CMAKE_SOURCE_DIR}/cpp
        ${CMAKE_SOURCE_DIR}/cpp/host
    )
    target_link_libraries(test_host_interchange PRIVATE
        Catch2::Catch2WithMain
        bng3_interchange_lib
    )
    catch_discover_tests(test_host_interchange TEST_PREFIX "host::")
endif()

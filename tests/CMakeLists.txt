include(CTest)
include(Catch)

add_executable(tests test_rtlsdr_to_soapy.cpp test_vita49_packing.cpp)
target_include_directories(tests PRIVATE ${CMAKE_SOURCE_DIR}/include)
target_link_libraries(tests PRIVATE Catch2::Catch2)

catch_discover_tests(tests ADD_TAGS_AS_LABELS)
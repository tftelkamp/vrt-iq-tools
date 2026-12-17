include(CTest)
include(Catch)

add_executable(tests test_rtlsdr_to_soapy.cpp test_vita49_packing.cpp test_difi.cpp test_packet_protection.cpp)
target_include_directories(tests PRIVATE ${CMAKE_SOURCE_DIR}/include ${CMAKE_SOURCE_DIR}/libvrt/include)
target_link_libraries(tests PRIVATE Catch2::Catch2 vrt)

catch_discover_tests(tests ADD_TAGS_AS_LABELS)
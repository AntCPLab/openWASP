# Transport compression is independent of SEAL's optional built-in codecs.
find_package(ZLIB REQUIRED)
add_library(wasp_g_io INTERFACE)
target_include_directories(wasp_g_io INTERFACE "${PROJECT_SOURCE_DIR}")
target_link_libraries(wasp_g_io INTERFACE SEAL::seal ZLIB::ZLIB)

add_subdirectory(test)

cmake_minimum_required(VERSION 3.16)

project(batch-zk LANGUAGES C CXX)
set(NAME "batch-zk")

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)

if(NOT CMAKE_BUILD_TYPE AND NOT CMAKE_CONFIGURATION_TYPES)
    set(CMAKE_BUILD_TYPE Release CACHE STRING "Build type" FORCE)
endif()

include(cmake/WaspDependencies.cmake)

set(
  CURVE
  "ALT_BN128"
  CACHE
  STRING
  "Default curve: one of ALT_BN128, BN128, EDWARDS, MNT4, MNT6"
)

# set(
#   DEPENDS_DIR
#   "${CMAKE_CURRENT_SOURCE_DIR}/depends"
#   CACHE
#   STRING
#   "Optionally specify the dependency installation directory relative to the source directory (default: inside dependency folder)"
# )

include_directories(.)

option(ZK_BENCHMARK OFF)
if(ZK_BENCHMARK)
    add_definitions(-DZK_BENCHMARK)
endif()

add_compile_options($<$<COMPILE_LANGUAGE:CXX>:-w>)

set(sources
batch-zk/batch-zk.cpp
batch-zk/esimdzk.cpp
)
add_library(${NAME} ${sources})
target_link_libraries(${NAME} PUBLIC SEAL::seal)

enable_testing()

add_subdirectory(vole)
include_directories(vole)

add_subdirectory(wasp)
include_directories(wasp)

add_subdirectory(test)

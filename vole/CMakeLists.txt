cmake_minimum_required(VERSION 3.16)
project(vole LANGUAGES C CXX)
set(NAME "vole")

if(NOT EMP-OT_FOUND)
    find_path(CMAKE_FOLDER NAMES cmake/emp-tool-config.cmake)
    include("${CMAKE_FOLDER}/cmake/emp-base.cmake")
    find_package(emp-ot REQUIRED CONFIG)
endif()
include_directories(${EMP-OT_INCLUDE_DIRS})

install(FILES cmake/vole-config.cmake DESTINATION cmake/)
install(DIRECTORY vole DESTINATION include/)

ENABLE_TESTING()
ADD_SUBDIRECTORY(test)

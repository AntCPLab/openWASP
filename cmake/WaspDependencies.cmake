include_guard(GLOBAL)

option(
    WASP_USE_SYSTEM_DEPS
    "Use dependencies installed under /usr/local instead of the repository-local bundle"
    OFF
)

if(CMAKE_SYSTEM_NAME STREQUAL "Darwin")
    set(_WASP_DEFAULT_PLATFORM_DIR "macos-x86_64")
elseif(CMAKE_SYSTEM_NAME STREQUAL "Linux")
    set(_WASP_DEFAULT_PLATFORM_DIR "linux-x86_64")
else()
    string(TOLOWER "${CMAKE_SYSTEM_NAME}" _WASP_SYSTEM_NAME_LOWER)
    set(_WASP_DEFAULT_PLATFORM_DIR "${_WASP_SYSTEM_NAME_LOWER}-${CMAKE_SYSTEM_PROCESSOR}")
endif()

set(
    WASP_DEPS_ROOT
    "${CMAKE_CURRENT_SOURCE_DIR}/.deps/install/${_WASP_DEFAULT_PLATFORM_DIR}"
    CACHE PATH
    "Platform-specific Wasp dependency bundle"
)

if(WASP_USE_SYSTEM_DEPS)
    set(_WASP_DEFAULT_CORE_PREFIX "/usr/local")
    set(_WASP_DEFAULT_EMP_PREFIX "/usr/local")
else()
    set(_WASP_DEFAULT_CORE_PREFIX "${WASP_DEPS_ROOT}/core")
    set(_WASP_DEFAULT_EMP_PREFIX "${WASP_DEPS_ROOT}/emp")
endif()

# Preserve the two legacy command-line overrides while exposing one canonical
# bundle root for new builds.
if(DEFINED LOCAL_DEPS_PREFIX AND NOT LOCAL_DEPS_PREFIX STREQUAL "")
    set(_WASP_DEFAULT_CORE_PREFIX "${LOCAL_DEPS_PREFIX}")
endif()
if(DEFINED EMP_DEPS_PREFIX AND NOT EMP_DEPS_PREFIX STREQUAL "")
    set(_WASP_DEFAULT_EMP_PREFIX "${EMP_DEPS_PREFIX}")
endif()

set(
    WASP_CORE_DEPS_PREFIX
    "${_WASP_DEFAULT_CORE_PREFIX}"
    CACHE PATH
    "Prefix containing OpenSSL, Intel HEXL, and Microsoft SEAL"
)
set(
    WASP_EMP_DEPS_PREFIX
    "${_WASP_DEFAULT_EMP_PREFIX}"
    CACHE PATH
    "Prefix containing emp-tool and emp-ot"
)

# Compatibility aliases used by the existing subdirectories.
set(LOCAL_DEPS_PREFIX "${WASP_CORE_DEPS_PREFIX}")
set(EMP_DEPS_PREFIX "${WASP_EMP_DEPS_PREFIX}")

if(NOT EXISTS "${WASP_CORE_DEPS_PREFIX}")
    message(FATAL_ERROR
        "Core dependencies were not found at '${WASP_CORE_DEPS_PREFIX}'. "
        "Populate '${WASP_DEPS_ROOT}/core', select a matching preset, or set "
        "WASP_USE_SYSTEM_DEPS=ON for an existing /usr/local installation.")
endif()
if(NOT EXISTS "${WASP_EMP_DEPS_PREFIX}/cmake/emp-base.cmake")
    message(FATAL_ERROR
        "EMP dependencies were not found at '${WASP_EMP_DEPS_PREFIX}'. "
        "Expected cmake/emp-base.cmake under that prefix.")
endif()

list(PREPEND CMAKE_PREFIX_PATH
    "${WASP_EMP_DEPS_PREFIX}"
    "${WASP_CORE_DEPS_PREFIX}"
)

set(OPENSSL_ROOT_DIR "${WASP_CORE_DEPS_PREFIX}" CACHE PATH "OpenSSL root directory" FORCE)
find_package(OpenSSL REQUIRED)

set(CMAKE_FOLDER "${WASP_EMP_DEPS_PREFIX}")
set(emp-ot_DIR "${WASP_EMP_DEPS_PREFIX}/cmake")
include("${WASP_EMP_DEPS_PREFIX}/cmake/emp-base.cmake")
include_directories(${OPENSSL_INCLUDE_DIR})

find_package(emp-ot REQUIRED CONFIG)
include_directories(BEFORE ${EMP-OT_INCLUDE_DIRS})

set(SEAL_DIR "${WASP_CORE_DEPS_PREFIX}/lib/cmake/SEAL-4.0")
find_package(SEAL 4.0.0 EXACT REQUIRED CONFIG)

message(STATUS "Wasp dependency root: ${WASP_DEPS_ROOT}")
message(STATUS "Wasp core dependency prefix: ${WASP_CORE_DEPS_PREFIX}")
message(STATUS "Wasp EMP dependency prefix: ${WASP_EMP_DEPS_PREFIX}")

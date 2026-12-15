include_directories(.)

set(WASP_TEST_LIBRARIES ${EMP-TOOL_LIBRARIES} SEAL::seal)

find_path(NTL_INCLUDE_DIR NAMES NTL/ZZ_pX.h
  PATHS
    "${LOCAL_DEPS_PREFIX}/include"
    /opt/homebrew/include
    /usr/local/include
)
find_library(NTL_LIBRARY NAMES ntl
  PATHS
    "${LOCAL_DEPS_PREFIX}/lib"
    /opt/homebrew/lib
    /usr/local/lib
)
find_library(GMP_LIBRARY NAMES gmp
  PATHS
    "${LOCAL_DEPS_PREFIX}/lib"
    /opt/homebrew/lib
    /usr/local/lib
)

set(HAVE_NTL_TEST_DEPS FALSE)
if(NTL_INCLUDE_DIR AND NTL_LIBRARY AND GMP_LIBRARY)
  set(HAVE_NTL_TEST_DEPS TRUE)
endif()

# ahe
add_executable(
  testahe

  utils/testahe.cpp
)
target_link_libraries(
  testahe

  ${WASP_TEST_LIBRARIES}
)

# Legacy SIMD PCS
add_executable(
  test_legacy_wasp_pcs_simd

  legacy/test_legacy_wasp_pcs_simd.cpp
)
target_link_libraries(
  test_legacy_wasp_pcs_simd

  ${WASP_TEST_LIBRARIES}
)

if(HAVE_NTL_TEST_DEPS)
  include_directories(${NTL_INCLUDE_DIR})

  # ntt
  add_executable(
    test_ntt

    utils/test_ntt.cpp
  )
  target_link_libraries(
    test_ntt

    ${WASP_TEST_LIBRARIES}
    ${NTL_LIBRARY}
    ${GMP_LIBRARY}
  )

  # mult check
  add_executable(
    test_legacy_wasp_s_piop

    legacy/test_legacy_wasp_s_piop.cpp
  )
  target_link_libraries(
    test_legacy_wasp_s_piop

    ${WASP_TEST_LIBRARIES}
    ${NTL_LIBRARY}
    ${GMP_LIBRARY}
  )

  # simd_zk
  add_executable(
    test_legacy_wasp_s

    legacy/test_legacy_wasp_s.cpp
  )
  target_link_libraries(
    test_legacy_wasp_s

    ${WASP_TEST_LIBRARIES}
    ${NTL_LIBRARY}
    ${GMP_LIBRARY}
  )
else()
  message(STATUS "Skipping old NTL-dependent tests: test_ntt, test_legacy_wasp_s_piop, test_legacy_wasp_s")
endif()

# WASP-S
add_executable(
  test_wasp_s

  wasp_s/test_wasp_s.cpp
)
target_link_libraries(
  test_wasp_s

  ${WASP_TEST_LIBRARIES}
)

# Batched SIMD WASP-PCS
add_executable(
  test_wasp_pcs_simd_batch

  wasp_pcs/test_wasp_pcs_simd_batch.cpp
)
target_link_libraries(
  test_wasp_pcs_simd_batch

  ${WASP_TEST_LIBRARIES}
)

# 
add_executable(
  test_inner_prod

  utils/test_inner_prod.cpp
)
target_link_libraries(
  test_inner_prod

  ${WASP_TEST_LIBRARIES}
)


# -----------------------------------------------------------------------------

# Scalar WASP-PCS
add_executable(
  test_wasp_pcs_scalar

  wasp_pcs/test_wasp_pcs_scalar.cpp
)
target_link_libraries(
  test_wasp_pcs_scalar

  ${WASP_TEST_LIBRARIES}
)

# WASP-PCS
add_executable(
  test_wasp_pcs

  wasp_pcs/test_wasp_pcs.cpp
)
target_link_libraries(
  test_wasp_pcs

  ${WASP_TEST_LIBRARIES}
)

# WASP-G
add_executable(
  test_wasp_g

  wasp_g/test_wasp_g.cpp
)

target_link_libraries(
  test_wasp_g

  ${WASP_TEST_LIBRARIES}
)

target_link_libraries(test_wasp_g wasp_g_io)

# pack
add_executable(
  test_pack

  utils/test_pack.cpp
)
 target_link_libraries(
  test_pack

  ${WASP_TEST_LIBRARIES}
)


# WASP-C
add_executable(
  test_wasp_c
  wasp_c/test_wasp_c.cpp
)
target_link_libraries(
  test_wasp_c

  ${WASP_TEST_LIBRARIES}
)

add_test(NAME wasp_s_smoke COMMAND test_wasp_s 8 3)
add_test(NAME wasp_g_smoke COMMAND test_wasp_g 10)
add_test(NAME wasp_c_smoke COMMAND test_wasp_c 8)

add_executable(test_wasp_g_circuit_binding wasp_g/test_wasp_g_circuit_binding.cpp)
target_link_libraries(test_wasp_g_circuit_binding ${WASP_TEST_LIBRARIES})
add_test(NAME wasp_g_circuit_binding COMMAND test_wasp_g_circuit_binding)

foreach(_protocol wasp_g wasp_s wasp_c)
  add_executable(test_${_protocol}_witness ${_protocol}/test_${_protocol}_witness.cpp)
  target_link_libraries(test_${_protocol}_witness ${WASP_TEST_LIBRARIES})
  add_test(NAME ${_protocol}_witness COMMAND test_${_protocol}_witness)
endforeach()

set(_setup_variant 0)
foreach(_setup_name wasp_pcs wasp_pcs_scalar wasp_pcs_c wasp_pcs_simd wasp_s)
  math(EXPR _setup_variant "${_setup_variant} + 1")
  add_executable(test_${_setup_name}_setup_randomness wasp_pcs/test_wasp_setup_randomness.cpp)
  target_compile_definitions(test_${_setup_name}_setup_randomness
    PRIVATE WASP_SETUP_VARIANT=${_setup_variant})
  target_link_libraries(test_${_setup_name}_setup_randomness ${WASP_TEST_LIBRARIES})
  add_test(NAME ${_setup_name}_setup_randomness COMMAND test_${_setup_name}_setup_randomness)
endforeach()

add_executable(test_wasp_g_proof_io wasp_g/test_wasp_g_proof_io.cpp)
target_link_libraries(test_wasp_g_proof_io ${WASP_TEST_LIBRARIES} wasp_g_io)
add_test(NAME wasp_g_proof_io COMMAND test_wasp_g_proof_io)

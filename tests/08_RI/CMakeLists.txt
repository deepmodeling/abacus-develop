enable_testing()

find_program(BASH bash)
if(ENABLE_ASAN)
  add_test(
    NAME 08_RI_test_with_asan
    COMMAND ${BASH} ../integrate/Autotest.sh -a ${ABACUS_BIN_PATH} -n 2 -s true
    WORKING_DIRECTORY ${ABACUS_TEST_DIR}/08_RI)
else()
  add_test(
    NAME 08_RI
    COMMAND ${BASH} ../integrate/Autotest.sh -a ${ABACUS_BIN_PATH} -n 4 -j auto
    WORKING_DIRECTORY ${ABACUS_TEST_DIR}/08_RI)
endif()

if(ENABLE_LCAO
   AND ENABLE_MPI
   AND USE_CUDA
   AND ENABLE_LIBXC)
  add_test(
    NAME 08_RI_rirs
    COMMAND ${BASH} ../integrate/Autotest.sh -a ${ABACUS_BIN_PATH} -n 1 -o 1 -f
            CASES_GPU.txt -r "^scf_hse_rirs$"
    WORKING_DIRECTORY ${ABACUS_TEST_DIR}/08_RI)
endif()

if(ENABLE_LCAO
   AND ENABLE_MPI
   AND ENABLE_LIBXC)
  add_test(
    NAME 08_RI_rirs_cpu
    COMMAND ${BASH} ../integrate/Autotest.sh -a ${ABACUS_BIN_PATH} -n 1 -o 8 -f
            CASES_CPU.txt -r "^scf_hse_rirs_cpu$"
    WORKING_DIRECTORY ${ABACUS_TEST_DIR}/08_RI)
endif()

# Autotest writes into the same case directories for suite and focused runs.
get_property(
  ri_tests
  DIRECTORY
  PROPERTY TESTS)
set_tests_properties(${ri_tests} PROPERTIES RESOURCE_LOCK abacus_08_RI)

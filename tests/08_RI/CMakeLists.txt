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

if(ENABLE_LIBRI AND ENABLE_MPI)
  if(USE_CUDA)
    add_test(
      NAME 08_RI_rirs
      COMMAND ${BASH} ../integrate/Autotest.sh -a ${ABACUS_BIN_PATH} -n 1 -o 1
              -f CASES_GPU.txt -r "^scf_hse_rirs$"
      WORKING_DIRECTORY ${ABACUS_TEST_DIR}/08_RI)
  else()
    # Autotest expects a successful SCF. Without CUDA, the same request must
    # fail during input validation instead of silently selecting LibRI.
    add_test(
      NAME 08_RI_rirs
      COMMAND ${ABACUS_BIN_PATH} --check-input
      WORKING_DIRECTORY ${ABACUS_TEST_DIR}/08_RI/scf_hse_rirs)
    set_tests_properties(
      08_RI_rirs PROPERTIES PASS_REGULAR_EXPRESSION
                            "exx_rirs requires CUDA, MPI and LibRI")
  endif()
  set_tests_properties(08_RI_rirs PROPERTIES ENVIRONMENT "OMP_NUM_THREADS=1")
endif()

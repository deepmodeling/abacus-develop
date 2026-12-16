enable_testing()

find_program(BASH bash)
if(ENABLE_ASAN)
  add_test(
    NAME tests_basic_nao_multik_test_with_asan
    COMMAND ${BASH} ../integrate/Autotest.sh -a ${ABACUS_BIN_PATH} -n 2 -s true
    WORKING_DIRECTORY ${ABACUS_TEST_DIR}/tests_basic_nao_multik)
else()
  add_test(
    NAME tests_basic_nao_multik
    COMMAND ${BASH} ../integrate/Autotest.sh -a ${ABACUS_BIN_PATH} -n 4 -j auto
    WORKING_DIRECTORY ${ABACUS_TEST_DIR}/tests_basic_nao_multik)
endif()

if(BASH)
  set(dm_command ${ABACUS_BIN_PATH})
  if(ENABLE_MPI)
    set(dm_command ${MPIEXEC_EXECUTABLE} ${MPIEXEC_NUMPROC_FLAG} 1
                   ${MPIEXEC_PREFLAGS} ${ABACUS_BIN_PATH} ${MPIEXEC_POSTFLAGS})
  endif()
  add_test(
    NAME tests_basic_nao_multik_missing_dm
    COMMAND
      ${BASH}
      ${ABACUS_TEST_DIR}/integrate/validation_tools/check_init_chg_dm.sh
      ${CMAKE_CURRENT_SOURCE_DIR}/scf_in_dmk ${dm_command})
  set_tests_properties(
    tests_basic_nao_multik_missing_dm PROPERTIES PROCESSORS 1 ENVIRONMENT
                                                 "OMP_NUM_THREADS=1" TIMEOUT 60)
endif()

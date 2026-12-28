if(NOT ENABLE_LIBXC)
  return()
endif()

find_program(BASH bash)
if(ENABLE_ASAN)
  set(dfpt_asan_args -s true)
endif()
add_test(
  NAME tests_pw_dfpt
  COMMAND ${BASH} ../integrate/Autotest.sh -a ${ABACUS_BIN_PATH} -n 0 -o 1 -j 1
          ${dfpt_asan_args}
  WORKING_DIRECTORY ${ABACUS_TEST_DIR}/tests_pw_dfpt)
set_tests_properties(tests_pw_dfpt PROPERTIES ENVIRONMENT
                                              "OPENBLAS_NUM_THREADS=1")

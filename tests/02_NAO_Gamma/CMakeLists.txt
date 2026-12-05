enable_testing()

find_program(BASH bash)
if(ENABLE_ASAN)
  add_test(
    NAME 02_NAO_Gamma_test_with_asan
    COMMAND ${BASH} ../integrate/Autotest.sh -a ${ABACUS_BIN_PATH} -n 2 -s true
    WORKING_DIRECTORY ${ABACUS_TEST_DIR}/02_NAO_Gamma)
else()
  add_test(
    NAME 02_NAO_Gamma
    COMMAND ${BASH} ../integrate/Autotest.sh -a ${ABACUS_BIN_PATH} -n 4 -j auto
    WORKING_DIRECTORY ${ABACUS_TEST_DIR}/02_NAO_Gamma)
endif()

if(ENABLE_DDLA)
  add_test(
    NAME 02_NAO_Gamma_ddla
    COMMAND ${BASH} ../integrate/Autotest.sh -a ${ABACUS_BIN_PATH} -n 2 -o 1 -j
            1 -f CASES_DDLA.txt
    WORKING_DIRECTORY ${ABACUS_TEST_DIR}/02_NAO_Gamma)
  set_tests_properties(
    02_NAO_Gamma_ddla PROPERTIES PROCESSORS 2 ENVIRONMENT
                                 "OMP_NUM_THREADS=1;OPENBLAS_NUM_THREADS=1")
endif()

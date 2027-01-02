enable_testing()

find_program(BASH bash)
# Keep a single CPU list. Filter the two TB09 cases out of unsupported builds.
set(case_filter)
if(NOT
   (ENABLE_LIBXC
    AND ENABLE_LCAO
    AND ENABLE_MPI))
  set(cpu_list "${CMAKE_CURRENT_SOURCE_DIR}/CASES_CPU.txt")
  set_property(
    DIRECTORY
    APPEND
    PROPERTY CMAKE_CONFIGURE_DEPENDS "${cpu_list}")
  file(STRINGS "${cpu_list}" cpu_cases REGEX "^[^# ]")
  list(FILTER cpu_cases EXCLUDE REGEX "^scf_tb09_")
  list(JOIN cpu_cases "|" cpu_pattern)
  set(case_filter -r "^(${cpu_pattern})$")
endif()

if(ENABLE_ASAN)
  add_test(
    NAME tests_basic_nao_multik_test_with_asan
    COMMAND ${BASH} ../integrate/Autotest.sh -a ${ABACUS_BIN_PATH} -n 2 -s true
            ${case_filter}
    WORKING_DIRECTORY ${ABACUS_TEST_DIR}/tests_basic_nao_multik)
else()
  add_test(
    NAME tests_basic_nao_multik
    COMMAND ${BASH} ../integrate/Autotest.sh -a ${ABACUS_BIN_PATH} -n 4 -j auto
            ${case_filter}
    WORKING_DIRECTORY ${ABACUS_TEST_DIR}/tests_basic_nao_multik)
endif()

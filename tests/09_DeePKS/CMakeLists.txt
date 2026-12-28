enable_testing()

find_program(BASH bash)
if(NOT ENABLE_LIBRI OR NOT ENABLE_LIBXC)
  set_property(
    DIRECTORY
    APPEND
    PROPERTY CMAKE_CONFIGURE_DEPENDS CASES_CPU.txt)
  file(STRINGS CASES_CPU.txt deepks_cases REGEX "^[^#]")
  list(REMOVE_ITEM deepks_cases 26_NO_KP_deepks_out_freq_elec)
  list(JOIN deepks_cases "|" deepks_cases)
  set(deepks_filter -r "^(${deepks_cases})$")
endif()

if(ENABLE_ASAN)
  add_test(
    NAME 09_DeePKS_test_with_asan
    COMMAND ${BASH} ../integrate/Autotest.sh -a ${ABACUS_BIN_PATH} -n 2 -s true
            ${deepks_filter}
    WORKING_DIRECTORY ${ABACUS_TEST_DIR}/09_DeePKS)

else()
  add_test(
    NAME 09_DeePKS
    COMMAND ${BASH} ../integrate/Autotest.sh -a ${ABACUS_BIN_PATH} -n 4 -j auto
            ${deepks_filter}
    WORKING_DIRECTORY ${ABACUS_TEST_DIR}/09_DeePKS)
endif()

find_program(BASH bash)
# Validation-script regressions do not impose a Python configure dependency
# on builds that only use a dedicated output validator.
find_package(Python3 QUIET COMPONENTS Interpreter)
if(Python3_Interpreter_FOUND)
  add_test(
    NAME cli_input_summary
    COMMAND
      ${Python3_EXECUTABLE}
      ${CMAKE_CURRENT_SOURCE_DIR}/validation_tools/check_cli_input_summary.py
      ${ABACUS_BIN_PATH} ${ABACUS_TEST_DIR}/04_FF/20_LJ_dry_run)
  set_tests_properties(cli_input_summary PROPERTIES ENVIRONMENT
                                                    "OMP_NUM_THREADS=1")

  add_test(
    NAME compare_file_test
    COMMAND ${Python3_EXECUTABLE} -m unittest
            validation_tools/test_compare_file.py
    WORKING_DIRECTORY ${ABACUS_TEST_DIR}/integrate)

  add_test(
    NAME catch_properties_test
    COMMAND ${BASH} validation_tools/test_catch_properties.sh
    WORKING_DIRECTORY ${ABACUS_TEST_DIR}/integrate)
else()
  message(
    STATUS
      "Python3 interpreter not found; skipping validation-script regression tests"
  )
endif()

if(ENABLE_ASAN)
  add_test(
    NAME integrated_test_with_asan
    COMMAND ${BASH} Autotest.sh -a ${ABACUS_BIN_PATH} -n 2 -s true
    WORKING_DIRECTORY ${ABACUS_TEST_DIR}/integrate)

else()
  add_test(
    NAME integrated_test
    COMMAND ${BASH} Autotest.sh -a ${ABACUS_BIN_PATH} -n 4 -j auto
    WORKING_DIRECTORY ${ABACUS_TEST_DIR}/integrate)
endif()

# Cheap collector regressions; no ABACUS calculation or finite differences.
find_program(LR_FORCE_TEST_PYTHON python3)
if(LR_FORCE_TEST_PYTHON)
  add_test(
    NAME lr_force_collector
    COMMAND
      ${LR_FORCE_TEST_PYTHON} -m unittest discover -s
      ${CMAKE_CURRENT_SOURCE_DIR}/validation_tools -p test_lr_force_check.py)
  set_tests_properties(lr_force_collector PROPERTIES TIMEOUT 30)
  add_test(
    NAME lr_energy_collector
    COMMAND ${LR_FORCE_TEST_PYTHON} -m unittest discover -s
            ${CMAKE_CURRENT_SOURCE_DIR}/validation_tools -p test_props_ml.py)
  set_tests_properties(lr_energy_collector PROPERTIES TIMEOUT 30)
  add_test(
    NAME md_force_collector
    COMMAND ${LR_FORCE_TEST_PYTHON} -m unittest discover -s
            ${CMAKE_CURRENT_SOURCE_DIR}/validation_tools -p test_props_basic.py)
  set_tests_properties(md_force_collector PROPERTIES TIMEOUT 30)
  add_test(
    NAME dfpt_freq_collector
    COMMAND ${LR_FORCE_TEST_PYTHON} -m unittest discover -s
            ${CMAKE_CURRENT_SOURCE_DIR}/validation_tools -p test_props_dfpt.py)
  set_tests_properties(dfpt_freq_collector PROPERTIES TIMEOUT 30)
endif()

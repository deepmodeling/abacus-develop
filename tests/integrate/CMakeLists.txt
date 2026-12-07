find_program(BASH bash)
# Validation-script regressions do not impose a Python configure dependency
# on builds that only use a dedicated output validator.
find_package(Python3 QUIET COMPONENTS Interpreter)
if(Python3_Interpreter_FOUND)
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
  # One generic expected-failure driver: a case directory plus the
  # exit/status contract. Feature-specific diagnostics stay readable
  # output and are never asserted here.
  add_test(
    NAME expected_failure_validator
    COMMAND
      ${LR_FORCE_TEST_PYTHON} -m unittest discover -s
      ${CMAKE_CURRENT_SOURCE_DIR}/validation_tools -p test_expected_failure.py)
  set_tests_properties(expected_failure_validator PROPERTIES TIMEOUT 30)
  foreach(expected_case displacement efield finite_q displacement_budget
                           inner_displacement inner_position inner_finite_q
                           ground_state session_success displacement_symmetry)
    add_test(
      NAME expected_failure_${expected_case}
      COMMAND
        ${LR_FORCE_TEST_PYTHON}
        ${CMAKE_CURRENT_SOURCE_DIR}/validation_tools/expected_failure.py
        --abacus ${ABACUS_BIN_PATH} --case-dir
        ${CMAKE_CURRENT_SOURCE_DIR}/fixtures/expected_failure/${expected_case}
        --pseudo-dir ${ABACUS_TEST_DIR}/PP_ORB)
    set_tests_properties(expected_failure_${expected_case} PROPERTIES TIMEOUT 150
                                                                       PROCESSORS 1)
  endforeach()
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

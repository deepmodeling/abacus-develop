# Exercise the UPF reader and the solver, beyond the INPUT-only checks.
file(READ "${TEST_ROOT}/PP_ORB/Si_dojo_soc.upf" upf)
# Change only the functional label in the disposable negative-test fixture.
set(functional "TB09")
set(request "${INPUT_CASE} 1")
if(INPUT_CASE STREQUAL "raw_libxc")
  set(functional "mgga_x_tb09")
  set(request "")
endif()
string(REPLACE "functional=\"PBE\"" "functional=\"${functional}\"" upf "${upf}")
file(WRITE "${CASE_DIR}/Si_dojo_soc.upf" "${upf}")
file(WRITE "${CASE_DIR}/INPUT"
     "INPUT_PARAMETERS\nbasis_type lcao\ndft_functional default\n"
     "ks_solver scalapack_gvx\ninit_chg dmr\nread_file_dir ./\n" "${request}\n")
execute_process(
  COMMAND "${MPIEXEC_EXECUTABLE}" ${MPIEXEC_NUMPROC_FLAG} 2 ${MPIEXEC_PREFLAGS}
          "${ABACUS}" ${MPIEXEC_POSTFLAGS}
  WORKING_DIRECTORY "${CASE_DIR}"
  RESULT_VARIABLE result
  OUTPUT_VARIABLE output
  ERROR_VARIABLE error
  TIMEOUT 30)
if(NOT "${result}" STREQUAL "1"
   OR NOT output MATCHES "Set dft_functional TB09 explicitly in INPUT")
  message(
    FATAL_ERROR
      "Expected implicit TB09 to be rejected for ${INPUT_CASE}, got ${result}:\n${output}\n${error}"
  )
endif()

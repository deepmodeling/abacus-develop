find_program(SDFT_WFC_PYTHON NAMES python3)
# File-record layout, coefficient counts and empty-group liveness cannot be
# expressed by Autotest's scalar result.ref. Use dedicated INPUT fixtures.
if(SDFT_WFC_PYTHON AND MPIEXEC_EXECUTABLE)
  if(USE_CUDA OR USE_ROCM)
    set(wfc_device gpu)
  else()
    set(wfc_device cpu)
  endif()
  foreach(ranks 1 2)
    foreach(format 1 2)
      set(case_name ${wfc_device}_${ranks}_${format})
      add_test(
        NAME SDFT_WFC_${case_name}
        COMMAND
          ${SDFT_WFC_PYTHON}
          ${CMAKE_CURRENT_SOURCE_DIR}/../integrate/validation_tools/check_sdft_wfc.py
          --binary ${ABACUS_BIN_PATH} --fixture
          ${CMAKE_CURRENT_SOURCE_DIR}/wfc_output/${case_name} --ranks ${ranks})
      string(REPLACE ";" " " wfc_preflags "${MPIEXEC_PREFLAGS}")
      string(REPLACE ";" " " wfc_postflags "${MPIEXEC_POSTFLAGS}")
      set_tests_properties(
        SDFT_WFC_${case_name}
        PROPERTIES
          PROCESSORS
          ${ranks}
          TIMEOUT
          150
          LABELS
          "SDFT_WFC"
          ENVIRONMENT
          "OMP_NUM_THREADS=1;OPENBLAS_NUM_THREADS=1;ABACUS_MPIEXEC=${MPIEXEC_EXECUTABLE};ABACUS_MPIEXEC_NUMPROC_FLAG=${MPIEXEC_NUMPROC_FLAG};ABACUS_MPIEXEC_PREFLAGS=${wfc_preflags};ABACUS_MPIEXEC_POSTFLAGS=${wfc_postflags}"
      )
      if(wfc_device STREQUAL "gpu")
        set_tests_properties(SDFT_WFC_${case_name} PROPERTIES RESOURCE_LOCK
                                                              sdft_fast_gpu)
      endif()
    endforeach()
  endforeach()
endif()

if(SDFT_WFC_PYTHON
   AND MPIEXEC_EXECUTABLE
   AND NOT (USE_CUDA OR USE_ROCM))
  add_test(
    NAME SDFT_WFC_IO_FAILURE
    COMMAND
      ${SDFT_WFC_PYTHON}
      ${CMAKE_CURRENT_SOURCE_DIR}/../integrate/validation_tools/check_sdft_wfc.py
      --binary ${ABACUS_BIN_PATH} --fixture
      ${CMAKE_CURRENT_SOURCE_DIR}/wfc_output/cpu_io_failure --ranks 2
      --expect-io-failure)
  set_tests_properties(
    SDFT_WFC_IO_FAILURE
    PROPERTIES
      PROCESSORS
      2
      TIMEOUT
      150
      LABELS
      "SDFT_WFC"
      ENVIRONMENT
      "OMP_NUM_THREADS=1;OPENBLAS_NUM_THREADS=1;ABACUS_MPIEXEC=${MPIEXEC_EXECUTABLE};ABACUS_MPIEXEC_NUMPROC_FLAG=${MPIEXEC_NUMPROC_FLAG};ABACUS_MPIEXEC_PREFLAGS=${wfc_preflags};ABACUS_MPIEXEC_POSTFLAGS=${wfc_postflags}"
  )
endif()

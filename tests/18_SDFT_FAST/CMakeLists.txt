# Autotest owns scalar checks; the helper adds full DOS and expected-failure checks.
find_program(SDFT_FAST_PYTHON NAMES python3)
find_program(SDFT_FAST_BASH NAMES bash)
if(SDFT_FAST_PYTHON
   AND SDFT_FAST_BASH
   AND MPIEXEC_EXECUTABLE)
  function(sdft_fast_case name ranks device)
    add_test(
      NAME SDFT_FAST_${name}
      COMMAND
        ${SDFT_FAST_PYTHON}
        ${CMAKE_CURRENT_SOURCE_DIR}/../integrate/validation_tools/check_sdft_fast.py
        --binary ${ABACUS_BIN_PATH} --fixture
        ${CMAKE_CURRENT_SOURCE_DIR}/${name} --ranks ${ranks} --timeout 240)
    set_tests_properties(
      SDFT_FAST_${name}
      PROPERTIES
        PROCESSORS
        ${ranks}
        TIMEOUT
        250
        LABELS
        "SDFT_FAST;${device}"
        ENVIRONMENT
        "OMP_NUM_THREADS=1;OPENBLAS_NUM_THREADS=1;ABACUS_MPIEXEC=${MPIEXEC_EXECUTABLE};ABACUS_MPIEXEC_NUMPROC_FLAG=${MPIEXEC_NUMPROC_FLAG}"
    )
    string(REPLACE ";" " " preflags "${MPIEXEC_PREFLAGS}")
    string(REPLACE ";" " " postflags "${MPIEXEC_POSTFLAGS}")
    set_property(
      TEST SDFT_FAST_${name}
      APPEND
      PROPERTY ENVIRONMENT "ABACUS_MPIEXEC_PREFLAGS=${preflags}"
               "ABACUS_MPIEXEC_POSTFLAGS=${postflags}")
    if(device STREQUAL "GPU")
      set_tests_properties(SDFT_FAST_${name} PROPERTIES RESOURCE_LOCK
                                                        sdft_fast_gpu)
    endif()
  endfunction()
  if(USE_CUDA OR USE_ROCM)
    sdft_fast_case(07_C1400_GPU 1 GPU)
    sdft_fast_case(08_C1400_GPU_MPI 2 GPU)
  else()
    # Invalid input is an expected failure, outside Autotest's scalar references.
    add_test(
      NAME SDFT_FAST_DOS_INPUTS
      COMMAND
        ${SDFT_FAST_PYTHON}
        ${CMAKE_CURRENT_SOURCE_DIR}/../integrate/validation_tools/check_sdft_dos_inputs.py
        --binary ${ABACUS_BIN_PATH} --fixtures
        ${CMAKE_CURRENT_SOURCE_DIR}/dos_inputs)
    set_tests_properties(
      SDFT_FAST_DOS_INPUTS
      PROPERTIES TIMEOUT 120 LABELS "SDFT_FAST;CPU" ENVIRONMENT
                 "OMP_NUM_THREADS=1;OPENBLAS_NUM_THREADS=1")
    sdft_fast_case(01_C09_KS 1 CPU)
    sdft_fast_case(02_C348_MDFT 1 CPU)
    sdft_fast_case(03_C1400_SDFT 1 CPU)
    sdft_fast_case(04_C348_METHOD1_MPI 2 CPU)
    sdft_fast_case(05_C1400_KPOOL_BAND_MPI 4 CPU)
    sdft_fast_case(06_C1400_EMPTY_MPI 4 CPU)
    sdft_fast_case(09_C1400_LOW_DOS 1 CPU)
  endif()
endif()

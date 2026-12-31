# The consumer check requires the external Wannier90 and postw90 executables.
find_program(WANNIER90_EXECUTABLE wannier90.x)
find_program(POSTW90_EXECUTABLE postw90.x)
if(ENABLE_LCAO
   AND ENABLE_MPI
   AND MPIEXEC_EXECUTABLE)
  find_package(Python3 QUIET COMPONENTS Interpreter NumPy)
  if(Python3_NumPy_FOUND)
    add_test(
      NAME 03_NAO_wannier_amn
      COMMAND
        ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/tests/check_wannier_amn.py
        ${MPIEXEC_EXECUTABLE} ${MPIEXEC_NUMPROC_FLAG} 2 ${MPIEXEC_PREFLAGS}
        ${ABACUS_BIN_PATH} ${MPIEXEC_POSTFLAGS})
    set_tests_properties(
      03_NAO_wannier_amn PROPERTIES PROCESSORS 2 TIMEOUT 300 ENVIRONMENT
                                    "OMP_NUM_THREADS=1")
  endif()
  if(Python3_NumPy_FOUND
     AND WANNIER90_EXECUTABLE
     AND POSTW90_EXECUTABLE)
    add_test(
      NAME 03_NAO_wannier_spn
      COMMAND
        ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/tests/check_wannier_spn.py
        ${WANNIER90_EXECUTABLE} ${POSTW90_EXECUTABLE} ${MPIEXEC_EXECUTABLE}
        ${MPIEXEC_NUMPROC_FLAG} 4 ${MPIEXEC_PREFLAGS} ${ABACUS_BIN_PATH}
        ${MPIEXEC_POSTFLAGS})
    set_tests_properties(
      03_NAO_wannier_spn PROPERTIES PROCESSORS 4 TIMEOUT 300 ENVIRONMENT
                                    "OMP_NUM_THREADS=1")
  endif()
endif()

addtest(
  TARGET MODULE_PW_pw_basis_sup
  LIBS parameter planewave base device
  SOURCES test_pw_basis_sup.cpp)

if(ENABLE_MPI)
  add_test(
    NAME MODULE_PW_pw_basis_sup_mpi_3np
    COMMAND ${MPIEXEC_EXECUTABLE} ${MPIEXEC_NUMPROC_FLAG} 3 ${MPIEXEC_PREFLAGS}
            $<TARGET_FILE:MODULE_PW_pw_basis_sup> ${MPIEXEC_POSTFLAGS})
  set_tests_properties(
    MODULE_PW_pw_basis_sup_mpi_3np
    PROPERTIES ENVIRONMENT
               "OMP_NUM_THREADS=1;OPENBLAS_NUM_THREADS=1;MKL_NUM_THREADS=1")

  add_test(
    NAME MODULE_PW_pw_basis_sup_mpi_4np
    COMMAND ${MPIEXEC_EXECUTABLE} ${MPIEXEC_NUMPROC_FLAG} 4 ${MPIEXEC_PREFLAGS}
            $<TARGET_FILE:MODULE_PW_pw_basis_sup> ${MPIEXEC_POSTFLAGS})
  set_tests_properties(
    MODULE_PW_pw_basis_sup_mpi_4np
    PROPERTIES ENVIRONMENT
               "OMP_NUM_THREADS=1;OPENBLAS_NUM_THREADS=1;MKL_NUM_THREADS=1")
endif()

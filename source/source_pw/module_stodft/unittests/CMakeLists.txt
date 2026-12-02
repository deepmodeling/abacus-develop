abacus_disable_feature_definitions(__MPI)
abacus_disable_feature_definitions(__CUDA)
abacus_disable_feature_definitions(__ROCM)
abacus_disable_feature_definitions(__EXX)

# Regression test for the Lanczos estimate of the spectral interval that the
# SDFT Chebyshev expansions are built on.
AddTest(TARGET MODULE_PW_STO_SPECTRAL_BOUNDS_UTs LIBS base device SOURCES
        test_sto_spectral_bounds.cpp ../sto_spectral_bounds.cpp)

# Rigorous bracket of the interval: the extremes of the nonlocal operator are exact
# eigenvalues of a finite-rank operator, so they are checked against the explicit matrix.
AddTest(TARGET MODULE_PW_STO_NONLOCAL_BOUNDS_UTs LIBS base device SOURCES
        test_sto_nonlocal_bounds.cpp ../sto_spectral_bounds.cpp)

if(ENABLE_MPI)
  AddTest(TARGET MODULE_PW_STO_SPECTRAL_BOUNDS_MPI_UTs
          KEEP_FEATURE_DEFINITIONS __MPI
          LIBS base device
          SOURCES test_sto_spectral_bounds_mpi.cpp ../sto_spectral_bounds.cpp)
  set_tests_properties(MODULE_PW_STO_SPECTRAL_BOUNDS_MPI_UTs PROPERTIES
    TIMEOUT 30 ENVIRONMENT "OMP_NUM_THREADS=1;OPENBLAS_NUM_THREADS=1")
  add_test(NAME MODULE_PW_STO_SPECTRAL_BOUNDS_MPI_2_UTs
    COMMAND ${MPIEXEC_EXECUTABLE} ${MPIEXEC_NUMPROC_FLAG} 2 ${MPIEXEC_PREFLAGS}
            $<TARGET_FILE:MODULE_PW_STO_SPECTRAL_BOUNDS_MPI_UTs> ${MPIEXEC_POSTFLAGS})
  set_tests_properties(MODULE_PW_STO_SPECTRAL_BOUNDS_MPI_2_UTs PROPERTIES
    PROCESSORS 2 TIMEOUT 30 ENVIRONMENT "OMP_NUM_THREADS=1;OPENBLAS_NUM_THREADS=1")
endif()

AddTest(TARGET MODULE_PW_STO_FUNC_UTs LIBS parameter base device SOURCES
        test_sto_func.cpp ../sto_func.cpp ../../../source_estate/occupy.cpp)


AddTest(TARGET MODULE_PW_STO_MATH_UTs LIBS base device SOURCES test_sto_math.cpp)

abacus_disable_feature_definitions(__MPI)
abacus_copy_test_files(support data)

# Retain the existing MPI-build scope of unrelated unit-test targets.
if(ENABLE_MPI)
  addtest(
    TARGET MODULE_BASE_csr_reader
    LIBS parameter base device
    SOURCES test_csr_file_reader.cpp test_csr_reader.cpp)

  addtest(
    TARGET MODULE_BASE_filename
    LIBS parameter base device
    SOURCES test_filename.cpp)

  addtest(
    TARGET MODULE_BASE_integral
    LIBS parameter base device
    SOURCES test_math_integral.cpp test_math_integral_quadrature.cpp)

  addtest(
    TARGET MODULE_BASE_net_force
    LIBS parameter base device
    SOURCES test_mathzone.cpp)

  addtest(
    TARGET MODULE_BASE_matrix_overflow
    LIBS parameter base device
    SOURCES test_matrix.cpp)

  addtest(
    TARGET MODULE_BASE_complexmatrix_overflow
    LIBS parameter base device
    SOURCES test_complexmatrix.cpp)

  addtest(
    TARGET MODULE_BASE_memory_budget
    LIBS parameter base device
    SOURCES test_memory_budget.cpp)

  addtest(
    TARGET MODULE_BASE_sph_bessel_workspace
    LIBS parameter
    SOURCES test_sph_bessel_rec_d2.cpp ../sph_bessel_rec_d2.cpp
            ../memory_recorder.cpp ../global_variable.cpp)

endif()

addtest(
  TARGET MODULE_BASE_parallel_shared_memory
  LIBS parameter base device
  KEEP_FEATURE_DEFINITIONS __MPI
  SOURCES test_parallel_shared_memory.cpp)

set_tests_properties(
  MODULE_BASE_parallel_shared_memory
  PROPERTIES
    ENVIRONMENT
    "OMP_NUM_THREADS=1;OPENBLAS_NUM_THREADS=1;MKL_NUM_THREADS=1;GTEST_FILTER=-*RequiredShared*"
)

if(ENABLE_MPI)
  add_test(
    NAME MODULE_BASE_parallel_shared_memory_mpi
    COMMAND
      ${MPIEXEC_EXECUTABLE} ${MPIEXEC_NUMPROC_FLAG} 2 ${MPIEXEC_PREFLAGS}
      $<TARGET_FILE:MODULE_BASE_parallel_shared_memory> ${MPIEXEC_POSTFLAGS}
      --gtest_filter=*RequiredShared*)
  set_tests_properties(
    MODULE_BASE_parallel_shared_memory_mpi
    PROPERTIES ENVIRONMENT
               "OMP_NUM_THREADS=1;OPENBLAS_NUM_THREADS=1;MKL_NUM_THREADS=1")

  addtest(
    TARGET MODULE_BASE_parallel_reduce
    LIBS parameter base device
    KEEP_FEATURE_DEFINITIONS __MPI
    SOURCES test_parallel_reduce.cpp)

  addtest(
    TARGET MODULE_BASE_parallel_common
    LIBS parameter base device
    KEEP_FEATURE_DEFINITIONS __MPI
    SOURCES test_parallel_common.cpp)

  add_test(
    NAME MODULE_BASE_parallel_reduce_mpi
    COMMAND ${MPIEXEC_EXECUTABLE} ${MPIEXEC_NUMPROC_FLAG} 4 ${MPIEXEC_PREFLAGS}
            $<TARGET_FILE:MODULE_BASE_parallel_reduce> ${MPIEXEC_POSTFLAGS})
  set_tests_properties(
    MODULE_BASE_parallel_reduce_mpi
    PROPERTIES ENVIRONMENT
               "OMP_NUM_THREADS=1;OPENBLAS_NUM_THREADS=1;MKL_NUM_THREADS=1")

  add_test(
    NAME MODULE_BASE_parallel_common_mpi
    COMMAND ${MPIEXEC_EXECUTABLE} ${MPIEXEC_NUMPROC_FLAG} 3 ${MPIEXEC_PREFLAGS}
            $<TARGET_FILE:MODULE_BASE_parallel_common> ${MPIEXEC_POSTFLAGS})
  set_tests_properties(
    MODULE_BASE_parallel_common_mpi
    PROPERTIES ENVIRONMENT
               "OMP_NUM_THREADS=1;OPENBLAS_NUM_THREADS=1;MKL_NUM_THREADS=1")
endif()

if(ENABLE_MPI)
  addtest(
    TARGET MODULE_BASE_parallel_domain_grid
    SOURCES test_parallel_domain_grid.cpp ../test/mpi_test_main.cpp
    LIBS parameter MPI::MPI_CXX base device
    KEEP_FEATURE_DEFINITIONS __MPI)

  add_test(
    NAME MODULE_BASE_parallel_domain_grid_parallel
    COMMAND mpirun -np 4 "$<TARGET_FILE:MODULE_BASE_parallel_domain_grid>"
    WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR})
endif()

addtest(TARGET MODULE_BASE_omp_thread_guard SOURCES test_omp_thread_guard.cpp)

addtest(
  TARGET MODULE_BASE_math_sphbes
  LIBS parameter
  SOURCES test_math_sphbes.cpp ../math_sphbes.cpp)

addtest(
  TARGET MODULE_BASE_math_sort
  LIBS parameter
  SOURCES test_math_sort.cpp ../math_sort.cpp ../timer.cpp)

addtest(
  TARGET MODULE_BASE_math_ylmreal
  LIBS parameter base device
  SOURCES test_math_ylmreal.cpp)

addtest(TARGET MODULE_BASE_opt_dcsrch SOURCES test_opt_dcsrch.cpp
                                              ../opt_dcsrch.cpp)

if(ENABLE_GOOGLEBENCH)
  addtest(
    TARGET MODULE_BASE_perf_sphbes
    LIBS parameter
    SOURCES test_perf_sphbes.cpp ../math_sphbes.cpp)
endif()

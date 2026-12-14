abacus_disable_feature_definitions(__CUDA)
abacus_disable_feature_definitions(__ROCM)
abacus_disable_feature_definitions(__EXX)

if(ENABLE_CUSOLVERMP AND CMAKE_SYSTEM_NAME STREQUAL "Linux")
  addtest(
    TARGET MODULE_HSOLVER_cusolvermp_lifecycle
    LIBS base
         device
         psi
         parameter
         container
         cusolverMp::cusolverMp
         NCCL::NCCL
         CUDA::cudart
         CUDA::cublas
         CUDA::cusolver
    SOURCES test_diago_cusolvermp.cpp ../../diago_cusolvermp.cpp
            ../cuda/diag_cusolvermp.cu
    KEEP_FEATURE_DEFINITIONS __CUDA)
  if(ENABLE_CUBLASMP)
    target_sources(MODULE_HSOLVER_cusolvermp_lifecycle
                   PRIVATE ../cublasmp_context.cpp test_cublasmp_context.cpp)
    target_link_libraries(MODULE_HSOLVER_cusolvermp_lifecycle
                          PRIVATE cublasMp::cublasMp)
    target_link_options(
      MODULE_HSOLVER_cusolvermp_lifecycle PRIVATE
      "LINKER:--wrap=cublasMpCreate" "LINKER:--wrap=cublasMpDestroy")
  endif()
  target_link_options(
    MODULE_HSOLVER_cusolvermp_lifecycle PRIVATE
    "LINKER:--wrap=cusolverMpCreate" "LINKER:--wrap=cusolverMpDestroy"
    "LINKER:--wrap=cudaMalloc")
  set_tests_properties(
    MODULE_HSOLVER_cusolvermp_lifecycle
    PROPERTIES SKIP_RETURN_CODE 77 TIMEOUT 120 ENVIRONMENT "OMP_NUM_THREADS=1")
  add_test(
    NAME MODULE_HSOLVER_cusolvermp_lifecycle_mpi
    COMMAND
      ${MPIEXEC_EXECUTABLE} ${MPIEXEC_NUMPROC_FLAG} 2 ${MPIEXEC_PREFLAGS}
      $<TARGET_FILE:MODULE_HSOLVER_cusolvermp_lifecycle> ${MPIEXEC_POSTFLAGS})
  set_tests_properties(
    MODULE_HSOLVER_cusolvermp_lifecycle_mpi
    PROPERTIES PROCESSORS
               2
               SKIP_RETURN_CODE
               77
               TIMEOUT
               120
               ENVIRONMENT
               "OMP_NUM_THREADS=1")
  find_program(CUSOLVERMP_TEST_PYTHON NAMES python3)
  if(CUSOLVERMP_TEST_PYTHON)
    add_test(
      NAME MODULE_HSOLVER_cusolvermp_rank_local_exit
      COMMAND
        ${CUSOLVERMP_TEST_PYTHON}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_cusolvermp_exit.py
        ${MPIEXEC_EXECUTABLE} ${MPIEXEC_NUMPROC_FLAG} 2 ${MPIEXEC_PREFLAGS}
        $<TARGET_FILE:MODULE_HSOLVER_cusolvermp_lifecycle>
        --gtest_also_run_disabled_tests
        --gtest_filter=CusolvermpLifecycle.DISABLED_RankLocalAllocationFailure
        ${MPIEXEC_POSTFLAGS})
    set_tests_properties(
      MODULE_HSOLVER_cusolvermp_rank_local_exit
      PROPERTIES PROCESSORS
                 2
                 SKIP_RETURN_CODE
                 77
                 TIMEOUT
                 40
                 ENVIRONMENT
                 "OMP_NUM_THREADS=1")
  endif()
endif()

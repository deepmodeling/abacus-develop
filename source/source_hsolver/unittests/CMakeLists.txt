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
    SOURCES test_diago_cusolvermp.cpp ../diago_cusolvermp.cpp
            ../kernels/cuda/diag_cusolvermp.cu
    KEEP_FEATURE_DEFINITIONS __CUDA)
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

if(USE_CUDA AND ENABLE_LCAO)
  addtest(
    TARGET MODULE_HSOLVER_direct_dm
    LIBS CUDA::cudart CUDA::cublas CUDA::cusolver
    SOURCES test_diag_cusolver.cpp ../kernels/cuda/diag_cusolver.cu
    KEEP_FEATURE_DEFINITIONS __CUDA)
  if(CMAKE_SYSTEM_NAME STREQUAL "Linux")
    addtest(
      TARGET MODULE_HSOLVER_direct_dm_failures
      LIBS CUDA::cudart CUDA::cublas CUDA::cusolver
      SOURCES test_diag_cusolver_failures.cpp ../kernels/cuda/diag_cusolver.cu
      KEEP_FEATURE_DEFINITIONS __CUDA)
    target_link_options(
      MODULE_HSOLVER_direct_dm_failures PRIVATE "LINKER:--wrap=cudaMalloc"
      "LINKER:--wrap=cudaMemcpy" "LINKER:--wrap=cublasDgemm_v2")
  endif()
endif()

set(DAV_SUBSPACE_TEST_SOURCES test_diago_dav_subspace.cpp
                              ../diago_dav_subspace.cpp)
set(DAV_SUBSPACE_TEST_LIBS parameter base device container psi)
if(ENABLE_MPI)
  list(APPEND DAV_SUBSPACE_TEST_SOURCES ../diag_hs_para.cpp
       ../diago_pxxxgvx.cpp ../diago_scalapack.cpp)
  if(ENABLE_ELPA)
    list(APPEND DAV_SUBSPACE_TEST_SOURCES ../diago_elpa.cpp)
    list(APPEND DAV_SUBSPACE_TEST_LIBS genelpa ELPA::ELPA)
  endif()
endif()
addtest(
  TARGET MODULE_HSOLVER_dav_subspace
  LIBS ${DAV_SUBSPACE_TEST_LIBS}
  SOURCES ${DAV_SUBSPACE_TEST_SOURCES})
if(ENABLE_MPI)
  add_test(
    NAME MODULE_HSOLVER_dav_subspace_parallel
    COMMAND
      ${MPIEXEC_EXECUTABLE} ${MPIEXEC_NUMPROC_FLAG} 2 ${MPIEXEC_PREFLAGS}
      $<TARGET_FILE:MODULE_HSOLVER_dav_subspace>
      --gtest_filter=DavSubspaceTest/0.*:DavSubspace.* ${MPIEXEC_POSTFLAGS})
  set_tests_properties(MODULE_HSOLVER_dav_subspace_parallel
                       PROPERTIES PROCESSORS 2 TIMEOUT 120)
endif()

set(LOBPCG_TEST_SOURCES
    ../diago_lobpcg.cpp ../lobpcg_subspace.cpp ../lobpcg_recovery.cpp
    ../dense_eigensolver.cpp ../module_linalg/linear_algebra.cpp
    ../../source_basis/module_pw/test/test_tool.cpp)
addtest(
  TARGET MODULE_HSOLVER_lobpcg
  LIBS parameter base psi device container
  SOURCES test_diago_lobpcg.cpp test_dense_eigensolver.cpp
          ${LOBPCG_TEST_SOURCES})

if(USE_CUDA OR USE_ROCM)
  addtest(
    TARGET MODULE_HSOLVER_lobpcg_gpu
    KEEP_FEATURE_DEFINITIONS __CUDA __ROCM
    LIBS parameter base psi device container
    SOURCES test_diago_lobpcg.cpp ${LOBPCG_TEST_SOURCES}
            test_dense_eigensolver.cpp
            ../module_linalg/unittests/test_linear_algebra.cpp)
  set_tests_properties(MODULE_HSOLVER_lobpcg_gpu PROPERTIES SKIP_RETURN_CODE 77)
  addtest(
    TARGET MODULE_HSOLVER_dav_subspace_gpu
    LIBS ${DAV_SUBSPACE_TEST_LIBS}
    SOURCES ${DAV_SUBSPACE_TEST_SOURCES}
    KEEP_FEATURE_DEFINITIONS __CUDA __ROCM)
  target_compile_definitions(MODULE_HSOLVER_dav_subspace_gpu
                             PRIVATE ABACUS_DAV_GPU_TEST)
  if(USE_CUDA)
    addtest(
      TARGET MODULE_HSOLVER_fixed_overlap_gpu
      LIBS parameter base device cusolver cublas
      KEEP_FEATURE_DEFINITIONS __CUDA
      SOURCES test_fixed_overlap.cpp)
  endif()
endif()

if(ENABLE_MPI)
  addtest(
    TARGET MODULE_HSOLVER_parak2d_test
    LIBS parameter base device MPI::MPI_CXX
    SOURCES test_parallel_k2d.cpp ../parallel_k2d.cpp
            ../../source_cell/parallel_kpoints.cpp)
  addtest(
    TARGET MODULE_HSOLVER_bpcg
    LIBS parameter base psi device container
    SOURCES test_diago_bpcg.cpp ../diago_bpcg.cpp ../para_lin_tf.cpp
            ../diago_iter_assist.cpp
            ../../source_basis/module_pw/test/test_tool.cpp)
  addtest(
    TARGET MODULE_HSOLVER_cg
    LIBS parameter base psi device container
    SOURCES test_diago_cg.cpp ../diago_cg.cpp ../diago_iter_assist.cpp
            ../diag_const_nums.cpp
            ../../source_basis/module_pw/test/test_tool.cpp)
  addtest(
    TARGET MODULE_HSOLVER_cg_float
    LIBS parameter base psi device container
    SOURCES test_diago_cg_float.cpp ../diago_cg.cpp ../diago_iter_assist.cpp
            ../diag_const_nums.cpp
            ../../source_basis/module_pw/test/test_tool.cpp)
  addtest(
    TARGET MODULE_HSOLVER_dav
    LIBS parameter base psi device
    SOURCES test_diago_david_double.cpp ../diago_david.cpp
            ../diago_iter_assist.cpp ../diag_const_nums.cpp
            ../../source_basis/module_pw/test/test_tool.cpp)
  addtest(
    TARGET MODULE_HSOLVER_dav_float
    LIBS parameter base psi device
    SOURCES test_diago_david_float.cpp ../diago_david.cpp
            ../diago_iter_assist.cpp ../diag_const_nums.cpp
            ../../source_basis/module_pw/test/test_tool.cpp)
  if(ENABLE_LCAO)
    addtest(
      TARGET MODULE_HSOLVER_cg_real
      LIBS parameter base psi device container
      SOURCES test_diago_cg_float.cpp ../diago_cg.cpp ../diago_iter_assist.cpp
              ../diag_const_nums.cpp
              ../../source_basis/module_pw/test/test_tool.cpp)
    addtest(
      TARGET MODULE_HSOLVER_dav_real
      LIBS parameter base psi device
      SOURCES test_diago_david_real.cpp ../diago_david.cpp
              ../diago_iter_assist.cpp ../diag_const_nums.cpp
              ../../source_basis/module_pw/test/test_tool.cpp)
  endif()

  addtest(
    TARGET MODULE_HSOLVER_base
    LIBS parameter psi device base
    SOURCES test_hsolver.cpp ../hsolver.cpp)

  addtest(
    TARGET MODULE_HSOLVER_pw
    LIBS parameter psi device base container symmetry
    SOURCES test_hsolver_pw.cpp
            ../hsolver_pw.cpp
            ../hsolver_lcaopw.cpp
            ../diago_bpcg.cpp
            ../diago_dav_subspace.cpp
            ../diago_ppcg.cpp
            ../ppcg_vectors.cpp
            ../ppcg_projection.cpp
            ../ppcg_subspace.cpp
            ../ppcg_recovery.cpp
            ../ppcg_ritz.cpp
            ../ppcg_residual.cpp
            ../diago_lobpcg.cpp
            ../lobpcg_subspace.cpp
            ../lobpcg_recovery.cpp
            ../dense_eigensolver.cpp
            ../module_linalg/linear_algebra.cpp
            ../diag_const_nums.cpp
            ../diago_params.cpp
            ../diago_iter_assist.cpp
            ../para_lin_tf.cpp
            ../../source_basis/module_pw/test/test_tool.cpp
            ../../source_estate/elecstate_tools.cpp
            ../../source_estate/occupy.cpp
            ../../source_base/module_fft/fft_bundle.cpp
            ../../source_base/module_fft/fft_cpu.cpp
            ../../source_cell/klist.cpp
            ../../source_cell/klist_io.cpp
            ../../source_cell/parallel_kpoints.cpp
            ../../source_cell/reciprocal_grid.cpp)

  if(ENABLE_LCAO)
    # DSP build without C_PACK: diago_lapack.cpp then needs the zhegvx_
    # fallback for cpack_zhegvx_driver.
    if(USE_DSP AND NOT MT_CPACK_DIR)
      set(_dsp_cpack_fallback_src ../cpack_zhegvx_fallback.cpp)
    endif()
    if(TARGET ELPA::ELPA)
      addtest(
        TARGET MODULE_HSOLVER_LCAO
        LIBS parameter ELPA::ELPA base genelpa psi device
        SOURCES test_diago_lcao.cpp
                ../diago_elpa.cpp
                ../diago_elpa_native.cpp
                ../module_linalg/matrix_block_ops.cpp
                ../diago_scalapack.cpp
                ../diago_lapack.cpp
                ${_dsp_cpack_fallback_src})
    else()
      addtest(
        TARGET MODULE_HSOLVER_LCAO
        LIBS parameter base psi device
        SOURCES test_diago_lcao.cpp ../diago_scalapack.cpp ../diago_lapack.cpp
                ${_dsp_cpack_fallback_src})
    endif()

    set(lcao_sk_cut_test_sources
        test_diag_sk_cut.cpp
        ../diag_sk_cut.cpp
        ../diag_lcao.cpp
        ../module_linalg/overlap_spectrum.cpp
        ../module_linalg/matrix_block_ops.cpp
        ../diago_scalapack.cpp
        ../diago_lapack.cpp
        ${_dsp_cpack_fallback_src})
    set(lcao_sk_cut_test_libs parameter base psi device)
    if(TARGET ELPA::ELPA)
      list(APPEND lcao_sk_cut_test_sources ../diago_elpa.cpp
           ../diago_elpa_native.cpp)
      list(APPEND lcao_sk_cut_test_libs ELPA::ELPA genelpa)
    endif()
    addtest(
      TARGET MODULE_HSOLVER_LCAO_sk_cut
      LIBS ${lcao_sk_cut_test_libs}
      SOURCES ${lcao_sk_cut_test_sources})
    add_test(
      NAME MODULE_HSOLVER_LCAO_sk_cut_parallel
      COMMAND
        ${MPIEXEC_EXECUTABLE} ${MPIEXEC_NUMPROC_FLAG} 4 ${MPIEXEC_PREFLAGS}
        $<TARGET_FILE:MODULE_HSOLVER_LCAO_sk_cut> ${MPIEXEC_POSTFLAGS})
    set_tests_properties(MODULE_HSOLVER_LCAO_sk_cut_parallel
                         PROPERTIES PROCESSORS 4)
    if(TARGET PEXSI::PEXSI)
      addtest(
        TARGET MODULE_HSOLVER_LCAO_PEXSI
        LIBS parameter PEXSI::PEXSI base psi device pexsi
        SOURCES test_diago_pexsi.cpp ../diago_pexsi.cpp
                ../../source_basis/module_ao/parallel_orbitals.cpp)
    endif()
  endif()
  if(USE_CUDA)
    addtest(
      TARGET MODULE_HSOLVER_LCAO_cusolver
      LIBS parameter base psi device
      SOURCES test_diago_cusolver.cpp ../diago_cusolver.cpp
              ../diago_scalapack.cpp ../kernels/hegvd_op.cpp
              ../kernels/cuda/diag_cusolver.cu)
    target_compile_definitions(MODULE_HSOLVER_LCAO_cusolver PRIVATE __CUDA)
  endif()
endif()

addtest(
  TARGET MODULE_HSOLVER_ppcg
  LIBS parameter base psi device container
  SOURCES test_diago_ppcg.cpp
          test_diago_ppcg_trace.cpp
          test_diago_ppcg_regression.cpp
          ../diago_ppcg.cpp
          ../ppcg_vectors.cpp
          ../ppcg_projection.cpp
          ../ppcg_subspace.cpp
          ../ppcg_recovery.cpp
          ../ppcg_ritz.cpp
          ../ppcg_residual.cpp
          ../../source_basis/module_pw/test/test_tool.cpp)

addtest(
  TARGET MODULE_HSOLVER_ppcg_float
  LIBS parameter base psi device container
  SOURCES test_diago_ppcg_float.cpp
          ../diago_ppcg.cpp
          ../ppcg_vectors.cpp
          ../ppcg_projection.cpp
          ../ppcg_subspace.cpp
          ../ppcg_recovery.cpp
          ../ppcg_ritz.cpp
          ../ppcg_residual.cpp
          ../../source_basis/module_pw/test/test_tool.cpp)

abacus_copy_test_files(
  H-KPoints-Si2.dat
  H-GammaOnly-Si2.dat
  S-KPoints-Si2.dat
  S-GammaOnly-Si2.dat
  H-KPoints-Si64.dat
  H-GammaOnly-Si64.dat
  S-KPoints-Si64.dat
  S-GammaOnly-Si64.dat
  GammaOnly-Si2-Solution.dat
  GammaOnly-Si64-Solution.dat
  KPoints-Si2-Solution.dat
  KPoints-Si64-Solution.dat
  diago_cg_parallel_test.sh
  diago_david_parallel_test.sh
  diago_lcao_parallel_test.sh
  diago_ppcg_parallel_test.sh
  PEXSI-H-GammaOnly-Si2.dat
  PEXSI-S-GammaOnly-Si2.dat
  PEXSI-DM-GammaOnly-Si2.dat
  diago_pexsi_parallel_test.sh
  parallel_k2d_test.sh)

if(ENABLE_MPI)
  if(TARGET ELPA::ELPA)
    addtest(
      TARGET MODULE_HSOLVER_diago_hs_parallel
      LIBS parameter
           ELPA::ELPA
           base
           device
           MPI::MPI_CXX
           genelpa
           psi
      SOURCES test_diag_hs_para.cpp ../diag_hs_para.cpp ../diago_pxxxgvx.cpp
              ../diago_elpa.cpp ../diago_scalapack.cpp)
  else()
    addtest(
      TARGET MODULE_HSOLVER_diago_hs_parallel
      LIBS parameter base device MPI::MPI_CXX psi
      SOURCES test_diag_hs_para.cpp ../diag_hs_para.cpp ../diago_pxxxgvx.cpp
              ../diago_scalapack.cpp)
  endif()

  addtest(
    TARGET MODULE_HSOLVER_linear_trans
    LIBS parameter base device MPI::MPI_CXX
    SOURCES test_para_lin_tf.cpp ../para_lin_tf.cpp)

  addtest(
    TARGET MODULE_HSOLVER_ppcg_parallel
    LIBS parameter base psi device container MPI::MPI_CXX
    SOURCES test_diago_ppcg_parallel.cpp
            ../diago_ppcg.cpp
            ../ppcg_vectors.cpp
            ../ppcg_projection.cpp
            ../ppcg_subspace.cpp
            ../ppcg_recovery.cpp
            ../ppcg_ritz.cpp
            ../ppcg_residual.cpp
            ../../source_basis/module_pw/test/test_tool.cpp)

  add_test(
    NAME MODULE_HSOLVER_para_linear_trans
    COMMAND mpirun -np 4 "$<TARGET_FILE:MODULE_HSOLVER_linear_trans>"
    WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR})
endif()

find_program(BASH bash)
if(ENABLE_MPI)
  add_test(
    NAME MODULE_HSOLVER_cg_parallel
    COMMAND ${BASH} diago_cg_parallel_test.sh "$<TARGET_FILE:MODULE_HSOLVER_cg>"
            "$<TARGET_FILE:MODULE_HSOLVER_cg_float>"
    WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR})
  add_test(
    NAME MODULE_HSOLVER_parak2d_test_parallel
    COMMAND ${BASH} parallel_k2d_test.sh
            "$<TARGET_FILE:MODULE_HSOLVER_parak2d_test>"
    WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR})
  add_test(
    NAME MODULE_HSOLVER_dav_parallel
    COMMAND
      ${BASH} diago_david_parallel_test.sh "$<TARGET_FILE:MODULE_HSOLVER_dav>"
      "$<TARGET_FILE:MODULE_HSOLVER_dav_float>"
    WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR})
  add_test(
    NAME MODULE_HSOLVER_ppcg_parallel_test
    COMMAND ${BASH} diago_ppcg_parallel_test.sh
            "$<TARGET_FILE:MODULE_HSOLVER_ppcg_parallel>"
    WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR})
  if(ENABLE_LCAO)
    add_test(
      NAME MODULE_HSOLVER_LCAO_parallel
      COMMAND
        ${BASH} diago_lcao_parallel_test.sh "$<TARGET_FILE:MODULE_HSOLVER_LCAO>"
        "$<TARGET_FILE:MODULE_HSOLVER_dav_real>"
        "$<TARGET_FILE:MODULE_HSOLVER_cg_real>"
      WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR})
    if(ENABLE_PEXSI)
      add_test(
        NAME MODULE_HSOLVER_LCAO_PEXSI_parallel
        COMMAND ${BASH} diago_pexsi_parallel_test.sh
                "$<TARGET_FILE:MODULE_HSOLVER_LCAO_PEXSI>"
        WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR})
    endif()
  endif()
endif()

if(ENABLE_LCAO)
  set(DAVIDSON_OWNERSHIP_SOURCES
      test_diago_david.cpp ../diago_david.cpp ../diago_dav_subspace.cpp
      ../diago_cg.cpp ../diago_iter_assist.cpp ../diag_const_nums.cpp)
  set(DAVIDSON_OWNERSHIP_LIBS parameter base psi device container)
  if(ENABLE_MPI)
    list(APPEND DAVIDSON_OWNERSHIP_SOURCES ../diag_hs_para.cpp
         ../diago_pxxxgvx.cpp ../diago_scalapack.cpp)
    if(TARGET ELPA::ELPA)
      list(APPEND DAVIDSON_OWNERSHIP_SOURCES ../diago_elpa.cpp)
      list(APPEND DAVIDSON_OWNERSHIP_LIBS ELPA::ELPA genelpa)
    endif()
  endif()
  addtest(
    TARGET MODULE_HSOLVER_empty_blocks
    LIBS ${DAVIDSON_OWNERSHIP_LIBS}
    SOURCES ${DAVIDSON_OWNERSHIP_SOURCES})
  set_tests_properties(
    MODULE_HSOLVER_empty_blocks
    PROPERTIES TIMEOUT 120 ENVIRONMENT
               "OMP_NUM_THREADS=1;MKL_NUM_THREADS=1;OPENBLAS_NUM_THREADS=1")
  if(ENABLE_MPI)
    add_test(NAME MODULE_HSOLVER_empty_blocks_mpi
             COMMAND ${MPIEXEC_EXECUTABLE} ${MPIEXEC_NUMPROC_FLAG} 4
                     $<TARGET_FILE:MODULE_HSOLVER_empty_blocks>)
    set_tests_properties(
      MODULE_HSOLVER_empty_blocks_mpi
      PROPERTIES PROCESSORS 4 TIMEOUT 120 ENVIRONMENT
                 "OMP_NUM_THREADS=1;MKL_NUM_THREADS=1;OPENBLAS_NUM_THREADS=1")
  endif()
endif()

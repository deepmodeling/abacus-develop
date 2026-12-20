list(
  APPEND
  objects
  diag_const_nums.cpp
  diago_cg.cpp
  diago_david.cpp
  diago_dav_subspace.cpp
  diago_bpcg.cpp
  diago_ppcg.cpp
  ppcg_vectors.cpp
  ppcg_projection.cpp
  ppcg_subspace.cpp
  ppcg_recovery.cpp
  ppcg_ritz.cpp
  ppcg_residual.cpp
  diago_lobpcg.cpp
  lobpcg_subspace.cpp
  lobpcg_recovery.cpp
  dense_eigensolver.cpp
  para_lin_tf.cpp
  hsolver_pw.cpp
  hsolver_lcaopw.cpp
  diago_iter_assist.cpp
  hsolver.cpp
  diago_pxxxgvx.cpp
  diag_hs_para.cpp
  diago_params.cpp)

if(ENABLE_LCAO)
  list(APPEND objects hsolver_lcao.cpp diag_lcao.cpp diag_sk_cut.cpp
       diago_lapack.cpp)
  if(ENABLE_MPI)
    list(APPEND objects diago_scalapack.cpp parallel_k2d.cpp)
  endif()
  if(ENABLE_ELPA)
    list(APPEND objects diago_elpa.cpp diago_elpa_native.cpp)
  endif()

  # DSP build without C_PACK: provide the zhegvx_ fallback for
  # cpack_zhegvx_driver (used by diago_lapack.cpp under __DSP).
  if(USE_DSP AND NOT MT_CPACK_DIR)
    list(APPEND objects cpack_zhegvx_fallback.cpp)
  endif()

  if(USE_CUDA)
    set(cuda_objects ./kernels/hegvd_op.cpp ./kernels/cuda/diag_cusolver.cu
                     diago_cusolver.cpp diago_cusolver.h)
    if(ENABLE_CUSOLVERMP)
      list(APPEND cuda_objects ./kernels/cuda/diag_cusolvermp.cu
           diago_cusolvermp.cpp diago_cusolvermp.h)
    endif()
    if(ENABLE_CUBLASMP)
      list(APPEND cuda_objects ./kernels/cublasmp_context.cpp)
    endif()
    add_library(diag_cusolver OBJECT ${cuda_objects})
    if(ENABLE_COVERAGE)
      add_coverage(diag_cusolver)
    endif()
  endif()

  if(ENABLE_PEXSI)
    list(APPEND objects diago_pexsi.cpp)
    add_subdirectory(module_pexsi)
  endif()

endif()

add_library(hsolver OBJECT ${objects})

if(USE_CUDA
   AND ENABLE_MPI
   AND ENABLE_LCAO)
  target_sources(hsolver PRIVATE dm_cusolver.cpp)
endif()

if(ENABLE_COVERAGE)
  add_coverage(hsolver)
endif()

if(ENABLE_ELPA)
  add_subdirectory(module_genelpa)
endif()

if(BUILD_TESTING)
  add_subdirectory(unittests)
  add_subdirectory(kernels/unittests)
  if(ENABLE_MPI)
    add_subdirectory(kernels/test)
  endif()
  message(STATUS "Building tests")
endif()

add_subdirectory(module_linalg)

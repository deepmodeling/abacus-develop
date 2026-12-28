if(ENABLE_LIBRI)

  add_subdirectory(module_exx_symmetry)

  list(
    APPEND
    objects
    invmat_ri.cpp
    lri_cv_tools.cpp
    matrix_orbs11.cpp
    matrix_orbs21.cpp
    matrix_orbs22.cpp
    ri_2d_comm.cpp
    mix_dmk_2d.cpp
    hybrid_gauge_phase.cpp
    hybrid_image_domain.cpp)

  if(ENABLE_LCAO)
    list(
      APPEND
      objects
      lri_cv.cpp
      conv_coulomb_pot_k.cpp
      smooth_cut_coulomb.cpp
      exx_abfs_ctor_orbs.cpp
      exx_abfs_io.cpp
      exx_abfs_jle.cpp
      abfs_construct_pca.cpp
      exx_opt_orb_print.cpp
      exx_opt_orb.cpp
      gaussian_abfs.cpp
      gaussian_abfs_strain.cpp
      singular_value.cpp
      exx_lri_interface.cpp
      frozen_exchange.cpp
      virtual_bands.cpp
      exx_lri_scf.cpp
      exx_lri_ions.cpp
      exx_distribution.cpp
      exx_lri_detail.cpp
      exx_workspace.cpp
      ri_util.cpp)
  endif()
  add_library(ri OBJECT ${objects})

  if(ENABLE_LCAO AND ENABLE_MPI)
    set(rirs_host_sources ri_rs/config.cpp ri_rs/coulomb_metric.cpp
                          ri_rs/atomic_coulomb.cpp ri_rs/atomic_grid.cpp)
    target_sources(ri PRIVATE ${rirs_host_sources})
    if(USE_CUDA)
      set(rirs_cuda_sources
          ri_rs/bloch_sparse.cu
          ri_rs/coulomb_kernels.cu
          ri_rs/coulomb_projection.cpp
          ri_rs/fine.cu
          ri_rs/local_adjoint.cpp
          ri_rs/local_domains.cpp
          ri_rs/local_fit.cpp
          ri_rs/local_metric.cpp
          ri_rs/local_quadrature.cpp
          ri_rs/transfer.cu)
      target_sources(ri PRIVATE ${rirs_cuda_sources})
      target_link_libraries(ri PUBLIC CUDA::cusparse)
    endif()
  endif()

  if(BUILD_TESTING)
    if(ENABLE_MPI)
      add_subdirectory(unittests)
    endif()
  endif()

  if(ENABLE_COVERAGE)
    add_coverage(ri)
  endif()
endif()

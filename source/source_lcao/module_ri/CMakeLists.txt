if(ENABLE_LIBRI)

  add_subdirectory(module_exx_symmetry)

  list(
    APPEND
    objects
    invmat_ri.cpp
    ewald_tail_utils.cpp
    ewald_mpi_utils.cpp
    ewald_vq_tail.cpp
    ewald_vq_tail_multipole.cpp
    exx_lri_ewald_range.cpp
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
      gaussian_abfs_2d.cpp
      direct_2d_coulomb_grid.cpp
      direct_2d_coulomb_matrix.cpp
      gaussian_abfs_strain.cpp
      singular_value.cpp
      exx_lri_interface.cpp
      exx_lri_scf.cpp
      exx_lri_ions.cpp
      exx_distribution.cpp
      exx_lri_detail.cpp
      exx_workspace.cpp
      ri_util.cpp)
  endif()
  add_library(ri OBJECT ${objects})

  if(BUILD_TESTING)
    if(ENABLE_MPI)
      add_subdirectory(unittests)
    endif()
  endif()

  if(ENABLE_COVERAGE)
    add_coverage(ri)
  endif()
endif()

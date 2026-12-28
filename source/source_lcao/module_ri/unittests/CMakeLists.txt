abacus_disable_feature_definitions(__MLALGO)
abacus_disable_feature_definitions(__CUDA)
abacus_disable_feature_definitions(__ROCM)
addtest(TARGET MODULE_RI_smooth_cut_coulomb SOURCES test_smooth_cut_coulomb.cpp
                                                    ../smooth_cut_coulomb.cpp)
if(ENABLE_LCAO)
  list(TRANSFORM rirs_host_sources PREPEND "../")
  addtest(
    TARGET MODULE_RI_rirs_host
    LIBS base parameter device psi container
    SOURCES ${rirs_host_sources}
            ../../../source_basis/module_nao/real_gaunt_table.cpp
            test_atomic_grid.cpp
            test_bloch.cpp
            test_config.cpp
            test_coulomb_metric.cpp
            test_distribution.cpp
            test_frozen_density.cpp
            test_orbital_grid.cpp
            test_partition.cpp
            test_quadrature.cpp
            test_sampling.cpp
            test_virtual_spectrum.cpp)
  if(USE_CUDA)
    list(TRANSFORM rirs_cuda_sources PREPEND "../")
    if(ENABLE_CUBLASMP)
      list(APPEND rirs_cuda_sources
           ../../../source_hsolver/kernels/cublasmp_context.cpp)
    endif()
    addtest(
      TARGET rirs_gpu
      LIBS base
           parameter
           device
           container
           module_ri_libri_usage
           abacus::link_libs
           CUDA::cusparse
      SOURCES ${rirs_host_sources}
              ${rirs_cuda_sources}
              ../../../source_base/test/mpi_test_main.cpp
              ../../../source_basis/module_ao/orb_atomic_lm.cpp
              ../../../source_basis/module_nao/real_gaunt_table.cpp
              test_local_metric.cpp
              test_partition.cpp
              test_bloch_sparse.cpp
              test_coulomb_projection.cpp
              test_fit.cpp
              test_gpu.cpp
              test_fine.cpp
              test_local_domains.cpp
              test_local_fit.cpp
              test_transfer.cpp
              test_transfer_fit.cpp
              test_direct_grid.cpp
              test_virtual_pairs.cpp
              test_virtual_residual.cpp
      KEEP_FEATURE_DEFINITIONS __CUDA)
    if(MPIEXEC_EXECUTABLE)
      add_test(
        NAME rirs_gpu_mpi
        COMMAND
          ${MPIEXEC_EXECUTABLE} ${MPIEXEC_NUMPROC_FLAG} 4 ${MPIEXEC_PREFLAGS}
          $<TARGET_FILE:rirs_gpu> ${MPIEXEC_POSTFLAGS})
      set_tests_properties(rirs_gpu_mpi PROPERTIES PROCESSORS 4)
    endif()
  endif()

  # CMake 4.3 rejects imported targets that are linked directly to an
  # executable here, so forward the LibRI usage requirements through a local
  # interface target instead.
  add_library(module_ri_libri_usage INTERFACE)
  target_link_libraries(module_ri_libri_usage INTERFACE LibRI::LibRI)
  addtest(
    TARGET MODULE_RI_exx_spin_pair
    LIBS module_ri_libri_usage
    SOURCES test_exx_spin_pair.cpp)
  addtest(
    TARGET MODULE_RI_exx_distribution
    LIBS base parameter device module_ri_libri_usage
    SOURCES test_exx_distribution.cpp test_linear_blocks.cpp
            ../exx_distribution.cpp ../../../source_base/test/mpi_test_main.cpp)
  if(MPIEXEC_EXECUTABLE)
    add_test(
      NAME MODULE_RI_exx_distribution_mpi
      COMMAND
        ${MPIEXEC_EXECUTABLE} ${MPIEXEC_NUMPROC_FLAG} 4 ${MPIEXEC_PREFLAGS}
        $<TARGET_FILE:MODULE_RI_exx_distribution> ${MPIEXEC_POSTFLAGS})
    set_tests_properties(MODULE_RI_exx_distribution_mpi PROPERTIES PROCESSORS 4)
  endif()
  addtest(
    TARGET MODULE_RI_lri_cv_tools
    LIBS base
         parameter
         device
         cell
         domain_decomposition
         neighbor
         symmetry
         module_ri_libri_usage
    SOURCES test_lri_cv_tools.cpp
            ../../../source_cell/module_neighlist/neighbor_search.cpp
            ../../../source_cell/module_neighlist/bin_manager.cpp
            ../../../source_cell/module_neighlist/page_allocator.cpp)
  addtest(
    TARGET MODULE_RI_lri_cv
    LIBS base parameter device module_ri_libri_usage
    SOURCES test_lri_cv.cpp ../lri_cv.cpp
            ../../../source_basis/module_ao/orb_atomic_lm.cpp)
  # This ownership test uses the CV lifecycle, not integral assembly.
  target_compile_options(MODULE_RI_lri_cv PRIVATE -ffunction-sections
                                                  -fdata-sections)
  target_link_options(MODULE_RI_lri_cv PRIVATE -Wl,--gc-sections)
  addtest(
    TARGET MODULE_RI_exx_workspace
    LIBS base parameter device module_ri_libri_usage
    SOURCES test_exx_workspace.cpp ../exx_workspace.cpp ../exx_distribution.cpp
            ../lri_cv.cpp ../../../source_basis/module_ao/orb_atomic_lm.cpp)
  # Link the compiled LRI lifecycle while keeping unrelated integral assembly out
  # of this focused geometry-sharing test.
  target_compile_options(MODULE_RI_exx_workspace PRIVATE -ffunction-sections
                                                         -fdata-sections)
  target_link_options(MODULE_RI_exx_workspace PRIVATE -Wl,--gc-sections)

  addtest(
    TARGET MODULE_RI_ewald_vq
    LIBS base parameter device module_ri_libri_usage
    SOURCES test_ewald_vq.cpp
            ../gaussian_abfs.cpp
            ../gaussian_abfs_strain.cpp
            ../singular_value.cpp
            ../lri_cv.cpp
            ../lri_cv_tools.cpp
            ../matrix_orbs11.cpp
            ../../../source_basis/module_ao/orb_atomic_lm.cpp
            ../../../source_basis/module_ao/orb_gaunt_table.cpp
            ../../../source_cell/unitcell.cpp
            ../../../source_cell/basecell.cpp
            ../../../source_cell/atom_spec.cpp
            ../../../source_cell/atom_pseudo.cpp
            ../../../source_cell/sep_cell.cpp
            ../../../source_cell/magnetism.cpp
            ../../../source_cell/pseudo.cpp
            ../../center2orb_orb11.cpp
            ../../../source_cell/sep.cpp
            ../../center2orb.cpp
            ../../../source_basis/module_ao/elem_basis_idx_orb.cpp)
  target_compile_options(MODULE_RI_ewald_vq PRIVATE -ffunction-sections
                                                    -fdata-sections)
  target_link_options(MODULE_RI_ewald_vq PRIVATE -Wl,--gc-sections)

  addtest(
    TARGET MODULE_RI_exx_lri_scf
    LIBS base parameter device module_ri_libri_usage
    SOURCES test_exx_lri_scf.cpp ../exx_lri_scf.cpp)
  target_compile_options(MODULE_RI_exx_lri_scf PRIVATE -ffunction-sections
                                                       -fdata-sections)
  target_link_options(MODULE_RI_exx_lri_scf PRIVATE -Wl,--gc-sections)
  addtest(
    TARGET MODULE_RI_exx_lri
    LIBS base parameter device module_ri_libri_usage
    SOURCES test_exx_lri.cpp
            ../exx_lri_detail.cpp
            ../lri_cv.cpp
            ../../../source_basis/module_ao/orb_atomic_lm.cpp
            ../../../source_cell/test/support/mock_unitcell.cpp
            ../../../source_cell/magnetism.cpp
            ../../../source_cell/atom_spec.cpp
            ../../../source_cell/atom_pseudo.cpp
            ../../../source_cell/pseudo.cpp)
  target_compile_options(MODULE_RI_exx_lri PRIVATE -ffunction-sections
                                                   -fdata-sections)
  target_link_options(MODULE_RI_exx_lri PRIVATE -Wl,--gc-sections)
  addtest(
    TARGET MODULE_RI_ri_util
    LIBS base parameter device symmetry module_ri_libri_usage
    SOURCES test_ri_util.cpp
            ../ri_util.cpp
            ../../../source_cell/test/support/mock_unitcell.cpp
            ../../../source_cell/magnetism.cpp
            ../../../source_cell/atom_spec.cpp
            ../../../source_cell/atom_pseudo.cpp
            ../../../source_cell/pseudo.cpp
            ../../../source_cell/klist.cpp
            ../../../source_cell/klist_io.cpp
            ../../../source_cell/parallel_kpoints.cpp
            ../../../source_cell/reciprocal_grid.cpp)
endif()
addtest(
  TARGET MODULE_RI_dm_mixing_test
  LIBS parameter base device
  SOURCES test_mix_dmk_2d.cpp ../mix_dmk_2d.cpp)
addtest(
  TARGET MODULE_RI_ri_cv_io_test
  LIBS base device parameter
  SOURCES test_write_ri_cv.cpp)
addtest(
  TARGET MODULE_RI_abfs_vector3_order
  LIBS parameter
  SOURCES test_abfs_vector3_order.cpp)
addtest(TARGET MODULE_RI_ewald_gamma_g0 SOURCES test_ewald_gamma_g0.cpp)
abacus_copy_test_files(support)

addtest(
  TARGET MODULE_RI_invmat_ri
  LIBS parameter base device
  SOURCES test_invmat_ri.cpp ../invmat_ri.cpp ../lri_cv_tools.cpp
          ../abfs_construct_pca.cpp
          ../../../source_basis/module_ao/orb_atomic_lm.cpp)
# Keep only the tensor eigensolver from the PCA translation unit in this focused test.
target_compile_options(MODULE_RI_invmat_ri PRIVATE -ffunction-sections
                                                   -fdata-sections)
target_link_options(MODULE_RI_invmat_ri PRIVATE -Wl,--gc-sections)

addtest(
  TARGET MODULE_RI_hybrid_gauge_phase_test
  LIBS parameter base device
  SOURCES test_hybrid_gauge_phase.cpp ../hybrid_gauge_phase.cpp
          ../mix_dmk_2d.cpp)

addtest(
  TARGET MODULE_RI_hybrid_image_domain_test
  LIBS parameter base device
  SOURCES test_hybrid_image_domain.cpp ../hybrid_image_domain.cpp
          ../hybrid_gauge_phase.cpp ../mix_dmk_2d.cpp)

addtest(
  TARGET MODULE_RI_exx_info_test
  LIBS parameter base device
  SOURCES test_exx_info.cpp ../../../source_hamilt/module_xc/exx_info.cpp)

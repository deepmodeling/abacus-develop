abacus_disable_feature_definitions(__MLALGO)
abacus_disable_feature_definitions(__CUDA)
abacus_disable_feature_definitions(__ROCM)
addtest(TARGET MODULE_RI_smooth_cut_coulomb SOURCES test_smooth_cut_coulomb.cpp
                                                    ../smooth_cut_coulomb.cpp)
if(ENABLE_LCAO)
  addtest(TARGET rirs_process_grid SOURCES test_process_grid.cpp)
  addtest(TARGET rirs_q_group SOURCES test_q_group.cpp)
  addtest(TARGET rirs_image_cells SOURCES test_image_cells.cpp)
  addtest(TARGET rirs_matrix_extent SOURCES test_matrix_extent.cpp)
  addtest(TARGET MODULE_RI_bloch SOURCES test_bloch.cpp)
  addtest(TARGET rirs_grid_plan SOURCES test_grid_plan.cpp)
  addtest(TARGET rirs_gamma_kernel SOURCES test_gamma_kernel.cpp)
  addtest(TARGET rirs_contract SOURCES test_contract.cpp)
  addtest(TARGET rirs_virtual_spectrum SOURCES test_virtual_spectrum.cpp)
  addtest(TARGET rirs_exchange_confirmation
          SOURCES test_exchange_confirmation.cpp)
  foreach(
    component IN
    ITEMS reciprocal
          support
          gamma_waves
          sample
          partition
          radial_shells
          range_split)
    addtest(
      TARGET rirs_${component}
      LIBS base parameter device
      SOURCES test_${component}.cpp)
  endforeach()
  addtest(TARGET rirs_grid SOURCES test_grid.cpp
                                   ../../../source_base/math_lebedev_laikov.cpp)
  addtest(TARGET rirs_becke SOURCES test_becke_response.cpp)
  addtest(TARGET rirs_sample_rows SOURCES test_sample_rows.cpp)
  foreach(component IN ITEMS grid becke sample_rows)
    target_compile_options(rirs_${component} PRIVATE -UNDEBUG)
  endforeach()

  if(TARGET rirs_quadrature)
    addtest(
      TARGET rirs_translations
      LIBS base parameter device CUDA::cudart
      SOURCES test_translations.cpp
      KEEP_FEATURE_DEFINITIONS __CUDA)
    addtest(
      TARGET rirs_linear_plan
      LIBS base parameter device CUDA::cudart
      SOURCES test_linear_plan.cpp
      KEEP_FEATURE_DEFINITIONS __CUDA)
    addtest(
      TARGET rirs_translation_data
      LIBS CUDA::cudart
      SOURCES test_translation_data.cpp
      KEEP_FEATURE_DEFINITIONS __CUDA)
    addtest(
      TARGET rirs_sampling_grid
      LIBS CUDA::cudart
      SOURCES test_sampling_grid.cpp
      KEEP_FEATURE_DEFINITIONS __CUDA)
    addtest(
      TARGET rirs_gpu
      LIBS CUDA::cudart CUDA::cublas CUDA::cusolver
      SOURCES test_gpu.cpp
      KEEP_FEATURE_DEFINITIONS __CUDA)
    target_compile_options(rirs_gpu PRIVATE -UNDEBUG)

    if(ENABLE_MPI)
      add_executable(
        rirs_fit_check
        test_becke_grid.cpp
        test_bloch_sparse.cpp
        test_distributed_fit.cpp
        test_fourier_blocks.cpp
        test_linear_solver.cpp
        test_potential.cpp
        test_transfer_fit.cpp
        test_transfer_sites.cpp
        test_transfer_solve.cpp
        test_transfer_tile.cpp
        test_virtual_pairs.cpp
        test_virtual_residual.cpp
        ../../../source_base/test/mpi_test_main.cpp)
      add_dependencies(rirs_fit_check rirs_quadrature)
      target_link_libraries(
        rirs_fit_check
        PRIVATE GTest::gtest
                "$<TARGET_PROPERTY:${ABACUS_BIN_NAME},LINK_LIBRARIES>")
      set_target_properties(
        rirs_fit_check
        PROPERTIES ABACUS_KEPT_FEATURE_DEFINITIONS __CUDA
                   RUNTIME_OUTPUT_DIRECTORY "${PROJECT_BINARY_DIR}")
      add_test(NAME rirs_fit_check COMMAND $<TARGET_FILE:rirs_fit_check>)
      set_tests_properties(
        rirs_fit_check PROPERTIES ENVIRONMENT
                                  "RIRS_LIB=$<TARGET_FILE:rirs_quadrature>")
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
    SOURCES test_exx_distribution.cpp ../exx_distribution.cpp
            ../../../source_base/test/mpi_test_main.cpp)
  if(MPIEXEC_EXECUTABLE)
    add_test(
      NAME MODULE_RI_exx_distribution_mpi
      COMMAND
        ${MPIEXEC_EXECUTABLE} ${MPIEXEC_NUMPROC_FLAG} 4 ${MPIEXEC_PREFLAGS}
        $<TARGET_FILE:MODULE_RI_exx_distribution> ${MPIEXEC_POSTFLAGS})
    set_tests_properties(MODULE_RI_exx_distribution_mpi PROPERTIES PROCESSORS 4)
  endif()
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

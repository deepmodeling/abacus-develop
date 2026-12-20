if(ENABLE_LCAO)
  abacus_disable_feature_definitions(__FFT_TWO_CENTER)

  addtest(
    TARGET MODULE_LCAO_ovlp_block
    LIBS parameter psi base device container
    SOURCES test_ovlp_block.cpp
            ../ovlp_block.cpp
            tmp_mocks.cpp
            ../../../source_basis/module_ao/parallel_orbitals.cpp
            ../../../source_basis/module_ao/orb_atomic_lm.cpp
            ../../../source_hamilt/operator.cpp
            ../../../source_hamilt/module_hcontainer/base_matrix.cpp
            ../../../source_hamilt/module_hcontainer/hcontainer.cpp
            ../../../source_hamilt/module_hcontainer/atom_pair.cpp
            ../../../source_hamilt/module_hcontainer/func_folding.cpp)

  addtest(
    TARGET MODULE_LCAO_operator_overlap_test
    LIBS parameter psi base device container
    SOURCES test_overlap.cpp
            ../overlap.cpp
            ../ovlp_block.cpp
            ../overlap_fs.cpp
            ../operator_fs_utils.cpp
            ../../../source_hamilt/module_hcontainer/func_folding.cpp
            ../../../source_hamilt/module_hcontainer/base_matrix.cpp
            ../../../source_hamilt/module_hcontainer/hcontainer.cpp
            ../../../source_hamilt/module_hcontainer/atom_pair.cpp
            ../../../source_hamilt/module_hcontainer/func_transfer.cpp
            ../../../source_hamilt/module_hcontainer/output_hcontainer.cpp
            ../../../source_hamilt/module_hcontainer/transfer.cpp
            ../../../source_basis/module_ao/parallel_orbitals.cpp
            ../../../source_basis/module_ao/orb_atomic_lm.cpp
            tmp_mocks.cpp
            ../../../source_hamilt/operator.cpp
            ../../module_rt/td_folding.cpp)

  addtest(
    TARGET MODULE_LCAO_operator_overlap_serial_test
    LIBS parameter psi base device container
    SOURCES test_overlap_serial.cpp
            ../overlap.cpp
            ../ovlp_block.cpp
            ../overlap_fs.cpp
            ../operator_fs_utils.cpp
            ../../../source_hamilt/module_hcontainer/func_folding.cpp
            ../../../source_hamilt/module_hcontainer/base_matrix.cpp
            ../../../source_hamilt/module_hcontainer/hcontainer.cpp
            ../../../source_hamilt/module_hcontainer/atom_pair.cpp
            ../../../source_hamilt/module_hcontainer/func_transfer.cpp
            ../../../source_hamilt/module_hcontainer/output_hcontainer.cpp
            ../../../source_hamilt/module_hcontainer/transfer.cpp
            ../../../source_basis/module_ao/parallel_orbitals.cpp
            ../../../source_basis/module_ao/orb_atomic_lm.cpp
            tmp_mocks.cpp
            ../../../source_hamilt/operator.cpp
            ../../module_rt/td_folding.cpp)

  addtest(
    TARGET MODULE_LCAO_operator_overlap_cd_test
    LIBS parameter psi base device container
    SOURCES test_overlap_cd.cpp
            ../overlap.cpp
            ../ovlp_block.cpp
            ../overlap_fs.cpp
            ../operator_fs_utils.cpp
            ../../../source_hamilt/module_hcontainer/func_folding.cpp
            ../../../source_hamilt/module_hcontainer/base_matrix.cpp
            ../../../source_hamilt/module_hcontainer/hcontainer.cpp
            ../../../source_hamilt/module_hcontainer/atom_pair.cpp
            ../../../source_hamilt/module_hcontainer/func_transfer.cpp
            ../../../source_hamilt/module_hcontainer/output_hcontainer.cpp
            ../../../source_hamilt/module_hcontainer/transfer.cpp
            ../../../source_basis/module_ao/parallel_orbitals.cpp
            ../../../source_basis/module_ao/orb_atomic_lm.cpp
            tmp_mocks.cpp
            ../../../source_hamilt/operator.cpp
            ../../module_rt/td_folding.cpp)

  addtest(
    TARGET MODULE_LCAO_operator_ekinetic_test
    LIBS parameter psi base device container
    SOURCES test_ekinetic.cpp
            ../ekinetic.cpp
            ../ekinetic_fs.cpp
            ../ekinetic_dh.cpp
            ../operator_fs_utils.cpp
            ../../../source_hamilt/module_hcontainer/func_folding.cpp
            ../../../source_hamilt/module_hcontainer/base_matrix.cpp
            ../../../source_hamilt/module_hcontainer/hcontainer.cpp
            ../../../source_hamilt/module_hcontainer/atom_pair.cpp
            ../../../source_basis/module_ao/parallel_orbitals.cpp
            ../../../source_basis/module_ao/orb_atomic_lm.cpp
            tmp_mocks.cpp
            ../../../source_hamilt/operator.cpp)

  addtest(
    TARGET MODULE_LCAO_operator_ekinetic_serial_test
    LIBS parameter psi base device container
    SOURCES test_ekinetic_serial.cpp
            ../ekinetic.cpp
            ../ekinetic_fs.cpp
            ../ekinetic_dh.cpp
            ../operator_fs_utils.cpp
            ../../../source_hamilt/module_hcontainer/func_folding.cpp
            ../../../source_hamilt/module_hcontainer/base_matrix.cpp
            ../../../source_hamilt/module_hcontainer/hcontainer.cpp
            ../../../source_hamilt/module_hcontainer/atom_pair.cpp
            ../../../source_basis/module_ao/parallel_orbitals.cpp
            ../../../source_basis/module_ao/orb_atomic_lm.cpp
            tmp_mocks.cpp
            ../../../source_hamilt/operator.cpp)

  set(nonlocal_aug_sources
      ../tb09_augmentation.cpp ../tb09_augmentation_mixing.cpp
      ../tb09_augmentation_projection.cpp ../tb09_radial_data.cpp
      ../tb09_spin_projectors.cpp ../tb09_spin_symmetry.cpp)
  set(nonlocal_aug_libs symmetry)
  if(ENABLE_LIBXC)
    list(
      APPEND
      nonlocal_aug_sources
      ../tb09_sphere.cpp
      ../tb09_spin_sphere_correction.cpp
      ../../../source_hamilt/module_xc/libxc_tb09.cpp
      ../../../source_hamilt/module_xc/xc_ncgga_radial.cpp)
    list(APPEND nonlocal_aug_libs Libxc::xc)
  endif()

  addtest(
    TARGET MODULE_LCAO_operator_nonlocal_test
    LIBS parameter psi base device container ${nonlocal_aug_libs}
    SOURCES test_nonlocal.cpp
            ${nonlocal_aug_sources}
            ../nonlocal.cpp
            ../nonlocal_fs.cpp
            ../nonlocal_dh.cpp
            ../operator_fs_utils.cpp
            ../../../source_hamilt/module_hcontainer/func_folding.cpp
            ../../../source_hamilt/module_hcontainer/base_matrix.cpp
            ../../../source_hamilt/module_hcontainer/hcontainer.cpp
            ../../../source_hamilt/module_hcontainer/atom_pair.cpp
            ../../../source_basis/module_ao/parallel_orbitals.cpp
            ../../../source_basis/module_ao/orb_atomic_lm.cpp
            tmp_mocks.cpp
            ../../../source_hamilt/operator.cpp)

  addtest(
    TARGET MODULE_LCAO_operator_T_NL_cd_test
    LIBS parameter psi base device container ${nonlocal_aug_libs}
    SOURCES test_t_nl_cd.cpp
            ${nonlocal_aug_sources}
            ../nonlocal.cpp
            ../nonlocal_fs.cpp
            ../nonlocal_dh.cpp
            ../ekinetic.cpp
            ../ekinetic_fs.cpp
            ../ekinetic_dh.cpp
            ../operator_fs_utils.cpp
            ../../../source_hamilt/module_hcontainer/func_folding.cpp
            ../../../source_hamilt/module_hcontainer/base_matrix.cpp
            ../../../source_hamilt/module_hcontainer/hcontainer.cpp
            ../../../source_hamilt/module_hcontainer/atom_pair.cpp
            ../../../source_basis/module_ao/parallel_orbitals.cpp
            ../../../source_basis/module_ao/orb_atomic_lm.cpp
            tmp_mocks.cpp
            ../../../source_hamilt/operator.cpp)

  abacus_copy_test_files(parallel_operator_tests.sh)
  find_program(BASH bash)
  add_test(
    NAME MODULE_LCAO_operators_para_test
    COMMAND
      ${BASH} parallel_operator_tests.sh
      "$<TARGET_FILE:MODULE_LCAO_operator_overlap_cd_test>"
      "$<TARGET_FILE:MODULE_LCAO_operator_overlap_test>"
      "$<TARGET_FILE:MODULE_LCAO_operator_ekinetic_test>"
      "$<TARGET_FILE:MODULE_LCAO_operator_nonlocal_test>"
      "$<TARGET_FILE:MODULE_LCAO_operator_T_NL_cd_test>"
    WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR})
endif()

if(ENABLE_LCAO)
  abacus_disable_feature_definitions(__FFT_TWO_CENTER)

  set(overlap_operator_sources
      ../overlap.cpp
      ../overlap_fold.cpp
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
      ../test/tmp_mocks.cpp
      ../../../source_hamilt/operator.cpp
      ../../module_rt/td_folding.cpp)

  addtest(
    TARGET MODULE_LCAO_operator_overlap_cd_test
    LIBS parameter psi base device container
    SOURCES test_overlap.cpp ${overlap_operator_sources})

  addtest(
    TARGET MODULE_LCAO_operator_overlap_serial_test
    LIBS parameter psi base device container
    SOURCES test_overlap_serial.cpp ${overlap_operator_sources})

  addtest(
    TARGET MODULE_LCAO_operator_overlap_fold_test
    LIBS parameter psi base device container
    SOURCES test_overlap_fold.cpp
            ../overlap_fold.cpp
            ../../../source_hamilt/module_hcontainer/func_folding.cpp
            ../../../source_hamilt/module_hcontainer/base_matrix.cpp
            ../../../source_hamilt/module_hcontainer/hcontainer.cpp
            ../../../source_hamilt/module_hcontainer/atom_pair.cpp
            ../../../source_basis/module_ao/parallel_orbitals.cpp
            ../../../source_basis/module_ao/orb_atomic_lm.cpp)
endif()

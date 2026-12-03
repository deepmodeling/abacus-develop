abacus_disable_feature_definitions(__MPI)
abacus_disable_feature_definitions(__EXX)
abacus_disable_feature_definitions(__CUDA)
abacus_disable_feature_definitions(__UT_USE_CUDA)
abacus_disable_feature_definitions(__UT_USE_ROCM)
abacus_disable_feature_definitions(__ROCM)
abacus_disable_feature_definitions(__MLALGO)
abacus_disable_feature_definitions(_OPENMP)

addtest(TARGET MODULE_DFTU_full_dc SOURCES test_dftu_full_dc.cpp
                                           ../dftu_full_dc.cpp)

addtest(
  TARGET MODULE_DFTU_linear_mixer
  LIBS parameter base device cell_info
  SOURCES test_dftu_nao_linear_mixer.cpp ../dftu_nao_linear_mixer.cpp
          ../../../source_estate/occ_matrix.cpp)

if(ENABLE_MPI)

  addtest(
    TARGET MODULE_DFTU_pots
    LIBS base device
    SOURCES test_dftu_nao_pots.cpp)

  addtest(
    TARGET MODULE_DFTU_energy
    LIBS base device
    SOURCES test_dftu_nao_energy.cpp)

  addtest(
    TARGET MODULE_DFTU_op_legacy
    LIBS base device
    SOURCES test_dftu_nao_op_legacy.cpp)

  addtest(
    TARGET MODULE_DFTU_for_r
    LIBS base device
    SOURCES test_dftu_nao_for_r.cpp)

  addtest(
    TARGET MODULE_DFTU_str_r
    LIBS base device
    SOURCES test_dftu_nao_str_r.cpp)

  addtest(
    TARGET MODULE_DFTU_folding
    LIBS base device
    SOURCES
      test_dftu_nao_folding.cpp
      ../../../source_basis/module_ao/parallel_orbitals.cpp
      # The test instantiates Parallel_Orbitals (a Parallel_Blkcyclic subclass) and links
      # the MPI-built base library, so it must keep __MPI to match the layout of
      # Parallel_Blkcyclic / Parallel_Orbitals across TUs (otherwise ODR/ABI mismatch).
    KEEP_FEATURE_DEFINITIONS __MPI)

  addtest(
    TARGET MODULE_DFTU_fs_r
    LIBS base device
    SOURCES test_dftu_nao_fs_r.cpp ../dftu_nao_fs_reduce.cpp)

  addtest(
    TARGET MODULE_DFTU_fs_reduce
    LIBS base device
    SOURCES test_dftu_nao_fs_reduce.cpp ../dftu_nao_fs_reduce.cpp)

  addtest(
    TARGET MODULE_DFTU_fs_k
    LIBS base device
    SOURCES
      test_dftu_nao_fs_k.cpp
      ../../../source_basis/module_ao/parallel_orbitals.cpp
      # The test constructs Parallel_Orbitals normally and links the MPI-built
      # base library, so it must keep __MPI to match the Parallel_Blkcyclic layout.
    KEEP_FEATURE_DEFINITIONS __MPI)

  addtest(
    TARGET MODULE_DFTU_fs_accum
    LIBS base device
    SOURCES
      test_dftu_nao_fs_accum.cpp
      ../../../source_basis/module_ao/parallel_orbitals.cpp
      # This test uses Parallel_Blkcyclic::set_serial which is a real implementation
      # in parallel_blkcyc.cpp; keep __MPI so the serial path links correctly.
    KEEP_FEATURE_DEFINITIONS __MPI)

  if(ENABLE_LCAO)
    addtest(
      TARGET MODULE_DFTU_op
      LIBS parameter psi base device container symmetry
      SOURCES
        test_dftu_nao_op.cpp
        ../dftu_nao_op.cpp
        ../dftu_nao_linear_mixer.cpp
        ../dftu_nao_adj.cpp
        ../dftu_nao_pots.cpp
        ../dftu_full_dc.cpp
        ../dftu_nao_fs_r.cpp
        ../dftu_nao_fs_reduce.cpp
        ../dftu_nao_for_r.cpp
        ../dftu_nao_str_r.cpp
        ../../../source_estate/module_dm/density_matrix.cpp
        ../../../source_estate/module_dm/dmr_gamma.cpp
        ../../../source_estate/module_dm/dmr_init.cpp
        ../../../source_estate/module_dm/dm_setter.cpp
        ../../../source_estate/module_dm/dm_getter.cpp
        ../../../source_estate/module_dm/dm_tools.cpp
        ../../../source_estate/module_dm/dmr_k.cpp
        ../../../source_estate/module_dm/dmr_td.cpp
        ../../../source_estate/module_dm/dmr_full.cpp
        ../../../source_pw/module_pwdft/dftu_base.cpp
        ../../../source_pw/module_pwdft/dftu_base_io.cpp
        ../../../source_pw/module_pwdft/dftu_base_read.cpp
        ../../../source_pw/module_pwdft/dftu_base_write.cpp
        ../../../source_pw/module_pwdft/yukawa_screening.cpp
        ../../../source_estate/occ_matrix.cpp
        ../../../source_estate/occ_mixer.cpp
        ../../../source_hamilt/module_hcontainer/func_folding.cpp
        ../../../source_hamilt/module_hcontainer/base_matrix.cpp
        ../../../source_hamilt/module_hcontainer/hcontainer.cpp
        ../../../source_hamilt/module_hcontainer/atom_pair.cpp
        ../../../source_basis/module_ao/parallel_orbitals.cpp
        ../../../source_basis/module_ao/orb_atomic_lm.cpp
        ../../module_operator_lcao/test/tmp_mocks.cpp
        ../../../source_hamilt/operator.cpp
        # This test calls MPI_Init in main() and drives ScaLAPACK distribution,
        # so it must keep __MPI even though this directory disables it.
      KEEP_FEATURE_DEFINITIONS __MPI)

    add_test(
      NAME MODULE_DFTU_op_conjugate_k_mpi4
      COMMAND
        ${MPIEXEC_EXECUTABLE} ${MPIEXEC_NUMPROC_FLAG} 4 ${MPIEXEC_PREFLAGS}
        $<TARGET_FILE:MODULE_DFTU_op> ${MPIEXEC_POSTFLAGS}
        --gtest_filter=DFTUTest.FullDcConjugateKDensityAndHamiltonian
      WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR})
    set_tests_properties(
      MODULE_DFTU_op_conjugate_k_mpi4 PROPERTIES PROCESSORS 4 ENVIRONMENT
                                                 "OMP_NUM_THREADS=1")

    addtest(
      TARGET MODULE_DFTU_ijr
      LIBS parameter psi base device container
      SOURCES test_dftu_nao_ijr.cpp
              ../../../source_hamilt/module_hcontainer/func_folding.cpp
              ../../../source_hamilt/module_hcontainer/base_matrix.cpp
              ../../../source_hamilt/module_hcontainer/hcontainer.cpp
              ../../../source_hamilt/module_hcontainer/atom_pair.cpp
              ../../../source_basis/module_ao/parallel_orbitals.cpp
              ../../../source_basis/module_ao/orb_atomic_lm.cpp
              ../../module_operator_lcao/test/tmp_mocks.cpp
              ../../../source_hamilt/operator.cpp
      KEEP_FEATURE_DEFINITIONS __MPI)

    addtest(
      TARGET MODULE_DFTU_base_io
      LIBS parameter psi base device container symmetry
      SOURCES
        test_dftu_base_io.cpp
        ../dftu_nao_op.cpp
        ../dftu_nao_linear_mixer.cpp
        ../dftu_nao_adj.cpp
        ../dftu_nao_pots.cpp
        ../dftu_full_dc.cpp
        ../dftu_nao_fs_r.cpp
        ../dftu_nao_fs_reduce.cpp
        ../dftu_nao_for_r.cpp
        ../dftu_nao_str_r.cpp
        ../../../source_estate/module_dm/density_matrix.cpp
        ../../../source_estate/module_dm/dmr_gamma.cpp
        ../../../source_estate/module_dm/dmr_init.cpp
        ../../../source_estate/module_dm/dm_setter.cpp
        ../../../source_estate/module_dm/dm_getter.cpp
        ../../../source_estate/module_dm/dm_tools.cpp
        ../../../source_estate/module_dm/dmr_k.cpp
        ../../../source_estate/module_dm/dmr_td.cpp
        ../../../source_estate/module_dm/dmr_full.cpp
        ../../../source_pw/module_pwdft/dftu_base.cpp
        ../../../source_pw/module_pwdft/dftu_base_io.cpp
        ../../../source_pw/module_pwdft/dftu_base_read.cpp
        ../../../source_pw/module_pwdft/dftu_base_write.cpp
        ../../../source_pw/module_pwdft/yukawa_screening.cpp
        ../../../source_estate/occ_matrix.cpp
        ../../../source_estate/occ_mixer.cpp
        ../../../source_hamilt/module_hcontainer/func_folding.cpp
        ../../../source_hamilt/module_hcontainer/base_matrix.cpp
        ../../../source_hamilt/module_hcontainer/hcontainer.cpp
        ../../../source_hamilt/module_hcontainer/atom_pair.cpp
        ../../../source_basis/module_ao/parallel_orbitals.cpp
        ../../../source_basis/module_ao/orb_atomic_lm.cpp
        ../../module_operator_lcao/test/tmp_mocks.cpp
        ../../../source_hamilt/operator.cpp
        # Reuse the proven MODULE_DFTU_op link closure; MPI-built base/parallel
        # objects must see __MPI across TUs.
      KEEP_FEATURE_DEFINITIONS __MPI)
  endif()

endif()

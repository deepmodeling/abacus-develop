abacus_disable_feature_definitions(__MLALGO)
abacus_disable_feature_definitions(__CUDA)
abacus_disable_feature_definitions(__ROCM)

abacus_copy_test_files(support)

if(ENABLE_MPI)
  addtest(
    TARGET MODULE_ESTATE_edm_tddft
    KEEP_FEATURE_DEFINITIONS __MPI
    LIBS parameter base container device
    SOURCES test_edm_tddft.cpp ../edm_tddft.cpp ../edm_tddft_lapack.cpp
            ../../../source_base/test/mpi_test_main.cpp)
  add_test(
    NAME MODULE_ESTATE_edm_tddft_np4
    COMMAND ${MPIEXEC_EXECUTABLE} ${MPIEXEC_NUMPROC_FLAG} 4 ${MPIEXEC_PREFLAGS}
            $<TARGET_FILE:MODULE_ESTATE_edm_tddft> ${MPIEXEC_POSTFLAGS})
  set_tests_properties(MODULE_ESTATE_edm_tddft MODULE_ESTATE_edm_tddft_np4
                       PROPERTIES ENVIRONMENT "OMP_NUM_THREADS=1")
  set_tests_properties(MODULE_ESTATE_edm_tddft_np4 PROPERTIES PROCESSORS 4)

  addtest(
    TARGET MODULE_ESTATE_dm_constructor_test
    LIBS parameter base device symmetry
    SOURCES test_dm_constructor.cpp
            ../density_matrix.cpp
            ../dmr_gamma.cpp
            ../dmr_init.cpp
            ../dm_setter.cpp
            ../dm_getter.cpp
            tmp_mocks.cpp
            ${ABACUS_SOURCE_DIR}/source_hamilt/module_hcontainer/base_matrix.cpp
            ${ABACUS_SOURCE_DIR}/source_hamilt/module_hcontainer/hcontainer.cpp
            ${ABACUS_SOURCE_DIR}/source_hamilt/module_hcontainer/atom_pair.cpp
            ${ABACUS_SOURCE_DIR}/source_basis/module_ao/parallel_orbitals.cpp
            ${ABACUS_SOURCE_DIR}/source_cell/klist.cpp
            ${ABACUS_SOURCE_DIR}/source_cell/klist_io.cpp
            ${ABACUS_SOURCE_DIR}/source_cell/parallel_kpoints.cpp
            ${ABACUS_SOURCE_DIR}/source_cell/reciprocal_grid.cpp)

  addtest(
    TARGET MODULE_ESTATE_dm_init_test
    LIBS parameter base device symmetry
    SOURCES test_dm_r_init.cpp
            ../density_matrix.cpp
            ../dmr_gamma.cpp
            ../dmr_init.cpp
            ../dm_setter.cpp
            ../dm_getter.cpp
            tmp_mocks.cpp
            ${ABACUS_SOURCE_DIR}/source_hamilt/module_hcontainer/base_matrix.cpp
            ${ABACUS_SOURCE_DIR}/source_hamilt/module_hcontainer/hcontainer.cpp
            ${ABACUS_SOURCE_DIR}/source_hamilt/module_hcontainer/atom_pair.cpp
            ${ABACUS_SOURCE_DIR}/source_basis/module_ao/parallel_orbitals.cpp
            ${ABACUS_SOURCE_DIR}/source_cell/klist.cpp
            ${ABACUS_SOURCE_DIR}/source_cell/klist_io.cpp
            ${ABACUS_SOURCE_DIR}/source_cell/parallel_kpoints.cpp
            ${ABACUS_SOURCE_DIR}/source_cell/reciprocal_grid.cpp)

endif()

# The calculation fixture initializes both serial and distributed orbital layouts.
addtest(
  TARGET MODULE_ESTATE_dm_cal_DMR_test
  LIBS parameter base device symmetry psi
  SOURCES test_cal_dm_r.cpp
          ../dm_from_psi.cpp
          ../density_matrix.cpp
          ../dmr_gamma.cpp
          ../dmr_init.cpp
          ../dm_setter.cpp
          ../dm_getter.cpp
          ../dm_tools.cpp
          ../dmr_k.cpp
          ../dmr_td.cpp
          ../dmr_full.cpp
          tmp_mocks.cpp
          ${ABACUS_SOURCE_DIR}/source_hamilt/module_hcontainer/base_matrix.cpp
          ${ABACUS_SOURCE_DIR}/source_hamilt/module_hcontainer/hcontainer.cpp
          ${ABACUS_SOURCE_DIR}/source_hamilt/module_hcontainer/atom_pair.cpp
          ${ABACUS_SOURCE_DIR}/source_basis/module_ao/parallel_orbitals.cpp
          ${ABACUS_SOURCE_DIR}/source_cell/klist.cpp
          ${ABACUS_SOURCE_DIR}/source_cell/klist_io.cpp
          ${ABACUS_SOURCE_DIR}/source_cell/parallel_kpoints.cpp
          ${ABACUS_SOURCE_DIR}/source_cell/reciprocal_grid.cpp)

if(ENABLE_MPI)
  addtest(
    TARGET MODULE_ESTATE_dm_soc_magnetization_roundtrip_test
    LIBS parameter base device
    SOURCES test_soc_magnetization_roundtrip.cpp
            ../density_matrix.cpp
            ../dmr_gamma.cpp
            ../dmr_init.cpp
            ../dm_setter.cpp
            ../dm_getter.cpp
            ../dm_tools.cpp
            ../dmr_k.cpp
            ../dmr_td.cpp
            ../dmr_full.cpp
            tmp_mocks.cpp
            ${ABACUS_SOURCE_DIR}/source_hamilt/module_hcontainer/base_matrix.cpp
            ${ABACUS_SOURCE_DIR}/source_hamilt/module_hcontainer/hcontainer.cpp
            ${ABACUS_SOURCE_DIR}/source_hamilt/module_hcontainer/atom_pair.cpp
            ${ABACUS_SOURCE_DIR}/source_basis/module_ao/parallel_orbitals.cpp)
endif()

# Retain the existing target while colocating the test with its DMR kernel.
addtest(
  TARGET MODULE_CHARGE_dmr
  LIBS base device
  SOURCES test_dmr_mixing.cpp ../dmr_mixing.cpp)

if(ENABLE_LCAO AND ENABLE_MPI)
  addtest(
    TARGET MODULE_DM_mixing_driver
    KEEP_FEATURE_DEFINITIONS __MPI
    LIBS parameter base psi device planewave cell_info
    SOURCES test_dmr_mixing_driver.cpp
            ../../../source_cell/magnetism.cpp
            ../dmr_mixing_driver.cpp
            ../dmr_mixing.cpp
            ../density_matrix.cpp
            ../dm_setter.cpp
            ../dm_getter.cpp
            ../../module_charge/chg_mix.cpp
            ../../module_charge/chg_mix_history.cpp
            ../../module_charge/chg_mix_rho.cpp
            ../../module_charge/chg_drho.cpp
            ../../module_charge/chg_drho_inner.cpp
            ../../module_charge/chg_precond.cpp
            ../../module_charge/chg_tau.cpp
            ../../module_charge/chg_uspp.cpp
            ../../../source_hamilt/module_hcontainer/base_matrix.cpp
            ../../../source_hamilt/module_hcontainer/hcontainer.cpp
            ../../../source_hamilt/module_hcontainer/atom_pair.cpp
            ../../../source_basis/module_ao/parallel_orbitals.cpp
            ../../../source_base/test/mpi_test_main.cpp)
endif()

abacus_disable_feature_definitions(__MLALGO)
abacus_disable_feature_definitions(__CUDA)
abacus_disable_feature_definitions(__ROCM)

abacus_copy_test_files(support)

if(ENABLE_MPI)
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

if(ENABLE_MPI)
  addtest(
    TARGET MODULE_DM_mixing_driver
    KEEP_FEATURE_DEFINITIONS __MPI
    LIBS mixing_test_support
    SOURCES test_dmr_mixing_driver.cpp
            ../../../source_base/test/mpi_test_main.cpp)
endif()

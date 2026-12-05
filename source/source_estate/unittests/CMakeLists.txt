abacus_disable_feature_definitions(__MPI)
abacus_disable_feature_definitions(__EXX)
abacus_disable_feature_definitions(__CUDA)
abacus_disable_feature_definitions(__UT_USE_CUDA)
abacus_disable_feature_definitions(__UT_USE_ROCM)
abacus_disable_feature_definitions(__ROCM)
abacus_disable_feature_definitions(__MLALGO)
abacus_disable_feature_definitions(_OPENMP)

addtest(
  TARGET MODULE_ESTATE_charge_moments
  LIBS base device
  SOURCES test_charge_moments.cpp ../charge_moments.cpp)

addtest(
  TARGET MODULE_ESTATE_pcc_0d
  LIBS base device
  SOURCES test_pcc_0d.cpp ../pcc_0d.cpp ../charge_moments.cpp
          ../../source_cell/cell_geometry.cpp)

addtest(
  TARGET MODULE_ESTATE_pcc_2d
  LIBS base device
  SOURCES test_pcc_2d.cpp ../pcc_2d.cpp ../charge_moments.cpp
          ../../source_cell/cell_geometry.cpp)

if(ENABLE_MPI)

  set(pcc_test_sources
      ../module_pot/sccs_output.cpp
      ../module_pot/pot_pcc.cpp
      ../pcc_0d.cpp
      ../pcc_2d.cpp
      ../charge_moments.cpp
      ../../source_cell/cell_geometry.cpp
      ../../source_cell/cell_tools.cpp
      ../../source_cell/atom_spec.cpp
      ../../source_cell/atom_pseudo.cpp
      ../../source_cell/pseudo.cpp)

  addtest(
    TARGET MODULE_ESTATE_pot_pcc
    LIBS parameter base device planewave_serial
    SOURCES test_pot_pcc.cpp ${pcc_test_sources})

  abacus_copy_test_files(support)

  addtest(
    TARGET MODULE_ESTATE_Elecstate_Op_UTs
    LIBS parameter psi base device
    SOURCES ../kernels/test/elecstate_op_test.cpp)

  if(USE_CUDA)
    target_compile_definitions(MODULE_ESTATE_Elecstate_Op_UTs
                               PRIVATE __UT_USE_CUDA)
  elseif(USE_ROCM)
    target_compile_definitions(MODULE_ESTATE_Elecstate_Op_UTs
                               PRIVATE __UT_USE_ROCM)
  endif()

  addtest(
    TARGET MODULE_ESTATE_elecstate_occupy
    LIBS parameter base device
    SOURCES test_occupy.cpp ../occupy.cpp)

  addtest(
    TARGET MODULE_ESTATE_elecstate_fp_energy
    LIBS parameter base device
    SOURCES test_fp_energy.cpp ../fp_energy.cpp)

  addtest(
    TARGET MODULE_ESTATE_elecstate_print
    LIBS parameter base device symmetry
    SOURCES test_elecstate_print.cpp
            ../elecstate_print.cpp
            ../occupy.cpp
            ../../source_cell/klist.cpp
            ../../source_cell/klist_io.cpp
            ../../source_cell/parallel_kpoints.cpp
            ../../source_cell/reciprocal_grid.cpp)

  addtest(
    TARGET MODULE_ESTATE_elecstate_base
    KEEP_FEATURE_DEFINITIONS __MPI
    LIBS parameter base device symmetry
    SOURCES test_elecstate.cpp
            ../elecstate.cpp
            ../elecstate_tools.cpp
            ../occupy.cpp
            ../../source_psi/psi.cpp
            ../../source_base/module_fft/fft_bundle.cpp
            ../../source_base/module_fft/fft_cpu.cpp
            ../../source_cell/klist.cpp
            ../../source_cell/klist_io.cpp
            ../../source_cell/parallel_kpoints.cpp
            ../../source_cell/reciprocal_grid.cpp)

  addtest(
    TARGET MODULE_ESTATE_elecstate_pw
    LIBS parameter planewave_serial base device symmetry
    SOURCES test_elecstate_pw.cpp
            ../elecstate_pw.cpp
            ../uspp_density.cpp
            ../elecstate_pw_cal_tau.cpp
            ../elecstate.cpp
            ../occupy.cpp
            ../module_charge/chg_parallel.cpp
            ../../source_psi/psi.cpp
            ../../source_base/module_device/memory_op.cpp
            ../../source_cell/klist.cpp
            ../../source_cell/klist_io.cpp
            ../../source_cell/parallel_kpoints.cpp
            ../../source_cell/reciprocal_grid.cpp)

  addtest(
    TARGET MODULE_ESTATE_elecstate_energy
    LIBS parameter base device planewave_serial symmetry
    SOURCES test_elecstate_energy.cpp
            ../elecstate_energy.cpp
            ../fp_energy.cpp
            ../makov_payne.cpp
            ../module_pot/h_hartree_pw.cpp
            ../../source_cell/klist.cpp
            ../../source_cell/klist_io.cpp
            ../../source_cell/parallel_kpoints.cpp
            ../../source_cell/reciprocal_grid.cpp)

  addtest(TARGET MODULE_ESTATE_potentials_base SOURCES test_pot_base.cpp)

  addtest(
    TARGET MODULE_ESTATE_occ_matrix
    LIBS parameter base device cell_info
    SOURCES test_occ_matrix.cpp ../occ_matrix.cpp)

  addtest(
    TARGET MODULE_ESTATE_occ_mixer
    LIBS parameter base device cell_info
    SOURCES test_occ_mixer.cpp ../occ_mixer.cpp ../occ_matrix.cpp
            ../../source_base/test/mpi_test_main.cpp
    KEEP_FEATURE_DEFINITIONS __MPI)

  addtest(
    TARGET MODULE_ESTATE_occ_comput
    LIBS parameter base device
    SOURCES test_occ_comput.cpp ../occ_comput.cpp)

  addtest(
    TARGET MODULE_ESTATE_potentials_new
    LIBS parameter base device planewave_serial
    SOURCES test_potential_new.cpp
            test_pot_sep.cpp
            test_td_field.cpp
            test_td_field_manager.cpp
            test_pot_periodic_dipole.cpp
            ../module_pot/pot_periodic_dipole.cpp
            ../module_pot/potential_new.cpp
            ../module_pot/pot_sep.cpp
            ../module_pot/td_field.cpp
            ../module_pot/td_field_profiles.cpp
            ../module_pot/td_field_manager.cpp
            ${pcc_test_sources})

endif()

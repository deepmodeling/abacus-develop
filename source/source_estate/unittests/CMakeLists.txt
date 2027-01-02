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
  TARGET MODULE_ESTATE_band_window
  LIBS base device
  SOURCES test_band_window.cpp ../band_window.cpp)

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

  addtest(
    TARGET MODULE_ESTATE_electronic_occupations_test
    LIBS base device
    KEEP_FEATURE_DEFINITIONS __MPI
    SOURCES test_electronic_occupations.cpp ../electronic_occupations.cpp)

  addtest(
    TARGET MODULE_ESTATE_elpot_test
    LIBS parameter base device planewave
    KEEP_FEATURE_DEFINITIONS __MPI
    SOURCES test_elpot.cpp ../module_pot/elpot.cpp)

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
    SOURCES test_pot_pcc.cpp test_mt_kernel.cpp test_pot_mt.cpp
            ../module_pot/mt_kernel.cpp ../module_pot/pot_mt.cpp
            ${pcc_test_sources})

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
            test_electronic_control.cpp
            ../elecstate.cpp
            ../elecstate_tools.cpp
            ../electronic_control.cpp
            ../param_update.cpp
            ../electronic_occupations.cpp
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
            ../../source_pw/module_pwdft/elecstate_pw.cpp
            ../../source_pw/module_pwdft/uspp_density.cpp
            ../../source_pw/module_pwdft/elecstate_pw_cal_tau.cpp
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
    KEEP_FEATURE_DEFINITIONS __MPI
    LIBS parameter
         base
         device
         planewave
         symmetry
         cell
         structure_factor
         xc_
         surchem
         sccs
    SOURCES test_elecstate_energy.cpp
            ../elecstate.cpp
            ../elecstate_tools.cpp
            ../estate_e_terms.cpp
            ../occupy.cpp
            ../elecstate_energy.cpp
            ../module_pot/potential_new.cpp
            ../module_pot/potential_types.cpp
            ../module_pot/potential_sccs.cpp
            ../module_pot/pot_sccs.cpp
            ../module_pot/sccs_fixed_src.cpp
            ../module_pot/sccs_collect.cpp
            ../module_pot/sccs_pcc_0d.cpp
            ../module_pot/sccs_pcc_2d.cpp
            ../module_pot/sccs_output.cpp
            ../module_pot/pot_pcc.cpp
            ../module_pot/mt_kernel.cpp
            ../module_pot/pot_mt.cpp
            ../pcc_0d.cpp
            ../pcc_2d.cpp
            ../charge_moments.cpp
            ../module_pot/pot_local.cpp
            ../module_pot/pot_xc.cpp
            ../module_pot/pot_surchem.cpp
            ../module_pot/pot_sep.cpp
            ../module_pot/efield.cpp
            ../module_pot/gatefield.cpp
            ../module_pot/h_tddft_pw.cpp
            ../module_pot/pot_periodic_dipole.cpp
            ../module_pot/td_field.cpp
            ../module_pot/td_field_profiles.cpp
            ../module_pot/td_field_manager.cpp
            ../module_charge/charge.cpp
            ../fp_energy.cpp
            ../makov_payne.cpp
            ../module_pot/h_hartree_pw.cpp)
  if(ENABLE_LIBXC)
    target_link_libraries(MODULE_ESTATE_elecstate_energy PRIVATE Libxc::xc)
  endif()
  if(MSVC)
    target_compile_options(MODULE_ESTATE_elecstate_energy PRIVATE /Gy /Gw)
    target_link_options(MODULE_ESTATE_elecstate_energy PRIVATE /OPT:REF)
  else()
    target_compile_options(MODULE_ESTATE_elecstate_energy
                           PRIVATE -ffunction-sections -fdata-sections)
    if(APPLE)
      target_link_options(MODULE_ESTATE_elecstate_energy PRIVATE
                          -Wl,-dead_strip)
    else()
      target_link_options(MODULE_ESTATE_elecstate_energy PRIVATE
                          -Wl,--gc-sections)
    endif()
  endif()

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

# Shared real numerical dependencies for driver orchestration and PW scheduling.
set(mixing_test_sources
    ../module_charge/charge.cpp
    ../module_charge/chg_mix.cpp
    ../module_charge/chg_mix_history.cpp
    ../module_charge/chg_mix_rho.cpp
    ../module_charge/chg_drho.cpp
    ../module_charge/chg_drho_inner.cpp
    ../module_charge/chg_precond.cpp
    ../module_charge/chg_tau.cpp
    ../module_charge/chg_uspp.cpp
    ../module_charge/chg_routine.cpp
    ../occ_matrix.cpp
    ../occ_mixer.cpp
    ../u_ramping.cpp
    ../../source_pw/module_pwdft/setup_dftu_pw.cpp
    ../../source_pw/module_pwdft/dftu_base.cpp
    ../../source_pw/module_pwdft/dftu_base_uramping.cpp
    ../../source_pw/module_pwdft/dftu_base_io.cpp
    ../../source_pw/module_pwdft/dftu_base_read.cpp
    ../../source_pw/module_pwdft/dftu_base_write.cpp
    ../../source_pw/module_pwdft/dftu_pw_tools.cpp
    ../../source_pw/module_pwdft/yukawa_screening.cpp
    ../../source_cell/magnetism.cpp)
if(ENABLE_LCAO)
  list(
    APPEND
    mixing_test_sources
    ../module_dm/dmr_mixing_driver.cpp
    ../module_dm/dmr_mixing.cpp
    ../module_dm/density_matrix.cpp
    ../module_dm/dm_setter.cpp
    ../module_dm/dm_getter.cpp
    ../../source_hamilt/module_hcontainer/base_matrix.cpp
    ../../source_hamilt/module_hcontainer/hcontainer.cpp
    ../../source_hamilt/module_hcontainer/atom_pair.cpp
    ../../source_basis/module_ao/parallel_orbitals.cpp)
endif()
add_library(mixing_test_support STATIC ${mixing_test_sources})
set_property(TARGET mixing_test_support PROPERTY ABACUS_KEPT_FEATURE_DEFINITIONS
                                                 __MPI)
target_link_libraries(
  mixing_test_support
  PUBLIC parameter
         base
         psi
         device
         planewave
         cell_info
         abacus::linalg_libs)
if(ENABLE_COVERAGE)
  add_coverage(mixing_test_support)
endif()
# These legacy translation units also contain unrelated SCF entry points.
# Drop their unused sections so the focused tests need no full solver linkage.
if(MSVC)
  target_compile_options(mixing_test_support PRIVATE /Gy /Gw)
  target_link_options(mixing_test_support INTERFACE /OPT:REF)
else()
  target_compile_options(mixing_test_support PRIVATE -ffunction-sections
                                                     -fdata-sections)
  if(APPLE)
    target_link_options(mixing_test_support INTERFACE -Wl,-dead_strip)
  else()
    target_link_options(mixing_test_support INTERFACE -Wl,--gc-sections)
  endif()
endif()
addtest(
  TARGET MODULE_ESTATE_mixing_driver
  KEEP_FEATURE_DEFINITIONS __MPI
  LIBS mixing_test_support
  SOURCES test_mixing_driver.cpp ../mixing_driver.cpp
          ../../source_base/test/mpi_test_main.cpp)

addtest(
  TARGET MODULE_ESTATE_u_ramping
  LIBS base device
  SOURCES test_u_ramping.cpp ../u_ramping.cpp)

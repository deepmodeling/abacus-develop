# The serial FFT tests use the shared planewave_serial objects. PW_Basis
# changes layout under __MPI, so compile their DFPT sources with the same ABI.
abacus_disable_feature_definitions(__MPI)
abacus_disable_feature_definitions(__EXX)
abacus_disable_feature_definitions(__CUDA)
abacus_disable_feature_definitions(__UT_USE_CUDA)
abacus_disable_feature_definitions(__ROCM)
abacus_disable_feature_definitions(__UT_USE_ROCM)
abacus_disable_feature_definitions(__MLALGO)

addtest(
  TARGET MODULE_DFPT_session_serial
  LIBS parameter base device
  SOURCES test_dfpt_run_session.cpp ../dfpt_run_session.cpp)

addtest(
  TARGET MODULE_DFPT_pert_serial
  LIBS parameter planewave_serial device base symmetry
  SOURCES test_dfpt_pert.cpp
          ../dfpt_pert.cpp
          ../dfpt_pert_vkb.cpp
          ../dfpt_pert_nl.cpp
          ../dfpt_pw_data.cpp
          ../dfpt_pw_data_resp.cpp
          ../dfpt_kq_basis.cpp
          ../../../source_cell/qlist.cpp
          ../../../source_cell/reciprocal_grid.cpp
          ../../../source_psi/psi.cpp
          # Shared ctor/dtor stubs for the cell/spepot/Plus_U link closures
          # (see test_dfpt_mocks.cpp).
          test_dfpt_mocks.cpp
          # Shared serial-side cell/basis/data fixture.
          test_dfpt_fixture.cpp)

addtest(
  TARGET MODULE_DFPT_rho_serial
  LIBS parameter planewave_serial device base symmetry
  SOURCES test_dfpt_convergence.cpp
          test_dfpt_rho.cpp
          test_dfpt_rho_mix.cpp
          ../dfpt_rho.cpp
          ../dfpt_rho_mix.cpp
          ../../../source_estate/module_charge/chg_tools.cpp
          ../dfpt_pw_data.cpp
          ../dfpt_pw_data_resp.cpp
          ../dfpt_kq_basis.cpp
          ../../../source_cell/qlist.cpp
          ../../../source_cell/reciprocal_grid.cpp
          ../../../source_psi/psi.cpp
          # Shared ctor/dtor stubs for the cell/spepot/Plus_U link closures
          # (see test_dfpt_mocks.cpp).
          test_dfpt_mocks.cpp
          # Shared serial-side cell/basis/data fixture.
          test_dfpt_fixture.cpp)

addtest(
  TARGET MODULE_DFPT_phon_serial
  LIBS parameter planewave_serial device base symmetry
  SOURCES test_dfpt_phon_ewald.cpp
          test_dfpt_nscf.cpp
          test_dfpt_phon_elec.cpp
          test_dfpt_phon_asr.cpp
          test_dfpt_phon_asr_tensor.cpp
          test_dfpt_phon.cpp
          ../dfpt_phon.cpp
          ../dfpt_phon_asr.cpp
          ../dfpt_phon_ewald.cpp
          ../dfpt_phon_elec.cpp
          ../dfpt_nscf.cpp
          # Shared Ewald neighbor-shell generator (ion_ion real-space sum);
          # raw sources because hamilt_general is an MPI-ABI object library
          ../../../source_hamilt/module_ewald/h_ewald_pw.cpp
          ../../../source_hamilt/module_ewald/dnrm2.cpp
          ../dfpt_rho.cpp
          ../dfpt_rho_mix.cpp
          ../../../source_estate/module_charge/chg_tools.cpp
          ../dfpt_pert.cpp
          ../dfpt_pert_vkb.cpp
          ../dfpt_pert_nl.cpp
          ../dfpt_pw_data.cpp
          ../dfpt_pw_data_resp.cpp
          ../dfpt_kq_basis.cpp
          ../../../source_cell/qlist.cpp
          ../../../source_cell/reciprocal_grid.cpp
          ../../../source_psi/psi.cpp
          # Shared ctor/dtor stubs for the cell/spepot/Plus_U link closures
          # (see test_dfpt_mocks.cpp).
          test_dfpt_mocks.cpp
          # Shared serial-side cell/basis/data fixture.
          test_dfpt_fixture.cpp)

addtest(
  TARGET MODULE_DFPT_q0_serial
  LIBS parameter planewave_serial device base symmetry
  SOURCES test_dfpt_q0.cpp
          test_dfpt_q0_pos.cpp
          ../dfpt_q0.cpp
          ../dfpt_q0_pos.cpp
          ../dfpt_pert.cpp
          ../dfpt_pert_vkb.cpp
          ../dfpt_pert_nl.cpp
          ../dfpt_pw_data.cpp
          ../dfpt_pw_data_resp.cpp
          ../dfpt_kq_basis.cpp
          ../../../source_cell/qlist.cpp
          ../../../source_cell/reciprocal_grid.cpp
          ../../../source_psi/psi.cpp
          # Shared ctor/dtor stubs for the cell/spepot/Plus_U link closures
          # (see test_dfpt_mocks.cpp).
          test_dfpt_mocks.cpp
          # Shared serial-side cell/basis/data fixture.
          test_dfpt_fixture.cpp)

# QE-format dyn writer + the Gamma-first q-ordering validation consumed by
# the DFPT driver (test_dfpt_write_dyn.cpp matches dfpt_write_dyn.cpp,
# coding rule 11)
addtest(
  TARGET MODULE_DFPT_write_dyn_serial
  LIBS parameter planewave_serial device base symmetry
  SOURCES test_dfpt_write_dyn.cpp
          ../dfpt_write_dyn.cpp
          ../dfpt_pw_data.cpp
          ../dfpt_pw_data_resp.cpp
          ../../../source_cell/qlist.cpp
          ../../../source_cell/reciprocal_grid.cpp
          ../../../source_psi/psi.cpp
          # Shared ctor/dtor stubs for the cell/spepot/Plus_U link closures
          # (see test_dfpt_mocks.cpp).
          test_dfpt_mocks.cpp
          # Shared serial-side cell/basis/data fixture.
          test_dfpt_fixture.cpp)

# Analytic libxc first-order XC kernel (empty TU without libxc, so the test
# only exists when the feature is compiled in)
if(ENABLE_LIBXC)
  addtest(
    TARGET MODULE_DFPT_xc_analytic_serial
    LIBS parameter planewave_serial device base symmetry Libxc::xc
    SOURCES test_dfpt_xc_analytic.cpp
            ../dfpt_xc_analytic.cpp
            ../dfpt_rho.cpp
            ../dfpt_rho_mix.cpp
            ../../../source_estate/module_charge/chg_tools.cpp
            ../dfpt_pw_data.cpp
            ../dfpt_pw_data_resp.cpp
            ../dfpt_kq_basis.cpp
            ../../../source_cell/qlist.cpp
            ../../../source_cell/reciprocal_grid.cpp
            ../../../source_psi/psi.cpp
            # Shared ctor/dtor stubs for the cell/spepot/Plus_U link closures
            # (see test_dfpt_mocks.cpp).
            test_dfpt_mocks.cpp
            # Shared serial-side cell/basis/data fixture.
            test_dfpt_fixture.cpp)
endif()

# The same response kernels are compiled with each target's PW ABI.
set(dfpt_response_sources
    ../dfpt_run_session.cpp
    ../dfpt_pw.cpp
    ../dfpt_pw_init.cpp
    ../dfpt_validation.cpp
    ../dfpt_pw_run.cpp
    ../dfpt_pw_orbit.cpp
    ../dfpt_symm.cpp
    ../dfpt_pw_solve.cpp
    ../dfpt_pw_q0.cpp
    ../dfpt_pw_data.cpp
    ../dfpt_pw_data_resp.cpp
    ../dfpt_pert.cpp
    ../dfpt_pert_vkb.cpp
    ../dfpt_pert_nl.cpp
    ../dfpt_kq_basis.cpp
    ../dfpt_stern.cpp
    ../dfpt_nscf.cpp
    ../dfpt_rho.cpp
    ../dfpt_rho_mix.cpp
    ../../../source_estate/module_charge/chg_tools.cpp
    ../dfpt_phon.cpp
    ../dfpt_phon_asr.cpp
    ../dfpt_phon_ewald.cpp
    ../dfpt_phon_elec.cpp
    # Shared Ewald neighbor-shell generator (ion_ion real-space sum);
    # raw sources because hamilt_general is an MPI-ABI object library
    ../../../source_hamilt/module_ewald/h_ewald_pw.cpp
    ../../../source_hamilt/module_ewald/dnrm2.cpp
    ../dfpt_q0.cpp
    ../dfpt_q0_pos.cpp
    ../dfpt_metal.cpp
    ../dfpt_hamilt_shift.cpp
    ../../../source_cell/qlist.cpp
    ../../../source_cell/reciprocal_grid.cpp
    ../../../source_psi/psi.cpp)

addtest(
  TARGET MODULE_DFPT_response_serial
  LIBS parameter base device symmetry planewave_serial
  SOURCES test_dfpt_pw.cpp test_dfpt_pw_solve.cpp test_dfpt_pw_q0.cpp
          ${dfpt_response_sources} test_dfpt_mocks.cpp test_dfpt_fixture.cpp)

addtest(
  TARGET MODULE_DFPT_symm_serial
  LIBS parameter planewave_serial device base symmetry
  SOURCES test_dfpt_symm.cpp test_dfpt_symm_rotate.cpp test_dfpt_symm_modes.cpp
          ../dfpt_symm.cpp)

# These single-process tests follow the configured build. KEEP_FEATURE_DEFINITIONS
# preserves __MPI only when enabled, matching the production planewave objects.
# Guard only tests that require an MPI runtime or a multi-rank launch.
addtest(
  TARGET MODULE_DFPT_pw_data_test
  KEEP_FEATURE_DEFINITIONS __MPI
  LIBS parameter base device symmetry
  SOURCES test_dfpt_pw_data.cpp
          test_dfpt_validation.cpp
          ../dfpt_validation.cpp
          ../dfpt_pw_data.cpp
          ../dfpt_pw_data_resp.cpp
          ../../../source_cell/qlist.cpp
          ../../../source_cell/reciprocal_grid.cpp
          ../../../source_psi/psi.cpp
          # Shared ctor/dtor stubs for the cell/spepot/Plus_U link closures.
          test_dfpt_mocks.cpp
          # Shared cubic-cell / stru_lib fixture.
          test_dfpt_stru_fixture.cpp)

addtest(
  TARGET MODULE_DFPT_kq_basis_test
  KEEP_FEATURE_DEFINITIONS __MPI
  LIBS parameter base device symmetry planewave
  SOURCES test_dfpt_kq_basis.cpp ../dfpt_kq_basis.cpp test_dfpt_mocks.cpp)

addtest(
  TARGET MODULE_DFPT_stern_test
  KEEP_FEATURE_DEFINITIONS __MPI
  LIBS parameter base device symmetry
  SOURCES test_dfpt_stern.cpp ../dfpt_stern.cpp test_dfpt_mocks.cpp)

addtest(
  TARGET MODULE_DFPT_pw_run_test
  KEEP_FEATURE_DEFINITIONS __MPI
  LIBS parameter base device symmetry planewave
  SOURCES test_dfpt_pw_run.cpp
          ${dfpt_response_sources}
          # Shared ctor/dtor stubs for the cell/spepot/charge/Plus_U closures.
          test_dfpt_mocks.cpp
          # Shared cubic-cell / stru_lib fixture.
          test_dfpt_stru_fixture.cpp)

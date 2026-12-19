# The serial FFT tests use the shared planewave_serial objects. PW_Basis
# changes layout under __MPI, so compile their DFPT sources with the same ABI.
abacus_disable_feature_definitions(__MPI)
abacus_disable_feature_definitions(__EXX)
abacus_disable_feature_definitions(__CUDA)
abacus_disable_feature_definitions(__UT_USE_CUDA)
abacus_disable_feature_definitions(__ROCM)
abacus_disable_feature_definitions(__UT_USE_ROCM)
abacus_disable_feature_definitions(__MLALGO)

# Only sources shared by tests with the same PW ABI need an object library.
# AddTest supplies the test framework and numerical libraries at link time.
function(dfpt_test_objects target)
  add_library(${target} OBJECT ${ARGN})
  if(ENABLE_COVERAGE)
    add_coverage(${target})
  endif()
endfunction()

set(data_sources
    ../dfpt_pw_data.cpp ../dfpt_pw_data_resp.cpp ../../../source_cell/qlist.cpp
    ../../../source_cell/reciprocal_grid.cpp ../../../source_psi/psi.cpp)
set(pert_sources ../dfpt_pert.cpp ../dfpt_pert_vkb.cpp ../dfpt_pert_nl.cpp)
set(rho_sources ../dfpt_rho.cpp ../dfpt_rho_mix.cpp
                ../../../source_estate/module_charge/chg_tools.cpp)
# Build the Ewald helpers here because hamilt_general follows the configured ABI.
set(phon_sources
    ../dfpt_phon.cpp
    ../dfpt_phon_asr.cpp
    ../dfpt_phon_ewald.cpp
    ../dfpt_phon_elec.cpp
    ../dfpt_nscf.cpp
    ../../../source_hamilt/module_ewald/h_ewald_pw.cpp
    ../../../source_hamilt/module_ewald/dnrm2.cpp)
set(q0_sources ../dfpt_q0.cpp ../dfpt_q0_pos.cpp)
set(driver_sources
    ../dfpt_pw.cpp
    ../dfpt_pw_init.cpp
    ../dfpt_pw_run.cpp
    ../dfpt_pw_orbit.cpp
    ../dfpt_pw_solve.cpp
    ../dfpt_pw_q0.cpp
    ../dfpt_metal.cpp
    ../dfpt_hamilt_shift.cpp)

dfpt_test_objects(dfpt_ut_pert ${pert_sources})
dfpt_test_objects(dfpt_ut_rho ${rho_sources})
dfpt_test_objects(dfpt_ut_phon ${phon_sources})
dfpt_test_objects(dfpt_ut_q0 ${q0_sources})
dfpt_test_objects(dfpt_ut_session ../dfpt_run_session.cpp)
dfpt_test_objects(dfpt_ut_symm ../dfpt_symm.cpp)
set(serial_kernels dfpt_ut_pert dfpt_ut_rho dfpt_ut_phon dfpt_ut_q0
                   dfpt_ut_session dfpt_ut_symm)

dfpt_test_objects(dfpt_ut_config_mocks test_dfpt_mocks.cpp)
dfpt_test_objects(dfpt_ut_config_kq ../dfpt_kq_basis.cpp)
dfpt_test_objects(dfpt_ut_config_stern ../dfpt_stern.cpp)
if(ENABLE_MPI)
  dfpt_test_objects(dfpt_ut_serial_data ${data_sources} test_dfpt_mocks.cpp
                    test_dfpt_fixture.cpp)
  dfpt_test_objects(dfpt_ut_serial_kq ../dfpt_kq_basis.cpp)
  dfpt_test_objects(dfpt_ut_config_data ${data_sources} ../dfpt_validation.cpp
                    test_dfpt_stru_fixture.cpp)
  set_property(
    TARGET dfpt_ut_config_data dfpt_ut_config_mocks dfpt_ut_config_kq
           dfpt_ut_config_stern PROPERTY ABACUS_KEPT_FEATURE_DEFINITIONS __MPI)
  set(serial_data dfpt_ut_serial_data)
  set(serial_basis ${serial_data} dfpt_ut_serial_kq)
  set(config_data dfpt_ut_config_data)

  # Only one executable per ABI needs these remaining sources.
  set(serial_driver_sources ${driver_sources} ../dfpt_validation.cpp
                            ../dfpt_stern.cpp)
  set(config_driver_sources
      ${driver_sources}
      ${pert_sources}
      ${rho_sources}
      ${phon_sources}
      ${q0_sources}
      ../dfpt_run_session.cpp
      ../dfpt_symm.cpp)
else()
  # Both sets of tests can share implementations, but use distinct fixtures.
  dfpt_test_objects(dfpt_ut_data ${data_sources})
  dfpt_test_objects(dfpt_ut_validation ../dfpt_validation.cpp)
  dfpt_test_objects(dfpt_ut_driver ${driver_sources})
  dfpt_test_objects(dfpt_ut_fixture test_dfpt_fixture.cpp)
  dfpt_test_objects(dfpt_ut_stru_fixture test_dfpt_stru_fixture.cpp)
  set(serial_data dfpt_ut_data dfpt_ut_config_mocks dfpt_ut_fixture)
  set(serial_basis ${serial_data} dfpt_ut_config_kq)
  set(config_data dfpt_ut_data dfpt_ut_validation dfpt_ut_stru_fixture)
  set(serial_driver_libs dfpt_ut_driver dfpt_ut_validation dfpt_ut_config_stern)
  set(config_driver_libs dfpt_ut_driver ${serial_kernels})
endif()

set(core_libs parameter base device symmetry)
set(fft_libs parameter planewave_serial device base symmetry)

addtest(
  TARGET MODULE_DFPT_session_serial
  LIBS dfpt_ut_session parameter base device
  SOURCES test_dfpt_run_session.cpp)

addtest(
  TARGET MODULE_DFPT_pert_serial
  LIBS dfpt_ut_pert ${serial_basis} ${fft_libs}
  SOURCES test_dfpt_pert.cpp)

addtest(
  TARGET MODULE_DFPT_rho_serial
  LIBS dfpt_ut_rho ${serial_basis} ${fft_libs}
  SOURCES test_dfpt_convergence.cpp test_dfpt_rho.cpp test_dfpt_rho_mix.cpp)

addtest(
  TARGET MODULE_DFPT_phon_serial
  LIBS dfpt_ut_phon dfpt_ut_rho dfpt_ut_pert ${serial_basis} ${fft_libs}
  SOURCES test_dfpt_phon_ewald.cpp test_dfpt_nscf.cpp test_dfpt_phon_elec.cpp
          test_dfpt_phon_asr.cpp test_dfpt_phon_asr_tensor.cpp
          test_dfpt_phon.cpp)

addtest(
  TARGET MODULE_DFPT_q0_serial
  LIBS dfpt_ut_q0 dfpt_ut_pert ${serial_basis} ${fft_libs}
  SOURCES test_dfpt_q0.cpp test_dfpt_q0_pos.cpp)

addtest(
  TARGET MODULE_DFPT_write_dyn_serial
  LIBS ${serial_data} ${fft_libs}
  SOURCES test_dfpt_write_dyn.cpp ../dfpt_write_dyn.cpp)

if(ENABLE_LIBXC)
  # Libxc::xc supplies its own include search path for this target.
  addtest(
    TARGET MODULE_DFPT_xc_analytic_serial
    LIBS ${fft_libs} Libxc::xc
    SOURCES test_dfpt_xc_analytic.cpp
            ../dfpt_xc_analytic.cpp
            ${rho_sources}
            ${data_sources}
            ../dfpt_kq_basis.cpp
            test_dfpt_mocks.cpp
            test_dfpt_fixture.cpp)
endif()

addtest(
  TARGET MODULE_DFPT_response_serial
  LIBS ${serial_driver_libs} ${serial_kernels} ${serial_basis} ${core_libs}
       planewave_serial
  SOURCES test_dfpt_pw.cpp test_dfpt_pw_solve.cpp test_dfpt_pw_q0.cpp
          ${serial_driver_sources})

addtest(
  TARGET MODULE_DFPT_symm_serial
  LIBS dfpt_ut_symm ${fft_libs}
  SOURCES test_dfpt_symm.cpp test_dfpt_symm_rotate.cpp test_dfpt_symm_modes.cpp)

# These single-process tests follow the configured planewave ABI.
set(config_libs dfpt_ut_config_mocks ${core_libs})
addtest(
  TARGET MODULE_DFPT_pw_data_test
  KEEP_FEATURE_DEFINITIONS __MPI
  LIBS ${config_data} ${config_libs}
  SOURCES test_dfpt_pw_data.cpp test_dfpt_validation.cpp)

addtest(
  TARGET MODULE_DFPT_kq_basis_test
  KEEP_FEATURE_DEFINITIONS __MPI
  LIBS dfpt_ut_config_kq ${config_libs} planewave
  SOURCES test_dfpt_kq_basis.cpp)

addtest(
  TARGET MODULE_DFPT_stern_test
  KEEP_FEATURE_DEFINITIONS __MPI
  LIBS dfpt_ut_config_stern ${config_libs}
  SOURCES test_dfpt_stern.cpp)

if(ENABLE_MPI)
  # Share the MPI objects with the driver test. The serial FFT targets use a
  # different PW_Basis layout and must retain their own copies.
  set(shift_sources ../dfpt_hamilt_shift.cpp ../dfpt_pert_vkb.cpp)
  dfpt_test_objects(dfpt_ut_config_shift ${shift_sources})
  set_property(TARGET dfpt_ut_config_shift
               PROPERTY ABACUS_KEPT_FEATURE_DEFINITIONS __MPI)
  list(REMOVE_ITEM config_driver_sources ${shift_sources})
  set(config_driver_libs dfpt_ut_config_shift)

  set(shift_test MODULE_DFPT_hamilt_shift_test)
  addtest(
    TARGET ${shift_test}
    KEEP_FEATURE_DEFINITIONS __MPI
    LIBS dfpt_ut_config_shift dfpt_ut_config_kq ${config_libs} planewave
    SOURCES test_dfpt_hamilt_shift.cpp)
  foreach(ranks IN ITEMS 1 2 4)
    set(entry ${shift_test})
    if(ranks GREATER 1)
      set(entry ${shift_test}_mpi_${ranks})
      add_test(
        NAME ${entry}
        COMMAND
          ${MPIEXEC_EXECUTABLE} ${MPIEXEC_NUMPROC_FLAG} ${ranks}
          ${MPIEXEC_PREFLAGS} $<TARGET_FILE:${shift_test}> ${MPIEXEC_POSTFLAGS})
    endif()
    set_tests_properties(
      ${entry}
      PROPERTIES
        PROCESSORS
        ${ranks}
        ENVIRONMENT
        "DFPT_TEST_RANKS=${ranks};OMP_NUM_THREADS=1;OPENBLAS_NUM_THREADS=1;MKL_NUM_THREADS=1"
    )
  endforeach()
endif()

addtest(
  TARGET MODULE_DFPT_pw_run_test
  KEEP_FEATURE_DEFINITIONS __MPI
  LIBS ${config_driver_libs} ${config_data} dfpt_ut_config_kq
       dfpt_ut_config_stern ${config_libs} planewave
  SOURCES test_dfpt_pw_run.cpp ${config_driver_sources})

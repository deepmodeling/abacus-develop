# The serial FFT tests use the shared planewave_serial objects. PW_Basis
# changes layout under __MPI, so compile their DFPT sources with the same ABI.
abacus_disable_feature_definitions(__MPI)
abacus_disable_feature_definitions(__EXX)
abacus_disable_feature_definitions(__CUDA)
abacus_disable_feature_definitions(__UT_USE_CUDA)
abacus_disable_feature_definitions(__ROCM)
abacus_disable_feature_definitions(__UT_USE_ROCM)
abacus_disable_feature_definitions(__MLALGO)

# Share only objects built for the same PW ABI. Pass them through SOURCES so
# AddTest still owns each executable's link dependencies and test registration.
function(dfpt_test_objects name)
  set(target dfpt_ut_${name})
  add_library(${target} OBJECT ${ARGN})
  target_link_libraries(${target} PRIVATE GTest::gtest GTest::gmock
                                          abacus::linalg_libs)
  if(ENABLE_COVERAGE)
    add_coverage(${target})
  endif()
  if(ENABLE_GOOGLEBENCH)
    target_link_libraries(${target} PRIVATE benchmark::benchmark)
  endif()
  set(${name}
      $<TARGET_OBJECTS:${target}>
      PARENT_SCOPE)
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

dfpt_test_objects(pert ${pert_sources})
dfpt_test_objects(rho ${rho_sources})
dfpt_test_objects(phon ${phon_sources})
dfpt_test_objects(q0 ${q0_sources})
dfpt_test_objects(session ../dfpt_run_session.cpp)
dfpt_test_objects(symm ../dfpt_symm.cpp)
set(serial_kernels ${pert} ${rho} ${phon} ${q0} ${session} ${symm})

dfpt_test_objects(config_mocks test_dfpt_mocks.cpp)
dfpt_test_objects(config_kq ../dfpt_kq_basis.cpp)
dfpt_test_objects(config_stern ../dfpt_stern.cpp)
if(ENABLE_MPI)
  dfpt_test_objects(serial_data ${data_sources} test_dfpt_mocks.cpp
                    test_dfpt_fixture.cpp)
  dfpt_test_objects(serial_kq ../dfpt_kq_basis.cpp)
  dfpt_test_objects(config_data ${data_sources} ../dfpt_validation.cpp
                    test_dfpt_stru_fixture.cpp)
  set_property(
    TARGET dfpt_ut_config_data dfpt_ut_config_mocks dfpt_ut_config_kq
           dfpt_ut_config_stern PROPERTY ABACUS_KEPT_FEATURE_DEFINITIONS __MPI)

  # Only one executable per ABI needs these remaining sources.
  set(serial_driver ${driver_sources} ../dfpt_validation.cpp ../dfpt_stern.cpp)
  set(config_driver
      ${driver_sources}
      ${pert_sources}
      ${rho_sources}
      ${phon_sources}
      ${q0_sources}
      ../dfpt_run_session.cpp
      ../dfpt_symm.cpp)
else()
  # Both sets of tests can share implementations, but use distinct fixtures.
  dfpt_test_objects(data ${data_sources})
  dfpt_test_objects(validation ../dfpt_validation.cpp)
  dfpt_test_objects(driver ${driver_sources})
  dfpt_test_objects(fixture test_dfpt_fixture.cpp)
  dfpt_test_objects(stru_fixture test_dfpt_stru_fixture.cpp)
  set(serial_data ${data} ${config_mocks} ${fixture})
  set(serial_kq ${config_kq})
  set(serial_driver ${driver} ${validation} ${config_stern})
  set(config_data ${data} ${validation} ${stru_fixture})
  set(config_driver ${driver} ${serial_kernels})
endif()

set(fft_libs parameter planewave_serial device base symmetry)
set(serial_basis ${serial_data} ${serial_kq})

addtest(
  TARGET MODULE_DFPT_session_serial
  LIBS parameter base device
  SOURCES test_dfpt_run_session.cpp ${session})

addtest(
  TARGET MODULE_DFPT_pert_serial
  LIBS ${fft_libs}
  SOURCES test_dfpt_pert.cpp ${serial_basis} ${pert})

addtest(
  TARGET MODULE_DFPT_rho_serial
  LIBS ${fft_libs}
  SOURCES test_dfpt_convergence.cpp test_dfpt_rho.cpp test_dfpt_rho_mix.cpp
          ${serial_basis} ${rho})

addtest(
  TARGET MODULE_DFPT_phon_serial
  LIBS ${fft_libs}
  SOURCES test_dfpt_phon_ewald.cpp
          test_dfpt_nscf.cpp
          test_dfpt_phon_elec.cpp
          test_dfpt_phon_asr.cpp
          test_dfpt_phon_asr_tensor.cpp
          test_dfpt_phon.cpp
          ${serial_basis}
          ${phon}
          ${rho}
          ${pert})

addtest(
  TARGET MODULE_DFPT_q0_serial
  LIBS ${fft_libs}
  SOURCES test_dfpt_q0.cpp test_dfpt_q0_pos.cpp ${serial_basis} ${q0} ${pert})

addtest(
  TARGET MODULE_DFPT_write_dyn_serial
  LIBS ${fft_libs}
  SOURCES test_dfpt_write_dyn.cpp ../dfpt_write_dyn.cpp ${serial_data})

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
  LIBS parameter base device symmetry planewave_serial
  SOURCES test_dfpt_pw.cpp test_dfpt_pw_solve.cpp test_dfpt_pw_q0.cpp
          ${serial_basis} ${serial_kernels} ${serial_driver})

addtest(
  TARGET MODULE_DFPT_symm_serial
  LIBS ${fft_libs}
  SOURCES test_dfpt_symm.cpp test_dfpt_symm_rotate.cpp test_dfpt_symm_modes.cpp
          ${symm})

# These single-process tests follow the configured planewave ABI.
set(config_libs parameter base device symmetry)
addtest(
  TARGET MODULE_DFPT_pw_data_test
  KEEP_FEATURE_DEFINITIONS __MPI
  LIBS ${config_libs}
  SOURCES test_dfpt_pw_data.cpp test_dfpt_validation.cpp ${config_data}
          ${config_mocks})

addtest(
  TARGET MODULE_DFPT_kq_basis_test
  KEEP_FEATURE_DEFINITIONS __MPI
  LIBS ${config_libs} planewave
  SOURCES test_dfpt_kq_basis.cpp ${config_kq} ${config_mocks})

addtest(
  TARGET MODULE_DFPT_stern_test
  KEEP_FEATURE_DEFINITIONS __MPI
  LIBS ${config_libs}
  SOURCES test_dfpt_stern.cpp ${config_stern} ${config_mocks})

addtest(
  TARGET MODULE_DFPT_pw_run_test
  KEEP_FEATURE_DEFINITIONS __MPI
  LIBS ${config_libs} planewave
  SOURCES test_dfpt_pw_run.cpp ${config_data} ${config_mocks} ${config_kq}
          ${config_stern} ${config_driver})

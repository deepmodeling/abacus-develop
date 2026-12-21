set(MODULE_NAME module_dfpt)

set(SOURCES
    dfpt_pw.cpp
    dfpt_pw_init.cpp
    dfpt_pw_run.cpp
    dfpt_pw_orbit.cpp
    dfpt_pw_mesh.cpp
    dfpt_pw_solve.cpp
    dfpt_pw_q0.cpp
    dfpt_pw_data.cpp
    dfpt_pw_data_resp.cpp
    dfpt_kq_basis.cpp
    dfpt_pert.cpp
    dfpt_pert_vkb.cpp
    dfpt_pert_nl.cpp
    dfpt_run_session.cpp
    dfpt_stern.cpp
    dfpt_symm.cpp
    dfpt_symm_modes.cpp
    dfpt_symm_rotate.cpp
    dfpt_symm_q.cpp
    dfpt_response_mesh.cpp
    dfpt_validation.cpp
    dfpt_nscf.cpp
    dfpt_rho.cpp
    dfpt_rho_mix.cpp
    dfpt_phon.cpp
    dfpt_phon_asr.cpp
    dfpt_phon_ewald.cpp
    dfpt_phon_elec.cpp
    dfpt_write_dyn.cpp
    dfpt_q0.cpp
    dfpt_q0_pos.cpp
    dfpt_metal.cpp
    dfpt_hamilt_shift.cpp)

set(HEADERS
    dfpt_pw.h
    dfpt_pw_data.h
    dfpt_kq_basis.h
    dfpt_pert.h
    dfpt_convergence.h
    dfpt_run_session.h
    dfpt_stern.h
    dfpt_nscf.h
    dfpt_symm_q.h
    dfpt_response_mesh.h
    dfpt_rho.h
    dfpt_phon.h
    dfpt_q0.h
    dfpt_metal.h
    dfpt_hamilt_shift.h
    dfpt_xc_analytic.h
    dfpt_validation.h)

add_library(${MODULE_NAME} ${SOURCES} ${HEADERS})

# analytic libxc kernel for the DFPT first-order XC response; the source is
# an empty translation unit without libxc, so an unconditional build keeps
# every consumer linkable either way
if(ENABLE_LIBXC)
  target_sources(${MODULE_NAME} PRIVATE dfpt_xc_analytic.cpp)
  target_link_libraries(${MODULE_NAME} PUBLIC Libxc::xc)
endif()

# ground-state extraction helpers (veff, XC guard, nlcc vxc); the non-libxc
# build_xc_first_order path returns null (the ESolver layer constructs the
# FDM kernel), so this file is always compiled
target_sources(${MODULE_NAME} PRIVATE dfpt_gs_extract.cpp)

target_include_directories(${MODULE_NAME} PUBLIC ${CMAKE_CURRENT_SOURCE_DIR})

target_link_libraries(${MODULE_NAME} PUBLIC base cell psi elecstate
                                            module_pwdft)

if(BUILD_TESTING)
  # Only sources shared by tests with the same PW ABI need an object library.
  # AddTest supplies the test framework and numerical libraries at link time.
  function(dfpt_test_objects target)
    add_library(${target} OBJECT ${ARGN})
    if(ENABLE_COVERAGE)
      add_coverage(${target})
    endif()
  endfunction()

  # Build these objects in the test directory so they inherit its feature
  # definitions. Only compatible PW_Basis layouts can share FFT objects.
  function(dfpt_pw_objects data_sources driver_sources run_sources
           shift_sources serial_kernels)
    if(ENABLE_MPI)
      dfpt_test_objects(dfpt_ut_serial_data ${data_sources} test_dfpt_mocks.cpp)
      dfpt_test_objects(dfpt_ut_serial_kq ../dfpt_kq_basis.cpp)
      dfpt_test_objects(dfpt_ut_config_data ${data_sources}
                        ../dfpt_validation.cpp test_dfpt_stru_fixture.cpp)
      dfpt_test_objects(dfpt_ut_config_shift ${shift_sources})
      set_property(
        TARGET dfpt_ut_config_data dfpt_ut_config_mocks dfpt_ut_config_kq
               dfpt_ut_config_stern dfpt_ut_config_shift
        PROPERTY ABACUS_KEPT_FEATURE_DEFINITIONS __MPI)

      set(serial_data dfpt_ut_serial_data dfpt_ut_fixture)
      set(serial_kq dfpt_ut_serial_kq)
      set(config_data
          dfpt_ut_config_data
          PARENT_SCOPE)
      set(serial_driver_libs
          dfpt_ut_validation
          PARENT_SCOPE)
      set(serial_driver_sources
          ${driver_sources} ../dfpt_stern.cpp
          PARENT_SCOPE)

      # Both the driver and the shift test link the MPI objects exactly once.
      list(REMOVE_ITEM run_sources ${shift_sources})
      set(config_driver_sources
          ${run_sources}
          PARENT_SCOPE)
      set(config_driver_libs
          dfpt_ut_config_shift
          PARENT_SCOPE)
    else()
      dfpt_test_objects(dfpt_ut_data ${data_sources})
      dfpt_test_objects(dfpt_ut_driver ${driver_sources})
      dfpt_test_objects(dfpt_ut_stru_fixture test_dfpt_stru_fixture.cpp)
      set(serial_data dfpt_ut_data dfpt_ut_config_mocks dfpt_ut_fixture)
      set(serial_kq dfpt_ut_config_kq)
      set(config_data
          dfpt_ut_data dfpt_ut_validation dfpt_ut_stru_fixture
          PARENT_SCOPE)
      set(serial_driver_libs
          dfpt_ut_driver dfpt_ut_validation dfpt_ut_config_stern
          PARENT_SCOPE)
      set(config_driver_libs
          dfpt_ut_driver ${serial_kernels}
          PARENT_SCOPE)
      set(serial_driver_sources
          ""
          PARENT_SCOPE)
      set(config_driver_sources
          ""
          PARENT_SCOPE)
    endif()
    set(serial_data
        ${serial_data}
        PARENT_SCOPE)
    set(serial_basis
        ${serial_data} ${serial_kq}
        PARENT_SCOPE)
  endfunction()

  # AddTest already registers the direct run in the unit test directory.
  function(dfpt_mpi_test target)
    if(NOT ENABLE_MPI)
      return()
    endif()
    addtest(TARGET ${target} KEEP_FEATURE_DEFINITIONS __MPI ${ARGN})
    foreach(np IN ITEMS 1 2 4)
      set(entry ${target})
      if(np GREATER 1)
        if(NOT MPIEXEC_EXECUTABLE)
          message(WARNING "No MPI launcher for ${target} with ${np} ranks")
          continue()
        endif()
        set(entry ${target}_mpi_${np})
        add_test(
          NAME ${entry}
          COMMAND
            ${MPIEXEC_EXECUTABLE} ${MPIEXEC_NUMPROC_FLAG} ${np}
            ${MPIEXEC_PREFLAGS} $<TARGET_FILE:${target}> ${MPIEXEC_POSTFLAGS})
      endif()
      set_tests_properties(${entry} PROPERTIES PROCESSORS ${np})
      set_property(
        TEST ${entry}
        APPEND
        PROPERTY ENVIRONMENT "DFPT_TEST_RANKS=${np}" "OMP_NUM_THREADS=1"
                 "OPENBLAS_NUM_THREADS=1" "MKL_NUM_THREADS=1")
    endforeach()
  endfunction()

  add_subdirectory(unittests)
endif()

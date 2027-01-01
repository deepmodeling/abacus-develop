if(ENABLE_MPI)
  set(lr_mpi_test_main ../../../source_base/test/mpi_test_main.cpp)
endif()
if(ENABLE_LIBXC)
  addtest(
    TARGET MODULE_LR_xc_kxc
    LIBS Libxc::xc
    SOURCES ../unittests/test_xc_kxc.cpp ../potentials/xc_kxc.cpp)
endif()

addtest(
  TARGET MODULE_LR_exx_projection
  LIBS base parameter ${math_libs} container device
  SOURCES test_exx_proj.cpp ../exx_proj.cpp)

set(lr_davidson_test_sources test_lr_davidson.cpp ../lr_davidson.cpp
                             ../../../source_hsolver/diago_dav_subspace.cpp)
set(lr_davidson_test_libs parameter base device container psi)
if(ENABLE_MPI)
  list(APPEND lr_davidson_test_sources ../../../source_hsolver/diag_hs_para.cpp
       ../../../source_hsolver/diago_pxxxgvx.cpp
       ../../../source_hsolver/diago_scalapack.cpp)
  if(ENABLE_ELPA)
    list(APPEND lr_davidson_test_sources ../../../source_hsolver/diago_elpa.cpp)
    list(APPEND lr_davidson_test_libs genelpa ELPA::ELPA)
  endif()
endif()
addtest(
  TARGET MODULE_LR_davidson
  LIBS ${lr_davidson_test_libs}
  SOURCES ${lr_davidson_test_sources})
if(ENABLE_MPI)
  add_test(
    NAME MODULE_LR_davidson_mpi
    COMMAND ${MPIEXEC_EXECUTABLE} ${MPIEXEC_NUMPROC_FLAG} 4 ${MPIEXEC_PREFLAGS}
            $<TARGET_FILE:MODULE_LR_davidson> ${MPIEXEC_POSTFLAGS})
  set_tests_properties(MODULE_LR_davidson_mpi PROPERTIES PROCESSORS 4 TIMEOUT
                                                         120)
endif()

addtest(
  TARGET MODULE_LR_grad_degen
  LIBS base parameter ${math_libs} container device
  SOURCES test_grad_degen.cpp test_grad_jt.cpp ../grad_degen.cpp ../grad_jt.cpp)

if(ENABLE_MPI)
  addtest(
    TARGET MODULE_LR_zeqlin_solv
    LIBS base
         parameter
         ${math_libs}
         container
         device
         psi
         MPI::MPI_CXX
    SOURCES test_zeqlin_solv.cpp ${lr_mpi_test_main} ../zeq_cg.cpp
            ../zeqlin_solv.cpp ../utils/lr_util.cpp)
  add_test(
    NAME MODULE_LR_zeqlin_failure_mpi
    COMMAND
      ${MPIEXEC_EXECUTABLE} ${MPIEXEC_NUMPROC_FLAG} 4 ${MPIEXEC_PREFLAGS}
      $<TARGET_FILE:MODULE_LR_zeqlin_solv> ${MPIEXEC_POSTFLAGS}
      --gtest_filter=ZeqLinearSolverTest.*FailsCollectively*:ZeqCGReview.*)
  set_tests_properties(
    MODULE_LR_zeqlin_failure_mpi
    PROPERTIES PROCESSORS 4 TIMEOUT 60 ENVIRONMENT
               "OMP_NUM_THREADS=1;MKL_NUM_THREADS=1;OPENBLAS_NUM_THREADS=1")
endif()

addtest(
  TARGET MODULE_LR_gradient_amplitudes
  LIBS base parameter ${math_libs} container device
  SOURCES test_lr_amp.cpp)

# AO construction shares the existing two-center mock fixture with operator tests.
set(root_overlap_test_sources
    ../state_ovlp.cpp
    ../../module_operator_lcao/ovlp_block.cpp
    ../../module_operator_lcao/test/tmp_mocks.cpp
    ../../../source_basis/module_ao/parallel_orbitals.cpp
    ../../../source_basis/module_ao/orb_atomic_lm.cpp
    ../../../source_hamilt/operator.cpp
    ../../../source_hamilt/module_hcontainer/base_matrix.cpp
    ../../../source_hamilt/module_hcontainer/hcontainer.cpp
    ../../../source_hamilt/module_hcontainer/atom_pair.cpp
    ../../../source_hamilt/module_hcontainer/func_folding.cpp)

addtest(
  TARGET MODULE_LR_state_ovlp
  LIBS base parameter ${math_libs} container device psi
  SOURCES test_state_ovlp.cpp state_ovlp_test.h ${root_overlap_test_sources})

addtest(
  TARGET MODULE_LR_state_group
  LIBS base parameter ${math_libs} container device
  SOURCES test_state_group.cpp ../state_group.cpp)

set(state_track_test_sources
    test_state_track.cpp ../state_track.cpp ../state_group.cpp
    ../grad_degen.cpp ${root_overlap_test_sources})
if(ENABLE_MPI)
  list(APPEND state_track_test_sources
       ../../../source_base/test/mpi_test_main.cpp)
endif()
addtest(
  TARGET MODULE_LR_state_track
  LIBS base parameter ${math_libs} container device psi
  SOURCES ${state_track_test_sources})

set(cal_edm_test_sources test_cal_edm.cpp ../cal_edm.cpp ../utils/lr_util.cpp)
if(ENABLE_MPI)
  list(APPEND cal_edm_test_sources ../../../source_base/test/mpi_test_main.cpp)
endif()
addtest(
  TARGET MODULE_LR_cal_edm
  LIBS base parameter ${math_libs} container device psi
  SOURCES ${cal_edm_test_sources})

# LR/DM adapter regressions belong to LR; estate must not depend on this module.
set(lr_dm_test_sources
    test_dm_diff.cpp
    ../dm_trans/dm_diff_ser.cpp
    ../exx_proj.cpp
    test_lr_util.cpp
    test_lr_xc.cpp
    ../utils/lr_xc.cpp
    ../utils/lr_util.cpp
    ../utils/lr_sparse.cpp
    ../../spar_hsr.cpp
    ../../../source_io/module_hs/hs_sparse_io.cpp
    ../../../source_io/module_hs/lat_r_csr.cpp
    ../../../source_cell/ucell_io.cpp
    ../../../source_estate/module_dm/density_matrix.cpp
    ../../../source_estate/module_dm/dmr_gamma.cpp
    ../../../source_estate/module_dm/dmr_init.cpp
    ../../../source_estate/module_dm/dm_setter.cpp
    ../../../source_estate/module_dm/dm_getter.cpp
    ../../../source_estate/module_dm/dm_tools.cpp
    ../../../source_estate/module_dm/dmr_k.cpp
    ../../../source_estate/module_dm/dmr_td.cpp
    ../../../source_estate/module_dm/dmr_full.cpp
    ../../../source_estate/module_dm/unittests/tmp_mocks.cpp
    ../../../source_hamilt/module_hcontainer/base_matrix.cpp
    ../../../source_hamilt/module_hcontainer/hcontainer.cpp
    ../../../source_hamilt/module_hcontainer/atom_pair.cpp
    ../../../source_basis/module_ao/parallel_orbitals.cpp
    ../../../source_cell/klist.cpp
    ../../../source_cell/klist_io.cpp
    ../../../source_cell/parallel_kpoints.cpp
    ../../../source_cell/reciprocal_grid.cpp)
if(ENABLE_MPI)
  list(APPEND lr_dm_test_sources ../../../source_base/test/mpi_test_main.cpp)
endif()
addtest(
  TARGET MODULE_LR_dm_regressions
  LIBS parameter base device symmetry container psi
  SOURCES ${lr_dm_test_sources})

if(ENABLE_MPI)
  add_test(
    NAME MODULE_LR_sparse_rank_keys
    COMMAND
      ${MPIEXEC_EXECUTABLE} ${MPIEXEC_NUMPROC_FLAG} 4
      $<TARGET_FILE:MODULE_LR_dm_regressions>
      --gtest_filter=LRDMTest.SparseWriterKeepsSpinFilesAndDisjointRankKeys)
  set_tests_properties(MODULE_LR_sparse_rank_keys PROPERTIES PROCESSORS 4
                                                             TIMEOUT 60)

  foreach(np IN ITEMS 1 2 4)
    add_test(
      NAME MODULE_LR_plotter_wiring_np${np}
      COMMAND
        ${MPIEXEC_EXECUTABLE} ${MPIEXEC_NUMPROC_FLAG} ${np} ${MPIEXEC_PREFLAGS}
        $<TARGET_FILE:MODULE_LR_dm_regressions> ${MPIEXEC_POSTFLAGS}
        --gtest_filter=LRPlotterWiring.*)
    set_tests_properties(
      MODULE_LR_plotter_wiring_np${np}
      PROPERTIES PROCESSORS ${np} TIMEOUT 60 ENVIRONMENT "OMP_NUM_THREADS=1")
  endforeach()
endif()

if(ENABLE_MPI)
  add_test(
    NAME MODULE_LR_empty_z_mpi
    COMMAND
      ${MPIEXEC_EXECUTABLE} ${MPIEXEC_NUMPROC_FLAG} 4
      $<TARGET_FILE:MODULE_LR_zeqlin_solv>
      --gtest_filter=ZeqCGReview.EmptyBlocksJoinOperatorCollectives)
  set_tests_properties(
    MODULE_LR_empty_z_mpi
    PROPERTIES PROCESSORS 4 TIMEOUT 60 ENVIRONMENT
               "OMP_NUM_THREADS=1;MKL_NUM_THREADS=1;OPENBLAS_NUM_THREADS=1")
endif()

addtest(TARGET MODULE_LR_spectrum_weights SOURCES test_spectrum_weights.cpp)

addtest(
  TARGET MODULE_LR_util_print
  LIBS base parameter device container psi
  SOURCES test_lr_util_print.cpp)

set(lr_initial_guess_sources test_lr_initial_guess.cpp)
if(ENABLE_MPI)
  list(APPEND lr_initial_guess_sources
       ../../../source_base/test/mpi_test_main.cpp)
endif()
addtest(
  TARGET MODULE_LR_initial_guess
  LIBS base parameter device container
  SOURCES ${lr_initial_guess_sources})
if(ENABLE_MPI)
  add_test(
    NAME MODULE_LR_initial_guess_mpi
    COMMAND
      ${MPIEXEC_EXECUTABLE} ${MPIEXEC_NUMPROC_FLAG} 4 ${MPIEXEC_PREFLAGS}
      $<TARGET_FILE:MODULE_LR_initial_guess> ${MPIEXEC_POSTFLAGS}
      --gtest_filter=LRInitialGuess.AssemblesUnequalSpinBlocksAcrossKPoints)
  set_tests_properties(
    MODULE_LR_initial_guess_mpi
    PROPERTIES PROCESSORS 4 TIMEOUT 60 ENVIRONMENT
               "OMP_NUM_THREADS=1;MKL_NUM_THREADS=1;OPENBLAS_NUM_THREADS=1")
endif()

if(ENABLE_LIBXC)
  addtest(
    TARGET MODULE_LR_pot_hxc_lrtd
    LIBS base parameter device container psi Libxc::xc
    SOURCES test_pot_hxc_lrtd.cpp
            ../potentials/pot_hxc_lrtd.cpp
            ../kernel_pots.cpp
            ../utils/lr_xc.cpp
            ../potentials/pot_grad_xc.cpp
            ../potentials/xc_kernel.cpp
            ../potentials/xc_kxc.cpp
            ../utils/lr_util.cpp
            ../../../source_hamilt/module_xc/xc_functional.cpp
            ../../../source_hamilt/module_xc/libxc_setup.cpp)

  addtest(
    TARGET MODULE_LR_xc_kernel
    LIBS base parameter device container psi Libxc::xc
    SOURCES test_xc_kernel.cpp
            ../potentials/xc_kxc.cpp
            ../potentials/xc_kernel.cpp
            ../utils/lr_util.cpp
            ../../../source_hamilt/module_xc/xc_functional.cpp
            ../../../source_hamilt/module_xc/libxc_setup.cpp)

  addtest(
    TARGET MODULE_LR_pot_grad_xc
    LIBS base parameter device container psi Libxc::xc
    SOURCES test_pot_grad_xc.cpp
            ../potentials/pot_grad_xc.cpp
            ../potentials/xc_kernel.cpp
            ../potentials/xc_kxc.cpp
            ../utils/lr_util.cpp
            ../../../source_hamilt/module_xc/xc_functional.cpp
            ../../../source_hamilt/module_xc/libxc_setup.cpp)

  if(ENABLE_MPI)
    foreach(target MODULE_LR_pot_hxc_lrtd MODULE_LR_xc_kernel
                   MODULE_LR_pot_grad_xc)
      target_sources(${target}
                     PRIVATE ../../../source_base/test/mpi_test_main.cpp)
    endforeach()
    add_test(
      NAME MODULE_LR_xc_kernel_parallel
      COMMAND
        ${MPIEXEC_EXECUTABLE} ${MPIEXEC_NUMPROC_FLAG} 4 ${MPIEXEC_PREFLAGS}
        $<TARGET_FILE:MODULE_LR_xc_kernel> ${MPIEXEC_POSTFLAGS}
        --gtest_filter=KernelXCTest.HseGroundResponseFallback*:KernelXCTest.HseGroundResponseRetry*
    )
    set_tests_properties(MODULE_LR_xc_kernel_parallel PROPERTIES PROCESSORS 4)
  endif()
endif()

addtest(TARGET MODULE_LR_window_response SOURCES test_window_response_math.cpp
                                                 ../window_response_math.cpp)

if(ENABLE_MPI AND ENABLE_LIBRI)
  add_library(module_lr_libri_usage INTERFACE)
  target_link_libraries(module_lr_libri_usage INTERFACE LibRI::LibRI)
  addtest(
    TARGET MODULE_LR_exx_force_dm
    LIBS base parameter container device module_lr_libri_usage
    SOURCES test_exx_force_dm.cpp ../../../source_base/test/mpi_test_main.cpp)
endif()

addtest(
  TARGET MODULE_LR_nacv_tools
  LIBS base parameter device container psi
  SOURCES test_nacv_tools.cpp
          test_nacv.cpp
          test_nacv_ao.cpp
          test_nacv_response.cpp
          test_lr_state_io.cpp
          test_nacv_solver.cpp
          test_nacv_factor.cpp
          ../nacv_ao.cpp
          ../cal_edm.cpp
          ../dm_trans/dm_diff_ser.cpp
          ../dm_trans/dm_diff_par.cpp
          ../dm_trans/dm_trans_serial.cpp
          ../dm_trans/dm_trans_parallel.cpp
          ../nacv_tools.cpp
          ../lr_state_io.cpp
          ../nacv_factor.cpp
          ../utils/lr_xc.cpp
          ../nacv_solver.cpp
          ../utils/lr_util.cpp
          ${lr_mpi_test_main})
# Exercise the state writer with assertions disabled even in Debug test builds.
set_property(
  SOURCE ../lr_state_io.cpp
  APPEND
  PROPERTY COMPILE_DEFINITIONS NDEBUG)

if(ENABLE_MPI)
  function(add_nacv_mpi_test name ranks filter)
    add_test(
      NAME ${name}
      COMMAND
        ${MPIEXEC_EXECUTABLE} ${MPIEXEC_NUMPROC_FLAG} ${ranks}
        ${MPIEXEC_PREFLAGS} $<TARGET_FILE:MODULE_LR_nacv_tools>
        ${MPIEXEC_POSTFLAGS} --gtest_filter=${filter})
    set_tests_properties(${name} PROPERTIES PROCESSORS ${ranks})
  endfunction()

  set(nacv_mpi2 "ZeqCgMpi.*:NacvIoMpi.*:NacvAo.*:NacvEigenpairs.Distributed*")
  set(nacv_mpi4 "NacvFactorization.Distributed*")
  set_tests_properties(
    MODULE_LR_nacv_tools PROPERTIES ENVIRONMENT
                                    "GTEST_FILTER=-${nacv_mpi2}:${nacv_mpi4}")
  add_nacv_mpi_test(MODULE_LR_nacv_tools_mpi2 2 "${nacv_mpi2}")
  add_nacv_mpi_test(MODULE_LR_nacv_factorization_mpi4 4 "${nacv_mpi4}")
  set_tests_properties(MODULE_LR_nacv_tools MODULE_LR_nacv_tools_mpi2
                       PROPERTIES RESOURCE_LOCK nacv_tools_scratch)
endif()

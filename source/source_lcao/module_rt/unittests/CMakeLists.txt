set(SNAP_PSIBETA_CUDA_TEST_SOURCES)
if(USE_CUDA)
  list(APPEND SNAP_PSIBETA_CUDA_TEST_SOURCES
       ../kernels/cuda/snap_psibeta_kernel.cu
       ../kernels/cuda/snap_psibeta_gpu.cu)
endif()

addtest(
  TARGET MODULE_LCAO_tddft_snap_psibeta_half_test
  LIBS parameter
       base
       device
       orb
       numerical_atomic_orbitals
       nao_smoothgen
       tddft_test_lib
  SOURCES test_snap_psb_half_tddft.cpp
          ../radial_interpolation.cpp
          ../snap_proj_half_tddft.cpp
          ../snap_psb_half_tddft.cpp
          ../../center2orb.cpp
          ../../center2orb_orb11.cpp
          ../../center2orb_orb21.cpp
          ../../setup_nonlocal.cpp
          ../../../source_cell/atom_spec.cpp
          ../../../source_cell/atom_pseudo.cpp
          ../../../source_cell/pseudo.cpp
          ../../../source_cell/read_pp.cpp
          ../../../source_cell/read_pp_complete.cpp
          ../../../source_cell/read_pp_upf201.cpp
          ../../../source_cell/read_pp_upf100.cpp
          ../../../source_cell/read_pp_vwr.cpp
          ../../../source_cell/read_pp_blps.cpp
          ../../../source_cell/ucell_io.cpp
          ../../../source_lcao/module_op/pos_op_mat.cpp
          ../../../source_lcao/module_op/pos_op_basis.cpp
          ../../../source_lcao/module_op/pos_op_calc.cpp
          ../../../source_lcao/module_op/pos_op_writer.cpp
          ../../../source_io/module_hs/lat_r_csr.cpp
          ../../../source_lcao/module_op/pos_op_csr.cpp
          ../../../source_cell/soc.cpp
          ${SNAP_PSIBETA_CUDA_TEST_SOURCES})

addtest(
  TARGET MODULE_LCAO_tddft_fixed_occupied_set
  LIBS parameter base device
  SOURCES test_fixed_occupied_set.cpp ../fixed_occupied_set.cpp)

addtest(
  TARGET MODULE_LCAO_tddft_selected_bands
  LIBS parameter base device
  SOURCES test_selected_bands.cpp ../selected_bands.cpp
          ../fixed_occupied_set.cpp ../solve_propagation.cpp)
add_test(
  NAME MODULE_LCAO_tddft_selected_bands_parallel
  COMMAND ${MPIEXEC_EXECUTABLE} ${MPIEXEC_NUMPROC_FLAG} 4 ${MPIEXEC_PREFLAGS}
          $<TARGET_FILE:MODULE_LCAO_tddft_selected_bands> ${MPIEXEC_POSTFLAGS})
set_tests_properties(MODULE_LCAO_tddft_selected_bands_parallel
                     PROPERTIES PROCESSORS 4 TIMEOUT 120)

set(OCCUPIED_SOURCES
    ../occupied_lowdin.cpp ../selected_bands.cpp ../fixed_occupied_set.cpp
    ../../../source_hsolver/module_linalg/orthonormal_small.cpp
    ../../../source_hsolver/module_linalg/overlap_spectrum.cpp)

addtest(
  TARGET MODULE_LCAO_tddft_evolve_psi_test
  LIBS parameter base device tddft_test_lib
  SOURCES test_evolve_psi.cpp
          ../evolve_psi.cpp
          ../middle_hamilt.cpp
          ../norm_psi.cpp
          ${OCCUPIED_SOURCES}
          ../band_energy.cpp
          ../upsi.cpp
          ../solve_propagation.cpp
          ../propagator.cpp
          ../propagator_cn2.cpp
          ../propagator_taylor.cpp
          ../propagator_etrs.cpp
          ../../../source_basis/module_ao/parallel_orbitals.cpp
          ../../../source_io/module_energy/td_eij_io.cpp)

addtest(
  TARGET MODULE_LCAO_tddft_occupied_lowdin
  LIBS parameter base device container
  SOURCES test_occupied_lowdin.cpp ${OCCUPIED_SOURCES})
add_test(
  NAME MODULE_LCAO_tddft_occupied_lowdin_parallel
  COMMAND ${MPIEXEC_EXECUTABLE} ${MPIEXEC_NUMPROC_FLAG} 4 ${MPIEXEC_PREFLAGS}
          $<TARGET_FILE:MODULE_LCAO_tddft_occupied_lowdin> ${MPIEXEC_POSTFLAGS})
set_tests_properties(MODULE_LCAO_tddft_occupied_lowdin_parallel
                     PROPERTIES PROCESSORS 4 TIMEOUT 120)

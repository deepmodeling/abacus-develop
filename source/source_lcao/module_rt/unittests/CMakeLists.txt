addtest(
  TARGET MODULE_LCAO_tddft_evolve_psi_test
  LIBS parameter base device tddft_test_lib
  SOURCES test_evolve_psi.cpp
          ../evolve_psi.cpp
          ../middle_hamilt.cpp
          ../norm_psi.cpp
          ../band_energy.cpp
          ../upsi.cpp
          ../solve_propagation.cpp
          ../propagator.cpp
          ../propagator_cn2.cpp
          ../propagator_taylor.cpp
          ../propagator_etrs.cpp
          ../../../source_basis/module_ao/parallel_orbitals.cpp
          ../../../source_io/module_energy/td_eij_io.cpp)

configure_file("${ABACUS_TEST_DIR}/PP_ORB/C_gga_8au_100Ry_2s2p1d.orb"
               carbon.orb COPYONLY)
addtest(
  TARGET MODULE_LCAO_tddft_moving_gauge
  LIBS parameter base device orb numerical_atomic_orbitals nao_smoothgen
  SOURCES test_td_moving_gauge.cpp
          ../td_overlap_grad.cpp
          ../td_moving_gauge.cpp
          ../td_folding.cpp
          ../../../source_base/test/mpi_test_main.cpp
          ../../../source_hamilt/module_hcontainer/base_matrix.cpp
          ../../../source_hamilt/module_hcontainer/atom_pair.cpp
          ../../../source_hamilt/module_hcontainer/hcontainer.cpp
          ../../../source_hamilt/module_hcontainer/func_folding.cpp)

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

# Boundary correction owns only cell/orbital state, with no MD or HContainer model.
addtest(
  TARGET MODULE_LCAO_tddft_boundary_fix
  LIBS parameter base psi device
  SOURCES test_boundary_fix.cpp
          ../boundary_fix.cpp
          ../../../source_base/test/mpi_test_main.cpp
          ../../../source_basis/module_ao/parallel_orbitals.cpp
          ../../../source_cell/unitcell.cpp
          ../../../source_cell/unitcell_index.cpp
          ../../../source_cell/atom_spec.cpp
          ../../../source_cell/atom_pseudo.cpp
          ../../../source_cell/pseudo.cpp
          ../../../source_cell/magnetism.cpp
          ../../../source_cell/sep.cpp
          ../../../source_cell/sep_cell.cpp)

function(abacus_add_rt_test_variants name binary labels filter)
  if(NOT name STREQUAL binary)
    add_test(
      NAME ${name}
      COMMAND $<TARGET_FILE:${binary}>
      WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR})
  endif()
  set_tests_properties(
    ${name}
    PROPERTIES
      ENVIRONMENT
      "OMP_NUM_THREADS=1;MKL_NUM_THREADS=1;I_MPI_PIN=0;GTEST_FILTER=${filter}"
      LABELS "${labels}" TIMEOUT 60)
  foreach(rank_count IN ITEMS 1 4)
    foreach(thread_count IN ITEMS 1 4)
      if(rank_count EQUAL 1 AND thread_count EQUAL 1)
        continue()
      endif()
      set(test_name ${name}_np${rank_count}_omp${thread_count})
      math(EXPR processor_count "${rank_count} * ${thread_count}")
      add_test(
        NAME ${test_name}
        COMMAND
          ${MPIEXEC_EXECUTABLE} ${MPIEXEC_NUMPROC_FLAG} ${rank_count}
          ${MPIEXEC_PREFLAGS} $<TARGET_FILE:${binary}> ${MPIEXEC_POSTFLAGS}
        WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR})
      set_tests_properties(
        ${test_name}
        PROPERTIES
          ENVIRONMENT
          "OMP_NUM_THREADS=${thread_count};MKL_NUM_THREADS=1;I_MPI_PIN=0;GTEST_FILTER=${filter}"
          LABELS
          "${labels}"
          PROCESSORS
          ${processor_count}
          TIMEOUT
          60)
    endforeach()
  endforeach()
endfunction()

addtest(
  TARGET MODULE_LCAO_tddft_edm
  LIBS parameter base container device
  SOURCES test_td_edm.cpp ../td_edm.cpp
          ../../../source_base/test/mpi_test_main.cpp)
abacus_add_rt_test_variants(MODULE_LCAO_tddft_edm MODULE_LCAO_tddft_edm
                            "unit;rt" "*")

abacus_add_rt_test_variants(MODULE_LCAO_tddft_boundary_fix
                            MODULE_LCAO_tddft_boundary_fix "unit;rt" "*")

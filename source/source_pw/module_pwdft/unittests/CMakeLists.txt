abacus_disable_feature_definitions(__MLALGO)
abacus_disable_feature_definitions(__CUDA)
abacus_disable_feature_definitions(__ROCM)
abacus_disable_feature_definitions(__EXX)

addtest(
  TARGET MODULE_PW_stress_ewa
  LIBS parameter base device planewave cell_info
  SOURCES test_stress_ewa.cpp
          ../stress_ewa.cpp
          ../../../source_cell/stru_fac.cpp
          ../../../source_cell/magnetism.cpp
          ../../../source_hamilt/module_ewald/h_ewald_pw.cpp
          ../../../source_hamilt/module_ewald/dnrm2.cpp)
# Exercise the SF shape contract in the test and its copy of stress_ewa.cpp,
# including when the surrounding ABACUS build defines NDEBUG.
target_compile_options(MODULE_PW_stress_ewa PRIVATE -UNDEBUG)
set_tests_properties(MODULE_PW_stress_ewa PROPERTIES ENVIRONMENT
                                                     "OMP_NUM_THREADS=1")
add_test(
  NAME MODULE_PW_stress_ewa_mpi
  COMMAND ${MPIEXEC_EXECUTABLE} ${MPIEXEC_NUMPROC_FLAG} 2 ${MPIEXEC_PREFLAGS}
          $<TARGET_FILE:MODULE_PW_stress_ewa> ${MPIEXEC_POSTFLAGS})
set_tests_properties(MODULE_PW_stress_ewa_mpi
                     PROPERTIES ENVIRONMENT "OMP_NUM_THREADS=1" PROCESSORS 2)

addtest(
  TARGET MODULE_PW_pwdft_soc
  LIBS parameter
  SOURCES test_soc.cpp
          ../../../source_cell/soc.cpp
          ../../../source_base/global_variable.cpp
          ../../../source_base/global_function.cpp
          ../../../source_base/global_file.cpp
          ../../../source_base/tool_quit.cpp
          ../../../source_base/global_variable.cpp
          ../../../source_base/global_file.cpp
          ../../../source_base/memory_recorder.cpp
          ../../../source_base/timer.cpp
          ../../../source_base/module_external/blas_connector_base.cpp
          ../../../source_base/module_external/blas_connector_vector.cpp
          ../../../source_base/module_external/blas_connector_matrix.cpp
          ../../../source_base/parallel_global.cpp
          ../../../source_base/parallel_comm.cpp
          ../../../source_base/parallel_common.cpp
          ../../../source_base/parallel_reduce.cpp)

addtest(
  TARGET MODULE_PW_dftu_base_test
  LIBS parameter base device
  SOURCES test_dftu_base.cpp
          test_dftu_base_read.cpp
          test_dftu_base_write.cpp
          test_dftu_base_io.cpp
          ../dftu_base.cpp
          ../dftu_base_io.cpp
          ../dftu_base_read.cpp
          ../dftu_base_write.cpp
          ../dftu_pw_tools.cpp
          ../yukawa_screening.cpp
          ../../../source_estate/occ_matrix.cpp
          ../../../source_estate/occ_mixer.cpp
          ../../../source_cell/unitcell.cpp
          ../../../source_cell/unitcell_index.cpp
          ../../../source_cell/unitcell_stats.cpp
          ../../../source_cell/unitcell_setup.cpp
          ../../../source_cell/atom_spec.cpp
          ../../../source_cell/atom_pseudo.cpp
          ../../../source_cell/pseudo.cpp
          ../../../source_cell/magnetism.cpp
          ../../../source_cell/sep.cpp
          ../../../source_cell/sep_cell.cpp
          ../../../source_cell/read_atom_species.cpp
          ../../../source_cell/read_atoms.cpp
          ../../../source_cell/read_atoms_helper.cpp
          ../../../source_cell/cell_tools.cpp
          ../../../source_cell/print_cell.cpp
          ../../../source_cell/read_orb.cpp
          ../../../source_cell/read_stru.cpp
          ../../../source_cell/bcast_cell.cpp)

addtest(
  TARGET MODULE_PW_test_dftu_pw_tools
  LIBS parameter base device
  SOURCES test_dftu_pw_tools.cpp ../dftu_pw_tools.cpp)

addtest(
  TARGET MODULE_PW_structure_factor_test
  LIBS parameter base device planewave
  SOURCES test_stru_fac.cpp
          ../../../source_cell/stru_fac.cpp
          ../../../source_cell/unitcell.cpp
          ../../../source_cell/unitcell_index.cpp
          ../../../source_cell/unitcell_stats.cpp
          ../../../source_cell/unitcell_setup.cpp
          ../../../source_cell/update_cell.cpp
          ../../../source_cell/bcast_cell.cpp
          ../../../source_cell/print_cell.cpp
          ../../../source_cell/atom_spec.cpp
          ../../../source_cell/atom_pseudo.cpp
          ../../../source_cell/pseudo.cpp
          ../../../source_cell/read_stru.cpp
          ../../../source_cell/read_atom_species.cpp
          ../../../source_cell/read_atoms.cpp
          ../../../source_cell/read_atoms_helper.cpp
          ../../../source_cell/cell_tools.cpp
          ../../../source_cell/read_pp.cpp
          ../../../source_cell/read_pp_complete.cpp
          ../../../source_cell/read_pp_upf100.cpp
          ../../../source_cell/read_pp_upf201.cpp
          ../../../source_cell/read_pp_vwr.cpp
          ../../../source_cell/read_pp_blps.cpp
          ../../../source_cell/sep.cpp
          ../../../source_cell/sep_cell.cpp
          ../../../source_cell/read_pp_ucell.cpp
          ../../../source_cell/cal_wfc.cpp
          ../../../source_cell/cal_nelec_nband.cpp
          ../../../source_cell/read_orb.cpp)

addtest(
  TARGET MODULE_PW_pw_hybrid_source
  LIBS base device
  SOURCES test_pw_hybrid_source.cpp ../pw_hybrid_source.cpp)

addtest(
  TARGET MODULE_PW_nonlocal_maths
  LIBS parameter base device planewave
  SOURCES test_nonlocal_maths.cpp ../nonlocal_maths.cpp)
set_tests_properties(MODULE_PW_nonlocal_maths PROPERTIES ENVIRONMENT
                                                         "OMP_NUM_THREADS=1")

addtest(
  TARGET MODULE_PW_op_pw_meta
  LIBS parameter base device planewave_serial
  SOURCES test_op_pw_meta.cpp ../op_pw_meta.cpp ../op_pw.cpp
          ../../../source_hamilt/operator.cpp ../../../source_psi/psi.cpp)
# Match planewave_serial's class layout without changing MPI-enabled sibling tests.
target_compile_options(MODULE_PW_op_pw_meta PRIVATE -U__MPI)

addtest(
  TARGET MODULE_PW_op_pw_exx
  KEEP_FEATURE_DEFINITIONS __CUDA __ROCM
  LIBS parameter
       base
       device
       planewave
       cell_info
       symmetry
       container
  SOURCES test_op_pw_exx.cpp
          test_op_pw_exx_ace.cpp
          ../op_pw_exx.cpp
          ../op_pw_exx_ace.cpp
          ../op_pw_exx_fft.cpp
          ../op_pw_exx_pot.cpp
          ../op_pw_exx_vel.cpp
          ../exx_slab.cpp
          ../op_pw.cpp
          ../kernels/exx_batch_op.cpp
          ../../../source_hamilt/operator.cpp
          ../../../source_psi/psi.cpp
          ../../../source_cell/klist.cpp
          ../../../source_cell/klist_io.cpp
          ../../../source_cell/magnetism.cpp
          ../../../source_cell/parallel_kpoints.cpp
          ../../../source_cell/reciprocal_grid.cpp)
if(ENABLE_FLOAT_FFTW)
  target_sources(MODULE_PW_op_pw_exx PRIVATE ../kernels/exx_batch_op_float.cpp)
else()
  target_sources(MODULE_PW_op_pw_exx
                 PRIVATE ../kernels/exx_batch_op_float_stub.cpp)
endif()
set_tests_properties(MODULE_PW_op_pw_exx PROPERTIES ENVIRONMENT
                                                    "OMP_NUM_THREADS=1")

addtest(
  TARGET MODULE_PW_stress_exx
  KEEP_FEATURE_DEFINITIONS __CUDA __ROCM
  LIBS parameter
       base
       device
       planewave
       cell_info
       symmetry
       container
  SOURCES test_stress_exx.cpp
          ../stress_exx.cpp
          ../op_pw_exx.cpp
          ../op_pw_exx_ace.cpp
          ../op_pw_exx_fft.cpp
          ../op_pw_exx_pot.cpp
          ../exx_slab.cpp
          ../op_pw.cpp
          ../kernels/exx_batch_op.cpp
          ../../../source_hamilt/operator.cpp
          ../../../source_psi/psi.cpp
          ../../../source_cell/klist.cpp
          ../../../source_cell/klist_io.cpp
          ../../../source_cell/magnetism.cpp
          ../../../source_cell/parallel_kpoints.cpp
          ../../../source_cell/reciprocal_grid.cpp)
if(ENABLE_FLOAT_FFTW)
  target_sources(MODULE_PW_stress_exx PRIVATE ../kernels/exx_batch_op_float.cpp)
else()
  target_sources(MODULE_PW_stress_exx
                 PRIVATE ../kernels/exx_batch_op_float_stub.cpp)
endif()
set_tests_properties(MODULE_PW_stress_exx PROPERTIES ENVIRONMENT
                                                     "OMP_NUM_THREADS=1")

addtest(
  TARGET MODULE_PW_op_pw_exx_vel
  KEEP_FEATURE_DEFINITIONS __CUDA __ROCM
  LIBS parameter
       base
       device
       planewave
       cell_info
       symmetry
       container
  SOURCES test_op_pw_exx_vel.cpp
          ../op_pw_exx.cpp
          ../op_pw_exx_ace.cpp
          ../op_pw_exx_fft.cpp
          ../op_pw_exx_pot.cpp
          ../op_pw_exx_vel.cpp
          ../exx_slab.cpp
          ../op_pw.cpp
          ../kernels/exx_batch_op.cpp
          ../../../source_hamilt/operator.cpp
          ../../../source_psi/psi.cpp
          ../../../source_cell/klist.cpp
          ../../../source_cell/klist_io.cpp
          ../../../source_cell/magnetism.cpp
          ../../../source_cell/parallel_kpoints.cpp
          ../../../source_cell/reciprocal_grid.cpp)
if(ENABLE_FLOAT_FFTW)
  target_sources(MODULE_PW_op_pw_exx_vel
                 PRIVATE ../kernels/exx_batch_op_float.cpp)
else()
  target_sources(MODULE_PW_op_pw_exx_vel
                 PRIVATE ../kernels/exx_batch_op_float_stub.cpp)
endif()
set_tests_properties(MODULE_PW_op_pw_exx_vel PROPERTIES ENVIRONMENT
                                                         "OMP_NUM_THREADS=1")

addtest(
  TARGET MODULE_PW_op_pw_vel
  LIBS parameter
       base
       device
       planewave
       cell_info
       symmetry
       container
  SOURCES test_op_pw_vel.cpp
          ../op_pw_vel.cpp
          ../op_pw_ekin.cpp
          ../op_pw_meta.cpp
          ../op_pw_nl.cpp
          ../op_pw.cpp
          ../proj_derivs_pw.cpp
          ../velocity_workspace.cpp
          ../nonlocal_workspace.cpp
          ../nl_proj_pw.cpp
          ../nl_orb_data.cpp
          ../vnl_pw.cpp
          ../vnl_pw_deeq.cpp
          ../vnl_pw_getvnl.cpp
          ../vnl_pw_grad.cpp
          ../vnl_pw_init_vnl.cpp
          ../vnl_pw_qrad.cpp
          ../vnl_pw_table.cpp
          ../kernels/ekinetic_op.cpp
          ../kernels/meta_op.cpp
          ../kernels/nonlocal_op.cpp
          ../kernels/projector_gradient_op.cpp
          ../kernels/vnl_op.cpp
          ../../../source_hamilt/operator.cpp
          ../../../source_psi/psi.cpp
          ../../../source_cell/stru_fac.cpp
          ../../../source_cell/stru_fac_k.cpp
          ../../../source_cell/atom_phase.cpp
          ../../../source_cell/ionic_state.cpp
          ../../../source_cell/magnetism.cpp
          ../../../source_cell/soc.cpp)
set_tests_properties(MODULE_PW_op_pw_vel PROPERTIES ENVIRONMENT
                                                    "OMP_NUM_THREADS=1")

addtest(
  TARGET MODULE_PW_elecond
  KEEP_FEATURE_DEFINITIONS __CUDA __ROCM
  LIBS parameter
       base
       device
       planewave
       cell_info
       symmetry
       container
  SOURCES test_elecond.cpp
          ../elecond.cpp
          ../op_pw_vel.cpp
          ../op_pw_exx.cpp
          ../op_pw_exx_ace.cpp
          ../op_pw_exx_fft.cpp
          ../op_pw_exx_pot.cpp
          ../op_pw_exx_vel.cpp
          ../exx_slab.cpp
          ../op_pw.cpp
          ../proj_derivs_pw.cpp
          ../velocity_workspace.cpp
          ../nonlocal_workspace.cpp
          ../nl_proj_pw.cpp
          ../nl_orb_data.cpp
          ../vnl_pw.cpp
          ../vnl_pw_deeq.cpp
          ../vnl_pw_getvnl.cpp
          ../vnl_pw_grad.cpp
          ../vnl_pw_init_vnl.cpp
          ../vnl_pw_qrad.cpp
          ../vnl_pw_table.cpp
          ../kernels/exx_batch_op.cpp
          ../../../source_hamilt/operator.cpp
          ../../../source_psi/psi.cpp
          ../../../source_cell/klist.cpp
          ../../../source_cell/klist_io.cpp
          ../../../source_cell/magnetism.cpp
          ../../../source_cell/parallel_kpoints.cpp
          ../../../source_cell/reciprocal_grid.cpp
          ../../../source_cell/stru_fac.cpp
          ../../../source_cell/stru_fac_k.cpp
          ../../../source_cell/atom_phase.cpp
          ../../../source_cell/ionic_state.cpp
          ../../../source_cell/soc.cpp)
if(ENABLE_FLOAT_FFTW)
  target_sources(MODULE_PW_elecond PRIVATE ../kernels/exx_batch_op_float.cpp)
else()
  target_sources(MODULE_PW_elecond
                 PRIVATE ../kernels/exx_batch_op_float_stub.cpp)
endif()
set_tests_properties(MODULE_PW_elecond PROPERTIES ENVIRONMENT
                                                  "OMP_NUM_THREADS=1")

# These tests exercise CPU code only and link no GPU kernels.
abacus_disable_feature_definitions(__MPI)
abacus_disable_feature_definitions(__CUDA)
abacus_disable_feature_definitions(__ROCM)

# Sto_Func is a scalar CPU utility; its tests also run in serial builds.
addtest(TARGET MODULE_PW_sto_func SOURCES test_sto_func.cpp ../sto_func.cpp)

# Physical stochastic DOS is a CPU spectral measure in both serial and MPI.
if(ENABLE_MPI)
  addtest(TARGET MODULE_PW_sto_dos_lanczos LIBS base device MPI::MPI_CXX
    SOURCES test_sto_dos_lanczos.cpp KEEP_FEATURE_DEFINITIONS __MPI)
  foreach(ranks 2 4)
    add_test(NAME MODULE_PW_sto_dos_lanczos_mpi${ranks}
      COMMAND ${MPIEXEC_EXECUTABLE} ${MPIEXEC_NUMPROC_FLAG} ${ranks} ${MPIEXEC_PREFLAGS}
              $<TARGET_FILE:MODULE_PW_sto_dos_lanczos> ${MPIEXEC_POSTFLAGS})
  endforeach()
else()
  addtest(TARGET MODULE_PW_sto_dos_lanczos LIBS base device SOURCES test_sto_dos_lanczos.cpp)
endif()

# Preserve the existing MPI-build requirement of the remaining tests.
if(ENABLE_MPI)
  addtest(
    TARGET MODULE_PW_Sto_Tool_UTs
    LIBS parameter psi base device
    SOURCES ../sto_tool.cpp test_sto_tool.cpp)

  addtest(
    TARGET MODULE_PW_Sto_Hamilt_UTs
    LIBS parameter psi base device planewave_serial symmetry
    SOURCES ../sto_hamilt_pw.cpp
            test_sto_hamilt_pw.cpp
            ../../../source_hamilt/operator.cpp
            ../../../source_cell/klist.cpp
            ../../../source_cell/klist_io.cpp
            ../../../source_cell/parallel_kpoints.cpp
            ../../../source_cell/reciprocal_grid.cpp)

  addtest(
    TARGET MODULE_PW_Sto_HSolver_UTs
    LIBS parameter psi device base container MPI::MPI_CXX
    SOURCES
      test_sto_hsolver_pw.cpp
      ../sto_hsolver_pw.cpp
      ../../../source_hsolver/hsolver_pw.cpp
      ../../../source_hsolver/diago_bpcg.cpp
      ../../../source_hsolver/diago_ppcg.cpp
      ../../../source_hsolver/ppcg_vectors.cpp
      ../../../source_hsolver/ppcg_projection.cpp
      ../../../source_hsolver/ppcg_subspace.cpp
      ../../../source_hsolver/ppcg_recovery.cpp
      ../../../source_hsolver/ppcg_ritz.cpp
      ../../../source_hsolver/ppcg_residual.cpp
      ../../../source_hsolver/diago_dav_subspace.cpp
      ../../../source_hsolver/diago_lobpcg.cpp
      ../../../source_hsolver/lobpcg_subspace.cpp
      ../../../source_hsolver/lobpcg_recovery.cpp
      ../../../source_hsolver/dense_eigensolver.cpp
      ../../../source_hsolver/module_linalg/linear_algebra.cpp
      ../../../source_hsolver/diag_const_nums.cpp
      ../../../source_hsolver/diago_iter_assist.cpp
      ../../../source_hsolver/para_lin_tf.cpp
      ../../../source_estate/elecstate_tools.cpp
      ../../../source_estate/occupy.cpp
      ../../../source_base/module_fft/fft_bundle.cpp
      ../../../source_base/module_fft/fft_cpu.cpp
      # This test calls MPI_Init in main() and its mocks take MPI_Comm arguments
      # unconditionally, so it must keep __MPI even though this directory disables it.
    KEEP_FEATURE_DEFINITIONS __MPI)
endif()

if(ENABLE_MPI)
  addtest(
    TARGET MODULE_PW_sto_wfc_output
    LIBS parameter psi base device planewave symmetry
    SOURCES test_sto_wfc_output.cpp
            ../sto_wfc_output.cpp
            ../sto_wf.cpp
            ../../../source_io/module_wf/write_wfc_pw.cpp
            ../../../source_cell/klist.cpp
            ../../../source_cell/klist_io.cpp
            ../../../source_cell/parallel_kpoints.cpp
            ../../../source_cell/reciprocal_grid.cpp
    KEEP_FEATURE_DEFINITIONS __MPI __CUDA __ROCM)
  add_test(
    NAME MODULE_PW_sto_wfc_output_mpi
    COMMAND ${MPIEXEC_EXECUTABLE} ${MPIEXEC_NUMPROC_FLAG} 4 ${MPIEXEC_PREFLAGS}
            $<TARGET_FILE:MODULE_PW_sto_wfc_output> ${MPIEXEC_POSTFLAGS})
  set_tests_properties(
    MODULE_PW_sto_wfc_output MODULE_PW_sto_wfc_output_mpi
    PROPERTIES ENVIRONMENT "OMP_NUM_THREADS=1" RESOURCE_LOCK sto_wfc_output
               TIMEOUT 60)
  set_tests_properties(MODULE_PW_sto_wfc_output_mpi PROPERTIES PROCESSORS 4)
endif()

abacus_disable_feature_definitions(__MPI)
abacus_disable_feature_definitions(__EXX)
abacus_disable_feature_definitions(__CUDA)
abacus_disable_feature_definitions(__UT_USE_CUDA)
abacus_disable_feature_definitions(__UT_USE_ROCM)
abacus_disable_feature_definitions(__ROCM)
abacus_disable_feature_definitions(__MLALGO)
abacus_disable_feature_definitions(_OPENMP)

if(ENABLE_MPI)

  addtest(
    TARGET MODULE_DOS_cal_dos
    LIBS parameter base device
    SOURCES test_cal_dos.cpp ../cal_dos.cpp ../dos_energy_grid.cpp)

  addtest(
    TARGET MODULE_DOS_cal_dos_parallel
    LIBS parameter base device
    KEEP_FEATURE_DEFINITIONS __MPI
    SOURCES test_cal_dos.cpp ../cal_dos.cpp ../dos_energy_grid.cpp)
  add_test(
    NAME MODULE_DOS_cal_dos_failures_mpi
    COMMAND
      ${MPIEXEC_EXECUTABLE} ${MPIEXEC_NUMPROC_FLAG} 3 ${MPIEXEC_PREFLAGS}
      $<TARGET_FILE:MODULE_DOS_cal_dos_parallel>
      --gtest_filter=DosTest.InvalidGridFailureDoesNotCreateOutput:DosTest.OutputFailureIsReturnedOnEveryRank
      ${MPIEXEC_POSTFLAGS})
  set_tests_properties(
    MODULE_DOS_cal_dos_failures_mpi PROPERTIES ENVIRONMENT "OMP_NUM_THREADS=1"
                                               PROCESSORS 3 TIMEOUT 30)

  addtest(
    TARGET MODULE_DOS_write_dos_pw
    LIBS parameter base device symmetry
    SOURCES test_write_dos_pw.cpp
            test_write_dos.cpp
            ../write_dos_pw.cpp
            ../write_dos.cpp
            ../cal_dos.cpp
            ../dos_energy_grid.cpp
            ../../../source_cell/parallel_kpoints.cpp
            ../../../source_cell/klist.cpp
            ../../../source_cell/klist_io.cpp
            ../../../source_cell/reciprocal_grid.cpp)

  addtest(
    TARGET MODULE_DOS_write_pdos_text
    LIBS parameter base device
    SOURCES test_write_pdos_text.cpp
            ../write_pdos_text.cpp
            ../../../source_cell/atom_spec.cpp
            ../../../source_cell/atom_pseudo.cpp
            ../../../source_cell/pseudo.cpp
            ../../../source_cell/magnetism.cpp
            ../../../source_cell/test/support/mock_unitcell.cpp)

  find_package(Python3 QUIET COMPONENTS Interpreter)
  if(Python3_Interpreter_FOUND)
    add_test(
      NAME MODULE_DOS_pdos_npy_roundtrip
      COMMAND
        "${Python3_EXECUTABLE}" "${CMAKE_CURRENT_SOURCE_DIR}/test_pdos_npy.py"
        "$<TARGET_FILE:MODULE_DOS_write_pdos_text>")
    set_tests_properties(MODULE_DOS_pdos_npy_roundtrip
                         PROPERTIES SKIP_RETURN_CODE 77)
  endif()

endif()

addtest(TARGET MODULE_DOS_cal_pdos SOURCES test_cal_pdos.cpp ../cal_pdos.cpp)

addtest(
  TARGET MODULE_DOS_project_pdos_lcao
  LIBS parameter base device
  KEEP_FEATURE_DEFINITIONS __MPI
  SOURCES test_project_pdos_lcao.cpp ../project_pdos_lcao.cpp)
set_tests_properties(MODULE_DOS_project_pdos_lcao
                     PROPERTIES ENVIRONMENT "OMP_NUM_THREADS=1")
if(ENABLE_MPI)
  add_test(
    NAME MODULE_DOS_project_pdos_lcao_mpi
    COMMAND ${MPIEXEC_EXECUTABLE} ${MPIEXEC_NUMPROC_FLAG} 3 ${MPIEXEC_PREFLAGS}
            $<TARGET_FILE:MODULE_DOS_project_pdos_lcao> ${MPIEXEC_POSTFLAGS})
  set_tests_properties(MODULE_DOS_project_pdos_lcao_mpi
                       PROPERTIES ENVIRONMENT "OMP_NUM_THREADS=1" PROCESSORS 3)
endif()

addtest(TARGET MODULE_DOS_dos_energy_grid SOURCES test_dos_energy_grid.cpp
                                                  ../dos_energy_grid.cpp)

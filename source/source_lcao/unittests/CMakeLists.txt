addtest(
  TARGET MODULE_LCAO_shared_radial_tables
  LIBS parameter base device container
  SOURCES test_center2orb_orb11.cpp
          test_center2orb_orb21.cpp
          ../center2orb.cpp
          ../center2orb_orb11.cpp
          ../center2orb_orb21.cpp
          ${ABACUS_SOURCE_DIR}/source_basis/module_ao/orb_atomic_lm.cpp
          ${ABACUS_SOURCE_DIR}/source_basis/module_ao/orb_gaunt_table.cpp)

set_tests_properties(
  MODULE_LCAO_shared_radial_tables
  PROPERTIES
    ENVIRONMENT
    "OMP_NUM_THREADS=1;OPENBLAS_NUM_THREADS=1;MKL_NUM_THREADS=1;GTEST_FILTER=-*RequiredShared*"
)

if(ENABLE_MPI)
  add_test(
    NAME MODULE_LCAO_shared_radial_tables_mpi
    COMMAND
      ${MPIEXEC_EXECUTABLE} ${MPIEXEC_NUMPROC_FLAG} 2 ${MPIEXEC_PREFLAGS}
      $<TARGET_FILE:MODULE_LCAO_shared_radial_tables> ${MPIEXEC_POSTFLAGS}
      --gtest_filter=*RequiredShared*)
  set_tests_properties(
    MODULE_LCAO_shared_radial_tables_mpi
    PROPERTIES PROCESSORS 2 TIMEOUT 180 ENVIRONMENT
               "OMP_NUM_THREADS=1;OPENBLAS_NUM_THREADS=1;MKL_NUM_THREADS=1")
  if(USE_CUDA)
    set_tests_properties(MODULE_LCAO_shared_radial_tables_mpi PROPERTIES LABELS
                                                                         gpu)
  endif()
endif()

remove_definitions(-DUSE_LIBXC)
# bse_util.h reaches the XC headers through lr_util.hpp; no test here calls libxc.
abacus_disable_feature_definitions(__LIBXC)
set(bse_solver_test_libs parameter base ${math_libs} device psi)
if(ENABLE_ELPA)
  list(APPEND bse_solver_test_libs ELPA::ELPA)
endif()

addtest(
  TARGET MODULE_BSE_solver_test
  LIBS ${bse_solver_test_libs}
  SOURCES ../unittests/test_hamilt_bse_solver.cpp ../hamilt_bse_solver.cpp)

if(ENABLE_MPI)
  addtest(
    TARGET MODULE_BSE_util_test
    LIBS parameter base device container psi
    SOURCES ../unittests/test_bse_util.cpp ../bse_util.cpp
            ../../../source_basis/module_ao/parallel_orbitals.cpp
            ../../../source_base/test/mpi_test_main.cpp)
endif()

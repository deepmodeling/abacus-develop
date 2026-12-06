addtest(
  TARGET MODULE_LCAO_gint_big_grid
  LIBS parameter base device
  SOURCES test_big_grid.cpp ../big_grid.cpp ../biggrid_info.cpp
          ../localcell_info.cpp ../unitcell_info.cpp)

# Pull the production objects used by the tests, including native DM redistribution.
add_library(gint_test_kernels STATIC)
target_link_libraries(gint_test_kernels PRIVATE gint hcontainer orb neighbor
                                                cell)
if(NOT USE_CUDA)
  # GPU batch sizing is host code and can also be tested on CPU-only builders.
  target_sources(gint_test_kernels PRIVATE ../batch_biggrid.cpp)
endif()

addtest(
  TARGET MODULE_LCAO_gint_integrals
  LIBS gint_test_kernels parameter psi base device
  SOURCES test_gint_interface.cpp test_gint_fvl.cpp test_gint_dvlocal.cpp
          test_batch_biggrid.cpp)
if(ENABLE_MPI)
  target_sources(MODULE_LCAO_gint_integrals
                 PRIVATE ../../../source_base/test/mpi_test_main.cpp)
endif()

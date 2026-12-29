addtest(
  TARGET MODULE_RI_RS_host
  LIBS base parameter device container abacus::link_libs
  SOURCES test_radial_green.cpp test_precision.cpp test_geometry.cpp
          test_sparse_route.cpp ../../../source_base/test/mpi_test_main.cpp)

if(USE_CUDA)
  addtest(
    TARGET MODULE_RI_RS_gpu
    LIBS base parameter device container abacus::link_libs
    SOURCES test_shell_green.cpp
            test_sparse_grid.cpp
            test_sparse_density.cpp
            test_partition.cpp
            test_orbital_grid.cpp
            ../shell_green.cu
            ../sparse_grid.cu
            ../partition.cu
            ../orbital_grid.cu
            ../../../source_base/test/mpi_test_main.cpp)
endif()

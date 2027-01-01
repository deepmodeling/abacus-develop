abacus_disable_feature_definitions(__CUDA)
set(host_tests test_radial_green.cpp test_precision.cpp test_geometry.cpp
               test_sparse_route.cpp)
addtest(
  TARGET MODULE_RI_RS_host
  LIBS base parameter device container abacus::link_libs
  SOURCES ${host_tests} ../../../source_base/test/mpi_test_main.cpp)

set(kernel_tests
    test_shell_green.cpp test_sparse_grid.cpp test_sparse_density.cpp
    test_partition.cpp test_orbital_grid.cpp)
list(TRANSFORM rirs_cpu PREPEND "../")
addtest(
  TARGET MODULE_RI_RS_cpu
  LIBS base parameter device container abacus::link_libs
  SOURCES ${kernel_tests} ${rirs_cpu}
          ../../../source_base/test/mpi_test_main.cpp)

if(USE_CUDA)
  list(TRANSFORM rirs_cuda_kernels PREPEND "../")
  addtest(
    TARGET MODULE_RI_RS_gpu
    KEEP_FEATURE_DEFINITIONS __CUDA
    LIBS base parameter device container abacus::link_libs
    SOURCES ${host_tests} ${kernel_tests} ${rirs_cuda_kernels}
            ../../../source_base/test/mpi_test_main.cpp)
endif()

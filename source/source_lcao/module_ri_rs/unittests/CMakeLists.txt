abacus_disable_feature_definitions(__CUDA)
set(rirs_test_libs base parameter device container abacus::link_libs)
set(mpi_test_main ../../../source_base/test/mpi_test_main.cpp)
addtest(
  TARGET MODULE_RI_RS_host
  LIBS ${rirs_test_libs}
  SOURCES test_radial_green.cpp test_precision.cpp test_geometry.cpp
          test_sparse_route.cpp test_static_quadrature.cpp ${mpi_test_main})

set(kernel_tests
    test_shell_green.cpp
    test_sparse_grid.cpp
    test_sparse_density.cpp
    test_partition.cpp
    test_orbital_grid.cpp
    test_static_quadrature.cpp
    test_static_adjoint.cpp)
list(TRANSFORM rirs_cpu PREPEND "../")
addtest(
  TARGET MODULE_RI_RS_cpu
  LIBS ${rirs_test_libs}
  SOURCES ${kernel_tests} ${rirs_cpu} ${mpi_test_main})

if(USE_CUDA)
  list(TRANSFORM rirs_cuda_kernels PREPEND "../")
  addtest(
    TARGET MODULE_RI_RS_gpu
    KEEP_FEATURE_DEFINITIONS __CUDA
    LIBS ${rirs_test_libs}
    SOURCES ${kernel_tests} ${rirs_cuda_kernels} ${mpi_test_main})
endif()

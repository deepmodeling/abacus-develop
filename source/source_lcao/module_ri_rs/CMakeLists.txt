if(ENABLE_MPI)
  set(rirs_cpu partition_cpu.cpp orbital_grid_cpu.cpp shell_green_cpu.cpp
               sparse_grid_cpu.cpp)
  target_sources(hamilt_lcao PRIVATE atomic_grid.cpp atomic_coulomb.cpp
                                     exchange.cpp rirs_backend.cpp ${rirs_cpu})
  if(USE_CUDA)
    set(rirs_cuda_kernels
        kernels/cuda/sparse_grid.cu kernels/cuda/shell_green.cu
        kernels/cuda/orbital_grid.cu kernels/cuda/partition_cuda.cu)
    target_sources(hamilt_lcao PRIVATE ${rirs_cuda_kernels})
  endif()
  if(BUILD_TESTING)
    add_subdirectory(unittests)
  endif()
endif()

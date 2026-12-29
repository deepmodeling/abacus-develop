if(USE_CUDA AND ENABLE_MPI)
  target_sources(
    hamilt_lcao
    PRIVATE atomic_grid.cpp
            atomic_coulomb.cpp
            sparse_grid.cu
            shell_green.cu
            orbital_grid.cu
            partition.cu
            exchange.cpp)
endif()

if(BUILD_TESTING AND ENABLE_MPI)
  add_subdirectory(unittests)
endif()

if(USE_CUDA
   AND TARGET CUDA::cublas
   AND TARGET CUDA::cusolver)
  add_library(
    rirs_quadrature MODULE
    fine.cu
    fourier_blocks.cuh
    ionic.cuh
    orbital_gradient.cuh
    becke_grid.cuh
    becke_grid.h
    linear_quad.cuh
    potential.cuh
    potential_modes.cuh
    potential_sites.cuh
    transfer_batch.cuh
    transfer_batch.h
    translated_transfer.cuh
    translated_transfer.h
    bloch_sparse.h
    bloch_sparse.cuh)
  target_link_libraries(rirs_quadrature PRIVATE CUDA::cublas CUDA::cusparse)
  set_target_properties(
    rirs_quadrature
    PROPERTIES PREFIX ""
               OUTPUT_NAME fine
               LIBRARY_OUTPUT_DIRECTORY "${PROJECT_BINARY_DIR}")
endif()

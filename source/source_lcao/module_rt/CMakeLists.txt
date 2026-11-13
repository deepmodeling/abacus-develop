if(ENABLE_LCAO)
  list(
    APPEND
    objects
    evolve_elec.cpp
    evolve_psi.cpp
    evolve_psi_ddla.cpp
    band_energy.cpp
    middle_hamilt.cpp
    norm_psi.cpp
    propagator.cpp
    propagator_cn2.cpp
    propagator_ddla.cpp
    td_linalg.cpp
    propagator_taylor.cpp
    propagator_etrs.cpp
    upsi.cpp
    td_info.cpp
    radial_interpolation.cpp
    snap_proj_half_tddft.cpp
    snap_psb_half_tddft.cpp
    snap_pha_half_tddft.cpp
    td_folding.cpp
    solve_propagation.cpp
    boundary_fix.cpp
    td_moving_gauge.cpp
    force_rt_overlap.cpp
    ddla_context.cpp)

  if(USE_CUDA)
    list(APPEND objects kernels/cuda/snap_psibeta_kernel.cu
         kernels/cuda/snap_psibeta_gpu.cu kernels/cuda/norm_psi_kernel.cu
         kernels/cuda/band_energy_kernel.cu)
  endif()

  add_library(tddft OBJECT ${objects})

  if(ENABLE_COVERAGE)
    add_coverage(tddft)
  endif()

  if(BUILD_TESTING)
    if(ENABLE_MPI)
      add_subdirectory(test)
      add_subdirectory(unittests)
    endif()
  endif()

endif()

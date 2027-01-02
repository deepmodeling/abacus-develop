add_library(
  xc_ OBJECT
  xc_functional.cpp
  xc_functional_ncgga_sf.cpp
  xc_ncgga_radial.cpp
  xc_pot.cpp
  xc_grad.cpp
  xc_grad_prepare.cpp
  xc_grad_kernel.cpp
  xc_grad_assemble.cpp
  xc_grad_wfc.cpp
  xc_grad_utils.cpp
  xc_lda_wrap.cpp
  xc_gga_wrap.cpp
  xc_lda_exch.cpp
  xc_lda_corr.cpp
  xc_gga_exch.cpp
  xc_gga_corr.cpp
  xc_hcth.cpp
  libxc_setup.cpp
  libxc_tools.cpp
  libxc_pot.cpp
  libxc_mgga_pot.cpp
  libxc_lda_wrap.cpp
  libxc_gga_wrap.cpp
  libxc_mgga_wrap.cpp
  libxc_tb09.cpp
  exx_info.cpp)

if(ENABLE_COVERAGE)
  add_coverage(xc_)
endif()

# The XC evaluators (v_xc, v_xc_libxc, v_xc_meta) and Stress_Func::stress_gga add rVV10 through this adapter.
target_sources(
  xc_ PRIVATE ../module_vdw/nonlocal_xc.cpp ../module_vdw/rvv10_kernel.cpp
              ../module_vdw/rvv10_table.cpp ../module_vdw/rvv10_half_sphere.cpp)

if(BUILD_TESTING)
  if(ENABLE_MPI)
    if(ENABLE_LIBXC)
      add_subdirectory(test)
      add_subdirectory(kernels/test)
      add_subdirectory(unittests)
    endif()
  endif()
endif()

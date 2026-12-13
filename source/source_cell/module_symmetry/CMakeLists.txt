add_library(
  symmetry OBJECT
  symm_other.cpp
  symm_basic.cpp
  symm_basic_order.cpp
  symm_basic_setgroup.cpp
  symm_basic_pointgroup.cpp
  symm_analysis.cpp
  symm_check.cpp
  symm_getgroup.cpp
  symm_hermite.cpp
  symm_lattice.cpp
  symm_magnetic.cpp
  symm_pricell.cpp
  symm_rho.cpp
  symm_rho_rotate.cpp
  symmetry.cpp
  symm_rot_spin.cpp
  little_group.cpp
  irred_sec.cpp
  irred_sec_bvk.cpp
  symm_rotation_k.cpp)

if(ENABLE_COVERAGE)
  add_coverage(symmetry)
endif()

if(BUILD_TESTING)
  if(ENABLE_MPI)
    add_subdirectory(test)
  endif()
endif()

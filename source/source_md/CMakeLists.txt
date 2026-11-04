add_library(
  md OBJECT
  fire.cpp
  langevin.cpp
  md_base.cpp
  md_func.cpp
  md_ionic_state.cpp
  msst.cpp
  nhchain.cpp
  run_md.cpp
  verlet.cpp)

add_subdirectory(module_snap)
add_subdirectory(module_lj)
add_subdirectory(module_dp)
add_subdirectory(module_nep)

if(ENABLE_COVERAGE)
  add_coverage(md)
endif()

add_subdirectory(module_plumed)

if(BUILD_TESTING)
  add_subdirectory(unittests)
endif()

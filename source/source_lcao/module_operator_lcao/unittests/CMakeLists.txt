addtest(
  TARGET MODULE_LCAO_tb09_spin_projectors
  LIBS hcontainer orb parameter base device container
  SOURCES test_tb09_spin_projectors.cpp ../tb09_spin_projectors.cpp)

if(ENABLE_LIBXC)
  addtest(
    TARGET MODULE_LCAO_tb09_sphere
    LIBS parameter base device container Libxc::xc
    SOURCES test_tb09_sphere.cpp
            ../tb09_sphere.cpp
            ../tb09_spin_sphere_correction.cpp
            ../../../source_hamilt/module_xc/libxc_tb09.cpp
            ../../../source_hamilt/module_xc/xc_ncgga_radial.cpp)
endif()

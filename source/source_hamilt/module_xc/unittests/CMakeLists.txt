addtest(TARGET MODULE_HAMILT_XCTest_NCGGA_RADIAL
        SOURCES test_xc_ncgga_radial.cpp ../xc_ncgga_radial.cpp)

if(ENABLE_LIBXC)
  addtest(
    TARGET MODULE_HAMILT_XCTest_TB09
    LIBS Libxc::xc
    SOURCES test_libxc_tb09.cpp ../libxc_tb09.cpp ../xc_ncgga_radial.cpp)
endif()

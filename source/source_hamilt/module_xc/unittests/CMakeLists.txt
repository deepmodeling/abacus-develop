addtest(TARGET MODULE_HAMILT_XCTest_NCGGA_RADIAL
        SOURCES test_xc_ncgga_radial.cpp ../xc_ncgga_radial.cpp)

addtest(
  TARGET MODULE_HAMILT_XCTest_LDA_EXCH
  LIBS parameter MPI::MPI_CXX Libxc::xc
  SOURCES test_xc_lda_exch.cpp ../xc_lda_exch.cpp)

addtest(
  TARGET MODULE_HAMILT_XCTest_LDA_CORR
  LIBS parameter MPI::MPI_CXX Libxc::xc base device
  SOURCES test_xc_lda_corr.cpp ../xc_functional.cpp ../xc_lda_corr.cpp
          ../xc_lda_exch.cpp ../xc_lda_wrap.cpp ../libxc_setup.cpp)

addtest(
  TARGET MODULE_HAMILT_XCTest_HCTH
  LIBS parameter MPI::MPI_CXX Libxc::xc
  SOURCES test_xc_hcth.cpp ../xc_hcth.cpp)

addtest(
  TARGET MODULE_HAMILT_XCTest_XC_MATH
  LIBS parameter MPI::MPI_CXX Libxc::xc
  SOURCES test_xc_math.cpp)

addtest(
  TARGET MODULE_HAMILT_XCTest_GGA_EXCH
  LIBS parameter MPI::MPI_CXX Libxc::xc
  SOURCES test_xc_gga_exch.cpp ../xc_gga_exch.cpp)

addtest(
  TARGET MODULE_HAMILT_XCTest_GGA_CORR
  LIBS parameter MPI::MPI_CXX Libxc::xc
  SOURCES test_xc_gga_corr.cpp ../xc_gga_corr.cpp ../xc_lda_corr.cpp)

addtest(
  TARGET MODULE_HAMILT_XCTest_GGA_WRAP
  LIBS parameter MPI::MPI_CXX Libxc::xc base device
  SOURCES test_xc_gga_wrap.cpp
          ../xc_gga_wrap.cpp
          ../xc_functional.cpp
          ../xc_gga_exch.cpp
          ../xc_gga_corr.cpp
          ../xc_lda_corr.cpp
          ../xc_hcth.cpp
          ../libxc_setup.cpp)

addtest(
  TARGET MODULE_HAMILT_XCTest_LIBXC_GGA_WRAP
  LIBS parameter MPI::MPI_CXX Libxc::xc base device
  SOURCES test_libxc_gga_wrap.cpp
          ../libxc_gga_wrap.cpp
          ../libxc_setup.cpp
          ../xc_functional.cpp
          ../xc_lda_wrap.cpp
          ../xc_gga_wrap.cpp
          ../xc_lda_exch.cpp
          ../xc_lda_corr.cpp
          ../xc_gga_exch.cpp
          ../xc_gga_corr.cpp
          ../xc_hcth.cpp)

if(ENABLE_LIBXC)
  addtest(
    TARGET MODULE_HAMILT_XCTest_TB09
    LIBS Libxc::xc
    SOURCES test_libxc_tb09.cpp ../libxc_tb09.cpp ../xc_ncgga_radial.cpp)
endif()

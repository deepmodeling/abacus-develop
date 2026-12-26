abacus_disable_feature_definitions(__EXX)

configure_file(
  "${CMAKE_CURRENT_SOURCE_DIR}/../test/lcao_H2O/O_gga_7au_60Ry_2s2p1d.orb"
  "lcao_H2O/O_gga_7au_60Ry_2s2p1d.orb" COPYONLY)
configure_file("${CMAKE_CURRENT_SOURCE_DIR}/../test/lcao_H2O/O_ONCV_PBE-1.0.upf"
               "lcao_H2O/O_ONCV_PBE-1.0.upf" COPYONLY)

addtest(
  TARGET MODULE_AO_gaunt_table
  LIBS parameter base device
  SOURCES test_orb_gaunt_table.cpp ../orb_gaunt_table.cpp)

addtest(
  TARGET MODULE_AO_ORB_nonlocal_lm_test
  SOURCES test_orb_nonlocal_lm.cpp ../orb_nonlocal_lm.cpp
  LIBS parameter device base)

addtest(
  TARGET MODULE_AO_ORB_atomic_lm_test
  SOURCES test_orb_atomic_lm_legacy.cpp test_orb_atomic_lm.cpp
          ../orb_atomic_lm.cpp
  LIBS parameter device base)

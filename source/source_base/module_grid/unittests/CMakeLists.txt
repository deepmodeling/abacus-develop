abacus_disable_feature_definitions(__MPI)

addtest(
  TARGET MODULE_BASE_GRID_test_delley
  LIBS parameter base device
  SOURCES test_delley.cpp ../delley.cpp)

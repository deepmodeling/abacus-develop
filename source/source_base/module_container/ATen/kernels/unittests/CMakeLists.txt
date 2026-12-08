addtest(
  TARGET MODULE_BASE_container_hegvd
  KEEP_FEATURE_DEFINITIONS __ROCM
  LIBS parameter container base device
  SOURCES test_lapack.cpp)

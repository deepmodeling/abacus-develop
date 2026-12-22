addtest(
  TARGET MODULE_BASE_container_hegvd
  KEEP_FEATURE_DEFINITIONS __CUDA __ROCM
  LIBS parameter container base device
  SOURCES test_lapack.cpp)

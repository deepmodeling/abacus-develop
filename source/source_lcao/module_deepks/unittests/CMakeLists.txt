addtest(
  TARGET MODULE_LCAO_DEEPKS_threading
  LIBS base device parameter ${TORCH_LIBRARIES}
  SOURCES test_deepks_basic.cpp ../deepks_basic.cpp)
set_tests_properties(
  MODULE_LCAO_DEEPKS_threading
  PROPERTIES
    ENVIRONMENT
    "OMP_NUM_THREADS=4;OMP_DYNAMIC=FALSE;MKL_NUM_THREADS=1;MKL_DYNAMIC=FALSE")

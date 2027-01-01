abacus_disable_feature_definitions(__MPI)

addtest(
  TARGET MODULE_BASE_ylm
  LIBS parameter base device
  SOURCES test_ylm.cpp test_ylm_recurrence.cpp test_ylm_derivative.cpp
          test_ylm_channel.cpp)

addtest(
  TARGET MODULE_BASE_math_ylmreal
  LIBS parameter base device
  SOURCES test_ylm_batch.cpp)

addtest(
  TARGET MODULE_BASE_ylmreal
  LIBS parameter base device
  SOURCES test_ylm_grad_op.cpp)

addtest(
  TARGET MODULE_BASE_ylm_kernels
  LIBS parameter base device
  SOURCES test_ylm_op.cpp)

if(USE_CUDA)
  target_sources(MODULE_BASE_ylm_kernels PRIVATE test_ylm_channel.cu)
endif()

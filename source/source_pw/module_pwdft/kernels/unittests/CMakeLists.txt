target_sources(MODULE_PW_Hamilt_Kernels_UTs PRIVATE test_vnl_op.cpp
                                                    test_stress_op.cpp)

if(USE_CUDA)
  addtest(
    TARGET MODULE_PW_onsite_op_gpu
    LIBS parameter base device
    KEEP_FEATURE_DEFINITIONS __CUDA
    SOURCES test_onsite_op.cpp)
endif()

if(USE_CUDA OR USE_ROCM)
  addtest(
    TARGET MODULE_PW_force_vkb_gpu
    LIBS parameter base device
    SOURCES test_force_op.cpp)
endif()

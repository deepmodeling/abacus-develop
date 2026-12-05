if(USE_CUDA OR USE_ROCM)
  addtest(
    TARGET MODULE_PW_force_vkb_gpu
    LIBS parameter base device
    SOURCES test_force_op.cpp)
endif()

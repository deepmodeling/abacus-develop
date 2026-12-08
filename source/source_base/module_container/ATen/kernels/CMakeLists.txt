file(GLOB ATen_KERNELS_SRCS "*.cpp")

if(USE_CUDA)
  file(GLOB ATen_KERNELS_CUDA_SRCS "cuda/*.cu")
  set(ATen_CUDA_SRCS
      ${ATen_CUDA_SRCS} ${ATen_KERNELS_CUDA_SRCS}
      PARENT_SCOPE)
endif()

if(USE_ROCM)
  file(GLOB ATen_KERNELS_ROCM_SRCS "rocm/*.hip.cu")
  set(ATen_ROCM_SRCS
      ${ATen_ROCM_SRCS} ${ATen_KERNELS_ROCM_SRCS}
      PARENT_SCOPE)
endif()

set(ATen_CPU_SRCS
    ${ATen_CPU_SRCS} ${ATen_KERNELS_SRCS}
    PARENT_SCOPE)

if(BUILD_TESTING)
  if(ENABLE_MPI)
    add_subdirectory(test)
    if(USE_ROCM)
      add_subdirectory(unittests)
    endif()
  endif()
endif()

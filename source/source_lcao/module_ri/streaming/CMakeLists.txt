foreach(component IN ITEMS grid becke)
  add_executable(rirs_${component} test_${component}.cpp)
  target_include_directories(rirs_${component} PRIVATE ../../..)
  target_compile_options(rirs_${component} PRIVATE -UNDEBUG)
  add_test(NAME rirs_${component} COMMAND rirs_${component})
endforeach()

target_sources(rirs_grid PRIVATE ../../../source_base/math_lebedev_laikov.cpp)

add_executable(rirs_sample_rows unittests/test_sample_rows.cpp)
target_link_libraries(rirs_sample_rows PRIVATE abacus::linalg_libs)
target_compile_options(rirs_sample_rows PRIVATE -UNDEBUG)
add_test(NAME rirs_sample_rows COMMAND rirs_sample_rows)

if(USE_CUDA
   AND TARGET CUDA::cublas
   AND TARGET CUDA::cusolver)
  add_library(rirs_quadrature MODULE fine.cu fourier_blocks.cuh ionic.cuh)
  target_link_libraries(rirs_quadrature PRIVATE CUDA::cublas)
  set_target_properties(
    rirs_quadrature
    PROPERTIES PREFIX ""
               OUTPUT_NAME fine
               LIBRARY_OUTPUT_DIRECTORY "${PROJECT_BINARY_DIR}")
  add_executable(rirs_gpu test_gpu.cpp)
  target_compile_options(rirs_gpu PRIVATE -UNDEBUG)
  target_link_libraries(
    rirs_gpu PRIVATE abacus::compile_requirements CUDA::cudart CUDA::cublas
                     CUDA::cusolver abacus_linalg_libs)
  if(ENABLE_CUSOLVERMP AND ENABLE_CUBLASMP)
    add_executable(rirs_fit_check unittests/test_distributed_fit.cpp
                                  ../../../source_base/test/mpi_test_main.cpp)
    target_link_libraries(
      rirs_fit_check
      PRIVATE GTest::gtest
              "$<TARGET_PROPERTY:${ABACUS_BIN_NAME},LINK_LIBRARIES>")
    set_target_properties(rirs_fit_check PROPERTIES RUNTIME_OUTPUT_DIRECTORY
                                                    "${PROJECT_BINARY_DIR}")
  endif()
endif()

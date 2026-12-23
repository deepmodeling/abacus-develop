foreach(component IN ITEMS grid becke)
  add_executable(rirs_${component} test_${component}.cpp)
  target_include_directories(rirs_${component} PRIVATE ../../..)
  target_compile_options(rirs_${component} PRIVATE -UNDEBUG)
  add_test(NAME rirs_${component} COMMAND rirs_${component})
endforeach()

target_sources(rirs_grid PRIVATE ../../../source_base/math_lebedev_laikov.cpp)

if(TARGET CUDA::cublas AND TARGET CUDA::cusolver)
  add_executable(rirs_gpu EXCLUDE_FROM_ALL test_gpu.cpp)
  target_compile_options(rirs_gpu PRIVATE -UNDEBUG)
  target_link_libraries(
    rirs_gpu PRIVATE abacus::compile_requirements CUDA::cudart CUDA::cublas
                     CUDA::cusolver abacus_linalg_libs)
endif()

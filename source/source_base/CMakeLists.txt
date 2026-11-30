if(ENABLE_ABACUS_LIBM)
  list(APPEND LIBM_SRC libm/branred.cpp libm/cexp.cpp libm/exp.cpp
       libm/sincos.cpp)
endif()
add_library(
  base OBJECT
  assoc_laguerre.cpp
  atom_basis_view.cpp
  module_external/blas_connector_base.cpp
  module_external/blas_connector_vector.cpp
  module_external/blas_connector_matrix.cpp
  module_external/ddla_linalg.cpp
  module_external/la/la_backend.cpp
  module_external/la/la_connector.cpp
  module_external/la/la_matrix.cpp
  module_external/la/la_native.cpp
  clebsch_gordan_coeff.cpp
  complexarray.cpp
  complexmatrix.cpp
  basis_flattened_indexing.cpp
  element_basis_index.cpp
  inverse_matrix.cpp
  gather_math_lib_info.cpp
  global_file.cpp
  global_function.cpp
  glob_fn_ddotreal.cpp
  global_variable.cpp
  intarray.cpp
  math_integral.cpp
  math_lebedev_laikov.cpp
  math_polyint.cpp
  math_sphbes.cpp
  math_erf_complex.cpp
  math_ylmreal.cpp
  math_bspline.cpp
  math_chebyshev.cpp
  mathzone_add1.cpp
  matrix.cpp
  matrix3.cpp
  memory_budget.cpp
  memory_recorder.cpp
  mymath.cpp
  opt_cg.cpp
  opt_dcsrch.cpp
  opt_tn.cpp
  output.cpp
  para_gemm.cpp
  realarray.cpp
  sph_bessel_rec_d1.cpp
  sph_bessel_rec_d2.cpp
  timer.cpp
  tool_check.cpp
  tool_quit.cpp
  tool_title.cpp
  ylm.cpp
  parallel_common.cpp
  parallel_shared_memory.cpp
  parallel_cell.cpp
  parallel_global.cpp
  parallel_comm.cpp
  parallel_reduce.cpp
  parallel_device.cpp
  parallel_grid.cpp
  sph_bessel_tf.cpp
  cubic_spline.cpp
  parallel_blkcyc.cpp
  module_out/binstream.cpp
  module_out/filename.cpp
  module_out/sparse_matrix.cpp
  module_out/file_reader.cpp
  module_out/csr_reader.cpp
  module_out/read_exit_file.cpp
  module_out/orb_io.cpp
  module_mixing/mixing_data.cpp
  module_mixing/mixing.cpp
  module_mixing/plain_mixing.cpp
  module_mixing/pulay_mixing.cpp
  module_mixing/broyden_mixing.cpp
  module_parallel/para_world.cpp
  module_parallel/para_band_output.cpp
  module_parallel/para_collection.cpp
  module_parallel/para_kmesh_world.cpp
  module_parallel/para_pw_world.cpp
  module_parallel/para_diag_world.cpp
  module_parallel/para_rgrid_world.cpp
  module_parallel/para_bgroup_world.cpp
  module_parallel/para_matrix_world.cpp
  module_parallel/para_mpi_func.cpp
  module_parallel/para_setup.cpp
  module_parallel/para_bridge.cpp
  ${LIBM_SRC})

target_link_libraries(base PUBLIC container)
if(ENABLE_DDLA)
  # LibDDLA handle on a BLACS grid, shared by ks_solver ddla and RT-TDDFT,
  # and the LaConnector kinds ddla_cpu / ddla_gpu.
  target_sources(base PRIVATE module_external/ddla_context.cpp
                              module_external/la/la_ddla.cpp)
  target_link_libraries(base PUBLIC ddla::ddla)
endif()
if(USE_CUDA OR USE_ROCM)
  # LaConnector kind gpu (cuBLAS / cuSOLVER or hipBLAS / hipSOLVER); its
  # kernels are in device (CUDA) or device_rocm (ROCm).
  target_sources(base PRIVATE module_external/la/la_gpu.cpp)
endif()
add_subdirectory(module_container)

if(ENABLE_COVERAGE)
  add_coverage(base)
endif()

if(BUILD_TESTING)
  addtest(
    TARGET MODULE_BASE_atom_basis_view
    LIBS parameter
    SOURCES test/test_atom_basis_view.cpp atom_basis_view.cpp
            basis_flattened_indexing.cpp parallel_blkcyc.cpp
            element_basis_index.cpp)
  addtest(
    TARGET MODULE_BASE_parallel_blkcyc
    LIBS parameter base device container
    SOURCES test/test_parallel_blkcyc.cpp)
  addtest(
    TARGET MODULE_BASE_basis_flattened_indexing
    LIBS parameter
    SOURCES test/test_basis_flattened_indexing.cpp basis_flattened_indexing.cpp
            parallel_blkcyc.cpp element_basis_index.cpp)
  add_subdirectory(unittests)
  # TODO: classify the serial and parallel tests
  if(ENABLE_MPI)
    add_test(
      NAME MODULE_BASE_parallel_blkcyc_mpi
      COMMAND
        ${MPIEXEC_EXECUTABLE} ${MPIEXEC_NUMPROC_FLAG} 4 ${MPIEXEC_PREFLAGS}
        $<TARGET_FILE:MODULE_BASE_parallel_blkcyc> ${MPIEXEC_POSTFLAGS})
    add_subdirectory(test)
    target_sources(MODULE_BASE_timer PRIVATE unittests/test_timer.cpp)
    add_subdirectory(test_parallel)
    add_subdirectory(kernels/test)
    add_subdirectory(module_mixing/test)
    add_subdirectory(module_device/test)
    add_subdirectory(module_grid/test)
    add_subdirectory(module_parallel/test)
    if(ENABLE_ABACUS_LIBM)
      add_subdirectory(libm/test)
    endif()
  endif()
endif()

abacus_disable_feature_definitions(__MLALGO)
abacus_disable_feature_definitions(__CUDA)
abacus_disable_feature_definitions(__ROCM)

abacus_copy_test_files(support)

addtest(
  TARGET MODULE_HAMILT_vdwTest
  LIBS parameter base device vdw
  SOURCES test_vdw.cpp test_vdw_rvv10.cpp)

if(ENABLE_DFTD4 AND ENABLE_MPI)
  add_test(
    NAME MODULE_HAMILT_vdwd4Test_2np
    COMMAND
      ${MPIEXEC_EXECUTABLE} ${MPIEXEC_NUMPROC_FLAG} 2 ${MPIEXEC_PREFLAGS}
      $<TARGET_FILE:MODULE_HAMILT_vdwTest> --gtest_filter=vdwd4Test.*
      ${MPIEXEC_POSTFLAGS}
    WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR})
endif()

if(ENABLE_MPI)
  set(nonlocal_xc_test_libs
      xc_
      planewave
      parameter
      MPI::MPI_CXX
      psi
      device
      container
      base)
  if(ENABLE_LIBXC)
    list(APPEND nonlocal_xc_test_libs Libxc::xc)
  endif()
  addtest(
    TARGET MODULE_HAMILT_nonlocal_xcTest
    LIBS ${nonlocal_xc_test_libs}
    SOURCES test_nonlocal_xc.cpp test_rvv10_kernel.cpp
            test_rvv10_half_sphere.cpp
            ../../../source_base/test/mpi_test_main.cpp)
  set_tests_properties(MODULE_HAMILT_nonlocal_xcTest
                       PROPERTIES ENVIRONMENT "OMP_NUM_THREADS=1")
  add_test(
    NAME MODULE_HAMILT_nonlocal_xcTest_MPI2
    COMMAND ${MPIEXEC_EXECUTABLE} ${MPIEXEC_NUMPROC_FLAG} 2 ${MPIEXEC_PREFLAGS}
            $<TARGET_FILE:MODULE_HAMILT_nonlocal_xcTest> ${MPIEXEC_POSTFLAGS})
  set_tests_properties(MODULE_HAMILT_nonlocal_xcTest_MPI2
                       PROPERTIES ENVIRONMENT "OMP_NUM_THREADS=1" PROCESSORS 2)
endif()

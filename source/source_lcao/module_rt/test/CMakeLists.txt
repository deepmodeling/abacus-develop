add_library(tddft_test_lib tddft_test.cpp)
target_link_libraries(tddft_test_lib PRIVATE Threads::Threads GTest::gtest_main
                                             GTest::gmock_main)
if(ENABLE_CUBLASMP)
  target_sources(tddft_test_lib PRIVATE ../kernels/cuda/norm_psi_kernel.cu
                                        ../kernels/cuda/band_energy_kernel.cu)
  target_link_libraries(
    tddft_test_lib PUBLIC cublasMp::cublasMp cusolverMp::cusolverMp
                          CUDA::cudart)
endif()

addtest(
  TARGET MODULE_LCAO_tddft_middle_hamilt_test
  LIBS parameter base device tddft_test_lib
  SOURCES middle_hamilt_test.cpp ../middle_hamilt.cpp
          ../../../source_basis/module_ao/parallel_orbitals.cpp)

addtest(
  TARGET MODULE_LCAO_tddft_band_energy_test
  LIBS parameter base device tddft_test_lib
  SOURCES band_energy_test.cpp ../band_energy.cpp
          ../../../source_basis/module_ao/parallel_orbitals.cpp
          ../../../source_io/module_energy/td_eij_io.cpp)

addtest(
  TARGET MODULE_LCAO_tddft_norm_psi_test
  LIBS parameter base device tddft_test_lib
  SOURCES norm_psi_test.cpp ../norm_psi.cpp
          ../../../source_basis/module_ao/parallel_orbitals.cpp)

addtest(
  TARGET MODULE_LCAO_tddft_upsi_test
  LIBS parameter base device tddft_test_lib
  SOURCES upsi_test1.cpp upsi_test2.cpp upsi_test3.cpp ../upsi.cpp
          ../../../source_basis/module_ao/parallel_orbitals.cpp)

addtest(
  TARGET MODULE_LCAO_tddft_propagator_test
  LIBS parameter base device tddft_test_lib
  SOURCES propagator_test1.cpp
          propagator_test2.cpp
          propagator_test3.cpp
          ../propagator.cpp
          ../propagator_cn2.cpp
          ../propagator_taylor.cpp
          ../propagator_etrs.cpp
          ../../../source_basis/module_ao/parallel_orbitals.cpp)

addtest(
  TARGET MODULE_LCAO_tddft_rad_interp_test
  LIBS base device
  SOURCES rad_interp_test.cpp ../radial_interpolation.cpp)

if(USE_CUDA)
  addtest(
    TARGET MODULE_LCAO_tddft_rad_interp_cuda_test
    LIBS base device
    SOURCES rad_interp_cuda_test.cu ../radial_interpolation.cpp)
endif()

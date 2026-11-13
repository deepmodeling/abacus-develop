set(SNAP_PSIBETA_CUDA_TEST_SOURCES)
if(USE_CUDA)
  list(APPEND SNAP_PSIBETA_CUDA_TEST_SOURCES
       ../kernels/cuda/snap_psibeta_kernel.cu
       ../kernels/cuda/snap_psibeta_gpu.cu)
endif()

# Backend-selecting TDDFT linear algebra (module_rt::td_gemm/td_geadd);
# LibDDLA is linked only when it is enabled.
set(TDDFT_LINALG_SOURCES ../td_linalg.cpp ../ddla_context.cpp)
set(TDDFT_LINALG_LIBS $<$<BOOL:${ENABLE_DDLA}>:ddla::ddla>)

add_library(tddft_test_lib tddft_test.cpp)
target_link_libraries(tddft_test_lib PRIVATE Threads::Threads GTest::gtest_main
                                             GTest::gmock_main)
#target_include_directories(tddft_test_lib PUBLIC $<$<COMPILE_LANGUAGE:CXX>:${GTEST_INCLUDE_DIRS}>)

# This regression exercises CPU and CPU Tensor-LAPACK propagation. A cuBLASMp
# target also needs its GPU kernels and distributed-library link dependencies.
if(NOT ENABLE_CUBLASMP)
  addtest(
    TARGET MODULE_LCAO_tddft_evolve_psi_test
    LIBS parameter base device tddft_test_lib ${TDDFT_LINALG_LIBS}
    SOURCES test_evolve_psi.cpp
            ../evolve_psi.cpp
            ../evolve_psi_ddla.cpp
            ../middle_hamilt.cpp
            ../norm_psi.cpp
            ../band_energy.cpp
            ../upsi.cpp
            ../solve_propagation.cpp
            ../propagator.cpp
            ../propagator_cn2.cpp
            ../propagator_taylor.cpp
            ../propagator_etrs.cpp
            ../propagator_ddla.cpp
            ${TDDFT_LINALG_SOURCES}
            ../../../source_basis/module_ao/parallel_orbitals.cpp
            ../../../source_io/module_energy/td_eij_io.cpp)
endif()

addtest(
  TARGET MODULE_LCAO_tddft_middle_hamilt_test
  LIBS parameter base device tddft_test_lib ${TDDFT_LINALG_LIBS}
  SOURCES middle_hamilt_test.cpp ../middle_hamilt.cpp ${TDDFT_LINALG_SOURCES}
          ../../../source_basis/module_ao/parallel_orbitals.cpp)

addtest(
  TARGET MODULE_LCAO_tddft_band_energy_test
  LIBS parameter base device tddft_test_lib ${TDDFT_LINALG_LIBS}
  SOURCES band_energy_test.cpp ../band_energy.cpp ${TDDFT_LINALG_SOURCES}
          ../../../source_basis/module_ao/parallel_orbitals.cpp
          ../../../source_io/module_energy/td_eij_io.cpp)

addtest(
  TARGET MODULE_LCAO_tddft_norm_psi_test
  LIBS parameter base device tddft_test_lib ${TDDFT_LINALG_LIBS}
  SOURCES norm_psi_test.cpp ../norm_psi.cpp ${TDDFT_LINALG_SOURCES}
          ../../../source_basis/module_ao/parallel_orbitals.cpp)

addtest(
  TARGET MODULE_LCAO_tddft_upsi_test
  LIBS parameter base device tddft_test_lib ${TDDFT_LINALG_LIBS}
  SOURCES upsi_test1.cpp upsi_test2.cpp upsi_test3.cpp ../upsi.cpp ${TDDFT_LINALG_SOURCES}
          ../../../source_basis/module_ao/parallel_orbitals.cpp)

addtest(
  TARGET MODULE_LCAO_tddft_propagator_test
  LIBS parameter base device tddft_test_lib ${TDDFT_LINALG_LIBS}
  SOURCES propagator_test1.cpp
          propagator_test2.cpp
          propagator_test3.cpp
          ../propagator.cpp
          ../propagator_cn2.cpp
          ../propagator_taylor.cpp
          ../propagator_etrs.cpp
          ${TDDFT_LINALG_SOURCES}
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

# Boundary correction owns only cell/orbital state, with no MD or HContainer model.
addtest(
  TARGET MODULE_LCAO_tddft_boundary_fix
  LIBS parameter base psi device
  SOURCES test_boundary_fix.cpp
          ../boundary_fix.cpp
          ../../../source_base/test/mpi_test_main.cpp
          ../../../source_basis/module_ao/parallel_orbitals.cpp
          ../../../source_cell/unitcell.cpp
          ../../../source_cell/unitcell_index.cpp
          ../../../source_cell/atom_spec.cpp
          ../../../source_cell/atom_pseudo.cpp
          ../../../source_cell/pseudo.cpp
          ../../../source_cell/magnetism.cpp
          ../../../source_cell/sep.cpp
          ../../../source_cell/sep_cell.cpp)

function(abacus_add_rt_test_variants name binary labels filter)
  if(NOT name STREQUAL binary)
    add_test(
      NAME ${name}
      COMMAND $<TARGET_FILE:${binary}>
      WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR})
  endif()
  set_tests_properties(
    ${name}
    PROPERTIES
      ENVIRONMENT
      "OMP_NUM_THREADS=1;MKL_NUM_THREADS=1;I_MPI_PIN=0;GTEST_FILTER=${filter}"
      LABELS "${labels}" TIMEOUT 60)
  foreach(rank_count IN ITEMS 1 4)
    foreach(thread_count IN ITEMS 1 4)
      if(rank_count EQUAL 1 AND thread_count EQUAL 1)
        continue()
      endif()
      set(test_name ${name}_np${rank_count}_omp${thread_count})
      math(EXPR processor_count "${rank_count} * ${thread_count}")
      add_test(
        NAME ${test_name}
        COMMAND
          ${MPIEXEC_EXECUTABLE} ${MPIEXEC_NUMPROC_FLAG} ${rank_count}
          ${MPIEXEC_PREFLAGS} $<TARGET_FILE:${binary}> ${MPIEXEC_POSTFLAGS}
        WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR})
      set_tests_properties(
        ${test_name}
        PROPERTIES
          ENVIRONMENT
          "OMP_NUM_THREADS=${thread_count};MKL_NUM_THREADS=1;I_MPI_PIN=0;GTEST_FILTER=${filter}"
          LABELS
          "${labels}"
          PROCESSORS
          ${processor_count}
          TIMEOUT
          60)
    endforeach()
  endforeach()
endfunction()

abacus_add_rt_test_variants(MODULE_LCAO_tddft_boundary_fix
                            MODULE_LCAO_tddft_boundary_fix "unit;rt" "*")

if(ENABLE_DDLA)
  addtest(
    TARGET MODULE_LCAO_tddft_ddla_context_test
    LIBS parameter base device ddla::ddla
    SOURCES test_ddla_context.cpp ../ddla_context.cpp)
  addtest(
    TARGET MODULE_LCAO_tddft_propagator_ddla_test
    LIBS parameter base device ddla::ddla
    SOURCES test_propagator_ddla.cpp
            ../propagator.cpp
            ../propagator_cn2.cpp
            ../propagator_taylor.cpp
            ../propagator_etrs.cpp
            ../propagator_ddla.cpp
            ../td_linalg.cpp
            ../ddla_context.cpp
            ../../../source_basis/module_ao/parallel_orbitals.cpp)
  addtest(
    TARGET MODULE_LCAO_tddft_td_linalg_test
    LIBS parameter base device ddla::ddla
    SOURCES test_td_linalg.cpp ../td_linalg.cpp ../ddla_context.cpp
            ../../../source_basis/module_ao/parallel_orbitals.cpp)
  addtest(
    TARGET MODULE_LCAO_tddft_evolve_psi_ddla_test
    LIBS parameter base device ddla::ddla
    SOURCES test_evolve_psi_ddla.cpp
            ../evolve_psi.cpp
            ../evolve_psi_ddla.cpp
            ../middle_hamilt.cpp
            ../norm_psi.cpp
            ../band_energy.cpp
            ../upsi.cpp
            ../solve_propagation.cpp
            ../propagator.cpp
            ../propagator_cn2.cpp
            ../propagator_taylor.cpp
            ../propagator_etrs.cpp
            ../propagator_ddla.cpp
            ../td_linalg.cpp
            ../ddla_context.cpp
            ../../../source_basis/module_ao/parallel_orbitals.cpp
            ../../../source_io/module_energy/td_eij_io.cpp)
  foreach(ddla_test IN ITEMS MODULE_LCAO_tddft_ddla_context_test
                             MODULE_LCAO_tddft_propagator_ddla_test
                             MODULE_LCAO_tddft_td_linalg_test
                             MODULE_LCAO_tddft_evolve_psi_ddla_test)
  foreach(rank_count IN ITEMS 2 4 6)
    add_test(
        NAME ${ddla_test}_np${rank_count}
      COMMAND
        ${MPIEXEC_EXECUTABLE} ${MPIEXEC_NUMPROC_FLAG} ${rank_count}
          ${MPIEXEC_PREFLAGS} $<TARGET_FILE:${ddla_test}> ${MPIEXEC_POSTFLAGS}
      WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR})
    set_tests_properties(
        ${ddla_test}_np${rank_count}
      PROPERTIES ENVIRONMENT "OMP_NUM_THREADS=1;OPENBLAS_NUM_THREADS=1"
                 PROCESSORS "${rank_count}" TIMEOUT 120)
  endforeach()
  endforeach()
endif()

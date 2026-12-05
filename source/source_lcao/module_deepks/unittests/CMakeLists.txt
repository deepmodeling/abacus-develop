abacus_copy_test_files(support)

addtest(
  TARGET MODULE_LCAO_DEEPKS_threading
  LIBS base device parameter ${TORCH_LIBRARIES}
  SOURCES test_deepks_basic.cpp ../deepks_basic.cpp)
set_tests_properties(
  MODULE_LCAO_DEEPKS_threading
  PROPERTIES
    ENVIRONMENT
    "OMP_NUM_THREADS=4;OMP_DYNAMIC=FALSE;MKL_NUM_THREADS=1;MKL_DYNAMIC=FALSE")

foreach(mode gamma multik)
  target_sources(MODULE_LCAO_DEEPKS_gvx_${mode} PRIVATE test_deepks_fpre.cpp)
  target_sources(MODULE_LCAO_DEEPKS_gdmepsl_${mode}
                 PRIVATE test_deepks_spre.cpp)
  target_sources(MODULE_LCAO_DEEPKS_gvepsl_${mode} PRIVATE test_deepks_spre.cpp)
  target_sources(MODULE_LCAO_DEEPKS_vdrpre_${mode}
                 PRIVATE test_deepks_vdrpre.cpp)
  target_sources(MODULE_LCAO_DEEPKS_force_stress_delta_${mode}
                 PRIVATE test_deepks_force.cpp)
endforeach()

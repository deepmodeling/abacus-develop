list(
  APPEND
  objects
  esolver_factory.cpp
  esolver_ks.cpp
  esolver_ks_electronic.cpp
  esolver_fp.cpp
  esolver_ks_pw.cpp
  esolver_ks_pw_tddft.cpp
  pw_td_obs.cpp
  pw_td_state.cpp
  esolver_ks_lcaopw.cpp
  esolver_sdft_pw.cpp
  esolver_forcefields.cpp
  esolver_of.cpp
  esolver_of_tddft.cpp
  esolver_of_interface.cpp
  esolver_of_tool.cpp
  pw_others.cpp
  esolver_dfpt_pw.cpp)
if(ENABLE_LCAO)
  list(
    APPEND
    objects
    esolver_ks_lcao.cpp
    esolver_ks_lcao_electronic.cpp
    esolver_ks_lcao_tddft.cpp
    esolver_lr.cpp
    esolver_gets.cpp
    lcao_others.cpp
    esolver_dm2rho.cpp
    esolver_double_xc.cpp)
  if(ENABLE_LIBRI)
    list(APPEND objects esolver_lr_lcao_bse.cpp)
  endif()
endif()

add_library(esolver OBJECT ${objects})

if(ENABLE_COVERAGE)
  add_coverage(esolver)
endif()

if(BUILD_TESTING)
  addtest(
    TARGET MODULE_ESOLVER_dfpt_pw
    LIBS "$<TARGET_PROPERTY:${ABACUS_BIN_NAME},LINK_LIBRARIES>"
    SOURCES unittests/test_esolver_dfpt_pw.cpp)
  add_subdirectory(unittests)
  if(ENABLE_MPI)
    add_subdirectory(test)
  endif()
endif()

list(
  APPEND
  hamilt_stodft_srcs
  sto_hamilt_pw.cpp
  sto_hsolver_pw.cpp
  sto_iter.cpp
  sto_iter_check.cpp
  sto_sumband.cpp
  sto_calrho.cpp
  sto_che.cpp
  sto_wf.cpp
  sto_func.cpp
  sto_forces.cpp
  sto_stress_pw.cpp
  sto_tool.cpp
  sto_elecond.cpp
  sto_dos.cpp
  sto_wfc_output.cpp)

add_library(module_stodft OBJECT ${hamilt_stodft_srcs})

if(ENABLE_COVERAGE)
  add_coverage(module_stodft)
endif()

if(BUILD_TESTING)
  add_subdirectory(unittests)
endif()

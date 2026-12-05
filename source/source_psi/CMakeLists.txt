add_library(psi OBJECT psi.cpp)

add_library(psi_overall_init OBJECT setup_psi_pw.cpp setup_psi.cpp
                                    psi_prepare.cpp)

add_library(
  psi_init OBJECT
  psi_base.cpp
  psi_init_random.cpp
  psi_init_file.cpp
  psi_init_atomic.cpp
  psi_init_atom_rand.cpp
  psi_init_nao.cpp
  psi_init_nao_random.cpp)

if(ENABLE_COVERAGE)
  add_coverage(psi)
  add_coverage(psi_init)
endif()

if(BUILD_TESTING)
  # add_subdirectory(kernels/test)
  if(ENABLE_MPI)
    add_subdirectory(test)
    add_subdirectory(unittests)
  endif()
endif()

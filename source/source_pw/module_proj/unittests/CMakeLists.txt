addtest(
  TARGET MODULE_PW_radial_proj_test
  LIBS parameter base device
  SOURCES test_radial_proj.cpp ../radial_proj.cpp)

addtest(
  TARGET MODULE_PW_projgen_test
  LIBS parameter base device
  SOURCES test_projgen.cpp ../projgen.cpp)

addtest(TARGET MODULE_PW_onsite_proj_channels
        SOURCES test_onsite_proj_channels.cpp)

addtest(
  TARGET MODULE_PW_project_pdos
  LIBS parameter base device
  SOURCES test_project_pdos.cpp ../project_pdos.cpp)

set_tests_properties(MODULE_PW_project_pdos PROPERTIES ENVIRONMENT
                                                       "OMP_NUM_THREADS=1")
if(ENABLE_MPI)
  add_test(
    NAME MODULE_PW_project_pdos_mpi
    COMMAND ${MPIEXEC_EXECUTABLE} ${MPIEXEC_NUMPROC_FLAG} 3 ${MPIEXEC_PREFLAGS}
            $<TARGET_FILE:MODULE_PW_project_pdos> ${MPIEXEC_POSTFLAGS})
  set_tests_properties(MODULE_PW_project_pdos_mpi
                       PROPERTIES ENVIRONMENT "OMP_NUM_THREADS=1" PROCESSORS 3)
endif()

addtest(
  TARGET MODULE_PW_nao_pdos
  LIBS parameter base device
  SOURCES test_nao_pdos.cpp
          ../nao_pdos.cpp
          ../radial_proj.cpp
          ../../../source_cell/atom_spec.cpp
          ../../../source_cell/atom_pseudo.cpp
          ../../../source_cell/pseudo.cpp
          ../../../source_cell/magnetism.cpp
          ../../../source_cell/test/support/mock_unitcell.cpp)
set_tests_properties(MODULE_PW_nao_pdos PROPERTIES ENVIRONMENT
                                                   "OMP_NUM_THREADS=1")

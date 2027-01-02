abacus_copy_test_files(support)

addtest(
  TARGET MODULE_CELL_cell_geometry
  LIBS base device
  SOURCES test_cell_geometry.cpp ../cell_geometry.cpp)

set(_adapter_test_main)
if(ENABLE_MPI)
  list(APPEND _adapter_test_main ../../source_base/test/mpi_test_main.cpp)
endif()

addtest(
  TARGET MODULE_CELL_mdcell_cif_io
  LIBS parameter
       base
       device
       cell
       domain_decomposition
       neighbor
       symmetry
  SOURCES test_mdcell_cif_io.cpp
          ${_adapter_test_main}
          ../module_neighlist/neighbor_search.cpp
          ../module_neighlist/bin_manager.cpp
          ../module_neighlist/page_allocator.cpp)
if(ENABLE_MPI)
  add_test(
    NAME MODULE_CELL_mdcell_cif_io_np2
    COMMAND ${MPIEXEC_EXECUTABLE} ${MPIEXEC_NUMPROC_FLAG} 2
            $<TARGET_FILE:MODULE_CELL_mdcell_cif_io>
    WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR})
  set_tests_properties(MODULE_CELL_mdcell_cif_io_np2
                       PROPERTIES ENVIRONMENT "OMP_NUM_THREADS=1")
endif()

addtest(
  TARGET MODULE_CELL_mdcell_adapter
  LIBS parameter
       base
       device
       cell
       domain_decomposition
       neighbor
       symmetry
  SOURCES test_mdcell_adapter.cpp
          ${_adapter_test_main}
          ../module_neighlist/neighbor_search.cpp
          ../module_neighlist/bin_manager.cpp
          ../module_neighlist/page_allocator.cpp)

if(ENABLE_MPI)
  add_test(
    NAME MODULE_CELL_mdcell_adapter_np2
    COMMAND ${MPIEXEC_EXECUTABLE} ${MPIEXEC_NUMPROC_FLAG} 2
            $<TARGET_FILE:MODULE_CELL_mdcell_adapter>
    WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR})
  set_tests_properties(MODULE_CELL_mdcell_adapter_np2
                       PROPERTIES ENVIRONMENT "OMP_NUM_THREADS=1" TIMEOUT 60)
  add_test(
    NAME MODULE_CELL_mdcell_adapter_np4
    COMMAND ${MPIEXEC_EXECUTABLE} ${MPIEXEC_NUMPROC_FLAG} 4
            $<TARGET_FILE:MODULE_CELL_mdcell_adapter>
    WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR})
  set_tests_properties(MODULE_CELL_mdcell_adapter_np4
                       PROPERTIES ENVIRONMENT "OMP_NUM_THREADS=1" TIMEOUT 60)
endif()

addtest(
  TARGET MODULE_CELL_read_orb_boundary_test
  LIBS base device
  SOURCES test_read_orb.cpp ../read_orb.cpp ../atom_spec.cpp ../atom_pseudo.cpp
          ../pseudo.cpp)

addtest(
  TARGET MODULE_CELL_read_pp_upf201_so_test
  LIBS base device
  SOURCES test_read_pp.cpp
          test_read_pp_upf201_so.cpp
          ../atom_pseudo.cpp
          ../pseudo.cpp
          ../read_pp.cpp
          ../read_pp_complete.cpp
          ../read_pp_upf201.cpp
          ../read_pp_upf100.cpp
          ../read_pp_vwr.cpp
          ../read_pp_blps.cpp)

addtest(
  TARGET MODULE_CELL_index_test
  LIBS base device
  SOURCES test_cell_index.cpp ../cell_index.cpp)

addtest(
  TARGET MODULE_CELL_klist_validation_test
  LIBS parameter
       base
       device
       cell
       domain_decomposition
       neighbor
       symmetry
  SOURCES test_klist.cpp ../module_neighlist/neighbor_search.cpp
          ../module_neighlist/bin_manager.cpp
          ../module_neighlist/page_allocator.cpp)

addtest(
  TARGET MODULE_CELL_qlist_test
  LIBS parameter
       base
       device
       cell
       domain_decomposition
       neighbor
       neighbor_search
       symmetry
  SOURCES test_qlist.cpp)

addtest(
  TARGET MODULE_CELL_read_species_malformed_test
  LIBS parameter
       base
       device
       cell
       domain_decomposition
       neighbor
       symmetry
  SOURCES test_read_atom_species.cpp ../module_neighlist/neighbor_search.cpp
          ../module_neighlist/bin_manager.cpp
          ../module_neighlist/page_allocator.cpp)

addtest(
  TARGET MODULE_CELL_read_atoms_malformed_test
  LIBS parameter
       base
       device
       cell
       domain_decomposition
       neighbor
       symmetry
  SOURCES test_read_atoms.cpp ../module_neighlist/neighbor_search.cpp
          ../module_neighlist/bin_manager.cpp
          ../module_neighlist/page_allocator.cpp)

addtest(
  TARGET MODULE_CELL_read_atoms_helper_test
  LIBS parameter
       base
       device
       cell
       domain_decomposition
       neighbor
       symmetry
  SOURCES test_read_atoms_hlp.cpp ../module_neighlist/neighbor_search.cpp
          ../module_neighlist/bin_manager.cpp
          ../module_neighlist/page_allocator.cpp)

addtest(
  TARGET MODULE_CELL_cal_nwfc_test
  LIBS parameter
       base
       device
       cell
       domain_decomposition
       neighbor
       symmetry
  SOURCES test_cal_wfc.cpp ../module_neighlist/neighbor_search.cpp
          ../module_neighlist/bin_manager.cpp
          ../module_neighlist/page_allocator.cpp)

if(ENABLE_MPI)
  addtest(
    TARGET MODULE_CELL_klist_para
    LIBS base device symmetry
    SOURCES test_klist_para.cpp ../klist.cpp ../klist_io.cpp
            ../parallel_kpoints.cpp ../reciprocal_grid.cpp)

  add_test(
    NAME MODULE_CELL_klist_para_np4
    COMMAND ${MPIEXEC_EXECUTABLE} ${MPIEXEC_NUMPROC_FLAG} 4 ${MPIEXEC_PREFLAGS}
            $<TARGET_FILE:MODULE_CELL_klist_para> ${MPIEXEC_POSTFLAGS}
    WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR})
  set_tests_properties(MODULE_CELL_klist_para_np4
                       PROPERTIES ENVIRONMENT "OMP_NUM_THREADS=1")
endif()

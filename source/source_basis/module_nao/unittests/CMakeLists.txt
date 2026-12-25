addtest(
  TARGET MODULE_NAO_smoothgen_test
  LIBS parameter device base
  SOURCES test_smoothgen.cpp ../smoothgen.cpp)

if(ENABLE_LCAO)
  addtest(
    TARGET MODULE_NAO_radial_set
    LIBS parameter device base
    SOURCES test_radial_set.cpp ../radial_set.cpp ../numerical_radial.cpp
            ../../module_ao/orb_atomic.cpp ../../module_ao/orb_atomic_lm.cpp)

  abacus_copy_test_files(support/padded_projectors.orb)
  addtest(
    TARGET MODULE_NAO_two_center_bundle_projectors
    LIBS parameter
         device
         base
         container
         orb
         nao_smoothgen
         numerical_atomic_orbitals
    SOURCES test_two_center_bundle.cpp
            $<$<BOOL:${ENABLE_MPI}>:../../../source_base/test/mpi_test_main.cpp>
  )
endif()

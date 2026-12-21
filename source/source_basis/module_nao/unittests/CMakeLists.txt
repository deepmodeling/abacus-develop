addtest(
  TARGET MODULE_NAO_smoothgen_test
  LIBS parameter device base
  SOURCES test_smoothgen.cpp ../smoothgen.cpp)

if(ENABLE_LCAO)
  abacus_copy_test_files(support/padded.orb)
  addtest(
    TARGET MODULE_NAO_radial_set
    LIBS parameter
         device
         base
         container
         orb
         nao_smoothgen
         numerical_atomic_orbitals
    SOURCES test_radial_set.cpp
            $<$<BOOL:${ENABLE_MPI}>:../../../source_base/test/mpi_test_main.cpp>
  )
endif()

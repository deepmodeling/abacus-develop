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

  if(ENABLE_MPI)
    addtest(
      TARGET MODULE_NAO_hydrogen_radials
      SOURCES test_hydrogen_radials.cpp ../hydrogen_radials.cpp
              ../radial_set.cpp ../numerical_radial.cpp
              ../../module_ao/orb_atomic_lm.cpp ../../module_ao/orb_atomic.cpp
      LIBS parameter device base)

    addtest(
      TARGET MODULE_NAO_sphbes_radials
      SOURCES test_sphbes_radials.cpp ../sphbes_radials.cpp ../radial_set.cpp
              ../numerical_radial.cpp ../../module_ao/orb_atomic_lm.cpp
              ../../module_ao/orb_atomic.cpp
      LIBS parameter device base)

    addtest(
      TARGET MODULE_NAO_two_center_table
      SOURCES test_two_center_table.cpp
              ../two_center_table.cpp
              ../radial_collection.cpp
              ../atomic_radials.cpp
              ../smoothgen.cpp
              ../beta_radials.cpp
              ../hydrogen_radials.cpp
              ../pswfc_radials.cpp
              ../sphbes_radials.cpp
              ../radial_set.cpp
              ../numerical_radial.cpp
              ../two_center_bundle.cpp
              ../two_center_integrator.cpp
              ../real_gaunt_table.cpp
      LIBS parameter device base container orb)

    addtest(
      TARGET MODULE_NAO_two_center_integrator
      SOURCES test_two_center_integrator.cpp
              ../two_center_integrator.cpp
              ../two_center_table.cpp
              ../real_gaunt_table.cpp
              ../radial_collection.cpp
              ../atomic_radials.cpp
              ../smoothgen.cpp
              ../beta_radials.cpp
              ../hydrogen_radials.cpp
              ../pswfc_radials.cpp
              ../sphbes_radials.cpp
              ../radial_set.cpp
              ../numerical_radial.cpp
              ../two_center_bundle.cpp
      LIBS parameter device base container orb)
  endif()
endif()

abacus_disable_feature_definitions(__MLALGO)
abacus_disable_feature_definitions(__CUDA)
abacus_disable_feature_definitions(__ROCM)
addtest(
  TARGET MODULE_RI_EXX_SYMMETRY_rotation
  LIBS base device symmetry neighbor parameter
  SOURCES symm_rotation_test.cpp
          ../unittests/test_symm_rotation.cpp
          ../symm_rotation.cpp
          ../symm_rot_out.cpp
          ../../../../source_basis/module_ao/parallel_orbitals.cpp
          ../../../../source_cell/parallel_kpoints.cpp)

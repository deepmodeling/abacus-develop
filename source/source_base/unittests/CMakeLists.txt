abacus_disable_feature_definitions(__MPI)
abacus_copy_test_files(support data/bjo.bin data/bjxo.bin)

addtest(
  TARGET MODULE_BASE_csr_reader
  LIBS parameter base device
  SOURCES test_csr_file_reader.cpp test_csr_reader.cpp)

addtest(
  TARGET MODULE_BASE_filename
  LIBS parameter base device
  SOURCES test_filename.cpp)

addtest(
  TARGET MODULE_BASE_integral
  LIBS parameter base device
  SOURCES test_math_integral.cpp)

addtest(
  TARGET MODULE_BASE_net_force
  LIBS parameter base device
  SOURCES test_mathzone.cpp)

addtest(
  TARGET MODULE_BASE_matrix_overflow
  LIBS parameter base device
  SOURCES test_matrix.cpp)

addtest(
  TARGET MODULE_BASE_complexmatrix_overflow
  LIBS parameter base device
  SOURCES test_complexmatrix.cpp)

addtest(
  TARGET MODULE_BASE_memory_budget
  LIBS parameter base device
  SOURCES test_memory_budget.cpp)

addtest(
  TARGET MODULE_BASE_sph_bessel_workspace
  LIBS parameter
  SOURCES test_sph_bessel_rec_d2.cpp ../sph_bessel_rec_d2.cpp
          ../memory_recorder.cpp ../global_variable.cpp)

addtest(
  TARGET MODULE_BASE_math_sphbes
  LIBS parameter
  SOURCES test_math_sphbes.cpp ../math_sphbes.cpp)

abacus_disable_feature_definitions(__MPI)
abacus_copy_test_files(support)

AddTest(
  TARGET MODULE_BASE_chebyshev_final_vector
  LIBS parameter base device container
  SOURCES test_math_chebyshev.cpp
)

addtest(
  TARGET MODULE_BASE_csr_reader
  LIBS parameter base device
  SOURCES test_csr_file_reader.cpp test_csr_reader.cpp)

AddTest(
  TARGET MODULE_BASE_filename
  LIBS parameter base device
  SOURCES test_filename.cpp
)

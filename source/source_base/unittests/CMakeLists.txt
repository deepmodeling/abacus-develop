abacus_disable_feature_definitions(__MPI)
abacus_copy_test_files(support)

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
  TARGET MODULE_BASE_sph_bessel_workspace
  LIBS parameter
  SOURCES test_sph_bessel_rec_d2.cpp ../sph_bessel_rec_d2.cpp
          ../memory_recorder.cpp ../global_variable.cpp)

addtest(
  TARGET MODULE_BASE_parallel_shared_memory
  LIBS parameter base device
  KEEP_FEATURE_DEFINITIONS __MPI
  SOURCES test_parallel_shared_memory.cpp)

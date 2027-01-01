abacus_disable_feature_definitions(__MPI)
abacus_copy_test_files(data)

addtest(
  TARGET MODULE_BASE_math_bspline
  LIBS parameter
  SOURCES test_math_bspline.cpp ../math_bspline.cpp)

addtest(
  TARGET MODULE_BASE_math_polyint
  LIBS parameter
  SOURCES test_math_polyint.cpp ../math_polyint.cpp ../../realarray.cpp
          ../../timer.cpp)

addtest(TARGET MODULE_BASE_lebedev_laikov
        SOURCES test_math_lebedev_laikov.cpp ../../ylm.cpp
                ../math_lebedev_laikov.cpp)

addtest(
  TARGET MODULE_BASE_math_sphbes
  LIBS parameter
  SOURCES test_math_sphbes.cpp ../math_sphbes.cpp)

addtest(
  TARGET MODULE_BASE_math_sort
  LIBS parameter
  SOURCES test_math_sort.cpp ../math_sort.cpp ../../timer.cpp)

addtest(
  TARGET MODULE_BASE_math_ylmreal
  LIBS parameter base device
  SOURCES test_math_ylmreal.cpp)

if(ENABLE_MPI)
  addtest(
    TARGET MODULE_BASE_integral
    LIBS parameter base device
    SOURCES test_math_integral.cpp test_math_integral_quadrature.cpp)

  addtest(
    TARGET MODULE_BASE_ylmreal
    LIBS parameter base device
    SOURCES test_math_ylmreal_grad.cpp ../../libm/branred.cpp
            ../../libm/sincos.cpp)

  addtest(
    TARGET MODULE_BASE_math_chebyshev
    LIBS parameter base device container
    SOURCES test_math_chebyshev.cpp)

  addtest(
    TARGET MODULE_BASE_math_chebyshev_mpi
    LIBS MPI::MPI_CXX parameter base device container
    KEEP_FEATURE_DEFINITIONS __MPI
    SOURCES test_math_chebyshev_mpi.cpp)

  addtest(
    TARGET MODULE_BASE_math_erf_complex
    LIBS parameter base device
    SOURCES test_math_erf_complex.cpp)
endif()

if(ENABLE_GOOGLEBENCH)
  addtest(
    TARGET MODULE_BASE_perf_sphbes
    LIBS parameter
    SOURCES test_perf_sphbes.cpp ../math_sphbes.cpp)
endif()

# Use the production BLAS/device closure, including CUDA connector dependencies.
addtest(
  TARGET MODULE_BASE_orbital_projection
  LIBS parameter base device
  SOURCES test_orbital_projection.cpp)

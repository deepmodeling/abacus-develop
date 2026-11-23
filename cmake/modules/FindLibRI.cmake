###############################################################################
# - Find LibRI
# Find the native LibRI files.
#
#  LIBRI_FOUND - True if LibRI is found.
#  LIBRI_DIR - Where to find LibRI files.
#  LibRI::LibRI - Header-only target, including optional DDLA requirements.

find_path(
  LIBRI_DIR include/RI/version.h
  HINTS ${LIBRI_DIR}
  HINTS ${LibRI_DIR}
  HINTS ${libri_DIR})

if(NOT LIBRI_DIR)
  if(ENABLE_LIBRI_GPU)
    message(
      FATAL_ERROR
        "ENABLE_LIBRI_GPU requires an explicitly supplied, compatible LIBRI_DIR; "
        "see docs/advanced/install.md")
  endif()
  include(FetchContent)
  FetchContent_Declare(
    LibRI URL https://codeload.github.com/abacusmodeling/LibRI/tar.gz/b0eff7a)
  FetchContent_Populate(LibRI)
  set(LIBRI_DIR ${libri_SOURCE_DIR})
endif()
# Handle the QUIET and REQUIRED arguments and
# set LIBRI_FOUND to TRUE if all variables are non-zero.
include(FindPackageHandleStandardArgs)
find_package_handle_standard_args(LibRI DEFAULT_MSG LIBRI_DIR)

if(LibRI_FOUND AND NOT TARGET LibRI::LibRI)
  find_package(LibComm REQUIRED)
  find_package(cereal REQUIRED CONFIG)

  # A distribution-packaged cereal may resolve its install prefix to "/", so
  # the imported target advertises the non-existent include directory
  # "/include".  CMake rejects such a path once the target is linked directly
  # (as LibRI::LibRI does), so repair it with the headers found on disk.
  if(TARGET cereal::cereal)
    get_target_property(_cereal_include_dirs cereal::cereal
                        INTERFACE_INCLUDE_DIRECTORIES)
    set(_cereal_include_dirs_valid TRUE)
    foreach(_cereal_include_dir IN LISTS _cereal_include_dirs)
      if(NOT IS_DIRECTORY "${_cereal_include_dir}")
        set(_cereal_include_dirs_valid FALSE)
      endif()
    endforeach()
    if(NOT _cereal_include_dirs_valid)
      find_path(LIBRI_CEREAL_INCLUDE_DIR cereal/version.hpp)
      if(NOT LIBRI_CEREAL_INCLUDE_DIR)
        message(FATAL_ERROR "cereal headers were not found")
      endif()
      set_target_properties(
        cereal::cereal
        PROPERTIES INTERFACE_INCLUDE_DIRECTORIES "${LIBRI_CEREAL_INCLUDE_DIR}")
    endif()
  endif()

  add_library(LibRI::LibRI INTERFACE IMPORTED)
  set_target_properties(
    LibRI::LibRI
    PROPERTIES INTERFACE_INCLUDE_DIRECTORIES
               "${LIBRI_DIR}/include;${LIBCOMM_DIR}/include"
               INTERFACE_COMPILE_FEATURES cxx_std_14
               INTERFACE_LINK_LIBRARIES "LibComm::LibComm;MPI::MPI_CXX;cereal::cereal")
  if(ENABLE_OPENMP)
    target_link_libraries(LibRI::LibRI INTERFACE OpenMP::OpenMP_CXX)
  endif()
  # Reuse ABACUS's selected math backend. Special platforms without these
  # targets retain their existing numerical libraries in the final link.
  foreach(_libri_math_target IN ITEMS LAPACK::LAPACK BLAS::BLAS)
    if(TARGET ${_libri_math_target})
      target_link_libraries(LibRI::LibRI INTERFACE ${_libri_math_target})
    endif()
  endforeach()

  if(ENABLE_LIBRI_GPU)
    find_package(LibDDLA 0.0.7 CONFIG REQUIRED HINTS "${DDLA_ROOT}")
    target_compile_definitions(LibRI::LibRI INTERFACE __GPU_RI __DDLA_RI)
    target_link_libraries(LibRI::LibRI INTERFACE ddla::ddla)

    include(CMakePushCheckState)
    include(CheckCXXSourceCompiles)
    cmake_push_check_state(RESET)
    set(CMAKE_REQUIRED_LIBRARIES LibRI::LibRI)
    # Recheck when users update dependency sources or installation paths.
    unset(LIBRI_GPU_API_WORKS CACHE)
    check_cxx_source_compiles(
      [=[
            #include <complex>
            #include <RI/version.h>
            #if __LIBRI_VERSION < 30000
            #error "LibRI GPU requires LibRI v0.3.0.0 or newer"
            #endif
            #include <RI/ri/LRI.h>
            #if !DDLA_HAS_GPU
            #error "LibRI GPU requires DDLA's public GPU API"
            #endif
            template <typename T> void check_gpu()
            {
                RI::LRI<int, int, 3, T> lri;
                lri.cal_mode = RI::LRI_Cal_Mode::GPU;
                std::map<int, std::map<std::pair<int, std::array<int, 3>>, RI::Tensor<T>>> result;
                lri.cal_loop3({}, result, 1.0);
            }
            int main()
            {
                check_gpu<double>();
                check_gpu<std::complex<double>>();
            }
        ]=]
      LIBRI_GPU_API_WORKS)
    cmake_pop_check_state()
    if(NOT LIBRI_GPU_API_WORKS)
      message(
        FATAL_ERROR
          "LibRI/DDLA GPU compile/link check failed. Supply compatible "
          "LibRI v0.3.0.0 or newer and CUDA DDLA v0.0.7 or newer; see docs/advanced/install.md "
          "and the CMake configure log.")
    endif()
  endif()
endif()

mark_as_advanced(LIBRI_DIR)

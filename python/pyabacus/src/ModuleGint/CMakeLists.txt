set(gint_dir "${ABACUS_SOURCE_DIR}/source_hamilt/module_gint")
set(hcontainer_dir "${ABACUS_SOURCE_DIR}/source_hamilt/module_hcontainer")
set(cell_dir "${ABACUS_SOURCE_DIR}/source_cell")

# Use the same cell indexing, sparse matrices, and integration kernels as LCAO.
add_library(
  gintpack SHARED
  native_grid.cpp
  ../utils/integral_cell.cpp
  ${ABACUS_SOURCE_DIR}/source_pw/module_pwdft/local_potential.cpp
  ${gint_dir}/big_grid.cpp
  ${gint_dir}/biggrid_info.cpp
  ${gint_dir}/divide_info.cpp
  ${gint_dir}/gint.cpp
  ${gint_dir}/gint_atom.cpp
  ${gint_dir}/gint_common.cpp
  ${gint_dir}/gint_dvlocal.cpp
  ${gint_dir}/gint_fvl.cpp
  ${gint_dir}/gint_info.cpp
  ${gint_dir}/gint_rho.cpp
  ${gint_dir}/gint_vl.cpp
  ${gint_dir}/localcell_info.cpp
  ${gint_dir}/phi_operator.cpp
  ${gint_dir}/set_ddphi.cpp
  ${gint_dir}/unitcell_info.cpp
  ${hcontainer_dir}/atom_pair.cpp
  ${hcontainer_dir}/base_matrix.cpp
  ${hcontainer_dir}/hcontainer.cpp
  ${cell_dir}/atom_pseudo.cpp
  ${cell_dir}/atom_spec.cpp
  ${cell_dir}/cal_nelec_nband.cpp
  ${cell_dir}/magnetism.cpp
  ${cell_dir}/module_neighbor/sltk_grid.cpp
  ${cell_dir}/module_neighbor/sltk_grid_driver.cpp
  ${cell_dir}/pseudo.cpp
  ${cell_dir}/sep.cpp
  ${cell_dir}/sep_cell.cpp
  ${cell_dir}/unitcell.cpp
  ${cell_dir}/unitcell_index.cpp)
if(NOT TARGET OpenMP::OpenMP_CXX)
  find_package(OpenMP COMPONENTS CXX)
endif()
target_link_libraries(gintpack PUBLIC naopack)
if(TARGET OpenMP::OpenMP_CXX)
  target_link_libraries(gintpack PRIVATE OpenMP::OpenMP_CXX)
endif()

option(PYABACUS_GINT_CUDA
       "Build the CUDA local potential, density, and force integrals" OFF)
if(PYABACUS_GINT_CUDA)
  if(CMAKE_VERSION VERSION_LESS 3.17)
    message(FATAL_ERROR "The CUDA grid integrals require CMake 3.17 or newer")
  endif()
  enable_language(CUDA)
  find_package(CUDAToolkit REQUIRED)
  target_sources(
    gintpack
    PRIVATE ${gint_dir}/batch_biggrid.cpp
            ${gint_dir}/gint_fvl_gpu.cpp
            ${gint_dir}/gint_rho_gpu.cpp
            ${gint_dir}/gint_vl_gpu.cpp
            ${gint_dir}/kernel/dgemm_vbatch.cu
            ${gint_dir}/kernel/gint_gpu_vars.cpp
            ${gint_dir}/kernel/phi_operator_gpu.cu
            ${gint_dir}/kernel/phi_operator_kernel.cu
            ${gint_dir}/kernel/set_const_mem.cu)
  target_compile_definitions(gintpack PUBLIC __CUDA)
  target_link_libraries(gintpack PUBLIC CUDA::cudart)
endif()

if(CMAKE_SYSTEM_NAME STREQUAL "Linux")
  target_link_options(gintpack PRIVATE "LINKER:-z,defs")
endif()

pybind11_add_module(_gint_pack MODULE py_m_gint.cpp)
target_link_libraries(_gint_pack PRIVATE gintpack)
if(APPLE)
  set(loader_path "@loader_path")
else()
  set(loader_path "$ORIGIN")
endif()
set_target_properties(gintpack PROPERTIES INSTALL_RPATH
                                          "${loader_path}/../ModuleNAO")
set_target_properties(
  _gint_pack PROPERTIES INSTALL_RPATH
                        "${loader_path};${loader_path}/../ModuleNAO")
install(TARGETS gintpack _gint_pack DESTINATION ${TARGET_PACK}/ModuleGint)

set(lcao_dir "${ABACUS_SOURCE_DIR}/source_lcao")
set(ri_dir "${lcao_dir}/module_ri")
add_library(
  riperiodic SHARED
  ${lcao_dir}/center2orb.cpp
  ${lcao_dir}/center2orb_orb11.cpp
  ${lcao_dir}/center2orb_orb21.cpp
  ${lcao_dir}/center2orb_orb22.cpp
  ${ri_dir}/abfs_construct_pca.cpp
  ${ri_dir}/conv_coulomb_pot_k.cpp
  ${ri_dir}/exx_abfs_ctor_orbs.cpp
  ${ri_dir}/exx_abfs_io.cpp
  ${ri_dir}/exx_abfs_jle.cpp
  ${ri_dir}/invmat_ri.cpp
  ${ri_dir}/lri_cv.cpp
  ${ri_dir}/lri_cv_tools.cpp
  ${ri_dir}/matrix_orbs11.cpp
  ${ri_dir}/matrix_orbs21.cpp
  ${ri_dir}/matrix_orbs22.cpp
  ${ri_dir}/ri_util.cpp
  ${ri_dir}/smooth_cut_coulomb.cpp)
target_link_libraries(riperiodic PUBLIC gintpack LibRI::LibRI)
if(TARGET OpenMP::OpenMP_CXX)
  target_link_libraries(riperiodic PRIVATE OpenMP::OpenMP_CXX)
endif()
if(CMAKE_SYSTEM_NAME STREQUAL "Linux")
  target_link_options(riperiodic PRIVATE "LINKER:-z,defs")
endif()
pybind11_add_module(_ri MODULE py_ri.cpp)
target_link_libraries(_ri PRIVATE riperiodic)
if(APPLE)
  set(loader "@loader_path")
else()
  set(loader "$ORIGIN")
endif()
set_target_properties(
  riperiodic _ri
  PROPERTIES INSTALL_RPATH
             "${loader};${loader}/../ModuleGint;${loader}/../ModuleNAO")
install(TARGETS riperiodic _ri DESTINATION ${TARGET_PACK}/ModuleRI)

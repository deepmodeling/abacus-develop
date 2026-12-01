pybind11_add_module(
  _gint_pack
  MODULE
  py_m_gint.cpp
  ${ABACUS_SOURCE_DIR}/source_hamilt/module_gint/gint_atom.cpp
  ${ABACUS_SOURCE_DIR}/source_cell/atom_spec.cpp
  ${ABACUS_SOURCE_DIR}/source_cell/atom_pseudo.cpp
  ${ABACUS_SOURCE_DIR}/source_cell/pseudo.cpp)
target_link_libraries(_gint_pack PRIVATE naopack)
set_target_properties(_gint_pack PROPERTIES INSTALL_RPATH
                                            "$ORIGIN/../ModuleNAO")
install(TARGETS _gint_pack DESTINATION ${TARGET_PACK}/ModuleGint)

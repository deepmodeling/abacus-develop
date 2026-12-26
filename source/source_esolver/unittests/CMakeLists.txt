abacus_disable_feature_definitions(__MPI __LCAO)

addtest(
  TARGET MODULE_ESOLVER_forcefields
  LIBS parameter base device
  SOURCES test_esolver_forcefields.cpp
          ../esolver_forcefields.cpp
          ../../source_cell/basecell.cpp
          ../../source_cell/atom_spec.cpp
          ../../source_cell/atom_pseudo.cpp
          ../../source_cell/pseudo.cpp
          ../../source_cell/unitcell.cpp
          ../../source_cell/magnetism.cpp
          ../../source_cell/mdcell.cpp
          ../../source_cell/sep_cell.cpp
          ../../source_cell/sep.cpp
          ../../source_io/module_output/output_log.cpp
          ../../source_io/module_output/print_info.cpp)

if(ENABLE_MPI
   AND ENABLE_LCAO
   AND ENABLE_LIBXC)
  foreach(input_case IN ITEMS cal_force out_mat_dh_vxc out_mat_dh raw_libxc)
    set(case_dir "${CMAKE_CURRENT_BINARY_DIR}/tb09_upf_${input_case}")
    foreach(data IN ITEMS STRU KPT dmrs1_nao.csr)
      configure_file(
        "${ABACUS_TEST_DIR}/tests_basic_nao_multik/scf_tb09_auto/${data}"
        "${case_dir}/${data}" COPYONLY)
    endforeach()
    configure_file("${ABACUS_TEST_DIR}/PP_ORB/Si_dojo_6au_sz.orb"
                   "${case_dir}/Si_dojo_6au_sz.orb" COPYONLY)
    add_test(
      NAME MODULE_ESOLVER_tb09_upf_${input_case}
      COMMAND
        ${CMAKE_COMMAND} "-DABACUS=$<TARGET_FILE:${ABACUS_BIN_NAME}>"
        "-DMPIEXEC_EXECUTABLE=${MPIEXEC_EXECUTABLE}"
        "-DMPIEXEC_NUMPROC_FLAG=${MPIEXEC_NUMPROC_FLAG}"
        "-DMPIEXEC_PREFLAGS=${MPIEXEC_PREFLAGS}"
        "-DMPIEXEC_POSTFLAGS=${MPIEXEC_POSTFLAGS}"
        "-DTEST_ROOT=${ABACUS_TEST_DIR}" "-DCASE_DIR=${case_dir}"
        "-DINPUT_CASE=${input_case}" -P
        ${CMAKE_CURRENT_SOURCE_DIR}/test_esolver_fp.cmake)
    set_tests_properties(
      MODULE_ESOLVER_tb09_upf_${input_case}
      PROPERTIES PROCESSORS 2 TIMEOUT 45 ENVIRONMENT "OMP_NUM_THREADS=1")
  endforeach()
endif()

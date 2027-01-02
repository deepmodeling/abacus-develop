abacus_disable_feature_definitions(__MLALGO)
abacus_disable_feature_definitions(__CUDA)
abacus_disable_feature_definitions(__ROCM)
abacus_disable_feature_definitions(__MPI)

add_library(
  io_input_serial OBJECT
  ../module_parameter/read_input_sys.cpp
  ../module_parameter/read_input_symmetry.cpp
  ../module_parameter/read_input_sys_grid.cpp
  ../module_parameter/read_input_sys_init.cpp
  ../module_parameter/read_input_sys_cell.cpp
  ../module_parameter/read_input_sys_dev.cpp
  ../module_parameter/read_input_estruc_basis.cpp
  ../module_parameter/read_input_estruc_occ.cpp
  ../module_parameter/read_input_estruc_mix.cpp
  ../module_parameter/read_input_estruc_iter.cpp
  ../module_parameter/read_input_estruc_lcao.cpp
  ../module_parameter/read_input_relax.cpp
  ../module_parameter/read_input_md_core.cpp
  ../module_parameter/read_input_md_cell.cpp
  ../module_parameter/read_input_md_ext.cpp
  ../module_parameter/read_input_ofdft.cpp
  ../module_parameter/read_input_ofdft_ml.cpp
  ../module_parameter/read_input_sdft.cpp
  ../module_parameter/read_input_tddft.cpp
  ../module_parameter/read_input_tddft_efield.cpp
  ../module_parameter/read_input_tddft_waveform.cpp
  ../module_parameter/read_input_lr_tddft.cpp
  ../module_parameter/nacv_input.cpp
  ../module_parameter/read_input_bse.cpp
  ../module_parameter/read_input_dfpt.cpp
  ../module_parameter/read_input_deepks.cpp
  ../module_parameter/read_input_deepks_pair.cpp
  ../module_parameter/read_input_deepks_bessel.cpp
  ../module_parameter/read_input_model.cpp
  ../module_parameter/read_input_vdw.cpp
  ../module_parameter/read_input_sccs.cpp
  ../module_parameter/read_input_sccs_check.cpp
  ../module_parameter/read_input_postproc.cpp
  ../module_parameter/read_input_dos_stm.cpp
  ../module_parameter/read_input_cond.cpp
  ../module_parameter/read_input_wannier.cpp
  ../module_parameter/read_input_exx.cpp
  ../module_parameter/read_input_exx_advanced.cpp
  ../module_parameter/read_input_rpa.cpp
  ../module_parameter/read_input_dftu.cpp
  ../../source_lcao/module_dftu/dftu_dc_check.cpp
  ../module_parameter/read_input_other.cpp
  ../module_parameter/read_input_deltaspin.cpp
  ../module_parameter/read_input_qo.cpp
  ../module_parameter/read_input_pexsi.cpp
  ../module_parameter/read_input_out_basic.cpp
  ../module_parameter/read_input_out_wfc.cpp
  ../module_parameter/read_input_out_band.cpp
  ../module_parameter/read_input_out_mat_hs.cpp
  ../module_parameter/read_input_out_mat_core.cpp
  ../module_parameter/read_input_out_misc.cpp
  ../module_parameter/read_input_out_bands_wfc.cpp
  ../module_parameter/read_input_out_rpa.cpp
  ../module_parameter/read_input.cpp
  ../module_parameter/read_input_tool.cpp
  ../module_parameter/read_input_normalize.cpp
  ../module_parameter/read_input_io.cpp
  ../module_parameter/read_input_validate.cpp
  ../module_parameter/read_set_globalv.cpp
  ../module_parameter/availability.cpp
  ../module_parameter/availability_validator.cpp
  ../module_parameter/input_default.cpp
  ../module_parameter/input_default_expr.cpp
  ../module_parameter/input_device_compatibility.cpp
  ../module_parameter/input_domain.cpp
  # read_set_globalv.cpp references stru_frame_io::extract_last_frame, so
  # every target linking io_input_serial needs this translation unit.
  ../../source_cell/stru_frame_io.cpp)

abacus_copy_test_files(support)

addtest(
  TARGET MODULE_IO_read_input_serial
  LIBS parameter io_input_serial
  SOURCES ../../source_base/test/tool_quit_no_exit.cpp
          ../../source_base/module_device/device.cpp
          ../../source_base/module_device/output_device.cpp)

# The serial-reader targets stay in this directory, which disables __MPI for
# their translation units, while their sources live in the sibling
# `unittests/` directory required by the test layout rule.
addtest(
  TARGET MODULE_IO_read_item_serial
  LIBS parameter base device io_input_serial
  SOURCES ../unittests/test_read_input_item.cpp
          ../unittests/test_read_input_sccs_check.cpp
          ../unittests/test_nacv_input.cpp
          ../module_parameter/unittests/test_read_input_estruc.cpp)

addtest(
  TARGET MODULE_IO_input_domain_reader
  LIBS parameter base device io_input_serial
  SOURCES ../unittests/test_input_domain_reader.cpp ../input_help.cpp)

addtest(
  TARGET MODULE_IO_input_default
  LIBS parameter base device io_input_serial
  SOURCES ../unittests/test_input_default.cpp
          ../unittests/test_input_default_expr.cpp ../input_help.cpp)

addtest(TARGET MODULE_IO_read_input_tool SOURCES read_input_tool_test.cpp)

addtest(
  TARGET MODULE_IO_rho_io
  LIBS parameter base device cell_info
  SOURCES ../unittests/test_rho_io.cpp ../module_output/read_cube.cpp
          ../module_output/write_cube.cpp)

addtest(
  TARGET MODULE_IO_read_cube
  LIBS parameter base device cell_info
  SOURCES test_read_cube.cpp ../module_output/read_cube.cpp)

addtest(
  TARGET MODULE_IO_system_variable_test
  LIBS parameter base device io_input_serial
  SOURCES ../unittests/test_io_sys_var.cpp)

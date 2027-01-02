file(MAKE_DIRECTORY "${CASE_DIR}")
set(input_file "${CASE_DIR}/INPUT")
set(contents "INPUT_PARAMETERS\nbasis_type pw\nntype 1\n")
set(expected_exit 1)
set(expected_manual "input-main.html")

if(INPUT_CASE STREQUAL "missing_file")
  file(REMOVE "${input_file}")
  set(expected "Cannot open the INPUT file")
  set(expected_manual "")
elseif(INPUT_CASE STREQUAL "missing_header")
  set(contents "basis_type pw\nntype 1\n")
  set(expected "Missing INPUT_PARAMETERS header")
elseif(INPUT_CASE STREQUAL "unknown_parameter")
  string(APPEND contents "unknown_input_option 1\n")
  set(expected "Unknown INPUT parameter 'unknown_input_option'")
elseif(INPUT_CASE STREQUAL "duplicate_parameter")
  string(APPEND contents "nspin 1\nnspin 2\n")
  set(expected "The parameter nspin has been read twice")
  set(expected_manual "input-main.html#nspin")
elseif(INPUT_CASE STREQUAL "duplicate_string_eof")
  # Repeat a scalar string parameter with no value or final newline.
  string(APPEND contents "basis_type")
  set(expected "The parameter basis_type has been read twice")
  set(expected_manual "input-main.html#basis-type")
elseif(INPUT_CASE STREQUAL "invalid_value")
  string(APPEND contents "nspin 2abc\n")
  set(expected "Expected one Integer from {1, 2, 4}")
  set(expected_manual "input-main.html#nspin")
elseif(INPUT_CASE STREQUAL "invalid_dependency")
  string(APPEND contents "nspin 2\nnoncolin true\n")
  set(expected "Requires nspin==4")
  set(expected_manual "input-main.html#nspin")
elseif(INPUT_CASE STREQUAL "rvv10_lr_relax")
  # relax turns the forces on before the requirement of vdw_method rvv10 is
  # checked, so LR-TDDFT relaxation is rejected without an explicit cal_force.
  string(APPEND contents
         "vdw_method rvv10\nesolver_type ks-lr\ncalculation relax\n")
  set(expected "Requires esolver_type!=dfpt")
  set(expected_manual "input-main.html#vdw-method")
elseif(INPUT_CASE STREQUAL "md_force_conflict")
  string(APPEND contents "calculation md\ncal_force false\n")
  set(expected
      "Requires cal_force==true when calculation in [md, relax, cell-relax]")
  set(expected_manual "input-main.html#calculation")
elseif(INPUT_CASE STREQUAL "bse_requirement_conflict")
  string(APPEND contents "bse_mem_save true\nbse_continue 2\n")
  set(expected "Requires bse_continue==0 and bse_ri_hartree==true")
  set(expected_manual "input-main.html#bse-mem-save")
elseif(INPUT_CASE STREQUAL "md_force_default")
  string(APPEND contents "suffix force_bcast\ncalculation md\nmd_tfirst 300\n"
         "md_type npt\nmd_pmode iso\nof_wt_rho0 1\n")
  set(expected_exit 0)
elseif(INPUT_CASE STREQUAL "unsupported_libxc_cuda")
  string(APPEND contents "device gpu\ndevice_xc gpu\n")
  set(expected
      "device_xc gpu requires ABACUS built with -DENABLE_LIBXC_CUDA=ON.")
  set(expected_manual "input-main.html#device-xc")
elseif(INPUT_CASE STREQUAL "stage_defaults" OR INPUT_CASE STREQUAL
                                               "stage_explicit")
  string(APPEND contents
         "suffix stage_bcast\ncalculation nscf\nmd_pfirst -2.5\n")
  if(INPUT_CASE STREQUAL "stage_explicit")
    string(APPEND contents
           "md_plast -2.5\nscf_nmax 1\ndiago_proc 0\ndevice cpu\n")
  endif()
  set(expected_exit 0)
elseif(INPUT_CASE STREQUAL "stage_pressure_conflict")
  string(APPEND contents "md_pcouple none\nmd_pmode iso\n")
  set(expected "Requires md_pcouple==xyz when md_pmode==iso")
  set(expected_manual "input-main.html#md-pcouple")
elseif(INPUT_CASE STREQUAL "stage_process_conflict")
  string(APPEND contents "diago_proc 5\n")
  set(expected "diago_proc cannot exceed the number of MPI processes")
  set(expected_manual "")
elseif(INPUT_CASE STREQUAL "stage_no_gpu" OR INPUT_CASE STREQUAL
                                             "stage_no_gpu_conflict")
  string(APPEND contents "device gpu\n")
  if(INPUT_CASE STREQUAL "stage_no_gpu_conflict")
    string(APPEND contents "calculation md\ncal_force false\nmd_pcouple none\n")
  endif()
  set(expected "GPU support was not compiled")
  set(expected_manual "input-main.html#device")
elseif(INPUT_CASE STREQUAL "out_dmk_zero_precision")
  string(APPEND contents "out_dmk 1 0\n")
  set(expected
      "Invalid INPUT parameter 'out_dmk': precision must be a positive integer."
  )
  set(expected_manual "")
elseif(INPUT_CASE STREQUAL "out_hsk_zero_precision")
  string(APPEND contents "out_hsk 1 0\n")
  set(expected
      "Invalid INPUT parameter 'out_hsk': precision must be a positive integer."
  )
  set(expected_manual "")
elseif(INPUT_CASE STREQUAL "out_mat_tk_zero_precision")
  string(APPEND contents "out_mat_tk 1 0\n")
  set(expected
      "Invalid INPUT parameter 'out_mat_tk': precision must be a positive integer."
  )
  set(expected_manual "")
elseif(INPUT_CASE STREQUAL "out_stru_negative_frequency")
  string(APPEND contents "out_stru 1 -1\n")
  set(expected
      "Invalid INPUT parameter 'out_stru': the optional second value must be >= 0."
  )
  set(expected_manual "")
elseif(INPUT_CASE STREQUAL "out_mat_p_invalid_boolean")
  string(APPEND contents "out_mat_p maybe\n")
  set(expected "Invalid INPUT parameter 'out_mat_p': supplied 'maybe'")
elseif(INPUT_CASE STREQUAL "out_mat_p_invalid_precision")
  string(APPEND contents "out_mat_p 1 8junk\n")
  set(expected "Invalid INPUT parameter 'out_mat_p': supplied '1 8junk'")
elseif(INPUT_CASE STREQUAL "out_mat_p_extra_token")
  string(APPEND contents "out_mat_p 1 8 9\n")
  set(expected "Invalid INPUT parameter 'out_mat_p': supplied '1 8 9'")
elseif(INPUT_CASE STREQUAL "out_mat_exx_empty")
  string(APPEND contents "out_mat_exx\n")
  set(expected "Invalid INPUT parameter 'out_mat_exx': supplied ''")
elseif(INPUT_CASE STREQUAL "out_mat_exx_invalid_boolean")
  string(APPEND contents "out_mat_exx maybe\n")
  set(expected "Invalid INPUT parameter 'out_mat_exx': supplied 'maybe'")
elseif(INPUT_CASE STREQUAL "out_mat_exx_invalid_precision")
  string(APPEND contents "out_mat_exx 1 8junk\n")
  set(expected "Invalid INPUT parameter 'out_mat_exx': supplied '1 8junk'")
elseif(INPUT_CASE STREQUAL "out_mat_exx_extra_token")
  string(APPEND contents "out_mat_exx 1 8 9\n")
  set(expected "Invalid INPUT parameter 'out_mat_exx': supplied '1 8 9'")
elseif(INPUT_CASE STREQUAL "tb09_invalid_augmentation")
  string(APPEND contents "tb09_augmentation unknown\n")
  set(expected "Expected one String from {off, core, full, atom, fit}")
  set(expected_manual "input-main.html#tb09-augmentation")
elseif(INPUT_CASE STREQUAL "tb09_one_center_eband_alias")
  set(contents
      "INPUT_PARAMETERS\nbasis_type lcao\nntype 1\ndft_functional mBJ\ntb09_augmentation fit\nout_eband_terms 1\n"
  )
  set(expected
      "One-center TB09 cannot export a complete XC matrix or band decomposition"
  )
  set(expected_manual "")
elseif(INPUT_CASE STREQUAL "tb09_out_mat_dh")
  set(contents
      "INPUT_PARAMETERS\nbasis_type lcao\nntype 1\ndft_functional TB09\nout_mat_dh 1\n"
  )
  set(expected "TB09 does not support out_mat_dh or out_mat_dh_vxc.")
  set(expected_manual "")
elseif(INPUT_CASE STREQUAL "tb09_out_mat_dh_vxc")
  set(contents
      "INPUT_PARAMETERS\nbasis_type lcao\nntype 1\ndft_functional TB09\nout_mat_dh_vxc 1\n"
  )
  set(expected "TB09 does not support out_mat_dh or out_mat_dh_vxc.")
  set(expected_manual "")
elseif(INPUT_CASE STREQUAL "tb09_one_center_dh_vnl")
  set(contents
      "INPUT_PARAMETERS\nbasis_type lcao\nntype 1\ndft_functional TB09\ntb09_augmentation atom\nout_mat_dh_vnl 1\n"
  )
  set(expected "One-center TB09 does not support out_mat_dh_vnl.")
  set(expected_manual "")
elseif(INPUT_CASE STREQUAL "tb09_split_diago")
  set(contents
      "INPUT_PARAMETERS\nbasis_type lcao\nntype 1\ndft_functional TB09\ntb09_augmentation fit\ndiago_proc 2\n"
  )
  set(expected
      "One-center TB09 requires diago_proc 0 or the total number of MPI processes."
  )
  set(expected_manual "")
elseif(INPUT_CASE STREQUAL "tb09_collinear_gamma_pexsi")
  set(contents
      "INPUT_PARAMETERS\nbasis_type lcao\nntype 1\ndft_functional TB09\nks_solver pexsi\nnspin 2\ngamma_only 1\n"
  )
  set(expected
      "TB09 does not support ks_solver pexsi with gamma_only 1 and nspin 2.")
  set(expected_manual "")
elseif(INPUT_CASE STREQUAL "valid")
  string(APPEND contents "nspin 2\n")
  set(expected_exit 0)
elseif(INPUT_CASE MATCHES "^dftu_alpha_")
  if(INPUT_CASE STREQUAL "dftu_alpha_below_zero")
    set(alpha "-0.1")
  elseif(INPUT_CASE STREQUAL "dftu_alpha_above_one")
    set(alpha "1.1")
  elseif(INPUT_CASE STREQUAL "dftu_alpha_nonfinite")
    set(alpha "nan")
  elseif(INPUT_CASE STREQUAL "dftu_alpha_trailing")
    set(alpha "0.5junk")
  else()
    message(FATAL_ERROR "Unknown invalid alpha test case: ${INPUT_CASE}")
  endif()
  string(APPEND contents "dftu_dc mixed\ndftu_alpha ${alpha}\n")
  set(expected "Invalid INPUT parameter 'dftu_alpha'")
  set(expected_manual "input-main.html#dftu-alpha")
elseif(INPUT_CASE MATCHES "^dftu_")
  set(contents
      "INPUT_PARAMETERS\nsuffix dftu_dc_bcast\nntype 1\nbasis_type lcao\nks_solver genelpa\ndft_functional PBE\nsymmetry 0\ndft_plus_u 1\norbital_corr 2\nhubbard_u 2\nnspin 2\necutwfc 100\n"
  )
  if(INPUT_CASE STREQUAL "dftu_default")
    set(expected_dc "fll 1")
  elseif(INPUT_CASE STREQUAL "dftu_fll")
    string(APPEND contents "dftu_dc fll\n")
    set(expected_dc "fll 1")
  elseif(INPUT_CASE STREQUAL "dftu_amf")
    string(APPEND contents "dftu_dc amf\n")
    set(expected_dc "amf 1")
  elseif(INPUT_CASE STREQUAL "dftu_mixed0")
    string(APPEND contents "dftu_dc mixed\ndftu_alpha 0\n")
    set(expected_dc "mixed 0")
  elseif(INPUT_CASE STREQUAL "dftu_mixed05")
    string(APPEND contents "dftu_dc mixed\ndftu_alpha 0.5\n")
    set(expected_dc "mixed 0.5")
  elseif(INPUT_CASE STREQUAL "dftu_mixed1")
    string(APPEND contents "dftu_dc mixed\ndftu_alpha 1\n")
    set(expected_dc "mixed 1")
  else()
    message(FATAL_ERROR "Unknown DFT+U INPUT test case: ${INPUT_CASE}")
  endif()
  set(expected_exit 0)
else()
  message(FATAL_ERROR "Unknown INPUT test case: ${INPUT_CASE}")
endif()

if(NOT INPUT_CASE STREQUAL "missing_file")
  file(WRITE "${input_file}" "${contents}")
endif()

execute_process(
  COMMAND "${MPIEXEC_EXECUTABLE}" ${MPIEXEC_NUMPROC_FLAG} 4 ${MPIEXEC_PREFLAGS}
          "${READER}" ${MPIEXEC_POSTFLAGS} "${input_file}"
  WORKING_DIRECTORY "${CASE_DIR}"
  RESULT_VARIABLE result
  OUTPUT_VARIABLE output
  ERROR_VARIABLE error
  TIMEOUT 30)
string(APPEND output "${error}")

if(INPUT_CASE STREQUAL "stage_no_gpu_conflict")
  string(FIND "${output}" "Requires " later_conflict)
  if(NOT later_conflict EQUAL -1)
    message(
      FATAL_ERROR
        "A later-stage requirement ran before the environment gate:\n${output}")
  endif()
endif()

if(INPUT_CASE STREQUAL "stage_defaults" OR INPUT_CASE STREQUAL "stage_explicit")
  string(REGEX MATCHALL "Staged values received: cpu 4 -2.5 1 1" received
               "${output}")
  list(LENGTH received received_count)
  if(NOT received_count EQUAL 4)
    message(
      FATAL_ERROR "Staged defaults did not reach all four ranks:\n${output}")
  endif()
endif()

if(NOT "${result}" STREQUAL "${expected_exit}")
  message(
    FATAL_ERROR "Expected exit ${expected_exit}, got ${result}:\n${output}")
endif()
string(REGEX MATCHALL "INPUT reader process reached shutdown" exits "${output}")
list(LENGTH exits exit_count)
if(NOT exit_count EQUAL 4)
  message(
    FATAL_ERROR
      "Only ${exit_count} of 4 processes reached reader shutdown:\n${output}")
endif()
if(expected_exit EQUAL 1)
  foreach(diagnostic IN ITEMS "${input_file}" "${expected}"
                              "${expected_manual}")
    string(FIND "${output}" "${diagnostic}" found)
    if(found EQUAL -1)
      message(FATAL_ERROR "Missing diagnostic '${diagnostic}':\n${output}")
    endif()
  endforeach()
endif()
if(DEFINED expected_dc)
  string(REGEX MATCHALL "DFTU DC received: ${expected_dc}[\r\n]" received
               "${output}")
  list(LENGTH received received_count)
  if(NOT received_count EQUAL 4)
    message(
      FATAL_ERROR
        "Only ${received_count} of 4 ranks received ${expected_dc}:\n${output}")
  endif()
endif()
if(INPUT_CASE STREQUAL "md_force_default")
  string(REGEX MATCHALL "Required defaults received: 1 1 xyz 1[\r\n]" received
               "${output}")
  list(LENGTH received received_count)
  if(NOT received_count EQUAL 4)
    message(
      FATAL_ERROR
        "Only ${received_count} of 4 ranks received the required defaults:\n${output}"
    )
  endif()
endif()

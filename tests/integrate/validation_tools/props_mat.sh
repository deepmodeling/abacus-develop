#!/bin/bash

# Matrix/operator property collectors (S, H(k), H(R), XC, r/T/dH(R), DM, ...).
#
# Sourced by catch_properties.sh after props_common.sh; relies on the global
# switch variables set by props_init() and appends result lines to
# $props_result_file.
#
# The original monolithic script interleaved these checks with the cube
# collectors (props_cube.sh). To preserve the exact emission order of result
# lines this module exposes three hooks, called by the entry point at the
# matching positions:
#   run_mat_dm1_props() - out_dm1 block (before the pot/ELF cube blocks)
#   run_mat_props()     - everything from S(k) through dH(k) term matrices
#   run_mat_dm_props()  - out_dm block (between wfc_lcao and mulliken)

# Compare an H(R) CSR file with its reference.
# The "# spin index, E_Fermi = <x> eV" header annotation is printed with
# setprecision(6), so the matrix body is compared at 1e-8 with the annotation
# stripped, and the E_Fermi values are compared separately at 1e-3 eV.
# A missing file is reported as a failure (process substitution would
# otherwise hand CompareFile.py an empty stream and pass silently).
compare_hr_csr() {
  local ref=$1
  local cal=$2
  local strip='s/, E_Fermi = [0-9.eE+-]* eV//'
  local pick='s/.*E_Fermi = \([0-9.eE+-]*\) eV.*/\1/p'
  if ! test -f "$ref" || ! test -f "$cal"; then
    echo "Error: can not find file $ref or $cal"
    return 1
  fi
  python3 "$COMPARE_SCRIPT" <(sed "$strip" "$ref") <(sed "$strip" "$cal") 8 || return 1
  if [ "$(sed -n "$pick" "$ref" | wc -l)" -ne "$(sed -n "$pick" "$cal" | wc -l)" ]; then
    echo "Error: E_Fermi annotation count differs between $ref and $cal"
    return 1
  fi
  python3 "$COMPARE_SCRIPT" <(sed -n "$pick" "$ref") <(sed -n "$pick" "$cal") 3
}

# Band-energy-term files start with comment lines (version, timestamp, ionic
# step, formula, units) that legitimately change between runs, so the header
# is stripped and only the numeric body is compared.
compare_eband_energy() {
  local ref=$1
  local cal=$2
  local accuracy=${3:-4}
  if ! test -f "$ref" || ! test -f "$cal"; then
    echo "Error: can not find file $ref or $cal"
    return 1
  fi
  python3 $COMPARE_SCRIPT <(sed '/^[[:space:]]*#/d' "$ref") <(sed '/^[[:space:]]*#/d' "$cal") "$accuracy"
}

run_mat_dm1_props() {

  #-------------------------------
  # echo $out_dm1
  #-------------------------------
  if ! test -z "$out_dm1" && [ $out_dm1 == 1 ]; then
    dm1ref=dmr_nao.csr.ref
    dm1cal=OUT.autotest/dmr_nao.csr
    record_compare_result "$props_result_file" "CompareDM1_pass" "$dm1ref" "$dm1cal" 8
  fi

}

run_mat_props() {

  #-------------------------------
  # Overlap matrix
  # calculation == get_s
  #-------------------------------
  if [ "$calculation" == "get_s" ]; then
    sref=sr_nao.csr.ref
    scal=OUT.autotest/sr_nao.csr
    record_compare_result "$props_result_file" "CompareS_pass" "$sref" "$scal" 8

    # Angular momentum matrices are optional in get_s. They are built from the
    # orbital tables, so a case that enables out_mat_l must write all three
    # components next to the overlap matrix.
    if ! test -z "$has_mat_l" && [ "${has_mat_l%% *}" == "1" ]; then
      lxref=lrx_nao.csr.ref
      lxcal=OUT.autotest/lrx_nao.csr
      lyref=lry_nao.csr.ref
      lycal=OUT.autotest/lry_nao.csr
      lzref=lrz_nao.csr.ref
      lzcal=OUT.autotest/lrz_nao.csr
      record_compare_result "$props_result_file" "CompareLx_pass" "$lxref" "$lxcal" 8
      record_compare_result "$props_result_file" "CompareLy_pass" "$lyref" "$lycal" 8
      record_compare_result "$props_result_file" "CompareLz_pass" "$lzref" "$lzcal" 8
    fi

    # Momentum operator matrices are optional in get_s. They are built from the
    # orbital tables and pseudopotential projectors, so a case that enables
    # out_mat_p must write all three components next to the overlap matrix.
    if ! test -z "$has_mat_p" && [ "${has_mat_p%% *}" == "1" ]; then
      pxref=prx_nao.csr.ref
      pxcal=OUT.autotest/prx_nao.csr
      pyref=pry_nao.csr.ref
      pycal=OUT.autotest/pry_nao.csr
      pzref=prz_nao.csr.ref
      pzcal=OUT.autotest/prz_nao.csr
      record_compare_result "$props_result_file" "ComparePx_pass" "$pxref" "$pxcal" 8
      record_compare_result "$props_result_file" "ComparePy_pass" "$pyref" "$pycal" 8
      record_compare_result "$props_result_file" "ComparePz_pass" "$pzref" "$pzcal" 8
    fi
  fi

  #-------------------------------
  # Partial band structure
  # echo $out_pband
  #-------------------------------
  if ! test -z "$out_pband" && [ $out_pband == 1 ]; then
    orbref=refNaoTxt
    orbcal=OUT.autotest/nao.txt
    run_and_record_status "$props_result_file" "CompareOrb_pass" \
      python3 $COMPARE_SCRIPT $orbref $orbcal 8
  fi

  #-------------------------------
  # Wannier90 information
  # echo $toW90
  #-------------------------------
  if ! test -z "$toW90" && [ $toW90 == 1 ]; then
    amnref=diamond.amn
    amncal=OUT.autotest/diamond.amn
    mmnref=diamond.mmn
    mmncal=OUT.autotest/diamond.mmn
    eigref=diamond.eig
    eigcal=OUT.autotest/diamond.eig
    # AMN is covariant under the band gauge (A -> U^dagger A), so compare
    # the gauge-invariant Gram matrix A^dagger A instead of the raw elements.
    run_and_record_status "$props_result_file" "CompareAMN_pass" \
      python3 "$COMPARE_AMN_SCRIPT" "$amnref" "$amncal"
    # MMN is covariant as M(k,b) -> U_k^dagger M(k,b) U_{k+b}; CPU and GPU
    # differ by per-band phases, under which |M_mn| is invariant.
    run_and_record_status "$props_result_file" "CompareMMN_pass" \
      python3 "$COMPARE_MMN_SCRIPT" "$mmnref" "$mmncal"
    record_compare_result "$props_result_file" "CompareEIG_pass" "$eigref" "$eigcal" 8
  fi

  # Band energies
  if ! test -z "$has_band" && [ $has_band == 1 ]; then
    bandref=band.txt.ref
    bandcal=OUT.autotest/band.txt
    # Every ionic step in band.txt is preceded by a provenance comment block
    # ("# ABACUS version: ...", "# Written at ...", "# IONIC STEP n"), so the
    # reference and the computed file are compared after those lines are
    # stripped. A missing file must be reported explicitly, because process
    # substitution would hand CompareFile.py an empty stream and pass silently.
    if ! test -f "$bandref" || ! test -f "$bandcal"; then
      echo "Error: can not find file $bandref or $bandcal"
      record_compare_status "$props_result_file" "CompareBand_pass" 1
    else
      local -a band_args=(8)
      if [ -f threshold ]; then
        local band_tol
        band_tol=$(get_input_key_value band_threshold threshold)
        if [ -n "$band_tol" ]; then
          band_args=(-tol "$band_tol")
        fi
      fi
      run_and_record_status "$props_result_file" "CompareBand_pass" \
        python3 "$COMPARE_SCRIPT" <(sed '/^[[:space:]]*#/d' "$bandref") <(sed '/^[[:space:]]*#/d' "$bandcal") "${band_args[@]}"
    fi
  fi

  #--------------------------------
  # Hamiltonian and overlap matrix
  # echo $has_hs
  #--------------------------------
  if ! test -z "$has_hs" && [ $has_hs == 1 ]; then
    if ! test -z "$gamma_only" && [ $gamma_only == 1 ]; then
      # ========== Γ-point (single k-point) calculation ==========
      if ! test -z "$nspin" && [ $nspin == 2 ]; then
        # nspin=2 (spin-polarized): compare hs1 + hs2 Hamiltonian + s overlap matrix
        h1ref=hs1_nao.txt.ref
        h1cal=OUT.autotest/hs1_nao.txt
        h2ref=hs2_nao.txt.ref
        h2cal=OUT.autotest/hs2_nao.txt
        # S(k) is spin-independent so only one copy is written
        sref=s_nao.txt.ref
        scal=OUT.autotest/s_nao.txt
        # Compare Hamiltonian matrix for spin 1
        record_compare_result "$props_result_file" "CompareH1_pass" "$h1ref" "$h1cal" 6
        # Compare Hamiltonian matrix for spin 2
        record_compare_result "$props_result_file" "CompareH2_pass" "$h2ref" "$h2cal" 6
        # Compare overlap matrix
        record_compare_result "$props_result_file" "CompareS_pass" "$sref" "$scal" 8
      elif ! test -z "$nspin" && [ $nspin == 4 ]; then
        # nspin=4 : do nothing, only matching condition without any operation
        true
      else
        # nspin=1 (non-spin-polarized, default case): compare single h + s matrix set
        href=h_nao.txt.ref
        hcal=OUT.autotest/h_nao.txt
        sref=s_nao.txt.ref
        scal=OUT.autotest/s_nao.txt
        # Compare Hamiltonian matrix
        record_compare_result "$props_result_file" "CompareH_pass" "$href" "$hcal" 6
        # Compare overlap matrix
        record_compare_result "$props_result_file" "CompareS_pass" "$sref" "$scal" 8
      fi
    else
      # ========== Multiple k-points calculation ==========
      if ! test -z "$nspin" && [ $nspin == 2 ]; then
        # nspin=2 (spin-polarized): compare spin-up/spin-down H(k) and S(k) at the second k-point
        h1ref=hk2s1_nao.txt.ref
        h1cal=OUT.autotest/hk2s1_nao.txt
        h2ref=hk2s2_nao.txt.ref
        h2cal=OUT.autotest/hk2s2_nao.txt
        sref=sk2_nao.txt.ref
        scal=OUT.autotest/sk2_nao.txt
        # Compare Hamiltonian matrix for spin 1
        record_compare_result "$props_result_file" "CompareH1_pass" "$h1ref" "$h1cal" 6
        # Compare Hamiltonian matrix for spin 2
        record_compare_result "$props_result_file" "CompareH2_pass" "$h2ref" "$h2cal" 6
        # Compare overlap matrix
        record_compare_result "$props_result_file" "CompareS_pass" "$sref" "$scal" 8
      elif ! test -z "$nspin" && [ $nspin == 4 ]; then
        # nspin=4 : do nothing, only matching condition without any operation
        true
      else
        # nspin=1 (non-spin-polarized, default case): compare single hk2 + sk2 matrix set
        href=hk2_nao.txt.ref
        hcal=OUT.autotest/hk2_nao.txt
        sref=sk2_nao.txt.ref
        scal=OUT.autotest/sk2_nao.txt
        # Compare Hamiltonian matrix
        record_compare_result "$props_result_file" "CompareH_pass" "$href" "$hcal" 6
        # Compare overlap matrix
        record_compare_result "$props_result_file" "CompareS_pass" "$sref" "$scal" 8
      fi
    fi
  elif ! test -z "$has_hs" && [ $has_hs == 2 ]; then
    HSK_BINARY_COMPARE="$PROPS_TOOLS_DIR/compare_hsk_binary.py"
    if ! test -z "$gamma_only" && [ $gamma_only == 1 ]; then
      HSK_TEXT_REFERENCE_DIR="../scf_out_hk"
      run_and_record_status "$props_result_file" "CompareH_pass" python3 "$HSK_BINARY_COMPARE" \
        OUT.autotest/hk_nao.dat "$HSK_TEXT_REFERENCE_DIR/h_nao.txt.ref" real 3
      run_and_record_status "$props_result_file" "CompareS_pass" python3 "$HSK_BINARY_COMPARE" \
        OUT.autotest/sk_nao.dat "$HSK_TEXT_REFERENCE_DIR/s_nao.txt.ref" real 3
    else
      HSK_TEXT_REFERENCE_DIR="../scf_out_hsk"
      run_and_record_status "$props_result_file" "CompareH_pass" python3 "$HSK_BINARY_COMPARE" \
        OUT.autotest/hk2_nao.dat "$HSK_TEXT_REFERENCE_DIR/hk2_nao.txt.ref" complex 3
      run_and_record_status "$props_result_file" "CompareS_pass" python3 "$HSK_BINARY_COMPARE" \
        OUT.autotest/sk2_nao.dat "$HSK_TEXT_REFERENCE_DIR/sk2_nao.txt.ref" complex 3
    fi
  fi

  #--------------------------------
  # exchange-correlation potential
  #--------------------------------
  if ! test -z "$has_xc" && [ "$has_xc" == 1 ]; then
    if ! test -z "$gamma_only" && [ $gamma_only == 1 ]; then
      xcref=vxcmo_nao.txt.ref
      xccal=OUT.autotest/vxcmo_nao.txt
    else
      xcref=vxcmok2_nao.txt.ref
      xccal=OUT.autotest/vxcmok2_nao.txt
    fi
    oeref=eband_vxc.ref
    oecal=OUT.autotest/eband_vxc.txt
    # Spin-polarised and spinor runs write one matrix per spin channel
    # (vxcmok2s1_nao.txt, vxcmok2s2_nao.txt, vxcmok2s4_nao.txt) and no file
    # without the spin suffix. Each channel is compared with the reference
    # of the same name.
    local xc_spin
    local xc_spin_ref
    local xc_has_spin=false
    for xc_spin in "${xccal%_nao.txt}"s*_nao.txt; do
      [[ -f "$xc_spin" ]] && xc_has_spin=true
    done
    if [[ -f "$xccal" || "$xc_has_spin" == false ]]; then
      run_and_record_status "$props_result_file" "CompareVXC_pass" \
        python3 $COMPARE_SCRIPT $xcref $xccal 4
    fi
    run_and_record_status "$props_result_file" "CompareOrbXC_pass" \
      compare_eband_energy $oeref $oecal 5
    for xc_spin in "${xccal%_nao.txt}"s*_nao.txt; do
      [[ -f "$xc_spin" ]] || continue
      xc_spin_ref=$(basename "$xc_spin").ref
      run_and_record_status "$props_result_file" \
        "CompareVXC_$(sanitize_result_key "$(basename "$xc_spin" .txt)")_pass" \
        python3 $COMPARE_SCRIPT "$xc_spin_ref" "$xc_spin" 4
    done
  fi

  #--------------------------------
  # exchange-correlation potential
  #--------------------------------
  if ! test -z "$has_xc2" && [ $has_xc2 == 1 ]; then
    xc2ref=vxcrs1_nao.csr.ref
    xc2cal=OUT.autotest/vxcrs1_nao.csr
    run_and_record_status "$props_result_file" "CompareVXC_R_pass" \
      python3 $COMPARE_SCRIPT $xc2ref $xc2cal 8
  fi

  #--------------------------------
  # separate terms in band enegy
  #--------------------------------
  if ! test -z "$has_eband_separate" && [ $has_eband_separate == 1 ]; then
    run_and_record_status "$props_result_file" "CompareOrbKinetic_pass" \
      compare_eband_energy eband_kin.ref OUT.autotest/eband_kin.txt
    run_and_record_status "$props_result_file" "CompareOrbVL_pass" \
      compare_eband_energy eband_vl.ref OUT.autotest/eband_vl.txt
    run_and_record_status "$props_result_file" "CompareOrbVNL_pass" \
      compare_eband_energy eband_vnl.ref OUT.autotest/eband_vnl.txt
    run_and_record_status "$props_result_file" "CompareOrbVHartree_pass" \
      compare_eband_energy eband_hart.ref OUT.autotest/eband_hart.txt
  fi

  #-----------------------------------
  # Hamiltonian and overlap matrices
  #-----------------------------------
  #echo $has_hs2
  if ! test -z "$has_hs2" && [ $has_hs2 == 1 ]; then
    run_and_record_status "$props_result_file" "CompareHR_pass" \
      compare_hr_csr hrs1_nao.csr.ref OUT.autotest/hrs1_nao.csr
    if ! test -z "$nspin" && [ "$nspin" -eq 2 ]; then
      run_and_record_status "$props_result_file" "CompareHR2_pass" \
        compare_hr_csr hrs2_nao.csr.ref OUT.autotest/hrs2_nao.csr
    fi
    record_compare_result "$props_result_file" "CompareSR_pass" \
      "sr_nao.csr.ref" "OUT.autotest/sr_nao.csr" 8
  elif ! test -z "$has_hs2" && [ "$has_hs2" == 2 ]; then
    HSR_BINARY_COMPARE="$PROPS_TOOLS_DIR/compare_hsr_binary.py"
    run_and_record_status "$props_result_file" "CompareHR_pass" python3 "$HSR_BINARY_COMPARE" \
      OUT.autotest/hrs1_nao.dat hrs1_nao.csr.ref real 4
    if ! test -z "$nspin" && [ "$nspin" -eq 2 ]; then
      run_and_record_status "$props_result_file" "CompareHR2_pass" python3 "$HSR_BINARY_COMPARE" \
        OUT.autotest/hrs2_nao.dat hrs2_nao.csr.ref real 4
    fi
    run_and_record_status "$props_result_file" "CompareSR_pass" python3 "$HSR_BINARY_COMPARE" \
      OUT.autotest/sr_nao.dat sr_nao.csr.ref real 4
  elif ! test -z "$has_hs2" && [ "$has_hs2" == 4 ]; then
    run_and_record_status "$props_result_file" "CompareHR_pass" \
      compare_hr_csr hrs1_comp_nao.csr.ref OUT.autotest/hrs1_comp_nao.csr
    if ! test -z "$nspin" && [ "$nspin" -eq 2 ]; then
      run_and_record_status "$props_result_file" "CompareHR2_pass" \
        compare_hr_csr hrs2_comp_nao.csr.ref OUT.autotest/hrs2_comp_nao.csr
    fi
    record_compare_result "$props_result_file" "CompareSR_pass" \
      "sr_nao.csr.ref" "OUT.autotest/sr_nao.csr" 8
  fi

  # Compare selected real DM(R) entries without storing an entire CSR reference.
  if [ -f dmr_entries.txt ]; then
    run_and_record_status "$props_result_file" "DMREntries_pass" python3 - "$PROPS_TOOLS_DIR" <<'PY'
import math
import sys

sys.path.insert(0, sys.argv[1])
from compare_hsr_binary import read_text_reference

nbasis, blocks = read_text_reference("OUT.autotest/dmrs1_nao.csr", "real")
by_cell = {cell: (values, columns, ptr) for cell, values, columns, ptr in blocks}
with open("dmr_entries.txt", encoding="utf-8") as stream:
    for line in stream:
        fields = line.partition("#")[0].split()
        if not fields:
            continue
        rx, ry, rz, row, col = map(int, fields[:5])
        expected, tolerance = map(float, fields[5:])
        values, columns, ptr = by_cell[rx, ry, rz]
        start, end = ptr[row], ptr[row + 1]
        actual = values[columns.index(col, start, end)]
        if not math.isclose(actual, expected, abs_tol=tolerance, rel_tol=0):
            sys.exit(f"DM(R) {fields[:5]}: expected {expected}, got {actual}")
PY
  fi

  #-----------------------------------
  # EXX restart Hexx(R) CSR files
  #-----------------------------------
  # Written by out_mat_exx. The checked-in references carry the same E_exx
  # annotation as the output, so a numeric file comparison at 1e-8 suffices.
  if ! test -z "$has_exx_csr" && [ "$has_exx_csr" == 1 ]; then
    python3 $COMPARE_SCRIPT hrs1_exx.csr.ref OUT.autotest/hrs1_exx.csr 8
    echo "CompareEXX1_pass $?" >> $props_result_file
    if ! test -z "$nspin" && [ "$nspin" -eq 2 ]; then
      python3 $COMPARE_SCRIPT hrs2_exx.csr.ref OUT.autotest/hrs2_exx.csr 8
      echo "CompareEXX2_pass $?" >> $props_result_file
    fi
  fi

  #-----------------------------------
  # H(R), S(R), and DM(R) matrices in NPZ format
  #-----------------------------------
  if { ! test -z "$out_hsr" && [ "$out_hsr" == 3 ]; } || { ! test -z "$out_hsr_npz" && [ "$out_hsr_npz" == 1 ]; }; then
    run_and_record_status "$props_result_file" "OutputSRNPZ_pass" test -f OUT.autotest/sr_nao.npz
  fi

  if { ! test -z "$out_hsr" && [ "$out_hsr" == 3 ]; } ||
    { ! test -z "$out_hsr_npz" && [ "$out_hsr_npz" == 1 ]; }; then
    run_and_record_status "$props_result_file" "OutputHRNPZ_pass" test -f OUT.autotest/hrs1_nao.npz
  fi

  if { ! test -z "$out_dm_npz" && [ "$out_dm_npz" == 1 ]; } ||
    { ! test -z "$out_dmr" && [ "$out_dmr" == 2 ]; }; then
    run_and_record_status "$props_result_file" "OutputDMNPZ_pass" test -f OUT.autotest/dmrs1_nao.npz
  fi

  #-----------------------------------
  #  <psi_i0 | r | psi_jR> matrix
  #-----------------------------------
  #echo $has_mat_r
  if ! test -z "$has_mat_r" && [ $has_mat_r == 1 ]; then
    local position_status=0
    for axis in x y z; do
      if ! python3 "$COMPARE_SCRIPT" "rr${axis}_nao.csr.ref" "OUT.autotest/rr${axis}_nao.csr" 8; then
        position_status=1
      fi
    done
    record_compare_status "$props_result_file" "ComparerR_pass" "$position_status"
  fi

  #-----------------------------------
  #  <psi_i0 | T | psi_jR> matrix
  #-----------------------------------
  #echo $has_mat_t
  if ! test -z "$has_mat_t" && [ $has_mat_t == 1 ]; then
    record_compare_result "$props_result_file" "ComparerTR_pass" \
      "tr_nao.csr.ref" "OUT.autotest/tr_nao.csr" 8
  fi

  #-----------------------------------
  #  Asynchronous overlap matrix for Hefei-NAMD
  #-----------------------------------
  #echo $has_mat_syns
  if ! test -z "$has_mat_syns" && [ $has_mat_syns == 1 ]; then
    record_compare_result "$props_result_file" "CompareSYNS_pass" \
      "syns_nao.csr.ref" "OUT.autotest/syns_nao.csr" 8
  fi

  #-----------------------------------
  #  <psi_i0 | H | dpsi_jR> matrix
  #-----------------------------------
  #echo $has_mat_dh
  if ! test -z "$has_mat_dh" && [ $has_mat_dh == 1 ] && [ $gamma_only != 1 ]; then
    record_compare_result "$props_result_file" "ComparerdHRx_pass" \
      "dhrxs1_nao.csr.ref" "OUT.autotest/dhrxs1_nao.csr" 8
    record_compare_result "$props_result_file" "ComparerdHRy_pass" \
      "dhrys1_nao.csr.ref" "OUT.autotest/dhrys1_nao.csr" 8
    record_compare_result "$props_result_file" "ComparerdHRz_pass" \
      "dhrzs1_nao.csr.ref" "OUT.autotest/dhrzs1_nao.csr" 8
  fi

  #-----------------------------------
  #  d <psi_i0 | H | psi_j>(k) matrix
  #-----------------------------------
  #echo $has_mat_dh_terms
  if ! test -z "$has_mat_dh" && [ $has_mat_dh == 1 ]; then
    shopt -s nullglob
    for reffile in dhk_ref/*.txt; do
      fname=$(basename "$reffile")
      key=$(sanitize_result_key "Compare_${fname%.txt}")
      record_compare_result "$props_result_file" "${key}_pass" "$reffile" "OUT.autotest/$fname" 8
    done
    shopt -u nullglob
  fi

}

run_mat_dm_props() {

  #--------------------------------------------
  # density matrix information
  #--------------------------------------------
  if ! test -z "$out_dm" && [ $out_dm == 1 ]; then
    dmfile=OUT.autotest/dm_nao.txt
    dmref=dm_nao.txt.ref
    record_compare_result "$props_result_file" "DM_different" "$dmref" "$dmfile" 5
  fi

}

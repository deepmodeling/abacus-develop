#!/bin/bash

# Real-space cube / wave-function property collectors.
#
# Sourced by catch_properties.sh after props_common.sh; relies on the global
# switch variables set by props_init() and appends result lines to
# $props_result_file.
#
# The cube collectors originally wrapped around the out_dm matrix block
# (props_mat.sh), so this module exposes three hooks called at the matching
# positions to preserve result-line order:
#   run_cube_pot_props()  - out_pot (1/2) and out_elf cubes
#   run_cube_props()      - chg/SAN tau/LDOS and wfc real-space/PW/LCAO checks
#   run_cube_tail_props() - mulliken, pchg cubes, get_wf/get_pchg cube
#                           integration/fingerprints, nspin=4 spinor identity

run_cube_pot_props() {

  #-------------------------------
  # echo $out_pot1
  #-------------------------------
  if ! test -z "$out_pot" && [ $out_pot == 1 ]; then
    pot1ref=pot.cube.ref
    pot1cal=OUT.autotest/pot.cube
    record_compare_result "$props_result_file" "ComparePot1_pass" "$pot1ref" "$pot1cal" 3
  fi

  #-------------------------------
  #echo $out_pot2
  #-------------------------------
  if ! test -z "$out_pot" && [ $out_pot == 2 ]; then
    pot1ref=potes.cube.ref
    pot1cal=OUT.autotest/potes.cube
    record_compare_result "$props_result_file" "ComparePot_pass" "$pot1ref" "$pot1cal" 8
  fi

  #-------------------------------
  # Electron localized function
  # echo $out_elf
  #-------------------------------
  if ! test -z "$out_elf" && [ $out_elf == 1 ]; then
    elf1ref=elftot.cube.ref
    elf1cal=OUT.autotest/elftot.cube
    record_compare_result "$props_result_file" "ComparePot1_pass" "$elf1ref" "$elf1cal" 3
  fi

}

run_cube_props() {

  #---------------------------------------
  # Charge density
  #---------------------------------------
  #echo $out_chg
  if ! test -z "$out_chg" && [ $out_chg -ge 1 ]; then
    # A channel-density regression can opt into lr_density.ref instead of
    # storing a separate ground-state cube. Still check both if both exist.
    if [ "$is_lr" != 1 ] || [ ! -f lr_density.ref ] || [ -f chg.cube.ref ]; then
      record_compare_result "$props_result_file" "chg.cube_pass" "chg.cube.ref" "OUT.autotest/chg.cube" 6
    fi
  fi

  #---------------------------------------
  # SCAN exchange-correlation information
  #echo $has_scan
  #---------------------------------------
  if ! test -z "$has_scan" && [ $has_scan == "scan" ] &&
    ! test -z "$out_chg" && [ $out_chg == 1 ]; then
    record_compare_result "$props_result_file" "tau.cube_pass" \
      "tau.cube.ref" "OUT.autotest/tau.cube" 8
  fi

  #---------------------------------------
  # local density of states
  # echo $has_ldos
  #---------------------------------------
  if ! test -z "$has_ldos" && [ $has_ldos == 1 ]; then
    stm_bias=$(get_input_key_value "stm_bias" "OUT.autotest/INPUT.info")
    record_compare_result "$props_result_file" "ldos.cube_pass" \
      "ldos.cube.ref" "OUT.autotest/ldos_${stm_bias}ev.cube" 8
  fi

  #---------------------------------------
  # wave functions in real space
  # echo "$has_wfc_r" ## test out_wfc_r > 0
  #---------------------------------------
  if ! test -z "$has_wfc_r" && [ $has_wfc_r == 1 ]; then
    if [[ ! -f OUT.autotest/running_scf.log ]]; then
      echo "Can't find file OUT.autotest/running_scf.log"
      exit 1
    fi
    nband=$(grep NBANDS OUT.autotest/running_scf.log | awk '{print $3}')
    allgrid=$(grep "fft grid for wave functions" OUT.autotest/running_scf.log | awk -F "[=,\\\[\\\]]" '{print $3*$4*$5}')
    for ((band = 0; band < $nband; band++)); do
      if [[ -f "OUT.autotest/wfc_realspace/wfc_realspace_0_$band" ]]; then
        variance_wfc_r=$(sed -n "13,$"p OUT.autotest/wfc_realspace/wfc_realspace_0_$band |
          awk -v all=$allgrid 'BEGIN {sumall=0} {for(i=1;i<=NF;i++) {sumall+=($i-1)*($i-1)}}\
						END {printf"%.5f",(sumall/all)}')
        echo "variance_wfc_r_0_$band $variance_wfc_r" >> $props_result_file
      else
        echo "Can't find file OUT.autotest/wfc_realspace/wfc_realspace_0_$band"
        exit 1
      fi
    done
  fi

  #--------------------------------------------
  # wave functions in plane wave basis
  # echo "$has_wfc_pw" ## test out_wfc_pw > 0
  #--------------------------------------------
  if ! test -z "$has_wfc_pw" && [ $has_wfc_pw == 1 ]; then
    # Mode 2 routes PW wavefunctions into OUT.autotest/PSI/.
    psi_dir="OUT.autotest"
    if [ ! -z "$out_app_flag" ] && [ "$out_app_flag" -eq 2 ]; then
      psi_dir="OUT.autotest/PSI"
    fi
    if [ "$esolver_type" = sdft ]; then
      # SDFT writes one PW text file per band group:
      # wfk{k}[s{spin}][b{band group}]_pw.txt. Keep only names matching the
      # layout selected by the current INPUT, so files left by an earlier run
      # (older naming or another bndpar) cannot leak into result.out.
      bndpar=$(get_input_key_value "bndpar" "INPUT")
      expect_band_group=0
      if [ ! -z "$bndpar" ] && [ "$bndpar" -gt 1 ]; then
        expect_band_group=1
      fi
      wfc_count=0
      for full_path in "$psi_dir"/wf*_pw.txt; do
        [ -f "$full_path" ] || continue
        wfc_name=$(basename "$full_path" .txt)
        if [[ $wfc_name =~ ^wfk[0-9]+(s[1-4])?(b[0-9]+)?(g[0-9]+)?_sto(_ortho)?_pw$ ]]; then
          if [ "$expect_band_group" = 1 ] && [[ ! $wfc_name =~ b[0-9]+ ]]; then
            continue
          fi
          if [ "$expect_band_group" = 0 ] && [[ $wfc_name =~ b[0-9]+ ]]; then
            continue
          fi
        elif [[ ! $wfc_name =~ ^wfk[0-9]+(s[1-4])?(g[0-9]+)?_pw$ ]]; then
          # KS orbitals keep the plain KSDFT name (no band-group block).
          continue
        fi
        wfc_properties=$(python3 "$PROPS_TOOLS_DIR/collect_wfc_props.py" "$full_path") || exit 1
        printf '%s\n' "$wfc_properties" | awk -v prefix="$wfc_name" '{print prefix "_" $0}' >> "$props_result_file"
        wfc_count=$((wfc_count + 1))
      done
      if [ "$wfc_count" -eq 0 ]; then
        echo "Can't find any $psi_dir/wf*_pw.txt matching the bndpar layout in INPUT"
        exit 1
      fi
    else
    # according to nspin value
    if [ "$nspin" -eq 1 ]; then
      filename="wfk1_pw.txt"
    elif [ "$nspin" -eq 2 ]; then
      filename="wfk1s1_pw.txt"
    else
      # other nspin cases
      echo "Unsupported nspin value: $nspin"
      exit 1
    fi

    full_path="$psi_dir/$filename"

    if [[ ! -f "$full_path" ]]; then
      echo "Can't find file $full_path"
      exit 1
    fi
    python3 "$PROPS_TOOLS_DIR/collect_wfc_props.py" "$full_path" >> "$props_result_file" || exit 1
    fi
  fi

  #--------------------------------------------
  # wave functions in LCAO basis
  # echo "$has_lowf" # test out_wfc_lcao > 0
  #--------------------------------------------
  if ! test -z "$has_lowf" && [ "$has_lowf" == 1 ]; then
    wfc_prep_ok=1
    if ! test -z "$gamma_only" && [ $gamma_only == 1 ]; then
      wfc_cal=OUT.autotest/wf_nao.txt
      wfc_ref=wf_nao.txt.ref
    else # multi-k point case
      if ! test -z "$out_app_flag" && [ $out_app_flag == 0 ]; then
        # mode 0 overwrites one fixed file at every write, so the file holds
        # the last written step; the reference below records that step (3).
        wfc_name=wfk1_nao
        input_file=wfk1_nao
        wfc_ref_name=wfk1g3_nao
      else
        wfc_name=wfk2_nao
        input_file=wfk2_nao
        wfc_ref_name=wfk2_nao
      fi
      if [[ ! -f "OUT.autotest/$input_file.txt" ]]; then
        echo "Can't find file OUT.autotest/$input_file.txt"
        exit 1
      fi
      awk 'BEGIN {flag=999}
    {
      if($2 == "(band)") {flag=2;print $0}
      else if(flag>0) {flag-=1;print $0}
      else if(flag==0)
      {
        for(i=1;i<=NF/2;i++)
        {printf "%.10e ",sqrt( $(2*i)*$(2*i)+$(2*i-1)*$(2*i-1) )};
        printf "\n"
      }
      else {print $0}
    }' OUT.autotest/"$input_file".txt > OUT.autotest/"$wfc_name"_mod.txt
      if [ $? -ne 0 ]; then
        echo "Error: failed to preprocess OUT.autotest/$input_file.txt"
        wfc_prep_ok=0
      fi
      wfc_cal=OUT.autotest/"$wfc_name"_mod.txt
      wfc_ref="$wfc_ref_name"_mod.txt.ref
    fi

    # wfc text output carries a provenance header ("# ABACUS version:",
    # "# Written at ...", "# IONIC STEP ...") since v3.11; the multi-k awk
    # pass also forwards those comment lines into the *_mod.txt file.
    # Strip comment lines from both sides so the (run-dependent) header and
    # its timestamp never affect the comparison.
    # A missing source file makes sed leave a truncated temporary file, and
    # CompareFile.py would then compare a nonempty reference against nothing.
    # Detect that preprocessing failure here instead of trusting the
    # downstream comparison.
    if [ "$wfc_prep_ok" -ne 1 ]; then
      wfc_pass=1
    elif ! test -z "$gamma_only" && [ "$gamma_only" == 1 ]; then
      # Gamma-only output keeps the raw band coefficients. Their phase and,
      # for degenerate bands, the mixing inside a degenerate group depend on
      # the eigensolver and on the MPI process grid, so the same physical
      # state yields different coefficients on CPU/GPU and for different rank
      # counts. Compare rotation-invariant quantities instead: band energies,
      # occupations and the projector of every degenerate group.
      if python3 "$COMPARE_WFC_NAO_SCRIPT" "$wfc_ref" "$wfc_cal" 8; then
        wfc_pass=0
      else
        wfc_pass=$?
      fi
    else
      # Multi-k output is reduced to magnitudes above (the phase is dropped on
      # purpose) and the *_mod.txt.ref references use that layout, so the
      # element-wise comparison is kept for this branch.
      local wfc_cal_nohdr
      local wfc_ref_nohdr
      wfc_cal_nohdr=$(mktemp)
      wfc_ref_nohdr=$(mktemp)
      if ! sed '/^[[:space:]]*#/d' "$wfc_cal" > "$wfc_cal_nohdr" ||
        ! sed '/^[[:space:]]*#/d' "$wfc_ref" > "$wfc_ref_nohdr"; then
        echo "Error: failed to strip comment lines from $wfc_cal or $wfc_ref"
        wfc_pass=1
      else
        if python3 "$COMPARE_SCRIPT" "$wfc_cal_nohdr" "$wfc_ref_nohdr" 8 -abs 1; then
          wfc_pass=0
        else
          wfc_pass=$?
        fi
      fi
      rm -f "$wfc_cal_nohdr" "$wfc_ref_nohdr"
    fi
    record_compare_status "$props_result_file" "Compare_wfc_lcao_pass" "$wfc_pass"
  fi

}

run_cube_tail_props() {

  #--------------------------------------------
  # mulliken charge
  #--------------------------------------------
  if ! test -z "$out_mul" && [ $out_mul == 1 ]; then
    record_compare_result "$props_result_file" "Compare_mulliken_pass" \
      "mulliken.txt.ref" "OUT.autotest/mulliken.txt" 3
  fi

  #--------------------------------------------
  # Process .cube files for:
  # 1. get_wf/get_pchg calculation tag (LCAO)
  # 2. out_wfc_norm/out_wfc_re_im/out_pchg (PW)
  #--------------------------------------------
  shopt -s nullglob
  local pchg_tol=1e-6
  if [ -f threshold ]; then
    local configured_tol
    configured_tol=$(get_input_key_value pchg_threshold threshold)
    if [ -n "$configured_tol" ]; then
      pchg_tol=$configured_tol
    fi
  fi
  for pchg_ref in pchgi*.cube.ref; do
    pchg_cube=${pchg_ref%.ref}
    pchg_key=$(sanitize_result_key "${pchg_cube}_compare")
    if [ ! -f "OUT.autotest/$pchg_cube" ]; then
      echo "$pchg_key 1" >> "$props_result_file"
      continue
    fi
    python3 "$COMPARE_SCRIPT" "$pchg_ref" "OUT.autotest/$pchg_cube" -tol "$pchg_tol"
    echo "$pchg_key $?" >> "$props_result_file"
  done
  shopt -u nullglob

  need_process_cube=false
  # Check if this is a LCAO calculation with get_wf/get_pchg
  if [ $calculation == "get_wf" ] || [ $calculation == "get_pchg" ]; then
    need_process_cube=true
  fi
  # Check if this is a PW calculation with out_wfc_norm/out_wfc_re_im
  out_wfc_norm=$(get_input_key_value "out_wfc_norm" "INPUT")
  out_wfc_re_im=$(get_input_key_value "out_wfc_re_im" "INPUT")
  out_pchg=$(get_input_key_value "out_pchg" "INPUT")
  if [ -n "$out_wfc_norm" ] || [ -n "$out_wfc_re_im" ] || [ -n "$out_pchg" ]; then
    need_process_cube=true
  fi
  # Process .cube files if needed
  if [ "$need_process_cube" = true ]; then
    cubefiles=$(ls OUT.autotest/ | grep -E '.cube$')
    wavefunction_re_files=()

    if [ -z "$cubefiles" ]; then
      echo "Error: No .cube files found in OUT.autotest/"
      exit 1
    else
      for cube in $cubefiles; do
        if [[ "$cube" =~ ^wfi[0-9]+k[0-9]+(s[0-9]+)?_re[.]cube$ ]]; then
          wavefunction_re_files+=("$cube")
          continue
        fi
        if [[ "$cube" =~ ^wfi[0-9]+k[0-9]+(s[0-9]+)?_im[.]cube$ ]]; then
          continue
        fi
        total_chg=$(python3 "$CUBE_TOOL" integrate "OUT.autotest/$cube")
        echo "$cube $total_chg" >> $props_result_file
      done
    fi

    for cube in "${wavefunction_re_files[@]}"; do
      if [[ "$cube" =~ ^wfi([0-9]+)k([0-9]+)(s([0-9]+))?_re[.]cube$ ]]; then
        band=${BASH_REMATCH[1]}
        kpoint=${BASH_REMATCH[2]}
        spin=${BASH_REMATCH[4]:-1}
        state_prefix=${cube%_re.cube}
        fingerprint_args=(
          "OUT.autotest/$cube"
          "OUT.autotest/${state_prefix}_im.cube"
        )
        if [ "$nspin" = "4" ]; then
          if [ "$spin" != "1" ]; then
            continue
          fi
          lower_prefix="wfi${band}k${kpoint}s2"
          fingerprint_args+=(
            "OUT.autotest/${lower_prefix}_re.cube"
            "OUT.autotest/${lower_prefix}_im.cube"
          )
          result_prefix="wfi${band}k${kpoint}_spinor_wfc_fp"
        else
          result_prefix="${state_prefix}_wfc_fp"
        fi

        if fingerprint=$(python3 "$CUBE_TOOL" fingerprint-wfc "${fingerprint_args[@]}"); then
          while read -r metric value; do
            echo "${result_prefix}_${metric} $value" >> "$props_result_file"
          done <<< "$fingerprint"
        else
          echo "Error: Failed to generate wavefunction fingerprint for $state_prefix"
          exit 1
        fi
      fi
    done
  fi

  # Check the pointwise Pauli identities when all PW nspin=4 spinor outputs are available.
  nspin=$(get_input_key_value "nspin" "INPUT")
  if_separate_k=$(get_input_key_value "if_separate_k" "INPUT")
  if [ "$nspin" = "4" ] && { [ "$if_separate_k" = "1" ] || [ "$if_separate_k" = "true" ]; } &&
    [ -n "$out_wfc_norm" ] && [ -n "$out_wfc_re_im" ] && [ -n "$out_pchg" ]; then
    run_and_record_status "$props_result_file" "pw_spinor_cube_identity" \
      python3 "$CUBE_TOOL" check-spinor OUT.autotest
  fi

}

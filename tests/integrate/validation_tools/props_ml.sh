#!/bin/bash

# Machine-learning / advanced-method property collectors.
#
# Sourced by catch_properties.sh after props_common.sh; relies on the global
# switch variables set by props_init() and appends result lines to
# $props_result_file.
#
# Hooks (called by the entry point at the matching positions):
#   run_ml_descriptor_props() - MLKEDF .npy descriptor means
#   run_ml_rpa_props()        - RPA total energy and librpa output compare
#   run_ml_lr_props()         - linear-response excitation energies
#   run_ml_rdmft_props()      - RDMFT energy-term extraction

run_ml_descriptor_props() {

  #--------------------------------------------
  # ML gene data descriptors (.npy)
  #--------------------------------------------
  descriptor_dir="OUT.autotest/MLKEDF_Descriptors"
  if [ -d "$descriptor_dir" ]; then
    python3 $COLLECT_NPY_MEANS "$descriptor_dir" >> "$props_result_file"
  fi

}

run_ml_rpa_props() {

  #--------------------------------------------
  # random phase approximation
  #--------------------------------------------
  if ! test -z "$run_rpa" && [ $run_rpa == 1 ]; then
    Etot_without_rpa=$(grep Etot_without_rpa log.txt | awk 'BEGIN{FS=":"} {print $2}')
    echo "Etot_without_rpa $Etot_without_rpa" >> $props_result_file
    rpa_outdir=$(get_input_key_value "rpa_outdir" "INPUT")
    if [ -z "$rpa_outdir" ]; then
      rpa_outdir="OUT.autotest/librpa"
    fi
    rpa_outdir=${rpa_outdir%/}
    # Every "ref<name>" file of the case is compared with "<name>" in the
    # RPA output directory. Text references use the numeric comparison; the
    # reader-v1 binary files keep their format and are compared value by
    # value, because their last bits depend on the compiler and the number
    # of MPI ranks.
    shopt -s nullglob
    rpa_ref_files=(ref*)
    if [ ${#rpa_ref_files[@]} -gt 0 ]; then
      IFS=$'\n' rpa_ref_files=($(printf '%s\n' "${rpa_ref_files[@]}" | LC_ALL=C sort))
      unset IFS
      for onref in "${rpa_ref_files[@]}"; do
        oncal_name=${onref#ref}
        oncal="$rpa_outdir/$oncal_name"
        # KPT.info is written to OUT.* rather than to the RPA directory.
        if [ ! -f "$oncal" ] && [ -f "OUT.autotest/$oncal_name" ]; then
          oncal="OUT.autotest/$oncal_name"
        fi
        compare_key="CompareRPA_$(sanitize_result_key "$oncal_name")_pass"
        if grep -qI -m 1 . "$onref" 2>/dev/null; then
          # Occupations of nearly degenerate bands vary between runs below 1e-6.
          record_compare_result "$props_result_file" "$compare_key" "$onref" "$oncal" 6 1
        else
          run_and_record_status "$props_result_file" "$compare_key" \
            python3 "$COMPARE_LIBRPA_BINARY" "$onref" "$oncal"
        fi
      done
    fi
    # Independent dense Coulomb matrices are assembled from the rank shards,
    # so the check does not depend on the number of MPI ranks. The helper also
    # requires every upper-triangular atom pair to appear exactly once.
    coulomb_refs=(coulomb_iq*.dat.ref)
    if [ ${#coulomb_refs[@]} -gt 0 ]; then
      run_and_record_status "$props_result_file" "CompareRPA_coulomb_matrices_pass" \
        python3 "$CHECK_LIBRPA_COULOMB" "$rpa_outdir" "${coulomb_refs[@]}"
    fi
    shopt -u nullglob
  fi

}

run_ml_lr_props() {

  #--------------------------------------------
  # Linear response function
  #--------------------------------------------
  if [ $is_lr == 1 ]; then
    shopt -s nullglob
    lr_files=(OUT.autotest/trans_analysis_*_tda.dat)
    if grep -q '^ LR excitation energies:' "$running_path"; then
      # abs_gauge=none retains an energy-only report; ignore stale optical files.
      awk '/^ LR excitation energies:/{p=1; next} /End LR excitation energies/{p=0} p && /^[[:space:]]*[0-9]+[[:space:]]/{printf "excitationenergyref%d %.6f\n", ++n, $2}' "$running_path" >> "$props_result_file"
    elif [ ${#lr_files[@]} -gt 0 ]; then
      cat "${lr_files[@]}" | awk '/Excitation Energy/{p=1; next} p && /^[[:space:]]*[0-9]+[[:space:]]/{printf "excitationenergyref%d %.6f\n", ++n, $2} /Occupied orbital/{p=0}' >> $props_result_file
    fi
    if [ -f absorption.txt.ref ]; then
      record_compare_result "$props_result_file" CompareLRAbsorption_pass \
        absorption.txt.ref OUT.autotest/absorption.txt 6 0 1 "" -col-tol 3 1e-8 1e-4
    fi
    shopt -u nullglob
  fi

}

run_ml_rdmft_props() {

  #--------------------------------------------
  # Check RDMFT method
  #--------------------------------------------
  if ! test -z "$rdmft" && [[ $rdmft == 1 ]]; then
    echo "" >> $props_result_file
    echo "The following energy units are in Rydberg:" >> $props_result_file

    E_TV_RDMFT=$(grep "E_TV_RDMFT" "$running_path" | tail -1 | awk '{print $2}')
    echo "E_TV_RDMFT_ref $E_TV_RDMFT" >> $props_result_file

    E_hartree_RDMFT=$(grep "E_hartree_RDMFT" "$running_path" | tail -1 | awk '{print $2}')
    echo "E_hartree_RDMFT_ref $E_hartree_RDMFT" >> $props_result_file

    Exc_cwp22_RDMFT=$(grep "Exc_cwp22_RDMFT" "$running_path" | tail -1 | awk '{print $2}')
    echo "Exc_cwp22_RDMFT_ref $Exc_cwp22_RDMFT" >> $props_result_file

    E_Ewald=$(grep "E_Ewald" "$running_path" | tail -1 | awk '{print $2}')
    echo "E_Ewald_ref $E_Ewald" >> $props_result_file

    E_entropy=$(grep "E_entropy(-TS)" "$running_path" | tail -1 | awk '{print $2}')
    echo "E_entropy_ref $E_entropy" >> $props_result_file

    E_descf=$(grep "E_descf" "$running_path" | tail -1 | awk '{print $2}')
    echo "E_descf_ref $E_descf" >> $props_result_file

    Etotal_RDMFT=$(grep "Etotal_RDMFT" "$running_path" | tail -1 | awk '{print $2}')
    echo "Etotal_RDMFT_ref $Etotal_RDMFT" >> $props_result_file

    Exc_ksdft=$(grep "Exc_ksdft" "$running_path" | tail -1 | awk '{print $2}')
    echo "Exc_ksdft_ref $Exc_ksdft" >> $props_result_file

    E_exx_ksdft=$(grep "E_exx_ksdft" "$running_path" | tail -1 | awk '{print $2}')
    echo "E_exx_ksdft_ref $E_exx_ksdft" >> $props_result_file

    echo "" >> $props_result_file
  fi

}

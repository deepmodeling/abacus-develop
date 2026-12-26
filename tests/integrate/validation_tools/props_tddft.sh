#!/bin/bash

# Real-time TDDFT property collectors.
#
# Sourced by catch_properties.sh after props_common.sh; relies on the global
# switch variables set by props_init() and appends result lines to
# $props_result_file.

run_tddft_props() {

  # A later SCF iteration can mask an incorrect initial density.
  if [ -f result.ref ] && grep -q '^td_initial_energy ' result.ref; then
    awk '$1 == "E_KohnSham" && NF >= 3 { print "td_initial_energy", $3; found=1; exit }
         END { if (!found) exit 1 }' "$running_path" >> "$props_result_file"
  fi

  #--------------------------------------------
  # Check spin observables in rt-TDDFT
  #--------------------------------------------
  local mag_tol=1e-8
  if [ -f threshold ]; then
    local mag_tol_input
    mag_tol_input=$(get_input_key_value mag_threshold threshold)
    mag_tol=${mag_tol_input:-$mag_tol}
  fi

  for spin_file in mag_tot.txt mag_atom.txt torque_tot.txt torque_atom.txt spincur_tot.txt; do
    if [ -f "$spin_file.ref" ]; then
      local spin_tol=1e-8
      if [[ "$spin_file" == mag_* ]]; then
        spin_tol=$mag_tol
      fi
      spin_key=$(sanitize_result_key "$spin_file")
      record_compare_result "$props_result_file" "Compare${spin_key}_pass" "$spin_file.ref" "OUT.autotest/$spin_file" 8 0 1 "$spin_tol"
    fi
  done

  #--------------------------------------------
  # Check currents in rt-TDDFT
  #--------------------------------------------
  if ! test -z "$out_current" && [ $out_current ]; then
    current1ref=current_tot.txt.ref
    current1cal=OUT.autotest/current_tot.txt
    if [ "$out_current" == 2 ]; then
      current1cal=OUT.autotest/current_tot_comm.txt
    fi
    local current_tol=1e-10
    if [ -f threshold ]; then
      local configured_tol
      configured_tol=$(get_input_key_value current_threshold threshold)
      if [ -n "$configured_tol" ]; then
        current_tol=$configured_tol
      fi
    fi
    local current_status=1
    if [ -f "$current1ref" ] && [ -f "$current1cal" ]; then
      local reference_rows
      local current_rows
      reference_rows=$(awk 'NF { count++ } END { print count+0 }' "$current1ref")
      current_rows=$(awk 'NF { count++ } END { print count+0 }' "$current1cal")
      if [ "$reference_rows" -gt 0 ] && [ "$current_rows" -ge "$reference_rows" ]; then
        if python3 "$COMPARE_SCRIPT" "$current1ref" "$current1cal" -tol "$current_tol"; then
          current_status=0
        else
          current_status=$?
        fi
      fi
    fi
    record_compare_status "$props_result_file" "CompareCurrent_pass" "$current_status"
  fi

  #--------------------------------------------
  # Check accepted Ehrenfest energies and
  # ionic currents when references are provided.
  #--------------------------------------------
  local td_file td_key td_tol td_tol_key
  for td_file in td_energy.txt current_ion.txt current_eion.txt; do
    if [ -f "$td_file.ref" ]; then
      td_tol=1e-10
      td_tol_key=current_threshold
      if [ "$td_file" == td_energy.txt ]; then
        td_tol=1e-8
        td_tol_key=td_energy_threshold
      fi
      if [ -f threshold ]; then
        local td_configured_tol
        td_configured_tol=$(get_input_key_value "$td_tol_key" threshold)
        td_tol=${td_configured_tol:-$td_tol}
      fi
      td_key=$(sanitize_result_key "$td_file")
      record_compare_result "$props_result_file" "Compare${td_key}_pass" "$td_file.ref" "OUT.autotest/$td_file" 8 0 1 "$td_tol"
    fi
  done
  if [ -f result.ref ] && grep -q '^TDRetry_pass ' result.ref; then
    local retry_status=1
    if grep -q 'TD retry: SCF not converged; splitting' log.txt; then
      retry_status=0
    fi
    record_compare_status "$props_result_file" TDRetry_pass "$retry_status"
  fi

  #--------------------------------------------
  # Check electric fields in rt-TDDFT
  #--------------------------------------------
  if ! test -z "$out_efield" && [ "$out_efield" == 1 ]; then
    efield_refs=([de]field_*.txt.ref)
    if [ ! -e "${efield_refs[0]}" ]; then
      record_compare_status "$props_result_file" "CompareEfieldReference_pass" 1
    else
      for efield_ref in "${efield_refs[@]}"; do
        efield_name=${efield_ref%.ref}
        efield_key=$(sanitize_result_key "$efield_name")
        record_compare_result "$props_result_file" "Compare${efield_key}_pass" "$efield_ref" "OUT.autotest/$efield_name" 8
      done
    fi
  fi

  #--------------------------------------------
  # Check vector potential in rt-TDDFT
  #--------------------------------------------
  if ! test -z "$out_vecpot" && [ "$out_vecpot" == 1 ]; then
    record_compare_result "$props_result_file" "CompareVectorPot_pass" "vector_pot.txt.ref" "OUT.autotest/vector_pot.txt" 8
  fi

}

#!/bin/bash

# Property collectors for the PW DFPT esolver (esolver_type dfpt).
#
# The frequency blocks are printed to stdout by DFPT_PW (captured in the
# test's log file): one "DFPT phonon frequencies at q #<i>" block per q
# point and, at Gamma, a "DFPT LO-TO corrected frequencies" block along
# the q->0 direction. Each block lists "<mode j> : <freq> cm^-1" lines.
# Both blocks are collected so result.ref pins the analytic (TO) and the
# direction-dependent (LO) spectrum separately.
#
# Keys emitted:
#   dfpt_freq_q<i>_m<j>      plain (analytic) frequency of q point i, mode j
#   dfpt_loto_q<i>_m<j>      LO-TO corrected frequency (Gamma only)
#
# Completeness guard: the collection fails (returns 1) when the log is
# missing, contains no analytic frequency block, any block's mode set
# does not start at mode 0 and form a dense 0..N sequence, any freq
# block's total does not equal 3*natom (read from the ELEMENT NATOM
# table in the same log), or a block header is followed by no mode rows
# at all. These checks apply on first-time reference generation as well
# as comparison runs.

run_dfpt_props() {
  if [ -z "$esolver_type" ] || [ "$esolver_type" != "dfpt" ]; then
    return
  fi
  local dfpt_log="${1:-log.txt}"
  if [ ! -f "$dfpt_log" ]; then
    echo "ERROR: run_dfpt_props: $dfpt_log not found, DFPT frequencies not collected" >&2
    return 1
  fi
  # derive the expected 3*natom mode count from the ELEMENT NATOM table
  # in the same log (printed once during initialization; the same log is
  # already being parsed for frequencies, so this is more robust than
  # reading the STRU file from the test directory). Table rows look like
  # "Si      2" (label + integer count); any other line — separator,
  # blank, or garbage — ends the table.
  local natom=0
  natom=$(awk '
    /ELEMENT NATOM/{found=1; next}
    found {
      if ($0 !~ /^[ ]*[A-Za-z][A-Za-z0-9_]*[ ]+[0-9]+[ ]*$/) exit
      natom += $2 + 0
    }
    END{print natom+0}
  ' "$dfpt_log" 2> /dev/null)
  local expected_total=$((natom * 3))
  # emit one "key value" line per frequency; awk rewrites the block header
  # into the key prefix and drops everything else. Mode 0 must open every
  # block; indices are checked for dense 0..N; every freq block must end
  # at exactly expected_total (3*natom); empty freq and LO-TO blocks fail.
  if ! awk -v expected_total="$expected_total" '
    function fail(msg) { printf "ERROR: run_dfpt_props: %s\n", msg > "/dev/stderr"; bad = 1; exit 1 }
    function close_block() {
      if (seq == "") return  # no previous block to close
      if (nextmode[seq] == 0) {
        fail(block_type[seq] " block " seq " has no mode rows")
      }
      if (expected_total > 0 && nextmode[seq] != expected_total) {
        fail(block_type[seq] " block " seq " has " nextmode[seq] " modes; expected " expected_total " (3*natom from log)")
      }
      if (expected_total == 0 && expected_modes > 0 && nextmode[seq] != expected_modes) {
        fail(block_type[seq] " block " seq " has " nextmode[seq] " modes; expected " expected_modes " (from first block)")
      }
      if (expected_modes == 0) expected_modes = nextmode[seq]
    }
    /^ *DFPT phonon frequencies at q #/ {
      close_block()
      match($0, /q #[0-9]+/); qi = substr($0, RSTART + 3, RLENGTH - 3);
      block = "freq"; block_qi = qi; seq = "freq:" qi; nextmode[seq] = 0; block_type[seq] = "freq"; next
    }
    /^ *DFPT LO-TO corrected frequencies at q #/ {
      close_block()
      match($0, /q #[0-9]+/); qi = substr($0, RSTART + 3, RLENGTH - 3);
      block = "loto"; block_qi = qi; seq = "loto:" qi; nextmode[seq] = 0; block_type[seq] = "loto"; next
    }
    /^ *mode +[0-9]+ :/ {
      if (block == "") next
      mi = $2
      if (mi != nextmode[seq]) {
        fail("mode " mi " out of sequence in " seq " (expected " nextmode[seq] "): missing or dropped rows")
      }
      nextmode[seq] = mi + 1
      val = $4
      # reject empty or nonnumeric frequency tokens (format drift)
      if (val !~ /^-?[0-9]+\.?[0-9]*([eE][-+]?[0-9]+)?$/) {
        fail("nonnumeric frequency token [" val "] in " seq " mode " mi)
      }
      printf "dfpt_%s_q%s_m%s %s\n", block, block_qi, mi, val
      next
    }
    { if ($0 !~ /^ *mode/ && block != "" && $0 ~ /[^ ]/) block = "" }
    END {
      if (!bad) {
        close_block()
        if (NR == 0) fail("empty log")
        if (expected_modes == 0) fail("no complete frequency block found")
      }
    }
  ' "$dfpt_log" >> "$props_result_file"; then
    echo "ERROR: run_dfpt_props: incomplete phonon frequency spectrum in $dfpt_log (truncated output or format drift); failing the collection" >&2
    return 1
  fi
  # zero-key guard
  if ! grep -q "^dfpt_freq_" "$props_result_file"; then
    echo "ERROR: run_dfpt_props: no complete phonon frequency block found in $dfpt_log (truncated output or format drift); failing the collection" >&2
    return 1
  fi
  # cross-reference guard (comparison mode only; first-time generation
  # relies on the log-derived 3*natom check above)
  local ref_file="result.ref"
  if [ -f "$ref_file" ] && grep -q "^dfpt_freq_" "$ref_file"; then
    local missing
    missing=$(comm -23 <(grep -o "^dfpt_[a-z]*_q[0-9]*_m[0-9]*" "$ref_file" | sort -u) \
      <(grep -o "^dfpt_[a-z]*_q[0-9]*_m[0-9]*" "$props_result_file" | sort -u))
    if [ -n "$missing" ]; then
      echo "ERROR: run_dfpt_props: collected spectrum is incomplete; missing keys (present in result.ref): $missing" >&2
      return 1
    fi
  fi

  # Matrix references opt a case into full component checks. Expected keys
  # also opt in, so a deleted reference cannot silently disable a check.
  if compgen -G 'dfpt_*.q*.ref' >/dev/null ||
    { [ -f result.ref ] && grep -q '^CompareDFPT' result.ref; }; then
    if ! python3 - "$dfpt_log" "$props_result_file" <<'PY'
import math
import os
from pathlib import Path
import re
import sys

try:
    log = Path(sys.argv[1]).read_text()
    properties = Path(sys.argv[2]).read_text()
    qindices = sorted(set(int(q) for q in re.findall(r'^dfpt_freq_q(\d+)_m', properties, re.M)))
    expected = Path('result.ref').read_text() if Path('result.ref').exists() else ''
    required = set(int(q) for q in re.findall(r'^CompareDFPT\w+_q(\d+)_pass', expected, re.M))
    for reference in Path('.').glob('dfpt_*.q*.ref'):
        match = re.fullmatch(r'dfpt_(geometry|force_constants|dielectric|born)\.q(\d+)\.ref', reference.name)
        if match is None:
            raise ValueError('unrecognized DFPT reference: ' + reference.name)
        required.add(int(match[2]))
    if required != set(qindices):
        raise ValueError('reference and frequency q sets differ')
    warning = Path('OUT.autotest/warning.log')
    if not warning.is_file():
        raise ValueError('missing current warning.log')
    failures = (r'NOT\s+converged|did not converge|WARNING_QUIT|not insulating|write error|'
                r'convergence has NOT been achieved|DFPT response failure:|Unverified DFPT response')
    if re.search(failures, log + '\n' + warning.read_text(), re.I):
        raise ValueError('unconverged calculation cannot provide matrix references')
    written = {os.path.abspath(path) for path in re.findall(r'DFPT_Write_Dyn: wrote (\S+)', log)}
    parameters = {}
    for line in Path('INPUT').read_text().splitlines():
        fields = line.split('#', 1)[0].split()
        if len(fields) >= 2:
            parameters[fields[0].lower()] = fields[1].lower()
    polar_requested = parameters.get('dfpt_compute_q0') in ('true', '1', 't')
    loto_requested = parameters.get('dfpt_loto') in ('true', '1', 't')
    # A symmetry-reduced regression must still exercise partner completion.
    running = Path('OUT.autotest/running_scf.log').read_text()
    if '#SCF IS CONVERGED#' not in running:
        raise ValueError('missing ground-state convergence record')
    if re.search(r'^nksibzref ', expected, re.M) or parameters.get('symmetry') == '1':
        full = re.search(r'nkstot\s*=\s*(\d+)', running)
        ibz = re.search(r'Number of irreducible k-points\s*=\s*(\d+)', running)
        if not full or not ibz or not 0 < int(ibz[1]) < int(full[1]):
            raise ValueError('missing k-point reduction')
        if 'DFPT displacement orbit iter=' not in log or (polar_requested and 'DFPT efield orbit iter=' not in log):
            raise ValueError('missing coupled Gamma response')

    def numbers(line, count):
        fields = line.split()
        values = [float(field) for field in fields]
        if len(values) != count or not all(math.isfinite(value) for value in values):
            raise ValueError('malformed or nonfinite numeric row: ' + line)
        return values

    def row(*values):
        return ' '.join(format(value, '.16e') if isinstance(value, float) else str(value)
                        for value in values) + '\n'

    for iq in qindices:
        path = Path('OUT.autotest') / ('dyn.q' + str(iq))
        if path.is_symlink() or not path.is_file() or os.path.abspath(path) not in written:
            raise ValueError('missing current write record for ' + str(path))
        lines = [line.strip() for line in path.read_text().splitlines() if line.strip()]
        if len(lines) < 8 or lines[0] != 'Dynamical matrix file' or not lines[1].startswith('ABACUS DFPT output'):
            raise ValueError('unrecognized ABACUS dyn header')
        header = numbers(lines[2], 9)
        ntype, nat = int(header[0]), int(header[1])
        if header[0] != ntype or header[1] != nat or min(ntype, nat) < 1 or header[2] != 0 or header[3] <= 0:
            raise ValueError('invalid atom count or cell header')
        modes = len(re.findall(r'^dfpt_freq_q' + str(iq) + r'_m\d+ ', properties, re.M))
        if modes != 3 * nat or lines[3] != 'Basis vectors':
            raise ValueError('dyn and frequency dimensions differ')
        geometry = row('ntype', ntype) + row('nat', nat) + row('alat_bohr', header[3])
        for i in range(3):
            geometry += row('lattice', i + 1, *numbers(lines[4 + i], 3))
        cursor = 7
        for it in range(1, ntype + 1):
            match = re.fullmatch(r"(\d+)\s+'([^']+)'\s+(\S+)", lines[cursor])
            if match is None or int(match[1]) != it:
                raise ValueError('invalid species table')
            mass = numbers(match[3], 1)[0]
            if mass <= 0:
                raise ValueError('invalid species mass')
            geometry += row('species', it, match[2], mass)
            cursor += 1
        for atom in range(1, nat + 1):
            values = numbers(lines[cursor], 5)
            species = int(values[1])
            if values[0] != atom or values[1] != species or not 1 <= species <= ntype:
                raise ValueError('invalid atom order or species index')
            geometry += row('atom', atom, species, *values[2:])
            cursor += 1
        if ' '.join(lines[cursor].split()) != 'Dynamical Matrix in cartesian axes':
            raise ValueError('missing matrix section')
        match = re.fullmatch(r'q\s*=\s*\(([^)]+)\)', lines[cursor + 1])
        if match is None:
            raise ValueError('missing Cartesian q')
        q = numbers(match[1], 3)
        geometry += row('q_2pi_over_alat', *q)
        cursor += 2
        matrix = ''
        for atom in range(1, nat + 1):
            for partner in range(1, nat + 1):
                if lines[cursor].split() != [str(atom), str(partner)]:
                    raise ValueError('missing, repeated or reordered atom block')
                cursor += 1
                for i in range(1, 4):
                    values = numbers(lines[cursor], 6)
                    for j in range(1, 4):
                        matrix += row(atom, i, partner, j, values[2*j-2], values[2*j-1])
                    cursor += 1
        data = {'geometry': geometry, 'force_constants': matrix}
        tensor_reference = any(Path('dfpt_' + kind + '.q' + str(iq) + '.ref').exists()
                               for kind in ('dielectric', 'born'))
        tensor_key = re.search(r'^CompareDFPT(?:Dielectric|Born)_q' + str(iq) + r'_pass', expected, re.M)
        gamma = max(abs(value) for value in q) < 1e-8
        if gamma and loto_requested and 'dfpt_loto_q' + str(iq) + '_m0 ' not in properties:
            raise ValueError('missing requested LO-TO spectrum')
        polar = (polar_requested or loto_requested) and gamma
        if cursor < len(lines) or polar or tensor_reference or tensor_key:
            if cursor >= len(lines) or lines[cursor] != 'Dielectric Tensor:':
                raise ValueError('missing requested dielectric tensor')
            cursor += 1
            dielectric = ''
            for i in range(1, 4):
                for j, value in enumerate(numbers(lines[cursor], 3), 1):
                    dielectric += row(i, j, value)
                cursor += 1
            if lines[cursor] != 'Effective Charges E-U: Z_{alpha}{s,beta}':
                raise ValueError('missing requested Born tensors')
            cursor += 1
            born = ''
            for atom in range(1, nat + 1):
                if re.fullmatch(r'atom\s+#\s+' + str(atom), lines[cursor]) is None:
                    raise ValueError('missing, repeated or reordered Born atom')
                cursor += 1
                for i in range(1, 4):
                    for j, value in enumerate(numbers(lines[cursor], 3), 1):
                        born += row(atom, i, j, value)
                    cursor += 1
            data.update(dielectric=dielectric, born=born)
        if cursor != len(lines):
            raise ValueError('unexpected trailing dyn data')
        for kind, content in data.items():
            if not Path('dfpt_' + kind + '.q' + str(iq) + '.ref').is_file():
                raise ValueError('missing ' + kind + ' reference for q' + str(iq))
        # Complete parsing precedes writes, so partial streams cannot compare.
        for kind, content in data.items():
            (path.parent / ('dfpt_' + kind + '.q' + str(iq) + '.out')).write_text(content)
except (ValueError, OSError, IndexError) as error:
    print('ERROR: DFPT component collection: ' + str(error), file=sys.stderr)
    sys.exit(1)
PY
    then
      return 1
    fi
    local iq kind key ref cal
    for iq in $(sed -n 's/^dfpt_freq_q\([0-9]*\)_m0 .*/\1/p' "$props_result_file"); do
      for kind in geometry force_constants dielectric born; do
        ref="dfpt_${kind}.q${iq}.ref"
        cal="OUT.autotest/dfpt_${kind}.q${iq}.out"
        if [ ! -f "$ref" ]; then
          continue
        fi
        case "$kind" in
          geometry)
            key="CompareDFPTGeometry_q${iq}_pass"
            record_compare_result "$props_result_file" "$key" "$ref" "$cal" 8
            ;;
          force_constants)
            key="CompareDFPTMatrix_q${iq}_pass"
            record_compare_result "$props_result_file" "$key" "$ref" "$cal" 8 0 1 "" \
              -col-tol 5 2e-7 1e-7 -col-tol 6 2e-7 1e-7
            ;;
          dielectric)
            key="CompareDFPTDielectric_q${iq}_pass"
            record_compare_result "$props_result_file" "$key" "$ref" "$cal" 8 0 1 "" \
              -col-tol 3 2e-6 1e-6
            ;;
          born)
            key="CompareDFPTBorn_q${iq}_pass"
            record_compare_result "$props_result_file" "$key" "$ref" "$cal" 8 0 1 "" \
              -col-tol 4 2e-6 1e-6
            ;;
        esac
      done
    done
  fi
}

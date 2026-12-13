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

  # Old frequency-only cases have neither component files nor comparison keys.
  if ! compgen -G 'dfpt_*.q*.ref' >/dev/null &&
    ! { [ -f result.ref ] && grep -q '^CompareDFPT' result.ref; }; then
    return 0
  fi

  # Read the writer's ordered blocks once. CompareFile handles the values,
  # signs, indices and dimensions against the independent full-list tables.
  python3 - "$dfpt_log" "$props_result_file" <<'PY' || return 1
from pathlib import Path
import os
import re
import sys

out = Path('OUT.autotest')
log, props = (Path(arg).read_text() for arg in sys.argv[1:])
ref = Path('result.ref').read_text() if Path('result.ref').exists() else ''
running = (out / 'running_scf.log').read_text()
inputs = dict(re.findall(r'^\s*(\w+)[ \t]+([^#\s]+)', Path('INPUT').read_text().lower(), re.M))
polar = inputs.get('dfpt_compute_q0') in ('true', '1', 't')
loto = inputs.get('dfpt_loto') in ('true', '1', 't')

def require(ok, reason):
    if not ok:
        sys.exit('ERROR: DFPT components: ' + reason)

failures = (r'NOT\s+converged|did not converge|WARNING_QUIT|not insulating|write error|'
            r'convergence has NOT been achieved|DFPT response failure:|Unverified DFPT response')
require('#SCF IS CONVERGED#' in running and
        not re.search(failures, log + '\n' + (out / 'warning.log').read_text(), re.I), 'unconverged run')
if inputs.get('symmetry') == '1' or 'nksibzref ' in ref:
    total = re.search(r'nkstot\s*=\s*(\d+)', running)
    ibz = re.search(r'Number of irreducible k-points\s*=\s*(\d+)', running)
    require(ibz and total and 0 < int(ibz[1]) < int(total[1]), 'missing k-point reduction')
    require('DFPT displacement orbit iter=' in log and
            (not polar or 'DFPT efield orbit iter=' in log), 'missing coupled response')

written = {os.path.abspath(p) for p in re.findall(r'DFPT_Write_Dyn: wrote (\S+)', log)}
qs = set(re.findall(r'^dfpt_freq_q(\d+)_m0 ', props, re.M))
expected = set(re.findall(r'^CompareDFPT\w+_q(\d+)_pass', ref, re.M))
for path in Path('.').glob('dfpt_*.q*.ref'):
    match = re.fullmatch(r'dfpt_(geometry|force_constants|dielectric|born)\.q(\d+)\.ref', path.name)
    require(match, 'unknown reference ' + path.name)
    expected.add(match[2])
require(qs == expected, 'reference and frequency q sets differ')

def read_dyn(iq):
    path = out / f'dyn.q{iq}'
    require(not path.is_symlink() and path.is_file() and os.path.abspath(path) in written,
            'missing current write to ' + str(path))
    lines = iter(' '.join(line.split()) for line in path.read_text().splitlines() if line.strip())

    def take():
        return next(lines, '')

    def expect(label):
        require(take() == label, f'{path}: expected {label}')

    def tensor(indices, width=1):
        for i in range(1, 4):
            values = take().split()
            require(len(values) == 3 * width, f'{path}: malformed tensor row')
            for j in range(3):
                start = width * j
                yield indices.format(i, j + 1) + ' ' + ' '.join(values[start:start + width])

    expect('Dynamical matrix file')
    require(take().startswith('ABACUS DFPT output'), 'unknown dyn format')
    header = take().split()
    require(len(header) == 9 and header[2] == '0' and float(header[3]) > 0
            and all(float(x) == 0 for x in header[4:]), 'expected explicit cell')
    ntype, nat = map(int, header[:2])
    modes = re.findall(fr'^dfpt_freq_q{iq}_m\d+ ', props, re.M)
    require(0 < ntype <= nat and len(modes) == 3 * nat, 'dyn and spectrum dimensions differ')
    geometry = [f'ntype {ntype}', f'nat {nat}', 'alat_bohr ' + header[3]]
    expect('Basis vectors')
    geometry.extend(f'lattice {i} {take()}' for i in range(1, 4))
    geometry.extend('species ' + take().replace("'", '') for _ in range(ntype))
    geometry.extend('atom ' + take() for _ in range(nat))
    expect('Dynamical Matrix in cartesian axes')
    q = re.fullmatch(r'q\s*=\s*\(([^)]+)\)', take())
    require(q and len(q[1].split()) == 3, 'missing Cartesian q')
    geometry.append('q_2pi_over_alat ' + q[1].strip())
    data = {'geometry': geometry, 'force_constants': []}
    atoms = range(1, nat + 1)
    for a in atoms:
        for b in atoms:
            expect(f'{a} {b}')
            data['force_constants'].extend(tensor(f'{a} {{}} {b} {{}}', width=2))

    gamma = max(abs(float(v)) for v in q[1].split()) < 1e-8
    if gamma and loto:
        require(f'dfpt_loto_q{iq}_m0 ' in props, 'missing requested LO-TO spectrum')
    section = take()
    if section or (gamma and (polar or loto)) or re.search(fr'^CompareDFPT(?:Dielectric|Born)_q{iq}_', ref, re.M):
        require(section == 'Dielectric Tensor:', 'missing dielectric tensor')
        data.update(dielectric=list(tensor('{} {}')), born=[])
        expect('Effective Charges E-U: Z_{alpha}{s,beta}')
        for a in atoms:
            expect(f'atom # {a}')
            data['born'].extend(tensor(f'{a} {{}} {{}}'))
        require(not take(), 'unexpected trailing dyn data')
    return data

for iq in sorted(qs):
    tables = read_dyn(iq)
    files = {f'dfpt_{kind}.q{iq}.ref' for kind in tables}
    require(files == {p.name for p in Path('.').glob(f'dfpt_*.q{iq}.ref')}, 'missing or extra component table')
    for kind, rows in tables.items():
        stem = f'dfpt_{kind}.q{iq}'
        # Carry over descriptive comments only. All data come from this run.
        comments = [s for s in Path(stem + '.ref').read_text().splitlines() if s.startswith('#')]
        (out / (stem + '.out')).write_text('\n'.join(comments + rows) + '\n')
PY

  local ref stem key
  local -a options
  for ref in dfpt_*.q*.ref; do
    stem=${ref%.ref}
    options=()
    case "$stem" in
      dfpt_geometry.*) key=Geometry ;;
      dfpt_force_constants.*)
        key=Matrix
        options=(-col-tol 5 2e-7 1e-7 -col-tol 6 2e-7 1e-7)
        ;;
      dfpt_dielectric.*)
        key=Dielectric
        options=(-col-tol 3 2e-6 1e-6)
        ;;
      dfpt_born.*)
        key=Born
        options=(-col-tol 4 2e-6 1e-6)
        ;;
    esac
    record_compare_result "$props_result_file" "CompareDFPT${key}_${stem##*.}_pass" \
      "$ref" "OUT.autotest/$stem.out" 8 0 1 "" "${options[@]}"
  done
}

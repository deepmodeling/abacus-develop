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
  if ! compgen -G 'dfpt_*.q*.ref' >/dev/null && ! grep -qs '^CompareDFPT' result.ref; then
    return 0
  fi

  # Extract the ordered dyn blocks. CompareFile checks the signed components.
  python3 - "$dfpt_log" "$props_result_file" <<'PY' || return 1
from collections import Counter
from pathlib import Path
import re
import sys

out = Path('OUT.autotest')
log, props = (Path(arg).read_text() for arg in sys.argv[1:])
ref = Path('result.ref').read_text() if Path('result.ref').exists() else ''
inputs = dict(re.findall(r'^\s*(\w+)[ \t]+([^#\s]+)', Path('INPUT').read_text().lower(), re.M))
polar = inputs.get('dfpt_compute_q0') in ('true', '1', 't')
loto = inputs.get('dfpt_loto') in ('true', '1', 't')

def require(ok, reason):
    if not ok:
        sys.exit('ERROR: DFPT components: ' + reason)

# Autotest checks the exit code. Match the manifest to this run and its spectrum.
modes = Counter(re.findall(r'^dfpt_freq_q(\d+)_m\d+ ', props, re.M))
run = re.findall(r'^\s*DFPT run_id=(\S+) state=Running$', log, re.M)
require(len(run) == 1, 'missing or ambiguous run ID')
manifest = ['ABACUS DFPT session 1', 'run_id ' + run[0], 'state Complete', f'product_count {len(modes)}']
manifest.extend(f'product dyn.q{q}' for q in sorted(modes, key=int))
status = out / 'dfpt.status'
require(status.is_file() and not status.is_symlink() and status.read_text().splitlines() == manifest,
        'incomplete, stale or unexpected DFPT products')

if inputs.get('symmetry') == '1' or 'nksibzref ' in ref:
    running = (out / 'running_scf.log').read_text()
    total = re.search(r'nkstot\s*=\s*(\d+)', running)
    ibz = re.search(r'Number of irreducible k-points\s*=\s*(\d+)', running)
    require(ibz and total and 0 < int(ibz[1]) < int(total[1]), 'missing k-point reduction')

refs = set(Path('.').glob('dfpt_*.q*.ref'))
require(set(re.findall(r'^CompareDFPT\w+_q(\d+)_pass', ref, re.M)) <= modes.keys(), 'missing q point')

def collect(path, iq, nmodes):
    require(path.is_file() and not path.is_symlink(), f'invalid product {path}')
    lines = (' '.join(s.split()) for s in path.read_text().splitlines() if s.strip())

    def take(label=None):
        line = next(lines, '')
        require(line and (not label or line == label), f'{path}: expected {label or "data row"}')
        return line

    def tensor(indices, width=1):
        for i in range(1, 4):
            row = take().split()
            require(len(row) == 3 * width, f'{path}: malformed tensor row {i}')
            for j in range(3):
                yield indices.format(i, j + 1) + ' ' + ' '.join(row[j * width:(j + 1) * width])

    take('Dynamical matrix file')
    take('ABACUS DFPT output')
    nt, na, cell, alat, *rest = take().split()
    require(cell == '0' and float(alat) > 0 and len(rest) == 5 and not any(map(float, rest)),
            f'{path}: expected explicit cell')
    require(0 < int(nt) <= int(na) and nmodes == 3 * int(na), f'{path}: dyn and spectrum dimensions differ')
    atoms = range(1, int(na) + 1)
    take('Basis vectors')
    geometry = ['ntype ' + nt, 'nat ' + na, 'alat_bohr ' + alat]
    geometry.extend(f'lattice {i} ' + take() for i in range(1, 4))
    geometry.extend('species ' + take().replace("'", '') for _ in range(int(nt)))
    geometry.extend('atom ' + take() for _ in atoms)
    take('Dynamical Matrix in cartesian axes')
    q = re.fullmatch(r'q\s*=\s*\(([^)]+)\)', take())
    require(q and len(q[1].split()) == 3, f'{path}: invalid Cartesian q')
    geometry.append('q_2pi_over_alat ' + q[1].strip())
    data = dict(geometry=geometry, force_constants=[])
    for a in atoms:
        for b in atoms:
            take(f'{a} {b}')
            data['force_constants'].extend(tensor(f'{a} {{}} {b} {{}}', width=2))

    gamma = max(abs(float(v)) for v in q[1].split()) < 1e-8
    require(not (gamma and loto) or f'dfpt_loto_q{iq}_m0 ' in props, f'{path}: missing LO-TO spectrum')
    section = next(lines, '')
    if section or (gamma and (polar or loto)) or re.search(fr'^CompareDFPT(Dielectric|Born)_q{iq}_', ref, re.M):
        require(section == 'Dielectric Tensor:', f'{path}: missing dielectric tensor')
        data.update(dielectric=list(tensor('{} {}')), born=[])
        take('Effective Charges E-U: Z_{alpha}{s,beta}')
        for a in atoms:
            take(f'atom # {a}')
            data['born'].extend(tensor(f'{a} {{}} {{}}'))
        require(not next(lines, ''), f'{path}: unexpected trailing data')

    for kind, rows in data.items():
        table = Path(f'dfpt_{kind}.q{iq}.ref')
        require(table in refs, f'missing {table}')
        refs.remove(table)
        comments = [s for s in table.read_text().splitlines() if s.startswith('#')]
        (out / (table.stem + '.out')).write_text('\n'.join(comments + rows) + '\n')

for iq, count in sorted(modes.items()):
    path = out / f'dyn.q{iq}'
    try:
        collect(path, iq, count)
    except (OSError, ValueError) as error:
        sys.exit(f'{path}: {error}')
require(not refs, f'unexpected references: {sorted(map(str, refs))}')
PY

  local ref stem
  local -a comparison
  for ref in dfpt_*.q*.ref; do
    stem=${ref%.ref}
    case "$stem" in
      dfpt_geometry.*) comparison=(Geometry) ;;
      dfpt_force_constants.*) comparison=(Matrix -col-tol 5 2e-7 1e-7 -col-tol 6 2e-7 1e-7) ;;
      dfpt_dielectric.*) comparison=(Dielectric -col-tol 3 2e-6 1e-6) ;;
      dfpt_born.*) comparison=(Born -col-tol 4 2e-6 1e-6) ;;
    esac
    record_compare_result "$props_result_file" "CompareDFPT${comparison[0]}_${stem##*.}_pass" \
      "$ref" "OUT.autotest/$stem.out" 8 0 1 "" "${comparison[@]:1}"
  done
}

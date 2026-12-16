#!/usr/bin/env bash
# Autotest treats a nonzero ABACUS exit as a failed calculation.
set -eu

fixture=$1
shift
scratch=$(mktemp -d)
trap 'rm -rf "$scratch"' EXIT
cd "$scratch"
ln -s "$fixture"/{KPT,STRU} .
ln -s "$fixture"/../../PP_ORB .
mkdir dmr dmk
ln -s "$fixture"/seed/dmk1_nao.txt dmr/
ln -s "$fixture"/seed/dmrs1_nao.csr dmk/
abacus=("$@")

check_missing_dm() {
  local mode=$1
  local expected=$2
  cat >INPUT <<END
INPUT_PARAMETERS
basis_type       lcao
pseudo_dir       PP_ORB
orbital_dir      PP_ORB
ecutwfc          25
nbands           2
symmetry         0
init_chg         $mode
read_file_dir    $mode/
END
  if "${abacus[@]}" >output 2>&1 || ! grep -Fq "$expected" output; then
    cat output
    exit 1
  fi
}

check_missing_dm dmr 'Error opening file: dmr/dmrs1_nao.csr'
check_missing_dm dmk 'Failed to read DM(k) files in dmk/'

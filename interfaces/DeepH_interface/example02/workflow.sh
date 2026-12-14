#!/bin/bash
# End-to-end workflow for the DeepH interface of ABACUS.
#
#   Step 1: run ABACUS with out_hsr = 4 to produce the compact H(R)/S(R) text
#           CSR files. The CSR files are not committed to the repository, so an
#           ABACUS path is required unless you have produced them already.
#   Step 2: convert the CSR files into the HDF5 files that DeepH
#           consumes (overlap.h5, hamiltonian.h5).
#
# Usage:
#   bash workflow.sh /path/to/abacus # run ABACUS, then convert
#   bash workflow.sh                 # convert existing CSR -> HDF5 (if you
#                                    # already produced the CSR files yourself)
#
# Requires: python3 with numpy and h5py.

set -euo pipefail
cd "$(dirname "${BASH_SOURCE[0]}")"

ABACUS="${1:-}"
HERE="$(pwd)"
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"

# --- Step 1: produce the compact H(R)/S(R) matrices with ABACUS ------------
if [ -n "$ABACUS" ]; then
    echo "==> Step 1: running ABACUS (out_hsr = 4) ..."
    mpirun -np 2 "$ABACUS" > log.txt
    # ABACUS writes the matrices into OUT.<suffix>/; suffix = autotest here.
    cp OUT.autotest/hrs*_comp_nao.csr OUT.autotest/sr_nao.csr "$HERE"/
else
    echo "==> Step 1: skipped (using existing *_comp_nao.csr / sr_nao.csr)"
fi

# --- Step 2: convert CSR -> DeepH HDF5 -------------------------------------
echo "==> Step 2: converting CSR -> DeepH HDF5 ..."
python3 "$SCRIPT_DIR/csr2deeph.py" "$HERE" "$HERE/deeph"

echo "==> Done. DeepH inputs are in: $HERE/deeph"

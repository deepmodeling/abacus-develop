#!/usr/bin/env bash
set -euo pipefail

toolchain="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd -P)"
work="$(mktemp -d)"
trap 'rm -rf -- "$work"' EXIT
mkdir -p "$work/toolchain/"{install,scripts/lib} "$work/"{path,cuda/bin,cuda/include,cuda-mpi/bin,cpu-mpi/bin}
cp "$toolchain/build_abacus_gnu.sh" "$work/toolchain/"
cp "$toolchain/scripts/lib/openmpi_cuda.sh" "$work/toolchain/scripts/lib/"
for mpi in cuda-mpi cpu-mpi; do
  cat >"$work/$mpi/bin/mpi-tool" <<'EOF'
#!/bin/bash
case "${0##*/}:$*" in
  "mpiexec:--version") echo "mpiexec (Open MPI) 5.0.10" ;;
  mpicc:--showme:version | mpicxx:--showme:version | mpifort:--showme:version) echo "Open MPI 5.0.10" ;;
  "ompi_info:--parsable --all") printf 'mca:opal:base:param:opal_built_with_cuda_support:value:%s\n' "$(cat "${0%/*}/cuda-support")" ;;
  *) exit 1 ;;
esac
EOF
  chmod +x "$work/$mpi/bin/mpi-tool"
  for cmd in mpicc mpicxx mpifort mpiexec ompi_info; do ln -s mpi-tool "$work/$mpi/bin/$cmd"; done
done
echo true >"$work/cuda-mpi/bin/cuda-support"
echo false >"$work/cpu-mpi/bin/cuda-support"
ln -s /bin/true "$work/cuda/bin/nvcc"
: >"$work/cuda/include/cuda.h"
printf '#!/bin/bash\nprintf "%%s\\\\n" "$@" >>"$CMAKE_TRACE"\n' >"$work/path/cmake"
chmod +x "$work/path/cmake"
export PATH="$work/path:$PATH" CMAKE_TRACE="$work/cmake.args"
cat >"$work/toolchain/install/setup" <<EOF
export ABACUS_TOOLCHAIN_CUDA_MPI=ON ABACUS_TOOLCHAIN_CUDA_ARCH=70 ABACUS_TOOLCHAIN_CUDA_ROOT=$work/cuda
export MPICC=$work/mpi/bin/mpicc MPICXX=$work/mpi/bin/mpicxx MPIFC=$work/mpi/bin/mpifort MPIRUN=$work/mpi/bin/mpiexec
EOF
run_builder() { (cd "$work/toolchain" && ./build_abacus_gnu.sh -j2); }
ln -s "$work/cuda-mpi" "$work/mpi"
run_builder >"$work/valid.log" 2>&1 || {
  cat "$work/valid.log"
  exit 1
}
mv "$CMAKE_TRACE" "$work/valid.args"
mkdir -p "$work/build_abacus_gnu"
echo preserve >"$work/build_abacus_gnu/sentinel"
ln -sfn "$work/cpu-mpi" "$work/mpi"
if run_builder >"$work/stale.log" 2>&1; then
  printf 'FAIL: builder accepted a stale CUDA-aware MPI setup.\n' >&2
  exit 1
fi
grep -Fq 'Selected Open MPI does not report CUDA support' "$work/stale.log" || {
  cat "$work/stale.log"
  exit 1
}
[[ ! -e "$CMAKE_TRACE" && -f "$work/build_abacus_gnu/sentinel" ]]
grep -Fxq -- '-DUSE_CUDA_MPI=ON' "$work/valid.args"
printf 'Builder rejects stale CUDA-aware MPI setup before CMake or build directory removal.\n'

#!/usr/bin/env bash
set -eo pipefail

TOOLCHAIN_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd -P)"
work="$(mktemp -d)"
trap 'rm -rf -- "$work"' EXIT
toolchain="$work/toolchain"
mpi="$work/openmpi"
cuda="$work/CUDA Toolkit FLAGS"
mkdir -p "$toolchain/"{install,build} "$mpi/"{bin,include,lib64} "$cuda/"{bin,include}
cp "$TOOLCHAIN_DIR/"{toolchain_gnu,install_abacus_toolchain_new,build_abacus_gnu}.sh "$toolchain/"
mkdir -p "$toolchain/scripts/"stage{0..4}
for entry in "$TOOLCHAIN_DIR/scripts/"*; do
  case "${entry##*/}" in
    stage*) continue ;;
  esac
  ln -s "$entry" "$toolchain/scripts/"
done
ln -s "$TOOLCHAIN_DIR/scripts/stage1/install_openmpi.sh" "$toolchain/scripts/stage1/"

assert_contains() {
  if ! grep -Fxq -- "$2" "$1"; then
    cat "$1" >&2
    printf 'FAIL: %s is missing %s\n' "$1" "$2" >&2
    exit 1
  fi
}

assert_rejected() {
  local expected="$1"
  shift
  if "$@" >"$work/rejected.log" 2>&1 || ! grep -Fq -- "$expected" "$work/rejected.log"; then
    cat "$work/rejected.log" >&2
    printf 'FAIL: expected rejection with %s\n' "$expected" >&2
    exit 1
  fi
}

run_installer() (
  cd "$toolchain"
  ./toolchain_gnu.sh --skip-system-checks --with-openmpi=system --enable-cuda-mpi "$@"
)

assert_rejected 'requires --enable-cuda and a numeric --gpu-ver' run_installer --dry-run
assert_rejected 'requires --enable-cuda and a numeric --gpu-ver' run_installer --dry-run --enable-cuda
assert_rejected '--with-ucx requires an absolute UCX prefix' \
  run_installer --dry-run --enable-cuda --gpu-ver=80 --with-ucx="$work/unused-ucx"
assert_rejected 'requires an existing GNU compiler on Linux' \
  run_installer --dry-run --enable-cuda --gpu-ver=80 --with-gcc=install
[[ ! -e "$toolchain/install/setup" ]]

cat >"$mpi/bin/mpi-tool" <<'EOF'
#!/bin/bash
case "${0##*/}:$*" in
  mpiexec:--version) echo 'mpiexec (OpenRTE) 4.1.8' ;;
  mpicxx:--showme:libs) echo 'mpi' ;;
  mpi*:--showme:version) echo "${0##*/}: Open MPI 4.1.8" ;;
  'ompi_info:--parsable --all') echo "mca:opal:base:param:opal_built_with_cuda_support:value:${CUDA_SUPPORT}" ;;
  *) exit 1 ;;
esac
EOF
for cmd in mpiexec mpicc mpicxx mpifort ompi_info; do ln -s mpi-tool "$mpi/bin/$cmd"; done
printf '#!/bin/bash\nexit 0\n' >"$cuda/bin/nvcc"
printf '#!/bin/bash\necho 12\n' >"$mpi/bin/gfortran"
printf '#!/bin/bash\nprintf "%%s\\n" "$@" >>"$CMAKE_TRACE"\n' >"$mpi/bin/cmake"
chmod +x "$mpi/bin/"{mpi-tool,gfortran,cmake} "$cuda/bin/nvcc"
: >"$cuda/include/cuda.h"
printf '{"cuda":{"version":"12.9.1"}}\n' >"$cuda/version.json"
: >"$mpi/lib64/libmpi.so"

setup="$toolchain/install/setup"
export PATH="$mpi/bin:$cuda/bin:$PATH" CMAKE_TRACE="$work/cmake.args"
unset CUDA_PATH CUDA_HOME

run_openmpi_setup() {
  local openmpi="$1"
  local support="$2"
  printf 'MPI_MODE=openmpi\nPACK_RUN=__FALSE__\nwith_openmpi=%q\n' "$openmpi" >"$toolchain/install/toolchain.conf"
  : >"$toolchain/install/toolchain.env"
  printf 'source %q\n' "$toolchain/scripts/tool_kit.sh" >"$setup"
  CUDA_SUPPORT="$support" ENABLE_CUDA_MPI=__TRUE__ ARCH_NUM=80 ROOTDIR="$toolchain" \
    SCRIPTDIR="$toolchain/scripts" INSTALLDIR="$toolchain/install" BUILDDIR="$toolchain/build" SETUPFILE="$setup" \
    "$toolchain/scripts/stage1/install_openmpi.sh"
}

other_mpi="$work/other-mpi"
cp -a "$mpi" "$other_mpi"
mixed_mpi="$work/mixed-mpi"
mkdir "$mixed_mpi"
for cmd in mpicc mpifort; do
  ln -s "$other_mpi/bin/$cmd" "$mixed_mpi/$cmd"
  PATH="$mixed_mpi:$PATH" assert_rejected 'same Open MPI installation' run_openmpi_setup __SYSTEM__ true
  rm "$mixed_mpi/$cmd"
done

run_openmpi_setup __SYSTEM__ true
assert_contains "$setup" 'export ABACUS_TOOLCHAIN_CUDA_MPI=ON'
assert_contains "$setup" "$(printf 'export ABACUS_TOOLCHAIN_CUDA_ROOT=%q' "$cuda")"
assert_contains "$setup" 'export ABACUS_TOOLCHAIN_CUDA_ARCH=80'
assert_contains "$setup" "$(printf 'export CUDA_PATH=%q' "$cuda")"

CUDA_HOME="../${cuda##*/}" run_openmpi_setup "$mpi" true
for variable in LD_LIBRARY_PATH LD_RUN_PATH LIBRARY_PATH; do
  assert_contains "$setup" "prepend_path $variable \"$mpi/lib64\""
done
assert_contains "$toolchain/build/setup_openmpi" "export OPENMPI_LDFLAGS=\"-L'$mpi/lib64' -Wl,-rpath,'$mpi/lib64'\""

run_builder() (
  cd "$toolchain"
  ./build_abacus_gnu.sh -j2
)

CUDA_SUPPORT=true run_builder
for arg in -DUSE_CUDA=ON -DUSE_CUDA_MPI=ON "-DMPI_CXX_COMPILER=$mpi/bin/mpicxx" \
  "-DMPIEXEC_EXECUTABLE=$mpi/bin/mpiexec" "-DCUDAToolkit_ROOT=$cuda" \
  "-DCMAKE_CUDA_COMPILER=$cuda/bin/nvcc" -DCMAKE_CUDA_ARCHITECTURES=80; do
  assert_contains "$CMAKE_TRACE" "$arg"
done

mkdir -p "$work/build_abacus_gnu"
touch "$work/build_abacus_gnu/keep"
: >"$CMAKE_TRACE"
CUDA_SUPPORT=false assert_rejected 'Selected Open MPI does not report CUDA support' run_builder
[[ -f "$work/build_abacus_gnu/keep" && ! -s "$CMAKE_TRACE" ]]

printf '#!/bin/bash\necho "MPICH wrapper"\n' >"$mpi/bin/mpicxx-mpich"
chmod +x "$mpi/bin/mpicxx-mpich"
ln -sfn mpicxx-mpich "$mpi/bin/mpicxx"
CUDA_SUPPORT=true assert_rejected 'Selected MPI tools do not identify as Open MPI' run_builder
[[ -f "$work/build_abacus_gnu/keep" && ! -s "$CMAKE_TRACE" ]]
ln -sfn mpi-tool "$mpi/bin/mpicxx"

ln -sfn "$other_mpi/bin/mpifort" "$mpi/bin/mpifort"
CUDA_SUPPORT=true assert_rejected 'same Open MPI installation' run_builder
[[ -f "$work/build_abacus_gnu/keep" && ! -s "$CMAKE_TRACE" ]]
ln -sfn mpi-tool "$mpi/bin/mpifort"

assert_rejected 'Selected Open MPI does not report CUDA support' run_openmpi_setup __SYSTEM__ false
printf 'export MPICXX=%q\n' "$mpi/bin/mpicxx" >"$setup"
: >"$CMAKE_TRACE"
ABACUS_TOOLCHAIN_CUDA_MPI=ON run_builder
assert_contains "$CMAKE_TRACE" -DUSE_CUDA=OFF
assert_contains "$CMAKE_TRACE" -DMPI_CXX_COMPILER=mpicxx
if grep -Eq '^-D(USE_CUDA_MPI|MPIEXEC_EXECUTABLE|CUDAToolkit_ROOT|CMAKE_CUDA_COMPILER|CMAKE_CUDA_ARCHITECTURES)=' "$CMAKE_TRACE"; then
  cat "$CMAKE_TRACE" >&2
  exit 1
fi

for stage in 0 2 3; do
  printf '#!/bin/bash\nexit 0\n' >"$toolchain/scripts/stage$stage/install_stage$stage.sh"
done
cat >"$toolchain/scripts/stage1/install_stage1.sh" <<'EOF'
#!/bin/bash
exec "${SCRIPTDIR}/stage1/install_openmpi.sh"
EOF
cat >"$toolchain/scripts/stage4/install_stage4.sh" <<'EOF'
#!/bin/bash -e
source "${INSTALLDIR}/toolchain.env"
printf 'export TEST_STAGE_4=complete\n' >>"$SETUPFILE"
grep -Fxq '# previous valid setup' "${INSTALLDIR}/setup"
exit "${TEST_STAGE_4_EXIT:-0}"
EOF
chmod +x "$toolchain/scripts/"stage*/install_stage*.sh

assert_no_saved_setup_path() {
  if grep -E '^declare -x SETUPFILE(=|$)' "$toolchain/install/toolchain.env" >&2; then
    printf 'FAIL: toolchain.env saved a per-run SETUPFILE path\n' >&2
    exit 1
  fi
}

mv "$toolchain/install" "$work/first-install"
mkdir "$toolchain/install"
printf '# previous valid setup\n' >"$setup"
chmod 0640 "$setup"
cp "$setup" "$work/previous_setup"
scalapack="$toolchain/install/scalapack-2.2.3"
mkdir -p "$scalapack/lib"
printf 'from a previous MPICH installation\n' >"$scalapack/lib/libscalapack.so"
sha256sum "$TOOLCHAIN_DIR/scripts/VERSION" "$TOOLCHAIN_DIR/scripts/stage3/install_scalapack.sh" \
  >"$scalapack/install_successful"
printf '#!/bin/bash\nexec %q\n' "$TOOLCHAIN_DIR/scripts/stage3/install_scalapack.sh" \
  >"$toolchain/scripts/stage3/install_stage3.sh"
CUDA_SUPPORT=true assert_rejected 'Use a clean toolchain installation directory' run_installer --enable-cuda --gpu-ver=80
cmp -s "$work/previous_setup" "$setup"
mv "$scalapack" "$work/"
printf '#!/bin/bash\nexit 0\n' >"$toolchain/scripts/stage3/install_stage3.sh"

if CUDA_SUPPORT=true TEST_STAGE_4_EXIT=17 run_installer --enable-cuda --gpu-ver=80 >"$work/install.log" 2>&1; then
  printf 'FAIL: installer accepted a stage failure\n' >&2
  exit 1
else
  status=$?
  if [[ "$status" != 17 ]] || ! cmp -s "$work/previous_setup" "$setup"; then
    printf 'FAIL: installer did not propagate exit 17 and preserve the previous setup\n' >&2
    exit 1
  fi
fi
assert_no_saved_setup_path

CUDA_SUPPORT=true run_installer --enable-cuda --gpu-ver=80 >"$work/install.log" 2>&1 || { cat "$work/install.log"; exit 1; }
assert_contains "$setup" 'export ABACUS_TOOLCHAIN_CUDA_MPI=ON'
assert_contains "$setup" 'export TEST_STAGE_4=complete'
[[ "$(stat -c %a "$setup")" == 640 ]]
assert_no_saved_setup_path

# Existing MPI-dependent libraries are safe only with the configuration that built them.
mv "$work/scalapack-2.2.3" "$scalapack"
(
  cd "$toolchain"
  env -u SETUPFILE CUDA_SUPPORT=true ./scripts/stage1/install_openmpi.sh
)
[[ "$(grep -Fxc 'export ABACUS_TOOLCHAIN_CUDA_MPI=ON' "$setup")" == 2 ]]
assert_no_saved_setup_path

cp -p "$setup" "$work/accepted_setup"
cp "$toolchain/install/cuda-mpi-config" "$work/accepted_cuda_mpi_config"
mv "$mpi" "$work/original-mpi"
ln -s "$other_mpi" "$mpi"
mkdir -p "$work/build_abacus_gnu"
touch "$work/build_abacus_gnu/keep"
: >"$CMAKE_TRACE"
CUDA_SUPPORT=true assert_rejected 'Use a clean toolchain installation directory' run_builder
[[ -f "$work/build_abacus_gnu/keep" && ! -s "$CMAKE_TRACE" ]]
cmp -s "$work/accepted_cuda_mpi_config" "$toolchain/install/cuda-mpi-config"
mv "$scalapack" "$work/site-scalapack"
CUDA_SUPPORT=true assert_rejected 'Run the toolchain installer again' run_builder
[[ -f "$work/build_abacus_gnu/keep" && ! -s "$CMAKE_TRACE" ]]
mv "$work/site-scalapack" "$scalapack"
rm "$mpi"
mv "$work/original-mpi" "$mpi"

cp "$cuda/version.json" "$work/cuda-version.json"
printf '{"cuda":{"version":"12.9.2"}}\n' >"$cuda/version.json"
CUDA_SUPPORT=true assert_rejected 'Use a clean toolchain installation directory' run_builder
[[ -f "$work/build_abacus_gnu/keep" && ! -s "$CMAKE_TRACE" ]]
CUDA_SUPPORT=true assert_rejected 'Use a clean toolchain installation directory' run_installer --enable-cuda --gpu-ver=80
cmp -s "$work/accepted_setup" "$setup"
mv "$work/cuda-version.json" "$cuda/version.json"

CUDA_SUPPORT=true assert_rejected 'Use a clean toolchain installation directory' run_installer --enable-cuda --gpu-ver=70
cmp -s "$work/accepted_setup" "$setup"
other_cuda="$work/other-cuda"
cp -a "$cuda" "$other_cuda"
CUDA_PATH="$other_cuda" CUDA_SUPPORT=true assert_rejected 'Use a clean toolchain installation directory' run_installer --enable-cuda --gpu-ver=80
cmp -s "$work/accepted_setup" "$setup"
CUDA_SUPPORT=true assert_rejected 'Use a clean toolchain installation directory' run_installer --enable-cuda --gpu-ver=80 --with-openmpi="$other_mpi"
cmp -s "$work/accepted_setup" "$setup"
CUDA_SUPPORT=true assert_rejected 'Use a clean toolchain installation directory' run_installer --enable-cuda-mpi=no
cmp -s "$work/accepted_setup" "$setup"

# Pack on a host where the target machine's Open MPI prefix is unavailable.
printf 'MPI_MODE=openmpi\nPACK_RUN=__TRUE__\nwith_openmpi=%q\n' "$work/target-openmpi" >"$toolchain/install/toolchain.conf"
: >"$toolchain/install/toolchain.env"
(
  cd "$toolchain"
  env -u SETUPFILE ENABLE_CUDA_MPI=__TRUE__ ./scripts/stage1/install_openmpi.sh
)
cmp -s "$work/accepted_cuda_mpi_config" "$toolchain/install/cuda-mpi-config"

mv "$scalapack" "$work/scalapack-after-external-tests"

# Exercise the source install preflight through the public entry point. The
# stage fixtures leave real MPI compilation to the dedicated stage 1 tests.
run_source_installer() {
  CUDA_PATH="$cuda" run_installer --enable-cuda --gpu-ver=80 --with-openmpi=install "$@"
}
mkdir -p "$toolchain/install/scalapack-old"
cp "$setup" "$work/setup.before.source"
assert_rejected 'exists without a CUDA-aware MPI configuration' run_source_installer
cmp "$work/setup.before.source" "$setup"
rmdir "$toolchain/install/scalapack-old"
assert_rejected 'requires Open MPI 5' run_source_installer --package-version openmpi:alt
[[ ! -e "$toolchain/install/cuda-mpi-source-config" ]]

cat >"$toolchain/scripts/stage1/install_stage1.sh" <<'EOF'
#!/bin/bash
exit 0
EOF
cat >"$toolchain/scripts/stage4/install_stage4.sh" <<'EOF'
#!/bin/bash
echo '# successful source install' >>"$SETUPFILE"
exit "${TEST_STAGE_4_EXIT:-0}"
EOF
source_status=0
TEST_STAGE_4_EXIT=17 run_source_installer >"$work/source.log" 2>&1 || source_status=$?
[[ "$source_status" == 17 ]] || { cat "$work/source.log" >&2; exit 1; }
cmp "$work/setup.before.source" "$setup"
[[ -s "$toolchain/install/cuda-mpi-source-config" ]]
run_source_installer >"$work/source.log" 2>&1 || { cat "$work/source.log" >&2; exit 1; }
assert_contains "$setup" '# successful source install'

cp "$setup" "$work/setup.source"
mkdir -p "$work/alternate-gcc/bin"
for compiler in gcc g++ gfortran; do
  ln -s "$(command -v "$compiler")" "$work/alternate-gcc/bin/$compiler"
done
assert_rejected 'configuration differs from existing build artifacts' \
  run_source_installer --with-gcc="$work/alternate-gcc"
cmp "$work/setup.source" "$setup"
printf '{}\n' >"$cuda/version.json"
assert_rejected 'configuration differs from existing build artifacts' run_source_installer
cmp "$work/setup.source" "$setup"
assert_rejected 'Use a clean installation directory to change' run_installer --enable-cuda --gpu-ver=80
cmp "$work/setup.source" "$setup"
CUDA_PATH=/absent run_installer --pack-run --enable-cuda --gpu-ver=80 --with-openmpi=install \
  --with-ucx=/absent >/dev/null 2>&1
cmp "$work/setup.source" "$setup"

printf 'CUDA-aware MPI setup tests passed\n'

#!/usr/bin/env bash
set -euo pipefail

TOOLCHAIN_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd -P)"
TESTDIR="$(mktemp -d)"
trap 'rm -rf "$TESTDIR"' EXIT

fail() {
  printf 'FAIL: %s\n' "$*" >&2
  if [[ -f "${case_dir:-}/stage1.log" ]]; then
    cat "${case_dir}/stage1.log" >&2
  fi
  exit 1
}

setup_case() {
  case_dir="${TESTDIR}/$1"
  mkdir -p "$case_dir"/{install,build,toolkit/lib64/stubs,toolkit/bin,toolkit/include}
  printf '#!/usr/bin/env bash\necho "fixture nvcc"\n' >"$case_dir/toolkit/bin/nvcc"
  chmod +x "$case_dir/toolkit/bin/nvcc"
  : >"$case_dir/toolkit/include/cuda.h"
  : >"$case_dir/toolkit/lib64/stubs/libcuda.so"
  printf '# setup sentinel\n' >"$case_dir/install/setup"
  cp "$case_dir/install/setup" "$case_dir/setup.before"
  cat >"$case_dir/install/toolchain.conf" <<EOF
MPI_MODE=openmpi
with_openmpi=$2
with_mpich=__DONTUSE__
with_intelmpi=__DONTUSE__
PACK_RUN=${3:-__FALSE__}
EOF
  cat >"$case_dir/install/toolchain.env" <<EOF
export ENABLE_CUDA_MPI=__TRUE__
export CUDA_PATH=$case_dir/toolkit
export CUDA_MPI_UCX_PREFIX=${4:-}
export ARCH_NUM=70
EOF
}

fake_openmpi() {
  local prefix="$1"
  mkdir -p "$prefix"/{bin,lib,include}
  cat >"$prefix/bin/mpiexec" <<'EOF'
#!/usr/bin/env bash
printf 'mpiexec (Open MPI) 5.0.10\n'
EOF
  cat >"$prefix/bin/mpicxx" <<'EOF'
#!/usr/bin/env bash
if [[ "$1" == --showme:version ]]; then
  printf 'mpicxx: Open MPI 5.0.10\n'
else
  printf 'mpi\n'
fi
EOF
  cp "$prefix/bin/mpicxx" "$prefix/bin/mpicc"
  cp "$prefix/bin/mpicxx" "$prefix/bin/mpifort"
  cat >"$prefix/bin/ompi_info" <<EOF
#!/usr/bin/env bash
printf '%s\n' '$2' 'mca:pml:ucx:version:"mca:2.1.0"'
EOF
  chmod +x "$prefix/bin/"*
}

fake_ucx() {
  local prefix="$1"
  local libdir="$prefix/$3"
  mkdir -p "$prefix/bin" "$prefix/include/ucp/api" "$libdir"
  touch "$prefix/include/ucp/api/ucp.h" "$libdir"/lib{ucp,ucs,uct,ucm}.so
  cat >"$prefix/bin/ucx_info" <<EOF
#!/usr/bin/env bash
case "\$1" in
  -b) printf '%s\n' '$2';;
  -v) printf '%s\n' '# Library path: $libdir/libucs.so';;
esac
EOF
  chmod +x "$prefix/bin/ucx_info"
}

run_stage() {
  local stage="$1"
  shift
  (
    cd "$TOOLCHAIN_DIR"
    if [[ -n "${STAGE_SCRIPTS:-}" ]]; then
      cd "$(dirname "$STAGE_SCRIPTS")"
    fi
    env ROOTDIR="$case_dir" SCRIPTDIR="$TOOLCHAIN_DIR/scripts" \
      INSTALLDIR="$case_dir/install" BUILDDIR="$case_dir/build" SETUPFILE="$case_dir/install/setup" \
      "$@" bash -e "scripts/stage1/$stage"
  ) >"$case_dir/stage1.log" 2>&1
}

setup_case ucx_cpu __INSTALL__ __FALSE__ "$TESTDIR/ucx_cpu/selected"
fake_ucx "$case_dir/selected" '#define HAVE_ROCM 1' lib64
if run_stage install_ucx.sh; then
  fail "external UCX without CUDA was accepted"
fi
grep -q 'CUDA support' "$case_dir/stage1.log" || fail "UCX rejection should explain missing CUDA support"
cmp -s "$case_dir/setup.before" "$case_dir/install/setup" || fail "UCX rejection altered setup"

setup_case ucx_cuda __INSTALL__ __FALSE__ "$TESTDIR/ucx_cuda/selected"
fake_ucx "$case_dir/selected" '#define HAVE_CUDA 1' lib64
run_stage install_ucx.sh || fail "explicit UCX with CUDA was rejected"
grep -Fq "$case_dir/selected/lib64" "$case_dir/install/toolchain.env" || fail "selected UCX library directory was not passed to Open MPI"
cmp -s "$case_dir/setup.before" "$case_dir/install/setup" || fail "UCX published setup before Open MPI verified it"

setup_case ucx_wrong_library __INSTALL__ __FALSE__ "$TESTDIR/ucx_wrong_library/selected"
fake_ucx "$case_dir/selected" '#define HAVE_CUDA 1' lib
fake_ucx "$case_dir/other" '#define HAVE_CUDA 1' lib
sed -i "s,${case_dir}/selected/lib/libucs,${case_dir}/other/lib/libucs," "$case_dir/selected/bin/ucx_info"
if run_stage install_ucx.sh; then
  fail "external UCX capability check used another installation's library"
fi
grep -q 'did not load libucs' "$case_dir/stage1.log" || fail "UCX mismatch diagnostic missing"

setup_case source_mpi __INSTALL__ __FALSE__ "$TESTDIR/source_mpi/selected_FLAGS"
fake_ucx "$case_dir/selected_FLAGS" '#define HAVE_CUDA 1' lib64
printf '#!/usr/bin/env bash\nexit 43\n' >"$case_dir/selected_FLAGS/bin/mpicc"
chmod +x "$case_dir/selected_FLAGS/bin/mpicc"
run_stage install_ucx.sh || fail "could not prepare UCX for source MPI fixture"

# Use the real installer and checksum path with a minimal configure/make fixture.
STAGE_SCRIPTS="$case_dir/scripts"
cp -R "$TOOLCHAIN_DIR/scripts" "$STAGE_SCRIPTS"
source "$STAGE_SCRIPTS/package_versions.sh"
mkdir -p "$case_dir/source/openmpi-$openmpi_main_ver" "$case_dir/make-bin"
cat >"$case_dir/source/openmpi-$openmpi_main_ver/configure" <<'EOF'
#!/usr/bin/env bash
printf '%s\n' "$@" > "$MPI_TEST_CONFIG_ARGS"
if [[ "${MPI_TEST_FAIL:-}" == configure ]]; then
  echo 'fixture configure failed'
  exit 42
fi
EOF
cat >"$case_dir/make-bin/make" <<'EOF'
#!/usr/bin/env bash
if [[ "${MPI_TEST_FAIL:-}" == make ]]; then
  echo 'fixture make failed'
  exit 42
fi
EOF
chmod +x "$case_dir/source/openmpi-$openmpi_main_ver/configure" "$case_dir/make-bin/make"
printf 'export PATH=%q\n' "$case_dir/make-bin:$PATH" >>"$case_dir/install/toolchain.env"
mpi_archive="openmpi-$openmpi_main_ver.tar.bz2"
tar -cjf "$case_dir/build/$mpi_archive" -C "$case_dir/source" "openmpi-$openmpi_main_ver"
mpi_checksum="$(sha256sum "$case_dir/build/$mpi_archive")"
printf 'openmpi_main_sha256=%s\n' "${mpi_checksum%% *}" >>"$STAGE_SCRIPTS/package_versions.sh"
mpi_prefix="$case_dir/install/openmpi-$openmpi_main_ver"
mpi_build_args="$case_dir/configure.args"
fake_openmpi "$mpi_prefix" 'mca:opal:base:param:opal_built_with_cuda_support:value:true'

for broken_step in configure make; do
  if run_stage install_openmpi.sh MPI_TEST_FAIL="$broken_step" MPI_TEST_CONFIG_ARGS="$mpi_build_args"; then
    fail "source install reported success after $broken_step failed"
  fi
  grep -q "fixture $broken_step failed" "$case_dir/stage1.log" || fail "missing $broken_step diagnostic"
  [[ ! -f "$mpi_prefix/install_successful" ]] || fail "source install wrote success after $broken_step failed"
  cmp -s "$case_dir/setup.before" "$case_dir/install/setup" || fail "source install published setup after $broken_step failed"
done

sed -i 's/mca:pml:ucx:version:/mca:pml:other:version:/' "$mpi_prefix/bin/ompi_info"
if run_stage install_openmpi.sh MPI_TEST_CONFIG_ARGS="$mpi_build_args"; then
  fail "source install accepted an Open MPI without a UCX PML"
fi
grep -Fq 'does not report the UCX PML' "$case_dir/stage1.log" || fail "missing Open MPI UCX diagnostic"
[[ ! -e "$mpi_prefix/install_successful" ]] || fail "unsupported Open MPI was marked installed"
cmp -s "$case_dir/setup.before" "$case_dir/install/setup" || fail "unsupported Open MPI altered setup"

sed -i 's/mca:pml:other:version:/mca:pml:ucx:version:/' "$mpi_prefix/bin/ompi_info"
printf 'export PACK_RUN=__TRUE__\n' >>"$case_dir/install/toolchain.env"
rm -f "$mpi_build_args"
run_stage install_openmpi.sh MPI_TEST_CONFIG_ARGS="$mpi_build_args" || fail "MPI pack-run failed"
[[ ! -e "$mpi_build_args" ]] || fail "MPI pack-run ran configure"
cmp -s "$case_dir/setup.before" "$case_dir/install/setup" || fail "MPI pack-run altered setup"

printf 'export PACK_RUN=__FALSE__\n' >>"$case_dir/install/toolchain.env"
run_stage install_openmpi.sh MPI_TEST_CONFIG_ARGS="$mpi_build_args" ||
  fail "source Open MPI fixture failed"
for expected_arg in "--with-cuda=$case_dir/toolkit" "--with-cuda-libdir=$case_dir/toolkit/lib64/stubs" \
  "--with-ucx=$case_dir/selected_FLAGS" "--with-ucx-libdir=$case_dir/selected_FLAGS/lib64"; do
  grep -Fxq -- "$expected_arg" "$mpi_build_args" || fail "Open MPI configure arg missing: $expected_arg"
done
[[ -s "$mpi_prefix/install_successful" ]] || fail "source install did not publish success marker"
grep -Fq "$case_dir/selected_FLAGS/lib64" "$case_dir/install/setup" || fail "setup omitted selected UCX library"
mkdir -p "$case_dir/system-bin"
printf '#!/usr/bin/env bash\nexit 42\n' >"$case_dir/system-bin/ucx_info"
chmod +x "$case_dir/system-bin/ucx_info"
(
  export PATH="$case_dir/system-bin:$PATH"
  set +u
  source "$TOOLCHAIN_DIR/scripts/tool_kit.sh"
  source "$case_dir/install/setup"
  [[ "$(command -v mpicc)" == "$mpi_prefix/bin/mpicc" ]] &&
    [[ "$(command -v ucx_info)" == "$case_dir/selected_FLAGS/bin/ucx_info" ]] &&
    [[ "$(ucx_info -b)" == '#define HAVE_CUDA 1' ]]
) || fail "setup resolved ucx_info from the system with selected UCX libraries"
if grep -Fq 'lib64/stubs' "$case_dir/install/setup"; then
  fail "setup exposed a build-time stub directory"
fi
grep -Fq "$STAGE_SCRIPTS/stage1/install_openmpi.sh" "$mpi_prefix/install_successful" ||
  fail "Open MPI install lock omitted absolute source path after a relative stage invocation"

# Reject an in-place MPI rebuild before configure when existing dependents
# still use the released installation.
cp "$case_dir/install/setup" "$case_dir/setup.after"
mv "$mpi_build_args" "$case_dir/configure.before"
mkdir "$case_dir/install/scalapack-existing"
printf 'invalid lock\n' >"$mpi_prefix/install_successful"
if run_stage install_openmpi.sh MPI_TEST_CONFIG_ARGS="$mpi_build_args"; then
  fail "rebuild accepted an invalid MPI lock with existing dependencies"
fi
grep -Fq 'Use a clean toolchain installation directory' "$case_dir/stage1.log" ||
  fail "stale MPI installation diagnostic missing"
[[ ! -e "$mpi_build_args" ]] || fail "stale MPI installation ran configure"
cmp -s "$case_dir/setup.after" "$case_dir/install/setup" || fail "stale MPI installation altered setup"

# A published source MPI can still be active with site math libraries and a
# missing lock file. Detect the published PATH entry before replacing it.
mv "$mpi_prefix/install_successful" "$case_dir/invalid-install_successful"
rmdir "$case_dir/install/scalapack-existing"
if run_stage install_openmpi.sh MPI_TEST_CONFIG_ARGS="$mpi_build_args"; then
  fail "rebuild accepted a published MPI with a missing lock"
fi
grep -Fq 'Use a clean toolchain installation directory' "$case_dir/stage1.log" ||
  fail "published MPI installation diagnostic missing"
[[ ! -e "$mpi_build_args" ]] || fail "published MPI installation ran configure"
cmp -s "$case_dir/setup.after" "$case_dir/install/setup" || fail "published MPI installation altered setup"

printf '%s\n' 'export ENABLE_CUDA_MPI=__FALSE__' 'export EXTRA_CONFIGURE_FLAGS="--disable-mpi-fortran
--enable-mpi1-compatibility"' >>"$case_dir/install/toolchain.env"
run_stage install_openmpi.sh MPI_TEST_CONFIG_ARGS="$mpi_build_args" || fail "CPU Open MPI fixture failed"
for expected_arg in --disable-mpi-fortran --enable-mpi1-compatibility; do
  grep -Fxq -- "$expected_arg" "$mpi_build_args" || fail "legacy configure arg missing: $expected_arg"
done

setup_case source_ucx __INSTALL__
STAGE_SCRIPTS="$case_dir/scripts"
cp -R "$TOOLCHAIN_DIR/scripts" "$STAGE_SCRIPTS"
source "$STAGE_SCRIPTS/package_versions.sh"
mkdir -p "$case_dir/source/ucx-$ucx_ver" "$case_dir/make-bin"
cat >"$case_dir/source/ucx-$ucx_ver/configure" <<'EOF'
#!/usr/bin/env bash
printf '%s\n' "$@" > "$UCX_TEST_CONFIG_ARGS"
EOF
printf '#!/usr/bin/env bash\nexit 0\n' >"$case_dir/make-bin/make"
chmod +x "$case_dir/source/ucx-$ucx_ver/configure" "$case_dir/make-bin/make"
printf 'export PATH=%q\n' "$case_dir/make-bin:$PATH" >>"$case_dir/install/toolchain.env"
ucx_archive="ucx-$ucx_ver.tar.gz"
tar -czf "$case_dir/build/$ucx_archive" -C "$case_dir/source" "ucx-$ucx_ver"
ucx_checksum="$(sha256sum "$case_dir/build/$ucx_archive")"
printf 'ucx_sha256=%s\n' "${ucx_checksum%% *}" >>"$STAGE_SCRIPTS/package_versions.sh"
ucx_prefix="$case_dir/install/ucx-$ucx_ver"
ucx_build_args="$case_dir/configure.args"
fake_ucx "$ucx_prefix" '#define HAVE_CUDA 1' lib
printf 'export PACK_RUN=__TRUE__\n' >>"$case_dir/install/toolchain.env"
run_stage install_ucx.sh UCX_TEST_CONFIG_ARGS="$ucx_build_args" || fail "UCX pack-run failed"
[[ ! -e "$ucx_build_args" ]] || fail "UCX pack-run ran configure"
printf 'export PACK_RUN=__FALSE__\n' >>"$case_dir/install/toolchain.env"
run_stage install_ucx.sh UCX_TEST_CONFIG_ARGS="$ucx_build_args" || fail "source UCX fixture failed"
for expected_arg in "--with-cuda=$case_dir/toolkit" --enable-mt --without-mpi --without-gdrcopy; do
  grep -Fxq -- "$expected_arg" "$ucx_build_args" || fail "UCX configure arg missing: $expected_arg"
done
grep -Fq "$STAGE_SCRIPTS/stage1/install_ucx.sh" "$ucx_prefix/install_successful" ||
  fail "UCX install lock omitted absolute source path after a relative stage invocation"
cmp -s "$case_dir/setup.before" "$case_dir/install/setup" || fail "UCX published setup before Open MPI verification"

# A missing lock also blocks rebuilding UCX under an existing MPI consumer.
mv "$ucx_prefix/install_successful" "$case_dir/ucx-install_successful"
mv "$ucx_build_args" "$case_dir/configure.before"
mkdir "$case_dir/install/openmpi-$openmpi_main_ver"
touch "$case_dir/install/openmpi-$openmpi_main_ver/install_successful"
if run_stage install_ucx.sh UCX_TEST_CONFIG_ARGS="$ucx_build_args"; then
  fail "UCX rebuild accepted a missing lock with existing dependencies"
fi
grep -Fq 'Use a clean toolchain installation directory' "$case_dir/stage1.log" ||
  fail "stale UCX installation diagnostic missing"
[[ ! -e "$ucx_build_args" ]] || fail "stale UCX installation ran configure"
cmp -s "$case_dir/setup.before" "$case_dir/install/setup" || fail "stale UCX installation altered setup"

printf 'CUDA-aware MPI stage 1 tests passed\n'

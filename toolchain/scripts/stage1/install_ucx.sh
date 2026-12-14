#!/bin/bash -e

SCRIPT_NAME="${BASH_SOURCE[0]}"
SCRIPT_DIR="$(cd "$(dirname "$SCRIPT_NAME")/.." && pwd -P)"

source "${SCRIPT_DIR}/package_versions.sh"
source "${SCRIPT_DIR}/common_vars.sh"
source "${SCRIPT_DIR}/tool_kit.sh"
source "${SCRIPT_DIR}/signal_trap.sh"
source "${INSTALLDIR}/toolchain.conf"
source "${INSTALLDIR}/toolchain.env"

if [[ "$MPI_MODE" != openmpi || "$with_openmpi" != __INSTALL__ || "${ENABLE_CUDA_MPI:-}" != __TRUE__ ]]; then
  exit 0
fi

ucx_pkg="ucx-${ucx_ver}.tar.gz"
ucx_prefix="${CUDA_MPI_UCX_PREFIX:-${INSTALLDIR}/ucx-${ucx_ver}}"

if [[ "${PACK_RUN:-}" == __TRUE__ ]]; then
  if [[ -z "${CUDA_MPI_UCX_PREFIX:-}" ]]; then
    mkdir -p "$BUILDDIR"
    cd "$BUILDDIR"
    retrieve_package "$ucx_sha256" "$ucx_pkg" "$ucx_url"
  fi
  exit 0
fi

ucx_install_lock=""
if [[ -z "${CUDA_MPI_UCX_PREFIX:-}" ]]; then
  ucx_install_lock="${ucx_prefix}/install_successful"
  if verify_checksums "$ucx_install_lock"; then
    echo "UCX ${ucx_ver} is already installed, checking CUDA support."
    ucx_install_lock=""
  else
    if [[ -f "$ucx_install_lock" || -f "$INSTALLDIR/openmpi-$openmpi_main_ver/install_successful" ]] ||
      grep -Fq "$ucx_prefix/bin" "$INSTALLDIR/setup" 2>/dev/null; then
      report_error "Use a clean toolchain installation directory to rebuild UCX."
      exit 1
    fi
    mkdir -p "$BUILDDIR"
    cd "$BUILDDIR"
    retrieve_package "$ucx_sha256" "$ucx_pkg" "$ucx_url"
    echo "Installing UCX ${ucx_ver} into ${ucx_prefix}"
    rm -rf -- "ucx-${ucx_ver}"
    tar -xzf "$ucx_pkg"
    cd "ucx-${ucx_ver}"
    if ! ./configure \
      "CC=gcc" "CXX=g++" \
      "--prefix=${ucx_prefix}" "--libdir=${ucx_prefix}/lib" \
      "--with-cuda=${CUDA_PATH}" \
      --enable-mt --without-mpi --without-gdrcopy --without-rocm \
      >configure.log 2>&1; then
      tail -n "$LOG_LINES" configure.log
      exit 1
    fi
    if ! make -j "$(get_nprocs)" >make.log 2>&1; then
      tail -n "$LOG_LINES" make.log
      exit 1
    fi
    if ! make install >install.log 2>&1; then
      tail -n "$LOG_LINES" install.log
      exit 1
    fi
  fi
fi

# Use the selected installation for both the configure-time linker and ucx_info.
for ucx_libdir in "$ucx_prefix"/{lib,lib64,lib/"$(gcc -print-multiarch)"}; do
  [[ -f "$ucx_libdir/libucp.so" ]] && break
done
ucx_info="$ucx_prefix/bin/ucx_info"
if [[ ! -f "$ucx_libdir/libucp.so" || ! -r "$ucx_prefix/include/ucp/api/ucp.h" || ! -x "$ucx_info" ]]; then
  report_error "UCX development files or ucx_info missing from $ucx_prefix."
  exit 1
fi
if ! ucx_build_info="$(LD_LIBRARY_PATH="${ucx_libdir}${LD_LIBRARY_PATH:+:${LD_LIBRARY_PATH}}" "$ucx_info" -b)" ||
  ! grep -Eq '^#define[[:space:]]+HAVE_CUDA[[:space:]]+1[[:space:]]*$' <<<"$ucx_build_info"; then
  report_error "UCX at ${ucx_prefix} does not report CUDA support. Choose a CUDA-enabled --with-ucx prefix or omit it to build UCX."
  exit 1
fi

if [[ -n "$ucx_install_lock" ]]; then
  write_checksums "$ucx_install_lock" "$SCRIPT_DIR/stage1/install_ucx.sh" "$SCRIPT_DIR/package_versions.sh"
fi
export CUDA_MPI_UCX_ROOT="$ucx_prefix"
export CUDA_MPI_UCX_LIBDIR="$ucx_libdir"
write_toolchain_env "$INSTALLDIR"

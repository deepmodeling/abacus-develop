#!/bin/bash -e

SCRIPT_NAME="${BASH_SOURCE[0]}"
SCRIPT_DIR="$(cd "$(dirname "$SCRIPT_NAME")/.." && pwd -P)"

source "${SCRIPT_DIR}/package_versions.sh"
source "${SCRIPT_DIR}/common_vars.sh"
source "${SCRIPT_DIR}/tool_kit.sh"
source "${SCRIPT_DIR}/lib/cuda_mpi_source.sh"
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
    guard_cuda_mpi_package_rebuild "$ucx_install_lock" \
      "$INSTALLDIR/openmpi-$openmpi_main_ver/install_successful" || exit 1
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
ucx_libdir="$(cuda_mpi_ucx_libdir "$ucx_prefix")" || exit 1
ucx_info="${ucx_prefix}/bin/ucx_info"

if ! ucx_build_info="$(LD_LIBRARY_PATH="${ucx_libdir}${LD_LIBRARY_PATH:+:${LD_LIBRARY_PATH}}" "$ucx_info" -b)" ||
  ! grep -Eq '^#define[[:space:]]+HAVE_CUDA[[:space:]]+1[[:space:]]*$' <<<"$ucx_build_info"; then
  report_error "UCX at ${ucx_prefix} does not report CUDA support. Choose a CUDA-enabled --with-ucx prefix or omit it to build UCX."
  exit 1
fi

if ! ucx_version_info="$(LD_LIBRARY_PATH="${ucx_libdir}${LD_LIBRARY_PATH:+:${LD_LIBRARY_PATH}}" "$ucx_info" -v)"; then
  report_error "Cannot query the loaded UCX library with ${ucx_info}."
  exit 1
fi
ucx_loaded_lib="${ucx_version_info#*# Library path: }"
ucx_loaded_lib="${ucx_loaded_lib%%$'\n'*}"
if [[ ! -f "$ucx_loaded_lib" ||
  "$(readlink -f -- "$ucx_loaded_lib")" != "$(readlink -f -- "${ucx_libdir}/libucs.so")" ]]; then
  report_error "ucx_info at ${ucx_prefix} did not load libucs from ${ucx_libdir}."
  exit 1
fi
printf '%s\n' "$ucx_version_info"

if [[ -n "$ucx_install_lock" ]]; then
  lock_tmp="$(mktemp "${ucx_install_lock}.XXXXXX")"
  write_checksums "$lock_tmp" "${SCRIPT_DIR}/stage1/install_ucx.sh" "${SCRIPT_DIR}/package_versions.sh"
  mv -f -- "$lock_tmp" "$ucx_install_lock"
fi
export CUDA_MPI_UCX_ROOT="$ucx_prefix"
export CUDA_MPI_UCX_LIBDIR="$ucx_libdir"
write_toolchain_env "$INSTALLDIR"

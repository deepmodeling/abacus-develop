#!/bin/bash
# Configuration shared by the source builds of CUDA-aware Open MPI and UCX.

cuda_mpi_ucx_libdir() {
  local prefix="$1" libdir multiarch
  multiarch="$(gcc -print-multiarch)" || return 1
  for libdir in "$prefix/lib" "$prefix/lib64" "$prefix/lib/$multiarch"; do
    if [[ -f "$libdir/libucp.so" && -f "$libdir/libuct.so" && -f "$libdir/libucm.so" &&
      -f "$libdir/libucs.so" && -r "$prefix/include/ucp/api/ucp.h" && -x "$prefix/bin/ucx_info" ]]; then
      printf '%s\n' "$libdir"
      return 0
    fi
  done
  printf 'ERROR: UCX development headers, shared libraries, or ucx_info are missing from %s.\n' "$prefix" >&2
  return 1
}

cuda_mpi_source_identity() {
  local cuda_root="$1" ucx_prefix="$2" libdir compiler compiler_path gcc_prefix="$with_gcc"
  if [[ "$gcc_prefix" != __SYSTEM__ ]]; then
    # Stage 0 resolves relative compiler prefixes from the build directory.
    if [[ "$gcc_prefix" != /* ]]; then
      gcc_prefix="$BUILDDIR/$gcc_prefix"
    fi
    local PATH="$gcc_prefix/bin:$PATH"
  fi
  printf 'GNU_PREFIX=%q\n' "$gcc_prefix"
  for compiler in gcc g++ gfortran; do
    if [[ "$gcc_prefix" == __SYSTEM__ ]]; then
      compiler_path="$(type -P "$compiler")" || {
        printf 'ERROR: Cannot find the GNU compiler %s on PATH.\n' "$compiler" >&2
        return 1
      }
    else
      compiler_path="$gcc_prefix/bin/$compiler"
    fi
    printf 'GNU_COMPILER=%q\n' "$(readlink -f -- "$compiler_path")"
    "$compiler_path" --version || return 1
  done
  printf 'OPEN_MPI=%q:%s\nTARGET_CPU=%q\n' "$openmpi_main_ver" "$openmpi_main_sha256" "$TARGET_CPU"
  cuda_mpi_dependency_config "$cuda_root" "$ARCH_NUM" "" || return 1
  if [[ -n "$ucx_prefix" ]]; then
    libdir="$(cuda_mpi_ucx_libdir "$ucx_prefix")" || return 1
    sha256sum "$ucx_prefix/bin/ucx_info" "$ucx_prefix/include/ucp/api/ucp.h" \
      "$libdir"/lib{ucp,uct,ucm,ucs}.so || return 1
  else
    printf 'UCX=%q:%s\n' "$ucx_ver" "$ucx_sha256"
  fi
}

prepare_cuda_mpi_source_build() {
  local record="$INSTALLDIR/cuda-mpi-source-config" identity record_tmp artifact
  if [[ "$ENABLE_CUDA_MPI" != __TRUE__ || "$with_openmpi" != __INSTALL__ ]]; then
    if [[ "$PACK_RUN" != __TRUE__ && -e "$record" ]]; then
      printf 'ERROR: Use a clean installation directory to change the existing CUDA-aware MPI configuration.\n' >&2
      return 1
    fi
    return 0
  fi

  local version_options=" ${ABACUS_TOOLCHAIN_PACKAGE_VERSIONS:-} "
  if [[ "$OPENMPI_4TH" == yes || "$version_options" == *' openmpi:alt '* ||
    ("$version_options" != *' openmpi:main '* && "$ABACUS_TOOLCHAIN_VERSION_SUFFIX" == alt) ]]; then
    printf 'ERROR: Self-built CUDA-aware Open MPI requires Open MPI 5. Select --package-version openmpi:main.\n' >&2
    return 1
  fi
  if [[ "$PACK_RUN" == __TRUE__ ]]; then
    return 0
  fi

  CUDA_PATH="$(resolve_cuda_mpi_toolkit)" || return 1
  export CUDA_PATH
  if [[ -n "$CUDA_MPI_UCX_PREFIX" ]]; then
    local ucx_prefix
    if ! ucx_prefix="$(CDPATH= cd -- "$CUDA_MPI_UCX_PREFIX" 2>/dev/null && pwd -P)"; then
      printf 'ERROR: UCX prefix does not exist: %s\n' "$CUDA_MPI_UCX_PREFIX" >&2
      return 1
    fi
    CUDA_MPI_UCX_PREFIX="$ucx_prefix"
  fi
  identity="$(cuda_mpi_source_identity "$CUDA_PATH" "$CUDA_MPI_UCX_PREFIX")" || return 1

  if [[ -e "$record" ]]; then
    if [[ "$identity" != "$(<"$record")" ]]; then
      printf 'ERROR: CUDA-aware MPI configuration differs from existing build artifacts in %s. Use a clean installation directory.\n' "$INSTALLDIR" >&2
      return 1
    fi
    return 0
  fi
  # These pre-existing packages may have been built against a different MPI.
  for artifact in "$INSTALLDIR"/{openmpi,mpich,intelmpi,fftw,scalapack,elpa,ucx}-*; do
    if [[ -d "$artifact" ]]; then
      printf 'ERROR: %s exists without a CUDA-aware MPI configuration. Use a clean installation directory.\n' "$artifact" >&2
      return 1
    fi
  done

  if [[ "$(config_get dry_run)" != __TRUE__ ]]; then
    mkdir -p "$INSTALLDIR"
    record_tmp="$(mktemp "$record.XXXXXX")"
    printf '%s\n' "$identity" >"$record_tmp"
    mv -f -- "$record_tmp" "$record"
  fi
}

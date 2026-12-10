#!/usr/bin/env bash

# Inspect the selected Open MPI installation, never ompi_info from PATH.
# Keep the wrapper entry names for execution (opal_wrapper dispatches by argv[0]).
check_cuda_aware_openmpi() {
  local wrapper=$1 launcher=$2 path resolved bindir version output mpi_version
  shift 2
  if [[ "$wrapper" != /* || ! -x "$wrapper" ]] ||
    ! resolved=$(readlink -f -- "$wrapper"); then
    printf 'Selected MPI wrapper is not executable: %s\n' "$wrapper" >&2
    return 1
  fi
  bindir=${resolved%/*}
  for path in "$launcher" "$@"; do
    if [[ "$path" != /* || ! -x "$path" ]] ||
      ! resolved=$(readlink -f -- "$path") || [[ "${resolved%/*}" != "$bindir" ]]; then
      printf 'Selected MPI tool %s does not belong to the Open MPI installation of %s.\n' "$path" "$wrapper" >&2
      return 1
    fi
  done
  local launcher_pattern='\((Open MPI|OpenRTE)\)[[:space:]]+([0-9]+\.[0-9]+(\.[0-9]+)?)'
  if ! version=$("$launcher" --version 2>&1) || ! [[ "$version" =~ $launcher_pattern ]]; then
    printf 'Selected MPI launcher %s did not identify itself as Open MPI.\n' "$launcher" >&2
    return 1
  fi
  mpi_version=${BASH_REMATCH[2]}
  local wrapper_pattern='Open MPI[^0-9]*([0-9]+\.[0-9]+(\.[0-9]+)?)'
  for path in "$wrapper" "$@"; do
    if ! version=$("$path" --showme:version 2>&1) || ! [[ "$version" =~ $wrapper_pattern ]] ||
      [[ "${BASH_REMATCH[1]}" != "$mpi_version" ]]; then
      printf 'Selected MPI wrapper %s did not report Open MPI %s.\n' "$path" "$mpi_version" >&2
      return 1
    fi
  done
  path="$bindir/ompi_info"
  if [[ ! -x "$path" ]] ||
    ! resolved=$(readlink -f -- "$path") || [[ "${resolved%/*}" != "$bindir" ]] ||
    ! output=$("$path" --parsable --all) ||
    ! grep -Eq '(^|:)(mpi|opal)_built_with_cuda_support:value:true[[:space:]]*$' <<<"$output"; then
    printf 'Selected Open MPI does not report CUDA support through %s.\n' "$path" >&2
    return 1
  fi
}

configure_external_cuda_mpi() {
  [[ "$ENABLE_CUDA_MPI" == __TRUE__ ]] || return 0
  if [[ "$ENABLE_CUDA" != __TRUE__ || ! "$ARCH_NUM" =~ ^[1-9][0-9]*$ ]]; then
    report_error "--enable-cuda-mpi requires --enable-cuda and a numeric --gpu-ver."
    return 1
  fi
  if [[ "$MPI_MODE" != openmpi || ("$with_openmpi" != __SYSTEM__ && "$with_openmpi" != /*) ]]; then
    report_error "--enable-cuda-mpi requires --with-openmpi=system or an absolute Open MPI prefix."
    return 1
  fi
  if [[ "$with_mpich" != __DONTUSE__ || "$with_intelmpi" != __DONTUSE__ ]]; then
    report_error "--enable-cuda-mpi cannot be combined with MPICH or Intel MPI."
    return 1
  fi
  if [[ "$(uname -s)" != Linux || "$with_gcc" == __DONTUSE__ || "$with_intel" != __DONTUSE__ || "$with_amd" != __DONTUSE__ ]]; then
    report_error "--enable-cuda-mpi supports the GNU toolchain on Linux."
    return 1
  fi
  # External installations are required only on the build host.
  [[ "$PACK_RUN" != __TRUE__ ]] || return 0
  export CUDA_MPI_LIBDIR=""
  if [[ "$with_openmpi" != __SYSTEM__ ]]; then
    local libdir
    for libdir in "$with_openmpi/lib" "$with_openmpi/lib64"; do
      if [[ -f "$libdir/libmpi.so" ]]; then
        CUDA_MPI_LIBDIR="$libdir"
        break
      fi
    done
    if [[ ! -r "$with_openmpi/include/mpi.h" || -z "$CUDA_MPI_LIBDIR" ]]; then
      report_error "--with-openmpi=$with_openmpi needs include/mpi.h and libmpi.so in lib or lib64."
      return 1
    fi
  fi

  local toolkit="${CUDA_PATH:-${CUDA_HOME:-}}" nvcc
  if [[ -z "$toolkit" ]] && nvcc="$(type -P nvcc)" && nvcc="$(readlink -f -- "$nvcc")"; then
    toolkit="$(dirname "$(dirname "$nvcc")")"
  fi
  if [[ -z "$toolkit" ]] || ! CUDA_PATH="$(cd "$toolkit" 2>/dev/null && pwd -P)" ||
    [[ ! -x "$CUDA_PATH/bin/nvcc" || ! -r "$CUDA_PATH/include/cuda.h" ]]; then
    report_error "--enable-cuda-mpi needs bin/nvcc and include/cuda.h. Set CUDA_PATH or CUDA_HOME."
    return 1
  fi
  export CUDA_PATH

  local command path
  local -a tools=()
  for command in mpicxx mpiexec mpicc mpifort; do
    if [[ "$with_openmpi" == __SYSTEM__ ]]; then
      path="$(type -P "$command" || true)"
      if [[ -z "$path" ]]; then
        report_error "--with-openmpi=system could not find $command on PATH."
        return 1
      fi
      # Relative PATH entries must not be reinterpreted from the build directory.
      [[ "$path" == /* ]] || path="${PWD}/${path}"
    else
      path="$with_openmpi/bin/$command"
    fi
    tools+=("$path")
  done
  check_cuda_aware_openmpi "${tools[@]}" || return 1
  export CUDA_MPI_MPICXX="${tools[0]}" CUDA_MPI_MPIRUN="${tools[1]}"
  export CUDA_MPI_MPICC="${tools[2]}" CUDA_MPI_MPIFC="${tools[3]}"
}

cuda_mpi_install_identity() {
  local path resolved digest
  printf 'MPI=%q\nCUDA_TOOLKIT=%q\nGPU_ARCH=%q\n' "$with_openmpi" "$CUDA_PATH" "$ARCH_NUM"
  [[ -z "$CUDA_MPI_LIBDIR" ]] || printf 'MPI_LIBDIR=%q\n' "$CUDA_MPI_LIBDIR"
  for path in "$CUDA_MPI_MPICXX" "$CUDA_MPI_MPIRUN" "$CUDA_MPI_MPICC" "$CUDA_MPI_MPIFC"; do
    resolved="$(readlink -f -- "$path")" || return 1
    digest="$(sha256sum <"$resolved")" || return 1
    printf 'MPI_TOOL=%q %q %s\n' "$path" "$resolved" "${digest%% *}"
  done
}

guard_cuda_mpi_install_dir() {
  [[ "$PACK_RUN" != __TRUE__ ]] || return 0
  local record="$INSTALLDIR/cuda-mpi-config" identity="" artifact conflict=no
  if [[ "$ENABLE_CUDA_MPI" == __TRUE__ ]]; then
    if ! identity="$(cuda_mpi_install_identity)"; then
      report_error "Could not fingerprint the selected CUDA-aware MPI configuration."
      return 1
    fi
  fi
  if [[ -f "$record" ]]; then
    [[ "$identity" == "$(<"$record")" ]] || conflict=yes
  elif [[ "$ENABLE_CUDA_MPI" == __TRUE__ ]]; then
    for artifact in "$INSTALLDIR"/{openmpi,mpich,intelmpi,scalapack,elpa,fftw}-*; do
      if [[ -d "$artifact" ]]; then
        conflict=yes
        break
      fi
    done
  fi
  if [[ "$conflict" == yes ]]; then
    report_error "MPI configuration differs from existing build artifacts in $INSTALLDIR. Use a clean toolchain installation directory."
    return 1
  fi
  if [[ "$ENABLE_CUDA_MPI" == __TRUE__ && "$(config_get dry_run)" != __TRUE__ ]]; then
    mkdir -p "$INSTALLDIR"
    local record_tmp
    record_tmp="$(mktemp "${record}.XXXXXX")"
    printf '%s\n' "$identity" >"$record_tmp"
    mv -f -- "$record_tmp" "$record"
  fi
}

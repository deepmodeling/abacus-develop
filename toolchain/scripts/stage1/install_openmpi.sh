#!/bin/bash -e

# TODO: Review and if possible fix shellcheck errors.
# shellcheck disable=all

[ "${BASH_SOURCE[0]}" ] && SCRIPT_NAME="${BASH_SOURCE[0]}" || SCRIPT_NAME=$0
SCRIPT_DIR="$(cd "$(dirname "$SCRIPT_NAME")/.." && pwd -P)"

# Load centralized version management
source "${SCRIPT_DIR}"/package_versions.sh

# Load OpenMPI package variables with version suffix support
# Check for version configuration from environment or individual package setting
version_suffix=""
if [[ -n "${ABACUS_TOOLCHAIN_PACKAGE_VERSIONS}" ]]; then
  # Check for individual package version override
  if echo "${ABACUS_TOOLCHAIN_PACKAGE_VERSIONS}" | grep -q "openmpi:alt"; then
    version_suffix="alt"
  elif echo "${ABACUS_TOOLCHAIN_PACKAGE_VERSIONS}" | grep -q "openmpi:main"; then
    version_suffix="main"
  fi
fi
# Fall back to global version suffix if no individual setting
if [[ -z "$version_suffix" && -n "${ABACUS_TOOLCHAIN_VERSION_SUFFIX}" ]]; then
  version_suffix="${ABACUS_TOOLCHAIN_VERSION_SUFFIX}"
fi
# Load package variables with appropriate version
load_package_vars "openmpi" "$version_suffix"
openmpi_pkg="openmpi-${openmpi_ver}.tar.bz2"

source "${SCRIPT_DIR}"/common_vars.sh
source "${SCRIPT_DIR}"/tool_kit.sh
source "${SCRIPT_DIR}"/signal_trap.sh
source "${INSTALLDIR}"/toolchain.conf
source "${INSTALLDIR}"/toolchain.env

[ ${MPI_MODE} != "openmpi" ] && exit 0
[ -f "${BUILDDIR}/setup_openmpi" ] && rm "${BUILDDIR}/setup_openmpi"

source_cuda_mpi=no
configure_args=()
if [[ "${ENABLE_CUDA_MPI:-}" == __TRUE__ && "$with_openmpi" == __INSTALL__ ]]; then
  if [[ "$openmpi_ver" != 5.* ]]; then
    report_error "Building CUDA-aware Open MPI requires Open MPI 5."
    exit 1
  fi
  source_cuda_mpi=yes
  if [[ "$PACK_RUN" != __TRUE__ ]]; then
    if [[ -z "${CUDA_MPI_UCX_ROOT:-}" || -z "${CUDA_MPI_UCX_LIBDIR:-}" ]]; then
      report_error "Run the UCX installation step before building CUDA-aware Open MPI."
      exit 1
    fi
    configure_args=(
      "--with-cuda=${CUDA_PATH}"
      "--with-ucx=${CUDA_MPI_UCX_ROOT}"
      "--with-ucx-libdir=${CUDA_MPI_UCX_LIBDIR}"
      # The UCX PML uses UCP for CUDA buffers, so the separate UCT BTL is unnecessary.
      --enable-mca-no-build=btl-uct
    )
    for cuda_libdir in "$CUDA_PATH"/lib{64,}/stubs "$CUDA_PATH"/targets/*/lib/stubs; do
      if [[ -f "$cuda_libdir/libcuda.so" ]]; then
        configure_args+=("--with-cuda-libdir=$cuda_libdir")
        break
      fi
    done
    prepend_path LD_LIBRARY_PATH "$CUDA_MPI_UCX_LIBDIR"
  fi
elif [[ -n "${EXTRA_CONFIGURE_FLAGS:-}" ]]; then
  read -r -a configure_args <<<"${EXTRA_CONFIGURE_FLAGS//$'\n'/ }"
fi

write_install_lock=no
OPENMPI_CFLAGS=""
OPENMPI_LDFLAGS=""
OPENMPI_LIBS=""
! [ -d "${BUILDDIR}" ] && mkdir -p "${BUILDDIR}"
cd "${BUILDDIR}"

case "${with_openmpi}" in
  __INSTALL__)
    echo "==================== Installing OpenMPI ===================="
    pkg_install_dir="${INSTALLDIR}/openmpi-${openmpi_ver}"
    mpi_libdir="${pkg_install_dir}/lib"
    install_lock_file="${pkg_install_dir}/install_successful"
    url="https://download.open-mpi.org/release/open-mpi/v${openmpi_ver%.*}/${openmpi_pkg}"
    if [[ "$source_cuda_mpi" == yes && "$PACK_RUN" == __TRUE__ ]]; then
      retrieve_package "$openmpi_sha256" "$openmpi_pkg" "$url"
      exit 0
    fi
    if verify_checksums "${install_lock_file}"; then
      echo "openmpi-${openmpi_ver} is already installed, skipping it."
    else
      if [[ "$source_cuda_mpi" == yes ]] && { [[ -f "$install_lock_file" ]] ||
        grep -Fq "$pkg_install_dir/bin" "$INSTALLDIR/setup" 2>/dev/null; }; then
        report_error "Use a clean toolchain installation directory to rebuild CUDA-aware Open MPI."
        exit 1
      fi
      retrieve_package "${openmpi_sha256}" "${openmpi_pkg}" "${url}"
      if [ "${PACK_RUN}" = "__TRUE__" ]; then
        echo "--pack-run mode specified, skip installation"
        exit 0
      fi
      echo "Installing from scratch into ${pkg_install_dir}"
      [ -d openmpi-${openmpi_ver} ] && rm -rf openmpi-${openmpi_ver}
      tar -xjf ${openmpi_pkg}
      cd openmpi-${openmpi_ver}
      if [ "${SYSTEM_ARCH}" = "x86_64" ]; then
        # can have issue with older glibc libraries, in which case
        # we need to add the -fgnu89-inline to CFLAGS. We can check
        # the version of glibc using ldd --version, as ldd is part of
        # glibc package
        glibc_version=$(ldd --version | awk '/ldd/{print $NF}')
        glibc_major_ver=${glibc_version%%.*}
        glibc_minor_ver=${glibc_version##*.}
        if [ $glibc_major_ver -lt 2 ] ||
          [ $glibc_major_ver -eq 2 -a $glibc_minor_ver -lt 12 ]; then
          CFLAGS="${CFLAGS} -fgnu89-inline"
        fi
      fi

      # Notice for RHEL8 refer https://github.com/open-mpi/ompi/issues/13103

      # OpenMPI 5.0 only supports PMIx
      # PMI support is required for Slurm, but not for other schedulers
      # default not use
      # for OpenMPI 4.1 with pmi slurm, we can open this setting manually
      #   if [ $(command -v srun) ]; then
      #     echo "Slurm installation found. OpenMPI will be configured with --with-pmi."
      #     EXTRA_CONFIGURE_FLAGS="--with-pmi"
      #   else
      #     EXTRA_CONFIGURE_FLAGS=""
      #   fi
      ./configure \
        CC=gcc \
        CXX=g++ \
        FC=gfortran \
        F77=gfortran \
        CFLAGS="${CFLAGS}" \
        --prefix=${pkg_install_dir} \
        --libdir="${mpi_libdir}" \
        --with-libevent=internal \
        "${configure_args[@]}" \
        > configure.log 2>&1 || { tail -n "${LOG_LINES}" configure.log; exit 1; }
      make -j "$(get_nprocs)" > make.log 2>&1 || { tail -n "${LOG_LINES}" make.log; exit 1; }
      make -j "$(get_nprocs)" install > install.log 2>&1 || { tail -n "${LOG_LINES}" install.log; exit 1; }
      cd ..
      write_install_lock=yes
    fi
    if [ "${PACK_RUN}" = "__TRUE__" ]; then
      echo "--pack-run mode specified, skip system check"
    else
      check_dir "${pkg_install_dir}/bin"
      check_dir "${mpi_libdir}"
      check_dir "${pkg_install_dir}/include"
      check_install ${pkg_install_dir}/bin/mpiexec "openmpi" && MPIRUN="${pkg_install_dir}/bin/mpiexec" || exit 1
      check_install ${pkg_install_dir}/bin/mpicc "openmpi" && MPICC="${pkg_install_dir}/bin/mpicc" || exit 1
      check_install ${pkg_install_dir}/bin/mpicxx "openmpi" && MPICXX="${pkg_install_dir}/bin/mpicxx" || exit 1
      check_install ${pkg_install_dir}/bin/mpifort "openmpi" && MPIFC="${pkg_install_dir}/bin/mpifort" || exit 1
      MPIFORT="${MPIFC}"
      MPIF77="${MPIFC}"
      OPENMPI_CFLAGS="-I'${pkg_install_dir}/include'"
      OPENMPI_LDFLAGS="-L'${mpi_libdir}' -Wl,-rpath,'${mpi_libdir}'"
    fi
    ;;
  __SYSTEM__)
    echo "==================== Finding OpenMPI from system paths ===================="
    if [ "${PACK_RUN}" = "__TRUE__" ]; then
      echo "--pack-run mode specified, skip system check"
      exit 0
    fi
    check_command mpiexec "openmpi" && MPIRUN="$(command -v mpiexec)"
    check_command mpicc "openmpi" && MPICC="$(command -v mpicc)" || exit 1
    check_command mpicxx "openmpi" && MPICXX="$(command -v mpicxx)" || exit 1
    check_command mpifort "openmpi" && MPIFC="$(command -v mpifort)" || exit 1
    MPIFORT="${MPIFC}"
    MPIF77="${MPIFC}"
    ;;
  __DONTUSE__)
    # Nothing to do
    ;;
  *)
    echo "==================== Linking OpenMPI to user paths ===================="
    if [ "${PACK_RUN}" = "__TRUE__" ]; then
      echo "--pack-run mode specified, skip system check"
      exit 0
    fi
    pkg_install_dir="${with_openmpi}"
    mpi_libdir="${pkg_install_dir}/lib"
    if [[ ( ! -e "${mpi_libdir}/libmpi.so" && -e "${pkg_install_dir}/lib64/libmpi.so" ) ||
      ( ! -d "${mpi_libdir}" && -d "${pkg_install_dir}/lib64" ) ]]; then
      mpi_libdir="${pkg_install_dir}/lib64"
    fi
    check_dir "${pkg_install_dir}/bin"
    check_dir "${mpi_libdir}"
    check_dir "${pkg_install_dir}/include"
    check_command ${pkg_install_dir}/bin/mpiexec "openmpi" && MPIRUN="${pkg_install_dir}/bin/mpiexec" || exit 1
    check_command ${pkg_install_dir}/bin/mpicc "openmpi" && MPICC="${pkg_install_dir}/bin/mpicc" || exit 1
    check_command ${pkg_install_dir}/bin/mpicxx "openmpi" && MPICXX="${pkg_install_dir}/bin/mpicxx" || exit 1
    check_command ${pkg_install_dir}/bin/mpifort "openmpi" && MPIFC="${pkg_install_dir}/bin/mpifort" || exit 1
    MPIFORT="${MPIFC}"
    MPIF77="${MPIFC}"
    OPENMPI_CFLAGS="-I'${pkg_install_dir}/include'"
    OPENMPI_LDFLAGS="-L'${mpi_libdir}' -Wl,-rpath,'${mpi_libdir}'"
    ;;
esac
if [ "${PACK_RUN}" = "__TRUE__" ]; then
  echo "--pack-run mode specified, skip env setting"
else
  if [ "${with_openmpi}" != "__DONTUSE__" ]; then
    if [[ "${ENABLE_CUDA_MPI:-}" == __TRUE__ ]]; then
      if [[ "$source_cuda_mpi" == yes ]]; then
        prepend_path LD_LIBRARY_PATH "$mpi_libdir"
      fi
      mpi_build_info=$(check_cuda_aware_openmpi "$MPICXX" "${MPIRUN:-}" "$MPICC" "$MPIFC") || exit 1
      if [[ "$source_cuda_mpi" == yes ]] && ! grep -Fq 'mca:pml:ucx:version:' <<<"$mpi_build_info"; then
        report_error "Selected Open MPI does not report the UCX PML."
        exit 1
      fi
      cuda_root="$(resolve_cuda_mpi_toolkit)" || exit 1
      mpi_wrapper=$(readlink -f -- "$MPICXX")
    fi
    if [[ "$write_install_lock" == yes ]]; then
      write_checksums "$install_lock_file" "$SCRIPT_DIR/stage1/install_openmpi.sh"
    fi
    # check openmpi version as reported by mpiexec
    raw_version=$("${MPIRUN:-mpiexec}" --version 2>&1 |
      sed -nE 's/.*\((Open MPI|OpenRTE)\)[[:space:]]+([0-9]+(\.[0-9]+)+).*/\2/p' | head -n 1)
    major_version=$(echo ${raw_version} | cut -d '.' -f 1)
    minor_version=$(echo ${raw_version} | cut -d '.' -f 2)
    OPENMPI_BINDING_POLICY_ENV="export OMPI_MCA_hwloc_base_binding_policy=none"
    if [[ "${major_version}" =~ ^[0-9]+$ && "${major_version}" -ge 5 ]]; then
      OPENMPI_BINDING_POLICY_ENV="export PRTE_MCA_hwloc_default_binding_policy=none"
    fi
    OPENMPI_LIBS=""
    # grab additional runtime libs (for C/C++) from the mpicxx wrapper,
    # and remove them from the LDFLAGS if present
    for lib in $("${MPICXX}" --showme:libs); do
      OPENMPI_LIBS+=" -l${lib}"
      OPENMPI_LDFLAGS="${OPENMPI_LDFLAGS//-l${lib}/}"
    done
    cat << EOF > "${BUILDDIR}/setup_openmpi"
export MPI_MODE="${MPI_MODE}"
export MPIRUN="${MPIRUN}"
export MPICC="${MPICC}"
export MPICXX="${MPICXX}"
export MPIFC="${MPIFC}"
export MPIFORT="${MPIFORT}"
export MPIF77="${MPIF77}"
${OPENMPI_BINDING_POLICY_ENV}
export OPENMPI_CFLAGS="${OPENMPI_CFLAGS}"
export OPENMPI_LDFLAGS="${OPENMPI_LDFLAGS}"
export OPENMPI_LIBS="${OPENMPI_LIBS}"
export MPI_CFLAGS="${OPENMPI_CFLAGS}"
export MPI_LDFLAGS="${OPENMPI_LDFLAGS}"
export MPI_LIBS="${OPENMPI_LIBS}"
export CP_DFLAGS="\${CP_DFLAGS} IF_MPI(-D__parallel|)"
# For proper mpi_f08 support, we need at least GCC version 9 (asynchronous keyword)
# Other compilers should work
        if ! [ "$(gfortran -dumpversion | cut -d. -f1)" -lt 9 ]; then
            export CP_DFLAGS="\${CP_DFLAGS} IF_MPI(-D__MPI_F08|)"
        fi
export CP_CFLAGS="\${CP_CFLAGS} IF_MPI(${OPENMPI_CFLAGS}|)"
export CP_LDFLAGS="\${CP_LDFLAGS} IF_MPI(${OPENMPI_LDFLAGS}|)"
export CP_LIBS="\${CP_LIBS} IF_MPI(${OPENMPI_LIBS}|)"
EOF
    if [[ "$source_cuda_mpi" == yes ]]; then
      printf 'prepend_path PATH %q\nprepend_path LD_LIBRARY_PATH %q\n' \
        "$CUDA_MPI_UCX_ROOT/bin" "$CUDA_MPI_UCX_LIBDIR" >>"${BUILDDIR}/setup_openmpi"
    fi
    if [ "${with_openmpi}" != "__SYSTEM__" ]; then
      cat << EOF >> "${BUILDDIR}/setup_openmpi"
prepend_path PATH "${pkg_install_dir}/bin"
prepend_path LD_LIBRARY_PATH "${mpi_libdir}"
prepend_path LD_RUN_PATH "${mpi_libdir}"
prepend_path LIBRARY_PATH "${mpi_libdir}"
prepend_path CPATH "${pkg_install_dir}/include"
EOF
    fi
    filter_setup "${BUILDDIR}/setup_openmpi" ${SETUPFILE}
    if [[ "${ENABLE_CUDA_MPI:-}" == __TRUE__ ]]; then
      # Keep quoted CUDA paths intact when copying exports to the public setup.
      printf 'export ABACUS_TOOLCHAIN_CUDA_MPI=ON\nexport ABACUS_TOOLCHAIN_CUDA_ROOT=%q\nexport ABACUS_TOOLCHAIN_CUDA_ARCH=%q\nexport ABACUS_TOOLCHAIN_MPICXX=%q\nexport CUDA_PATH=%q\n' \
        "${cuda_root}" "${ARCH_NUM}" "$mpi_wrapper" "${cuda_root}" | tee -a "${SETUPFILE}" >>"${BUILDDIR}/setup_openmpi"
    fi
  fi

  # ----------------------------------------------------------------------
  # Suppress reporting of known leaks
  # ----------------------------------------------------------------------
  cat << EOF >> ${INSTALLDIR}/valgrind.supp
{
   <BuggyOpenMPI_1>
   Memcheck:Leak
   ...
   fun:*alloc
   ...
   fun:ompi_mpi_init
}
{
   <BuggyOpenMPI_2>
   Memcheck:Leak
   ...
   fun:*alloc
   ...
   fun:ompi_mpi_finalize
}
{
   <BuggyOpenMPI_3>
   Memcheck:Leak
   ...
   fun:malloc
   fun:opal_free_list_grow_st
   ...
   fun:mpi_alloc_mem
}
{
   <BuggyOpenMPI_4>
   Memcheck:Leak
   ...
   fun:malloc
   ...
   fun:progress_engine
   ...
   fun:clone
}
{
   <BuggyOpenMPI_5>
   Memcheck:Leak
   ...
   fun:malloc
   ...
   fun:query_2_0_0
   ...
   fun:ompi_comm_activate
}
EOF
  cat << EOF >> ${INSTALLDIR}/lsan.supp
# leaks related to OpenMPI
leak:query_2_0_0
leak:ompi_init_f
leak:ompi_finalize_f
leak:ompi_file_open_f
leak:progress_engine
leak:__GI___strdup
EOF
fi

load "${BUILDDIR}/setup_openmpi"
write_toolchain_env "${INSTALLDIR}"

cd "${ROOTDIR}"
report_timing "openmpi"

#!/bin/bash -e
#SBATCH -J build_abacus_gnu
#SBATCH -N 1
#SBATCH -n 16
#SBATCH -o install.log
#SBATCH -e install.err

# Build ABACUS by gnu-toolchain

# load system env modules at first

ABACUS_DIR=..
TOOL=$(pwd)
INSTALL_DIR="${TOOL}/install"
unset ABACUS_TOOLCHAIN_CUDA_MPI ABACUS_TOOLCHAIN_CUDA_ROOT ABACUS_TOOLCHAIN_CUDA_ARCH
source "${INSTALL_DIR}/setup"
cd "${ABACUS_DIR}"
ABACUS_DIR=$(pwd)

BUILD_DIR=build_abacus_gnu

PREFIX="${ABACUS_DIR}"
SCALAPACK="${SCALAPACK_ROOT}/lib"
FFTW3="${FFTW_ROOT}"
LIBRI="${LIBRI_ROOT}"
LIBCOMM="${LIBCOMM_ROOT}"
USE_CUDA=OFF   # set ON to enable gpu-abacus without CUDA-aware MPI
ENABLE_NEP=OFF # set ON to enable NEP
# LIBTORCH="${INSTALL_DIR}/libtorch-2.1.2/share/cmake/Torch"
# LIBNPY="${INSTALL_DIR}/libnpy-1.0.1/include"
# DEEPMD="${HOME}/apps/anaconda3/envs/deepmd" #

NUM_JOBS="$(nproc)"
while [[ $# -gt 0 ]]; do
  case "${1}" in
    -j)
      if [[ -n "${2}" && "${2}" =~ ^[0-9]+$ ]]; then
        NUM_JOBS="${2}"
        shift 2
      else
        echo "ERROR: -j requires a number argument"
        exit 1
      fi
      ;;
    -j[0-9]*)
      NUM_JOBS="${1#-j}"
      shift
      ;;
    *)
      echo "ERROR: Unsupported argument: ${1}" >&2
      echo "Usage: ${0} [-j N|-jN]" >&2
      exit 1
      ;;
  esac
done

mpi_cxx=mpicxx
cuda_mpi_args=()
if [[ ${ABACUS_TOOLCHAIN_CUDA_MPI:-OFF} == ON ]]; then
  cuda_root=${ABACUS_TOOLCHAIN_CUDA_ROOT:-}
  cuda_arch=${ABACUS_TOOLCHAIN_CUDA_ARCH:-}
  if [[ "$cuda_root" != /* || ! -x "$cuda_root/bin/nvcc" || ! -r "$cuda_root/include/cuda.h" ||
    ! "$cuda_arch" =~ ^[1-9][0-9]*$ ]]; then
    echo "ERROR: CUDA-aware MPI setup must provide a CUDA Toolkit and numeric GPU architecture. Rerun the toolchain." >&2
    exit 1
  fi
  # A reused setup may point at an MPI installation that has since changed.
  source "${TOOL}/scripts/lib/openmpi_cuda.sh"
  check_cuda_aware_openmpi "${MPICXX:-}" "${MPIRUN:-}" "${MPICC:-}" "${MPIFC:-}" || exit 1
  mpi_cxx=$MPICXX
  USE_CUDA=ON
  cuda_mpi_args=(
    -DUSE_CUDA_MPI=ON
    "-DMPIEXEC_EXECUTABLE=${MPIRUN}"
    "-DCUDAToolkit_ROOT=${cuda_root}"
    "-DCMAKE_CUDA_COMPILER=${cuda_root}/bin/nvcc"
    "-DCMAKE_CUDA_ARCHITECTURES=${cuda_arch}"
  )
fi

cmake_args=(
  -B "${BUILD_DIR}"
  -DCMAKE_INSTALL_PREFIX="${PREFIX}"
  -DCMAKE_CXX_COMPILER=g++
  "-DMPI_CXX_COMPILER=${mpi_cxx}"
  -DSCALAPACK_DIR="${SCALAPACK}"
  -DFFTW3_DIR="${FFTW3}"
  -DENABLE_LCAO=ON
  -DENABLE_LIBXC=ON
  -DENABLE_OPENMP=ON
  -DENABLE_ELPA=ON
  -DENABLE_DFTD4=ON
  -DENABLE_JSON=ON
  -DENABLE_LIBRI=ON
  -DLIBRI_DIR="${LIBRI}"
  -DLIBCOMM_DIR="${LIBCOMM}"
  -DUSE_CUDA="${USE_CUDA}"
  -DENABLE_NEP="${ENABLE_NEP}"
  # -DTorch_DIR="${LIBTORCH}"
  # -DDeePMD_DIR="${DEEPMD}"
  # -DENABLE_MLALGO=1
  # -DCMAKE_CUDA_COMPILER=/path/to/cuda/bin/nvcc
  # -Dlibnpy_INCLUDE_DIR="${LIBNPY}"
  # -DENABLE_CUSOLVERMP=ON
  "${cuda_mpi_args[@]}"
)

rm -rf "${BUILD_DIR}"
cmake "${cmake_args[@]}"

cmake --build "${BUILD_DIR}" --target install -j "${NUM_JOBS}"

# generate abacus_env.sh
cat << EOF > "${TOOL}/abacus_env.sh"
#!/bin/bash
source "${INSTALL_DIR}/setup"
export PATH="${PREFIX}/bin":\${PATH}
EOF

# generate information
cat << EOF
========================== usage =========================
Done!
To use the installed ABACUS version
You need to source "${TOOL}/abacus_env.sh" first !
EOF

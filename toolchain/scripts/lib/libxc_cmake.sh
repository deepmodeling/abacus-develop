#!/bin/bash

# The stage 3 installer records the architecture only for a CUDA build.
if [[ -n "${LIBXC_CUDA_ARCH:-}" ]]; then
  cmake_args+=(
    -DUSE_CUDA=ON
    -DCMAKE_CUDA_ARCHITECTURES="${LIBXC_CUDA_ARCH}"
    -DENABLE_LIBXC_CUDA=ON
    -DLibxc_DIR="${LIBXC_ROOT}/lib/cmake/Libxc"
  )
else
  cmake_args+=(-DUSE_CUDA="${USE_CUDA}" -DENABLE_LIBXC_CUDA=OFF)
fi

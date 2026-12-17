# To build this Dockerfile, run `docker build -t abacus - < Dockerfile.gnu`.
# Build without cloning the repo by `docker build https://github.com/deepmodeling/abacus-develop.git#develop -f Dockerfile.intel`,
# Alternatively, pull the image with `docker pull ghcr.io/deepmodeling/abacus-intel:latest`.
# Also available at `docker pull registry.dp.tech/deepmodeling/abacus-intel:latest`.
# Available image names: abacus-gnu, abacus-intel, abacus-cuda

# Docker images are aimed for evaluating ABACUS.
# For production use, please compile ABACUS from source code and run in bare-metal for a better performace.

# License note: ABACUS source code is licensed under LGPL-3.0, while the
# prebuilt binary in this image links GPL-2.0-or-later FFTW3 (and CeCILL-C
# PT-SCOTCH via libscotchparmetis-dev rather than non-free ParMETIS), so the
# combined binary distributed in this image is governed by GPL-3.0-or-later.
# The full ABACUS source tree and both LICENSE (LGPL-3.0) and COPYING (GPL-3.0)
# are retained in the image.

FROM ubuntu:24.04
RUN apt update && apt install -y --no-install-recommends \
    libopenblas-openmp-dev liblapack-dev libscalapack-mpi-dev libelpa-dev libfftw3-dev libcereal-dev \
    libxc-dev libgtest-dev libgmock-dev libbenchmark-dev python3-numpy nlohmann-json3-dev \
    bc cmake git g++ make time sudo unzip vim wget gfortran ca-certificates \
    libmetis-dev libscotchparmetis-dev && \
    rm -rf /var/lib/apt/lists/*
    # If you wish to use the LLVM compiler, replace 'g++' above with 'clang libomp-dev'.

ENV TERM=xterm-256color \
    OMPI_ALLOW_RUN_AS_ROOT=1 OMPI_ALLOW_RUN_AS_ROOT_CONFIRM=1 OMPI_MCA_btl_vader_single_copy_mechanism=none
    # The above environment variables are for using OpenMPI in Docker.

RUN git clone https://github.com/llohse/libnpy.git && \
    cp libnpy/include/npy.hpp /usr/local/include && \
    rm -r libnpy

RUN wget https://download.pytorch.org/libtorch/cpu/libtorch-cxx11-abi-shared-with-deps-2.0.0%2Bcpu.zip \
        --quiet -O libtorch.zip && \
    unzip -q libtorch.zip -d /opt && rm libtorch.zip

ENV CMAKE_PREFIX_PATH=/opt/libtorch/share/cmake

# SuperLU_dist (built against CeCILL-C PT-SCOTCH ParMETIS wrapper instead of non-free ParMETIS)
ARG SuperLU_DIST_VERSION=7.2.0
RUN wget --quiet https://github.com/xiaoyeli/superlu_dist/archive/refs/tags/v${SuperLU_DIST_VERSION}.tar.gz \
        -O /tmp/superlu_dist.tar.gz && \
    mkdir -p /tmp/superlu_dist && \
    tar -xzf /tmp/superlu_dist.tar.gz -C /tmp/superlu_dist --strip-components=1 && \
    MULTIARCH="$(gcc -print-multiarch)" && \
    cmake -S /tmp/superlu_dist -B /tmp/superlu_dist/build \
        -Denable_openmp=ON \
        -Denable_tests=OFF \
        -Denable_examples=OFF \
        -DTPL_ENABLE_INTERNAL_BLASLIB=OFF \
        -DTPL_PARMETIS_LIBRARIES="/usr/lib/${MULTIARCH}/libparmetis.so;/usr/lib/${MULTIARCH}/libmetis.so" \
        -DTPL_PARMETIS_INCLUDE_DIRS="/usr/include/parmetis;/usr/include" && \
    cmake --build /tmp/superlu_dist/build --target install -j $(nproc) && \
    rm -rf /tmp/superlu_dist

# PEXSI
ARG PEXSI_VERSION=2.0.0
RUN wget --quiet https://github.com/HPC-AI-Team/pexsi/archive/refs/tags/v${PEXSI_VERSION}.tar.gz \
        -O /tmp/pexsi.tar.gz && \
    mkdir -p /tmp/pexsi && \
    tar -xzf /tmp/pexsi.tar.gz -C /tmp/pexsi --strip-components=1 && \
    cmake -S /tmp/pexsi -B /tmp/pexsi/build \
        -DPEXSI_ENABLE_OPENMP=ON \
        -DParMETIS_INCLUDE_DIR="/usr/include/parmetis" && \
    cmake --build /tmp/pexsi/build --target install -j $(nproc) && \
    rm -rf /tmp/pexsi

ADD https://api.github.com/repos/deepmodeling/abacus-develop/git/refs/heads/develop /dev/null
    # This will fetch the latest commit info, and store in docker building cache.
    # If there are newer commits, docker build will ignore the cache and build latest codes.

RUN git clone https://github.com/deepmodeling/abacus-develop.git --depth 1 && \
    cd abacus-develop && \
    cmake -B build -DENABLE_MLALGO=ON -DENABLE_PEXSI=ON -DENABLE_LIBXC=ON -DENABLE_LIBRI=ON -DENABLE_JSON=ON && \
    cmake --build build -j $(nproc) && \
    cmake --install build && \
    mkdir -p /usr/local/share/licenses/abacus && \
    for f in LICENSE COPYING; do [ -f "$f" ] && cp "$f" /usr/local/share/licenses/abacus/; done && \
    rm -rf build
    #&& rm -rf abacus-develop

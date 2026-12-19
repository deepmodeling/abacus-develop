#ifndef EXX_BATCH_OP_H
#define EXX_BATCH_OP_H

#include "source_base/module_device/types.h"

#include <complex>

namespace hamilt
{

// Batched elementwise / gather-scatter kernels and batched FFT helpers for
// the n-band inner loop of OperatorEXXPW. All bands of one (iq, m_iband)
// pair are processed with a single kernel launch / batched FFT instead of
// one launch per band. The generic implementation (exx_batch_op.cpp) runs on
// the host with plain loops and FFTW plans; the CUDA explicit
// specializations (kernels/cuda/exx_batch_op.cu) run the same operations on
// the GPU with kernels and cuFFT. Instantiated for std::complex<float> and
// std::complex<double>.

//! Transform a periodic real-space orbital u_{mq}(r) into its time-reversed partner
//! u_{m,-q+G0}(r) = exp(-i G0 . r) conj(u_{mq}(r)) in-place.
template <typename T, typename Device>
void exx_conjugate_source(
    const int nx,
    const int ny,
    const int nz,
    const int nplane,
    const int startz,
    const int shift_x,
    const int shift_y,
    const int shift_z,
    T *data);

//! Scatter the Coulomb kernel once per (k, q), including forward FFT normalization.
template <typename Real, typename Device>
void exx_expand_pot(
    const int npw,
    const int *map,
    const Real *pot,
    const Real scale,
    Real *box);

//! Apply a sparse kernel on the CPU using one band of compact scratch space.
template <typename T>
void exx_compact_pot(
    const int count,
    const int grid,
    const int npw,
    const int *map,
    const typename T::value_type *pot,
    T *scratch,
    T *box);

// out[n*out_stride + ig] += factor / nxyz * box[n*nxyz + box_map[ig]]   (real -> recip, gather + accumulate)
template <typename T, typename Real, typename Device>
void exx_batch_gather_accum(
    const int nbands,
    const int npwk,
    const int nxyz,
    const int *box_map,
    const T *box,
    const Real factor,
    T *out,
    const int out_stride);

// box[n*nxyz + map[ig]] = psi[n*psi_stride + ig]   (scatter PW coefficients into the box; box pre-zeroed)
template <typename T, typename Device>
void exx_batch_scatter_wfc(
    const int nbands,
    const int npwk,
    const int nxyz,
    const int *map,
    const T *psi,
    const int psi_stride,
    T *box);

// Batched in-place 3D complex-to-complex FFT over the (nx, ny, nz) grid,
// batch = nbands transforms with contiguous distance nx*ny*nz, matching the
// layout of cufftPlan3d used in FFT_CUDA.
template <typename T, typename Device>
void exx_batch_fft_plan_create(
    void **plan,
    const int nx,
    const int ny,
    const int nz,
    const int batch);

// forward = FFT_FORWARD, otherwise FFT_BACKWARD (unnormalized, as in FFT_CUDA)
template <typename T, typename Device>
void exx_batch_fft_exec(void *plan, T *data, const bool forward);

template <typename T, typename Device>
void exx_batch_fft_plan_destroy(void **plan);

} // namespace hamilt

#endif // EXX_BATCH_OP_H

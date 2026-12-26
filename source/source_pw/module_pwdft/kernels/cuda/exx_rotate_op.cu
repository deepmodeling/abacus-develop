#include "source_pw/module_pwdft/kernels/exx_rotate_op.h"

#include "source_base/constants.h"
#include "source_base/module_device/device_check.h"
#include "source_base/module_device/types.h"

#include <algorithm>
#include <cmath>
#include <complex>
#include <cstddef>
#include <cuda_runtime.h>
#include <thrust/complex.h>

namespace hamilt
{
namespace
{
constexpr int ROT_BLOCK_DIM = 256;
constexpr std::size_t ROT_MAX_BLOCKS = 65535u;

__device__ int wrap_grid_idx(const int idx, const int dim)
{
    const int rem = idx % dim;
    return rem < 0 ? rem + dim : rem;
}

template <typename FPTYPE>
__global__ void conj_real_kernel(
    const thrust::complex<FPTYPE>* in,
    thrust::complex<FPTYPE>* out,
    const std::size_t nxyz)
{
    const std::size_t first = static_cast<std::size_t>(blockIdx.x) * blockDim.x + threadIdx.x;
    const std::size_t stride = static_cast<std::size_t>(blockDim.x) * gridDim.x;
    for (std::size_t ir = first; ir < nxyz; ir += stride)
    {
        out[ir] = thrust::conj(in[ir]);
    }
}

template <typename FPTYPE>
__global__ void rot_real_kernel(
    const thrust::complex<FPTYPE>* in,
    thrust::complex<FPTYPE>* out,
    const std::size_t nxyz,
    const int nx,
    const int ny,
    const int nz,
    const bool time_reversal,
    const double two_pi,
    const double e11,
    const double e12,
    const double e13,
    const double e21,
    const double e22,
    const double e23,
    const double e31,
    const double e32,
    const double e33,
    const double tx,
    const double ty,
    const double tz,
    const double rep_kx,
    const double rep_ky,
    const double rep_kz,
    const double full_kx,
    const double full_ky,
    const double full_kz)
{
    const std::size_t nyz = static_cast<std::size_t>(ny) * static_cast<std::size_t>(nz);
    const double inv_nx = 1.0 / static_cast<double>(nx);
    const double inv_ny = 1.0 / static_cast<double>(ny);
    const double inv_nz = 1.0 / static_cast<double>(nz);
    const double full_sign = time_reversal ? 1.0 : -1.0;

    const std::size_t first = static_cast<std::size_t>(blockIdx.x) * blockDim.x + threadIdx.x;
    const std::size_t stride = static_cast<std::size_t>(blockDim.x) * gridDim.x;
    for (std::size_t ir = first; ir < nxyz; ir += stride)
    {
        const int iz = static_cast<int>(ir % static_cast<std::size_t>(nz));
        const std::size_t ixy = ir / static_cast<std::size_t>(nz);
        const int iy = static_cast<int>(ixy % static_cast<std::size_t>(ny));
        const int ix = static_cast<int>(ixy / static_cast<std::size_t>(ny));

        const double rx = static_cast<double>(ix) * inv_nx;
        const double ry = static_cast<double>(iy) * inv_ny;
        const double rz = static_cast<double>(iz) * inv_nz;

        const double rep_x = rx * e11 + ry * e21 + rz * e31 + tx;
        const double rep_y = rx * e12 + ry * e22 + rz * e32 + ty;
        const double rep_z = rx * e13 + ry * e23 + rz * e33 + tz;

        const int raw_ix = static_cast<int>(llround(rep_x * nx));
        const int raw_iy = static_cast<int>(llround(rep_y * ny));
        const int raw_iz = static_cast<int>(llround(rep_z * nz));
        const int rep_ix = wrap_grid_idx(raw_ix, nx);
        const int rep_iy = wrap_grid_idx(raw_iy, ny);
        const int rep_iz = wrap_grid_idx(raw_iz, nz);
        const std::size_t rep_ir = static_cast<std::size_t>(rep_iz)
                                   + static_cast<std::size_t>(rep_iy) * static_cast<std::size_t>(nz)
                                   + static_cast<std::size_t>(rep_ix) * nyz;

        const double k_dot_rep = rep_kx * rep_x + rep_ky * rep_y + rep_kz * rep_z;
        const double k_dot_full = full_kx * rx + full_ky * ry + full_kz * rz;
        const double phase_arg = two_pi * (k_dot_rep + full_sign * k_dot_full);
        double sin_p = 0.0;
        double cos_p = 0.0;
        sincos(phase_arg, &sin_p, &cos_p);
        const FPTYPE cos_f = static_cast<FPTYPE>(cos_p);
        const FPTYPE sin_f = static_cast<FPTYPE>(sin_p);
        const thrust::complex<FPTYPE> phase(cos_f, sin_f);
        thrust::complex<FPTYPE> psi_rot = phase * in[rep_ir];
        if (time_reversal)
        {
            psi_rot = thrust::conj(psi_rot);
        }
        out[ir] = psi_rot;
    }
}

template <typename FPTYPE>
void launch_conj_gpu(
    const std::complex<FPTYPE>* in,
    std::complex<FPTYPE>* out,
    const std::size_t nxyz)
{
    if (nxyz == 0)
    {
        return;
    }
    const std::size_t raw_blocks = (nxyz + ROT_BLOCK_DIM - 1u) / ROT_BLOCK_DIM;
    const std::size_t blocks = std::min(raw_blocks, ROT_MAX_BLOCKS);
    const int num_blocks = static_cast<int>(blocks);
    const thrust::complex<FPTYPE>* d_in = reinterpret_cast<const thrust::complex<FPTYPE>*>(in);
    thrust::complex<FPTYPE>* d_out = reinterpret_cast<thrust::complex<FPTYPE>*>(out);
    conj_real_kernel<FPTYPE><<<num_blocks, ROT_BLOCK_DIM>>>(d_in, d_out, nxyz);
    CHECK_LAST_CUDA_ERROR("conj_real_kernel");
}

template <typename FPTYPE>
void launch_rot_gpu(
    const int nx,
    const int ny,
    const int nz,
    const ExxRotateParams& params,
    const std::complex<FPTYPE>* in,
    std::complex<FPTYPE>* out)
{
    const std::size_t nxyz = static_cast<std::size_t>(nx) * static_cast<std::size_t>(ny)
                             * static_cast<std::size_t>(nz);
    if (nxyz == 0)
    {
        return;
    }
    const std::size_t raw_blocks = (nxyz + ROT_BLOCK_DIM - 1u) / ROT_BLOCK_DIM;
    const std::size_t blocks = std::min(raw_blocks, ROT_MAX_BLOCKS);
    const int num_blocks = static_cast<int>(blocks);
    const ModuleBase::Matrix3& m = params.gmatrix;
    const thrust::complex<FPTYPE>* d_in = reinterpret_cast<const thrust::complex<FPTYPE>*>(in);
    thrust::complex<FPTYPE>* d_out = reinterpret_cast<thrust::complex<FPTYPE>*>(out);
    const double two_pi = ModuleBase::TWO_PI;
    rot_real_kernel<FPTYPE><<<num_blocks, ROT_BLOCK_DIM>>>(
        d_in,
        d_out,
        nxyz,
        nx,
        ny,
        nz,
        params.time_reversal,
        two_pi,
        m.e11, m.e12, m.e13,
        m.e21, m.e22, m.e23,
        m.e31, m.e32, m.e33,
        params.gtrans.x, params.gtrans.y, params.gtrans.z,
        params.rep_kvec_d.x, params.rep_kvec_d.y, params.rep_kvec_d.z,
        params.full_kvec_d.x, params.full_kvec_d.y, params.full_kvec_d.z);
    CHECK_LAST_CUDA_ERROR("rot_real_kernel");
}
} // namespace

template <>
void exx_conj_real<std::complex<float>, base_device::DEVICE_GPU>(
    const std::complex<float>* in,
    std::complex<float>* out,
    const std::size_t nxyz)
{
    launch_conj_gpu<float>(in, out, nxyz);
}

template <>
void exx_conj_real<std::complex<double>, base_device::DEVICE_GPU>(
    const std::complex<double>* in,
    std::complex<double>* out,
    const std::size_t nxyz)
{
    launch_conj_gpu<double>(in, out, nxyz);
}

template <>
void exx_rot_real<std::complex<float>, base_device::DEVICE_GPU>(
    const int nx,
    const int ny,
    const int nz,
    const ExxRotateParams& params,
    const std::complex<float>* in,
    std::complex<float>* out)
{
    launch_rot_gpu<float>(nx, ny, nz, params, in, out);
}

template <>
void exx_rot_real<std::complex<double>, base_device::DEVICE_GPU>(
    const int nx,
    const int ny,
    const int nz,
    const ExxRotateParams& params,
    const std::complex<double>* in,
    std::complex<double>* out)
{
    launch_rot_gpu<double>(nx, ny, nz, params, in, out);
}

} // namespace hamilt

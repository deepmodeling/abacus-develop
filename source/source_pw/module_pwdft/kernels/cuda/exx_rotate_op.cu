#include "source_pw/module_pwdft/kernels/exx_rotate_op.h"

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
constexpr int ROTATE_THREADS_PER_BLOCK = 256;
constexpr std::size_t ROTATE_MAX_BLOCKS = 65535u;
constexpr double ROTATE_TWO_PI = 6.283185307179586476925286766559;

__device__ int exx_positive_mod(const int value, const int modulus)
{
    const int remainder = value % modulus;
    return remainder < 0 ? remainder + modulus : remainder;
}

template <typename FPTYPE>
__global__ void exx_conjugate_real_kernel(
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
__global__ void exx_rotate_realspace_kernel(
    const thrust::complex<FPTYPE>* in,
    thrust::complex<FPTYPE>* out,
    const std::size_t nxyz,
    const int nx,
    const int ny,
    const int nz,
    const bool time_reversal,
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

        const int rep_ix = exx_positive_mod(static_cast<int>(llround(rep_x * nx)), nx);
        const int rep_iy = exx_positive_mod(static_cast<int>(llround(rep_y * ny)), ny);
        const int rep_iz = exx_positive_mod(static_cast<int>(llround(rep_z * nz)), nz);
        const std::size_t rep_ir = static_cast<std::size_t>(rep_iz)
                                   + static_cast<std::size_t>(rep_iy) * static_cast<std::size_t>(nz)
                                   + static_cast<std::size_t>(rep_ix) * nyz;

        const double phase_arg = ROTATE_TWO_PI
                                 * (rep_kx * rep_x + rep_ky * rep_y + rep_kz * rep_z
                                    + full_sign * (full_kx * rx + full_ky * ry + full_kz * rz));
        double sin_val = 0.0;
        double cos_val = 0.0;
        sincos(phase_arg, &sin_val, &cos_val);
        const thrust::complex<FPTYPE> phase(static_cast<FPTYPE>(cos_val), static_cast<FPTYPE>(sin_val));
        thrust::complex<FPTYPE> value = phase * in[rep_ir];
        if (time_reversal)
        {
            value = thrust::conj(value);
        }
        out[ir] = value;
    }
}

template <typename FPTYPE>
void launch_conjugate_gpu(
    const std::complex<FPTYPE>* in,
    std::complex<FPTYPE>* out,
    const std::size_t nxyz)
{
    if (nxyz == 0)
    {
        return;
    }
    const std::size_t blocks = std::min((nxyz + ROTATE_THREADS_PER_BLOCK - 1u) / ROTATE_THREADS_PER_BLOCK,
                                        ROTATE_MAX_BLOCKS);
    const int num_blocks = static_cast<int>(blocks);
    exx_conjugate_real_kernel<FPTYPE><<<num_blocks, ROTATE_THREADS_PER_BLOCK>>>(
        reinterpret_cast<const thrust::complex<FPTYPE>*>(in),
        reinterpret_cast<thrust::complex<FPTYPE>*>(out),
        nxyz);
    CHECK_LAST_CUDA_ERROR("exx_conjugate_real_kernel");
}

template <typename FPTYPE>
void launch_rotate_gpu(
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
    const std::size_t blocks = std::min((nxyz + ROTATE_THREADS_PER_BLOCK - 1u) / ROTATE_THREADS_PER_BLOCK,
                                        ROTATE_MAX_BLOCKS);
    const int num_blocks = static_cast<int>(blocks);
    const ModuleBase::Matrix3& m = params.gmatrix;
    exx_rotate_realspace_kernel<FPTYPE><<<num_blocks, ROTATE_THREADS_PER_BLOCK>>>(
        reinterpret_cast<const thrust::complex<FPTYPE>*>(in),
        reinterpret_cast<thrust::complex<FPTYPE>*>(out),
        nxyz,
        nx,
        ny,
        nz,
        params.time_reversal,
        m.e11, m.e12, m.e13,
        m.e21, m.e22, m.e23,
        m.e31, m.e32, m.e33,
        params.gtrans.x, params.gtrans.y, params.gtrans.z,
        params.rep_kvec_d.x, params.rep_kvec_d.y, params.rep_kvec_d.z,
        params.full_kvec_d.x, params.full_kvec_d.y, params.full_kvec_d.z);
    CHECK_LAST_CUDA_ERROR("exx_rotate_realspace_kernel");
}
} // namespace

template <>
void exx_conjugate_real<std::complex<float>, base_device::DEVICE_GPU>(
    const std::complex<float>* in,
    std::complex<float>* out,
    const std::size_t nxyz)
{
    launch_conjugate_gpu<float>(in, out, nxyz);
}

template <>
void exx_conjugate_real<std::complex<double>, base_device::DEVICE_GPU>(
    const std::complex<double>* in,
    std::complex<double>* out,
    const std::size_t nxyz)
{
    launch_conjugate_gpu<double>(in, out, nxyz);
}

template <>
void exx_rotate_realspace<std::complex<float>, base_device::DEVICE_GPU>(
    const int nx,
    const int ny,
    const int nz,
    const ExxRotateParams& params,
    const std::complex<float>* in,
    std::complex<float>* out)
{
    launch_rotate_gpu<float>(nx, ny, nz, params, in, out);
}

template <>
void exx_rotate_realspace<std::complex<double>, base_device::DEVICE_GPU>(
    const int nx,
    const int ny,
    const int nz,
    const ExxRotateParams& params,
    const std::complex<double>* in,
    std::complex<double>* out)
{
    launch_rotate_gpu<double>(nx, ny, nz, params, in, out);
}

} // namespace hamilt

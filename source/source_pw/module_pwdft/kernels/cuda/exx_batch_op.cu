#include "source_pw/module_pwdft/kernels/exx_batch_op.h"

#include <base/macros/macros.h>
#include <cuda_runtime.h>
#include <cufft.h>
#include <math.h>
#include <source_base/constants.h>
#include <source_base/module_device/device_check.h>
#include <thrust/complex.h>

namespace hamilt
{

#define THREADS_PER_BLOCK 256

template <typename T>
struct CufftTraits;

template <>
struct CufftTraits<std::complex<double>>
{
    using cufft_t = cufftDoubleComplex;
    static constexpr cufftType type = CUFFT_Z2Z;
    static cufftResult exec(cufftHandle plan, cufft_t *data, int dir) { return cufftExecZ2Z(plan, data, data, dir); }
};

template <>
struct CufftTraits<std::complex<float>>
{
    using cufft_t = cufftComplex;
    static constexpr cufftType type = CUFFT_C2C;
    static cufftResult exec(cufftHandle plan, cufft_t *data, int dir) { return cufftExecC2C(plan, data, data, dir); }
};

template <typename T>
static void exx_batch_fft_plan_create_gpu(
    void **plan,
    const int nx,
    const int ny,
    const int nz,
    const int batch)
{
    cufftHandle handle;
    int n[3] = {nx, ny, nz};
    CHECK_CUFFT(cufftPlanMany(
        &handle, 3, n, nullptr, 1, 0, // input: contiguous, distance = nx*ny*nz
        nullptr, 1, 0,                // output: same (in-place)
        CufftTraits<T>::type, batch));
    *plan = new cufftHandle(handle);
}

template <typename T>
static void exx_batch_fft_exec_gpu(void *plan, T *data, const bool forward)
{
    cufftHandle handle = *reinterpret_cast<cufftHandle *>(plan);
    CHECK_CUFFT(
        CufftTraits<T>::exec(
            handle, reinterpret_cast<typename CufftTraits<T>::cufft_t *>(data),
            forward ? CUFFT_FORWARD : CUFFT_INVERSE));
}

template <typename T>
static void exx_batch_fft_plan_destroy_gpu(void **plan)
{
    if (*plan != nullptr)
    {
        cufftHandle handle = *reinterpret_cast<cufftHandle *>(plan);
        // no CHECK_CUFFT here: at process teardown the CUDA context may already
        // be gone, in which case cufftDestroy reports CUFFT_INVALID_PLAN; that
        // is harmless and must not abort the run
        cufftDestroy(handle);
        delete reinterpret_cast<cufftHandle *>(*plan);
        *plan = nullptr;
    }
}

template <typename FPTYPE>
__global__ void conjugate_source_kernel(
    const long long n,
    const int ny,
    const int nz,
    const int nplane,
    const int startz,
    const int nx,
    const int shift_x,
    const int shift_y,
    const int shift_z,
    thrust::complex<FPTYPE> *data)
{
    const long long ir = static_cast<long long>(blockIdx.x) * blockDim.x + threadIdx.x;
    if (ir >= n)
    {
        return;
    }
    const thrust::complex<FPTYPE> value = thrust::conj(data[ir]);
    if (shift_x == 0 && shift_y == 0 && shift_z == 0)
    {
        data[ir] = value;
        return;
    }
    const int iz_loc = static_cast<int>(ir % nplane);
    const long long xy = ir / nplane;
    const int iy = static_cast<int>(xy % ny);
    const int ix = static_cast<int>(xy / ny);
    const FPTYPE two_pi = static_cast<FPTYPE>(ModuleBase::TWO_PI);
    const FPTYPE angle = -two_pi * (static_cast<FPTYPE>(shift_x * ix) / static_cast<FPTYPE>(nx)
                                    + static_cast<FPTYPE>(shift_y * iy) / static_cast<FPTYPE>(ny)
                                    + static_cast<FPTYPE>(shift_z * (startz + iz_loc)) / static_cast<FPTYPE>(nz));
    FPTYPE sin_val = 0;
    FPTYPE cos_val = 0;
    sincos(angle, &sin_val, &cos_val);
    data[ir] = thrust::complex<FPTYPE>(cos_val, sin_val) * value;
}

template <typename Real>
__global__ void expand_pot(
    const int npw,
    const int *map,
    const Real *pot,
    const Real scale,
    Real *box)
{
    const int ig = blockIdx.x * blockDim.x + threadIdx.x;
    if (ig < npw)
    {
        box[map[ig]] = pot[ig] * scale;
    }
}

template <class FPTYPE>
__global__ void batch_gather_accum(
    const int nbands,
    const int npwk,
    const int nxyz,
    const int *box_map,
    const thrust::complex<FPTYPE> *box,
    const FPTYPE factor,
    thrust::complex<FPTYPE> *out,
    const int out_stride)
{
    const long long idx = static_cast<long long>(blockIdx.x) * blockDim.x + threadIdx.x;
    if (idx < static_cast<long long>(nbands) * npwk)
    {
        const long long n = idx / npwk;
        const int ig = idx % npwk;
        out[n * out_stride + ig] += factor / static_cast<FPTYPE>(nxyz) * box[n * nxyz + box_map[ig]];
    }
}

template <class FPTYPE>
__global__ void batch_scatter_wfc(
    const int nbands,
    const int npwk,
    const int nxyz,
    const int *map,
    const thrust::complex<FPTYPE> *psi,
    const int psi_stride,
    thrust::complex<FPTYPE> *box)
{
    const long long idx = static_cast<long long>(blockIdx.x) * blockDim.x + threadIdx.x;
    if (idx < static_cast<long long>(nbands) * npwk)
    {
        const long long n = idx / npwk;
        const int ig = idx % npwk;
        box[n * nxyz + map[ig]] = psi[n * psi_stride + ig];
    }
}

static inline int nblocks(const long long n)
{
    return static_cast<int>((n + THREADS_PER_BLOCK - 1) / THREADS_PER_BLOCK);
}

template <typename T>
static void exx_conjugate_source_gpu(
    const int nx,
    const int ny,
    const int nz,
    const int nplane,
    const int startz,
    const int shift_x,
    const int shift_y,
    const int shift_z,
    T *data)
{
    using FPTYPE = typename T::value_type;
    const long long n = static_cast<long long>(nx) * ny * nplane;
    const int num_blocks = nblocks(n);
    thrust::complex<FPTYPE> *ptr = reinterpret_cast<thrust::complex<FPTYPE> *>(data);
    conjugate_source_kernel<FPTYPE><<<num_blocks, THREADS_PER_BLOCK>>>(
        n, ny, nz, nplane, startz, nx, shift_x, shift_y, shift_z, ptr);
    CHECK_LAST_CUDA_ERROR("conjugate_source_kernel");
}

template <>
void exx_conjugate_source<std::complex<double>, base_device::DEVICE_GPU>(
    const int nx,
    const int ny,
    const int nz,
    const int nplane,
    const int startz,
    const int shift_x,
    const int shift_y,
    const int shift_z,
    std::complex<double> *data)
{
    exx_conjugate_source_gpu<std::complex<double>>(
        nx, ny, nz, nplane, startz, shift_x, shift_y, shift_z, data);
}

template <>
void exx_conjugate_source<std::complex<float>, base_device::DEVICE_GPU>(
    const int nx,
    const int ny,
    const int nz,
    const int nplane,
    const int startz,
    const int shift_x,
    const int shift_y,
    const int shift_z,
    std::complex<float> *data)
{
    exx_conjugate_source_gpu<std::complex<float>>(
        nx, ny, nz, nplane, startz, shift_x, shift_y, shift_z, data);
}

template <typename T>
static void exx_batch_scatter_wfc_gpu(
    const int nbands,
    const int npwk,
    const int nxyz,
    const int *map,
    const T *psi,
    const int psi_stride,
    T *box)
{
    using FPTYPE = typename T::value_type;
    batch_scatter_wfc<FPTYPE><<<nblocks(static_cast<long long>(nbands) * npwk), THREADS_PER_BLOCK>>>(
        nbands, npwk, nxyz, map, reinterpret_cast<const thrust::complex<FPTYPE> *>(psi), psi_stride,
        reinterpret_cast<thrust::complex<FPTYPE> *>(box));
    CHECK_CUDA_SYNC();
}

template <typename T, typename Real>
static void exx_batch_gather_accum_gpu(
    const int nbands,
    const int npwk,
    const int nxyz,
    const int *box_map,
    const T *box,
    const Real factor,
    T *out,
    const int out_stride)
{
    using FPTYPE = typename T::value_type;
    batch_gather_accum<FPTYPE><<<nblocks(static_cast<long long>(nbands) * npwk), THREADS_PER_BLOCK>>>(
        nbands, npwk, nxyz, box_map, reinterpret_cast<const thrust::complex<FPTYPE> *>(box),
        static_cast<FPTYPE>(factor), reinterpret_cast<thrust::complex<FPTYPE> *>(out), out_stride);
    CHECK_CUDA_SYNC();
}

// DEVICE_GPU explicit specializations of the API declared in exx_batch_op.h,
// forwarding to the CUDA implementations above.
#define EXX_BATCH_GPU_SPEC(T, Real)                                                                                    \
    template <>                                                                                                        \
    void exx_expand_pot<Real, base_device::DEVICE_GPU>(                                                                \
        const int npw, const int *map, const Real *pot, const Real scale, Real *box)                                   \
    {                                                                                                                  \
        expand_pot<<<nblocks(npw), THREADS_PER_BLOCK>>>(npw, map, pot, scale, box);                                    \
        CHECK_LAST_CUDA_ERROR("expand_pot");                                                                           \
    }                                                                                                                  \
    template <>                                                                                                        \
    void exx_batch_gather_accum<T, Real, base_device::DEVICE_GPU>(                                                     \
        const int nbands, const int npwk, const int nxyz, const int *box_map, const T *box, const Real factor, T *out, \
        const int out_stride)                                                                                          \
    {                                                                                                                  \
        exx_batch_gather_accum_gpu<T, Real>(nbands, npwk, nxyz, box_map, box, factor, out, out_stride);                \
    }                                                                                                                  \
    template <>                                                                                                        \
    void exx_batch_scatter_wfc<T, base_device::DEVICE_GPU>(                                                            \
        const int nbands, const int npwk, const int nxyz, const int *map, const T *psi, const int psi_stride, T *box)  \
    {                                                                                                                  \
        exx_batch_scatter_wfc_gpu<T>(nbands, npwk, nxyz, map, psi, psi_stride, box);                                   \
    }                                                                                                                  \
    template <>                                                                                                        \
    void exx_batch_fft_plan_create<T, base_device::DEVICE_GPU>(                                                        \
        void **plan, const int nx, const int ny, const int nz, const int batch)                                        \
    {                                                                                                                  \
        exx_batch_fft_plan_create_gpu<T>(plan, nx, ny, nz, batch);                                                     \
    }                                                                                                                  \
    template <>                                                                                                        \
    void exx_batch_fft_exec<T, base_device::DEVICE_GPU>(void *plan, T *data, const bool forward)                       \
    {                                                                                                                  \
        exx_batch_fft_exec_gpu<T>(plan, data, forward);                                                                \
    }                                                                                                                  \
    template <>                                                                                                        \
    void exx_batch_fft_plan_destroy<T, base_device::DEVICE_GPU>(void **plan)                                           \
    {                                                                                                                  \
        exx_batch_fft_plan_destroy_gpu<T>(plan);                                                                       \
    }

EXX_BATCH_GPU_SPEC(std::complex<double>, double)
EXX_BATCH_GPU_SPEC(std::complex<float>, float)

} // namespace hamilt

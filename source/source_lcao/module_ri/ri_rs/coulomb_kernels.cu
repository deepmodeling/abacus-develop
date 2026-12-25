#include "kernels.h"

#include <cublas_v2.h>
#include <cuda_runtime.h>
#include <cub/block/block_reduce.cuh>
#include <stdexcept>

namespace
{
// Bloch columns are conjugated, interleaved complex samples. Gamma uses
// two consecutive real columns with the original, unconjugated phase.
template<bool bloch>
__device__ void fourier_components(int i, int k, int rows, const double* values, double& re, double& im)
{
    const size_t j = i + size_t(2 * k) * rows;
    const size_t index = bloch ? i + j : j;
    re = values[index];
    im = bloch ? -values[index + 1] : values[index + rows];
}

// Each descriptor maps one block-cyclic auxiliary index to its orbital
// within a species. Translations affect only the complex phase.
template<bool bloch>
__global__ void fourier_sample(int count, int stride, const double* waves,
                               const double* orbitals, double* chi)
{
    const int i = blockIdx.x * blockDim.x + threadIdx.x;
    if (i >= count) return;
    const int k = blockIdx.y;
    const double* q = waves + size_t(stride) * k;
    const double* f = orbitals + size_t(6)*i;
    const double phase = -(q[0] * f[0] + q[1] * f[1] + q[2] * f[2]) - f[3];
    const double amplitude = q[3 + int(f[4])];
    double sine;
    double cosine;
    sincos(phase, &sine, &cosine);
    const size_t j = i + size_t(2 * k) * count;
    const size_t index = bloch ? i + j : j;
    chi[index] = amplitude * cosine;
    if (bloch) chi[index + 1] = -amplitude * sine;
    else chi[j + count] = amplitude * sine;
}

// With paired real/imaginary columns, (-Im, Re) projects the imaginary
// part of chi_i conj(chi_j). The left derivative is -i G chi_i.
__global__ void rotate_waves(int rows, int stride, const double* waves, const double* chi,
                             double* rotated, int axis)
{
    const int i = blockIdx.x * blockDim.x + threadIdx.x;
    if (i >= rows) return;
    const int k = blockIdx.y;
    const size_t j = i + size_t(2 * k) * rows;
    const double scale = axis < 0 ? 1. : -waves[size_t(k) * stride + axis];
    rotated[j] = -scale * chi[j + rows];
    rotated[j + rows] = scale * chi[j];
}

template<bool bloch>
__global__ void fourier_response(int rows, int count, int stride, const double* waves,
                                 const double* orbitals, const double* chi,
                                 const double* back, double* gradient)
{
    const int i = blockIdx.x * blockDim.y + threadIdx.y;
    if (i >= rows) return;
    double delta[3] = {};
    for (int k = threadIdx.x; k < count; k += 32)
    {
        double cr;
        double ci;
        double br;
        double bi;
        fourier_components<bloch>(i,k,rows,chi,cr,ci);
        fourier_components<bloch>(i,k,rows,back,br,bi);
        const double weight = 2 * (br * ci - bi * cr);
        for (int axis = 0; axis < 3; ++axis)
        {
            delta[axis] += weight * waves[size_t(k) * stride + axis];
        }
    }
    const int atom = int(orbitals[size_t(6)*i + 5]);
    for (int axis = 0; axis < 3; ++axis)
    {
        for (int s = 16; s; s /= 2)
        {
            delta[axis] += __shfl_down_sync(0xffffffff, delta[axis], s);
        }
        if (!threadIdx.x) atomicAdd(gradient + size_t(3) * atom + axis, delta[axis]);
    }
}

// back is the row-owned part of V_bar * chi. At fixed fractional
// coordinates the phase is constant, so only the amplitude varies.
template<bool bloch>
__global__ void gamma_strain(int rows, int stride, const double* waves, const double* orbitals,
                             const double* chi, const double* back, double* stress)
{
    const int k = blockIdx.x;
    const double* q = waves + size_t(k)*stride;
    const int width = (stride-3)/4;
    double sums[4] = {};
    for (size_t i=threadIdx.x; i<rows; i+=blockDim.x)
    {
        const double* f = orbitals+size_t(6)*i;
        const double phase = -(q[0]*f[0]+q[1]*f[1]+q[2]*f[2])-f[3];
        double sine;
        double cosine;
        sincos(phase,&sine,&cosine);
        double cr;
        double ci;
        double br;
        double bi;
        fourier_components<bloch>(i,k,rows,chi,cr,ci);
        fourier_components<bloch>(i,k,rows,back,br,bi);
        const double amp = br*cosine+bi*sine;
        for (int b=0; b<3; ++b) sums[b] += amp*q[3+int(f[4])+(b+1)*width];
        sums[3] += br*cr+bi*ci;
    }
    using Reduce = cub::BlockReduce<double,256>;
    __shared__ Reduce::TempStorage scratch;
    for (int j=0; j<4; ++j)
    {
        sums[j] = Reduce(scratch).Sum(sums[j]);
        __syncthreads();
    }
    if (!threadIdx.x)
        for (int i=0; i<3; ++i)
            for (int j=0; j<3; ++j)
            {
                const double value = -2*q[i]*sums[j]-(i==j ? sums[3] : 0.);
                atomicAdd(stress+3*i+j,value);
            }
}

dim3 wave_grid(int rows, int count)
{
    const size_t blocks = (size_t(rows) + 255) / 256;
    return dim3(blocks, count);
}

template<bool bloch>
void sample_block(int rows, int cols, int count, int stride, const double* waves,
                  const double* rowmap, const double* colmap, double* left, double* right)
{
    const dim3 left_grid = wave_grid(rows, count);
    const dim3 right_grid = wave_grid(cols, count);
    fourier_sample<bloch><<<left_grid, 256>>>(rows, stride, waves, rowmap, left);
    fourier_sample<bloch><<<right_grid, 256>>>(cols, stride, waves, colmap, right);
    if (cudaGetLastError() != cudaSuccess) throw std::runtime_error("Fourier sampling");
}

template<bool bloch>
void block_response(int rows, int count, int stride, const double* waves, const double* rowmap,
                    const double* left, const double* back, double* gradient, int stress_offset)
{
    const dim3 threads(32, 8);
    const size_t blocks = (size_t(rows) + 7) / 8;
    fourier_response<bloch><<<blocks, threads>>>(rows, count, stride, waves, rowmap, left, back, gradient);
    if (stress_offset)
    {
        double* stress = gradient + stress_offset;
        gamma_strain<bloch><<<count, 256>>>(rows, stride, waves, rowmap, left, back, stress);
    }
    if (cudaGetLastError() != cudaSuccess) throw std::runtime_error("Fourier response");
}
} // namespace

// Both projections use paired columns. Their rotation is also needed by
// the strain contraction, so keep both samples intact across the two calls.
void fourier_mode(cublasHandle_t h, int rows, int count, int stride, const double* waves,
                  const double* orbitals, double* chi, double* quadrature, double* derivative,
                  double* coefficients, size_t axis_stride, bool first)
{
    const dim3 launch = wave_grid(rows, count);
    fourier_sample<false><<<launch, 256>>>(rows, stride, waves, orbitals, chi);
    rotate_waves<<<launch, 256>>>(rows, stride, waves, chi, quadrature, -1);
    const double one = 1.;
    const double beta = first ? 0. : 1.;
    const int axes = derivative ? 3 : 1;
    const int columns = 2 * count;
    const double* left = derivative ? derivative : chi;
    for (int axis = 0; axis < axes; ++axis)
    {
        if (derivative) rotate_waves<<<launch, 256>>>(rows, stride, waves, chi, derivative, axis);
        for (int part = 0; part < 2; ++part)
        {
            double* out = coefficients + axis * axis_stride + size_t(part) * rows * rows;
            const double* right = part ? quadrature : chi;
            if (cublasDgemm(h, CUBLAS_OP_N, CUBLAS_OP_T, rows, rows, columns, &one, left, rows,
                            right, rows, &beta, out, rows) != CUBLAS_STATUS_SUCCESS)
                throw std::runtime_error("Fourier mode contraction");
        }
    }
    if (cudaGetLastError() != cudaSuccess) throw std::runtime_error("Fourier mode projection");
}

// chi and rotated are the samples of this packet from fourier_mode.
void gamma_mode_strain(cublasHandle_t handle, int rows, int count, int stride,
                       const double* waves, const double* orbitals, double* chi,
                       double* rotated, double* back, const double* coefficients, double* stress)
{
    const double one = 1.;
    const double zero = 0.;
    const int columns = 2 * count;
    const double* imag = coefficients + size_t(rows) * rows;
    if (cublasDgemm(handle, CUBLAS_OP_N, CUBLAS_OP_N, rows, columns, rows, &one, coefficients, rows,
                    chi, rows, &zero, back, rows) != CUBLAS_STATUS_SUCCESS ||
        cublasDgemm(handle, CUBLAS_OP_N, CUBLAS_OP_N, rows, columns, rows, &one, imag, rows,
                    rotated, rows, &one, back, rows) != CUBLAS_STATUS_SUCCESS)
        throw std::runtime_error("Gamma mode strain response");
    gamma_strain<false><<<count, 256>>>(rows, stride, waves, orbitals, chi, back, stress);
    if (cudaGetLastError() != cudaSuccess) throw std::runtime_error("Fourier mode strain");
}

void gamma_block(cublasHandle_t h, int rows, int cols, int count, int stride,
                 const double* waves, const double* rowmap, const double* colmap,
                 double* left, double* right, double* metric, double* back,
                 double* gradient, bool first, int stress_offset)
{
    sample_block<false>(rows, cols, count, stride, waves, rowmap, colmap, left, right);
    const int columns = 2 * count;
    const double one = 1.;
    const double beta = first || back ? 0. : 1.;
    if (back)
    {
        if (cublasDgemm(h, CUBLAS_OP_N, CUBLAS_OP_N, rows, columns, cols, &one, metric, rows,
                        right, cols, &beta, back, rows) != CUBLAS_STATUS_SUCCESS)
            throw std::runtime_error("Fourier metric adjoint");
        block_response<false>(rows, count, stride, waves, rowmap, left, back, gradient, stress_offset);
    }
    else if (cublasDgemm(h, CUBLAS_OP_N, CUBLAS_OP_T, rows, cols, columns, &one, left, rows,
                         right, cols, &beta, metric, rows) != CUBLAS_STATUS_SUCCESS)
        throw std::runtime_error("Fourier metric block");
}

void transfer_block(cublasHandle_t h, int rows, int cols, int count, int stride,
                    const double* waves, const double* rowmap, const double* colmap,
                    double* left, double* right, double* metric, double* back,
                    double* gradient, bool first, int stress_offset)
{
    sample_block<true>(rows, cols, count, stride, waves, rowmap, colmap, left, right);
    const cuDoubleComplex one = {1., 0.};
    const cuDoubleComplex zero = {0., 0.};
    const cuDoubleComplex* beta = first ? &zero : &one;
    cuDoubleComplex* v = reinterpret_cast<cuDoubleComplex*>(metric);
    const cuDoubleComplex* x = reinterpret_cast<const cuDoubleComplex*>(left);
    const cuDoubleComplex* y = reinterpret_cast<const cuDoubleComplex*>(right);
    if (back)
    {
        cuDoubleComplex* z = reinterpret_cast<cuDoubleComplex*>(back);
        if (cublasZgemm(h, CUBLAS_OP_N, CUBLAS_OP_N, rows, count, cols, &one, v, rows,
                        y, cols, &zero, z, rows) != CUBLAS_STATUS_SUCCESS)
            throw std::runtime_error("Bloch metric adjoint");
        block_response<true>(rows, count, stride, waves, rowmap, left, back, gradient, stress_offset);
    }
    else if (cublasZgemm(h, CUBLAS_OP_N, CUBLAS_OP_C, rows, cols, count, &one, x, rows,
                         y, cols, beta, v, rows) != CUBLAS_STATUS_SUCCESS)
        throw std::runtime_error("Bloch metric projection");
}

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

template<bool bloch>
__global__ void fourier_response(int rows, int count, int stride, const double* waves,
                                 const double* orbitals, const double* chi,
                                 const double* back, double* gradient, int leading)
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
        fourier_components<bloch>(i,k,leading,chi,cr,ci);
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
                             const double* chi, const double* back, double* stress, int leading)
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
        fourier_components<bloch>(i,k,leading,chi,cr,ci);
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

inline void gamma_contract(cublasHandle_t h, int rows, int cols, int count, int stride,
                           const double* waves, const double* rowmap, const double* left,
                           const double* right, double* metric, double* back, double* gradient,
                           bool first, int stress_offset, int ld_left, int ld_right, bool reset, bool finish)
{
    const double one = 1.;
    const bool clear = back ? reset : first;
    const double beta = clear ? 0. : 1.;
    if (back)
    {
        if (cublasDgemm(h, CUBLAS_OP_N, CUBLAS_OP_N, rows, 2 * count, cols, &one, metric, rows,
                        right, ld_right, &beta, back, rows) != CUBLAS_STATUS_SUCCESS)
        {
            throw std::runtime_error("Fourier metric adjoint");
        }
        if (!finish) return;
        fourier_response<false><<<(size_t(rows) + 7) / 8, dim3(32, 8)>>>(rows, count, stride, waves, rowmap, left,
                                                        back, gradient, ld_left);
        if (stress_offset)
            gamma_strain<false><<<count,256>>>(rows,stride,waves,rowmap,left,back,gradient+stress_offset,ld_left);
    }
    else if (cublasDgemm(h, CUBLAS_OP_N, CUBLAS_OP_T, rows, cols, 2 * count, &one, left, ld_left,
                         right, ld_right, &beta, metric, rows) != CUBLAS_STATUS_SUCCESS)
    {
        throw std::runtime_error("Fourier metric block");
    }
    if (cudaGetLastError() != cudaSuccess) throw std::runtime_error("Fourier sampling");
}
} // namespace

void gamma_block(cublasHandle_t h, int rows, int cols, int count, int stride,
                             const double* waves, const double* rowmap, const double* colmap,
                             double* left, double* right, double* metric, double* back,
                             double* gradient, bool first, int stress_offset)
{
    const dim3 row_grid((size_t(rows) + 255) / 256, count);
    fourier_sample<false><<<row_grid, 256>>>(rows, stride, waves, rowmap, left);
    if (rowmap == colmap) right = left;
    else
    {
        const dim3 col_grid((size_t(cols) + 255) / 256, count);
        fourier_sample<false><<<col_grid, 256>>>(cols, stride, waves, colmap, right);
    }
    gamma_contract(h, rows, cols, count, stride, waves, rowmap, left, right, metric,
                   back, gradient, first, stress_offset, rows, cols, true, true);
}

void gamma_samples(int columns, int count, int stride, const double* waves,
                               const double* orbitals, double* chi)
{
    const dim3 grid((size_t(columns) + 255) / 256, count);
    fourier_sample<false><<<grid, 256>>>(columns, stride, waves, orbitals, chi);
    if (cudaGetLastError() != cudaSuccess) throw std::runtime_error("RI-RS auxiliary Fourier samples");
}

void gamma_span(cublasHandle_t h, int rows, int cols, int count, int stride,
                           const double* waves, const double* rowmap, int columns, const double* left,
                           const double* right, double* metric, double* back, double* gradient,
                           bool first, bool reset, bool finish, int stress_offset)
{
    gamma_contract(h, rows, cols, count, stride, waves, rowmap, left, right, metric,
                   back, gradient, first, stress_offset, columns, columns, reset, finish);
}

void transfer_block(cublasHandle_t h, int rows, int cols, int count, int stride,
                               const double* waves, const double* rowmap, const double* colmap,
                               double* left, double* right, double* metric, double* back,
                               double* gradient, bool first, int stress_offset)
{
    const dim3 left_grid((size_t(rows) + 255) / 256, count);
    const dim3 right_grid((size_t(cols) + 255) / 256, count);
    fourier_sample<true><<<left_grid,256>>>(rows,stride,waves,rowmap,left);
    fourier_sample<true><<<right_grid,256>>>(cols,stride,waves,colmap,right);
    const cuDoubleComplex one = {1., 0.};
    const cuDoubleComplex zero = {0., 0.};
    const cuDoubleComplex* beta = first ? &zero : &one;
    cuDoubleComplex* v = reinterpret_cast<cuDoubleComplex*>(metric);
    const cuDoubleComplex* x = reinterpret_cast<const cuDoubleComplex*>(left);
    const cuDoubleComplex* y = reinterpret_cast<const cuDoubleComplex*>(right);
    if (back)
    {
        cuDoubleComplex* z = reinterpret_cast<cuDoubleComplex*>(back);
        if (cublasZgemm(h,CUBLAS_OP_N,CUBLAS_OP_N,rows,count,cols,&one,v,rows,y,cols,&zero,z,rows))
            throw std::runtime_error("Bloch metric adjoint");
        const dim3 threads(32,8);
        const size_t blocks = (size_t(rows) + 7) / 8;
        fourier_response<true><<<blocks,threads>>>(rows,count,stride,waves,rowmap,left,back,gradient,rows);
        if (stress_offset)
            gamma_strain<true><<<count,256>>>(rows,stride,waves,rowmap,left,back,gradient+stress_offset,rows);
    }
    else if (cublasZgemm(h,CUBLAS_OP_N,CUBLAS_OP_C,rows,cols,count,&one,x,rows,y,cols,beta,v,rows))
        throw std::runtime_error("Bloch metric projection");
    if (cudaGetLastError() != cudaSuccess) throw std::runtime_error("Bloch Fourier sampling");
}

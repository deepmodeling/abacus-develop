#ifndef RIRS_FOURIER_BLOCKS_CUH
#define RIRS_FOURIER_BLOCKS_CUH
#include <cub/block/block_reduce.cuh>

// Each descriptor maps one block-cyclic auxiliary index to its orbital
// within a species. Translations affect only the complex phase.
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
    chi[i + size_t(2 * k) * count] = amplitude * cosine;
    chi[i + size_t(2 * k + 1) * count] = amplitude * sine;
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

extern "C" void fourier_mode(cublasHandle_t h, int rows, int count, int stride, const double* waves,
                             const double* orbitals, double* chi, double* quadrature, double* derivative,
                             double* coefficients, size_t axis_stride, bool first)
{
    const dim3 launch((size_t(rows) + 255) / 256, count);
    fourier_sample<<<launch, 256>>>(rows, stride, waves, orbitals, chi);
    rotate_waves<<<launch, 256>>>(rows, stride, waves, chi, quadrature, -1);
    const double one = 1.;
    const double beta = first ? 0. : 1.;
    for (int axis = 0; axis < (derivative ? 3 : 1); ++axis)
    {
        if (derivative) rotate_waves<<<launch, 256>>>(rows, stride, waves, chi, derivative, axis);
        for (int part = 0; part < 2; ++part)
        {
            double* out = coefficients + axis * axis_stride + size_t(part) * rows * rows;
            if (cublasDgemm(h, CUBLAS_OP_N, CUBLAS_OP_T, rows, rows, 2 * count, &one,
                            derivative ? derivative : chi, rows, part ? quadrature : chi, rows,
                            &beta, out, rows) != CUBLAS_STATUS_SUCCESS)
                throw std::runtime_error("Fourier mode contraction");
        }
    }
    if (cudaGetLastError() != cudaSuccess) throw std::runtime_error("Fourier mode projection");
}

__global__ void fourier_response(int rows, int count, int stride, const double* waves,
                                 const double* orbitals, const double* chi,
                                 const double* back, double* gradient)
{
    const int i = blockIdx.x * blockDim.y + threadIdx.y;
    if (i >= rows) return;
    double delta[3] = {};
    for (int k = threadIdx.x; k < count; k += 32)
    {
        const size_t j = i + size_t(2 * k) * rows;
        const double weight = 2 * (back[j] * chi[j + rows] - back[j + rows] * chi[j]);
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
__global__ void gamma_strain(int rows, int stride, const double* waves, const double* orbitals,
                             const double* chi, const double* back, double* stress)
{
    const int k = blockIdx.x;
    const double* q = waves + size_t(k)*stride;
    const int width = (stride-3)/4;
    const size_t start = size_t(2*k)*rows;
    double sums[4] = {};
    for (size_t i=threadIdx.x; i<rows; i+=blockDim.x)
    {
        const double* f = orbitals+size_t(6)*i;
        const double phase = -(q[0]*f[0]+q[1]*f[1]+q[2]*f[2])-f[3];
        double sine;
        double cosine;
        sincos(phase,&sine,&cosine);
        const size_t j = start+i;
        const double amp = back[j]*cosine+back[j+rows]*sine;
        for (int b=0; b<3; ++b) sums[b] += amp*q[3+int(f[4])+(b+1)*width];
        sums[3] += back[j]*chi[j]+back[j+rows]*chi[j+rows];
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

extern "C" void gamma_mode_strain(cublasHandle_t handle, int rows, int count, int stride,
                                   const double* waves, const double* orbitals, double* chi,
                                   double* rotated, double* back, const double* coefficients, double* stress)
{
    const dim3 launch((size_t(rows) + 255)/256,count);
    fourier_sample<<<launch,256>>>(rows,stride,waves,orbitals,chi);
    rotate_waves<<<launch,256>>>(rows,stride,waves,chi,rotated,-1);
    const double one = 1.;
    const double zero = 0.;
    const double* imag = coefficients+size_t(rows)*rows;
    if (cublasDgemm(handle,CUBLAS_OP_N,CUBLAS_OP_N,rows,2*count,rows,&one,coefficients,rows,
                    chi,rows,&zero,back,rows) ||
        cublasDgemm(handle,CUBLAS_OP_N,CUBLAS_OP_N,rows,2*count,rows,&one,imag,rows,
                    rotated,rows,&one,back,rows))
        throw std::runtime_error("Gamma mode strain response");
    gamma_strain<<<count,256>>>(rows,stride,waves,orbitals,chi,back,stress);
    if (cudaGetLastError()!=cudaSuccess) throw std::runtime_error("Fourier mode strain");
}

extern "C" void gamma_block(cublasHandle_t h, int rows, int cols, int count, int stride,
                              const double* waves, const double* rowmap, const double* colmap,
                              double* left, double* right, double* metric, double* back,
                              double* gradient, bool first, int stress_offset)
{
    fourier_sample<<<dim3((size_t(rows) + 255) / 256, count), 256>>>(rows, stride, waves, rowmap, left);
    fourier_sample<<<dim3((size_t(cols) + 255) / 256, count), 256>>>(cols, stride, waves, colmap, right);
    const double one = 1.;
    const double beta = first || back ? 0. : 1.;
    if (back)
    {
        if (cublasDgemm(h, CUBLAS_OP_N, CUBLAS_OP_N, rows, 2 * count, cols, &one, metric, rows,
                        right, cols, &beta, back, rows) != CUBLAS_STATUS_SUCCESS)
        {
            throw std::runtime_error("Fourier metric adjoint");
        }
        fourier_response<<<(size_t(rows) + 7) / 8, dim3(32, 8)>>>(rows, count, stride, waves, rowmap, left,
                                                        back, gradient);
        if (stress_offset)
            gamma_strain<<<count,256>>>(rows,stride,waves,rowmap,left,back,gradient+stress_offset);
    }
    else if (cublasDgemm(h, CUBLAS_OP_N, CUBLAS_OP_T, rows, cols, 2 * count, &one, left, rows,
                         right, cols, &beta, metric, rows) != CUBLAS_STATUS_SUCCESS)
    {
        throw std::runtime_error("Fourier metric block");
    }
    if (cudaGetLastError() != cudaSuccess) throw std::runtime_error("Fourier sampling");
}
#endif

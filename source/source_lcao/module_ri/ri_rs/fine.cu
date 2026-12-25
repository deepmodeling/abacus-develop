#include "kernels.h"
#include "quadrature_gpu.h"
#include "potential_gpu.h"
#include "translations.h"
#include <cub/block/block_reduce.cuh>
#include <climits>
#include <memory>

// Weighted AO pairs enter the forward fit. The two reverse contractions
// share the AO samples but differ in which adjoints must be retained.
__global__ void square(double* o, const double* q, int n)
{
    const int i = blockDim.x * blockIdx.x + threadIdx.x;
    if (i >= n) return;
    const size_t j = i + size_t(blockIdx.y) * n;
    o[j] *= o[j] * q[4 * blockIdx.y + 3];
}

__global__ void response(double* o, const double* a, const double* q, int n)
{
    const int i = blockDim.x * blockIdx.x + threadIdx.x;
    if (i >= n) return;
    const size_t j = i + size_t(blockIdx.y) * n;
    o[j] *= a[j] * q[4 * blockIdx.y + 3];
}

// Differentiate 2 * w * O^2 * A in place, reducing the weight derivative
// over interpolation rows for each quadrature point.
__global__ void ionic_pairs(double* o, double* back, const double* q, int n, double* dw)
{
    const int i = blockDim.x * blockIdx.x + threadIdx.x;
    double value = 0.0;
    if (i < n)
    {
        const size_t j = i + size_t(n) * blockIdx.y;
        const double v = o[j];
        const double b = back[j];
        const double w = q[4 * blockIdx.y + 3];
        value = 2 * v * v * b;
        o[j] = 4 * v * b * w;
        back[j] = 2 * v * v * w;
    }
    using Reduction = cub::BlockReduce<double, 256>;
    __shared__ Reduction::TempStorage scratch;
    const double sum = Reduction(scratch).Sum(value);
    double* weight_gradient = dw + blockIdx.y;
    if (threadIdx.x == 0) atomicAdd(weight_gradient, sum);
}

namespace
{
template<bool scatter>
__global__ void active_columns(double* packed, double* dense, const double* mapping, int n, int columns)
{
    const int i = blockIdx.x * blockDim.x + threadIdx.x;
    const unsigned int j = sample_column();
    if (i >= n || j >= columns) return;
    const int k = int(mapping[j]);
    const size_t index = i + size_t(n) * j;
    if (k < 0)
    {
        if (!scatter) packed[index] = 0.0;
        return;
    }
    const size_t target = i + size_t(n) * k;
    if (scatter) dense[target] += packed[index];
    else packed[index] = dense[target];
}

} // namespace

void sample_batch(int s, int m, int p, int count, const double* points, const double* images,
                  const double* tables, double* phi, double* psi, const double* mapping)
{
    const size_t ao_size = size_t(s) * m;
    const size_t aux_size = size_t(s) * p;
    sampling_clear(phi, ao_size);
    sampling_clear(psi, aux_size);
    if (!count) return;
    const size_t blocks = (size_t(s) + 127) / 128;
    const dim3 grid = sampling_grid(blocks, count);
    sample_grid<<<grid, 128>>>(points, s, images, tables, phi, psi, mapping, count, nullptr, 0);
    sampling_check("RI-RS basis samples");
}

// Point records extend xyz with their owner and its unshifted center.
// Image records extend the radial descriptor with the image's atom.
void point_response(int rows, int count, int stress_offset, const double* q,
                    const double* images, const double* tables, const double* bars, double* forces)
{
    if (!rows || !count) return;
    const size_t blocks = (size_t(rows) + 127) / 128;
    const dim3 grid = sampling_grid(blocks, count);
    const double* mapping = nullptr;
    ionic_sample<false, true><<<grid, 128>>>(q, rows, images, tables, bars, nullptr, forces,
                                            mapping, stress_offset, 0, count);
    sampling_check("RI-RS sampling point response");
}

void split_grid(cublasHandle_t h, const rirs::PotentialData& field, int s, int p, int count,
                   double* points, double* images, double* tables, double* phi, double* psi,
                   double* mapping, int m, int owner, const double* center, std::vector<double>* forces,
                   int nat, const rirs::TranslationGrid& grid, std::shared_ptr<rirs::SitePotential>& sites)
{
    if (!s) return;
    if (count < 0) throw std::invalid_argument("RI-RS negative image count");
    if (!forces) sample_batch(s, m, p, count, points, images, tables, phi, psi, mapping);
    const double3 origin = make_double3(center[0], center[1], center[2]);
    if (grid.potential)
    {
        if (!sites)
        {
            sites = std::make_shared<rirs::SitePotential>();
            const bool strain = !field.correction.empty();
            sites->initialize(grid, strain);
        }
        sites->project(h, s, points, psi, owner, origin, forces);
        return;
    }
    if (!sites) sites = std::make_shared<rirs::SitePotential>();
    sites->direct.project(h, field, s, points, p, psi, owner, origin, forces, nat);
}

void fine_batch(cublasHandle_t handle, int n, int m, int p, int s, int count,
                   double* points, double* images, double* tables, double* phi, double* psi,
                   double* x, double* o, double* rhs, double* mapping, int active,
                   double* packed, bool reverse, bool ionic)
{
    if (!s || !n) return;
    if (count == INT_MIN) throw std::invalid_argument("RI-RS invalid cached image count");
    if (count > 0) sample_batch(s, m, p, count, points, images, tables, phi, psi, mapping);
    else count = -count; // The caller has already sampled this batch.

    const size_t blocks = (size_t(n) + 255) / 256;
    const dim3 rows(blocks, s);
    dim3 columns;
    double* xd = x;
    const double* indices = nullptr;
    if (mapping)
    {
        indices = mapping + m;
        columns = sampling_grid(blocks, active);
        active_columns<false><<<columns, 256>>>(packed, x, indices, n, active);
        sampling_check("RI-RS active AO samples");
        xd = packed;
    }
    const double one = 1.0;
    const double zero = 0.0;
    if (cublasDgemm(handle, CUBLAS_OP_N, CUBLAS_OP_T, n, s, active, &one, xd, n, phi, s, &zero, o, n))
        throw std::runtime_error("fine AO sampling");
    if (!reverse)
    {
        square<<<rows, 256>>>(o, points, n);
        sampling_check("RI-RS square");
        if (cublasDgemm(handle, CUBLAS_OP_N, CUBLAS_OP_N, n, p, s, &one, o, n, psi, s, &one, rhs, n))
            throw std::runtime_error("fine RHS contraction");
        return;
    }

    const double* v = x + size_t(n) * m;
    double* a = o + size_t(n) * s;
    if (cublasDgemm(handle, CUBLAS_OP_N, CUBLAS_OP_T, n, s, p, &one, v, n, psi, s, &zero, a, n))
        throw std::runtime_error("RHS response");
    if (ionic)
    {
        const size_t gradient_size = s + size_t(3) * count;
        sampling_clear(rhs, gradient_size);
        ionic_pairs<<<rows, 256>>>(o, a, points, n, rhs);
        sampling_check("RI-RS ionic pairs");
        if (cublasDgemm(handle, CUBLAS_OP_T, CUBLAS_OP_N, s, active, n, &one, o, n, xd, n, &zero, phi, s)
            || cublasDgemm(handle, CUBLAS_OP_T, CUBLAS_OP_N, s, p, n, &one, a, n, v, n, &zero, psi, s))
            throw std::runtime_error("sample adjoint");
        if (count)
        {
            const size_t point_blocks = (size_t(s) + 127) / 128;
            const dim3 grid = sampling_grid(point_blocks, count);
            double* image_gradients = rhs + s;
            ionic_sample<false, false><<<grid, 128>>>(points, s, images, tables, phi, psi,
                                                     image_gradients, mapping, 1, s, count);
            sampling_check("RI-RS ionic samples");
        }
        return;
    }
    response<<<rows, 256>>>(o, a, points, n);
    sampling_check("RI-RS response");
    const double* beta = mapping ? &zero : &one;
    double* out = mapping ? packed : rhs;
    if (cublasDgemm(handle, CUBLAS_OP_N, CUBLAS_OP_N, n, active, s, &one, o, n, phi, s, beta, out, n))
        throw std::runtime_error("AO response");
    if (mapping)
    {
        active_columns<true><<<columns, 256>>>(packed, rhs, indices, n, active);
        sampling_check("RI-RS active columns");
    }
}

// The Gram diagonal uses the same floor for the ridge and its derivative.
namespace
{
constexpr double gram_floor = 1.e-30;

__global__ void linear_square_gram_kernel(int rows, int cols, bool diagonal, double ridge,
                                         const double* gmat, double* qmat)
{
    const size_t total = size_t(rows) * cols;
    const size_t idx = size_t(blockIdx.x) * blockDim.x + threadIdx.x;
    if (idx >= total) return;
    const double val = gmat[idx];
    double sq = val * val;
    if (diagonal)
    {
        const int i = int(idx % rows);
        const int j = int(idx / rows);
        if (i == j)
        {
            const double floor_val = sq > gram_floor ? sq : gram_floor;
            sq += ridge * floor_val;
        }
    }
    qmat[idx] = sq;
}

__global__ void linear_gram_adjoint_kernel(int rows, int cols, bool diagonal, double ridge,
                                          const double* gmat, double* wmat)
{
    const size_t total = size_t(rows) * cols;
    const size_t idx = size_t(blockIdx.x) * blockDim.x + threadIdx.x;
    if (idx >= total) return;
    const double val = gmat[idx];
    double factor = -val;
    if (diagonal)
    {
        const int i = int(idx % rows);
        const int j = int(idx / rows);
        if (i == j && val * val > gram_floor) factor *= (1.0 + ridge);
    }
    wmat[idx] *= factor;
}

} // namespace

// A tile has disjoint row and auxiliary intervals for each active block.
// Both reverse paths consume the same O = XD phi^T and A = C psi^T.
void linear_quad_batch(cublasHandle_t handle, int n_act, int m_act, int p_act, int s,
                       int img_count, const double* points, const double* images,
                       const double* tables, const int* ao_map, const int* aux_map,
                       double* phi, double* psi, const double* xd_act, double* o_buf,
                       double* a_buf, int nblk, const int* blk_rows, const int* blk_cols,
                       const int* row_off, const int* col_off, const size_t* blk_off,
                       const double* c_dev, double* y_dev, double* back_dev,
                       double* grad_out, bool reverse, bool ionic)
{
    if (!s || !n_act) return;
    const rirs::LocalColumns columns = {ao_map, aux_map};
    const size_t ao_size = size_t(s) * m_act;
    const size_t aux_size = size_t(s) * p_act;
    sampling_clear(phi, ao_size);
    sampling_clear(psi, aux_size);
    dim3 grid;
    if (img_count > 0)
    {
        const size_t blocks = (size_t(s) + 127) / 128;
        grid = sampling_grid(blocks, img_count);
        sample_grid<<<grid, 128>>>(points, s, images, tables, phi, psi, columns, img_count, nullptr, 0);
        sampling_check("RI-RS linear basis samples");
    }
    const size_t row_blocks = (size_t(n_act) + 255) / 256;
    const dim3 rows(row_blocks, s);
    const double one = 1.0;
    const double zero = 0.0;
    if (cublasDgemm(handle, CUBLAS_OP_N, CUBLAS_OP_T, n_act, s, m_act, &one, xd_act, n_act,
                    phi, s, &zero, o_buf, n_act) != CUBLAS_STATUS_SUCCESS)
        throw std::runtime_error("RI-RS linear AO sampling GEMM");
    if (!reverse)
    {
        square<<<rows, 256>>>(o_buf, points, n_act);
        sampling_check("RI-RS linear square");
        for (int k = 0; k < nblk; ++k)
        {
            const int rk = blk_rows[k];
            const int ck = blk_cols[k];
            if (!rk || !ck) continue;
            const double* o_k = o_buf + row_off[k];
            const double* psi_k = psi + size_t(col_off[k]) * s;
            double* y_k = y_dev + blk_off[k];
            if (cublasDgemm(handle, CUBLAS_OP_N, CUBLAS_OP_N, rk, ck, s, &one, o_k, n_act,
                            psi_k, s, &one, y_k, rk) != CUBLAS_STATUS_SUCCESS)
                throw std::runtime_error("RI-RS linear forward Y GEMM");
        }
        return;
    }
    for (int k = 0; k < nblk; ++k)
    {
        const int rk = blk_rows[k];
        const int ck = blk_cols[k];
        if (!rk || !ck) continue;
        const double* c_k = c_dev + blk_off[k];
        const double* psi_k = psi + size_t(col_off[k]) * s;
        double* a_k = a_buf + row_off[k];
        if (cublasDgemm(handle, CUBLAS_OP_N, CUBLAS_OP_T, rk, s, ck, &one, c_k, rk,
                        psi_k, s, &zero, a_k, n_act) != CUBLAS_STATUS_SUCCESS)
            throw std::runtime_error("RI-RS linear reverse A GEMM");
    }
    if (ionic)
    {
        const size_t gradient_size = size_t(s) + size_t(3) * img_count;
        sampling_clear(grad_out, gradient_size);
        ionic_pairs<<<rows, 256>>>(o_buf, a_buf, points, n_act, grad_out);
        sampling_check("RI-RS linear ionic pairs");
    }
    else
    {
        response<<<rows, 256>>>(o_buf, a_buf, points, n_act);
        sampling_check("RI-RS linear response");
    }

    // ionic_pairs produces 4 * O * A * w. Recover the ordinary XD response
    // while phi still holds the sampled orbitals, accumulating across tiles.
    const double scale = ionic ? 0.25 : 1.0;
    if (cublasDgemm(handle, CUBLAS_OP_N, CUBLAS_OP_N, n_act, m_act, s, &scale, o_buf, n_act,
                    phi, s, &one, back_dev, n_act) != CUBLAS_STATUS_SUCCESS)
        throw std::runtime_error("RI-RS linear reverse back GEMM");
    if (!ionic) return;

    if (cublasDgemm(handle, CUBLAS_OP_T, CUBLAS_OP_N, s, m_act, n_act, &one, o_buf, n_act,
                    xd_act, n_act, &zero, phi, s) != CUBLAS_STATUS_SUCCESS)
        throw std::runtime_error("RI-RS linear phi_bar GEMM");
    for (int k = 0; k < nblk; ++k)
    {
        const int rk = blk_rows[k];
        const int ck = blk_cols[k];
        if (!rk || !ck) continue;
        const double* a_k = a_buf + row_off[k];
        const double* c_k = c_dev + blk_off[k];
        double* psi_k = psi + size_t(col_off[k]) * s;
        if (cublasDgemm(handle, CUBLAS_OP_T, CUBLAS_OP_N, s, ck, rk, &one, a_k, n_act,
                        c_k, rk, &zero, psi_k, s) != CUBLAS_STATUS_SUCCESS)
            throw std::runtime_error("RI-RS linear psi_bar GEMM");
    }
    if (img_count > 0)
    {
        double* image_gradients = grad_out + s;
        ionic_sample<false, false><<<grid, 128>>>(points, s, images, tables, phi, psi,
                                                 image_gradients, columns, 1, s, img_count);
        sampling_check("RI-RS linear ionic samples");
    }
}

void linear_point_response(int rows, int count, int stress_offset, const double* q,
                           const double* images, const double* tables, const int* ao_map,
                           const double* bars, double* forces)
{
    if (!rows || !count) return;
    const size_t blocks = (size_t(rows) + 127) / 128;
    const dim3 grid = sampling_grid(blocks, count);
    const rirs::LocalColumns columns = {ao_map, nullptr};
    ionic_sample<false, true><<<grid, 128>>>(q, rows, images, tables, bars, nullptr, forces,
                                            columns, stress_offset, 0, count);
    sampling_check("RI-RS linear point response");
}

void linear_square_gram(int rows, int cols, bool diagonal, double ridge,
                        const double* gmat, double* qmat)
{
    const size_t total = size_t(rows) * cols;
    if (!total) return;
    const size_t blocks = (total + 255) / 256;
    linear_square_gram_kernel<<<blocks, 256>>>(rows, cols, diagonal, ridge, gmat, qmat);
    sampling_check("RI-RS linear square gram");
}

void linear_gram_adjoint(int rows, int cols, bool diagonal, double ridge,
                         const double* gmat, double* wmat)
{
    const size_t total = size_t(rows) * cols;
    if (!total) return;
    const size_t blocks = (total + 255) / 256;
    linear_gram_adjoint_kernel<<<blocks, 256>>>(rows, cols, diagonal, ridge, gmat, wmat);
    sampling_check("RI-RS linear gram adjoint");
}

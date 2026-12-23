#ifndef RIRS_DISTRIBUTED_LINALG_H
#define RIRS_DISTRIBUTED_LINALG_H

#include "distributed_matrix.h"
#include "grid_plan.h"
#include <functional>

namespace rirs
{
namespace distributed
{
struct Workspace
{
    Buffer device;
    Buffer info;
    std::vector<char> host;
    size_t wd = 0;
    size_t wh = 0;

    void allocate()
    {
        device.reserve((wd + 7) / 8);
        host.resize(wh);
    }

    int* status()
    {
        info.reserve(1);
        return reinterpret_cast<int*>(info.data);
    }

    void verify(Grid& grid, const char* operation)
    {
        grid.sync();
        int code = -1;
        check(cudaMemcpy(&code, status(), sizeof(code), cudaMemcpyDeviceToHost), "solver info");
        check(code, operation);
    }
};

inline void product(Matrix& c, const Matrix& a, const Matrix& b,
                    cublasOperation_t ta, cublasOperation_t tb, double alpha, double beta)
{
    const int m = ta == CUBLAS_OP_N ? a.m : a.n;
    const int k = ta == CUBLAS_OP_N ? a.n : a.m;
    const int n = tb == CUBLAS_OP_N ? b.n : b.m;
    const int inner = tb == CUBLAS_OP_N ? b.m : b.n;
    if (m != c.m || n != c.n || k != inner)
    {
        throw std::invalid_argument("RI-RS distributed GEMM shape");
    }
    Workspace w;
    cublasMpHandle_t h = c.grid.handles.cublasmp_handle;
    // The transpose workspace grows with the output dimension of the
    // transposed operand. Split that dimension, retaining the complete dot.
    const bool by_row = ta != CUBLAS_OP_N;
    const int outer = by_row ? m : n;
    const std::function<void(int, int)> query = [&](int first, int width) {
        const int i = by_row ? first + 1 : 1;
        const int j = by_row ? 1 : first + 1;
        check(cublasMpGemm_bufferSize(h, ta, tb, by_row ? width : m, by_row ? n : width, k,
                                      &alpha, a.ptr(), 1, i, a.blas, b.ptr(), j, 1, b.blas,
                                      &beta, c.ptr(), i, j, c.blas, CUBLAS_COMPUTE_64F,
                                      &w.wd, &w.wh), "GEMM size");
    };
    int width = outer;
    query(0, width);
    const size_t full = w.wd;
    if (by_row || tb != CUBLAS_OP_N)
    {
        size_t available;
        size_t total;
        check(cudaMemGetInfo(&available, &total), "GEMM memory");
        const size_t reserve = size_t(512) << 20;
        if (std::getenv("RIRS_STRIPE_SOLVE")) width = std::min(width, stripe);
        while (width > stripe && (available < w.wd + reserve || w.wd > (size_t(4) << 30)))
        {
            width = std::max(stripe, width / (2 * stripe) * stripe);
            query(0, width);
        }
        Parallel_Reduce::reduce_min(width);
    }
    for (int first = 0; first < outer; first += width)
    {
        const int extent = std::min(width, outer - first);
        const int i = by_row ? first + 1 : 1;
        const int j = by_row ? 1 : first + 1;
        if (width != outer) query(first, extent);
        if (first == 0 && width != outer && !c.grid.rank)
            std::printf("RI_GEMM,%d,%d,%d,%d,%d,%zu,%zu\n",m,n,k,int(by_row),width,full,w.wd);
        w.allocate();
        check(cublasMpGemm(h, ta, tb, by_row ? extent : m, by_row ? n : extent, k,
                           &alpha, a.ptr(), 1, i, a.blas, b.ptr(), j, 1, b.blas,
                           &beta, c.ptr(), i, j, c.blas, CUBLAS_COMPUTE_64F,
                           w.device.data, w.wd, w.host.data(), w.wh), "GEMM");
        c.grid.sync();
    }
}

inline void factor(Matrix& a, const char* operation)
{
    Workspace w;
    cusolverMpHandle_t h = a.grid.handles.cusolvermp_handle;
    check(cusolverMpPotrf_bufferSize(h, CUBLAS_FILL_MODE_LOWER, a.m, a.ptr(), 1, 1, a.solver,
                                     CUDA_R_64F, &w.wd, &w.wh), "POTRF size");
    w.allocate();
    check(cusolverMpPotrf(h, CUBLAS_FILL_MODE_LOWER, a.m, a.ptr(), 1, 1, a.solver,
                          CUDA_R_64F, w.device.data, w.wd, w.host.data(), w.wh, w.status()), "POTRF");
    w.verify(a.grid, operation);
}

// Row ownership is cyclic, so every local column of the upper triangular
// matrix has a contiguous prefix ending at or above its global diagonal.
inline size_t upper_elements(const Matrix& v)
{
    size_t result = 0;
    for (int j = 0; j < v.cols; ++j)
        result += local_count(v.col(j) + 1, v.grid.ir, v.grid.nr);
    return result;
}

inline void load_whitening(Matrix& t, const Row& packed)
{
    if (packed.size() != upper_elements(t)) throw std::invalid_argument("whitening shape");
    if (!t.elements) return;
    Row buffer(size_t(t.rows) * block);
    size_t pos = 0;
    for (int first = 0; first < t.cols; first += block)
    {
        const int count = std::min(block, t.cols - first);
        for (int j = 0; j < count; ++j)
        {
            const int height = local_count(t.col(first + j) + 1, t.grid.ir, t.grid.nr);
            double* dst = buffer.data() + size_t(j) * t.rows;
            if (height) std::copy_n(packed.data() + pos, height, dst);
            std::fill(dst + height, dst + t.rows, 0.);
            pos += height;
        }
        upload(t.ptr() + size_t(first) * t.rows, buffer.data(), size_t(count) * t.rows);
    }
}

// For V = L L^T, T = L^-T is a full-rank whitening factor (T T^T = V^-1).
// Use one distributed identity panel if the full output and workspace fit.
// All panels start at process-column cycle boundaries, including the tail.
inline void whiten(Matrix& v, Row& local)
{
    factor(v, "V is not positive definite");
    const double alpha = 1.;
    cublasMpHandle_t h = v.grid.handles.cublasmp_handle;
    Workspace w;
    const std::function<void(const Matrix&, int)> query = [&](const Matrix& rhs, int columns) {
        check(cublasMpTrsm_bufferSize(h, CUBLAS_SIDE_LEFT, CUBLAS_FILL_MODE_LOWER, CUBLAS_OP_T,
                                      CUBLAS_DIAG_NON_UNIT, v.m, columns, &alpha, v.ptr(), 1, 1, v.blas,
                                      rhs.ptr(), 1, 1, rhs.blas, CUBLAS_COMPUTE_64F, &w.wd, &w.wh),
              "metric TRSM size");
    };
    query(v, v.n);
    size_t available;
    size_t total;
    check(cudaMemGetInfo(&available, &total), "TRSM available memory");
    const size_t reserved = w.wd + (size_t(512) << 20);
    const size_t budget = available > reserved ? available - reserved : 0;
    const size_t panel_bytes = size_t(v.rows) * (stripe / v.grid.nc) * sizeof(double);
    int width = v.n;
    if (budget < v.elements * sizeof(double)) width = int(budget / panel_bytes) * stripe;
    if (std::getenv("RIRS_STRIPE_SOLVE")) width = std::min(width, stripe);
    Parallel_Reduce::reduce_min(width);
    if (width <= 0) throw std::bad_alloc();
    Matrix t(v.grid, v.m, width);
    local.resize(upper_elements(v));
    size_t pos = 0;
    Row buffer(size_t(v.rows) * block);
    std::printf("V_CHOLESKY,%d,%zu,%zu,%zu,%d,%d,%zu\n",
                v.m, v.elements, w.wd, w.wh, v.grid.rank, width, available);
    for (int first = 0; first < v.n; first += width)
    {
        const int count = std::min(width, v.n - first);
        const int cols = local_count(count, v.grid.ic, v.grid.nc);
        for (int offset = 0; t.rows && offset < cols; offset += block)
        {
            const int length = std::min(block, cols - offset);
            std::fill_n(buffer.data(), size_t(length) * t.rows, 0.);
            for (int j = 0; j < length; ++j)
            {
                const int d = first + t.col(offset + j);
                if (d / block % t.grid.nr == t.grid.ir)
                {
                    const int i = d / block / t.grid.nr * block + d % block;
                    buffer[i + size_t(j) * t.rows] = 1.;
                }
            }
            upload(t.ptr() + size_t(offset) * t.rows, buffer.data(), size_t(length) * t.rows);
        }
        query(t, count);
        w.allocate();
        check(cublasMpTrsm(h, CUBLAS_SIDE_LEFT, CUBLAS_FILL_MODE_LOWER, CUBLAS_OP_T,
                           CUBLAS_DIAG_NON_UNIT, v.m, count, &alpha, v.ptr(), 1, 1, v.blas,
                           t.ptr(), 1, 1, t.blas, CUBLAS_COMPUTE_64F, w.device.data, w.wd,
                           w.host.data(), w.wh), "metric TRSM");
        v.grid.sync();
        for (int offset = 0; t.rows && offset < cols; offset += block)
        {
            const int length = std::min(block, cols - offset);
            download(buffer.data(), t.ptr() + size_t(offset) * t.rows, size_t(length) * t.rows);
            for (int j = 0; j < length; ++j)
            {
                const int height = local_count(first + t.col(offset + j) + 1, t.grid.ir, t.grid.nr);
                if (height) std::copy_n(buffer.data() + size_t(j) * t.rows, height, local.data() + pos);
                pos += height;
            }
        }
    }
    if (pos != local.size()) throw std::runtime_error("incomplete triangular factor");
}

inline void rescale(Matrix& b, const Row& scale)
{
    b.transform([&](double* panel, int, int width) {
        #pragma omp parallel for
        for (int j = 0; j < width; ++j)
        {
            for (int i = 0; i < b.rows; ++i)
            {
                panel[i + size_t(j) * b.rows] *= scale[i];
            }
        }
    });
}

inline void solve(const Matrix& a, Matrix& b, const Row& scale)
{
    rescale(b, scale);
    cusolverMpHandle_t h = a.grid.handles.cusolvermp_handle;
    Workspace w;
    check(cusolverMpPotrs_bufferSize(h, CUBLAS_FILL_MODE_LOWER, a.m, b.n, a.ptr(), 1, 1, a.solver,
                                     b.ptr(), 1, 1, b.solver, CUDA_R_64F, &w.wd, &w.wh), "full POTRS size");
    const size_t full_bytes = w.wd;
    const bool full = full_bytes <= (size_t(1) << 30) && !std::getenv("RIRS_STRIPE_SOLVE");
    int width = full ? b.n : std::min(b.n, stripe);
    Parallel_Reduce::reduce_min(width);
    const double start = grid_seconds();
    for (int j = 0; j < b.n; j += width)
    {
        const int nrhs = std::min(width, b.n - j);
        const int col = j + 1;
        check(cusolverMpPotrs_bufferSize(h, CUBLAS_FILL_MODE_LOWER, a.m, nrhs, a.ptr(), 1, 1, a.solver,
                                         b.ptr(), 1, col, b.solver, CUDA_R_64F, &w.wd, &w.wh), "POTRS size");
        w.allocate();
        check(cusolverMpPotrs(h, CUBLAS_FILL_MODE_LOWER, a.m, nrhs, a.ptr(), 1, 1, a.solver,
                              b.ptr(), 1, col, b.solver, CUDA_R_64F, w.device.data, w.wd,
                              w.host.data(), w.wh, w.status()), "POTRS");
        w.verify(a.grid, "RI-RS triangular solve");
    }
    if (!a.grid.rank)
        std::printf("RI_POTRS,%d,%d,%d,%zu,%.9g\n", a.m, b.n, width, full_bytes, grid_seconds() - start);
    rescale(b, scale);
}
}
}
#endif

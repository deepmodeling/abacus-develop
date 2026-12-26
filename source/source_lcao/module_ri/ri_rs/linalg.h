#ifndef ABACUS_RIRS_LINALG_H
#define ABACUS_RIRS_LINALG_H

#include "distributed_matrix.h"
#include "distribution.h"
#include <algorithm>
#include <complex>
#include <functional>
#include <stdexcept>
#include <vector>

namespace rirs
{
namespace distributed
{
// Leave room for the next device tile when choosing a panel for GEMM or TRSM.
constexpr size_t device_reserve = size_t(512) << 20;
constexpr size_t gemm_workspace_limit = size_t(4) << 30;
constexpr size_t solve_workspace_limit = size_t(1) << 30;

inline int smaller_panel(int width, int stripe)
{
    const int half = width / 2 / stripe * stripe;
    return std::max(stripe, half);
}

// The Mp APIs return device and host workspace sizes in bytes.
struct Workspace
{
    Buffer device;
    DeviceBuffer<int> info;
    std::vector<char> host;
    size_t wd = 0;
    size_t wh = 0;

    void allocate()
    {
        const size_t doubles = wd / sizeof(double) + (wd % sizeof(double) != 0);
        device.reserve(doubles);
        host.resize(wh);
    }

    int* status()
    {
        info.reserve(1);
        return info.data;
    }

    void verify(Grid& grid, const char* operation)
    {
        grid.sync();
        int code = -1;
        check(cudaMemcpy(&code, status(), sizeof(code), cudaMemcpyDeviceToHost), "solver info");
        check(code, operation);
    }
};

template<class T>
inline void product(Tile<T>& c, const Tile<T>& a, const Tile<T>& b,
                    cublasOperation_t ta, cublasOperation_t tb, double multiplier, double previous)
{
    const T alpha = multiplier;
    const T beta = previous;
    const int m = ta == CUBLAS_OP_N ? a.m : a.n;
    const int k = ta == CUBLAS_OP_N ? a.n : a.m;
    const int n = tb == CUBLAS_OP_N ? b.n : b.m;
    const int inner = tb == CUBLAS_OP_N ? b.m : b.n;
    if (m != c.m || n != c.n || k != inner)
    {
        throw std::invalid_argument("RI-RS distributed GEMM shape");
    }
    if (!c.grid.use_mp)
    {
        if (c.grid.rank) return;
        check(cublasGemmEx(c.grid.blas, ta, tb, m, n, k, &alpha, a.ptr(), a.type, a.m, b.ptr(), b.type,
                           b.m, &beta, c.ptr(), c.type, m, CUBLAS_COMPUTE_64F, CUBLAS_GEMM_DEFAULT), "local GEMM");
        return;
    }
#if defined(__CUBLASMP) && defined(__CUSOLVERMP)
    Workspace w;
    cublasMpHandle_t h = c.grid.handles.cublasmp_handle;
    // The transpose workspace grows with the output dimension of the
    // transposed operand. Split that dimension, retaining the complete dot.
    const bool by_row = ta != CUBLAS_OP_N;
    const int outer = by_row ? m : n;
    const int stripe = c.grid.stripe(outer);
    const std::function<void(int, int)> query = [&](int first, int width) {
        const int i = by_row ? first + 1 : 1;
        const int j = by_row ? 1 : first + 1;
        const int height = by_row ? width : m;
        const int columns = by_row ? n : width;
        check(cublasMpGemm_bufferSize(h, ta, tb, height, columns, k,
                                      &alpha, a.ptr(), 1, i, a.blas, b.ptr(), j, 1, b.blas,
                                      &beta, c.ptr(), i, j, c.blas, CUBLAS_COMPUTE_64F,
                                      &w.wd, &w.wh), "GEMM size");
    };
    int width = outer;
    query(0, width);
    if (by_row || tb != CUBLAS_OP_N)
    {
        size_t available;
        size_t total;
        check(cudaMemGetInfo(&available, &total), "GEMM memory");
        const size_t budget = available > device_reserve ? available - device_reserve : 0;
        const size_t limit = std::min(budget, gemm_workspace_limit);
        while (width > stripe && (available < device_reserve || w.wd > limit))
        {
            width = smaller_panel(width, stripe);
            query(0, width);
        }
        Parallel::reduce_min(width, c.grid.domain);
    }
    for (int first = 0; first < outer;)
    {
        const int remaining = outer - first;
        const int extent = std::min(width, remaining);
        const int i = by_row ? first + 1 : 1;
        const int j = by_row ? 1 : first + 1;
        if (width != outer) query(first, extent);
        w.allocate();
        const int height = by_row ? extent : m;
        const int columns = by_row ? n : extent;
        check(cublasMpGemm(h, ta, tb, height, columns, k,
                           &alpha, a.ptr(), 1, i, a.blas, b.ptr(), j, 1, b.blas,
                           &beta, c.ptr(), i, j, c.blas, CUBLAS_COMPUTE_64F,
                           w.device.data, w.wd, w.host.data(), w.wh), "GEMM");
        c.grid.sync();
        first += extent;
    }
#endif
}

template<class T>
inline void factor(Tile<T>& a, const char* operation)
{
    if (!a.grid.use_mp)
    {
        if (a.grid.rank) return;
        a.grid.solver->factor(CUBLAS_FILL_MODE_LOWER, a.m, a.ptr(), operation);
        return;
    }
#if defined(__CUBLASMP) && defined(__CUSOLVERMP)
    Workspace w;
    cusolverMpHandle_t h = a.grid.handles.cusolvermp_handle;
    check(cusolverMpPotrf_bufferSize(h, CUBLAS_FILL_MODE_LOWER, a.m, a.ptr(), 1, 1, a.solver,
                                     a.type, &w.wd, &w.wh), "POTRF size");
    w.allocate();
    check(cusolverMpPotrf(h, CUBLAS_FILL_MODE_LOWER, a.m, a.ptr(), 1, 1, a.solver,
                          a.type, w.device.data, w.wd, w.host.data(), w.wh, w.status()), "POTRF");
    w.verify(a.grid, operation);
#endif
}

// Row ownership is cyclic, so every local column of the upper triangular
// matrix has a contiguous prefix ending at or above its global diagonal.
template<class T>
inline size_t upper_elements(const Tile<T>& v)
{
    size_t result = 0;
    for (int j = 0; j < v.cols; ++j)
    {
        const int length = v.col(j) + 1;
        result += local_count(length, v.grid.ir, v.grid.nr, v.grid.block);
    }
    return result;
}

template<class T>
inline void load_whitening(Tile<T>& t, const std::vector<T>& packed)
{
    if (packed.size() != upper_elements(t)) throw std::invalid_argument("whitening shape");
    if (!t.elements) return;
    const int block = t.grid.panel_width(t.cols);
    std::vector<T> buffer(size_t(t.rows) * block);
    size_t pos = 0;
    for (int first = 0; first < t.cols;)
    {
        const int remaining = t.cols - first;
        const int count = std::min(block, remaining);
        for (int j = 0; j < count; ++j)
        {
            const int column = first + j;
            const int length = t.col(column) + 1;
            const int height = local_count(length, t.grid.ir, t.grid.nr, t.grid.block);
            T* dst = buffer.data() + size_t(j) * t.rows;
            if (height)
            {
                const T* src = packed.data() + pos;
                std::copy_n(src, height, dst);
            }
            T* remainder = dst + height;
            const int zeros = t.rows - height;
            std::fill_n(remainder, zeros, T());
            pos += height;
        }
        T* panel = t.ptr() + size_t(first) * t.rows;
        const size_t elements = size_t(count) * t.rows;
        upload(panel, buffer.data(), elements);
        first += count;
    }
}

inline void local_whiten(Matrix& v, Matrix& t, int cols)
{
    const double one = 1.;
    check(cublasDtrsm(v.grid.blas, CUBLAS_SIDE_LEFT, CUBLAS_FILL_MODE_LOWER, v.adjoint,
                      CUBLAS_DIAG_NON_UNIT, v.m, cols, &one, v.ptr(), v.m, t.ptr(), t.m), "local TRSM");
}

inline void local_whiten(Tile<std::complex<double>>& v, Tile<std::complex<double>>& t, int cols)
{
    const cuDoubleComplex one = {1., 0.};
    const cuDoubleComplex* lower = reinterpret_cast<const cuDoubleComplex*>(v.ptr());
    cuDoubleComplex* upper = reinterpret_cast<cuDoubleComplex*>(t.ptr());
    check(cublasZtrsm(v.grid.blas, CUBLAS_SIDE_LEFT, CUBLAS_FILL_MODE_LOWER, v.adjoint,
                      CUBLAS_DIAG_NON_UNIT, v.m, cols, &one, lower, v.m, upper, t.m), "local ZTRSM");
}

// For V = L L^H, T = L^-H is a full-rank whitening factor (T T^H = V^-1).
// Use one distributed identity panel if the full output and workspace fit.
// All panels start at process-column cycle boundaries, including the tail.
template<class T>
inline void whiten(Tile<T>& v, std::vector<T>& local)
{
    if (!v.grid.use_mp && v.grid.rank)
    {
        local.clear();
        return;
    }
    factor(v, "V is not positive definite");
    const int block = v.grid.block;
    const int stripe = v.grid.use_mp ? v.grid.stripe(v.n) : std::min(2048, v.n);
    Workspace w;
    size_t available;
    size_t total;
    check(cudaMemGetInfo(&available, &total), "TRSM available memory");
    int width = v.n;
#if defined(__CUBLASMP) && defined(__CUSOLVERMP)
    const T alpha = 1.;
    cublasMpHandle_t h = v.grid.handles.cublasmp_handle;
    const std::function<void(const Tile<T>&, int)> query = [&](const Tile<T>& rhs, int columns) {
        check(cublasMpTrsm_bufferSize(h, CUBLAS_SIDE_LEFT, CUBLAS_FILL_MODE_LOWER, v.adjoint,
                                      CUBLAS_DIAG_NON_UNIT, v.m, columns, &alpha, v.ptr(), 1, 1, v.blas,
                                      rhs.ptr(), 1, 1, rhs.blas, CUBLAS_COMPUTE_64F, &w.wd, &w.wh),
              "metric TRSM size");
    };
#endif
    for (;;)
    {
#if defined(__CUBLASMP) && defined(__CUSOLVERMP)
        if (v.grid.use_mp) query(v, width);
#endif
        const int columns = local_count(width, v.grid.ic, v.grid.nc, block);
        const size_t elements = size_t(std::max(1, v.rows)) * std::max(1, columns);
        const size_t budget = available > device_reserve ? available - device_reserve : 0;
        int fits = w.wd <= budget && elements <= (budget - w.wd) / sizeof(T);
        if (v.grid.use_mp && v.grid.size > 1) Parallel::reduce_min(fits, v.grid.domain);
        if (fits) break;
        if (width <= stripe) throw std::runtime_error("RI-RS metric TRSM panel exceeds available GPU memory");
        width = smaller_panel(width, stripe);
    }
    Tile<T> t(v.grid, v.m, width);
    const size_t entries = upper_elements(v);
    local.resize(entries);
    size_t pos = 0;
    const int panel = v.grid.panel_width(width);
    std::vector<T> buffer(size_t(v.rows) * panel);
    for (int first = 0; first < v.n;)
    {
        const int remaining = v.n - first;
        const int count = std::min(width, remaining);
        const int cols = local_count(count, v.grid.ic, v.grid.nc, block);
        for (int offset = 0; t.rows && offset < cols;)
        {
            const int remaining_cols = cols - offset;
            const int length = std::min(panel, remaining_cols);
            const size_t elements = size_t(length) * t.rows;
            std::fill_n(buffer.data(), elements, T());
            for (int j = 0; j < length; ++j)
            {
                const int column = offset + j;
                const int d = first + t.col(column);
                const int i = t.grid.local_row(d);
                if (i >= 0) buffer[i + size_t(j) * t.rows] = 1.;
            }
            T* destination = t.ptr() + size_t(offset) * t.rows;
            upload(destination, buffer.data(), elements);
            offset += length;
        }
        if (!v.grid.use_mp)
        {
            local_whiten(v, t, count);
        }
#if defined(__CUBLASMP) && defined(__CUSOLVERMP)
        else
        {
            query(t, count);
            w.allocate();
            check(cublasMpTrsm(h, CUBLAS_SIDE_LEFT, CUBLAS_FILL_MODE_LOWER, v.adjoint,
                               CUBLAS_DIAG_NON_UNIT, v.m, count, &alpha, v.ptr(), 1, 1, v.blas,
                               t.ptr(), 1, 1, t.blas, CUBLAS_COMPUTE_64F, w.device.data, w.wd,
                               w.host.data(), w.wh), "metric TRSM");
            v.grid.sync();
        }
#endif
        for (int offset = 0; t.rows && offset < cols;)
        {
            const int remaining_cols = cols - offset;
            const int length = std::min(panel, remaining_cols);
            T* source = t.ptr() + size_t(offset) * t.rows;
            const size_t elements = size_t(length) * t.rows;
            download(buffer.data(), source, elements);
            for (int j = 0; j < length; ++j)
            {
                const int column = offset + j;
                const int prefix = first + t.col(column) + 1;
                const int height = local_count(prefix, t.grid.ir, t.grid.nr, t.grid.block);
                if (height)
                {
                    const T* src = buffer.data() + size_t(j) * t.rows;
                    T* dst = local.data() + pos;
                    std::copy_n(src, height, dst);
                }
                pos += height;
            }
            offset += length;
        }
        first += count;
    }
    if (pos != local.size()) throw std::runtime_error("incomplete triangular factor");
}

template<class T>
inline void rescale(Tile<T>& b, const Row& scale)
{
    b.transform([&](T* panel, int, int width) {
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

template<class T>
inline void solve(const Tile<T>& a, Tile<T>& b, const Row& scale)
{
    if (!a.grid.use_mp && a.grid.rank) return;
    rescale(b, scale);
    if (!a.grid.use_mp)
    {
        a.grid.solver->solve(CUBLAS_FILL_MODE_LOWER, a.m, b.n, a.ptr(), b.ptr());
        rescale(b, scale);
        return;
    }
#if defined(__CUBLASMP) && defined(__CUSOLVERMP)
    Workspace w;
    cusolverMpHandle_t h = a.grid.handles.cusolvermp_handle;
    check(cusolverMpPotrs_bufferSize(h, CUBLAS_FILL_MODE_LOWER, a.m, b.n, a.ptr(), 1, 1, a.solver,
                                     b.ptr(), 1, 1, b.solver, a.type, &w.wd, &w.wh), "full POTRS size");
    const bool full = w.wd <= solve_workspace_limit;
    int width = full ? b.n : b.grid.stripe(b.n);
    Parallel::reduce_min(width, a.grid.domain);
    for (int j = 0; j < b.n;)
    {
        const int remaining = b.n - j;
        const int nrhs = std::min(width, remaining);
        const int col = j + 1;
        check(cusolverMpPotrs_bufferSize(h, CUBLAS_FILL_MODE_LOWER, a.m, nrhs, a.ptr(), 1, 1, a.solver,
                                         b.ptr(), 1, col, b.solver, a.type, &w.wd, &w.wh), "POTRS size");
        w.allocate();
        check(cusolverMpPotrs(h, CUBLAS_FILL_MODE_LOWER, a.m, nrhs, a.ptr(), 1, 1, a.solver,
                              b.ptr(), 1, col, b.solver, a.type, w.device.data, w.wd,
                              w.host.data(), w.wh, w.status()), "POTRS");
        w.verify(a.grid, "RI-RS triangular solve");
        j += nrhs;
    }
#endif
    rescale(b, scale);
}
} // namespace distributed
} // namespace rirs
#endif

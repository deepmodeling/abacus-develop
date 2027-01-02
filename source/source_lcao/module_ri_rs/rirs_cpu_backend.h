#ifndef ABACUS_RIRS_CPU_BACKEND_H
#define ABACUS_RIRS_CPU_BACKEND_H

// Host buffers, OpenMP helpers and BLAS operations for the RI-RS CPU backend.
#include "sparse_ao.h"
#include "source_base/module_external/blas_connector.h"
#include <algorithm>
#ifdef _OPENMP
#include <omp.h>
#endif

namespace rirs
{
namespace cpu
{
inline int threads()
{
#ifdef _OPENMP
    return omp_get_max_threads();
#else
    return 1;
#endif
}

inline int thread()
{
#ifdef _OPENMP
    return omp_get_thread_num();
#else
    return 0;
#endif
}

// RI-RS stores contiguous columns, whereas BlasConnector::gemm takes rows.
// Each worker owns a contiguous set of output columns, even for B^T.
inline void gemm(char ta, char tb, int m, int n, int k, double alpha, const double* lhs,
                 const double* rhs_cols, double beta, double* product)
{
    const int lda = ta == 'T' ? k : m;
    const int ldb = tb == 'T' ? n : k;
    const int stride = tb == 'T' ? 1 : k;
    constexpr size_t min_omp_ops = 262144;
    constexpr int min_omp_cols = 32;
    constexpr int cols_per_task = 16;
    const size_t mult_count = size_t(m) * n * k;
    int col_batches = 1;
    if (mult_count >= min_omp_ops && n >= min_omp_cols)
    {
        const int max_threads = threads();
        const int col_tasks = n / cols_per_task;
        col_batches = std::min(max_threads, col_tasks);
    }
    if (col_batches == 1)
    {
        BlasConnector::gemm(tb,ta,n,m,k,alpha,rhs_cols,ldb,lhs,lda,beta,product,m);
        return;
    }
#pragma omp parallel for schedule(static)
    for (int i = 0; i < col_batches; ++i)
    {
        const size_t first = size_t(n)*i/col_batches;
        const int count = size_t(n)*(i+1)/col_batches-first;
        const double* rhs = rhs_cols+first*stride;
        double* out = product+first*m;
        BlasConnector::gemm(tb,ta,count,m,k,alpha,rhs,ldb,lhs,lda,beta,out,m);
    }
}

template<class T>
struct HostBuffer
{
    std::vector<T> storage;
    T* ptr = nullptr;
    void clear()
    {
        std::vector<T>().swap(storage);
        ptr = nullptr;
    }
    void load(const std::vector<T>& values)
    {
        storage = values;
        ptr = storage.data();
    }
    void zero(size_t count)
    {
        const T zero_value{};
        storage.assign(count, zero_value);
        ptr = storage.data();
    }
};

class Matrices
{
  public:
    void clear() {}
    RealArray multiply(int m, int n, int k, const RealArray& left, const RealArray& right)
    {
        constexpr bool trans_right = false;
        return multiply(m, n, k, left, right, trans_right);
    }
    RealArray multiply(int m, int n, int k, const RealArray& left, const RealArray& right, bool trans_right)
    {
        if (left.size()!=size_t(m)*k || right.size()!=size_t(n)*k)
            throw std::invalid_argument("RI-RS GEMM shape");
        const size_t out_elems = size_t(m) * n;
        RealArray out(out_elems);
        if (out.empty() || !k) return out;
        const char op = trans_right ? 'T' : 'N';
        constexpr double one = 1.;
        constexpr double overwrite = 0.;
        const double* lhs_ptr = left.data();
        const double* rhs_ptr = right.data();
        double* prod_ptr = out.data();
        gemm('N', op, m, n, k, one, lhs_ptr, rhs_ptr, overwrite, prod_ptr);
        return out;
    }
};
}

struct CPU
{
    using Buffer = cpu::HostBuffer<double>;
    using Index = cpu::HostBuffer<int>;
    template<class T> using Records = cpu::HostBuffer<T>;
    using Matrices = cpu::Matrices;
    struct Blas {};
    static constexpr bool streaming = false;
    static int padded(int k) { return k; }
    static void factor_gram(RealArray& gram, RealArray& fit_rhs, int n, int nrhs);
    static void solve_gram(const RealArray& factor, RealArray& rhs, int n, int nrhs);
};
}
#endif

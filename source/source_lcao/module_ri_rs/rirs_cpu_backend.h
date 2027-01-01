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
inline void gemm(char ta, char tb, int m, int n, int k, double alpha, const double* a,
                 const double* b, double beta, double* c)
{
    const int lda = ta == 'T' ? k : m;
    const int ldb = tb == 'T' ? n : k;
    const int stride = tb == 'T' ? 1 : k;
    const int blocks = size_t(m)*n*k >= 262144 && n >= 32 ? std::min(threads(),n/16) : 1;
    if (blocks == 1)
    {
        BlasConnector::gemm(tb,ta,n,m,k,alpha,b,ldb,a,lda,beta,c,m);
        return;
    }
#pragma omp parallel for schedule(static)
    for (int i = 0; i < blocks; ++i)
    {
        const size_t first = size_t(n)*i/blocks;
        const int count = size_t(n)*(i+1)/blocks-first;
        const double* rhs = b+first*stride;
        double* out = c+first*m;
        BlasConnector::gemm(tb,ta,count,m,k,alpha,rhs,ldb,a,lda,beta,out,m);
    }
}

template<class T>
struct HostBuffer
{
    std::vector<T> storage;
    T* data = nullptr;
    void clear()
    {
        std::vector<T>().swap(storage);
        data = nullptr;
    }
    void load(const std::vector<T>& values)
    {
        storage = values;
        data = storage.data();
    }
    void zero(size_t count)
    {
        storage.assign(count,T());
        data = storage.data();
    }
};

class Matrices
{
  public:
    void clear() {}
    Row multiply(int m, int n, int k, const Row& left, const Row& right)
    {
        return multiply(m,n,k,left,right,false);
    }
    Row multiply(int m, int n, int k, const Row& left, const Row& right, bool transpose)
    {
        if (left.size()!=size_t(m)*k || right.size()!=size_t(n)*k)
            throw std::invalid_argument("RI-RS GEMM shape");
        Row out(size_t(m)*n);
        const char op = transpose ? 'T' : 'N';
        if (m && n && k) gemm('N',op,m,n,k,1.,left.data(),right.data(),0.,out.data());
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
    static void factorize(Row& gram, Row& moment, int n, int p);
    static void solve(const Row& factor, Row& rhs, int n, int p);
};
}
#endif

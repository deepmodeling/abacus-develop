#include "cpu.h"
#include "sparse_grid.h"
#include "source_base/module_external/lapack_connector.h"
#include <numeric>

namespace rirs
{
// LapackConnector reverses uplo for its row-major convention. The RI-RS
// column-major factor is lower triangular, as in cuSOLVER.
void CPU::factorize(Row& gram, Row& moment, int n, int p)
{
    int info = 0;
    LapackConnector::potrf('U',n,gram.data(),n,info);
    if (info) throw std::runtime_error("Local product Gram factorization, info="+std::to_string(info));
    solve(gram,moment,n,p);
}

void CPU::solve(const Row& factor, Row& rhs, int n, int p)
{
    constexpr int batch = 96;
    int failure = 0;
#pragma omp parallel for schedule(static) reduction(max:failure) if (p > batch)
    for (int first = 0; first < p; first += batch)
    {
        const int remaining = p-first;
        const int columns = std::min(remaining,batch);
        double* b = rhs.data()+size_t(n)*first;
        int info = 0;
        LapackConnector::potrs('U',n,columns,factor.data(),n,b,n,info);
        failure = std::max(failure,std::abs(info));
    }
    if (failure) throw std::runtime_error("RI-RS POTRS invalid argument "+std::to_string(failure));
}

namespace sparse
{
namespace
{
void ao_tile(const Star<CPU>& star, int k, const int* offsets, double* tile, double* matrix, bool reverse)
{
    // Multiple translated columns can alias a real-space AO block. Scatter
    // in column order, parallelize only the much larger indirect gather.
#pragma omp parallel for schedule(static) if (!reverse && star.width > 32)
    for (int col = 0; col < star.width; ++col)
    {
        const int* j = star.right.data+3*col;
        const int* blocks = star.blocks.data+star.leading*j[0];
        double* column = tile+size_t(k)*col;
        for (int row = 0; row < k; ++row)
        {
            const int* i = star.left.data+3*row;
            const int pos = offsets[blocks[i[0]]]+i[1]+i[2]*j[1];
            if (reverse) matrix[pos] += column[row];
            else column[row] = matrix[pos];
        }
    }
}
}

template<>
void SparseGrid<CPU>::exchange_star(const Star<CPU>& star, double* density, Row* xbar,
                                    std::vector<Row>* vbar, Row* dot)
{
    const int a = star.atom;
    const int n = samples[a].rows;
    const int k = dimension(samples[a].columns.size());
    const int u = star.width;
    const double* phi = orbitals.data+first[a];
    scratch.storage.resize(size_t(k)*u);
    partial.storage.resize(size_t(n)*u);
    double* tile = scratch.storage.data();
    double* xd = partial.storage.data();
    adjoint.zero(size_t(n)*u);
    ao_tile(star,k,offsets.data,tile,density,false);
    cpu::gemm('N','N',n,u,k,1.,phi,tile,0.,xd);

    for (const Strip<CPU>& strip : star.strips)
    {
        const int t = strip.n;
        const int w = strip.k;
        const size_t nw = size_t(n)*w;
        const size_t nt = size_t(n)*t;
        const int workers = std::min(cpu::threads(),strip.tile);
        panel.storage.resize(nw*strip.tile);
        pairs.storage.resize(nt*workers);
        for (int first_pair = 0; first_pair < strip.count; first_pair += strip.tile)
        {
            const int remaining = strip.count-first_pair;
            const int count = std::min(strip.tile,remaining);
            const int* indices = strip.slots.data+size_t(w)*first_pair;
#pragma omp parallel for schedule(static) num_threads(workers) if (count > 1)
            for (int b = 0; b < count; ++b)
            {
                const int j = first_pair+b;
                double* pair = pairs.storage.data()+nt*cpu::thread();
                double* x = panel.storage.data()+nw*b;
                const double* y = orbitals.data+strip.atoms.data[j];
                const double* v = star.interaction.data+strip.first+nt*j;
                for (int c = 0; c < w; ++c)
                {
                    const double* from = xd+size_t(indices[size_t(b)*w+c])*n;
                    std::copy_n(from,n,x+size_t(c)*n);
                }
                BlasConnector::gemm('T','N',t,n,w,1.,y,t,x,n,0.,pair,n);
                if (vbar)
                {
                    const size_t e = strip.order[j];
                    Row& block = (*vbar)[e];
                    block.resize(nt);
                    for (size_t i = 0; i < nt; ++i) block[i] += pair[i]*pair[i];
                    (*dot)[e] = std::inner_product(block.begin(),block.end(),v,0.);
                }
                for (size_t i = 0; i < nt; ++i) pair[i] *= v[i];
                BlasConnector::gemm('N','N',w,n,t,1.,y,t,pair,n,0.,x,n);
            }
            // Each thread owns a band of rows, independent of slot aliases.
#pragma omp parallel for schedule(static) if (n > 64)
            for (int row = 0; row < n; row += 32)
            {
                const int length = std::min(32,n-row);
                for (size_t c = 0; c < size_t(count)*w; ++c)
                {
                    double* to = adjoint.data+size_t(indices[c])*n+row;
                    const double* from = panel.storage.data()+c*n+row;
                    for (int i = 0; i < length; ++i) to[i] += from[i];
                }
            }
        }
    }
    if (xbar)
    {
        xbar->resize(size_t(n)*k);
        cpu::gemm('N','T',n,k,u,4.,adjoint.data,tile,1.,xbar->data());
        return;
    }
    cpu::gemm('T','N',k,u,n,1.,phi,adjoint.data,0.,tile);
    ao_tile(star,k,offsets.data,tile,h.data,true);
}

template<>
void SparseGrid<CPU>::exchange(const double* density, double* projected, size_t count, int spin)
{
    if (stars.empty()) return;
    ao[spin].storage.assign(density,density+count);
    ao[spin].data = ao[spin].storage.data();
    h.zero(count);
    for (const Star<CPU>& star : stars) exchange_star(star,ao[spin].data,nullptr,nullptr,nullptr);
    std::copy_n(h.data,count,projected);
}
}
}

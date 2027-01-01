#include "rirs_cpu_backend.h"
#include "sparse_grid.h"
#include "source_base/module_external/blas_connector.h"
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
    constexpr double one = 1.;
    const double* lower = factor.data();
#pragma omp parallel for schedule(static) if (p > batch)
    for (int first = 0; first < p; first += batch)
    {
        const int remaining = p - first;
        const int columns = std::min(remaining, batch);
        double* rhs_panel = rhs.data() + size_t(n) * first;
        // Solve L Y = B, then L^T X = Y in the same column-major panel.
        dtrsm_("L", "L", "N", "N", &n, &columns, &one, lower, &n, rhs_panel, &n);
        dtrsm_("L", "L", "T", "N", &n, &columns, &one, lower, &n, rhs_panel, &n);
    }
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
        // Large pairs can exhaust the panel budget before filling the team.
        // Split their independent rows, keeping the full reduction dimension
        // and the original slot accumulation order. Each vbar has one writer.
        const int threads = cpu::threads();
        const int bands = vbar ? 1 : (threads+strip.tile-1)/strip.tile;
        constexpr int alignment = 16;
        const int span = alignment*bands;
        const int aligned_rows = alignment*((n+span-1)/span);
        const int rows = std::min(n,aligned_rows);
        const int tasks = strip.tile*((n+rows-1)/rows);
        const int workers = std::min(threads,tasks);
        const size_t stride = size_t(rows)*t;
        panel.storage.resize(nw*strip.tile);
        pairs.storage.resize(stride*workers);
        for (int first_pair = 0; first_pair < strip.count; first_pair += strip.tile)
        {
            const int remaining = strip.count-first_pair;
            const int count = std::min(strip.tile,remaining);
            const int* indices = strip.slots.data+size_t(w)*first_pair;
#pragma omp parallel for collapse(2) schedule(static) num_threads(workers) if (workers > 1)
            for (int b = 0; b < count; ++b)
            for (int row = 0; row < n; row += rows)
            {
                const int j = first_pair+b;
                const int height = std::min(rows,n-row);
                double* pair = pairs.storage.data()+stride*cpu::thread();
                double* x = panel.storage.data()+nw*b+row;
                const double* y = orbitals.data+strip.atoms.data[j];
                const double* v = star.interaction.data+strip.first+nt*j+row;
                for (int c = 0; c < w; ++c)
                {
                    const double* from = xd+size_t(indices[size_t(b)*w+c])*n+row;
                    std::copy_n(from,height,x+size_t(c)*n);
                }
                BlasConnector::gemm('T','N',t,height,w,1.,y,t,x,n,0.,pair,height);
                if (vbar)
                {
                    const size_t e = strip.order[j];
                    Row& block = (*vbar)[e];
                    block.resize(nt);
                    for (size_t i = 0; i < nt; ++i) block[i] += pair[i]*pair[i];
                    (*dot)[e] = std::inner_product(block.begin(),block.end(),v,0.);
                }
                for (int col = 0; col < t; ++col)
                    for (int i = 0; i < height; ++i)
                        pair[size_t(col)*height+i] *= v[size_t(col)*n+i];
                BlasConnector::gemm('N','N',w,height,t,1.,y,t,pair,height,0.,x,n);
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

#include "rirs_cpu_backend.h"
#include "sparse_grid.h"
#include "source_base/module_external/blas_connector.h"
#include "source_base/module_external/lapack_connector.h"
#include <numeric>

namespace rirs
{
// LapackConnector reverses uplo for its row-major convention. The RI-RS
// column-major factor is lower triangular, as in cuSOLVER.
void CPU::factor_gram(RealArray& gram, RealArray& fit_rhs, int n, int nrhs)
{
    int info = 0;
    double* gram_ptr = gram.data();
    LapackConnector::potrf('U', n, gram_ptr, n, info);
    if (info)
    {
        const std::string msg = "Local product Gram factorization, info=" + std::to_string(info);
        throw std::runtime_error(msg);
    }
    solve_gram(gram,fit_rhs,n,nrhs);
}

void CPU::solve_gram(const RealArray& factor, RealArray& rhs, int n, int nrhs)
{
    constexpr int batch = 96;
    constexpr double one = 1.;
    const double* lower = factor.data();
#pragma omp parallel for schedule(static) if (nrhs > batch)
    for (int first = 0; first < nrhs; first += batch)
    {
        const int remaining = nrhs - first;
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
void map_ao_tile(const AtomStar<CPU>& star, int k, const int* offsets, double* tile, double* matrix, bool reverse)
{
    // Multiple translated columns can alias a real-space AO block. Scatter
    // in column order, parallelize only the much larger indirect gather.
    constexpr int min_omp_cols = 32;
    const bool parallel_read = !reverse && star.width > min_omp_cols;
#pragma omp parallel for schedule(static) if (parallel_read)
    for (int col = 0; col < star.width; ++col)
    {
        const int* j = star.right.ptr+3*col;
        const int* ao_pair_ids = star.ao_pair_ids.ptr+star.leading*j[0];
        double* column = tile+size_t(k)*col;
        for (int row = 0; row < k; ++row)
        {
            const int* i = star.left.ptr+3*row;
            const int pos = offsets[ao_pair_ids[i[0]]]+i[1]+i[2]*j[1];
            if (reverse) matrix[pos] += column[row];
            else column[row] = matrix[pos];
        }
    }
}
}

template<>
void FockGrid<CPU>::fock_star(const AtomStar<CPU>& star, double* density, RealArray* xbar,
                                    std::vector<RealArray>* vbar, RealArray* dot)
{
    const int iat = star.atom;
    const int n = samples[iat].rows;
    const int k = dimension(samples[iat].columns.size());
    const int u = star.width;
    const double* phi = orbitals.ptr+first[iat];
    constexpr double one = 1.;
    constexpr double overwrite = 0.;
    constexpr bool gather_dm = false;
    constexpr bool scatter_fock = true;
    const size_t ao_elems = size_t(k) * u;
    const size_t xd_elems = size_t(n) * u;
    ao_panel.storage.resize(ao_elems);
    xd_panel.storage.resize(xd_elems);
    double* tile = ao_panel.storage.data();
    double* xd = xd_panel.storage.data();
    xd_adj.zero(xd_elems);
    map_ao_tile(star,k,offsets.ptr,tile,density,gather_dm);
    cpu::gemm('N','N',n,u,k,one,phi,tile,overwrite,xd);

    for (const PairBatch<CPU>& batch : star.batches)
    {
        const int t = batch.nfit_j;
        const int w = batch.nao_pad;
        const size_t nw = size_t(n)*w;
        const size_t nt = size_t(n)*t;
        // Large pairs can exhaust the panel budget before filling the team.
        // Split their independent rows, keeping the full reduction dimension
        // and the original slot accumulation order. Each vbar has one writer.
        const int threads = cpu::threads();
        const int bands = vbar ? 1 : (threads+batch.tile-1)/batch.tile;
        constexpr int alignment = 16;
        const int span = alignment*bands;
        const int aligned_rows = alignment*((n+span-1)/span);
        const int rows = std::min(n,aligned_rows);
        const int tasks = batch.tile*((n+rows-1)/rows);
        const int workers = std::min(threads,tasks);
        const size_t stride = size_t(rows)*t;
        const size_t xd_count = nw * batch.tile;
        const size_t rho_count = stride * workers;
        pair_xd.storage.resize(xd_count);
        pair_rho.storage.resize(rho_count);
        for (int first_pair = 0; first_pair < batch.count; first_pair += batch.tile)
        {
            const int remaining = batch.count-first_pair;
            const int count = std::min(batch.tile,remaining);
            const int* indices = batch.slots.ptr+size_t(w)*first_pair;
#pragma omp parallel for collapse(2) schedule(static) num_threads(workers) if (workers > 1)
            for (int ipair = 0; ipair < count; ++ipair)
            for (int row = 0; row < n; row += rows)
            {
                const int j = first_pair+ipair;
                const int row_count = n - row;
                const int height = std::min(rows, row_count);
                double* pair = pair_rho.storage.data()+stride*cpu::thread();
                double* x = pair_xd.storage.data()+nw*ipair+row;
                const double* y = orbitals.ptr+batch.phi_offsets.ptr[j];
                const double* v = star.interaction.ptr+batch.first+nt*j+row;
                for (int c = 0; c < w; ++c)
                {
                    const double* from = xd+size_t(indices[size_t(ipair)*w+c])*n+row;
                    double* xd_col = x + size_t(c) * n;
                    std::copy_n(from, height, xd_col);
                }
                BlasConnector::gemm('T','N',t,height,w,one,y,t,x,n,overwrite,pair,height);
                if (vbar)
                {
                    const size_t e = batch.order[j];
                    RealArray& block = (*vbar)[e];
                    block.resize(nt);
                    for (size_t i = 0; i < nt; ++i) block[i] += pair[i]*pair[i];
                    constexpr double trace_init = 0.;
                    (*dot)[e] = std::inner_product(block.begin(), block.end(), v, trace_init);
                }
                for (int col = 0; col < t; ++col)
                    for (int i = 0; i < height; ++i)
                        pair[size_t(col)*height+i] *= v[size_t(col)*n+i];
                BlasConnector::gemm('N','N',w,height,t,one,y,t,pair,height,overwrite,x,n);
            }
            // Each thread owns a band of rows, independent of slot aliases.
            constexpr int band_rows = 32;
            constexpr int min_omp_rows = 64;
#pragma omp parallel for schedule(static) if (n > min_omp_rows)
            for (int row = 0; row < n; row += band_rows)
            {
                const int row_count = n - row;
                const int length = std::min(band_rows, row_count);
                for (size_t c = 0; c < size_t(count)*w; ++c)
                {
                    double* to = xd_adj.ptr+size_t(indices[c])*n+row;
                    const double* from = pair_xd.storage.data()+c*n+row;
                    for (int i = 0; i < length; ++i) to[i] += from[i];
                }
            }
        }
    }
    if (xbar)
    {
        const size_t grad_elems = size_t(n) * k;
        xbar->resize(grad_elems);
        double* grad_ptr = xbar->data();
        constexpr double pair_grad = 4.; // Two endpoints times d(T^2)/dT.
        constexpr double accumulate = 1.;
        cpu::gemm('N', 'T', n, k, u, pair_grad, xd_adj.ptr, tile, accumulate, grad_ptr);
        return;
    }
    cpu::gemm('T','N',k,u,n,one,phi,xd_adj.ptr,overwrite,tile);
    map_ao_tile(star,k,offsets.ptr,tile,fock_r.ptr,scatter_fock);
}

template<>
void FockGrid<CPU>::build_fock(const double* density, double* projected, size_t count, int spin)
{
    if (stars.empty()) return;
    const double* dm_end = density + count;
    spin_dm[spin].storage.assign(density, dm_end);
    spin_dm[spin].ptr = spin_dm[spin].storage.data();
    fock_r.zero(count);
    for (const AtomStar<CPU>& star : stars) fock_star(star,spin_dm[spin].ptr,nullptr,nullptr,nullptr);
    std::copy_n(fock_r.ptr,count,projected);
}
}
}

#include "../../sparse_grid.h"
#include "local_exx_solver.h"
#include <numeric>

namespace rirs
{
void Cuda::factor_gram(RealArray& gram, RealArray& fit_rhs, int n, int nrhs)
{
    Buffer gram_buf;
    Buffer rhs_buf;
    gram_buf.load(gram);
    rhs_buf.load(fit_rhs);
    GramCholesky solver;
    solver.factor_gram(CUBLAS_FILL_MODE_LOWER, n, gram_buf.ptr, "Local product Gram factorization");
    distributed::download(gram.data(), gram_buf.ptr, gram.size());
    solver.solve_gram(CUBLAS_FILL_MODE_LOWER, n, nrhs, gram_buf.ptr, rhs_buf.ptr);
    distributed::download(fit_rhs.data(), rhs_buf.ptr, fit_rhs.size());
}

void Cuda::solve_gram(const RealArray& factor, RealArray& zbar, int n, int nrhs)
{
    Buffer gram_buf;
    Buffer rhs_buf;
    gram_buf.load(factor);
    rhs_buf.load(zbar);
    GramCholesky solver;
    solver.solve_gram(CUBLAS_FILL_MODE_LOWER, n, nrhs, gram_buf.ptr, rhs_buf.ptr);
    distributed::download(zbar.data(), rhs_buf.ptr, zbar.size());
}

namespace sparse
{
namespace
{
constexpr int threads = 256;

int launch_blocks(size_t count)
{
    const size_t grid = (count + threads - 1) / threads;
    return dimension(grid);
}

__global__ void map_ao_tile(size_t count, int leading, const int* offsets, const int* ao_pair_ids, int k,
                        const int* row, const int* column, double* tile, double* matrix, bool reverse)
{
    const size_t id = size_t(blockIdx.x) * blockDim.x + threadIdx.x;
    if (id >= count) return;
    const int* i = row + 3 * (id % k);
    const int* j = column + 3 * (id / k);
    const int block = ao_pair_ids[i[0] + leading*j[0]];
    const int pos = offsets[block] + i[1] + i[2]*j[1];
    double* matrix_slot = matrix + pos;
    if (reverse) atomicAdd(matrix_slot, tile[id]);
    else tile[id] = matrix[pos];
}

__global__ void gather_xd(size_t count, int rows, const int* indices, const double* from, double* to)
{
    const size_t id = size_t(blockIdx.x) * blockDim.x + threadIdx.x;
    if (id >= count) return;
    const int col = indices[id / rows];
    to[id] = col < 0 ? 0. : from[size_t(col) * rows + id % rows];
}

__global__ void gather_phi(size_t count, int stride, const int* begins, const double* from, double* to)
{
    const size_t id = size_t(blockIdx.x) * blockDim.x + threadIdx.x;
    if (id < count) to[id] = from[begins[id / stride] + id % stride];
}

__global__ void scatter_xd(size_t count, int rows, const int* indices, const double* from, double* to)
{
    const size_t id = size_t(blockIdx.x) * blockDim.x + threadIdx.x;
    if (id >= count) return;
    const int col = indices[id / rows];
    if (col < 0) return;
    double* adj_slot = to + size_t(col) * rows + id % rows;
    atomicAdd(adj_slot, from[id]);
}

__global__ void weight_pair(size_t count, double* d, const double* v)
{
    const size_t id = size_t(blockIdx.x) * blockDim.x + threadIdx.x;
    if (id < count) d[id] *= v[id];
}

void check_blas(cublasStatus_t status)
{
    if (status != CUBLAS_STATUS_SUCCESS) throw std::runtime_error("Sparse HSE GEMM failed");
}

}

// D_IJ = D(j_cell-i_cell). Share X_A D across all translated neighbors
// and scatter the transpose map in reverse order, including wraparound.
template<>
void FockGrid<Cuda>::fock_star(const AtomStar<Cuda>& star, double* density, RealArray* xbar, std::vector<RealArray>* vbar, RealArray* dot)
{
    const int iat = star.atom;
    const int n = samples[iat].rows;
    const int k = dimension(samples[iat].columns.size());
    const int u = star.width;
    const size_t ku = size_t(k) * u;
    const size_t nu = size_t(n) * u;
    const double* phi = orbitals.ptr + first[iat];
    const double one = 1.;
    const double zero = 0.;
    ao_panel.reserve(ku);
    xd_panel.reserve(nu);
    xd_adj.zero(nu);
    constexpr bool gather_dm = false;
    constexpr bool scatter_fock = true;
    const int ao_blocks = launch_blocks(ku);
    map_ao_tile<<<ao_blocks, threads>>>(ku, star.leading, offsets.ptr, star.ao_pair_ids.ptr, k, star.left.ptr,
                                 star.right.ptr, ao_panel.ptr, density, gather_dm);
    const cublasStatus_t xd_status = cublasDgemm(handle, CUBLAS_OP_N, CUBLAS_OP_N, n, u, k, &one, phi, n, ao_panel.ptr,
                        k, &zero, xd_panel.ptr, n);
    check_blas(xd_status);
    for (const PairBatch<Cuda>& batch : star.batches)
    {
        const int t = batch.nfit_j;
        const int w = batch.nao_pad;
        const int nw = n * w;
        const int tw = t * w;
        const int nt = n * t;
        for (int j = 0; j < batch.count; j += batch.tile)
        {
            const int todo = batch.count - j;
            const int batch_count = std::min(batch.tile, todo);
            const size_t pn = size_t(nw) * batch_count;
            const size_t xn = size_t(tw) * batch_count;
            const size_t vn = size_t(nt) * batch_count;
            pair_xd.reserve(pn);
            pair_phi.reserve(xn);
            pair_rho.reserve(vn);
            const int* indices = batch.slots.ptr + size_t(j) * w;
            const int* phi_offsets = batch.phi_offsets.ptr + j;
            const size_t first_pair = batch.first+size_t(j)*nt;
            const double* v;
            if (star.host_v.empty()) v = star.interaction.ptr+first_pair;
            else
            {
                const double* source = star.host_v.data()+first_pair;
                v_tile.reserve(vn);
                distributed::upload(v_tile.ptr,source,vn);
                v = v_tile.ptr;
            }
            const int xd_blocks = launch_blocks(pn);
            const int phi_blocks = launch_blocks(xn);
            const int rho_blocks = launch_blocks(vn);
            gather_xd<<<xd_blocks, threads>>>(pn, n, indices, xd_panel.ptr, pair_xd.ptr);
            gather_phi<<<phi_blocks, threads>>>(xn, tw, phi_offsets, orbitals.ptr, pair_phi.ptr);
            const cublasStatus_t rho_status = cublasDgemmStridedBatched(handle, CUBLAS_OP_N, CUBLAS_OP_T, n, t, w, &one,
                                               pair_xd.ptr, n, nw, pair_phi.ptr, t, tw, &zero,
                                               pair_rho.ptr, n, nt, batch_count);
            check_blas(rho_status);
            if (vbar)
            {
                RealArray tile(vn);
                distributed::download(tile.data(), pair_rho.ptr, vn);
                for (double& x : tile) x *= x;
                RealArray potential(vn);
                distributed::download(potential.data(),v,vn);
                for (int l = 0; l < batch_count; ++l)
                {
                    const size_t e = batch.order[j+l];
                    RealArray& block = (*vbar)[e];
                    block.resize(nt);
                    for (int i = 0; i < nt; ++i) block[i] += tile[nt*l+i];
                    const double* pot_col = potential.data()+nt*l;
                    constexpr double trace_init = 0.;
                    (*dot)[e] = std::inner_product(block.begin(), block.end(), pot_col, trace_init);
                }
            }
            weight_pair<<<rho_blocks, threads>>>(vn, pair_rho.ptr, v);
            const cublasStatus_t adj_status = cublasDgemmStridedBatched(handle, CUBLAS_OP_N, CUBLAS_OP_N, n, w, t, &one,
                                               pair_rho.ptr, n, nt, pair_phi.ptr, t, tw, &zero,
                                               pair_xd.ptr, n, nw, batch_count);
            check_blas(adj_status);
            scatter_xd<<<xd_blocks, threads>>>(pn, n, indices, pair_xd.ptr, xd_adj.ptr);
        }
    }
    if (xbar)
    {
        // Both ends of every directed pair, d(T^2)/dT = 2T.
        const double pair_grad = 4.;
        const size_t grad_elems = size_t(n) * k;
        xd_panel.reserve(grad_elems);
        const cublasStatus_t grad_status = cublasDgemm(handle, CUBLAS_OP_N, CUBLAS_OP_T, n, k, u, &pair_grad, xd_adj.ptr, n,
                            ao_panel.ptr, k, &zero, xd_panel.ptr, n);
        check_blas(grad_status);
        if (xbar->empty())
        {
            xbar->resize(grad_elems);
            distributed::download(xbar->data(),xd_panel.ptr,xbar->size());
        }
        else
        {
            RealArray second(xbar->size());
            distributed::download(second.data(),xd_panel.ptr,second.size());
            for (size_t i = 0; i < second.size(); ++i) (*xbar)[i] += second[i];
        }
        return;
    }
    const cublasStatus_t fock_status = cublasDgemm(handle, CUBLAS_OP_T, CUBLAS_OP_N, k, u, n, &one, phi, n, xd_adj.ptr,
                        n, &zero, ao_panel.ptr, k);
    check_blas(fock_status);
    map_ao_tile<<<ao_blocks, threads>>>(ku, star.leading, offsets.ptr, star.ao_pair_ids.ptr, k, star.left.ptr,
                                 star.right.ptr, ao_panel.ptr, fock_r.ptr, scatter_fock);
}

template<>
void FockGrid<Cuda>::build_fock(const double* density, double* projected, size_t count, int spin)
{
    if (stars.empty()) return;
    spin_dm[spin].reserve(count);
    distributed::upload(spin_dm[spin].ptr, density, count);
    fock_r.zero(count);
    for (const AtomStar<Cuda>& star : stars) fock_star(star,spin_dm[spin].ptr,nullptr,nullptr,nullptr);
    distributed::download(projected, fock_r.ptr, count);
}

}
}

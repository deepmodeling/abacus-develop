#include "../../sparse_grid.h"
#include "local_exx_solver.h"
#include <unordered_map>
#include <numeric>

namespace rirs
{
void Cuda::factorize(Row& gram, Row& moment, int n, int p)
{
    Buffer g;
    Buffer b;
    g.load(gram);
    b.load(moment);
    LocalSolver solver;
    solver.factor(CUBLAS_FILL_MODE_LOWER, n, g.data, "Local product Gram factorization");
    distributed::download(gram.data(), g.data, gram.size());
    solver.solve(CUBLAS_FILL_MODE_LOWER, n, p, g.data, b.data);
    distributed::download(moment.data(), b.data, moment.size());
}

void Cuda::solve(const Row& factor, Row& zbar, int n, int p)
{
    Buffer g;
    Buffer b;
    g.load(factor);
    b.load(zbar);
    LocalSolver solver;
    solver.solve(CUBLAS_FILL_MODE_LOWER, n, p, g.data, b.data);
    distributed::download(zbar.data(), b.data, zbar.size());
}

namespace sparse
{
namespace
{
constexpr int threads = 256;

int blocks(size_t count)
{
    const size_t grid = (count + threads - 1) / threads;
    return dimension(grid);
}

__global__ void ao_tile(size_t count, int leading, const int* offsets, const int* blocks, int k,
                        const int* row, const int* column, double* tile, double* matrix, bool reverse)
{
    const size_t id = size_t(blockIdx.x) * blockDim.x + threadIdx.x;
    if (id >= count) return;
    const int* i = row + 3 * (id % k);
    const int* j = column + 3 * (id / k);
    const int block = blocks[i[0] + leading*j[0]];
    const int pos = offsets[block] + i[1] + i[2]*j[1];
    if (reverse) atomicAdd(matrix + pos, tile[id]);
    else tile[id] = matrix[pos];
}

__global__ void gather(size_t count, int rows, const int* indices, const double* from, double* to)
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

__global__ void scatter(size_t count, int rows, const int* indices, const double* from, double* to)
{
    const size_t id = size_t(blockIdx.x) * blockDim.x + threadIdx.x;
    if (id >= count) return;
    const int col = indices[id / rows];
    if (col >= 0) atomicAdd(to + size_t(col) * rows + id % rows, from[id]);
}

__global__ void contract(size_t count, double* d, const double* v)
{
    const size_t id = size_t(blockIdx.x) * blockDim.x + threadIdx.x;
    if (id < count) d[id] *= v[id];
}

void checked(cublasStatus_t status)
{
    if (status != CUBLAS_STATUS_SUCCESS) throw std::runtime_error("Sparse HSE GEMM failed");
}

}

// D_IJ = D(j_cell-i_cell). Share X_A D across all translated neighbors
// and scatter the transpose map in reverse order, including wraparound.
template<>
void SparseGrid<Cuda>::exchange_star(const Star<Cuda>& star, double* density, Row* xbar, std::vector<Row>* vbar, Row* dot)
{
    const int a = star.atom;
    const int n = samples[a].rows;
    const int k = dimension(samples[a].columns.size());
    const int u = star.width;
    const size_t ku = size_t(k) * u;
    const size_t nu = size_t(n) * u;
    const double* phi = orbitals.data + first[a];
    const double one = 1.;
    const double zero = 0.;
    scratch.reserve(ku);
    partial.reserve(nu);
    adjoint.zero(nu);
    ao_tile<<<blocks(ku), threads>>>(ku, star.leading, offsets.data, star.blocks.data, k, star.left.data,
                                 star.right.data, scratch.data, density, false);
    checked(cublasDgemm(handle, CUBLAS_OP_N, CUBLAS_OP_N, n, u, k, &one, phi, n, scratch.data,
                        k, &zero, partial.data, n));
    for (const Strip<Cuda>& strip : star.strips)
    {
        const int t = strip.n;
        const int w = strip.k;
        const int nw = n * w;
        const int tw = t * w;
        const int nt = n * t;
        for (int j = 0; j < strip.count; j += strip.tile)
        {
            const int todo = strip.count - j;
            const int b = std::min(strip.tile, todo);
            const size_t pn = size_t(nw) * b;
            const size_t xn = size_t(tw) * b;
            const size_t vn = size_t(nt) * b;
            panel.reserve(pn);
            neighbor.reserve(xn);
            pairs.reserve(vn);
            const int* indices = strip.slots.data + size_t(j) * w;
            const int* starts = strip.atoms.data + j;
            const size_t first_pair = strip.first+size_t(j)*nt;
            const double* v;
            if (star.host_interaction.empty()) v = star.interaction.data+first_pair;
            else
            {
                const double* source = star.host_interaction.data()+first_pair;
                interaction_tile.reserve(vn);
                distributed::upload(interaction_tile.data,source,vn);
                v = interaction_tile.data;
            }
            gather<<<blocks(pn), threads>>>(pn, n, indices, partial.data, panel.data);
            gather_phi<<<blocks(xn), threads>>>(xn, tw, starts, orbitals.data, neighbor.data);
            checked(cublasDgemmStridedBatched(handle, CUBLAS_OP_N, CUBLAS_OP_T, n, t, w, &one,
                                               panel.data, n, nw, neighbor.data, t, tw, &zero,
                                               pairs.data, n, nt, b));
            if (vbar)
            {
                Row tile(vn);
                distributed::download(tile.data(), pairs.data, vn);
                for (double& x : tile) x *= x;
                Row potential(vn);
                distributed::download(potential.data(),v,vn);
                for (int l = 0; l < b; ++l)
                {
                    const size_t e = strip.order[j+l];
                    Row& block = (*vbar)[e];
                    block.resize(nt);
                    for (int i = 0; i < nt; ++i) block[i] += tile[nt*l+i];
                    const double* start = potential.data()+nt*l;
                    (*dot)[e] = std::inner_product(block.begin(),block.end(),start,0.);
                }
            }
            contract<<<blocks(vn), threads>>>(vn, pairs.data, v);
            checked(cublasDgemmStridedBatched(handle, CUBLAS_OP_N, CUBLAS_OP_N, n, w, t, &one,
                                               pairs.data, n, nt, neighbor.data, t, tw, &zero,
                                               panel.data, n, nw, b));
            scatter<<<blocks(pn), threads>>>(pn, n, indices, panel.data, adjoint.data);
        }
    }
    if (xbar)
    {
        // Both ends of every directed pair, d(T^2)/dT = 2T.
        const double four = 4.;
        partial.reserve(size_t(n)*k);
        checked(cublasDgemm(handle, CUBLAS_OP_N, CUBLAS_OP_T, n, k, u, &four, adjoint.data, n,
                            scratch.data, k, &zero, partial.data, n));
        if (xbar->empty())
        {
            xbar->resize(size_t(n)*k);
            distributed::download(xbar->data(),partial.data,xbar->size());
        }
        else
        {
            Row second(xbar->size());
            distributed::download(second.data(),partial.data,second.size());
            for (size_t i = 0; i < second.size(); ++i) (*xbar)[i] += second[i];
        }
        return;
    }
    checked(cublasDgemm(handle, CUBLAS_OP_T, CUBLAS_OP_N, k, u, n, &one, phi, n, adjoint.data,
                        n, &zero, scratch.data, k));
    ao_tile<<<blocks(ku), threads>>>(ku, star.leading, offsets.data, star.blocks.data, k, star.left.data,
                                 star.right.data, scratch.data, h.data, true);
}

template<>
void SparseGrid<Cuda>::exchange(const double* density, double* projected, size_t count, int spin)
{
    if (stars.empty()) return;
    ao[spin].reserve(count);
    distributed::upload(ao[spin].data, density, count);
    h.zero(count);
    for (const Star<Cuda>& star : stars) exchange_star(star,ao[spin].data,nullptr,nullptr,nullptr);
    distributed::download(projected, h.data, count);
}

}
}

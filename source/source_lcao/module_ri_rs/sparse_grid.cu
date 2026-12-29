#include "sparse_grid.h"
#include "local_solver.h"
#include <unordered_map>
#include <numeric>

namespace rirs
{
namespace sparse
{
namespace
{
constexpr int threads = 256;
constexpr int row_alignment = 64;
constexpr size_t contraction_words = size_t(8) << 20;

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

int padded(int k)
{
    return row_alignment * ((k + row_alignment - 1) / row_alignment);
}
}

static void scale_rows(Row& rhs, const Row& scale, int n, int p)
{
    for (int j = 0; j < p; ++j)
        for (int i = 0; i < n; ++i)
            rhs[i+size_t(n)*j] *= scale[i];
}

Row solve_cached(Row gram, Row moment, const Row& scale, int p, double ridge, Row& factor)
{
    const int n = dimension(scale.size());
    if (!(ridge > 0.) || gram.size() != size_t(n) * n || moment.size() != size_t(n) * p)
        throw std::invalid_argument("Invalid local Gram dimensions or ridge");
    // D_s (X W X^T)^2 D_s + lambda I, with an elementwise square.
    for (int j = 0; j < n; ++j)
        for (int i = 0; i < n; ++i)
        {
            double& v = gram[i+size_t(n)*j];
            v = v*v*(scale[i]*scale[j]);
        }
    for (int i = 0; i < n; ++i) gram[size_t(i) * (n + 1)] += ridge;
    scale_rows(moment,scale,n,p);
    Buffer g;
    Buffer b;
    g.load(gram);
    b.load(moment);
    LocalSolver solver;
    solver.factor(CUBLAS_FILL_MODE_LOWER, n, g.data, "Local product Gram factorization");
    factor.resize(gram.size());
    distributed::download(factor.data(), g.data, factor.size());
    solver.solve(CUBLAS_FILL_MODE_LOWER, n, p, g.data, b.data);
    distributed::download(moment.data(), b.data, moment.size());
    scale_rows(moment,scale,n,p);
    return moment;
}

Row solve_reverse(const Row& factor, Row zbar, const Row& scale, int p)
{
    const int n = dimension(scale.size());
    scale_rows(zbar,scale,n,p);
    Buffer g;
    Buffer b;
    g.load(factor);
    b.load(zbar);
    LocalSolver solver;
    solver.solve(CUBLAS_FILL_MODE_LOWER, n, p, g.data, b.data);
    distributed::download(zbar.data(), b.data, zbar.size());
    scale_rows(zbar,scale,n,p);
    return zbar;
}

SparseGrid::SparseGrid(const Shells& shells, std::vector<Samples>& basis, size_t cache_mb) : graph(shells)
{
    constexpr size_t words_per_mib = (size_t(1) << 20) / sizeof(double);
    resident_words = cache_mb ? checked_product(cache_mb, words_per_mib) : std::numeric_limits<size_t>::max();
    samples.swap(basis);
    Row packed;
    for (const Samples& s : samples)
    {
        if (s.rows < 1 || s.columns.empty() || s.phi.size() != s.rows * s.columns.size())
            throw std::invalid_argument("Sparse HSE orbital support");
        first.push_back(dimension(packed.size()));
        packed.insert(packed.end(), s.phi.begin(), s.phi.end());
        const int width = padded(s.columns.size());
        packed.resize(first.back() + size_t(s.rows) * width);
    }
    orbitals.load(packed);
}

void SparseGrid::store(int a, const std::vector<Pair>& neighbors, const Row& v)
{
    const int n = samples[a].rows;
    const int k = dimension(samples[a].columns.size());
    using Shape = std::pair<int, int>;
    std::map<Shape, std::vector<size_t>> groups;
    std::vector<size_t> offset;
    size_t words = 0;
    for (size_t j = 0; j < neighbors.size(); ++j)
    {
        const Samples& s = samples.at(neighbors[j].atom);
        const int width = padded(s.columns.size());
        groups[{s.rows, width}].push_back(j);
        offset.push_back(words);
        words += size_t(n) * s.rows;
    }
    if (words != v.size()) throw std::invalid_argument("Sparse HSE interaction dimensions");
    if (!words) return;
    stars.emplace_back();
    Star& star = stars.back();
    star.atom = a;
    std::unordered_map<int, int> slot;
    std::vector<int> right;
    Row packed;
    packed.reserve(words);
    for (const std::pair<const Shape, std::vector<size_t>>& group : groups)
    {
        star.strips.emplace_back();
        Strip& strip = star.strips.back();
        strip.n = group.first.first;
        strip.k = group.first.second;
        strip.count = dimension(group.second.size());
        strip.first = packed.size();
        strip.order = group.second;
        const size_t scratch_words = size_t(n + strip.n) * strip.k + size_t(n) * strip.n;
        const int limit = contraction_words / scratch_words;
        const int capacity = std::max(1, limit);
        strip.tile = std::min(strip.count, capacity);
        std::vector<int> starts;
        std::vector<int> slots;
        for (size_t j : group.second)
        {
            const Pair& p = neighbors[j];
            starts.push_back(first[p.atom]);
            const size_t end = offset[j] + size_t(n) * strip.n;
            packed.insert(packed.end(), v.begin() + offset[j], v.begin() + end);
            const size_t next = slots.size() + strip.k;
            for (int index : samples[p.atom].columns)
            {
                const int id = graph.shells.period.shift(index, p.cell);
                const int local = right.size();
                if (slot.emplace(id, local).second) right.push_back(id);
                slots.push_back(slot.at(id));
            }
            slots.resize(next, -1);
        }
        strip.slots.load(slots);
        strip.atoms.load(starts);
    }
    // Retain small stars without letting replicated interaction storage
    // set the peak device memory at large alpha.
    if (cached_words+words <= resident_words)
    {
        star.interaction.load(packed);
        cached_words += words;
    }
    else star.host_interaction.swap(packed);
    star.width = dimension(right.size());
    const Support left(graph.shells, samples[a].columns);
    const Support columns(graph.shells, right);
    const std::vector<int> indices = graph.connect(left, columns);
    star.leading = dimension(left.ids.size());
    star.left.load(left.orbitals);
    star.right.load(columns.orbitals);
    star.blocks.load(indices);
}

// D_IJ = D(j_cell-i_cell). Share X_A D across all translated neighbors
// and scatter the transpose map in reverse order, including wraparound.
void SparseGrid::exchange_star(const Star& star, double* density, Row* xbar, std::vector<Row>* vbar, Row* dot)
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
    for (const Strip& strip : star.strips)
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

void SparseGrid::bind(const std::vector<int>& positions)
{
    if (positions.size() != graph.pairs.size()) throw std::invalid_argument("Missing AO offsets");
    offsets.load(positions);
    graph.seal();
}

void SparseGrid::exchange(const double* density, double* projected, size_t count, int spin)
{
    if (stars.empty()) return;
    ao[spin].reserve(count);
    distributed::upload(ao[spin].data, density, count);
    h.zero(count);
    for (const Star& star : stars) exchange_star(star,ao[spin].data,nullptr,nullptr,nullptr);
    distributed::download(projected, h.data, count);
}

void SparseGrid::reverse_star(int a, Row& xbar, std::vector<Row>& vbar, Row& dot)
{
    h.clear();
    for (Star& star : stars)
        if (star.atom == a)
        {
            // Sum same-spin products before the common shell and fit pullback.
            for (Buffer& channel : ao)
                if (channel.data) exchange_star(star,channel.data,&xbar,&vbar,&dot);
            // The final adjoint consumes each stored interaction exactly once.
            Row().swap(star.host_interaction);
            star.interaction.clear();
            return;
        }
    throw std::invalid_argument("Missing sparse HSE center");
}

}
}

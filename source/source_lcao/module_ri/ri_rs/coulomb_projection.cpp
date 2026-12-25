#include "coulomb_projection.h"
#include "bloch.h"
#include "kernels.h"
#include "distributed_matrix.h"
#include "gpu.h"

#include <algorithm>
#include <deque>
#include <stdexcept>

namespace rirs
{
namespace distributed
{
int WavePackets::load(const GammaProjector& pack, size_t first, int chunk)
{
    const size_t length = pack.waves.vectors.size();
    const size_t remaining = length - first;
    const int count = std::min<size_t>(chunk, remaining);
    const int stride = pack.stride();
    const size_t entries = size_t(count) * stride;
    host.resize(entries);
    #pragma omp parallel for
    for (int i = 0; i < count; ++i)
    {
        double* wave = host.data() + size_t(i) * stride;
        const size_t k = first + i;
        pack(wave, k);
    }
    device.load(host);
    return count;
}

namespace
{
void cyclic_ranges(const Geometry& g, const Points& centers, const GammaProjector& pack,
                    const ProcessGrid& shape, int process, int processes,
                   int length, Row& descriptors)
{
    for (int first = 0; first < length;)
    {
        const int orbital = shape.global(first, process, processes);
        const int atom = std::upper_bound(g.aux.begin(), g.aux.end(), orbital) - g.aux.begin() - 1;
        const int extent = g.aux[atom + 1] - orbital;
        const int tile = shape.block - first % shape.block;
        const int count = std::min(extent, tile);
        const int offset = orbital - g.aux[atom];
        for (int i = 0; i < count; ++i)
            pack.describe(descriptors, centers[atom], atom, g.type[atom], offset + i, 0);
        first += count;
    }
}
} // namespace

template<class T>
Row project_blocks(const Geometry& g, const Points& centers, const GammaProjector& pack,
                    const ProcessGrid& shape, const std::vector<T>* adjoint, std::vector<T>& metric)
{
    const int p = g.aux.back();
    const int rows = local_count(p, shape.ir, shape.nr, shape.block);
    const int cols = local_count(p, shape.ic, shape.nc, shape.block);
    const size_t elements = size_t(rows) * cols;
    if (adjoint && adjoint->size() != elements) throw std::invalid_argument("Fourier adjoint shape");
    if (!adjoint) metric.resize(elements);
    const size_t force_size = size_t(3) * centers.size();
    const size_t responses = adjoint ? force_size + (pack.strain ? 9 : 0) : 0;
    Row response(responses);
    if (!elements) return response;

    Row row_descriptors;
    Row col_descriptors;
    cyclic_ranges(g, centers, pack, shape, shape.ir, shape.nr, rows, row_descriptors);
    cyclic_ranges(g, centers, pack, shape, shape.ic, shape.nc, cols, col_descriptors);
    BlasHandle workspace;
    Buffer rowmap;
    Buffer colmap;
    Buffer left;
    Buffer right;
    Buffer values;
    Buffer back;
    Buffer gradient;
    gradient.load(response);
    rowmap.load(row_descriptors);
    colmap.load(col_descriptors);
    constexpr int chunk = 1024;
    const size_t row_work = size_t(2) * chunk * rows;
    const size_t col_work = size_t(2) * chunk * cols;
    left.reserve(row_work);
    right.reserve(col_work);
    values.reserve(elements * (sizeof(T) / sizeof(double)));
    T* data = reinterpret_cast<T*>(values.data);
    if (adjoint)
    {
        back.reserve(row_work);
        upload(data, adjoint->data(), elements);
    }
    WavePackets packets;
    const int stride = pack.stride();
    const int stress_offset = pack.strain ? dimension(force_size) : 0;
    const size_t waves = pack.waves.vectors.size();
    for (size_t first = 0; first < waves; first += chunk)
    {
        const int count = packets.load(pack, first, chunk);
        const bool initial = first == 0;
        if (std::is_same<T, double>::value)
            gamma_block(workspace.handle, rows, cols, count, stride, packets.device.data, rowmap.data,
                        colmap.data, left.data, right.data, values.data, back.data, gradient.data,
                        initial, stress_offset);
        else
            transfer_block(workspace.handle, rows, cols, count, stride, packets.device.data, rowmap.data,
                           colmap.data, left.data, right.data, values.data, back.data, gradient.data,
                           initial, stress_offset);
    }
    if (adjoint) download(response.data(), gradient.data, responses);
    else download(metric.data(), data, elements);
    return response;
}

template Row project_blocks<double>(const Geometry&, const Points&, const GammaProjector&, const ProcessGrid&,
                                     const Row*, Row&);
template Row project_blocks<Complex>(const Geometry&, const Points&, const GammaProjector&, const ProcessGrid&,
                                      const rirs::Matrix*, rirs::Matrix&);

Row fourier_blocks(const Geometry& g, const Points& centers, const GammaProjector& pack,
                   const ProcessGrid& shape, const Row* adjoint)
{
    Row metric;
    Row response = project_blocks(g, centers, pack, shape, adjoint, metric);
    if (!adjoint) return metric;
    if (!pack.strain || pack.split.omega) return response;

    // The projection includes d(1/volume). Only full-range Gamma requires
    // the additional derivative of the Madelung coefficient at G = 0.
    const int p = g.aux.back();
    const int rows = local_count(p, shape.ir, shape.nr, shape.block);
    const int cols = local_count(p, shape.ic, shape.nc, shape.block);
    Row monopoles(p);
    const int stride = pack.stride();
    Row packet(stride);
    pack(packet.data(), 0);
    for (size_t a = 0; a < centers.size(); ++a)
    {
        const double* first = packet.data() + 3 + pack.initial[g.type[a]];
        double* target = monopoles.data() + g.aux[a];
        const int count = g.naux(a);
        std::copy_n(first, count, target);
    }
    double weight = 0.;
    for (int j = 0; j < cols; ++j)
    {
        const int col = shape.global(j, shape.ic, shape.nc);
        if (!monopoles[col]) continue;
        for (int i = 0; i < rows; ++i)
        {
            const int row = shape.global(i, shape.ir, shape.nr);
            weight += (*adjoint)[i + size_t(rows) * j] * monopoles[row] * monopoles[col];
        }
    }
    const size_t nf = 3 * centers.size();
    for (int i = 0; i < 9; ++i)
        response[nf + i] += weight * pack.split.zero.strain[i] / pack.split.zero.value;
    return response;
}
} // namespace distributed

namespace linear
{
// Sample the union of neighboring physical columns once per wave packet.
Row sparse_blocks(const Geometry& g, const GammaProjector& pack, const LinearLayout& layout,
                  SparseBlocks* v_out, const SparseBlocks* adjoint)
{
    const int nlocal = static_cast<int>(layout.local_blocks.size());
    if (adjoint && adjoint->size() != layout.local_blocks.size())
        throw std::invalid_argument("local Fourier adjoint rows");
    if (v_out)
    {
        v_out->resize(nlocal);
        for (int lg = 0; lg < nlocal; ++lg)
        {
            const int blk_g = layout.local_blocks[lg];
            const int rows = layout.blocks[blk_g].ncols;
            const std::vector<int>& nbrs = layout.q_nbrs[blk_g];
            (*v_out)[lg].resize(nbrs.size());
            for (size_t k = 0; k < nbrs.size(); ++k)
            {
                const int cols = layout.blocks[nbrs[k]].ncols;
                (*v_out)[lg][k].assign(size_t(rows) * cols, 0.0);
            }
        }
    }

    const int stride = pack.stride();
    const int nf = dimension(3 * g.centers.size());
    const bool strain = pack.strain;
    BlasHandle workspace;
    cublasHandle_t h = workspace.handle;
    Row result;
    {
        struct NeighborMetric
        {
            int rows = 0;
            int cols = 0;
            int first = 0;
            std::vector<int> order;
            std::vector<std::pair<int, int>> spans;
            Buffer metric;
        };
        Buffer gradient;
        if (adjoint)
        {
            result.assign(size_t(nf) + (strain ? 9 : 0), 0.0);
            gradient.load(result);
        }
        const int stress_offset = strain ? nf : 0;
        const int chunk = 1024;
        size_t free_bytes = 0;
        size_t total = 0;
        if (cudaMemGetInfo(&free_bytes, &total) != cudaSuccess)
            throw std::runtime_error("RI-RS sparse metric memory query");
        const size_t budget = free_bytes / (2 * sizeof(double));
        for (int start = 0; start < nlocal;)
        {
            // Keep the sum of resident sparse tiles bounded. The orbital
            // union is indexed by physical column, never by species alone.
            std::vector<std::vector<int>> consumers(layout.blocks.size());
            std::vector<int> active;
            std::deque<NeighborMetric> tiles;
            size_t resident = size_t(chunk) * stride;
            int max_rows = 0;
            size_t covered = 0;
            for (int lg = start; lg < nlocal; ++lg)
            {
                const int block = layout.local_blocks[lg];
                const std::vector<int>& neighbors = layout.q_nbrs[block];
                const int rows = layout.blocks[block].ncols;
                if (adjoint && (*adjoint)[lg].size() != neighbors.size())
                    throw std::invalid_argument("local Fourier adjoint neighbors");
                int cols = 0;
                size_t orbitals = covered;
                for (int neighbor : neighbors)
                {
                    const size_t width = layout.blocks[neighbor].ncols;
                    cols = dimension(size_t(cols) + width);
                    if (consumers[neighbor].empty()) orbitals += layout.blocks[neighbor].ncols;
                }
                const size_t next = resident + size_t(rows) * cols;
                const int row_cap = std::max(max_rows, rows);
                const size_t scratch = 2 * chunk * (orbitals + row_cap);
                if (!tiles.empty() && next + scratch + 6 * orbitals > budget) break;
                resident = next;
                max_rows = row_cap;
                covered = orbitals;
                for (int neighbor : neighbors)
                {
                    if (consumers[neighbor].empty()) active.push_back(neighbor);
                    consumers[neighbor].push_back(lg);
                }
                tiles.emplace_back();
                tiles.back().rows = rows;
                tiles.back().cols = cols;
            }
            // Adjacent blocks with the same owners form a single GEMM operand.
            // Each column of chi is sampled once, with no per-wave gather.
            std::stable_sort(active.begin(), active.end(), [&](int a, int b) {
                return consumers[a] < consumers[b];
            });
            Row descriptors;
            std::vector<int> offset(layout.blocks.size());
            for (int id : active)
            {
                offset[id] = descriptors.size() / 6;
                for (int atom : layout.blocks[id].atoms)
                    for (int j = 0; j < g.naux(atom); ++j)
                        pack.describe(descriptors, g.centers[atom], atom, g.type[atom], j, 0);
            }
            int local = start;
            for (NeighborMetric& tile : tiles)
            {
                const int block = layout.local_blocks[local];
                tile.first = offset[block];
                const std::vector<int>& neighbors = layout.q_nbrs[block];
                for (int j = 0; j < int(neighbors.size()); ++j) tile.order.push_back(j);
                std::sort(tile.order.begin(), tile.order.end(), [&](int i, int j) {
                    return offset[neighbors[i]] < offset[neighbors[j]];
                });
                const size_t elements = size_t(tile.rows) * tile.cols;
                Row packed;
                if (adjoint) packed.reserve(elements);
                for (int j : tile.order)
                {
                    const int id = neighbors[j];
                    const int first = offset[id];
                    if (tile.spans.empty() || tile.spans.back().second != first)
                        tile.spans.emplace_back(first, first);
                    tile.spans.back().second += layout.blocks[id].ncols;
                    if (adjoint)
                    {
                        const Row& part = (*adjoint)[local][j];
                        if (part.size() != size_t(tile.rows) * layout.blocks[id].ncols)
                            throw std::invalid_argument("local Fourier adjoint block shape");
                        packed.insert(packed.end(), part.begin(), part.end());
                    }
                }
                if (adjoint) tile.metric.load(packed);
                else tile.metric.reserve(elements);
                ++local;
            }
            const int columns = descriptors.size() / 6;
            const size_t memory = 2 * size_t(chunk);
            Buffer maps;
            Buffer chi;
            Buffer back;
            distributed::WavePackets packet;
            maps.load(descriptors);
            chi.reserve(memory * columns);
            if (adjoint) back.reserve(memory * max_rows);
            const size_t wave_count = pack.waves.vectors.size();
            for (size_t first = 0; first < wave_count; first += chunk)
            {
                const int count = packet.load(pack, first, chunk);
                gamma_samples(columns, count, stride, packet.device.data, maps.data, chi.data);
                const bool init = first == 0;
                for (NeighborMetric& tile : tiles)
                {
                    const double* rowmap = maps.data + size_t(6) * tile.first;
                    const double* left = chi.data + tile.first;
                    double* metric = tile.metric.data;
                    for (const std::pair<int, int>& span : tile.spans)
                    {
                        const int cols = span.second - span.first;
                        const double* right = chi.data + span.first;
                        const bool reset = &span == &tile.spans.front();
                        const bool finish = &span == &tile.spans.back();
                        gamma_span(h, tile.rows, cols, count, stride, packet.device.data, rowmap, columns,
                                 left, right, metric, back.data, gradient.data, init, reset, finish, stress_offset);
                        metric += size_t(tile.rows) * cols;
                    }
                }
            }
            if (!adjoint)
            {
                int lg = start;
                for (const NeighborMetric& tile : tiles)
                {
                    Row packed_v(size_t(tile.rows) * tile.cols);
                    distributed::download(packed_v.data(), tile.metric.data, packed_v.size());
                    size_t offset = 0;
                    for (int j : tile.order)
                    {
                        Row& part = (*v_out)[lg][j];
                        std::copy_n(packed_v.data() + offset, part.size(), part.data());
                        offset += part.size();
                    }
                    ++lg;
                }
            }
            start += tiles.size();
        }
        if (adjoint) distributed::download(result.data(), gradient.data, result.size());
    }

    return result;
}
} // namespace linear
} // namespace rirs

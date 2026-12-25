#include "coulomb_projection.h"
#include "bloch.h"
#include "kernels.h"
#include "distributed_matrix.h"
#include "gpu.h"

#include <algorithm>
#include <stdexcept>

namespace rirs
{
namespace distributed
{
// A null list selects consecutive waves. A translation mode supplies its residues.
int WavePackets::load(const GammaProjector& pack, const std::vector<size_t>* indices, size_t first, int chunk)
{
    const size_t length = indices ? indices->size() : pack.waves.vectors.size();
    const size_t remaining = length - first;
    const int count = std::min<size_t>(chunk, remaining);
    const int stride = pack.stride();
    const size_t entries = size_t(count) * stride;
    host.resize(entries);
    #pragma omp parallel for
    for (int i = 0; i < count; ++i)
    {
        double* wave = host.data() + size_t(i) * stride;
        const size_t k = indices ? (*indices)[first + i] : first + i;
        pack(wave, k);
    }
    device.load(host);
    return count;
}

namespace
{
void describe_ranges(const Geometry& g, const Points& centers, const GammaProjector& pack,
                     const std::vector<OrbitalRange>& ranges, Row& orbitals)
{
    for (const OrbitalRange& span : ranges)
    {
        const int atom = span.atom;
        for (int i = 0; i < span.count; ++i)
        {
            const int orbital = span.offset + i;
            pack.describe(orbitals, centers[atom], atom, g.type[atom], orbital, 0);
        }
    }
}

// Concatenate neighboring columns in their original order. One dense tile
// already has this layout and can transfer directly from its owner's storage.
template<class T>
Row direct_projection(const Geometry& g, const Points& centers, const GammaProjector& pack,
                      const std::vector<MetricRow<T>>& tiles, bool differentiate)
{
    const size_t forces = size_t(3) * centers.size();
    const int stress_offset = pack.strain ? dimension(forces) : 0;
    const size_t responses = differentiate ? forces + (pack.strain ? 9 : 0) : 0;
    Row response(responses);
    if (tiles.empty()) return response;
    BlasHandle workspace;
    Buffer rowmap;
    Buffer colmap;
    Buffer left;
    Buffer right;
    Buffer metric;
    Buffer back;
    Buffer gradient;
    gradient.load(response);
    WavePackets packets;
    Row row_descriptors;
    Row col_descriptors;
    std::vector<T> packed;
    const int stride = pack.stride();
    constexpr int chunk = 1024;
    // When the whole sphere fits in one packet, all local rows can use
    // the same upload. Larger spheres keep the same bounded workspace.
    const size_t waves = pack.waves.vectors.size();
    const int resident = waves <= chunk ? packets.load(pack, nullptr, 0, chunk) : 0;
    for (const MetricRow<T>& tile : tiles)
    {
        if (tile.blocks.empty()) continue;
        const int rows = tile.blocks.front().rows;
        row_descriptors.clear();
        col_descriptors.clear();
        describe_ranges(g, centers, pack, tile.left, row_descriptors);
        int cols = 0;
        for (const MetricColumns<T>& block : tile.blocks)
        {
            describe_ranges(g, centers, pack, block.right, col_descriptors);
            cols += block.cols;
        }
        if (!rows || !cols) continue;
        rowmap.load(row_descriptors);
        colmap.load(col_descriptors);
        const size_t elements = size_t(rows) * cols;
        const size_t words = elements * (sizeof(T) / sizeof(double));
        const size_t row_work = size_t(2) * chunk * rows;
        const size_t col_work = size_t(2) * chunk * cols;
        left.reserve(row_work);
        right.reserve(col_work);
        metric.reserve(words);
        T* values = reinterpret_cast<T*>(metric.data);
        const bool single = tile.blocks.size() == 1;
        if (!single) packed.resize(elements);
        if (differentiate)
        {
            back.reserve(row_work);
            if (!single)
            {
                T* column = packed.data();
                for (const MetricColumns<T>& block : tile.blocks)
                    column = std::copy(block.adjoint->begin(), block.adjoint->end(), column);
            }
            const T* input = single ? tile.blocks.front().adjoint->data() : packed.data();
            upload(values, input, elements);
        }
        for (size_t first = 0; first < waves; first += chunk)
        {
            const int count = resident ? resident : packets.load(pack, nullptr, first, chunk);
            const bool initial = first == 0;
            if (std::is_same<T, double>::value)
                gamma_block(workspace.handle, rows, cols, count, stride, packets.device.data, rowmap.data,
                            colmap.data, left.data, right.data, metric.data, back.data, gradient.data,
                            initial, stress_offset);
            else
                transfer_block(workspace.handle, rows, cols, count, stride, packets.device.data, rowmap.data,
                               colmap.data, left.data, right.data, metric.data, back.data, gradient.data,
                               initial, stress_offset);
        }
        if (differentiate) continue;
        T* output = single ? tile.blocks.front().metric->data() : packed.data();
        download(output, values, elements);
        if (!single)
        {
            for (const MetricColumns<T>& block : tile.blocks)
            {
                const size_t count = block.metric->size();
                std::copy_n(output, count, block.metric->data());
                output += count;
            }
        }
    }
    if (differentiate) download(response.data(), gradient.data, responses);
    return response;
}

// Empty ranks may skip direct work. They still own reciprocal modes and
// participate in the panel collectives when translation symmetry is used.
template<class T>
Row project_tiles(const Geometry& g, const Points& centers, const GammaProjector& pack,
                  const FourierDomain& domain, const Point& transfer, const FourierOptions& options,
                  const std::vector<MetricRow<T>>& tiles, bool differentiate)
{
    TranslationGrid grid;
    if (!options.direct && translation_sites(g, grid, options.anchored) && grid.cells >= domain.ranks)
        return project_modes(g, centers, pack, grid, domain, transfer, tiles, differentiate);
    return direct_projection(g, centers, pack, tiles, differentiate);
}

void cyclic_ranges(const Geometry& g, const ProcessGrid& shape, int process, int processes,
                   int length, std::vector<OrbitalRange>& ranges)
{
    for (int first = 0; first < length;)
    {
        const int orbital = shape.global(first, process, processes);
        const int atom = std::upper_bound(g.aux.begin(), g.aux.end(), orbital) - g.aux.begin() - 1;
        const int extent = g.aux[atom + 1] - orbital;
        const int tile = shape.block - first % shape.block;
        const int count = std::min(extent, tile);
        const int offset = orbital - g.aux[atom];
        ranges.push_back({atom, offset, first, count});
        first += count;
    }
}
} // namespace

template<class T>
Row transfer_blocks(const Geometry& g, const Points& centers, const GammaProjector& pack,
                    const ProcessGrid& shape, const std::vector<T>* adjoint, const Point& transfer,
                    std::vector<T>& metric, const FourierOptions& options)
{
    const int p = g.aux.back();
    const int rows = local_count(p, shape.ir, shape.nr, shape.block);
    const int cols = local_count(p, shape.ic, shape.nc, shape.block);
    const size_t elements = size_t(rows) * cols;
    if (adjoint && adjoint->size() != elements) throw std::invalid_argument("Fourier adjoint shape");
    if (!adjoint) metric.resize(elements);
    std::vector<MetricRow<T>> tiles;
    if (elements)
    {
        tiles.resize(1);
        MetricRow<T>& tile = tiles.front();
        cyclic_ranges(g, shape, shape.ir, shape.nr, rows, tile.left);
        tile.blocks.resize(1);
        MetricColumns<T>& block = tile.blocks.front();
        block.rows = rows;
        block.cols = cols;
        block.adjoint = adjoint;
        block.metric = &metric;
        cyclic_ranges(g, shape, shape.ic, shape.nc, cols, block.right);
    }
    const FourierDomain domain{shape.rank, shape.size, &shape};
    const bool differentiate = adjoint != nullptr;
    return project_tiles(g, centers, pack, domain, transfer, options, tiles, differentiate);
}

template Row transfer_blocks<double>(const Geometry&, const Points&, const GammaProjector&, const ProcessGrid&,
                                     const Row*, const Point&, Row&, const FourierOptions&);
template Row transfer_blocks<Complex>(const Geometry&, const Points&, const GammaProjector&, const ProcessGrid&,
                                      const rirs::Matrix*, const Point&, rirs::Matrix&, const FourierOptions&);

Row fourier_blocks(const Geometry& g, const Points& centers, const GammaProjector& pack,
                   const ProcessGrid& shape, const Row* adjoint, const FourierOptions& options)
{
    const Point gamma;
    Row metric;
    Row response = transfer_blocks(g, centers, pack, shape, adjoint, gamma, metric, options);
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
namespace
{
void local_ranges(const Geometry& g, const BlockInfo& block, std::vector<distributed::OrbitalRange>& ranges)
{
    for (size_t i = 0; i < block.atoms.size(); ++i)
    {
        const int atom = block.atoms[i];
        const int count = g.naux(atom);
        ranges.push_back({atom, 0, block.col_off[i], count});
    }
}
} // namespace

Row sparse_blocks(const Geometry& g, const GammaProjector& pack, const LinearLayout& layout,
                  SparseBlocks* metric, const SparseBlocks* adjoint, const FourierOptions& options)
{
    const size_t rows = layout.local_blocks.size();
    if (adjoint && adjoint->size() != rows) throw std::invalid_argument("local Fourier adjoint rows");
    if (!adjoint) metric->resize(rows);
    std::vector<distributed::MetricRow<double>> tiles(rows);
    for (size_t i = 0; i < rows; ++i)
    {
        const int index = layout.local_blocks[i];
        const BlockInfo& left = layout.blocks[index];
        const std::vector<int>& neighbors = layout.q_nbrs[index];
        distributed::MetricRow<double>& tile = tiles[i];
        local_ranges(g, left, tile.left);
        const size_t count = neighbors.size();
        tile.blocks.resize(count);
        if (adjoint && (*adjoint)[i].size() != count)
            throw std::invalid_argument("local Fourier adjoint neighbors");
        if (!adjoint) (*metric)[i].resize(count);
        for (size_t k = 0; k < count; ++k)
        {
            const BlockInfo& right = layout.blocks[neighbors[k]];
            distributed::MetricColumns<double>& block = tile.blocks[k];
            block.rows = left.ncols;
            block.cols = right.ncols;
            block.adjoint = adjoint ? &(*adjoint)[i][k] : nullptr;
            block.metric = adjoint ? nullptr : &(*metric)[i][k];
            const size_t elements = size_t(block.rows) * block.cols;
            if (adjoint && block.adjoint->size() != elements)
                throw std::invalid_argument("local Fourier adjoint block shape");
            if (!adjoint) block.metric->resize(elements);
            local_ranges(g, right, block.right);
        }
    }
    const distributed::FourierDomain domain{layout.rank, layout.ranks, nullptr};
    const Point gamma;
    const bool differentiate = adjoint != nullptr;
    return distributed::project_tiles(g, g.centers, pack, domain, gamma, options, tiles, differentiate);
}
} // namespace linear
} // namespace rirs

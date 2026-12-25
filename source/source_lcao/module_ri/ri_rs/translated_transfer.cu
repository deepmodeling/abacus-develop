#include "transfer.h"
#include "distribution.h"
#include "quadrature_gpu.h"
#include "orbital_grid.h"
#include <algorithm>
#include <cmath>
#include <stdexcept>
#include <vector>

namespace rirs
{
namespace
{
// At site t, the ideal column at x is sampled at (x-t) modulo the
// supercell. Vacancies have no destination. Displaced columns follow
// the ideal columns in this launch and have already received their phase.
struct SiteColumns
{
    int3 cells;
    int channels;
    const double* index;
    const double* defects;
};

__global__ void site_auxiliary(int s, int p, int parts, int defects, SiteColumns columns, int3 t,
                               WrapPhases phases, const double* ideal, const double* displaced, double* y)
{
    const int i = blockIdx.x * blockDim.x + threadIdx.x;
    const unsigned int j = sample_column();
    if (i >= s || j >= size_t(p) + defects) return;
    int source;
    int destination;
    int wrap = 0;
    const bool defect = j >= p;
    if (defect)
    {
        source = j - p;
        destination = columns.defects[source];
    }
    else
    {
        destination = columns.index[j];
        if (destination < 0) return;
        const int cell = j / columns.channels;
        const int3 dims = columns.cells;
        int dx = cell % dims.x - t.x;
        int dy = cell / dims.x % dims.y - t.y;
        int dz = cell / (dims.x * dims.y) - t.z;
        wrap = (dx < 0) + 2 * (dy < 0) + 4 * (dz < 0);
        if (dx < 0) dx += dims.x;
        if (dy < 0) dy += dims.y;
        if (dz < 0) dz += dims.z;
        const int relative = dx + dims.x * (dy + dims.y * dz);
        source = relative * columns.channels + j % columns.channels;
    }
    const double* values = defect ? displaced : ideal;
    const size_t panel = defect ? defects : p;
    const size_t pos = i + size_t(s) * source;
    const double re = values[pos];
    const double im = parts == 2 ? values[pos + s * panel] : 0.;
    const double x = phases.real[wrap];
    const double z = phases.imag[wrap];
    const size_t target = i + size_t(s) * destination;
    y[target] = x * re - z * im;
    if (parts == 2) y[target + size_t(s) * p] = z * re + x * im;
}

using Values = TransferSites::Values;

struct SiteTransfer
{
    Buffer images;
    Buffer phases;
    Buffer points;
    Buffer displaced;
    Buffer columns;
    Buffer defects;
    Buffer map;
    Buffer packed;
    Buffer phi;
    Buffer scratch;

    void sample(int s, int p, int parts, double* tables, const Values& descriptor,
                const Values& phase, Buffer& out)
    {
        if (!p) return;
        const size_t plane = size_t(s) * p;
        const size_t elements = plane * parts;
        out.zero(elements);
        const size_t image_count = phase.size() / 2;
        const int count = dimension(image_count);
        if (!count) return;
        images.load(descriptor);
        phases.load(phase);
        const size_t stride = parts == 2 ? plane : 0;
        const size_t point_blocks = (size_t(s) + 127) / 128;
        const dim3 blocks = sampling_grid(point_blocks, count);
        sample_grid<<<blocks, 128>>>(points.data, s, images.data, tables, nullptr, out.data, static_cast<const double*>(nullptr),
                                     count, phases.data, stride);
        sampling_check("RI-RS translated auxiliary samples");
    }

    int orbitals(int s, int m, double radius, double* tables, const Values& descriptors)
    {
        Values mapping(m, -1.);
        Values active;
        for (size_t j = 0; j < descriptors.size(); j += 10)
        {
            if (descriptors[j + 7] > radius) continue;
            const Values::const_iterator start = descriptors.begin() + j;
            const Values::const_iterator end = start + 7;
            active.insert(active.end(), start, end);
            const int first = descriptors[j + 8];
            const int width = descriptors[j + 9];
            if (mapping[first] >= 0) continue;
            for (int i = 0; i < width; ++i)
            {
                mapping[first + i] = mapping.size() - m;
                const int column = first + i;
                mapping.push_back(column);
            }
        }
        const size_t image_count = active.size() / 7;
        const size_t columns = mapping.size() - m;
        const int count = dimension(image_count);
        const int ao = dimension(columns);
        if (!ao) return 0;
        map.load(mapping);
        images.load(active);
        const size_t plane = size_t(s) * ao;
        phi.zero(plane);
        const size_t point_blocks = (size_t(s) + 127) / 128;
        const dim3 blocks = sampling_grid(point_blocks, count);
        sample_grid<<<blocks, 128>>>(points.data, s, images.data, tables, phi.data, nullptr,
                                     map.data, count, nullptr, 0);
        sampling_check("RI-RS translated orbital samples");
        return ao;
    }
};
} // namespace

// Sample periodic auxiliary columns at a single origin per sublattice.
// Each site keeps its AO samples, partition weights and displaced columns.
void translated_transfers(const TransferBatch* panels, int nq, cublasHandle_t h, int n, const TranslationGrid& grid,
                          const TransferSites& sites, double* tables, bool reverse)
{
    if (!n || !nq) return;
    if (nq != dimension(sites.projections.size())) throw std::invalid_argument("RI-RS translated panel count");
    const int p = panels[0].aux;
    if (p <= 0 || grid.aux.index.size() != size_t(p) || grid.aux.channels <= 0)
    {
        throw std::invalid_argument("RI-RS inconsistent translated auxiliary basis");
    }
    // Only these local descriptors borrow the translated scratch buffer.
    const TransferBatch* end = panels + nq;
    std::vector<TransferBatch> batches(panels, end);
    const int defects = dimension(grid.aux.defects.size());
    const size_t columns = size_t(p) + defects;
    const int total_columns = dimension(columns);
    std::vector<Buffer> ideal(nq);
    size_t scratch = 0;
    size_t fields = 0;
    for (int k = 0; k < nq; ++k)
    {
        scratch += batches[k].stride(n);
        fields += columns * batches[k].parts;
    }
    // Limit staging for projected samples and auxiliary columns to 1 GiB.
    constexpr size_t words = (size_t(1) << 30) / sizeof(double);
    const size_t capacity = words / (fields + scratch);
    const size_t limit = std::min<size_t>(2048, std::max<size_t>(1, capacity));
    SiteTransfer op;
    op.columns.load(grid.aux.index);
    op.defects.load(grid.aux.defects);
    const int3 dims = make_int3(grid.nx, grid.ny, grid.nz);
    const SiteColumns mapping = {dims, grid.aux.channels, op.columns.data, op.defects.data};
    for (size_t f = 0; f < grid.sublattices.size(); ++f)
    {
        const Sublattice& group = grid.sublattices[f];
        const Values& offsets = grid.offsets[group.type];
        for (size_t first = 0; first < group.kept.size(); first += limit)
        {
            const size_t remaining = group.kept.size() - first;
            const int s = std::min(limit, remaining);
            const size_t coordinates = size_t(4) * s;
            Values samples(coordinates);
            double radius = 0.;
            for (int i = 0; i < s; ++i)
            {
                const int index = group.kept[first + i];
                const double* xyz = offsets.data() + size_t(3) * index;
                double norm = 0.;
                for (int d = 0; d < 3; ++d)
                {
                    samples[4 * i + d] = group.origin[d] + xyz[d];
                    norm += xyz[d] * xyz[d];
                }
                const double distance = std::sqrt(norm);
                radius = std::max(radius, distance);
            }
            op.points.load(samples);
            const size_t size = scratch * s;
            op.scratch.reserve(size);
            double* work = op.scratch.data;
            for (int k = 0; k < nq; ++k)
            {
                const int parts = batches[k].parts;
                op.sample(s, p, parts, tables, grid.aux.images[f], sites.projections[k].phases[f], ideal[k]);
                batches[k].scratch = work;
                work += size_t(s) * batches[k].stride(n);
            }
            const size_t point_blocks = (size_t(s) + 255) / 256;
            const dim3 shape = sampling_grid(point_blocks, total_columns);
            for (int r = 0; r < grid.cells; ++r)
            {
                const SiteSamples& site = group.sites[r];
                if (site.atom < 0) continue;
                bool kept = false;
                for (int i = 0; i < s; ++i)
                {
                    const int index = group.kept[first + i];
                    for (int d = 0; d < 3; ++d)
                    {
                        samples[4 * i + d] = site.center[d] + offsets[size_t(3) * index + d];
                    }
                    samples[4 * i + 3] = site.weights[index];
                    if (site.weights[index]) kept = true;
                }
                if (!kept) continue;
                op.points.load(samples);
                const int ao = op.orbitals(s, sites.ao, radius, tables, sites.orbitals[site.atom]);
                if (!ao) continue;
                const int tx = r % grid.nx;
                const int ty = r / grid.nx % grid.ny;
                const int tz = r / (grid.nx * grid.ny);
                const int3 t = make_int3(tx, ty, tz);
                for (int k = 0; k < nq; ++k)
                {
                    const int parts = batches[k].parts;
                    const TransferSites::Projection& projection = sites.projections[k];
                    op.sample(s, defects, parts, tables, grid.aux.defect_images,
                              projection.defect_phases, op.displaced);
                    site_auxiliary<<<shape, 256>>>(s, p, parts, defects, mapping, t, projection.wraps,
                                                   ideal[k].data, op.displaced.data, batches[k].scratch);
                }
                const size_t packed = size_t(n) * ao;
                op.packed.reserve(packed);
                transfer_batch(batches.data(), nq, h, n, s, 0, sites.ao, op.points.data, nullptr, tables, op.phi.data,
                                  nullptr, nullptr, op.map.data, ao, op.packed.data, reverse, false, nullptr);
            }
        }
    }
    sampling_check("RI-RS translated transfer");
}
} // namespace rirs

#ifndef ABACUS_RIRS_Q_GROUP_H
#define ABACUS_RIRS_Q_GROUP_H

#include "process_grid.h"
#include <cstdlib>
#include <string>

namespace rirs
{
// All q use the same sample slab. Size it for the largest scalar type
// actually present, including shifted meshes with complex XD but real q.
struct TransferMemory
{
    int samples;
    int ao;
    int aux;
    int cells;
    int images;
    int components;
    int parts;
    bool ionic;
    bool mp;
    size_t cache;

    double bytes(int ranks) const
    {
        const distributed::ProcessGrid shape(0, ranks, samples, aux);
        const int block = shape.block;
        const int nr = mp ? shape.nr : 1;
        const int nc = mp ? shape.nc : 1;
        const double rows = shape.prefix(samples, shape.sample_block, 0, ranks);
        const double n = shape.prefix(samples, block, 0, nr);
        const double p = shape.prefix(aux, block, 0, nr);
        const double cols = shape.prefix(samples, block, 0, nc);
        const double right = shape.prefix(aux, block, 0, nc);
        const double gram = n * cols;
        const double projection = n * right;
        const double metric = p * right;
        // G, A, Z, L during forward projection. The response keeps dV
        // alongside A, Z and L and later holds three auxiliary squares.
        const double fit = std::max({2 * gram + 2 * projection, 2 * projection + metric,
                                     gram + 2 * projection + ionic * metric,
                                     (ionic ? 3 : 2) * metric}) * parts;
        const double overlap = rows * samples * (components + parts);
        const double columns = double(images) * (ao + aux);
        const double batch = std::min(16384., std::max(1., std::floor(67108864. / columns)));
        const double scratch = rows * (2 + 2 * parts) + aux * parts + double(ionic) * ao * images;
        const double grid = batch * (columns + scratch) + rows * (aux * parts + double(ao) * images);
        const double density = 2 * rows * ao * cells * components;
        const double peak = density + std::max({fit, overlap, grid});
        // cuSOLVER panels, sparse orbitals, projection workspaces and handles.
        const size_t reserve = size_t(ranks > 1 && mp ? 2048 : 1280) << 20;
        return peak * sizeof(double) + reserve + cache;
    }

    int width(int ranks, double available, const char* request) const
    {
        if (request && std::string(request) != "auto")
        {
            if (std::string(request) == "all") return ranks;
            char* end = nullptr;
            const long value = std::strtol(request, &end, 10);
            if (*end || value < 1 || value > ranks || ranks % value)
                throw std::invalid_argument("RIRS_Q_GROUP_SIZE must be auto, all or a positive divisor of ranks");
            return static_cast<int>(value);
        }
        for (int size = 1; size < ranks; ++size)
            if (ranks % size == 0 && bytes(size) <= available) return size;
        // The estimate includes a reserve. Let the existing full-grid
        // workspace queries make the final decision for marginal cases.
        return ranks;
    }
};

template<class Mesh>
std::vector<int> group_transfers(const Mesh& mesh, int group, int groups)
{
    const bool paired = mesh.real_boundary();
    std::vector<int> transfers;
    int index = 0;
    for (int q = 0; q < mesh.count; ++q)
    {
        if (!mesh.multiplicity(q, paired)) continue;
        if (index % groups == group) transfers.push_back(q);
        ++index;
    }
    return transfers;
}
} // namespace rirs
#endif

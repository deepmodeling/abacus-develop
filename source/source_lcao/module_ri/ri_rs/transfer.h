#ifndef ABACUS_RIRS_TRANSFER_H
#define ABACUS_RIRS_TRANSFER_H

#include "translations.h"
#include <cublas_v2.h>
#include <cstddef>
#include <memory>
#include <vector>
#include "bloch.h"
#include "distribution.h"
#include "sampling.h"
#include <cmath>
#include <stdexcept>

namespace rirs
{
// One real-space slab of XD per sample owner. The two real components of
// a complex q block are contiguous panels for the real quadrature GEMMs.
struct TransferBatch
{
    int cells;
    int shifts;
    int ao;
    int aux;
    int components;
    int parts;
    double weight;
    const double* translations;
    const double* density;
    double* integral;
    double* response;
    double* scratch;

    // One point holds projected auxiliary samples, AO overlaps, their
    // adjoints and a real or complex pair of density panels.
    size_t stride(int rows) const
    {
        return size_t(rows) * (2 + 2 * parts) + size_t(aux) * parts;
    }
};

struct TransferPotential
{
    const PotentialData& field;
    std::shared_ptr<SitePotential>& workspace;
    int owner;
    const double* center;
    std::vector<double>* forces;
    int atoms;
};

// An auxiliary image crosses at most one boundary on each axis when
// shifted onto another site. The three wrap bits select its Bloch phase.
struct WrapPhases
{
    double real[8];
    double imag[8];
};

struct TransferSites
{
    using Values = std::vector<double>;
    struct Projection
    {
        std::vector<Values> phases;
        Values defect_phases;
        WrapPhases wraps;
    };
    std::vector<Projection> projections;
    std::vector<Values> orbitals;
    int ao = 0;
};

// The q panels share the same XD slab and AO samples. A negative image
// count means the caller has already populated the two sample arrays.
void transfer_batch(const TransferBatch* grids, int nq, cublasHandle_t h, int n, int s, int count, int m,
                       double* points, double* images, double* tables, double* phi, double* psi,
                       double* bars, double* mapping, int active, double* packed, bool reverse, bool ionic,
                       const TransferPotential* split);

void translated_transfers(const TransferBatch* panels, int nq, cublasHandle_t h, int n, const TranslationGrid& grid,
                          const TransferSites& sites, double* tables, bool reverse);

// Host panels survive the serial fits. Device panels live only for a
// single integration pass, never alongside Cholesky or its adjoint.
struct TransferPanel
{
    int q;
    int parts;
    double weight;
    PotentialData field;
    Row integral;
};

struct TransferTile
{
    std::vector<TransferBatch> transfers;
    std::vector<TransferPanel>& panels;
    std::vector<std::shared_ptr<SitePotential>> sites;

    explicit TransferTile(std::vector<TransferPanel>& input) : panels(input)
    {
        sites.resize(panels.size());
    }

    size_t stride(int rows) const
    {
        size_t fields = 0;
        for (const TransferBatch& q : transfers)
        {
            fields += q.stride(rows);
        }
        return fields;
    }

    void prepare(double* scratch, int rows, int s, int active, bool ionic)
    {
        // All q share the AO gradient immediately after the first panel.
        for (size_t k = 0; k < transfers.size(); ++k)
        {
            TransferBatch& q = transfers[k];
            q.scratch = scratch;
            const size_t fields = q.stride(rows) + (k == 0 && ionic ? active : 0);
            scratch += checked_product(s, fields);
        }
    }

    void run(cublasHandle_t handle, int n, int s, int count, int m, double* points, double* images,
             double* tables, double* phi, double* psi, double* bars, double* map, int active, double* packed,
             bool reverse, Row* forces, int a, const double* origin, int nat)
    {
        const int nq = dimension(transfers.size());
        if (transfers.size() != panels.size())
        {
            throw std::invalid_argument("RI-RS inconsistent transfer panel count");
        }
        std::vector<TransferPotential> potential;
        for (int k = 0; k < nq; ++k)
        {
            potential.push_back({panels[k].field, sites[k], a, origin, forces, nat});
        }
        const bool ionic = forces != nullptr;
        transfer_batch(transfers.data(), nq, handle, n, s, count, m, points, images, tables, phi, psi,
                          bars, map, active, packed, reverse, ionic, potential.data());
    }
};

inline Row image_phases(const TranslationGrid& grid, const Row& images, const Point& q)
{
    Row phases;
    for (size_t i = 0; i < images.size(); i += 7)
    {
        const int x = std::floor(images[i] / grid.lx + 1.e-12);
        const int y = std::floor(images[i + 1] / grid.ly + 1.e-12);
        const int z = std::floor(images[i + 2] / grid.lz + 1.e-12);
        const CellIndex cell = {x, y, z};
        const Complex phase = Mesh::phase(q, cell);
        phases.insert(phases.end(), {phase.real(), phase.imag()});
    }
    return phases;
}

// Store only eight wrap phases per q. The translated kernel reuses the
// common auxiliary index and handles displaced columns at their own sites.
inline void transfer_sites(cublasHandle_t handle, TransferTile& tile, int rows,
                           const Geometry& g, const TranslationGrid& grid, const Points& shifts,
                           const std::vector<size_t>& offsets, const std::vector<int>& counts,
                           const Row& tables, double* descriptors, bool reverse)
{
    TransferSites sites;
    sites.projections.resize(tile.panels.size());
    for (size_t k = 0; k < tile.panels.size(); ++k)
    {
        const Point& q = shifts[tile.panels[k].q];
        TransferSites::Projection& projection = sites.projections[k];
        for (const Row& images : grid.aux.images)
        {
            projection.phases.push_back(image_phases(grid, images, q));
        }
        projection.defect_phases = image_phases(grid, grid.aux.defect_images, q);
        for (int i = 0; i < 8; ++i)
        {
            const CellIndex wrap = {i & 1, (i >> 1) & 1, i >> 2};
            const Complex phase = Mesh::phase(q, wrap);
            projection.wraps.real[i] = phase.real();
            projection.wraps.imag[i] = phase.imag();
        }
    }

    sites.ao = g.ao.back();
    sites.orbitals.resize(grid.family.size());
    std::vector<int> shells(counts.size());
    std::vector<int> order(counts.size());
    for (size_t a = 0; a < counts.size(); ++a)
    {
        for (int j = 0; j < counts[a]; ++j)
        {
            const size_t first = offsets[a] + size_t(5) * j;
            if (tables[first + 4] < 0) break;
            order[a] = tables[first + 2];
            ++shells[a];
        }
    }
    for (const Sublattice& group : grid.sublattices)
    {
        for (const SiteSamples& site : group.sites)
        {
            if (site.atom < 0) continue;
            Row& orbitals = sites.orbitals[site.atom];
            const Point center(site.center[0], site.center[1], site.center[2]);
            for (size_t j = 0; j < g.images.size(); ++j)
            {
                const int a = g.images[j].first;
                const double radius = g.ao_radius[g.type[a]];
                const Point& position = g.centers[j];
                const double lower = (position - center).norm() - radius - 1.e-10;
                if (lower > g.grid_radius) continue;
                orbitals.insert(orbitals.end(), {position.x, position.y, position.z, double(offsets[a]),
                                                double(shells[a]), double(order[a]), radius, lower,
                                                double(g.ao[a]), double(g.width(a))});
            }
        }
    }
    const int nq = dimension(tile.transfers.size());
    translated_transfers(tile.transfers.data(), nq, handle, rows, grid, sites, descriptors, reverse);
}
} // namespace rirs
#endif

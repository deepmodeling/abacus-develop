#ifndef ABACUS_RIRS_TRANSFER_H
#define ABACUS_RIRS_TRANSFER_H

#include <cublas_v2.h>
#include <cstddef>
#include <memory>
#include <vector>
#include "bloch.h"
#include "bvk_panel.h"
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
    std::shared_ptr<Potential>& workspace;
    int owner;
    const double* center;
    std::vector<double>* forces;
    int atoms;
};

// The q panels share the same XD slab and AO samples. A negative image
// count means the caller has already populated the two sample arrays.
void transfer_batch(const TransferBatch* grids, int nq, cublasHandle_t h, int n, int s, int count, int m,
                       double* points, double* images, double* tables, double* phi, double* psi,
                       double* bars, double* mapping, int active, double* packed, bool reverse, bool ionic,
                       const TransferPotential* split, BvkPanel& panel);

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
    std::vector<std::shared_ptr<Potential>> sites;
    BvkPanel panel;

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
                          bars, map, active, packed, reverse, ionic, potential.data(), panel);
    }
};
} // namespace rirs
#endif

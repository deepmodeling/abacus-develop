#ifndef ABACUS_RIRS_TRANSFER_BATCH_H
#define ABACUS_RIRS_TRANSFER_BATCH_H

#include <cublas_v2.h>
#include "potential_data.h"
#include <memory>
#include <cstddef>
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

using IntegrateTransfer = void (*)(const TransferBatch&, cublasHandle_t, int, int, int, int, double*,
                                    double*, double*, double*, double*, double*, double*, int, double*, bool, bool,
                                    const TransferPotential*);

struct TransferProfile
{
    double phi = 0.;
    double psi = 0.;
    double becke = 0.;
    double fourier = 0.;
    double contraction = 0.;
    double projection = 0.;
    double derivative = 0.;
    size_t blocks = 0;
    size_t cached = 0;
};

using IntegrateTransfers = void (*)(const TransferBatch*, int, cublasHandle_t, int, int, int, int, double*,
                                     double*, double*, double*, double*, double*, double*, int, double*, bool, bool,
                                     const TransferPotential*, TransferProfile*);
}
#endif

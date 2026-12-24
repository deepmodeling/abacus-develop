#ifndef ABACUS_RIRS_TRANSFER_BATCH_H
#define ABACUS_RIRS_TRANSFER_BATCH_H

#include <cublas_v2.h>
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

using IntegrateTransfer = void (*)(const TransferBatch&, cublasHandle_t, int, int, int, int, double*,
                                    double*, double*, double*, double*, double*, double*, int, double*, bool, bool);
}
#endif

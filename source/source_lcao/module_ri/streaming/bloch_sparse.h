#ifndef ABACUS_RIRS_BLOCH_SPARSE_H
#define ABACUS_RIRS_BLOCH_SPARSE_H

#include <memory>

namespace rirs
{
struct SparseOrbitals
{
    int rows;
    int cols;
    int entries;
    const int* offsets;
    const int* indices;
    const double* values;
    bool complex;
};

using SparseWorkspace = std::shared_ptr<void>;
using SparseMultiply = void (*)(SparseWorkspace&, const SparseOrbitals&, int, bool, bool, const double*, double*);
using ProjectOverlap = void (*)(int, int, int, const double*, double*, double*, const double*,
                                double*, double, double, bool, bool, bool);
}
#endif

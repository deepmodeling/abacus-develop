#ifndef ABACUS_VNL_PW_QRAD_H
#define ABACUS_VNL_PW_QRAD_H

#include "source_base/parallel_reduce.h"
#include "vnl_pw.h"

#include <complex>
#include <vector>

namespace pw
{
namespace uspp
{
// The UPF radial table packs by the larger index. The angular-pair
// density matrix instead traverses rows of its upper triangle.
int radial_pair(int first, int second);

struct RadialSample
{
    double value;
    double slope;
};

RadialSample interpolate(
    const double *samples,
    int count,
    double spacing,
    double momentum);

// All ranks in the FFT pool must agree before any local transform or
// empty-partition return. Recheck the actual vectors after cell changes.
inline bool radial_table_covers_pool(const int count, const double spacing, const std::vector<double> &lengths)
{
    int invalid = 0;
    for (const double q : lengths)
    {
        if (!(spacing > 0.0 && q >= 0.0 && q / spacing < count - 3))
        {
            invalid = 1;
            break;
        }
    }
    Parallel_Reduce::reduce_pool(&invalid, 1);
    return invalid == 0;
}

struct AugmentationGrid
{
    int npw;
    double tpiba;
    const ModuleBase::Vector3<double> *g;
    ModuleBase::matrix harmonics;
    std::vector<double> lengths;

    AugmentationGrid(
        const pseudopot_cell_vnl &projectors,
        int npw,
        double tpiba,
        const ModuleBase::Vector3<double> *g);
    void transform_pairs(
        const pseudopot_cell_vnl &projectors,
        int type,
        int nh,
        ModuleBase::ComplexMatrix &q) const;
};

// Spin rows include conjugate multiplicities for real-valued projections
// on a half grid. These weights must not be used for an inverse FFT.
ModuleBase::ComplexMatrix weighted_fourier_potential(
    const ModulePW::PW_Basis &basis, const ModuleBase::matrix &potential);

// Cartesian derivative with respect to the physical reciprocal vector.
// angular_derivative is dY/dg_axis for the dimensionless input g.
void gradient(
    const pseudopot_cell_vnl &projectors,
    int type,
    int first,
    int second,
    int axis,
    int npw,
    const ModuleBase::Vector3<double> *g,
    const double *lengths,
    double tpiba,
    const ModuleBase::matrix &harmonics,
    const ModuleBase::matrix &angular_derivative,
    std::complex<double> *out);
} // namespace uspp
} // namespace pw

#endif // ABACUS_VNL_PW_QRAD_H

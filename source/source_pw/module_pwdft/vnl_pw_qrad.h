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
int radial_pair(int ibeta, int jbeta);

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
inline bool radial_table_covers_pool(const int count, const double spacing, const std::vector<double> &qnorm)
{
    int invalid = 0;
    for (const double q : qnorm)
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
    const ModuleBase::Vector3<double> *gcar;
    ModuleBase::matrix ylm;
    std::vector<double> qnorm;

    AugmentationGrid(
        const pseudopot_cell_vnl &projectors,
        int npw,
        double tpiba,
        const ModuleBase::Vector3<double> *gcar);
    void transform_pairs(
        const pseudopot_cell_vnl &projectors,
        int itype,
        int nh,
        ModuleBase::ComplexMatrix &qg) const;
};

// Spin rows include conjugate multiplicities for real-valued projections
// on a half grid. These weights must not be used for an inverse FFT.
ModuleBase::ComplexMatrix weighted_fourier_potential(
    const ModulePW::PW_Basis &basis, const ModuleBase::matrix &potential);

// Cartesian derivative with respect to the physical reciprocal vector.
// dylm is the derivative of Y with respect to dimensionless gcar[axis].
void grad_qg(
    const pseudopot_cell_vnl &projectors,
    int itype,
    int ih,
    int jh,
    int axis,
    int npw,
    const ModuleBase::Vector3<double> *gcar,
    const double *qnorm,
    double tpiba,
    const ModuleBase::matrix &ylm,
    const ModuleBase::matrix &dylm,
    std::complex<double> *dqg);
} // namespace uspp
} // namespace pw

#endif // ABACUS_VNL_PW_QRAD_H

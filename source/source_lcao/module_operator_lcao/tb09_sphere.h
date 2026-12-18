#ifndef ABACUS_TB09_SPHERE_H
#define ABACUS_TB09_SPHERE_H

#include "source_base/vector3.h"

#include <vector>

namespace hamilt
{
namespace tb09
{
struct Sample
{
    double weight;
    double rho;
    ModuleBase::Vector3<double> grad;
    double lapl;
    double tau;
};

struct Sphere
{
    std::vector<Sample> core;
    // Point-major arrays of partial-wave values, gradients and Laplacians.
    std::vector<double> phi;
    std::vector<ModuleBase::Vector3<double>> grad;
    std::vector<double> lapl;
};

#ifdef __LIBXC
// Integrated AE minus PS correction to the relative density gradient for auto c.
double sphere_gradient_correction(const Sphere& ae,
                                  const Sphere& ps,
                                  const std::vector<double>& total_occupation,
                                  int nproj);

// Accumulate the AE minus PS XC matrix into the spin-major projector blocks.
void add_sphere_correction(const Sphere& ae,
                           const Sphere& ps,
                           const std::vector<double>& occupation,
                           int nproj,
                           int nspin,
                           double c,
                           std::vector<double>& matrix);
#endif
} // namespace tb09
} // namespace hamilt

#endif // ABACUS_TB09_SPHERE_H

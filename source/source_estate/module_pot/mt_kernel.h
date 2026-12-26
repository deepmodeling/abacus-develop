#ifndef MT_KERNEL_H
#define MT_KERNEL_H

#include "source_base/vector3.h"
#include "source_basis/module_pw/pw_basis.h"
#include "source_cell/cell_geometry.h"

#include <vector>

namespace elecstate
{
namespace mt
{
/// Reciprocal corrections to the periodic kernel in Ry Bohr^3.
void molecular_screen(const ModulePW::PW_Basis& basis,
                      const unitcell::OrthogonalCell& box,
                      double volume,
                      double tpiba,
                      std::vector<double>& screen);

struct SlabScreen
{
    double value;
    /// Multiply by the dyadic product of in-plane G to get d(screen)/d(strain).
    double strain_factor;
};

SlabScreen slab_screen(const ModuleBase::Vector3<double>& g, const unitcell::SlabCell& slab);

/// Smallest arc containing all ions, in Bohr.
double ionic_span(const std::vector<ModuleBase::Vector3<double>>& positions,
                  const ModuleBase::Vector3<double>& axis,
                  double length);

double multiplicity(const ModulePW::PW_Basis& basis, int ig);

/// Project both indices of a Cartesian stress onto the periodic plane.
void project_stress(const ModuleBase::Vector3<double>& normal, ModuleBase::matrix& stress);
} // namespace mt
} // namespace elecstate
#endif

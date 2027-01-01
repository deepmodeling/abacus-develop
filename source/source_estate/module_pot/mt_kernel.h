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
/// Both screens store K = v_isolated - v_periodic in Ry Bohr^3.
/// For a future SCCS convolution use the full kernel in Hartree Bohr^3:
///   W(G != 0) = K(G)/2 + 4*pi/G^2, with G in inverse Bohr.
///   W(0) = K(0)/2 because the periodic solver omits that mode.
/// In 0D this is the cell integral of erf(alpha*r)/r plus pi/alpha^2.
/// In 2D it is -pi*L^2/2 for the source-plane reference.
/// Multiply W by the cell-averaged Fourier coefficients of signed charge
/// (ions minus electron number density) and use the unscaled inverse FFT.
/// This gives a positive test charge's potential. Electrons see its negative.
/// The ionic Gaussian moment correction in PotMt is separate from W.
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

/// Evaluate the slab correction and its in-plane strain coefficient.
SlabScreen slab_screen(const ModuleBase::Vector3<double>& g, const unitcell::SlabCell& slab);

/// Weight a stored mode in the full reciprocal sum.
double multiplicity(const ModulePW::PW_Basis& basis, int ig);

/// Project both indices of a Cartesian stress onto the periodic plane.
void project_stress(const ModuleBase::Vector3<double>& normal, ModuleBase::matrix& stress);
} // namespace mt
} // namespace elecstate
#endif

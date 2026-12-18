#include "tb09_sphere.h"

#ifdef __LIBXC

#include "source_base/constants.h"
#include "source_base/module_external/blas_connector.h"
#include "source_hamilt/module_xc/libxc_tb09.h"
#include "source_hamilt/module_xc/xc_ncgga_radial.h"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <limits>
#include <stdexcept>
#include <xc.h>
#include <xc_funcs.h>

namespace hamilt
{
namespace tb09
{
namespace
{
using Vec = ModuleBase::Vector3<double>;

#include "tb09_sphere_kernel.inc"
#include "tb09_spin_sphere.inc"
} // namespace

double sphere_gradient_correction(const Sphere& ae,
                                  const Sphere& ps,
                                  const std::vector<double>& total_occupation,
                                  int nproj)
{
    const double ae_integral = sphere_gradient_integral(ae, total_occupation, nproj);
    const double ps_integral = sphere_gradient_integral(ps, total_occupation, nproj);
    return ae_integral - ps_integral;
}

void add_sphere_correction(const Sphere& ae,
                           const Sphere& ps,
                           const std::vector<double>& occupation,
                           int nproj,
                           int nspin,
                           double c,
                           std::vector<double>& matrix)
{
    if (nspin == 1)
    {
        add_sphere_xc(ae, occupation, nproj, c, 1.0, matrix);
        add_sphere_xc(ps, occupation, nproj, c, -1.0, matrix);
    }
    else
    {
        add_spin_sphere(ae, occupation, nproj, nspin, c, 1.0, matrix);
        add_spin_sphere(ps, occupation, nproj, nspin, c, -1.0, matrix);
    }
}
} // namespace tb09
} // namespace hamilt

#endif

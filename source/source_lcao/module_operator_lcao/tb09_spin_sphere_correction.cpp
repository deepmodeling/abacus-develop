#include "tb09_sphere_internal.h"

#ifdef __LIBXC

#include "source_base/constants.h"
#include "source_base/module_external/blas_connector.h"
#include "source_hamilt/module_xc/libxc_tb09.h"
#include "source_hamilt/module_xc/xc_ncgga_radial.h"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <stdexcept>
#include <xc.h>
#include <xc_funcs.h>

namespace hamilt
{
namespace tb09
{
namespace detail
{
// Locally collinear spin TB09 and polarized PW92, with a weak-form PBE subtraction.
// Radial orbitals are real and spin independent. The projected spin density is not.
void add_spin_sphere(
    const Sphere &sphere,
    const std::vector<double> &occupation,
    int nproj,
    int nspin,
    double c,
    double sign,
    std::vector<double> &matrix)
{
    using Vec = ModuleBase::Vector3<double>;
    using namespace XC_Functional_Libxc;
    if ((nspin != 2 && nspin != 4) || occupation.size() != std::size_t(nspin * nproj * nproj) ||
        matrix.size() != occupation.size() || !std::isfinite(c))
    {
        throw std::invalid_argument("Inconsistent spin-resolved sphere dimensions");
    }
    Tb09SphereFunctional pbe_exchange;
    Tb09SphereFunctional pbe_correlation;
    pbe_exchange.initialize(XC_GGA_X_PBE, "Could not initialize spin PBE exchange", XC_POLARIZED);
    pbe_correlation.initialize(XC_GGA_C_PBE, "Could not initialize spin PBE correlation", XC_POLARIZED);
    std::vector<double> integral(nspin * nproj * nproj, 0.0);
    for (std::size_t first = 0; first < sphere.core.size(); first += 128)
    {
        const int points = std::min<std::size_t>(128, sphere.core.size() - first);
        const int plane_size = points * nproj;
        std::vector<double> basis(4 * plane_size);
        std::vector<double> projected(4 * plane_size);
        std::vector<double> rho(nspin * points);
        std::vector<double> lapl(nspin * points);
        std::vector<double> tau(nspin * points);
        std::vector<std::vector<Vec>> density_gradient(nspin, std::vector<Vec>(points));
        const double *phi = sphere.phi.data() + first * nproj;
        const Vec *orbital_gradient = sphere.grad.data() + first * nproj;
        for (int index = 0; index < plane_size; ++index)
        {
            basis[index] = phi[index];
            for (int axis = 0; axis < 3; ++axis)
            {
                basis[(axis + 1) * plane_size + index] = orbital_gradient[index][axis];
            }
        }
        for (int component = 0; component < nspin; ++component)
        {
            const int feature_rows = 4 * points;
            const double *spin_occupation = occupation.data() + component * nproj * nproj;
            BlasConnector::gemm(
                'N', 'T', feature_rows, nproj, nproj, 1.0, basis.data(), nproj, spin_occupation, nproj, 0.0,
                projected.data(), nproj);
            const double fraction = nspin == 2 ? 0.5 : double(component == 0);
            for (int point = 0; point < points; ++point)
            {
                const int density_index = nspin * point + component;
                const Sample &frozen = sphere.core[first + point];
                rho[density_index] = fraction * frozen.rho;
                density_gradient[component][point] = frozen.grad * fraction;
                lapl[density_index] = fraction * frozen.lapl;
                double kinetic = 0;
                for (int projector = 0; projector < nproj; ++projector)
                {
                    const int orbital_index = point * nproj + projector;
                    rho[density_index] += phi[orbital_index] * projected[orbital_index];
                    density_gradient[component][point] +=
                        orbital_gradient[orbital_index] * (2 * projected[orbital_index]);
                    lapl[density_index] +=
                        2 * sphere.lapl[(first + point) * nproj + projector] * projected[orbital_index];
                    for (int axis = 0; axis < 3; ++axis)
                    {
                        const int feature_index = (axis + 1) * plane_size + orbital_index;
                        kinetic += 0.5 * orbital_gradient[orbital_index][axis] * projected[feature_index];
                    }
                }
                lapl[density_index] += 4 * kinetic;
                tau[density_index] = fraction * frozen.tau + kinetic;
            }
        }
        Tb09SpinChannels spin_channels;
        std::vector<ModuleXC::NcggaSpinMapPoint> spin_map(points);
        std::vector<std::array<Vec, 2>> spin_gradient(points);
        if (nspin == 4)
        {
            spin_channels = make_tb09_spin_channels(rho, density_gradient, lapl, tau);
            for (int point = 0; point < points; ++point)
            {
                const std::array<double, 3> magnetization = {
                    {rho[4 * point + 1], rho[4 * point + 2], rho[4 * point + 3]}};
                const ModuleXC::NcggaRadialPoint radial = ModuleXC::make_ncgga_radial_point(magnetization, 1e-6);
                spin_map[point] = ModuleXC::make_ncgga_spin_map_point(rho[4 * point], radial);
                for (int spin = 0; spin < 2; ++spin)
                {
                    for (int component = 0; component < 4; ++component)
                    {
                        spin_gradient[point][spin] +=
                            density_gradient[component][point] * spin_map[point].jacobian(spin, component);
                    }
                }
            }
        }
        else
        {
            spin_channels.rho = rho;
            spin_channels.lapl = lapl;
            spin_channels.tau = tau;
            spin_channels.sigma.resize(3 * points);
            for (int point = 0; point < points; ++point)
            {
                spin_gradient[point] = {{density_gradient[0][point], density_gradient[1][point]}};
                spin_channels.sigma[3 * point] = density_gradient[0][point].norm2();
                spin_channels.sigma[3 * point + 1] = density_gradient[0][point] * density_gradient[1][point];
                spin_channels.sigma[3 * point + 2] = density_gradient[1][point].norm2();
            }
        }
        const std::vector<double> tb09_potential =
            v_xc_tb09(2, spin_channels.rho, spin_channels.sigma, spin_channels.lapl, spin_channels.tau, c);
        std::vector<double> exchange_vrho(2 * points);
        std::vector<double> correlation_vrho(2 * points);
        std::vector<double> exchange_vsigma(3 * points);
        std::vector<double> correlation_vsigma(3 * points);
        xc_gga_vxc(
            pbe_exchange.get(), points, spin_channels.rho.data(), spin_channels.sigma.data(), exchange_vrho.data(),
            exchange_vsigma.data());
        xc_gga_vxc(
            pbe_correlation.get(), points, spin_channels.rho.data(), spin_channels.sigma.data(),
            correlation_vrho.data(), correlation_vsigma.data());
        std::vector<double> weighted_orbitals(plane_size);
        for (int component = 0; component < nspin; ++component)
        {
            for (int point = 0; point < points; ++point)
            {
                double local = nspin == 2 ? tb09_potential[2 * point + component]
                                          : tb09_pauli_potential(
                                                tb09_potential[2 * point], tb09_potential[2 * point + 1],
                                                spin_channels.direction[point])[component];
                Vec gradient_term;
                for (int spin = 0; spin < 2; ++spin)
                {
                    const double spin_jacobian =
                        nspin == 2 ? double(spin == component) : spin_map[point].jacobian(spin, component);
                    const int same_spin_sigma = 3 * point + 2 * spin;
                    const int mixed_spin_sigma = 3 * point + 1;
                    const double same_spin_vsigma =
                        exchange_vsigma[same_spin_sigma] + correlation_vsigma[same_spin_sigma];
                    const double mixed_spin_vsigma =
                        exchange_vsigma[mixed_spin_sigma] + correlation_vsigma[mixed_spin_sigma];
                    const Vec flux = spin_gradient[point][spin] * (2 * same_spin_vsigma) +
                                     spin_gradient[point][1 - spin] * mixed_spin_vsigma;
                    const int spin_index = 2 * point + spin;
                    local -=
                        ModuleBase::e2 * spin_jacobian * (exchange_vrho[spin_index] + correlation_vrho[spin_index]);
                    gradient_term -= flux * (ModuleBase::e2 * spin_jacobian);
                    if (nspin == 4 && component > 0 && !spin_map[point].saturated)
                    {
                        Vec derivative;
                        for (int magnetic_component = 1; magnetic_component < 4; ++magnetic_component)
                        {
                            derivative += density_gradient[magnetic_component][point] *
                                          spin_map[point].radial.jacobian(component - 1, magnetic_component - 1);
                        }
                        local -= ModuleBase::e2 * (spin == 0 ? 0.5 : -0.5) * (derivative * flux);
                    }
                }
                for (int projector = 0; projector < nproj; ++projector)
                {
                    const int orbital_index = point * nproj + projector;
                    weighted_orbitals[orbital_index] =
                        sphere.core[first + point].weight *
                        (0.5 * local * phi[orbital_index] + gradient_term * orbital_gradient[orbital_index]);
                }
            }
            double *spin_integral = integral.data() + component * nproj * nproj;
            BlasConnector::gemm(
                'T', 'N', nproj, nproj, points, 1.0, phi, nproj, weighted_orbitals.data(), nproj, 1.0, spin_integral,
                nproj);
        }
    }
    for (int component = 0; component < nspin; ++component)
    {
        const int spin_offset = component * nproj * nproj;
        for (int projector = 0; projector < nproj; ++projector)
        {
            for (int other_projector = 0; other_projector < nproj; ++other_projector)
            {
                const int matrix_index = spin_offset + projector * nproj + other_projector;
                const int transpose_index = spin_offset + other_projector * nproj + projector;
                matrix[matrix_index] += sign * (integral[matrix_index] + integral[transpose_index]);
            }
        }
    }
}
} // namespace detail
} // namespace tb09
} // namespace hamilt

#endif

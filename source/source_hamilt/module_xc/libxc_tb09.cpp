#include "libxc_tb09.h"

#ifdef __LIBXC

#include "libxc_host.h"
#include "source_base/constants.h"
#include "xc_ncgga_radial.h"

#include <algorithm>
#include <array>
#include <cmath>
#include <stdexcept>
#include <vector>
#include <xc.h>
#include <xc_funcs.h>

namespace
{
std::size_t check_grid(int nspin, std::size_t rho_size, std::size_t sigma_size)
{
    if (nspin != 1 && nspin != 2)
    {
        throw std::invalid_argument("TB09 needs one density channel or two collinear spin channels");
    }
    const std::size_t ngrid = rho_size / nspin;
    const std::size_t nsigma = nspin == 1 ? 1 : 3;
    if (rho_size != ngrid * nspin || sigma_size != ngrid * nsigma)
    {
        throw std::invalid_argument("TB09 density and gradient grids must have the same size");
    }
    return ngrid;
}
} // namespace

double XC_Functional_Libxc::tb09_gradient_ratio(double total_density, double gradient_squared)
{
    constexpr double density_floor = 1e-10; // bohr^-3
    return total_density > density_floor ? std::sqrt(std::max(0.0, gradient_squared)) / total_density : 0.0;
}

double XC_Functional_Libxc::tb09_gradient_sum(
    int nspin, const std::vector<double> &rho, const std::vector<double> &sigma)
{
    const std::size_t ngrid = check_grid(nspin, rho.size(), sigma.size());
    const std::size_t nsigma = nspin == 1 ? 1 : 3;
    double gradient_ratio_sum = 0.0;
#ifdef _OPENMP
#pragma omp parallel for reduction(+ : gradient_ratio_sum) schedule(static)
#endif
    for (std::size_t ir = 0; ir < ngrid; ++ir)
    {
        double density = rho[ir * nspin];
        double gradient_squared = sigma[ir * nsigma];
        if (nspin == 2)
        {
            density += rho[2 * ir + 1];
            gradient_squared += 2.0 * sigma[3 * ir + 1] + sigma[3 * ir + 2];
        }
        gradient_ratio_sum += tb09_gradient_ratio(density, gradient_squared);
    }
    return gradient_ratio_sum;
}

double XC_Functional_Libxc::tb09_c_from_gradient(double average_gradient)
{
    constexpr double alpha = -0.012;
    constexpr double beta = 1.023;
    return alpha + beta * std::sqrt(average_gradient);
}

XC_Functional_Libxc::Tb09SpinChannels XC_Functional_Libxc::make_tb09_spin_channels(
    const std::vector<double> &rho,
    const std::vector<std::vector<ModuleBase::Vector3<double>>> &gradient,
    const std::vector<double> &lapl,
    const std::vector<double> &tau)
{
    constexpr int npauli = 4;
    constexpr int nspin = 2;
    const std::size_t ngrid = rho.size() / npauli;
    if (gradient.size() != npauli || rho.size() != npauli * ngrid || lapl.size() != rho.size() ||
        tau.size() != rho.size())
    {
        throw std::invalid_argument("TB09 spinor inputs must contain four Pauli components on the same grid");
    }
    for (const std::vector<ModuleBase::Vector3<double>> &component : gradient)
    {
        if (component.size() != ngrid)
        {
            throw std::invalid_argument("TB09 spinor gradient grids must match the density grid");
        }
    }

    Tb09SpinChannels channels;
    channels.rho.resize(nspin * ngrid);
    channels.sigma.resize(3 * ngrid);
    channels.lapl.resize(nspin * ngrid);
    channels.tau.resize(nspin * ngrid);
    channels.direction.resize(ngrid);

    // Smooth the local spin-density norm below one microelectron per bohr^3.
    // The C2 splice keeps the Laplacian finite at magnetic nodes.
    constexpr double magnetization_eta = 1e-6;
#ifdef _OPENMP
#pragma omp parallel for schedule(static)
#endif
    for (std::size_t ir = 0; ir < ngrid; ++ir)
    {
        const std::size_t offset = npauli * ir;
        // FFT ringing below vacuum must not enter the absolute-density spin map.
        if (rho[offset] <= 0.0)
        {
            continue;
        }
        const std::array<double, 3> magnetization = {{rho[offset + 1], rho[offset + 2], rho[offset + 3]}};
        const ModuleXC::NcggaRadialPoint radial = ModuleXC::make_ncgga_radial_point(magnetization, magnetization_eta);
        const ModuleXC::NcggaSpinMapPoint spin_map = ModuleXC::make_ncgga_spin_map_point(rho[offset], radial);
        std::copy_n(radial.direction, channels.direction[ir].size(), channels.direction[ir].begin());

        // Chain rule for the Laplacian of the locally diagonal densities.
        // In a spin texture the transverse derivatives of m contribute too.
        double radial_laplacian_term = 0.0;
        if (!spin_map.saturated)
        {
            for (int i = 0; i < 3; ++i)
            {
                for (int j = 0; j < 3; ++j)
                {
                    const double hessian = radial.jacobian(i, j);
                    radial_laplacian_term += hessian * (gradient[i + 1][ir] * gradient[j + 1][ir]);
                }
            }
        }

        std::array<ModuleBase::Vector3<double>, nspin> spin_gradient;
        for (int is = 0; is < nspin; ++is)
        {
            const std::size_t index = nspin * ir + is;
            channels.rho[index] = spin_map.spin_density[is];
            double spin_laplacian = 0.0;
            for (int component = 0; component < npauli; ++component)
            {
                const double derivative = spin_map.jacobian(is, component);
                spin_gradient[is] += derivative * gradient[component][ir];
                spin_laplacian += derivative * lapl[offset + component];
            }
            const double spin_sign = is == 0 ? 1.0 : -1.0;
            channels.lapl[index] = spin_laplacian + 0.5 * spin_sign * radial_laplacian_term;
        }
        channels.sigma[3 * ir] = spin_gradient[0] * spin_gradient[0];
        channels.sigma[3 * ir + 1] = spin_gradient[0] * spin_gradient[1];
        channels.sigma[3 * ir + 2] = spin_gradient[1] * spin_gradient[1];

        double projected_tau = 0.0;
        double magnitude = 0.0;
        for (int i = 0; i < 3; ++i)
        {
            projected_tau += radial.direction[i] * tau[offset + i + 1];
            magnitude += radial.direction[i] * magnetization[i];
        }
        // Fade the kinetic spin polarization with the same regularized norm.
        const double weight = magnitude > 0.0 ? std::min(1.0, radial.value / magnitude) : 0.0;
        projected_tau *= weight;
        const double total_tau = std::max(0.0, tau[offset]);
        // Charge mixing can temporarily violate positivity of the kinetic spin matrix.
        projected_tau = std::max(-total_tau, std::min(total_tau, projected_tau));
        channels.tau[nspin * ir] = 0.5 * (total_tau + projected_tau);
        channels.tau[nspin * ir + 1] = 0.5 * (total_tau - projected_tau);
    }
    return channels;
}

std::array<double, 4> XC_Functional_Libxc::tb09_pauli_potential(
    double v_up, double v_down, const std::array<double, 3> &direction)
{
    const double scalar = 0.5 * (v_up + v_down);
    const double spin = 0.5 * (v_up - v_down);
    return {{scalar, spin * direction[0], spin * direction[1], spin * direction[2]}};
}

std::vector<double> XC_Functional_Libxc::tb09_tau_grid(
    int nspin, int nrxx, const double *const *kin_r, const std::vector<double> &core_tau)
{
    if (!core_tau.empty() && core_tau.size() != static_cast<std::size_t>(nrxx))
    {
        throw std::invalid_argument("TB09 core and valence kinetic densities must share the FFT grid");
    }
    std::vector<double> tau(nrxx * nspin);
#ifdef _OPENMP
#pragma omp parallel for schedule(static, 1024)
#endif
    for (int ir = 0; ir < nrxx; ++ir)
    {
        for (int is = 0; is < nspin; ++is)
        {
            tau[ir * nspin + is] = 0.5 * kin_r[is][ir];
        }
        if (!core_tau.empty())
        {
            // In the Pauli basis only the scalar component carries a closed shell.
            if (nspin == 2)
            {
                tau[2 * ir] += 0.5 * core_tau[ir];
                tau[2 * ir + 1] += 0.5 * core_tau[ir];
            }
            else
            {
                tau[nspin * ir] += core_tau[ir];
            }
        }
    }
    return tau;
}

double XC_Functional_Libxc::tb09_kinetic_density(double density, double gradient_squared, double tau)
{
    // Libxc screens TB09 densities below this threshold. Avoid divisions at
    // density nodes, where the Weizsaecker quotient has no pointwise value.
    constexpr double density_threshold = 1.0e-23;
    if (density <= density_threshold)
    {
        return tau;
    }
    const double lower_bound = 0.125 * gradient_squared / density;
    return std::max(tau, lower_bound);
}

std::vector<double> XC_Functional_Libxc::v_xc_tb09(
    int nspin,
    const std::vector<double> &rho,
    const std::vector<double> &sigma,
    const std::vector<double> &lapl,
    const std::vector<double> &tau,
    double c)
{
    const std::size_t ngrid = check_grid(nspin, rho.size(), sigma.size());
    if (lapl.size() != rho.size() || tau.size() != rho.size())
    {
        throw std::invalid_argument("TB09 inputs must have the same number of grid points");
    }
    if (!std::isfinite(c))
    {
        throw std::invalid_argument("TB09 requires a finite c");
    }
    if (ngrid == 0)
    {
        return {};
    }

    std::vector<double> potential(rho.size());
    std::vector<double> v_c(rho.size());
    std::vector<double> vsigma(sigma.size());
    std::vector<double> vlapl(lapl.size());
    std::vector<double> vtau(tau.size());

    const int polarization = nspin == 1 ? XC_UNPOLARIZED : XC_POLARIZED;
    xc_func_type exchange;
    if (XC_Functional_Libxc::init_func_host(&exchange, XC_MGGA_X_TB09, polarization) != 0)
    {
        throw std::runtime_error("Libxc failed to initialize TB09 exchange");
    }
    xc_func_set_ext_params_name(&exchange, "c", c);
    // TB09 supplies the complete local exchange potential in vrho.
    // The other vxc output buffers are needed by the meta-GGA API.
    // Preserve the actual density gradient (also used by c and the BR term).
    // Allocate a scratch buffer only when a supplied value needs regularization.
    std::vector<double> bounded_tau;
    const std::size_t nsigma = nspin == 1 ? 1 : 3;
    for (std::size_t ir = 0; ir < ngrid; ++ir)
    {
        for (int spin = 0; spin < nspin; ++spin)
        {
            const std::size_t density_index = ir * nspin + spin;
            const std::size_t sigma_index = ir * nsigma + 2 * spin;
            const double bounded_tau_value =
                tb09_kinetic_density(rho[density_index], sigma[sigma_index], tau[density_index]);
            if (bounded_tau_value > tau[density_index])
            {
                if (bounded_tau.empty())
                {
                    bounded_tau = tau;
                }
                bounded_tau[density_index] = bounded_tau_value;
            }
        }
    }
    const double *exchange_tau = bounded_tau.empty() ? tau.data() : bounded_tau.data();
    xc_mgga_vxc(
        &exchange, ngrid, rho.data(), sigma.data(), lapl.data(), exchange_tau, potential.data(), vsigma.data(),
        vlapl.data(), vtau.data());
    xc_func_end(&exchange);

    xc_func_type correlation;
    if (XC_Functional_Libxc::init_func_host(&correlation, XC_LDA_C_PW, polarization) != 0)
    {
        throw std::runtime_error("Libxc failed to initialize PW92 LDA correlation");
    }
    xc_lda_vxc(&correlation, ngrid, rho.data(), v_c.data());
    xc_func_end(&correlation);

    for (std::size_t ir = 0; ir < rho.size(); ++ir)
    {
        potential[ir] = ModuleBase::e2 * (potential[ir] + v_c[ir]);
    }
    return potential;
}

#endif

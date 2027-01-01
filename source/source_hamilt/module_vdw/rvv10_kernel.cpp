#include "rvv10_kernel.h"

#include "rvv10_half_sphere.h"
#include "rvv10_table.h"
#include "source_base/constants.h"
#include "source_base/module_external/blas_connector.h"
#include "source_base/parallel_device.h"
#include "source_base/timer.h"
#include "source_base/tool_quit.h"
#include "source_base/vector3.h"
#include "source_basis/module_pw/pw_basis.h"

#include <algorithm>
#include <array>
#include <cmath>
#include <complex>
#include <cstddef>
#include <numeric>
#include <vector>

namespace vdw
{
namespace
{

using rvv10::Cell;
using rvv10::KernelTable;
using Complex = std::complex<double>;
using Tensor = std::array<double, 9>;

// Densities (bohr^-3) at or below this floor are left out of the functional. In the vacuum of a slab or a
// molecule the plane-wave density there is rounding noise, and dE/dsigma, which grows as n^(-5/4), would
// carry that noise into the potential and break the symmetry of the forces.
constexpr double density_floor = 1e-8;

// Formulas 1.5: this shift cancels the uniform-gas pair energy.
double uniform_shift(const double b)
{
    const double t = 3.0 / (b * b);
    return std::pow(t, 0.75) / 32.0;
}

struct LocalPoint
{
    double q = 0.0;      // Saturated q (bohr^-2)
    double weight = 0.0; // n / kappa^(3/2)
    double dw = 0.0;     // Partial derivative of weight with respect to n
    double wqn = 0.0;    // weight * dh/dq * dq/dn
    double wqs = 0.0;    // weight * dh/dq * dq/dsigma
    Cell cell;           // position on the q lattice
};

// Formulas 1.3, 1.4, 2.2, 2.5 (A14, A15, A19), 3.4.
LocalPoint local_point(
    const double n,
    const double sigma,
    const double b,
    const double c,
    const double cutoff)
{
    LocalPoint point;
    if (n <= density_floor)
    {
        return point;
    }
    const double kappa = 1.5 * ModuleBase::PI * b * std::pow(n, 1.0 / 6.0) / std::pow(9.0 * ModuleBase::PI, 1.0 / 6.0);
    point.weight = n / (kappa * std::sqrt(kappa));
    point.dw = 0.75 * (point.weight / n);
    const double plasma = std::sqrt(ModuleBase::FOUR_PI / 3.0) * std::sqrt(n);
    const double gap = (c > 0.0 && sigma > 0.0) ? std::sqrt(c) * (sigma / n) / n : 0.0;
    const double omega = std::hypot(plasma, gap);
    const double q = omega / kappa;
    const double x = q / cutoff;
    if (x >= 2.0)
    {
        // The m=12 exponential and its derivative are below double precision here.
        point.q = cutoff;
        return point;
    }

    double exponent = 0.0;
    double derivative = 0.0;
    for (int m = 12; m > 0; --m)
    {
        exponent = exponent * x + 1.0 / m;
        derivative = derivative * x + 1.0;
    }
    exponent *= x;
    const double dh = std::exp(-exponent) * derivative;
    point.q = -cutoff * std::expm1(-exponent);
    const double fraction = gap / omega;
    const double gamma = fraction * fraction;
    point.wqn = (point.weight / n) * (dh * q) * (1.0 / 3.0 - 2.5 * gamma);
    if (sigma > 0.0 && gap > 0.0)
    {
        point.wqs = (point.weight * dh * q * gamma) / sigma;
    }
    return point;
}

std::vector<LocalPoint> project_density(
    const KernelTable &table,
    const std::vector<double> &rho,
    const std::vector<double> &sigma,
    const double b,
    const double c)
{
    ModuleBase::timer::start("vdw", "project_density");
    const int nr = static_cast<int>(rho.size());
    std::vector<LocalPoint> points(nr);
#ifdef _OPENMP
#pragma omp parallel for schedule(static, 1024)
#endif
    for (int r = 0; r < nr; ++r)
    {
        points[r] = local_point(rho[r], sigma[r], b, c, table.cutoff());
        points[r].cell = table.locate(points[r].q);
    }
    ModuleBase::timer::end("vdw", "project_density");
    return points;
}

// Channel spectra, channel-major with the plane waves sorted into shells of equal
// |G|, so that each shell of each channel is one contiguous block. On a gamma-only
// basis a plane wave off the plane x = 0 (y = 0 without xprime) also stands for -G.
struct Channels
{
    Channels(const ModulePW::PW_Basis &pw, const int count)
        : nq(count), npw(pw.npw), order(pw.npw), weight(pw.npw, 1.0), spectrum(static_cast<std::size_t>(count) * pw.npw)
    {
        std::iota(order.begin(), order.end(), 0);
        std::sort(order.begin(), order.end(), [&pw](int a, int b) { return pw.gg[a] < pw.gg[b]; });
        for (int p = 0; p < npw; ++p)
        {
            if (p == 0 || pw.gg[order[p]] != pw.gg[order[p - 1]])
            {
                shells.push_back(p);
            }
        }
        shells.push_back(npw);
        if (pw.gamma_only)
        {
            for (int p = 0; p < npw; ++p)
            {
                const ModuleBase::Vector3<double> &g = pw.gdirect[order[p]];
                const double halved = pw.xprime ? g.x : g.y;
                weight[p] = (std::abs(halved) < 0.5) ? 1.0 : 2.0;
            }
        }
    }
    Complex *channel(const int i) { return spectrum.data() + static_cast<std::size_t>(i) * npw; }
    const int nq;
    const int npw;
    std::vector<int> order;     // sorted position -> plane-wave index
    std::vector<int> shells;    // first sorted position of each shell, then npw
    std::vector<double> weight; // multiplicity of each sorted plane wave in the full sphere
    std::vector<Complex> spectrum;
};

// Formulas 2.2, 3.1: the forward transform already divides by nxyz.
void forward_channels(
    const ModulePW::PW_Basis &pw,
    const KernelTable &table,
    const std::vector<LocalPoint> &points,
    Channels &channels)
{
    ModuleBase::timer::start("vdw", "forward_channels");
    std::vector<double> real(std::max(1, pw.nrxx));
    std::vector<Complex> reciprocal(std::max(1, pw.npw));
    for (int i = 0; i < channels.nq; ++i)
    {
#ifdef _OPENMP
#pragma omp parallel for schedule(static, 1024)
#endif
        for (int r = 0; r < pw.nrxx; ++r)
        {
            real[r] = points[r].weight * table.cardinal(i, points[r].cell, nullptr);
        }
        pw.real2recip(real.data(), reciprocal.data());
        Complex *theta = channels.channel(i);
        for (int p = 0; p < pw.npw; ++p)
        {
            theta[p] = reciprocal[channels.order[p]];
        }
    }
    ModuleBase::timer::end("vdw", "forward_channels");
}

// Formulas 3.1, 2.6: on one shell every channel coefficient is multiplied by the same
// symmetric kernel matrix, a real product on the (Re, Im) rows of the block. The
// response replaces the coefficients in place. Sums are weighted by the multiplicity: quadratic gets the
// energy sum of this shell, metric (9 components) its strain sum when stress is set.
void apply_shell(
    const ModulePW::PW_Basis &pw,
    const KernelTable &table,
    const int shell,
    const bool stress,
    Channels &channels,
    double &quadratic,
    double *metric)
{
    const int nq = channels.nq;
    const int first = channels.shells[shell];
    const int rows = 2 * (channels.shells[shell + 1] - first);
    const int ld = 2 * channels.npw;
    const double k = std::sqrt(pw.gg[channels.order[first]] * pw.tpiba2);
    const bool radial = stress && k > 0.0;
    std::vector<double> kernel(nq * nq);
    const int slope_size = radial ? nq * nq : 0;
    std::vector<double> slope(slope_size);
    double *const slope_out = radial ? slope.data() : nullptr;
    table.matrix(k, kernel.data(), slope_out);
    double *block = reinterpret_cast<double *>(channels.spectrum.data()) + 2 * first;
    std::vector<double> product(static_cast<std::size_t>(rows) * nq);
    quadratic = 0.0;
    std::fill(metric, metric + 9, 0.0);
    if (radial)
    {
        BlasConnector::gemm_cm('N', 'N', rows, nq, nq, 1.0, block, ld, slope.data(), nq, 0.0, product.data(), rows);
        for (int row = 0; row < rows; ++row)
        {
            double overlap = 0.0;
            for (int i = 0; i < nq; ++i)
            {
                overlap +=
                    block[static_cast<std::size_t>(i) * ld + row] * product[static_cast<std::size_t>(i) * rows + row];
            }
            const ModuleBase::Vector3<double> &gcar = pw.gcar[channels.order[first + row / 2]];
            const double gv[3] = {gcar.x, gcar.y, gcar.z};
            const double factor = -channels.weight[first + row / 2] * overlap * pw.tpiba2 / k;
            for (int a = 0; a < 3; ++a)
            {
                for (int b = 0; b < 3; ++b)
                {
                    metric[3 * a + b] += factor * gv[a] * gv[b];
                }
            }
        }
    }
    BlasConnector::gemm_cm('N', 'N', rows, nq, nq, 1.0, block, ld, kernel.data(), nq, 0.0, product.data(), rows);
    for (int i = 0; i < nq; ++i)
    {
        double *column = block + static_cast<std::size_t>(i) * ld;
        const double *response = product.data() + static_cast<std::size_t>(i) * rows;
        for (int row = 0; row < rows; ++row)
        {
            quadratic += channels.weight[first + row / 2] * column[row] * response[row];
            column[row] = response[row];
        }
    }
}

// Applies the kernel on every shell; quadratic and metric (9 components) get the sums over the shells.
void convolve_channels(
    const ModulePW::PW_Basis &pw,
    const KernelTable &table,
    const bool stress,
    Channels &channels,
    double &quadratic,
    Tensor &metric)
{
    ModuleBase::timer::start("vdw", "convolve_channels");
    const int nshell = static_cast<int>(channels.shells.size()) - 1;
    const int nshell_used = std::max(nshell, 0);
    std::vector<double> shell_quadratic(nshell_used, 0.0);
    std::vector<double> shell_metric(9 * static_cast<std::size_t>(nshell_used), 0.0);
#ifdef _OPENMP
#pragma omp parallel for schedule(dynamic)
#endif
    for (int s = 0; s < nshell; ++s)
    {
        double *metric_of_shell = shell_metric.data() + 9 * static_cast<std::size_t>(s);
        apply_shell(pw, table, s, stress, channels, shell_quadratic[s], metric_of_shell);
    }
    // summed in shell order, so the result does not depend on the thread count
    quadratic = 0.0;
    metric.fill(0.0);
    for (int s = 0; s < nshell; ++s)
    {
        quadratic += shell_quadratic[s];
        for (int ab = 0; ab < 9; ++ab)
        {
            metric[ab] += shell_metric[9 * static_cast<std::size_t>(s) + ab];
        }
    }
    ModuleBase::timer::end("vdw", "convolve_channels");
}

// Formulas 2.5 and 3.1: the inverse transform has no additional volume or grid factor.
// The divergence is taken by the caller.
void inverse_channels(
    const ModulePW::PW_Basis &pw,
    const KernelTable &table,
    const std::vector<LocalPoint> &points,
    Channels &channels,
    std::vector<double> *a,
    std::vector<double> &b)
{
    ModuleBase::timer::start("vdw", "inverse_channels");
    std::vector<Complex> reciprocal(std::max(1, pw.npw));
    std::vector<double> real(std::max(1, pw.nrxx));
    for (int i = 0; i < channels.nq; ++i)
    {
        const Complex *response = channels.channel(i);
        for (int p = 0; p < pw.npw; ++p)
        {
            reciprocal[channels.order[p]] = response[p];
        }
        pw.recip2real(reciprocal.data(), real.data());
#ifdef _OPENMP
#pragma omp parallel for schedule(static, 1024)
#endif
        for (int r = 0; r < pw.nrxx; ++r)
        {
            const LocalPoint &point = points[r];
            double slope = 0.0;
            const double value = table.cardinal(i, point.cell, &slope);
            if (a)
            {
                (*a)[r] += real[r] * (point.dw * value + point.wqn * slope);
            }
            b[r] += real[r] * point.wqs * slope;
        }
    }
    ModuleBase::timer::end("vdw", "inverse_channels");
}
} // namespace

double rvv10_energy(
    const ModulePW::PW_Basis &pw,
    const double b,
    const double c,
    const std::vector<double> &rho,
    const std::vector<double> &sigma,
    std::vector<double> *dedn,
    std::vector<double> &dedsigma,
    double *stress)
{
    if (pw.gamma_only)
    {
        ModuleBase::WARNING_QUIT("rvv10_energy", "The rVV10 density basis must contain the full G sphere.");
    }
    if (!(b > 0.0) || !std::isfinite(b) || !(c >= 0.0) || !std::isfinite(c))
    {
        ModuleBase::WARNING_QUIT("rvv10_energy", "rVV10 requires finite b > 0 and C >= 0.");
    }
    const KernelTable &table = rvv10::kernel_table();
    const std::vector<LocalPoint> points = project_density(table, rho, sigma, b, c);
    const ModulePW::PW_Basis *half = rvv10::half_sphere(pw);
    const ModulePW::PW_Basis &basis = half ? *half : pw;
    Channels channels(basis, table.size());
    forward_channels(basis, table, points, channels);
    const bool need_stress = stress != nullptr;
    double quadratic = 0.0;
    Tensor metric{};
    convolve_channels(basis, table, need_stress, channels, quadratic, metric);

    // Formulas 1.5 and 3.1. Use the same density above the floor for the beta shift and its variation.
    const double beta = uniform_shift(b);
    double electrons = 0.0;
    for (int r = 0; r < pw.nrxx; ++r)
    {
        const bool counted = rho[r] > density_floor;
        electrons += counted ? rho[r] : 0.0;
        if (dedn)
        {
            (*dedn)[r] = counted ? beta : 0.0;
        }
        dedsigma[r] = 0.0;
    }
    inverse_channels(basis, table, points, channels, dedn, dedsigma);

    const double half_volume = 0.5 * pw.omega;
    double energy = half_volume * quadratic + beta * (pw.omega / pw.nxyz) * electrons;
#ifdef __MPI
    Parallel_Common::reduce_data(&energy, 1, pw.pool_world);
#endif
    if (stress)
    {
        for (int ab = 0; ab < 9; ++ab)
        {
            stress[ab] = half_volume * metric[ab];
        }
#ifdef __MPI
        Parallel_Common::reduce_data(stress, 9, pw.pool_world);
#endif
        // Formulas 2.6, 3.1: once for the explicit Omega in reciprocal space.
        // beta*N cancels its potential term in the caller's fixed-N XC diagonal.
        for (int a = 0; a < 3; ++a)
        {
            stress[3 * a + a] += energy;
        }
    }
    return energy;
}
} // namespace vdw

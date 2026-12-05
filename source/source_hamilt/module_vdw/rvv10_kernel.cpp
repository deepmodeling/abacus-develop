#include "rvv10_kernel.h"

#ifdef __RVV10

#include "source_base/constants.h"
#include "source_base/cubic_spline.h"
#include "source_base/math_integral.h"
#include "source_base/parallel_device.h"
#include "source_base/timer.h"
#include "source_base/tool_quit.h"
#include "source_basis/module_pw/pw_basis.h"

#include <algorithm>
#include <array>
#include <cmath>
#include <complex>
#include <cstddef>
#include <memory>
#include <mutex>
#include <numeric>
#include <vector>

namespace vdw
{
namespace
{

// Numerical choices, not published rVV10 parameters (formulas 2.3, 3.3, 4.1).
struct TableGrid
{
    int nq = 80;          // Geometric nodes: resolves the density and dilute-tail convergence fixtures.
    double qmin = 1e-4;   // bohr^-2; q=0 has no integrable zero-frequency kernel.
    double qc = 3.0;      // bohr^-2; the dilute-tail fixture reaches 1.24 before saturation.
    double rmax = 256.0;  // Radius in the scaled coordinate u = sqrt(Q) R.
    int nr = 16385;       // Odd Simpson grid; resolves the largest retained wave number.
    int nk = 321;         // More closely spaced near zero, where the transform varies fastest.
    bool natural = false; // Not-a-knot q closure avoids imposing zero curvature on the kernel.
};

using KernelSpline = ModuleBase::CubicSpline;

// Smoothly bring the omitted tails to zero, including their first derivative.
double taper_tail(double x, double start, double end)
{
    if (x <= start)
    {
        return 1.0;
    }
    if (x >= end)
    {
        return 0.0;
    }
    const double t = (end - x) / (end - start);
    return t * t * t * (10.0 + t * (-15.0 + 6.0 * t));
}

// Formulas 2.2, 3.2, 4.1: universal transform of -3/4 (1+u^2)^-3.
// Its k=0 value is the same radial integral with j0(0)=1, not zero.
std::vector<double> radial_shape(const TableGrid &grid, const std::vector<double> &z)
{
    const double du = grid.rmax / (grid.nr - 1);
    const double taper_start = 0.75 * grid.rmax;
    std::vector<double> radial(grid.nr);
    for (int ir = 0; ir < grid.nr; ++ir)
    {
        const double u = ir * du;
        const double f = 1.0 + u * u;
        const double smooth = taper_tail(u, taper_start, grid.rmax);
        radial[ir] = -3.0 * ModuleBase::PI * u * u * smooth / (f * f * f);
    }
    std::vector<double> shape(grid.nk, 0.0);
    std::vector<double> integrand(grid.nr);
    for (int iz = 0; iz < grid.nk; ++iz)
    {
        for (int ir = 0; ir < grid.nr; ++ir)
        {
            const double phase = z[iz] * ir * du;
            const double j0 = phase == 0.0 ? 1.0 : std::sin(phase) / phase;
            integrand[ir] = radial[ir] * j0;
        }
        const double integral = ModuleBase::Integral::simpson(grid.nr, integrand.data(), du);
        const double taper_start_k = 0.9 * z.back();
        const double smooth = taper_tail(z[iz], taper_start_k, z.back());
        shape[iz] = integral * smooth;
    }
    return shape;
}

// Formulas 2.2, 3.2: writing A=1+aR^2, B=1+bR^2, M=(A+B)/2,
// 1/(ABM) = integral W(Q)/(1+Q R^2)^3 dQ. Two integrations of
// d^2/dQ^2 [1/(1+Q R^2)] give the unit-area triangular weight
// W(Q)=4 min(Q-a,b-Q)/(b-a)^2 on [a,b]. This lets every pair share
// one accurate radial integral (radial_shape), even when a is close to b.
// Here a is q_low/q_high and b=1; integrate each half in log Q.
std::vector<double> mixed_shape(double a, const std::vector<double> &z, const KernelSpline &radial)
{
    const int order = 32;
    const double midpoint = 0.5 * (1.0 + a);
    const double width = 1.0 - a;
    const double ends[3] = {a, midpoint, 1.0};
    std::vector<double> shape(z.size(), 0.0);
    const int first_spline = 0;
    for (int half = 0; half < 2; ++half)
    {
        double x[order];
        double weights[order];
        const double lo = std::log(ends[half]);
        const double hi = std::log(ends[half + 1]);
        ModuleBase::Integral::Gauss_Legendre_grid_and_weight(lo, hi, order, x, weights);
        for (int ix = 0; ix < order; ++ix)
        {
            const double q = std::exp(x[ix]);
            const double inv_sqrt = 1.0 / std::sqrt(q);
            const double dist = half == 0 ? q - a : 1.0 - q;
            // dQ=Q d(log Q); Fourier scaling contributes Q^-3/2.
            const double weight = 4.0 * dist * weights[ix] * inv_sqrt / (width * width);
            for (size_t iz = 0; iz < z.size(); ++iz)
            {
                const double arg = z[iz] * inv_sqrt;
                if (arg >= z.back())
                {
                    break;
                }
                double value = 0.0;
                radial.multi_eval(1, &first_spline, arg, &value);
                shape[iz] += weight * value;
            }
        }
    }
    return shape;
}

class KernelTable
{
  public:
    // b and C select the external cache entry. The dimensionless reduced kernel
    // itself depends only on the q lattice (formulas 2.2, 3.1).
    KernelTable(double, double, const TableGrid &grid = TableGrid())
        : nodes_(grid.nq), indices_(grid.nq), length_(grid.nq), volume_(grid.nq)
    {
        const double log_range = std::log(grid.qc / grid.qmin);
        for (int i = 0; i < grid.nq; ++i)
        {
            const double log_ratio = log_range * i / (grid.nq - 1);
            nodes_[i] = grid.qmin * std::exp(log_ratio);
            indices_[i] = i;
        }
        nodes_.back() = grid.qc;
        for (int i = 0; i < grid.nq; ++i)
        {
            length_[i] = 1.0 / std::sqrt(nodes_[i]);
            volume_[i] = length_[i] / nodes_[i];
        }
        cardinal_ = std::make_shared<KernelSpline>(grid.nq, nodes_.data());
        cardinal_->reserve(grid.nq);
        std::vector<double> delta(grid.nq, 0.0);
        KernelSpline::BoundaryCondition end;
        if (grid.natural)
        {
            end = {KernelSpline::BoundaryType::second_deriv, 0.0};
        }
        for (int i = 0; i < grid.nq; ++i)
        {
            delta[i] = 1.0;
            cardinal_->add(delta.data(), end, end);
            delta[i] = 0.0;
        }
        // k/sqrt(q_high) above 40 lies in the exponential tail. A clamped
        // zero endpoint and vanishing last sample make the outside extension C1.
        const double zmax = 40.0;
        const double zscale = 0.125; // resolve the narrow peak of unlike pairs near k=0
        const double ratio_z = zmax / zscale;
        const double log_z_range = std::log1p(ratio_z);
        std::vector<double> z(grid.nk);
        for (int i = 0; i < grid.nk; ++i)
        {
            const double exponent = log_z_range * i / (grid.nk - 1);
            z[i] = zscale * std::expm1(exponent);
        }
        z.back() = zmax;
        const std::vector<double> shape = radial_shape(grid, z);
        const KernelSpline::BoundaryCondition zero_slope{KernelSpline::BoundaryType::first_deriv, 0.0};
        const KernelSpline radial(grid.nk, z.data(), shape.data(), zero_slope, zero_slope);
        transform_ = std::make_shared<KernelSpline>(grid.nk, z.data());
        transform_->reserve(grid.nq);
        transform_->add(shape.data(), zero_slope, zero_slope);
        // With geometric nodes, q_low/q_high depends only on the index gap.
        // Thus Nq splines encode the whole symmetric table (formulas 4.1).
        for (int gap = 1; gap < grid.nq; ++gap)
        {
            const double ratio = nodes_.front() / nodes_[gap];
            const std::vector<double> values = mixed_shape(ratio, z, radial);
            transform_->add(values.data(), zero_slope, zero_slope);
        }
    }
    int size() const { return static_cast<int>(nodes_.size()); }
    double cutoff() const { return nodes_.back(); }
    double node(int i) const { return nodes_[i]; }

    // Formulas 3.3-3.4: keep the nearest endpoint constant outside the
    // lattice. Its derivative (not the weight derivative) is then zero.
    void channel(
        int i,
        double q,
        double &p,
        double *dp) const
    {
        const double x = std::max(nodes_.front(), std::min(nodes_.back(), q));
        cardinal_->multi_eval(1, &i, x, &p, dp);
        if (dp && q != x)
        {
            *dp = 0.0;
        }
    }
    void basis(double q, double *p, double *dp) const
    {
        const double x = std::max(nodes_.front(), std::min(nodes_.back(), q));
        const int n = size();
        cardinal_->multi_eval(n, indices_.data(), x, p, dp);
        if (dp && q != x)
        {
            std::fill(dp, dp + n, 0.0);
        }
    }
    void phi(
        int i,
        int j,
        double k,
        double &value,
        double &slope,
        bool need_slope = true) const
    {
        const int hi = std::max(i, j);
        const int gap = std::abs(i - j);
        const double z = k * length_[hi];
        if (z >= transform_->xmax())
        {
            value = 0.0;
            slope = 0.0;
            return;
        }
        double *derivative = need_slope ? &slope : nullptr;
        transform_->multi_eval(1, &gap, z, &value, derivative);
        value *= volume_[hi];
        if (need_slope)
        {
            slope *= volume_[hi] * length_[hi];
        }
    }

  private:
    std::vector<double> nodes_;
    std::vector<int> indices_;
    std::vector<double> length_;
    std::vector<double> volume_;
    std::shared_ptr<KernelSpline> cardinal_;
    std::shared_ptr<KernelSpline> transform_;
};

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
    if (n <= 0.0)
    {
        return point; // Numerical noise in vacuum; no positive-density cutoff.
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

using Complex = std::complex<double>;
using Tensor = std::array<double, 9>;

std::shared_ptr<const KernelTable> kernel_table(const double b, const double c)
{
    static std::mutex lock;
    static std::shared_ptr<const KernelTable> saved;
    static double last_b = 0.0;
    static double last_c = 0.0;
    std::lock_guard<std::mutex> guard(lock);
    if (!saved || b != last_b || c != last_c)
    {
        ModuleBase::timer::start("vdw", "kernel_table");
        saved = std::make_shared<const KernelTable>(b, c);
        last_b = b;
        last_c = c;
        ModuleBase::timer::end("vdw", "kernel_table");
    }
    return saved;
}

// A single real channel is live during each FFT; transformed channels are
// contiguous for each G so the symmetric channel contraction can run in place.
struct Channels
{
    Channels(const ModulePW::PW_Basis &pw, const int count)
        : nq(count), spectrum(static_cast<std::size_t>(pw.npw) * count), reciprocal(std::max(1, pw.npw)),
          real(std::max(1, pw.nrxx))
    {
    }
    const int nq;
    std::vector<Complex> spectrum;
    std::vector<Complex> reciprocal;
    std::vector<double> real;
};

std::vector<LocalPoint> project_density(
    const std::vector<double> &rho,
    const std::vector<double> &sigma,
    const double b,
    const double c,
    const double cutoff)
{
    ModuleBase::timer::start("vdw", "project_density");
    const int nr = static_cast<int>(rho.size());
    std::vector<LocalPoint> points(nr);
#ifdef _OPENMP
#pragma omp parallel for schedule(static, 1024)
#endif
    for (int r = 0; r < nr; ++r)
    {
        points[r] = local_point(rho[r], sigma[r], b, c, cutoff);
    }
    ModuleBase::timer::end("vdw", "project_density");
    return points;
}

// Formulas 2.2, 3.1: the forward transform already divides by nxyz.
void forward_channels(
    const ModulePW::PW_Basis &pw,
    const KernelTable &table,
    const std::vector<LocalPoint> &points,
    Channels &channels)
{
    ModuleBase::timer::start("vdw", "forward_channels");
    for (int i = 0; i < channels.nq; ++i)
    {
#ifdef _OPENMP
#pragma omp parallel for schedule(static, 1024)
#endif
        for (int r = 0; r < pw.nrxx; ++r)
        {
            double cardinal = 0.0;
            table.channel(i, points[r].q, cardinal, nullptr);
            channels.real[r] = points[r].weight * cardinal;
        }
        pw.real2recip(channels.real.data(), channels.reciprocal.data());
#ifdef _OPENMP
#pragma omp parallel for schedule(static, 1024)
#endif
        for (int g = 0; g < pw.npw; ++g)
        {
            channels.spectrum[static_cast<std::size_t>(g) * channels.nq + i] = channels.reciprocal[g];
        }
    }
    ModuleBase::timer::end("vdw", "forward_channels");
}

// Formulas 2.5 and 3.1: the inverse transform has no additional volume or grid factor.
// The divergence is taken by the caller, not here.
void inverse_channels(
    const ModulePW::PW_Basis &pw,
    const KernelTable &table,
    const std::vector<LocalPoint> &points,
    Channels &channels,
    std::vector<double> *a,
    std::vector<double> &b)
{
    ModuleBase::timer::start("vdw", "inverse_channels");
    for (int i = 0; i < channels.nq; ++i)
    {
#ifdef _OPENMP
#pragma omp parallel for schedule(static, 1024)
#endif
        for (int g = 0; g < pw.npw; ++g)
        {
            channels.reciprocal[g] = channels.spectrum[static_cast<std::size_t>(g) * channels.nq + i];
        }
        pw.recip2real(channels.reciprocal.data(), channels.real.data());
#ifdef _OPENMP
#pragma omp parallel for schedule(static, 1024)
#endif
        for (int r = 0; r < pw.nrxx; ++r)
        {
            const LocalPoint &point = points[r];
            double value = 0.0;
            double slope = 0.0;
            table.channel(i, point.q, value, &slope);
            const double u = channels.real[r];
            if (a)
            {
                (*a)[r] += u * (point.dw * value + point.wqn * slope);
            }
            b[r] += u * point.wqs * slope;
        }
    }
    ModuleBase::timer::end("vdw", "inverse_channels");
}

struct ShellSum
{
    double quadratic = 0.0;
    Tensor metric{};
};

// Formulas 3.1, 2.6: at fixed normalized channel coefficients only |G| and
// the leading volume change.  Each G (including -G) appears once.
ShellSum apply_shell(
    const ModulePW::PW_Basis &pw,
    const KernelTable &table,
    const std::vector<int> &order,
    const int first,
    const int last,
    const bool stress,
    Channels &channels)
{
    const int nq = channels.nq;
    const double k = std::sqrt(pw.gg[order[first]] * pw.tpiba2);
    const int pairs = nq * (nq + 1) / 2;
    std::vector<double> values(pairs);
    const int slope_count = stress ? pairs : 0;
    std::vector<double> slopes(slope_count);
    int pair = 0;
    for (int i = 0; i < nq; ++i)
    {
        for (int j = i; j < nq; ++j, ++pair)
        {
            double slope = 0.0;
            table.phi(i, j, k, values[pair], slope, stress);
            if (stress)
            {
                slopes[pair] = slope;
            }
        }
    }
    std::vector<Complex> response(nq);
    ShellSum result;
    for (int p = first; p < last; ++p)
    {
        const int g = order[p];
        Complex *theta = channels.spectrum.data() + static_cast<std::size_t>(g) * nq;
        std::fill(response.begin(), response.end(), Complex{});
        double radial = 0.0;
        pair = 0;
        for (int i = 0; i < nq; ++i)
        {
            for (int j = i; j < nq; ++j, ++pair)
            {
                const double kernel = values[pair];
                response[i] += kernel * theta[j];
                if (i != j)
                {
                    response[j] += kernel * theta[i];
                }
                if (stress && k > 0.0)
                {
                    const double overlap = std::real(std::conj(theta[i]) * theta[j]);
                    radial += (i == j ? 1.0 : 2.0) * slopes[pair] * overlap;
                }
            }
        }
        for (int i = 0; i < nq; ++i)
        {
            result.quadratic += std::real(std::conj(theta[i]) * response[i]);
            theta[i] = response[i];
        }
        if (stress && k > 0.0)
        {
            const auto &gcar = pw.gcar[g];
            const double gv[3] = {gcar.x, gcar.y, gcar.z};
            const double weight = -radial * pw.tpiba2 / k;
            for (int a = 0; a < 3; ++a)
            {
                for (int b = 0; b < 3; ++b)
                {
                    result.metric[3 * a + b] += weight * gv[a] * gv[b];
                }
            }
        }
    }
    return result;
}

ShellSum convolve_channels(
    const ModulePW::PW_Basis &pw,
    const KernelTable &table,
    const bool stress,
    Channels &channels)
{
    ModuleBase::timer::start("vdw", "convolve_channels");
    std::vector<int> order(pw.npw);
    std::iota(order.begin(), order.end(), 0);
    std::sort(order.begin(), order.end(), [&pw](int a, int b) { return pw.gg[a] < pw.gg[b]; });
    std::vector<int> starts;
    for (int i = 0; i < pw.npw; ++i)
    {
        if (i == 0 || pw.gg[order[i]] != pw.gg[order[i - 1]])
        {
            starts.push_back(i);
        }
    }
    const int nshell = static_cast<int>(starts.size());
    starts.push_back(pw.npw);
    std::vector<ShellSum> sums(nshell);
#ifdef _OPENMP
#pragma omp parallel for schedule(dynamic)
#endif
    for (int j = 0; j < nshell; ++j)
    {
        sums[j] = apply_shell(pw, table, order, starts[j], starts[j + 1], stress, channels);
    }
    ShellSum total;
    for (const auto &shell : sums)
    {
        total.quadratic += shell.quadratic;
        for (int ab = 0; ab < 9; ++ab)
        {
            total.metric[ab] += shell.metric[ab];
        }
    }
    ModuleBase::timer::end("vdw", "convolve_channels");
    return total;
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
    const auto table = kernel_table(b, c);
    const double cutoff = table->cutoff();
    const auto points = project_density(rho, sigma, b, c, cutoff);
    const int nq = table->size();
    Channels channels(pw, nq);
    forward_channels(pw, *table, points, channels);
    const bool need_stress = stress != nullptr;
    const ShellSum sum = convolve_channels(pw, *table, need_stress, channels);

    // Formulas 1.5 and 3.1. Use the same positive density for the beta shift and its variation.
    const double beta = uniform_shift(b);
    double electrons = 0.0;
    for (int r = 0; r < pw.nrxx; ++r)
    {
        const bool positive = rho[r] > 0.0;
        electrons += positive ? rho[r] : 0.0;
        if (dedn)
        {
            (*dedn)[r] = positive ? beta : 0.0;
        }
        dedsigma[r] = 0.0;
    }
    inverse_channels(pw, *table, points, channels, dedn, dedsigma);

    const double half_volume = 0.5 * pw.omega;
    double energy = half_volume * sum.quadratic + beta * (pw.omega / pw.nxyz) * electrons;
#ifdef __MPI
    Parallel_Common::reduce_data(&energy, 1, pw.pool_world);
#endif
    if (stress)
    {
        for (int ab = 0; ab < 9; ++ab)
        {
            stress[ab] = half_volume * sum.metric[ab];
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
#endif // __RVV10

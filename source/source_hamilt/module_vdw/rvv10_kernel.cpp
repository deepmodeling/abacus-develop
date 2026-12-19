#include "rvv10_kernel.h"


#include "source_base/constants.h"
#include "source_base/cubic_spline.h"
#include "source_base/math_integral.h"
#include "source_base/matrix3.h"
#include "source_base/module_external/blas_connector.h"
#include "source_base/parallel_device.h"
#include "source_base/timer.h"
#include "source_base/tool_quit.h"
#include "source_base/vector3.h"
#include "source_basis/module_pw/pw_basis.h"
#include "source_basis/module_pw/pw_basis_big.h"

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

// Numerical choices (formulas 2.3, 3.3, 4.1). Only q_c has a published dimensioned value.
// Self-consistent densities put nearly all their weight at 0.007 < q < 0.15 (graphite and
// MoS2 with b = 6.3; q scales as 1/b, so b = 15.7 moves it down by 2.5). The interpolation
// error is set by the node spacing there, so the nodes are geometric with a fixed ratio on
// [qa, qb] and widen outwards, each step by a constant factor, up to qmin and q_c.
struct TableGrid
{
    double qmin = 1e-3; // bohr^-2
    double qa = 5e-3;   // bohr^-2, start of the uniform core
    double qb = 0.3;    // bohr^-2, end of the uniform core
    int ncore = 28;     // core intervals: node ratio (qb/qa)^(1/28) = 1.157
    double growth = 1.5;
    double qc = 3.0; // bohr^-2; Obata et al., J. Phys. Soc. Jpn. 84, 024715 (2015), Table I.
    int nk = 321;    // radial samples, more closely spaced near zero where the transform varies fastest
};

// Densities (bohr^-3) at or below this floor are left out of the functional. In the vacuum of a slab or a
// molecule the plane-wave density there is rounding noise, and dE/dsigma, which grows as n^(-5/4), would
// carry that noise into the potential and break the symmetry of the forces.
constexpr double density_floor = 1e-8;

// log q outwards from one end of the core, the steps growing by growth, ending exactly at the bound
std::vector<double> widen(
    const double from,
    const double bound,
    const double step,
    const double growth)
{
    std::vector<double> out;
    const double sign = bound > from ? 1.0 : -1.0;
    double x = from;
    double s = step;
    while (sign * (bound - x) > 1e-12)
    {
        s *= growth;
        x = (sign * (bound - x) < 1.5 * s) ? bound : x + sign * s;
        out.push_back(x);
    }
    return out;
}

std::vector<double> q_nodes(const TableGrid &grid)
{
    const double step = std::log(grid.qb / grid.qa) / grid.ncore;
    std::vector<double> log_q = widen(std::log(grid.qa), std::log(grid.qmin), step, grid.growth);
    std::reverse(log_q.begin(), log_q.end());
    for (int i = 0; i <= grid.ncore; ++i)
    {
        log_q.push_back(std::log(grid.qa) + i * step);
    }
    const std::vector<double> upper = widen(std::log(grid.qb), std::log(grid.qc), step, grid.growth);
    log_q.insert(log_q.end(), upper.begin(), upper.end());
    std::vector<double> nodes(log_q.size());
    std::transform(log_q.begin(), log_q.end(), nodes.begin(), [](double x) { return std::exp(x); });
    nodes.front() = std::min(grid.qmin, grid.qa);
    nodes.back() = std::max(grid.qc, grid.qb);
    return nodes;
}

using KernelSpline = ModuleBase::CubicSpline;
using Complex = std::complex<double>;
using Tensor = std::array<double, 9>;

// Formulas 2.2, 3.2, 4.1: universal transform of -3/4 (1+u^2)^-3.
// Differentiating int_0^inf u sin(a u) / (u^2 + s) du = pi/2 exp(-a sqrt(s))
// twice with respect to s gives the elementary closed form
//   int_0^inf u^2 j0(z u) (1+u^2)^-3 du = pi (1+z) exp(-z) / 16,
// so the reduced transform needs no radial quadrature at all. Its z=0 value
// is the same integral with j0(0)=1, not zero; its slope there is zero.
double radial_shape(const double z) { return -3.0 * ModuleBase::PI * ModuleBase::PI * (1.0 + z) * std::exp(-z) / 16.0; }

// Formulas 2.2, 3.2: writing A=1+aR^2, B=1+bR^2, M=(A+B)/2,
// 1/(ABM) = integral W(Q)/(1+Q R^2)^3 dQ. Two integrations of
// d^2/dQ^2 [1/(1+Q R^2)] give the unit-area triangular weight
// W(Q)=4 min(Q-a,b-Q)/(b-a)^2 on [a,b]. This lets every pair share
// one closed-form radial transform (radial_shape), even when a is close to b.
// Here a is q_low/q_high and b=1; integrate each half in log Q.
std::vector<double> mixed_shape(double a, const std::vector<double> &z)
{
    const int order = 32;
    const double midpoint = 0.5 * (1.0 + a);
    const double width = 1.0 - a;
    const double ends[3] = {a, midpoint, 1.0};
    std::vector<double> shape(z.size(), 0.0);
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
                    // exp(-40) and beyond; the consumer clamps the same way.
                    break;
                }
                shape[iz] += weight * radial_shape(arg);
            }
        }
    }
    return shape;
}

// Position of one density point on the q lattice, found once per evaluation and
// shared by every channel (formulas 3.3-3.4).
struct Cell
{
    int left = 0;       // interval [node(left), node(left + 1)]
    double t = 0.0;     // fractional position in it
    bool inside = true; // false where q was clamped to an end of the lattice
};

class KernelTable
{
  public:
    // CubicSpline has no default constructor; transform_ starts as a placeholder and is set up in the body.
    explicit KernelTable(const TableGrid &grid) : nq_(0), transform_(2, 0.0, 1.0)
    {
        ModuleBase::timer::start("vdw", "kernel_table");
        nodes_ = q_nodes(grid);
        nq_ = static_cast<int>(nodes_.size());
        length_.resize(nq_);
        volume_.resize(nq_);
        slopes_.resize(nq_ * nq_);
        z_ = radial_grid(grid.nk);
        transform_ = KernelSpline(grid.nk, z_.data());
        for (int i = 0; i < nq_; ++i)
        {
            length_[i] = 1.0 / std::sqrt(nodes_[i]);
            volume_[i] = length_[i] / nodes_[i];
        }
        // Each cardinal function P_i is the not-a-knot spline through delta_ij. A cubic
        // spline is the Hermite cubic of its knot values and knot slopes on every
        // interval, so the slopes are all that has to be stored.
        std::vector<double> delta(nq_, 0.0);
        std::vector<double> slope(nq_);
        for (int i = 0; i < nq_; ++i)
        {
            delta[i] = 1.0;
            KernelSpline::build(nq_, nodes_.data(), delta.data(), {}, {}, slope.data());
            delta[i] = 0.0;
            for (int k = 0; k < nq_; ++k)
            {
                slopes_[k * nq_ + i] = slope[k];
            }
        }
        // One curve per node pair, pair(lo, hi) = hi (hi + 1) / 2 + lo, all on the same z.
        const KernelSpline::BoundaryCondition flat{KernelSpline::BoundaryType::first_deriv, 0.0};
        transform_.reserve(nq_ * (nq_ + 1) / 2);
        std::vector<double> shape(grid.nk);
        for (int hi = 0; hi < nq_; ++hi)
        {
            for (int lo = 0; lo < hi; ++lo)
            {
                const double ratio = nodes_[lo] / nodes_[hi];
                const std::vector<double> mixed = mixed_shape(ratio, z_);
                transform_.add(mixed.data(), flat, flat);
            }
            std::transform(z_.begin(), z_.end(), shape.begin(), radial_shape);
            transform_.add(shape.data(), flat, flat);
        }
        pairs_.resize(nq_ * (nq_ + 1) / 2);
        std::iota(pairs_.begin(), pairs_.end(), 0);
        ModuleBase::timer::end("vdw", "kernel_table");
    }

    int size() const { return nq_; }
    double cutoff() const { return nodes_.back(); }

    // Formulas 3.3-3.4: outside the lattice the nearest end value is kept and
    // the cardinal slopes vanish there (the weight derivative does not).
    Cell locate(const double q) const
    {
        Cell cell;
        const double x = std::max(nodes_.front(), std::min(nodes_.back(), q));
        cell.inside = (x == q);
        const std::vector<double>::const_iterator upper = std::upper_bound(nodes_.begin(), nodes_.end(), x);
        cell.left = std::min(static_cast<int>(upper - nodes_.begin()) - 1, nq_ - 2);
        cell.left = std::max(cell.left, 0);
        cell.t = (x - nodes_[cell.left]) / (nodes_[cell.left + 1] - nodes_[cell.left]);
        return cell;
    }

    // P_i(q) and, if requested, dP_i/dq at a located point.
    double cardinal(const int i, const Cell &cell, double *dp = nullptr) const
    {
        const int k = cell.left;
        const double t = cell.t;
        const double s = 1.0 - t;
        const double h = nodes_[k + 1] - nodes_[k];
        const double sk = slopes_[k * nq_ + i];
        const double sk1 = slopes_[(k + 1) * nq_ + i];
        const double yk = (i == k) ? 1.0 : 0.0;
        const double yk1 = (i == k + 1) ? 1.0 : 0.0;
        if (dp)
        {
            *dp =
                cell.inside ? 6.0 * t * s * (yk1 - yk) / h + sk * s * (1.0 - 3.0 * t) + sk1 * t * (3.0 * t - 2.0) : 0.0;
        }
        return yk * s * s * (1.0 + 2.0 * t) + yk1 * t * t * (3.0 - 2.0 * t) + h * t * s * (sk * s - sk1 * t);
    }

    // Kernel matrix phi_ij(k) and, if slope is given, d phi_ij / dk (formulas 3.1, 4.1).
    void matrix(const double k, double *value, double *slope) const
    {
        std::vector<double> v(nq_);
        std::vector<double> dv(nq_);
        for (int hi = 0; hi < nq_; ++hi)
        {
            const double z = k * length_[hi];
            if (z >= zmax_)
            {
                std::fill(v.begin(), v.begin() + hi + 1, 0.0);
                std::fill(dv.begin(), dv.begin() + hi + 1, 0.0);
            }
            else
            {
                const int count = hi + 1;
                const int *pair = pairs_.data() + hi * count / 2;
                double *dv_out = slope ? dv.data() : nullptr;
                transform_.multi_eval(count, pair, z, v.data(), dv_out);
            }
            for (int lo = 0; lo <= hi; ++lo)
            {
                value[hi * nq_ + lo] = value[lo * nq_ + hi] = v[lo] * volume_[hi];
                if (slope)
                {
                    slope[hi * nq_ + lo] = slope[lo * nq_ + hi] = dv[lo] * volume_[hi] * length_[hi];
                }
            }
        }
    }

  private:
    // Radial samples in z = k/sqrt(q_high): denser near zero, where unlike pairs
    // peak; beyond z = 40 the transform is below exp(-40) and taken as zero.
    static constexpr double zmax_ = 40.0;
    static constexpr double zscale_ = 0.125;
    static std::vector<double> radial_grid(const int nk)
    {
        std::vector<double> z(nk);
        for (int i = 0; i < nk; ++i)
        {
            z[i] = zscale_ * std::expm1(std::log1p(zmax_ / zscale_) * i / (nk - 1));
        }
        z.back() = zmax_;
        return z;
    }
    std::vector<double> nodes_;
    int nq_;
    std::vector<double> length_; // q^-1/2
    std::vector<double> volume_; // q^-3/2
    std::vector<double> slopes_; // [k * nq + i]: dP_i/dq at node k
    std::vector<double> z_;
    KernelSpline transform_;
    std::vector<int> pairs_;
};

// The table depends on the lattice only, not on b or C; it is built once per process.
const KernelTable &kernel_table()
{
    static const KernelTable table{TableGrid()};
    return table;
}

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
            real[r] = points[r].weight * table.cardinal(i, points[r].cell);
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

struct ShellSum
{
    double quadratic = 0.0;
    Tensor metric{};
};

// Formulas 3.1, 2.6: on one shell every channel coefficient is multiplied by the same
// symmetric kernel matrix, a real product on the (Re, Im) rows of the block. The
// response replaces the coefficients in place. Sums are weighted by the multiplicity.
ShellSum apply_shell(
    const ModulePW::PW_Basis &pw,
    const KernelTable &table,
    const int shell,
    const bool stress,
    Channels &channels)
{
    const int nq = channels.nq;
    const int first = channels.shells[shell];
    const int rows = 2 * (channels.shells[shell + 1] - first);
    const int ld = 2 * channels.npw;
    const double k = std::sqrt(pw.gg[channels.order[first]] * pw.tpiba2);
    const bool radial = stress && k > 0.0;
    std::vector<double> kernel(nq * nq);
    std::vector<double> slope(radial ? nq * nq : 0);
    double *const slope_out = radial ? slope.data() : nullptr;
    table.matrix(k, kernel.data(), slope_out);
    double *block = reinterpret_cast<double *>(channels.spectrum.data()) + 2 * first;
    std::vector<double> product(static_cast<std::size_t>(rows) * nq);
    ShellSum result;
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
                    result.metric[3 * a + b] += factor * gv[a] * gv[b];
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
            result.quadratic += channels.weight[first + row / 2] * column[row] * response[row];
            column[row] = response[row];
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
    const int nshell = static_cast<int>(channels.shells.size()) - 1;
    std::vector<ShellSum> sums(std::max(nshell, 0));
#ifdef _OPENMP
#pragma omp parallel for schedule(dynamic)
#endif
    for (int s = 0; s < nshell; ++s)
    {
        sums[s] = apply_shell(pw, table, s, stress, channels);
    }
    ShellSum total;
    for (const ShellSum &shell : sums)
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

// Every channel is the transform of a real field, so half of the G sphere carries all of
// it. The half-sphere basis below is gamma-only with the FFT grid, the cutoff and the
// real-space planes of pw and keeps x >= 0 (y >= 0 without xprime), with both G and -G on
// the plane x = 0; its transforms are real-to-complex.
struct HalfSphereKey
{
    double ggecut;
    std::array<int, 11> count;
    bool operator==(const HalfSphereKey &other) const { return ggecut == other.ggecut && count == other.count; }
};

// The density grid of a run hands out whole blocks of bz planes; a plain PW_Basis hands out
// single planes, which is PW_Basis_Big with blocks of one.
std::array<int, 3> plane_blocks(const ModulePW::PW_Basis &pw)
{
    const ModulePW::PW_Basis_Big *big = dynamic_cast<const ModulePW::PW_Basis_Big *>(&pw);
    if (big == nullptr)
    {
        return {{1, 1, 1}};
    }
    return {{big->bx, big->by, big->bz}};
}

// Everything the G vectors and the planes of the half sphere depend on except the lattice, which a cell
// relaxation changes while it keeps the G vectors of the density basis (ESolver_FP::before_scf).
HalfSphereKey half_sphere_key(const ModulePW::PW_Basis &pw, const std::array<int, 3> &block)
{
    return {pw.ggecut,
        {{pw.nx, pw.ny, pw.nz, pw.poolnproc, pw.poolrank, pw.xprime ? 1 : 0, pw.distribution_type, pw.full_pw ? 1 : 0,
            block[0], block[1], block[2]}}};
}

double pool_sum(double value, const ModulePW::PW_Basis &pw)
{
#ifdef __MPI
    Parallel_Common::reduce_data(&value, 1, pw.pool_world);
#endif
    return value;
}

// Number and index moments, summed over the pool, of the G vectors of basis on the half x >= 0 (y >= 0
// without xprime) of the sphere; with half_only false, of all G vectors of basis.
std::array<double, 4> half_sphere_moments(const ModulePW::PW_Basis &basis, const bool half_only, const bool xprime)
{
    std::array<double, 4> moments = {{0.0, 0.0, 0.0, 0.0}};
    for (int ig = 0; ig < basis.npw; ++ig)
    {
        const ModuleBase::Vector3<double> &g = basis.gdirect[ig];
        const double kept = xprime ? g.x : g.y;
        if (half_only && kept < -0.5)
        {
            continue;
        }
        moments[0] += 1.0;
        moments[1] += g.x * g.x + g.y * g.y + g.z * g.z;
        moments[2] += g.x * g.y * g.z;
        moments[3] += (g.x + 2.0 * g.y + 3.0 * g.z) * (g.x + 2.0 * g.y + 3.0 * g.z);
    }
#ifdef __MPI
    Parallel_Common::reduce_data(moments.data(), 4, basis.pool_world);
#endif
    return moments;
}

// Whether the half sphere leaves every process of the pool with plane waves: pw must
// distribute sticks (not whole planes), and the pool must hold at least two kept sticks
// per process.
bool half_sphere_fits(const ModulePW::PW_Basis &pw)
{
    if (pw.full_pw || pw.distribution_type != 1)
    {
        return false;
    }
    double kept = 0.0;
    for (int is = 0; is < pw.nst; ++is)
    {
        int ix = pw.is2fftixy[is] / pw.fftny;
        int iy = pw.is2fftixy[is] % pw.fftny;
        ix -= (ix >= pw.nx / 2 + 1) ? pw.nx : 0;
        iy -= (iy >= pw.ny / 2 + 1) ? pw.ny : 0;
        kept += ((pw.xprime ? ix : iy) >= 0) ? 1.0 : 0.0;
    }
    return pool_sum(kept, pw) >= 2.0 * pw.poolnproc;
}

// Sets up half for pw; true if its real-space planes are those of pw on every process.
bool build_half_sphere(const ModulePW::PW_Basis &pw, const std::array<int, 3> &block, ModulePW::PW_Basis_Big &half)
{
    half.setbxyz(block[0], block[1], block[2]);
#ifdef __MPI
    half.initmpi(pw.poolnproc, pw.poolrank, pw.pool_world);
#endif
    half.initgrids(pw.lat0, pw.latvec, pw.nx, pw.ny, pw.nz);
    half.initparameters(true, pw.ggecut * pw.tpiba2, 1, pw.xprime);
    // PW_Basis_Sup hides the plain setuptransform() of PW_Basis; the plain one is meant here.
    ModulePW::PW_Basis &plain = half;
    plain.setuptransform();
    half.collect_local_pw();
    const bool same_planes =
        half.nrxx == pw.nrxx && half.nplane == pw.nplane && half.startz_current == pw.startz_current;
    const double differs = same_planes ? 0.0 : 1.0;
    return pool_sum(differs, pw) == 0.0;
}

// The half sphere of the last density basis and the state it was set up for. It is created with new and freed
// by release_rvv10_cache() at the end of a run: as a static object it would be destroyed after main() has
// called fftw_cleanup_threads(), and its FFTW plans with it.
struct HalfSphereCache
{
    ModulePW::PW_Basis_Big half{"cpu", "double"};
    HalfSphereKey key;
    double lat0 = 0.0;
    ModuleBase::Matrix3 latvec;
#ifdef __MPI
    MPI_Comm comm = MPI_COMM_NULL;
#endif
    bool usable = false;
};

HalfSphereCache *&half_sphere_cache()
{
    static HalfSphereCache *cache = nullptr;
    return cache;
}

// The half-sphere basis of pw; nullptr, on every process alike, where it does not fit and the full sphere of pw
// is used instead. Every decision is taken over the pool, so that all processes make the same collective calls.
const ModulePW::PW_Basis *half_sphere(const ModulePW::PW_Basis &pw)
{
    const std::array<int, 3> block = plane_blocks(pw);
    const HalfSphereKey key = half_sphere_key(pw, block);
    HalfSphereCache *&cache = half_sphere_cache();
    bool same_grid = cache != nullptr && cache->key == key;
#ifdef __MPI
    same_grid = same_grid && cache->comm == pw.pool_world;
#endif
    const bool same_lattice = same_grid && cache->lat0 == pw.lat0 && cache->latvec == pw.latvec;
    const double rebuild = pool_sum(same_grid ? 0.0 : 1.0, pw);
    const double new_lattice = pool_sum(same_lattice ? 0.0 : 1.0, pw);
    if (rebuild > 0.0)
    {
        delete cache;
        cache = new HalfSphereCache;
        cache->key = key;
#ifdef __MPI
        cache->comm = pw.pool_world;
#endif
        cache->usable = half_sphere_fits(pw) && build_half_sphere(pw, block, cache->half);
    }
    else if (new_lattice > 0.0 && cache->usable)
    {
        // as ESolver_FP::before_scf updates the density basis: new lattice, same G vectors
        ModulePW::PW_Basis &half = cache->half;
        half.initgrids(pw.lat0, pw.latvec, pw.nx, pw.ny, pw.nz);
        half.collect_local_pw();
    }
    cache->lat0 = pw.lat0;
    cache->latvec = pw.latvec;
    if (!cache->usable)
    {
        return nullptr;
    }
    // The half sphere must hold the G vectors of pw on its side, also when pw was set up for an earlier cell.
    const std::array<double, 4> expected = half_sphere_moments(pw, true, pw.xprime);
    const std::array<double, 4> held = half_sphere_moments(cache->half, false, pw.xprime);
    return (held == expected) ? &cache->half : nullptr;
}
} // namespace

void release_rvv10_cache()
{
    HalfSphereCache *&cache = half_sphere_cache();
    delete cache;
    cache = nullptr;
}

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
    const KernelTable &table = kernel_table();
    const std::vector<LocalPoint> points = project_density(table, rho, sigma, b, c);
    const ModulePW::PW_Basis *half = half_sphere(pw);
    const ModulePW::PW_Basis &basis = half ? *half : pw;
    Channels channels(basis, table.size());
    forward_channels(basis, table, points, channels);
    const bool need_stress = stress != nullptr;
    const ShellSum sum = convolve_channels(basis, table, need_stress, channels);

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

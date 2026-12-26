#include "rvv10_table.h"

#include "source_base/constants.h"
#include "source_base/module_math/math_integral.h"
#include "source_base/timer.h"

#include <cmath>
#include <numeric>

namespace vdw
{
namespace rvv10
{
namespace
{

using KernelSpline = ModuleBase::CubicSpline;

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

// Numerical choices (formulas 2.3, 3.3, 4.1). Only qc has a published dimensioned value.
// Self-consistent densities put nearly all their weight at 0.007 < q < 0.15 (graphite and
// MoS2 with b = 6.3; q scales as 1/b, so b = 15.7 moves it down by 2.5). The interpolation
// error is set by the node spacing there, so the uniform core [qa, qb] covers that range.
TableGrid production_grid()
{
    TableGrid grid;
    grid.qmin = 1e-3;
    grid.qa = 5e-3;
    grid.qb = 0.3;
    grid.ncore = 28; // node ratio (qb/qa)^(1/28) = 1.157
    grid.growth = 1.5;
    grid.qc = 3.0; // Obata et al., J. Phys. Soc. Jpn. 84, 024715 (2015), Table I
    grid.nk = 321;
    return grid;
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
} // namespace

// CubicSpline has no default constructor; transform_ starts as a placeholder and is set up in the body.
KernelTable::KernelTable(const TableGrid &grid) : nq_(0), transform_(2, 0.0, 1.0)
{
    ModuleBase::timer::start("KernelTable", "KernelTable");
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
    ModuleBase::timer::end("KernelTable", "KernelTable");
}

// Kernel matrix phi_ij(k) and, if slope is given, d phi_ij / dk (formulas 3.1, 4.1).
void KernelTable::matrix(const double k, double *value, double *slope) const
{
    std::vector<double> transform_value(nq_);
    std::vector<double> transform_slope(nq_);
    for (int hi = 0; hi < nq_; ++hi)
    {
        const double z = k * length_[hi];
        if (z >= zmax_)
        {
            std::fill(transform_value.begin(), transform_value.begin() + hi + 1, 0.0);
            std::fill(transform_slope.begin(), transform_slope.begin() + hi + 1, 0.0);
        }
        else
        {
            const int count = hi + 1;
            const int *pair = pairs_.data() + hi * count / 2;
            double *slope_out = slope ? transform_slope.data() : nullptr;
            transform_.multi_eval(count, pair, z, transform_value.data(), slope_out);
        }
        for (int lo = 0; lo <= hi; ++lo)
        {
            value[hi * nq_ + lo] = value[lo * nq_ + hi] = transform_value[lo] * volume_[hi];
            if (slope)
            {
                slope[hi * nq_ + lo] = slope[lo * nq_ + hi] = transform_slope[lo] * volume_[hi] * length_[hi];
            }
        }
    }
}

std::vector<double> KernelTable::radial_grid(const int nk)
{
    std::vector<double> z(nk);
    for (int i = 0; i < nk; ++i)
    {
        z[i] = zscale_ * std::expm1(std::log1p(zmax_ / zscale_) * i / (nk - 1));
    }
    z.back() = zmax_;
    return z;
}

const KernelTable &kernel_table()
{
    static const TableGrid grid = production_grid();
    static const KernelTable table(grid);
    return table;
}

} // namespace rvv10
} // namespace vdw

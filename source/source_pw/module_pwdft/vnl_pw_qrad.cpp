#include "vnl_pw_qrad.h"

#include "source_base/constants.h"
#include "source_base/module_math/math_integral.h"
#include "source_base/module_math/math_sphbes.h"
#include "source_base/module_math/math_ylmreal.h"
#include "source_base/tool_quit.h"

#include <algorithm>
#include <cassert>
#include <cmath>

namespace pw
{
namespace uspp
{
int radial_pair(const int first, const int second)
{
    const int row = std::max(first, second);
    const int column = std::min(first, second);
    return row * (row + 1) / 2 + column;
}

// Newton forward interpolation on four consecutive samples. The slope is
// the derivative of the very same cubic, in inverse-grid-spacing units.
RadialSample interpolate(
    const double *samples,
    const int count,
    const double spacing,
    const double momentum)
{
    const double position = momentum / spacing;
    if (!(spacing > 0.0 && position >= 0.0 && position < count - 3))
    {
        ModuleBase::WARNING_QUIT("USPP", "Augmentation momentum outside the four-point radial table.");
    }
    const int start = static_cast<int>(position);
    const double t = position - start;
    const double *const y = samples + start;
    const double first = y[1] - y[0];
    const double middle = y[2] - y[1];
    const double last = y[3] - y[2];
    const double second = (middle - first) / 2.0;
    const double third = (last - 2.0 * middle + first) / 6.0;
    const double value = y[0] + t * (first + (t - 1.0) * (second + (t - 2.0) * third));
    const double derivative = first + (2.0 * t - 1.0) * second + (3.0 * t * (t - 2.0) + 2.0) * third;
    return {value, derivative / spacing};
}

AugmentationGrid::AugmentationGrid(
    const pseudopot_cell_vnl &projectors,
    const int npw,
    const double tpiba,
    const ModuleBase::Vector3<double> *g)
    : npw(npw), tpiba(tpiba), g(g)
{
    lengths.resize(npw);
    for (int k = 0; k < npw; ++k)
    {
        lengths[k] = tpiba * g[k].norm();
    }
    const int count = projectors.qrad.getBound4();
    const double spacing = projectors.table_dq();
    if (!radial_table_covers_pool(count, spacing, lengths))
    {
        ModuleBase::WARNING_QUIT("USPP", "Radial Q table too short for the density grid. Increase cell_factor.");
    }
    const int rows = projectors.lmaxq * projectors.lmaxq;
    harmonics.create(rows, npw);
    if (npw > 0)
    {
        ModuleBase::YlmReal::Ylm_Real(rows, npw, g, harmonics);
    }
}

void AugmentationGrid::transform_pairs(
    const pseudopot_cell_vnl &projectors,
    const int type,
    const int nh,
    ModuleBase::ComplexMatrix &q) const
{
    const double *const norms = lengths.data();
    base_device::DEVICE_CPU *const cpu = nullptr;
    int pair = 0;
    for (int i = 0; i < nh; ++i)
    {
        for (int j = i; j < nh; ++j)
        {
            std::complex<double> *const row = &q(pair, 0);
            projectors.radial_fft_q(cpu, npw, i, j, type, norms, harmonics.c, row);
            ++pair;
        }
    }
}

namespace
{
// Rayleigh expansion of exp(-i q.r): the complex phase depends only on
// L mod 4. The real harmonics occupy rows [L^2, (L+1)^2).
const std::complex<double> phases[] = {{1, 0}, {0, -1}, {-1, 0}, {0, 1}};

template <typename Real, typename AngularFactor>
void sum_multipoles(
    const pseudopot_cell_vnl &pp,
    const int type,
    const int i,
    const int j,
    const int npw,
    const Real *lengths,
    const AngularFactor &factor,
    std::complex<Real> *out)
{
    if (npw == 0)
    {
        return;
    }
    const int first = pp.indv(type, i);
    const int second = pp.indv(type, j);
    const int pair = radial_pair(first, second);
    const int left = pp.nhtolm(type, i);
    const int right = pp.nhtolm(type, j);
    const int terms = pp.lpx(left, right);
    const double spacing = pp.table_dq();
    const int count = pp.qrad.getBound4();
    const std::complex<Real> zero(0, 0);
    std::fill_n(out, npw, zero);
    for (int term = 0; term < terms; ++term)
    {
        const int lm = pp.lpl(left, right, term);
        const int l = static_cast<int>(std::sqrt(lm));
        assert(l < pp.qrad.getBound2());
        const double *const samples = &pp.qrad(type, l, pair, 0);
        const std::complex<double> amplitude = phases[l % 4] * pp.ap(lm, left, right);
        const std::complex<Real> coefficient = static_cast<std::complex<Real>>(amplitude);

        // Preserve the radial shell tolerance, comparing with the first
        // radius of the shell rather than chaining adjacent differences.
        double shell = 0.0;
        RadialSample radial = {};
        for (int k = 0; k < npw; ++k)
        {
            const double distance = lengths[k] - shell;
            if (k == 0 || std::abs(distance) > 1e-6)
            {
                shell = lengths[k];
                radial = interpolate(samples, count, spacing, shell);
            }
            out[k] += coefficient * factor(lm, k, radial);
        }
    }
}

template <typename Real>
void transform(
    const pseudopot_cell_vnl &pp,
    const int type,
    const int i,
    const int j,
    const int npw,
    const Real *lengths,
    const Real *harmonics,
    const int stride,
    std::complex<Real> *out)
{
    sum_multipoles(
        pp, type, i, j, npw, lengths, [harmonics, stride](int lm, int k, const RadialSample &radial)
        { return static_cast<Real>(radial.value) * harmonics[lm * stride + k]; }, out);
}
} // namespace

void gradient(
    const pseudopot_cell_vnl &pp,
    const int type,
    const int first,
    const int second,
    const int axis,
    const int npw,
    const ModuleBase::Vector3<double> *g,
    const double *lengths,
    const double tpiba,
    const ModuleBase::matrix &harmonics,
    const ModuleBase::matrix &angular_derivative,
    std::complex<double> *out)
{
    sum_multipoles(
        pp, type, first, second, npw, lengths,
        [&](int lm, int k, const RadialSample &radial) -> double
        {
            double derivative = radial.value * angular_derivative(lm, k) / tpiba;
            if (lengths[k] > 1e-9)
            {
                const double direction = tpiba * g[k][axis] / lengths[k];
                derivative += radial.slope * harmonics(lm, k) * direction;
            }
            return derivative;
        },
        out);
}
} // namespace uspp
} // namespace pw

// The UPF multipoles already include the r^2 volume element. Tabulate
// 4 pi / Omega times their spherical Bessel transform. Select the allowed
// angular couplings once per L, outside the momentum loop.
void pseudopot_cell_vnl::compute_qrad(UnitCell &cell)
{
    const double normalization = ModuleBase::FOUR_PI / cell.omega;
    const int samples = qrad.getBound4();
    qrad.zero_out();
    for (int type = 0; type < cell.ntype; ++type)
    {
        const Atom_pseudo &pp = cell.atoms[type].ncpp;
        if (!pp.tvanp || pp.kkbeta <= 0)
        {
            continue;
        }
        const int mesh = pp.kkbeta - (pp.kkbeta + 1) % 2;
        std::vector<double> bessel(mesh);
        std::vector<double> integrand(mesh);
        const double *const radius = pp.r.data();
        const double *const weights = pp.rab.data();
        double *const jl = bessel.data();
        double *const values = integrand.data();
        for (int l = 0; l < pp.nqlc; ++l)
        {
            std::vector<int> pairs;
            for (int j = 0; j < pp.nbeta; ++j)
            {
                for (int i = 0; i <= j; ++i)
                {
                    const int sum = pp.lll[i] + pp.lll[j];
                    const int difference = pp.lll[i] - pp.lll[j];
                    if (std::abs(difference) <= l && l <= sum && (sum - l) % 2 == 0)
                    {
                        const int pair = pw::uspp::radial_pair(i, j);
                        pairs.push_back(pair);
                    }
                }
            }
            if (pairs.empty())
            {
                continue;
            }
            for (int sample = 0; sample < samples; ++sample)
            {
                const double q = sample * table_dq_;
                ModuleBase::Sphbes::sphbesj(mesh, radius, q, l, jl);
                for (const int pair : pairs)
                {
                    const double *const charge = &pp.qfuncl(l, pair, 0);
                    for (int ir = 0; ir < mesh; ++ir)
                    {
                        values[ir] = jl[ir] * charge[ir];
                    }
                    double integral = 0.0;
                    ModuleBase::Integral::Simpson_Integral(mesh, values, weights, integral);
                    qrad(type, l, pair, sample) = normalization * integral;
                }
            }
        }
    }
}

void pseudopot_cell_vnl::radial_fft_q(
    const int ng,
    const int ih,
    const int jh,
    const int itype,
    const double *qnorm,
    const ModuleBase::matrix ylm,
    std::complex<double> *qg) const
{
    pw::uspp::transform(*this, itype, ih, jh, ng, qnorm, ylm.c, ylm.nc, qg);
}

template <typename FPTYPE, typename Device>
void pseudopot_cell_vnl::radial_fft_q(
    Device *,
    const int ng,
    const int ih,
    const int jh,
    const int itype,
    const FPTYPE *qnorm,
    const FPTYPE *ylm,
    std::complex<FPTYPE> *qg) const
{
    pw::uspp::transform(*this, itype, ih, jh, ng, qnorm, ylm, ng, qg);
}

template void pseudopot_cell_vnl::radial_fft_q<float, base_device::DEVICE_CPU>(
    base_device::DEVICE_CPU *,
    int,
    int,
    int,
    int,
    const float *,
    const float *,
    std::complex<float> *) const;
template void pseudopot_cell_vnl::radial_fft_q<double, base_device::DEVICE_CPU>(
    base_device::DEVICE_CPU *,
    int,
    int,
    int,
    int,
    const double *,
    const double *,
    std::complex<double> *) const;

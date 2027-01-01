#include "vnl_pw_qrad.h"

#include "source_base/constants.h"
#include "source_base/module_math/math_integral.h"
#include "source_base/module_math/math_sphbes.h"
#include "source_base/module_math/module_ylm/ylm_batch.h"
#include "source_base/tool_quit.h"

#include <algorithm>
#include <cassert>
#include <cmath>

namespace pw
{
namespace uspp
{
int radial_pair(const int ibeta, const int jbeta)
{
    const int row = std::max(ibeta, jbeta);
    const int column = std::min(ibeta, jbeta);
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
    const double diff0 = y[1] - y[0];
    const double diff1 = y[2] - y[1];
    const double diff2 = y[3] - y[2];
    const double coeff2 = (diff1 - diff0) / 2.0;
    const double coeff3 = (diff2 - 2.0 * diff1 + diff0) / 6.0;
    const double value = y[0] + t * (diff0 + (t - 1.0) * (coeff2 + (t - 2.0) * coeff3));
    const double derivative = diff0 + (2.0 * t - 1.0) * coeff2 + (3.0 * t * (t - 2.0) + 2.0) * coeff3;
    return {value, derivative / spacing};
}

AugmentationGrid::AugmentationGrid(
    const pseudopot_cell_vnl &projectors,
    const int npw,
    const double tpiba,
    const ModuleBase::Vector3<double> *gcar)
    : npw(npw), tpiba(tpiba), gcar(gcar)
{
    qnorm.resize(npw);
    for (int ig = 0; ig < npw; ++ig)
    {
        qnorm[ig] = tpiba * gcar[ig].norm();
    }
    const int count = projectors.qrad.getBound4();
    const double spacing = projectors.table_dq();
    if (!radial_table_covers_pool(count, spacing, qnorm))
    {
        ModuleBase::WARNING_QUIT("USPP", "Radial Q table too short for the density grid. Increase cell_factor.");
    }
    const int rows = projectors.lmaxq * projectors.lmaxq;
    ylm.create(rows, npw);
    if (npw > 0)
    {
        ModuleBase::YlmReal::Ylm_Real(rows, npw, gcar, ylm);
    }
}

void AugmentationGrid::transform_pairs(
    const pseudopot_cell_vnl &projectors,
    const int itype,
    const int nh,
    ModuleBase::ComplexMatrix &qg) const
{
    const double *const qnorm_ptr = qnorm.data();
    base_device::DEVICE_CPU *const cpu = nullptr;
    int ijh = 0;
    for (int ih = 0; ih < nh; ++ih)
    {
        for (int jh = ih; jh < nh; ++jh)
        {
            std::complex<double> *const qg_ij = &qg(ijh, 0);
            projectors.radial_fft_q(cpu, npw, ih, jh, itype, qnorm_ptr, ylm.c, qg_ij);
            ++ijh;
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
    const int itype,
    const int ih,
    const int jh,
    const int npw,
    const Real *qnorm,
    const AngularFactor &factor,
    std::complex<Real> *multipole_sum)
{
    if (npw == 0)
    {
        return;
    }
    const int ibeta = pp.indv(itype, ih);
    const int jbeta = pp.indv(itype, jh);
    const int beta_pair = radial_pair(ibeta, jbeta);
    const int lm_i = pp.nhtolm(itype, ih);
    const int lm_j = pp.nhtolm(itype, jh);
    const int nlm = pp.lpx(lm_i, lm_j);
    const double spacing = pp.table_dq();
    const int count = pp.qrad.getBound4();
    const std::complex<Real> zero(0, 0);
    std::fill_n(multipole_sum, npw, zero);
    for (int term = 0; term < nlm; ++term)
    {
        const int lm = pp.lpl(lm_i, lm_j, term);
        const int l = static_cast<int>(std::sqrt(lm));
        assert(l < pp.qrad.getBound2());
        const double *const samples = &pp.qrad(itype, l, beta_pair, 0);
        const std::complex<double> amplitude = phases[l % 4] * pp.ap(lm, lm_i, lm_j);
        const std::complex<Real> coefficient = static_cast<std::complex<Real>>(amplitude);

        // Preserve the radial shell tolerance, comparing with the first
        // radius of the shell rather than chaining adjacent differences.
        double shell = 0.0;
        RadialSample radial = {};
        for (int ig = 0; ig < npw; ++ig)
        {
            const double distance = qnorm[ig] - shell;
            if (ig == 0 || std::abs(distance) > 1e-6)
            {
                shell = qnorm[ig];
                radial = interpolate(samples, count, spacing, shell);
            }
            multipole_sum[ig] += coefficient * factor(lm, ig, radial);
        }
    }
}

template <typename Real>
void assemble_qg(
    const pseudopot_cell_vnl &pp,
    const int itype,
    const int ih,
    const int jh,
    const int npw,
    const Real *qnorm,
    const Real *ylm,
    const int stride,
    std::complex<Real> *qg)
{
    sum_multipoles(
        pp, itype, ih, jh, npw, qnorm, [ylm, stride](int lm, int ig, const RadialSample &radial)
        { return static_cast<Real>(radial.value) * ylm[lm * stride + ig]; }, qg);
}
} // namespace

void grad_qg(
    const pseudopot_cell_vnl &pp,
    const int itype,
    const int ih,
    const int jh,
    const int axis,
    const int npw,
    const ModuleBase::Vector3<double> *gcar,
    const double *qnorm,
    const double tpiba,
    const ModuleBase::matrix &ylm,
    const ModuleBase::matrix &dylm,
    std::complex<double> *dqg)
{
    sum_multipoles(
        pp, itype, ih, jh, npw, qnorm,
        [&](int lm, int ig, const RadialSample &radial) -> double
        {
            double derivative = radial.value * dylm(lm, ig) / tpiba;
            if (qnorm[ig] > 1e-9)
            {
                const double direction = tpiba * gcar[ig][axis] / qnorm[ig];
                derivative += radial.slope * ylm(lm, ig) * direction;
            }
            return derivative;
        },
        dqg);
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
    for (int itype = 0; itype < cell.ntype; ++itype)
    {
        const Atom_pseudo &pp = cell.atoms[itype].ncpp;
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
            std::vector<int> beta_pairs;
            for (int jbeta = 0; jbeta < pp.nbeta; ++jbeta)
            {
                for (int ibeta = 0; ibeta <= jbeta; ++ibeta)
                {
                    const int sum = pp.lll[ibeta] + pp.lll[jbeta];
                    const int difference = pp.lll[ibeta] - pp.lll[jbeta];
                    if (std::abs(difference) <= l && l <= sum && (sum - l) % 2 == 0)
                    {
                        const int beta_pair = pw::uspp::radial_pair(ibeta, jbeta);
                        beta_pairs.push_back(beta_pair);
                    }
                }
            }
            if (beta_pairs.empty())
            {
                continue;
            }
            for (int sample = 0; sample < samples; ++sample)
            {
                const double q = sample * table_dq_;
                ModuleBase::Sphbes::sphbesj(mesh, radius, q, l, jl);
                for (const int beta_pair : beta_pairs)
                {
                    const double *const charge = &pp.qfuncl(l, beta_pair, 0);
                    for (int ir = 0; ir < mesh; ++ir)
                    {
                        values[ir] = jl[ir] * charge[ir];
                    }
                    double integral = 0.0;
                    ModuleBase::Integral::Simpson_Integral(mesh, values, weights, integral);
                    qrad(itype, l, beta_pair, sample) = normalization * integral;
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
    pw::uspp::assemble_qg(*this, itype, ih, jh, ng, qnorm, ylm.c, ylm.nc, qg);
}

template <typename FPTYPE, typename Device>
void pseudopot_cell_vnl::radial_fft_q(
    Device *ctx,
    const int ng,
    const int ih,
    const int jh,
    const int itype,
    const FPTYPE *qnorm,
    const FPTYPE *ylm,
    std::complex<FPTYPE> *qg) const
{
    static_cast<void>(ctx);
    pw::uspp::assemble_qg(*this, itype, ih, jh, ng, qnorm, ylm, ng, qg);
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

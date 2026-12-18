// NC s/p/d/f projectors and derivatives in one radial/angular convention.
#include "dfpt_pert.h"
#include "source_base/constants.h"
#include "source_base/math_integral.h"
#include "source_base/math_sphbes.h"
#include "source_base/timer.h"
#include "source_base/tool_quit.h"
#include "source_base/tool_title.h"
#include "source_base/ylm.h"
#include "source_cell/atom_pseudo.h"
#include <cmath>
#include <complex>
#include <vector>

namespace ModuleDFPT
{
namespace
{
struct RadialProjector
{
    double value = 0.0;
    double derivative = 0.0;
    double regular = 0.0;       // v_l(p)/p^l, including the Fourier prefactor
    double regular_slope = 0.0; // (d/dp [v_l(p)/p^l])/p
    bool near_zero = false;
};

void check_l(int l)
{
    if (l < 0 || l > 3)
    {
        ModuleBase::WARNING_QUIT("DFPT_Pert", "DFPT NC projectors support s/p/d/f (l<=3) only.");
    }
}

RadialProjector radial_projector(
    const pseudo &pp,
    int ib,
    double p,
    double sqrt_volume,
    bool derivative)
{
    const int l = pp.lll[ib];
    check_l(l);
    int mesh = pp.kkbeta;
    if (mesh > 0 && mesh % 2 == 0)
    {
        --mesh;
    }
    if (mesh < 1 || p < 0.0 || !std::isfinite(p))
    {
        ModuleBase::WARNING_QUIT("DFPT_Pert", "invalid NC projector radial mesh or momentum");
    }
    RadialProjector result;
    std::vector<double> integrand(mesh), slope(mesh);
    // Retain the regular j_l(x)/x^l series through x^6. Even for l=0,
    // the first omitted term at x=0.05 is below 1.1e-16.
    result.near_zero = p * pp.r[mesh - 1] < 0.05;
    if (result.near_zero)
    {
        double factorial = 1.0;
        for (int n = 1; n <= 2 * l + 1; n += 2)
        {
            factorial *= n;
        }
        const double a = 2 * l + 3, b = a + 2, c = b + 2;
        for (int ir = 0; ir < mesh; ++ir)
        {
            const double r = pp.r[ir];
            const double x2 = p * p * r * r;
            const double weight = pp.betar(ib, ir) * std::pow(r, l + 1) / factorial;
            integrand[ir] = weight * (1.0 - x2 / (2 * a) + x2 * x2 / (8 * a * b) - x2 * x2 * x2 / (48 * a * b * c));
            slope[ir] = weight * r * r * (-1.0 / a + x2 / (2 * a * b) - x2 * x2 / (8 * a * b * c));
        }
        ModuleBase::Integral::Simpson_Integral(mesh, integrand.data(), pp.rab.data(), result.regular);
        ModuleBase::Integral::Simpson_Integral(mesh, slope.data(), pp.rab.data(), result.regular_slope);
        result.regular = result.regular * ModuleBase::FOUR_PI / sqrt_volume;
        result.regular_slope = result.regular_slope * ModuleBase::FOUR_PI / sqrt_volume;
        result.value = result.regular * std::pow(p, l);
        result.derivative = result.regular_slope * std::pow(p, l + 1);
        if (l > 0)
        {
            result.derivative += l * result.regular * std::pow(p, l - 1);
        }
        return result;
    }
    std::vector<double> jl(mesh);
    ModuleBase::Sphbes::sphbesj(mesh, pp.r.data(), p, l, jl.data());
    for (int ir = 0; ir < mesh; ++ir)
    {
        const double r = pp.r[ir];
        integrand[ir] = pp.betar(ib, ir) * jl[ir] * r;
        if (derivative)
        {
            slope[ir] = pp.betar(ib, ir) * r * r * ModuleBase::Sphbes::dsphbesj(l, p * r);
        }
    }
    ModuleBase::Integral::Simpson_Integral(mesh, integrand.data(), pp.rab.data(), result.value);
    result.value = result.value * ModuleBase::FOUR_PI / sqrt_volume;
    if (derivative)
    {
        ModuleBase::Integral::Simpson_Integral(mesh, slope.data(), pp.rab.data(), result.derivative);
        result.derivative = result.derivative * ModuleBase::FOUR_PI / sqrt_volume;
    }
    return result;
}

std::complex<double> atom_phase(const ModuleBase::Vector3<double> &g, const ModuleBase::Vector3<double> &tau)
{
    const double arg = -ModuleBase::TWO_PI * (g * tau);
    return {std::cos(arg), std::sin(arg)};
}

void angular(
    int l,
    const ModuleBase::Vector3<double> &g,
    bool solid,
    double *values,
    double *gradient)
{
    ModuleBase::Ylm::grad_rl_sph_harm(l, g.x, g.y, g.z, values, gradient);
    // The low-order closed forms use the same channel ordering as the
    // solid-harmonic gradients and the f-channel values.
    const double pi = ModuleBase::PI;
    values[0] = .5 * std::sqrt(1.0 / pi);
    if (l == 1)
    {
        const double c = .5 * std::sqrt(3.0 / pi);
        values[1] = c * g.z;
        values[2] = -c * g.x;
        values[3] = -c * g.y;
    }
    else if (l == 2)
    {
        const double c = .5 * std::sqrt(15.0 / pi);
        values[4] = .25 * std::sqrt(5.0 / pi) * (3.0 * g.z * g.z - (solid ? g * g : 1.0));
        values[5] = -c * g.z * g.x;
        values[6] = -c * g.z * g.y;
        values[7] = .25 * std::sqrt(15.0 / pi) * (g.x * g.x - g.y * g.y);
        values[8] = c * g.x * g.y;
    }
}
} // namespace

double DFPT_Pert::radial_vq(int it, int ib, double g) const
{
    ModuleBase::TITLE("DFPT_Pert", "radial_vq");
    ModuleBase::timer::start("DFPT_Pert", "radial_vq");
    const RadialProjector result = radial_projector(ucell_->atoms[it].ncpp, ib, g, std::sqrt(ucell_->omega), false);
    ModuleBase::timer::end("DFPT_Pert", "radial_vq");
    return result.value;
}

void DFPT_Pert::build_vkb(
    int it,
    int ia,
    const std::vector<ModuleBase::Vector3<double>> &gk,
    std::vector<std::vector<std::complex<double>>> &vkb) const
{
    ModuleBase::TITLE("DFPT_Pert", "build_vkb");
    ModuleBase::timer::start("DFPT_Pert", "build_vkb");
    const pseudo &pp = ucell_->atoms[it].ncpp;
    const ModuleBase::Vector3<double> &tau = ucell_->atoms[it].tau[ia];
    vkb.assign(pp.nh, std::vector<std::complex<double>>(gk.size(), 0.0));
    const double normalization = std::sqrt(ucell_->omega);
    int offset = 0;
    for (int ib = 0; ib < pp.nbeta; ++ib)
    {
        const int l = pp.lll[ib];
        check_l(l);
        const std::complex<double> prefactor = std::pow(std::complex<double>(0.0, -1.0), l);
        for (int ig = 0; ig < static_cast<int>(gk.size()); ++ig)
        {
            const ModuleBase::Vector3<double> &g = gk[ig];
            const RadialProjector radial = radial_projector(pp, ib, g.norm() * ucell_->tpiba, normalization, false);
            const double norm = g.norm();
            const ModuleBase::Vector3<double> vector =
                radial.near_zero ? g * ucell_->tpiba : ModuleBase::Vector3<double>(g.x / norm, g.y / norm, g.z / norm);
            double harmonics[16], gradient[48];
            angular(l, vector, radial.near_zero, harmonics, gradient);
            const std::complex<double> phase = atom_phase(g, tau);
            for (int m = 0; m < 2 * l + 1; ++m)
            {
                vkb[offset + m][ig] =
                    prefactor * harmonics[l * l + m] * (radial.near_zero ? radial.regular : radial.value) * phase;
            }
        }
        offset += 2 * l + 1;
    }
    ModuleBase::timer::end("DFPT_Pert", "build_vkb");
}

void DFPT_Pert::build_vkb_dk(
    int it,
    int ia,
    int dir,
    const std::vector<ModuleBase::Vector3<double>> &gk,
    std::vector<std::vector<std::complex<double>>> &vkb,
    std::vector<std::vector<std::complex<double>>> &dvkb) const
{
    ModuleBase::TITLE("DFPT_Pert", "build_vkb_dk");
    ModuleBase::timer::start("DFPT_Pert", "build_vkb_dk");
    const pseudo &pp = ucell_->atoms[it].ncpp;
    if (dir < 0 || dir > 2 || static_cast<int>(vkb.size()) != pp.nh)
    {
        ModuleBase::WARNING_QUIT("DFPT_Pert::build_vkb_dk", "invalid direction or projector dimensions");
    }
    for (const std::vector<std::complex<double>> &row : vkb)
    {
        if (row.size() != gk.size())
        {
            ModuleBase::WARNING_QUIT("DFPT_Pert::build_vkb_dk", "vkb must be built on the same gk list first");
        }
    }
    dvkb.assign(pp.nh, std::vector<std::complex<double>>(gk.size(), 0.0));
    const ModuleBase::Vector3<double> &tau = ucell_->atoms[it].tau[ia];
    const double normalization = std::sqrt(ucell_->omega);
    int offset = 0;
    for (int ib = 0; ib < pp.nbeta; ++ib)
    {
        const int l = pp.lll[ib];
        check_l(l);
        const std::complex<double> prefactor = std::pow(std::complex<double>(0.0, -1.0), l);
        for (int ig = 0; ig < static_cast<int>(gk.size()); ++ig)
        {
            const ModuleBase::Vector3<double> &g = gk[ig];
            const double gnorm = g.norm();
            const RadialProjector radial = radial_projector(pp, ib, gnorm * ucell_->tpiba, normalization, true);
            const ModuleBase::Vector3<double> vector =
                radial.near_zero ? g * ucell_->tpiba
                                 : ModuleBase::Vector3<double>(g.x / gnorm, g.y / gnorm, g.z / gnorm);
            double harmonics[16], gradient[48];
            angular(l, vector, radial.near_zero, harmonics, gradient);
            const std::complex<double> factor = prefactor * atom_phase(g, tau);
            for (int m = 0; m < 2 * l + 1; ++m)
            {
                const int lm = l * l + m;
                const double y = harmonics[lm];
                const double derivative = radial.near_zero
                                              ? ucell_->tpiba * (radial.regular * gradient[3 * lm + dir] +
                                                                    radial.regular_slope * vector[dir] * y)
                                              : radial.value * (gradient[3 * lm + dir] - l * y * vector[dir]) / gnorm +
                                                    radial.derivative * ucell_->tpiba * vector[dir] * y;
                dvkb[offset + m][ig] = factor * derivative -
                                       std::complex<double>(0.0, ModuleBase::TWO_PI * tau[dir]) * vkb[offset + m][ig];
            }
        }
        offset += 2 * l + 1;
    }
    ModuleBase::timer::end("DFPT_Pert", "build_vkb_dk");
}
} // namespace ModuleDFPT

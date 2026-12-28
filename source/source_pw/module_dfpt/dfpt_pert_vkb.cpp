// NC s/p/d/f projectors and derivatives in one radial/angular convention.
#include "dfpt_pert.h"
#include "source_base/constants.h"
#include "source_base/module_math/math_integral.h"
#include "source_base/module_math/math_sphbes.h"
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
constexpr int max_l = 3;
constexpr int n_ylm = (max_l + 1) * (max_l + 1);
constexpr int n_cart = 3;

struct RadialProjector
{
    double vl = 0.0;
    double dvl_dp = 0.0;
    double scaled_vl = 0.0;    // v_l(p)/p^l, including the Fourier prefactor
    double scaled_slope = 0.0; // (d/dp [v_l(p)/p^l])/p
    bool near_zero = false;
};

void check_l(int l)
{
    const bool supported_l = l >= 0 && l <= max_l;
    if (!supported_l)
    {
        ModuleBase::WARNING_QUIT("DFPT_Pert", "DFPT NC projectors support s/p/d/f (l<=3) only.");
    }
}

double radial_integral(const pseudo &pp, const std::vector<double> &integrand, double sqrt_volume)
{
    const int mesh = static_cast<int>(integrand.size());
    const double *beta_kernel = integrand.data();
    const double *rab = pp.rab.data();
    double integral = 0.0;
    ModuleBase::Integral::Simpson_Integral(mesh, beta_kernel, rab, integral);
    return integral * ModuleBase::FOUR_PI / sqrt_volume;
}

// p is the physical wave number |k+G| in bohr^-1.
RadialProjector radial_vkb(
    const pseudo &pp,
    int ib,
    double p,
    double sqrt_volume,
    bool need_dvkb)
{
    const int l = pp.lll[ib];
    check_l(l);
    int mesh = pp.kkbeta;
    const bool valid_p = std::isfinite(p) && p >= 0.0;
    if (mesh < 1 || !valid_p)
    {
        ModuleBase::WARNING_QUIT("DFPT_Pert", "invalid NC projector radial mesh or momentum");
    }
    if (mesh % 2 == 0)
    {
        --mesh;
    }
    RadialProjector radial;
    std::vector<double> beta_jl(mesh);
    std::vector<double> beta_djl(mesh);
    // Retain the regular j_l(x)/x^l series through x^6. Even for l=0,
    // the first omitted term at x=0.05 is below 1.1e-16.
    constexpr double series_max_pr = 0.05;
    radial.near_zero = p * pp.r[mesh - 1] < series_max_pr;
    if (radial.near_zero)
    {
        double odd_factorial = 1.0;
        for (int n = 1; n <= 2 * l + 1; n += 2)
        {
            odd_factorial *= n;
        }
        const int l_plus_one = l + 1;
        const double two_l_plus_3 = 2 * l + 3;
        const double two_l_plus_5 = 2 * l + 5;
        const double two_l_plus_7 = 2 * l + 7;
        for (int ir = 0; ir < mesh; ++ir)
        {
            const double r = pp.r[ir];
            const double x2 = p * p * r * r;
            const double x4 = x2 * x2;
            const double x6 = x4 * x2;
            const double weight = pp.betar(ib, ir) * std::pow(r, l_plus_one) / odd_factorial;
            beta_jl[ir] = weight * (1.0 - x2 / (2 * two_l_plus_3) + x4 / (8 * two_l_plus_3 * two_l_plus_5) -
                                       x6 / (48 * two_l_plus_3 * two_l_plus_5 * two_l_plus_7));
            beta_djl[ir] = weight * r * r *
                           (-1.0 / two_l_plus_3 + x2 / (2 * two_l_plus_3 * two_l_plus_5) -
                               x4 / (8 * two_l_plus_3 * two_l_plus_5 * two_l_plus_7));
        }
        radial.scaled_vl = radial_integral(pp, beta_jl, sqrt_volume);
        radial.scaled_slope = radial_integral(pp, beta_djl, sqrt_volume);
        radial.vl = radial.scaled_vl * std::pow(p, l);
        radial.dvl_dp = radial.scaled_slope * std::pow(p, l_plus_one);
        if (l > 0)
        {
            const int l_minus_one = l - 1;
            radial.dvl_dp += l * radial.scaled_vl * std::pow(p, l_minus_one);
        }
        return radial;
    }
    std::vector<double> jl(mesh);
    const double *r_grid = pp.r.data();
    double *jl_grid = jl.data();
    ModuleBase::Sphbes::sphbesj(mesh, r_grid, p, l, jl_grid);
    for (int ir = 0; ir < mesh; ++ir)
    {
        const double r = pp.r[ir];
        beta_jl[ir] = pp.betar(ib, ir) * jl[ir] * r;
        if (need_dvkb)
        {
            const double pr = p * r;
            beta_djl[ir] = pp.betar(ib, ir) * r * r * ModuleBase::Sphbes::dsphbesj(l, pr);
        }
    }
    radial.vl = radial_integral(pp, beta_jl, sqrt_volume);
    if (need_dvkb)
    {
        radial.dvl_dp = radial_integral(pp, beta_djl, sqrt_volume);
    }
    return radial;
}

std::complex<double> atom_phase(const ModuleBase::Vector3<double> &g, const ModuleBase::Vector3<double> &tau)
{
    const double angle = -ModuleBase::TWO_PI * (g * tau);
    const double phase_re = std::cos(angle);
    const double phase_im = std::sin(angle);
    return {phase_re, phase_im};
}

// Evaluate solid harmonics on the physical momentum near zero, otherwise on its unit vector.
void projector_ylm(
    int l,
    const ModuleBase::Vector3<double> &g,
    bool solid,
    double *ylm,
    double *grad_ylm)
{
    ModuleBase::Ylm::grad_rl_sph_harm(l, g.x, g.y, g.z, ylm, grad_ylm);
    // The low-order closed forms use the same channel ordering as the
    // solid-harmonic gradients and the f-channel values.
    ylm[0] = ModuleBase::SQRT_INVERSE_FOUR_PI;
    if (l == 1)
    {
        const double three_over_pi = 3.0 / ModuleBase::PI;
        const double p_norm = .5 * std::sqrt(three_over_pi);
        ylm[1] = p_norm * g.z;
        ylm[2] = -p_norm * g.x;
        ylm[3] = -p_norm * g.y;
    }
    else if (l == 2)
    {
        const double five_over_pi = 5.0 / ModuleBase::PI;
        const double fifteen_over_pi = 15.0 / ModuleBase::PI;
        const double d_norm = .5 * std::sqrt(fifteen_over_pi);
        const double g2 = solid ? g * g : 1.0;
        ylm[4] = .25 * std::sqrt(five_over_pi) * (3.0 * g.z * g.z - g2);
        ylm[5] = -d_norm * g.z * g.x;
        ylm[6] = -d_norm * g.z * g.y;
        ylm[7] = .5 * d_norm * (g.x * g.x - g.y * g.y);
        ylm[8] = d_norm * g.x * g.y;
    }
}
} // namespace

double DFPT_Pert::radial_vq(int it, int ib, double g) const
{
    ModuleBase::TITLE("DFPT_Pert", "radial_vq");
    ModuleBase::timer::start("DFPT_Pert", "radial_vq");
    const double sqrt_volume = std::sqrt(ucell_->omega);
    constexpr bool need_dvkb = false;
    const RadialProjector radial = radial_vkb(ucell_->atoms[it].ncpp, ib, g, sqrt_volume, need_dvkb);
    ModuleBase::timer::end("DFPT_Pert", "radial_vq");
    return radial.vl;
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
    const size_t npw = gk.size();
    const std::vector<std::complex<double>> zero_channel(npw);
    vkb.assign(pp.nh, zero_channel);
    const double sqrt_volume = std::sqrt(ucell_->omega);
    constexpr bool need_dvkb = false;
    int offset = 0;
    for (int ib = 0; ib < pp.nbeta; ++ib)
    {
        const int l = pp.lll[ib];
        check_l(l);
        const std::complex<double> phase_l = std::pow(ModuleBase::NEG_IMAG_UNIT, l);
        for (size_t ig = 0; ig < npw; ++ig)
        {
            const ModuleBase::Vector3<double> &g = gk[ig];
            const double gnorm = g.norm();
            const double p = gnorm * ucell_->tpiba;
            const RadialProjector radial = radial_vkb(pp, ib, p, sqrt_volume, need_dvkb);
            const ModuleBase::Vector3<double> ylm_arg = radial.near_zero ? g * ucell_->tpiba : g / gnorm;
            double ylm[n_ylm];
            double grad_ylm[n_cart * n_ylm];
            projector_ylm(l, ylm_arg, radial.near_zero, ylm, grad_ylm);
            const std::complex<double> phase = atom_phase(g, tau);
            const double radial_part = radial.near_zero ? radial.scaled_vl : radial.vl;
            for (int m = 0; m < 2 * l + 1; ++m)
            {
                vkb[offset + m][ig] = phase_l * ylm[l * l + m] * radial_part * phase;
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
    const bool valid_dir = dir >= 0 && dir < n_cart;
    const int nproj = static_cast<int>(vkb.size());
    if (!valid_dir || nproj != pp.nh)
    {
        ModuleBase::WARNING_QUIT("DFPT_Pert::build_vkb_dk", "invalid direction or projector dimensions");
    }
    const size_t npw = gk.size();
    for (const std::vector<std::complex<double>> &channel : vkb)
    {
        if (channel.size() != npw)
        {
            ModuleBase::WARNING_QUIT("DFPT_Pert::build_vkb_dk", "vkb must be built on the same gk list first");
        }
    }
    const std::vector<std::complex<double>> zero_channel(npw);
    dvkb.assign(pp.nh, zero_channel);
    const ModuleBase::Vector3<double> &tau = ucell_->atoms[it].tau[ia];
    const double phase_slope = ModuleBase::TWO_PI * tau[dir];
    const std::complex<double> i_phase_slope(0.0, phase_slope);
    const double sqrt_volume = std::sqrt(ucell_->omega);
    constexpr bool need_dvkb = true;
    int offset = 0;
    for (int ib = 0; ib < pp.nbeta; ++ib)
    {
        const int l = pp.lll[ib];
        check_l(l);
        const std::complex<double> phase_l = std::pow(ModuleBase::NEG_IMAG_UNIT, l);
        for (size_t ig = 0; ig < npw; ++ig)
        {
            const ModuleBase::Vector3<double> &g = gk[ig];
            const double gnorm = g.norm();
            const double p = gnorm * ucell_->tpiba;
            const RadialProjector radial = radial_vkb(pp, ib, p, sqrt_volume, need_dvkb);
            const ModuleBase::Vector3<double> ylm_arg = radial.near_zero ? g * ucell_->tpiba : g / gnorm;
            double ylm[n_ylm];
            double grad_ylm[n_cart * n_ylm];
            projector_ylm(l, ylm_arg, radial.near_zero, ylm, grad_ylm);
            const std::complex<double> phase = phase_l * atom_phase(g, tau);
            for (int m = 0; m < 2 * l + 1; ++m)
            {
                const int lm = l * l + m;
                const double dylm = grad_ylm[n_cart * lm + dir];
                const double radial_ang_dk =
                    radial.near_zero
                        ? ucell_->tpiba * (radial.scaled_vl * dylm + radial.scaled_slope * ylm_arg[dir] * ylm[lm])
                        : radial.vl * (dylm - l * ylm[lm] * ylm_arg[dir]) / gnorm +
                              radial.dvl_dp * ucell_->tpiba * ylm_arg[dir] * ylm[lm];
                dvkb[offset + m][ig] = phase * radial_ang_dk - i_phase_slope * vkb[offset + m][ig];
            }
        }
        offset += 2 * l + 1;
    }
    ModuleBase::timer::end("DFPT_Pert", "build_vkb_dk");
}
} // namespace ModuleDFPT

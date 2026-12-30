//=======================
// AUTHOR : jiyy
// DATE : 2024-02-27
//=======================

#include "gaussian_abfs.h"

#include "gaussian_abfs_2d_integrals.h"

#include "lri_cv_tools.h"
#include "source_base/constants.h"
#include "source_base/timer.h"
#include "source_base/tool_quit.h"
#include "source_base/tool_title.h"
#include "source_io/module_parameter/parameter.h"

#include <algorithm>
#include <cmath>
#include <complex>
#include <cstddef>
#include <vector>

namespace
{
constexpr double gamma_q_norm_tolerance_2d = 1e-10;
}

RI::Tensor<std::complex<double>> Gaussian_Abfs::get_Vq_2d(const int& lp_max,
                                                          const int& lq_max,
                                                          const size_t& ik,
                                                          const double& chi2d,
                                                          const ModuleBase::Vector3<double>& tau,
                                                          const ModuleBase::realArray& gaunt)
{
    ModuleBase::TITLE("Gaussian_Abfs", "get_Vq_2d");
    ModuleBase::timer::start("Gaussian_Abfs", "get_Vq_2d");

    RI::Tensor<std::complex<double>> res = this->DPcal_Vq_2d(lp_max, lq_max, ik, chi2d, tau, gaunt);

    ModuleBase::timer::end("Gaussian_Abfs", "get_Vq_2d");
    return res;
}

RI::Tensor<std::complex<double>> Gaussian_Abfs::DPcal_Vq_2d(const int& lp_max,
                                                            const int& lq_max,
                                                            const size_t& ik,
                                                            const double& chi2d,
                                                            const ModuleBase::Vector3<double>& tau,
                                                            const ModuleBase::realArray& gaunt)
{
    const int Lmax = lp_max + lq_max;
    const size_t vq_ndim0 = (lp_max + 1) * (lp_max + 1);
    const size_t vq_ndim1 = (lq_max + 1) * (lq_max + 1);
    RI::Tensor<std::complex<double>> Vq;
    LRI_CV_Tools::init_elem(Vq, vq_ndim0, vq_ndim1);

    const int n_add_ksq = std::min(lp_max, lq_max);
    std::vector<std::vector<std::complex<double>>> lattice_sum(n_add_ksq + 1);
    const double exponent = 1.0 / this->lambda;
    const ModuleBase::Vector3<double> qvec = this->kvec_c[ik];

    for (int i_add_ksq = 0; i_add_ksq != n_add_ksq + 1; ++i_add_ksq)
    {
        const double power = -2.0 + 2 * i_add_ksq;
        const int this_Lmax = Lmax - 2 * i_add_ksq;
        const bool exclude_Gamma = (qvec.norm() < gamma_q_norm_tolerance_2d && i_add_ksq == 0);
        lattice_sum[i_add_ksq]
            = this->get_lattice_sum_2d(this->tpiba, ik, power, exponent, exclude_Gamma, this_Lmax, tau);
    }

    /* The term L = 0 of the divergent sum at the Gamma point is replaced by
       the correction chi2d of the singularity and by the regular part C_reg
       of the integral over the Brillouin zone. The latter removes the
       dependence on the width of the Gaussian. */
    if (qvec.norm() < gamma_q_norm_tolerance_2d)
    {
        const double tau_z_cart = tau.z * this->lat0;
        const double regular = this->C_reg_2d(tau_z_cart, exponent);
        const std::complex<double> val = ModuleBase::PI * chi2d + regular;
        const std::complex<double> frac = 1.0 / std::sqrt(ModuleBase::FOUR_PI);
        LRI_CV_Tools::add_elem(lattice_sum[0][0], val, frac * this->lz_bohr / ModuleBase::TWO_PI);
    }

    for (int lp = 0; lp != lp_max + 1; ++lp)
    {
        const double norm_1 = double_factorial(2 * lp - 1) * std::sqrt(ModuleBase::PI * 0.5);
        for (int lq = 0; lq != lq_max + 1; ++lq)
        {
            const double norm_2 = double_factorial(2 * lq - 1) * std::sqrt(ModuleBase::PI * 0.5);
            const std::complex<double> phase = std::pow(ModuleBase::IMAG_UNIT, lp - lq);
            const std::complex<double> cfac
                = ModuleBase::FOUR_PI * phase * std::pow(ModuleBase::TWO_PI, 3) / (norm_1 * norm_2)
                  / this->omega;
            for (int L = std::abs(lp - lq); L <= lp + lq; L += 2) // if lp+lq-L == odd, then Gaunt_Coefficients = 0
            {
                const int i_add_ksq = (lp + lq - L) / 2;
                for (int mp = 0; mp != 2 * lp + 1; ++mp)
                {
                    const int lmp = lp * lp + mp;
                    for (int mq = 0; mq != 2 * lq + 1; ++mq)
                    {
                        const int lmq = lq * lq + mq;
                        for (int m = 0; m != 2 * L + 1; ++m)
                        {
                            const int lm = L * L + m;
                            const double triple_Y = gaunt(lmp, lmq, lm);
                            const std::complex<double> fac = triple_Y * cfac;
                            LRI_CV_Tools::add_elem(Vq, lmp, lmq, lattice_sum[i_add_ksq][lm], fac);
                        }
                    }
                }
            }
        }
    }

    return Vq;
}

std::vector<std::complex<double>> Gaussian_Abfs::get_lattice_sum_2d(const double& tpiba,
                                                                    const size_t& ik,
                                                                    const double& power,
                                                                    const double& exponent,
                                                                    const bool& exclude_Gamma,
                                                                    const int& lmax,
                                                                    const ModuleBase::Vector3<double>& tau)
{
    if (power < 0.0 && !exclude_Gamma && this->kvec_c[ik].norm() < gamma_q_norm_tolerance_2d)
    {
        ModuleBase::WARNING_QUIT("Gaussian_Abfs::get_lattice_sum_2d",
                                 "The Gamma point of a slab needs the correction of the singularity.");
    }

    const int total_lm = (lmax + 1) * (lmax + 1);
    const std::vector<std::complex<double>> zero(total_lm, std::complex<double>{});
    std::vector<std::complex<double>> result = zero;
    const int n_super0 = this->n_supercells_2d[ik][0];
    const int n_super1 = this->n_supercells_2d[ik][1];
    const double conversion = this->lz_bohr / ModuleBase::TWO_PI;
    const double tau_z_bohr = tau.z * this->lat0;
    const ModuleBase::Vector3<double>& g1 = this->gvecs_direct[0];
    const ModuleBase::Vector3<double>& g2 = this->gvecs_direct[1];

    const int idx_end = (2 * n_super0 + 1) * (2 * n_super1 + 1);
#pragma omp parallel
    {
        std::vector<std::complex<double>> local = zero;
#pragma omp for schedule(dynamic) nowait
        for (int idx = 0; idx != idx_end; ++idx)
        {
            const int i0 = idx / (2 * n_super1 + 1) - n_super0;
            const int i1 = idx % (2 * n_super1 + 1) - n_super1;
            const bool excluded_gamma_term = exclude_Gamma && i0 == 0 && i1 == 0;

            const ModuleBase::Vector3<double> qg_direct
                = -(this->kvec_c[ik] + g1 * static_cast<double>(i0) + g2 * static_cast<double>(i1));
            const ModuleBase::Vector3<double> qg_cart = qg_direct * tpiba;
            const double q_parallel_sq = qg_cart.x * qg_cart.x + qg_cart.y * qg_cart.y;
            const std::complex<double> phase
                = std::exp(ModuleBase::TWO_PI * ModuleBase::IMAG_UNIT * (qg_direct * tau));
            const double gaussian_parallel = std::exp(-exponent * q_parallel_sq);

            for (int L = 0; L != lmax + 1; ++L)
            {
                /* At the Gamma point only the term L = 0 of the divergent sum
                   is singular; it is added analytically. The terms L = 1
                   with m = +-1 are odd in q and vanish, the other terms have
                   finite limits. */
                if (excluded_gamma_term && (std::abs(power + 2.0) >= 1e-12 || L < 1))
                {
                    continue;
                }
                for (int m = 0; m != 2 * L + 1; ++m)
                {
                    const int lm = L * L + m;
                    const std::complex<double> k_lm = this->K_LM_2d(
                        L,
                        m,
                        power,
                        ModuleBase::Vector3<double>(qg_cart.x, qg_cart.y, 0.0),
                        tau_z_bohr,
                        exponent);
                    local[lm] += conversion * gaussian_parallel * phase * k_lm;
                }
            }
        }
#pragma omp critical(Gaussian_Abfs_get_lattice_sum_2d)
        {
            for (int lm = 0; lm != total_lm; ++lm)
            {
                result[lm] += local[lm];
            }
        }
    }

    return result;
}

double Gaussian_Abfs::I2_2d(const double& q_parallel_abs, const double& tau_z, const double& beta) const
{
    return GaussianAbfs2D::i2(q_parallel_abs, tau_z, beta);
}

double Gaussian_Abfs::C_reg_2d(const double& tau_z, const double& beta) const
{
    const double a = std::abs(tau_z);
    const double sqrt_beta = std::sqrt(beta);
    return ModuleBase::PI * a * (std::erfc(a / (2.0 * sqrt_beta)) - 1.0)
           - 2.0 * std::sqrt(ModuleBase::PI * beta) * std::exp(-a * a / (4.0 * beta));
}

std::complex<double> Gaussian_Abfs::K_LM_2d(const int L,
                                            const int M,
                                            const double& power,
                                            const ModuleBase::Vector3<double>& q_parallel_cart,
                                            const double& tau_z,
                                            const double& beta) const
{
    const double q_parallel_abs
        = std::sqrt(q_parallel_cart.x * q_parallel_cart.x + q_parallel_cart.y * q_parallel_cart.y);
    if (L == 0 && M == 0 && std::abs(power + 2.0) < 1e-12)
    {
        return this->I2_2d(q_parallel_abs, tau_z, beta) / std::sqrt(ModuleBase::FOUR_PI);
    }
    if (L == 1 && std::abs(power + 2.0) < 1e-12)
    {
        return GaussianAbfs2D::coulomb_l1(M, q_parallel_cart.x, q_parallel_cart.y, tau_z, beta);
    }

    return GaussianAbfs2D::integral_lm(L, M, power, q_parallel_cart.x, q_parallel_cart.y, tau_z, beta);
}

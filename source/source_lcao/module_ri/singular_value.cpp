//=======================
// AUTHOR : jiyy
// DATE :   2024-01-01
//=======================

#ifndef AUXILIARY_FUNC_CPP
#define AUXILIARY_FUNC_CPP

#include "singular_value.h"

#include "conv_coulomb_pot_k.h"
#include "source_base/global_variable.h"
#include "source_base/module_math/math_ylmreal.h"
#include "source_base/timer.h"
#include "source_base/tool_title.h"
//#include "source_pw/hamilt_pwdft/global.h"

#include <algorithm>
#include <cmath>
#include <limits>
#include <numeric>

namespace Singular_Value
{
// for analytic integral of fq with gaussian sum
double solve_chi(const int& nks, const T_cal_fq_type_no& func_cal_fq, const double& fq_int)
{
    double chi = fq_int * nks - func_cal_fq();

    return chi;
}

double fq_carrier(const double& tpiba,
                 const ModuleBase::Vector3<double>& qvec,
                 const int& qdiv,
                 std::vector<ModuleBase::Vector3<double>>& avec,
                 std::vector<ModuleBase::Vector3<double>>& bvec,
                 Gaussian_Abfs::Strain* strain)
{
    assert(qvec.norm2());

    std::vector<ModuleBase::Vector3<double>> baq(3);
    std::vector<ModuleBase::Vector3<double>> baq_2(3);
    const int qexpo = -abs(qdiv);
    const double prefactor = std::pow(ModuleBase::TWO_PI, -qexpo);

    for (size_t i = 0; i != 3; ++i)
    {
        baq[i] = tpiba * bvec[i] * std::sin(avec[i] * qvec * ModuleBase::TWO_PI);
        baq_2[i] = tpiba * bvec[i] * std::sin(avec[i] * qvec * ModuleBase::PI);
    }

    double sum_baq = 0;
    double sum_baq_2 = 0;
    for (size_t i = 1; i != 4; ++i)
    {
        size_t j = i % 3 + 1;
        size_t new_i = i - 1;
        size_t new_j = j - 1;
        sum_baq_2 += baq_2[new_i] * baq_2[new_i];
        sum_baq += baq[new_i] * baq[new_j];
    }
    const double denominator = 4 * sum_baq_2 + 2 * sum_baq;
    const double fq = prefactor * std::pow(denominator, 0.5 * qexpo);
    // The phases are fixed. Only the reciprocal vectors in the metric vary.
    if (strain)
    {
        const double weight = -qexpo * fq / denominator;
        for (size_t i = 0; i < 3; ++i)
        {
            const size_t j = (i + 1) % 3;
            for (size_t a = 0; a < 3; ++a)
            {
                for (size_t b = 0; b < 3; ++b)
                {
                    (*strain)[a][b] += weight * (4 * baq_2[i][a] * baq_2[i][b]
                                              + baq[i][a] * baq[j][b] + baq[i][b] * baq[j][a]);
                }
            }
        }
    }

    return fq;
}

double cal_carrier(const UnitCell& ucell,
                  const std::vector<ModuleBase::Vector3<double>>& kvec_c,
                  const int& qdiv,
                  const double& qdense,
                  const int& niter,
                  const double& eps,
                  const int& a_rate,
                  Gaussian_Abfs::Strain* dchi)
{
    ModuleBase::TITLE("Singular_Value", "cal_carrier");
    ModuleBase::timer::start("Singular_Value", "cal_carrier");

    std::vector<ModuleBase::Vector3<double>> avec = {ucell.a1, ucell.a2, ucell.a3};
    std::vector<ModuleBase::Vector3<double>> bvec;
    bvec.resize(3);
    bvec[0].x = ucell.G.e11;
    bvec[0].y = ucell.G.e12;
    bvec[0].z = ucell.G.e13;

    bvec[1].x = ucell.G.e21;
    bvec[1].y = ucell.G.e22;
    bvec[1].z = ucell.G.e23;

    bvec[2].x = ucell.G.e31;
    bvec[2].y = ucell.G.e32;
    bvec[2].z = ucell.G.e33;

    std::array<int, 3> nq_arr;
    const double qdense_tpiba = qdense * ucell.tpiba;
    std::transform(bvec.begin(),
                   bvec.end(),
                   nq_arr.begin(),
                   [&qdense_tpiba, &a_rate](ModuleBase::Vector3<double>& vec) -> int {
                       int index = static_cast<int>(vec.norm() * qdense_tpiba);
                       return index ? index - index % a_rate : a_rate;
                   });
    const T_cal_fq_type kernel = [&](const ModuleBase::Vector3<double>& q, Gaussian_Abfs::Strain* sum) {
        return fq_carrier(ucell.tpiba, q, qdiv, avec, bvec, sum);
    };
    const double integral = Iter_Integral(ucell.G, kernel, nq_arr, niter, eps, a_rate, dchi);
    double discrete = 0.0;
    Gaussian_Abfs::Strain sum{};
    Gaussian_Abfs::Strain* gradient = dchi ? &sum : nullptr;
    for (const ModuleBase::Vector3<double>& k : kvec_c)
    {
        if (k.norm2())
        {
            discrete += kernel(k, gradient);
        }
    }
    const double val = kvec_c.size() * integral - discrete;
    if (dchi)
    {
        for (size_t a = 0; a < 3; ++a)
        {
            for (size_t b = 0; b < 3; ++b)
            {
                (*dchi)[a][b] = kvec_c.size() * (*dchi)[a][b] - sum[a][b];
            }
        }
    }
    ModuleBase::timer::end("Singular_Value", "cal_carrier");
    return val;
}

double fq_massidda(const double& tpiba,
                 Gaussian_Abfs& gaussian_abfs,
                 const int& qdiv,
                 const double& lambda,
                 const int& lmax)
{
    const size_t ik = 0;
    const double qexpo = -abs(qdiv);
    const bool exclude_Gamma = true;
    const ModuleBase::Vector3<double> tau(0, 0, 0);

    std::vector<std::complex<double>> lattice_sum = gaussian_abfs.get_lattice_sum(tpiba, ik, qexpo, lambda, exclude_Gamma, lmax, tau);
    assert(lattice_sum[0].imag() < 1e-10);
    double fq = lattice_sum[0].real() * std::sqrt(ModuleBase::FOUR_PI);

    return fq;
}

double cal_massidda(const UnitCell& ucell,
                  const std::array<int, 3>& nmp,
                  const int& qdiv,
                  const double& start_lambda,
                  const int& niter,
                  const double& eps,
                  Gaussian_Abfs::Strain* dchi)
{
    ModuleBase::TITLE("Singular_Value", "cal_massidda");
    ModuleBase::timer::start("Singular_Value", "cal_massidda");

    ModuleBase::Matrix3 bvec;
    bvec.e11 = ucell.G.e11 / nmp[0];
    bvec.e12 = ucell.G.e12 / nmp[0];
    bvec.e13 = ucell.G.e13 / nmp[0];

    bvec.e21 = ucell.G.e21 / nmp[1];
    bvec.e22 = ucell.G.e22 / nmp[1];
    bvec.e23 = ucell.G.e23 / nmp[1];

    bvec.e31 = ucell.G.e31 / nmp[2];
    bvec.e32 = ucell.G.e32 / nmp[2];
    bvec.e33 = ucell.G.e33 / nmp[2];

    const int nks = nmp[0] * nmp[1] * nmp[2];
    const std::vector<ModuleBase::Vector3<double>> qvec(1, ModuleBase::Vector3<double>{0, 0, 0});
    const int lmax = 0;

    const std::function<double(double, Gaussian_Abfs::Strain&)> cal_chi =
        [&](double lambda, Gaussian_Abfs::Strain& strain) {
        Gaussian_Abfs gaussian_abfs;
        const double exponent = 1 / lambda;
        gaussian_abfs.init(ucell, lmax, qvec, bvec, exponent);
        const T_cal_fq_type_no func_cal_fq_massidda
            = std::bind(&fq_massidda, ucell.tpiba, gaussian_abfs, qdiv, lambda, lmax);
        double prefactor
            = ModuleBase::TWO_PI * std::pow(lambda, -1.0 / qdiv) * ucell.omega / std::pow(ModuleBase::TWO_PI, 3);
        double fq_int;
        if (qdiv == 2)
            fq_int = prefactor * std::sqrt(ModuleBase::PI);
        else if (qdiv == 1)
            fq_int = prefactor;
        else
            ModuleBase::WARNING_QUIT("Singular_Value::cal_massidda", "Type 1 fq only supports qdiv=1 or qdiv=2!");
        if (dchi)
        {
            // chi = N_k * volume * integral - sum_{G != 0} exp(-lambda G^2) / |G|^qdiv.
            const Gaussian_Abfs::Strain sum = gaussian_abfs.massidda_strain(qdiv, lambda);
            for (size_t a = 0; a < 3; ++a)
            {
                for (size_t b = 0; b < 3; ++b)
                {
                    strain[a][b] = -sum[a][b];
                }
                strain[a][a] += nks * fq_int;
            }
        }
        return solve_chi(nks, func_cal_fq_massidda, fq_int);
    };

    int tot_iter = 0;
    double val_extra_old = 0.5 * std::numeric_limits<double>::max();
    double lammda_old = start_lambda;
    Gaussian_Abfs::Strain old_strain{};
    double val_old = cal_chi(lammda_old, old_strain);
    double val_extra;
    for (size_t iter = 0; iter != niter; ++iter)
    {
        double lammda_new = lammda_old * 0.5;
        Gaussian_Abfs::Strain new_strain{};
        double val_new = cal_chi(lammda_new, new_strain);
        double dval = (val_new - val_old) / (lammda_new - lammda_old);
        val_extra = val_new + dval * (0.0 - lammda_new);
        if (dchi)
        {
            // Extrapolate the derivative with the same two lambda values.
            for (size_t a = 0; a < 3; ++a)
            {
                for (size_t b = 0; b < 3; ++b)
                {
                    (*dchi)[a][b] = 2 * new_strain[a][b] - old_strain[a][b];
                }
            }
            old_strain = new_strain;
        }
        if (std::abs(val_extra - val_extra_old) < eps)
            break;
        lammda_old = lammda_new;
        val_old = val_new;
        val_extra_old = val_extra;
        tot_iter += 1;
    }

    if (tot_iter == niter)
        ModuleBase::WARNING_QUIT("Singular_Value::cal_massidda", "not converged!");

    ModuleBase::timer::end("Singular_Value", "cal_massidda");
    return val_extra;
}

double fq_massidda_2d(const UnitCell& ucell, const std::array<int, 3>& nmp, const double& eta)
{
    ModuleBase::Vector3<double> b1(ucell.G.e11 / nmp[0], ucell.G.e12 / nmp[0], ucell.G.e13 / nmp[0]);
    ModuleBase::Vector3<double> b2(ucell.G.e21 / nmp[1], ucell.G.e22 / nmp[1], ucell.G.e23 / nmp[1]);
    b1 = b1 * ucell.tpiba;
    b2 = b2 * ucell.tpiba;

    // The Gaussian has decayed where eta q^2 reaches 35. Bound the integer
    // coefficients with the dual lattice: for q = i0 b1 + i1 b2,
    // i0 = q . a1 * nmp[0] / 2 pi, hence |i0| <= cutoff |a1| nmp[0] / 2 pi.
    // Dividing the cutoff by |b1| instead misses short vectors of oblique
    // cells, where b1 and b2 are not orthogonal.
    const ModuleBase::Vector3<double> a1_bohr = ucell.a1 * ucell.lat0;
    const ModuleBase::Vector3<double> a2_bohr = ucell.a2 * ucell.lat0;
    const double cutoff = std::sqrt(35.0 / eta);
    const int n0 = static_cast<int>(std::ceil(cutoff * a1_bohr.norm() * nmp[0] / ModuleBase::TWO_PI));
    const int n1 = static_cast<int>(std::ceil(cutoff * a2_bohr.norm() * nmp[1] / ModuleBase::TWO_PI));

    double fq = 0.0;
    for (int i0 = -n0; i0 <= n0; ++i0)
    {
        for (int i1 = -n1; i1 <= n1; ++i1)
        {
            if (i0 == 0 && i1 == 0)
            {
                continue;
            }
            const ModuleBase::Vector3<double> qg = b1 * static_cast<double>(i0) + b2 * static_cast<double>(i1);
            const double q = std::sqrt(qg.x * qg.x + qg.y * qg.y);
            fq += std::exp(-eta * q * q) / q;
        }
    }

    return fq;
}

double cal_massidda_2d(const UnitCell& ucell,
                       const std::array<int, 3>& nmp,
                       const double& eta,
                       const int& niter,
                       const double& eps)
{
    ModuleBase::TITLE("Singular_Value", "cal_massidda_2d");
    ModuleBase::timer::start("Singular_Value", "cal_massidda_2d");

    if (nmp[2] != 1)
    {
        ModuleBase::WARNING_QUIT("Singular_Value::cal_massidda_2d", "A slab needs a single k point along z.");
    }

    const ModuleBase::Vector3<double> a1_bohr = ucell.a1 * ucell.lat0;
    const ModuleBase::Vector3<double> a2_bohr = ucell.a2 * ucell.lat0;
    const double area_parallel = (a1_bohr ^ a2_bohr).norm();
    const int nks = nmp[0] * nmp[1];

    // chi(eta) = N_k * (integral over the Brillouin zone) - (sum over the
    // nonzero k points). Both are evaluated for the Gaussian exp(-eta q^2),
    // and chi is extrapolated to eta = 0, where the two expressions agree
    // with the singular part of the lattice sum.
    const std::function<double(double)> cal_chi = [&ucell, &nmp, &area_parallel, nks](const double& eta_now) {
        const double fq_sum = fq_massidda_2d(ucell, nmp, eta_now);
        const double fq_int = area_parallel / (4.0 * std::sqrt(ModuleBase::PI * eta_now));
        return fq_int * nks - fq_sum;
    };

    const int max_iter = std::max(niter, 16);
    int tot_iter = 0;
    double val_extra_old = 0.5 * std::numeric_limits<double>::max();
    double eta_old = eta;
    double val_old = cal_chi(eta_old);
    double val_extra = val_old;
    for (int iter = 0; iter != max_iter; ++iter)
    {
        const double eta_new = eta_old * 0.5;
        const double val_new = cal_chi(eta_new);
        const double dval = (val_new - val_old) / (eta_new - eta_old);
        val_extra = val_new + dval * (0.0 - eta_new);
        if (std::abs(val_extra - val_extra_old) < eps)
        {
            break;
        }
        eta_old = eta_new;
        val_old = val_new;
        val_extra_old = val_extra;
        tot_iter += 1;
    }

    if (tot_iter == max_iter)
    {
        ModuleBase::WARNING_QUIT("Singular_Value::cal_massidda_2d", "not converged!");
    }

    ModuleBase::timer::end("Singular_Value", "cal_massidda_2d");
    return val_extra;
}

double Iter_Integral(const ModuleBase::Matrix3& G,
                     const T_cal_fq_type& func_cal_fq,
                     const std::array<int, 3>& nq_arr,
                     const int& niter,
                     const double& eps,
                     const int& a_rate,
                     Gaussian_Abfs::Strain* dchi)
{
    bool any_negative = std::any_of(nq_arr.begin(), nq_arr.end(), [](int i) { return i < 0; });
    bool any_nthree = std::any_of(nq_arr.begin(), nq_arr.end(), [&a_rate](int i) { return i % a_rate != 0; });
    if (any_negative || any_nthree)
        ModuleBase::WARNING_QUIT("Singular_Value::Iter_Integral",
                                 "The elements of `nq_arr` should be "
                                 "non-negative and multiples of a_rate!");
    bool all_zero = std::all_of(nq_arr.begin(), nq_arr.end(), [](int i) { return i == 0; });
    if (all_zero)
        ModuleBase::WARNING_QUIT("Singular_Value::Iter_Integral",
                                 "At least one element of `nq_arr` should be non-zero!");

    const int nqs = std::accumulate(nq_arr.begin(), nq_arr.end(), 1, [](int a, int b) { return a * (2 * b + 1); });
    std::array<double, 3> qstep{};
    std::array<int, 3> nq_arr_in{};
    int ndim = 0;
    for (size_t i = 0; i != 3; ++i)
    {
        if (nq_arr[i] != 0)
        {
            qstep[i] = 1.0 / (2 * nq_arr[i] + 1);
            ndim += 1;
        }
        nq_arr_in[i] = static_cast<int>(nq_arr[i] / a_rate);
    }

    if (dchi)
    {
        *dchi = Gaussian_Abfs::Strain{};
    }
    double integ = 0.0;
    int tot_iter = 0;
    for (size_t iter = 0; iter != niter; ++iter)
    {
        double integ_iter = 0.0;
        Gaussian_Abfs::Strain shell{};
        Gaussian_Abfs::Strain* gradient = dchi ? &shell : nullptr;
        for (int ig1 = -nq_arr[0]; ig1 != nq_arr[0] + 1; ++ig1)
            for (int ig2 = -nq_arr[1]; ig2 != nq_arr[1] + 1; ++ig2)
                for (int ig3 = -nq_arr[2]; ig3 != nq_arr[2] + 1; ++ig3)
                {
                    if (std::abs(ig1) <= nq_arr_in[0] && std::abs(ig2) <= nq_arr_in[1] && std::abs(ig3) <= nq_arr_in[2])
                        continue;
                    ModuleBase::Vector3<double> qvec; // direct
                    qvec.x = qstep[0] * ig1;
                    qvec.y = qstep[1] * ig2;
                    qvec.z = qstep[2] * ig3;
                    const ModuleBase::Vector3<double> q = qvec * G;
                    integ_iter += func_cal_fq(q, gradient);
                }
        const double samples = nqs * std::pow(a_rate, ndim * iter);
        integ_iter /= samples;
        if (dchi)
        {
            for (size_t a = 0; a < 3; ++a)
            {
                for (size_t b = 0; b < 3; ++b)
                {
                    (*dchi)[a][b] += shell[a][b] / samples;
                }
            }
        }
        integ += integ_iter;
        if (iter != 0 && integ_iter < eps)
            break;
        std::for_each(qstep.begin(), qstep.end(), [&a_rate](double& qs) { qs /= a_rate; });
        tot_iter += 1;
    }

    if (tot_iter == niter)
        ModuleBase::WARNING_QUIT("Singular_Value::Iter_Integral", "not converged!");

    return integ;
}
} // namespace Singular_Value

#endif

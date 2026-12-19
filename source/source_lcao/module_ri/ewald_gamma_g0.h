#ifndef EWALD_GAMMA_G0_H
#define EWALD_GAMMA_G0_H

// Correction of the Gamma-point block of the Ewald sums in three dimensions.
// Two terms are removed from the block V(q = 0), one built from the monopole
// moments (s) and one from the dipole moments (p) of the auxiliary basis. The
// block then follows the same G = 0 convention as the direct construction of
// the Coulomb matrix in reciprocal space, under which the matrix is positive
// semidefinite.
// This header holds the formulas and does not depend on the Ewald_Vq class.

#include "source_hamilt/module_xc/coulomb_config.h"
#include "source_base/constants.h"

#include <RI/global/Tensor.h>

#include <cmath>
#include <complex>
#include <cstddef>
#include <limits>
#include <string>
#include <vector>

namespace EwaldVqDetail
{
/// Sum of the Fock alpha of the Ewald settings.
template<typename CoulombParam>
inline double fock_alpha_sum(const CoulombParam& coulomb_param)
{
    double alpha = 0.0;
    const typename CoulombParam::const_iterator fock = coulomb_param.find(Conv_Coulomb_Pot_K::Coulomb_Type::Fock);
    if (fock == coulomb_param.end())
    {
        return alpha;
    }
    for (const std::map<std::string, std::string>& param : fock->second)
    {
        const std::map<std::string, std::string>::const_iterator alpha_param = param.find("alpha");
        if (alpha_param != param.end() && !alpha_param->second.empty())
        {
            alpha += std::stod(alpha_param->second);
        }
    }
    return alpha;
}

/// The correction is applied at Gamma only, and when the Coulomb kernel has
/// a long-range part: kvec_norm is the length of the k point and alpha is the
/// sum of the Fock mixing parameters.
inline bool gamma_g0_correction_applies(const double& kvec_norm, const double& alpha)
{
    return kvec_norm < 1e-10 && std::abs(alpha) > std::numeric_limits<double>::epsilon();
}

/// The monopole and dipole terms of the Gamma-point block for two atom types.
/// multipole[type][l][n] is the multipole moment of the auxiliary radial
/// function n of the angular momentum l, second_moment[type][n] is the
/// second radial moment of the s function n, the integral of r^4 psi(r) dr,
/// and index[type][l][n][m] maps them to the rows and columns of the block.
template<typename Tindex>
inline RI::Tensor<std::complex<double>> gamma_g0_correction(
    const double omega,
    const double alpha,
    const std::vector<std::vector<double>>& multipole_a,
    const std::vector<double>& second_moment_a,
    const Tindex& index_a,
    const std::vector<std::vector<double>>& multipole_b,
    const std::vector<double>& second_moment_b,
    const Tindex& index_b)
{
    // The tensor is zero on construction.
    RI::Tensor<std::complex<double>> correction({static_cast<std::size_t>(index_a.count_size),
                                                 static_cast<std::size_t>(index_b.count_size)});
    if (multipole_a.empty() || multipole_b.empty())
    {
        return correction;
    }
    const std::complex<double> unit(1.0, 0.0);

    // monopoles: alpha * 8 pi^2 / (3 omega) * (pA * <r^2>_B + <r^2>_A * pB)
    if (!multipole_a.at(0).empty() && !multipole_b.at(0).empty())
    {
        const double s_prefac = alpha * (8.0 * ModuleBase::PI * ModuleBase::PI) / (3.0 * omega);
        const std::size_t n0_max = multipole_a.at(0).size();
        const std::size_t n1_max = multipole_b.at(0).size();
        for (std::size_t n0 = 0; n0 != n0_max; ++n0)
        {
            const double pA = multipole_a.at(0).at(n0);
            const double r2A = second_moment_a.at(n0);
            const std::size_t index0 = index_a.at(0).at(n0).at(0);
            for (std::size_t n1 = 0; n1 != n1_max; ++n1)
            {
                const double pB = multipole_b.at(0).at(n1);
                const double r2B = second_moment_b.at(n1);
                const std::size_t index1 = index_b.at(0).at(n1).at(0);
                const double corr = s_prefac * (pA * r2B + r2A * pB);
                correction(index0, index1) += unit * corr;
            }
        }
    }
    // dipoles: -alpha * 16 pi^2 / omega * pA * pB for equal m
    if (multipole_a.size() > 1 && multipole_b.size() > 1)
    {
        const double p_prefac = -alpha * (16.0 * ModuleBase::PI * ModuleBase::PI) / omega;
        const std::size_t n0_max = multipole_a.at(1).size();
        const std::size_t n1_max = multipole_b.at(1).size();
        for (std::size_t n0 = 0; n0 != n0_max; ++n0)
        {
            const double pA = multipole_a.at(1).at(n0);
            for (std::size_t n1 = 0; n1 != n1_max; ++n1)
            {
                const double pB = multipole_b.at(1).at(n1);
                const double corr = p_prefac * pA * pB;
                for (std::size_t m = 0; m != 3; ++m)
                {
                    const std::size_t index0 = index_a.at(1).at(n0).at(m);
                    const std::size_t index1 = index_b.at(1).at(n1).at(m);
                    correction(index0, index1) += unit * corr;
                }
            }
        }
    }
    return correction;
}
} // namespace EwaldVqDetail

#endif

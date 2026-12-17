#include "source_lcao/module_ri/ewald_gamma_g0.h"

#include "source_lcao/module_ri/conv_coulomb_pot_k.h"
#include "source_base/element_basis_index.h"

#include "source_base/constants.h"
#include "gtest/gtest.h"

#include <cmath>
#include <map>
#include <string>

// Unit tests of the correction of the Gamma-point block of the Ewald sums in
// three dimensions.

namespace
{
ModuleBase::Element_Basis_Index::Index_T make_index(const int n_s, const int n_p)
{
    // One s function and one p function for each radial index.
    ModuleBase::Element_Basis_Index::Index_T index;
    index.push_back({});
    for (int n = 0; n != n_s; ++n)
    {
        index[0].push_back({static_cast<std::size_t>(n)});
    }
    index.push_back({});
    for (int n = 0; n != n_p; ++n)
    {
        index[1].push_back({static_cast<std::size_t>(n_s + 3 * n),
                            static_cast<std::size_t>(n_s + 3 * n + 1),
                            static_cast<std::size_t>(n_s + 3 * n + 2)});
    }
    index.count_size = static_cast<std::size_t>(n_s + 3 * n_p);
    return index;
}

// Monopole moment 1 + 0.1 n and unit dipole moment; <r^2> = 1 + 0.5 n.
std::vector<std::vector<double>> make_multipole(const int n_s, const int n_p)
{
    std::vector<std::vector<double>> multipole(2);
    for (int n = 0; n != n_s; ++n)
    {
        multipole[0].push_back(1.0 + 0.1 * n);
    }
    for (int n = 0; n != n_p; ++n)
    {
        multipole[1].push_back(1.0);
    }
    return multipole;
}

std::vector<double> make_second_moment(const int n_s)
{
    std::vector<double> moment(n_s);
    for (int n = 0; n != n_s; ++n)
    {
        moment[n] = 1.0 + 0.5 * n;
    }
    return moment;
}
} // namespace

TEST(EwaldGammaG0, MonopoleTerm)
{
    const double omega = 17.0;
    const double alpha = 0.25;
    const auto index = make_index(2, 0);
    const auto multipole = make_multipole(2, 0);
    const auto moment = make_second_moment(2);
    const auto correction = EwaldVqDetail::gamma_g0_correction(omega,
                                                               alpha,
                                                               multipole,
                                                               moment,
                                                               index,
                                                               multipole,
                                                               moment,
                                                               index);
    ASSERT_EQ(correction.shape[0], 2u);
    ASSERT_EQ(correction.shape[1], 2u);
    const double prefac = alpha * 8.0 * ModuleBase::PI * ModuleBase::PI / (3.0 * omega);
    for (int n0 = 0; n0 != 2; ++n0)
    {
        for (int n1 = 0; n1 != 2; ++n1)
        {
            const double expected = prefac
                                    * ((1.0 + 0.1 * n0) * (1.0 + 0.5 * n1)
                                       + (1.0 + 0.5 * n0) * (1.0 + 0.1 * n1));
            EXPECT_DOUBLE_EQ(correction(n0, n1).real(), expected);
            EXPECT_DOUBLE_EQ(correction(n0, n1).imag(), 0.0);
        }
    }
}

TEST(EwaldGammaG0, MonopoleAndDipoleTerms)
{
    const double omega = 17.0;
    const double alpha = 0.25;
    const auto index = make_index(1, 1);
    const auto multipole = make_multipole(1, 1);
    const auto moment = make_second_moment(1);
    const auto correction = EwaldVqDetail::gamma_g0_correction(omega,
                                                               alpha,
                                                               multipole,
                                                               moment,
                                                               index,
                                                               multipole,
                                                               moment,
                                                               index);
    ASSERT_EQ(correction.shape[0], 4u);
    // s-s
    EXPECT_DOUBLE_EQ(correction(0, 0).real(), alpha * 8.0 * ModuleBase::PI * ModuleBase::PI / (3.0 * omega) * 2.0);
    // p-p, diagonal m
    const double p_prefac = -alpha * 16.0 * ModuleBase::PI * ModuleBase::PI / omega;
    for (int m = 0; m != 3; ++m)
    {
        EXPECT_DOUBLE_EQ(correction(1 + m, 1 + m).real(), p_prefac);
    }
    // everything else stays zero
    for (int i = 0; i != 4; ++i)
    {
        for (int j = 0; j != 4; ++j)
        {
            const bool is_ss = i == 0 && j == 0;
            const bool is_pp_diagonal = i >= 1 && i == j;
            if (!is_ss && !is_pp_diagonal)
            {
                EXPECT_DOUBLE_EQ(correction(i, j).real(), 0.0) << i << ", " << j;
            }
        }
    }
}

TEST(EwaldGammaG0, NoDipoleInOneType)
{
    const auto index_s = make_index(1, 0);
    const auto index_sp = make_index(1, 1);
    const auto multipole_s = make_multipole(1, 0);
    const auto multipole_sp = make_multipole(1, 1);
    const auto moment = make_second_moment(1);
    const auto correction = EwaldVqDetail::gamma_g0_correction(10.0,
                                                               0.25,
                                                               multipole_s,
                                                               moment,
                                                               index_s,
                                                               multipole_sp,
                                                               moment,
                                                               index_sp);
    ASSERT_EQ(correction.shape[0], 1u);
    ASSERT_EQ(correction.shape[1], 4u);
    EXPECT_DOUBLE_EQ(correction(0, 0).real(),
                     0.25 * 8.0 * ModuleBase::PI * ModuleBase::PI / (3.0 * 10.0) * 2.0);
    for (int m = 0; m != 3; ++m)
    {
        EXPECT_DOUBLE_EQ(correction(0, 1 + m).real(), 0.0);
    }
}

TEST(EwaldGammaG0, FockAlphaSum)
{
    using CoulombParam = std::map<Conv_Coulomb_Pot_K::Coulomb_Type,
                                  std::vector<std::map<std::string, std::string>>>;
    CoulombParam coulomb_param;
    // Only the Fock settings contribute.
    coulomb_param[Conv_Coulomb_Pot_K::Coulomb_Type::Fock]
        = {{{"alpha", "0.25"}, {"beta", "1.0"}}, {{"alpha", "0.5"}}};
    coulomb_param[Conv_Coulomb_Pot_K::Coulomb_Type::Erfc] = {{{"alpha", "3.0"}}};
    EXPECT_DOUBLE_EQ(EwaldVqDetail::fock_alpha_sum(coulomb_param), 0.75);
    coulomb_param.erase(Conv_Coulomb_Pot_K::Coulomb_Type::Fock);
    EXPECT_DOUBLE_EQ(EwaldVqDetail::fock_alpha_sum(coulomb_param), 0.0);
}

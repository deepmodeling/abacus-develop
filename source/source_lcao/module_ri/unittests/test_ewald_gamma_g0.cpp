#include "source_lcao/module_ri/ewald_gamma_g0.h"

#include "source_base/element_basis_index.h"

#include "gtest/gtest.h"

#include <complex>
#include <map>
#include <string>
#include <vector>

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

// Index with n_s s functions, n_p p functions and, when with_d is set,
// one d function that follows them.
ModuleBase::Element_Basis_Index::Index_T make_index_with_d(const int n_s, const int n_p, const bool with_d)
{
    ModuleBase::Element_Basis_Index::Index_T index = make_index(n_s, n_p);
    if (with_d)
    {
        index.push_back({});
        const std::size_t first = static_cast<std::size_t>(n_s + 3 * n_p);
        for (std::size_t m = 0; m != 5; ++m)
        {
            index[2].push_back({first + m});
        }
        index.count_size = first + 5;
    }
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
    const ModuleBase::Element_Basis_Index::Index_T index = make_index(2, 0);
    const std::vector<std::vector<double>> multipole = make_multipole(2, 0);
    const std::vector<double> moment = make_second_moment(2);
    const RI::Tensor<std::complex<double>> correction = EwaldVqDetail::gamma_g0_correction(omega,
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
    const ModuleBase::Element_Basis_Index::Index_T index = make_index(1, 1);
    const std::vector<std::vector<double>> multipole = make_multipole(1, 1);
    const std::vector<double> moment = make_second_moment(1);
    const RI::Tensor<std::complex<double>> correction = EwaldVqDetail::gamma_g0_correction(omega,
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
    const ModuleBase::Element_Basis_Index::Index_T index_s = make_index(1, 0);
    const ModuleBase::Element_Basis_Index::Index_T index_sp = make_index(1, 1);
    const std::vector<std::vector<double>> multipole_s = make_multipole(1, 0);
    const std::vector<std::vector<double>> multipole_sp = make_multipole(1, 1);
    const std::vector<double> moment = make_second_moment(1);
    const RI::Tensor<std::complex<double>> correction = EwaldVqDetail::gamma_g0_correction(10.0,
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

// The correction has no terms for angular momenta 2 and higher, but their
// functions take part in the shape of the block.
TEST(EwaldGammaG0, FunctionsOfHigherAngularMomentumAreZero)
{
    const ModuleBase::Element_Basis_Index::Index_T index = make_index_with_d(1, 1, true);
    const std::vector<std::vector<double>> multipole = make_multipole(1, 1);
    const std::vector<double> moment = make_second_moment(1);
    const RI::Tensor<std::complex<double>> correction = EwaldVqDetail::gamma_g0_correction(17.0,
                                                                                           0.25,
                                                                                           multipole,
                                                                                           moment,
                                                                                           index,
                                                                                           multipole,
                                                                                           moment,
                                                                                           index);
    ASSERT_EQ(correction.shape[0], 9u);
    ASSERT_EQ(correction.shape[1], 9u);
    // The same block without the d function in the index.
    const RI::Tensor<std::complex<double>> without_d = EwaldVqDetail::gamma_g0_correction(17.0,
                                                                                          0.25,
                                                                                          multipole,
                                                                                          moment,
                                                                                          make_index(1, 1),
                                                                                          multipole,
                                                                                          moment,
                                                                                          make_index(1, 1));
    for (int i = 0; i != 9; ++i)
    {
        for (int j = 0; j != 9; ++j)
        {
            const double expected = (i < 4 && j < 4) ? without_d(i, j).real() : 0.0;
            EXPECT_DOUBLE_EQ(correction(i, j).real(), expected) << i << ", " << j;
            EXPECT_DOUBLE_EQ(correction(i, j).imag(), 0.0) << i << ", " << j;
        }
    }
}

// A type without s functions, or without p functions, has no monopole or
// no dipole term. A type without both gives a zero block.
TEST(EwaldGammaG0, EmptyChannels)
{
    const std::vector<std::vector<double>> multipole_sp = make_multipole(1, 1);
    const std::vector<double> moment = make_second_moment(1);
    const double prefac_s = 0.5 * 8.0 * ModuleBase::PI * ModuleBase::PI / (3.0 * 17.0) * 2.0;
    const double prefac_p = -0.5 * 16.0 * ModuleBase::PI * ModuleBase::PI / 17.0;

    // Only p functions: no monopole term.
    std::vector<std::vector<double>> multipole_p(2);
    multipole_p[1] = multipole_sp[1];
    const ModuleBase::Element_Basis_Index::Index_T index_p = make_index(0, 1);
    const RI::Tensor<std::complex<double>> only_p = EwaldVqDetail::gamma_g0_correction(17.0,
                                                                                        0.5,
                                                                                        multipole_p,
                                                                                        moment,
                                                                                        index_p,
                                                                                        multipole_p,
                                                                                        moment,
                                                                                        index_p);
    ASSERT_EQ(only_p.shape[0], 3u);
    for (int m = 0; m != 3; ++m)
    {
        for (int n = 0; n != 3; ++n)
        {
            EXPECT_DOUBLE_EQ(only_p(m, n).real(), m == n ? prefac_p : 0.0);
        }
    }

    // Only s functions: no dipole term.
    const std::vector<std::vector<double>> multipole_s = make_multipole(1, 0);
    const RI::Tensor<std::complex<double>> only_s = EwaldVqDetail::gamma_g0_correction(17.0,
                                                                                       0.5,
                                                                                       multipole_s,
                                                                                       moment,
                                                                                       make_index(1, 0),
                                                                                       multipole_sp,
                                                                                       moment,
                                                                                       make_index(1, 0));
    ASSERT_EQ(only_s.shape[0], 1u);
    EXPECT_DOUBLE_EQ(only_s(0, 0).real(), prefac_s);

    // No s and no p functions: the block is zero.
    const std::vector<std::vector<double>> multipole_d(3);
    const RI::Tensor<std::complex<double>> only_d = EwaldVqDetail::gamma_g0_correction(17.0,
                                                                                       0.5,
                                                                                       multipole_d,
                                                                                       moment,
                                                                                       make_index_with_d(0, 0, true),
                                                                                       multipole_d,
                                                                                       moment,
                                                                                       make_index_with_d(0, 0, true));
    ASSERT_EQ(only_d.shape[0], 5u);
    for (int i = 0; i != 25; ++i)
    {
        EXPECT_DOUBLE_EQ((*only_d.data)[i].real(), 0.0);
    }

    // No moments at all.
    const RI::Tensor<std::complex<double>> empty = EwaldVqDetail::gamma_g0_correction(17.0,
                                                                                     0.5,
                                                                                     {},
                                                                                     {},
                                                                                     make_index(1, 0),
                                                                                     {},
                                                                                     {},
                                                                                     make_index(1, 0));
    ASSERT_EQ(empty.shape[0], 1u);
    EXPECT_DOUBLE_EQ(empty(0, 0).real(), 0.0);
}

// The correction is applied at Gamma only, and only when the Fock mixing
// parameter is not zero.
TEST(EwaldGammaG0, WhereTheCorrectionIsApplied)
{
    EXPECT_TRUE(EwaldVqDetail::gamma_g0_correction_applies(0.0, 0.25));
    EXPECT_TRUE(EwaldVqDetail::gamma_g0_correction_applies(1e-12, 1.0));
    EXPECT_FALSE(EwaldVqDetail::gamma_g0_correction_applies(0.01, 0.25));
    EXPECT_FALSE(EwaldVqDetail::gamma_g0_correction_applies(0.0, 0.0));
    EXPECT_FALSE(EwaldVqDetail::gamma_g0_correction_applies(0.0, 1e-20));
}

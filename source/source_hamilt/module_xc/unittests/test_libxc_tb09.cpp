#include "source_hamilt/module_xc/libxc_tb09.h"
#include "source_hamilt/module_xc/libxc_host.h"

#include <array>
#include <cmath>
#include <stdexcept>
#include <vector>
#include <xc.h>
#include <xc_funcs.h>

#include "gtest/gtest.h"

TEST(LibxcTb09, ClosedShellCoreContributesOnlyToScalarTau)
{
    const double tau0[] = {8.0, 12.0};
    const double taux[] = {2.0, -2.0};
    const double tauy[] = {-4.0, 4.0};
    const double tauz[] = {0.0, 2.0};
    const double *const pauli[] = {tau0, taux, tauy, tauz};
    const double *const collinear[] = {tau0, tau0};
    const std::vector<double> core_tau{2.0, 1.0};
    using XC_Functional_Libxc::tb09_tau_grid;
    EXPECT_EQ(tb09_tau_grid(1, 2, pauli, {}), (std::vector<double>{4.0, 6.0}));
    EXPECT_EQ(tb09_tau_grid(1, 2, pauli, core_tau), (std::vector<double>{6.0, 7.0}));
    EXPECT_EQ(tb09_tau_grid(2, 2, collinear, core_tau), (std::vector<double>{5.0, 5.0, 6.5, 6.5}));
    EXPECT_EQ(tb09_tau_grid(4, 2, pauli, core_tau), (std::vector<double>{6.0, 1.0, -2.0, 0.0, 7.0, -1.0, 2.0, 1.0}));
    EXPECT_THROW(tb09_tau_grid(4, 1, pauli, core_tau), std::invalid_argument);
}

TEST(LibxcTb09, MatchesDirectLibxcForTwoValuesOfC)
{
    const std::vector<double> rho{0.025, 0.1, 0.4, 0.07, 0.6};
    const std::vector<double> sigma{0.0002, 0.015, 0.018, 0.0, 0.17};
    const std::vector<double> lapl{-0.008, 0.012, -0.018, 0.004, 0.006};
    const std::vector<double> tau{0.004, 0.075, 0.15, 0.025, 0.25};
    const std::size_t ngrid = rho.size();
    std::vector<double> v_c(ngrid);
    xc_func_type correlation;
    ASSERT_EQ(XC_Functional_Libxc::init_func_host(&correlation, XC_LDA_C_PW, XC_UNPOLARIZED), 0);
    xc_lda_vxc(&correlation, ngrid, rho.data(), v_c.data());
    xc_func_end(&correlation);

    std::vector<double> first_potential;
    for (const double c : {1.0, 1.2})
    {
        xc_func_type exchange;
        ASSERT_EQ(XC_Functional_Libxc::init_func_host(&exchange, XC_MGGA_X_TB09, XC_UNPOLARIZED), 0);
        xc_func_set_ext_params_name(&exchange, "c", c);
        std::vector<double> v_x(ngrid);
        std::vector<double> vsigma(ngrid);
        std::vector<double> vlapl(ngrid);
        std::vector<double> vtau(ngrid);
        xc_mgga_vxc(
            &exchange, ngrid, rho.data(), sigma.data(), lapl.data(), tau.data(), v_x.data(), vsigma.data(),
            vlapl.data(), vtau.data());
        xc_func_end(&exchange);

        const std::vector<double> potential = XC_Functional_Libxc::v_xc_tb09(1, rho, sigma, lapl, tau, c);
        ASSERT_EQ(potential.size(), ngrid);
        for (std::size_t ir = 0; ir < ngrid; ++ir)
        {
            EXPECT_TRUE(std::isfinite(potential[ir]));
            const double expected_ry = 2.0 * (v_x[ir] + v_c[ir]);
            EXPECT_NEAR(potential[ir], expected_ry, 1e-12) << "c = " << c << ", grid index " << ir;
        }
        if (first_potential.empty())
        {
            first_potential = potential;
        }
        else
        {
            EXPECT_GT(std::abs(potential[0] - first_potential[0]), 1e-5);
        }
    }
}

TEST(LibxcTb09, RejectsMismatchedGridLengths)
{
    const std::vector<double> one_point{0.1};
    const std::vector<double> empty;
    EXPECT_THROW(XC_Functional_Libxc::v_xc_tb09(1, one_point, one_point, empty, one_point, 1.0), std::invalid_argument);
    EXPECT_THROW(XC_Functional_Libxc::tb09_gradient_sum(1, one_point, empty), std::invalid_argument);
    EXPECT_THROW(XC_Functional_Libxc::tb09_gradient_sum(2, one_point, empty), std::invalid_argument);
}

TEST(LibxcTb09, CellAverageIncludesTheFullGridVolume)
{
    const std::vector<double> rho_a{0.5, 1e-12, 0.2};
    const std::vector<double> sigma_a{0.25, 16.0, 0.0};
    const std::vector<double> rho_b{0.2, -1e-12};
    const std::vector<double> sigma_b{0.16, 1.0};
    const double sum = XC_Functional_Libxc::tb09_gradient_sum(1, rho_a, sigma_a) +
                       XC_Functional_Libxc::tb09_gradient_sum(1, rho_b, sigma_b);
    EXPECT_NEAR(sum, 3.0, 1e-14);
    const double average = sum / 5.0;
    EXPECT_NEAR(XC_Functional_Libxc::tb09_c_from_gradient(average), 0.780412392634, 1e-12);
    EXPECT_DOUBLE_EQ(XC_Functional_Libxc::tb09_c_from_gradient(0.0), -0.012);
}

TEST(LibxcTb09, GlobalCUsesTheTotalDensityGradientInAMagnet)
{
    const std::vector<double> rho{0.75, 0.25};
    const std::vector<double> opposite{0.25, -0.25, 0.25};
    const std::vector<double> perpendicular{0.0625, 0.0, 0.5625};
    EXPECT_DOUBLE_EQ(XC_Functional_Libxc::tb09_gradient_sum(2, rho, opposite), 0.0);
    EXPECT_NEAR(XC_Functional_Libxc::tb09_gradient_sum(2, rho, perpendicular), std::sqrt(0.625), 1e-14);
}

TEST(LibxcTb09, EqualSpinDensitiesRecoverTheScalarPotential)
{
    const std::vector<double> rho{0.1, 0.4};
    const std::vector<double> sigma{0.004, 0.024};
    const std::vector<double> lapl{0.0025, -0.018};
    const std::vector<double> tau{0.06, 0.15};
    const std::vector<double> spin_rho{0.05, 0.05, 0.2, 0.2};
    const std::vector<double> spin_sigma{0.001, 0.001, 0.001, 0.006, 0.006, 0.006};
    const std::vector<double> spin_lapl{0.00125, 0.00125, -0.009, -0.009};
    const std::vector<double> spin_tau{0.03, 0.03, 0.075, 0.075};
    const double gradient_sum = XC_Functional_Libxc::tb09_gradient_sum(1, rho, sigma);
    const double spin_gradient_sum = XC_Functional_Libxc::tb09_gradient_sum(2, spin_rho, spin_sigma);
    EXPECT_NEAR(gradient_sum, spin_gradient_sum, 1e-12);
    const double c = XC_Functional_Libxc::tb09_c_from_gradient(gradient_sum / rho.size());
    const std::vector<double> scalar = XC_Functional_Libxc::v_xc_tb09(1, rho, sigma, lapl, tau, c);
    const std::vector<double> polarized =
        XC_Functional_Libxc::v_xc_tb09(2, spin_rho, spin_sigma, spin_lapl, spin_tau, c);
    ASSERT_EQ(polarized.size(), 2 * scalar.size());
    for (std::size_t ir = 0; ir < scalar.size(); ++ir)
    {
        EXPECT_NEAR(polarized[2 * ir], scalar[ir], 1e-12);
        EXPECT_NEAR(polarized[2 * ir + 1], scalar[ir], 1e-12);
    }
}

TEST(LibxcTb09, SpinExchangeSwapsPotentialsAndPreservesC)
{
    const std::vector<double> rho{0.07, 0.03};
    const std::vector<double> sigma{0.0049, -0.00105, 0.000225};
    const std::vector<double> lapl{0.00175, 0.00075};
    const std::vector<double> tau{0.042, 0.018};
    const std::vector<double> swapped_rho{rho[1], rho[0]};
    const std::vector<double> swapped_sigma{sigma[2], sigma[1], sigma[0]};
    const std::vector<double> swapped_lapl{lapl[1], lapl[0]};
    const std::vector<double> swapped_tau{tau[1], tau[0]};

    const double gradient_sum = XC_Functional_Libxc::tb09_gradient_sum(2, rho, sigma);
    const double swapped_sum = XC_Functional_Libxc::tb09_gradient_sum(2, swapped_rho, swapped_sigma);
    // The two signed gradients are +0.07 and -0.015 at total density 0.10.
    EXPECT_NEAR(gradient_sum, 0.55, 1e-12);
    EXPECT_NEAR(gradient_sum, swapped_sum, 1e-12);
    const double c = XC_Functional_Libxc::tb09_c_from_gradient(gradient_sum);
    const std::vector<double> potential = XC_Functional_Libxc::v_xc_tb09(2, rho, sigma, lapl, tau, c);
    const std::vector<double> swapped_potential =
        XC_Functional_Libxc::v_xc_tb09(2, swapped_rho, swapped_sigma, swapped_lapl, swapped_tau, c);
    ASSERT_EQ(potential.size(), 2);
    ASSERT_EQ(swapped_potential.size(), 2);
    EXPECT_GT(std::abs(potential[0] - potential[1]), 1e-5);
    EXPECT_NEAR(potential[0], swapped_potential[1], 1e-12);
    EXPECT_NEAR(potential[1], swapped_potential[0], 1e-12);
}

TEST(LibxcTb09, SpinorProjectionRecoversCollinearChannelsForBothMomentSigns)
{
    const std::vector<double> rho{0.10, 0.0, 0.0, 0.04, 0.10, 0.0, 0.0, -0.04};
    const std::vector<double> lapl{0.0035, 0.0, 0.0, 0.0015, 0.0035, 0.0, 0.0, -0.0015};
    const std::vector<double> tau{0.06, 0.0, 0.0, 0.024, 0.06, 0.0, 0.0, -0.024};
    const std::vector<std::vector<ModuleBase::Vector3<double>>> gradient{
        {{0.06, -0.02, 0.01}, {0.06, -0.02, 0.01}}, {{}, {}}, {{}, {}}, {{0.04, 0.02, -0.01}, {-0.04, -0.02, 0.01}}};
    const XC_Functional_Libxc::Tb09SpinChannels channels =
        XC_Functional_Libxc::make_tb09_spin_channels(rho, gradient, lapl, tau);
    const std::vector<double> spin_rho{0.07, 0.03, 0.07, 0.03};
    const std::vector<double> spin_sigma{0.0025, 0.0005, 0.0006, 0.0025, 0.0005, 0.0006};
    const std::vector<double> spin_lapl{0.0025, 0.001, 0.0025, 0.001};
    const std::vector<double> spin_tau{0.042, 0.018, 0.042, 0.018};
    const double gradient_sum = XC_Functional_Libxc::tb09_gradient_sum(2, channels.rho, channels.sigma);
    const double ref_gradient_sum = XC_Functional_Libxc::tb09_gradient_sum(2, spin_rho, spin_sigma);
    EXPECT_NEAR(gradient_sum, ref_gradient_sum, 1e-14);
    const std::vector<double> projected =
        XC_Functional_Libxc::v_xc_tb09(2, channels.rho, channels.sigma, channels.lapl, channels.tau, 1.2);
    const std::vector<double> reference =
        XC_Functional_Libxc::v_xc_tb09(2, spin_rho, spin_sigma, spin_lapl, spin_tau, 1.2);
    for (std::size_t i = 0; i < projected.size(); ++i)
    {
        EXPECT_NEAR(projected[i], reference[i], 1e-12);
    }
    const std::array<double, 4> plus =
        XC_Functional_Libxc::tb09_pauli_potential(projected[0], projected[1], channels.direction[0]);
    const std::array<double, 4> minus =
        XC_Functional_Libxc::tb09_pauli_potential(projected[2], projected[3], channels.direction[1]);
    EXPECT_NEAR(plus[0] + plus[3], reference[0], 1e-12);
    EXPECT_NEAR(plus[0] - plus[3], reference[1], 1e-12);
    EXPECT_NEAR(minus[0], plus[0], 1e-12);
    EXPECT_NEAR(minus[3], -plus[3], 1e-12);
}

TEST(LibxcTb09, ProjectedSpinSpiralLaplacianAndPotentialAreRotationCovariant)
{
    // m describes a planar spiral of constant magnitude, so the derivatives
    // of the magnitude vanish even though the Pauli components vary.
    const std::vector<double> rho_x{0.10, 0.04, 0.0, 0.0};
    const std::vector<double> lapl_x{0.003, -0.01, 0.0, 0.0};
    const std::vector<double> tau_x{0.06, 0.012, 0.02, 0.0};
    const std::vector<std::vector<ModuleBase::Vector3<double>>> gradient_x{
        {{0.05, 0.0, 0.0}}, {{}}, {{0.02, 0.0, 0.0}}, {{}}};
    const XC_Functional_Libxc::Tb09SpinChannels along_x =
        XC_Functional_Libxc::make_tb09_spin_channels(rho_x, gradient_x, lapl_x, tau_x);
    const std::vector<double> rho_y{0.10, 0.0, 0.04, 0.0};
    const std::vector<double> lapl_y{0.003, 0.0, -0.01, 0.0};
    const std::vector<double> tau_y{0.06, -0.02, 0.012, 0.0};
    const std::vector<std::vector<ModuleBase::Vector3<double>>> gradient_y{
        {{0.05, 0.0, 0.0}}, {{-0.02, 0.0, 0.0}}, {{}}, {{}}};
    const XC_Functional_Libxc::Tb09SpinChannels along_y =
        XC_Functional_Libxc::make_tb09_spin_channels(rho_y, gradient_y, lapl_y, tau_y);

    EXPECT_NEAR(along_x.lapl[0], 0.0015, 1e-14);
    EXPECT_NEAR(along_x.lapl[1], 0.0015, 1e-14);
    EXPECT_NEAR(along_x.tau[0], 0.036, 1e-14);
    EXPECT_NEAR(along_x.tau[1], 0.024, 1e-14);
    const std::vector<double> local_x =
        XC_Functional_Libxc::v_xc_tb09(2, along_x.rho, along_x.sigma, along_x.lapl, along_x.tau, 1.2);
    const std::vector<double> local_y =
        XC_Functional_Libxc::v_xc_tb09(2, along_y.rho, along_y.sigma, along_y.lapl, along_y.tau, 1.2);
    const std::array<double, 4> v_x =
        XC_Functional_Libxc::tb09_pauli_potential(local_x[0], local_x[1], along_x.direction[0]);
    const std::array<double, 4> v_y =
        XC_Functional_Libxc::tb09_pauli_potential(local_y[0], local_y[1], along_y.direction[0]);
    EXPECT_GT(std::abs(v_x[1]), 1e-5);
    EXPECT_NEAR(v_x[0], v_y[0], 1e-12);
    EXPECT_NEAR(v_x[1], v_y[2], 1e-12);
    EXPECT_DOUBLE_EQ(v_x[2], 0.0);
    EXPECT_DOUBLE_EQ(v_y[1], 0.0);
}

TEST(LibxcTb09, ZeroMagnetizationRecoversTheScalarPotential)
{
    const std::vector<double> rho{0.10, 0.0, 0.0, 0.0};
    const std::vector<double> lapl{0.003, 0.0, 0.01, 0.0};
    const std::vector<double> tau{0.06, 0.012, 0.02, 0.0};
    const std::vector<std::vector<ModuleBase::Vector3<double>>> gradient{
        {{0.05, 0.0, 0.0}}, {{}}, {{0.02, 0.0, 0.0}}, {{}}};
    const XC_Functional_Libxc::Tb09SpinChannels channels =
        XC_Functional_Libxc::make_tb09_spin_channels(rho, gradient, lapl, tau);
    const std::vector<double> local =
        XC_Functional_Libxc::v_xc_tb09(2, channels.rho, channels.sigma, channels.lapl, channels.tau, 1.2);
    const std::vector<double> scalar_rho{0.10};
    const std::vector<double> scalar_sigma{0.0025};
    const std::vector<double> scalar_lapl{0.003};
    const std::vector<double> scalar_tau{0.06};
    const std::vector<double> scalar =
        XC_Functional_Libxc::v_xc_tb09(1, scalar_rho, scalar_sigma, scalar_lapl, scalar_tau, 1.2);
    EXPECT_NEAR(local[0], scalar[0], 1e-12);
    EXPECT_NEAR(local[1], scalar[0], 1e-12);
    const std::array<double, 4> pauli =
        XC_Functional_Libxc::tb09_pauli_potential(local[0], local[1], channels.direction[0]);
    EXPECT_DOUBLE_EQ(pauli[1], 0.0);
    EXPECT_DOUBLE_EQ(pauli[2], 0.0);
    EXPECT_DOUBLE_EQ(pauli[3], 0.0);
}

TEST(LibxcTb09, RetainsDensityGradientsWhenCoreTablesViolateTheKineticBound)
{
    const std::vector<double> rho{0.10, 0.035};
    const std::vector<double> sigma{0.12, 0.0, 0.001};
    const std::vector<double> lapl{-0.3, 0.1};
    const std::vector<double> tau{0.02, 0.01};
    const std::vector<double> bounded{0.15, 0.01};
    const std::vector<double> spin_potential = XC_Functional_Libxc::v_xc_tb09(2, rho, sigma, lapl, tau, 1.3);
    const std::vector<double> reference = XC_Functional_Libxc::v_xc_tb09(2, rho, sigma, lapl, bounded, 1.3);
    EXPECT_NEAR(spin_potential[0], reference[0], 1.e-12);
    EXPECT_NEAR(spin_potential[1], reference[1], 1.e-12);

    EXPECT_DOUBLE_EQ(XC_Functional_Libxc::tb09_kinetic_density(0.0, 0.0, 0.0), 0.0);
    EXPECT_DOUBLE_EQ(XC_Functional_Libxc::tb09_kinetic_density(0.1, 0.08, 0.2), 0.2);
    const double unpolarized = XC_Functional_Libxc::tb09_kinetic_density(0.2, 0.48, 0.04);
    const double one_spin = XC_Functional_Libxc::tb09_kinetic_density(0.1, 0.12, 0.02);
    EXPECT_NEAR(unpolarized, 2.0 * one_spin, 1.e-15);
}

TEST(LibxcTb09, NegativeSpinorDensityDoesNotEnterTheCellAverage)
{
    const std::vector<double> rho{-1.e-7, 0.0, 0.0, 1.e-8};
    const std::vector<double> lapl{1.0, 0.0, 0.0, 0.0};
    const std::vector<double> tau{1.0, 0.0, 0.0, 0.0};
    const std::vector<std::vector<ModuleBase::Vector3<double>>> gradient{
        {{0.2, 0.0, 0.0}}, {{0.0, 0.0, 0.0}}, {{0.0, 0.0, 0.0}}, {{0.0, 0.0, 0.0}}};
    const XC_Functional_Libxc::Tb09SpinChannels channels =
        XC_Functional_Libxc::make_tb09_spin_channels(rho, gradient, lapl, tau);
    EXPECT_EQ(channels.rho, std::vector<double>(2, 0.0));
    EXPECT_EQ(channels.sigma, std::vector<double>(3, 0.0));
    EXPECT_EQ(channels.lapl, std::vector<double>(2, 0.0));
    EXPECT_EQ(channels.tau, std::vector<double>(2, 0.0));
    EXPECT_DOUBLE_EQ(XC_Functional_Libxc::tb09_gradient_sum(2, channels.rho, channels.sigma), 0.0);
}

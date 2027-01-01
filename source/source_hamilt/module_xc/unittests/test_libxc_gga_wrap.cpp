#include "../libxc_abacus.h"
#include "../xc_functional.h"

#include "gtest/gtest.h"
#include <cmath>
#include <string>
#include <vector>
#include <xc.h>
#include <xc_funcs.h>

TEST(LibxcGgaWrapTest, UnpolarizedOverloadsMatchAndEnforceThresholds)
{
    const std::vector<int> pbe_ids = {XC_GGA_X_PBE, XC_GGA_C_PBE};
    const double alpha = 0.0;
    const double omega = 0.0;

    // Below rho <= 1e-6 or grho < 1e-10 returns exact zeros.
    double sxc = 1.0;
    double v1xc = 1.0;
    double v2xc = 1.0;
    XC_Functional_Libxc::gcxc_libxc(pbe_ids, 1.0e-6, 0.5, sxc, v1xc, v2xc, alpha, omega);
    EXPECT_DOUBLE_EQ(sxc, 0.0);
    EXPECT_DOUBLE_EQ(v1xc, 0.0);
    EXPECT_DOUBLE_EQ(v2xc, 0.0);

    XC_Functional_Libxc::gcxc_libxc(pbe_ids, 0.5, 0.5e-10, sxc, v1xc, v2xc, alpha, omega);
    EXPECT_DOUBLE_EQ(sxc, 0.0);
    EXPECT_DOUBLE_EQ(v1xc, 0.0);
    EXPECT_DOUBLE_EQ(v2xc, 0.0);

    // Pre-initialized vector<xc_func_type> overload matches func_id overload.
    const double rho = 0.64;
    const double grho = 1.25;
    XC_Functional_Libxc::gcxc_libxc(pbe_ids, rho, grho, sxc, v1xc, v2xc, alpha, omega);

    std::vector<xc_func_type> funcs = XC_Functional_Libxc::init_func(pbe_ids, XC_UNPOLARIZED, alpha, omega);
    double sxc_pre = 0.0;
    double v1_pre = 0.0;
    double v2_pre = 0.0;
    XC_Functional_Libxc::gcxc_libxc(funcs, rho, grho, sxc_pre, v1_pre, v2_pre);
    XC_Functional_Libxc::finish_func(funcs);

    EXPECT_DOUBLE_EQ(sxc, sxc_pre);
    EXPECT_DOUBLE_EQ(v1xc, v1_pre);
    EXPECT_DOUBLE_EQ(v2xc, v2_pre);

    // Cross-check against built-in BLYP (lyp + becke88 + glyp), which shares exact constants with LibXC.
    const std::string blyp_name = "BLYP";
    XC_Functional::ScopedType blyp_guard(blyp_name);
    const std::vector<int> blyp_ids = {XC_GGA_X_B88, XC_GGA_C_LYP};
    double s_libxc = 0.0;
    double v1_libxc = 0.0;
    double v2_libxc = 0.0;
    XC_Functional_Libxc::gcxc_libxc(blyp_ids, rho, grho, s_libxc, v1_libxc, v2_libxc, alpha, omega);

    double exc_lda = 0.0;
    double vxc_lda = 0.0;
    double s_gga = 0.0;
    double v1_gga = 0.0;
    double v2_gga = 0.0;
    XC_Functional::xc(rho, exc_lda, vxc_lda);
    XC_Functional::gcxc(rho, grho, s_gga, v1_gga, v2_gga);

    const double s_builtin = rho * exc_lda + s_gga;
    const double v1_builtin = vxc_lda + v1_gga;
    const double tol_s = 1.0e-10 * std::abs(s_libxc) + 1.0e-14;
    const double tol_v1 = 1.0e-10 * std::abs(v1_libxc) + 1.0e-14;
    const double tol_v2 = 1.0e-10 * std::abs(v2_libxc) + 1.0e-14;
    EXPECT_NEAR(s_libxc, s_builtin, tol_s);
    EXPECT_NEAR(v1_libxc, v1_builtin, tol_v1);
    EXPECT_NEAR(v2_libxc, v2_gga, tol_v2);
}

TEST(LibxcGgaWrapTest, SpinPolarizedReducesToUnpolarizedAndMasksTinyCorrelationChannel)
{
    const std::vector<int> pbe_ids = {XC_GGA_X_PBE, XC_GGA_C_PBE};
    const double rho = 0.84;
    const ModuleBase::Vector3<double> gdr_tot(0.6, -0.4, 0.8);
    const double grho = gdr_tot.norm2();
    const double alpha = 0.0;
    const double omega = 0.0;

    double s_unp = 0.0;
    double v1_unp = 0.0;
    double v2_unp = 0.0;
    XC_Functional_Libxc::gcxc_libxc(pbe_ids, rho, grho, s_unp, v1_unp, v2_unp, alpha, omega);

    const double rho_half = 0.5 * rho;
    const ModuleBase::Vector3<double> gdr_half = 0.5 * gdr_tot;
    double s_spn = 0.0;
    double v1up = 0.0;
    double v1dw = 0.0;
    double v2up = 0.0;
    double v2dw = 0.0;
    double v2ud = 0.0;
    XC_Functional_Libxc::gcxc_spin_libxc(
        pbe_ids, rho_half, rho_half, gdr_half, gdr_half, s_spn, v1up, v1dw, v2up, v2dw, v2ud, alpha, omega);

    const double combined_v2 = 0.25 * (v2up + 2.0 * v2ud + v2dw);
    const double tol_s = 1.0e-12 * std::abs(s_unp) + 1.0e-15;
    const double tol_v1 = 1.0e-12 * std::abs(v1_unp) + 1.0e-15;
    const double tol_v2 = 1.0e-12 * std::abs(v2_unp) + 1.0e-15;
    EXPECT_NEAR(s_spn, s_unp, tol_s);
    EXPECT_NEAR(v1up, v1_unp, tol_v1);
    EXPECT_NEAR(v1dw, v1_unp, tol_v1);
    EXPECT_NEAR(combined_v2, v2_unp, tol_v2);

    // Correlation channel with spin-down density below 1e-6 zeroes down-spin correlation derivatives
    // and cross-gradient term v2xcud.
    const std::vector<int> corr_only = {XC_GGA_C_PBE};
    const ModuleBase::Vector3<double> gdr_up(0.5, 0.2, -0.3);
    const ModuleBase::Vector3<double> gdr_dw(0.1, -0.1, 0.2);
    XC_Functional_Libxc::gcxc_spin_libxc(
        corr_only, 0.5, 1.0e-7, gdr_up, gdr_dw, s_spn, v1up, v1dw, v2up, v2dw, v2ud, alpha, omega);
    EXPECT_DOUBLE_EQ(v1dw, 0.0);
    EXPECT_DOUBLE_EQ(v2dw, 0.0);
    EXPECT_DOUBLE_EQ(v2ud, 0.0);
    EXPECT_NE(v1up, 0.0);

    // LDA-family functionals passed into gcxc_spin_libxc are skipped cleanly.
    const std::vector<int> lda_ids = {XC_LDA_X, XC_LDA_C_PZ};
    XC_Functional_Libxc::gcxc_spin_libxc(
        lda_ids, rho_half, rho_half, gdr_half, gdr_half, s_spn, v1up, v1dw, v2up, v2dw, v2ud, alpha, omega);
    EXPECT_DOUBLE_EQ(s_spn, 0.0);
    EXPECT_DOUBLE_EQ(v1up, 0.0);
    EXPECT_DOUBLE_EQ(v1dw, 0.0);
    EXPECT_DOUBLE_EQ(v2up, 0.0);
    EXPECT_DOUBLE_EQ(v2dw, 0.0);
    EXPECT_DOUBLE_EQ(v2ud, 0.0);
}

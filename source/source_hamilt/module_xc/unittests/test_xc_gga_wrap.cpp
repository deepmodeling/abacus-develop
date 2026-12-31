#include "../xc_functional.h"

#include "gtest/gtest.h"
#include <cmath>
#include <stdexcept>
#include <string>
#include <vector>

TEST(XcGgaWrapTest, GcxcThresholdsHybridAlphaAndUnsupportedThrow)
{
    const std::string pbe_name = "PBE";
    XC_Functional::ScopedType pbe_guard(pbe_name);

    double sxc = 1.0;
    double v1xc = 1.0;
    double v2xc = 1.0;
    const double tiny_rho = 1.0e-6;
    const double normal_rho = 0.45;
    const double tiny_grho = 0.9e-10;
    const double normal_grho = 0.8;

    XC_Functional::gcxc(tiny_rho, normal_grho, sxc, v1xc, v2xc);
    EXPECT_DOUBLE_EQ(sxc, 0.0);
    EXPECT_DOUBLE_EQ(v1xc, 0.0);
    EXPECT_DOUBLE_EQ(v2xc, 0.0);

    XC_Functional::gcxc(normal_rho, tiny_grho, sxc, v1xc, v2xc);
    EXPECT_DOUBLE_EQ(sxc, 0.0);
    EXPECT_DOUBLE_EQ(v1xc, 0.0);
    EXPECT_DOUBLE_EQ(v2xc, 0.0);

    // PBE0 hybrid alpha scales only the PBE exchange gradient term, keeping full PBE correlation.
    const std::string pbe0_name = "PBE0";
    XC_Functional::ScopedType pbe0_guard(pbe0_name);
    const double alpha = 0.35;
    XC_Functional::set_hybrid_alpha(alpha);
    const double dft_weight = 1.0 - alpha;

    XC_Functional::gcxc(normal_rho, normal_grho, sxc, v1xc, v2xc);

    double sx = 0.0;
    double v1x = 0.0;
    double v2x = 0.0;
    double sc = 0.0;
    double v1c = 0.0;
    double v2c = 0.0;
    const int flag0 = 0;
    XC_Functional::pbex(normal_rho, normal_grho, flag0, sx, v1x, v2x);
    XC_Functional::pbec(normal_rho, normal_grho, flag0, sc, v1c, v2c);
    const double s_expected = dft_weight * sx + sc;
    const double v1_expected = dft_weight * v1x + v1c;
    const double v2_expected = dft_weight * v2x + v2c;
    EXPECT_NEAR(sxc, s_expected, 1.0e-13);
    EXPECT_NEAR(v1xc, v1_expected, 1.0e-13);
    EXPECT_NEAR(v2xc, v2_expected, 1.0e-13);

    // Unsupported meta-GGA / range-separated hybrid IDs throw std::domain_error in gcxc.
    const std::string hse_name = "HSE";
    XC_Functional::ScopedType hse_guard(hse_name);
    EXPECT_THROW(XC_Functional::gcxc(normal_rho, normal_grho, sxc, v1xc, v2xc), std::domain_error);
}

TEST(XcGgaWrapTest, GcxSpinUnpolarizedConsistencyThresholdsAndHybridScaling)
{
    const std::vector<std::string> names = {"PBE", "REVPBE", "PBESOL"};
    const double rho = 0.72;
    const double grho = 1.44;
    const double rho_half = 0.5 * rho;
    const double grho_quarter = 0.25 * grho;

    for (std::size_t i = 0; i < names.size(); ++i)
    {
        XC_Functional::ScopedType guard(names[i]);
        const int iflag = static_cast<int>(i);

        double sx_unp = 0.0;
        double v1_unp = 0.0;
        double v2_unp = 0.0;
        XC_Functional::pbex(rho, grho, iflag, sx_unp, v1_unp, v2_unp);

        double sx_spn = 0.0;
        double v1up = 0.0;
        double v1dw = 0.0;
        double v2up = 0.0;
        double v2dw = 0.0;
        XC_Functional::gcx_spin(rho_half, rho_half, grho_quarter, grho_quarter, sx_spn, v1up, v1dw, v2up, v2dw);

        EXPECT_NEAR(sx_spn, sx_unp, 1.0e-13);
        EXPECT_NEAR(v1up, v1_unp, 1.0e-13);
        EXPECT_NEAR(v1dw, v1_unp, 1.0e-13);
        // For colinear grad rho_up = grad rho_dw = 0.5 * grad rho, 0.5 * v2xup == v2x_unpolarized.
        EXPECT_NEAR(0.5 * v2up, v2_unp, 1.0e-13);
        EXPECT_NEAR(0.5 * v2dw, v2_unp, 1.0e-13);
    }

    // PBE0 hybrid alpha scaling in gcx_spin.
    const std::string pbe0_name = "PBE0";
    XC_Functional::ScopedType pbe0_guard(pbe0_name);
    const double alpha = 0.40;
    XC_Functional::set_hybrid_alpha(alpha);

    double sx_pbe0 = 0.0;
    double v1up = 0.0;
    double v1dw = 0.0;
    double v2up = 0.0;
    double v2dw = 0.0;
    XC_Functional::gcx_spin(0.45, 0.25, 0.9, 0.3, sx_pbe0, v1up, v1dw, v2up, v2dw);

    const std::string pbe_name = "PBE";
    XC_Functional::ScopedType pbe_guard(pbe_name);
    double sx_pbe = 0.0;
    double v1up_pbe = 0.0;
    double v1dw_pbe = 0.0;
    double v2up_pbe = 0.0;
    double v2dw_pbe = 0.0;
    XC_Functional::gcx_spin(0.45, 0.25, 0.9, 0.3, sx_pbe, v1up_pbe, v1dw_pbe, v2up_pbe, v2dw_pbe);

    const double weight = 1.0 - alpha;
    EXPECT_NEAR(sx_pbe0, weight * sx_pbe, 1.0e-13);
    EXPECT_NEAR(v1up, weight * v1up_pbe, 1.0e-13);
    EXPECT_NEAR(v1dw, weight * v1dw_pbe, 1.0e-13);
    EXPECT_NEAR(v2up, weight * v2up_pbe, 1.0e-13);
    EXPECT_NEAR(v2dw, weight * v2dw_pbe, 1.0e-13);

    // Pure HF has empty func_id -> returns zeros cleanly.
    const std::string hf_name = "HF";
    XC_Functional::ScopedType hf_guard(hf_name);
    XC_Functional::gcx_spin(0.45, 0.25, 0.9, 0.3, sx_pbe0, v1up, v1dw, v2up, v2dw);
    EXPECT_DOUBLE_EQ(sx_pbe0, 0.0);
    EXPECT_DOUBLE_EQ(v1up, 0.0);
    EXPECT_DOUBLE_EQ(v1dw, 0.0);
    EXPECT_DOUBLE_EQ(v2up, 0.0);
    EXPECT_DOUBLE_EQ(v2dw, 0.0);
}

TEST(XcGgaWrapTest, GccSpinClampsPolarizationInPlaceAndHandlesSingleCorrId)
{
    const std::string pbe_name = "PBE";
    XC_Functional::ScopedType pbe_guard(pbe_name);

    double zeta_pos = 1.0;
    double sc = 0.0;
    double v1up = 0.0;
    double v1dw = 0.0;
    double v2c = 0.0;
    XC_Functional::gcc_spin(0.8, zeta_pos, 1.2, sc, v1up, v1dw, v2c);
    EXPECT_DOUBLE_EQ(zeta_pos, 1.0 - 1.0e-6);
    EXPECT_TRUE(std::isfinite(sc));
    EXPECT_TRUE(std::isfinite(v1up));
    EXPECT_TRUE(std::isfinite(v1dw));

    double zeta_neg = -1.0;
    double sc_neg = 0.0;
    double v1up_neg = 0.0;
    double v1dw_neg = 0.0;
    double v2c_neg = 0.0;
    XC_Functional::gcc_spin(0.8, zeta_neg, 1.2, sc_neg, v1up_neg, v1dw_neg, v2c_neg);
    EXPECT_DOUBLE_EQ(zeta_neg, -(1.0 - 1.0e-6));
    EXPECT_NEAR(sc, sc_neg, 1.0e-14);
    EXPECT_NEAR(v1up, v1dw_neg, 1.0e-13);
    EXPECT_NEAR(v1dw, v1up_neg, 1.0e-13);

    // Out-of-range |zeta| > 1 + 1e-10 returns zeros without mutating zeta.
    double zeta_invalid = 1.001;
    XC_Functional::gcc_spin(0.8, zeta_invalid, 1.2, sc, v1up, v1dw, v2c);
    EXPECT_DOUBLE_EQ(zeta_invalid, 1.001);
    EXPECT_DOUBLE_EQ(sc, 0.0);

    // Correlation-only single func_id ("GGA_C_PBE") matches full "PBE" gcc_spin.
    const std::string corr_only = "GGA_C_PBE";
    XC_Functional::ScopedType corr_guard(corr_only);
    double zeta_mid = 0.35;
    double sc_single = 0.0;
    double v1up_single = 0.0;
    double v1dw_single = 0.0;
    double v2_single = 0.0;
    XC_Functional::gcc_spin(0.8, zeta_mid, 1.2, sc_single, v1up_single, v1dw_single, v2_single);

    double sc_ref = 0.0;
    double v1up_ref = 0.0;
    double v1dw_ref = 0.0;
    double v2_ref = 0.0;
    const int pbe_flag = 1;
    XC_Functional::pbec_spin(0.8, 0.35, 1.2, pbe_flag, sc_ref, v1up_ref, v1dw_ref, v2_ref);
    EXPECT_DOUBLE_EQ(sc_single, sc_ref);
    EXPECT_DOUBLE_EQ(v1up_single, v1up_ref);
    EXPECT_DOUBLE_EQ(v1dw_single, v1dw_ref);
    EXPECT_DOUBLE_EQ(v2_single, v2_ref);
}

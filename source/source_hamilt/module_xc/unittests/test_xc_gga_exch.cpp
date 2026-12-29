#include "../libxc_host.h"
#include "../xc_functional.h"

#include "gtest/gtest.h"
#include <cmath>
#include <vector>
#include <xc.h>
#include <xc_funcs.h>

namespace
{

void expect_exch_partial_derivatives(
    void (*eval_fn)(const double &, const double &, double &, double &, double &),
    const double rho,
    const double grho,
    const double rel_tol)
{
    double sx = 0.0;
    double v1x = 0.0;
    double v2x = 0.0;
    eval_fn(rho, grho, sx, v1x, v2x);

    const double h_rho = 1.0e-5 * rho;
    const double rho_p = rho + h_rho;
    const double rho_m = rho - h_rho;
    double sx_rp = 0.0;
    double sx_rm = 0.0;
    double unused1 = 0.0;
    double unused2 = 0.0;
    eval_fn(rho_p, grho, sx_rp, unused1, unused2);
    eval_fn(rho_m, grho, sx_rm, unused1, unused2);
    const double fd_v1x = (sx_rp - sx_rm) / (2.0 * h_rho);
    const double tol_v1 = rel_tol * (std::abs(v1x) + 1.0e-10);
    EXPECT_NEAR(v1x, fd_v1x, tol_v1);

    const double h_g = 1.0e-4 * grho;
    const double grho_p = grho + h_g;
    const double grho_m = grho - h_g;
    double sx_gp = 0.0;
    double sx_gm = 0.0;
    eval_fn(rho, grho_p, sx_gp, unused1, unused2);
    eval_fn(rho, grho_m, sx_gm, unused1, unused2);
    const double fd_v2x = 2.0 * (sx_gp - sx_gm) / (2.0 * h_g);
    const double tol_v2 = rel_tol * (std::abs(v2x) + 1.0e-10) + 1.0e-13 * std::abs(sx) / h_g;
    EXPECT_NEAR(v2x, fd_v2x, tol_v2);
}

void eval_optx_ref(const double &rho, const double &grho, double &sx, double &v1x, double &v2x)
{
    XC_Functional::optx(rho, grho, sx, v1x, v2x);
}

} // namespace

TEST(XcGgaExchTest, UnpolarizedExchangeFunctionalsMatchLibxcAndDerivatives)
{
    xc_func_type fn_lda;
    xc_func_type fn_b88;
    xc_func_type fn_pw91;
    xc_func_type fn_pbe;
    xc_func_type fn_revpbe;
    xc_func_type fn_pbesol;
    xc_func_type fn_optx;
    xc_func_type fn_wc;

    ASSERT_EQ(XC_Functional_Libxc::init_func_host(&fn_lda, XC_LDA_X, XC_UNPOLARIZED), 0);
    ASSERT_EQ(XC_Functional_Libxc::init_func_host(&fn_b88, XC_GGA_X_B88, XC_UNPOLARIZED), 0);
    ASSERT_EQ(XC_Functional_Libxc::init_func_host(&fn_pw91, XC_GGA_X_PW91, XC_UNPOLARIZED), 0);
    ASSERT_EQ(XC_Functional_Libxc::init_func_host(&fn_pbe, XC_GGA_X_PBE, XC_UNPOLARIZED), 0);
    ASSERT_EQ(XC_Functional_Libxc::init_func_host(&fn_revpbe, XC_GGA_X_PBE_R, XC_UNPOLARIZED), 0);
    ASSERT_EQ(XC_Functional_Libxc::init_func_host(&fn_pbesol, XC_GGA_X_PBE_SOL, XC_UNPOLARIZED), 0);
    ASSERT_EQ(XC_Functional_Libxc::init_func_host(&fn_optx, XC_GGA_X_OPTX, XC_UNPOLARIZED), 0);
    ASSERT_EQ(XC_Functional_Libxc::init_func_host(&fn_wc, XC_GGA_X_WC, XC_UNPOLARIZED), 0);

    const std::vector<double> densities = {0.1, 0.35, 1.5, 6.0};
    const std::vector<double> grad_sqs = {0.04, 0.8, 14.5, 36.0};

    for (std::size_t i = 0; i < densities.size(); ++i)
    {
        const double rho = densities[i];
        double zk_lda = 0.0;
        double vrho_lda = 0.0;
        xc_lda_exc_vxc(&fn_lda, 1, &rho, &zk_lda, &vrho_lda);

        for (std::size_t j = 0; j < grad_sqs.size(); ++j)
        {
            const double grho = grad_sqs[j];
            double sx = 0.0;
            double v1x = 0.0;
            double v2x = 0.0;
            double zk_gga = 0.0;
            double vrho_gga = 0.0;
            double vsigma_gga = 0.0;

            // Becke88
            XC_Functional::becke88(rho, grho, sx, v1x, v2x);
            xc_gga_exc_vxc(&fn_b88, 1, &rho, &grho, &zk_gga, &vrho_gga, &vsigma_gga);
            const double sx_b88 = rho * (zk_gga - zk_lda);
            const double v1x_b88 = vrho_gga - vrho_lda;
            const double v2x_b88 = 2.0 * vsigma_gga;
            const double tol_b88_s = 1.0e-10 * std::abs(sx_b88) + 1.0e-14;
            const double tol_b88_v1 = 1.0e-10 * std::abs(v1x_b88) + 1.0e-14;
            const double tol_b88_v2 = 1.0e-10 * std::abs(v2x_b88) + 1.0e-14;
            EXPECT_NEAR(sx, sx_b88, tol_b88_s);
            EXPECT_NEAR(v1x, v1x_b88, tol_b88_v1);
            EXPECT_NEAR(v2x, v2x_b88, tol_b88_v2);
            expect_exch_partial_derivatives(&XC_Functional::becke88, rho, grho, 5.0e-6);

            // PW91 exchange (ggax)
            XC_Functional::ggax(rho, grho, sx, v1x, v2x);
            xc_gga_exc_vxc(&fn_pw91, 1, &rho, &grho, &zk_gga, &vrho_gga, &vsigma_gga);
            const double sx_pw91 = rho * (zk_gga - zk_lda);
            const double v1x_pw91 = vrho_gga - vrho_lda;
            const double v2x_pw91 = 2.0 * vsigma_gga;
            const double tol_pw91_s = 1.0e-10 * std::abs(sx_pw91) + 1.0e-13;
            const double tol_pw91_v1 = 1.0e-10 * std::abs(v1x_pw91) + 1.0e-13;
            const double tol_pw91_v2 = 1.0e-10 * std::abs(v2x_pw91) + 1.0e-13;
            EXPECT_NEAR(sx, sx_pw91, tol_pw91_s);
            EXPECT_NEAR(v1x, v1x_pw91, tol_pw91_v1);
            EXPECT_NEAR(v2x, v2x_pw91, tol_pw91_v2);
            expect_exch_partial_derivatives(&XC_Functional::ggax, rho, grho, 5.0e-6);

            // PBE / revPBE / PBEsol forwarding wrapper pbex (iflag = 0, 1, 2)
            const xc_func_type *pbe_funcs[3] = {&fn_pbe, &fn_revpbe, &fn_pbesol};
            for (int iflag = 0; iflag < 3; ++iflag)
            {
                XC_Functional::pbex(rho, grho, iflag, sx, v1x, v2x);
                xc_gga_exc_vxc(pbe_funcs[iflag], 1, &rho, &grho, &zk_gga, &vrho_gga, &vsigma_gga);
                const double sx_pbe = rho * (zk_gga - zk_lda);
                const double v1x_pbe = vrho_gga - vrho_lda;
                const double v2x_pbe = 2.0 * vsigma_gga;
                const double tol_pbe_s = 1.0e-9 * std::abs(sx_pbe) + 1.0e-13;
                const double tol_pbe_v1 = 1.0e-9 * std::abs(v1x_pbe) + 1.0e-13;
                const double tol_pbe_v2 = 1.0e-9 * std::abs(v2x_pbe) + 1.0e-13;
                EXPECT_NEAR(sx, sx_pbe, tol_pbe_s);
                EXPECT_NEAR(v1x, v1x_pbe, tol_pbe_v1);
                EXPECT_NEAR(v2x, v2x_pbe, tol_pbe_v2);
            }

            // OPTX (includes scaled Dirac exchange)
            XC_Functional::optx(rho, grho, sx, v1x, v2x);
            xc_gga_exc_vxc(&fn_optx, 1, &rho, &grho, &zk_gga, &vrho_gga, &vsigma_gga);
            const double sx_optx = rho * zk_gga;
            const double v2x_optx = 2.0 * vsigma_gga;
            const double tol_optx_s = 1.0e-10 * std::abs(sx_optx) + 1.0e-13;
            const double tol_optx_v1 = 1.0e-10 * std::abs(vrho_gga) + 1.0e-13;
            const double tol_optx_v2 = 1.0e-10 * std::abs(v2x_optx) + 1.0e-13;
            EXPECT_NEAR(sx, sx_optx, tol_optx_s);
            EXPECT_NEAR(v1x, vrho_gga, tol_optx_v1);
            EXPECT_NEAR(v2x, v2x_optx, tol_optx_v2);
            expect_exch_partial_derivatives(&eval_optx_ref, rho, grho, 5.0e-6);

            // Wu-Cohen (wcx)
            XC_Functional::wcx(rho, grho, sx, v1x, v2x);
            xc_gga_exc_vxc(&fn_wc, 1, &rho, &grho, &zk_gga, &vrho_gga, &vsigma_gga);
            const double sx_wc = rho * (zk_gga - zk_lda);
            const double v1x_wc = vrho_gga - vrho_lda;
            const double v2x_wc = 2.0 * vsigma_gga;
            const double tol_wc_s = 1.0e-10 * std::abs(sx_wc) + 1.0e-13;
            const double tol_wc_v1 = 1.0e-10 * std::abs(v1x_wc) + 1.0e-13;
            const double tol_wc_v2 = 1.0e-10 * std::abs(v2x_wc) + 1.0e-13;
            EXPECT_NEAR(sx, sx_wc, tol_wc_s);
            EXPECT_NEAR(v1x, v1x_wc, tol_wc_v1);
            EXPECT_NEAR(v2x, v2x_wc, tol_wc_v2);
            expect_exch_partial_derivatives(&XC_Functional::wcx, rho, grho, 5.0e-6);
        }

        // Exact PW91 R(s) == 0 zero-crossing check (p = a3 / b1 = 0.2743 / 0.004 = 68.575, s ~ 8.281):
        // directly exercises the removable singularity where legacy ggax divided by R(s) == 0.
        constexpr double fermi_prefactor = 3.0936677262801359;
        constexpr double pw91_p_zero = 0.2743 / 0.004;
        const double kf_rho = fermi_prefactor * std::cbrt(rho);
        const double grho_zero_r = 4.0 * kf_rho * kf_rho * rho * rho * pw91_p_zero;
        double sx_zr = 0.0;
        double v1_zr = 0.0;
        double v2_zr = 0.0;
        XC_Functional::ggax(rho, grho_zero_r, sx_zr, v1_zr, v2_zr);
        EXPECT_TRUE(std::isfinite(sx_zr));
        EXPECT_TRUE(std::isfinite(v1_zr));
        EXPECT_TRUE(std::isfinite(v2_zr));

        double zk_zr = 0.0;
        double vrho_zr = 0.0;
        double vsigma_zr = 0.0;
        xc_gga_exc_vxc(&fn_pw91, 1, &rho, &grho_zero_r, &zk_zr, &vrho_zr, &vsigma_zr);
        const double sx_zr_ref = rho * (zk_zr - zk_lda);
        const double v1_zr_ref = vrho_zr - vrho_lda;
        const double v2_zr_ref = 2.0 * vsigma_zr;
        const double tol_zr_s = 1.0e-10 * std::abs(sx_zr_ref) + 1.0e-13;
        const double tol_zr_v1 = 1.0e-10 * std::abs(v1_zr_ref) + 1.0e-13;
        const double tol_zr_v2 = 1.0e-10 * std::abs(v2_zr_ref) + 1.0e-13;
        EXPECT_NEAR(sx_zr, sx_zr_ref, tol_zr_s);
        EXPECT_NEAR(v1_zr, v1_zr_ref, tol_zr_v1);
        EXPECT_NEAR(v2_zr, v2_zr_ref, tol_zr_v2);
        expect_exch_partial_derivatives(&XC_Functional::ggax, rho, grho_zero_r, 5.0e-6);

        // Zero-gradient regularity check (no NaN / Inf at grho = 0).
        const double zero_grad = 0.0;
        double sx_z = 1.0;
        double v1_z = 1.0;
        double v2_z = 0.0;
        XC_Functional::becke88(rho, zero_grad, sx_z, v1_z, v2_z);
        EXPECT_DOUBLE_EQ(sx_z, 0.0);
        EXPECT_DOUBLE_EQ(v1_z, 0.0);
        EXPECT_TRUE(std::isfinite(v2_z));

        XC_Functional::ggax(rho, zero_grad, sx_z, v1_z, v2_z);
        EXPECT_DOUBLE_EQ(sx_z, 0.0);
        EXPECT_DOUBLE_EQ(v1_z, 0.0);
        EXPECT_TRUE(std::isfinite(v2_z));

        XC_Functional::wcx(rho, zero_grad, sx_z, v1_z, v2_z);
        EXPECT_DOUBLE_EQ(sx_z, 0.0);
        EXPECT_DOUBLE_EQ(v1_z, 0.0);
        EXPECT_TRUE(std::isfinite(v2_z));
    }

    // OPTX non-positive density guard.
    double sx0 = 1.0;
    double v10 = 1.0;
    double v20 = 1.0;
    XC_Functional::optx(0.0, 0.5, sx0, v10, v20);
    EXPECT_DOUBLE_EQ(sx0, 0.0);
    EXPECT_DOUBLE_EQ(v10, 0.0);
    EXPECT_DOUBLE_EQ(v20, 0.0);

    xc_func_end(&fn_lda);
    xc_func_end(&fn_b88);
    xc_func_end(&fn_pw91);
    xc_func_end(&fn_pbe);
    xc_func_end(&fn_revpbe);
    xc_func_end(&fn_pbesol);
    xc_func_end(&fn_optx);
    xc_func_end(&fn_wc);
}

TEST(XcGgaExchTest, Becke88SpinMatchesFullyPolarizedLibxcAndSpinScaling)
{
    xc_func_type fn_lda_pol;
    xc_func_type fn_b88_pol;
    ASSERT_EQ(XC_Functional_Libxc::init_func_host(&fn_lda_pol, XC_LDA_X, XC_POLARIZED), 0);
    ASSERT_EQ(XC_Functional_Libxc::init_func_host(&fn_b88_pol, XC_GGA_X_B88, XC_POLARIZED), 0);

    const std::vector<double> rho_channels = {0.06, 0.4, 2.0};
    const std::vector<double> gamma_channels = {0.02, 0.6, 9.0};

    for (std::size_t i = 0; i < rho_channels.size(); ++i)
    {
        const double rho_s = rho_channels[i];
        double rho_pol[2] = {rho_s, 0.0};
        double zk_lda = 0.0;
        double vrho_lda[2] = {0.0, 0.0};
        xc_lda_exc_vxc(&fn_lda_pol, 1, rho_pol, &zk_lda, vrho_lda);

        for (std::size_t j = 0; j < gamma_channels.size(); ++j)
        {
            const double gamma_s = gamma_channels[j];
            double sx = 0.0;
            double v1x = 0.0;
            double v2x = 0.0;
            XC_Functional::becke88_spin(rho_s, gamma_s, sx, v1x, v2x);

            double sigma_pol[3] = {gamma_s, 0.0, 0.0};
            double zk_gga = 0.0;
            double vrho_gga[2] = {0.0, 0.0};
            double vsigma_gga[3] = {0.0, 0.0, 0.0};
            xc_gga_exc_vxc(&fn_b88_pol, 1, rho_pol, sigma_pol, &zk_gga, vrho_gga, vsigma_gga);

            const double sx_ref = rho_s * (zk_gga - zk_lda);
            const double v1x_ref = vrho_gga[0] - vrho_lda[0];
            const double v2x_ref = 2.0 * vsigma_gga[0];
            const double tol_s = 1.0e-10 * std::abs(sx_ref) + 1.0e-14;
            const double tol_v1 = 1.0e-10 * std::abs(v1x_ref) + 1.0e-14;
            const double tol_v2 = 1.0e-10 * std::abs(v2x_ref) + 1.0e-14;
            EXPECT_NEAR(sx, sx_ref, tol_s);
            EXPECT_NEAR(v1x, v1x_ref, tol_v1);
            EXPECT_NEAR(v2x, v2x_ref, tol_v2);

            // Closed-shell spin-scaling identity: becke88(2*rho_s, 4*gamma_s) == 2*sx, v1x, 0.5*v2x.
            const double rho_tot = 2.0 * rho_s;
            const double grho_tot = 4.0 * gamma_s;
            double sx_unp = 0.0;
            double v1_unp = 0.0;
            double v2_unp = 0.0;
            XC_Functional::becke88(rho_tot, grho_tot, sx_unp, v1_unp, v2_unp);
            EXPECT_DOUBLE_EQ(sx_unp, 2.0 * sx);
            EXPECT_DOUBLE_EQ(v1_unp, v1x);
            EXPECT_DOUBLE_EQ(v2_unp, 0.5 * v2x);
        }
    }

    xc_func_end(&fn_lda_pol);
    xc_func_end(&fn_b88_pol);
}

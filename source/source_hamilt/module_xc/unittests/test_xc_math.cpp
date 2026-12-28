#include "../libxc_host.h"
#include "../xc_math.h"

#include "gtest/gtest.h"
#include <cmath>
#include <vector>
#include <xc.h>
#include <xc_funcs.h>

TEST(XcMathTest, PbexMatchesLibxcAndPartialDerivatives)
{
    xc_func_type fn_lda;
    xc_func_type fn_gga[3];
    const int gga_ids[3] = {XC_GGA_X_PBE, XC_GGA_X_PBE_R, XC_GGA_X_PBE_SOL};

    ASSERT_EQ(XC_Functional_Libxc::init_func_host(&fn_lda, XC_LDA_X, XC_UNPOLARIZED), 0);
    for (int iflag = 0; iflag < 3; ++iflag)
    {
        ASSERT_EQ(XC_Functional_Libxc::init_func_host(&fn_gga[iflag], gga_ids[iflag], XC_UNPOLARIZED), 0);
    }

    const std::vector<double> densities = {0.088, 0.35, 1.5, 4.0};
    const std::vector<double> grad_sqs = {0.05, 0.5, 2.5, 25.0};

    for (int iflag = 0; iflag < 3; ++iflag)
    {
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
                xc_math::pbex(rho, grho, iflag, sx, v1x, v2x);

                double zk_gga = 0.0;
                double vrho_gga = 0.0;
                double vsigma_gga = 0.0;
                xc_gga_exc_vxc(&fn_gga[iflag], 1, &rho, &grho, &zk_gga, &vrho_gga, &vsigma_gga);

                const double sx_ref = rho * (zk_gga - zk_lda);
                const double v1x_ref = vrho_gga - vrho_lda;
                const double v2x_ref = 2.0 * vsigma_gga;
                const double tol_sx = 1.0e-9 * (std::abs(sx_ref) + 1.0e-12);
                const double tol_v1x = 1.0e-9 * (std::abs(v1x_ref) + 1.0e-12);
                const double tol_v2x = 1.0e-9 * (std::abs(v2x_ref) + 1.0e-12);
                EXPECT_NEAR(sx, sx_ref, tol_sx);
                EXPECT_NEAR(v1x, v1x_ref, tol_v1x);
                EXPECT_NEAR(v2x, v2x_ref, tol_v2x);

                // Central finite-difference verification:
                //   v1x = dsx/drho,  v2x = 2 * dsx/d(grho).
                const double h_rho = 1.0e-5 * rho;
                const double rho_p = rho + h_rho;
                const double rho_m = rho - h_rho;
                double sx_rp = 0.0;
                double sx_rm = 0.0;
                double dummy1 = 0.0;
                double dummy2 = 0.0;
                xc_math::pbex(rho_p, grho, iflag, sx_rp, dummy1, dummy2);
                xc_math::pbex(rho_m, grho, iflag, sx_rm, dummy1, dummy2);
                const double fd_v1x = (sx_rp - sx_rm) / (2.0 * h_rho);
                const double fd_tol_v1x = 5.0e-6 * (std::abs(v1x) + 1.0e-10);
                EXPECT_NEAR(v1x, fd_v1x, fd_tol_v1x);

                const double h_g = 1.0e-4 * grho;
                const double grho_p = grho + h_g;
                const double grho_m = grho - h_g;
                double sx_gp = 0.0;
                double sx_gm = 0.0;
                xc_math::pbex(rho, grho_p, iflag, sx_gp, dummy1, dummy2);
                xc_math::pbex(rho, grho_m, iflag, sx_gm, dummy1, dummy2);
                const double fd_v2x = 2.0 * (sx_gp - sx_gm) / (2.0 * h_g);
                const double fd_tol_v2x = 5.0e-6 * (std::abs(v2x) + 1.0e-10);
                EXPECT_NEAR(v2x, fd_v2x, fd_tol_v2x);
            }
        }
    }

    xc_func_end(&fn_lda);
    for (int iflag = 0; iflag < 3; ++iflag)
    {
        xc_func_end(&fn_gga[iflag]);
    }
}

TEST(XcMathTest, PbecSpinMatchesLibxcAndPartialDerivatives)
{
    xc_func_type fn_lda;
    xc_func_type fn_gga[2];
    const int iflags[2] = {1, 2};
    const int gga_ids[2] = {XC_GGA_C_PBE, XC_GGA_C_PBE_SOL};

    // LibXC builds XC_GGA_C_PBE and XC_GGA_C_PBE_SOL on top of XC_LDA_C_PW_MOD.
    ASSERT_EQ(XC_Functional_Libxc::init_func_host(&fn_lda, XC_LDA_C_PW_MOD, XC_POLARIZED), 0);
    for (int idx = 0; idx < 2; ++idx)
    {
        ASSERT_EQ(XC_Functional_Libxc::init_func_host(&fn_gga[idx], gga_ids[idx], XC_POLARIZED), 0);
    }

    const std::vector<double> densities = {0.088, 0.5, 2.5};
    const std::vector<double> polarizations = {-0.7, -0.25, 0.0, 0.4, 0.8};
    const std::vector<double> grad_sqs = {0.05, 0.8, 12.0};

    for (int idx = 0; idx < 2; ++idx)
    {
        const int iflag = iflags[idx];
        for (std::size_t i = 0; i < densities.size(); ++i)
        {
            const double rho = densities[i];
            for (std::size_t j = 0; j < polarizations.size(); ++j)
            {
                const double zeta = polarizations[j];
                const double rhoup = 0.5 * (1.0 + zeta) * rho;
                const double rhodw = 0.5 * (1.0 - zeta) * rho;
                double rho_spin[2] = {rhoup, rhodw};

                double zk_lda = 0.0;
                double vrho_lda[2] = {0.0, 0.0};
                xc_lda_exc_vxc(&fn_lda, 1, rho_spin, &zk_lda, vrho_lda);

                for (std::size_t k = 0; k < grad_sqs.size(); ++k)
                {
                    const double grho = grad_sqs[k];
                    double sc = 0.0;
                    double v1cup = 0.0;
                    double v1cdw = 0.0;
                    double v2c = 0.0;
                    xc_math::pbec_spin(rho, zeta, grho, iflag, sc, v1cup, v1cdw, v2c);

                    const double up_frac = 0.5 * (1.0 + zeta);
                    const double dw_frac = 0.5 * (1.0 - zeta);
                    double sigma_spin[3]
                        = {up_frac * up_frac * grho, up_frac * dw_frac * grho, dw_frac * dw_frac * grho};
                    double zk_gga = 0.0;
                    double vrho_gga[2] = {0.0, 0.0};
                    double vsigma_gga[3] = {0.0, 0.0, 0.0};
                    xc_gga_exc_vxc(&fn_gga[idx], 1, rho_spin, sigma_spin, &zk_gga, vrho_gga, vsigma_gga);

                    // xc_math::pbec_spin uses 6-digit published gamma = 0.0310910 vs LibXC's
                    // exact (1 - ln(2)) / pi^2 (~1e-5 relative difference).
                    const double sc_ref = rho * (zk_gga - zk_lda);
                    const double v1cup_ref = vrho_gga[0] - vrho_lda[0];
                    const double v1cdw_ref = vrho_gga[1] - vrho_lda[1];
                    const double v2c_ref = 2.0 * vsigma_gga[0];
                    const double tol_sc = 1.0e-4 * (std::abs(sc_ref) + 1.0e-8);
                    const double tol_v1up = 1.0e-4 * (std::abs(v1cup_ref) + 1.0e-8);
                    const double tol_v1dw = 1.0e-4 * (std::abs(v1cdw_ref) + 1.0e-8);
                    const double tol_v2c = 1.0e-4 * (std::abs(v2c_ref) + 1.0e-8);
                    EXPECT_NEAR(sc, sc_ref, tol_sc);
                    EXPECT_NEAR(v1cup, v1cup_ref, tol_v1up);
                    EXPECT_NEAR(v1cdw, v1cdw_ref, tol_v1dw);
                    EXPECT_NEAR(v2c, v2c_ref, tol_v2c);

                    // Central finite-difference verification:
                    //   v1cup = d(sc)/d(rhoup), v1cdw = d(sc)/d(rhodw), v2c = 2 * d(sc)/d(grho).
                    const double h = 1.0e-5 * rho;
                    const double rho_p = rho + h;
                    const double rho_m = rho - h;
                    double sc_p = 0.0;
                    double sc_m = 0.0;
                    double u1 = 0.0;
                    double u2 = 0.0;
                    double u3 = 0.0;

                    const double z_up_p = (rhoup + h - rhodw) / rho_p;
                    const double z_up_m = (rhoup - h - rhodw) / rho_m;
                    xc_math::pbec_spin(rho_p, z_up_p, grho, iflag, sc_p, u1, u2, u3);
                    xc_math::pbec_spin(rho_m, z_up_m, grho, iflag, sc_m, u1, u2, u3);
                    const double fd_v1cup = (sc_p - sc_m) / (2.0 * h);
                    const double fd_tol_up = 1.0e-5 * (std::abs(v1cup) + 1.0e-9);
                    EXPECT_NEAR(v1cup, fd_v1cup, fd_tol_up);

                    const double z_dw_p = (rhoup - (rhodw + h)) / rho_p;
                    const double z_dw_m = (rhoup - (rhodw - h)) / rho_m;
                    xc_math::pbec_spin(rho_p, z_dw_p, grho, iflag, sc_p, u1, u2, u3);
                    xc_math::pbec_spin(rho_m, z_dw_m, grho, iflag, sc_m, u1, u2, u3);
                    const double fd_v1cdw = (sc_p - sc_m) / (2.0 * h);
                    const double fd_tol_dw = 1.0e-5 * (std::abs(v1cdw) + 1.0e-9);
                    EXPECT_NEAR(v1cdw, fd_v1cdw, fd_tol_dw);

                    const double h_g = 1.0e-4 * grho;
                    const double grho_p = grho + h_g;
                    const double grho_m = grho - h_g;
                    xc_math::pbec_spin(rho, zeta, grho_p, iflag, sc_p, u1, u2, u3);
                    xc_math::pbec_spin(rho, zeta, grho_m, iflag, sc_m, u1, u2, u3);
                    const double fd_v2c = 2.0 * (sc_p - sc_m) / (2.0 * h_g);
                    const double fd_tol_v2c = 1.0e-5 * (std::abs(v2c) + 1.0e-9);
                    EXPECT_NEAR(v2c, fd_v2c, fd_tol_v2c);
                }
            }
        }
    }

    xc_func_end(&fn_lda);
    for (int idx = 0; idx < 2; ++idx)
    {
        xc_func_end(&fn_gga[idx]);
    }
}

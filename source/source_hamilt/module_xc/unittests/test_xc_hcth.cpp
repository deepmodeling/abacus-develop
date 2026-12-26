#include "../libxc_host.h"
#include "../xc_functional.h"

#include "gtest/gtest.h"
#include <cmath>
#include <vector>
#include <xc.h>
#include <xc_funcs.h>

TEST(XcHcthTest, MatchesLibxcHcth120AndPartialDerivatives)
{
    xc_func_type fn_hcth;
    ASSERT_EQ(XC_Functional_Libxc::init_func_host(&fn_hcth, XC_GGA_XC_HCTH_120, XC_UNPOLARIZED), 0);

    const std::vector<double> densities = {0.088, 0.35, 1.5, 1.7, 8.0};
    const std::vector<double> grad_sqs = {1.0e-8, 0.087, 1.7, 36.0};

    for (std::size_t i = 0; i < densities.size(); ++i)
    {
        const double rho = densities[i];
        for (std::size_t j = 0; j < grad_sqs.size(); ++j)
        {
            const double grho = grad_sqs[j];

            double sx = 0.0;
            double v1x = 0.0;
            double v2x = 0.0;
            XC_Functional::hcth(rho, grho, sx, v1x, v2x);

            double zk_ref = 0.0;
            double vrho_ref = 0.0;
            double vsigma_ref = 0.0;
            xc_gga_exc_vxc(&fn_hcth, 1, &rho, &grho, &zk_ref, &vrho_ref, &vsigma_ref);

            // Single-precision rounded constants (1.25992105, 0.781592642) in HCTH/120
            // match LibXC double constants to ~1e-8 relative precision.
            const double sx_ref = rho * zk_ref;
            const double v2x_ref = 2.0 * vsigma_ref;
            EXPECT_NEAR(sx, sx_ref, 5.0e-8 * std::abs(sx_ref));
            EXPECT_NEAR(v1x, vrho_ref, 5.0e-8 * std::abs(vrho_ref));
            EXPECT_NEAR(v2x, v2x_ref, 5.0e-7 * (std::abs(v2x_ref) + 1.0e-10));

            // Central finite-difference verification:
            //   v1x = ds/drho,  v2x = 2 * ds/d(grho).
            const double h_rho = 1.0e-6 * rho;
            double sx_rp = 0.0;
            double sx_rm = 0.0;
            double dummy1 = 0.0;
            double dummy2 = 0.0;
            const double rho_p = rho + h_rho;
            const double rho_m = rho - h_rho;
            XC_Functional::hcth(rho_p, grho, sx_rp, dummy1, dummy2);
            XC_Functional::hcth(rho_m, grho, sx_rm, dummy1, dummy2);
            const double fd_v1x = (sx_rp - sx_rm) / (2.0 * h_rho);
            EXPECT_NEAR(v1x, fd_v1x, 1.0e-7 * (std::abs(v1x) + 1.0e-8));

            if (grho >= 0.05)
            {
                const double h_g = 1.0e-5 * grho;
                double sx_gp = 0.0;
                double sx_gm = 0.0;
                const double grho_p = grho + h_g;
                const double grho_m = grho - h_g;
                XC_Functional::hcth(rho, grho_p, sx_gp, dummy1, dummy2);
                XC_Functional::hcth(rho, grho_m, sx_gm, dummy1, dummy2);
                const double fd_v2x = 2.0 * (sx_gp - sx_gm) / (2.0 * h_g);
                const double fd_tol = 1.0e-6 * std::abs(v2x) + 1.0e-13 * std::abs(sx) / h_g;
                EXPECT_NEAR(v2x, fd_v2x, fd_tol);
            }
        }
    }

    xc_func_end(&fn_hcth);
}

TEST(XcHcthTest, PwcorrMatchesAnalyticalDerivative)
{
    const double coeff[7] = {0.0, 0.0310910, 0.2137000, 7.5957000, 3.5876000, 1.6382000, 0.4929400};
    const std::vector<double> r_values = {0.2, 1.0, 3.5, 15.0};

    for (std::size_t i = 0; i < r_values.size(); ++i)
    {
        const double r = r_values[i];
        double g = 0.0;
        double dg = 0.0;
        XC_Functional::pwcorr(r, coeff, g, dg);

        const double h = 1.0e-6 * r;
        double g_p = 0.0;
        double g_m = 0.0;
        double unused_dg = 0.0;
        const double r_p = r + h;
        const double r_m = r - h;
        XC_Functional::pwcorr(r_p, coeff, g_p, unused_dg);
        XC_Functional::pwcorr(r_m, coeff, g_m, unused_dg);
        const double fd_dg = (g_p - g_m) / (2.0 * h);
        EXPECT_NEAR(dg, fd_dg, 1.0e-9 * std::abs(dg));
    }
}

#include "../libxc_host.h"
#include "../xc_functional.h"

#include "gtest/gtest.h"
#include <cmath>
#include <vector>
#include <xc.h>
#include <xc_funcs.h>

namespace
{

double rs_from_rho(const double rho)
{
    const double one_third = 1.0 / 3.0;
    const double arg = 3.0 / (4.0 * ModuleBase::PI * rho);
    return std::pow(arg, one_third);
}

} // namespace

TEST(XcLdaExchTest, SlaterMatchesLibxcUnpolarizedAndVariationalDerivative)
{
    xc_func_type func;
    ASSERT_EQ(XC_Functional_Libxc::init_func_host(&func, XC_LDA_X, XC_UNPOLARIZED), 0);

    const std::vector<double> densities = {1.0e-5, 1.0e-3, 0.088, 0.5, 1.5, 1.7, 25.0, 1800.0};
    for (std::size_t i = 0; i < densities.size(); ++i)
    {
        const double rho = densities[i];
        const double rs = rs_from_rho(rho);

        double ex = 0.0;
        double vx = 0.0;
        XC_Functional::slater(rs, ex, vx);

        double zk_ref = 0.0;
        double vrho_ref = 0.0;
        xc_lda_exc_vxc(&func, 1, &rho, &zk_ref, &vrho_ref);

        const double tol_e = 1.0e-12 * std::abs(zk_ref);
        const double tol_v = 1.0e-12 * std::abs(vrho_ref);
        EXPECT_NEAR(ex, zk_ref, tol_e);
        EXPECT_NEAR(vx, vrho_ref, tol_v);

        // X-alpha with alpha = 1 equals (3/2) * Kohn-Sham exchange (alpha = 2/3).
        double ex1 = 0.0;
        double vx1 = 0.0;
        XC_Functional::slater1(rs, ex1, vx1);
        EXPECT_NEAR(ex1, 1.5 * ex, tol_e);
        EXPECT_NEAR(vx1, 1.5 * vx, tol_v);

        // Central finite difference: vx = d(rho * ex(rs(rho))) / drho.
        const double h = 1.0e-6 * rho;
        const double rho_plus = rho + h;
        const double rho_minus = rho - h;
        const double rs_plus = rs_from_rho(rho_plus);
        const double rs_minus = rs_from_rho(rho_minus);
        double ex_plus = 0.0;
        double vx_unused = 0.0;
        double ex_minus = 0.0;
        XC_Functional::slater(rs_plus, ex_plus, vx_unused);
        XC_Functional::slater(rs_minus, ex_minus, vx_unused);
        const double fd_vx = (rho_plus * ex_plus - rho_minus * ex_minus) / (2.0 * h);
        const double fd_tol = 1.0e-9 * std::abs(vx);
        EXPECT_NEAR(vx, fd_vx, fd_tol);
    }

    xc_func_end(&func);
}

TEST(XcLdaExchTest, SlaterSpinMatchesLibxcPolarizedAndSpinDerivatives)
{
    xc_func_type func;
    ASSERT_EQ(XC_Functional_Libxc::init_func_host(&func, XC_LDA_X, XC_POLARIZED), 0);

    const std::vector<double> densities = {1.0e-3, 0.088, 1.5, 1.7, 180.0};
    const std::vector<double> polarizations = {-1.0, -0.8, -0.35, 0.0, 0.2, 0.5, 0.85, 1.0};

    for (std::size_t i = 0; i < densities.size(); ++i)
    {
        const double rho = densities[i];
        for (std::size_t j = 0; j < polarizations.size(); ++j)
        {
            const double zeta = polarizations[j];
            double ex = 0.0;
            double vxup = 0.0;
            double vxdw = 0.0;
            XC_Functional::slater_spin(rho, zeta, ex, vxup, vxdw);

            double rho_spin[2] = {0.5 * (1.0 + zeta) * rho, 0.5 * (1.0 - zeta) * rho};
            double zk_ref = 0.0;
            double vrho_ref[2] = {0.0, 0.0};
            xc_lda_exc_vxc(&func, 1, rho_spin, &zk_ref, vrho_ref);

            const double tol_e = 1.0e-11 * std::abs(zk_ref) + 1.0e-14;
            const double tol_up = 1.0e-11 * std::abs(vrho_ref[0]) + 1.0e-14;
            const double tol_dw = 1.0e-11 * std::abs(vrho_ref[1]) + 1.0e-14;
            EXPECT_NEAR(ex, zk_ref, tol_e);
            EXPECT_NEAR(vxup, vrho_ref[0], tol_up);
            EXPECT_NEAR(vxdw, vrho_ref[1], tol_dw);

            double ex1 = 0.0;
            double vx1up = 0.0;
            double vx1dw = 0.0;
            XC_Functional::slater1_spin(rho, zeta, ex1, vx1up, vx1dw);
            EXPECT_NEAR(ex1, 1.5 * ex, tol_e);
            EXPECT_NEAR(vx1up, 1.5 * vxup, tol_up);
            EXPECT_NEAR(vx1dw, 1.5 * vxdw, tol_dw);

            if (std::abs(zeta) < 0.95)
            {
                const double h = 1.0e-6 * rho;
                const double rhoup = rho_spin[0];
                const double rhodw = rho_spin[1];

                const double rho_p = rho + h;
                const double zeta_up_p = (rhoup + h - rhodw) / rho_p;
                const double rho_m = rho - h;
                const double zeta_up_m = (rhoup - h - rhodw) / rho_m;
                double ex_p = 0.0;
                double ex_m = 0.0;
                double dummy1 = 0.0;
                double dummy2 = 0.0;
                XC_Functional::slater_spin(rho_p, zeta_up_p, ex_p, dummy1, dummy2);
                XC_Functional::slater_spin(rho_m, zeta_up_m, ex_m, dummy1, dummy2);
                const double fd_up = (rho_p * ex_p - rho_m * ex_m) / (2.0 * h);
                EXPECT_NEAR(vxup, fd_up, 1.0e-8 * std::abs(vxup));

                const double zeta_dw_p = (rhoup - (rhodw + h)) / rho_p;
                const double zeta_dw_m = (rhoup - (rhodw - h)) / rho_m;
                XC_Functional::slater_spin(rho_p, zeta_dw_p, ex_p, dummy1, dummy2);
                XC_Functional::slater_spin(rho_m, zeta_dw_m, ex_m, dummy1, dummy2);
                const double fd_dw = (rho_p * ex_p - rho_m * ex_m) / (2.0 * h);
                EXPECT_NEAR(vxdw, fd_dw, 1.0e-8 * std::abs(vxdw));
            }
        }
    }

    xc_func_end(&func);
}

TEST(XcLdaExchTest, RelativisticSlaterSatisfiesDerivativeAndNonRelativisticLimit)
{
    // Low-density limit (large rs => beta -> 0) approaches non-relativistic Slater exchange.
    const double large_rs = 200.0;
    double ex_rel = 0.0;
    double vx_rel = 0.0;
    double ex_nr = 0.0;
    double vx_nr = 0.0;
    XC_Functional::slater_rxc(large_rs, ex_rel, vx_rel);
    XC_Functional::slater(large_rs, ex_nr, vx_nr);
    EXPECT_NEAR(ex_rel, ex_nr, 1.0e-7 * std::abs(ex_nr));
    EXPECT_NEAR(vx_rel, vx_nr, 1.0e-7 * std::abs(vx_nr));

    // Exact variational relation: vx_rel(rs) = ex_rel(rs) - (rs / 3) * d(ex_rel)/drs.
    const std::vector<double> rs_values = {0.05, 0.2, 0.8, 2.0, 10.0};
    for (std::size_t i = 0; i < rs_values.size(); ++i)
    {
        const double rs = rs_values[i];
        XC_Functional::slater_rxc(rs, ex_rel, vx_rel);

        const double h = 1.0e-6 * rs;
        double ex_p = 0.0;
        double ex_m = 0.0;
        double unused_v = 0.0;
        const double rs_p = rs + h;
        const double rs_m = rs - h;
        XC_Functional::slater_rxc(rs_p, ex_p, unused_v);
        XC_Functional::slater_rxc(rs_m, ex_m, unused_v);
        const double dex_drs = (ex_p - ex_m) / (2.0 * h);
        const double fd_vx = ex_rel - (rs / 3.0) * dex_drs;
        EXPECT_NEAR(vx_rel, fd_vx, 1.0e-7 * std::abs(vx_rel));
    }

    // Non-positive density guard in slater_rxc_spin.
    double ex_zero = 1.0;
    double vup_zero = 1.0;
    double vdw_zero = 1.0;
    XC_Functional::slater_rxc_spin(0.0, 0.0, ex_zero, vup_zero, vdw_zero);
    EXPECT_DOUBLE_EQ(ex_zero, 0.0);
    EXPECT_DOUBLE_EQ(vup_zero, 0.0);
    EXPECT_DOUBLE_EQ(vdw_zero, 0.0);

    XC_Functional::slater_rxc_spin(-1.0, 0.3, ex_zero, vup_zero, vdw_zero);
    EXPECT_DOUBLE_EQ(ex_zero, 0.0);
    EXPECT_DOUBLE_EQ(vup_zero, 0.0);
    EXPECT_DOUBLE_EQ(vdw_zero, 0.0);
}

#include "../libxc_host.h"
#include "../xc_functional.h"

#include "gtest/gtest.h"
#include <cmath>
#include <stdexcept>
#include <string>
#include <vector>
#include <xc.h>
#include <xc_funcs.h>

namespace
{

double rho_from_rs(const double rs)
{
    const double rs3 = rs * rs * rs;
    return 3.0 / (4.0 * ModuleBase::PI * rs3);
}

void expect_radial_variational_derivative(void (*eval_fn)(const double &, double &, double &),
                                          const double rs,
                                          const double rel_tol)
{
    double ec = 0.0;
    double vc = 0.0;
    eval_fn(rs, ec, vc);

    const double h = 1.0e-6 * rs;
    const double rs_p = rs + h;
    const double rs_m = rs - h;
    double ec_p = 0.0;
    double ec_m = 0.0;
    double unused_v = 0.0;
    eval_fn(rs_p, ec_p, unused_v);
    eval_fn(rs_m, ec_m, unused_v);

    const double dec_drs = (ec_p - ec_m) / (2.0 * h);
    const double fd_vc = ec - (rs / 3.0) * dec_drs;
    const double tol = rel_tol * (std::abs(vc) + 1.0e-12);
    EXPECT_NEAR(vc, fd_vc, tol);
}

void eval_pw0(const double &rs, double &ec, double &vc)
{
    const int flag = 0;
    XC_Functional::pw(rs, flag, ec, vc);
}

void eval_pw1(const double &rs, double &ec, double &vc)
{
    const int flag = 1;
    XC_Functional::pw(rs, flag, ec, vc);
}

void eval_pz0(const double &rs, double &ec, double &vc)
{
    const int flag = 0;
    XC_Functional::pz(rs, flag, ec, vc);
}

void eval_pz1(const double &rs, double &ec, double &vc)
{
    const int flag = 1;
    XC_Functional::pz(rs, flag, ec, vc);
}

} // namespace

TEST(XcLdaCorrTest, UnpolarizedFunctionalsMatchLibxcAndVariationalDerivatives)
{
    xc_func_type fn_pw;
    xc_func_type fn_pz;
    xc_func_type fn_ob;
    xc_func_type fn_vwn;
    xc_func_type fn_hl;
    xc_func_type fn_gl;
    ASSERT_EQ(XC_Functional_Libxc::init_func_host(&fn_pw, XC_LDA_C_PW, XC_UNPOLARIZED), 0);
    ASSERT_EQ(XC_Functional_Libxc::init_func_host(&fn_pz, XC_LDA_C_PZ, XC_UNPOLARIZED), 0);
    ASSERT_EQ(XC_Functional_Libxc::init_func_host(&fn_ob, XC_LDA_C_OB_PZ, XC_UNPOLARIZED), 0);
    ASSERT_EQ(XC_Functional_Libxc::init_func_host(&fn_vwn, XC_LDA_C_VWN, XC_UNPOLARIZED), 0);
    ASSERT_EQ(XC_Functional_Libxc::init_func_host(&fn_hl, XC_LDA_C_HL, XC_UNPOLARIZED), 0);
    ASSERT_EQ(XC_Functional_Libxc::init_func_host(&fn_gl, XC_LDA_C_GL, XC_UNPOLARIZED), 0);

    const std::vector<double> rs_grid = {0.2, 0.5, 0.9, 1.5, 3.0, 10.0, 50.0};
    for (std::size_t i = 0; i < rs_grid.size(); ++i)
    {
        const double rs = rs_grid[i];
        const double rho = rho_from_rs(rs);

        double ec = 0.0;
        double vc = 0.0;
        double zk_ref = 0.0;
        double vrho_ref = 0.0;

        // PW92 (iflag = 0)
        XC_Functional::pw(rs, 0, ec, vc);
        xc_lda_exc_vxc(&fn_pw, 1, &rho, &zk_ref, &vrho_ref);
        EXPECT_NEAR(ec, zk_ref, 1.0e-11 * std::abs(zk_ref));
        EXPECT_NEAR(vc, vrho_ref, 1.0e-11 * std::abs(vrho_ref));

        // PZ81 (iflag = 0)
        XC_Functional::pz(rs, 0, ec, vc);
        xc_lda_exc_vxc(&fn_pz, 1, &rho, &zk_ref, &vrho_ref);
        EXPECT_NEAR(ec, zk_ref, 1.0e-11 * std::abs(zk_ref));
        EXPECT_NEAR(vc, vrho_ref, 1.0e-11 * std::abs(vrho_ref));

        // Ortiz-Ballone PZ (iflag = 1)
        XC_Functional::pz(rs, 1, ec, vc);
        xc_lda_exc_vxc(&fn_ob, 1, &rho, &zk_ref, &vrho_ref);
        EXPECT_NEAR(ec, zk_ref, 1.0e-11 * std::abs(zk_ref));
        EXPECT_NEAR(vc, vrho_ref, 1.0e-11 * std::abs(vrho_ref));

        // VWN5
        XC_Functional::vwn(rs, ec, vc);
        xc_lda_exc_vxc(&fn_vwn, 1, &rho, &zk_ref, &vrho_ref);
        EXPECT_NEAR(ec, zk_ref, 1.0e-11 * std::abs(zk_ref));
        EXPECT_NEAR(vc, vrho_ref, 1.0e-11 * std::abs(vrho_ref));

        // Hedin-Lundqvist (1971)
        XC_Functional::hl(rs, ec, vc);
        xc_lda_exc_vxc(&fn_hl, 1, &rho, &zk_ref, &vrho_ref);
        EXPECT_NEAR(ec, zk_ref, 1.0e-11 * std::abs(zk_ref));
        EXPECT_NEAR(vc, vrho_ref, 1.0e-11 * std::abs(vrho_ref));

        // Gunnarsson-Lundqvist (1976)
        XC_Functional::gl(rs, ec, vc);
        xc_lda_exc_vxc(&fn_gl, 1, &rho, &zk_ref, &vrho_ref);
        EXPECT_NEAR(ec, zk_ref, 1.0e-11 * std::abs(zk_ref));
        EXPECT_NEAR(vc, vrho_ref, 1.0e-11 * std::abs(vrho_ref));

        // Variational potential checks vc = ec - (rs/3) * dec/drs for every LDA correlation model.
        expect_radial_variational_derivative(&eval_pw0, rs, 1.0e-8);
        expect_radial_variational_derivative(&eval_pw1, rs, 1.0e-8);
        expect_radial_variational_derivative(&eval_pz0, rs, 1.0e-8);
        expect_radial_variational_derivative(&eval_pz1, rs, 1.0e-8);
        expect_radial_variational_derivative(&XC_Functional::pz_polarized, rs, 1.0e-8);
        expect_radial_variational_derivative(&XC_Functional::lyp, rs, 1.0e-8);
        expect_radial_variational_derivative(&XC_Functional::vwn, rs, 1.0e-8);
        // Wigner uses 5-digit published constants (8.89630 vs 0.707742 * 12.570 = 8.89631694).
        expect_radial_variational_derivative(&XC_Functional::wigner, rs, 5.0e-6);
        expect_radial_variational_derivative(&XC_Functional::hl, rs, 1.0e-8);
        expect_radial_variational_derivative(&XC_Functional::gl, rs, 1.0e-8);
    }

    // Also test pw(rs, iflag=1) in its low-density asymptotic regime rs > 100.
    expect_radial_variational_derivative(&eval_pw1, 120.0, 1.0e-8);

    xc_func_end(&fn_pw);
    xc_func_end(&fn_pz);
    xc_func_end(&fn_ob);
    xc_func_end(&fn_vwn);
    xc_func_end(&fn_hl);
    xc_func_end(&fn_gl);
}

TEST(XcLdaCorrTest, SpinPolarizedPwAndPzMatchLibxcAndSpinDerivatives)
{
    xc_func_type fn_pw_spn;
    xc_func_type fn_pz_spn;
    ASSERT_EQ(XC_Functional_Libxc::init_func_host(&fn_pw_spn, XC_LDA_C_PW, XC_POLARIZED), 0);
    ASSERT_EQ(XC_Functional_Libxc::init_func_host(&fn_pz_spn, XC_LDA_C_PZ, XC_POLARIZED), 0);

    const std::vector<double> rs_grid = {0.3, 0.8, 1.5, 4.0, 20.0};
    const std::vector<double> zetas = {-0.85, -0.3, 0.0, 0.25, 0.7, 1.0};

    for (std::size_t i = 0; i < rs_grid.size(); ++i)
    {
        const double rs = rs_grid[i];
        const double rho = rho_from_rs(rs);

        for (std::size_t j = 0; j < zetas.size(); ++j)
        {
            const double zeta = zetas[j];
            double rho_spin[2] = {0.5 * (1.0 + zeta) * rho, 0.5 * (1.0 - zeta) * rho};

            double ec_pw = 0.0;
            double vup_pw = 0.0;
            double vdw_pw = 0.0;
            XC_Functional::pw_spin(rs, zeta, ec_pw, vup_pw, vdw_pw);

            double zk_pw = 0.0;
            double vrho_pw[2] = {0.0, 0.0};
            xc_lda_exc_vxc(&fn_pw_spn, 1, rho_spin, &zk_pw, vrho_pw);
            // Table I f''(0) = 1.709921 agrees with exact 4/(9*(2^(1/3)-1)) to ~4e-8.
            EXPECT_NEAR(ec_pw, zk_pw, 1.0e-7 * std::abs(zk_pw));
            EXPECT_NEAR(vup_pw, vrho_pw[0], 1.0e-6 * std::abs(vrho_pw[0]));
            if (zeta < 1.0)
            {
                EXPECT_NEAR(vdw_pw, vrho_pw[1], 1.0e-6 * std::abs(vrho_pw[1]));
            }

            double ec_pz = 0.0;
            double vup_pz = 0.0;
            double vdw_pz = 0.0;
            XC_Functional::pz_spin(rs, zeta, ec_pz, vup_pz, vdw_pz);

            double zk_pz = 0.0;
            double vrho_pz[2] = {0.0, 0.0};
            xc_lda_exc_vxc(&fn_pz_spn, 1, rho_spin, &zk_pz, vrho_pz);
            EXPECT_NEAR(ec_pz, zk_pz, 1.0e-9 * std::abs(zk_pz));
            EXPECT_NEAR(vup_pz, vrho_pz[0], 1.0e-9 * std::abs(vrho_pz[0]));
            if (zeta < 1.0)
            {
                EXPECT_NEAR(vdw_pz, vrho_pz[1], 1.0e-9 * std::abs(vrho_pz[1]));
            }

            // Finite-difference check on (rho_up, rho_dw) -> rho * ec(rs(rho), zeta).
            if (std::abs(zeta) < 0.9)
            {
                const double h = 1.0e-6 * rho;
                const double rhoup = rho_spin[0];
                const double rhodw = rho_spin[1];
                const double one_third = 1.0 / 3.0;

                const double rho_p = rho + h;
                const double rho_m = rho - h;
                const double rs_p_arg = 3.0 / (4.0 * ModuleBase::PI * rho_p);
                const double rs_m_arg = 3.0 / (4.0 * ModuleBase::PI * rho_m);
                const double rs_p = std::pow(rs_p_arg, one_third);
                const double rs_m = std::pow(rs_m_arg, one_third);

                const double z_up_p = (rhoup + h - rhodw) / rho_p;
                const double z_up_m = (rhoup - h - rhodw) / rho_m;
                double e_p = 0.0;
                double e_m = 0.0;
                double u1 = 0.0;
                double u2 = 0.0;
                XC_Functional::pw_spin(rs_p, z_up_p, e_p, u1, u2);
                XC_Functional::pw_spin(rs_m, z_up_m, e_m, u1, u2);
                const double fd_vup_pw = (rho_p * e_p - rho_m * e_m) / (2.0 * h);
                EXPECT_NEAR(vup_pw, fd_vup_pw, 1.0e-8 * std::abs(vup_pw));

                const double z_dw_p = (rhoup - (rhodw + h)) / rho_p;
                const double z_dw_m = (rhoup - (rhodw - h)) / rho_m;
                XC_Functional::pw_spin(rs_p, z_dw_p, e_p, u1, u2);
                XC_Functional::pw_spin(rs_m, z_dw_m, e_m, u1, u2);
                const double fd_vdw_pw = (rho_p * e_p - rho_m * e_m) / (2.0 * h);
                EXPECT_NEAR(vdw_pw, fd_vdw_pw, 1.0e-8 * std::abs(vdw_pw));
            }
        }
    }

    xc_func_end(&fn_pw_spn);
    xc_func_end(&fn_pz_spn);
}

TEST(XcLdaCorrTest, LdaWrapperZeroPolarizationConsistency)
{
    const std::string xc_name = "PWLDA";
    XC_Functional::ScopedType guard(xc_name);

    const double rho = 0.42;
    double exc = 0.0;
    double vxc = 0.0;
    XC_Functional::xc(rho, exc, vxc);

    double exc_spn = 0.0;
    double vup = 0.0;
    double vdw = 0.0;
    XC_Functional::xc_spin(rho, 0.0, exc_spn, vup, vdw);

    EXPECT_NEAR(exc, exc_spn, 1.0e-12 * std::abs(exc));
    EXPECT_NEAR(vxc, vup, 1.0e-12 * std::abs(vxc));
    EXPECT_NEAR(vxc, vdw, 1.0e-12 * std::abs(vxc));
}

TEST(XcLdaCorrTest, LdaWrapperPbe0AppliesHybridAlphaWeight)
{
    const std::string xc_name = "PBE0";
    XC_Functional::ScopedType guard(xc_name);
    const double alpha = 0.35;
    XC_Functional::set_hybrid_alpha(alpha);
    const double dft_exch_weight = 1.0 - alpha;

    const double rs = 1.25;
    const double rho = rho_from_rs(rs);

    double exc = 0.0;
    double vxc = 0.0;
    XC_Functional::xc(rho, exc, vxc);

    double ex_ref = 0.0;
    double vx_ref = 0.0;
    double ec_ref = 0.0;
    double vc_ref = 0.0;
    XC_Functional::slater(rs, ex_ref, vx_ref);
    XC_Functional::pw(rs, 0, ec_ref, vc_ref);
    const double exc_expected = dft_exch_weight * ex_ref + ec_ref;
    const double vxc_expected = dft_exch_weight * vx_ref + vc_ref;
    EXPECT_NEAR(exc, exc_expected, 1.0e-12 * std::abs(exc_expected));
    EXPECT_NEAR(vxc, vxc_expected, 1.0e-12 * std::abs(vxc_expected));

    const double zeta = 0.4;
    double exc_spn = 0.0;
    double vup = 0.0;
    double vdw = 0.0;
    XC_Functional::xc_spin(rho, zeta, exc_spn, vup, vdw);

    double ex_spn = 0.0;
    double vxup = 0.0;
    double vxdw = 0.0;
    double ec_spn = 0.0;
    double vcup = 0.0;
    double vcdw = 0.0;
    XC_Functional::slater_spin(rho, zeta, ex_spn, vxup, vxdw);
    XC_Functional::pw_spin(rs, zeta, ec_spn, vcup, vcdw);
    const double exc_spn_expected = dft_exch_weight * ex_spn + ec_spn;
    const double vup_expected = dft_exch_weight * vxup + vcup;
    const double vdw_expected = dft_exch_weight * vxdw + vcdw;
    EXPECT_NEAR(exc_spn, exc_spn_expected, 1.0e-12 * std::abs(exc_spn_expected));
    EXPECT_NEAR(vup, vup_expected, 1.0e-12 * std::abs(vup_expected));
    EXPECT_NEAR(vdw, vdw_expected, 1.0e-12 * std::abs(vdw_expected));
}

TEST(XcLdaCorrTest, LdaWrapperSpinThrowsOnUnsupportedFunctional)
{
    const std::string xc_name = "BLYP";
    XC_Functional::ScopedType guard(xc_name);

    const double rho = 0.42;
    const double zeta = 0.2;
    double exc = 0.0;
    double vup = 0.0;
    double vdw = 0.0;
    EXPECT_THROW(XC_Functional::xc_spin(rho, zeta, exc, vup, vdw), std::domain_error);
}

#include "../libxc_host.h"
#include "../xc_functional.h"
#include "source_base/constants.h"

#include "gtest/gtest.h"
#include <cmath>
#include <vector>
#include <xc.h>
#include <xc_funcs.h>

namespace
{

double wigner_seitz_rs(const double rho)
{
    const double arg = 3.0 / (4.0 * ModuleBase::PI * rho);
    return std::cbrt(arg);
}

void expect_corr_partial_derivatives(
    void (*eval_fn)(const double &, const double &, double &, double &, double &),
    const double rho,
    const double grho,
    const double rel_tol)
{
    double sc = 0.0;
    double v1c = 0.0;
    double v2c = 0.0;
    eval_fn(rho, grho, sc, v1c, v2c);

    const double h_rho = 1.0e-5 * rho;
    const double rho_p = rho + h_rho;
    const double rho_m = rho - h_rho;
    double sc_rp = 0.0;
    double sc_rm = 0.0;
    double unused1 = 0.0;
    double unused2 = 0.0;
    eval_fn(rho_p, grho, sc_rp, unused1, unused2);
    eval_fn(rho_m, grho, sc_rm, unused1, unused2);
    const double fd_v1c = (sc_rp - sc_rm) / (2.0 * h_rho);
    const double tol_v1 = rel_tol * (std::abs(v1c) + 1.0e-10);
    EXPECT_NEAR(v1c, fd_v1c, tol_v1);

    const double h_g = 1.0e-4 * grho;
    const double grho_p = grho + h_g;
    const double grho_m = grho - h_g;
    double sc_gp = 0.0;
    double sc_gm = 0.0;
    eval_fn(rho, grho_p, sc_gp, unused1, unused2);
    eval_fn(rho, grho_m, sc_gm, unused1, unused2);
    const double fd_v2c = 2.0 * (sc_gp - sc_gm) / (2.0 * h_g);
    const double tol_v2 = rel_tol * (std::abs(v2c) + 1.0e-10);
    EXPECT_NEAR(v2c, fd_v2c, tol_v2);
}

void eval_p86_ref(const double &rho, const double &grho, double &sc, double &v1c, double &v2c)
{
    XC_Functional::perdew86(rho, grho, sc, v1c, v2c);
}

void eval_pbec0(const double &rho, const double &grho, double &sc, double &v1c, double &v2c)
{
    const int flag = 0;
    XC_Functional::pbec(rho, grho, flag, sc, v1c, v2c);
}

void eval_pbec1(const double &rho, const double &grho, double &sc, double &v1c, double &v2c)
{
    const int flag = 1;
    XC_Functional::pbec(rho, grho, flag, sc, v1c, v2c);
}

} // namespace

TEST(XcGgaCorrTest, UnpolarizedP86Pw91PbeAndGlypMatchLibxcAndDerivatives)
{
    xc_func_type fn_pz;
    xc_func_type fn_pw;
    xc_func_type fn_pw_mod;
    xc_func_type fn_p86;
    xc_func_type fn_pw91;
    xc_func_type fn_pbe;
    xc_func_type fn_pbesol;
    xc_func_type fn_lyp;

    ASSERT_EQ(XC_Functional_Libxc::init_func_host(&fn_pz, XC_LDA_C_PZ, XC_UNPOLARIZED), 0);
    ASSERT_EQ(XC_Functional_Libxc::init_func_host(&fn_pw, XC_LDA_C_PW, XC_UNPOLARIZED), 0);
    ASSERT_EQ(XC_Functional_Libxc::init_func_host(&fn_pw_mod, XC_LDA_C_PW_MOD, XC_UNPOLARIZED), 0);
    ASSERT_EQ(XC_Functional_Libxc::init_func_host(&fn_p86, XC_GGA_C_P86, XC_UNPOLARIZED), 0);
    ASSERT_EQ(XC_Functional_Libxc::init_func_host(&fn_pw91, XC_GGA_C_PW91, XC_UNPOLARIZED), 0);
    ASSERT_EQ(XC_Functional_Libxc::init_func_host(&fn_pbe, XC_GGA_C_PBE, XC_UNPOLARIZED), 0);
    ASSERT_EQ(XC_Functional_Libxc::init_func_host(&fn_pbesol, XC_GGA_C_PBE_SOL, XC_UNPOLARIZED), 0);
    ASSERT_EQ(XC_Functional_Libxc::init_func_host(&fn_lyp, XC_GGA_C_LYP, XC_UNPOLARIZED), 0);

    const std::vector<double> densities = {0.088, 0.5, 1.7, 5.0};
    const std::vector<double> grad_sqs = {0.05, 0.8, 12.0};

    for (std::size_t i = 0; i < densities.size(); ++i)
    {
        const double rho = densities[i];
        const double rs = wigner_seitz_rs(rho);

        double zk_pz = 0.0;
        double vrho_pz = 0.0;
        double zk_pw = 0.0;
        double vrho_pw = 0.0;
        double zk_pw_mod = 0.0;
        double vrho_pw_mod = 0.0;
        xc_lda_exc_vxc(&fn_pz, 1, &rho, &zk_pz, &vrho_pz);
        xc_lda_exc_vxc(&fn_pw, 1, &rho, &zk_pw, &vrho_pw);
        xc_lda_exc_vxc(&fn_pw_mod, 1, &rho, &zk_pw_mod, &vrho_pw_mod);

        double ec_lyp_lda = 0.0;
        double vc_lyp_lda = 0.0;
        XC_Functional::lyp(rs, ec_lyp_lda, vc_lyp_lda);

        for (std::size_t j = 0; j < grad_sqs.size(); ++j)
        {
            const double grho = grad_sqs[j];
            double sc = 0.0;
            double v1c = 0.0;
            double v2c = 0.0;
            double zk_gga = 0.0;
            double vrho_gga = 0.0;
            double vsigma_gga = 0.0;

            // Perdew86: uses f_tilde = 0.192 (Eq. 9) vs LibXC 1.745 * 0.11 = 0.19195 (2.6e-4 diff in Phi,
            // up to ~3.1e-3 in exp(-Phi) at rho = 0.088, grho = 12 where Phi ~ 11.7).
            XC_Functional::perdew86(rho, grho, sc, v1c, v2c);
            xc_gga_exc_vxc(&fn_p86, 1, &rho, &grho, &zk_gga, &vrho_gga, &vsigma_gga);
            const double sc_p86 = rho * (zk_gga - zk_pz);
            const double v1c_p86 = vrho_gga - vrho_pz;
            const double v2c_p86 = 2.0 * vsigma_gga;
            const double tol_p86_s = 5.0e-3 * std::abs(sc_p86) + 1.0e-10;
            const double tol_p86_v1 = 5.0e-3 * std::abs(v1c_p86) + 1.0e-8;
            const double tol_p86_v2 = 5.0e-3 * std::abs(v2c_p86) + 1.0e-10;
            EXPECT_NEAR(sc, sc_p86, tol_p86_s);
            EXPECT_NEAR(v1c, v1c_p86, tol_p86_v1);
            EXPECT_NEAR(v2c, v2c_p86, tol_p86_v2);
            expect_corr_partial_derivatives(&eval_p86_ref, rho, grho, 5.0e-6);

            // PW91 correlation (ggac): LibXC XC_GGA_C_PW91 uses XC_LDA_C_PW as its baseline.
            // Prior to LibXC 7.2.0 (LibXC issue #636 / MR !841), XC_GGA_C_PW91 omitted a denominator term
            // in the Pade form of C_xc(rs), shifting sc/v1c/v2c by up to ~1.1e-3.
#if (XC_MAJOR_VERSION > 7) || (XC_MAJOR_VERSION == 7 && XC_MINOR_VERSION >= 2)
            constexpr double rel_tol_pw91 = 2.0e-4;
#else
            constexpr double rel_tol_pw91 = 2.5e-3;
#endif
            XC_Functional::ggac(rho, grho, sc, v1c, v2c);
            xc_gga_exc_vxc(&fn_pw91, 1, &rho, &grho, &zk_gga, &vrho_gga, &vsigma_gga);
            const double sc_pw91 = rho * (zk_gga - zk_pw);
            const double v1c_pw91 = vrho_gga - vrho_pw;
            const double v2c_pw91 = 2.0 * vsigma_gga;
            const double tol_pw91_s = rel_tol_pw91 * std::abs(sc_pw91) + 1.0e-8;
            const double tol_pw91_v1 = rel_tol_pw91 * std::abs(v1c_pw91) + 1.0e-8;
            const double tol_pw91_v2 = rel_tol_pw91 * std::abs(v2c_pw91) + 1.0e-8;
            EXPECT_NEAR(sc, sc_pw91, tol_pw91_s);
            EXPECT_NEAR(v1c, v1c_pw91, tol_pw91_v1);
            EXPECT_NEAR(v2c, v2c_pw91, tol_pw91_v2);
            expect_corr_partial_derivatives(&XC_Functional::ggac, rho, grho, 5.0e-6);

            // PBE and PBEsol correlation (pbec, iflag = 0 and 1)
            const int flag_pbe = 0;
            XC_Functional::pbec(rho, grho, flag_pbe, sc, v1c, v2c);
            xc_gga_exc_vxc(&fn_pbe, 1, &rho, &grho, &zk_gga, &vrho_gga, &vsigma_gga);
            const double sc_pbe = rho * (zk_gga - zk_pw_mod);
            const double v1c_pbe = vrho_gga - vrho_pw_mod;
            const double v2c_pbe = 2.0 * vsigma_gga;
            const double tol_pbe_s = 1.0e-4 * std::abs(sc_pbe) + 1.0e-9;
            const double tol_pbe_v1 = 1.0e-4 * std::abs(v1c_pbe) + 1.0e-9;
            const double tol_pbe_v2 = 1.0e-4 * std::abs(v2c_pbe) + 1.0e-9;
            EXPECT_NEAR(sc, sc_pbe, tol_pbe_s);
            EXPECT_NEAR(v1c, v1c_pbe, tol_pbe_v1);
            EXPECT_NEAR(v2c, v2c_pbe, tol_pbe_v2);
            expect_corr_partial_derivatives(&eval_pbec0, rho, grho, 5.0e-6);

            const int flag_pbesol = 1;
            XC_Functional::pbec(rho, grho, flag_pbesol, sc, v1c, v2c);
            xc_gga_exc_vxc(&fn_pbesol, 1, &rho, &grho, &zk_gga, &vrho_gga, &vsigma_gga);
            const double sc_pbesol = rho * (zk_gga - zk_pw_mod);
            const double v1c_pbesol = vrho_gga - vrho_pw_mod;
            const double v2c_pbesol = 2.0 * vsigma_gga;
            const double tol_sol_s = 1.0e-4 * std::abs(sc_pbesol) + 1.0e-9;
            const double tol_sol_v1 = 1.0e-4 * std::abs(v1c_pbesol) + 1.0e-9;
            const double tol_sol_v2 = 1.0e-4 * std::abs(v2c_pbesol) + 1.0e-9;
            EXPECT_NEAR(sc, sc_pbesol, tol_sol_s);
            EXPECT_NEAR(v1c, v1c_pbesol, tol_sol_v1);
            EXPECT_NEAR(v2c, v2c_pbesol, tol_sol_v2);
            expect_corr_partial_derivatives(&eval_pbec1, rho, grho, 5.0e-6);

            // Closed-shell LYP: homogeneous lyp(rs) + gradient glyp(rho, grho) == LibXC XC_GGA_C_LYP.
            XC_Functional::glyp(rho, grho, sc, v1c, v2c);
            xc_gga_exc_vxc(&fn_lyp, 1, &rho, &grho, &zk_gga, &vrho_gga, &vsigma_gga);
            const double total_lyp_e = rho * ec_lyp_lda + sc;
            const double total_lyp_v1 = vc_lyp_lda + v1c;
            const double ref_lyp_e = rho * zk_gga;
            const double ref_lyp_v2 = 2.0 * vsigma_gga;
            const double tol_lyp_e = 1.0e-10 * std::abs(ref_lyp_e) + 1.0e-14;
            const double tol_lyp_v1 = 1.0e-10 * std::abs(vrho_gga) + 1.0e-14;
            const double tol_lyp_v2 = 1.0e-10 * std::abs(ref_lyp_v2) + 1.0e-14;
            EXPECT_NEAR(total_lyp_e, ref_lyp_e, tol_lyp_e);
            EXPECT_NEAR(total_lyp_v1, vrho_gga, tol_lyp_v1);
            EXPECT_NEAR(v2c, ref_lyp_v2, tol_lyp_v2);
            expect_corr_partial_derivatives(&XC_Functional::glyp, rho, grho, 5.0e-6);
        }

        // Zero-gradient behavior: sc == 0, v1c == 0, and finite v2c (no 0/0 division).
        const double zero_grad = 0.0;
        double sc_z = 1.0;
        double v1_z = 1.0;
        double v2_z = 0.0;
        XC_Functional::perdew86(rho, zero_grad, sc_z, v1_z, v2_z);
        EXPECT_DOUBLE_EQ(sc_z, 0.0);
        EXPECT_DOUBLE_EQ(v1_z, 0.0);
        EXPECT_TRUE(std::isfinite(v2_z));

        XC_Functional::ggac(rho, zero_grad, sc_z, v1_z, v2_z);
        EXPECT_DOUBLE_EQ(sc_z, 0.0);
        EXPECT_DOUBLE_EQ(v1_z, 0.0);
        EXPECT_TRUE(std::isfinite(v2_z));

        XC_Functional::glyp(rho, zero_grad, sc_z, v1_z, v2_z);
        EXPECT_DOUBLE_EQ(sc_z, 0.0);
        EXPECT_DOUBLE_EQ(v1_z, 0.0);
        EXPECT_TRUE(std::isfinite(v2_z));

        const int zero_flag_pbe = 0;
        XC_Functional::pbec(rho, zero_grad, zero_flag_pbe, sc_z, v1_z, v2_z);
        EXPECT_DOUBLE_EQ(sc_z, 0.0);
        EXPECT_DOUBLE_EQ(v1_z, 0.0);
        EXPECT_TRUE(std::isfinite(v2_z));

        const int zero_flag_pbesol = 1;
        XC_Functional::pbec(rho, zero_grad, zero_flag_pbesol, sc_z, v1_z, v2_z);
        EXPECT_DOUBLE_EQ(sc_z, 0.0);
        EXPECT_DOUBLE_EQ(v1_z, 0.0);
        EXPECT_TRUE(std::isfinite(v2_z));
    }

    xc_func_end(&fn_pz);
    xc_func_end(&fn_pw);
    xc_func_end(&fn_pw_mod);
    xc_func_end(&fn_p86);
    xc_func_end(&fn_pw91);
    xc_func_end(&fn_pbe);
    xc_func_end(&fn_pbesol);
    xc_func_end(&fn_lyp);
}

TEST(XcGgaCorrTest, SpinPolarizedPerdew86AndPbecSpinSatisfySymmetryAndDerivatives)
{
    const std::vector<double> densities = {0.12, 0.8, 2.5};
    const std::vector<double> polarizations = {-0.75, -0.3, 0.0, 0.4, 0.85};
    const std::vector<double> grad_sqs = {0.06, 1.5, 16.0};

    for (std::size_t i = 0; i < densities.size(); ++i)
    {
        const double rho = densities[i];
        for (std::size_t k = 0; k < grad_sqs.size(); ++k)
        {
            const double grho = grad_sqs[k];

            // At zeta = 0, perdew86_spin equals unpolarized perdew86.
            double sc_unp = 0.0;
            double v1_unp = 0.0;
            double v2_unp = 0.0;
            XC_Functional::perdew86(rho, grho, sc_unp, v1_unp, v2_unp);

            double sc_z0 = 0.0;
            double v1up_z0 = 0.0;
            double v1dw_z0 = 0.0;
            double v2_z0 = 0.0;
            XC_Functional::perdew86_spin(rho, 0.0, grho, sc_z0, v1up_z0, v1dw_z0, v2_z0);
            const double tol_z0 = 1.0e-13 * std::abs(sc_unp) + 1.0e-15;
            EXPECT_NEAR(sc_z0, sc_unp, tol_z0);
            EXPECT_NEAR(v1up_z0, v1_unp, 1.0e-12);
            EXPECT_NEAR(v1dw_z0, v1_unp, 1.0e-12);
            EXPECT_NEAR(v2_z0, v2_unp, 1.0e-12);

            // Full spin polarization boundary (zeta = +1 and zeta = -1): d(+/-1) = 2^(1/3), no 0^(-1/3) NaN.
            double sc_fp_pos = 0.0;
            double v1up_fp_pos = 0.0;
            double v1dw_fp_pos = 0.0;
            double v2_fp_pos = 0.0;
            XC_Functional::perdew86_spin(rho, 1.0, grho, sc_fp_pos, v1up_fp_pos, v1dw_fp_pos, v2_fp_pos);

            double sc_fp_neg = 0.0;
            double v1up_fp_neg = 0.0;
            double v1dw_fp_neg = 0.0;
            double v2_fp_neg = 0.0;
            XC_Functional::perdew86_spin(rho, -1.0, grho, sc_fp_neg, v1up_fp_neg, v1dw_fp_neg, v2_fp_neg);

            EXPECT_TRUE(std::isfinite(sc_fp_pos));
            EXPECT_TRUE(std::isfinite(v1up_fp_pos));
            EXPECT_TRUE(std::isfinite(v1dw_fp_pos));
            EXPECT_TRUE(std::isfinite(v2_fp_pos));
            EXPECT_DOUBLE_EQ(sc_fp_pos, sc_fp_neg);
            EXPECT_DOUBLE_EQ(v1up_fp_pos, v1dw_fp_neg);
            EXPECT_DOUBLE_EQ(v1dw_fp_pos, v1up_fp_neg);
            EXPECT_DOUBLE_EQ(v2_fp_pos, v2_fp_neg);

            const double two_cbrt = std::cbrt(2.0);
            const double expected_sc_fp = sc_unp / two_cbrt;
            const double expected_v1up_fp = v1_unp / two_cbrt;
            const double expected_v1dw_fp = expected_v1up_fp + (5.0 / (6.0 * rho)) * sc_fp_pos;
            const double expected_v2_fp = v2_unp / two_cbrt;
            const double tol_fp = 1.0e-13 * std::abs(sc_unp) + 1.0e-15;
            EXPECT_NEAR(sc_fp_pos, expected_sc_fp, tol_fp);
            EXPECT_NEAR(v1up_fp_pos, expected_v1up_fp, 1.0e-12);
            EXPECT_NEAR(v1dw_fp_pos, expected_v1dw_fp, 1.0e-12);
            EXPECT_NEAR(v2_fp_pos, expected_v2_fp, 1.0e-13);

            for (std::size_t j = 0; j < polarizations.size(); ++j)
            {
                const double zeta = polarizations[j];
                const double neg_zeta = -zeta;

                double sc = 0.0;
                double v1cup = 0.0;
                double v1cdw = 0.0;
                double v2c = 0.0;
                XC_Functional::perdew86_spin(rho, zeta, grho, sc, v1cup, v1cdw, v2c);

                double sc_flip = 0.0;
                double v1up_flip = 0.0;
                double v1dw_flip = 0.0;
                double v2_flip = 0.0;
                XC_Functional::perdew86_spin(rho, neg_zeta, grho, sc_flip, v1up_flip, v1dw_flip, v2_flip);
                EXPECT_NEAR(sc, sc_flip, 1.0e-14);
                EXPECT_NEAR(v1cup, v1dw_flip, 1.0e-13);
                EXPECT_NEAR(v1cdw, v1up_flip, 1.0e-13);
                EXPECT_NEAR(v2c, v2_flip, 1.0e-14);

                // Central finite-difference check wrt rhoup, rhodw, and grho.
                const double rhoup = 0.5 * (1.0 + zeta) * rho;
                const double rhodw = 0.5 * (1.0 - zeta) * rho;
                const double h = 1.0e-5 * rho;
                const double rho_p = rho + h;
                const double rho_m = rho - h;
                const double z_up_p = (rhoup + h - rhodw) / rho_p;
                const double z_up_m = (rhoup - h - rhodw) / rho_m;
                const double z_dw_p = (rhoup - (rhodw + h)) / rho_p;
                const double z_dw_m = (rhoup - (rhodw - h)) / rho_m;

                double sc_p = 0.0;
                double sc_m = 0.0;
                double u1 = 0.0;
                double u2 = 0.0;
                double u3 = 0.0;
                XC_Functional::perdew86_spin(rho_p, z_up_p, grho, sc_p, u1, u2, u3);
                XC_Functional::perdew86_spin(rho_m, z_up_m, grho, sc_m, u1, u2, u3);
                const double fd_up = (sc_p - sc_m) / (2.0 * h);
                const double tol_up = 5.0e-6 * (std::abs(v1cup) + 1.0e-9);
                EXPECT_NEAR(v1cup, fd_up, tol_up);

                XC_Functional::perdew86_spin(rho_p, z_dw_p, grho, sc_p, u1, u2, u3);
                XC_Functional::perdew86_spin(rho_m, z_dw_m, grho, sc_m, u1, u2, u3);
                const double fd_dw = (sc_p - sc_m) / (2.0 * h);
                const double tol_dw = 5.0e-6 * (std::abs(v1cdw) + 1.0e-9);
                EXPECT_NEAR(v1cdw, fd_dw, tol_dw);

                const double h_g = 1.0e-4 * grho;
                const double grho_p = grho + h_g;
                const double grho_m = grho - h_g;
                XC_Functional::perdew86_spin(rho, zeta, grho_p, sc_p, u1, u2, u3);
                XC_Functional::perdew86_spin(rho, zeta, grho_m, sc_m, u1, u2, u3);
                const double fd_v2 = 2.0 * (sc_p - sc_m) / (2.0 * h_g);
                const double tol_v2 = 5.0e-6 * (std::abs(v2c) + 1.0e-9);
                EXPECT_NEAR(v2c, fd_v2, tol_v2);

                // pbec_spin spin-flip symmetry check.
                const int pbe_flag = 1;
                XC_Functional::pbec_spin(rho, zeta, grho, pbe_flag, sc, v1cup, v1cdw, v2c);
                XC_Functional::pbec_spin(rho, neg_zeta, grho, pbe_flag, sc_flip, v1up_flip, v1dw_flip, v2_flip);
                EXPECT_NEAR(sc, sc_flip, 1.0e-14);
                EXPECT_NEAR(v1cup, v1dw_flip, 1.0e-13);
                EXPECT_NEAR(v1cdw, v1up_flip, 1.0e-13);
                EXPECT_NEAR(v2c, v2_flip, 1.0e-14);
            }
        }
    }
}

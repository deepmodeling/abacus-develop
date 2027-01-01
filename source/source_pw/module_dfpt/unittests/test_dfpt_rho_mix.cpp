// Serial unit tests of the DFPT_Rho response-mixing family (the mix_drho
// stack inside dfpt_rho.cpp; named after the companion source split
// dfpt_rho_mix.cpp in #8262): plain first/second-step combinations and the residual formula, the
// Kerker preconditioned first step, the stiff-model stabilization, and
// the Modified-Broyden convergence and fresh-q reset regressions.

#include "gtest/gtest.h"

#include "dfpt_test_tool.h"
#include "source_base/constants.h"
#include "source_base/matrix.h"
#include "source_basis/module_pw/pw_basis.h"
#include "source_basis/module_pw/pw_basis_k.h"
#include "source_cell/qlist.h"
#include "source_cell/unitcell.h"
#include "source_psi/psi.h"
#include "source_pw/module_dfpt/dfpt_kq_basis.h"
#include "source_pw/module_dfpt/dfpt_pw_data.h"
#include "source_pw/module_dfpt/dfpt_rho.h"

#include <cmath>
#include <complex>
#include <iomanip>
#include <vector>

class DFPTRhoMixTest : public ::testing::Test
{
  protected:
    ModuleBase::Matrix3 latvec_;
    UnitCell ucell_;
    ModulePW::PW_Basis pw_rho_;
    ModulePW::PW_Basis_K pw_wfc_;
    ModuleDFPT::DFPT_KQ_Basis kq_;
    ModuleCell::QList qlist_;
    ModuleDFPT::DFPT_PW_Data data_;
    ModuleBase::Vector3<double> q_cart_;
    ModuleDFPT::DFPT_Rho rho_;

    static const int nbands_ = 2;

    // default (k, q) of this file: q is generic and k = -q so k+q = 0
    const ModuleBase::Vector3<double> k_d_{-0.13, 0.0, -0.07};
    const ModuleBase::Vector3<double> q_d_{0.13, 0.0, 0.07};

    void SetUp() override
    {
        dfpt_test::setup_cell(ucell_, latvec_);
        SetupRho(k_d_, q_d_);
    }

    void TearDown() override
    {
        delete[] ucell_.atoms;
        ucell_.atoms = nullptr;
    }

    // (re)initialize the bases and the plain rho mixer for a given (k, q)
    void SetupRho(const ModuleBase::Vector3<double> &k_d, const ModuleBase::Vector3<double> &q_d)
    {
        dfpt_test::setup_bases(pw_rho_, pw_wfc_, qlist_, data_, ucell_, k_d, q_d, nbands_, q_cart_);
        const int ik = 0;
        kq_.init(&pw_wfc_, &pw_rho_, q_cart_, ik);
        rho_.init({1, pw_rho_.nrxx, &pw_rho_, &pw_wfc_, ucell_.G, std::string("rho_plain"), 0.4, 0.0});
    }

    void CheckKerkerHead(ModulePW::PW_Basis &grid, const double side)
    {
        const int iq = 0;
        const int spin = 0;
        const int nspin = 1;
        const int nk = 1;
        data_.init(&qlist_, nk, nbands_, pw_wfc_.npwk_max, grid.nrxx, nspin, ucell_.nat, nullptr);
        const int ig_zero = grid.ig_gge0;
        ASSERT_GE(ig_zero, 0);
        ASSERT_LT(ig_zero, grid.npw);
        const double beta = 0.4;
        const int no_history = 0;
        const double long_wave = 5.0e-7;
        const double threshold = 1.0e-10;
        const double inside = std::nextafter(threshold, 0.0);
        const double outside = std::nextafter(threshold, 1.0);
        std::vector<std::complex<double>> drho_g(grid.npw);
        drho_g[ig_zero] = std::complex<double>(1.0, -0.5);
        for (const double qx : {0.0, inside, -inside, threshold, -threshold, outside, -outside, long_wave, -long_wave})
        {
            // Choose a^2 = |q|^2 for finite waves, giving a G=0 weight of one half.
            const double q_cart = (qx == 0.0 ? long_wave : qx) / side;
            const double screen2 = q_cart * q_cart;
            const ModuleDFPT::DFPT_Rho::Config cfg = {
                nspin, grid.nrxx, &grid, nullptr, grid.G, "rho_kerker", beta, screen2, no_history};
            ModuleDFPT::DFPT_Rho mixer;
            mixer.init(cfg);
            qlist_.kvec_d[iq] = ModuleBase::Vector3<double>(qx, 0.0, 0.0);
            data_.set_drho_g(iq, spin, drho_g);
            mixer.mix_drho(iq, data_);
            const std::vector<std::complex<double>> mixed = data_.get_drho_g(iq, spin);
            ASSERT_EQ(mixed.size(), drho_g.size());
            const double weight = std::abs(qx) < threshold ? 0.0 : 0.5;
            const std::complex<double> head = beta * weight * drho_g[ig_zero];
            const std::complex<double> error = mixed[ig_zero] - head;
            const double discrepancy = std::abs(error);
            EXPECT_LT(discrepancy, 1.0e-14) << "lat0=" << grid.lat0 << " qx=" << std::setprecision(17) << qx;
        }
    }

    static std::vector<std::complex<double>> model_density(
        const std::vector<std::complex<double>> &drho_in, const std::vector<std::complex<double>> &target,
        const std::vector<double> &slope)
    {
        std::vector<std::complex<double>> drho_out(target.size());
        for (size_t ig = 0; ig < target.size(); ++ig)
        {
            drho_out[ig] = slope[ig] * drho_in[ig] + (1.0 - slope[ig]) * target[ig];
        }
        return drho_out;
    }
};

TEST_F(DFPTRhoMixTest, MixDrhoFirstStepIsScaledOutput)
{
    const int npw_kq = kq_.get_npwk();
    const unsigned pw_seed = 1651368103u;
    const psi::Psi<std::complex<double>> psi = dfpt_test::sample_states(pw_wfc_, npw_kq, nbands_, data_, pw_seed);
    ModuleBase::matrix wg(1, nbands_);
    wg(0, 0) = 1.0;
    wg(0, 1) = 0.0;

    rho_.compute_drho(psi, wg, 0, data_);
    const std::vector<std::complex<double>> out = data_.get_drho_g(0, 0);
    rho_.mix_drho(0, data_);
    const std::vector<std::complex<double>> mixed = data_.get_drho_g(0, 0);
    ASSERT_EQ(mixed.size(), out.size());
    for (int ig = 0; ig < pw_rho_.npw; ++ig)
    {
        EXPECT_NEAR(mixed[ig].real(), 0.4 * out[ig].real(), 1.0e-12);
        EXPECT_NEAR(mixed[ig].imag(), 0.4 * out[ig].imag(), 1.0e-12);
    }
    // zero input: ||out - 0|| / ||out|| == 1 exactly
    EXPECT_NEAR(rho_.get_residual(0, data_), 1.0, 1.0e-12);
}

TEST_F(DFPTRhoMixTest, MixDrhoSecondStepCombinesCorrectly)
{
    // Cover both the original linked sequence and the intended independent reseed.
    const unsigned linked_seed = 1633760583u;
    const unsigned fresh_seed = 777u;
    for (unsigned next_seed : {linked_seed, fresh_seed})
    {
        if (next_seed == fresh_seed)
        {
            SetupRho(k_d_, q_d_);
        }
        const int npw_kq = kq_.get_npwk();
        const unsigned pw_seed = 2480896247u;
        psi::Psi<std::complex<double>> psi = dfpt_test::sample_states(pw_wfc_, npw_kq, nbands_, data_, pw_seed);
        ModuleBase::matrix wg(1, nbands_);
        wg(0, 0) = 1.0;
        wg(0, 1) = 0.0;

        rho_.compute_drho(psi, wg, 0, data_);
        rho_.mix_drho(0, data_);
        const std::vector<std::complex<double>> in1 = data_.get_drho_g(0, 0);

        // new response from fresh dpsi
        psi = dfpt_test::sample_states(pw_wfc_, npw_kq, nbands_, data_, next_seed);
        rho_.compute_drho(psi, wg, 0, data_);
        const std::vector<std::complex<double>> out2 = data_.get_drho_g(0, 0);
        rho_.mix_drho(0, data_);
        const std::vector<std::complex<double>> mixed2 = data_.get_drho_g(0, 0);

        double dn2 = 0.0;
        double o2 = 0.0;
        for (int ig = 0; ig < pw_rho_.npw; ++ig)
        {
            const std::complex<double> ref = in1[ig] + 0.4 * (out2[ig] - in1[ig]);
            EXPECT_NEAR(mixed2[ig].real(), ref.real(), 1.0e-12);
            EXPECT_NEAR(mixed2[ig].imag(), ref.imag(), 1.0e-12);
            dn2 += std::norm(out2[ig] - in1[ig]);
            o2 += std::norm(out2[ig]);
        }
        EXPECT_NEAR(rho_.get_residual(0, data_), std::sqrt(dn2 / o2), 1.0e-12);
    }
}

TEST_F(DFPTRhoMixTest, KerkerKeepsTheFiniteLongWaveHead)
{
    CheckKerkerHead(pw_rho_, dfpt_test::cubic_edge);
    // In the same 14-bohr cube, 7 * (qx * (1/7)) can round the boundary down to the inner neighbor.
    const double edge_bohr = 14.0;
    const double cutoff_ry = dfpt_test::rho_mult * dfpt_test::ecutwfc;
    const bool gamma_only = false;
    const int fft_mode = 0;
    for (const double lat0 : {14.0, 2.0})
    {
        const double side = edge_bohr / lat0;
        const ModuleBase::Matrix3 lattice(side, 0, 0, 0, side, 0, 0, 0, side);
        ModulePW::PW_Basis grid;
        grid.initgrids(lat0, lattice, cutoff_ry);
        grid.initparameters(gamma_only, cutoff_ry);
        grid.fft_bundle.initfftmode(fft_mode);
        grid.setuptransform();
        grid.collect_local_pw();
        CheckKerkerHead(grid, side);
    }
}

TEST_F(DFPTRhoMixTest, MixDrhoKerkerFirstStepIsPreconditionedScaledOutput)
{
    // first step from the zero input: mixed[ig] = beta * f[ig] * out[ig]
    // with the Kerker screen f[ig] = |G+q|^2 / (|G+q|^2 + a^2) built from
    // gcar + q_frac * G (1/lat0^2 units), the Hartree convention
    ModuleDFPT::DFPT_Rho rho_k;
    double w2_min = 0.0;
    for (int ig = 0; ig < pw_rho_.npw; ++ig)
    {
        const ModuleBase::Vector3<double> w = pw_rho_.gcar[ig] + q_cart_;
        const double w2 = w * w;
        if (w2 <= 0.0)
        {
            continue;
        }
        if (w2_min == 0.0 || w2 < w2_min)
        {
            w2_min = w2;
        }
    }
    ASSERT_GT(w2_min, 0.0);
    const double a2 = 4.0 * w2_min;
    rho_k.init({1, pw_rho_.nrxx, &pw_rho_, &pw_wfc_, ucell_.G, std::string("rho_kerker"), 0.7, a2});

    std::vector<std::complex<double>> out(pw_rho_.npw);
    int n_small = 0;
    int n_large = 0;
    for (int ig = 0; ig < pw_rho_.npw; ++ig)
    {
        out[ig] = 0.01 * std::complex<double>(std::cos(0.7 * ig), std::sin(0.5 * ig));
        const ModuleBase::Vector3<double> w = pw_rho_.gcar[ig] + q_cart_;
        const double w2 = w * w;
        if (w2 < a2)
        {
            ++n_small;
        }
        if (w2 > 100.0 * a2)
        {
            ++n_large;
        }
    }
    // sanity: the screen actually varies across the basis
    ASSERT_GT(n_small, 0);
    ASSERT_GT(n_large, 0);

    data_.set_drho_g(0, 0, out);
    rho_k.mix_drho(0, data_);
    const std::vector<std::complex<double>> mixed = data_.get_drho_g(0, 0);
    ASSERT_EQ(mixed.size(), out.size());
    for (int ig = 0; ig < pw_rho_.npw; ++ig)
    {
        const ModuleBase::Vector3<double> w = pw_rho_.gcar[ig] + q_cart_;
        const double w2 = w * w;
        const double f = w2 / (w2 + a2);
        const std::complex<double> ref = 0.7 * f * out[ig];
        EXPECT_NEAR(mixed[ig].real(), ref.real(), 1.0e-12);
        EXPECT_NEAR(mixed[ig].imag(), ref.imag(), 1.0e-12);
    }
    EXPECT_NEAR(rho_k.get_residual(0, data_), 1.0, 1.0e-12);
}

TEST_F(DFPTRhoMixTest, MixDrhoKerkerStabilizesStiffModelProblem)
{
    // model SCF problem: out(g) = D(g) in(g) + s(g) with the measured
    // diamond-smoke Coulomb-stiffness eigenvalue D = lambda ~ -2.2 on the
    // smallest |G+q| shell and D = 0.3 elsewhere; the fixed point is a
    // fixed target pattern t(g), s = (1 - D) t. Plain mixing must satisfy
    // beta < 2 / (1 + |lambda|) = 0.625, so beta = 0.7 diverges
    // (amplification |1 - beta (1 - D)| = 1.24), while the Kerker screen
    // damps the stiff shell amplification below 1 and converges.
    const int npw = pw_rho_.npw;

    double w2_min = 0.0;
    for (int ig = 0; ig < npw; ++ig)
    {
        const ModuleBase::Vector3<double> w = pw_rho_.gcar[ig] + q_cart_;
        const double w2 = w * w;
        if (w2 > 1.0e-12 && (w2_min == 0.0 || w2 < w2_min))
        {
            w2_min = w2;
        }
    }
    ASSERT_GT(w2_min, 0.0);

    std::vector<double> stiff(npw, 0.3);
    for (int ig = 0; ig < npw; ++ig)
    {
        const ModuleBase::Vector3<double> w = pw_rho_.gcar[ig] + q_cart_;
        const double w2 = w * w;
        if (w2 > 1.0e-12 && w2 < 1.5 * w2_min)
        {
            stiff[ig] = -2.2;
        }
    }

    std::vector<std::complex<double>> target(npw);
    for (int ig = 0; ig < npw; ++ig)
    {
        target[ig] = 0.01 * std::complex<double>(std::cos(0.3 * ig), std::sin(0.9 * ig));
    }

    // plain beta = 0.7 on the stiff model diverges
    ModuleDFPT::DFPT_Rho rho_p;
    rho_p.init({1, pw_rho_.nrxx, &pw_rho_, &pw_wfc_, ucell_.G, std::string("rho_plain"), 0.7, 0.0});
    data_.set_drho_g(0, 0, std::vector<std::complex<double>>(npw, std::complex<double>(0.0, 0.0)));
    for (int it = 0; it < 40; ++it)
    {
        const std::vector<std::complex<double>> drho_in = data_.get_drho_g(0, 0);
        const std::vector<std::complex<double>> drho_out = model_density(drho_in, target, stiff);
        data_.set_drho_g(0, 0, drho_out);
        rho_p.mix_drho(0, data_);
    }
    const double residual_plain = rho_p.get_residual(0, data_);
    EXPECT_GT(residual_plain, 1.0);

    // kerker beta = 0.7 with a^2 = 9 w2_min (f ~ 0.1 on the stiff shell)
    // converges to the target
    ModuleDFPT::DFPT_Rho rho_k;
    rho_k.init({1, pw_rho_.nrxx, &pw_rho_, &pw_wfc_, ucell_.G, std::string("rho_kerker"), 0.7, 9.0 * w2_min});
    data_.set_drho_g(0, 0, std::vector<std::complex<double>>(npw, std::complex<double>(0.0, 0.0)));
    for (int it = 0; it < 300; ++it)
    {
        const std::vector<std::complex<double>> drho_in = data_.get_drho_g(0, 0);
        const std::vector<std::complex<double>> drho_out = model_density(drho_in, target, stiff);
        data_.set_drho_g(0, 0, drho_out);
        rho_k.mix_drho(0, data_);
    }
    const double residual_kerker = rho_k.get_residual(0, data_);
    EXPECT_LT(residual_kerker, 1.0e-8);
    const std::vector<std::complex<double>> final_in = data_.get_drho_g(0, 0);
    for (int ig = 0; ig < npw; ++ig)
    {
        EXPECT_NEAR(final_in[ig].real(), target[ig].real(), 1.0e-10);
        EXPECT_NEAR(final_in[ig].imag(), target[ig].imag(), 1.0e-10);
    }
}

TEST_F(DFPTRhoMixTest, BroydenConvergesDiagonalSystemFast)
{
    // synthetic fixed point: out = D in + (1 - D) t with a diagonal D
    // (0.5 and 0.3 on two G shells, 0 elsewhere) and a fixed target t,
    // so the response map has a source and the relative residual
    // ||out - in|| / ||out|| genuinely decays. Plain beta = 0.4
    // contracts every populated shell by |1 - beta (1 - D)| = 0.8 (d = 0.5,
    // the binding shell; 0.72 for d = 0.3), i.e. roughly 100 plain
    // iterations to 1e-10; Modified Broyden on the few distinct
    // eigenvalues should converge in a handful of iterations.
    SetupRho(k_d_, q_d_);
    ModuleDFPT::DFPT_Rho::Config cfg;
    cfg.nspin = 1;
    cfg.nrxx = pw_rho_.nrxx;
    cfg.pw_rho = &pw_rho_;
    cfg.pw_wfc = &pw_wfc_;
    cfg.recip_matrix = ucell_.G;
    cfg.mix_type = "rho_broyden";
    cfg.mix_beta = 0.4;
    cfg.kerker_a2 = 1.0;
    cfg.broyden_ndim = 8;
    ModuleDFPT::DFPT_Rho rho;
    rho.init(cfg);

    const int npw = pw_rho_.npw;
    std::vector<std::complex<double>> target(npw, std::complex<double>(0.0, 0.0));
    target[0] = std::complex<double>(0.9, -0.2);
    target[1] = std::complex<double>(0.5, 0.2);
    std::vector<double> d(npw, 0.0);
    d[0] = 0.5;
    d[1] = 0.3;

    // run mixing iterations from the zero input; each step the model
    // rebuilds the output from the mixed input
    int n_iter = 0;
    const std::vector<std::complex<double>> zero_drho(npw);
    std::vector<std::complex<double>> rho_out = model_density(zero_drho, target, d);
    for (int iter = 0; iter < 40; ++iter)
    {
        data_.set_drho_g(0, 0, rho_out);
        rho.mix_drho(0, data_);
        ++n_iter;
        const double res = rho.get_residual(0, data_);
        if (res < 1.0e-10)
        {
            break;
        }
        const std::vector<std::complex<double>> mixed = data_.get_drho_g(0, 0);
        rho_out = model_density(mixed, target, d);
    }
    // Broyden on a 3-eigenvalue diagonal system: converges dramatically
    // faster than plain mixing (which needs roughly 100 iterations at
    // 0.8/step on the binding shell)
    EXPECT_LT(n_iter, 12);
    const double final_res = rho.get_residual(0, data_);
    EXPECT_LT(final_res, 1.0e-8);
    // the converged input is the fixed point of the model map
    const std::vector<std::complex<double>> final_in = data_.get_drho_g(0, 0);
    for (int ig = 0; ig < npw; ++ig)
    {
        EXPECT_NEAR(final_in[ig].real(), target[ig].real(), 1.0e-8);
        EXPECT_NEAR(final_in[ig].imag(), target[ig].imag(), 1.0e-8);
    }
}

TEST_F(DFPTRhoMixTest, BroydenResetMixingAllowsFreshQAndSameQCycle)
{
    // regression (PR review): entering a fresh q after q = 0 must reset
    // the shared Broyden mixer's address binding even though the new q
    // has no history entry yet -- otherwise the first push of the newly
    // allocated Mixing_Data exits through the one-object-one-data guard
    // (broyden_mixing.cpp) and kills the process. The same-q cycle must
    // also restart from a zero input density.
    SetupRho(k_d_, q_d_);
    ModuleDFPT::DFPT_Rho::Config cfg;
    cfg.nspin = 1;
    cfg.nrxx = pw_rho_.nrxx;
    cfg.pw_rho = &pw_rho_;
    cfg.pw_wfc = &pw_wfc_;
    cfg.recip_matrix = ucell_.G;
    cfg.mix_type = "rho_broyden";
    cfg.mix_beta = 0.4;
    cfg.kerker_a2 = 1.0;
    cfg.broyden_ndim = 8;
    ModuleDFPT::DFPT_Rho rho;
    rho.init(cfg);

    const int npw = pw_rho_.npw;
    std::vector<std::complex<double>> out(npw);
    for (int ig = 0; ig < npw; ++ig)
    {
        out[ig] = 0.01 * std::complex<double>(std::cos(0.3 * ig), std::sin(0.9 * ig));
    }

    // two pushes at q = 0: the mixer binds the q = 0 Mixing_Data
    data_.set_drho_g(0, 0, out);
    rho.mix_drho(0, data_);
    data_.set_drho_g(0, 0, out);
    rho.mix_drho(0, data_);

    // entering q = 1 for the first time (no history entry exists): with
    // the buggy guard the mixer stayed bound to q = 0 and this died
    rho.reset_mixing(1);
    data_.set_drho_g(1, 0, out);
    rho.mix_drho(1, data_);
    // fresh q starts from the zero input: first step is beta * out
    const std::vector<std::complex<double>> mixed_q1 = data_.get_drho_g(1, 0);
    for (int ig = 0; ig < npw; ++ig)
    {
        EXPECT_NEAR(mixed_q1[ig].real(), 0.4 * out[ig].real(), 1.0e-12);
        EXPECT_NEAR(mixed_q1[ig].imag(), 0.4 * out[ig].imag(), 1.0e-12);
    }

    // the same-q cycle also restarts from a zero input density
    rho.reset_mixing(0);
    data_.set_drho_g(0, 0, out);
    rho.mix_drho(0, data_);
    const std::vector<std::complex<double>> mixed_q0 = data_.get_drho_g(0, 0);
    for (int ig = 0; ig < npw; ++ig)
    {
        EXPECT_NEAR(mixed_q0[ig].real(), 0.4 * out[ig].real(), 1.0e-12);
        EXPECT_NEAR(mixed_q0[ig].imag(), 0.4 * out[ig].imag(), 1.0e-12);
    }
}

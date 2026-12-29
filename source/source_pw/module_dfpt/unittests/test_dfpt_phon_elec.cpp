// Test the electronic dynamical matrix against analytic plane-wave
// contractions, including the Hermitian NLCC kernel and core diagonal.

#include "dfpt_test_tool.h"
#include "source_base/complexmatrix.h"
#include "source_basis/module_pw/pw_basis.h"
#include "source_basis/module_pw/pw_basis_k.h"
#include "source_cell/qlist.h"
#include "source_cell/stru_fac.h"
#include "source_cell/unitcell.h"
#include "source_psi/psi.h"
#include "source_pw/module_dfpt/dfpt_kq_basis.h"
#include "source_pw/module_dfpt/dfpt_pert.h"
#include "source_pw/module_dfpt/dfpt_phon.h"
#include "source_pw/module_dfpt/dfpt_pw_data.h"
#include "source_pw/module_dfpt/dfpt_rho.h"

#include "gtest/gtest.h"

#include <cmath>
#include <complex>
#include <vector>

class DFPTPhonElecTest : public ::testing::Test
{
  protected:
    ModuleBase::Matrix3 latvec_;
    UnitCell ucell_;
    ModulePW::PW_Basis pw_rho_;
    ModulePW::PW_Basis_K pw_wfc_;
    ModuleCell::QList qlist_;
    ModuleDFPT::DFPT_PW_Data data_;
    ModuleBase::Vector3<double> q_cart_;
    Structure_Factor sf_;
    ModuleDFPT::DFPT_Pert pert_;
    ModuleDFPT::DFPT_Phon phon_;

    // default (k, q) of this file: q is generic and k = -q so k+q = 0
    const ModuleBase::Vector3<double> k_d_{-0.13, 0.0, -0.07};
    const ModuleBase::Vector3<double> q_d_{0.13, 0.0, 0.07};

    void SetUp() override
    {
        dfpt_test::setup_cell(ucell_, latvec_);
        SetupPhon(k_d_, q_d_);
    }

    void TearDown() override
    {
        delete[] ucell_.atoms;
        ucell_.atoms = nullptr;
    }

    // (re)initialize the bases and the pert/phon wiring for a given (k, q)
    // pair; SetUp uses the default fixture values
    void SetupPhon(const ModuleBase::Vector3<double> &k_d, const ModuleBase::Vector3<double> &q_d)
    {
        dfpt_test::setup_bases(pw_rho_, pw_wfc_, qlist_, data_, ucell_, k_d, q_d, 2, q_cart_);
        pert_.init(ucell_, &pw_rho_, &pw_wfc_, sf_);
        phon_.init(ucell_, &pw_rho_, &pert_);
    }

    // band 0 occupied with wg = 2, band 1 unoccupied
    static ModuleBase::matrix MakeOccWeights()
    {
        ModuleBase::matrix wg(1, 2, true);
        wg(0, 0) = 2.0;
        wg(0, 1) = 0.0;
        return wg;
    }

    // psi: band 0 = single plane wave at G' = 0 (c = 1, occupied),
    // band 1 unoccupied. The buffer is allocated uninitialized; zero it so
    // only the component set below is nonzero regardless of heap history
    // from earlier tests. getgpluskcar returns the cartesian k+G, so the
    // G = 0 entry is the one with k+G = k_cart.
    psi::Psi<std::complex<double>> MakeSinglePlaneWavePsi(const ModuleBase::Vector3<double> &k_d)
    {
        const int npwk = pw_wfc_.npwk[0];
        psi::Psi<std::complex<double>> psi(1, 2, npwk, npwk, true);
        psi.zero_out();
        const ModuleBase::Vector3<double> k_cart = k_d * ucell_.G;
        for (int ig = 0; ig < npwk; ++ig)
        {
            const ModuleBase::Vector3<double> gk = pw_wfc_.getgpluskcar(0, ig);
            if (std::abs(gk.x - k_cart.x) < 1e-10 && std::abs(gk.y - k_cart.y) < 1e-10 &&
                std::abs(gk.z - k_cart.z) < 1e-10)
            {
                psi(0, 0, ig) = std::complex<double>(1.0, 0.0);
                break;
            }
        }
        return psi;
    }

    // analytic cross term sum_G'' conj(dpsi_G'') sum_i c_i
    // RHS^a(G''-G'_i): the first-order local Coulomb potential on the k+q
    // basis, RHS^a(w) = -i tpiba w_a Vloc(|w|^2) e^{-i 2pi w.tau} with
    // w = G'' - G' + q (GS structure-factor phase convention); the
    // Delta + q = 0 component is dropped by dVloc
    std::complex<double> AnalyticCrossTerm(
        const ModuleDFPT::DFPT_KQ_Basis &kq,
        const std::vector<std::complex<double>> &psi_coef,
        const std::vector<ModuleBase::Vector3<double>> &psi_gcart,
        const std::vector<std::complex<double>> &dpsi_inj,
        int adir) const
    {
        // tau of the fixture cell's atom 0 (lat0-cartesian units)
        const ModuleBase::Vector3<double> tau(1.1, 2.3, 0.7);
        std::complex<double> cross(0.0, 0.0);
        for (int igl = 0; igl < kq.get_npwk(); ++igl)
        {
            const ModuleBase::Vector3<double> gpp = kq.get_gpluskq(igl);
            for (size_t ic = 0; ic < psi_coef.size(); ++ic)
            {
                const ModuleBase::Vector3<double> shift = gpp - psi_gcart[ic] + q_cart_;
                cross += psi_coef[ic] * std::conj(dpsi_inj[igl]) * dfpt_test::analytic_dvloc(ucell_, tau, adir, shift);
            }
        }
        return cross;
    }

    // With one plane wave the second derivative samples only G = 0,
    // where the G_i G_j factor vanishes for any q. Check every column
    // of the remaining cross term and the restoration of the dpsi slots.
    void CheckWaveRow(int row, const ModuleDFPT::DFPT_KQ_Basis &kq, const std::vector<std::complex<double>> &response)
    {
        psi::Psi<std::complex<double>> psi = MakeSinglePlaneWavePsi(k_d_);
        const ModuleBase::matrix weights = MakeOccWeights();
        const std::vector<std::complex<double>> no_core;
        const int first_q = 0;
        const int first_k = 0;
        const int occupied_band = 0;
        const int first_atom = 0;
        data_.set_dpsi(first_q, first_k, occupied_band, response);
        phon_.accumulate_electron(first_q, first_atom, row, psi, weights, data_, no_core);

        const std::vector<ModuleBase::Vector3<double>> g0(1);
        const std::vector<std::complex<double>> coefficients = {1.0};
        for (int column = 0; column < 3; ++column)
        {
            std::complex<double> expected =
                weights(first_k, occupied_band) * AnalyticCrossTerm(kq, coefficients, g0, response, column);
            if (column == row)
            {
                expected = 2.0 * expected.real();
            }
            expected /= ucell_.atoms[first_atom].mass;
            const std::complex<double> actual = phon_.dynmat_accum()(row, column);
            const std::complex<double> difference = actual - expected;
            const double tolerance = 1.0e-7 * (1.0 + std::abs(expected));
            EXPECT_NEAR(std::abs(difference), 0.0, tolerance)
                << "column " << column << " got " << actual << " expected " << expected;
        }
        const std::vector<std::complex<double>> restored = data_.get_dpsi(first_q, first_k, occupied_band);
        ASSERT_EQ(restored.size(), response.size());
        for (size_t i = 0; i < response.size(); ++i)
        {
            EXPECT_DOUBLE_EQ(restored[i].real(), response[i].real());
            EXPECT_DOUBLE_EQ(restored[i].imag(), response[i].imag());
        }
    }
};

TEST_F(DFPTPhonElecTest, EqualOccupationSubspaceRotationPreservesTheBilinear)
{
    const int npwk = pw_wfc_.npwk[0];
    psi::Psi<std::complex<double>> states(1, 2, npwk, npwk, true);
    ModuleBase::matrix weights(1, 2);
    weights(0, 0) = 1.0;
    weights(0, 1) = 1.0;
    ModuleDFPT::DFPT_KQ_Basis kq;
    kq.init(&pw_wfc_, &pw_rho_, q_cart_, 0);
    std::vector<std::vector<std::complex<double>>> responses(2);
    for (int band = 0; band < 2; ++band)
    {
        for (int ig = 0; ig < npwk; ++ig)
        {
            const double real_argument = 0.31 * ig + band;
            const double imaginary_argument = 0.17 * ig - band;
            const double real_part = std::sin(real_argument);
            const double imaginary_part = std::cos(imaginary_argument);
            states(0, band, ig) = std::complex<double>(real_part, imaginary_part);
        }
        responses[band].resize(kq.get_npwk());
        for (int ig = 0; ig < kq.get_npwk(); ++ig)
        {
            const double real_argument = 0.13 * ig + band;
            const double imaginary_argument = 0.37 * ig - band;
            const double real_part = std::cos(real_argument);
            const double imaginary_part = std::sin(imaginary_argument);
            responses[band][ig] = std::complex<double>(real_part, imaginary_part);
        }
        data_.set_dpsi(0, 0, band, responses[band]);
    }
    const std::vector<std::complex<double>> no_core;
    phon_.accumulate_electron(0, 0, 1, states, weights, data_, no_core);
    const ModuleBase::ComplexMatrix reference = phon_.dynmat_accum();
    const psi::Psi<std::complex<double>> original = states;
    const double inverse_root_two = 1.0 / std::sqrt(2.0);
    const std::complex<double> imaginary(0.0, 1.0);
    for (int ig = 0; ig < npwk; ++ig)
    {
        states(0, 0, ig) = inverse_root_two * (original(0, 0, ig) + imaginary * original(0, 1, ig));
        states(0, 1, ig) = inverse_root_two * (imaginary * original(0, 0, ig) + original(0, 1, ig));
    }
    for (int band = 0; band < 2; ++band)
    {
        std::vector<std::complex<double>> rotated(responses[band].size());
        for (size_t ig = 0; ig < rotated.size(); ++ig)
        {
            rotated[ig] = band == 0 ? inverse_root_two * (responses[0][ig] + imaginary * responses[1][ig])
                                    : inverse_root_two * (imaginary * responses[0][ig] + responses[1][ig]);
        }
        data_.set_dpsi(0, 0, band, rotated);
    }
    ModuleDFPT::DFPT_Phon rotated_phon;
    rotated_phon.init(ucell_, &pw_rho_, &pert_);
    rotated_phon.accumulate_electron(0, 0, 1, states, weights, data_, no_core);
    double scale = 0.0;
    double error = 0.0;
    for (int row = 0; row < 3; ++row)
    {
        for (int column = 0; column < 3; ++column)
        {
            scale += std::norm(reference(row, column));
            const std::complex<double> difference = rotated_phon.dynmat_accum()(row, column) - reference(row, column);
            error += std::norm(difference);
        }
    }
    ASSERT_GT(scale, 1.0e-12);
    EXPECT_LT(error / scale, 1.0e-24);
}

TEST_F(DFPTPhonElecTest, AccumulateElectronAnalyticContraction)
{
    ModuleDFPT::DFPT_KQ_Basis kq;
    kq.init(&pw_wfc_, &pw_rho_, q_cart_, 0);
    std::vector<std::complex<double>> dpsi_inj(kq.get_npwk(), std::complex<double>(0.0, 0.0));
    dpsi_inj[0] = std::complex<double>(0.3, 0.1);
    if (kq.get_npwk() > 1)
    {
        dpsi_inj[1] = std::complex<double>(-0.2, 0.05);
    }
    const int y_dir = 1;
    CheckWaveRow(y_dir, kq, dpsi_inj);
}

TEST_F(DFPTPhonElecTest, AccumulateElectronGenericQSingleWave)
{
    ModuleDFPT::DFPT_KQ_Basis kq;
    kq.init(&pw_wfc_, &pw_rho_, q_cart_, 0);
    std::vector<std::complex<double>> dpsi_inj(kq.get_npwk(), std::complex<double>(0.0, 0.0));
    dpsi_inj[0] = std::complex<double>(0.25, -0.15);
    if (kq.get_npwk() > 2)
    {
        dpsi_inj[2] = std::complex<double>(0.4, 0.2);
    }
    const int x_dir = 0;
    CheckWaveRow(x_dir, kq, dpsi_inj);
}

TEST_F(DFPTPhonElecTest, AccumulateElectronD2CommensurateQ)
{
    // k = -q keeps the cross term on the pure G basis. The second-order
    // local kernel carries (+q,-q), so its Fourier harmonics are integer G.
    const ModuleBase::Vector3<double> k_d(-0.5, 0.0, 0.0);
    const ModuleBase::Vector3<double> q_d(0.5, 0.0, 0.0);
    SetupPhon(k_d, q_d);

    const int npwk = pw_wfc_.npwk[0];
    psi::Psi<std::complex<double>> psi(1, 2, npwk, npwk, true);
    psi.zero_out();
    const ModuleBase::Vector3<double> k_cart = k_d * ucell_.G;
    // three plane-wave components of psi at G' = 0, (0,1,0), (0,0,1) (all
    // inside the ecutwfc ball at this k): the d2 expectation lives on the
    // pairwise differences of |psi|^2 (the G=0 diagonal difference hits the
    // w=0 skip of the kernel); the (0,-1,1) difference makes the mixed
    // component K_{2,1} nonzero as well
    const std::vector<ModuleBase::Vector3<double>> gfrac = {ModuleBase::Vector3<double>(0.0, 0.0, 0.0),
        ModuleBase::Vector3<double>(0.0, 1.0, 0.0), ModuleBase::Vector3<double>(0.0, 0.0, 1.0)};
    const std::vector<std::complex<double>> ccoef = {
        std::complex<double>(1.0, 0.0), std::complex<double>(0.6, -0.3), std::complex<double>(-0.4, 0.25)};
    const size_t ncomp = gfrac.size();
    std::vector<ModuleBase::Vector3<double>> gcart(ncomp);
    std::vector<int> ig_of(ncomp, -1);
    for (size_t ic = 0; ic < ncomp; ++ic)
    {
        gcart[ic] = gfrac[ic] * ucell_.G;
    }
    for (int ig = 0; ig < npwk; ++ig)
    {
        const ModuleBase::Vector3<double> gprim = pw_wfc_.getgpluskcar(0, ig) - k_cart;
        for (size_t ic = 0; ic < ncomp; ++ic)
        {
            if (std::abs(gprim.x - gcart[ic].x) < 1e-10 && std::abs(gprim.y - gcart[ic].y) < 1e-10 &&
                std::abs(gprim.z - gcart[ic].z) < 1e-10)
            {
                ig_of[ic] = ig;
            }
        }
    }
    for (size_t ic = 0; ic < ncomp; ++ic)
    {
        ASSERT_GE(ig_of[ic], 0);
        psi(0, 0, ig_of[ic]) = ccoef[ic];
    }
    const ModuleBase::matrix wg = MakeOccWeights();

    // injected dpsi on the k+q = 0 ball (arbitrary coefficients)
    ModuleDFPT::DFPT_KQ_Basis kq;
    kq.init(&pw_wfc_, &pw_rho_, q_cart_, 0);
    std::vector<std::complex<double>> dpsi_inj(kq.get_npwk(), std::complex<double>(0.0, 0.0));
    dpsi_inj[0] = std::complex<double>(0.3, 0.1);
    if (kq.get_npwk() > 1)
    {
        dpsi_inj[1] = std::complex<double>(-0.2, 0.05);
    }
    data_.set_dpsi(0, 0, 0, dpsi_inj);

    phon_.accumulate_electron(0, 0, 1, psi, wg, data_, std::vector<std::complex<double>>());

    for (int adir = 0; adir < 3; ++adir)
    {
        std::complex<double> expect = wg(0, 0) * AnalyticCrossTerm(kq, ccoef, gcart, dpsi_inj, adir);
        if (adir == 1)
        {
            expect = 2.0 * expect.real();
        }
        // In the second derivative the columns cola >= rowb = 1
        // (adir 1 and 2) receive wg * <psi|K_{adir,1}|psi>. The |u|^2
        // harmonic at G'_j - G'_i probes the kernel at the NEGATIVE
        // harmonic, so the closed form runs over K(G'_i - G'_j) with
        // coefficient c_i* c_j (K(-g) = conj K(g), K(0) = 0); the diagonal
        // column adds it once (real), the off-diagonal once
        if (adir >= 1)
        {
            std::complex<double> d2elem(0.0, 0.0);
            for (size_t i = 0; i < ncomp; ++i)
            {
                for (size_t j = 0; j < ncomp; ++j)
                {
                    const ModuleBase::Vector3<double> g = gcart[i] - gcart[j];
                    const double g2 = g * g;
                    if (g2 < 1.0e-12)
                    {
                        continue;
                    }
                    const ModuleBase::Vector3<double> tau(1.1, 2.3, 0.7);
                    const double arg = -ModuleBase::TWO_PI * (g * tau);
                    const std::complex<double> kterm =
                        -(ucell_.tpiba * g[adir]) * (ucell_.tpiba * g[1]) *
                        dfpt_test::vloc_coulomb(ucell_.atoms[0].ncpp.zv, ucell_.omega, g2 * ucell_.tpiba2) *
                        std::complex<double>(std::cos(arg), std::sin(arg));
                    d2elem += std::conj(ccoef[i]) * ccoef[j] * kterm;
                }
            }
            expect += wg(0, 0) * d2elem;
        }
        expect /= ucell_.atoms[0].mass;
        EXPECT_NEAR(std::abs(phon_.dynmat_accum()(1, adir) - expect), 0.0, 1.0e-7 * (1.0 + std::abs(expect)))
            << "adir " << adir << " got " << phon_.dynmat_accum()(1, adir) << " expect " << expect;
    }
}

// A coreless column contributes through its valence response alone.
// Check the factor of one half and Hermiticity of the two-sided block.
TEST_F(DFPTPhonElecTest, NlccDirectTermsFillSemantics)
{
    dfpt_test::make_nlcc_two_atom_cell(ucell_);
    SetupPhon(k_d_, q_d_);

    ModuleDFPT::DFPT_Rho rho;
    rho.init({1, pw_rho_.nrxx, &pw_rho_, &pw_wfc_, ucell_.G, std::string("rho_plain"), 0.4, 1.0, 8});
    phon_.set_rho(&rho);

    const int nrxx = pw_rho_.nrxx;
    // synthetic kernel table: f_xc.drhoc stand-ins = distinct constant
    // complex fields per slot (values chosen to survive exact comparison)
    std::vector<std::vector<std::complex<double>>> table(6);
    for (int slot = 0; slot < 6; ++slot)
    {
        const double re = 0.1 + 0.05 * slot;
        const double im = 0.02 * slot - 0.05;
        table[slot].assign(nrxx, std::complex<double>(re, im));
    }
    phon_.set_dvxc_core_table(&table);

    // A zero ground-state XC potential suppresses the core diagonal term.
    const std::vector<double> vxc_zero(nrxx, 0.0);
    phon_.set_vxc_r(&vxc_zero);

    psi::Psi<std::complex<double>> psi = MakeSinglePlaneWavePsi(k_d_);
    ModuleBase::matrix wg = MakeOccWeights();
    // Empty dpsi slots suppress the bare cross term.
    phon_.accumulate_electron(0, 1, 0, psi, wg, data_, table[3]);

    const ModuleBase::ComplexMatrix &m = phon_.dynmat_accum();
    // Atom 0 has no core, so X_3j vanishes. The other half of the
    // Hermitian pair contracts table[j] against the row atom's core.
    const double fac = ucell_.omega / nrxx;
    std::vector<std::complex<double>> drhoc_g;
    rho.compute_drhoc_g(ucell_, 1, 0, q_cart_, drhoc_g);
    ASSERT_EQ(static_cast<int>(drhoc_g.size()), pw_rho_.npw);
    std::vector<std::complex<double>> drhoc_r(nrxx);
    pw_rho_.recip2real(drhoc_g.data(), drhoc_r.data());
    const double m0 = std::sqrt(ucell_.atoms[0].mass);
    const double m1 = std::sqrt(ucell_.atoms[1].mass);
    for (int j = 0; j < 3; ++j)
    {
        std::complex<double> x_ba(0.0, 0.0);
        for (int ir = 0; ir < nrxx; ++ir)
        {
            x_ba += std::conj(table[j][ir]) * drhoc_r[ir];
        }
        x_ba *= fac;
        const std::complex<double> expect = 0.5 * std::conj(x_ba) / (m0 * m1);
        EXPECT_NEAR(std::abs(m(3, j) - expect), 0.0, 1.0e-10 * (1.0 + std::abs(expect)))
            << "j=" << j << " got " << m(3, j) << " expect " << expect;
    }

    // The second displacement fills the transpose of the (3,4) entry.
    phon_.accumulate_electron(0, 1, 1, psi, wg, data_, table[4]);
    const std::complex<double> e34 = m(3, 4);
    const std::complex<double> e43 = m(4, 3);
    EXPECT_NEAR(e43.real(), e34.real(), 1.0e-12);
    EXPECT_NEAR(e43.imag(), -e34.imag(), 1.0e-12);
}

TEST_F(DFPTPhonElecTest, NlccDiagonalUsesUnshiftedCoreCutoff)
{
    dfpt_test::make_nlcc_two_atom_cell(ucell_);
    SetupPhon(k_d_, q_d_);
    const int first_q = 0;
    const int x_dir = 0;
    const std::vector<std::complex<double>> no_core;
    const int core_atom = 1;
    const int core_x = 3 * core_atom + x_dir;
    // In the cubic cell, q moves the -x harmonic inside the first G shell.
    const ModuleBase::Vector3<double> minus_x(-1.0, 0.0, 0.0);
    const ModuleBase::Vector3<double> shell_g = minus_x * ucell_.G;
    const ModuleBase::Vector3<double> shifted_g = shell_g + q_cart_;
    const double shell_g2 = shell_g.norm2();
    const double between = 0.5 * (shifted_g.norm2() + shell_g2);
    const double below = 0.5 * shell_g2;
    // A delta at the origin samples all harmonics. Zero occupations and
    // no first-order potential leave only the core diagonal term.
    std::vector<double> vxc_r(pw_rho_.nrxx, 0.0);
    vxc_r[0] = 1.0;
    const psi::Psi<std::complex<double>> psi_g = MakeSinglePlaneWavePsi(k_d_);
    const ModuleBase::matrix wg(1, 2, true);
    const ModuleDFPT::DFPT_Rho::Config config = {
        1, pw_rho_.nrxx, &pw_rho_, &pw_wfc_, ucell_.G, "rho_plain", 0.4, 0.0, 0};
    ModuleDFPT::DFPT_Rho rho;
    for (double cutoff : {below, between, shell_g2})
    {
        rho.init(config, cutoff);
        ModuleDFPT::DFPT_Phon phon;
        phon.init(ucell_, &pw_rho_, &pert_);
        phon.set_rho(&rho);
        phon.set_vxc_r(&vxc_r);
        phon.accumulate_electron(first_q, core_atom, x_dir, psi_g, wg, data_, no_core);
        const double diag_xx = phon.dynmat_accum()(core_x, core_x).real();
        if (cutoff < shell_g2)
        {
            EXPECT_NEAR(diag_xx, 0.0, 1.0e-13) << "cutoff " << cutoff;
        }
        else
        {
            EXPECT_GT(std::abs(diag_xx), 1.0e-9);
        }
    }
}

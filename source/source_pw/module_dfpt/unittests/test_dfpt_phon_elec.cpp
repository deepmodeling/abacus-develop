// Electronic force constants for prescribed displacement responses.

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

#include "gmock/gmock.h"
#include "gtest/gtest.h"

#include <cmath>
#include <complex>
#include <string>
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
    ModuleDFPT::DFPT_KQ_Basis kq_;
    ModuleDFPT::DFPT_Pert pert_;
    ModuleDFPT::DFPT_Phon phon_;
    std::string row_error_;
    const std::vector<std::vector<std::complex<double>>> no_core_;
    static const int first_q = 0;
    static const int first_k = 0;
    static const int first_atom = 0;
    static const int two_bands = 2;
    static const int x_dir = 0;
    static const int y_dir = 1;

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

    void SetupPhon(const ModuleBase::Vector3<double> &k_d, const ModuleBase::Vector3<double> &q_d)
    {
        dfpt_test::setup_bases(pw_rho_, pw_wfc_, qlist_, data_, ucell_, k_d, q_d, two_bands, q_cart_);
        kq_.init(&pw_wfc_, &pw_rho_, q_cart_, first_k);
        pert_.init(ucell_, &pw_rho_, &pw_wfc_, sf_);
        phon_.init(ucell_, &pw_rho_, &pert_);
    }

    static ModuleBase::matrix MakeOccWeights()
    {
        ModuleBase::matrix wg(1, 2, true);
        wg(0, 0) = 2.0;
        return wg;
    }

    int pw_index(const ModuleBase::Vector3<double> &k_cart, const ModuleBase::Vector3<double> &g_cart) const
    {
        const double g_tol = 1.0e-10;
        for (int ig = 0; ig < pw_wfc_.npwk[first_k]; ++ig)
        {
            const ModuleBase::Vector3<double> diff = pw_wfc_.getgpluskcar(first_k, ig) - k_cart - g_cart;
            if (std::abs(diff.x) < g_tol && std::abs(diff.y) < g_tol && std::abs(diff.z) < g_tol)
            {
                return ig;
            }
        }
        return -1;
    }

    // Occupied band at G = 0, all other coefficients zero.
    psi::Psi<std::complex<double>> single_pw_psi() const
    {
        const int npwk = pw_wfc_.npwk[first_k];
        const bool k_first = true;
        psi::Psi<std::complex<double>> psi_g(pw_wfc_.nks, two_bands, npwk, npwk, k_first);
        psi_g.zero_out();
        const ModuleBase::Vector3<double> k_cart = k_d_ * ucell_.G;
        const int ig = pw_index(k_cart, {});
        EXPECT_GE(ig, 0);
        if (ig >= 0)
        {
            psi_g(first_k, 0, ig) = 1.0;
        }
        return psi_g;
    }

    static std::vector<std::complex<double>> y_response(int npw_kq)
    {
        std::vector<std::complex<double>> dpsi_g{{0.3, 0.1}, {-0.2, 0.05}};
        dpsi_g.resize(npw_kq);
        return dpsi_g;
    }

    // Coulomb matrix element at G_out - G_in + q.
    std::complex<double> analytic_cross(
        const std::vector<std::complex<double>> &psi_coef,
        const std::vector<ModuleBase::Vector3<double>> &psi_gcart,
        const std::vector<std::complex<double>> &dpsi_inj,
        int adir) const
    {
        // tau of the fixture cell's atom 0 (lat0-cartesian units)
        const ModuleBase::Vector3<double> tau(1.1, 2.3, 0.7);
        std::complex<double> cross(0.0, 0.0);
        for (int igl = 0; igl < kq_.get_npwk(); ++igl)
        {
            const ModuleBase::Vector3<double> gpp = kq_.get_gpluskq(igl);
            for (size_t ic = 0; ic < psi_coef.size(); ++ic)
            {
                const ModuleBase::Vector3<double> gq = gpp - psi_gcart[ic] + q_cart_;
                cross += psi_coef[ic] * std::conj(dpsi_inj[igl]) * dfpt_test::analytic_dvloc(ucell_, tau, adir, gq);
            }
        }
        return cross;
    }

    // The diagonal gets twice the real part. A single plane wave probes
    // only the vanishing G = 0 component of the local second derivative.
    void check_pw_row(int dir, const ModuleBase::matrix &wg, const std::vector<std::complex<double>> &dpsi_g) const
    {
        const std::vector<ModuleBase::Vector3<double>> g_zero{ModuleBase::Vector3<double>()};
        const std::vector<std::complex<double>> psi_g{1.0};
        const ModuleBase::ComplexMatrix &dyn = phon_.dynmat_accum();
        for (int col = 0; col < 3; ++col)
        {
            std::complex<double> expected = wg(0, 0) * analytic_cross(psi_g, g_zero, dpsi_g, col);
            if (col == dir)
            {
                expected = 2.0 * expected.real();
            }
            expected /= ucell_.atoms[first_atom].mass;
            const double tolerance = 1.0e-7 * (1.0 + std::abs(expected));
            const double abs_error = std::abs(dyn(dir, col) - expected);
            EXPECT_NEAR(abs_error, 0.0, tolerance)
                << "column " << col << " got " << dyn(dir, col) << " expected " << expected;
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
        responses[band].resize(kq_.get_npwk());
        for (int ig = 0; ig < kq_.get_npwk(); ++ig)
        {
            const double real_argument = 0.13 * ig + band;
            const double imaginary_argument = 0.37 * ig - band;
            const double real_part = std::cos(real_argument);
            const double imaginary_part = std::sin(imaginary_argument);
            responses[band][ig] = std::complex<double>(real_part, imaginary_part);
        }
    }
    data_.set_dpsi_disp(first_atom, y_dir, {responses});
    row_error_ = phon_.accumulate_electron(first_q, first_atom, y_dir, states, weights, data_, no_core_);
    ASSERT_TRUE(row_error_.empty()) << row_error_;
    const ModuleBase::ComplexMatrix reference = phon_.dynmat_accum();
    const psi::Psi<std::complex<double>> original = states;
    const double inverse_root_two = 1.0 / std::sqrt(2.0);
    const std::complex<double> imaginary(0.0, 1.0);
    for (int ig = 0; ig < npwk; ++ig)
    {
        states(0, 0, ig) = inverse_root_two * (original(0, 0, ig) + imaginary * original(0, 1, ig));
        states(0, 1, ig) = inverse_root_two * (imaginary * original(0, 0, ig) + original(0, 1, ig));
    }
    std::vector<std::vector<std::complex<double>>> rotated_dpsi = responses;
    for (int ig = 0; ig < kq_.get_npwk(); ++ig)
    {
        rotated_dpsi[0][ig] = inverse_root_two * (responses[0][ig] + imaginary * responses[1][ig]);
        rotated_dpsi[1][ig] = inverse_root_two * (imaginary * responses[0][ig] + responses[1][ig]);
    }
    data_.set_dpsi_disp(first_atom, y_dir, {rotated_dpsi});
    phon_.clear_elec_dyn();
    row_error_ = phon_.accumulate_electron(first_q, first_atom, y_dir, states, weights, data_, no_core_);
    ASSERT_TRUE(row_error_.empty()) << row_error_;
    double scale = 0.0;
    double error = 0.0;
    for (int row = 0; row < 3; ++row)
    {
        for (int column = 0; column < 3; ++column)
        {
            scale += std::norm(reference(row, column));
            const std::complex<double> difference = phon_.dynmat_accum()(row, column) - reference(row, column);
            error += std::norm(difference);
        }
    }
    ASSERT_GT(scale, 1.0e-12);
    EXPECT_LT(error / scale, 1.0e-24);
}

TEST_F(DFPTPhonElecTest, AccumulateElectronAnalyticContraction)
{
    const psi::Psi<std::complex<double>> psi = single_pw_psi();
    const ModuleBase::matrix wg = MakeOccWeights();
    const int npw_kq = kq_.get_npwk();
    ASSERT_GT(npw_kq, 0);
    const std::vector<std::complex<double>> dpsi_inj = y_response(npw_kq);
    const int occupied = 0;
    const int unoccupied = 1;
    const std::vector<std::complex<double>> prev_dpsi(npw_kq, {-0.4, 0.2});
    data_.set_dpsi(first_q, first_k, occupied, prev_dpsi);
    const std::vector<std::vector<std::vector<std::complex<double>>>> saved_dpsi{{dpsi_inj}};
    data_.set_dpsi_disp(first_atom, y_dir, saved_dpsi);
    row_error_ = phon_.accumulate_electron(first_q, first_atom, y_dir, psi, wg, data_, no_core_);
    ASSERT_TRUE(row_error_.empty()) << row_error_;
    check_pw_row(y_dir, wg, dpsi_inj);

    EXPECT_EQ(data_.get_dpsi(first_q, first_k, occupied), prev_dpsi);
    EXPECT_TRUE(data_.get_dpsi(first_q, first_k, unoccupied).empty());
    EXPECT_EQ(data_.get_dpsi_disp(first_atom, y_dir), saved_dpsi);
}

TEST_F(DFPTPhonElecTest, AccumulateElectronGenericQ)
{
    const psi::Psi<std::complex<double>> psi = single_pw_psi();
    const ModuleBase::matrix wg = MakeOccWeights();
    ASSERT_GT(kq_.get_npwk(), 0);
    std::vector<std::complex<double>> dpsi_inj{{0.25, -0.15}, {}, {0.4, 0.2}};
    dpsi_inj.resize(kq_.get_npwk());
    data_.set_dpsi_disp(first_atom, x_dir, {{dpsi_inj}});
    row_error_ = phon_.accumulate_electron(first_q, first_atom, x_dir, psi, wg, data_, no_core_);
    ASSERT_TRUE(row_error_.empty()) << row_error_;
    check_pw_row(x_dir, wg, dpsi_inj);
}

TEST_F(DFPTPhonElecTest, AccumulateElectronD2CommensurateQ)
{
    // The mixed (+q,-q) derivative uses the integer-G kernel at every q.
    const ModuleBase::Vector3<double> k_d(-0.5, 0.0, 0.0);
    const ModuleBase::Vector3<double> q_d(0.5, 0.0, 0.0);
    SetupPhon(k_d, q_d);

    const int npwk = pw_wfc_.npwk[0];
    psi::Psi<std::complex<double>> psi(1, 2, npwk, npwk, true);
    psi.zero_out();
    const ModuleBase::Vector3<double> k_cart = k_d * ucell_.G;
    // Pairwise differences include (0,-1,1), probing the mixed yz derivative.
    const std::vector<ModuleBase::Vector3<double>> gfrac{{0, 0, 0}, {0, 1, 0}, {0, 0, 1}};
    const std::vector<std::complex<double>> ccoef{{1.0, 0.0}, {0.6, -0.3}, {-0.4, 0.25}};
    const size_t ncomp = gfrac.size();
    std::vector<ModuleBase::Vector3<double>> gcart(ncomp);
    for (size_t ic = 0; ic < ncomp; ++ic)
    {
        gcart[ic] = gfrac[ic] * ucell_.G;
        const int ig = pw_index(k_cart, gcart[ic]);
        ASSERT_GE(ig, 0);
        psi(first_k, 0, ig) = ccoef[ic];
    }
    const ModuleBase::matrix wg = MakeOccWeights();

    const int npw_kq = kq_.get_npwk();
    ASSERT_GT(npw_kq, 0);
    const std::vector<std::complex<double>> dpsi_inj = y_response(npw_kq);
    data_.set_dpsi_disp(first_atom, y_dir, {{dpsi_inj}});
    row_error_ = phon_.accumulate_electron(first_q, first_atom, y_dir, psi, wg, data_, no_core_);
    ASSERT_TRUE(row_error_.empty()) << row_error_;

    for (int adir = 0; adir < 3; ++adir)
    {
        std::complex<double> expect = wg(0, 0) * analytic_cross(ccoef, gcart, dpsi_inj, adir);
        if (adir == 1)
        {
            expect = 2.0 * expect.real();
        }
        // Upper triangle: sum conj(c_i) c_j K(G_i - G_j), omitting K(0).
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

// One-sided core terms require the conjugate partner and a factor of 1/2.
TEST_F(DFPTPhonElecTest, NlccDirectTermsFillSemantics)
{
    dfpt_test::make_nlcc_two_atom_cell(ucell_);
    SetupPhon(k_d_, q_d_);

    const int nrxx = pw_rho_.nrxx;
    ModuleDFPT::DFPT_Rho rho;
    const ModuleDFPT::DFPT_Rho::Config config = {1, nrxx, &pw_rho_, &pw_wfc_, ucell_.G, "rho_plain", 0.4, 1.0, 8};
    rho.init(config);
    phon_.set_rho(&rho);
    const std::vector<double> vxc_zero(nrxx, 0.0);
    phon_.set_vxc_r(&vxc_zero);

    const int nmodes = 3 * ucell_.nat;
    std::vector<std::vector<std::complex<double>>> dvxc_modes_r(nmodes);
    for (int slot = 0; slot < nmodes; ++slot)
    {
        const double re = 0.1 + 0.05 * slot;
        const double im = 0.02 * slot - 0.05;
        const std::complex<double> dvxc(re, im);
        dvxc_modes_r[slot].assign(nrxx, dvxc);
    }

    const int core_atom = 1;
    const psi::Psi<std::complex<double>> psi = single_pw_psi();
    const ModuleBase::matrix wg = MakeOccWeights();
    const std::vector<std::complex<double>> zero_dpsi(kq_.get_npwk());
    data_.set_dpsi_disp(core_atom, x_dir, {{zero_dpsi}});
    data_.set_dpsi_disp(core_atom, y_dir, {{zero_dpsi}});

    row_error_ = phon_.accumulate_electron(first_q, ucell_.nat, x_dir, psi, wg, data_, dvxc_modes_r);
    EXPECT_THAT(row_error_, testing::HasSubstr("invalid displacement index"));
    std::vector<std::vector<std::complex<double>>> incomplete = dvxc_modes_r;
    incomplete.front().clear();
    row_error_ = phon_.accumulate_electron(first_q, core_atom, x_dir, psi, wg, data_, incomplete);
    EXPECT_THAT(row_error_, testing::HasSubstr("incomplete NLCC"));
    row_error_ = phon_.accumulate_electron(first_q, core_atom, x_dir, psi, wg, data_, dvxc_modes_r);
    ASSERT_TRUE(row_error_.empty()) << row_error_;

    // For a constant XC column only the G=0 core derivative contributes.
    // With a coreless column the adjoint half is the only nonzero term.
    const ModuleBase::ComplexMatrix &m = phon_.dynmat_accum();
    std::vector<std::complex<double>> drhoc_g;
    rho.compute_drhoc_g(ucell_, core_atom, x_dir, q_cart_, drhoc_g);
    ASSERT_EQ(static_cast<int>(drhoc_g.size()), pw_rho_.npw);
    const int g0 = pw_rho_.ig_gge0;
    ASSERT_GE(g0, 0);
    ASSERT_LT(g0, pw_rho_.npw);
    const double mass_pair = ucell_.atoms[first_atom].mass * ucell_.atoms[core_atom].mass;
    const std::complex<double> half_core = 0.5 * ucell_.omega * std::conj(drhoc_g[g0]) / std::sqrt(mass_pair);
    for (int j = 0; j < 3; ++j)
    {
        const std::complex<double> expected = half_core * dvxc_modes_r[j].front();
        const double tolerance = 1.0e-10 * (1.0 + std::abs(expected));
        ASSERT_GT(std::abs(expected), tolerance);
        const double abs_error = std::abs(m(3, j) - expected);
        EXPECT_NEAR(abs_error, 0.0, tolerance) << "j=" << j << " got " << m(3, j) << " expect " << expected;
    }

    row_error_ = phon_.accumulate_electron(first_q, core_atom, y_dir, psi, wg, data_, dvxc_modes_r);
    ASSERT_TRUE(row_error_.empty()) << row_error_;
    const std::complex<double> e34 = m(3, 4);
    const std::complex<double> e43 = m(4, 3);
    EXPECT_NEAR(e43.real(), e34.real(), 1.0e-12);
    EXPECT_NEAR(e43.imag(), -e34.imag(), 1.0e-12);
}

TEST_F(DFPTPhonElecTest, RequiresOnlyOccupiedResponsesAtEveryK)
{
    constexpr int nk = 2;
    const int nbands = 2;
    const int occupied = 0;
    const int first_g = 0;
    const int second_k = 1;
    const bool gamma_only = false;
    const int fft_mode = 0;
    const ModuleBase::Vector3<double> k_points[nk] = {k_d_, {}};
    ModulePW::PW_Basis_K wfc_basis;
    wfc_basis.initgrids(ucell_.lat0, latvec_, pw_rho_.nx, pw_rho_.ny, pw_rho_.nz);
    wfc_basis.initparameters(gamma_only, dfpt_test::ecutwfc, nk, k_points);
    wfc_basis.fft_bundle.initfftmode(fft_mode);
    wfc_basis.setuptransform();
    wfc_basis.collect_local_pw();
    pert_.init(ucell_, &pw_rho_, &wfc_basis, sf_);
    const int nspin = 1;
    data_.init(&qlist_, nk, nbands, wfc_basis.npwk_max, pw_rho_.nrxx, nspin, ucell_.nat, nullptr);
    psi::Psi<std::complex<double>> psi_g;
    psi_g.resize(nk, nbands, wfc_basis.npwk_max);
    psi_g.zero_out();
    ModuleBase::matrix wg(nk, nbands);
    wg.zero_out();
    std::vector<std::vector<std::vector<std::complex<double>>>> dpsi_disp(nk);
    for (int ik = 0; ik < nk; ++ik)
    {
        wg(ik, occupied) = 1.0;
        psi_g(ik, occupied, first_g) = 1.0;
        ModuleDFPT::DFPT_KQ_Basis response_basis;
        response_basis.init(&wfc_basis, &pw_rho_, q_cart_, ik);
        const int npw_kq = response_basis.get_npwk();
        ASSERT_GT(npw_kq, 1);
        dpsi_disp[ik].emplace_back(npw_kq);
        data_.set_dpsi(first_q, ik, occupied, dpsi_disp[ik][occupied]);
    }
    // Working slots from another column cannot replace a missing displacement.
    row_error_ = phon_.accumulate_electron(first_q, first_atom, x_dir, psi_g, wg, data_, no_core_);
    EXPECT_THAT(row_error_, testing::HasSubstr("k list"));
    data_.set_dpsi_disp(first_atom, x_dir, dpsi_disp);
    row_error_ = phon_.accumulate_electron(first_q, first_atom, x_dir, psi_g, wg, data_, no_core_);
    ASSERT_TRUE(row_error_.empty()) << row_error_;
    const std::vector<std::complex<double>> prev_dpsi = dpsi_disp[second_k][occupied];
    dpsi_disp[second_k][occupied].pop_back();
    data_.set_dpsi_disp(first_atom, x_dir, dpsi_disp);
    row_error_ = phon_.accumulate_electron(first_q, first_atom, x_dir, psi_g, wg, data_, no_core_);
    EXPECT_THAT(row_error_, testing::HasSubstr("k_index=1 band_index=0"));
    EXPECT_EQ(data_.get_dpsi(first_q, second_k, occupied), prev_dpsi);
    dpsi_disp[second_k].clear();
    data_.set_dpsi_disp(first_atom, x_dir, dpsi_disp);
    row_error_ = phon_.accumulate_electron(first_q, first_atom, x_dir, psi_g, wg, data_, no_core_);
    EXPECT_THAT(row_error_, testing::HasSubstr("k_index=1 band_index=0"));
    EXPECT_EQ(data_.get_dpsi(first_q, second_k, occupied), prev_dpsi);
}

TEST_F(DFPTPhonElecTest, NlccDiagonalUsesUnshiftedCoreCutoff)
{
    dfpt_test::make_nlcc_two_atom_cell(ucell_);
    SetupPhon(k_d_, q_d_);
    const int core_atom = 1;
    const int core_x = 3 * core_atom + x_dir;
    // In the cubic cell, q moves the -x harmonic inside the first G shell.
    const ModuleBase::Vector3<double> minus_x(-1.0, 0.0, 0.0);
    const ModuleBase::Vector3<double> shell_g = minus_x * ucell_.G;
    const ModuleBase::Vector3<double> shifted_g = shell_g + q_cart_;
    const double shell_g2 = shell_g.norm2();
    const double between = 0.5 * (shifted_g.norm2() + shell_g2);
    const double below = 0.5 * shell_g2;
    // A point potential, zero weights and zero XC response isolate the core diagonal.
    const int nmodes = 3 * ucell_.nat;
    const std::vector<std::complex<double>> zero_field(pw_rho_.nrxx);
    const std::vector<std::vector<std::complex<double>>> zero_dvxc(nmodes, zero_field);
    std::vector<double> vxc_r(pw_rho_.nrxx, 0.0);
    vxc_r[0] = 1.0;
    const psi::Psi<std::complex<double>> psi_g = single_pw_psi();
    const ModuleBase::matrix wg(1, 2, true);
    const std::vector<std::complex<double>> zero_dpsi(kq_.get_npwk());
    data_.set_dpsi_disp(core_atom, x_dir, {{zero_dpsi}});
    const ModuleDFPT::DFPT_Rho::Config config = {
        1, pw_rho_.nrxx, &pw_rho_, &pw_wfc_, ucell_.G, "rho_plain", 0.4, 0.0, 0};
    ModuleDFPT::DFPT_Rho rho;
    phon_.set_rho(&rho);
    phon_.set_vxc_r(&vxc_r);
    for (double cutoff : {below, between, shell_g2})
    {
        rho.init(config, cutoff);
        phon_.clear_elec_dyn();
        row_error_ = phon_.accumulate_electron(first_q, core_atom, x_dir, psi_g, wg, data_, zero_dvxc);
        ASSERT_TRUE(row_error_.empty()) << row_error_;
        const double diag_xx = phon_.dynmat_accum()(core_x, core_x).real();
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

#include "dfpt_test_tool.h"
#include "source_base/matrix3.h"
#include "source_cell/stru_fac.h"
#include "source_pw/module_dfpt/dfpt_pert.h"

#include "gtest/gtest.h"
#include <algorithm>
#include <cmath>
#include <complex>
#include <iostream>
#include <vector>

namespace
{
using Vec = ModuleBase::Vector3<double>;
using Complex = std::complex<double>;
using Table = std::vector<std::vector<Complex>>;

constexpr int atom_type = 0;
constexpr int atom_in_type = 0;
constexpr int atom_idx = 0;
constexpr int ik = 0;
constexpr int nk = 1;
constexpr int one_band = 1;
constexpr int two_bands = 2;
constexpr bool k_first = true;
constexpr double disp_tol = 1e-7;

class NonlocalPerturbation : public ::testing::Test
{
  protected:
    UnitCell cell;
    ModuleBase::Matrix3 lattice;
    ModulePW::PW_Basis rho;
    ModulePW::PW_Basis_K wfc;
    Structure_Factor sf;
    ModuleDFPT::DFPT_Pert pert;
    Vec q_cart;
    std::vector<Vec> gk;
    std::vector<Vec> gkq;

    void SetUp() override
    {
        dfpt_test::setup_cell(cell, lattice);
        ModuleCell::QList qlist;
        ModuleDFPT::DFPT_PW_Data q_response;
        const Vec k_frac(-.13, 0, -.07);
        const Vec q_frac(.13, 0, .07);
        dfpt_test::setup_bases(rho, wfc, qlist, q_response, cell, k_frac, q_frac, two_bands, q_cart);
        pert.init(cell, &rho, &wfc, sf);
        ModuleDFPT::DFPT_KQ_Basis kq_basis;
        kq_basis.init(&wfc, &rho, q_cart, ik);
        gk.resize(wfc.npwk[ik]);
        for (int ig = 0; ig < wfc.npwk[ik]; ++ig)
        {
            gk[ig] = wfc.getgpluskcar(ik, ig);
        }
        const int npw_kq = kq_basis.get_npwk();
        gkq.resize(npw_kq);
        for (int ig = 0; ig < npw_kq; ++ig)
        {
            gkq[ig] = kq_basis.get_gpluskq(ig);
        }
        const bool no_gk = gk.empty();
        const bool no_gkq = gkq.empty();
        ASSERT_FALSE(no_gk);
        ASSERT_FALSE(no_gkq);
    }

    void TearDown() override
    {
        delete[] cell.atoms;
        cell.atoms = nullptr;
    }

    // Build V_nl(tau) psi from the two projector tables and the full D matrix.
    Table vnl_at_tau(const psi::Psi<Complex> &psi_k, const Vec &tau)
    {
        Vec &atom_tau = cell.atoms[atom_type].tau[atom_in_type];
        const Vec tau_eq = atom_tau;
        atom_tau = tau;
        Table vkb_k;
        Table vkb_kq;
        pert.build_vkb(atom_type, atom_in_type, gk, vkb_k);
        pert.build_vkb(atom_type, atom_in_type, gkq, vkb_kq);
        atom_tau = tau_eq;

        const pseudo &pp = cell.atoms[atom_type].ncpp;
        std::vector<int> beta_idx;
        std::vector<int> m_index;
        for (int ib = 0; ib < pp.nbeta; ++ib)
        {
            for (int m = 0; m <= 2 * pp.lll[ib]; ++m)
            {
                beta_idx.push_back(ib);
                m_index.push_back(m);
            }
        }
        const int nproj = static_cast<int>(beta_idx.size());
        EXPECT_EQ(nproj, pp.nh);
        const int nbands = psi_k.get_nbands();
        const size_t npw_kq = gkq.size();
        const std::vector<Complex> zero_band(npw_kq);
        Table vnl_psi(nbands, zero_band);
        for (int band = 0; band < nbands; ++band)
        {
            std::vector<Complex> beta_psi(pp.nh);
            for (int mu = 0; mu < pp.nh; ++mu)
            {
                for (int ig = 0; ig < wfc.npwk[ik]; ++ig)
                {
                    beta_psi[mu] += std::conj(vkb_k[mu][ig]) * psi_k(ik, band, ig);
                }
            }
            for (int mu = 0; mu < pp.nh; ++mu)
            {
                Complex d_beta_psi = 0.0;
                for (int nu = 0; nu < pp.nh; ++nu)
                {
                    if (m_index[mu] == m_index[nu])
                    {
                        d_beta_psi += pp.dion(beta_idx[mu], beta_idx[nu]) * beta_psi[nu];
                    }
                }
                for (size_t ig = 0; ig < npw_kq; ++ig)
                {
                    vnl_psi[band][ig] += vkb_kq[mu][ig] * d_beta_psi;
                }
            }
        }
        return vnl_psi;
    }

    Table fd_dvnl_dtau(const psi::Psi<Complex> &psi_k, int dir)
    {
        constexpr double dtau = 1e-5;
        Vec shift;
        shift[dir] = dtau;
        const Vec tau_plus = cell.atoms[atom_type].tau[atom_in_type] + shift;
        const Vec tau_minus = cell.atoms[atom_type].tau[atom_in_type] - shift;
        Table vnl_psi_p = vnl_at_tau(psi_k, tau_plus);
        const Table vnl_psi_m = vnl_at_tau(psi_k, tau_minus);
        const double span_bohr = 2 * dtau * cell.lat0;
        for (size_t band = 0; band < vnl_psi_p.size(); ++band)
        {
            for (size_t ig = 0; ig < gkq.size(); ++ig)
            {
                vnl_psi_p[band][ig] = (vnl_psi_p[band][ig] - vnl_psi_m[band][ig]) / span_bohr;
            }
        }
        return vnl_psi_p;
    }
};

// Map the high 24 bits of a reproducible linear congruential sequence to [-1, 1).
double sample_psi(unsigned &seed)
{
    constexpr unsigned multiplier = 1664525u;
    constexpr unsigned increment = 1013904223u;
    constexpr unsigned low_bits = 8;
    constexpr unsigned mask = 0xffffff;
    constexpr double levels = mask + 1u;
    seed = seed * multiplier + increment;
    return ((seed >> low_bits) & mask) / levels * 2.0 - 1.0;
}

TEST_F(NonlocalPerturbation, DVnlDtauMatchesOperatorFiniteDifference)
{
    dfpt_test::make_nc_atom(cell);
    const int npw = wfc.npwk[ik];
    psi::Psi<Complex> psi_k(nk, two_bands, npw, npw, k_first);
    unsigned seed = 20260814u;
    for (int band = 0; band < two_bands; ++band)
    {
        double psi_norm2 = 0.0;
        for (int ig = 0; ig < npw; ++ig)
        {
            const double psi_im = sample_psi(seed);
            const double psi_re = sample_psi(seed);
            const Complex psi_g(psi_re, psi_im);
            psi_k(ik, band, ig) = psi_g;
            psi_norm2 += std::norm(psi_g);
        }
        const double psi_norm = std::sqrt(psi_norm2);
        for (int ig = 0; ig < npw; ++ig)
        {
            psi_k(ik, band, ig) /= psi_norm;
        }
    }

    constexpr int dir_y = 1;
    Table dvnl_psi;
    pert.dVnl_dtau(atom_idx, dir_y, q_cart, psi_k, ik, dvnl_psi);
    const Table fd_dvnl = fd_dvnl_dtau(psi_k, dir_y);
    const int nbands = static_cast<int>(dvnl_psi.size());
    ASSERT_EQ(nbands, two_bands);
    const size_t npw_kq = gkq.size();
    for (int band = 0; band < two_bands; ++band)
    {
        const size_t ncoeff = dvnl_psi[band].size();
        ASSERT_EQ(ncoeff, npw_kq);
        for (size_t ig = 0; ig < npw_kq; ++ig)
        {
            const double dvnl_re = dvnl_psi[band][ig].real();
            const double dvnl_im = dvnl_psi[band][ig].imag();
            const double fd_re = fd_dvnl[band][ig].real();
            const double fd_im = fd_dvnl[band][ig].imag();
            EXPECT_NEAR(dvnl_re, fd_re, disp_tol);
            EXPECT_NEAR(dvnl_im, fd_im, disp_tol);
        }
    }
}

TEST_F(NonlocalPerturbation, CoupledFDisplacementMatchesTheDisplacedOperator)
{
    dfpt_test::make_spdf_atom(cell);
    const int npw = wfc.npwk[ik];
    psi::Psi<Complex> psi_k(nk, one_band, npw, npw, k_first);
    constexpr int band = 0;
    constexpr double phase_step = 0.37;
    constexpr double unit_modulus = 1.0;
    const double psi_norm = std::sqrt(npw);
    for (int ig = 0; ig < npw; ++ig)
    {
        const double angle = phase_step * ig;
        psi_k(ik, band, ig) = std::polar(unit_modulus, angle) / psi_norm;
    }
    for (int dir = 0; dir < 3; ++dir)
    {
        Table dvnl_psi;
        pert.dVnl_dtau(atom_idx, dir, q_cart, psi_k, ik, dvnl_psi);
        const Table fd_dvnl = fd_dvnl_dtau(psi_k, dir);
        const int nbands = static_cast<int>(dvnl_psi.size());
        ASSERT_EQ(nbands, one_band);
        const size_t npw_kq = gkq.size();
        const size_t ncoeff = dvnl_psi[band].size();
        ASSERT_EQ(ncoeff, npw_kq);
        for (size_t ig = 0; ig < npw_kq; ++ig)
        {
            const Complex delta = dvnl_psi[band][ig] - fd_dvnl[band][ig];
            const double error = std::abs(delta);
            EXPECT_NEAR(error, 0., disp_tol);
        }
    }
}

TEST_F(NonlocalPerturbation, MixedDerivativeOfSinglePlaneWave)
{
    dfpt_test::make_nc_atom(cell);
    // With zero net momentum transfer the two projector tables share the k basis.
    gkq = gk;
    const ModuleBase::Vector3<double> gamma;
    const int npw = wfc.npwk[ik];
    psi::Psi<std::complex<double>> psi_k(nk, one_band, npw, npw, k_first);
    psi_k.zero_out();
    const int band = 0;
    const int incoming = 0;
    psi_k(ik, band, incoming) = std::complex<double>(0.75, -0.25);
    const ModuleBase::Vector3<double> &tau = cell.atoms[atom_type].tau[atom_in_type];
    const std::vector<std::vector<std::complex<double>>> vnl_psi = vnl_at_tau(psi_k, tau);
    const int dir_x = 0;
    const int dir_z = 2;
    std::vector<std::vector<std::complex<double>>> d2vnl_psi;
    pert.apply_d2vnl(atom_idx, dir_x, dir_z, gamma, psi_k, ik, d2vnl_psi);
    const int nbands = static_cast<int>(d2vnl_psi.size());
    ASSERT_EQ(nbands, one_band);
    const int n_coeffs = static_cast<int>(d2vnl_psi[band].size());
    ASSERT_EQ(n_coeffs, npw);
    // Differentiate the net atomic phase of the undifferentiated matrix element.
    const double tol = 2e-12;
    double peak_d2 = 0.0;
    for (int ig = 0; ig < npw; ++ig)
    {
        const ModuleBase::Vector3<double> dk = (gk[incoming] - gk[ig]) * cell.tpiba;
        const std::complex<double> ref_d2 = -dk.x * dk.z * vnl_psi[band][ig];
        const std::complex<double> delta = d2vnl_psi[band][ig] - ref_d2;
        const double error = std::abs(delta);
        EXPECT_LT(error, tol);
        const double magnitude = std::abs(ref_d2);
        peak_d2 = std::max(peak_d2, magnitude);
    }
    EXPECT_GT(peak_d2, tol);
}

TEST_F(NonlocalPerturbation, MissingAtomClearsBothDerivatives)
{
    const int npw = wfc.npwk[ik];
    psi::Psi<std::complex<double>> psi_k(nk, one_band, npw, npw, k_first);
    psi_k.zero_out();
    const int dir_x = 0;
    const int missing_atom = cell.nat;
    const ModuleBase::Vector3<double> gamma;
    std::vector<std::vector<std::complex<double>>> dvnl_psi(one_band);
    std::vector<std::vector<std::complex<double>>> d2vnl_psi(one_band);
    pert.dVnl_dtau(missing_atom, dir_x, q_cart, psi_k, ik, dvnl_psi);
    pert.apply_d2vnl(missing_atom, dir_x, dir_x, gamma, psi_k, ik, d2vnl_psi);
    const bool no_dvnl = dvnl_psi.empty();
    const bool no_d2vnl = d2vnl_psi.empty();
    EXPECT_TRUE(no_dvnl);
    EXPECT_TRUE(no_d2vnl);
}

TEST_F(NonlocalPerturbation, NonlocalPathRejectsUltrasoft)
{
    ::testing::FLAGS_gtest_death_test_style = "threadsafe";
    dfpt_test::make_nc_atom(cell);
    cell.atoms[atom_type].ncpp.tvanp = true;
    const int npw = wfc.npwk[ik];
    psi::Psi<Complex> psi_k(nk, one_band, npw, npw, k_first);
    psi_k.zero_out();
    Table dvnl_psi;
    constexpr int dir_x = 0;
    EXPECT_EXIT(
        {
            std::streambuf *error_stream = std::cerr.rdbuf();
            std::cout.rdbuf(error_stream);
            pert.dVnl_dtau(atom_idx, dir_x, q_cart, psi_k, ik, dvnl_psi);
        },
        ::testing::ExitedWithCode(1), "separable pseudopotentials only");
}
} // namespace

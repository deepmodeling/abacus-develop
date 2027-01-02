#include "gmock/gmock.h"
#include "gtest/gtest.h"
#include <cmath>
#include <complex>
#include <vector>

// serial unit test of the first-order perturbation potential (C1).
// Everything here runs without __MPI: the plane-wave bases are built through
// the real serial initgrids/initparameters/setuptransform path on a shared
// FFT grid, exactly like the production setup_pwrho/setup_pwwfc sequence.

#include "dfpt_test_tool.h"
#include "source_base/constants.h"
#include "source_base/matrix3.h"
#include "source_base/vector3.h"
#include "source_basis/module_pw/pw_basis.h"
#include "source_basis/module_pw/pw_basis_k.h"
#include "source_cell/atom_pseudo.h"
#include "source_cell/atom_spec.h"
#include "source_cell/qlist.h"
#include "source_cell/stru_fac.h"
#include "source_cell/unitcell.h"
#include "source_psi/psi.h"
#include "source_pw/module_dfpt/dfpt_pert.h"
#include "source_pw/module_dfpt/dfpt_pw_data.h"
#include "source_pw/module_pwdft/dftu_base.h"

// Local potential, FFT convolution and DFT+U provider checks.
class DFPTPertSerialTest : public ::testing::Test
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

    // default (k, q): q generic, k = -q so k+q = 0; tau of atom 0
    const ModuleBase::Vector3<double> k_d_{-0.13, 0.0, -0.07};
    const ModuleBase::Vector3<double> q_d_{0.13, 0.0, 0.07};
    const ModuleBase::Vector3<double> tau_{1.1, 2.3, 0.7};

    void SetUp() override
    {
        dfpt_test::setup_cell(ucell_, latvec_);
        dfpt_test::setup_bases(pw_rho_, pw_wfc_, qlist_, data_, ucell_, k_d_, q_d_, 2, q_cart_);
        pert_.init(ucell_, &pw_rho_, &pw_wfc_, sf_);
    }

    void TearDown() override
    {
        delete[] ucell_.atoms;
        ucell_.atoms = nullptr;
    }
};

TEST_F(DFPTPertSerialTest, RhoGvecMatchesDistributedGcar)
{
    ASSERT_GT(pw_rho_.npw, 0);
    for (int ig = 0; ig < pw_rho_.npw; ++ig)
    {
        ModuleBase::Vector3<double> g;
        pert_.rho_gvec(ig, g);
        EXPECT_DOUBLE_EQ(g.x, pw_rho_.gcar[ig].x);
        EXPECT_DOUBLE_EQ(g.y, pw_rho_.gcar[ig].y);
        EXPECT_DOUBLE_EQ(g.z, pw_rho_.gcar[ig].z);
    }
}

TEST_F(DFPTPertSerialTest, ShiftedZeroUsesFractionalCoordinates)
{
    // Shear with unchanged volume. Along x, a right multiplication by
    // latvec would double the squared fractional norm.
    ucell_.latvec.e12 = ucell_.latvec.e11;
    ucell_.GT = ucell_.latvec.Inverse();
    ucell_.G = ucell_.GT.Transpose();
    const int nbands = 2;
    dfpt_test::setup_bases(pw_rho_, pw_wfc_, qlist_, data_, ucell_, k_d_, q_d_, nbands, q_cart_);
    // Fold along z so the small x shift survives without cancellation.
    int ig_z = -1;
    for (int ig = 0; ig < pw_rho_.npw; ++ig)
    {
        const ModuleBase::Vector3<double> &g = pw_rho_.gcar[ig];
        const bool on_z_axis = g.x == 0.0 && g.y == 0.0 && g.z != 0.0;
        if (on_z_axis)
        {
            ig_z = ig;
            break;
        }
    }
    ASSERT_GE(ig_z, 0);
    const int atom = 0;
    const int x_dir = 0;
    const std::complex<double> zero;
    std::vector<std::complex<double>> dv_g;
    const ModuleBase::Vector3<double> minus_g = -pw_rho_.gdirect[ig_z];
    const double near_zero = 8.0e-11;
    const double boundary = 1.0e-10;
    const double finite_q = 5.0e-7;
    const double edge_bohr = dfpt_test::cubic_edge * ucell_.lat0;
    const double strength = ModuleBase::FOUR_PI * ModuleBase::e2 * ucell_.atoms[atom].ncpp.zv / ucell_.omega;
    const double unit_modulus = 1.0;
    for (const double shift : {0.0, near_zero, boundary, finite_q, -finite_q})
    {
        const ModuleBase::Vector3<double> shift_frac(shift, 0.0, 0.0);
        const ModuleBase::Vector3<double> q_frac = minus_g + shift_frac;
        pert_.dvloc_frac(atom, x_dir, q_frac, dv_g);
        const std::complex<double> dv = dv_g.at(ig_z);
        if (std::abs(shift) < boundary)
        {
            EXPECT_EQ(dv, zero);
            continue;
        }
        const double wave_x = ModuleBase::TWO_PI * shift / edge_bohr;
        const double angle = -wave_x * tau_.x * ucell_.lat0;
        const std::complex<double> phase = std::polar(unit_modulus, angle);
        const std::complex<double> scaled_dv = wave_x * dv / strength;
        const std::complex<double> expected = ModuleBase::IMAG_UNIT * phase;
        const std::complex<double> difference = scaled_dv - expected;
        const double error = std::abs(difference);
        EXPECT_LT(error, 1.0e-12) << shift;
    }
}

TEST_F(DFPTPertSerialTest, FractionalBoundaryIsIndependentOfLatticeScale)
{
    // One Coulomb ion at the origin. For finite q, q_x dV/dtau_x is purely imaginary.
    const int atom = 0;
    const int x_dir = 0;
    const ModuleBase::Vector3<double> origin;
    ucell_.atoms[atom].tau[0] = origin;
    const double edge_bohr = 14.0;
    const double boundary = 1.0e-10;
    const double inside = std::nextafter(boundary, 0.0);
    const double outside = std::nextafter(boundary, 1.0);
    for (const double lat0 : {edge_bohr, 2.0})
    {
        dfpt_test::set_cubic_rho(ucell_, pw_rho_, edge_bohr, lat0);
        ASSERT_GE(pw_rho_.ig_gge0, 0);
        const double strength = ModuleBase::FOUR_PI * ModuleBase::e2 * ucell_.atoms[atom].ncpp.zv / ucell_.omega;
        for (const double qx : {-outside, -boundary, -inside, inside, boundary, outside})
        {
            const ModuleBase::Vector3<double> q_frac(qx, 0.0, 0.0);
            std::vector<std::complex<double>> dv_g;
            pert_.dvloc_frac(atom, x_dir, q_frac, dv_g);
            const double wave_x = ModuleBase::TWO_PI * qx / edge_bohr;
            const std::complex<double> scaled_dv = wave_x * dv_g.at(pw_rho_.ig_gge0) / strength;
            const std::complex<double> expected_dv = std::abs(qx) < boundary ? 0.0 : ModuleBase::IMAG_UNIT;
            const std::complex<double> difference = scaled_dv - expected_dv;
            const double error = std::abs(difference);
            EXPECT_LT(error, 1.0e-12) << lat0 << " " << qx;
        }
    }
}

TEST_F(DFPTPertSerialTest, RadialLocalPotentialRetainsSmallWaveCoulombTail)
{
    // V(r) = -Z e^2 erf(r)/r, r in bohr. Its Fourier transform is the
    // Coulomb kernel times exp(-|Q|^2/4), including at arbitrarily small nonzero Q.
    dfpt_test::make_nc_atom(ucell_);
    const int atom = 0;
    const int x_dir = 0;
    pseudo &pp = ucell_.atoms[atom].ncpp;
    const double ze2 = pp.zv * ModuleBase::e2;
    pp.vloc_at[0] = -2.0 * ze2 / std::sqrt(ModuleBase::PI);
    for (int ir = 1; ir < pp.msh; ++ir)
    {
        const double radius = pp.r[ir];
        pp.vloc_at[ir] = -ze2 * std::erf(radius) / radius;
    }
    const int origin = pw_rho_.ig_gge0;
    ASSERT_GE(origin, 0);
    const double edge_bohr = dfpt_test::cubic_edge * ucell_.lat0;
    const double strength = ModuleBase::FOUR_PI * ze2 / ucell_.omega;
    const double small_q = 1.0e-8;
    const double generic_q = 0.125;
    std::vector<std::complex<double>> dv_g;
    for (const double qx : {0.0, small_q, -small_q, generic_q})
    {
        const ModuleBase::Vector3<double> q_frac(qx, 0.0, 0.0);
        pert_.dvloc_frac(atom, x_dir, q_frac, dv_g);
        const std::complex<double> dv = dv_g.at(origin);
        if (qx == 0.0)
        {
            const std::complex<double> zero;
            EXPECT_EQ(dv, zero);
            continue;
        }
        const double wave_x = ModuleBase::TWO_PI * qx / edge_bohr;
        const double exponent = -0.25 * wave_x * wave_x;
        const double angle = -wave_x * tau_.x * ucell_.lat0;
        const double gaussian = std::exp(exponent);
        const std::complex<double> expected = ModuleBase::IMAG_UNIT * std::polar(gaussian, angle);
        const std::complex<double> scaled_dv = wave_x * dv / strength;
        const std::complex<double> difference = scaled_dv - expected;
        const double error = std::abs(difference);
        EXPECT_LT(error, 1.0e-12) << qx;
    }
}

TEST_F(DFPTPertSerialTest, DVlocDtauMatchesFiniteDifference)
{
    const int atom = 0;
    const ModuleBase::Vector3<double> gamma;
    const double eps = 1.0e-6; // lat0 units
    for (const ModuleBase::Vector3<double> &q_frac : {q_d_, gamma})
    {
        const ModuleBase::Vector3<double> q_cart = q_frac * ucell_.G;
        for (int dir = 0; dir < 3; dir += 2)
        {
            std::vector<std::complex<double>> dv;
            pert_.dvloc_frac(atom, dir, q_frac, dv);
            ASSERT_EQ(dv.size(), static_cast<size_t>(pw_rho_.npw));
            ModuleBase::Vector3<double> d(0.0, 0.0, 0.0);
            d[dir] = 1.0;
            for (int ig = 0; ig < pw_rho_.npw; ++ig)
            {
                const ModuleBase::Vector3<double> w = pw_rho_.gcar[ig] + q_cart;
                if (w.norm2() == 0.0)
                {
                    EXPECT_EQ(dv[ig], std::complex<double>(0.0, 0.0));
                    continue;
                }
                // finite difference of vloc(|Delta+q|) e^{-i 2pi (Delta+q).tau}
                // per bohr of displacement (GS stru_fac phase convention)
                const double ap = -ModuleBase::TWO_PI * (w * (tau_ + eps * d));
                const double am = -ModuleBase::TWO_PI * (w * (tau_ - eps * d));
                const std::complex<double> fd =
                    dfpt_test::vloc_coulomb(ucell_.atoms[0].ncpp.zv, ucell_.omega, (w * w) * ucell_.tpiba2) *
                    (std::polar(1.0, ap) - std::polar(1.0, am)) / (2.0 * eps * dfpt_test::lat0);
                EXPECT_NEAR(dv[ig].real(), fd.real(), 1.0e-9);
                EXPECT_NEAR(dv[ig].imag(), fd.imag(), 1.0e-9);
            }
        }
    }
}

TEST_F(DFPTPertSerialTest, ApplyDvConvolutionMatchesAnalyticMatrixElement)
{
    pert_.build_dv(0, 0, 0, data_); // atom 0 displaced along x, q = q_d_
    EXPECT_EQ(data_.get_pert_atom(), 0);
    EXPECT_EQ(data_.get_pert_dir(), 0);

    // stored reciprocal coefficients equal the analytic ones
    const std::vector<std::complex<double>> dv_recip = data_.get_dv_recip_c(0, 0);
    ASSERT_EQ(dv_recip.size(), static_cast<size_t>(pw_rho_.npw));
    for (int ig = 0; ig < pw_rho_.npw; ++ig)
    {
        const std::complex<double> expect = dfpt_test::analytic_dvloc(ucell_, tau_, 0, pw_rho_.gcar[ig] + q_cart_);
        EXPECT_NEAR(dv_recip[ig].real(), expect.real(), 1.0e-9);
        EXPECT_NEAR(dv_recip[ig].imag(), expect.imag(), 1.0e-9);
    }

    // wavefunctions: band 0 = single plane wave at k, band 1 = two components
    const int npwk = pw_wfc_.npwk[0];
    const ModuleBase::Vector3<double> kc = pw_wfc_.kvec_c[0];
    int ig_zero = -1, ig_x = -1, ig_y = -1;
    for (int ig = 0; ig < npwk; ++ig)
    {
        const long long key = dfpt_test::gkey(pw_wfc_.getgpluskcar(0, ig) - kc, dfpt_test::cubic_edge);
        if (key == dfpt_test::fkey(0, 0, 0))
        {
            ig_zero = ig;
        }
        else if (key == dfpt_test::fkey(1, 0, 0))
        {
            ig_x = ig;
        }
        else if (key == dfpt_test::fkey(0, 1, 0))
        {
            ig_y = ig;
        }
    }
    ASSERT_GE(ig_zero, 0);
    ASSERT_GE(ig_x, 0);
    ASSERT_GE(ig_y, 0);

    psi::Psi<std::complex<double>> psi(1, 2, npwk, npwk, true);
    psi.zero_out();
    psi(0, 0, ig_zero) = std::complex<double>(1.0, 0.0);
    psi(0, 1, ig_x) = std::complex<double>(0.7, 0.0);
    psi(0, 1, ig_y) = std::complex<double>(0.3, 0.2);

    pert_.apply_dv(0, 0, psi, data_);

    // expected: dpsi(G'') = sum_G' psi(G') c(G''-G'), c = analytic dVloc
    ModuleDFPT::DFPT_KQ_Basis kq;
    kq.init(&pw_wfc_, &pw_rho_, q_cart_, 0);
    const ModuleBase::Vector3<double> g1(0.1, 0.0, 0.0), g2(0.0, 0.1, 0.0);
    const std::vector<std::complex<double>> d0 = data_.get_dpsi(0, 0, 0);
    const std::vector<std::complex<double>> d1 = data_.get_dpsi(0, 0, 1);
    ASSERT_EQ(d0.size(), static_cast<size_t>(kq.get_npwk()));
    ASSERT_EQ(d1.size(), static_cast<size_t>(kq.get_npwk()));
    for (int igl = 0; igl < kq.get_npwk(); ++igl)
    {
        const ModuleBase::Vector3<double> gpp = kq.get_gcar(igl);
        const std::complex<double> e0 = dfpt_test::analytic_dvloc(ucell_, tau_, 0, gpp + q_cart_);
        const std::complex<double> e1 =
            0.7 * dfpt_test::analytic_dvloc(ucell_, tau_, 0, gpp - g1 + q_cart_) +
            std::complex<double>(0.3, 0.2) * dfpt_test::analytic_dvloc(ucell_, tau_, 0, gpp - g2 + q_cart_);
        EXPECT_NEAR(d0[igl].real(), e0.real(), 1.0e-8);
        EXPECT_NEAR(d0[igl].imag(), e0.imag(), 1.0e-8);
        EXPECT_NEAR(d1[igl].real(), e1.real(), 1.0e-8);
        EXPECT_NEAR(d1[igl].imag(), e1.imag(), 1.0e-8);
    }
}

TEST_F(DFPTPertSerialTest, BuildDvWithInactiveDftuIsPurePW)
{
    // a wired but unusable provider (occupation matrices not initialized)
    // must not change the assembled first-order potential (U0 reservation);
    // DFPT_PW::init additionally rejects a wired provider outright
    ModuleDFPT::DFPT_PW_Data data_plain;
    data_plain.init(&qlist_, 1, 2, pw_wfc_.npwk_max, pw_rho_.nrxx, 1, 1, nullptr);
    pert_.build_dv(0, 0, 1, data_plain);

    Plus_U_Base dftu;
    ModuleDFPT::DFPT_PW_Data data_u;
    data_u.init(&qlist_, 1, 2, pw_wfc_.npwk_max, pw_rho_.nrxx, 1, 1, &dftu);
    EXPECT_TRUE(data_u.with_u());
    EXPECT_FALSE(data_u.u_active());
    pert_.build_dv(0, 0, 1, data_u);

    const std::vector<std::complex<double>> dv_a = data_plain.get_dv_rc(0, 0);
    const std::vector<std::complex<double>> dv_b = data_u.get_dv_rc(0, 0);
    ASSERT_EQ(dv_a.size(), static_cast<size_t>(pw_rho_.nrxx));
    ASSERT_EQ(dv_a.size(), dv_b.size());
    for (size_t i = 0; i < dv_a.size(); ++i)
    {
        EXPECT_DOUBLE_EQ(dv_a[i].real(), dv_b[i].real());
        EXPECT_DOUBLE_EQ(dv_a[i].imag(), dv_b[i].imag());
    }
}

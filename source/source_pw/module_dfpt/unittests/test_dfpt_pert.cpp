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

TEST_F(DFPTPertSerialTest, RejectsIncomingKOutsideTheWavefunctionBasis)
{
    const int iq = 0;
    const int first_k = 0;
    const int atom = 0;
    const int x_dir = 0;
    const int extra_k = pw_wfc_.nks;
    const int nk = extra_k + 1;
    const int nbands = 1;
    const bool k_first = true;
    const int npw_k = pw_wfc_.npwk[first_k];
    const psi::Psi<std::complex<double>> psi_k(nk, nbands, npw_k, npw_k, k_first);
    const ModuleDFPT::DFPT_Pert::BareDV bare = pert_.build_dv(iq, atom, x_dir, data_);
    ModuleDFPT::DFPT_KQ_Basis kq;
    kq.init(&pw_wfc_, &pw_rho_, q_cart_, first_k);
    const std::vector<std::vector<std::complex<double>>> dv_psi = pert_.bare_dv_psi(bare, kq, extra_k, psi_k);
    ASSERT_EQ(dv_psi.size(), nbands);
    EXPECT_TRUE(dv_psi.front().empty());
}

TEST_F(DFPTPertSerialTest, BareActionMatchesAnalyticConvolutionWithoutChangingResponses)
{
    const int q_idx = 0;
    const int k_idx = 0;
    const int atom_idx = 0;
    const int x_dir = 0;
    const int y_dir = 1;
    const ModuleDFPT::DFPT_Pert::BareDV dv_x = pert_.build_dv(q_idx, atom_idx, x_dir, data_);
    const ModuleDFPT::DFPT_Pert::BareDV dv_y = pert_.build_dv(q_idx, atom_idx, y_dir, data_);
    EXPECT_EQ(dv_x.mode.q_idx, q_idx);
    EXPECT_EQ(dv_x.mode.atom, atom_idx);
    EXPECT_EQ(dv_x.mode.dir, x_dir);
    EXPECT_EQ(dv_y.mode.dir, y_dir);

    // Read the first field after preparing a different column at the same q.
    const size_t nrxx = pw_rho_.nrxx;
    const size_t nfield = dv_x.dv_loc_r.size();
    ASSERT_EQ(nfield, nrxx);
    const double dv_tol = 1.0e-9;
    std::vector<std::complex<double>> dv_recip(pw_rho_.npw);
    const std::complex<double> *dv_r = dv_x.dv_loc_r.data();
    std::complex<double> *dv_g = dv_recip.data();
    pw_rho_.real2recip(dv_r, dv_g);
    for (int ig = 0; ig < pw_rho_.npw; ++ig)
    {
        const ModuleBase::Vector3<double> gq = pw_rho_.gcar[ig] + q_cart_;
        const std::complex<double> dv_ref = dfpt_test::analytic_dvloc(ucell_, tau_, x_dir, gq);
        EXPECT_NEAR(dv_recip[ig].real(), dv_ref.real(), dv_tol);
        EXPECT_NEAR(dv_recip[ig].imag(), dv_ref.imag(), dv_tol);
    }

    // Incoming waves at Miller indices (000), (100) and (010).
    const int npwk = pw_wfc_.npwk[k_idx];
    const long long hkl_zero = dfpt_test::fkey(0, 0, 0);
    const long long hkl_x = dfpt_test::fkey(1, 0, 0);
    const long long hkl_y = dfpt_test::fkey(0, 1, 0);
    int ig_zero = -1;
    int ig_x = -1;
    int ig_y = -1;
    for (int ig = 0; ig < npwk; ++ig)
    {
        const ModuleBase::Vector3<double> g_cart = pw_wfc_.getgcar(k_idx, ig);
        const long long g_hkl = dfpt_test::gkey(g_cart, dfpt_test::cubic_edge);
        if (g_hkl == hkl_zero)
        {
            ig_zero = ig;
        }
        else if (g_hkl == hkl_x)
        {
            ig_x = ig;
        }
        else if (g_hkl == hkl_y)
        {
            ig_y = ig;
        }
    }
    ASSERT_GE(ig_zero, 0);
    ASSERT_GE(ig_x, 0);
    ASSERT_GE(ig_y, 0);

    const int single_pw = 0;
    const int mixed_pw = 1;
    const int nk = 1;
    const int nbands = 2;
    const bool k_first = true;
    psi::Psi<std::complex<double>> psi_g(nk, nbands, npwk, npwk, k_first);
    psi_g.zero_out();
    psi_g(k_idx, single_pw, ig_zero) = 1.0;
    const std::complex<double> amp_x(0.7, 0.0);
    const std::complex<double> amp_y(0.3, 0.2);
    psi_g(k_idx, mixed_pw, ig_x) = amp_x;
    psi_g(k_idx, mixed_pw, ig_y) = amp_y;

    ModuleDFPT::DFPT_KQ_Basis kq;
    kq.init(&pw_wfc_, &pw_rho_, q_cart_, k_idx);
    const int npw_kq = kq.get_npwk();
    ASSERT_GT(npw_kq, 0);
    // An empty first slot and a solved second band must both survive the action.
    const std::vector<std::complex<double>> prev_dpsi(npw_kq, {0.25, -0.5});
    data_.set_dpsi(q_idx, k_idx, mixed_pw, prev_dpsi);
    const ModuleDFPT::DFPT_PW_Data &response = data_;
    const std::vector<std::vector<std::complex<double>>> dv_psi = pert_.bare_dv_psi(dv_x, kq, k_idx, psi_g);
    EXPECT_TRUE(response.get_dpsi(q_idx, k_idx, single_pw).empty());
    EXPECT_EQ(response.get_dpsi(q_idx, k_idx, mixed_pw), prev_dpsi);
    ASSERT_EQ(dv_psi.size(), static_cast<size_t>(nbands));
    ASSERT_EQ(dv_psi[single_pw].size(), static_cast<size_t>(npw_kq));
    ASSERT_EQ(dv_psi[mixed_pw].size(), static_cast<size_t>(npw_kq));

    // Each incoming plane wave shifts the analytic local potential by its G.
    const double g_step = 1.0 / dfpt_test::cubic_edge;
    const ModuleBase::Vector3<double> g_x(g_step, 0.0, 0.0);
    const ModuleBase::Vector3<double> g_y(0.0, g_step, 0.0);
    const double action_tol = 1.0e-8;
    for (int ig = 0; ig < npw_kq; ++ig)
    {
        const ModuleBase::Vector3<double> gq = kq.get_gcar(ig) + q_cart_;
        const ModuleBase::Vector3<double> delta_x = gq - g_x;
        const ModuleBase::Vector3<double> delta_y = gq - g_y;
        const std::complex<double> dv_zero = dfpt_test::analytic_dvloc(ucell_, tau_, x_dir, gq);
        const std::complex<double> dv_gx = dfpt_test::analytic_dvloc(ucell_, tau_, x_dir, delta_x);
        const std::complex<double> dv_gy = dfpt_test::analytic_dvloc(ucell_, tau_, x_dir, delta_y);
        const std::complex<double> dv_mixed = amp_x * dv_gx + amp_y * dv_gy;
        EXPECT_NEAR(dv_psi[single_pw][ig].real(), dv_zero.real(), action_tol);
        EXPECT_NEAR(dv_psi[single_pw][ig].imag(), dv_zero.imag(), action_tol);
        EXPECT_NEAR(dv_psi[mixed_pw][ig].real(), dv_mixed.real(), action_tol);
        EXPECT_NEAR(dv_psi[mixed_pw][ig].imag(), dv_mixed.imag(), action_tol);
    }
}

TEST_F(DFPTPertSerialTest, BuildDvWithInactiveDftuIsPurePW)
{
    // An inactive DFT+U provider must leave repeated PW perturbations unchanged.
    const int q_idx = 0;
    const int atom_idx = 0;
    const int y_dir = 1;
    const int nk = 1;
    const int nbands = 2;
    const int nat = 1;
    const int nspin = 1;
    ModuleDFPT::DFPT_PW_Data pw_response;
    pw_response.init(&qlist_, nk, nbands, pw_wfc_.npwk_max, pw_rho_.nrxx, nspin, nat, nullptr);
    const ModuleDFPT::DFPT_Pert::BareDV dv_pw = pert_.build_dv(q_idx, atom_idx, y_dir, pw_response);
    const size_t grid_size = pw_rho_.nrxx;
    const size_t pw_size = dv_pw.dv_loc_r.size();
    ASSERT_EQ(pw_size, grid_size);

    Plus_U_Base dftu;
    ModuleDFPT::DFPT_PW_Data u_response;
    u_response.init(&qlist_, nk, nbands, pw_wfc_.npwk_max, pw_rho_.nrxx, nspin, nat, &dftu);
    const bool has_u = u_response.with_u();
    const bool active_u = u_response.u_active();
    ASSERT_TRUE(has_u);
    ASSERT_FALSE(active_u);
    const int rebuilds = 2;
    for (int step = 0; step < rebuilds; ++step)
    {
        const ModuleDFPT::DFPT_Pert::BareDV dv_u = pert_.build_dv(q_idx, atom_idx, y_dir, u_response);
        const size_t u_size = dv_u.dv_loc_r.size();
        ASSERT_EQ(u_size, pw_size);
        EXPECT_EQ(dv_u.dv_loc_r, dv_pw.dv_loc_r);
    }
}

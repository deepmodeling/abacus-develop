// DFPT_Rho direct sums, charge conservation, Hartree and NLCC response.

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
#include <vector>

namespace
{
const int only_q = 0;
const int only_k = 0;
const int first_band = 0;
} // namespace

class DFPTRhoTest : public ::testing::Test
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
        kq_.init(&pw_wfc_, &pw_rho_, q_cart_, only_k);
        rho_.init({1, pw_rho_.nrxx, &pw_rho_, &pw_wfc_, ucell_.G, std::string("rho_plain"), 0.4, 0.0});
    }

    static ModuleBase::Vector3<double> wrap_frac(ModuleBase::Vector3<double> displacement)
    {
        for (int axis = 0; axis < 3; ++axis)
        {
            displacement[axis] -= std::round(displacement[axis]);
        }
        return displacement;
    }

    // Unwrap each FFT point about the core site before averaging |drhoc(r)|^2.
    void check_centroid(
        const std::vector<std::complex<double>> &drhoc_g, const ModuleBase::Vector3<double> &site,
        double distance2_limit)
    {
        ASSERT_EQ(static_cast<int>(drhoc_g.size()), pw_rho_.npw);
        std::vector<std::complex<double>> drhoc_r(pw_rho_.nrxx);
        pw_rho_.recip2real(drhoc_g.data(), drhoc_r.data());
        ModuleBase::Vector3<double> offset;
        double drhoc_norm2 = 0.0;
        for (int ir = 0; ir < pw_rho_.nrxx; ++ir)
        {
            const int iz = ir % pw_rho_.nz;
            const int iy = (ir / pw_rho_.nz) % pw_rho_.ny;
            const int ix = ir / (pw_rho_.nz * pw_rho_.ny);
            const double fx = static_cast<double>(ix) / pw_rho_.nx;
            const double fy = static_cast<double>(iy) / pw_rho_.ny;
            const double fz = static_cast<double>(iz) / pw_rho_.nz;
            const ModuleBase::Vector3<double> delta = ModuleBase::Vector3<double>(fx, fy, fz) - site;
            const double weight = std::norm(drhoc_r[ir]);
            offset += weight * wrap_frac(delta);
            drhoc_norm2 += weight;
        }
        ASSERT_GT(drhoc_norm2, 0.0);
        const ModuleBase::Vector3<double> center = site + offset / drhoc_norm2;
        const ModuleBase::Vector3<double> to_site = center - site;
        const ModuleBase::Vector3<double> to_mirror = center + site;
        const ModuleBase::Vector3<double> near_site = wrap_frac(to_site);
        const double site_distance2 = near_site.norm2();
        const ModuleBase::Vector3<double> near_mirror = wrap_frac(to_mirror);
        const double mirror_dist2 = near_mirror.norm2();
        EXPECT_LT(site_distance2, distance2_limit);
        EXPECT_GT(mirror_dist2, 25.0 * site_distance2);
    }

    // Only band 0 contributes to the direct-sum and charge checks.
    void check_drho_g(const int first_g, const int end_g);

    void occupied_drho(const psi::Psi<std::complex<double>> &psi, double weight)
    {
        ModuleBase::matrix wg(1, nbands_);
        wg(0, 0) = weight;
        wg(0, 1) = 0.0;
        rho_.compute_drho(psi, wg, 0, data_);
    }
};

TEST_F(DFPTRhoTest, EqualOccupationSubspaceRotationPreservesTheDensity)
{
    // Rotate both occupied legs by a complex unitary matrix. Independent
    // per-band phases are a weaker test: they cannot detect a loss of the
    // cross-band cancellations required in a degenerate occupied space.
    const int npw_kq = kq_.get_npwk();
    const unsigned pw_seed = 20260815u;
    psi::Psi<std::complex<double>> states = dfpt_test::sample_states(pw_wfc_, npw_kq, nbands_, data_, pw_seed);
    const int second_band = 1;
    const std::vector<std::complex<double>> first_dpsi = data_.get_dpsi(only_q, only_k, first_band);
    const std::vector<std::complex<double>> second_dpsi = data_.get_dpsi(only_q, only_k, second_band);
    ASSERT_EQ(first_dpsi.size(), second_dpsi.size());
    ASSERT_EQ(first_dpsi.size(), static_cast<size_t>(npw_kq));
    ModuleBase::matrix weights(1, nbands_);
    weights(0, 0) = 1.0;
    weights(0, 1) = 1.0;
    rho_.compute_drho(states, weights, 0, data_);
    const std::vector<std::complex<double>> reference = data_.get_drho_g(0, 0);
    const psi::Psi<std::complex<double>> original = states;
    const double inverse_root_two = 1.0 / std::sqrt(2.0);
    const std::complex<double> imaginary(0.0, 1.0);
    for (int ig = 0; ig < pw_wfc_.npwk[0]; ++ig)
    {
        states(0, 0, ig) = inverse_root_two * (original(0, 0, ig) + imaginary * original(0, 1, ig));
        states(0, 1, ig) = inverse_root_two * (imaginary * original(0, 0, ig) + original(0, 1, ig));
    }
    for (int band = 0; band < nbands_; ++band)
    {
        std::vector<std::complex<double>> rotated(npw_kq);
        for (size_t ig = 0; ig < rotated.size(); ++ig)
        {
            rotated[ig] = band == first_band ? inverse_root_two * (first_dpsi[ig] + imaginary * second_dpsi[ig])
                                             : inverse_root_two * (imaginary * first_dpsi[ig] + second_dpsi[ig]);
        }
        data_.set_dpsi(only_q, only_k, band, rotated);
    }
    rho_.compute_drho(states, weights, 0, data_);
    const std::vector<std::complex<double>> actual = data_.get_drho_g(0, 0);
    ASSERT_EQ(actual.size(), reference.size());
    double scale = 0.0;
    double error = 0.0;
    for (size_t ig = 0; ig < actual.size(); ++ig)
    {
        scale += std::norm(reference[ig]);
        const std::complex<double> difference = actual[ig] - reference[ig];
        error += std::norm(difference);
    }
    ASSERT_GT(scale, 1.0e-12);
    EXPECT_LT(error / scale, 1.0e-25);
}

TEST_F(DFPTRhoTest, ComputeDrhoMatchesBruteForceGSpace)
{
    const int first_g = 0;
    check_drho_g(first_g, pw_rho_.npw);
}

TEST_F(DFPTRhoTest, SmallFiniteQPreservesComplexDensity)
{
    // Both components are tiny, but the fractional norm exceeds the Gamma tolerance.
    const ModuleBase::Vector3<double> q_frac(8.0e-11, 8.0e-11, 0.0);
    const ModuleBase::Vector3<double> k_frac;
    SetupRho(k_frac, q_frac);
    const int origin = pw_rho_.ig_gge0;
    ASSERT_GE(origin, 0);
    const int end_g = origin + 1;
    check_drho_g(origin, end_g);
}

void DFPTRhoTest::check_drho_g(const int first_g, const int end_g)
{
    const int npw_kq = kq_.get_npwk();
    const unsigned pw_seed = 296522271u;
    const psi::Psi<std::complex<double>> psi = dfpt_test::sample_states(pw_wfc_, npw_kq, nbands_, data_, pw_seed);
    const double occupation = 1.0;
    occupied_drho(psi, occupation);
    const std::vector<std::complex<double>> drho_g = data_.get_drho_g(0, 0);
    ASSERT_EQ(drho_g.size(), static_cast<size_t>(pw_rho_.npw));

    // At k index zero, gcar[ig] pairs directly with the occupied coefficient.
    const std::vector<std::complex<double>> dvec = data_.get_dpsi(only_q, only_k, first_band);
    ASSERT_EQ(dvec.size(), static_cast<size_t>(npw_kq));

    const double g_tol = 1.0e-6;
    double err2 = 0.0;
    double ref2 = 0.0;
    for (int ig = first_g; ig < end_g; ++ig)
    {
        const ModuleBase::Vector3<double> delta = pw_rho_.gdirect[ig] * ucell_.G;
        // A_Delta = (2 w / omega) * sum_G c*_G d_{G+Delta}: the spin factor
        // 2 sits in the band weight w1 = 2 w / omega (the QE incdrhoscf
        // convention, a915352cd), brute-forced over the lists
        std::complex<double> aref(0.0, 0.0);
        for (int jgl = 0; jgl < npw_kq; ++jgl)
        {
            const ModuleBase::Vector3<double> source_g = kq_.get_gcar(jgl) - delta;
            for (int j = 0; j < pw_wfc_.npwk[only_k]; ++j)
            {
                const ModuleBase::Vector3<double> mismatch = pw_wfc_.gcar[j] - source_g;
                const bool same_x = std::abs(mismatch.x) < g_tol;
                const bool same_y = std::abs(mismatch.y) < g_tol;
                const bool same_z = std::abs(mismatch.z) < g_tol;
                if (same_x && same_y && same_z)
                {
                    const std::complex<double> coeff = psi(only_k, first_band, j);
                    aref += std::conj(coeff) * dvec[jgl];
                    break;
                }
            }
        }
        aref *= 2.0 * occupation / pw_rho_.omega;
        err2 += std::norm(drho_g[ig] - aref);
        ref2 += std::norm(aref);
    }
    ASSERT_GT(ref2, 0.0);
    EXPECT_LT(std::sqrt(err2 / ref2), 1.0e-10);
}

TEST_F(DFPTRhoTest, ComputeDrhoRealSpaceMatchesDirectSum)
{
    const int npw_kq = kq_.get_npwk();
    const unsigned pw_seed = 3155337327u;
    const psi::Psi<std::complex<double>> psi = dfpt_test::sample_states(pw_wfc_, npw_kq, nbands_, data_, pw_seed);
    const double occupation = 1.0;
    occupied_drho(psi, occupation);
    const std::vector<double> drho_r = data_.get_drho_r(0, 0);
    ASSERT_EQ(drho_r.size(), static_cast<size_t>(pw_rho_.nrxx));

    // At k=0, gcar[igl] pairs directly with psi(0,0,igl) in the real-space sums.
    const std::vector<ModuleBase::Vector3<double>> &dgl = kq_.get_gcar_all();
    const std::vector<std::complex<double>> dcl = data_.get_dpsi(only_q, only_k, first_band);
    ASSERT_EQ(dcl.size(), dgl.size());

    const int samples[5][3] = {{0, 0, 0}, {1, 0, 0}, {0, 2, 0}, {0, 0, 3}, {2, 1, 1}};
    // cartesian grid point: r = (fx,fy,fz) . latvec (row-vector convention)
    for (int s = 0; s < 5; ++s)
    {
        const int ix = samples[s][0] % pw_rho_.nx;
        const int iy = samples[s][1] % pw_rho_.ny;
        const int iz = samples[s][2] % pw_rho_.nz;
        const double fx = static_cast<double>(ix) / pw_rho_.nx;
        const double fy = static_cast<double>(iy) / pw_rho_.ny;
        const double fz = static_cast<double>(iz) / pw_rho_.nz;
        const ModuleBase::Vector3<double> r_cart = ModuleBase::Vector3<double>(fx, fy, fz) * latvec_;
        std::complex<double> u(0.0, 0.0);
        for (int j = 0; j < pw_wfc_.npwk[only_k]; ++j)
        {
            const double ph = ModuleBase::TWO_PI * (pw_wfc_.gcar[j] * r_cart);
            const std::complex<double> coeff = psi(only_k, first_band, j);
            const double phase_cos = std::cos(ph);
            const double phase_sin = std::sin(ph);
            u += coeff * std::complex<double>(phase_cos, phase_sin);
        }
        std::complex<double> du(0.0, 0.0);
        for (size_t j = 0; j < dgl.size(); ++j)
        {
            const double ph = ModuleBase::TWO_PI * (dgl[j] * r_cart);
            du += dcl[j] * std::complex<double>(std::cos(ph), std::sin(ph));
        }
        const double phq = ModuleBase::TWO_PI * (q_d_.x * fx + q_d_.y * fy + q_d_.z * fz);
        const std::complex<double> eq(std::cos(phq), std::sin(phq));
        // manifest density 2 Re[e^{iqr} A(r)] with A carrying the band
        // weight w1 = 2 w / omega (spin factor 2, a915352cd): the outer 2
        // Re and the inner 2 w / omega combine to 4 w / omega
        const double ref = 4.0 * (occupation / pw_rho_.omega) * (std::conj(u) * du * eq).real();
        const int ir = (ix * pw_rho_.ny + iy) * pw_rho_.nz + iz;
        EXPECT_NEAR(drho_r[ir], ref, 1.0e-9);
    }
}

TEST_F(DFPTRhoTest, ChargeConservationAtGamma)
{
    const ModuleBase::Vector3<double> gamma;
    SetupRho(gamma, gamma);
    const int npw_kq = kq_.get_npwk();
    const unsigned pw_seed = 2615431871u;
    const psi::Psi<std::complex<double>> psi = dfpt_test::sample_states(pw_wfc_, npw_kq, nbands_, data_, pw_seed);
    const double occupation = 2.0;
    occupied_drho(psi, occupation);
    const std::vector<std::complex<double>> drho_g = data_.get_drho_g(0, 0);
    ASSERT_EQ(drho_g.size(), static_cast<size_t>(pw_rho_.npw));
    ASSERT_GE(pw_rho_.ig_gge0, 0);
    EXPECT_EQ(drho_g[pw_rho_.ig_gge0], std::complex<double>());
    // the manifest density integrates (grid-sums) to zero
    const std::vector<double> drho_r = data_.get_drho_r(0, 0);
    double sum = 0.0;
    double absmax = 0.0;
    for (int ir = 0; ir < pw_rho_.nrxx; ++ir)
    {
        sum += drho_r[ir];
        absmax = std::max(absmax, std::abs(drho_r[ir]));
    }
    EXPECT_LT(std::abs(sum) / (absmax * pw_rho_.nrxx), 1.0e-12);
}

TEST_F(DFPTRhoTest, VHartreeQClosedFormAndZeroMode)
{
    const int ig_star = pw_rho_.ig_gge0 == 0 ? 1 : 0;
    ASSERT_LT(ig_star, pw_rho_.npw);
    const std::vector<std::complex<double>> zero(pw_rho_.npw);
    std::vector<std::complex<double>> drho_g = zero;
    drho_g[ig_star] = std::complex<double>(0.3, -0.7);
    std::vector<std::complex<double>> dv_ha_g;
    rho_.v_hartree_frac(q_d_, drho_g, dv_ha_g);
    ASSERT_EQ(dv_ha_g.size(), static_cast<size_t>(pw_rho_.npw));
    const ModuleBase::Vector3<double> w = pw_rho_.gcar[ig_star] + q_cart_;
    const std::complex<double> expect =
        ModuleBase::e2 * ModuleBase::FOUR_PI / (pw_rho_.tpiba2 * (w * w)) * drho_g[ig_star];
    EXPECT_NEAR(dv_ha_g[ig_star].real(), expect.real(), 1.0e-10);
    EXPECT_NEAR(dv_ha_g[ig_star].imag(), expect.imag(), 1.0e-10);
    dv_ha_g[ig_star] = 0.0;
    EXPECT_EQ(dv_ha_g, zero);
    // The nonzero G harmonic vanishes at q=-G.
    const ModuleBase::Vector3<double> q_minus = pw_rho_.gdirect[ig_star] * (-1.0);
    rho_.v_hartree_frac(q_minus, drho_g, dv_ha_g);
    EXPECT_EQ(dv_ha_g, zero);
    drho_g.pop_back();
    rho_.v_hartree_frac(q_d_, drho_g, dv_ha_g);
    EXPECT_TRUE(dv_ha_g.empty());
}

TEST(DFPTRhoHartree, SmallQIsIndependentOfLatticeScale)
{
    const double boundary = 1.0e-10;
    const double below = std::nextafter(boundary, 0.0);
    const double above = std::nextafter(boundary, 1.0);
    const double cutoff_ry = 4.0;
    const bool gamma_only = false;
    const int fft_mode = 0;
    const double amplitude = 1.0e-12;
    for (const double lat0 : {10.0, 40.0, 14.0, 2.0})
    {
        const bool skew = lat0 == 10.0 || lat0 == 40.0;
        const double edge_bohr = skew ? 10.0 : 14.0;
        const double side = edge_bohr / lat0;
        const double shear = skew ? side : 0.0;
        const ModuleBase::Matrix3 lattice(side, 0, 0, shear, side, 0, 0, 0, side);
        ModulePW::PW_Basis grid;
        grid.initgrids(lat0, lattice, cutoff_ry);
        grid.initparameters(gamma_only, cutoff_ry);
        grid.fft_bundle.initfftmode(fft_mode);
        grid.setuptransform();
        grid.collect_local_pw();
        ModuleDFPT::DFPT_Rho rho;
        const ModuleDFPT::DFPT_Rho::Config cfg = {1, grid.nrxx, &grid, nullptr, grid.G, "rho_plain", 0.4, 0.0, 0};
        rho.init(cfg);
        ASSERT_GE(grid.ig_gge0, 0);
        std::vector<std::complex<double>> density(grid.npw);
        density[grid.ig_gge0] = amplitude;
        // The skew cell maps fractional (f,f,0) to the Cartesian x axis.
        for (const double fraction : {0.0, 8.0e-11, 5.0e-7, -5.0e-7, below, -below, boundary, -boundary, above, -above})
        {
            const double qy = skew ? fraction : 0.0;
            const ModuleBase::Vector3<double> q_frac(fraction, qy, 0.0);
            std::vector<std::complex<double>> dv_g;
            rho.v_hartree_frac(q_frac, density, dv_g);
            ASSERT_EQ(dv_g.size(), density.size());
            const double q_bohr_inv = ModuleBase::TWO_PI * fraction / edge_bohr;
            const bool zero_mode = fraction * fraction + qy * qy < 1.0e-20;
            const double expected =
                zero_mode ? 0.0 : ModuleBase::e2 * ModuleBase::FOUR_PI * amplitude / (q_bohr_inv * q_bohr_inv);
            const std::complex<double> delta = dv_g[grid.ig_gge0] - expected;
            const double error = std::abs(delta);
            const double tolerance = 1.0e-13 * expected;
            EXPECT_LE(error, tolerance) << lat0 << " " << fraction;
        }
    }
}

TEST_F(DFPTRhoTest, DrhocLocalizesAtTheAtomNotItsMirror)
{
    dfpt_test::make_nlcc_two_atom_cell(ucell_);
    SetupRho(k_d_, q_d_);
    const int iat = 1;
    const Atom &atom = ucell_.atoms[ucell_.iat2it[iat]];
    ASSERT_TRUE(atom.ncpp.nlcc);
    const ModuleBase::Vector3<double> tau = atom.tau[ucell_.iat2ia[iat]];
    const ModuleBase::Vector3<double> site = tau / dfpt_test::cubic_edge;
    const ModuleBase::Vector3<double> gamma;
    std::vector<std::complex<double>> gamma_fields[3];
    for (int dir = 0; dir < 3; ++dir)
    {
        SCOPED_TRACE(dir);
        rho_.compute_drhoc_g(ucell_, iat, dir, gamma, gamma_fields[dir]);
        const double gamma_limit = 0.01;
        check_centroid(gamma_fields[dir], site, gamma_limit);
    }

    // A uniform phase leaves the centroid unchanged. Compare the dominant
    // y-derivative coefficient, where the shifted radial ratio stays positive.
    const std::vector<std::complex<double>> &gamma_field = gamma_fields[1];
    ASSERT_FALSE(gamma_field.empty());
    size_t peak = 0;
    for (size_t ig = 1; ig < gamma_field.size(); ++ig)
    {
        if (std::norm(gamma_field[ig]) > std::norm(gamma_field[peak]))
        {
            peak = ig;
        }
    }
    // The Gaussian core has a positive radial transform. Select a nonzero
    // y derivative whose direction keeps its sign under both shifts.
    const int y_axis = 1;
    const double gy = pw_rho_.gcar[peak].y;
    const double min_coeff = 1.0e-12;
    const double gamma_amp = std::abs(gamma_field[peak]);
    ASSERT_TRUE(std::isfinite(gamma_amp));
    ASSERT_GT(gamma_amp, min_coeff);
    const ModuleBase::Vector3<double> generic_q = q_d_ * 0.7 + ModuleBase::Vector3<double>(0.11, -0.07, 0.05);
    const ModuleBase::Vector3<double> larger_q(0.3, 0.3, 0.3);
    for (const ModuleBase::Vector3<double> &q_frac : {generic_q, larger_q})
    {
        const ModuleBase::Vector3<double> q_cart = q_frac * ucell_.G;
        const double gy_shifted = gy + q_cart.y;
        ASSERT_GT(gy * gy_shifted, 0.0);
        std::vector<std::complex<double>> drhoc_g;
        rho_.compute_drhoc_g(ucell_, iat, y_axis, q_cart, drhoc_g);
        ASSERT_EQ(drhoc_g.size(), gamma_field.size());
        const double q_limit = 0.02;
        check_centroid(drhoc_g, site, q_limit);

        // Fractional coordinates give q.tau in cycles without any lat0 factor.
        const double shifted_amp = std::abs(drhoc_g[peak]);
        ASSERT_TRUE(std::isfinite(shifted_amp));
        ASSERT_GT(shifted_amp, min_coeff);
        const double phase_rad = -ModuleBase::TWO_PI * (q_frac * site);
        const std::complex<double> overlap = drhoc_g[peak] * std::conj(gamma_field[peak]);
        const double delta_rad = std::arg(overlap) - phase_rad;
        const double sine = std::sin(delta_rad);
        const double cosine = std::cos(delta_rad);
        const double error_rad = std::atan2(sine, cosine);
        const double phase_tol = 1.0e-10;
        EXPECT_NEAR(error_rad, 0.0, phase_tol) << "expected q phase in radians " << phase_rad;
    }
}

TEST_F(DFPTRhoTest, NlccCutoffFollowsShiftedWavevector)
{
    dfpt_test::make_nlcc_two_atom_cell(ucell_);
    SetupRho(k_d_, q_d_);
    const int core_atom = 1;
    const int x_axis = 0;
    std::vector<std::complex<double>> full_core_g;
    rho_.compute_drhoc_g(ucell_, core_atom, x_axis, q_cart_, full_core_g);
    ASSERT_EQ(full_core_g.size(), static_cast<size_t>(pw_rho_.npw));

    // Choose a shell moved inside the sphere by q and keep the boundary itself.
    const ModuleBase::Vector3<double> miller(-1.0, 0.0, 0.0);
    const ModuleBase::Vector3<double> boundary = miller * ucell_.G + q_cart_;
    const double cutoff = boundary.norm2();
    const ModuleDFPT::DFPT_Rho::Config config = {
        1, pw_rho_.nrxx, &pw_rho_, &pw_wfc_, ucell_.G, "rho_plain", 0.4, 0.0, 0};
    rho_.init(config, cutoff);
    std::vector<std::complex<double>> kept_core_g;
    rho_.compute_drhoc_g(ucell_, core_atom, x_axis, q_cart_, kept_core_g);
    ASSERT_EQ(kept_core_g.size(), full_core_g.size());
    bool moved_boundary = false;
    bool removed = false;
    for (int ig = 0; ig < pw_rho_.npw; ++ig)
    {
        const ModuleBase::Vector3<double> shifted = pw_rho_.gcar[ig] + q_cart_;
        const double gq2 = shifted.norm2();
        const std::complex<double> expected = gq2 <= cutoff ? full_core_g[ig] : std::complex<double>();
        EXPECT_EQ(kept_core_g[ig], expected);
        if (std::abs(full_core_g[ig]) > 1.0e-7)
        {
            moved_boundary |= gq2 == cutoff && pw_rho_.gcar[ig].norm2() > cutoff;
            removed |= gq2 > cutoff;
        }
    }
    EXPECT_TRUE(moved_boundary);
    EXPECT_TRUE(removed);

    rho_.init(config);
    rho_.compute_drhoc_g(ucell_, core_atom, x_axis, q_cart_, kept_core_g);
    EXPECT_EQ(kept_core_g, full_core_g);
}

#include "dfpt_test_tool.h"
#include "source_base/constants.h"
#include "source_base/matrix3.h"
#include "source_cell/stru_fac.h"
#include "source_pw/module_dfpt/dfpt_pert.h"
#include "gtest/gtest.h"
#include <algorithm>
#include <array>
#include <cmath>
#include <complex>
#include <functional>
#include <iostream>
#include <vector>

namespace
{
using Vec = ModuleBase::Vector3<double>;
using Complex = std::complex<double>;
using Table = std::vector<std::vector<Complex>>;
using RadialKernel = std::function<double(double)>;

constexpr int atom_type = 0;
constexpr int atom_in_type = 0;
constexpr int s_beta = 0;
constexpr int p_beta = 1;
constexpr int d_beta = 2;
constexpr int n_sp = 1 + 3;
constexpr int n_spd = n_sp + 5;
constexpr int n_ylm = n_spd + 7;
constexpr int n_proj = n_ylm + 7; // Two f projectors in the coupled atom.
constexpr double unit_modulus = 1.0;
constexpr double small_pr = 1e-12;
constexpr double vkb_tol = 1e-9;

void expect_parts(Complex vkb, Complex ref_vkb, double tol)
{
    const double vkb_re = vkb.real();
    const double vkb_im = vkb.imag();
    const double ref_re = ref_vkb.real();
    const double ref_im = ref_vkb.imag();
    EXPECT_NEAR(vkb_re, ref_re, tol);
    EXPECT_NEAR(vkb_im, ref_im, tol);
}

double ylm_norm(double multiple)
{
    const double norm2 = multiple / ModuleBase::PI;
    return std::sqrt(norm2);
}

// Independent Cartesian solid harmonics, including every f component.
std::array<double, n_ylm> solid_ylm(const Vec &g)
{
    const double x = g.x;
    const double y = g.y;
    const double z = g.z;
    const double r2 = g * g;
    const double p_norm = .5 * ylm_norm(3);
    const double d_norm = .5 * ylm_norm(15);
    const double f1_norm = .25 * ylm_norm(10.5); // sqrt(21/(2 pi)) / 4
    const double f2_norm = .25 * ylm_norm(105);
    const double f3_norm = .25 * ylm_norm(17.5); // sqrt(35/(2 pi)) / 4
    return {{ModuleBase::SQRT_INVERSE_FOUR_PI, p_norm * z, -p_norm * x, -p_norm * y,
        .25 * ylm_norm(5) * (3 * z * z - r2), -d_norm * x * z, -d_norm * y * z, .5 * d_norm * (x * x - y * y),
        d_norm * x * y, .25 * ylm_norm(7) * z * (5 * z * z - 3 * r2), -f1_norm * x * (5 * z * z - r2),
        -f1_norm * y * (5 * z * z - r2), f2_norm * z * (x * x - y * y), 2 * f2_norm * x * y * z,
        -f3_norm * x * (x * x - 3 * y * y), -f3_norm * y * (3 * x * x - y * y)}};
}

double bessel_series(int l, double x)
{
    constexpr int series_terms = 50;
    double odd_factorial = 1;
    double jl = 0;
    for (int j = 1; j <= 2 * l + 1; j += 2)
    {
        odd_factorial *= j;
    }
    double term = std::pow(x, l) / odd_factorial;
    for (int k = 0; k < series_terms; ++k)
    {
        jl += term;
        term *= -x * x / (2 * (k + 1) * (2 * l + 2 * k + 3));
    }
    return jl;
}

double simpson(const pseudo &pp, int ib, const RadialKernel &kernel)
{
    double integral = 0;
    for (int ir = 0; ir < pp.kkbeta; ++ir)
    {
        const bool endpoint = ir == 0 || ir == pp.kkbeta - 1;
        const int interior_weight = ir % 2 ? 4 : 2;
        const int weight = endpoint ? 1 : interior_weight;
        integral += weight * pp.betar(ib, ir) * kernel(pp.r[ir]);
    }
    return integral * pp.rab[0] / 3;
}

class NCProjectors : public ::testing::Test
{
  protected:
    UnitCell cell;
    ModuleBase::Matrix3 lattice;
    ModulePW::PW_Basis rho;
    ModulePW::PW_Basis_K wfc;
    Structure_Factor sf;
    ModuleDFPT::DFPT_Pert pert;
    const std::vector<Vec> gk_samples = {{0, 0, 0}, {.2, 0, 0}, {0, -.2, 0}, {0, 0, .2}, {.17, -.29, .11},
        {1e-11, -2e-11, 3e-11}, {2e-5, 1e-5, -1e-5}, {2e-4, 1e-4, -1e-4}};

    void SetUp() override
    {
        dfpt_test::setup_cell(cell, lattice);
        pert.init(cell, &rho, &wfc, sf);
    }

    // Use the same full k+G list for the s/p/d radial and phase checks.
    std::vector<Vec> plane_waves()
    {
        ModuleCell::QList qlist;
        ModuleDFPT::DFPT_PW_Data q_response;
        const Vec k_frac(-0.13, 0, -0.07);
        const Vec q_frac(0.13, 0, 0.07);
        Vec q_cart;
        constexpr int nbands = 2;
        constexpr int ik = 0;
        dfpt_test::setup_bases(rho, wfc, qlist, q_response, cell, k_frac, q_frac, nbands, q_cart);
        const int npw = wfc.npwk[ik];
        EXPECT_GT(npw, 0);
        std::vector<Vec> gk(npw);
        for (int ig = 0; ig < npw; ++ig)
        {
            gk[ig] = wfc.getgpluskcar(ik, ig);
        }
        return gk;
    }

    void add_d_projector()
    {
        dfpt_test::make_nc_atom(cell);
        pseudo &pp = cell.atoms[atom_type].ncpp;
        pp.lll = {0, 1, 2};
        pp.nbeta = static_cast<int>(pp.lll.size());
        pp.nh = n_spd;
        pp.betar.create(pp.nbeta, pp.kkbeta);
        const double centers[] = {1.0, 1.2, 0.9};
        const double widths[] = {0.3, 0.35, 0.4};
        for (int ib = 0; ib < pp.nbeta; ++ib)
        {
            for (int ir = 0; ir < pp.kkbeta; ++ir)
            {
                const double dr = pp.r[ir] - centers[ib];
                const double exponent = -dr * dr / (2.0 * widths[ib] * widths[ib]);
                pp.betar(ib, ir) = std::exp(exponent);
            }
        }
    }

    Table fd_dvkb_dk(const std::vector<Vec> &gk, int dir, double dk)
    {
        std::vector<Vec> gk_plus = gk;
        std::vector<Vec> gk_minus = gk;
        for (size_t ig = 0; ig < gk.size(); ++ig)
        {
            gk_plus[ig][dir] += dk;
            gk_minus[ig][dir] -= dk;
        }
        Table vkb_plus;
        Table vkb_minus;
        pert.build_vkb(atom_type, atom_in_type, gk_plus, vkb_plus);
        pert.build_vkb(atom_type, atom_in_type, gk_minus, vkb_minus);
        for (size_t mu = 0; mu < vkb_plus.size(); ++mu)
        {
            for (size_t ig = 0; ig < gk.size(); ++ig)
            {
                vkb_plus[mu][ig] = (vkb_plus[mu][ig] - vkb_minus[mu][ig]) / (2.0 * dk);
            }
        }
        return vkb_plus;
    }

    void TearDown() override
    {
        delete[] cell.atoms;
        cell.atoms = nullptr;
    }
};

TEST_F(NCProjectors, ValuesMatchIndependentHarmonicsAndQuadrature)
{
    dfpt_test::make_spdf_atom(cell);
    Table vkb;
    pert.build_vkb(atom_type, atom_in_type, gk_samples, vkb);
    const int vkb_rows = static_cast<int>(vkb.size());
    ASSERT_EQ(vkb_rows, n_proj);
    const pseudo &pp = cell.atoms[atom_type].ncpp;
    const double prefactor = ModuleBase::FOUR_PI / std::sqrt(cell.omega);
    constexpr double quad_tol = 2e-11;
    int offset = 0;
    for (int ib = 0; ib < pp.nbeta; ++ib)
    {
        const int l = pp.lll[ib];
        const Complex phase_l = std::pow(ModuleBase::NEG_IMAG_UNIT, l);
        for (size_t ig = 0; ig < gk_samples.size(); ++ig)
        {
            ::testing::Message beta_trace;
            beta_trace << "ib=" << ib << " point=" << ig;
            SCOPED_TRACE(beta_trace);
            const Vec &gk = gk_samples[ig];
            const double gnorm = gk.norm();
            const Vec direction = gnorm == 0 ? Vec() : gk * (1 / gnorm);
            const std::array<double, n_ylm> ylm = solid_ylm(direction);
            const double p = gnorm * cell.tpiba;
            const RadialKernel rjl = [p, l](double r) -> double
            {
                const double pr = p * r;
                return r * bessel_series(l, pr);
            };
            const double radial = prefactor * simpson(pp, ib, rjl);
            const double angle = -ModuleBase::TWO_PI * (gk * cell.atoms[atom_type].tau[atom_in_type]);
            const Complex phase = std::polar(unit_modulus, angle);
            for (int m = 0; m <= 2 * l; ++m)
            {
                const Complex ref_vkb = phase_l * radial * ylm[l * l + m] * phase;
                const Complex delta = vkb[offset + m][ig] - ref_vkb;
                const double error = std::abs(delta);
                EXPECT_NEAR(error, 0., quad_tol);
            }
        }
        offset += 2 * l + 1;
    }
}

TEST_F(NCProjectors, AllComponentsAndDirectionsHaveConvergentDifferences)
{
    dfpt_test::make_spdf_atom(cell);
    Table vkb;
    Table dvkb;
    pert.build_vkb(atom_type, atom_in_type, gk_samples, vkb);
    constexpr double fd_tol = 3e-9;
    constexpr double trunc_coeff = 20;
    constexpr double dk_values[] = {2e-4, 2e-5, 2e-6};
    const size_t npw = gk_samples.size();
    for (int dir = 0; dir < 3; ++dir)
    {
        pert.build_vkb_dk(atom_type, atom_in_type, dir, gk_samples, vkb, dvkb);
        const int dvkb_rows = static_cast<int>(dvkb.size());
        ASSERT_EQ(dvkb_rows, n_proj);
        constexpr double error_cap = 1e100;
        const std::vector<double> init_errors(npw, error_cap);
        std::vector<std::vector<double>> best_error(n_proj, init_errors);
        for (double dk : dk_values)
        {
            const Table fd_dvkb = fd_dvkb_dk(gk_samples, dir, dk);
            const double step_tol = trunc_coeff * dk * dk + fd_tol;
            for (int mu = 0; mu < n_proj; ++mu)
            {
                for (size_t ig = 0; ig < npw; ++ig)
                {
                    ::testing::Message fd_trace;
                    fd_trace << "dir=" << dir << " mu=" << mu << " point=" << ig << " dk=" << dk;
                    SCOPED_TRACE(fd_trace);
                    const Complex delta = fd_dvkb[mu][ig] - dvkb[mu][ig];
                    const double error = std::abs(delta);
                    best_error[mu][ig] = std::min(best_error[mu][ig], error);
                    EXPECT_LE(error, step_tol);
                }
            }
        }
        for (const std::vector<double> &channel_errors : best_error)
        {
            for (double error : channel_errors)
            {
                EXPECT_LT(error, fd_tol);
            }
        }
    }
}

TEST_F(NCProjectors, OriginRetainsTheNonzeroPDerivative)
{
    dfpt_test::make_spdf_atom(cell);
    const std::vector<Vec> origin = {{0, 0, 0}};
    Table vkb;
    Table dvkb;
    pert.build_vkb(atom_type, atom_in_type, origin, vkb);
    const pseudo &pp = cell.atoms[atom_type].ncpp;
    const RadialKernel r_squared = [](double r) { return r * r; };
    const double radial = ModuleBase::FOUR_PI / std::sqrt(cell.omega) / 3 * simpson(pp, p_beta, r_squared);
    const double amplitude = radial * cell.tpiba * .5 * ylm_norm(3);
    constexpr int p_rows[] = {2, 3, 1}; // ABACUS order is pz, px, py.
    constexpr int dir_z = 2;
    constexpr double slope_tol = 1e-13;
    constexpr double min_slope = 1e-3;
    for (int dir = 0; dir < 3; ++dir)
    {
        pert.build_vkb_dk(atom_type, atom_in_type, dir, origin, vkb, dvkb);
        const int dvkb_rows = static_cast<int>(dvkb.size());
        ASSERT_EQ(dvkb_rows, n_proj);
        const double slope = dir == dir_z ? -amplitude : amplitude;
        const Complex ref_dvkb(0, slope);
        const Complex p_dvkb = dvkb[p_rows[dir]][0];
        const Complex delta = p_dvkb - ref_dvkb;
        const double error = std::abs(delta);
        const double magnitude = std::abs(p_dvkb);
        EXPECT_NEAR(error, 0., slope_tol);
        EXPECT_GT(magnitude, min_slope);
        for (int mu = n_sp; mu < n_proj; ++mu)
        {
            EXPECT_EQ(dvkb[mu][0], ModuleBase::ZERO);
        }
    }
}

TEST_F(NCProjectors, EmptyProjectorsAndUnimplementedChannels)
{
    dfpt_test::make_spdf_atom(cell);
    pseudo &pp = cell.atoms[atom_type].ncpp;
    pp.nh = 0;
    pp.nbeta = 0;
    constexpr int stale_rows = 1;
    constexpr int dir_x = 0;
    Table vkb(stale_rows);
    Table dvkb(stale_rows);
    const std::vector<Vec> origin = {{0, 0, 0}};
    pert.build_vkb(atom_type, atom_in_type, origin, vkb);
    const bool no_vkb = vkb.empty();
    ASSERT_TRUE(no_vkb);
    pert.build_vkb_dk(atom_type, atom_in_type, dir_x, origin, vkb, dvkb);
    const bool no_dvkb = dvkb.empty();
    EXPECT_TRUE(no_dvkb);
    constexpr int g_orbital = 4;
    pp.nbeta = 1;
    pp.nh = 2 * g_orbital + 1;
    pp.lll = {g_orbital};
    ::testing::FLAGS_gtest_death_test_style = "threadsafe";
    EXPECT_EXIT(
        {
            std::streambuf *error_stream = std::cerr.rdbuf();
            std::cout.rdbuf(error_stream);
            pert.build_vkb(atom_type, atom_in_type, origin, vkb);
        },
        ::testing::ExitedWithCode(1), "s/p/d/f");
}

TEST_F(NCProjectors, BuildVkbL0MatchesIndependentSimpson)
{
    dfpt_test::make_nc_atom(cell);
    const std::vector<Vec> gk = plane_waves();
    Table vkb;
    pert.build_vkb(atom_type, atom_in_type, gk, vkb);
    const int vkb_rows = static_cast<int>(vkb.size());
    ASSERT_EQ(vkb_rows, n_sp);
    const pseudo &pp = cell.atoms[atom_type].ncpp;
    const Vec tau = cell.atoms[atom_type].tau[atom_in_type];
    const double prefactor = ModuleBase::FOUR_PI / std::sqrt(cell.omega);
    for (size_t ig = 0; ig < gk.size(); ++ig)
    {
        const double p = gk[ig].norm() * cell.tpiba;
        const RadialKernel rj0 = [p](double r) -> double
        {
            const double pr = p * r;
            return pr < small_pr ? r : r * std::sin(pr) / pr;
        };
        const double radial = prefactor * simpson(pp, s_beta, rj0);
        const double angle = -ModuleBase::TWO_PI * (gk[ig] * tau);
        const Complex ref_vkb = ModuleBase::SQRT_INVERSE_FOUR_PI * radial * std::polar(unit_modulus, angle);
        const double magnitude = std::abs(ref_vkb);
        const double tolerance = vkb_tol * std::max(unit_modulus, magnitude);
        expect_parts(vkb[s_beta][ig], ref_vkb, tolerance);
    }

    // A displacement changes only the phase of each s and p projector.
    const Vec dtau(0.07, -0.11, 0.05);
    cell.atoms[atom_type].tau[atom_in_type] = tau + dtau;
    Table shifted_vkb;
    pert.build_vkb(atom_type, atom_in_type, gk, shifted_vkb);
    const int shifted_rows = static_cast<int>(shifted_vkb.size());
    ASSERT_EQ(shifted_rows, vkb_rows);
    constexpr double min_vkb = 1e-14;
    for (size_t mu = 0; mu < vkb.size(); ++mu)
    {
        for (size_t ig = 0; ig < gk.size(); ++ig)
        {
            if (std::abs(vkb[mu][ig]) < min_vkb)
            {
                continue;
            }
            const double angle = -ModuleBase::TWO_PI * (gk[ig] * dtau);
            const Complex ratio = shifted_vkb[mu][ig] / vkb[mu][ig];
            const Complex phase = std::polar(unit_modulus, angle);
            expect_parts(ratio, phase, vkb_tol);
        }
    }
}

TEST_F(NCProjectors, BuildVkbDkMatchesCentralDifference)
{
    add_d_projector();
    const std::vector<Vec> gk = plane_waves();
    Table vkb;
    pert.build_vkb(atom_type, atom_in_type, gk, vkb);
    const int vkb_rows = static_cast<int>(vkb.size());
    ASSERT_EQ(vkb_rows, n_spd);
    constexpr double dk = 1e-5;
    constexpr double dvkb_tol = 1e-6;
    for (int dir = 0; dir < 3; ++dir)
    {
        const Table fd_dvkb = fd_dvkb_dk(gk, dir, dk);
        Table dvkb;
        pert.build_vkb_dk(atom_type, atom_in_type, dir, gk, vkb, dvkb);
        const int dvkb_rows = static_cast<int>(dvkb.size());
        ASSERT_EQ(dvkb_rows, n_spd);
        for (size_t mu = 0; mu < vkb.size(); ++mu)
        {
            for (size_t ig = 0; ig < gk.size(); ++ig)
            {
                const double magnitude = std::abs(fd_dvkb[mu][ig]);
                const double tolerance = dvkb_tol * std::max(unit_modulus, magnitude);
                expect_parts(dvkb[mu][ig], fd_dvkb[mu][ig], tolerance);
            }
        }
    }
}

TEST_F(NCProjectors, BuildVkbL2MatchesIndependentHarmonics)
{
    add_d_projector();
    const std::vector<Vec> gk = plane_waves();
    Table vkb;
    pert.build_vkb(atom_type, atom_in_type, gk, vkb);
    const int vkb_rows = static_cast<int>(vkb.size());
    ASSERT_EQ(vkb_rows, n_spd);
    const pseudo &pp = cell.atoms[atom_type].ncpp;
    const double prefactor = ModuleBase::FOUR_PI / std::sqrt(cell.omega);
    constexpr double min_gnorm = 1e-10;
    constexpr int dx2_y2_row = 7;
    for (size_t ig = 0; ig < gk.size(); ++ig)
    {
        const double gnorm = gk[ig].norm();
        if (gnorm < min_gnorm)
        {
            continue;
        }
        const double p = gnorm * cell.tpiba;
        const RadialKernel rj2 = [p](double r) -> double
        {
            const double pr = p * r;
            if (pr < small_pr)
            {
                return 0.0;
            }
            return r * ((3.0 / (pr * pr * pr) - 1.0 / pr) * std::sin(pr) - 3.0 * std::cos(pr) / (pr * pr));
        };
        const double radial = prefactor * simpson(pp, d_beta, rj2);
        // Row seven is the real d(x^2 - y^2) component, with (-i)^2 = -1.
        const double x = gk[ig].x / gnorm;
        const double y = gk[ig].y / gnorm;
        const double y22 = 0.25 * ylm_norm(15) * (x * x - y * y);
        const double angle = -ModuleBase::TWO_PI * (gk[ig] * cell.atoms[atom_type].tau[atom_in_type]);
        const Complex ref_vkb = -y22 * radial * std::polar(unit_modulus, angle);
        const double magnitude = std::abs(ref_vkb);
        const double tolerance = vkb_tol * std::max(unit_modulus, magnitude);
        expect_parts(vkb[dx2_y2_row][ig], ref_vkb, tolerance);
    }
}
} // namespace

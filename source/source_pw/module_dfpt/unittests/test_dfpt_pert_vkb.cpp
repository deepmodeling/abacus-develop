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
using Table = std::vector<std::vector<std::complex<double>>>;

// Independent Cartesian solid harmonics, including every f component.
std::array<double, 16> solid(const Vec &g)
{
    const double x = g.x;
    const double y = g.y;
    const double z = g.z;
    const double r2 = g * g;
    const double pi = ModuleBase::PI;
    return {{.5 * std::sqrt(1 / pi), .5 * std::sqrt(3 / pi) * z, -.5 * std::sqrt(3 / pi) * x,
        -.5 * std::sqrt(3 / pi) * y, .25 * std::sqrt(5 / pi) * (3 * z * z - r2), -.5 * std::sqrt(15 / pi) * x * z,
        -.5 * std::sqrt(15 / pi) * y * z, .25 * std::sqrt(15 / pi) * (x * x - y * y), .5 * std::sqrt(15 / pi) * x * y,
        .25 * std::sqrt(7 / pi) * z * (5 * z * z - 3 * r2), -.25 * std::sqrt(21 / (2 * pi)) * x * (5 * z * z - r2),
        -.25 * std::sqrt(21 / (2 * pi)) * y * (5 * z * z - r2), .25 * std::sqrt(105 / pi) * z * (x * x - y * y),
        .5 * std::sqrt(105 / pi) * x * y * z, -.25 * std::sqrt(35 / (2 * pi)) * x * (x * x - 3 * y * y),
        -.25 * std::sqrt(35 / (2 * pi)) * y * (3 * x * x - y * y)}};
}

double bessel_series(int l, double x)
{
    double factorial = 1;
    double sum = 0;
    for (int j = 1; j <= 2 * l + 1; j += 2)
    {
        factorial *= j;
    }
    double term = std::pow(x, l) / factorial;
    for (int k = 0; k < 50; ++k)
    {
        sum += term;
        term *= -x * x / (2 * (k + 1) * (2 * l + 2 * k + 3));
    }
    return sum;
}

double simpson(const pseudo &p, int ib, const std::function<double(double)> &f)
{
    double sum = 0;
    for (int i = 0; i < p.kkbeta; ++i)
    {
        sum += (i == 0 || i == p.kkbeta - 1 ? 1 : i % 2 ? 4 : 2) * p.betar(ib, i) * f(p.r[i]);
    }
    return sum * p.rab[0] / 3;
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
    const std::vector<Vec> points = {{0, 0, 0}, {.2, 0, 0}, {0, -.2, 0}, {0, 0, .2}, {.17, -.29, .11},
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
        ModuleDFPT::DFPT_PW_Data data;
        const Vec k(-0.13, 0, -0.07);
        const Vec q(0.13, 0, 0.07);
        Vec qcart;
        dfpt_test::setup_bases(rho, wfc, qlist, data, cell, k, q, 2, qcart);
        const int n = wfc.npwk[0];
        EXPECT_GT(n, 0);
        std::vector<Vec> gk(n);
        for (int i = 0; i < n; ++i)
        {
            gk[i] = wfc.getgpluskcar(0, i);
        }
        return gk;
    }

    void add_d_projector()
    {
        dfpt_test::make_nc_atom(cell);
        pseudo &p = cell.atoms[0].ncpp;
        p.nbeta = 3;
        p.lll = {0, 1, 2};
        p.nh = 9;
        p.betar.create(p.nbeta, p.kkbeta);
        const double centers[] = {1.0, 1.2, 0.9};
        const double widths[] = {0.3, 0.35, 0.4};
        for (int ib = 0; ib < p.nbeta; ++ib)
        {
            for (int i = 0; i < p.kkbeta; ++i)
            {
                const double dr = p.r[i] - centers[ib];
                const double exponent = -dr * dr / (2.0 * widths[ib] * widths[ib]);
                p.betar(ib, i) = std::exp(exponent);
            }
        }
    }

    Table central_difference(const std::vector<Vec> &gk, int dir, double h)
    {
        std::vector<Vec> plus = gk;
        std::vector<Vec> minus = gk;
        for (size_t i = 0; i < gk.size(); ++i)
        {
            plus[i][dir] += h;
            minus[i][dir] -= h;
        }
        Table a;
        Table b;
        pert.build_vkb(0, 0, plus, a);
        pert.build_vkb(0, 0, minus, b);
        for (size_t mu = 0; mu < a.size(); ++mu)
        {
            for (size_t i = 0; i < gk.size(); ++i)
            {
                a[mu][i] = (a[mu][i] - b[mu][i]) / (2.0 * h);
            }
        }
        return a;
    }

    void TearDown() override
    {
        delete[] cell.atoms;
        cell.atoms = nullptr;
    }
};

TEST_F(NCProjectors, ValuesMatchIndependentHarmonicsAndQuadrature)
{
    dfpt_test::make_nc_atom_with_f(cell);
    Table values;
    pert.build_vkb(0, 0, points, values);
    ASSERT_EQ(values.size(), 23u);
    const pseudo &p = cell.atoms[0].ncpp;
    int offset = 0;
    for (int ib = 0; ib < p.nbeta; ++ib)
    {
        const int l = p.lll[ib];
        for (int ig = 0; ig < static_cast<int>(points.size()); ++ig)
        {
            SCOPED_TRACE(::testing::Message() << "ib=" << ib << " point=" << ig);
            const double g = points[ig].norm();
            const Vec direction = g == 0 ? Vec(0, 0, 0) : points[ig] * (1 / g);
            const std::array<double, 16> y = solid(direction);
            const double radial = ModuleBase::FOUR_PI / std::sqrt(cell.omega) *
                                  simpson(
                                      p, ib,
                                      [&](double r) -> double
                                      {
                                          const double x = g * cell.tpiba * r;
                                          return r * bessel_series(l, x);
                                      });
            const double arg = -ModuleBase::TWO_PI * (points[ig] * cell.atoms[0].tau[0]);
            for (int m = 0; m <= 2 * l; ++m)
            {
                const std::complex<double> expected = std::pow(std::complex<double>(0, -1), l) * radial * y[l * l + m] *
                                                      std::complex<double>(std::cos(arg), std::sin(arg));
                EXPECT_NEAR(std::abs(values[offset + m][ig] - expected), 0., 2e-11);
            }
        }
        offset += 2 * l + 1;
    }
}

TEST_F(NCProjectors, AllComponentsAndDirectionsHaveConvergentDifferences)
{
    dfpt_test::make_nc_atom_with_f(cell);
    Table values;
    Table gradient;
    pert.build_vkb(0, 0, points, values);
    for (int dir = 0; dir < 3; ++dir)
    {
        pert.build_vkb_dk(0, 0, dir, points, values, gradient);
        ASSERT_EQ(gradient.size(), 23u);
        const std::vector<double> initial(points.size(), 1e100);
        std::vector<std::vector<double>> best(23, initial);
        for (double h : {2e-4, 2e-5, 2e-6})
        {
            const Table fd = central_difference(points, dir, h);
            for (int mu = 0; mu < 23; ++mu)
            {
                for (int i = 0; i < static_cast<int>(points.size()); ++i)
                {
                    SCOPED_TRACE(::testing::Message() << "dir=" << dir << " mu=" << mu << " point=" << i << " h=" << h);
                    const double error = std::abs(fd[mu][i] - gradient[mu][i]);
                    best[mu][i] = std::min(best[mu][i], error);
                    EXPECT_LE(error, 20 * h * h + 3e-9);
                }
            }
        }
        for (const std::vector<double> &row : best)
        {
            for (double error : row)
            {
                EXPECT_LT(error, 3e-9);
            }
        }
    }
}

TEST_F(NCProjectors, OriginRetainsTheNonzeroPDerivative)
{
    dfpt_test::make_nc_atom_with_f(cell);
    const std::vector<Vec> point = {{0, 0, 0}};
    Table values;
    Table gradient;
    pert.build_vkb(0, 0, point, values);
    const pseudo &p = cell.atoms[0].ncpp;
    const double radial =
        ModuleBase::FOUR_PI / std::sqrt(cell.omega) / 3 * simpson(p, 1, [](double r) { return r * r; });
    const double amplitude = radial * cell.tpiba * .5 * std::sqrt(3 / ModuleBase::PI);
    for (int dir = 0; dir < 3; ++dir)
    {
        pert.build_vkb_dk(0, 0, dir, point, values, gradient);
        ASSERT_EQ(gradient.size(), 23u);
        const int row = dir == 0 ? 2 : dir == 1 ? 3 : 1;
        const double slope = dir == 2 ? -amplitude : amplitude;
        const std::complex<double> expected(0, slope);
        EXPECT_NEAR(std::abs(gradient[row][0] - expected), 0., 1e-13);
        EXPECT_GT(std::abs(gradient[row][0]), 1e-3);
        for (int mu = 4; mu < 23; ++mu)
        {
            EXPECT_EQ(gradient[mu][0], std::complex<double>(0, 0));
        }
    }
}

TEST_F(NCProjectors, EmptyProjectorsAndUnimplementedChannels)
{
    dfpt_test::make_nc_atom_with_f(cell);
    pseudo &p = cell.atoms[0].ncpp;
    p.nh = 0;
    p.nbeta = 0;
    Table values(1);
    Table gradient(1);
    const std::vector<Vec> origin = {{0, 0, 0}};
    pert.build_vkb(0, 0, origin, values);
    ASSERT_TRUE(values.empty());
    pert.build_vkb_dk(0, 0, 0, origin, values, gradient);
    EXPECT_TRUE(gradient.empty());
    p.nbeta = 1;
    p.nh = 9;
    p.lll = {4};
    ::testing::FLAGS_gtest_death_test_style = "threadsafe";
    EXPECT_EXIT(
        {
            std::cout.rdbuf(std::cerr.rdbuf());
            pert.build_vkb(0, 0, origin, values);
        },
        ::testing::ExitedWithCode(1), "s/p/d/f");
}

TEST_F(NCProjectors, BuildVkbL0MatchesIndependentSimpson)
{
    dfpt_test::make_nc_atom(cell);
    const std::vector<Vec> gk = plane_waves();
    Table values;
    pert.build_vkb(0, 0, gk, values);
    ASSERT_EQ(values.size(), 4u);
    const pseudo &p = cell.atoms[0].ncpp;
    const Vec tau = cell.atoms[0].tau[0];
    const double prefactor = ModuleBase::FOUR_PI / std::sqrt(cell.omega);
    for (size_t i = 0; i < gk.size(); ++i)
    {
        const double g = gk[i].norm() * cell.tpiba;
        const double radial = prefactor * simpson(
                                              p, 0,
                                              [g](double r) -> double
                                              {
                                                  const double x = g * r;
                                                  return x < 1e-12 ? r : r * std::sin(x) / x;
                                              });
        const double angle = -ModuleBase::TWO_PI * (gk[i] * tau);
        const std::complex<double> expected = 0.5 * std::sqrt(1.0 / ModuleBase::PI) * radial * std::polar(1.0, angle);
        const double magnitude = std::abs(expected);
        const double tolerance = 1e-9 * std::max(1.0, magnitude);
        EXPECT_NEAR(values[0][i].real(), expected.real(), tolerance);
        EXPECT_NEAR(values[0][i].imag(), expected.imag(), tolerance);
    }

    // A displacement changes only the phase of each s and p projector.
    const Vec dtau(0.07, -0.11, 0.05);
    cell.atoms[0].tau[0] = tau + dtau;
    Table shifted;
    pert.build_vkb(0, 0, gk, shifted);
    ASSERT_EQ(shifted.size(), values.size());
    for (size_t mu = 0; mu < values.size(); ++mu)
    {
        for (size_t i = 0; i < gk.size(); ++i)
        {
            if (std::abs(values[mu][i]) < 1e-14)
            {
                continue;
            }
            const double angle = -ModuleBase::TWO_PI * (gk[i] * dtau);
            const std::complex<double> ratio = shifted[mu][i] / values[mu][i];
            EXPECT_NEAR(ratio.real(), std::cos(angle), 1e-9);
            EXPECT_NEAR(ratio.imag(), std::sin(angle), 1e-9);
        }
    }
}

TEST_F(NCProjectors, BuildVkbDkMatchesCentralDifference)
{
    add_d_projector();
    const std::vector<Vec> gk = plane_waves();
    Table values;
    pert.build_vkb(0, 0, gk, values);
    ASSERT_EQ(values.size(), 9u);
    for (int dir = 0; dir < 3; ++dir)
    {
        const Table fd = central_difference(gk, dir, 1e-5);
        Table gradient;
        pert.build_vkb_dk(0, 0, dir, gk, values, gradient);
        ASSERT_EQ(gradient.size(), 9u);
        for (size_t mu = 0; mu < values.size(); ++mu)
        {
            for (size_t i = 0; i < gk.size(); ++i)
            {
                const double magnitude = std::abs(fd[mu][i]);
                const double tolerance = 1e-6 * std::max(1.0, magnitude);
                EXPECT_NEAR(gradient[mu][i].real(), fd[mu][i].real(), tolerance);
                EXPECT_NEAR(gradient[mu][i].imag(), fd[mu][i].imag(), tolerance);
            }
        }
    }
}

TEST_F(NCProjectors, BuildVkbL2MatchesIndependentHarmonics)
{
    add_d_projector();
    const std::vector<Vec> gk = plane_waves();
    Table values;
    pert.build_vkb(0, 0, gk, values);
    ASSERT_EQ(values.size(), 9u);
    const pseudo &p = cell.atoms[0].ncpp;
    const double prefactor = ModuleBase::FOUR_PI / std::sqrt(cell.omega);
    for (size_t i = 0; i < gk.size(); ++i)
    {
        const double norm = gk[i].norm();
        if (norm < 1e-10)
        {
            continue;
        }
        const double g = norm * cell.tpiba;
        const double radial =
            prefactor * simpson(
                            p, 2,
                            [g](double r) -> double
                            {
                                const double x = g * r;
                                if (x < 1e-12)
                                {
                                    return 0.0;
                                }
                                return r * ((3.0 / (x * x * x) - 1.0 / x) * std::sin(x) - 3.0 * std::cos(x) / (x * x));
                            });
        // Row seven is the real d(x^2 - y^2) component, with (-i)^2 = -1.
        const double x = gk[i].x / norm;
        const double y = gk[i].y / norm;
        const double y22 = 0.25 * std::sqrt(15.0 / ModuleBase::PI) * (x * x - y * y);
        const double angle = -ModuleBase::TWO_PI * (gk[i] * cell.atoms[0].tau[0]);
        const std::complex<double> expected = -y22 * radial * std::polar(1.0, angle);
        const double magnitude = std::abs(expected);
        const double tolerance = 1e-9 * std::max(1.0, magnitude);
        EXPECT_NEAR(values[7][i].real(), expected.real(), tolerance);
        EXPECT_NEAR(values[7][i].imag(), expected.imag(), tolerance);
    }
}
} // namespace

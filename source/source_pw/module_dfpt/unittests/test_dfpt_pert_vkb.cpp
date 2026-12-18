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

namespace
{
using Vec = ModuleBase::Vector3<double>;
using Table = std::vector<std::vector<std::complex<double>>>;

// Independent Cartesian solid harmonics, including every f component.
std::array<double, 16> solid(const Vec &g)
{
    const double x = g.x, y = g.y, z = g.z, r2 = g * g, pi = ModuleBase::PI;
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
    double factorial = 1, sum = 0;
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
    void SetUp() override
    {
        dfpt_test::setup_cell(cell, lattice);
        dfpt_test::make_nc_atom(cell);
        pseudo &p = cell.atoms[0].ncpp;
        p.nbeta = 5;
        p.lll = {0, 1, 2, 3, 3};
        p.nh = 23;
        p.betar.create(5, p.kkbeta);
        p.dion.create(5, 5);
        for (int ib = 0; ib < 5; ++ib)
        {
            p.dion(ib, ib) = 0.7 + .2 * ib;
            for (int ir = 0; ir < p.kkbeta; ++ir)
            {
                const double r = p.r[ir];
                p.betar(ib, ir) = std::pow(r, p.lll[ib] + 1) * std::exp(-(1 + .1 * ib) * r * r);
            }
        }
        p.dion(3, 4) = p.dion(4, 3) = .23;
        pert.init(cell, &rho, &wfc, sf);
    }
    void TearDown() override
    {
        delete[] cell.atoms;
        cell.atoms = nullptr;
    }
};

TEST_F(NCProjectors, ValuesMatchIndependentHarmonicsAndQuadrature)
{
    const std::vector<Vec> points = {{0, 0, 0}, {.2, 0, 0}, {0, -.2, 0}, {0, 0, .2}, {.17, -.29, .11},
        {1e-11, -2e-11, 3e-11}, {2e-5, 1e-5, -1e-5}, {2e-4, 1e-4, -1e-4}};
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
            const std::array<double, 16> y = solid(g == 0 ? Vec(0, 0, 0) : points[ig] * (1 / g));
            const double radial = ModuleBase::FOUR_PI / std::sqrt(cell.omega) *
                                  simpson(p, ib, [&](double r) { return r * bessel_series(l, g * cell.tpiba * r); });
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
    const std::vector<Vec> points = {{0, 0, 0}, {.2, 0, 0}, {0, -.2, 0}, {0, 0, .2}, {.17, -.29, .11},
        {1e-11, -2e-11, 3e-11}, {2e-5, 1e-5, -1e-5}, {2e-4, 1e-4, -1e-4}};
    Table values, gradient;
    pert.build_vkb(0, 0, points, values);
    for (int dir = 0; dir < 3; ++dir)
    {
        pert.build_vkb_dk(0, 0, dir, points, values, gradient);
        std::vector<std::vector<double>> best(23, std::vector<double>(points.size(), 1e100));
        for (double h : {2e-4, 2e-5, 2e-6})
        {
            std::vector<Vec> plus = points, minus = points;
            for (int i = 0; i < static_cast<int>(points.size()); ++i)
            {
                plus[i][dir] += h;
                minus[i][dir] -= h;
            }
            Table a, b;
            pert.build_vkb(0, 0, plus, a);
            pert.build_vkb(0, 0, minus, b);
            for (int mu = 0; mu < 23; ++mu)
            {
                for (int i = 0; i < static_cast<int>(points.size()); ++i)
                {
                    SCOPED_TRACE(::testing::Message() << "dir=" << dir << " mu=" << mu << " point=" << i << " h=" << h);
                    const double error = std::abs((a[mu][i] - b[mu][i]) / (2 * h) - gradient[mu][i]);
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
    std::vector<Vec> point = {{0, 0, 0}};
    Table values, gradient;
    pert.build_vkb(0, 0, point, values);
    const pseudo &p = cell.atoms[0].ncpp;
    const double radial =
        ModuleBase::FOUR_PI / std::sqrt(cell.omega) / 3 * simpson(p, 1, [](double r) { return r * r; });
    const double amplitude = radial * cell.tpiba * .5 * std::sqrt(3 / ModuleBase::PI);
    for (int dir = 0; dir < 3; ++dir)
    {
        pert.build_vkb_dk(0, 0, dir, point, values, gradient);
        const int row = dir == 0 ? 2 : dir == 1 ? 3 : 1;
        const std::complex<double> expected = std::complex<double>(0, dir == 2 ? -amplitude : amplitude);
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
    pseudo &p = cell.atoms[0].ncpp;
    p.nh = p.nbeta = 0;
    Table values, gradient;
    const std::vector<Vec> points = {{0, 0, 0}};
    pert.build_vkb(0, 0, points, values);
    pert.build_vkb_dk(0, 0, 0, points, values, gradient);
    EXPECT_TRUE(gradient.empty());
    p.nbeta = 1;
    p.nh = 9;
    p.lll = {4};
    EXPECT_EXIT(pert.build_vkb(0, 0, points, values), ::testing::ExitedWithCode(1), "");
}

TEST_F(NCProjectors, CoupledFDisplacementMatchesTheDisplacedOperator)
{
    ModuleCell::QList qlist;
    ModuleDFPT::DFPT_PW_Data data;
    Vec qcart;
    dfpt_test::setup_bases(rho, wfc, qlist, data, cell, Vec(-.13, 0, -.07), Vec(.13, 0, .07), 1, qcart);
    ModuleDFPT::DFPT_KQ_Basis shifted;
    shifted.init(&wfc, &rho, qcart, 0);
    const int ni = wfc.npwk[0], no = shifted.get_npwk();
    std::vector<Vec> incoming(ni), outgoing(no);
    for (int i = 0; i < ni; ++i)
    {
        incoming[i] = wfc.getgpluskcar(0, i);
    }
    for (int i = 0; i < no; ++i)
    {
        outgoing[i] = shifted.get_gpluskq(i);
    }
    psi::Psi<std::complex<double>> wave(1, 1, ni, ni, true);
    for (int i = 0; i < ni; ++i)
    {
        wave(0, 0, i) = std::complex<double>(std::cos(.37 * i), std::sin(.37 * i)) / std::sqrt(ni);
    }
    const pseudo &p = cell.atoms[0].ncpp;
    std::vector<int> beta, channel;
    for (int ib = 0; ib < p.nbeta; ++ib)
    {
        for (int m = 0; m <= 2 * p.lll[ib]; ++m)
        {
            beta.push_back(ib);
            channel.push_back(m);
        }
    }
    const Vec original = cell.atoms[0].tau[0];
    const std::function<std::vector<std::complex<double>>(const Vec &)> displaced_operator =
        [&](const Vec &tau) -> std::vector<std::complex<double>>
    {
        cell.atoms[0].tau[0] = tau;
        Table in, out;
        pert.build_vkb(0, 0, incoming, in);
        pert.build_vkb(0, 0, outgoing, out);
        std::vector<std::complex<double>> projection(p.nh, 0.), coupled(p.nh, 0.), result(no, 0.);
        for (int mu = 0; mu < p.nh; ++mu)
        {
            for (int i = 0; i < ni; ++i)
            {
                projection[mu] += std::conj(in[mu][i]) * wave(0, 0, i);
            }
        }
        for (int mu = 0; mu < p.nh; ++mu)
        {
            for (int nu = 0; nu < p.nh; ++nu)
            {
                if (channel[mu] == channel[nu])
                {
                    coupled[mu] += p.dion(beta[mu], beta[nu]) * projection[nu];
                }
            }
        }
        for (int i = 0; i < no; ++i)
        {
            for (int mu = 0; mu < p.nh; ++mu)
            {
                result[i] += out[mu][i] * coupled[mu];
            }
        }
        return result;
    };
    for (int dir = 0; dir < 3; ++dir)
    {
        cell.atoms[0].tau[0] = original;
        Table derivative;
        pert.dVnl_dtau(0, dir, qcart, wave, 0, derivative);
        const double h = 1e-5;
        Vec shift(0, 0, 0);
        shift[dir] = h;
        const std::vector<std::complex<double>> plus = displaced_operator(original + shift);
        const std::vector<std::complex<double>> minus = displaced_operator(original - shift);
        ASSERT_EQ(derivative[0].size(), static_cast<size_t>(no));
        for (int i = 0; i < no; ++i)
        {
            const std::complex<double> reference = (plus[i] - minus[i]) / (2 * h * cell.lat0);
            EXPECT_NEAR(std::abs(derivative[0][i] - reference), 0., 1e-7);
        }
    }
    cell.atoms[0].tau[0] = original;
}
} // namespace

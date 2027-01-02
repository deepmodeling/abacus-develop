#include "source_base/matrix.h"
#include "source_base/module_device/types.h"
#include "source_base/module_math/module_ylm/unittests/ylm_reference.h"
#include "source_base/module_math/module_ylm/ylm.h"
#include "source_base/module_math/module_ylm/ylm_batch.h"
#include "source_base/vector3.h"
#include <array>
#include <cmath>
#include <gtest/gtest.h>
#include <vector>

namespace
{
using ModuleBase::Ylm;
using ModuleBase::YlmReal;
constexpr int lmax = 7;
constexpr int ng = 4;
constexpr int nylm = (lmax + 1) * (lmax + 1);
constexpr double doublethreshold = 1e-12;

class YlmRealTest : public testing::Test
{
  protected:
    const std::array<ModuleBase::Vector3<double>, ng> g{{{1, 0, 0}, {0, 1, 0}, {0, 0, 1}, {-1, -1, -1}}};
    std::array<double, 3 * ng> packed{};
    std::array<double, nylm * ng> ref{};
    ModuleBase::matrix ylm{nylm, ng};

    void SetUp() override
    {
        for (int j = 0; j < ng; ++j)
        {
            for (int d = 0; d < 3; ++d)
            {
                packed[3 * j + d] = g[j][d];
            }
        }
        ylm_ref::batch(lmax, ng, packed.data(), ref.data());
    }

    void check_values(const double *v, int j)
    {
        for (int i = 0; i < nylm; ++i)
        {
            EXPECT_NEAR(v[i], ref[i * ng + j], doublethreshold) << "lm=" << i << " point=" << j;
        }
    }
};
TEST_F(YlmRealTest, YlmReal)
{
    YlmReal::Ylm_Real(nylm, ng, g.data(), ylm);
    for (int i = 0; i < nylm * ng; ++i)
    {
        EXPECT_NEAR(ylm.c[i], ref[i], doublethreshold);
    }
}
TEST_F(YlmRealTest, YlmRealTemplate)
{
    YlmReal::Ylm_Real<double, base_device::DEVICE_CPU>(nullptr, nylm, ng, packed.data(), ylm.c);
    for (int i = 0; i < nylm * ng; ++i)
    {
        EXPECT_NEAR(ylm.c[i], ref[i], doublethreshold);
    }
}
TEST_F(YlmRealTest, YlmRealTemplatefloat)
{
    const std::array<float, 3 * ng> q{1, 0, 0, 0, 1, 0, 0, 0, 1, -1, -1, -1};
    std::array<float, nylm * ng> v{};
    YlmReal::Ylm_Real<float, base_device::DEVICE_CPU>(nullptr, nylm, ng, q.data(), v.data());
    for (int i = 0; i < nylm * ng; ++i)
    {
        EXPECT_NEAR(v[i], ref[i], 1e-7);
    }
}

TEST_F(YlmRealTest, gradYlmReal)
{
    std::vector<double> gradients(3 * nylm * ng);
    ModuleBase::YlmReal::grad_sph_harm(nylm, ng, packed.data(), gradients.data(), 3);
    ModuleBase::matrix ylmplus(nylm, 1);
    ModuleBase::matrix ylmminus(nylm, 1);
    double step = 1e-7;
    for (int id = 0; id < 3; ++id)
    {
        for (int j = 0; j < ng; ++j)
        {
            ModuleBase::Vector3<double> gplus = g[j];
            ModuleBase::Vector3<double> gminus = g[j];
            gplus[id] += step / 2;
            gminus[id] -= step / 2;
            ModuleBase::YlmReal::Ylm_Real(nylm, 1, &gplus, ylmplus);
            ModuleBase::YlmReal::Ylm_Real(nylm, 1, &gminus, ylmminus);
            for (int i = 0; i < nylm; ++i)
            {
                double diff = (ylmplus(i, 0) - ylmminus(i, 0)) / step;
                EXPECT_NEAR(diff, gradients[(id * nylm + i) * ng + j], 1e-6)
                    << "dYlm[" << id << "][" << i << "], example " << j << " not pass";
            }
        }
    }
}

TEST_F(YlmRealTest, YlmSphHarm)
{
    std::vector<double> v;
    for (int j = 0; j < ng; ++j)
    {
        const ModuleBase::Vector3<double> q = g[j] / g[j].norm();
        Ylm::sph_harm(lmax, q.x, q.y, q.z, v);
        check_values(v.data(), j);
    }
}
TEST_F(YlmRealTest, YlmRlSphHarm)
{
    std::vector<double> v;
    for (int j = 0; j < ng; ++j)
    {
        const ModuleBase::Vector3<double> q = g[j] / g[j].norm();
        Ylm::rl_sph_harm(lmax, q.x, q.y, q.z, v);
        check_values(v.data(), j);
    }
}
TEST_F(YlmRealTest, YlmGradRlSphHarm)
{
    std::array<double, nylm> v{};
    std::array<double, 3 * nylm> grad{};
    for (int j = 0; j < ng; ++j)
    {
        const double r = g[j].norm();
        const double q[3] = {g[j].x / r, g[j].y / r, g[j].z / r};
        Ylm::grad_rl_sph_harm(lmax, q[0], q[1], q[2], v.data(), grad.data());
        check_values(v.data(), j);
        for (int l = 0; l <= lmax; ++l)
        {
            for (int m = -l; m <= l; ++m)
            {
                long double expected[10] = {};
                ylm_ref::reference(l, m, q, false, expected);
                const int lm = l * l + 2 * std::abs(m) - (m > 0);
                for (int d = 0; d < 3; ++d)
                {
                    EXPECT_NEAR(grad[3 * lm + d], expected[1 + d], doublethreshold);
                }
            }
        }
    }
}
template <typename Real>
void compare_joint(int l, int n)
{
    const int count = (l + 1) * (l + 1);
    const std::size_t size = std::size_t(n) * count;
    const double tol = sizeof(Real) == sizeof(float) ? 2e-6 : 2e-12;
    std::vector<Real> q(3 * n);
    std::vector<Real> v(size);
    std::vector<Real> g(3 * size);
    std::vector<Real> values(size);
    std::vector<Real> grad(3 * size);
    for (int j = 0; j < n; ++j)
    {
        if (j % 15 != 0 || n == 1)
        {
            q[3 * j] = Real(0.5 + j);
            q[3 * j + 1] = Real(-0.75);
            q[3 * j + 2] = Real(1);
        }
    }
    YlmReal::Ylm_Real<Real, base_device::DEVICE_CPU>(nullptr, count, n, q.data(), v.data());
    YlmReal::grad_sph_harm(count, n, q.data(), g.data(), 3);
    YlmReal::value_grad(count, n, q.data(), values.data(), grad.data());
    for (std::size_t i = 0; i < size; ++i)
    {
        EXPECT_NEAR(values[i], v[i], tol);
    }
    for (std::size_t i = 0; i < 3 * size; ++i)
    {
        EXPECT_NEAR(grad[i], g[i], tol * (1 + std::abs(g[i])));
    }
}
TEST(YlmBatch, FirstDegreePolarGradient)
{
    // The square of the direction cosine underflows before division by the radius.
    const double norm = std::sqrt(3.0 / (4.0 * std::acos(-1.0)));
    const double expected = std::ldexp(norm, -840);
    for (int n : {1, 16, 17})
    {
        std::vector<double> q(3 * n, 0.5);
        for (int i = 0; i < n; i += 16)
        {
            q[3 * i] = std::ldexp(1.0, -870);
            q[3 * i + 1] = 0;
            q[3 * i + 2] = std::ldexp(1.0, -300);
        }
        for (int count : {4, 9})
        {
            const int size = count * n;
            std::vector<double> values(size);
            std::vector<double> dz(size);
            std::vector<double> grad(3 * size);
            std::vector<double> joint(3 * size);
            YlmReal::grad_sph_harm(count, n, q.data(), dz.data(), 2);
            YlmReal::grad_sph_harm(count, n, q.data(), grad.data(), 3);
            YlmReal::value_grad(count, n, q.data(), values.data(), joint.data());
            for (int i = 0; i < n; i += 16)
            {
                const int pos = 2 * size + n + i;
                EXPECT_NEAR(dz[n + i], expected, 1e-13 * expected);
                EXPECT_NEAR(grad[pos], expected, 1e-13 * expected);
                EXPECT_NEAR(joint[pos], expected, 1e-13 * expected);
            }
        }
    }
}

TEST(YlmBatch, BatchValueGradientBlocks)
{
    for (int l : {1, 3, 6, 7, 19})
    {
        for (int n : {1, 15, 16, 17, 31, 32, 33, 256})
        {
            SCOPED_TRACE(::testing::Message() << "l=" << l << " n=" << n);
            compare_joint<double>(l, n);
            compare_joint<float>(l, n);
        }
    }
}
TEST(YlmBatch, BatchValueGradientOrigin)
{
    double v[4] = {};
    double g[12] = {};
    const double zero[3] = {};
    YlmReal::value_grad(4, 1, zero, v, g);
    EXPECT_NEAR(v[3], -std::sqrt(3 / (4 * ylm_ref::pi)), 1e-15);
    for (double d : g)
    {
        EXPECT_EQ(d, 0);
    }
}
TEST(YlmBatch, BatchValueGradient)
{
    double v[4] = {};
    double g[12] = {};
    YlmReal::value_grad<double>(4, 0, nullptr, nullptr, nullptr);
    YlmReal::value_grad<double>(1, 4, nullptr, v, g);
    for (double value : v)
    {
        EXPECT_NEAR(value, 1 / std::sqrt(4 * ylm_ref::pi), 1e-15);
    }
    for (double r : {4e-309, 1.5e308})
    {
        const double q[3] = {r, 0, 0};
        YlmReal::value_grad(4, 1, q, v, g);
        EXPECT_NEAR(g[9] * r, std::sqrt(3 / (4 * ylm_ref::pi)), 1e-15);
        EXPECT_EQ(g[8], 0);
    }
}

template <typename Real>
void check_workspace(int degree)
{
    constexpr int n = 17;
    const int count = (degree + 1) * (degree + 1);
    std::vector<Real> q(3 * n, Real(0.5));
    std::vector<Real> values(count * n);
    std::vector<Real> grad(3 * count * n);
    std::vector<Real> axis(count * n);
    // Force the independent-exponent path in both the first block and the tail.
    for (int j : {0, n - 1})
    {
        q[3 * j] = std::ldexp(Real(1), -80);
    }
    YlmReal::value_grad(count, n, q.data(), values.data(), grad.data());
    std::vector<double> v(count);
    std::vector<double> g(3 * count);
    Ylm::grad_sph_harm(degree, q[0], q[1], q[2], v.data(), g.data());
    const double tol = sizeof(Real) == sizeof(float) ? 2e-6 : 2e-12;
    for (int d = 0; d < 3; ++d)
    {
        YlmReal::grad_sph_harm(count, n, q.data(), axis.data(), d);
        for (int lm = 0; lm < count; ++lm)
        {
            const double ref = g[3 * lm + d];
            for (int j : {0, n - 1})
            {
                const int i = lm * n + j;
                EXPECT_NEAR(axis[i], ref, tol * (1 + std::abs(ref)));
                EXPECT_NEAR(grad[d * count * n + i], ref, tol * (1 + std::abs(ref)));
                if (d == 0)
                {
                    EXPECT_NEAR(values[i], v[lm], tol);
                }
            }
        }
    }
}

TEST(YlmReal, AlternatingWorkspaceSizes)
{
    check_workspace<double>(7);
    check_workspace<float>(65);
    check_workspace<double>(6);
    check_workspace<float>(7);
}

TEST(YlmReal, MixedScalesAcrossBlockBoundary)
{
    constexpr int n = 17;
    std::vector<double> q(3 * n, .25);
    std::vector<double> v(9 * n);
    std::vector<double> g(27 * n);
    std::vector<double> dz(9 * n);
    for (int j : {0, 16})
    {
        q[3 * j] = 0.0;
        q[3 * j + 1] = 0.0;
        q[3 * j + 2] = std::ldexp(1., -500);
    }
    q[3] = std::ldexp(1., -30);
    q[4] = 0;
    q[5] = 1;
    YlmReal::value_grad(9, n, q.data(), v.data(), g.data());
    YlmReal::grad_sph_harm(9, n, q.data(), dz.data(), 2);
    for (int j : {0, 16})
    {
        EXPECT_EQ(g[22 * n + j], 0);
        EXPECT_EQ(dz[4 * n + j], 0);
    }
    EXPECT_NEAR(dz[n + 1], 4.237951239096163e-19, 1e-32);
    EXPECT_EQ(dz[n + 1], g[19 * n + 1]);
    EXPECT_NEAR(v[2], std::sqrt(1 / (4 * ylm_ref::pi)), 1e-15);
}

} // namespace

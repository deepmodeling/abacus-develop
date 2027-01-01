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
    std::vector<Real> q(3 * n), v(size), g(3 * size), values(size), grad(3 * size);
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
    double v[4] = {}, g[12] = {};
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
    double v[4] = {}, g[12] = {};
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
} // namespace

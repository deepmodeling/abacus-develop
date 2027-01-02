#include "source_base/constants.h"
#include "source_base/module_math/module_ylm/ylm_batch.h"
#include "source_pw/module_pwdft/kernels/projector_gradient_op.h"
#include "source_pw/module_pwdft/nonlocal_maths.h"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <gtest/gtest.h>
#include <limits>
#include <vector>

namespace
{

void eval_ylm_cpu(const int nylm, const int ngy, const std::vector<double> &gk, std::vector<double> &ylm)
{
    base_device::DEVICE_CPU *cpu = {};
    ModuleBase::YlmReal::Ylm_Real(cpu, nylm, ngy, gk.data(), ylm.data());
}

} // namespace

TEST(NonlocalAngularGradientTest, StressValuesAndGradients)
{
    constexpr int n = 3;
    constexpr int l = 4;
    constexpr int count = (l + 1) * (l + 1);
    const ModuleBase::matrix nhtol(1, 1);
    hamilt::Nonlocal_maths<double, base_device::DEVICE_CPU> maths(nhtol, l, nullptr);
    const double q[3 * n] = {0, 0, 0, 1, -2, 0.5, 0, 1e-12, 0};
    double v[count * n] = {}, g[3 * count * n] = {};
    double values[count * n] = {}, grad[3 * count * n] = {};
    maths.cal_ylm(l, n, q, v);
    maths.cal_ylm_deri(l, n, q, g);
    maths.cal_ylm_grad(l, n, q, values, grad);
    for (int i = 0; i < count * n; ++i)
    {
        EXPECT_NEAR(values[i], v[i], 1e-14);
    }
    for (int i = 0; i < 3 * count * n; ++i)
    {
        EXPECT_NEAR(grad[i], g[i], 1e-14 * (1 + std::abs(g[i])));
    }
}

TEST(NonlocalAngularGradientTest, MatchesClosedFormLowOrderHarmonics)
{
    const int lmax = 2;
    const int nylm = (lmax + 1) * (lmax + 1);
    const std::vector<double> gk = {
        1.2, -0.7, 2.1,
        0.0, 0.0, 3.5,
        0.0, 0.0, -2.0,
        -1.5, 2.3, 0.0,
    };
    const int ngy = static_cast<int>(gk.size() / 3);
    const std::size_t out_size = static_cast<std::size_t>(nylm * ngy);

    std::vector<double> dx(out_size, 0.0);
    std::vector<double> dy(out_size, 0.0);
    std::vector<double> dz(out_size, 0.0);

    ModuleBase::YlmReal::grad_sph_harm(nylm, ngy, gk.data(), dx.data(), 0);
    ModuleBase::YlmReal::grad_sph_harm(nylm, ngy, gk.data(), dy.data(), 1);
    ModuleBase::YlmReal::grad_sph_harm(nylm, ngy, gk.data(), dz.data(), 2);

    const double c1_rad = 3.0 / ModuleBase::FOUR_PI;
    const double c20_rad = 5.0 / (16.0 * ModuleBase::PI);
    const double c21_rad = 15.0 / ModuleBase::FOUR_PI;
    const double c22_rad = 15.0 / (16.0 * ModuleBase::PI);
    const double c1 = std::sqrt(c1_rad);
    const double c20 = std::sqrt(c20_rad);
    const double c21 = std::sqrt(c21_rad);
    const double c22 = std::sqrt(c22_rad);
    const double tol = 1.0e-14;

    for (int ig = 0; ig < ngy; ++ig)
    {
        const std::size_t base = static_cast<std::size_t>(ig) * 3;
        const double x = gk[base];
        const double y = gk[base + 1];
        const double z = gk[base + 2];
        const double r2 = x * x + y * y + z * z;
        const double r = std::sqrt(r2);
        const double inv_r3 = 1.0 / (r2 * r);
        const double inv_r4 = 1.0 / (r2 * r2);

        const std::size_t col = static_cast<std::size_t>(ig);
        const std::size_t stride = static_cast<std::size_t>(ngy);

        // l = 0: Y_00 is constant
        const std::size_t idx0 = col;
        EXPECT_NEAR(dx[idx0], 0.0, tol);
        EXPECT_NEAR(dy[idx0], 0.0, tol);
        EXPECT_NEAR(dz[idx0], 0.0, tol);

        // l = 1: Y_{1,0} = c1 * z/r, Y_{1,+1} = -c1 * x/r, Y_{1,-1} = -c1 * y/r
        const std::size_t idx1 = 1 * stride + col;
        const double exp_10_x = c1 * (-z * x) * inv_r3;
        const double exp_10_y = c1 * (-z * y) * inv_r3;
        const double exp_10_z = c1 * (r2 - z * z) * inv_r3;
        EXPECT_NEAR(dx[idx1], exp_10_x, tol);
        EXPECT_NEAR(dy[idx1], exp_10_y, tol);
        EXPECT_NEAR(dz[idx1], exp_10_z, tol);

        const std::size_t idx2 = 2 * stride + col;
        const double exp_1p1_x = -c1 * (r2 - x * x) * inv_r3;
        const double exp_1p1_y = -c1 * (-x * y) * inv_r3;
        const double exp_1p1_z = -c1 * (-x * z) * inv_r3;
        EXPECT_NEAR(dx[idx2], exp_1p1_x, tol);
        EXPECT_NEAR(dy[idx2], exp_1p1_y, tol);
        EXPECT_NEAR(dz[idx2], exp_1p1_z, tol);

        const std::size_t idx3 = 3 * stride + col;
        const double exp_1m1_x = -c1 * (-y * x) * inv_r3;
        const double exp_1m1_y = -c1 * (r2 - y * y) * inv_r3;
        const double exp_1m1_z = -c1 * (-y * z) * inv_r3;
        EXPECT_NEAR(dx[idx3], exp_1m1_x, tol);
        EXPECT_NEAR(dy[idx3], exp_1m1_y, tol);
        EXPECT_NEAR(dz[idx3], exp_1m1_z, tol);

        // l = 2:
        // lm = 4: Y_{2,0}  = c20 * (3 z^2 - r^2) / r^2
        const std::size_t idx4 = 4 * stride + col;
        const double exp_20_x = c20 * (-6.0 * z * z * x) * inv_r4;
        const double exp_20_y = c20 * (-6.0 * z * z * y) * inv_r4;
        const double exp_20_z = c20 * (6.0 * z * (x * x + y * y)) * inv_r4;
        EXPECT_NEAR(dx[idx4], exp_20_x, tol);
        EXPECT_NEAR(dy[idx4], exp_20_y, tol);
        EXPECT_NEAR(dz[idx4], exp_20_z, tol);

        // lm = 5: Y_{2,+1} = -c21 * x z / r^2
        const std::size_t idx5 = 5 * stride + col;
        const double exp_2p1_x = -c21 * (z * r2 - 2.0 * x * x * z) * inv_r4;
        const double exp_2p1_y = -c21 * (-2.0 * x * y * z) * inv_r4;
        const double exp_2p1_z = -c21 * (x * r2 - 2.0 * x * z * z) * inv_r4;
        EXPECT_NEAR(dx[idx5], exp_2p1_x, tol);
        EXPECT_NEAR(dy[idx5], exp_2p1_y, tol);
        EXPECT_NEAR(dz[idx5], exp_2p1_z, tol);

        // lm = 6: Y_{2,-1} = -c21 * y z / r^2
        const std::size_t idx6 = 6 * stride + col;
        const double exp_2m1_x = -c21 * (-2.0 * x * y * z) * inv_r4;
        const double exp_2m1_y = -c21 * (z * r2 - 2.0 * y * y * z) * inv_r4;
        const double exp_2m1_z = -c21 * (y * r2 - 2.0 * y * z * z) * inv_r4;
        EXPECT_NEAR(dx[idx6], exp_2m1_x, tol);
        EXPECT_NEAR(dy[idx6], exp_2m1_y, tol);
        EXPECT_NEAR(dz[idx6], exp_2m1_z, tol);

        // lm = 7: Y_{2,+2} = c22 * (x^2 - y^2) / r^2
        const std::size_t idx7 = 7 * stride + col;
        const double exp_2p2_x = c22 * (2.0 * x * (r2 - (x * x - y * y))) * inv_r4;
        const double exp_2p2_y = c22 * (-2.0 * y * (r2 + (x * x - y * y))) * inv_r4;
        const double exp_2p2_z = c22 * (-2.0 * z * (x * x - y * y)) * inv_r4;
        EXPECT_NEAR(dx[idx7], exp_2p2_x, tol);
        EXPECT_NEAR(dy[idx7], exp_2p2_y, tol);
        EXPECT_NEAR(dz[idx7], exp_2p2_z, tol);

        // lm = 8: Y_{2,-2} = c22 * (2 x y) / r^2
        const std::size_t idx8 = 8 * stride + col;
        const double exp_2m2_x = c22 * (2.0 * y * (r2 - 2.0 * x * x)) * inv_r4;
        const double exp_2m2_y = c22 * (2.0 * x * (r2 - 2.0 * y * y)) * inv_r4;
        const double exp_2m2_z = c22 * (-4.0 * x * y * z) * inv_r4;
        EXPECT_NEAR(dx[idx8], exp_2m2_x, tol);
        EXPECT_NEAR(dy[idx8], exp_2m2_y, tol);
        EXPECT_NEAR(dz[idx8], exp_2m2_z, tol);
    }
}

TEST(NonlocalAngularGradientTest, MatchesHighOrderFiniteDifferenceAndEulerIdentityUpToL8)
{
    const int lmax = 8;
    const int nylm = (lmax + 1) * (lmax + 1);
    const std::vector<double> gk = {
        0.37, -1.13, 0.89,
        -2.41, 0.52, -0.77,
        4.10, 3.20, -1.90,
        -0.15, -0.25, 0.95,
        0.0, -1.80, 0.90,
        1.0e-3, -2.0e-3, 1.5e-3,
        1.0e3, -2.0e3, 3.0e3,
    };
    const int ngy = static_cast<int>(gk.size() / 3);
    const std::size_t out_size = static_cast<std::size_t>(nylm * ngy);
    const std::size_t stride = static_cast<std::size_t>(ngy);

    std::vector<double> dylm_x(out_size, 0.0);
    std::vector<double> dylm_y(out_size, 0.0);
    std::vector<double> dylm_z(out_size, 0.0);
    ModuleBase::YlmReal::grad_sph_harm(nylm, ngy, gk.data(), dylm_x.data(), 0);
    ModuleBase::YlmReal::grad_sph_harm(nylm, ngy, gk.data(), dylm_y.data(), 1);
    ModuleBase::YlmReal::grad_sph_harm(nylm, ngy, gk.data(), dylm_z.data(), 2);

    // 1. Euler's theorem for degree-0 homogeneous functions: g . grad Y_lm(g) = 0
    for (int lm = 0; lm < nylm; ++lm)
    {
        const std::size_t row = static_cast<std::size_t>(lm);
        for (int ig = 0; ig < ngy; ++ig)
        {
            const std::size_t g_base = static_cast<std::size_t>(ig) * 3;
            const std::size_t idx = row * stride + static_cast<std::size_t>(ig);
            const double dot = gk[g_base] * dylm_x[idx] + gk[g_base + 1] * dylm_y[idx] + gk[g_base + 2] * dylm_z[idx];
            EXPECT_NEAR(dot, 0.0, 1.0e-12);
        }
    }

    // 2. Compare against 4th-order central finite difference of YlmReal::Ylm_Real
    const double rel_step = 1.0e-4;
    std::vector<double> gp1(gk.size(), 0.0);
    std::vector<double> gm1(gk.size(), 0.0);
    std::vector<double> gp2(gk.size(), 0.0);
    std::vector<double> gm2(gk.size(), 0.0);
    std::vector<double> yp1(out_size, 0.0);
    std::vector<double> ym1(out_size, 0.0);
    std::vector<double> yp2(out_size, 0.0);
    std::vector<double> ym2(out_size, 0.0);

    for (int ipol = 0; ipol < 3; ++ipol)
    {
        const std::vector<double> *analytic = &dylm_x;
        if (ipol == 1)
        {
            analytic = &dylm_y;
        }
        else if (ipol == 2)
        {
            analytic = &dylm_z;
        }

        std::vector<double> steps(stride, 0.0);
        gp1 = gk;
        gm1 = gk;
        gp2 = gk;
        gm2 = gk;
        for (int ig = 0; ig < ngy; ++ig)
        {
            const std::size_t g_base = static_cast<std::size_t>(ig) * 3;
            const double gx = gk[g_base];
            const double gy = gk[g_base + 1];
            const double gz = gk[g_base + 2];
            const double g2 = gx * gx + gy * gy + gz * gz;
            const double h = rel_step * std::sqrt(g2);
            steps[static_cast<std::size_t>(ig)] = h;
            const std::size_t comp = g_base + static_cast<std::size_t>(ipol);
            gp1[comp] = gk[comp] + h;
            gm1[comp] = gk[comp] - h;
            gp2[comp] = gk[comp] + 2.0 * h;
            gm2[comp] = gk[comp] - 2.0 * h;
        }

        eval_ylm_cpu(nylm, ngy, gp1, yp1);
        eval_ylm_cpu(nylm, ngy, gm1, ym1);
        eval_ylm_cpu(nylm, ngy, gp2, yp2);
        eval_ylm_cpu(nylm, ngy, gm2, ym2);

        for (int lm = 0; lm < nylm; ++lm)
        {
            const std::size_t row = static_cast<std::size_t>(lm);
            for (int ig = 0; ig < ngy; ++ig)
            {
                const std::size_t col = static_cast<std::size_t>(ig);
                const std::size_t idx = row * stride + col;
                const double h = steps[col];
                const double fd4 = (-yp2[idx] + 8.0 * yp1[idx] - 8.0 * ym1[idx] + ym2[idx]) / (12.0 * h);
                const double abs_fd4 = std::abs(fd4);
                const double scale = std::max(1.0, abs_fd4);
                const double fd_tol = 1.0e-9 * scale;
                EXPECT_NEAR((*analytic)[idx], fd4, fd_tol);
            }
        }
    }
}

TEST(NonlocalAngularGradientTest, ZeroVectorAndEmptyInputReturnZeroSafely)
{
    const int nylm = 16;
    const std::vector<double> gk = {
        0.0, 0.0, 0.0,
        1.0e-12, -2.0e-12, 3.0e-12,
    };
    const int ngy = 2;
    const std::size_t out_size = static_cast<std::size_t>(nylm * ngy);
    std::vector<double> dylm(out_size, 99.0);

    for (int ipol = 0; ipol < 3; ++ipol)
    {
        ModuleBase::YlmReal::grad_sph_harm(nylm, ngy, gk.data(), dylm.data(), ipol);
        const double q[3] = {1.0, -2.0, 3.0};
        double ref[3 * nylm] = {};
        ModuleBase::YlmReal::grad_sph_harm(nylm, 1, q, ref, 3);
        for (int lm = 0; lm < nylm; ++lm)
        {
            EXPECT_DOUBLE_EQ(dylm[2 * lm], 0.0);
            EXPECT_NEAR(1e-12 * dylm[2 * lm + 1], ref[ipol * nylm + lm], 1e-14);
        }
    }

    double sentinel = 123.0;
    ModuleBase::YlmReal::grad_sph_harm(nylm, 0, gk.data(), &sentinel, 0);
    EXPECT_DOUBLE_EQ(sentinel, 123.0);
    ModuleBase::YlmReal::grad_sph_harm(0, ngy, gk.data(), &sentinel, 0);
    EXPECT_DOUBLE_EQ(sentinel, 123.0);

    const std::vector<double> unit_g = {1.0, -2.0, 3.0};
    double dylm_l0 = 42.0;
    for (int ipol = 0; ipol < 3; ++ipol)
    {
        dylm_l0 = 42.0;
        ModuleBase::YlmReal::grad_sph_harm(1, 1, unit_g.data(), &dylm_l0, ipol);
        EXPECT_DOUBLE_EQ(dylm_l0, 0.0);
    }
}

TEST(NonlocalAngularGradientTest, MatchesClosedFormZAxisPolesUpToL6)
{
    const int lmax = 6;
    const int nylm = (lmax + 1) * (lmax + 1);
    const std::vector<double> gk = {
        0.0, 0.0, 2.5,
        0.0, 0.0, -1.7,
    };
    const int ngy = 2;
    const std::size_t stride = static_cast<std::size_t>(ngy);
    const std::size_t out_size = static_cast<std::size_t>(nylm * ngy);
    const double tol = 1.0e-13;

    std::vector<double> dx(out_size, 0.0);
    std::vector<double> dy(out_size, 0.0);
    std::vector<double> dz(out_size, 0.0);

    ModuleBase::YlmReal::grad_sph_harm(nylm, ngy, gk.data(), dx.data(), 0);
    ModuleBase::YlmReal::grad_sph_harm(nylm, ngy, gk.data(), dy.data(), 1);
    ModuleBase::YlmReal::grad_sph_harm(nylm, ngy, gk.data(), dz.data(), 2);

    // At (0, 0, s * r) with s = +/- 1, only m = 1 derivatives are nonzero:
    //   d_x Y_{l,+1} = d_y Y_{l,-1} = -(s^(l-1) / r) * sqrt((2l + 1) * l * (l + 1) / (8 * pi))
    for (int ig = 0; ig < ngy; ++ig)
    {
        const std::size_t col = static_cast<std::size_t>(ig);
        const double gz = gk[col * 3 + 2];
        const double r = std::abs(gz);
        const double s = (gz >= 0.0) ? 1.0 : -1.0;

        for (int l = 0; l <= lmax; ++l)
        {
            const std::size_t base_lm = static_cast<std::size_t>(l * l);
            const std::size_t idx_m0 = base_lm * stride + col;
            EXPECT_NEAR(dx[idx_m0], 0.0, tol);
            EXPECT_NEAR(dy[idx_m0], 0.0, tol);
            EXPECT_NEAR(dz[idx_m0], 0.0, tol);

            if (l == 0)
            {
                continue;
            }

            const double sign_pow = ((l - 1) % 2 == 0) ? 1.0 : s;
            const double num = static_cast<double>((2 * l + 1) * l * (l + 1));
            const double rad = num / (8.0 * ModuleBase::PI);
            const double expected_m1 = -(sign_pow / r) * std::sqrt(rad);

            const std::size_t idx_cos1 = (base_lm + 1) * stride + col;
            const std::size_t idx_sin1 = (base_lm + 2) * stride + col;
            EXPECT_NEAR(dx[idx_cos1], expected_m1, tol);
            EXPECT_NEAR(dy[idx_cos1], 0.0, tol);
            EXPECT_NEAR(dz[idx_cos1], 0.0, tol);
            EXPECT_NEAR(dx[idx_sin1], 0.0, tol);
            EXPECT_NEAR(dy[idx_sin1], expected_m1, tol);
            EXPECT_NEAR(dz[idx_sin1], 0.0, tol);

            for (int m = 2; m <= l; ++m)
            {
                const std::size_t lm_cos = base_lm + static_cast<std::size_t>(2 * m - 1);
                const std::size_t idx_cos = lm_cos * stride + col;
                const std::size_t idx_sin = (lm_cos + 1) * stride + col;
                EXPECT_NEAR(dx[idx_cos], 0.0, tol);
                EXPECT_NEAR(dy[idx_cos], 0.0, tol);
                EXPECT_NEAR(dz[idx_cos], 0.0, tol);
                EXPECT_NEAR(dx[idx_sin], 0.0, tol);
                EXPECT_NEAR(dy[idx_sin], 0.0, tol);
                EXPECT_NEAR(dz[idx_sin], 0.0, tol);
            }
        }
    }
}

namespace
{
template <typename Real>
void check_grid_range()
{
    hamilt::ProjectorRange<Real> grid;
    grid.include(Real(0.25), Real(0.5), Real(0.75));
    grid.include(Real(0), Real(0), Real(0));
    EXPECT_FALSE(grid.extended(6, Real(1), Real(0)));
    grid.include(std::ldexp(Real(1), -80), Real(0), Real(1));
    EXPECT_TRUE(grid.extended(6, Real(1), Real(0)));

    hamilt::ProjectorRange<Real> moving;
    moving.include(Real(0.25), Real(0.5), Real(0.75));
    const Real speed = std::nextafter(Real(0.5), Real(0));
    moving.velocity(speed);
    EXPECT_TRUE(moving.extended(6, Real(2), speed));

    hamilt::ProjectorRange<Real> high;
    high.include(Real(0.5), Real(0.5), Real(0.5));
    EXPECT_FALSE(high.extended(12, Real(1), Real(0)));
    EXPECT_TRUE(high.extended(65, Real(1), Real(0)));
}
} // namespace

TEST(NonlocalAngularGradientTest, ProjectorRange)
{
    check_grid_range<float>();
    check_grid_range<double>();
}

TEST(NonlocalAngularGradientTest, LowDegreeProjectorRange)
{
    for (float radius : {1.0f, 0.01f})
    {
        hamilt::ProjectorRange<float> grid;
        grid.include(0.0f, 0.0f, 0.0f);
        for (int k = 0; k < 4096; ++k)
        {
            const double t = 0.025 * k;
            grid.include(radius * 0.6 * std::cos(t), radius * 0.6 * std::sin(t), radius * 0.8);
            if (k == 255 || k == 4095)
            {
                for (int l = 1; l <= 6; ++l)
                {
                    EXPECT_FALSE(grid.extended(l, 1.0f, 0.0f)) << "l=" << l << " radius=" << radius << " k=" << k;
                }
            }
        }
        EXPECT_TRUE(grid.extended(7, 1.0f, 0.0f));
    }

    // At z=1/2 the bound on the direction cosine dominates. At z=1/256 the solid bound dominates.
    for (float z : {0.5f, 1.0f / 256})
    {
        const float lower = std::ldexp(1.0f, z == 0.5f ? -14 : -20);
        const float above = lower * (1.0f + 64 * std::numeric_limits<float>::epsilon());
        hamilt::ProjectorRange<float> grid;
        grid.include(above, 0.0f, z);
        EXPECT_FALSE(grid.extended(6, 1.0f, 0.0f));
        grid.include(std::nextafter(lower, 0.0f), 0.0f, z);
        EXPECT_TRUE(grid.extended(6, 1.0f, 0.0f));
    }
}

TEST(NonlocalAngularGradientTest, ProjectorAcrossOriginExpansion)
{
    // For l=2, f(r)=r^2 makes the complete projector a quadratic polynomial.
    double radial[16] = {};
    double first[16] = {};
    double second[16] = {};
    const double moments[6] = {1.0, 0.0, 0.0, 0.0, 0.0, 1.0};
    for (int i = 0; i < 16; ++i)
    {
        radial[i] = 0.01 * i * i;
        first[i] = 0.2 * i;
        second[i] = 2.0;
    }
    const double c = -std::sqrt(15.0 / ModuleBase::FOUR_PI);
    for (double r : {0.0, 1e-12, 0.049, 0.05, 0.051, 0.8})
    {
        const double q[3] = {0.6 * r, 0.0, 0.8 * r};
        double out[10] = {};
        double extended[10] = {};
        hamilt::radial_product<double, 2, false>(2, 5, q, 0.1, radial, first, second, moments, out);
        hamilt::radial_product<double, 2, true>(2, 5, q, 0.1, radial, first, second, moments, extended);
        const double expected[10] = {c * q[0] * q[2], c * q[2], 0.0, c * q[0], 0.0, 0.0, c, 0.0, 0.0, 0.0};
        for (int d = 0; d < 10; ++d)
        {
            EXPECT_NEAR(out[d], expected[d], 2e-13);
            EXPECT_NEAR(extended[d], expected[d], 2e-13);
        }
    }
}

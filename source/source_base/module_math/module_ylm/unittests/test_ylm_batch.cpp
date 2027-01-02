#include "source_base/constants.h"
#include "source_base/module_device/types.h"
#include "source_base/module_math/module_ylm/ylm.h"
#include "source_base/module_math/module_ylm/ylm_batch.h"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <gtest/gtest.h>
#include <vector>

namespace
{

double eval_legendre_pn(const int l, const double x)
{
    if (l == 0)
    {
        return 1.0;
    }
    double p_prev = 1.0;
    double p_cur = x;
    for (int k = 2; k <= l; ++k)
    {
        const double k_d = static_cast<double>(k);
        const double p_next = ((2.0 * k_d - 1.0) * x * p_cur - (k_d - 1.0) * p_prev) / k_d;
        p_prev = p_cur;
        p_cur = p_next;
    }
    return p_cur;
}

} // namespace

TEST(MathYlmRealTest, BatchLayout)
{
    const int lmax = 12;
    const int nylm = (lmax + 1) * (lmax + 1);
    const std::vector<ModuleBase::Vector3<double>> vecs = {
        ModuleBase::Vector3<double>(1.2, -0.7, 2.1),
        ModuleBase::Vector3<double>(0.0, 0.0, 3.5),
        ModuleBase::Vector3<double>(0.0, 0.0, -2.0),
        ModuleBase::Vector3<double>(1.0e-8, -2.0e-8, 1.0),
        ModuleBase::Vector3<double>(0.0, -1.8, 0.0),
        ModuleBase::Vector3<double>(-2.3, 0.4, -1.1),
    };
    const int ng = static_cast<int>(vecs.size());

    ModuleBase::matrix ylm_mat(nylm, ng);
    ModuleBase::YlmReal::Ylm_Real(nylm, ng, vecs.data(), ylm_mat);

    std::vector<double> packed_d(static_cast<std::size_t>(ng * 3), 0.0);
    std::vector<float> packed_f(static_cast<std::size_t>(ng * 3), 0.0f);
    for (int ig = 0; ig < ng; ++ig)
    {
        const std::size_t base = static_cast<std::size_t>(ig) * 3;
        packed_d[base] = vecs[ig].x;
        packed_d[base + 1] = vecs[ig].y;
        packed_d[base + 2] = vecs[ig].z;
        packed_f[base] = static_cast<float>(vecs[ig].x);
        packed_f[base + 1] = static_cast<float>(vecs[ig].y);
        packed_f[base + 2] = static_cast<float>(vecs[ig].z);
    }

    base_device::DEVICE_CPU *cpu = {};
    std::vector<double> ylm_ptr_d(static_cast<std::size_t>(nylm * ng), 0.0);
    std::vector<float> ylm_ptr_f(static_cast<std::size_t>(nylm * ng), 0.0f);
    ModuleBase::YlmReal::Ylm_Real(cpu, nylm, ng, packed_d.data(), ylm_ptr_d.data());
    ModuleBase::YlmReal::Ylm_Real(cpu, nylm, ng, packed_f.data(), ylm_ptr_f.data());

    for (int lm = 0; lm < nylm; ++lm)
    {
        for (int ig = 0; ig < ng; ++ig)
        {
            const std::size_t flat_idx = static_cast<std::size_t>(lm * ng + ig);
            const double mat_val = ylm_mat(lm, ig);
            const double ptr_d_val = ylm_ptr_d[flat_idx];
            const double float_val = static_cast<double>(ylm_ptr_f[flat_idx]);
            EXPECT_DOUBLE_EQ(mat_val, ptr_d_val);
            EXPECT_NEAR(float_val, mat_val, 2.0e-5);
        }
    }
}

TEST(MathYlmRealTest, MatrixOverloadHonorsLargerRowStrideAndPreservesPadding)
{
    const int lmax = 4;
    const int nylm = (lmax + 1) * (lmax + 1);
    const std::vector<ModuleBase::Vector3<double>> vecs = {
        ModuleBase::Vector3<double>(1.1, -0.8, 1.9),
        ModuleBase::Vector3<double>(-0.5, 2.2, -0.7),
        ModuleBase::Vector3<double>(1.0e-8, -2.0e-8, 1.0),
    };
    const int ng = static_cast<int>(vecs.size());
    const int padded_rows = nylm + 2;
    const int padded_cols = ng + 4;
    const double sentinel = -99.5;

    ModuleBase::matrix ylm_exact(nylm, ng);
    ModuleBase::matrix ylm_padded(padded_rows, padded_cols);
    for (int r = 0; r < padded_rows; ++r)
    {
        for (int c = 0; c < padded_cols; ++c)
        {
            ylm_padded(r, c) = sentinel;
        }
    }

    ModuleBase::YlmReal::Ylm_Real(nylm, ng, vecs.data(), ylm_exact);
    ModuleBase::YlmReal::Ylm_Real(nylm, ng, vecs.data(), ylm_padded);

    for (int r = 0; r < padded_rows; ++r)
    {
        for (int c = 0; c < padded_cols; ++c)
        {
            const double actual = ylm_padded(r, c);
            if (r < nylm && c < ng)
            {
                const double expected = ylm_exact(r, c);
                EXPECT_DOUBLE_EQ(actual, expected);
            }
            else
            {
                EXPECT_DOUBLE_EQ(actual, sentinel);
            }
        }
    }
}

TEST(MathYlmRealTest, AdditionTheoremHoldsUpToL15)
{
    const int lmax = 15;
    const int nylm = (lmax + 1) * (lmax + 1);
    const std::vector<ModuleBase::Vector3<double>> vecs = {
        ModuleBase::Vector3<double>(0.6, -1.3, 2.2),
        ModuleBase::Vector3<double>(-1.7, 0.9, -0.5),
        ModuleBase::Vector3<double>(0.0, 0.0, 1.0),
        ModuleBase::Vector3<double>(1.0e-7, 2.0e-7, -1.0),
    };
    const int ng = static_cast<int>(vecs.size());
    ModuleBase::matrix ylm(nylm, ng);
    ModuleBase::YlmReal::Ylm_Real(nylm, ng, vecs.data(), ylm);

    // Spherical-harmonic addition theorem:
    //   sum_{m=-l}^{l} Y_{lm}(u) Y_{lm}(v) == ((2l + 1) / (4 * pi)) * P_l(u . v)
    for (int i = 0; i < ng; ++i)
    {
        const double ri = vecs[i].norm();
        for (int j = i; j < ng; ++j)
        {
            const double rj = vecs[j].norm();
            const double cos_gamma = (vecs[i] * vecs[j]) / (ri * rj);
            for (int l = 0; l <= lmax; ++l)
            {
                double sum_m = 0.0;
                for (int lm = l * l; lm < (l + 1) * (l + 1); ++lm)
                {
                    sum_m += ylm(lm, i) * ylm(lm, j);
                }
                const double pl = eval_legendre_pn(l, cos_gamma);
                const double expected = (static_cast<double>(2 * l + 1) / ModuleBase::FOUR_PI) * pl;
                EXPECT_NEAR(sum_m, expected, 1.0e-13);
            }
        }
    }
}

TEST(MathYlmRealTest, ZeroVectorLmaxZeroAndEmptyInputsAreHandledSafely)
{
    base_device::DEVICE_CPU *cpu = {};
    const std::vector<ModuleBase::Vector3<double>> special_vecs = {
        ModuleBase::Vector3<double>(0.0, 0.0, 0.0),
        ModuleBase::Vector3<double>(0.0, 2.5, 0.0),
        ModuleBase::Vector3<double>(0.0, -1.0e-12, 0.0),
        ModuleBase::Vector3<double>(0.0, -2.5, 0.0),
    };
    const int nylm = 9;
    ModuleBase::matrix ylm(nylm, 4);
    ModuleBase::YlmReal::Ylm_Real(nylm, 4, special_vecs.data(), ylm);

    const double c1_rad = 3.0 / ModuleBase::FOUR_PI;
    const double expected_y1_neg1_pos_y = -std::sqrt(c1_rad);
    const double expected_y1_neg1_neg_y = std::sqrt(c1_rad);
    const double y00_col0 = ylm(0, 0);
    const double y1m1_col0 = ylm(3, 0);
    const double y1m1_col2 = ylm(3, 2);
    EXPECT_DOUBLE_EQ(y00_col0, ModuleBase::SQRT_INVERSE_FOUR_PI);
    EXPECT_DOUBLE_EQ(y1m1_col0, expected_y1_neg1_pos_y);
    EXPECT_DOUBLE_EQ(y1m1_col2, expected_y1_neg1_neg_y);

    // Only the origin uses +y. Every nonzero vector keeps its direction.
    for (int lm = 0; lm < nylm; ++lm)
    {
        const double v0 = ylm(lm, 0);
        const double v1 = ylm(lm, 1);
        const double v2 = ylm(lm, 2);
        const double v3 = ylm(lm, 3);
        EXPECT_DOUBLE_EQ(v0, v1);
        EXPECT_DOUBLE_EQ(v2, v3);
    }

    const ModuleBase::Vector3<double> *null_vec3 = nullptr;
    ModuleBase::matrix ylm_l0(1, 3);
    ModuleBase::YlmReal::Ylm_Real(1, 2, null_vec3, ylm_l0);
    const double l0_col0 = ylm_l0(0, 0);
    const double l0_col1 = ylm_l0(0, 1);
    const double l0_col2 = ylm_l0(0, 2);
    EXPECT_DOUBLE_EQ(l0_col0, ModuleBase::SQRT_INVERSE_FOUR_PI);
    EXPECT_DOUBLE_EQ(l0_col1, ModuleBase::SQRT_INVERSE_FOUR_PI);
    EXPECT_DOUBLE_EQ(l0_col2, 0.0);

    const std::vector<double> g_single = {3.0, -4.0, 5.0};
    double y00 = 0.0;
    ModuleBase::YlmReal::Ylm_Real(cpu, 1, 1, g_single.data(), &y00);
    EXPECT_DOUBLE_EQ(y00, ModuleBase::SQRT_INVERSE_FOUR_PI);

    const double *null_g = nullptr;
    double sentinel = -7.5;
    ModuleBase::YlmReal::Ylm_Real(cpu, 9, 0, null_g, &sentinel);
    EXPECT_DOUBLE_EQ(sentinel, -7.5);
}

TEST(MathYlmRealTest, TinyNonzeroVectors)
{
    const double scales[] = {1.1e-9, 1e-9, 0.9e-9, 1.1e-10, 1e-10, 0.9e-10, 1e-40};
    const double c = std::sqrt(3.0 / ModuleBase::FOUR_PI);
    for (double r : scales)
    {
        const double q[3] = {r, 0.0, 0.0};
        double values[4] = {};
        double grad[12] = {};
        base_device::DEVICE_CPU *cpu = nullptr;
        ModuleBase::YlmReal::Ylm_Real(cpu, 4, 1, q, values);
        ModuleBase::YlmReal::grad_sph_harm(4, 1, q, grad, 3);
        EXPECT_NEAR(values[2], -c, 1e-15);
        EXPECT_NEAR(grad[7] * r, -c, 1e-15);
        EXPECT_NEAR(grad[9] * r, c, 1e-15);
    }
}

TEST(MathYlmRealTest, ExtremeMagnitudeDirections)
{
    const double q[9] = {1.0, -2.0, 3.0, 1e-250, -2e-250, 3e-250, 1e250, -2e250, 3e250};
    double values[3 * 400] = {};
    base_device::DEVICE_CPU *cpu = nullptr;
    ModuleBase::YlmReal::Ylm_Real(cpu, 400, 3, q, values);
    for (int lm = 0; lm < 400; ++lm)
    {
        EXPECT_NEAR(values[3 * lm], values[3 * lm + 1], 2e-13);
        EXPECT_NEAR(values[3 * lm], values[3 * lm + 2], 2e-13);
    }
}

TEST(MathYlmRealDeathTest, InvalidInputs)
{
    double q[3] = {1.0, 0.0, 0.0};
    double values[12] = {};
    base_device::DEVICE_CPU *cpu = nullptr;
    const double *no_input = nullptr;
    double *no_output = nullptr;
    EXPECT_EXIT(ModuleBase::YlmReal::Ylm_Real(cpu, -1, 1, q, values), ::testing::ExitedWithCode(1), "");
    EXPECT_EXIT(ModuleBase::YlmReal::Ylm_Real(cpu, 4, -1, q, values), ::testing::ExitedWithCode(1), "");
    EXPECT_EXIT(ModuleBase::YlmReal::Ylm_Real(cpu, 4, 1, no_input, values), ::testing::ExitedWithCode(1), "");
    EXPECT_EXIT(ModuleBase::YlmReal::grad_sph_harm(4, 1, q, no_output, 0), ::testing::ExitedWithCode(1), "");
    EXPECT_EXIT(ModuleBase::YlmReal::grad_sph_harm(4, 1, q, values, 4), ::testing::ExitedWithCode(1), "");
    EXPECT_EXIT(ModuleBase::YlmReal::Ylm_Real(cpu, 3, 1, q, values), ::testing::ExitedWithCode(1), "");
    EXPECT_EXIT(ModuleBase::YlmReal::grad_sph_harm(3, 1, q, values, 0), ::testing::ExitedWithCode(1), "");
}

TEST(MathYlmRealTest, EmptyAndConstantBatches)
{
    base_device::DEVICE_CPU *cpu = nullptr;
    const double *q = nullptr;
    double out[3] = {-1, -1, -1};
    ModuleBase::YlmReal::Ylm_Real(cpu, 0, 1, q, out);
    ModuleBase::YlmReal::grad_sph_harm(4, 0, q, out, 3);
    EXPECT_EQ(out[0], -1);
    ModuleBase::YlmReal::Ylm_Real(cpu, 1, 1, q, out);
    EXPECT_DOUBLE_EQ(out[0], ModuleBase::SQRT_INVERSE_FOUR_PI);
    ModuleBase::YlmReal::grad_sph_harm(1, 1, q, out, 3);
    for (double x : out)
    {
        EXPECT_EQ(x, 0);
    }
}

TEST(MathYlmRealTest, ExtremeBatchGradient)
{
    const long double c = std::sqrt(3.0L / (4 * std::acos(-1.0L)));
    const double q[] = {4e-309, 0, 0, 1.5e308, 1.5e308, 0};
    double g[24] = {};
    for (int axis : {2, 3})
    {
        ModuleBase::YlmReal::grad_sph_harm(4, 2, q, g, axis);
        const int z = axis == 3 ? 16 : 0;
        EXPECT_EQ(g[z], 0.0);
        EXPECT_EQ(g[z + 1], 0.0);
        EXPECT_DOUBLE_EQ(g[z + 2], static_cast<double>(c / q[0]));
        EXPECT_DOUBLE_EQ(g[z + 3], static_cast<double>(c / std::sqrt(2.0L) / q[3]));
    }
}

TEST(MathYlmRealTest, MixedMagnitudeBatch)
{
    // Include both ends of a block and the scalar tail.
    const double points[][3] = {{4e-309, 0, 0}, {0, 0, 0}, {0.25, -0.75, 0.5}, {1.5e308, 1.5e308, 0}, {0, -1e-200, 0}};
    const double c = std::sqrt(3.0 / ModuleBase::FOUR_PI);
    for (int l : {1, 6, 7, 19})
    {
        const int count = (l + 1) * (l + 1);
        for (int n : {1, 15, 16, 17, 32, 33})
        {
            const int pitch = count * n;
            std::vector<double> q(3 * n), all(3 * pitch), one(pitch);
            for (int i = 0; i < n; ++i)
            {
                std::copy_n(points[i % 5], 3, q.data() + 3 * i);
            }
            ModuleBase::YlmReal::grad_sph_harm(count, n, q.data(), all.data(), 3);
            for (int d = 0; d < 3; ++d)
            {
                ModuleBase::YlmReal::grad_sph_harm(count, n, q.data(), one.data(), d);
                for (int i = 0; i < n; ++i)
                {
                    const double *p = q.data() + 3 * i;
                    const double scale = std::max({std::abs(p[0]), std::abs(p[1]), std::abs(p[2])});
                    EXPECT_EQ(one[i], 0.0);
                    if (scale == 0)
                    {
                        for (int lm = 0; lm < count; ++lm)
                        {
                            EXPECT_EQ(one[lm * n + i], 0.0);
                            EXPECT_EQ(all[d * pitch + lm * n + i], 0.0);
                        }
                        continue;
                    }
                    const double x = p[0] / scale, y = p[1] / scale, z = p[2] / scale;
                    const double r = std::sqrt(x * x + y * y + z * z);
                    const double ref = c * ((d == 2 ? 1.0 : 0.0) - z * (p[d] / scale) / (r * r)) / r;
                    EXPECT_NEAR(one[n + i] * scale, ref, 1e-15);
                    EXPECT_NEAR(all[d * pitch + n + i] * scale, ref, 1e-15);
                }
            }
        }
    }
}

TEST(MathYlmRealTest, BlockBoundaries)
{
    base_device::DEVICE_CPU *cpu = nullptr;
    for (int l : {0, 1, 3, 4, 5, 6, 7, 19})
    {
        const int count = (l + 1) * (l + 1);
        for (int n : {1, 15, 16, 17, 31, 32, 33, 256})
        {
            const int block = count * n;
            std::vector<double> q(3 * n);
            for (int i = 0; i < n; ++i)
            {
                q[3 * i] = 0.1 + 0.01 * i;
                q[3 * i + 1] = std::sin(i);
                q[3 * i + 2] = -0.7;
            }
            std::vector<double> v(block);
            std::vector<double> g(3 * block);
            std::vector<double> single(block);
            std::vector<double> ref(count);
            std::vector<double> dr(3 * count);
            ModuleBase::YlmReal::Ylm_Real(cpu, count, n, q.data(), v.data());
            const std::vector<float> qf(q.begin(), q.end());
            std::vector<float> vf(block);
            ModuleBase::YlmReal::Ylm_Real(cpu, count, n, qf.data(), vf.data());
            for (int i = 0; i < n; ++i)
            {
                ModuleBase::Ylm::grad_sph_harm(l, qf[3 * i], qf[3 * i + 1], qf[3 * i + 2], ref.data(), dr.data());
                for (int j = 0; j < count; ++j)
                {
                    EXPECT_FLOAT_EQ(vf[j * n + i], static_cast<float>(ref[j]));
                }
            }
            ModuleBase::YlmReal::grad_sph_harm(count, n, q.data(), g.data(), 3);
            for (int d = 0; d < 3; ++d)
            {
                ModuleBase::YlmReal::grad_sph_harm(count, n, q.data(), single.data(), d);
                for (int i = 0; i < n; ++i)
                {
                    ModuleBase::Ylm::grad_sph_harm(l, q[3 * i], q[3 * i + 1], q[3 * i + 2], ref.data(), dr.data());
                    for (int j = 0; j < count; ++j)
                    {
                        const int k = j * n + i;
                        EXPECT_NEAR(v[k], ref[j], 1e-13);
                        EXPECT_NEAR(g[d * block + k], dr[3 * j + d], 1e-12);
                        EXPECT_NEAR(single[k], dr[3 * j + d], 1e-12);
                    }
                }
            }
        }
    }
}

TEST(MathYlmRealTest, BatchGradientDirections)
{
    constexpr int n = 35;
    constexpr int count = 400;
    constexpr int block = n * count;
    double q[3 * n] = {};
    for (int i = 1; i < n; ++i)
    {
        q[3 * i] = i == 1 ? 1e-15 : 0.03 * i;
        q[3 * i + 1] = -2 * q[3 * i];
        q[3 * i + 2] = 0.35 * q[3 * i];
    }
    std::vector<double> all(3 * block);
    std::vector<double> single(block);
    ModuleBase::YlmReal::grad_sph_harm(count, n, q, all.data(), 3);
    for (int d = 0; d < 3; ++d)
    {
        ModuleBase::YlmReal::grad_sph_harm(count, n, q, single.data(), d);
        for (int i = 0; i < n; ++i)
        {
            double ref[count] = {};
            ModuleBase::YlmReal::grad_sph_harm(count, 1, q + 3 * i, ref, d);
            for (int lm = 0; lm < count; ++lm)
            {
                const int offset = lm * n + i;
                const double tol = 1e-12 * std::max(1.0, std::abs(ref[lm]));
                EXPECT_NEAR(single[offset], ref[lm], tol);
                EXPECT_NEAR(all[d * block + offset], ref[lm], tol);
            }
        }
    }
}

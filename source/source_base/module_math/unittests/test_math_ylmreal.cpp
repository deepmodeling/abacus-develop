#include "source_base/constants.h"
#include "source_base/module_math/math_ylmreal.h"
#include "source_base/module_device/types.h"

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

TEST(MathYlmRealTest, MatchesHerglotzSolidHarmonicsAndFloatOverloadUpToL12)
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
    ModuleBase::matrix ylm_herglotz(nylm, ng);
    ModuleBase::YlmReal::Ylm_Real(nylm, ng, vecs.data(), ylm_mat);
    ModuleBase::YlmReal::Ylm_Real2(nylm, ng, vecs.data(), ylm_herglotz);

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
            const double herglotz_val = ylm_herglotz(lm, ig);
            const double ptr_d_val = ylm_ptr_d[flat_idx];
            const double float_val = static_cast<double>(ylm_ptr_f[flat_idx]);
            EXPECT_DOUBLE_EQ(mat_val, ptr_d_val);
            EXPECT_NEAR(mat_val, herglotz_val, 1.0e-12);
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

    // Legacy contract: zero/sub-threshold vectors default to +-y according to gy sign.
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

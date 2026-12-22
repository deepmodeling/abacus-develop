#include "source_base/constants.h"
#include "source_base/math_ylmreal.h"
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
            EXPECT_DOUBLE_EQ(ylm_mat(lm, ig), ylm_ptr_d[flat_idx]);
            EXPECT_NEAR(ylm_mat(lm, ig), ylm_herglotz(lm, ig), 1.0e-12);
            const double float_val = static_cast<double>(ylm_ptr_f[flat_idx]);
            EXPECT_NEAR(float_val, ylm_mat(lm, ig), 2.0e-5);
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
    const std::vector<ModuleBase::Vector3<double>> zero_and_y = {
        ModuleBase::Vector3<double>(0.0, 0.0, 0.0),
        ModuleBase::Vector3<double>(0.0, 2.5, 0.0),
    };
    const int nylm = 9;
    ModuleBase::matrix ylm(nylm, 2);
    ModuleBase::YlmReal::Ylm_Real(nylm, 2, zero_and_y.data(), ylm);

    // Legacy contract: zero vector defaults to the +y direction (cost = 0, phi = +pi/2).
    for (int lm = 0; lm < nylm; ++lm)
    {
        EXPECT_DOUBLE_EQ(ylm(lm, 0), ylm(lm, 1));
    }

    const std::vector<double> g_single = {3.0, -4.0, 5.0};
    double y00 = 0.0;
    ModuleBase::YlmReal::Ylm_Real(cpu, 1, 1, g_single.data(), &y00);
    EXPECT_DOUBLE_EQ(y00, ModuleBase::SQRT_INVERSE_FOUR_PI);

    const double *null_g = nullptr;
    double sentinel = -7.5;
    ModuleBase::YlmReal::Ylm_Real(cpu, 9, 0, null_g, &sentinel);
    EXPECT_DOUBLE_EQ(sentinel, -7.5);
}

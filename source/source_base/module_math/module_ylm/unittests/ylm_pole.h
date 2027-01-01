#ifndef MODULE_BASE_YLM_POLE_H
#define MODULE_BASE_YLM_POLE_H

#include "source_base/module_math/module_ylm/unittests/ylm_reference.h"
#include "source_base/module_math/module_ylm/ylm_channel.h"

#include <cmath>
#include <gtest/gtest.h>
#include <limits>

namespace
{
namespace ylm_ref
{
// Each group holds the outputs of orders 0, 1 and 2, including their common entries.
constexpr int group_size = 1 + 4 + 10;
constexpr int pole_size = 3 * group_size;

#if defined(__CUDACC__) || defined(__HIPCC__)
__host__ __device__
#endif
    void pole_channels(
        int l,
        int lm,
        float x,
        float *out)
{
    namespace sh = ModuleBase::harmonics;
    const float q[3] = {x, 0, 1};
    const float r = sqrtf(1 + x * x);
    const float u[3] = {x / r, 0, 1 / r};
    float *projector = out + group_size;
    float *solid = projector + group_size;
    sh::channel<float, 0, true>(l, lm, q, out);
    sh::channel<float, 1, true>(l, lm, q, out + 1);
    sh::channel<float, 2, true>(l, lm, q, out + 5);
    sh::at_point<float, 0, true>(l, lm, u, r, projector);
    sh::at_point<float, 1, true>(l, lm, u, r, projector + 1);
    sh::at_point<float, 2, true>(l, lm, u, r, projector + 5);
    sh::channel<float, 0, false>(l, lm, q, solid);
    sh::channel<float, 1, false>(l, lm, q, solid + 1);
    sh::channel<float, 2, false>(l, lm, q, solid + 5);
}

void check_pole_channels(void (*evaluate)(int, int, float, float *))
{
    for (int l : {32, 48, 64, 65})
    {
        const float x = l == 32 ? 1.0f / 128 : 1.0f / 32;
        const double q[3] = {x, 0, 1};
        const int abs_m = l == 32 ? 23 : 31;
        for (int m : {abs_m, -abs_m})
        {
            const int lm = l * l + 2 * abs_m - (m > 0);
            float out[pole_size] = {};
            evaluate(l, lm, x, out);
            for (int k = 0; k < 3; ++k)
            {
                const bool angular = k < 2;
                long double ref[10] = {};
                reference(l, m, q, angular, ref);
                for (int i = 0; i < group_size; ++i)
                {
                    const int component = i == 0 ? 0 : i < 5 ? i - 1 : i - 5;
                    const double expected = static_cast<double>(ref[component]);
                    const double actual = out[group_size * k + i];
                    // Subnormal results can be only a few ulps away from zero.
                    const double rounding = 0.5 * std::numeric_limits<float>::denorm_min();
                    const double tol = expected == 0 ? 0 : 5e-5 * std::abs(expected) + rounding;
                    EXPECT_NEAR(actual, expected, tol) << "l=" << l << " m=" << m << " group=" << k << " i=" << i;
                }
            }
        }
    }
}
} // namespace ylm_ref
} // namespace
#endif

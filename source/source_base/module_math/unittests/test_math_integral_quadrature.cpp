#include "source_base/module_math/math_integral.h"
#include "gtest/gtest.h"

#include <vector>

namespace
{

TEST(LegacySimpson, ExactOnCubicPolynomialUniformAndRadialJacobian)
{
    // Composite Simpson's 1/3 rule is exact for degree-3 polynomials in index space.
    const int mesh = 11;
    const double dr = 0.25;
    std::vector<double> func(mesh, 0.0);
    std::vector<double> rab(mesh, 0.0);
    for (int i = 0; i < mesh; ++i)
    {
        const double t = static_cast<double>(i);
        const double x = t * dr;
        func[i] = 1.5 * x * x * x - 2.0 * x * x + 0.75 * x - 0.5;
        // r(t) = 0.2 * t + 0.05 * t^2  =>  rab(t) = dr/dt = 0.2 + 0.1 * t (linear in t)
        rab[i] = 0.2 + 0.1 * t;
    }

    const double end_x = static_cast<double>(mesh - 1) * dr;
    const double exact_uniform = 0.375 * end_x * end_x * end_x * end_x - (2.0 / 3.0) * end_x * end_x * end_x
                                 + 0.375 * end_x * end_x - 0.5 * end_x;

    double uniform_val = 0.0;
    ModuleBase::Integral::Simpson_Integral(mesh, func.data(), dr, uniform_val);
    EXPECT_NEAR(uniform_val, exact_uniform, 1.0e-13);

    // f(r(t)) = r(t) with r(t) = 0.2*t + 0.05*t^2 gives g(t) = r(t)*r'(t) of degree 3 in t.
    std::vector<double> radial_func(mesh, 0.0);
    for (int i = 0; i < mesh; ++i)
    {
        const double t = static_cast<double>(i);
        radial_func[i] = 0.2 * t + 0.05 * t * t;
    }
    const double r_end = radial_func[mesh - 1];
    const double exact_radial = 0.5 * r_end * r_end;

    double radial_val = 0.0;
    ModuleBase::Integral::Simpson_Integral(mesh, radial_func.data(), rab.data(), radial_val);
    EXPECT_NEAR(radial_val, exact_radial, 1.0e-13);
}

TEST(GaussLegendre, SymmetryAndExactCenterNodeForOddOrder)
{
    for (const int n : {1, 2, 3, 5, 11, 32, 65})
    {
        std::vector<double> x(n, 0.0);
        std::vector<double> w(n, 0.0);
        ModuleBase::Integral::Gauss_Legendre_grid_and_weight(n, x.data(), w.data());

        for (int i = 0; i < n / 2; ++i)
        {
            const double mirrored_x = -x[n - 1 - i];
            EXPECT_DOUBLE_EQ(x[i], mirrored_x);
            EXPECT_DOUBLE_EQ(w[i], w[n - 1 - i]);
            EXPECT_LT(x[i], x[i + 1]);
            EXPECT_GT(w[i], 0.0);
        }
        if (n % 2 == 1)
        {
            const int mid = n / 2;
            EXPECT_DOUBLE_EQ(x[mid], 0.0);
            EXPECT_GT(w[mid], 0.0);
        }
    }
}

} // namespace

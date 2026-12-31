#include "source_io/module_wannier/wannier_spinor.h"

#include "gtest/gtest.h"

#include <cmath>
#include <complex>
#include <limits>

namespace
{
using Axis = ModuleBase::Vector3<double>;
using Complex = std::complex<double>;

TEST(WannierSpinor, BothPolesKeepPositiveRealCoefficients)
{
    Complex up;
    Complex down;
    for (int sign : {-1, 1})
    {
        const Axis axis(0.0, 0.0, sign);
        ASSERT_TRUE(ModuleIO::make_wannier_spinor(axis, sign, up, down));
        EXPECT_EQ(up, Complex(1.0));
        EXPECT_EQ(down, Complex(0.0));
        const int opposite = -sign;
        ASSERT_TRUE(ModuleIO::make_wannier_spinor(axis, opposite, up, down));
        EXPECT_EQ(up, Complex(0.0));
        EXPECT_EQ(down, Complex(1.0));
    }
}

TEST(WannierSpinor, NormalizedOrthogonalPauliEigenstates)
{
    // Include rounded NNKP directions and nonzero transverse parts at z = +/-1.
    const Axis directions[] = {{1, 0, 0}, {0, 1, 0}, {0.36, 0.48, -0.8}, {-0.57735, 0.57735, 0.57735},
                               {1e-5, 0, -1}, {0, -1e-5, 1}};
    for (const Axis& q : directions)
    {
        Complex up[2];
        Complex down[2];
        const double length = q.norm();
        for (int i = 0; i < 2; ++i)
        {
            const int spin = i == 0 ? 1 : -1;
            ASSERT_TRUE(ModuleIO::make_wannier_spinor(q, spin, up[i], down[i]));
            const double a = std::norm(up[i]);
            const double b = std::norm(down[i]);
            const Complex xy = 2.0 * std::conj(up[i]) * down[i];
            EXPECT_NEAR(a + b, 1.0, 1e-14);
            EXPECT_NEAR(xy.real(), spin * q.x / length, 1e-14);
            EXPECT_NEAR(xy.imag(), spin * q.y / length, 1e-14);
            EXPECT_NEAR(a - b, spin * q.z / length, 1e-14);
        }
        const Complex overlap = std::conj(up[0]) * up[1] + std::conj(down[0]) * down[1];
        EXPECT_NEAR(std::abs(overlap), 0.0, 1e-14);
    }
}

TEST(WannierSpinor, IndependentOfFiniteAxisMagnitude)
{
    const double large = std::numeric_limits<double>::max();
    const double small = std::numeric_limits<double>::min();
    for (double scale : {small, 1.0, large})
    {
        const Axis axis(scale, -scale, 0.0);
        Complex up;
        Complex down;
        ASSERT_TRUE(ModuleIO::make_wannier_spinor(axis, 1, up, down));
        EXPECT_NEAR(std::abs(up - std::sqrt(0.5)), 0.0, 1e-14);
        EXPECT_NEAR(std::abs(down - Complex(0.5, -0.5)), 0.0, 1e-14);
    }
}

TEST(WannierSpinor, RejectsInvalidProjectors)
{
    Complex up;
    Complex down;
    const Axis zero;
    const Axis z(0.0, 0.0, 1.0);
    const double inf = std::numeric_limits<double>::infinity();
    const double nan = std::numeric_limits<double>::quiet_NaN();
    const Axis invalid_x(inf, 0.0, 1.0);
    const Axis invalid_z(1.0, 0.0, nan);
    EXPECT_FALSE(ModuleIO::make_wannier_spinor(z, 0, up, down));
    EXPECT_FALSE(ModuleIO::make_wannier_spinor(z, 2, up, down));
    EXPECT_FALSE(ModuleIO::make_wannier_spinor(zero, -1, up, down));
    EXPECT_FALSE(ModuleIO::make_wannier_spinor(invalid_x, 1, up, down));
    EXPECT_FALSE(ModuleIO::make_wannier_spinor(invalid_z, -1, up, down));
}
} // namespace

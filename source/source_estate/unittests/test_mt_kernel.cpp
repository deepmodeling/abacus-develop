#include "source_estate/module_pot/mt_kernel.h"
#include "source_base/constants.h"

#include <gtest/gtest.h>

#include <cmath>

namespace
{
using ModuleBase::Vector3;
using namespace elecstate;

TEST(MtKernel, SlabZeroAndNormalModes)
{
    unitcell::SlabCell slab;
    slab.length = 20.0;
    for (int axis = 0; axis < 3; ++axis)
    {
        slab.normal = Vector3<double>();
        slab.normal[axis] = 1.0;
        const Vector3<double> zero;
        const mt::SlabScreen origin = mt::slab_screen(zero, slab);
        EXPECT_DOUBLE_EQ(origin.value, -ModuleBase::PI * 400.0);
        EXPECT_DOUBLE_EQ(origin.strain_factor, 0.0);
        for (int n = 1; n < 6; ++n)
        {
            const Vector3<double> g = slab.normal * (ModuleBase::TWO_PI * n / slab.length);
            const mt::SlabScreen screen = mt::slab_screen(g, slab);
            const double periodic = 8.0 * ModuleBase::PI / g.norm2();
            const double expected = n % 2 == 0 ? 0.0 : 2.0 * periodic;
            EXPECT_NEAR(periodic + screen.value, expected, 1.e-11);
            EXPECT_DOUBLE_EQ(screen.strain_factor, 0.0);
        }
    }
}

TEST(MtKernel, ObliquePlaneKernelAndShear)
{
    unitcell::SlabCell slab;
    slab.length = 12.0;
    slab.normal.z = 1.0;
    const double gx = 0.43;
    const double gy = gx / std::sqrt(3.0);
    const double gz = ModuleBase::TWO_PI / slab.length;
    const Vector3<double> g(gx, gy, gz);
    const mt::SlabScreen screen = mt::slab_screen(g, slab);
    const double k = std::hypot(gx, gy);
    const double q = std::cos(6.0 * gz) * std::exp(-6.0 * k);
    const double periodic = 8.0 * ModuleBase::PI / g.norm2();
    const double full = periodic * (1.0 - q);
    EXPECT_NEAR(screen.value + periodic, full, 1.e-13);
    const double analytic = gx * gy * (2.0 * periodic / g.norm2() + screen.strain_factor);
    const double exact = periodic * gx * gy * (2.0 * (1.0 - q) / g.norm2() - 6.0 * q / k);
    EXPECT_NEAR(analytic, exact, 1.e-13);
}

TEST(MtKernel, RotatedNormalProjection)
{
    const double a = std::sqrt(0.5);
    const Vector3<double> normal(a, 0.0, a);
    ModuleBase::matrix stress(3, 3);
    stress(0, 0) = 4.0;
    stress(1, 1) = 2.0;
    mt::project_stress(normal, stress);
    EXPECT_NEAR(stress(0, 2), -1.0, 1.e-14);
    EXPECT_NEAR(stress(1, 1), 2.0, 1.e-14);
    EXPECT_NEAR(stress(0, 0) + stress(0, 2), 0.0, 1.e-14);
}

TEST(MtKernel, IonicSupportAcrossBoundaries)
{
    const Vector3<double> axis(1.0, 0.0, 0.0);
    std::vector<Vector3<double>> positions = {{0.3, 0, 0}, {9.8, 2, 1}};
    EXPECT_NEAR(mt::ionic_span(positions, axis, 10.0), 0.5, 1.e-14);
    positions.push_back({4.0, 0, 0});
    positions.push_back({7.0, 0, 0});
    EXPECT_GT(mt::ionic_span(positions, axis, 10.0), 5.0);
}
} // namespace

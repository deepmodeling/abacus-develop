#include "../ri_rs/atomic_grid.h"
#include <gtest/gtest.h>
#include <cmath>

namespace
{
using namespace rirs;

atomic::Shell gaussian(int l)
{
    atomic::Shell shell{l, .01, Row(801)};
    const double scale = 2./std::pow(std::acos(-1.), .25);
    for (size_t i = 0; i < shell.psi.size(); ++i)
    {
        const double r = shell.dr*i;
        shell.psi[i] = scale*std::pow(r, l)*std::exp(-.5*r*r);
    }
    return shell;
}

TEST(AtomicGrid, GaussianSelfRepulsion)
{
    const atomic::Basis basis{gaussian(0)};
    const atomic::Targets t = atomic::coulomb_targets(basis);
    ASSERT_EQ(1u, t.moments.size());
    const double self = t.moments.front()*t.moments.front();
    const double reference = std::sqrt(2./std::acos(-1.));
    EXPECT_NEAR(reference, self, 1.e-5);
}

TEST(AtomicGrid, StationaryGradient)
{
    const atomic::Basis basis{gaussian(0), gaussian(1)};
    const atomic::Targets t = atomic::coulomb_targets(basis);
    Points points{{.6, .1, -.7}, {-.5, .7, .3}, {.4, -.3, .8}};
    Points grad;
    Points scratch;
    atomic::fit_loss(basis, t, points, grad);
    const double h = 1.e-6;
    for (int axis = 0; axis < 3; ++axis)
    {
        points[1][axis] += h;
        const double plus = atomic::fit_loss(basis, t, points, scratch);
        points[1][axis] -= 2*h;
        const double minus = atomic::fit_loss(basis, t, points, scratch);
        points[1][axis] += h;
        const double fd = (plus-minus)/(2*h);
        EXPECT_NEAR(fd, grad[1][axis], 1.e-7);
    }
}

TEST(AtomicGrid, ReproducibleBeyondPairRank)
{
    atomic::Basis basis{gaussian(0), gaussian(1)};
    const Points a = atomic::generate(basis, 6);
    const Points b = atomic::generate(basis, 6);
    ASSERT_EQ(24u, a.size());
    ASSERT_EQ(a.size(), b.size());
    for (size_t i = 0; i < a.size(); ++i)
    {
        const double d = (a[i]-b[i]).norm();
        EXPECT_EQ(0., d);
    }
    basis[0].psi.pop_back();
    EXPECT_THROW(atomic::generate(basis, 6), std::invalid_argument);
}

TEST(AtomicGrid, SpreadTracksRadialInput)
{
    atomic::Basis basis{gaussian(0), gaussian(1)};
    const Points first = atomic::generate(basis, 3);
    for (size_t i = 0; i < basis[0].psi.size(); ++i)
    {
        const double r = basis[0].dr*i;
        basis[0].psi[i] *= std::exp(-.1*r*r);
    }
    const Points changed = atomic::generate(basis, 3);
    ASSERT_EQ(12u, first.size());
    ASSERT_EQ(first.size(), changed.size());
    double displacement = 0.;
    for (size_t i = 0; i < first.size(); ++i)
    {
        displacement += (first[i]-changed[i]).norm();
    }
    EXPECT_GT(displacement, 1.e-6);
}
} // namespace

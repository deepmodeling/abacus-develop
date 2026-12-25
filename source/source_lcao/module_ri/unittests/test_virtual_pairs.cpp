#include "../exx_lri_interface.h"
#include "../streaming/derivative.h"
#include "../streaming/virtual_pairs.h"
#include <gtest/gtest.h>

namespace
{
using namespace rirs;
using namespace rirs::bands;

TEST(VirtualPairs, FoldIndependentRows)
{
    const CellIndex period = {4, 1, 1};
    const Point origin;
    const Mesh mesh(period, origin);
    const std::vector<CellIndex> shifts = {{0, 0, 0}, {1, 0, 0}};
    const Row values = {2., 3., 4., 5.};
    const Block expected = {Scalar(2., 4.), Scalar(3., 5.)};
    const Block x = fold_samples(values, mesh, shifts, 1, 2);
    EXPECT_EQ(expected, x);
}

TEST(VirtualPairs, ComplexGammaPolarization)
{
    const CellIndex period = {1, 1, 1};
    const Point origin;
    const Mesh mesh(period, origin);
    Orbitals states;
    states.real = false;
    states.no = 1;
    states.nv = 1;
    states.m = 1;
    states.indices = {0};
    states.c = {{Scalar(1., 2.), Scalar(3., 1.)}};
    const std::vector<Pair> ov = states.pairs(mesh, 0, false);
    const Block g = integrals(states, ov, mesh, 0, 1, [](const Row& input, int n) {
        Block squares(n);
        for (int i = 0; i < n; ++i) squares[i] = input[i] * input[i];
        return squares;
    });
    ASSERT_EQ(1U, g.size());
    const Scalar expected(5., 5.);
    EXPECT_EQ(expected, g[0]);
}

TEST(VirtualPairs, MomentumConservationAndWeight)
{
    const CellIndex period = {3, 1, 1};
    const Point origin;
    const Mesh mesh(period, origin);
    Orbitals states;
    states.real = false;
    states.no = 1;
    states.nv = 1;
    states.m = 1;
    states.indices = {2, 0, 1};
    states.c = {{2., 3.}, {4., 5.}, {6., 7.}};
    const std::vector<Pair> ov = states.pairs(mesh, 1, false);
    ASSERT_EQ(3U, ov.size());
    EXPECT_EQ(2, ov.front().i.k);
    const Block g = integrals(states, ov, mesh, 1, 1, [&](const Row& input, int n) {
        Block projected(n);
        for (int l = 0; l < 3; ++l)
        {
            const int r = mesh.opposite(l);
            for (int j = 0; j < n; ++j)
            {
                const size_t offset = 2 * (r * n + j);
                const Scalar value(input[offset], input[offset + 1]);
                projected[j] += std::norm(value) * std::conj(mesh.phases[3 + l]);
            }
        }
        return projected;
    });
    const double expected[] = {18., 10., 28.};
    for (size_t j = 0; j < g.size(); ++j)
    {
        EXPECT_NEAR(expected[j], g[j].real(), 1.e-12);
        EXPECT_NEAR(0., g[j].imag(), 1.e-12);
    }
}
}

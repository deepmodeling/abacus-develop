#include "../ri_rs/frozen_density.h"
#include <gtest/gtest.h>
#include <map>

namespace
{
using namespace rirs;

TEST(FrozenDensity, ShiftedMeshAndInvalidInput)
{
    const std::string header = "nkstot now = 2\n K-POINTS DIRECT COORDINATES\n KPOINTS X Y Z WEIGHT\n";
    std::istringstream list(header + "1 .25 0 0 .5\n2 -.25 0 0 .5\n");
    const Mesh mesh = bands::ground_mesh(list);
    EXPECT_EQ(2, mesh.count);
    EXPECT_DOUBLE_EQ(.25, mesh.origin.x);
    std::istringstream truncated(header + "1 .25 0 0 .5\n2 -.25 0\n");
    EXPECT_THROW(bands::ground_mesh(truncated), std::invalid_argument);
    std::istringstream unequal(header + "1 .25 0 0 .4\n2 -.25 0 0 .6\n");
    EXPECT_THROW(bands::ground_mesh(unequal), std::invalid_argument);
}

TEST(FrozenDensity, RepeatedTranslationsOnShiftedMesh)
{
    struct Entry
    {
        double value;
        double operator()(int, int) const { return value; }
    };
    std::map<int, std::map<std::pair<int, CellIndex>, Entry>> spin;
    spin[0][{1, {0,0,0}}] = {2.};
    spin[0][{1, {1,0,0}}] = {3.};
    spin[0][{1, {-1,0,0}}] = {-3.};
    const std::vector<int> ao{0,1,2};
    const Point k(.25, 0., 0.);
    const CellIndex period{2,1,1};
    const Mesh mesh(period, k);
    const Matrix d = bands::density_at(spin, ao, mesh, k);
    EXPECT_EQ(Complex(2.,3.), d[2]);
}

TEST(FrozenDensity, FractionalOccupation)
{
    const Matrix d{.25, Complex(0.,.25), Complex(0.,-.25), .25};
    constexpr double entry_error = 1.e-10;
    const Matrix c = bands::occupied_factor(d, 2, entry_error);
    ASSERT_EQ(2u, c.size());
    for (int j = 0; j < 2; ++j)
        for (int i = 0; i < 2; ++i)
        {
            const double error = std::abs(c[i]*std::conj(c[j]) - d[2*j+i]);
            EXPECT_LT(error, 1.e-14);
        }
    const Matrix indefinite{1., 0., 0., -.1};
    EXPECT_THROW(bands::occupied_factor(indefinite, 2, entry_error), std::invalid_argument);
    const Matrix rounded{1., 0., 0., -1.5e-10};
    EXPECT_EQ(2u, bands::occupied_factor(rounded, 2, entry_error).size());
}
} // namespace

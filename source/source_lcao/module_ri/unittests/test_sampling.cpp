#include "../ri_rs/sampling.h"
#include "source_base/matrix.h"
#include <gtest/gtest.h>
#include <cstddef>
#include <vector>
#include <stdexcept>

namespace
{
using namespace rirs;

Points select_grid(Point p)
{
    const Points images{p, p + Point(2, 0, 0), p + Point(3, 0, 0)};
    const Points grid = candidates(p, 27, 10, 3, 6, 4);
    EXPECT_GE(grid.size(), 810u);
    EXPECT_EQ(grid.size() % 86, 0u);
    const Points selected = select(images, nullptr, 0, grid, 270, [](Point, const std::vector<size_t>& cluster) {
        EXPECT_EQ(cluster.size(), 2u);
        return Row{1};
    });
    EXPECT_EQ(selected.size(), 270u);
    for (const Point& q : selected) EXPECT_LE(q.x, p.x + 1. + 1.e-12);
    return grid;
}

TEST(Sampling, OwnedCandidatesTranslateWithCenter)
{
    const Point origin;
    const Point shift(3, 1, -1);
    const Points x = select_grid(origin);
    const Points y = select_grid(shift);
    ASSERT_EQ(x.size(), y.size());
    for (size_t i = 0; i < x.size(); ++i) EXPECT_LT((x[i] + shift - y[i]).norm(), 1.e-12);
}

TEST(Sampling, VoronoiTieBelongsToFirstCenter)
{
    const Points images{{0, 0, 0}, {2, 0, 0}};
    const Point midpoint(1, 0, 0);
    const ImageCells cells(images, 1.);
    EXPECT_TRUE(owns_point(images, &cells, 0, midpoint));
    EXPECT_FALSE(owns_point(images, &cells, 1, midpoint));
}

TEST(Sampling, BinnedOwnershipMatchesOrderedScanForEveryCandidate)
{
    Points sites;
    for (int i = -5; i <= 5; ++i)
        for (int j = -4; j <= 4; ++j)
            sites.emplace_back(2.6 * i, .3 * i + 2.9 * j, .2 * j);
    const size_t center = sites.size() / 2;
    const ImageCells cells(sites, 4.);
    Points pool = candidates(sites[center], 13, 6, 2, 4, 7.);
    pool.emplace_back(-1.3 + 1.e-14, -.15, 0.);
    for (const Point& p : pool)
    {
        const double d = (p - sites[center]).norm2();
        bool expected = true;
        for (size_t i = 0; i < sites.size(); ++i)
        {
            const double delta = (p - sites[i]).norm2() - d;
            if (delta < -1.e-12 || (std::abs(delta) <= 1.e-12 && i < center)) expected = false;
        }
        EXPECT_EQ(expected, owns_point(sites, &cells, center, p));
    }
    const std::function<Row(Point, const std::vector<size_t>&)> eval = [&](Point p, const std::vector<size_t>& cluster) {
        Row orbitals;
        for (size_t i : cluster)
        {
            const double r2 = (sites[i] - p).norm2();
            orbitals.push_back(std::exp(-r2));
        }
        return orbitals;
    };
    const Points ordered = select(sites, nullptr, center, pool, 78, eval);
    const Points binned = select(sites, &cells, center, pool, 78, eval);
    ASSERT_EQ(ordered.size(), 78u);
    ASSERT_EQ(binned.size(), ordered.size());
    for (size_t i = 0; i < ordered.size(); ++i)
        EXPECT_EQ((ordered[i] - binned[i]).norm2(), 0.);
}

TEST(Sampling, InsufficientOwnedPoolRequestsRefinementBeforeEvaluatingOrbitals)
{
    const Points centers{{0, 0, 0}, {2, 0, 0}};
    const Points pool{{.1, 0, 0}, {1.5, 0, 0}};
    int calls = 0;
    const Points selected = select(centers, nullptr, 0, pool, 2, [&](Point, const std::vector<size_t>&) {
        ++calls;
        return Row{1};
    });
    EXPECT_TRUE(selected.empty());
    EXPECT_EQ(calls, 0);
}

TEST(ImageCells, ReturnsOnlyImagesInsideRadius)
{
    const Points sites = {{0., 0., 0.}, {1.9, 0., 0.}, {2.1, 0., 0.}, {0., 2.1, 0.}};
    const ImageCells cells(sites, 1.);
    const std::vector<size_t> nearby = cells.within(sites, {0., 0., 0.}, 2.);
    ASSERT_EQ(nearby.size(), 2u);
    EXPECT_EQ(nearby[0], 0u);
    EXPECT_EQ(nearby[1], 1u);
}

TEST(ImageCells, PreservesStableOrderOnBinBoundaries)
{
    const Points sites = {{1., 1., 1.}, {0., 1., 1.}, {1., 0., 1.}, {1., 1., 0.}};
    const ImageCells cells(sites, 1.);
    const std::vector<size_t> nearby = cells.within(sites, {1., 1., 1.}, 2.);
    ASSERT_EQ(nearby.size(), 4u);
    for (size_t i = 0; i < nearby.size(); ++i) EXPECT_EQ(nearby[i], i);
}

TEST(ImageCells, MatchesBruteForceForTranslatedSkewLattice)
{
    Points sites;
    for (int x = -2; x <= 2; ++x)
        for (int y = -2; y <= 2; ++y)
            for (int z = -2; z <= 2; ++z)
            {
                const double a = 3. * x + .2 * y;
                const double b = 3. * y + .4 * z;
                const double c = 3. * z;
                const Point site(a, b, c);
                sites.push_back(site);
            }
    const ImageCells cells(sites, 1.4);
    for (const Point& point : sites)
    {
        std::vector<size_t> expected;
        for (size_t i = 0; i < sites.size(); ++i)
            if ((sites[i] - point).norm() <= 3.1) expected.push_back(i);
        const std::vector<size_t> selected = cells.within(sites, point, 3.1);
        EXPECT_EQ(expected, selected);
    }
}

TEST(Sample, SelfImageHasStrainButNoNetForce)
{
    const Point separation(2., 3., 0.);
    const Point grad(1., -2., 4.);
    Row response(12);
    add_image_force(response, 1, 0, 0, separation, grad);
    for (int i = 0; i < 3; ++i)
    {
        EXPECT_EQ(response[i], 0.);
        for (int j = 0; j < 3; ++j)
            EXPECT_EQ(response[3 + 3*i + j], grad[i] * separation[j]);
    }
}

TEST(Sampling, ExchangeStressMirrorsScaledUpperTriangle)
{
    struct Exchange
    {
        ModuleBase::matrix stress_exx;
    } ex;
    double raw[9] = {4., -8., 12., 40., 16., -20., 44., 48., 24.};
    const double inverse_volume = 0.25;
    exchange_stress(ex, raw, inverse_volume, 0);

    const double expected[3][3] = {{1., -2., 3.}, {-2., 4., -5.}, {3., -5., 6.}};
    for (int i = 0; i < 3; ++i)
        for (int j = 0; j < 3; ++j)
            EXPECT_EQ(expected[i][j], ex.stress_exx(i, j));
}

TEST(ReferenceGrid, FollowsOnlyItsOwnerAcrossThePeriodicBoundary)
{
    ReferenceGrid grid;
    grid.first = {0, 2, 3};
    grid.offsets = {{.1, .4, .7}, {-.2, .4, -.1}, {.3, -.8, .5}};
    const Points before = {{9.99, 1., 2.}, {1., 5., 0.}};
    const Points after = {{.01, 1., 2.}, {1., 5., 0.}};
    const Points left = grid.translated(before);
    const Points right = grid.translated(after);
    for (int i = 0; i < 2; ++i)
    {
        EXPECT_NEAR(right[i].x + 10. - left[i].x, .02, 1.e-14);
        EXPECT_EQ(left[i].y, right[i].y);
        EXPECT_EQ(left[i].z, right[i].z);
    }
    EXPECT_EQ(left[2].x, right[2].x);
    EXPECT_EQ(left[2].y, right[2].y);
    EXPECT_EQ(left[2].z, right[2].z);
}
} // namespace

namespace
{
struct TableCell
{
    struct Species
    {
        int nw;
    };

    double lat0 = 1.0;
    ModuleBase::Matrix3 latvec;
    int nat = 2;
    int iat2it[2] = {0, 1};
    Species atoms[2] = {{1}, {21}};

    int get_index_abfs_size(int type) const { return atoms[type].nw; }
};

struct TestRadial
{
    double values[2] = {1.0, 0.0};
    double slopes[2] = {0.0, -1.0};

    int getNruniform() const { return 2; }
    double getRcut() const { return 1.0; }
    double getDruniform() const { return 1.0; }
    const double* getPsiuniform() const { return values; }
    const double* getDpsiuniform() const { return slopes; }
};

using Basis = std::vector<std::vector<std::vector<TestRadial>>>;

Basis two_species(int l)
{
    Basis basis(2);
    basis[0].resize(1);
    basis[0][0].emplace_back();
    const int shells = l + 1;
    basis[1].resize(shells);
    basis[1][l].emplace_back();
    return basis;
}

TEST(OrbitalTables, AcceptsL10OnBothSidesAndForSamplingPoints)
{
    TableCell cell;
    const rirs::Geometry g(cell, cell);
    const rirs::GridPlan plan(nullptr);
    const Basis basis = two_species(10);
    const Basis* no_aux = nullptr;
    for (const Basis* aux : {&basis, no_aux})
    {
        rirs::Row tables;
        std::vector<size_t> offsets;
        std::vector<int> counts;
        rirs::orbital_tables(basis, aux, g, plan, tables, offsets, counts);
        ASSERT_EQ(2u, counts.size());
        ASSERT_EQ(2u, offsets.size());
        const int expected = aux ? 2 : 1;
        ASSERT_EQ(expected, counts[1]);
        const size_t first = offsets[1];
        EXPECT_DOUBLE_EQ(10.0, tables.at(first + 2));
        EXPECT_DOUBLE_EQ(1.0, tables.at(first + 4));
        if (aux)
        {
            EXPECT_DOUBLE_EQ(10.0, tables.at(first + 7));
            EXPECT_DOUBLE_EQ(-2.0, tables.at(first + 9));
        }
    }
}

TEST(OrbitalTables, RejectsL11BeforePackingAnySpecies)
{
    TableCell cell;
    const rirs::Geometry g(cell, cell);
    const rirs::GridPlan plan(nullptr);
    const Basis valid = two_species(10);
    const Basis high = two_species(11);
    const Basis* no_aux = nullptr;
    rirs::Row tables;
    std::vector<size_t> offsets;
    std::vector<int> counts;
    EXPECT_THROW(rirs::orbital_tables(high, &valid, g, plan, tables, offsets, counts), std::invalid_argument);
    EXPECT_THROW(rirs::orbital_tables(valid, &high, g, plan, tables, offsets, counts), std::invalid_argument);
    EXPECT_THROW(rirs::orbital_tables(high, no_aux, g, plan, tables, offsets, counts), std::invalid_argument);
    EXPECT_TRUE(tables.empty());
    EXPECT_TRUE(offsets.empty());
    EXPECT_TRUE(counts.empty());
}

TEST(OrbitalTables, InterpolatesACubicAndItsPhysicalSlope)
{
    // f(r) = 1 + 2r - 3r^2 + r^3 on an interval of length two.
    for (double t : {0.0, 0.25, 0.75, 1.0})
    {
        const double r = 2.0 * t;
        const double knots[] = {1.0, 2.0, 1.0, 2.0};
        const rirs::RadialSample sample = rirs::hermite_radial(knots, 2.0, t);
        const double value = 1.0 + r * (2.0 + r * (r - 3.0));
        const double slope = 2.0 + r * (3.0 * r - 6.0);
        EXPECT_DOUBLE_EQ(value, sample.value);
        EXPECT_DOUBLE_EQ(slope, sample.slope);
    }
}
} // namespace

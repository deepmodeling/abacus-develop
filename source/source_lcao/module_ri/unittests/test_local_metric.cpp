#include "../ri_rs/coulomb_projection.h"
#include "../ri_rs/local_metric.h"
#include "source_base/module_external/blacs_connector.h"
#include <cuda_runtime.h>
#include <gtest/gtest.h>
#include <cmath>
#include <numeric>

namespace
{
using namespace rirs;
using namespace rirs::linear;

struct SkewCell
{
    struct Atom
    {
        int nw = 1;
        Point tau[2];
    };
    int nat = 3;
    int iat2it[3] = {0, 1, 0};
    int iat2ia[3] = {0, 0, 1};
    Atom atoms[2];
    double lat0 = 1.;
    ModuleBase::Matrix3 latvec{6.9, .56, -.24, -.33, 7.3, .68, .4, -.21, 7.7};
    double omega = 0.;
    LocalBasis basis;

    SkewCell()
    {
        atoms[0].tau[0] = Point(.34, 1.55, 2.86);
        atoms[0].tau[1] = Point(6.45, .69, 1.38);
        atoms[1].tau[0] = Point(1.72, 3.88, .09);
        omega = latvec.Det();
        basis.resize(2);
        for (int type = 0; type < 2; ++type)
        {
            basis[type].resize(3 - type);
            for (int l = 0; l < 3 - type; ++l)
            {
                Numerical_Orbital_Lm f;
                const int nr = 121;
                Row r(nr);
                Row rab(nr, .05);
                Row psi(nr);
                for (int i = 0; i < nr; ++i)
                {
                    r[i] = i * rab[i];
                    psi[i] = std::pow(r[i], l) * std::exp(-(.89 + .08 * l + .21 * type) * r[i] * r[i]);
                }
                f.set_orbital_info("X", type, l, 0, nr, rab.data(), r.data(), Numerical_Orbital_Lm::Psi_Type::Psi,
                                   psi.data(), 401, .04, .05, false, true, false);
                basis[type][l].push_back(f);
            }
        }
    }
    int get_index_abfs_size(int type) const { return type == 0 ? 9 : 4; }
    const LocalBasis& raw_basis(bool) const { return basis; }
};

class LocalMetricTest : public testing::Test
{
  protected:
    SkewCell cell;
    Geometry g{cell, cell};
    LinearLayout layout;
    LocalMetric metric;
    SparseBlocks adjoint;
    const double screen = .34;
    const double qmax = 13.;

    void SetUp() override
    {
        layout.nat = cell.nat;
        layout.blocks.resize(2);
        layout.blocks[0].atoms = {1, 0};
        layout.blocks[0].col_off = {0, 4};
        layout.blocks[0].ncols = 13;
        layout.blocks[1].atoms = {2};
        layout.blocks[1].col_off = {0};
        layout.blocks[1].ncols = 9;
        layout.q_nbrs = {{1, 0}, {0, 1}};
        layout.local_blocks = {1, 0};
        for (int a = 0; a < cell.nat; ++a)
        {
            g.origins.push_back(a);
            g.centers.push_back(cell.atoms[cell.iat2it[a]].tau[cell.iat2ia[a]]);
        }
        metric.tabulate(cell.basis, screen, qmax);
        // The row-owned Fourier kernel assumes a globally symmetric adjoint.
        for (int a : layout.local_blocks)
        {
            adjoint.emplace_back();
            for (int b : layout.q_nbrs[a])
            {
                const int rows = layout.blocks[a].ncols;
                const int cols = layout.blocks[b].ncols;
                Row bar;
                for (int j = 0; j < cols; ++j)
                    for (int i = 0; i < rows; ++i)
                        bar.push_back(.07 * std::cos(.7 * (i + j) + .4 * (a + b)));
                adjoint.back().push_back(bar);
            }
        }
    }

    double displaced(int coordinate, double h) const
    {
        Geometry shifted = g;
        if (coordinate < 9)
            shifted.centers[coordinate / 3][coordinate % 3] += h;
        else
        {
            const int i = (coordinate - 9) / 3;
            const int j = (coordinate - 9) % 3;
            Point direction;
            direction[i] = h;
            Point columns[3];
            for (int axis = 0; axis < 3; ++axis)
            {
                Point unit;
                unit[axis] = 1.;
                columns[axis] = unit + unit[j] * direction;
            }
            const ModuleBase::Matrix3 transform(columns[0].x, columns[0].y, columns[0].z,
                                                columns[1].x, columns[1].y, columns[1].z,
                                                columns[2].x, columns[2].y, columns[2].z);
            shifted.lattice = g.lattice * transform;
            for (Point& p : shifted.centers) p = p * transform;
        }
        SparseBlocks v;
        metric.local_v_metric(shifted, layout, v);
        double energy = 0.;
        for (size_t a = 0; a < v.size(); ++a)
            for (size_t b = 0; b < v[a].size(); ++b)
                energy += std::inner_product(v[a][b].begin(), v[a][b].end(), adjoint[a][b].begin(), 0.);
        return energy;
    }
};

TEST_F(LocalMetricTest, SkewPeriodicMetricAndAdjointMatchSparseFourier)
{
    int rank = 0;
    int ranks = 0;
    BlacsConnector::pinfo(rank, ranks);
    int devices = 0;
    ASSERT_EQ(cudaGetDeviceCount(&devices), cudaSuccess);
    ASSERT_GT(devices, 0);
    const int device = rank % devices;
    ASSERT_EQ(cudaSetDevice(device), cudaSuccess);

    RadialTable table;
    table.sphere.reference = cell.latvec;
    table.sphere.radius = qmax;
    table.split.omega = screen;
    SparseBlocks v;
    SparseBlocks fourier;
    sparse_fourier(cell, cell, layout, &fourier, nullptr, false, table);
    metric.local_v_metric(g, layout, v);
    ASSERT_EQ(v.size(), fourier.size());
    double error = 0.;
    for (size_t a = 0; a < v.size(); ++a)
    {
        ASSERT_EQ(v[a].size(), fourier[a].size());
        for (size_t b = 0; b < v[a].size(); ++b)
        {
            ASSERT_EQ(v[a][b].size(), fourier[a][b].size());
            for (size_t i = 0; i < v[a][b].size(); ++i)
            {
                const double delta = std::abs(v[a][b][i] - fourier[a][b][i]);
                error = std::max(error, delta);
            }
        }
    }
    EXPECT_LT(error, 1.e-9);
    const Row ref = sparse_fourier(cell, cell, layout, nullptr, &adjoint, true, table);
    const Row dv = metric.derivative(g, layout, adjoint, true);
    ASSERT_EQ(dv.size(), 18u);
    ASSERT_EQ(ref.size(), dv.size());
    for (size_t i = 0; i < dv.size(); ++i)
    {
        const double scale = i < 9 ? 27.211386 / .529177 : 294210.16 / cell.omega;
        EXPECT_LT(std::abs(dv[i] - ref[i]) * scale, 1.e-6) << i;
    }
}

TEST_F(LocalMetricTest, FivePointGradientIncludesAllNineStrains)
{
    const Row dv = metric.derivative(g, layout, adjoint, true);
    const Row cartesian = metric.derivative(g, layout, adjoint, false);
    ASSERT_EQ(cartesian.size(), 9u);
    ASSERT_EQ(dv.size(), 18u);
    for (int i = 0; i < 18; ++i)
    {
        if (i < 9) EXPECT_DOUBLE_EQ(dv[i], cartesian[i]);
        const double h = 2.e-4;
        const double fd = (displaced(i, -2*h) - 8*displaced(i, -h) + 8*displaced(i, h) - displaced(i, 2*h)) / (12*h);
        EXPECT_NEAR(dv[i], fd, 1.e-10) << i;
    }
}
} // namespace

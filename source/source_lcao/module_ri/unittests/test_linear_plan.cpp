#include "source_lcao/module_ri/streaming/linear_plan.h"
#include <gtest/gtest.h>
#include <stdexcept>

namespace
{
struct MockAtom
{
    int nw = 0;
};
struct MockCell
{
    double lat0 = 1.0;
    ModuleBase::Matrix3 latvec;
    int nat = 0;
    std::vector<int> iat2it;
    std::vector<MockAtom> atoms;
};
struct MockCV
{
    std::vector<int> naux;
    int get_index_abfs_size(int t) const { return naux[t]; }
};

rirs::Geometry make_cubic_geometry(int nx, int ny, int nz, double a, bool displace_one)
{
    MockCell cell;
    cell.lat0 = 1.0;
    cell.latvec = ModuleBase::Matrix3(nx * a, 0.0, 0.0, 0.0, ny * a, 0.0, 0.0, 0.0, nz * a);
    cell.atoms = {{2}, {1}};
    MockCV cv;
    cv.naux = {3, 2};
    rirs::Points unit;
    for (int x = 0; x < nx; ++x)
    {
        for (int y = 0; y < ny; ++y)
        {
            for (int z = 0; z < nz; ++z)
            {
                cell.iat2it.push_back(0);
                unit.push_back(rirs::Point(x * a, y * a, z * a));
                cell.iat2it.push_back(1);
                const double dx = (displace_one && x == 0 && y == 0 && z == 0) ? 0.15 : 0.0;
                unit.push_back(rirs::Point((x + 0.5) * a + dx, (y + 0.5) * a, (z + 0.5) * a));
            }
        }
    }
    cell.nat = static_cast<int>(unit.size());
    rirs::Geometry g(cell, cv);
    g.ao_radius = {5.0, 5.0};
    g.aux_radius = {5.0, 5.0};
    g.grid_radius = 5.0;
    g.extent[0] = 1;
    g.extent[1] = 1;
    g.extent[2] = 1;
    g.species = {"A", "B"};

    const int nat = cell.nat;
    for (int ix = -1; ix <= 1; ++ix)
    {
        for (int iy = -1; iy <= 1; ++iy)
        {
            for (int iz = -1; iz <= 1; ++iz)
            {
                const rirs::Point shift(ix * nx * a, iy * ny * a, iz * nz * a);
                for (int atom = 0; atom < nat; ++atom)
                {
                    g.images.push_back({atom, {ix, iy, iz}});
                    g.centers.push_back(unit[atom] + shift);
                }
            }
        }
    }
    return g;
}
} // namespace

TEST(LinearPlan, ParsesConfigOptionsAndRejectsInvalid)
{
    const rirs::LinearConfig off(nullptr);
    EXPECT_FALSE(off.enabled);
    const rirs::LinearConfig zero("0");
    EXPECT_FALSE(zero.enabled);

    const rirs::LinearConfig def("1");
    EXPECT_TRUE(def.enabled);
    EXPECT_TRUE(def.cluster);
    EXPECT_DOUBLE_EQ(def.rq, 18.0);
    EXPECT_DOUBLE_EQ(def.ro, 18.0);
    EXPECT_EQ(def.max_iter, 128);

    const rirs::LinearConfig custom("atom:rq=15.5:ro=20:it=64:tol=1e-6:ftol=1e-7:ridge=1e-6:tail=3.8");
    EXPECT_TRUE(custom.enabled);
    EXPECT_FALSE(custom.cluster);
    EXPECT_DOUBLE_EQ(custom.rq, 15.5);
    EXPECT_DOUBLE_EQ(custom.ro, 20.0);
    EXPECT_EQ(custom.max_iter, 64);
    EXPECT_DOUBLE_EQ(custom.tol, 1e-6);
    EXPECT_DOUBLE_EQ(custom.force_tol, 1e-7);
    EXPECT_DOUBLE_EQ(custom.ridge, 1e-6);
    EXPECT_DOUBLE_EQ(custom.tail, 3.8);

    EXPECT_THROW(rirs::LinearConfig("bogus"), std::invalid_argument);
    EXPECT_THROW(rirs::LinearConfig("rq=-2"), std::invalid_argument);
    EXPECT_THROW(rirs::LinearConfig("it=0"), std::invalid_argument);
}

TEST(LinearPlan, BuildsSymmetricDisjointBlocksAndNeighbors)
{
    const rirs::Geometry g = make_cubic_geometry(2, 2, 2, 6.0, true);
    const rirs::LinearConfig cell_cfg("cell:rq=7.0:ro=7.0");
    const rirs::LinearLayout cell_layout = rirs::LinearLayout::build(g, 4, 5.0, cell_cfg, false, 0, 2);
    EXPECT_TRUE(cell_layout.clustered);
    EXPECT_EQ(cell_layout.nblocks, 8);
    EXPECT_EQ(cell_layout.nat, 16);
    EXPECT_EQ(cell_layout.local_blocks.size(), 4u);
    EXPECT_EQ(cell_layout.local_atoms.size(), 8u);

    // Every cell block should contain exactly 2 atoms (including the displaced defect).
    for (int blk = 0; blk < cell_layout.nblocks; ++blk)
    {
        EXPECT_EQ(cell_layout.blocks[blk].atoms.size(), 2u);
        EXPECT_EQ(cell_layout.blocks[blk].nrows, 4 * 3);
        EXPECT_EQ(cell_layout.blocks[blk].ncols, 5);
        // Symmetry of q_nbrs.
        for (int other : cell_layout.q_nbrs[blk])
        {
            EXPECT_TRUE(std::binary_search(cell_layout.q_nbrs[other].begin(),
                                           cell_layout.q_nbrs[other].end(), blk));
        }
        EXPECT_TRUE(std::binary_search(cell_layout.q_nbrs[blk].begin(),
                                       cell_layout.q_nbrs[blk].end(), blk));
    }

    const rirs::LinearConfig atom_cfg("atom:rq=7.0:ro=7.0");
    const rirs::LinearLayout atom_layout = rirs::LinearLayout::build(g, 4, 5.0, atom_cfg, false, 1, 2);
    EXPECT_FALSE(atom_layout.clustered);
    EXPECT_EQ(atom_layout.nblocks, 16);
    EXPECT_EQ(atom_layout.local_blocks.size(), 8u);
}

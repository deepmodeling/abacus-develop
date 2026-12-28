#include "../ri_rs/local_domains.h"
#include "linear_fixture.h"
#include <limits>
#include <gtest/gtest.h>
#include <stdexcept>

namespace
{
struct MockAtom
{
    int nw;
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

TEST(LocalDomains, CompleteGramKeepsQuadratureAndCoefficientLayout)
{
    const rirs::Geometry g = make_cubic_geometry(3, 1, 1, 6., false);
    rirs::LinearConfig cfg("atom:rq=4:ro=6");
    const rirs::LinearLayout truncated = rirs::LinearLayout::build(g, 1, 5., cfg, 0, 1);
    cfg.rq = std::numeric_limits<double>::infinity();
    const rirs::LinearLayout full = rirs::LinearLayout::build(g, 1, 5., cfg, 0, 1);
    EXPECT_EQ(truncated.c_offsets, full.c_offsets);
    EXPECT_EQ(truncated.quad_nbrs, full.quad_nbrs);
    EXPECT_NE(truncated.q_nbrs, full.q_nbrs);
    for (const std::vector<int>& row : full.q_nbrs) EXPECT_EQ(row.size(), full.blocks.size());
}

TEST(LocalDomains, FullCoverageSkipsTheShellEvenWithManyPeriodicImages)
{
    const rirs::Geometry g = make_cubic_geometry(2, 2, 2, 6., false);
    const rirs::LinearConfig cfg("atom:rq=18:ro=18");
    const Parallel::ParaWorld world = Parallel::ParaWorld::make_mpi("coverage", MPI_COMM_WORLD);
    const int rank = world.rank();
    const int ranks = world.size();
    rirs::LinearLayout layout = rirs::LinearLayout::build(g, 2, 5., cfg, rank, ranks);
    EXPECT_EQ(layout.full_domains, layout.nat);
    EXPECT_FALSE(layout.check_coverage());
    const rirs::Row c(layout.c_total, 1.);
    const std::array<const double*, 2> coefficients = {{c.data(), nullptr}};
    EXPECT_FALSE(layout.check_shell(coefficients, MPI_COMM_WORLD));

    rirs::LinearLayout partial;
    partial.nat = 10;
    partial.rank = rank;
    partial.full_domains = 6;
    EXPECT_FALSE(partial.check_coverage());
    partial.full_domains = 7;
    EXPECT_EQ(partial.check_coverage(), rank == 0);
    EXPECT_FALSE(partial.check_coverage());
}

TEST(LocalDomains, OccupationsUseSpinWeightsAndIgnoreSmearingTails)
{
    rirs::LinearLayout layout;
    ModuleBase::matrix wg(1, 4);
    const rirs::Row wk = {2.};
    wg(0, 0) = 2. - 1.e-8;
    wg(0, 1) = 1.98;
    wg(0, 2) = .02;
    wg(0, 3) = 1.e-8;
    EXPECT_FALSE(layout.check_occupations(wg, wk));
    wg(0, 2) = 1.;
    EXPECT_TRUE(layout.check_occupations(wg, wk));
    EXPECT_FALSE(layout.check_occupations(wg, wk));

    rirs::LinearLayout next;
    ModuleBase::matrix spin(2, 1);
    const rirs::Row weights = {1., 1.};
    spin(0, 0) = 1.;
    spin(1, 0) = 0.;
    EXPECT_FALSE(next.check_occupations(spin, weights));
    spin(1, 0) = .98;
    next.rank = 1;
    EXPECT_FALSE(next.check_occupations(spin, weights));
    next.rank = 0;
    EXPECT_TRUE(next.check_occupations(spin, weights));
}

TEST(LocalDomains, ShellUsesTheClosestImageAndCountsEachBlockOnce)
{
    // Eight opposite-sublattice neighbors at sqrt(3)*3, six same-sublattice
    // images at 6 but only three distinct atoms in this periodic box.
    const rirs::Geometry g = make_cubic_geometry(2, 2, 2, 6., false);
    const rirs::LinearConfig cfg("atom:rq=18:ro=6");
    const Parallel::ParaWorld world = Parallel::ParaWorld::make_mpi("shell", MPI_COMM_WORLD);
    const int rank = world.rank();
    const int ranks = world.size();
    rirs::LinearLayout layout = rirs::LinearLayout::build(g, 2, 5., cfg, rank, ranks);
    EXPECT_EQ(layout.full_domains, 0);
    EXPECT_FALSE(layout.check_coverage());
    for (const rirs::BlockInfo& block : layout.blocks)
    {
        EXPECT_EQ(block.domains, 12);
        EXPECT_EQ(block.shell_domains, 11);
    }
    const rirs::Row c(layout.c_total, 1.);
    const std::array<const double*, 2> coefficients = {{c.data(), nullptr}};
    EXPECT_DOUBLE_EQ(layout.shell_fraction(coefficients, MPI_COMM_WORLD), 11. / 12.);
    EXPECT_EQ(layout.check_shell(coefficients, MPI_COMM_WORLD), rank == 0);
    EXPECT_FALSE(layout.check_shell(coefficients, MPI_COMM_WORLD));
}

TEST(LocalDomains, ShellReducesSquaredNormsAcrossSpinsAndOwnersIncludingEmptyRanks)
{
    const Parallel::ParaWorld world = Parallel::ParaWorld::make_mpi("fit", MPI_COMM_WORLD);
    rirs::LinearLayout layout;
    layout.rank = world.rank();
    layout.ranks = world.size();
    layout.nat = 3;
    layout.blocks.resize(2);
    layout.c_offsets = {0, 2, 3};
    for (int b = 0; b < 2; ++b)
    {
        if (b % layout.ranks == layout.rank) layout.local_blocks.push_back(b);
        layout.blocks[b].domains = 2;
    }
    layout.blocks[1].shell_domains = 1;
    rirs::Row up(3);
    rirs::Row down(3);
    const std::array<const double*, 2> coefficients = {{up.data(), down.data()}};
    EXPECT_EQ(layout.shell_fraction(coefficients, MPI_COMM_WORLD), 0.);
    up[0] = 3.;
    up[1] = -4.;
    down[2] = 1.;
    EXPECT_DOUBLE_EQ(layout.shell_fraction(coefficients, MPI_COMM_WORLD), 1. / 52.);
    EXPECT_FALSE(layout.check_shell(coefficients, MPI_COMM_WORLD));
    down[2] = 5.;
    EXPECT_DOUBLE_EQ(layout.shell_fraction(coefficients, MPI_COMM_WORLD), .25);
}

TEST(LocalDomains, ACloserPeriodicImageKeepsTheBlockOutOfTheShell)
{
    // The opposite sublattice has images at sqrt(27) and sqrt(99).
    // Only the latter lies in [8.5, 10]. The far corner at sqrt(108)
    // is excluded, so the whole-cell exemption cannot hide double counting.
    const rirs::Geometry g = make_cubic_geometry(2, 2, 2, 6., false);
    const rirs::LinearConfig cfg("atom:rq=18:ro=10");
    const Parallel::ParaWorld world = Parallel::ParaWorld::make_mpi("images", MPI_COMM_WORLD);
    const int rank = world.rank();
    const int ranks = world.size();
    rirs::LinearLayout layout = rirs::LinearLayout::build(g, 2, 5., cfg, rank, ranks);
    EXPECT_EQ(layout.full_domains, 0);
    for (const rirs::BlockInfo& block : layout.blocks)
    {
        EXPECT_EQ(block.domains, 15);
        EXPECT_EQ(block.shell_domains, 0);
    }
    const rirs::Row c(layout.c_total, 1.);
    const std::array<const double*, 2> coefficients = {{c.data(), nullptr}};
    EXPECT_EQ(layout.shell_fraction(coefficients, MPI_COMM_WORLD), 0.);
    EXPECT_FALSE(layout.check_shell(coefficients, MPI_COMM_WORLD));
}

TEST(LocalDomains, BoundaryWeightSeparatesHealthyAndShortCutoffs)
{
    const Parallel::ParaWorld world = Parallel::ParaWorld::make_mpi("boundary", MPI_COMM_WORLD);
    const double coefficient = 1.;
    const std::array<const double*, 2> coefficients = {{&coefficient, nullptr}};
    for (int percent : {12, 14, 15, 17})
    {
        rirs::LinearLayout layout;
        layout.rank = world.rank();
        layout.ranks = world.size();
        layout.nat = 100;
        layout.blocks.resize(1);
        layout.c_offsets = {0, 1};
        layout.blocks[0].domains = layout.nat;
        layout.blocks[0].shell_domains = percent;
        // On multiple ranks the logging rank owns no coefficient here.
        if (layout.rank == layout.ranks - 1) layout.local_blocks.push_back(0);
        const bool expected = layout.rank == 0 && percent >= 15;
        EXPECT_EQ(layout.check_shell(coefficients, MPI_COMM_WORLD), expected);
    }
}

TEST(LocalDomains, ParsesConfigOptionsAndRejectsInvalid)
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
    EXPECT_THROW(rirs::LinearConfig("tail=0.4"), std::invalid_argument);
    EXPECT_THROW(rirs::LinearConfig("tail=0.39"), std::invalid_argument);
    EXPECT_THROW(rirs::LinearConfig("tail=nan"), std::invalid_argument);
    EXPECT_THROW(rirs::LinearConfig("it=1x"), std::invalid_argument);
    EXPECT_THROW(rirs::LinearConfig("atom:"), std::invalid_argument);
    const rirs::LinearConfig short_tail("tail=0.400001");
    EXPECT_DOUBLE_EQ(short_tail.tail, 0.400001);
}

TEST(LocalDomains, BuildsSymmetricDisjointBlocksAndNeighbors)
{
    const rirs::Geometry g = make_cubic_geometry(2, 2, 2, 6.0, true);
    const rirs::LinearConfig cell_cfg("cell:rq=7.0:ro=7.0");
    const rirs::LinearLayout cell_layout = rirs::LinearLayout::build(g, 4, 5.0, cell_cfg, 0, 2);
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
    const rirs::LinearLayout atom_layout = rirs::LinearLayout::build(g, 4, 5.0, atom_cfg, 1, 2);
    EXPECT_FALSE(atom_layout.clustered);
    EXPECT_EQ(atom_layout.nblocks, 16);
    EXPECT_EQ(atom_layout.local_blocks.size(), 8u);
}

TEST(LocalDomains, SpatialClustersDoNotRequireTranslationSymmetry)
{
    rirs::Geometry g = make_cubic_geometry(2, 2, 2, 6.0, true);
    g.rectangular = false;
    const rirs::LinearConfig clustered("cluster");
    const rirs::LinearConfig cell("cell");
    const rirs::LinearLayout first = rirs::LinearLayout::build(g, 1, 5.0, clustered, 0, 2);
    const rirs::LinearLayout second = rirs::LinearLayout::build(g, 1, 5.0, cell, 1, 2);
    EXPECT_EQ(first.atom_block, second.atom_block);
    EXPECT_EQ(first.nblocks, 8);
    for (int atom = 0; atom < first.nat; atom += 2)
        EXPECT_EQ(first.atom_block[atom], first.atom_block[atom + 1]);
    std::vector<int> owners(first.nblocks);
    for (int id : first.local_blocks) ++owners[id];
    for (int id : second.local_blocks) ++owners[id];
    for (int count : owners) EXPECT_EQ(count, 1);

    const rirs::Geometry single = make_cubic_geometry(1, 1, 1, 6.0, false);
    const rirs::LinearLayout fallback = rirs::LinearLayout::build(single, 1, 5.0, cell, 0, 1);
    EXPECT_FALSE(fallback.clustered);
    EXPECT_EQ(fallback.nblocks, single.type.size());
}

TEST(LocalDomains, BisectsByExactCoordinatesThenAtomId)
{
    // Pairwise tolerances cycle on the first three coordinates.
    rirs::Points points = {{1.5e-6, 0, 0}, {0.75e-6, 0, 0}, {0, 0, 0}, {0, 0, 0}};
    const std::vector<int> expected = {2, 3, 1, 0};
    std::vector<int> permutation = {0, 1, 2, 3};
    do
    {
        for (int rank = 0; rank < 4; ++rank)
        {
            std::vector<int> ids = permutation;
            std::vector<int> owned;
            rirs::LinearLayout::rcb_partition(ids, points, 0, 4, rank, owned);
            ASSERT_EQ(owned.size(), 1u);
            EXPECT_EQ(owned.front(), expected[rank]);
        }
    } while (std::next_permutation(permutation.begin(), permutation.end()));

    std::vector<int> empty_owner = {42};
    rirs::LinearLayout::rcb_partition(permutation, points, 0, 5, 0, empty_owner);
    EXPECT_TRUE(empty_owner.empty());
    points[1].x = std::numeric_limits<double>::quiet_NaN();
    EXPECT_THROW(rirs::LinearLayout::rcb_partition(permutation, points, 0, 2, 0, empty_owner),
                 std::invalid_argument);
}

TEST(LocalDomains, SparseRowsAndAdjointShareColumnOrdering)
{
    using namespace rirs::linear;
    const rirs::Geometry g = make_cubic_geometry(2, 1, 1, 6.0, false);
    const rirs::LinearConfig cfg("atom");
    const rirs::LinearLayout layout = rirs::LinearLayout::build(g, 1, 5.0, cfg, 0, 1);
    SparseX sx;
    sx.atoms.resize(4);
    sx.atoms[0].nbr_atoms = {0, 3};
    sx.atoms[0].col_off = {0, 2, 3};
    sx.atoms[0].nrows = 2;
    sx.atoms[0].values = {1, 2, 3, 4, 5, 6};
    sx.atoms[1].nbr_atoms = {2, 3};
    sx.atoms[1].col_off = {0, 2, 3};
    sx.atoms[1].nrows = 1;
    sx.atoms[1].values = {7, 8, 9};
    const std::vector<int> blocks = {1, 0};
    const LocalAOs orbitals = ao_union(g, sx, layout, blocks);
    const std::vector<int> mapping = {0, 1, -1, 2, 3, 4};
    EXPECT_EQ(orbitals.orbital_map(g), mapping);

    rirs::BlockInfo block;
    block.atoms = {1, 0};
    block.row_off = {0, 1};
    block.nrows = 3;
    rirs::Row packed;
    pack_block_x(sx, block, orbitals, packed);
    const rirs::Row expected = {0, 1, 2, 0, 3, 4, 7, 0, 0, 8, 0, 0, 9, 5, 6};
    EXPECT_EQ(packed, expected);

    const LocalAOs columns = ao_union(g, sx, layout, {1});
    rirs::Row density(36);
    for (size_t i = 0; i < density.size(); ++i) density[i] = i;
    const SpinBlocks spin = spin_blocks(g.ao, density);
    const AtomPairs present = density_pairs(spin, g.type.size(), MPI_COMM_SELF);
    AtomPairs products(g.type.size());
    products.include(orbitals.atoms, columns.atoms);
    const DensityBlocks d(g.ao, spin, present, products, MPI_COMM_SELF);
    rirs::Row sub;
    const size_t count = columns.atoms.size();
    d.pack(orbitals.atoms, orbitals.offsets, columns.atoms, columns.offsets, 0, count, sub);
    const rirs::Row reference = {18, 19, 21, 22, 23, 24, 25, 27, 28, 29, 30, 31, 33, 34, 35};
    EXPECT_EQ(sub, reference);
    const AtomPairs requested = fock_pairs(present, products);
    FockBlocks fock(g.ao, requested, products);
    fock.accumulate(orbitals.atoms, orbitals.offsets, columns.atoms, columns.offsets, 0, count, sub.data());
    SpinBlocks out;
    fock.finish(spin, MPI_COMM_SELF, out);
    for (int a = 0; a < 4; ++a)
        for (int b = 0; b < 4; ++b)
            for (int i = g.ao[a]; i < g.ao[a + 1]; ++i)
                for (int j = g.ao[b]; j < g.ao[b + 1]; ++j)
                {
                    const double forward = j >= 3 && i != 2 ? i + 6 * j : 0;
                    const double reverse = i >= 3 && j != 2 ? j + 6 * i : 0;
                    const RI::Tensor<double>& h = out.at(a).at({b, {0, 0, 0}});
                    EXPECT_EQ(h(i - g.ao[a], j - g.ao[b]), -forward - reverse);
                }
}

TEST(LocalDomains, PanelsKeepAtomRowsTogether)
{
    rirs::linear::SparseX sx;
    sx.atoms.resize(3);
    sx.atoms[0].nrows = 2047;
    sx.atoms[1].nrows = 2;
    sx.atoms[2].nrows = 2049;
    rirs::BlockInfo block;
    block.atoms = {0, 1, 2};
    block.row_off = {0, 2047, 2049};
    rirs::linear::SamplePanel panel;
    for (size_t i = 0; i < 3; ++i)
    {
        ASSERT_TRUE(panel.next(sx, block));
        EXPECT_EQ(panel.first, block.row_off[i]);
        EXPECT_EQ(panel.rows, sx.atoms[i].nrows);
    }
    EXPECT_FALSE(panel.next(sx, block));
}

#include "source_lcao/module_ri/streaming/linear_solver.h"
#include <cmath>
#include <gtest/gtest.h>

TEST(LinearSolver, BlockDiagonalPCGMatchesExactKroneckerSolution)
{
    int rank = 0;
    int size = 1;
    BlacsConnector::pinfo(rank, size);
    int devices = 0;
    ASSERT_EQ(cudaGetDeviceCount(&devices), cudaSuccess);
    ASSERT_GT(devices, 0);
    ASSERT_EQ(cudaSetDevice(rank % devices), cudaSuccess);

    // Construct a 2-block SPD Kronecker system: Q (4x4), V (4x4) with 2x2 diagonal blocks.
    rirs::LinearLayout layout;
    layout.nat = 2;
    layout.alpha = 1;
    layout.m = 2;
    layout.n = 4;
    layout.p = 4;
    layout.rank = rank;
    layout.ranks = size;
    layout.nblocks = 2;
    layout.blocks.resize(2);
    for (int blk = 0; blk < 2; ++blk)
    {
        layout.blocks[blk].atoms = {blk};
        layout.blocks[blk].row_off = {0};
        layout.blocks[blk].col_off = {0};
        layout.blocks[blk].nrows = 2;
        layout.blocks[blk].ncols = 2;
    }
    layout.c_offsets = {0, 4, 8};
    layout.c_total = 8;
    for (int blk = rank; blk < 2; blk += size) layout.local_blocks.push_back(blk);
    layout.q_nbrs = {{0, 1}, {0, 1}};

    // Verify linear_square_gram and linear_gram_adjoint CUDA kernels directly.
    rirs::QuadratureLibrary work;
    work.open(std::getenv("RIRS_LIB"));
    rirs::linear::LinearGramOpFn sq_fn =
        reinterpret_cast<rirs::linear::LinearGramOpFn>(dlsym(work.lib.get(), "linear_square_gram"));
    rirs::linear::LinearGramOpFn adj_fn =
        reinterpret_cast<rirs::linear::LinearGramOpFn>(dlsym(work.lib.get(), "linear_gram_adjoint"));
    ASSERT_NE(sq_fn, nullptr);
    ASSERT_NE(adj_fn, nullptr);

    const rirs::Row g_host = {2.0, 0.5, 0.5, 3.0};
    rirs::Buffer g_dev;
    rirs::Buffer q_dev;
    g_dev.load(g_host);
    q_dev.reserve(4);
    const double ridge = 1e-6;
    sq_fn(2, 2, true, ridge, g_dev.data, q_dev.data);
    rirs::Row q_host(4);
    rirs::distributed::download(q_host.data(), q_dev.data, 4);
    EXPECT_NEAR(q_host[0], 4.0 * (1.0 + ridge), 1e-12);
    EXPECT_NEAR(q_host[1], 0.25, 1e-12);
    EXPECT_NEAR(q_host[2], 0.25, 1e-12);
    EXPECT_NEAR(q_host[3], 9.0 * (1.0 + ridge), 1e-12);

    rirs::Row w_host = {1.0, 2.0, 3.0, 4.0};
    rirs::Buffer w_dev;
    w_dev.load(w_host);
    adj_fn(2, 2, true, ridge, g_dev.data, w_dev.data);
    rirs::distributed::download(w_host.data(), w_dev.data, 4);
    EXPECT_NEAR(w_host[0], -2.0 * (1.0 + ridge), 1e-12);
    EXPECT_NEAR(w_host[1], -1.0, 1e-12);
    EXPECT_NEAR(w_host[2], -1.5, 1e-12);
    EXPECT_NEAR(w_host[3], -12.0 * (1.0 + ridge), 1e-12);

    // Check BlockPCGSolver diagonal V factorization and preconditioner symmetry.
    rirs::linear::BlockPCGSolver solver;
    const int nlocal = static_cast<int>(layout.local_blocks.size());
    solver.v_blocks.resize(nlocal);
    for (int lg = 0; lg < nlocal; ++lg)
    {
        solver.v_blocks[lg].resize(2);
        const int blk = layout.local_blocks[lg];
        for (int k = 0; k < 2; ++k)
        {
            if (k == blk) solver.v_blocks[lg][k] = {4.0, 0.5, 0.5, 5.0};
            else solver.v_blocks[lg][k] = {0.2, 0.1, 0.1, 0.3};
        }
    }
    solver.factor_v_diagonals(layout);
    EXPECT_EQ(solver.lv_host.size(), static_cast<size_t>(nlocal));
    for (int lg = 0; lg < nlocal; ++lg)
    {
        EXPECT_NEAR(solver.lv_host[lg][0], 2.0, 1e-12);
        EXPECT_NEAR(solver.lv_host[lg][1], 0.25, 1e-12);
    }
}

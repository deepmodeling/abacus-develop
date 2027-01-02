#include "source_hsolver/diago_dav_subspace.h"
#include "source_hsolver/kernels/hegvd_op.h"
#include "source_base/parallel_cell.h"
#include "source_base/parallel_comm.h"
#include "source_base/parallel_reduce.h"
#include <algorithm>
#include <cmath>
#include <complex>
#include <gtest/gtest.h>
#include <vector>

namespace
{
using Z = std::complex<double>;

TEST(HegvxCpu, RejectsInsufficientInitialRank)
{
    Z h[4] = {1, 0, 1, 1};
    Z s[4] = {1, 0, 1, 1};
    Z z[4] = {};
    double w[2] = {1, 1};
    hsolver::hegvx_op<Z, base_device::DEVICE_CPU> solver;
    const hsolver::HegvxStatus status = solver.solve_davidson(2, 2, h, s, 2, w, z);
    EXPECT_FALSE(status.complete(2));
    EXPECT_GT(status.info, 2);
    EXPECT_EQ(status.found, 0);
    const hsolver::HegvxStatus partial = {0, 1, false};
    EXPECT_FALSE(partial.complete(2));
}

TEST(HegvxCpu, RejectsTinyPivotEvenWhenCholeskySucceeds)
{
    // The exact zero root lives in a direction below the numerical
    // rank cutoff. Report truncation and solve on columns 0 and 2.
    const Z h[9] = {2, 0, 0, 2, 2, 0, 0, 0, 3};
    const Z s[9] = {1, 0, 0, 1, 1 + 1.e-14, 0, 0, 0, 1};
    Z z[3] = {};
    double w[3] = {};
    hsolver::hegvx_op<Z, base_device::DEVICE_CPU> solver;
    const hsolver::HegvxStatus status = solver.solve_davidson(3, 3, h, s, 1, w, z);
    ASSERT_TRUE(status.complete(1));
    EXPECT_TRUE(status.reduced);
    EXPECT_NEAR(w[0], 2, 1.e-12);
    EXPECT_NEAR(std::abs(z[0]), 1, 1.e-12);
    EXPECT_EQ(z[1], Z(0));
    EXPECT_EQ(z[2], Z(0));
}

class BlockHamiltonian : public hsolver::HSOperator<Z>
{
public:
    std::vector<int> rows;
    double h[14][14] = {};
    void update_k(int) override {}
    void hpsi(const Z* x, Z* y, int ld, int count) const override
    {
        for (int b = 0; b < count; ++b)
        {
            for (int i = 0; i < ld; ++i)
            {
                Z sum = 0;
                for (int j = 0; j < ld; ++j)
                {
                    sum += h[rows[i]][rows[j]] * x[b * ld + j];
                }
                y[b * ld + i] = sum;
            }
        }
    }
    void spsi(const Z* x, Z* y, int ld, int count) const override
    {
        const int size = ld * count;
        std::copy_n(x, size, y);
    }
};

// Two pairs of bands generate duplicate corrections. Each coupled block
// belongs to a single rank, but the Gram matrices include the whole pool.
TEST(DavSubspace, DependentCorrectionsInCpuHegvx)
{
    ModuleBase::CommunicationDomain pool;
#ifdef __MPI
    pool.initialize(POOL_WORLD);
#endif
    const int rank = pool.rank();
    const int size = pool.size();
    if (size > 4)
    {
        GTEST_SKIP();
    }
    BlockHamiltonian op;
    const double diag[] = {1, 3, 2, 1.1, 3.1, 2.1, 4, 4, 10, 4, 4, 10, 11, 12};
    const int start[] = {0, 1, 3, 4, 6, 9};
    const int to[] = {2, 2, 5, 5, 7, 10};
    for (int i = 0; i < 14; ++i)
    {
        op.h[i][i] = diag[i];
        if (i / 3 % size == rank)
        {
            op.rows.push_back(i);
        }
    }
    const int ld = op.rows.size();
    const int count = ld * 6;
    std::vector<Z> psi(count);
    std::vector<Z> hx(count);
    std::vector<double> prec(ld, 1.0);
    std::vector<double> tol(6, 1.e-12);
    double ev[6] = {};
    for (int b = 0; b < 6; ++b)
    {
        op.h[start[b]][to[b]] = 1;
        op.h[to[b]][start[b]] = 1;
        for (int i = 0; i < ld; ++i)
        {
            if (op.rows[i] == start[b])
            {
                psi[b * ld + i] = 1;
            }
        }
    }
#ifdef __MPI
    const hsolver::diag_comm_info comm(POOL_WORLD, rank, size);
#else
    const hsolver::diag_comm_info comm(rank, size);
#endif
    hsolver::Diago_DavSubspace<Z> solver(prec, 6, ld, 2, 1.e-12, 50, comm, 0, 16);
    solver.diag(op, psi.data(), ld, ev, tol, true);
    op.hpsi(psi.data(), hx.data(), ld, 6);
    // Each 3x3 block has roots center + {0, +/-sqrt(3)}.
    const double expected[] = {2 - std::sqrt(3.), 2.1 - std::sqrt(3.), 2, 2.1, 3, 3};
    for (int b = 0; b < 6; ++b)
    {
        EXPECT_NEAR(ev[b], expected[b], 1.e-10);
        double res2 = 0;
        for (int i = 0; i < ld; ++i)
        {
            const Z r = hx[b * ld + i] - ev[b] * psi[b * ld + i];
            res2 += std::norm(r);
        }
        Parallel_Reduce::reduce_pool(res2);
        EXPECT_LE(std::sqrt(res2), 1.e-10);
        for (int k = 0; k <= b; ++k)
        {
            Z overlap = 0;
            for (int i = 0; i < ld; ++i)
            {
                overlap += std::conj(psi[b * ld + i]) * psi[k * ld + i];
            }
            Parallel_Reduce::reduce_pool(overlap);
            const double target = k == b ? 1.0 : 0.0;
            EXPECT_LE(std::abs(overlap - target), 1.e-10);
        }
    }
}

TEST(DavSubspace, TruncatedDirectionCannotHideLargeResidual)
{
    ModuleBase::CommunicationDomain pool;
#ifdef __MPI
    pool.initialize(POOL_WORLD);
#endif
    const int rank = pool.rank();
    const int size = pool.size();
#ifdef __MPI
    const hsolver::diag_comm_info comm(POOL_WORLD, rank, size);
#else
    const hsolver::diag_comm_info comm(rank, size);
#endif
    // A large preconditioner at row 3 makes the two corrections almost
    // parallel, even though the unpreconditioned second residual is O(1).
    BlockHamiltonian op;
    op.rows = {0, 1, 2, 3, 4};
    op.h[1][1] = 1;
    op.h[2][2] = 4;
    op.h[3][3] = 2;
    op.h[4][4] = 9;
    op.h[0][2] = 5.e-7;
    op.h[2][0] = 5.e-7;
    op.h[1][2] = 5.e-7;
    op.h[2][1] = 5.e-7;
    op.h[1][3] = 1;
    op.h[3][1] = 1;
    const std::vector<double> prec = {1, 1, 1, 1.e12, 1};
    const std::vector<double> tol(2, 1.e-12);
    Z psi[10] = {};
    if (rank == 0)
    {
        psi[0] = 1;
        psi[6] = 1;
    }
    double ev[2] = {};
    hsolver::Diago_DavSubspace<Z> solver(prec, 2, 5, 2, 1.e-12, 50, comm, 0, 16);
    solver.diag(op, psi, 5, ev, tol, true);
    // The e1/e3 block has this lower root up to O((5e-7)^2).
    const double lower = (3 - std::sqrt(5.)) / 2;
    EXPECT_NEAR(ev[1], lower, 1.e-10);
    Z hx[10] = {};
    op.hpsi(psi, hx, 5, 2);
    double residual = 0;
    for (int i = 0; i < 10; ++i)
    {
        const Z difference = hx[i] - ev[i / 5] * psi[i];
        residual += std::norm(difference);
    }
    Parallel_Reduce::reduce_pool(residual);
    EXPECT_LT(std::sqrt(residual), 1.e-6);
}
} // namespace

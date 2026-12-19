#include "test_ppcg_problem.h"
#ifdef __MPI
#include "source_base/parallel_reduce.h"
#endif
#include <gtest/gtest.h>

TEST(DiagoPPCG, LaterCorrectionsRecoverMultipleComplexGeneralizedRoots)
{
    for (int block : {1, 2, 3})
    {
        for (int ritz : {1, 4})
        {
            SCOPED_TRACE(block);
            SCOPED_TRACE(ritz);
            Problem p(6, 3, 0);
            p.exact = {1, 2, 3, 4, 5, 100};
            const std::vector<double> weights = {1, 2, 4, 7, 3, 5};
            p.rotate_spectrum(weights);
            std::fill(p.psi.begin(), p.psi.end(), T(0));
            p.thresholds.assign(p.bands, 1e-9);
            const double pi = std::acos(-1.0);
            for (int row = 0; row < p.n; ++row)
            {
                for (int k = 0; k < p.n; ++k)
                {
                    const double phase = 2.0 * pi * row * k / p.n;
                    const T vector = T(std::cos(phase), std::sin(phase)) / std::sqrt(p.n * weights[k]);
                    // Four components require recovery beyond the first [X,W] expansion;
                    // the other initial columns are exact, but undesired, high states.
                    if (k == 3 || k == 4)
                    {
                        p.psi[row + (k - 2) * p.ld] = vector;
                    }
                    else
                    {
                        p.psi[row] += 0.5 * vector;
                    }
                }
            }
            Solver solver(1e-9, 120, block, ritz);
            p.solve(solver);
            EXPECT_TRUE(solver.converged());
            p.check(1e-9, 1e-11);
        }
    }
}

#ifdef __MPI
// A local block can discover two low roots while another block already holds
// an exact higher root. The discarded low direction must survive global root
// selection, including when its rows and projection norms are distributed.
TEST(PPCGParallel, RecoversCompetingRootsInEachPool)
{
    const ModuleBase::CommunicationDomain pool = ppcg_test::pool_domain();
    const int rank_in_pool = pool.rank();
    const int nproc_in_pool = pool.size();
    using Scalar = std::complex<double>;
    const int bands = 2;
    int local_rows = 2;
    if (nproc_in_pool == 1)
    {
        local_rows = 4;
    }
    const int size = local_rows * bands;
    std::vector<double> diagonal(local_rows);
    std::vector<double> preconditioner(local_rows, 1.0);
    std::vector<double> thresholds(bands, 1.0e-10);
    std::vector<Scalar> vectors(size, Scalar(0));
    const double scale = 1.0 / std::sqrt(3.0);
    for (int row = 0; row < local_rows; ++row)
    {
        const int global_row = rank_in_pool * local_rows + row;
        if (global_row < 3)
        {
            diagonal[row] = global_row + 1.0;
        }
        else
        {
            diagonal[row] = 97.0 + global_row;
        }
        if (global_row == 0 || global_row == 1 || global_row == 3)
        {
            vectors[row] = Scalar(scale);
        }
        if (global_row == 2)
        {
            vectors[row + local_rows] = Scalar(1);
        }
    }
    bool operator_capacity_ok = true;
    const ppcg_test::CallbackHSOperator<Scalar>::Function h_op = [&](const Scalar *in, Scalar *out, int ld, int ncol)
    {
        operator_capacity_ok = operator_capacity_ok && ncol <= bands;
        for (int column = 0; column < ncol; ++column)
        {
            for (int row = 0; row < local_rows; ++row)
            {
                out[row + column * ld] = diagonal[row] * in[row + column * ld];
            }
        }
    };
    hsolver::DiagoPPCG<Scalar, base_device::DEVICE_CPU> solver(1.0e-10, 80, 1, 4);
    std::vector<double> eigenvalues(bands);
    ppcg_test::diagonalize(
        solver, h_op, nullptr, local_rows, bands, local_rows, vectors.data(), eigenvalues.data(), thresholds,
        preconditioner.data());

    std::vector<double> residuals(bands, 0.0);
    std::vector<Scalar> overlap(bands * bands, Scalar(0));
    for (int column = 0; column < bands; ++column)
    {
        for (int row = 0; row < local_rows; ++row)
        {
            const Scalar value = vectors[row + column * local_rows];
            const Scalar residual = (diagonal[row] - eigenvalues[column]) * value;
            residuals[column] += std::norm(residual);
            for (int other = 0; other < bands; ++other)
            {
                overlap[other + column * bands] += std::conj(vectors[row + other * local_rows]) * value;
            }
        }
    }
    const int residual_count = bands;
    Parallel_Reduce::reduce_pool(residuals.data(), residual_count);
    const int overlap_size = bands * bands;
    Parallel_Reduce::reduce_pool(overlap.data(), overlap_size);
    EXPECT_TRUE(solver.converged());
    EXPECT_TRUE(operator_capacity_ok);
    EXPECT_GT(solver.root_recovery_count(), 0);
    for (int column = 0; column < bands; ++column)
    {
        EXPECT_NEAR(eigenvalues[column], column + 1.0, 1.0e-8);
        EXPECT_TRUE(std::isfinite(residuals[column]));
        EXPECT_LT(residuals[column], 1.0e-16);
        for (int other = 0; other < bands; ++other)
        {
            const Scalar expected_overlap = other == column ? Scalar(1) : Scalar(0);
            const double error = std::abs(overlap[other + column * bands] - expected_overlap);
            EXPECT_LT(error, 1.0e-8);
        }
    }
}
#endif

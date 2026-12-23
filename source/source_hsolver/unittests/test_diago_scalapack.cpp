#include "mpi.h"
#include "source_base/matrix_block.h"
#include "source_hsolver/diago_scalapack.h"
#include "source_hsolver/unittests/diago_elpa_utils.h"

#include "gtest/gtest.h"

#include <complex>
#include <cstddef>
#include <vector>

/************************************************
 *  unit test of hsolver::DiagoScalapack
 ***********************************************/

/**
 * Tested function:
 *  - hsolver::DiagoScalapack::diag, real (gamma-only) and complex (k-point)
 *
 * The eigenproblem has a cluster of 180 close eigenvalues, see
 * ClusteredEigenproblem in diago_elpa_utils.h. When the cluster outgrows the workspace of the first
 * attempt, p?sygvx returns info = 2 and the solver must retry with more
 * workspace.
 */

namespace
{

const double eigenvalue_tolerance = 1.0e-8;
const double orthogonality_tolerance = 1.0e-10;

template <class T>
void check_clustered_eigenproblem()
{
    LCAO_DIAGO_TEST::ClusteredEigenproblem problem;
    std::vector<T> h_local;
    std::vector<T> s_local;
    problem.fill_local(h_local, s_local);
    const std::size_t row_count = problem.local_rows;
    const std::size_t col_count = problem.local_cols;
    ModuleBase::MatrixBlock<T> h_block{h_local.data(), row_count, col_count, problem.descriptor};
    ModuleBase::MatrixBlock<T> s_block{s_local.data(), row_count, col_count, problem.descriptor};
    psi::Psi<T> eigenvectors;
    eigenvectors.resize(1, problem.local_cols, problem.local_rows);
    std::vector<double> eigenvalues(problem.dimension, 0.0);
    hsolver::DiagoScalapack<T> solver(problem.dimension, problem.band_count);
    ASSERT_NO_THROW(solver.diag(h_block, s_block, eigenvectors, eigenvalues.data()));
    const T *const local_eigenvectors = eigenvectors.get_pointer();
    problem.expect_eigenvalues(eigenvalues, eigenvalue_tolerance);
    problem.expect_orthonormal<T>(local_eigenvectors, orthogonality_tolerance);
}

} // namespace

TEST(DiagoScalapackClusterTest, GammaOnlyRetriesWithMoreWorkspace) { check_clustered_eigenproblem<double>(); }

TEST(DiagoScalapackClusterTest, KPointsRetriesWithMoreWorkspace)
{
    check_clustered_eigenproblem<std::complex<double>>();
}

int main(int argc, char **argv)
{
    MPI_Init(&argc, &argv);
    int rank = 0;
    MPI_Comm_rank(MPI_COMM_WORLD, &rank);

    testing::InitGoogleTest(&argc, argv);
    ::testing::TestEventListeners &listeners = ::testing::UnitTest::GetInstance()->listeners();
    if (rank != 0)
    {
        delete listeners.Release(listeners.default_result_printer());
    }
    const int result = RUN_ALL_TESTS();
    MPI_Finalize();
    return result;
}

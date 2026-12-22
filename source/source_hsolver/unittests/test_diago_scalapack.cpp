#include "mpi.h"
#include "source_base/matrix_block.h"
#include "source_hsolver/diago_scalapack.h"
#include "source_hsolver/unittests/clustered_eigenproblem.h"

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
 * clustered_eigenproblem.h. When the cluster outgrows the workspace of the first
 * attempt, p?sygvx returns info = 2 and the solver must retry with more
 * workspace.
 */

namespace
{

using namespace CLUSTERED_EIGENPROBLEM;

const double eigenvalue_tolerance = 1.0e-8;
const double orthogonality_tolerance = 1.0e-10;

template <class T>
void check_clustered_eigenproblem()
{
    CyclicGrid grid;
    const std::vector<double> hamiltonian = clustered_hamiltonian();
    const std::vector<double> overlap = identity_overlap();
    std::vector<T> h_local = grid.local_part<T>(hamiltonian);
    std::vector<T> s_local = grid.local_part<T>(overlap);
    const std::size_t row_count = grid.local_rows;
    const std::size_t col_count = grid.local_cols;
    ModuleBase::MatrixBlock<T> h_block{h_local.data(), row_count, col_count, grid.descriptor};
    ModuleBase::MatrixBlock<T> s_block{s_local.data(), row_count, col_count, grid.descriptor};
    psi::Psi<T> eigenvectors;
    eigenvectors.resize(1, grid.local_cols, grid.local_rows);
    std::vector<double> eigenvalues(matrix_dimension, 0.0);
    hsolver::DiagoScalapack<T> solver(matrix_dimension, band_count);
    ASSERT_NO_THROW(solver.diag(h_block, s_block, eigenvectors, eigenvalues.data()));
    const T *const local_eigenvectors = eigenvectors.get_pointer();
    expect_known_eigenvalues(eigenvalues, eigenvalue_tolerance);
    expect_orthonormal<T>(grid, local_eigenvectors, orthogonality_tolerance);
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

#include "mpi.h"
#include "source_base/macros.h"
#include "source_base/module_external/scalapack_connector.h"
#include "source_hsolver/diago_pxxxgvx.h"
#include "source_hsolver/unittests/clustered_eigenproblem.h"

#include "gtest/gtest.h"

#include <complex>
#include <limits>
#include <vector>

/************************************************
 *  unit test of hsolver::pxxxgvx_diag
 ***********************************************/

/**
 * Tested function:
 *  - hsolver::pxxxgvx_diag for double, std::complex<double>, float and std::complex<float>
 *
 * The eigenproblem has a cluster of 180 close eigenvalues, see
 * clustered_eigenproblem.h. When the cluster outgrows the workspace of the first
 * attempt, p?sygvx returns info = 2 with eigenvectors that are not
 * reorthogonalized, and the solver must retry with more workspace.
 */

namespace
{

using namespace CLUSTERED_EIGENPROBLEM;

template <class T, class Accumulator>
void check_clustered_eigenproblem(const double eigenvalue_tolerance, const double orthogonality_tolerance)
{
    CyclicGrid grid;
    const std::vector<double> hamiltonian = clustered_hamiltonian();
    const std::vector<double> overlap = identity_overlap();
    const std::vector<T> h_local = grid.local_part<T>(hamiltonian);
    const std::vector<T> s_local = grid.local_part<T>(overlap);
    std::vector<T> eigenvectors(h_local.size());
    std::vector<typename GetTypeReal<T>::type> eigenvalues(matrix_dimension, 0.0);
    ASSERT_NO_THROW(
        hsolver::pxxxgvx_diag(
            grid.descriptor, grid.local_cols, grid.local_rows, band_count, h_local.data(), s_local.data(),
            eigenvalues.data(), eigenvectors.data()));
    expect_known_eigenvalues(eigenvalues, eigenvalue_tolerance);
    expect_orthonormal<Accumulator>(grid, eigenvectors.data(), orthogonality_tolerance);
}

/// With an explicit ORFAC below the single-precision epsilon (__KML builds), p?stein misses most of the cluster.
bool single_precision_finds_clusters()
{
    return SCALAPACK_ORFAC < 0.0 || SCALAPACK_ORFAC > std::numeric_limits<float>::epsilon();
}

} // namespace

TEST(DiagoPxxxgvxClusterTest, DoubleRetriesWithMoreWorkspace)
{
    check_clustered_eigenproblem<double, double>(1.0e-8, 1.0e-10);
}

TEST(DiagoPxxxgvxClusterTest, ComplexDoubleRetriesWithMoreWorkspace)
{
    check_clustered_eigenproblem<std::complex<double>, std::complex<double>>(1.0e-8, 1.0e-10);
}

TEST(DiagoPxxxgvxClusterTest, FloatRetriesWithMoreWorkspace)
{
    if (!single_precision_finds_clusters())
    {
        GTEST_SKIP() << "ORFAC is below the single-precision epsilon";
    }
    check_clustered_eigenproblem<float, double>(1.0e-3, 1.0e-3);
}

TEST(DiagoPxxxgvxClusterTest, ComplexFloatRetriesWithMoreWorkspace)
{
    if (!single_precision_finds_clusters())
    {
        GTEST_SKIP() << "ORFAC is below the single-precision epsilon";
    }
    check_clustered_eigenproblem<std::complex<float>, std::complex<double>>(1.0e-3, 1.0e-3);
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

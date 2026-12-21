#include "mpi.h"
#include "source_base/matrix_block.h"
#include "source_base/module_external/scalapack_connector.h"
#include "source_hsolver/diago_scalapack.h"
#include "source_hsolver/unittests/diago_elpa_utils.h"

#include "gtest/gtest.h"

#include <algorithm>
#include <cmath>
#include <complex>
#include <stdexcept>
#include <vector>

/************************************************
 *  unit test of hsolver::DiagoScalapack
 ***********************************************/

/**
 * Tested function:
 *  - hsolver::DiagoScalapack::diag, real (gamma-only) and complex (k-point)
 *
 * The test matrix is a dense symmetric 400 x 400 H = Q D Q^T with S = I. D holds
 * 180 eigenvalues 1e-5 apart, far closer than the p?stein clustering tolerance
 * (ORFAC = 1e-3 times the norm of the tridiagonal matrix), among the 200
 * requested bands, and eigenvalues 0.1 apart elsewhere. Q is a product of
 * Householder reflections, so H is dense while its eigenvalues stay known.
 *
 * On a process grid of 2 x 2 or larger, the eigenvector workspace that p?sygvx
 * reports in its query, plus the default reorthogonalization room of
 * DiagoScalapack (degeneracy_max = 12), holds fewer vectors per process than the
 * cluster, so p?sygvx returns info = 2 and the solver must retry with more
 * workspace. With 1 to 3 processes the query already leaves room for the
 * cluster, and the test passes without a retry.
 */

namespace
{

const int matrix_dimension = 400;
const int band_count = 200;
const int cluster_begin = 10;
const int cluster_size = 180;
const double eigenvalue_tolerance = 1.0e-8;

/// Eigenvalue number `index` of D, before sorting.
double diagonal_level(const int index)
{
    const bool in_cluster = (index >= cluster_begin) && (index < cluster_begin + cluster_size);
    const double cluster_level = 0.1 * cluster_begin + 1.0e-5 * (index - cluster_begin);
    const double spread_level = 0.1 * index;
    return in_cluster ? cluster_level : spread_level;
}

/// The `band_count` lowest eigenvalues of H, in ascending order.
std::vector<double> lowest_eigenvalues()
{
    std::vector<double> levels(matrix_dimension, 0.0);
    for (int i = 0; i < matrix_dimension; ++i)
    {
        levels[i] = diagonal_level(i);
    }
    std::sort(levels.begin(), levels.end());
    levels.resize(band_count);
    return levels;
}

/// Replace the symmetric matrix A by P A P with P = I - 2 v v^T / (v^T v).
void reflect_both_sides(std::vector<double>& matrix, const std::vector<double>& direction)
{
    double norm_squared = 0.0;
    for (int i = 0; i < matrix_dimension; ++i)
    {
        norm_squared += direction[i] * direction[i];
    }
    std::vector<double> product(matrix_dimension, 0.0);
    for (int i = 0; i < matrix_dimension; ++i)
    {
        for (int j = 0; j < matrix_dimension; ++j)
        {
            product[i] += matrix[i * matrix_dimension + j] * direction[j];
        }
    }
    double projection = 0.0;
    for (int i = 0; i < matrix_dimension; ++i)
    {
        projection += direction[i] * product[i];
    }
    const double scale = 2.0 / norm_squared;
    const double outer_scale = 4.0 * projection / (norm_squared * norm_squared);
    for (int i = 0; i < matrix_dimension; ++i)
    {
        for (int j = 0; j < matrix_dimension; ++j)
        {
            matrix[i * matrix_dimension + j] += -scale * (direction[i] * product[j] + product[i] * direction[j])
                                                + outer_scale * direction[i] * direction[j];
        }
    }
}

/// H = Q D Q^T as a dense row-major matrix, the same on every rank.
std::vector<double> clustered_hamiltonian()
{
    std::vector<double> dense(matrix_dimension * matrix_dimension, 0.0);
    for (int i = 0; i < matrix_dimension; ++i)
    {
        dense[i * matrix_dimension + i] = diagonal_level(i);
    }
    for (int reflection = 0; reflection < matrix_dimension; ++reflection)
    {
        std::vector<double> direction(matrix_dimension, 0.0);
        for (int i = 0; i < matrix_dimension; ++i)
        {
            const double phase = 0.7 * (reflection + 1.0) * (i + 1.0) + 0.3 * reflection;
            direction[i] = std::sin(phase);
        }
        reflect_both_sides(dense, direction);
    }
    return dense;
}

/// Distribute H and S = I block-cyclically (block size 1) over all processes and solve with DiagoScalapack.
template <class T> std::vector<double> solve_with_scalapack(const std::vector<double>& dense)
{
    int process_rows = 0;
    int process_cols = 0;
    int my_process_row = 0;
    int my_process_col = 0;
    int blacs_context = 0;
    LCAO_DIAGO_TEST::process_2d(process_rows, process_cols, my_process_row, my_process_col, blacs_context);

    int dimension = matrix_dimension;
    int block_size = 1;
    int local_rows = LCAO_DIAGO_TEST::na_rc(dimension, block_size, process_rows, my_process_row);
    int local_cols = LCAO_DIAGO_TEST::na_rc(dimension, block_size, process_cols, my_process_col);
    int descriptor[9];
    const int source_process = 0;
    int info = 0;
    ScalapackConnector::descinit(descriptor, dimension, dimension, block_size, block_size, source_process,
                                 source_process, blacs_context, local_rows, info);
    if (info != 0)
    {
        throw std::runtime_error("descinit failed for the test matrix");
    }

    const T zero(0.0);
    const T one(1.0);
    std::vector<T> h_full(dense.begin(), dense.end());
    std::vector<T> s_full(dense.size(), zero);
    for (int i = 0; i < matrix_dimension; ++i)
    {
        s_full[i * matrix_dimension + i] = one;
    }
    const int local_size = local_rows * local_cols;
    std::vector<T> h_local(local_size, zero);
    std::vector<T> s_local(local_size, zero);
    LCAO_DIAGO_TEST::distribute_data<T>(h_full.data(), h_local.data(), dimension, block_size, local_rows, local_cols,
                                        blacs_context);
    LCAO_DIAGO_TEST::distribute_data<T>(s_full.data(), s_local.data(), dimension, block_size, local_rows, local_cols,
                                        blacs_context);

    const size_t row_count = local_rows;
    const size_t col_count = local_cols;
    ModuleBase::MatrixBlock<T> h_block{h_local.data(), row_count, col_count, descriptor};
    ModuleBase::MatrixBlock<T> s_block{s_local.data(), row_count, col_count, descriptor};
    psi::Psi<T> wavefunctions;
    wavefunctions.resize(1, local_cols, local_rows);
    std::vector<double> eigenvalues(matrix_dimension, 0.0);
    hsolver::DiagoScalapack<T> solver(matrix_dimension, band_count);
    solver.diag(h_block, s_block, wavefunctions, eigenvalues.data());
    return eigenvalues;
}

template <class T> void check_clustered_eigenvalues()
{
    const std::vector<double> dense = clustered_hamiltonian();
    const std::vector<double> expected = lowest_eigenvalues();
    std::vector<double> eigenvalues;
    ASSERT_NO_THROW(eigenvalues = solve_with_scalapack<T>(dense));
    for (int band = 0; band < band_count; ++band)
    {
        EXPECT_NEAR(eigenvalues[band], expected[band], eigenvalue_tolerance) << "band " << band;
    }
}

} // namespace

TEST(DiagoScalapackClusterTest, GammaOnlyRetriesWithMoreWorkspace)
{
    check_clustered_eigenvalues<double>();
}

TEST(DiagoScalapackClusterTest, KPointsRetriesWithMoreWorkspace)
{
    check_clustered_eigenvalues<std::complex<double>>();
}

int main(int argc, char** argv)
{
    MPI_Init(&argc, &argv);
    int rank = 0;
    MPI_Comm_rank(MPI_COMM_WORLD, &rank);

    testing::InitGoogleTest(&argc, argv);
    ::testing::TestEventListeners& listeners = ::testing::UnitTest::GetInstance()->listeners();
    if (rank != 0)
    {
        delete listeners.Release(listeners.default_result_printer());
    }
    const int result = RUN_ALL_TESTS();
    MPI_Finalize();
    return result;
}

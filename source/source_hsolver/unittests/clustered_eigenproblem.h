#ifndef HSOLVER_CLUSTERED_EIGENPROBLEM_H
#define HSOLVER_CLUSTERED_EIGENPROBLEM_H

#include "source_base/module_external/blacs_connector.h"
#include "source_base/module_external/scalapack_connector.h"
#include "source_hsolver/unittests/diago_elpa_utils.h"

#include "gtest/gtest.h"

#include <algorithm>
#include <cmath>
#include <complex>
#include <cstddef>
#include <stdexcept>
#include <vector>

/**
 * An eigenproblem H Z = Z E (S = I) with a large cluster of close eigenvalues,
 * shared by the tests of the ScaLAPACK p?sygvx / p?hegvx wrappers.
 *
 * H = Q D Q^T is a dense symmetric 400 x 400 matrix. D holds 180 eigenvalues
 * 1e-11 apart among the 200 requested bands, and eigenvalues 0.1 apart
 * elsewhere. Q is a product of Householder reflections, so H is dense while its
 * eigenvalues stay known.
 *
 * p?stein reorthogonalizes the eigenvectors of neighbouring eigenvalues closer
 * than ORFAC * norm(T), where T is the tridiagonal form of H and norm(T) is at
 * least 39.9, the largest eigenvalue. The spacing is below this bound for both
 * values of SCALAPACK_ORFAC: the default (ORFAC = 1e-3, bound 4e-2) and the one
 * for __KML builds (ORFAC = 2e-12, bound 8e-11).
 *
 * Measured with reference ScaLAPACK 2.2.3 and block size 1, for both values of
 * ORFAC: in double precision the real solvers outgrow the workspace from the
 * p?sygvx query on 4, 6 and 8 processes, and the query already leaves room for
 * the cluster on 1, 2 and 3 processes.
 */
namespace CLUSTERED_EIGENPROBLEM
{

const int matrix_dimension = 400;
const int band_count = 200;
const int cluster_begin = 10;
const int cluster_size = 180;
const double cluster_spacing = 1.0e-11;

/// Eigenvalue number `index` of D, before sorting.
inline double diagonal_level(const int index)
{
    const bool in_cluster = (index >= cluster_begin) && (index < cluster_begin + cluster_size);
    const double cluster_level = 0.1 * cluster_begin + cluster_spacing * (index - cluster_begin);
    const double spread_level = 0.1 * index;
    return in_cluster ? cluster_level : spread_level;
}

/// The `band_count` lowest eigenvalues of H, in ascending order.
inline std::vector<double> lowest_eigenvalues()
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
inline void reflect_both_sides(std::vector<double> &matrix, const std::vector<double> &direction)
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
            const double cross_term = direction[i] * product[j] + product[i] * direction[j];
            const double outer_term = direction[i] * direction[j];
            matrix[i * matrix_dimension + j] += outer_scale * outer_term - scale * cross_term;
        }
    }
}

/// H = Q D Q^T as a dense row-major matrix, the same on every rank.
inline std::vector<double> clustered_hamiltonian()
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

/// S = I as a dense matrix.
inline std::vector<double> identity_overlap()
{
    std::vector<double> dense(matrix_dimension * matrix_dimension, 0.0);
    for (int i = 0; i < matrix_dimension; ++i)
    {
        dense[i * matrix_dimension + i] = 1.0;
    }
    return dense;
}

/// All processes as a BLACS grid with a cyclic distribution (block size 1) of the test matrices.
class CyclicGrid
{
  public:
    CyclicGrid()
    {
        LCAO_DIAGO_TEST::process_2d(process_rows, process_cols, my_process_row, my_process_col, blacs_context);
        const int block_size = 1;
        const int source_process = 0;
        int info = 0;
        local_rows = LCAO_DIAGO_TEST::na_rc(matrix_dimension, block_size, process_rows, my_process_row);
        local_cols = LCAO_DIAGO_TEST::na_rc(matrix_dimension, block_size, process_cols, my_process_col);
        ScalapackConnector::descinit(
            descriptor, matrix_dimension, matrix_dimension, block_size, block_size, source_process, source_process,
            blacs_context, local_rows, info);
        if (info != 0)
        {
            throw std::runtime_error("descinit failed for the test matrix");
        }
    }
    ~CyclicGrid() { Cblacs_gridexit(blacs_context); }
    CyclicGrid(const CyclicGrid &) = delete;
    CyclicGrid &operator=(const CyclicGrid &) = delete;

    int global_row(const int local_row) const { return local_row * process_rows + my_process_row; }
    int global_col(const int local_col) const { return local_col * process_cols + my_process_col; }

    /// The local column-major part of a dense symmetric matrix.
    template <class T>
    std::vector<T> local_part(const std::vector<double> &dense) const
    {
        std::vector<T> local(static_cast<std::size_t>(local_rows) * local_cols);
        for (int col = 0; col < local_cols; ++col)
        {
            for (int row = 0; row < local_rows; ++row)
            {
                const double element = dense[global_row(row) * matrix_dimension + global_col(col)];
                local[col * local_rows + row] = static_cast<T>(element);
            }
        }
        return local;
    }

    int local_rows = 0;
    int local_cols = 0;
    int descriptor[9] = {};

  private:
    int process_rows = 0;
    int process_cols = 0;
    int my_process_row = 0;
    int my_process_col = 0;
    int blacs_context = 0;
};

/// Compare the computed eigenvalues with the known ones.
template <class Real>
void expect_known_eigenvalues(const std::vector<Real> &eigenvalues, const double tolerance)
{
    const std::vector<double> expected = lowest_eigenvalues();
    for (int band = 0; band < band_count; ++band)
    {
        EXPECT_NEAR(eigenvalues[band], expected[band], tolerance) << "band " << band;
    }
}

/// Check max |Z^H Z - I| over the requested bands. `Accumulator` is double or std::complex<double>.
template <class Accumulator, class T>
void expect_orthonormal(const CyclicGrid &grid, const T *eigenvectors, const double tolerance)
{
    const std::size_t local_size = static_cast<std::size_t>(grid.local_rows) * grid.local_cols;
    const std::vector<Accumulator> vectors(eigenvectors, eigenvectors + local_size);
    std::vector<Accumulator> products(local_size, Accumulator(0.0));
    const char conjugate_transpose = 'C';
    const char no_transpose = 'N';
    const int first = 1;
    const Accumulator one(1.0);
    const Accumulator zero(0.0);
    ScalapackConnector::gemm(
        conjugate_transpose, no_transpose, band_count, band_count, matrix_dimension, one, vectors.data(), first, first,
        grid.descriptor, vectors.data(), first, first, grid.descriptor, zero, products.data(), first, first,
        grid.descriptor);
    double max_deviation = 0.0;
    for (int col = 0; col < grid.local_cols; ++col)
    {
        for (int row = 0; row < grid.local_rows; ++row)
        {
            const int left_band = grid.global_row(row);
            const int right_band = grid.global_col(col);
            if (left_band >= band_count || right_band >= band_count)
            {
                continue;
            }
            const double expected = (left_band == right_band) ? 1.0 : 0.0;
            const double deviation = std::abs(products[col * grid.local_rows + row] - expected);
            max_deviation = std::max(max_deviation, deviation);
        }
    }
    EXPECT_LT(max_deviation, tolerance);
}

} // namespace CLUSTERED_EIGENPROBLEM

#endif // HSOLVER_CLUSTERED_EIGENPROBLEM_H

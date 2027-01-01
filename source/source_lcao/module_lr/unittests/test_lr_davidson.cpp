#include "../lr_davidson.h"

#include "source_base/parallel_global.h"
#include "source_base/parallel_comm.h"
#include "source_base/parallel_reduce.h"

#include <gtest/gtest.h>
#include <algorithm>
#include <cmath>
#include <complex>
#include <vector>

#if defined(__CUDA)
#include <cuda_runtime_api.h>
#elif defined(__ROCM)
#include <hip/hip_runtime_api.h>
#endif

namespace
{
constexpr int dimension = 48;
constexpr int roots = 3;
int world_rank = 0;
int world_size = 1;

hsolver::diag_comm_info communicator()
{
#ifdef __MPI
    return hsolver::diag_comm_info(MPI_COMM_WORLD, world_rank, world_size);
#else
    return hsolver::diag_comm_info(0, 1);
#endif
}

template <typename T>
T phase(int index)
{
    return T(1);
}

template <>
std::complex<double> phase<std::complex<double>>(const int index)
{
    const double angle = 0.17 * index;
    return std::polar(1.0, angle);
}

// A phase rotation of tridiag(-1, 4, -1) preserves the analytic eigenvalues.
template <typename T>
class CoupledHamiltonian final : public hsolver::HSOperator<T>
{
  public:
    explicit CoupledHamiltonian(int first_row) : first_row_(first_row) {}

    void update_k(int) override {}

    void hpsi(const T* x, T* hx, const int ld, const int columns) const override
    {
        const int count = dimension * columns;
        std::vector<T> gathered(count, T(0));
        for (int column = 0; ld > 0 && column < columns; ++column)
        {
            const T* input = x + column * ld;
            T* output = gathered.data() + column * dimension + first_row_;
            std::copy_n(input, ld, output);
        }
#ifdef __MPI
        if (world_size > 1)
        {
            Parallel_Reduce::reduce_all(gathered.data(), count);
        }
#endif
        for (int column = 0; column < columns; ++column)
        {
            const T* input = gathered.data() + column * dimension;
            for (int row = 0; row < ld; ++row)
            {
                const int global_row = first_row_ + row;
                const T rotation = phase<T>(global_row);
                T value = 4.0 * input[global_row];
                if (global_row > 0)
                {
                    const int previous = global_row - 1;
                    value -= rotation / phase<T>(previous) * input[previous];
                }
                if (global_row + 1 < dimension)
                {
                    const int next = global_row + 1;
                    value -= rotation / phase<T>(next) * input[next];
                }
                hx[column * ld + row] = value;
            }
        }
    }

    void spsi(const T* x, T* sx, const int ld, const int columns) const override
    {
        const int count = ld * columns;
        std::copy_n(x, count, sx);
    }

  private:
    const int first_row_;
};

template <typename T>
void check_eigenpairs(const bool use_gpu,
                      const bool exact_initial,
                      const int rows_per_rank,
                      const int subspace_multiplier)
{
    const int offset = world_rank * rows_per_rank;
    const int first_row = std::min(offset, dimension);
    const int remaining = dimension - first_row;
    const int ld = std::min(rows_per_rank, remaining);
    const int count = ld * roots;
    std::vector<T> vectors(count, T(0));
    const double pi = std::acos(-1.0);
    const double admixture = exact_initial ? 0.0 : 0.25;
    const double squared_scale = 2.0 / ((dimension + 1) * (1.0 + admixture * admixture));
    const double scale = std::sqrt(squared_scale);
    for (int column = 0; column < roots; ++column)
    {
        for (int row = 0; row < ld; ++row)
        {
            const int global_row = first_row + row;
            const double angle = (global_row + 1) * pi / (dimension + 1);
            const double low_mode = (column + 1) * angle;
            const double upper_mode = (column + roots + 1) * angle;
            const double amplitude = scale * (std::sin(low_mode) + admixture * std::sin(upper_mode));
            vectors[column * ld + row] = amplitude * phase<T>(global_row);
        }
    }

    const CoupledHamiltonian<T> op(first_row);
    const hsolver::diag_comm_info comm = communicator();
    const std::vector<double> diagonal(ld, 4.0);
    std::vector<double> eigenvalues(roots, 0.0);
    const LR::DavidsonSolveSettings settings{roots, ld, subspace_multiplier, 1e-12, 300, 0, 0};
    const int iterations = LR::solve_dav_subspace<T>(
        op, vectors.data(), eigenvalues.data(), diagonal, settings, comm, use_gpu);
    if (!exact_initial)
    {
        // The mixed modes need a second iteration, after a restart for a two-block subspace.
        EXPECT_GT(iterations, 1);
    }

    std::vector<T> images(count);
    op.hpsi(vectors.data(), images.data(), ld, roots);
    const int norm_count = 2 * roots;
    std::vector<double> squared_norms(norm_count, 0.0);
    for (int root = 0; root < roots; ++root)
    {
        const double angle = (root + 1) * pi / (dimension + 1);
        const double expected = 4.0 - 2.0 * std::cos(angle);
        EXPECT_NEAR(eigenvalues[root], expected, 1e-9);
        for (int row = 0; row < ld; ++row)
        {
            const int index = root * ld + row;
            const T residual = images[index] - eigenvalues[root] * vectors[index];
            squared_norms[root] += std::norm(residual);
            squared_norms[roots + root] += std::norm(vectors[index]);
        }
    }
#ifdef __MPI
    if (comm.nproc > 1)
    {
        Parallel_Reduce::reduce_all(squared_norms.data(), norm_count);
    }
#endif
    for (int root = 0; root < roots; ++root)
    {
        const double residual_norm = std::sqrt(squared_norms[root]);
        EXPECT_LT(residual_norm, 1e-6);
        EXPECT_NEAR(squared_norms[roots + root], 1.0, 1e-10);
    }
}

template <typename T>
void check_eigenpairs(const bool use_gpu, const bool exact_initial)
{
    const int rows_per_rank = (dimension + world_size - 1) / world_size;
    check_eigenpairs<T>(use_gpu, exact_initial, rows_per_rank, 10);
}

void check_empty_rank(const bool use_gpu)
{
    if (world_size < 2)
    {
        GTEST_SKIP() << "Requires multiple MPI ranks";
    }
    // Four ranks own 17, 17, 14 and 0 rows. Two blocks force a restart after the first expansion.
    const int rows_per_rank = dimension / (world_size - 1) + 1;
    check_eigenpairs<double>(use_gpu, false, rows_per_rank, 2);
    check_eigenpairs<std::complex<double>>(use_gpu, false, rows_per_rank, 2);
}
} // namespace

TEST(LRDavidson, CpuRealCoupled) { check_eigenpairs<double>(false, false); }
TEST(LRDavidson, CpuComplexCoupled) { check_eigenpairs<std::complex<double>>(false, false); }
TEST(LRDavidson, CpuUnevenAndEmptyRank) { check_empty_rank(false); }
TEST(LRDavidson, CpuExactInitial) { check_eigenpairs<double>(false, true); }

#if defined(__CUDA) || defined(__ROCM)
class LRDavidsonGpu : public testing::Test
{
  protected:
    void SetUp() override
    {
        int devices = 0;
#ifdef __CUDA
        const cudaError_t status = cudaGetDeviceCount(&devices);
        const bool available = status == cudaSuccess && devices > 0;
#else
        const hipError_t status = hipGetDeviceCount(&devices);
        const bool available = status == hipSuccess && devices > 0;
#endif
        // The Hamiltonian and norm reductions require all ranks to enter the solve.
        int unavailable = available ? 0 : 1;
#ifdef __MPI
        Parallel_Reduce::reduce_all(unavailable);
#endif
        if (unavailable != 0)
        {
            GTEST_SKIP() << "GPU unavailable on at least one rank";
        }
    }
};

TEST_F(LRDavidsonGpu, RealCoupled) { check_eigenpairs<double>(true, false); }
TEST_F(LRDavidsonGpu, ComplexCoupled) { check_eigenpairs<std::complex<double>>(true, false); }
TEST_F(LRDavidsonGpu, UnevenAndEmptyRank) { check_empty_rank(true); }
TEST_F(LRDavidsonGpu, ExactInitial) { check_eigenpairs<std::complex<double>>(true, true); }
#endif

int main(int argc, char** argv)
{
#ifdef __MPI
    int threads = 1;
    Parallel_Global::read_pal_param(argc, argv, world_size, threads, world_rank);
    POOL_WORLD = MPI_COMM_WORLD;
    KP_WORLD = MPI_COMM_NULL;
    INT_BGROUP = MPI_COMM_NULL;
    BP_WORLD = MPI_COMM_NULL;
    GRID_WORLD = MPI_COMM_NULL;
    DIAG_WORLD = MPI_COMM_NULL;
#endif
    testing::InitGoogleTest(&argc, argv);
    const int result = RUN_ALL_TESTS();
#ifdef __MPI
    Parallel_Global::finalize_mpi();
#endif
    return result;
}

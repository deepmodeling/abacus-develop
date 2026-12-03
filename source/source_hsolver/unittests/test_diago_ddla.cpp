#include "source_hsolver/diago_ddla.h"
#include "source_hsolver/diago_lapack.h"
#include "source_base/parallel_blkcyc.h"
#include "source_base/parallel_comm.h"
#include "source_base/parallel_device.h"
#include "source_base/parallel_global.h"

#include <gtest/gtest.h>

#include <algorithm>
#include <cmath>
#include <complex>
#include <cstdlib>
#include <cstring>
#include <limits>
#include <vector>

namespace
{
template <typename T>
T conjugate(T value)
{
    return value;
}

template <>
std::complex<double> conjugate(std::complex<double> value)
{
    return std::conj(value);
}

template <typename T>
void check_solve(int order, int bands, int block, int padding, bool swap_grid, bool gpu, T phase)
{
    Parallel_Blkcyclic layout;
    layout.init(order, order, block, MPI_COMM_WORLD, swap_grid);
    Parallel_Blkcyclic output;
    output.bind_descriptor(order, bands, block, layout.ictxt());
    const int rows = layout.nrloc();
    const int cols = layout.ncloc();
    int desc[9];
    const int* layout_desc = layout.desc();
    const int* layout_desc_end = layout_desc + 9;
    std::copy(layout_desc, layout_desc_end, desc);
    desc[8] += padding;
    const int leading = desc[8];
    const std::size_t storage = static_cast<std::size_t>(leading) * std::max(1, cols);
    const double nan = std::numeric_limits<double>::quiet_NaN();
    const T poison = T(nan);
    std::vector<T> h(storage, poison);
    std::vector<T> s(storage, poison);
    std::vector<T> h_full(order * order);
    std::vector<T> s_full(order * order);
    for (int j = 0; j < order; ++j)
    {
        for (int i = 0; i <= j; ++i)
        {
            T hv = T(i + 1.0);
            T sv = T(2.0 + i * 0.1);
            if (i != j)
            {
                hv = 0.13 * phase / double(j - i);
                sv = 0.04 * conjugate(phase) / double(j - i);
            }
            h_full[i + j * order] = hv;
            h_full[j + i * order] = conjugate(hv);
            s_full[i + j * order] = sv;
            s_full[j + i * order] = conjugate(sv);
        }
    }
    // A replicated LAPACK solve supplies an independent eigenvalue reference.
    std::vector<T> reference_vectors(order * bands);
    psi::Psi<T> reference_psi(reference_vectors.data(), 1, bands, order, order, true);
    const std::size_t global_order = order;
    ModuleBase::MatrixBlock<T> h_ref{h_full.data(), global_order, global_order, nullptr};
    ModuleBase::MatrixBlock<T> s_ref{s_full.data(), global_order, global_order, nullptr};
    std::vector<double> reference_values(bands);
    hsolver::DiagoLapack<T> lapack(order, bands);
    lapack.diag(h_ref, s_ref, reference_psi, reference_values.data());

    const std::size_t local_rows = rows;
    const std::size_t local_cols = cols;
    ModuleBase::MatrixBlock<T> hk{h.data(), local_rows, local_cols, desc};
    ModuleBase::MatrixBlock<T> sk{s.data(), local_rows, local_cols, desc};
    const std::size_t output_storage = std::max<std::size_t>(1, output.size());
    std::vector<T> vectors(output_storage);
    const int output_bands = output.ncloc();
    psi::Psi<T> psi(vectors.data(), 1, output_bands, rows, rows, true);
    std::vector<double> values(bands);
    hsolver::DiagoDdla<T> solver(order, bands, gpu);
    for (int repeat = 0; repeat < 2; ++repeat)
    {
        const double shift = repeat * 0.3;
        for (int j = 0; j < cols; ++j)
        {
            const int gj = layout.icglb(j);
            for (int i = 0; i < rows; ++i)
            {
                const int gi = layout.irglb(i);
                if (gi <= gj)
                {
                    const int global = gi + gj * order;
                    h[i + j * leading] = h_full[global] + shift * s_full[global];
                    s[i + j * leading] = s_full[global];
                }
            }
        }
        const std::vector<T> h_before = h;
        const std::vector<T> s_before = s;
        solver.diag(hk, sk, psi, values.data());
        const std::size_t bytes = storage * sizeof(T);
        EXPECT_EQ(std::memcmp(h.data(), h_before.data(), bytes), 0);
        EXPECT_EQ(std::memcmp(s.data(), s_before.data(), bytes), 0);
        for (int b = 0; b < bands; ++b)
        {
            const double expected_value = reference_values[b] + shift;
            EXPECT_NEAR(values[b], expected_value, 1e-10);
        }
        std::vector<T> full_vectors(order * bands);
        for (int j = 0; j < output.ncloc(); ++j)
        {
            const int gj = output.icglb(j);
            for (int i = 0; i < rows; ++i)
            {
                const int gi = output.irglb(i);
                full_vectors[gi + gj * order] = vectors[i + j * rows];
            }
        }
        const int count = order * bands;
        Parallel_Common::reduce_data(full_vectors.data(), count, MPI_COMM_WORLD);
        for (int b = 0; b < bands; ++b)
        {
            for (int i = 0; i < order; ++i)
            {
                T residual = T(0);
                for (int j = 0; j < order; ++j)
                {
                    residual += (h_full[i + j * order] + (shift - values[b]) * s_full[i + j * order])
                                * full_vectors[j + b * order];
                }
                EXPECT_LT(std::abs(residual), 1e-9);
            }
            for (int a = 0; a < bands; ++a)
            {
                T overlap = T(0);
                for (int i = 0; i < order; ++i)
                {
                    for (int j = 0; j < order; ++j)
                    {
                        overlap += conjugate(full_vectors[i + a * order]) * s_full[i + j * order]
                                   * full_vectors[j + b * order];
                    }
                }
                const T expected = a == b ? T(1) : T(0);
                const T difference = overlap - expected;
                EXPECT_LT(std::abs(difference), 1e-9);
            }
        }
    }
}

TEST(DiagoDdla, RealPartial)
{
    check_solve<double>(7, 3, 2, 0, false, false, 1.0);
}
TEST(DiagoDdla, ComplexPartialPaddedSwappedGrid)
{
    const std::complex<double> phase(0.6, 0.8);
    check_solve<std::complex<double>>(7, 3, 1, 3, true, false, phase);
}
TEST(DiagoDdla, EmptyLocalBlocks)
{
    check_solve<double>(2, 1, 16, 0, false, false, 1.0);
}
TEST(DiagoDdla, FullSpectrum)
{
    const std::complex<double> phase(0.6, 0.8);
    check_solve<std::complex<double>>(7, 7, 2, 0, false, false, phase);
}
TEST(DiagoDdla, GpuRealAndComplex)
{
    if (std::getenv("ABACUS_TEST_DDLA_GPU") == nullptr)
    {
        GTEST_SKIP() << "Set ABACUS_TEST_DDLA_GPU inside a GPU allocation";
    }
    check_solve<double>(7, 3, 2, 0, false, true, 1.0);
    const std::complex<double> phase(0.6, 0.8);
    check_solve<std::complex<double>>(7, 3, 1, 3, true, true, phase);
    check_solve<double>(2, 1, 16, 0, false, true, 1.0);
}
} // namespace

int main(int argc, char** argv)
{
    int nproc = 0;
    int nthread = 0;
    int rank = 0;
    Parallel_Global::read_pal_param(argc, argv, nproc, nthread, rank);
    POOL_WORLD = MPI_COMM_NULL;
    KP_WORLD = MPI_COMM_NULL;
    INT_BGROUP = MPI_COMM_NULL;
    BP_WORLD = MPI_COMM_NULL;
    GRID_WORLD = MPI_COMM_NULL;
    DIAG_WORLD = MPI_COMM_NULL;
    testing::InitGoogleTest(&argc, argv);
    const int result = RUN_ALL_TESTS();
    Parallel_Global::finalize_mpi();
    return result;
}

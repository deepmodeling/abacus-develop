#include "gtest/gtest.h"
#include "source_base/parallel_cell.h"
#include "source_base/parallel_comm.h"
#include "source_lcao/module_rt/td_edm.h"

#ifdef __CUDA
#include <base/utils/gtest.h>
#include <cuda_runtime.h>
#endif

#include <array>
#include <complex>
#include <vector>

namespace
{
using Complex = std::complex<double>;
using Matrix = std::array<Complex, 16>;

// The fixture matrices are row-major; distributed buffers use BLACS column-major storage.
void check_edm(const MPI_Comm comm,
               const Matrix& h_full,
               const Matrix& s_full,
               const Matrix& dmk_full,
               const Matrix& expected,
               int block)
{
    Parallel_Blkcyclic layout;
    const int empty = layout.init(4, 4, block, comm, false);
    EXPECT_EQ(empty != 0, layout.size() == 0);
    const int nrow = layout.nrloc();
    const int ncol = layout.ncloc();
    std::vector<Complex> h(layout.size());
    std::vector<Complex> s(layout.size());
    std::vector<Complex> dmk(layout.size());
    for (int col = 0; col < ncol; ++col)
    {
        const int j = layout.icglb(col);
        for (int row = 0; row < nrow; ++row)
        {
            const int i = layout.irglb(row);
            const int index = col * nrow + row;
            const int global_index = i * 4 + j;
            h[index] = h_full[global_index];
            s[index] = s_full[global_index];
            dmk[index] = dmk_full[global_index];
        }
    }
    const std::vector<Complex> original_h = h;
    const std::vector<Complex> original_s = s;
    const std::vector<Complex> original_dmk = dmk;
    const std::size_t rows = nrow;
    const std::size_t cols = ncol;
    const ModuleBase::MatrixBlock<Complex> h_mat{h.data(), rows, cols, layout.desc()};
    const ModuleBase::MatrixBlock<Complex> s_mat{s.data(), rows, cols, layout.desc()};
    for (const bool tensor_lapack : {false, true})
    {
        // Thin and empty local blocks exercise the distributed solve.
        if (tensor_lapack && block != 1) { continue; }
        const char* kernel = tensor_lapack ? "Tensor/LAPACK" : "ScaLAPACK";
        SCOPED_TRACE(kernel);
        const module_rt::EdmBackend backend = tensor_lapack ? module_rt::EdmBackend::TensorCPU
                                                            : module_rt::EdmBackend::Distributed;
        module_rt::EdmSolver solver(layout, backend);
        const ModuleBase::ComplexMatrix& edmk = solver.cal_edm_k(h_mat, s_mat, dmk.data());
        EXPECT_EQ(edmk.nr, ncol);
        EXPECT_EQ(edmk.nc, nrow);
        for (int col = 0; col < ncol; ++col)
        {
            const int j = layout.icglb(col);
            for (int row = 0; row < nrow; ++row)
            {
                const int i = layout.irglb(row);
                const Complex reference = expected[i * 4 + j];
                EXPECT_NEAR(edmk(col, row).real(), reference.real(), 1e-12);
                EXPECT_NEAR(edmk(col, row).imag(), reference.imag(), 1e-12);
            }
        }
        EXPECT_EQ(h, original_h);
        EXPECT_EQ(s, original_s);
        EXPECT_EQ(dmk, original_dmk);
    }
}

void check_diagonal_overlap(const MPI_Comm comm)
{
    Matrix h{};
    Matrix s{};
    Matrix dmk{};
    Matrix expected{};
    for (int i = 0; i < 4; ++i)
    {
        for (int j = 0; j < 4; ++j)
        {
            const int index = i * 4 + j;
            const double real = i + j + 1;
            const double imag = i - j;
            h[index] = Complex(real, imag);
            // S = 2I, D = diag(1,2,3,4): X_ij = H_ij * D_jj / 2.
            expected[index] = h[index] * (j + 1.0) / 2.0;
            if (i == j)
            {
                s[index] = 2.0;
                dmk[index] = i + 1;
            }
        }
    }
    check_edm(comm, h, s, dmk, expected, 1);
}

void check_noncommuting_overlap(const MPI_Comm comm, int block)
{
    const Matrix h = {{
        {1, 0}, {2, -1}, {3, -2}, {4, -3},
        {2, 1}, {3, 0}, {4, -1}, {5, -2},
        {3, 2}, {4, 1}, {5, 0}, {6, -1},
        {4, 3}, {5, 2}, {6, 1}, {7, 0}
    }};
    // S = I + u*u^dagger, u = (1,i,0,0): eigenvalues 3,1,1,1.
    // S^-1 = I - u*u^dagger/3, and H*S^-1 != S^-1*H.
    const Matrix s = {{
        {2, 0}, {0, -1}, {0, 0}, {0, 0},
        {0, 1}, {2, 0}, {0, 0}, {0, 0},
        {0, 0}, {0, 0}, {1, 0}, {0, 0},
        {0, 0}, {0, 0}, {0, 0}, {1, 0}
    }};
    const Matrix dmk = {{
        {4, 0}, {0, 1}, {1, 0}, {0, 0},
        {0, -1}, {5, 0}, {0, 0}, {1, 0},
        {1, 0}, {0, 0}, {6, 0}, {0, -1},
        {0, 0}, {1, 0}, {0, 1}, {7, 0}
    }};
    // Independently expanded with the analytic inverse above:
    // 3X = M H P, where M = 3 S^-1.
    Matrix expected = {{
        {12, 4}, {28, 5}, {44, 12}, {74, -13},
        {20, -6}, {31, -14}, {48, -22}, {49, -64},
        {54, 12}, {72, 21}, {102, 24}, {138, -33},
        {72, 24}, {87, 42}, {120, 48}, {165, -12}
    }};
    for (Complex& value : expected)
    {
        value /= 3.0;
    }
    check_edm(comm, h, s, dmk, expected, block);
}
} // namespace

TEST(EdmTddft, ComplexMatricesInSuppliedLayout)
{
    check_diagonal_overlap(MPI_COMM_WORLD);
}

TEST(EdmTddft, NoncommutingOverlap)
{
    check_noncommuting_overlap(MPI_COMM_WORLD, 1);
}

TEST(EdmTddft, DirectedKetForceFromPropagatedState)
{
    // Two orbitals. S_12 = 1/2, H_21 = 1+i, occupied state c = (1,0).
    // S^-1 H c = (-2/3,4/3) * (1+i). Only the first ket column of X is nonzero.
    Parallel_Blkcyclic layout;
    layout.init(2, 2, 1, MPI_COMM_WORLD, false);
    const std::size_t rows = layout.nrloc();
    const std::size_t cols = layout.ncloc();
    std::vector<Complex> h(layout.size());
    std::vector<Complex> s(layout.size());
    std::vector<Complex> dmk(layout.size());
    for (int col = 0; col < layout.ncloc(); ++col)
    {
        const int j = layout.icglb(col);
        for (int row = 0; row < layout.nrloc(); ++row)
        {
            const int i = layout.irglb(row);
            const std::size_t index = col * rows + row;
            h[index] = i == j ? Complex{} : Complex(1., i - j);
            s[index] = i == j ? 1. : 0.5;
            dmk[index] = i == 0 && j == 0 ? 1. : 0.;
        }
    }
    const ModuleBase::MatrixBlock<Complex> hk{h.data(), rows, cols, layout.desc()};
    const ModuleBase::MatrixBlock<Complex> sk{s.data(), rows, cols, layout.desc()};
    const ModuleBase::CommunicationDomain world = ModuleBase::world_comm_domain();
    module_rt::EdmSolver distributed(layout, module_rt::EdmBackend::Distributed);
    const ModuleBase::ComplexMatrix& x = distributed.cal_edm_k(hk, sk, dmk.data());
    // The gathered tensor path must also return the full, unsymmetrized product.
    module_rt::EdmSolver tensor(layout, module_rt::EdmBackend::TensorCPU);
    const ModuleBase::ComplexMatrix& tensor_x = tensor.cal_edm_k(hk, sk, dmk.data());
    for (std::size_t i = 0; i < layout.size(); ++i)
    {
        EXPECT_NEAR(std::abs(x.c[i] - tensor_x.c[i]), 0., 1.e-12);
    }
    // B_21 = 1+2i and B_12 = -conj(B_21) belong to different atoms.
    double force[2] = {};
    for (int col = 0; col < layout.ncloc(); ++col)
    {
        const int j = layout.icglb(col);
        for (int row = 0; row < layout.nrloc(); ++row)
        {
            const int i = layout.irglb(row);
            if (i != j)
            {
                const Complex derivative(i - j, 2.);
                force[j] += 2. * (std::conj(x(col, row)) * derivative).real();
            }
        }
    }
    world.sum(force, 2);
    // Direct wave-function expression gives 2 Re[(S^-1 H c)^H B_I c] = (8,0).
    EXPECT_NEAR(force[0], 8., 1.e-12);
    EXPECT_NEAR(force[1], 0., 1.e-12);
}

namespace
{
void check_hybrid_product(module_rt::EdmBackend backend)
{
    // Non-Hermitian H mimics the hybrid field. S = diag(2,3), P = I.
    Parallel_Blkcyclic layout;
    layout.init(2, 2, 1, MPI_COMM_WORLD, false);
    const std::size_t rows = layout.nrloc();
    const std::size_t cols = layout.ncloc();
    std::vector<Complex> h(layout.size());
    std::vector<Complex> s(layout.size());
    std::vector<Complex> dmk(layout.size());
    for (int col = 0; col < layout.ncloc(); ++col)
    {
        const int j = layout.icglb(col);
        for (int row = 0; row < layout.nrloc(); ++row)
        {
            const int i = layout.irglb(row);
            const std::size_t index = col * rows + row;
            h[index] = Complex(2 + i, j - i);
            s[index] = i == j ? 2. + i : 0.;
            dmk[index] = i == j ? 1. : 0.;
        }
    }
    const ModuleBase::MatrixBlock<Complex> hk{h.data(), rows, cols, layout.desc()};
    const ModuleBase::MatrixBlock<Complex> sk{s.data(), rows, cols, layout.desc()};
    module_rt::EdmSolver solver(layout, backend);
    const ModuleBase::ComplexMatrix& x = solver.cal_edm_k(hk, sk, dmk.data());
    for (int col = 0; col < layout.ncloc(); ++col)
    {
        for (int row = 0; row < layout.nrloc(); ++row)
        {
            const int i = layout.irglb(row);
            const int j = layout.icglb(col);
            const double factor = 1. / (2 + i);
            const Complex expected(1., (j - i) * factor);
            EXPECT_NEAR(std::abs(x(col, row) - expected), 0., 1.e-12);
        }
    }

    // A second k-point must replace all three inputs, including the overwritten LU factors.
    // H' = 2H, S' = 3S, P' = diag(2, 3).
    const Complex* storage = x.c;
    for (int col = 0; col < layout.ncloc(); ++col)
    {
        const int j = layout.icglb(col);
        for (int row = 0; row < layout.nrloc(); ++row)
        {
            const std::size_t index = col * rows + row;
            h[index] *= 2.;
            s[index] *= 3.;
            dmk[index] *= 2. + j;
        }
    }
    const ModuleBase::ComplexMatrix& next = solver.cal_edm_k(hk, sk, dmk.data());
    EXPECT_EQ(storage, next.c);
    for (int col = 0; col < layout.ncloc(); ++col)
    {
        const int j = layout.icglb(col);
        for (int row = 0; row < layout.nrloc(); ++row)
        {
            const int i = layout.irglb(row);
            const Complex expected = Complex(1., (j - i) / (2. + i)) * (2. * (2. + j) / 3.);
            EXPECT_NEAR(std::abs(next(col, row) - expected), 0., 1.e-12);
        }
    }
}
} // namespace

TEST(EdmTddft, HybridFullProduct)
{
    check_hybrid_product(module_rt::EdmBackend::Distributed);
    check_hybrid_product(module_rt::EdmBackend::TensorCPU);
}

#ifdef __CUDA
TEST(EdmTddft, CudaFullProduct)
{
    const ModuleBase::CommunicationDomain world = ModuleBase::world_comm_domain();
    int count = 0;
    const cudaError_t status = cudaGetDeviceCount(&count);
    const int unavailable = status != cudaSuccess || count == 0;
    if (world.max(unavailable))
    {
        GTEST_SKIP() << "CUDA device unavailable on at least one rank";
    }
    // This standalone test bypasses Driver::init_hardware and finalize_hardware.
    struct GpuHandles
    {
        GpuHandles()
        {
            base::utils::init_blas_handle();
            base::utils::init_cusolver_handle();
        }
        ~GpuHandles()
        {
            base::utils::delete_cusolver_handle();
            base::utils::delete_blas_handle();
        }
    } handles;
    check_hybrid_product(module_rt::EdmBackend::TensorGPU);
}
#endif

TEST(EdmTddft, ThinAndEmptyLocalBlocks)
{
    // On the registered 2x2 grid, block 3 gives one-column owners.
    // With block 4 a process row and a process column own no entries.
    check_noncommuting_overlap(MPI_COMM_WORLD, 3);
    check_noncommuting_overlap(MPI_COMM_WORLD, 4);
}

TEST(EdmTddft, SubcommunicatorRoots)
{
    MPICommGroup groups(MPI_COMM_WORLD);
    if (groups.gsize != 4)
    {
        GTEST_SKIP() << "The subgroup case uses the existing four-rank test registration.";
    }
    groups.divide_group_comm(2, true);
    if (groups.my_group == 1 && groups.rank_in_group == 0)
    {
        EXPECT_NE(groups.grank, 0);
    }
    // Each helper destroys its BLACS layout before groups frees the communicator.
    check_diagonal_overlap(groups.group_comm);
    check_noncommuting_overlap(groups.group_comm, 1);
}

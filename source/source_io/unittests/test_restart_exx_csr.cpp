#include "gtest/gtest.h"

#include "source_base/global_variable.h"
#include "source_base/module_out/csr_reader.h"
#include "source_base/parallel_blkcyc.h"
#include "source_basis/module_ao/parallel_orbitals.h"
#include "source_io/module_hs/restart_exx_csr.h"

#ifdef __MPI
#include <mpi.h>
#endif

#include <complex>
#include <cstdio>
#include <map>
#include <string>
#include <vector>

namespace
{
void init_unitcell_for_ri(UnitCell& ucell)
{
    ucell.ntype = 1;
    ucell.nat = 1;
    ucell.atoms = new Atom[1];
    ucell.set_atom_flag = true;
    ucell.atoms[0].na = 1;
    ucell.atoms[0].nw = 2;
    ucell.atoms[0].stapos_wf = 0;
    ucell.iat2it = {0};
    ucell.iat2ia = {0};
}

/// Two atoms with one spatial orbital each, non-collinear (npol = 2).
void init_noncollinear_unitcell(UnitCell& ucell)
{
    ucell.ntype = 1;
    ucell.nat = 2;
    ucell.atoms = new Atom[1];
    ucell.set_atom_flag = true;
    ucell.atoms[0].na = 2;
    ucell.atoms[0].nw = 1;
    ucell.atoms[0].stapos_wf = 0;
    ucell.atoms[0].taud.resize(2);
    ucell.iat2it = {0, 0};
    ucell.iat2ia = {0, 1};
    // Spinor start indices; also sets npol = 2.
    ucell.set_iat2iwt_for_test({0, 2}, 2);
}

/// One atom with two spatial orbitals, collinear (npol = 1).
void init_single_atom_unitcell(UnitCell& ucell)
{
    ucell.ntype = 1;
    ucell.nat = 1;
    ucell.atoms = new Atom[1];
    ucell.set_atom_flag = true;
    ucell.atoms[0].na = 1;
    ucell.atoms[0].nw = 2;
    ucell.atoms[0].stapos_wf = 0;
    ucell.atoms[0].taud.resize(1);
    ucell.iat2it = {0};
    ucell.iat2ia = {0};
    ucell.set_iat2iwt_for_test({0}, 1);
}

/// One 1x1 tensor per atom pair at R = (0, 0, 0), with spin-dependent values.
std::map<int, std::map<ModuleIO::TAC, RI::Tensor<double>>> make_hexxs_spin(const int ispin)
{
    std::map<int, std::map<ModuleIO::TAC, RI::Tensor<double>>> Hexxs;
    for (int iat1 = 0; iat1 < 2; ++iat1)
    {
        for (int iat2 = 0; iat2 < 2; ++iat2)
        {
            RI::Tensor<double> tensor({1, 1});
            tensor(0, 0) = 1.0 + 10.0 * ispin + 2.0 * iat1 + iat2;
            Hexxs[iat1][{iat2, ModuleIO::TC{0, 0, 0}}] = tensor;
        }
    }
    return Hexxs;
}

std::complex<double> expected_spin_value(const int ispin, const int iat1, const int iat2)
{
    const double real = 1.0 + 10.0 * ispin + 2.0 * iat1 + iat2;
    const double imag = 0.5 + ispin + 0.25 * iat1 - 0.5 * iat2;
    return std::complex<double>(real, imag);
}

/// Distributed input: each rank only holds the atom-pair tensors owned by its
/// spinor rows/columns, as in the production EXX restart path. A writer that
/// selects owners with spatial indices then drops the entries entirely.
std::map<int, std::map<ModuleIO::TAC, RI::Tensor<std::complex<double>>>> make_hexxs_spin_complex_local(
    const int ispin, const Parallel_Blkcyclic& layout, const int rank)
{
    std::map<int, std::map<ModuleIO::TAC, RI::Tensor<std::complex<double>>>> Hexxs;
    for (int iat1 = 0; iat1 < 2; ++iat1)
    {
        for (int iat2 = 0; iat2 < 2; ++iat2)
        {
            const int owner_row = 2 * iat1 + ispin / 2;
            const int owner_col = 2 * iat2 + ispin % 2;
            if (layout.owner_processor(owner_row, owner_col) != rank)
            {
                continue;
            }
            RI::Tensor<std::complex<double>> tensor({1, 1});
            tensor(0, 0) = expected_spin_value(ispin, iat1, iat2);
            Hexxs[iat1][{iat2, ModuleIO::TC{0, 0, 0}}] = tensor;
        }
    }
    return Hexxs;
}
} // namespace

/// Shared fixture for the MPI regressions. MPI initialization and cleanup come
/// from the common test entry point (source_base/test/mpi_test_main.cpp); the
/// fixture only records the rank and keeps the sparse-output rank consistent
/// with the distributed layout.
class RestartExxCsrMpi : public ::testing::Test
{
  protected:
    void SetUp() override
    {
#ifdef __MPI
        MPI_Comm_rank(MPI_COMM_WORLD, &rank_);
        MPI_Comm_size(MPI_COMM_WORLD, &size_);
#endif
        GlobalV::DRANK = rank_;
    }

    int rank_ = 0;
    int size_ = 1;
};

TEST(RestartExxCsr, CalculateRITensorSparseDropsBelowThresholdEntries)
{
    UnitCell ucell;
    init_unitcell_for_ri(ucell);

    RI::Tensor<double> matrix({2, 2});
    matrix(0, 0) = 1.0;
    matrix(0, 1) = 1e-12;
    matrix(1, 0) = 0.0;
    matrix(1, 1) = -2.0;

    std::map<int, std::map<ModuleIO::TAC, RI::Tensor<double>>> Hexxs;
    Hexxs[0][ModuleIO::TAC{0, ModuleIO::TC{0, 0, 0}}] = matrix;

    Parallel_Blkcyclic layout;
    layout.set_serial(2, 2);

    const std::map<Abfs::Vector3_Order<int>, std::map<size_t, std::map<size_t, double>>> sparse = ModuleIO::calculate_RI_Tensor_sparse(1e-10, Hexxs, ucell, layout, 0);

    const Abfs::Vector3_Order<int> r_vector(0, 0, 0);
    ASSERT_EQ(sparse.count(r_vector), 1);
    const std::map<std::size_t, std::map<std::size_t, double>>& block = sparse.at(r_vector);
    ASSERT_EQ(block.count(0), 1);
    EXPECT_EQ(block.at(0).count(0), 1);
    EXPECT_EQ(block.at(0).at(0), 1.0);
    EXPECT_EQ(block.at(0).count(1), 0);
    ASSERT_EQ(block.count(1), 1);
    EXPECT_EQ(block.at(1).count(0), 0);
    EXPECT_EQ(block.at(1).count(1), 1);
    EXPECT_EQ(block.at(1).at(1), -2.0);
}

/// Non-collinear Hexxs carries four spin components. Ownership must be decided
/// on the full spinor indices, otherwise the spin-down blocks are handed to a
/// rank that does not own those rows and the restart matrix loses elements.
TEST_F(RestartExxCsrMpi, NonCollinearOwnershipUsesFullSpinorIndices)
{
#ifndef __MPI
    GTEST_SKIP() << "MPI support is required.";
#else
    if (size_ != 2)
    {
        GTEST_SKIP() << "This test requires exactly two MPI ranks.";
    }

    UnitCell ucell;
    init_noncollinear_unitcell(ucell);
    ASSERT_EQ(ucell.get_npol(), 2);

    Parallel_Orbitals pv;
    // A 2x1 process grid splits the four spinor rows across the ranks, so
    // selecting the owner with the spatial row would give a spin-down element
    // to the rank that owns the wrong spinor row.
    ASSERT_EQ(pv.para_2d().init(4, 4, 1, MPI_COMM_WORLD, true), 0);
    pv.set_atomic_trace(ucell.get_iat2iwt(), ucell.nat, 4);
    const Parallel_Blkcyclic& layout = pv.para_2d();

    const Abfs::Vector3_Order<int> r_vector(0, 0, 0);
    for (int is = 0; is < 4; ++is)
    {
        const std::map<int, std::map<ModuleIO::TAC, RI::Tensor<double>>> Hexxs = make_hexxs_spin(is);
        const auto local = ModuleIO::calculate_RI_Tensor_sparse(1e-10, Hexxs, ucell, layout, is);

        for (int iat1 = 0; iat1 < 2; ++iat1)
        {
            for (int iat2 = 0; iat2 < 2; ++iat2)
            {
                const int owner_row = 2 * iat1 + is / 2;
                const int owner_col = 2 * iat2 + is % 2;
                const bool kept = local.count(r_vector) != 0
                    && local.at(r_vector).count(iat1) != 0
                    && local.at(r_vector).at(iat1).count(iat2) != 0;
                EXPECT_EQ(kept, layout.owner_processor(owner_row, owner_col) == rank_)
                    << "spin " << is << " spatial (" << iat1 << "," << iat2 << ")";
                if (kept)
                {
                    EXPECT_DOUBLE_EQ(local.at(r_vector).at(iat1).at(iat2),
                                     1.0 + 10.0 * is + 2.0 * iat1 + iat2);
                }
            }
        }
    }
#endif
}

/// R sets differ across ranks when the atom blocks are distributed. The writer
/// must synchronize them before the per-R collectives, otherwise the reduced
/// counts and values are misaligned or the collectives abort.
TEST_F(RestartExxCsrMpi, DisjointRCoordinateSetsAreSynchronized)
{
#ifndef __MPI
    GTEST_SKIP() << "MPI support is required.";
#else
    if (size_ != 2)
    {
        GTEST_SKIP() << "This test requires exactly two MPI ranks.";
    }

    UnitCell ucell;
    init_single_atom_unitcell(ucell);

    Parallel_Orbitals pv;
    // Serial matrix layout: this regression isolates the R-set synchronization,
    // while the non-collinear ownership case above covers the distributed grid.
    pv.para_2d().set_serial(2, 2);
    pv.set_atomic_trace(ucell.get_iat2iwt(), ucell.nat, 2);

    // Each rank contributes a different R block, so all_R_coor differs before
    // the synchronization inside write_Hexxs_csr.
    const int r_shift = rank_;
    RI::Tensor<double> matrix({2, 2});
    matrix(0, 0) = 1.0 + 10.0 * rank_;
    matrix(1, 1) = 2.0 + 10.0 * rank_;
    std::vector<std::map<int, std::map<ModuleIO::TAC, RI::Tensor<double>>>> Hexxs(1);
    Hexxs[0][0][{0, ModuleIO::TC{r_shift, 0, 0}}] = matrix;

    const std::string path = testing::TempDir() + "hrs1_exx.csr";
    if (rank_ == 0)
    {
        std::remove(path.c_str());
    }
    MPI_Barrier(MPI_COMM_WORLD);

    ModuleIO::write_Hexxs_csr(testing::TempDir(), ucell, Hexxs, -0.5, 8, -1, 0, pv);
    MPI_Barrier(MPI_COMM_WORLD);

    if (rank_ == 0)
    {
        ModuleIO::csrFileReader<double> csr(path);
        EXPECT_EQ(csr.getMatrixDimension(), 2);
        ASSERT_EQ(csr.getNumberOfR(), 2);
        EXPECT_NE(csr.getDescription().find("E_exx = -0.5"), std::string::npos);

        const ModuleIO::SparseMatrix<double> r0 = csr.getMatrix(0, 0, 0);
        EXPECT_NEAR(r0(0, 0), 1.0, 1e-12);
        EXPECT_NEAR(r0(1, 1), 2.0, 1e-12);

        const ModuleIO::SparseMatrix<double> r1 = csr.getMatrix(1, 0, 0);
        EXPECT_NEAR(r1(0, 0), 11.0, 1e-12);
        EXPECT_NEAR(r1(1, 1), 12.0, 1e-12);

        std::remove(path.c_str());
    }
    MPI_Barrier(MPI_COMM_WORLD);
#endif
}

/// Local R-set sizes differ: rank 0 contributes R = (0,0,0) and (1,0,0),
/// rank 1 contributes only R = (0,0,0). The shared block combines the two
/// ranks' complementary elements, while the block missing on rank 1 must still
/// be written with rank 0's values.
TEST_F(RestartExxCsrMpi, UnequalLocalRSetSizesAreSynchronized)
{
#ifndef __MPI
    GTEST_SKIP() << "MPI support is required.";
#else
    if (size_ != 2)
    {
        GTEST_SKIP() << "This test requires exactly two MPI ranks.";
    }

    UnitCell ucell;
    init_single_atom_unitcell(ucell);

    Parallel_Orbitals pv;
    pv.para_2d().set_serial(2, 2);
    pv.set_atomic_trace(ucell.get_iat2iwt(), ucell.nat, 2);

    std::vector<std::map<int, std::map<ModuleIO::TAC, RI::Tensor<double>>>> Hexxs(1);
    // Each matrix element has a unique contributing rank, as guaranteed by the
    // production ownership filter; duplicated contributions would be summed.
    RI::Tensor<double> shared({2, 2});
    if (rank_ == 0)
    {
        shared(0, 0) = 1.0;
    }
    else
    {
        shared(1, 1) = 20.0;
    }
    Hexxs[0][0][{0, ModuleIO::TC{0, 0, 0}}] = shared;
    if (rank_ == 0)
    {
        RI::Tensor<double> extra({2, 2});
        extra(0, 0) = 3.0;
        extra(1, 1) = 4.0;
        Hexxs[0][0][{0, ModuleIO::TC{1, 0, 0}}] = extra;
    }

    const std::string path = testing::TempDir() + "hrs1_exx.csr";
    if (rank_ == 0)
    {
        std::remove(path.c_str());
    }
    MPI_Barrier(MPI_COMM_WORLD);

    ModuleIO::write_Hexxs_csr(testing::TempDir(), ucell, Hexxs, -0.5, 8, -1, 0, pv);
    MPI_Barrier(MPI_COMM_WORLD);

    if (rank_ == 0)
    {
        ModuleIO::csrFileReader<double> csr(path);
        EXPECT_EQ(csr.getMatrixDimension(), 2);
        ASSERT_EQ(csr.getNumberOfR(), 2);

        const ModuleIO::SparseMatrix<double> r0 = csr.getMatrix(0, 0, 0);
        EXPECT_NEAR(r0(0, 0), 1.0, 1e-12);
        EXPECT_NEAR(r0(1, 1), 20.0, 1e-12);

        const ModuleIO::SparseMatrix<double> r1 = csr.getMatrix(1, 0, 0);
        EXPECT_NEAR(r1(0, 0), 3.0, 1e-12);
        EXPECT_NEAR(r1(1, 1), 4.0, 1e-12);

        std::remove(path.c_str());
    }
    MPI_Barrier(MPI_COMM_WORLD);
#endif
}

/// The writing rank has an empty local R set while rank 1 owns the only block.
/// The global union must still contain R = (2,0,0), and the empty rank must
/// contribute zeros rather than shifting the reduction positions.
TEST_F(RestartExxCsrMpi, EmptyLocalRSetIsSynchronized)
{
#ifndef __MPI
    GTEST_SKIP() << "MPI support is required.";
#else
    if (size_ != 2)
    {
        GTEST_SKIP() << "This test requires exactly two MPI ranks.";
    }

    UnitCell ucell;
    init_single_atom_unitcell(ucell);

    Parallel_Orbitals pv;
    pv.para_2d().set_serial(2, 2);
    pv.set_atomic_trace(ucell.get_iat2iwt(), ucell.nat, 2);

    std::vector<std::map<int, std::map<ModuleIO::TAC, RI::Tensor<double>>>> Hexxs(1);
    if (rank_ == 1)
    {
        RI::Tensor<double> matrix({2, 2});
        matrix(0, 0) = 7.0;
        matrix(1, 1) = 8.0;
        Hexxs[0][0][{0, ModuleIO::TC{2, 0, 0}}] = matrix;
    }

    const std::string path = testing::TempDir() + "hrs1_exx.csr";
    if (rank_ == 0)
    {
        std::remove(path.c_str());
    }
    MPI_Barrier(MPI_COMM_WORLD);

    ModuleIO::write_Hexxs_csr(testing::TempDir(), ucell, Hexxs, -0.5, 8, -1, 0, pv);
    MPI_Barrier(MPI_COMM_WORLD);

    if (rank_ == 0)
    {
        ModuleIO::csrFileReader<double> csr(path);
        EXPECT_EQ(csr.getMatrixDimension(), 2);
        ASSERT_EQ(csr.getNumberOfR(), 1);

        const ModuleIO::SparseMatrix<double> block = csr.getMatrix(2, 0, 0);
        EXPECT_NEAR(block(0, 0), 7.0, 1e-12);
        EXPECT_NEAR(block(1, 1), 8.0, 1e-12);

        std::remove(path.c_str());
    }
    MPI_Barrier(MPI_COMM_WORLD);
#endif
}

/// Full nspin = 4 write/read round trip on a distributed grid. The four spin
/// components (including the off-diagonal ones) are written to hrs1..hrs4 and
/// read back; every spatial entry must survive exactly once with its original
/// value, which is what the reported 26-to-17 nnz loss violated.
TEST_F(RestartExxCsrMpi, NonCollinearCsrRoundTrip)
{
#ifndef __MPI
    GTEST_SKIP() << "MPI support is required.";
#else
    if (size_ != 4)
    {
        GTEST_SKIP() << "This test requires exactly four MPI ranks.";
    }

    UnitCell ucell;
    init_noncollinear_unitcell(ucell);
    ASSERT_EQ(ucell.get_npol(), 2);

    Parallel_Orbitals pv;
    // 2x2 process grid over the four spinor rows/columns.
    ASSERT_EQ(pv.para_2d().init(4, 4, 1, MPI_COMM_WORLD, true), 0);
    pv.set_atomic_trace(ucell.get_iat2iwt(), ucell.nat, 4);

    std::vector<std::map<int, std::map<ModuleIO::TAC, RI::Tensor<std::complex<double>>>>> Hexxs(4);
    for (int is = 0; is < 4; ++is)
    {
        Hexxs[is] = make_hexxs_spin_complex_local(is, pv.para_2d(), rank_);
    }

    if (rank_ == 0)
    {
        for (int is = 0; is < 4; ++is)
        {
            const std::string path = testing::TempDir() + "hrs" + std::to_string(is + 1) + "_exx.csr";
            std::remove(path.c_str());
        }
    }
    MPI_Barrier(MPI_COMM_WORLD);

    ModuleIO::write_Hexxs_csr(testing::TempDir(), ucell, Hexxs, -0.25, 8, -1, 0, pv);
    MPI_Barrier(MPI_COMM_WORLD);

    if (rank_ == 0)
    {
        for (int is = 0; is < 4; ++is)
        {
            const std::string path = testing::TempDir() + "hrs" + std::to_string(is + 1) + "_exx.csr";
            ModuleIO::csrFileReader<std::complex<double>> csr(path);
            EXPECT_EQ(csr.getMatrixDimension(), 4) << "component " << is;
            ASSERT_EQ(csr.getNumberOfR(), 1) << "component " << is;

            const ModuleIO::SparseMatrix<std::complex<double>> block = csr.getMatrix(0, 0, 0);
            int nnz = 0;
            for (int iat1 = 0; iat1 < 2; ++iat1)
            {
                for (int iat2 = 0; iat2 < 2; ++iat2)
                {
                    const std::complex<double> value = block(iat1, iat2);
                    const std::complex<double> expected = expected_spin_value(is, iat1, iat2);
                    EXPECT_NEAR(value.real(), expected.real(), 1e-12)
                        << "component " << is << " spatial (" << iat1 << "," << iat2 << ")";
                    EXPECT_NEAR(value.imag(), expected.imag(), 1e-12)
                        << "component " << is << " spatial (" << iat1 << "," << iat2 << ")";
                    if (std::abs(value) > 1e-12)
                    {
                        ++nnz;
                    }
                }
            }
            EXPECT_EQ(nnz, 4) << "component " << is;
            std::remove(path.c_str());
        }
    }
    MPI_Barrier(MPI_COMM_WORLD);
#endif
}

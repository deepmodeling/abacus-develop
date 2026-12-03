#include "source_cell/unitcell.h"
#include "source_base/basis_flattened_indexing.h"
#include "source_base/parallel_common.h"
#include "source_base/parallel_global.h"
#include "source_base/module_out/sparse_matrix.h"
#include "source_hamilt/module_hcontainer/hcontainer.h"
#include "source_hamilt/module_hcontainer/output_hcontainer.h"
#include "tmp_mocks.h"
#include <complex>
#include <sstream>
#include <vector>

#include "gmock/gmock.h"
#include "gtest/gtest.h"

/************************************************
 *  unit test of output_hcontainer.cpp
 ***********************************************/

/**
 * - Tested Functions:
 * - write()
 * - write the matrices of all R vectors to the output stream
 * - write(int rx_in, int ry_in, int rz_in)
 * - write the matrix of a single R vector to the output stream
 * - write_single_R(int rx, int ry, int rz)
 * - write the matrix of a single R vector to the output stream
 */

class OutputHContainerTest : public testing::Test
{
  protected:
    UnitCell ucell;
    std::string output;
    void SetUp() override
    {
        ucell.ntype = 1;
        ucell.nat = 2;
        ucell.atoms = new Atom[ucell.ntype];
        ucell.iat2it.resize(ucell.nat);
        ucell.iat2ia.resize(ucell.nat);
        for (int iat = 0; iat < ucell.nat; iat++)
        {
            ucell.iat2ia[iat] = iat;
            ucell.iat2it[iat] = 0;
        }
        ucell.atoms[0].na = 2;
        ucell.atoms[0].nw = 2;
        ucell.iwt2iat.resize(4);
        ucell.iwt2iw.resize(4);
        ucell.itia2iat.create(ucell.ntype, ucell.nat);
        ucell.set_iat2iwt(1);
        ucell.itia2iat(0, 0) = 0;
        ucell.itia2iat(0, 1) = 1;
        ucell.iwt2iat[0] = 0;
        ucell.iwt2iat[1] = 0;
        ucell.iwt2iat[2] = 1;
        ucell.iwt2iat[3] = 1;
        ucell.iwt2iw[0] = 0;
        ucell.iwt2iw[1] = 1;
        ucell.iwt2iw[2] = 0;
        ucell.iwt2iw[3] = 1;
    }
    void TearDown() override { delete[] ucell.atoms; }
};

TEST_F(OutputHContainerTest, Write)
{
    Parallel_Orbitals ParaV;
    ParaV.atom_begin_row.resize(3);
    ParaV.atom_begin_col.resize(3);
    for (int i = 0; i < 3; i++)
    {
        ParaV.atom_begin_row[i] = i * 2;
        ParaV.atom_begin_col[i] = i * 2;
    }
    std::ofstream ofs("output_hcontainer.log");
    ParaV.para_2d().set_serial(4, 4);
    // std::cout << "ParaV.irloc = " << ParaV.irloc(0) << " " << ParaV.irloc(1) << " "
    //           << ParaV.irloc(2) << " " << ParaV.irloc(3) << std::endl;
    // std::cout << "ParaV.icloc = " << ParaV.icloc(0) << " " << ParaV.icloc(1) << " "
    //           << ParaV.icloc(2) << " " << ParaV.icloc(3) << std::endl;
    ofs.close();
    remove("output_hcontainer.log");
    hamilt::HContainer<double> HR(&ParaV);
    double correct_array[16] = {1, 2, 0, 4, 5, 0, 7, 0, 3, 0, 5, 6, 7, 8, 0, 10};
    double correct_array1[16] = {1, 2, 0, 4, 5, 0, 7, 0, 3, 0, 5, 6, 7, 8, 0, 10};
    // correct_array represent a matrix of
    // 1 2 0 4
    // 5 0 7 0
    // 3 0 5 6
    // 7 8 0 10
    double test_data[8] = {0, 4, 7, 0, 5, 6, 0, 10};
    hamilt::AtomPair<double> ap1(0, 1, 0, 1, 1, &ParaV, &test_data[0]);
    hamilt::AtomPair<double> ap2(1, 1, 0, 0, 0, &ParaV, &test_data[4]);
    HR.insert_pair(ap1);
    HR.insert_pair(ap2);
    for (int ir = 0; ir < HR.size_R_loop(); ++ir)
    {
        int rx, ry, rz;
        HR.loop_R(ir, rx, ry, rz);
        HR.fix_R(rx, ry, rz);
        // std::cout << "rx = " << rx << " ry = " << ry << " rz = " << rz << std::endl;
        for (int iap = 0; iap < HR.size_atom_pairs(); ++iap)
        {
            hamilt::AtomPair<double> &tmp_ap = HR.get_atom_pair(iap);
            const int r_index = tmp_ap.find_R(rx, ry, rz);
            if (r_index < 0)
            {
                continue;
            }
            if (rx == 0 && ry == 1 && rz == 1)
            {
                EXPECT_DOUBLE_EQ(tmp_ap.get_value(r_index, 0, 0), 0);
                EXPECT_DOUBLE_EQ(tmp_ap.get_value(r_index, 0, 1), 4);
                EXPECT_DOUBLE_EQ(tmp_ap.get_value(r_index, 1, 0), 7);
                EXPECT_DOUBLE_EQ(tmp_ap.get_value(r_index, 1, 1), 0);
                EXPECT_DOUBLE_EQ(std::get<0>(tmp_ap.get_matrix_values(r_index))[0], 0);
                EXPECT_DOUBLE_EQ(std::get<0>(tmp_ap.get_matrix_values(r_index))[1], 2);
                EXPECT_DOUBLE_EQ(std::get<0>(tmp_ap.get_matrix_values(r_index))[2], 2);
                EXPECT_DOUBLE_EQ(std::get<0>(tmp_ap.get_matrix_values(r_index))[3], 2);
            }
            else if (rx == 0 && ry == 0 && rz == 0)
            {
                EXPECT_DOUBLE_EQ(tmp_ap.get_value(r_index, 0, 0), 5);
                EXPECT_DOUBLE_EQ(tmp_ap.get_value(r_index, 0, 1), 6);
                EXPECT_DOUBLE_EQ(tmp_ap.get_value(r_index, 1, 0), 0);
                EXPECT_DOUBLE_EQ(tmp_ap.get_value(r_index, 1, 1), 10);
                EXPECT_DOUBLE_EQ(std::get<0>(tmp_ap.get_matrix_values(r_index))[0], 2);
                EXPECT_DOUBLE_EQ(std::get<0>(tmp_ap.get_matrix_values(r_index))[1], 2);
                EXPECT_DOUBLE_EQ(std::get<0>(tmp_ap.get_matrix_values(r_index))[2], 2);
                EXPECT_DOUBLE_EQ(std::get<0>(tmp_ap.get_matrix_values(r_index))[3], 2);
            }
        }
        HR.unfix_R();
    }
    double sparse_threshold = 0.1;
    const double unit_conversion = 1.0;
    hamilt::Output_HContainer<double> output_HR(&HR, std::cout, unit_conversion, sparse_threshold, 2);
    // the first R
    testing::internal::CaptureStdout();
    output_HR.write(0, 1, 1);
    output = testing::internal::GetCapturedStdout();
    EXPECT_THAT(output, testing::HasSubstr("0 1 1 2"));
    EXPECT_THAT(output, testing::HasSubstr(" 4.00e+00 7.00e+00"));
    EXPECT_THAT(output, testing::HasSubstr(" 3 2"));
    EXPECT_THAT(output, testing::HasSubstr(" 0 1 2 2 2"));
    // the second R
    testing::internal::CaptureStdout();
    output_HR.write(0, 0, 0);
    output = testing::internal::GetCapturedStdout();
    EXPECT_THAT(output, testing::HasSubstr("0 0 0 3"));
    EXPECT_THAT(output, testing::HasSubstr(" 5.00e+00 6.00e+00 1.00e+01"));
    EXPECT_THAT(output, testing::HasSubstr(" 2 3 3"));
    EXPECT_THAT(output, testing::HasSubstr(" 0 0 0 2 3"));
    // output all R
    testing::internal::CaptureStdout();
    output_HR.write();
    output = testing::internal::GetCapturedStdout();
    EXPECT_THAT(output, testing::HasSubstr("0 1 1 2"));
    EXPECT_THAT(output, testing::HasSubstr(" 4.00e+00 7.00e+00"));
    EXPECT_THAT(output, testing::HasSubstr(" 3 2"));
    EXPECT_THAT(output, testing::HasSubstr(" 0 1 2 2 2"));
    EXPECT_THAT(output, testing::HasSubstr("0 0 0 3"));
    EXPECT_THAT(output, testing::HasSubstr(" 5.00e+00 6.00e+00 1.00e+01"));
    EXPECT_THAT(output, testing::HasSubstr(" 2 3 3"));
    EXPECT_THAT(output, testing::HasSubstr(" 0 0 0 2 3"));

    // Output-only scaling converts units without modifying the HContainer.
    const double ry_to_hartree = 0.5;
    hamilt::Output_HContainer<double> scaled_output_HR(&HR, std::cout, ry_to_hartree, sparse_threshold, 2);
    testing::internal::CaptureStdout();
    scaled_output_HR.write(0, 0, 0);
    output = testing::internal::GetCapturedStdout();
    EXPECT_THAT(output, testing::HasSubstr(" 2.50e+00 3.00e+00 5.00e+00"));
    EXPECT_DOUBLE_EQ(HR.find_matrix(1, 1, 0, 0, 0)->get_pointer()[0], 5.0);
}

template <typename T>
class OutputHContainerPreservationTest : public testing::Test
{
};

using OutputTypes = testing::Types<double, std::complex<double>>;
TYPED_TEST_SUITE(OutputHContainerPreservationTest, OutputTypes);

TYPED_TEST(OutputHContainerPreservationTest, RepeatedWritesPreserveAllRBlocksAndBackingStorage)
{
    Parallel_Orbitals para;
    para.para_2d().set_serial(4, 4);
    const int atom_begin[] = {0, 2};
    para.set_atomic_trace(atom_begin, 2, 4);
    std::vector<TypeParam> first = {TypeParam(1), TypeParam(2), TypeParam(3), TypeParam(4)};
    std::vector<TypeParam> second = {TypeParam(5), TypeParam(6), TypeParam(7), TypeParam(8)};
    std::vector<TypeParam> empty(4, TypeParam(1e-12));
    const std::vector<TypeParam> first_before = first;
    const std::vector<TypeParam> second_before = second;
    const std::vector<TypeParam> empty_before = empty;
    hamilt::HContainer<TypeParam> matrix(&para);
    matrix.insert_pair(hamilt::AtomPair<TypeParam>(0, 0, 1, 0, 0, &para, first.data()));
    matrix.insert_pair(hamilt::AtomPair<TypeParam>(0, 0, -1, 0, 0, &para, second.data()));
    matrix.insert_pair(hamilt::AtomPair<TypeParam>(1, 1, 0, 0, 0, &para, empty.data()));
    hamilt::AtomPair<TypeParam>* pair = matrix.find_pair(0, 0);
    ASSERT_NE(pair, nullptr);
    const ModuleBase::Vector3<int> first_r = pair->get_R_index(0);
    const ModuleBase::Vector3<int> second_r = pair->get_R_index(1);
    const TypeParam* first_pointer = pair->get_pointer(0);
    const TypeParam* second_pointer = pair->get_pointer(1);

    std::ostringstream once;
    const double unit_conversion = 1.0;
    hamilt::Output_HContainer<TypeParam> writer(&matrix, once, unit_conversion, 1e-10, 8);
    EXPECT_EQ(writer.get_written_R_count(false), 3);
    EXPECT_EQ(writer.get_written_R_count(true), 27);
    writer.write();
    EXPECT_THAT(once.str(), testing::HasSubstr(" -1 0 0 4\n"));
    EXPECT_THAT(once.str(), testing::HasSubstr(" 0 0 0 0\n # CSR values\n\n # CSR column indices\n\n"));
    EXPECT_LT(once.str().find(" -1 0 0 4\n"), once.str().find(" 1 0 0 4\n"));
    const std::string first_output = once.str();
    writer.write();
    EXPECT_EQ(once.str(), first_output + first_output);

    std::ostringstream complete_cube;
    hamilt::Output_HContainer<TypeParam> cube_writer(&matrix, complete_cube, unit_conversion, 1e-10, 8);
    cube_writer.write(true);
    EXPECT_THAT(complete_cube.str(), testing::HasSubstr(
        " -1 -1 -1 0\n # CSR values\n\n # CSR column indices\n\n # CSR row pointers\n 0 0 0 0 0\n"));
    std::istringstream lines(complete_cube.str());
    std::string line;
    int printed_headers = 0;
    while (std::getline(lines, line))
    {
        std::istringstream fields(line);
        int rx = 0, ry = 0, rz = 0, nnz = 0;
        std::string extra;
        if ((fields >> rx >> ry >> rz >> nnz) && !(fields >> extra)
            && rx >= -1 && rx <= 1 && ry >= -1 && ry <= 1 && rz >= -1 && rz <= 1
            && (nnz == 0 || nnz == 4))
        {
            ++printed_headers;
        }
    }
    EXPECT_EQ(printed_headers, cube_writer.get_written_R_count(true));

    std::ostringstream block;
    hamilt::Output_HContainer<TypeParam> single(&matrix, block, unit_conversion, 1e-10, 8);
    single.write(1, 0, 0);
    single.write(-1, 0, 0);
    EXPECT_EQ(matrix.size_atom_pairs(), 2); // No R remains fixed after writing.
    EXPECT_EQ(matrix.size_R_loop(), 3);
    EXPECT_EQ(matrix.find_pair(0, 0), pair);
    EXPECT_EQ(pair->get_R_index(0), first_r);
    EXPECT_EQ(pair->get_R_index(1), second_r);
    EXPECT_EQ(pair->get_pointer(0), first_pointer);
    EXPECT_EQ(pair->get_pointer(1), second_pointer);
    for (int element = 0; element < 4; ++element)
    {
        EXPECT_EQ(first_pointer[element], first_before[element]);
        EXPECT_EQ(second_pointer[element], second_before[element]);
    }
    EXPECT_EQ(first, first_before);
    EXPECT_EQ(second, second_before);
    EXPECT_EQ(empty, empty_before);

    // The same container must still be usable by a subsequent gamma-only calculation.
    matrix.fix_gamma();
    EXPECT_EQ(matrix.size_R_loop(), 1);
    for (int element = 0; element < 4; ++element)
    {
        EXPECT_EQ(matrix.find_pair(0, 0)->get_pointer(0)[element], first_before[element] + second_before[element]);
    }
    std::ostringstream gamma;
    hamilt::Output_HContainer<TypeParam> gamma_writer(&matrix, gamma, unit_conversion, 1e-10, 8);
    gamma_writer.write();
    EXPECT_THAT(gamma.str(), testing::HasSubstr(" 0 0 0 4\n"));
}

TEST(OutputHContainerFlattenedTest, NonidentityBlockCyclicMaps)
{
#ifndef __MPI
    GTEST_SKIP() << "MPI support is required.";
#else
    if (Parallel_Common::comm_size(MPI_COMM_WORLD) != 4)
    {
        GTEST_SKIP() << "This test requires exactly four MPI ranks.";
    }

    // Four one-orbital atoms on a 2x2 process grid with unit blocks give each
    // rank nonidentity local-to-global maps on both axes. Keeping one orbital
    // per atom also keeps every atom-local window contiguous.
    Parallel_Blkcyclic layout;
    ASSERT_EQ(layout.init(4, 4, 1, MPI_COMM_WORLD, false), 0);
    ASSERT_EQ(layout.nrproc(), 2);
    ASSERT_EQ(layout.ncproc(), 2);

    ModuleBase::Element_Basis_Index::Range range(1);
    range[0].resize(1);
    range[0][0].N = 1;
    range[0][0].M = 1;
    const ModuleBase::Element_Basis_Index::IndexLNM hierarchy =
        ModuleBase::Element_Basis_Index::construct_index(range);
    const std::vector<int> atom_types(4, 0);
    const BasisFlattenedIndexing basis(hierarchy, atom_types, 1);
    hamilt::HContainer<double> matrix(basis, layout);

    for (int iap = 0; iap < matrix.size_atom_pairs(); ++iap)
    {
        hamilt::AtomPair<double>& pair = matrix.get_atom_pair(iap);
        ASSERT_EQ(pair.get_row_size(), 1);
        ASSERT_EQ(pair.get_col_size(), 1);
        const double value = 10.0 * pair.get_atom_i() + pair.get_atom_j() + 1.0;
        pair.get_pointer(0)[0] = value;
    }

    // Build the expectation directly in global coordinates rather than through
    // the writer's local-index conversion.
    ModuleIO::SparseMatrix<double> expected(4, 4);
    expected.setSparseThreshold(1e-10);
    for (int row = 0; row < 4; ++row)
    {
        for (int col = 0; col < 4; ++col)
        {
            const bool owned = row % layout.nrproc() == layout.irproc()
                               && col % layout.ncproc() == layout.icproc();
            if (owned)
            {
                const double value = 10.0 * row + col + 1.0;
                expected.insert(row, col, value);
            }
        }
    }
    std::ostringstream expected_body;
    expected.printToCSR(expected_body, 2);

    std::ostringstream actual;
    const double unit_conversion = 1.0;
    hamilt::Output_HContainer<double> writer(&matrix, actual, unit_conversion, 1e-10, 2);
    writer.write(0, 0, 0);
    const std::string expected_block = " 0 0 0 4\n" + expected_body.str();
    EXPECT_THAT(actual.str(), testing::HasSubstr(expected_block));
#endif
}

int main(int argc, char** argv)
{
#ifdef __MPI
    int process_count = 1;
    int thread_count = 1;
    int rank = 0;
    Parallel_Global::read_pal_param(argc, argv, process_count, thread_count, rank);
    POOL_WORLD = MPI_COMM_NULL;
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

#include "../overlap_fold.h"

#include "gtest/gtest.h"

class OverlapFoldTest : public ::testing::Test
{
  protected:
    void SetUp() override
    {
#ifdef __MPI
        spinor_paraV.para_2d().init(4, 4, 2, MPI_COMM_WORLD, false);
        spatial_paraV.para_2d().set(2, 2, 1, spinor_paraV.para_2d().ictxt());
#else
        spinor_paraV.para_2d().set_serial(4, 4);
        spatial_paraV.para_2d().set_serial(2, 2);
#endif
        spinor_paraV.set_atomic_trace(&iat2iwt_zero, 1, 4);
        spatial_paraV.set_atomic_trace(&iat2iwt_zero, 1, 2);
        overlap = hamilt::HContainer<double>(&spatial_paraV);

        const ModuleBase::Vector3<int> r0(0, 0, 0);
        const ModuleBase::Vector3<int> r1(1, 0, 0);
        hamilt::AtomPair<double> pair0(0, 0, r0, &spatial_paraV);
        hamilt::AtomPair<double> pair1(0, 0, r1, &spatial_paraV);
        overlap.insert_pair(pair0);
        overlap.insert_pair(pair1);
        overlap.allocate(nullptr, true);
        const double values0[4] = {1.0, 2.0, 3.0, 4.0};
        const double values1[4] = {5.0, 6.0, 7.0, 8.0};
        hamilt::AtomPair<double>& pair = overlap.get_atom_pair(0);
        for (int row = 0; row < pair.get_row_size(); ++row)
        {
            const int global_row = spatial_paraV.para_2d().irglb(pair.get_begin_row() + row);
            for (int col = 0; col < pair.get_col_size(); ++col)
            {
                const int global_col = spatial_paraV.para_2d().icglb(pair.get_begin_col() + col);
                const int spatial_index = global_row * 2 + global_col;
                const int local_index = row * pair.get_col_size() + col;
                pair.get_pointer(0)[local_index] = values0[spatial_index];
                pair.get_pointer(1)[local_index] = values1[spatial_index];
            }
        }
    }

    void check_fold(const int sk_type, const bool hybrid)
    {
        const int local_rows = spinor_paraV.para_2d().nrloc();
        const int local_cols = spinor_paraV.para_2d().ncloc();
        const int leading_dim = sk_type == 0 ? local_cols : local_rows;
        std::vector<std::complex<double>> sk(local_rows * local_cols, 0.0);
        const ModuleBase::Vector3<double> kvec(0.25, 0.0, 0.0);
        if (hybrid)
        {
            std::map<ModuleBase::Vector3<int>, std::complex<double>> phase;
            phase[ModuleBase::Vector3<int>(0, 0, 0)] = 1.0;
            phase[ModuleBase::Vector3<int>(1, 0, 0)] = 2.0;
            hamilt::folding_overlap_hybrid(overlap, 2, sk.data(), kvec, phase, leading_dim, sk_type);
        }
        else
        {
            hamilt::folding_overlap(overlap, 2, sk.data(), kvec, leading_dim, sk_type);
        }

        const double values0[4] = {1.0, 2.0, 3.0, 4.0};
        const double values1[4] = {5.0, 6.0, 7.0, 8.0};
        for (int row = 0; row < local_rows; ++row)
        {
            const int global_row = spinor_paraV.para_2d().irglb(row);
            for (int col = 0; col < local_cols; ++col)
            {
                const int global_col = spinor_paraV.para_2d().icglb(col);
                const int index = sk_type == 0 ? row * leading_dim + col : col * leading_dim + row;
                if (global_row % 2 != global_col % 2)
                {
                    EXPECT_EQ(sk[index], std::complex<double>(0.0, 0.0));
                    continue;
                }
                const int spatial_index = (global_row / 2) * 2 + global_col / 2;
                const double phase = hybrid ? 2.0 : 1.0;
                const double real = values0[spatial_index];
                const double imag = phase * values1[spatial_index];
                EXPECT_NEAR(sk[index].real(), real, 1e-12);
                EXPECT_NEAR(sk[index].imag(), imag, 1e-12);
            }
        }
    }

    int iat2iwt_zero = 0;
    Parallel_Orbitals spinor_paraV;
    Parallel_Orbitals spatial_paraV;
    hamilt::HContainer<double> overlap = hamilt::HContainer<double>(&spatial_paraV);
};

TEST_F(OverlapFoldTest, RowMajorSpinorFold)
{
    check_fold(0, false);
}

TEST_F(OverlapFoldTest, ColumnMajorSpinorFold)
{
    check_fold(1, false);
}

TEST_F(OverlapFoldTest, HybridPhaseSpinorFold)
{
    check_fold(0, true);
}

TEST_F(OverlapFoldTest, OutputExpansionPreservesSpinorLayout)
{
    std::unique_ptr<hamilt::HContainer<std::complex<double>>> spinor
        = hamilt::make_output_overlap<std::complex<double>>(overlap, &spinor_paraV);
    EXPECT_EQ(spinor->get_nbasis(), 4);
    EXPECT_EQ(spinor->get_nnr(), 4 * overlap.get_nnr());
    ASSERT_EQ(spinor->size_atom_pairs(), 1);
    const hamilt::AtomPair<std::complex<double>>& pair = spinor->get_atom_pair(0);
    ASSERT_EQ(pair.get_R_size(), 2);
    for (int iR = 0; iR < pair.get_R_size(); ++iR)
    {
        const std::complex<double>* values = pair.get_pointer(iR);
        for (int row = 0; row < pair.get_row_size(); ++row)
        {
            for (int col = 0; col < pair.get_col_size(); ++col)
            {
                const std::complex<double> value = values[row * pair.get_col_size() + col];
                if (row % 2 != col % 2)
                {
                    EXPECT_EQ(value, std::complex<double>(0.0, 0.0));
                }
                else
                {
                    const int global_row = spinor_paraV.para_2d().irglb(pair.get_begin_row() + row);
                    const int global_col = spinor_paraV.para_2d().icglb(pair.get_begin_col() + col);
                    const int spatial_index = (global_row / 2) * 2 + global_col / 2;
                    const double expected = iR == 0 ? spatial_index + 1.0 : spatial_index + 5.0;
                    EXPECT_EQ(value, std::complex<double>(expected, 0.0));
                }
            }
        }
    }
}

int main(int argc, char** argv)
{
#ifdef __MPI
    MPI_Init(&argc, &argv);
#endif
    testing::InitGoogleTest(&argc, argv);
    int result = RUN_ALL_TESTS();
#ifdef __MPI
    MPI_Finalize();
#endif
    return result;
}

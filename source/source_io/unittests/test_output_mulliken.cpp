
#include "../module_mulliken/output_mulliken.h"

#include "source_cell/cell_index.h"
#include "source_io/module_mulliken/output_dmk.h"
#include "source_io/module_mulliken/output_sk.h"

#include "gmock/gmock.h"
#include "gtest/gtest.h"

#include <algorithm>
#include <cmath>
#include <complex>
#include <cstddef>
#include <sstream>
#include <string>

template <typename TK>
class OutputMullikenTest : public testing::Test
{
  protected:
    std::vector<std::string> atomLabels = {"Si"};
    std::vector<int> atomCounts = {1};
    std::vector<std::vector<int>> lnchiCounts = {{2, 2, 1}};
    Parallel_Orbitals paraV;
    int nrow;
    int ncol;
    std::ofstream ofs_running;
};

using MyTypes = ::testing::Types<double, std::complex<double>>;
TYPED_TEST_SUITE(OutputMullikenTest, MyTypes);

#ifdef __MPI
TYPED_TEST(OutputMullikenTest, nspin1)
{
    this->nrow = 13;
    this->ncol = 13;
    this->paraV.para_2d().init(this->nrow, this->ncol, 1, MPI_COMM_WORLD, 0);
    CellIndex cell_index = CellIndex(this->atomLabels, this->atomCounts, this->lnchiCounts, 1);
    ModuleIO::Output_Sk<TypeParam> out_s_k = ModuleIO::Output_Sk<TypeParam>(nullptr, &this->paraV, 1, 1);
    ModuleIO::Output_DMK<TypeParam> out_dm_k = ModuleIO::Output_DMK<TypeParam>(nullptr, &this->paraV, 1, 1);
    ModuleIO::Output_Mulliken<TypeParam> mulp = ModuleIO::Output_Mulliken<TypeParam>(&(out_s_k), &(out_dm_k), &(this->paraV), &(cell_index), {0}, 1);
    mulp.write(0, 0, "./", this->ofs_running);
    std::vector<double> tot_chg = mulp.get_tot_chg();
    EXPECT_NEAR(tot_chg[0], 4.0, 1e-5);
    std::ifstream ifs("./mulliken.txt");
    std::string str((std::istreambuf_iterator<char>(ifs)), std::istreambuf_iterator<char>());
    EXPECT_THAT(str, testing::HasSubstr(" Total charge 4"));
    EXPECT_THAT(str, testing::HasSubstr("total charge    on atom 1     4.0000"));
    remove("./mulliken.txt");
}

TYPED_TEST(OutputMullikenTest, AppendModes)
{
    this->nrow = 13;
    this->ncol = 13;
    this->paraV.para_2d().init(this->nrow, this->ncol, 1, MPI_COMM_WORLD, 0);
    CellIndex cell_index = CellIndex(this->atomLabels, this->atomCounts, this->lnchiCounts, 1);
    ModuleIO::Output_Sk<TypeParam> out_s_k = ModuleIO::Output_Sk<TypeParam>(nullptr, &this->paraV, 1, 1);
    ModuleIO::Output_DMK<TypeParam> out_dm_k = ModuleIO::Output_DMK<TypeParam>(nullptr, &this->paraV, 1, 1);
    ModuleIO::Output_Mulliken<TypeParam> mulp = ModuleIO::Output_Mulliken<TypeParam>(&(out_s_k), &(out_dm_k), &(this->paraV), &(cell_index), {0}, 1);

    const std::string dir = testing::TempDir();
    const std::string fixed = dir + "mulliken.txt";

    // Mode 0: every write truncates the fixed file, so only the last frame remains.
    mulp.write(0, 0, dir, this->ofs_running);
    mulp.write(2, 0, dir, this->ofs_running);
    std::ifstream ifs0(fixed);
    std::string text0((std::istreambuf_iterator<char>(ifs0)), std::istreambuf_iterator<char>());
    EXPECT_THAT(text0, testing::HasSubstr("# Ionic_Step 3"));
    EXPECT_THAT(text0, testing::Not(testing::HasSubstr("# Ionic_Step 1")));
    remove(fixed.c_str());

    // Mode 1: the first frame truncates and the later frame appends.
    mulp.write(0, 1, dir, this->ofs_running);
    mulp.write(2, 1, dir, this->ofs_running);
    std::ifstream ifs1(fixed);
    std::string text1((std::istreambuf_iterator<char>(ifs1)), std::istreambuf_iterator<char>());
    EXPECT_THAT(text1, testing::HasSubstr("# Ionic_Step 1"));
    EXPECT_THAT(text1, testing::HasSubstr("# Ionic_Step 3"));
    remove(fixed.c_str());

    // Mode 2: one g{step} file per written step, no fixed-name file.
    mulp.write(2, 2, dir, this->ofs_running);
    const std::string numbered = dir + "mullikeng3.txt";
    std::ifstream ifs2(numbered);
    ASSERT_TRUE(ifs2.is_open()) << "missing " << numbered;
    std::string text2((std::istreambuf_iterator<char>(ifs2)), std::istreambuf_iterator<char>());
    EXPECT_THAT(text2, testing::HasSubstr("# Ionic_Step 3"));
    std::ifstream ifs_fixed(fixed);
    EXPECT_FALSE(ifs_fixed.is_open());
    remove(numbered.c_str());
}

TYPED_TEST(OutputMullikenTest, nspin2)
{
    this->nrow = 13;
    this->ncol = 13;
    this->paraV.para_2d().init(this->nrow, this->ncol, 1, MPI_COMM_WORLD, 0);
    CellIndex cell_index = CellIndex(this->atomLabels, this->atomCounts, this->lnchiCounts, 2);
    ModuleIO::Output_Sk<TypeParam> out_s_k = ModuleIO::Output_Sk<TypeParam>(nullptr, &this->paraV, 2, 1);
    ModuleIO::Output_DMK<TypeParam> out_dm_k = ModuleIO::Output_DMK<TypeParam>(nullptr, &this->paraV, 2, 1);
    ModuleIO::Output_Mulliken<TypeParam> mulp = ModuleIO::Output_Mulliken<TypeParam>(&(out_s_k), &(out_dm_k), &(this->paraV), &(cell_index), {0, 1}, 2);
    mulp.write(0, 0, "./", this->ofs_running);
    std::vector<double> tot_chg = mulp.get_tot_chg();
    EXPECT_NEAR(tot_chg[0], 3.0, 1e-5);
    EXPECT_NEAR(tot_chg[1], 1.0, 1e-5);
    std::ifstream ifs("./mulliken.txt");
    std::string str((std::istreambuf_iterator<char>(ifs)), std::istreambuf_iterator<char>());
    EXPECT_THAT(str, testing::HasSubstr(" Total charge 4"));
    EXPECT_THAT(str, testing::HasSubstr(" Total charge of spin1 3"));
    EXPECT_THAT(str, testing::HasSubstr(" Total charge of spin2 1"));
    EXPECT_THAT(str, testing::HasSubstr("total charge    on atom 1     4.0000"));
    EXPECT_THAT(str, testing::HasSubstr("total magnetism on atom 1     2.0000"));
    remove("./mulliken.txt");
}

TYPED_TEST(OutputMullikenTest, nspin4)
{
    this->nrow = 26;
    this->ncol = 26;
    this->paraV.para_2d().init(this->nrow, this->ncol, 1, MPI_COMM_WORLD, 0);
    CellIndex cell_index = CellIndex(this->atomLabels, this->atomCounts, this->lnchiCounts, 4);
    ModuleIO::Output_Sk<std::complex<double>> out_s_k = ModuleIO::Output_Sk<std::complex<double>>(nullptr, &this->paraV, 4, 1);
    ModuleIO::Output_DMK<std::complex<double>> out_dm_k = ModuleIO::Output_DMK<std::complex<double>>(nullptr, &this->paraV, 4, 1);
    ModuleIO::Output_Mulliken<std::complex<double>> mulp
        = ModuleIO::Output_Mulliken<std::complex<double>>(&(out_s_k), &(out_dm_k), &(this->paraV), &(cell_index), {0}, 4);
    mulp.write(0, 0, "./", this->ofs_running);
    std::vector<double> tot_chg = mulp.get_tot_chg();
    EXPECT_NEAR(tot_chg[0], 4.0, 1e-5);
    EXPECT_NEAR(tot_chg[1], 0.0, 1e-5);
    EXPECT_NEAR(tot_chg[2], 0.0, 1e-5);
    EXPECT_NEAR(tot_chg[3], 2.0, 1e-5);
    std::ifstream ifs("./mulliken.txt");
    std::string str((std::istreambuf_iterator<char>(ifs)), std::istreambuf_iterator<char>());
    EXPECT_THAT(str, testing::HasSubstr(" Total charge 4"));
    EXPECT_THAT(str, testing::HasSubstr("total charge    on atom 1     4.0000"));
    EXPECT_THAT(str, testing::HasSubstr("total magnetism on atom 1     0.0000     0.0000     2.0000"));
    remove("./mulliken.txt");
}

namespace
{
using cd = std::complex<double>;

/// spinor of the +1 eigenstate of mhat.sigma for a unit vector mhat
void spinor_from_direction(const double mhat[3], cd c[2])
{
    double cos_theta = mhat[2];
    cos_theta = std::max(-1.0, cos_theta);
    cos_theta = std::min(1.0, cos_theta);
    const double theta = std::acos(cos_theta);
    const double phi = std::atan2(mhat[1], mhat[0]);
    const double half_theta = 0.5 * theta;
    const double cos_half = std::cos(half_theta);
    const double sin_half = std::sin(half_theta);
    const double cos_phi = std::cos(phi);
    const double sin_phi = std::sin(phi);
    c[0] = cd(cos_half, 0.0);
    c[1] = sin_half * cd(cos_phi, sin_phi);
}

/// <c|sigma_i|c> with the standard Pauli matrices (sigma_y = [[0,-i],[i,0]])
double pauli_expectation(const cd c[2], const int component)
{
    const cd sigma[3][2][2] = {
        {{cd(0.0, 0.0), cd(1.0, 0.0)}, {cd(1.0, 0.0), cd(0.0, 0.0)}},
        {{cd(0.0, 0.0), cd(0.0, -1.0)}, {cd(0.0, 1.0), cd(0.0, 0.0)}},
        {{cd(1.0, 0.0), cd(0.0, 0.0)}, {cd(0.0, 0.0), cd(-1.0, 0.0)}},
    };
    cd value(0.0, 0.0);
    for (int a = 0; a < 2; ++a)
    {
        for (int b = 0; b < 2; ++b)
        {
            value += std::conj(c[a]) * sigma[component][a][b] * c[b];
        }
    }
    return value.real();
}
} // namespace

namespace ModuleIO
{
class OutputMullikenNspin4Test
{
  public:
    static void collect(Output_Mulliken<std::complex<double>>& mulliken,
                        ModuleBase::matrix& values,
                        const ModuleBase::ComplexMatrix& mud,
                        const int nw,
                        const int isk)
    {
        mulliken.collect_MW(values, mud, nw, isk);
    }
};
} // namespace ModuleIO

// Regression test for the nspin=4 Mulliken M_y sign.
// Compare the production extraction from P S with the spinor Pauli expectation.
TEST(OutputMullikenSpinTest, Nspin4MyFollowsPauliConvention)
{
    const double dirs[4][3] = {
        {0.0, 1.0, 0.0},    // pure +y: transverse channel, maximal |My|
        {0.0, -1.0, 0.0},   // pure -y
        {0.6, 0.8, 0.0},    // in-plane moment with My > 0
        {0.36, 0.48, -0.8}, // general three-dimensional direction
    };

    for (const double (&mhat)[3] : dirs)
    {
        cd c[2];
        spinor_from_direction(mhat, c);

        // P = |c><c| in row-major spin order.
        cd dm[4];
        dm[0] = c[0] * std::conj(c[0]);
        dm[1] = c[0] * std::conj(c[1]);
        dm[2] = c[1] * std::conj(c[0]);
        dm[3] = c[1] * std::conj(c[1]);

        // one spatial orbital, one k-point, overlap S = 1: mud = P * S = P.
        // mud is a ScaLAPACK column-major buffer; collect_MW_nspin4 accesses
        // mud(ic, ir) as the (ir, ic) element of the logical matrix.
        const int nw = 2;
        Parallel_Orbitals pv;
        pv.para_2d().set_serial(nw, nw);
        ModuleBase::ComplexMatrix mud(pv.para_2d().ncloc(), pv.para_2d().nrloc(), true);
        for (int ir = 0; ir < nw; ++ir)
        {
            for (int ic = 0; ic < nw; ++ic)
            {
                const int idx = ir * 2 + ic;
                mud(ic, ir) = dm[idx];
            }
        }

        ModuleBase::matrix MecMulP(4, 1, true);
        ModuleIO::collect_MW_nspin4(MecMulP, mud, nw, &pv);

        const double expected_charge = 1.0;
        const double expected_mx = pauli_expectation(c, 0);
        const double expected_my = pauli_expectation(c, 1);
        const double expected_mz = pauli_expectation(c, 2);
        EXPECT_NEAR(MecMulP(0, 0), expected_charge, 1e-12);
        EXPECT_NEAR(MecMulP(1, 0), expected_mx, 1e-12)
            << "Mx wrong for direction (" << mhat[0] << "," << mhat[1] << "," << mhat[2] << ")";
        EXPECT_NEAR(MecMulP(2, 0), expected_my, 1e-12)
            << "My sign/value wrong for direction (" << mhat[0] << "," << mhat[1] << ","
            << mhat[2] << ")";
        EXPECT_NEAR(MecMulP(3, 0), expected_mz, 1e-12)
            << "Mz wrong for direction (" << mhat[0] << "," << mhat[1] << "," << mhat[2] << ")";
    }
}

TEST(OutputMullikenSpinTest, Nspin4ProductionPathPreservesMySign)
{
    const int nspin = 4;
    const int nw = 26;
    const std::vector<std::string> atom_labels = {"Si"};
    const std::vector<int> atom_counts = {1};
    const std::vector<std::vector<int>> lnchi_counts = {{2, 2, 1}};

    Parallel_Orbitals paraV;
    ASSERT_EQ(paraV.para_2d().init(nw, nw, 1, MPI_COMM_WORLD, 0), 0);
    CellIndex cell_index(atom_labels, atom_counts, lnchi_counts, nspin);
    ModuleIO::Output_Sk<std::complex<double>> output_sk(nullptr, &paraV, nspin, 1);
    ModuleIO::Output_DMK<std::complex<double>> output_dmk(nullptr, &paraV, nspin, 1);
    ModuleIO::Output_Mulliken<std::complex<double>> mulliken(
        &output_sk, &output_dmk, &paraV, &cell_index, {0}, nspin);

    const double direction[3] = {0.0, 1.0, 0.0};
    cd spinor[2];
    spinor_from_direction(direction, spinor);

    ModuleBase::ComplexMatrix mud(nw, nw, true);
    mud(0, 0) = spinor[0] * std::conj(spinor[0]);
    mud(1, 0) = spinor[0] * std::conj(spinor[1]);
    mud(0, 1) = spinor[1] * std::conj(spinor[0]);
    mud(1, 1) = spinor[1] * std::conj(spinor[1]);

    ModuleBase::matrix values(nspin, nw / 2, true);
    ModuleIO::OutputMullikenNspin4Test::collect(mulliken, values, mud, nw, 0);

    EXPECT_NEAR(values(0, 0), 1.0, 1e-12);
    EXPECT_NEAR(values(1, 0), 0.0, 1e-12);
    EXPECT_NEAR(values(2, 0), 1.0, 1e-12);
    EXPECT_NEAR(values(3, 0), 0.0, 1e-12);
}

TEST(OutputMullikenSpinTest, Nspin4ZeroMomentPrintsZeroAngles)
{
    constexpr int nspin = 4;
    // The overlap and density matrices contain the 13 spatial orbitals of one Si atom.
    CellIndex cell_index({"Si"}, {1}, {{2, 2, 1}}, nspin);
    const int nw = cell_index.get_nw();
    Parallel_Orbitals paraV;
    ASSERT_EQ(paraV.para_2d().init(nw, nw, 1, MPI_COMM_WORLD, 0), 0);
    ModuleIO::Output_Sk<std::complex<double>> output_sk(nullptr, &paraV, nspin, 1);
    ModuleIO::Output_DMK<std::complex<double>> output_dmk(nullptr, &paraV, nspin, 1);
    ModuleIO::Output_Mulliken<std::complex<double>> mulliken(
        &output_sk, &output_dmk, &paraV, &cell_index, {0}, nspin);

    std::ostringstream zero;
    mulliken.print_atom_mag({{4.0, 0.0, 0.0, 0.0}}, zero);
    const std::string output = zero.str();
    EXPECT_THAT(output, testing::Not(testing::HasSubstr("nan")));
    // Skip the Cartesian table, which also contains three zeros.
    const std::size_t polar = output.find("Polar (degree)");
    ASSERT_NE(polar, std::string::npos);
    EXPECT_THAT(output.substr(polar), testing::ContainsRegex(R"(Si1 +0\.0+ +0\.0+ +0\.0+\s)"));

    std::ostringstream negative_z;
    mulliken.print_atom_mag({{4.0, 0.0, 0.0, -1.0}}, negative_z);
    EXPECT_THAT(negative_z.str(), testing::Not(testing::HasSubstr("nan")));
    EXPECT_THAT(negative_z.str(), testing::ContainsRegex(R"(Si1 +1\.0+ +180\.0+\s)"));
}

#include "mpi.h"
int main(int argc, char** argv)
{

    MPI_Init(&argc, &argv);
    testing::InitGoogleTest(&argc, argv);

    int nprocs=0;
    int myrank=0;

    MPI_Comm_size(MPI_COMM_WORLD, &nprocs);
    MPI_Comm_rank(MPI_COMM_WORLD, &myrank);

    int result = RUN_ALL_TESTS();

    MPI_Finalize();

    return result;
}
#endif

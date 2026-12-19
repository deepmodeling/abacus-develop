#include "../module_wf/write_wfc_nao.h"
#include "source_base/module_out/filename.h"

#include "source_io/module_parameter/parameter.h"
#include "source_base/module_out/binstream.h"
#include "source_base/global_variable.h"
#include "source_base/module_external/scalapack_connector.h"

#include "gmock/gmock.h"
#include "gtest/gtest.h"

#ifdef __MPI
#include "mpi.h"
#endif

/// @brief Friend helper to mutate PARAM private members in unit tests.
/// @details Parameter grants friend access to TestParameters so the test can
/// modify input/sys fields without `#define private public`. The class must
/// stay at global scope to match the friend declaration in parameter.h;
/// an anonymous-namespace class would not be the friend.
class TestParameters
{
  public:
    static Input_para& input() { return PARAM.input; }
    static System_para& sys() { return PARAM.sys; }
};

TEST(GenWfcLcaoFnameTest, OutType1GammaOnlyOutAppFlagTrue)
{
    const std::string directory = "";
    const std::string property = "wf";
    const std::string basis = "nao";
    const int ik = 0;
    const std::vector<int> ik2iktot = {0};
    const int nspin = 1;
    const int nkstot = 1;
    const int out_type = 1;
    const int out_app_flag = 1;
    const bool gamma_only = true;
    // if out_app_flag = 1 (append), then the 'g' label will not show up
    const int istep = 0;

    std::string result = ModuleIO::filename_output(directory, property, basis, ik, ik2iktot,
        nspin, nkstot, out_type, out_app_flag, gamma_only, istep, -1,
        /*band=*/0, /*component=*/"", /*band_group=*/0, /*variant=*/"", /*spin=*/0);

    // output .txt file when out_type=1
    std::string expected_output = "wf_nao.txt";

    EXPECT_EQ(result, expected_output);
}

TEST(GenWfcLcaoFnameTest, OutType2GammaOnlyOutAppFlagFalse)
{
    const std::string directory = "";
    const std::string property = "wf";
    const std::string basis = "nao";
    const int ik = 1;
    const std::vector<int> ik2iktot = {0,1};
    const int nspin = 2;
    const int nkstot = 2;
    const int out_type = 2;
    const int out_app_flag = 0;
    const bool gamma_only = true;
    // if out_app_flag = 0 (overwrite a fixed file), the 'g' label never appears
    const int istep = 2;

    std::string result = ModuleIO::filename_output(directory, property, basis, ik, ik2iktot,
        nspin, nkstot, out_type, out_app_flag, gamma_only, istep, -1,
        /*band=*/0, /*component=*/"", /*band_group=*/0, /*variant=*/"", /*spin=*/0);

    // output .dat file when out_type=2
    std::string expected_output = "wfs2_nao.dat";
    EXPECT_EQ(result, expected_output);
}

TEST(GenWfcLcaoFnameTest, OutType3Cube)
{
    const std::string directory = "";
    const std::string property = "wf";
    const std::string basis = "nao";
    const int ik = 2;
    const std::vector<int> ik2iktot = {0,1,2};
    const int nspin = 1;
    const int nkstot = 3;
    const int out_type = 3;
    const int out_app_flag = 1;
    const bool gamma_only = false;
    const int istep = 3;

    std::string result = ModuleIO::filename_output(directory, property, basis, ik, ik2iktot,
        nspin, nkstot, out_type, out_app_flag, gamma_only, istep, -1,
        /*band=*/0, /*component=*/"", /*band_group=*/0, /*variant=*/"", /*spin=*/0);

    std::string expected_output = "wfk3_nao.cube";
    EXPECT_EQ(result, expected_output);
}

TEST(GenWfcLcaoFnameTest, OutTypeInvalid)
{
    const std::string directory = "";
    const std::string property = "wf";
    const std::string basis = "nao";
    const int ik = 2;
    const std::vector<int> ik2iktot = {0,1,2};
    const int nspin = 1;
    const int nkstot = 3;
    const int out_type = 4;
    const int out_app_flag = 1;
    const bool gamma_only = false;
    const int istep = 3;

#ifdef __MPI
    int my_rank = 0;
    MPI_Comm_rank(MPI_COMM_WORLD, &my_rank);
    if (my_rank != 0)
    {
        return;
    }
#endif

    // An unsupported out_type must abort instead of falling back to .txt.
    EXPECT_EXIT(ModuleIO::filename_output(directory, property, basis, ik, ik2iktot,
                nspin, nkstot, out_type, out_app_flag, gamma_only, istep, -1,
                /*band=*/0, /*component=*/"", /*band_group=*/0, /*variant=*/"", /*spin=*/0),
                ::testing::ExitedWithCode(1),
                "");
}

// ---------------------------------------------------------------------------
// out_app_flag = 2 (write to a per-step subdirectory) is the only mode that
// embeds the g{N} suffix in the filename; directory routing is handled by the
// caller.
// ---------------------------------------------------------------------------
TEST(GenWfcLcaoFnameTest, OutAppFlagMode2EmbedsStep)
{
    const std::string directory = "";
    const std::string property = "wf";
    const std::string basis = "nao";
    const int ik = 1;
    const std::vector<int> ik2iktot = {0, 1};
    const int nspin = 2;
    const int nkstot = 2;
    const int out_type = 2;
    const int out_app_flag = 2;
    const bool gamma_only = true;
    const int istep = 2;

    std::string result = ModuleIO::filename_output(
        directory, property, basis, ik, ik2iktot, nspin, nkstot,
        out_type, out_app_flag, gamma_only, istep, -1,
        /*band=*/0, /*component=*/"", /*band_group=*/0, /*variant=*/"", /*spin=*/0);

    // Same g-suffixed naming as mode 0.
    std::string expected_output = "wfs2g3_nao.dat";
    EXPECT_EQ(result, expected_output);
}

template <typename T>
void read_bin(const std::string& name, std::vector<T>& data)
{
    std::ifstream ifs(name, std::ios::binary);
    ifs.seekg(0, std::ios::beg);
    int nbands=0;
    int nbasis=0;
    if (std::is_same<T, std::complex<double>>::value)
    {
        ifs.ignore(sizeof(int));
        ifs.ignore(sizeof(double) * 3);
    }
    ifs.read(reinterpret_cast<char*>(&nbands), sizeof(int));
    ifs.read(reinterpret_cast<char*>(&nbasis), sizeof(int));
    data.resize(nbands * nbasis);

    for (int i = 0; i < nbands; i++)
    {
        ifs.ignore(sizeof(int));
        ifs.ignore(sizeof(double) * 2);
        for (int j = 0; j < nbasis; j++)
        {
            ifs.read(reinterpret_cast<char*>(&data[i * nbasis + j]), sizeof(T));
        }
    }
    ifs.close();
}

class WriteWfcLcaoTest : public testing::Test
{
  protected:
    ModuleBase::matrix ekb;
    ModuleBase::matrix wg;
    std::vector<ModuleBase::Vector3<double>> kvec_c;

    std::vector<double> psi_init_double;
    std::vector<std::complex<double>> psi_init_complex;
    std::vector<double> psi_local_double;
    std::vector<std::complex<double>> psi_local_complex;
    Parallel_Orbitals pv;
    int nk = 2;
    int nbands = 3;
    int nbasis = 4;
    int nbands_local = 0;
    int nbasis_local = 0;

    // mohan add 2025-05-11
    std::vector<int> ik2iktot = {0,1};
    int nkstot = 2;
    int out_app_flag = 1;
    std::ofstream ofs_running;

    void SetUp() override
    {
        ekb.create(nk, nbands); // in this test the value of ekb and wg is not important and not used.
        wg.create(nk, nbands);
        kvec_c.resize(nk, ModuleBase::Vector3<double>(0.0, 0.0, 0.0));
        psi_init_double.resize(nk * nbands * nbasis);
        psi_init_complex.resize(nk * nbands * nbasis);
        for (int i = 0; i < nk * nbands * nbasis; i++)
        {
            psi_init_double[i] = i * 0.1;
            psi_init_complex[i] = std::complex<double>(i * 0.2, i * 0.3);
        }
#ifdef __MPI
        pv.para_2d().init(nbasis, nbands, 1, MPI_COMM_WORLD, false);
        pv.set_wfc_and_mo_layouts(nbasis, nbands);

        // create a global PV, and distribute the psi_init to local
        Parallel_Blkcyclic pv_glb;
        pv_glb.init(nbasis, nbands, std::max(nbasis, nbands), MPI_COMM_WORLD, false);
        psi_local_double.resize(nk * pv.para_2d().nrloc() * pv.para_2d().ncloc());
        psi_local_complex.resize(nk * pv.para_2d().nrloc() * pv.para_2d().ncloc());
        for (int ik = 0; ik < nk; ik++)
        {
            Cpxgemr2d(nbasis,
                      nbands,
                      psi_init_double.data() + ik * nbands * nbasis,
                      1,
                      1,
                      const_cast<int*>(pv_glb.desc()),
                      psi_local_double.data() + ik * pv.para_2d().nrloc() * pv.para_2d().ncloc(),
                      1,
                      1,
                      const_cast<int*>(pv.para_2d().desc()),
                      pv.para_2d().ictxt());
            Cpxgemr2d(nbasis,
                      nbands,
                      psi_init_complex.data() + ik * nbands * nbasis,
                      1,
                      1,
                      const_cast<int*>(pv_glb.desc()),
                      psi_local_complex.data() + ik * pv.para_2d().nrloc() * pv.para_2d().ncloc(),
                      1,
                      1,
                      const_cast<int*>(pv.para_2d().desc()),
                      pv.para_2d().ictxt());
        }
        nbands_local = pv.para_2d().ncloc();
        nbasis_local = pv.para_2d().nrloc();
#else
        psi_local_double = psi_init_double;
        psi_local_complex = psi_init_complex;
        nbands_local = nbands;
        nbasis_local = nbasis;
#endif
    }
};

TEST_F(WriteWfcLcaoTest, WriteWfcLcao)
{
    TestParameters::sys().global_out_dir = "./";

    const std::string directory = "";
    const std::string property = "wf";
    const std::string basis = "nao";
    const int nspin = 2;
    const int out_type = 2;
    const bool gamma_only = true;
    const int istep = -1;

    psi::Psi<double> my_psi(psi_local_double.data(), nk, nbands_local, nbasis_local, nbasis_local, true);

    ModuleIO::write_wfc_nao(out_type, out_app_flag, my_psi, ekb, wg, kvec_c,
        ik2iktot, nkstot, pv, nspin, ofs_running, istep);

    // check the output file
    if (GlobalV::MY_RANK == 0)
    {
        for (int ik = 0; ik < nk; ik++)
        {
            std::string fname = ModuleIO::filename_output(directory, property, basis, ik,
                ik2iktot, nspin, nkstot, out_type, out_app_flag, gamma_only, istep, -1,
                /*band=*/0, /*component=*/"", /*band_group=*/0, /*variant=*/"",
                /*spin=*/0);

            std::ifstream file1(fname);
            EXPECT_TRUE(file1.good());
            std::vector<double> data;
            read_bin(fname, data);

            EXPECT_EQ(data.size(), nbands * nbasis);

            for (int i = 0; i < nbands * nbasis; i++)
            {
                EXPECT_DOUBLE_EQ(data[i], psi_init_double[nbands * nbasis * ik + i]);
            }
            // remove the output files
            std::remove(fname.c_str());
        }
    }
}

TEST_F(WriteWfcLcaoTest, WriteWfcLcaoComplex)
{
    TestParameters::sys().global_out_dir = "./";

    const std::string directory = "";
    const std::string property = "wf";
    const std::string basis = "nao";
    const int nspin = 1;
    const int out_type = 2;
    const bool gamma_only = false;
    const int istep = -1;

    psi::Psi<std::complex<double>> my_psi(psi_local_complex.data(), nk, nbands_local, nbasis_local, true);

    ModuleIO::write_wfc_nao(out_type, out_app_flag, my_psi, ekb, wg, kvec_c,
        ik2iktot, nkstot, pv, nspin, ofs_running, istep);

    // check the output file
    if (GlobalV::MY_RANK == 0)
    {
        for (int ik = 0; ik < nk; ik++)
        {
            std::string fname = ModuleIO::filename_output(directory, property, basis, ik,
                ik2iktot, nspin, nkstot, out_type, out_app_flag, gamma_only, istep, -1,
                /*band=*/0, /*component=*/"", /*band_group=*/0, /*variant=*/"",
                /*spin=*/0);

            std::ifstream file1(fname);
            EXPECT_TRUE(file1.good());
            std::vector<std::complex<double>> data;
            read_bin(fname, data);

            EXPECT_EQ(data.size(), nbands * nbasis);
            for (int i = 0; i < nbands * nbasis; i++)
            {
                EXPECT_DOUBLE_EQ(data[i].real(), psi_init_complex[nbands * nbasis * ik + i].real());
                EXPECT_DOUBLE_EQ(data[i].imag(), psi_init_complex[nbands * nbasis * ik + i].imag());
            }
            // remove the output files
            std::remove(fname.c_str());
        }
    }
}

TEST_F(WriteWfcLcaoTest, WriteWfcLcaoTextHeader)
{
    const std::string out_dir = testing::TempDir();
    TestParameters::sys().global_out_dir = out_dir;

    const std::string property = "wf";
    const std::string basis = "nao";
    const int nspin = 2;
    const int out_type = 1;
    const int out_app_flag = 1;
    const bool gamma_only = true;
    const int istep = 0;

    psi::Psi<double> my_psi(psi_local_double.data(), nk, nbands_local, nbasis_local, nbasis_local, true);

    ModuleIO::write_wfc_nao(out_type, out_app_flag, my_psi, ekb, wg, kvec_c,
            ik2iktot, nkstot, pv, nspin, ofs_running, istep);

    if (GlobalV::MY_RANK == 0)
    {
        // ik2iktot[0] == 0 belongs to the first spin half of nkstot == 2,
        // so the header must carry the one-based step and the spin tag
        const std::string fname = ModuleIO::filename_output(out_dir, property, basis, 0,
                ik2iktot, nspin, nkstot, out_type, out_app_flag, gamma_only, istep, -1,
                /*band=*/0, /*component=*/"", /*band_group=*/0, /*variant=*/"", /*spin=*/0);

        std::ifstream file1(fname);
        ASSERT_TRUE(file1.good());
        std::string first_line;
        std::getline(file1, first_line);
        EXPECT_THAT(first_line, testing::HasSubstr("# ABACUS version:"));
        std::string rest((std::istreambuf_iterator<char>(file1)), std::istreambuf_iterator<char>());
        EXPECT_THAT(rest, testing::HasSubstr("# Ionic_Step 1 (spin up)"));
        EXPECT_THAT(rest, testing::HasSubstr("(number of bands)"));
        file1.close();

        std::remove(fname.c_str());
        // the second k-point belongs to the spin-down half; clean it up too
        const std::string fname_down = ModuleIO::filename_output(out_dir, property, basis, 1,
                ik2iktot, nspin, nkstot, out_type, out_app_flag, gamma_only, istep, -1,
                /*band=*/0, /*component=*/"", /*band_group=*/0, /*variant=*/"", /*spin=*/0);
        std::remove(fname_down.c_str());
    }
}

TEST(ModuleIOTest, WriteWfcNao)
{
    if (GlobalV::MY_RANK == 0)
    {
        // Set up GlobalV
        GlobalV::DRANK = 0;
        TestParameters::input().nbands = 2;
        TestParameters::sys().nlocal = 2;

        // Set up test data
        std::string filename = "test_wfc_nao.txt";
        std::vector<double> ctot = {0.1, 0.2, 0.3, 0.4};
        ModuleBase::matrix ekb(2, 2);
        ekb(0, 0) = 0.5;
        ekb(1, 0) = 0.6;
        ekb(0, 1) = 0.7;
        ekb(1, 1) = 0.8;
        ModuleBase::matrix wg(2, 2);
        wg(0, 0) = 0.9;
        wg(1, 0) = 1.0;
        wg(0, 1) = 1.1;
        wg(1, 1) = 1.2;

        // Call the function to be tested
        ModuleIO::wfc_nao_write2file(filename, ctot.data(), TestParameters::sys().nlocal, 0, ekb, wg, false, false, "");

        // Check the output file
        std::ifstream ifs(filename);
        std::string str((std::istreambuf_iterator<char>(ifs)), std::istreambuf_iterator<char>());
        EXPECT_THAT(str, testing::HasSubstr("2 (number of bands)"));
        EXPECT_THAT(str, testing::HasSubstr("2 (number of orbitals)"));
        EXPECT_THAT(str, testing::HasSubstr("1 (band)"));
        EXPECT_THAT(str, testing::HasSubstr("5.00000000e-01 (Ry)"));
        EXPECT_THAT(str, testing::HasSubstr("9.00000000e-01 (Occupations)"));
        EXPECT_THAT(str, testing::HasSubstr("1.00000000e-01 2.00000000e-01"));
        EXPECT_THAT(str, testing::HasSubstr("2 (band)"));
        EXPECT_THAT(str, testing::HasSubstr("7.00000000e-01 (Ry)"));
        EXPECT_THAT(str, testing::HasSubstr("1.10000000e+00 (Occupations)"));
        EXPECT_THAT(str, testing::HasSubstr("3.00000000e-01 4.00000000e-01"));
        ifs.close();

        // clean up
        std::remove(filename.c_str()); // remove the test file
    }
}

TEST(ModuleIOTest, WriteWfcNaoHeader)
{
    if (GlobalV::MY_RANK == 0)
    {
        // Set up GlobalV
        GlobalV::DRANK = 0;
        TestParameters::input().nbands = 2;
        TestParameters::sys().nlocal = 2;

        const std::string filename = std::string(testing::TempDir()) + "test_wfc_nao_header.txt";
        std::vector<double> ctot = {0.1, 0.2, 0.3, 0.4};
        ModuleBase::matrix ekb(2, 2);
        ekb(0, 0) = 0.5;
        ekb(1, 0) = 0.6;
        ekb(0, 1) = 0.7;
        ekb(1, 1) = 0.8;
        ModuleBase::matrix wg(2, 2);
        wg(0, 0) = 0.9;
        wg(1, 0) = 1.0;
        wg(0, 1) = 1.1;
        wg(1, 1) = 1.2;

        const std::string header = "# ABACUS version: test\n"
                                   "# Written at 2026-01-01 00:00:00\n"
                                   "# Ionic_Step 1 (spin up)\n";

        // Call the function to be tested
        ModuleIO::wfc_nao_write2file(filename, ctot.data(), TestParameters::sys().nlocal, 0, ekb, wg, false, false, header);

        // Check the output file: the provenance header precedes the data block
        std::ifstream ifs(filename);
        std::string str((std::istreambuf_iterator<char>(ifs)), std::istreambuf_iterator<char>());
        EXPECT_THAT(str, testing::HasSubstr("# ABACUS version: test\n"));
        EXPECT_THAT(str, testing::HasSubstr("# Written at 2026-01-01 00:00:00\n"));
        EXPECT_THAT(str, testing::HasSubstr("# Ionic_Step 1 (spin up)\n"));
        EXPECT_THAT(str, testing::HasSubstr("2 (number of bands)"));
        EXPECT_THAT(str, testing::HasSubstr("1.00000000e-01 2.00000000e-01"));
        ifs.close();

        // clean up
        std::remove(filename.c_str());
    }
}

TEST(ModuleIOTest, WriteWfcNaoBinary)
{
    if (GlobalV::MY_RANK == 0)
    {
        // Set up GlobalV
        GlobalV::DRANK = 0;
        TestParameters::input().nbands = 2;
        TestParameters::sys().nlocal = 2;

        // Set up test data
        std::string filename = "test_wfc_nao.dat";
        std::vector<double> ctot = {0.1, 0.2, 0.3, 0.4};
        ModuleBase::matrix ekb(2, 2);
        ekb(0, 0) = 0.5;
        ekb(1, 0) = 0.6;
        ekb(0, 1) = 0.7;
        ekb(1, 1) = 0.8;
        ModuleBase::matrix wg(2, 2);
        wg(0, 0) = 0.9;
        wg(1, 0) = 1.0;
        wg(0, 1) = 1.1;
        wg(1, 1) = 1.2;

        // Call the function to be tested
        ModuleIO::wfc_nao_write2file(filename, ctot.data(), TestParameters::sys().nlocal, 0, ekb, wg, true, false, "");

        // Check the output file
        Binstream wfc(filename, "r");
        int nbands, nlocal;
        wfc >> nbands;
        wfc >> nlocal;
        EXPECT_EQ(nbands, 2);
        EXPECT_EQ(nlocal, 2);
        for (int i = 0; i < nbands; i++)
        {
            int band_index;
            double ekb, wg;
            wfc >> band_index;
            wfc >> ekb;
            wfc >> wg;
            EXPECT_EQ(band_index, i + 1);
            EXPECT_DOUBLE_EQ(ekb, 0.5 + i * 0.2);
            EXPECT_DOUBLE_EQ(wg, 0.9 + i * 0.2);
            for (int j = 0; j < nlocal; j++)
            {
                double ctot;
                wfc >> ctot;
                EXPECT_DOUBLE_EQ(ctot, 0.1 + i * 0.2 + j * 0.1);
            }
        }
        wfc.close();

        // clean up
        std::remove(filename.c_str()); // remove the test file
    }
}

TEST(ModuleIOTest, WriteWfcNaoBinaryIgnoresHeader)
{
    if (GlobalV::MY_RANK == 0)
    {
        // Set up GlobalV
        GlobalV::DRANK = 0;
        TestParameters::input().nbands = 2;
        TestParameters::sys().nlocal = 2;

        const std::string filename = std::string(testing::TempDir()) + "test_wfc_nao_header.dat";
        std::vector<double> ctot = {0.1, 0.2, 0.3, 0.4};
        ModuleBase::matrix ekb(2, 2);
        ekb(0, 0) = 0.5;
        ekb(1, 0) = 0.6;
        ekb(0, 1) = 0.7;
        ekb(1, 1) = 0.8;
        ModuleBase::matrix wg(2, 2);
        wg(0, 0) = 0.9;
        wg(1, 0) = 1.0;
        wg(0, 1) = 1.1;
        wg(1, 1) = 1.2;

        const std::string header = "# ABACUS version: test\n";
        ModuleIO::wfc_nao_write2file(filename, ctot.data(), TestParameters::sys().nlocal, 0, ekb, wg, true, false, header);

        // the binary record must start with the band count, not the header
        Binstream wfc(filename, "r");
        int nbands = 0;
        int nlocal = 0;
        wfc >> nbands;
        wfc >> nlocal;
        EXPECT_EQ(nbands, 2);
        EXPECT_EQ(nlocal, 2);
        wfc.close();

        // clean up
        std::remove(filename.c_str());
    }
}

TEST(ModuleIOTest, WriteWfcNaoComplex)
{
    if (GlobalV::MY_RANK == 0)
    {
        // Set up GlobalV
        TestParameters::input().nbands = 2;
        TestParameters::sys().nlocal = 3;
        // set up test data
        std::string name = "test_wfc_nao_complex.txt";
        int ik = 0;
        ModuleBase::Vector3<double> kvec_c{0.0, 0.0, 0.0};
        ModuleBase::matrix ekb(1, 2);
        ekb(0, 0) = 0.9;
        ekb(0, 1) = 1.1;
        ModuleBase::matrix wg(1, 2);
        wg(0, 0) = 0.11;
        wg(0, 1) = 0.22;
        std::vector<std::complex<double>> ctot = {std::complex<double>(1.0, 0.0),
                                                  std::complex<double>(2.0, 0.0),
                                                  std::complex<double>(3.0, 0.0),
                                                  std::complex<double>(0.0, 1.0),
                                                  std::complex<double>(0.0, 2.0),
                                                  std::complex<double>(0.0, 3.0)};

        // Call the function
        ModuleIO::wfc_nao_write2file_complex(name, ctot.data(), TestParameters::sys().nlocal, ik, kvec_c, ekb, wg, false, false, "");
        // Check the output file
        std::ifstream ifs(name);
        std::string str((std::istreambuf_iterator<char>(ifs)), std::istreambuf_iterator<char>());
        EXPECT_THAT(str, testing::HasSubstr("1 (index of k points)"));
        EXPECT_THAT(str, testing::HasSubstr("0 0 0"));
        EXPECT_THAT(str, testing::HasSubstr("2 (number of bands)"));
        EXPECT_THAT(str, testing::HasSubstr("3 (number of orbitals)"));
        EXPECT_THAT(str, testing::HasSubstr("1 (band)"));
        EXPECT_THAT(str, testing::HasSubstr("(Ry)"));
        EXPECT_THAT(str, testing::HasSubstr("(Occupations)"));
        EXPECT_THAT(str, testing::HasSubstr("2 (band)"));
        // ifs.close();
        //  Clean up
        std::remove(name.c_str());
    }
}

TEST(ModuleIOTest, WriteWfcNaoComplexBinary)
{
    if (GlobalV::MY_RANK == 0)
    {
        // Set up GlobalV
        TestParameters::input().nbands = 2;
        TestParameters::sys().nlocal = 3;
        // set up test data
        std::string name = "test_wfc_nao_complex.dat";
        int ik = 0;
        ModuleBase::Vector3<double> kvec_c{0.0, 0.0, 0.0};
        ModuleBase::matrix ekb(1, 2);
        ekb(0, 0) = 0.9;
        ekb(0, 1) = 1.1;
        ModuleBase::matrix wg(1, 2);
        wg(0, 0) = 0.11;
        wg(0, 1) = 0.22;
        std::vector<std::complex<double>> ctot = {std::complex<double>(1.0, 0.0),
                                                  std::complex<double>(2.0, 2.0),
                                                  std::complex<double>(3.0, 4.0),
                                                  std::complex<double>(4.0, 4.0),
                                                  std::complex<double>(5.0, 6.0),
                                                  std::complex<double>(6.0, 8.0)};

        // Call the function
        ModuleIO::wfc_nao_write2file_complex(name, ctot.data(), TestParameters::sys().nlocal, ik, kvec_c, ekb, wg, true, false, "");
        // Check the output file

        Binstream wfc(name, "r");
        int ik1, nbands, nlocal;
        double kx, ky, kz;
        wfc >> ik1;
        wfc >> kx;
        wfc >> ky;
        wfc >> kz;
        wfc >> nbands;
        wfc >> nlocal;
        EXPECT_EQ(ik1, 1);
        EXPECT_DOUBLE_EQ(kx, 0.0);
        EXPECT_DOUBLE_EQ(ky, 0.0);
        EXPECT_DOUBLE_EQ(kz, 0.0);
        EXPECT_EQ(nbands, 2);
        EXPECT_EQ(nlocal, 3);
        for (int i = 0; i < nbands; i++)
        {
            int band_index;
            double ekb, wg;
            wfc >> band_index;
            wfc >> ekb;
            wfc >> wg;
            EXPECT_EQ(band_index, i + 1);
            EXPECT_DOUBLE_EQ(ekb, 0.9 + i * 0.2);
            EXPECT_DOUBLE_EQ(wg, 0.11 + i * 0.11);
            for (int j = 0; j < nlocal; j++)
            {
                std::complex<double> ctot;
                wfc >> ctot;
                EXPECT_DOUBLE_EQ(ctot.real(), 1.0 + i * 3.0 + j * 1.0);
                EXPECT_DOUBLE_EQ(ctot.imag(), 0.0 + i * 4.0 + j * 2.0);
            }
        }
        wfc.close();
        // Clean up
        std::remove(name.c_str());
    }
}

TEST(ModuleIOTest, WriteWfcNaoBinaryOpenFail)
{
#ifdef __MPI
    int my_rank = 0;
    MPI_Comm_rank(MPI_COMM_WORLD, &my_rank);
    if (my_rank != 0)
    {
        return;
    }
#endif
    const int nlocal = 2;
    std::string filename = "/nonexistent_dir/test_wfc_nao.dat";
    std::vector<double> ctot = {0.1, 0.2, 0.3, 0.4};
    ModuleBase::matrix ekb(2, 2);
    ModuleBase::matrix wg(2, 2);

    testing::internal::CaptureStdout();
    EXPECT_EXIT(ModuleIO::wfc_nao_write2file(filename, ctot.data(), nlocal, 0, ekb, wg, true, false, ""),
                ::testing::ExitedWithCode(1),
                "");
    std::string output = testing::internal::GetCapturedStdout();
    EXPECT_THAT(output, testing::HasSubstr("TIME STATISTICS"));
}

TEST(ModuleIOTest, WriteWfcNaoComplexBinaryOpenFail)
{
#ifdef __MPI
    int my_rank = 0;
    MPI_Comm_rank(MPI_COMM_WORLD, &my_rank);
    if (my_rank != 0)
    {
        return;
    }
#endif
    const int nlocal = 3;
    std::string name = "/nonexistent_dir/test_wfc_nao_complex.dat";
    int ik = 0;
    ModuleBase::Vector3<double> kvec_c{0.0, 0.0, 0.0};
    ModuleBase::matrix ekb(1, 2);
    ModuleBase::matrix wg(1, 2);
    std::vector<std::complex<double>> ctot = {std::complex<double>(1.0, 0.0),
                                              std::complex<double>(2.0, 0.0),
                                              std::complex<double>(3.0, 0.0),
                                              std::complex<double>(0.0, 1.0),
                                              std::complex<double>(0.0, 2.0),
                                              std::complex<double>(0.0, 3.0)};

    testing::internal::CaptureStdout();
    EXPECT_EXIT(ModuleIO::wfc_nao_write2file_complex(name, ctot.data(), nlocal, ik, kvec_c, ekb, wg, true, false, ""),
                ::testing::ExitedWithCode(1),
                "");
    std::string output = testing::internal::GetCapturedStdout();
    EXPECT_THAT(output, testing::HasSubstr("TIME STATISTICS"));
}

int main(int argc, char** argv)
{
    GlobalV::MY_RANK = 0;
#ifdef __MPI
    MPI_Init(&argc, &argv);
    MPI_Comm_size(MPI_COMM_WORLD, &GlobalV::NPROC);
    MPI_Comm_rank(MPI_COMM_WORLD, &GlobalV::MY_RANK);
#endif

    testing::InitGoogleTest(&argc, argv);
    int result = RUN_ALL_TESTS();
#ifdef __MPI
    MPI_Finalize();
#endif
    return result;
}

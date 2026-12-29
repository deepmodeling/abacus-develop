#include <gtest/gtest.h>
#include "source_base/module_out/orb_io.h"

#include "source_base/parallel_common.h"
#include "source_base/parallel_global.h"
#include <chrono>
#include <cstdio>
#include <sstream>

#include "source_base/constants.h"
namespace
{
int test_rank = 0;
int test_processes = 1;

class ScratchOrbital
{
  public:
    std::string path;
    explicit ScratchOrbital(const std::string& content)
    {
        if (test_rank == 0)
        {
            const long long stamp = std::chrono::steady_clock::now().time_since_epoch().count();
            path = testing::TempDir() + "orb_io_" + std::to_string(stamp) + ".orb";
            std::ofstream out(path);
            out << content;
        }
        Parallel_Common::bcast_string(path);
    }
    ~ScratchOrbital()
    {
        if (test_rank == 0) { std::remove(path.c_str()); }
    }
    void read(std::string& elem, double& ecut, int& nr, double& dr,
              std::vector<int>& nzeta, std::vector<std::vector<double>>& radials) const
    {
        std::ifstream in;
        if (test_rank == 0) { in.open(path); }
        ModuleIO::read_abacus_orb(in, elem, ecut, nr, dr, nzeta, radials, test_rank);
    }
};

const std::string header = "Element Ti\nEnergy Cutoff(Ry) 100\nLmax 2\n"
    "Number of Sorbital--> 2\nNumber of Porbital--> 0\nNumber of Dorbital--> 1\nMesh 3\ndr 0.5\n";
const std::string blocks = "Type L N\n0 2 0\n7 8 9\nType L N\n0 0 1\n4 5 6\nType L N\n0 0 0\n1 2 3\n";
} // namespace

class OrbIOTest : public testing::Test
{
  protected:
    void SetUp();
    void TearDown(){};

    const std::string file = "../../../tests/PP_ORB/Ti_gga_10au_100Ry_4s2p2d1f.orb";
    const double tol = 1e-12;
};

void OrbIOTest::SetUp() {}

TEST_F(OrbIOTest, ReadAbacusOrb)
{
    std::ifstream ifs;
    std::string elem;
    double ecut, dr;
    int nr;
    std::vector<int> nzeta;
    std::vector<std::vector<double>> radials;
    if (test_rank == 0)
    {
        ifs.open(file);
    }
    ModuleIO::read_abacus_orb(ifs, elem, ecut, nr, dr, nzeta, radials, test_rank);
    if (test_rank == 0)
    {
        ifs.close();
    }
    EXPECT_EQ(elem, "Ti");
    EXPECT_DOUBLE_EQ(ecut, 100.0);
    EXPECT_EQ(nr, 1001);
    EXPECT_DOUBLE_EQ(dr, 0.01);
    EXPECT_EQ(nzeta.size(), 4); // l from 0 to 3
    EXPECT_EQ(nzeta[0], 4);
    EXPECT_EQ(nzeta[1], 2);
    EXPECT_EQ(nzeta[2], 2);
    EXPECT_EQ(nzeta[3], 1);
    EXPECT_EQ(radials.size(), 9); // 4 + 2 + 2 + 1
    for(std::vector<double>& radial: radials)
    {
        EXPECT_EQ(radial.size(), 1001);
    }
    EXPECT_EQ(radials[0][0], -1.581711853170e-01);
    EXPECT_EQ(radials[0][4], -1.583907030513e-01);
    EXPECT_EQ(radials[0][996], -4.183526380009e-05);
    EXPECT_EQ(radials[0][1000], 0);
    EXPECT_EQ(radials[3][0], -1.166292682541e+00);
    EXPECT_EQ(radials[3][4], -1.164223359672e+00);
    EXPECT_EQ(radials[3][996], -3.183325576529e-04);
    EXPECT_EQ(radials[3][1000], 0);
    EXPECT_EQ(radials[8][0], 0);
    EXPECT_EQ(radials[8][4], 3.744878535962e-05);
    EXPECT_EQ(radials[8][996], 7.495357740660e-05);
    EXPECT_EQ(radials[8][1000], 0);
}

TEST_F(OrbIOTest, WriteAbacusOrb)
{
    std::ifstream ifs;
    std::string elem;
    double ecut, dr;
    int nr;
    std::vector<int> nzeta;
    std::vector<std::vector<double>> radials;
    if (test_rank == 0)
    {
        ifs.open(file);
    }
    ModuleIO::read_abacus_orb(ifs, elem, ecut, nr, dr, nzeta, radials, test_rank);
    if (test_rank == 0)
    {
        ifs.close();
    }

    ScratchOrbital scratch("");
    const std::string ftmp = scratch.path;
    std::ofstream ofs;
    if (test_rank == 0)
    {
        ofs.open(ftmp);
    }
    ModuleIO::write_abacus_orb(ofs, elem, ecut, nr, dr, nzeta, radials, test_rank);
    if (test_rank == 0)
    {
        ofs.close();
    }
    bool written = true;
    Parallel_Common::bcast_bool(written);

    std::ifstream ifs1;

    std::string elem1;
    double ecut1, dr1;
    int nr1;
    std::vector<int> nzeta1;
    std::vector<std::vector<double>> radials1;
    if (test_rank == 0)
    {
        ifs1.open(ftmp);
    }
    ModuleIO::read_abacus_orb(ifs1, elem1, ecut1, nr1, dr1, nzeta1, radials1, test_rank);
    if (test_rank == 0)
    {
        ifs1.close();
    }

    EXPECT_EQ(elem, elem1);
    EXPECT_DOUBLE_EQ(ecut, ecut1);
    EXPECT_EQ(nr, nr1);
    EXPECT_DOUBLE_EQ(dr, dr1);
    EXPECT_EQ(nzeta.size(), nzeta1.size());
    for (int i = 0; i < nzeta.size(); ++i)
    {
        EXPECT_EQ(nzeta[i], nzeta1[i]);
    }
    EXPECT_EQ(radials.size(), radials1.size());
    for (int i = 0; i < radials.size(); ++i)
    {
        EXPECT_EQ(radials[i].size(), radials1[i].size());
        for (int j = 0; j < radials[i].size(); ++j)
        {
            EXPECT_NEAR(radials[i][j], radials1[i][j], tol);
        }
    }
    if (test_rank == 0)
    {
        remove(ftmp.c_str());
    }
}

TEST(OrbIO, OutOfOrderBlocksZeroShellAndRepeatedRead)
{
    const std::string text = header + blocks;
    ScratchOrbital file(text);
    std::string elem;
    double ecut = 0.0;
    double dr = 0.0;
    int nr = 0;
    std::vector<int> nzeta = {99};
    std::vector<std::vector<double>> radials = {{99.0}};
    for (int repeat = 0; repeat < 2; ++repeat)
    {
        file.read(elem, ecut, nr, dr, nzeta, radials);
        EXPECT_EQ(elem, "Ti");
        EXPECT_DOUBLE_EQ(ecut, 100.0);
        EXPECT_EQ(nr, 3);
        EXPECT_DOUBLE_EQ(dr, 0.5);
        EXPECT_EQ(nzeta, (std::vector<int>{2, 0, 1}));
        EXPECT_EQ(radials, (std::vector<std::vector<double>>{{1, 2, 3}, {4, 5, 6}, {7, 8, 9}}));
    }
}

TEST(OrbIO, MalformedFilesAreRejected)
{
#ifdef __MPI
    GTEST_SKIP() << "Malformed files use serial death tests and a collective MPI error test.";
#endif
    const std::vector<std::string> invalid = {
        "", "Element Ti\nMesh 3\ndr 0.5\n", // missing header fields
        "Element Ti\nEnergy Cutoff(Ry) 100\nLmax -1\n",
        "Element Ti\nEnergy Cutoff(Ry) 100\nLmax 0\nNumber of Sorbital--> -1\n",
        header + "Type L N\n0 3 0\n1 2 3\n", // l out of range
        header + "Type L N\n0 0 2\n1 2 3\n", // zeta out of range
        header + "Type L N\n0 0 -1\n1 2 3\n",
        header + "Type L N\n0 0 0\n1 2 3\nType L N\n0 0 0\n1 2 3\n", // duplicate
        header + "Type L N\n0 0 0\n1 2\n", // truncated values
        header + "Type L N\n0 0 0\n1 nan 3\n",
        header + "Type L N\n0 0 0\n1 inf 3\n",
        header + "Type L N\n0 0 0\n1 2 3\n", // missing blocks
        header + "Type L N\n0 0 0\n1 broken 3\n"};
    std::string elem;
    double ecut = 0.0;
    double dr = 0.0;
    int nr = 0;
    std::vector<int> nzeta;
    std::vector<std::vector<double>> radials;
    for (const std::string& text : invalid)
    {
        ScratchOrbital file(text);
        EXPECT_EXIT(file.read(elem, ecut, nr, dr, nzeta, radials), testing::ExitedWithCode(1), "");
    }
    for (const std::string& spacing : {"0", "-0.5", "nan"})
    {
        std::string text = header;
        text.replace(text.find("dr 0.5"), 6, "dr " + spacing);
        text += blocks;
        ScratchOrbital file(text);
        EXPECT_EXIT(file.read(elem, ecut, nr, dr, nzeta, radials), testing::ExitedWithCode(1), "");
    }
}

int main(int argc, char** argv)
{
    testing::InitGoogleTest(&argc, argv);
    int threads = 1;
    Parallel_Global::read_pal_param(argc, argv, test_processes, threads, test_rank);
#ifdef __MPI
    GRID_WORLD = MPI_COMM_NULL;
    DIAG_WORLD = MPI_COMM_NULL;
    int pool_info[6] = {0};
    const int one = 1;
    Parallel_Global::init_pools(test_processes, test_rank, one, one,
        pool_info[0], pool_info[1], pool_info[2], pool_info[3], pool_info[4], pool_info[5]);
#endif
    if (argc > 1 && std::string(argv[1]) == "--invalid-orbital")
    {
        const std::string text = header + "Type L N\n0 9 0\n1 2 3\n";
        ScratchOrbital file(text);
        std::string elem;
        double ecut = 0.0;
        double dr = 0.0;
        int nr = 0;
        std::vector<int> nzeta;
        std::vector<std::vector<double>> radials;
        file.read(elem, ecut, nr, dr, nzeta, radials);
        return 0; // CTest expects collective rejection, not successful parsing
    }
    const int status = RUN_ALL_TESTS();
#ifdef __MPI
    Parallel_Global::finalize_mpi();
#endif
    return status;
}

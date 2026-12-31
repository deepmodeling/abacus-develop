#include "gtest/gtest.h"

#include <chrono>
#include <cstdio>
#include <fstream>
#include <string>

#ifdef _WIN32
#include <process.h>
#else
#include <unistd.h>
#endif

#include "source_base/global_variable.h"
#include "source_cell/read_pp_ucell.h"

class CalNwfcTest : public ::testing::Test
{
  protected:
    UnitCell ucell;
    std::ofstream ofs;
    std::ofstream& warning_log = GlobalV::ofs_warning;
    std::ofstream saved_warning_log;
    std::string warning_path;

    void SetUp() override
    {
#ifdef _WIN32
        const int pid = _getpid();
#else
        const pid_t pid = getpid();
#endif
        const std::chrono::steady_clock::rep stamp = std::chrono::steady_clock::now().time_since_epoch().count();
        warning_path = testing::TempDir() + "test_cal_wfc_" + std::to_string(pid) + "_" + std::to_string(stamp)
                       + ".warning.log";
        // AUTO_SET writes to the warning stream, independently of cal_nwfc's log argument.
        saved_warning_log.swap(warning_log);
        warning_log.open(warning_path);
        ASSERT_TRUE(warning_log.is_open()) << warning_path;

        ucell.ntype = 2;
        ucell.nat = 3;
        ucell.atoms = new Atom[2];
        ucell.set_atom_flag = true;

        // Species 0: 2 atoms, lmax = 1 (2s, 1p => nw = 2*1 + 1*3 = 5)
        ucell.atoms[0].na = 2;
        ucell.atoms[0].nwl = 1;
        ucell.atoms[0].l_nchi = {2, 1};
        ucell.atoms[0].nw = 5;
        ucell.atoms[0].ncpp.nchi = 2;
        ucell.atoms[0].ncpp.lchi = {0, 1};

        // Species 1: 1 atom, lmax = 2 (1s, 1p, 1d => nw = 1 + 3 + 5 = 9)
        ucell.atoms[1].na = 1;
        ucell.atoms[1].nwl = 2;
        ucell.atoms[1].l_nchi = {1, 1, 1};
        ucell.atoms[1].nw = 9;
        ucell.atoms[1].ncpp.nchi = 3;
        ucell.atoms[1].ncpp.lchi = {0, 1, 2};
    }

    void TearDown() override
    {
        saved_warning_log.swap(warning_log);
        if (saved_warning_log.is_open())
        {
            saved_warning_log.close();
            EXPECT_FALSE(saved_warning_log.fail()) << warning_path;
            EXPECT_EQ(std::remove(warning_path.c_str()), 0) << warning_path;
        }
    }

    void expect_no_auto_set()
    {
        warning_log.flush();
        ASSERT_TRUE(warning_log.good()) << warning_path;
        std::ifstream warnings(warning_path);
        ASSERT_TRUE(warnings.is_open()) << warning_path;
        std::string line;
        while (std::getline(warnings, line))
        {
            EXPECT_EQ(line.find("AUTO_SET"), std::string::npos) << line;
        }
        EXPECT_TRUE(warnings.eof() && !warnings.bad()) << warning_path;
    }
};

TEST_F(CalNwfcTest, ComputesLocalBasisIndexingForLcaoWithoutAutoSet)
{
    const int nspin = 1;
    const int nlocal = 2 * 5 + 1 * 9; // 19
    const int npol = 1;

    // read_pseudo passes the original INPUT value even after cal_nbands sets the band count.
    unitcell::cal_nwfc(ofs, ucell, ucell.atoms, nspin, nlocal, npol, "lcao", "ksdft", "atomic", 0);
    expect_no_auto_set();

    EXPECT_EQ(ucell.namax, 2);
    EXPECT_EQ(ucell.nwmax, 9);
    EXPECT_EQ(ucell.lmax, 2);
    EXPECT_EQ(ucell.nmax, 2);
    EXPECT_EQ(ucell.nmax_total, 3);
    EXPECT_EQ(ucell.lmax_ppwf, 2);
    EXPECT_EQ(ucell.atoms[0].stapos_wf, 0);
    EXPECT_EQ(ucell.atoms[1].stapos_wf, 10);
    ASSERT_EQ(static_cast<int>(ucell.iwt2iat.size()), nlocal);
    ASSERT_EQ(static_cast<int>(ucell.iwt2iw.size()), nlocal);
    EXPECT_EQ(ucell.iwt2iat[0], 0);
    EXPECT_EQ(ucell.iwt2iat[5], 1);
    EXPECT_EQ(ucell.iwt2iat[10], 2);
    EXPECT_EQ(ucell.iwt2iw[10], 0);
    EXPECT_EQ(ucell.iwt2iw[18], 8);
}

TEST_F(CalNwfcTest, DoesNotLogAutoSetForLcaoInPw)
{
    const int nlocal = 2 * 5 + 1 * 9;
    unitcell::cal_nwfc(ofs, ucell, ucell.atoms, 1, nlocal, 1, "lcao_in_pw", "ksdft", "atomic", 0);
    expect_no_auto_set();
}

TEST_F(CalNwfcTest, ComputesNoncollinearIndexingForNspin4)
{
    const int nspin = 4;
    const int npol = 2;
    const int nlocal = (2 * 5 + 1 * 9) * 2; // 38

    unitcell::cal_nwfc(ofs, ucell, ucell.atoms, nspin, nlocal, npol, "pw", "ksdft", "nao", 0);
    expect_no_auto_set();

    EXPECT_EQ(ucell.atoms[0].stapos_wf, 0);
    EXPECT_EQ(ucell.atoms[1].stapos_wf, 20);
    ASSERT_EQ(static_cast<int>(ucell.iwt2iat.size()), nlocal);
    EXPECT_EQ(ucell.iwt2iat[19], 1);
    EXPECT_EQ(ucell.iwt2iat[20], 2);
    EXPECT_EQ(ucell.iwt2iw[37], 17);
}

#include "gtest/gtest.h"

#include <cstdio>
#include <fstream>
#include <string>

#include "source_cell/read_pp_ucell.h"

class CalNwfcTest : public ::testing::Test
{
  protected:
    UnitCell ucell;
    std::ofstream ofs;
    std::string log_path;

    void SetUp() override
    {
        log_path = testing::TempDir() + "test_cal_nwfc.log";
        ofs.open(log_path);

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
        ofs.close();
        std::remove(log_path.c_str());
    }
};

TEST_F(CalNwfcTest, ComputesLocalBasisIndexingForLcaoWithoutMutatingNbands)
{
    const int nspin = 1;
    const int nlocal = 2 * 5 + 1 * 9; // 19
    const int npol = 1;

    // Pass nbands = 0 (uninitialized default INPUT value) with lcao basis, matching read_pseudo()
    unitcell::cal_nwfc(ofs, ucell, ucell.atoms, nspin, nlocal, npol, "lcao", "ksdft", "atomic", 0);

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

TEST_F(CalNwfcTest, ComputesNoncollinearIndexingForNspin4)
{
    const int nspin = 4;
    const int npol = 2;
    const int nlocal = (2 * 5 + 1 * 9) * 2; // 38

    unitcell::cal_nwfc(ofs, ucell, ucell.atoms, nspin, nlocal, npol, "pw", "ksdft", "nao", 0);

    EXPECT_EQ(ucell.atoms[0].stapos_wf, 0);
    EXPECT_EQ(ucell.atoms[1].stapos_wf, 20);
    ASSERT_EQ(static_cast<int>(ucell.iwt2iat.size()), nlocal);
    EXPECT_EQ(ucell.iwt2iat[19], 1);
    EXPECT_EQ(ucell.iwt2iat[20], 2);
    EXPECT_EQ(ucell.iwt2iw[37], 17);
}

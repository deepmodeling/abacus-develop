#include "source_hamilt/module_xc/xc_functional.h"
#include "source_pw/module_pwdft/dftu_base.h"
#include "source_pw/module_pwdft/dftu_pw.h"
#include "source_pw/module_pwdft/setup_dftu_pw.h"
#include "gtest/gtest.h"

#include <complex>
#include <vector>

int XC_Functional::func_type = 1;
bool XC_Functional::ked_flag = false;

namespace
{
int projection_calls = 0;
}

// Projection is expensive and independently tested. Observe the scheduling boundary.
void DFTU_BASE::cal_occ_pw(
    const void *,
    const ModuleBase::matrix &,
    const UnitCell &,
    Charge_Mixing *,
    const int *,
    int,
    int,
    const std::string &,
    const std::vector<int> &,
    const std::vector<double> &,
    const std::vector<int> &,
    OccupationMatrix &,
    OccMatMixer *,
    std::vector<std::complex<double>> &,
    double &)
{
    ++projection_calls;
}

class SetupDftuPwTest : public testing::Test
{
  protected:
    // File parsing/seeding is covered by test_dftu_base; select only its policy here.
    class PolicyDftu : public Plus_U_Base
    {
      public:
        void select_policy(const int mode) { this->init_occ_mat = mode; }
    };

    UnitCell cell;
    Charge_Mixing chgmix;
    const std::vector<int> channels = {0};
    const std::vector<double> hubbard_u = {4.0};

    void SetUp() override
    {
        cell.ntype = 1;
        cell.nat = 1;
        cell.atoms = new Atom[1];
        cell.set_atom_flag = true;
        cell.atoms[0].na = 1;
        cell.atoms[0].nwl = 0;
        cell.atoms[0].l_nchi = {1};
        cell.iat2it = {0};
        cell.itia2iat.create(1, 1);
        cell.itia2iat(0, 0) = 0;
        projection_calls = 0;
    }

    void init(Plus_U_Base &dftu, int mixing)
    {
        dftu.init_base(
            cell, 1, 2, channels, false, 0.5, "", "", "none", "cpu", hubbard_u, 0.0, 0, mixing,
            DFTU_BASE::SOC_LAYOUT_PAULI);
    }
};

TEST_F(SetupDftuPwTest, ProjectionPolicyCoversInitialSeedFixedAndIonicReruns)
{
    for (int mode = 0; mode < 3; ++mode)
    {
        EXPECT_FALSE(DFTU_BASE::should_project_occ_pw(1, 0, mode));
        const bool project = mode != 2;
        EXPECT_EQ(DFTU_BASE::should_project_occ_pw(2, 0, mode), project);
        EXPECT_EQ(DFTU_BASE::should_project_occ_pw(1, 1, mode), project);
    }
    for (const int mode : {0, 1, 2})
    {
        SCOPED_TRACE(mode);
        PolicyDftu dftu;
        init(dftu, 0);
        dftu.select_policy(mode);
        projection_calls = 0;
        ModuleBase::matrix weights;
        DFTU_BASE::iter_init_dftu_pw(1, 0, dftu, nullptr, weights, cell, &chgmix, 1, nullptr, 2, 1);
        EXPECT_EQ(projection_calls, 0);
        DFTU_BASE::iter_init_dftu_pw(2, 0, dftu, nullptr, weights, cell, &chgmix, 1, nullptr, 2, 1);
        const int after_electronic_step = mode == 2 ? 0 : 1;
        EXPECT_EQ(projection_calls, after_electronic_step);
        DFTU_BASE::iter_init_dftu_pw(1, 1, dftu, nullptr, weights, cell, &chgmix, 1, nullptr, 2, 1);
        const int after_ionic_step = mode == 2 ? 0 : 2;
        EXPECT_EQ(projection_calls, after_ionic_step);
    }
}

TEST_F(SetupDftuPwTest, SaveWithoutMixerOnlyWhenProjectionRuns)
{
    Plus_U_Base dftu;
    init(dftu, 0);
    dftu.occmat().mat(0, 0, 0).c[0] = 0.7;
    DFTU_BASE::prepare_mixing_dftu_pw(1, 0, cell, dftu, chgmix);
    EXPECT_DOUBLE_EQ(dftu.occmat().data_save()[0][0][0].c[0], 0.0);
    DFTU_BASE::prepare_mixing_dftu_pw(2, 0, cell, dftu, chgmix);
    EXPECT_DOUBLE_EQ(dftu.occmat().data_save()[0][0][0].c[0], 0.7);
    dftu.occmat().mat(0, 0, 0).c[0] = 0.3;
    DFTU_BASE::prepare_mixing_dftu_pw(1, 0, cell, dftu, chgmix);
    EXPECT_DOUBLE_EQ(dftu.occmat().data_save()[0][0][0].c[0], 0.7);
    DFTU_BASE::prepare_mixing_dftu_pw(1, 1, cell, dftu, chgmix);
    EXPECT_DOUBLE_EQ(dftu.occmat().data_save()[0][0][0].c[0], 0.3);
}

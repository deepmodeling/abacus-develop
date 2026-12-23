#include "dftu_base_test_fixture.h"
#include "source_base/constants.h"
#include "source_pw/module_pwdft/dftu_base.h"

#include <sstream>
#include <string>
#include <vector>

// PW can restart charge mixing while DeltaSpin still blocks U advancement.
// LCAO and unconstrained PW use the same stage interface with permission true.
TEST_F(DFTUBaseTest, URampingStageSeparatesRestartPermissionAndActualAdvance)
{
    Plus_U_Base dftu;
    const std::vector<int> channels = {2};
    const std::vector<double> target = {0.005};
    dftu.init_base(
        ucell, 1, 2, channels, false, 0.5, "", "", "none", "cpu", target, 0.002, 0, 0, DFTU_BASE::SOC_LAYOUT_PAULI);
    std::ostringstream notice;
    EXPECT_FALSE(dftu.u_converged());

    const Plus_U_Base::URampingStatus blocked = dftu.update_uramping_stage(true, false, notice);
    EXPECT_TRUE(blocked.active);
    EXPECT_FALSE(blocked.advanced);
    EXPECT_FALSE(blocked.at_target);
    EXPECT_DOUBLE_EQ(dftu.get_u_current(0), 0.0);
    EXPECT_TRUE(notice.str().empty());

    const Plus_U_Base::URampingStatus ordinary = dftu.update_uramping_stage(false, true, notice);
    EXPECT_TRUE(ordinary.active);
    EXPECT_FALSE(ordinary.advanced);
    EXPECT_FALSE(ordinary.at_target);
    EXPECT_DOUBLE_EQ(dftu.get_u_current(0), 0.0);
    EXPECT_TRUE(notice.str().empty());

    const Plus_U_Base::URampingStatus first = dftu.update_uramping_stage(true, true, notice);
    EXPECT_TRUE(first.advanced);
    EXPECT_FALSE(first.at_target);
    EXPECT_DOUBLE_EQ(dftu.get_u_current(0), 0.002);
    const std::string first_notice = notice.str();
    EXPECT_NE(first_notice.find(" U-Ramping! Current U = "), std::string::npos);

    const Plus_U_Base::URampingStatus paused = dftu.update_uramping_stage(true, false, notice);
    EXPECT_FALSE(paused.advanced);
    EXPECT_FALSE(paused.at_target);
    EXPECT_DOUBLE_EQ(dftu.get_u_current(0), 0.002);
    EXPECT_EQ(notice.str(), first_notice);

    const Plus_U_Base::URampingStatus second = dftu.update_uramping_stage(true, true, notice);
    EXPECT_TRUE(second.advanced);
    EXPECT_FALSE(second.at_target);
    EXPECT_DOUBLE_EQ(dftu.get_u_current(0), 0.004);
    EXPECT_FALSE(dftu.u_converged());
    const Plus_U_Base::URampingStatus final = dftu.update_uramping_stage(true, true, notice);
    EXPECT_TRUE(final.advanced);
    EXPECT_TRUE(final.at_target);
    EXPECT_DOUBLE_EQ(dftu.get_u_current(0), 0.005);
    EXPECT_TRUE(dftu.u_converged());
    const Plus_U_Base::URampingStatus unchanged = dftu.update_uramping_stage(true, true, notice);
    EXPECT_FALSE(unchanged.advanced);
    EXPECT_TRUE(unchanged.at_target);
    EXPECT_DOUBLE_EQ(dftu.get_u_current(0), 0.005);
}

TEST_F(DFTUBaseTest, PrepareURampingPrintsActualPassStateAndReportsRearming)
{
    Plus_U_Base dftu;
    const std::vector<int> channels = {2};
    const double target_u = 5.0 / ModuleBase::Ry_to_eV;
    const double increment = 2.0 / ModuleBase::Ry_to_eV;
    const std::vector<double> target = {target_u};
    dftu.init_base(
        ucell, 1, 2, channels, false, 0.5, "", "", "none", "cpu", target, increment, 0, 0, DFTU_BASE::SOC_LAYOUT_PAULI);
    std::ostringstream notice;
    EXPECT_FALSE(dftu.prepare_uramping(1, false, true, notice));
    EXPECT_EQ(notice.str(), " U-Ramping! Current U = 0  eV \n");
    EXPECT_FALSE(dftu.prepare_uramping(2, false, true, notice));
    EXPECT_TRUE(dftu.prepare_uramping(3, true, false, notice)); // DeltaSpin blocks U, not rearming.
    EXPECT_DOUBLE_EQ(dftu.get_u_current(0), 0.0);
    EXPECT_EQ(notice.str(), " U-Ramping! Current U = 0  eV \n");
    EXPECT_TRUE(dftu.prepare_uramping(4, true, true, notice));
    EXPECT_DOUBLE_EQ(dftu.get_u_current(0), increment);
    EXPECT_EQ(notice.str(), " U-Ramping! Current U = 0  eV \n U-Ramping! Current U = 2  eV \n");

    notice.str("");
    EXPECT_FALSE(dftu.prepare_uramping(1, false, true, notice)); // New SCF pass retains actual U.
    EXPECT_EQ(notice.str(), " U-Ramping! Current U = 2  eV \n");
    EXPECT_TRUE(dftu.prepare_uramping(2, true, true, notice));
    EXPECT_DOUBLE_EQ(dftu.get_u_current(0), 2.0 * increment);
    EXPECT_FALSE(dftu.prepare_uramping(3, true, true, notice)); // Clamp and stop rearming at target.
    EXPECT_DOUBLE_EQ(dftu.get_u_current(0), target_u);
    EXPECT_TRUE(dftu.u_converged());
    EXPECT_EQ(
        notice.str(),
        " U-Ramping! Current U = 2  eV \n U-Ramping! Current U = 4  eV \n U-Ramping! Current U = 5  eV \n");
    notice.str("");
    EXPECT_FALSE(dftu.prepare_uramping(1, false, true, notice));
    EXPECT_EQ(notice.str(), " U-Ramping! Current U = 5  eV \n");
}

TEST_F(DFTUBaseTest, DisabledURampingStageNeverUpdatesOrPrints)
{
    const std::vector<int> channels = {2};
    const std::vector<double> target = {0.005};
    for (const double increment : {0.0, -1.0})
    {
        Plus_U_Base dftu;
        dftu.init_base(
            ucell, 1, 2, channels, false, 0.5, "", "", "none", "cpu", target, increment, 0, 0,
            DFTU_BASE::SOC_LAYOUT_PAULI);
        std::ostringstream notice;
        EXPECT_FALSE(dftu.prepare_uramping(1, true, true, notice));
        dftu.write_uramping(notice);
        const Plus_U_Base::URampingStatus status = dftu.update_uramping_stage(true, true, notice);
        EXPECT_FALSE(status.active);
        EXPECT_FALSE(status.advanced);
        EXPECT_TRUE(status.at_target);
        EXPECT_DOUBLE_EQ(dftu.get_u_current(0), 0.005);
        EXPECT_TRUE(notice.str().empty());
    }
}

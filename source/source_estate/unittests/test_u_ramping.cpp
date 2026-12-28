#include "source_base/constants.h"
#include "source_estate/u_ramping.h"
#include "gtest/gtest.h"

#include <sstream>
#include <string>
#include <vector>

// PW can restart charge mixing while DeltaSpin still blocks U advancement.
// LCAO and unconstrained PW use the same stage interface with permission true.
TEST(URampingTest, URampingStageSeparatesRestartPermissionAndActualAdvance)
{
    std::vector<double> current = {0.0};
    const std::vector<double> target = {0.005};
    const u_ramping::State state{current, target, 0.002, false};
    std::ostringstream notice;
    EXPECT_FALSE(u_ramping::converged(current, target, false));

    const u_ramping::Status blocked = u_ramping::update_stage(state, true, false, notice);
    EXPECT_TRUE(blocked.active);
    EXPECT_FALSE(blocked.advanced);
    EXPECT_FALSE(blocked.at_target);
    EXPECT_DOUBLE_EQ(current[0], 0.0);
    EXPECT_TRUE(notice.str().empty());

    const u_ramping::Status ordinary = u_ramping::update_stage(state, false, true, notice);
    EXPECT_TRUE(ordinary.active);
    EXPECT_FALSE(ordinary.advanced);
    EXPECT_FALSE(ordinary.at_target);
    EXPECT_DOUBLE_EQ(current[0], 0.0);
    EXPECT_TRUE(notice.str().empty());

    const u_ramping::Status first = u_ramping::update_stage(state, true, true, notice);
    EXPECT_TRUE(first.advanced);
    EXPECT_FALSE(first.at_target);
    EXPECT_DOUBLE_EQ(current[0], 0.002);
    const std::string first_notice = notice.str();
    EXPECT_NE(first_notice.find(" U-Ramping! Current U = "), std::string::npos);

    const u_ramping::Status paused = u_ramping::update_stage(state, true, false, notice);
    EXPECT_FALSE(paused.advanced);
    EXPECT_FALSE(paused.at_target);
    EXPECT_DOUBLE_EQ(current[0], 0.002);
    EXPECT_EQ(notice.str(), first_notice);

    const u_ramping::Status second = u_ramping::update_stage(state, true, true, notice);
    EXPECT_TRUE(second.advanced);
    EXPECT_FALSE(second.at_target);
    EXPECT_DOUBLE_EQ(current[0], 0.004);
    EXPECT_FALSE(u_ramping::converged(current, target, false));
    const u_ramping::Status final = u_ramping::update_stage(state, true, true, notice);
    EXPECT_TRUE(final.advanced);
    EXPECT_TRUE(final.at_target);
    EXPECT_DOUBLE_EQ(current[0], 0.005);
    EXPECT_TRUE(u_ramping::converged(current, target, false));
    const u_ramping::Status unchanged = u_ramping::update_stage(state, true, true, notice);
    EXPECT_FALSE(unchanged.advanced);
    EXPECT_TRUE(unchanged.at_target);
    EXPECT_DOUBLE_EQ(current[0], 0.005);
}

TEST(URampingTest, PrepareURampingPrintsActualPassStateAndReportsRearming)
{
    const double target_u = 5.0 / ModuleBase::Ry_to_eV;
    const double increment = 2.0 / ModuleBase::Ry_to_eV;
    const std::vector<double> target = {target_u};
    std::vector<double> current = {0.0};
    const u_ramping::State state{current, target, increment, false};
    std::ostringstream notice;
    EXPECT_FALSE(u_ramping::prepare(state, 1, false, true, notice));
    EXPECT_EQ(notice.str(), " U-Ramping! Current U = 0  eV \n");
    EXPECT_FALSE(u_ramping::prepare(state, 2, false, true, notice));
    EXPECT_TRUE(u_ramping::prepare(state, 3, true, false, notice)); // DeltaSpin blocks U, not rearming.
    EXPECT_DOUBLE_EQ(current[0], 0.0);
    EXPECT_EQ(notice.str(), " U-Ramping! Current U = 0  eV \n");
    EXPECT_TRUE(u_ramping::prepare(state, 4, true, true, notice));
    EXPECT_DOUBLE_EQ(current[0], increment);
    EXPECT_EQ(notice.str(), " U-Ramping! Current U = 0  eV \n U-Ramping! Current U = 2  eV \n");

    notice.str("");
    EXPECT_FALSE(u_ramping::prepare(state, 1, false, true, notice)); // New SCF pass retains actual U.
    EXPECT_EQ(notice.str(), " U-Ramping! Current U = 2  eV \n");
    EXPECT_TRUE(u_ramping::prepare(state, 2, true, true, notice));
    EXPECT_DOUBLE_EQ(current[0], 2.0 * increment);
    EXPECT_FALSE(u_ramping::prepare(state, 3, true, true, notice)); // Clamp and stop rearming at target.
    EXPECT_DOUBLE_EQ(current[0], target_u);
    EXPECT_TRUE(u_ramping::converged(current, target, false));
    EXPECT_EQ(
        notice.str(),
        " U-Ramping! Current U = 2  eV \n U-Ramping! Current U = 4  eV \n U-Ramping! Current U = 5  eV \n");
    notice.str("");
    EXPECT_FALSE(u_ramping::prepare(state, 1, false, true, notice));
    EXPECT_EQ(notice.str(), " U-Ramping! Current U = 5  eV \n");
}

TEST(URampingTest, DisabledURampingStageNeverUpdatesOrPrints)
{
    const std::vector<double> target = {0.005};
    for (const double increment : {0.0, -1.0})
    {
        std::vector<double> current = target;
        const u_ramping::State state{current, target, increment, false};
        std::ostringstream notice;
        EXPECT_FALSE(u_ramping::prepare(state, 1, true, true, notice));
        u_ramping::write(current, increment, false, notice);
        const u_ramping::Status status = u_ramping::update_stage(state, true, true, notice);
        EXPECT_FALSE(status.active);
        EXPECT_FALSE(status.advanced);
        EXPECT_TRUE(status.at_target);
        EXPECT_DOUBLE_EQ(current[0], 0.005);
        EXPECT_TRUE(notice.str().empty());
    }
}

TEST(URampingTest, YukawaSkipsAdvancementAndOutput)
{
    std::vector<double> current = {0.003};
    const std::vector<double> target = {0.005};
    const u_ramping::State state{current, target, 0.002, true};
    std::ostringstream notice;
    EXPECT_FALSE(u_ramping::prepare(state, 1, true, true, notice));
    EXPECT_DOUBLE_EQ(current[0], 0.003);
    EXPECT_TRUE(u_ramping::converged(current, target, true));
    EXPECT_TRUE(notice.str().empty());
}

#include "read_input_test_helpers.h"

#include "gmock/gmock.h"
#include "gtest/gtest.h"

using ReadInputTest::check_item;
using ReadInputTest::item_named;

TEST(ReadInputEstrucMix, OnsiteDmrSymmetryWarning)
{
    ModuleIO::ReadInput readinput(0);
    const ModuleIO::Input_Item item = item_named(readinput, "mixing_dmr");

    Parameter param;
    Input_para &inp = TestParameters::input(param);
    inp.basis_type = "lcao";
    inp.scf_thr_type = 2;
    inp.mixing_restart = 0.01;
    inp.mixing_dftu = false;
    inp.mixing_dmr = true;
    inp.dft_plus_u = 1;
    inp.symmetry = "1";

    testing::internal::CaptureStdout();
    check_item(item, param);
    const std::string warning = testing::internal::GetCapturedStdout();
    EXPECT_THAT(warning, testing::HasSubstr("may bypass the mixed DMR"));
    EXPECT_THAT(warning, testing::HasSubstr("Use symmetry=0"));

    inp.symmetry = "0";
    testing::internal::CaptureStdout();
    check_item(item, param);
    EXPECT_TRUE(testing::internal::GetCapturedStdout().empty());
}

TEST(ReadInputEstrucMix, DmrMixingRestrictions)
{
    ModuleIO::ReadInput readinput(0);
    const ModuleIO::Input_Item dmr = item_named(readinput, "mixing_dmr");
    Parameter param;
    Input_para &inp = TestParameters::input(param);
    inp.basis_type = "lcao";
    inp.dft_plus_u = 1;
    inp.mixing_dmr = true;
    inp.scf_thr_type = 2;
    inp.scf_thr = 1e-8;
    inp.mixing_restart = 0.01;
    inp.symmetry = "0";
    check_item(dmr, param); // Supported combination must remain accepted.
    inp.basis_type = "pw";
    EXPECT_EXIT(check_item(dmr, param), testing::ExitedWithCode(1), "");
    inp.basis_type = "lcao";
    inp.scf_thr_type = 1;
    EXPECT_EXIT(check_item(dmr, param), testing::ExitedWithCode(1), "");
    inp.scf_thr_type = 2;
    inp.mixing_restart = 0.0;
    EXPECT_EXIT(check_item(dmr, param), testing::ExitedWithCode(1), "");
    inp.mixing_restart = 0.01;
    inp.mixing_dftu = true;
    EXPECT_EXIT(check_item(dmr, param), testing::ExitedWithCode(1), "");
}

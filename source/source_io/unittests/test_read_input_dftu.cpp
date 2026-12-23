#include "read_input_test_helpers.h"
#include "source_io/module_parameter/parameter.h"
#include "source_io/module_parameter/read_input.h"

#include "gmock/gmock.h"
#include "gtest/gtest.h"

#include <algorithm>
#include <cmath>
#include <iomanip>
#include <limits>
#include <sstream>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

using ReadInputTest::item_named;
using ReadInputTest::read_value;

TEST(ReadInputDftu, RegisteredDefaultsAndScalarReader)
{
    ModuleIO::ReadInput reader(0);
    Parameter parameter;
    ModuleIO::Input_Item dc = item_named(reader, "dftu_dc");
    ModuleIO::Input_Item alpha = item_named(reader, "dftu_alpha");
    EXPECT_EQ(parameter.inp.dftu_dc, "fll");
    ASSERT_TRUE(alpha.check_value);
    alpha.check_value(alpha, parameter); // Default FLL is not restricted.
    dc.str_values = {"mixed"};
    dc.read_value(dc, parameter);
    alpha.str_values = {"0.25"};
    alpha.read_value(alpha, parameter);
    EXPECT_EQ(parameter.inp.dftu_dc, "mixed");
    EXPECT_DOUBLE_EQ(parameter.inp.dftu_alpha, 0.25);
    alpha.get_final_value(alpha, parameter);
    EXPECT_EQ(alpha.final_value.str(), "0.25");
    alpha.str_values = {"0.25garbage"};
    EXPECT_THROW(alpha.read_value(alpha, parameter), std::exception);
}

TEST(ReadInputDftu, RegisteredCrossParameterChecks)
{
    ModuleIO::ReadInput reader(0);
    Parameter parameter;
    read_value(reader, parameter, "dft_plus_u", "1");
    read_value(reader, parameter, "basis_type", "lcao");
    read_value(reader, parameter, "ks_solver", "genelpa");
    read_value(reader, parameter, "dft_functional", "PBE");
    read_value(reader, parameter, "symmetry", "0");
    read_value(reader, parameter, "dftu_dc", "mixed");
    // AMF/mixed requires a non-hybrid functional: reset the EXX exchange
    // weights to their (empty) defaults so dftu_alpha validation reaches the
    // non-EXX branch. This is environment setup, not an EXX behavior test.
    for (const std::string name : {"exx_fock_alpha", "exx_erfc_alpha"})
    {
        ModuleIO::Input_Item item = item_named(reader, name);
        item.reset_value(item, parameter);
    }
    ModuleIO::Input_Item alpha = item_named(reader, "dftu_alpha");
    EXPECT_EXIT(alpha.check_value(alpha, parameter), ::testing::ExitedWithCode(1), "");
    alpha.str_values = {"0"};
    alpha.read_value(alpha, parameter);
    alpha.check_value(alpha, parameter);
    read_value(reader, parameter, "cal_force", "1");
    EXPECT_EXIT(alpha.check_value(alpha, parameter), ::testing::ExitedWithCode(1), "");
    // An explicit FLL request does not inherit the AMF/mixed force restriction.
    read_value(reader, parameter, "dftu_dc", "fll");
    alpha.str_values.clear();
    alpha.check_value(alpha, parameter);
}

TEST(ReadInputDftu, AlphaWriterPreservesDoubleAfterCopyAndRepeatedUse)
{
    ModuleIO::ReadInput reader(0);
    Parameter parameter;
    ModuleIO::Input_Item registered = item_named(reader, "dftu_alpha");
    ModuleIO::Input_Item copied(registered);
    const double below_one = std::nextafter(1.0, 0.0);
    const double values[] = {0.0, 1e-8, 0.12345678901234566, 0.5, 0.99999999, below_one, 1.0};
    for (const double value : values)
    {
        SCOPED_TRACE(value);
        for (int repeat = 0; repeat < 2; ++repeat)
        {
            std::ostringstream input_text;
            input_text << std::setprecision(std::numeric_limits<double>::max_digits10) << value;
            copied.str_values = {input_text.str()};
            copied.read_value(copied, parameter);
            ASSERT_EQ(parameter.inp.dftu_alpha, value);
            copied.final_value.str("");
            copied.final_value.clear();
            copied.final_value.precision(6);
            copied.get_final_value(copied, parameter);
            const std::string emitted = copied.final_value.str();
            const double restored = std::stod(emitted);
            EXPECT_EQ(restored, value);
            if (value > 0.0 && value < 1.0)
            {
                EXPECT_GT(restored, 0.0);
                EXPECT_LT(restored, 1.0);
            }
        }
    }
}

TEST(ReadInputDftu, URampingRestrictions)
{
    ModuleIO::ReadInput readinput(0);
    const ModuleIO::Input_Item ramp = item_named(readinput, "uramping");
    using ReadInputTest::check_item;
    Parameter param;
    Input_para& inp = TestParameters::input(param);
    inp.basis_type = "lcao";
    inp.dft_plus_u = 1;
    inp.scf_thr = 1e-8;
    inp.mixing_restart = 0.01;
    inp.mixing_dmr = false;
    inp.uramping_eV = 0.002;
    TestParameters::sys(param).uramping = 0.002;
    check_item(ramp, param);
    inp.mixing_restart = inp.scf_thr;
    EXPECT_EXIT(check_item(ramp, param), testing::ExitedWithCode(1), "");
    inp.mixing_restart = 0.01;
    inp.yukawa_potential = true;
    EXPECT_EXIT(check_item(ramp, param), testing::ExitedWithCode(1), "");
    inp.yukawa_potential = false;
    inp.dft_plus_u = 2;
    EXPECT_EXIT(check_item(ramp, param), testing::ExitedWithCode(1), "");
}

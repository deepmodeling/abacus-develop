// Test INPUT formula evaluation, automatic defaults, explicit overrides and help metadata.
#include "source_io/module_parameter/read_input.h"
#include "source_io/input_help.h"

#include <gtest/gtest.h>
#include <cstdio>
#include <fstream>
#include <sstream>

namespace ModuleIO
{
TEST(InputDefaultExpr, ArithmeticAndReferences)
{
    InputContext context;
    context.process_count = 8;
    const InputValues requests;
    const InputValues values = {{"x", InputValue(4.0)}, {"y", InputValue(2)}};
    const InputDefault rule = InputDefault::formula(InputStage::Numerical, "process_count + (x - y) * -3 / 2");
    const std::vector<std::string> names = {"x", "y"};
    EXPECT_EQ(rule.dependencies(), names);
    EXPECT_DOUBLE_EQ(rule.evaluate(values, context, requests).numbers.at(0), 5);
    const InputDefault zero = InputDefault::formula(InputStage::Numerical, "1 / (x - 4)");
    EXPECT_THROW(zero.evaluate(values, context, requests), std::invalid_argument);
    const InputDefault overflow = InputDefault::formula(InputStage::Numerical, "1e308 * 2");
    EXPECT_THROW(overflow.evaluate(values, context, requests), std::invalid_argument);
}

TEST(InputDefaultExpr, RejectInvalidRegistrations)
{
    for (const char* text : {"", "1 +", "x y", "(x", "x)", "x = 2", "sqrt(x)", "1e+"})
    {
        EXPECT_THROW(InputDefault::formula(InputStage::Numerical, text), std::invalid_argument) << text;
    }
    const InputDefault rule = InputDefault::formula(InputStage::Numerical, "4 * calculation");
    const std::map<std::string, AvailabilityValueKind> types = {{"calculation", AvailabilityValueKind::String}};
    EXPECT_THROW(rule.kind(types), std::invalid_argument);
}

class FormulaReadTest : public testing::Test
{
  protected:
    const std::string filename = testing::TempDir() + "abacus_formula_INPUT";
    ReadInput reader{0};
    Parameter param;

    void TearDown() override { std::remove(filename.c_str()); }

    void read(const std::string& fields)
    {
        std::ofstream file(filename);
        file << "INPUT_PARAMETERS\nntype 1\n" << fields;
        file.close();
        ASSERT_TRUE(file.good());
        reader.check_ntype_flag = false;
        reader.read_parameters(param, filename);
    }
};

TEST_F(FormulaReadTest, Inherit)
{
    read("ecutwfc 1\nmd_tfirst 325\nmixing_ndim 12\nscf_nmax 42\n");
    EXPECT_DOUBLE_EQ(param.inp.ecutrho, 4);
    EXPECT_FALSE(param.globalv.double_grid);
    EXPECT_DOUBLE_EQ(param.mdp.md_tlast, 325);
    EXPECT_EQ(param.inp.scf_os_ndim, 12);
    EXPECT_EQ(param.inp.out_freq_elec, 42);
    EXPECT_EQ(reader.resolutions().at("ecutrho").explanation, "4 * ecutwfc");
}

TEST_F(FormulaReadTest, AutomaticRequests)
{
    read("ecutrho 320\nmd_tfirst 300\nmd_tlast -2\nscf_os_ndim 0\nout_freq_elec -1\n");
    EXPECT_DOUBLE_EQ(param.inp.ecutwfc, 80);
    EXPECT_DOUBLE_EQ(param.mdp.md_tlast, 300);
    EXPECT_EQ(param.inp.scf_os_ndim, 8);
    EXPECT_EQ(param.inp.out_freq_elec, 100);
    for (const char* name : {"md_tlast", "scf_os_ndim", "out_freq_elec"})
    {
        EXPECT_EQ(reader.resolutions().at(name).origin, InputOrigin::Automatic);
    }
}

TEST_F(FormulaReadTest, ExplicitOverrides)
{
    read("ecutrho 5\necutwfc 1\nmd_tfirst 300\nmd_tlast 0\nscf_os_ndim 2\nout_freq_elec 3\n");
    EXPECT_DOUBLE_EQ(param.inp.ecutrho, 5);
    EXPECT_TRUE(param.globalv.double_grid);
    EXPECT_DOUBLE_EQ(param.mdp.md_tlast, 0);
    EXPECT_EQ(param.inp.scf_os_ndim, 2);
    EXPECT_EQ(param.inp.out_freq_elec, 3);
}

TEST_F(FormulaReadTest, BasisDefault)
{
    read("basis_type lcao\necutrho 320\n");
    EXPECT_DOUBLE_EQ(param.inp.ecutwfc, 80);
    reader.clear();
    read("basis_type lcao\n");
    EXPECT_DOUBLE_EQ(param.inp.ecutwfc, 100);
    EXPECT_DOUBLE_EQ(param.inp.ecutrho, 400);
}

TEST(InputDefaultExpr, Metadata)
{
    std::ostringstream help;
    ASSERT_TRUE(ParameterHelp::show_parameter_help("md_plast", help));
    EXPECT_NE(help.str().find("Default:   md_pfirst\n"), std::string::npos);
    EXPECT_EQ(ParameterHelp::get_metadata("ecutwfc").default_value,
              "ecutrho / 4 (if ecutrho is set), otherwise 100 for LCAO or 50 for PW");
    EXPECT_EQ(ParameterHelp::get_metadata("ecutrho").default_value, "4 * ecutwfc");
    EXPECT_EQ(ParameterHelp::get_metadata("md_tlast").default_value, "md_tfirst");
}
} // namespace ModuleIO

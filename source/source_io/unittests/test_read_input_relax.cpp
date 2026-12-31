#include "source_io/input_help.h"
#include "source_io/module_parameter/read_input.h"

#include "gtest/gtest.h"

#include <cstdio>
#include <fstream>
#include <string>

namespace
{
class ReadInputRelaxTest : public testing::Test
{
  protected:
    const std::string filename = testing::TempDir() + "abacus_relax_bfgs_INPUT";

    void TearDown() override { std::remove(filename.c_str()); }

    void write_input(const std::string &calculation, const std::string &radii)
    {
        std::ofstream input(filename);
        input << "INPUT_PARAMETERS\nbasis_type pw\nntype 1\necutwfc 20\ncalculation " << calculation
              << "\nrelax_method bfgs\n"
              << radii;
        input.close();
        ASSERT_TRUE(input.good());
    }

    void read_input(Parameter &param)
    {
        ModuleIO::ReadInput reader(0);
        reader.check_ntype_flag = false;
        reader.read_parameters(param, filename);
    }

    void expect_rejected(const std::string &calculation, const std::string &radii, const std::string &requirement)
    {
        write_input(calculation, radii);
        Parameter param;
        testing::internal::CaptureStdout();
        EXPECT_EXIT(read_input(param), testing::ExitedWithCode(1), "");
        const std::string diagnostic = testing::internal::GetCapturedStdout();
        EXPECT_NE(diagnostic.find(requirement), std::string::npos) << diagnostic;
    }
};

TEST_F(ReadInputRelaxTest, InverseBfgsRadiusBounds)
{
    for (const std::string calculation : {"relax", "cell-relax"})
    {
        SCOPED_TRACE(calculation);
        // The initial radius may exceed the maximum. Zero disables the reset threshold.
        write_input(calculation, "relax_bfgs_rmin 0\n");
        Parameter param;
        read_input(param);
        EXPECT_DOUBLE_EQ(param.inp.relax_bfgs_init, 0.5);
        EXPECT_DOUBLE_EQ(param.inp.relax_bfgs_rmax, 0.2);
        EXPECT_DOUBLE_EQ(param.inp.relax_bfgs_rmin, 0.0);

        expect_rejected(calculation, "relax_bfgs_init 0\n", "Requires relax_bfgs_init>0");
        expect_rejected(calculation, "relax_bfgs_rmax -1\n", "Requires relax_bfgs_rmax>0");
        expect_rejected(calculation, "relax_bfgs_rmin -1\n", "Requires relax_bfgs_rmin>=0");
    }
}

TEST_F(ReadInputRelaxTest, InverseBfgsRadiusHelpMatchesDefaults)
{
    write_input("relax", "");
    Parameter param;
    read_input(param);
    const ModuleIO::ParameterMetadata rmax = ModuleIO::ParameterHelp::get_metadata("relax_bfgs_rmax");
    const ModuleIO::ParameterMetadata rmin = ModuleIO::ParameterHelp::get_metadata("relax_bfgs_rmin");
    const ModuleIO::ParameterMetadata init = ModuleIO::ParameterHelp::get_metadata("relax_bfgs_init");
    const double max_radius = std::stod(rmax.default_value);
    const double reset_threshold = std::stod(rmin.default_value);
    const double initial_radius = std::stod(init.default_value);
    EXPECT_DOUBLE_EQ(max_radius, param.inp.relax_bfgs_rmax);
    EXPECT_DOUBLE_EQ(reset_threshold, param.inp.relax_bfgs_rmin);
    EXPECT_DOUBLE_EQ(initial_radius, param.inp.relax_bfgs_init);
    EXPECT_EQ(rmin.availability, "relax_method==bfgs");
}
} // namespace

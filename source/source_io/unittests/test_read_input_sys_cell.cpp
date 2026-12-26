#include "source_io/module_parameter/read_input.h"

#include <gtest/gtest.h>

#include <cstdio>
#include <fstream>
#include <string>
#include <unistd.h>
#include <vector>

namespace
{
class IsolatedInputTest : public testing::Test
{
  protected:
    std::string filename;

    void SetUp() override
    {
        const std::string pattern = testing::TempDir() + "isolated-XXXXXX";
        std::vector<char> path(pattern.begin(), pattern.end());
        path.push_back('\0');
        const int file = mkstemp(path.data());
        ASSERT_GE(file, 0);
        close(file);
        filename = path.data();
    }

    void TearDown() override { std::remove(filename.c_str()); }

    void check(const std::string& method, int axis, int stress)
    {
        std::ofstream file(filename);
        file << "INPUT_PARAMETERS\nbasis_type pw\nntype 1\necutwfc 25\n"
             << "assume_isolated " << method << "\ncal_stress " << stress << '\n';
        if (method == "mt_2d")
        {
            file << "pcc_2d_axis " << axis << '\n';
        }
        file.close();
        ModuleIO::ReadInput reader(0);
        reader.check_ntype_flag = false;
        Parameter parameters;
        reader.read_parameters(parameters, filename);
        EXPECT_EQ(parameters.inp.assume_isolated, method);
        EXPECT_EQ(parameters.inp.pcc_2d_axis, axis);
    }
};

TEST_F(IsolatedInputTest, MtDimensionsAndStress)
{
    check("mt_0d", 2, 0);
    for (int axis = 0; axis < 3; ++axis)
    {
        check("mt_2d", axis, 1);
    }
    EXPECT_EXIT(check("mt_0d", 2, 1), testing::ExitedWithCode(1), "");
    EXPECT_EXIT(check("mt_2d", 3, 1), testing::ExitedWithCode(1), "");
}
} // namespace

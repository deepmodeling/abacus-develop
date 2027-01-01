#include "source_io/module_parameter/read_input.h"

#include <gtest/gtest.h>

#include <cstdio>
#include <fstream>
#include <sstream>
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

    void check(const std::string& method, int axis, int stress, const std::string& options)
    {
        std::ofstream file(filename);
        file << "INPUT_PARAMETERS\nbasis_type pw\nntype 1\necutwfc 25\n"
             << "assume_isolated " << method << "\ncal_stress " << stress << '\n';
        file << options;
        file.close();
        ModuleIO::ReadInput reader(0);
        reader.check_ntype_flag = false;
        Parameter parameters;
        reader.read_parameters(parameters, filename);
        EXPECT_EQ(parameters.inp.assume_isolated, method);
        EXPECT_EQ(parameters.inp.isolated_2d_axis, axis);
        reader.write_parameters(parameters, filename);
        std::ifstream output(filename);
        ASSERT_TRUE(output);
        bool found = false;
        std::string line;
        while (std::getline(output, line))
        {
            std::istringstream fields(line);
            std::string key;
            fields >> key;
            EXPECT_NE(key, "pcc_2d_axis");
            if (key == "isolated_2d_axis")
            {
                int written = -1;
                ASSERT_TRUE(fields >> written);
                EXPECT_EQ(written, axis);
                found = true;
            }
        }
        EXPECT_TRUE(found);
    }
};

TEST_F(IsolatedInputTest, MtDimensionsAndStress)
{
    check("mt_0d", 2, 0, "");
    check("mt_2d", 2, 1, "");
    EXPECT_EXIT(check("mt_0d", 2, 1, ""), testing::ExitedWithCode(1), "");
    EXPECT_EXIT(check("mt_2d", 3, 1, "pcc_2d_axis 3\n"), testing::ExitedWithCode(1), "");
    EXPECT_EXIT(check("mt_2d", 0, 1, "isolated_2d_axis -1\n"), testing::ExitedWithCode(1), "");
    EXPECT_EXIT(check("pcc_2d", 0, 0, "isolated_2d_axis 0\npcc_2d_axis 3\n"), testing::ExitedWithCode(1), "");
}

TEST_F(IsolatedInputTest, SlabAxisAliases)
{
    for (int axis = 0; axis < 3; ++axis)
    {
        const std::string canonical = "isolated_2d_axis " + std::to_string(axis) + "\n";
        const std::string legacy = "pcc_2d_axis " + std::to_string(axis) + "\n";
        const std::string both = canonical + legacy;
        check("mt_2d", axis, 1, canonical);
        check("mt_2d", axis, 1, legacy);
        check("pcc_2d", axis, 0, both);
    }
    check("pcc_2d", 0, 0, "pcc_2d_axis 0\n");
    testing::internal::CaptureStderr();
    check("mt_2d", 1, 0, "isolated_2d_axis 1\npcc_2d_axis 0\n");
    check("mt_2d", 1, 0, "pcc_2d_axis 0\nisolated_2d_axis 1\n");
    const std::string warnings = testing::internal::GetCapturedStderr();
    const std::string diagnostic = "isolated_2d_axis overrides pcc_2d_axis";
    EXPECT_NE(warnings.find(diagnostic), std::string::npos);
    EXPECT_NE(warnings.find(diagnostic), warnings.rfind(diagnostic));
}
} // namespace

#include "../global_variable.h"
#include "../tool_quit.h"
#include "gmock/gmock.h"
#include "gtest/gtest.h"
#include <fstream>
#include <string>
#ifdef __MPI
#include "mpi.h"
#endif

/************************************************
 *  unit test of functions in tool_quit.h
 *  (migrated from the legacy test/ directory; the
 *  hook tests extend the original coverage)
 ***********************************************/

/**
 * - Tested Function
 *   - ModuleBase::WARNING
 *     - print out warning info. in warning.log
 *
 *   - ModuleBase::QUIT
 *     - close log files and exit
 *
 *   - ModuleBase::WARNING_QUIT
 *     - combine the above 2 functions, print the
 *       exit code in the banner and invoke the
 *       registered top-level quit hook
 */

class ToolQuitTest : public testing::Test
{
  protected:
    std::ifstream ifs;
    // for capturing output on screen
    std::string output;
    void SetUp()
    {
        GlobalV::ofs_warning.open("warning.log");
        GlobalV::ofs_running.open("running.log");
        ModuleBase::set_quit_out_dir("OUT/");
    }
    void TearDown()
    {
        remove("warning.log");
        remove("running.log");
    }
};

TEST_F(ToolQuitTest, warning)
{
    ModuleBase::WARNING("INPUT", "bad input parameter");
    GlobalV::ofs_warning.close();
    ifs.open("warning.log");
    getline(ifs, output);
    // test output in warning.log file
    EXPECT_THAT(output, testing::HasSubstr("warning"));
    ifs.close();
}

TEST_F(ToolQuitTest, quit)
{
    testing::internal::CaptureStdout();
    EXPECT_EXIT(ModuleBase::QUIT(), ::testing::ExitedWithCode(0), "");
    output = testing::internal::GetCapturedStdout();
    // test output on screen
    EXPECT_THAT(output, testing::HasSubstr("TIME STATISTICS"));
}

TEST_F(ToolQuitTest, quit_with_ret)
{
    testing::internal::CaptureStdout();
    EXPECT_EXIT(ModuleBase::QUIT(1), ::testing::ExitedWithCode(1), "");
    output = testing::internal::GetCapturedStdout();
    // test output on screen
    EXPECT_THAT(output, testing::HasSubstr("TIME STATISTICS"));
}

// use EXPECT_EXIT to test exit codes
TEST_F(ToolQuitTest, warningquit)
{
    testing::internal::CaptureStdout();
    EXPECT_EXIT(ModuleBase::WARNING_QUIT("INPUT", "bad input parameter"), ::testing::ExitedWithCode(1), "");
    output = testing::internal::GetCapturedStdout();
    // test output on screening
    EXPECT_THAT(output, testing::HasSubstr("TIME STATISTICS"));
    EXPECT_THAT(output, testing::HasSubstr("EXIT CODE : 1"));
    GlobalV::ofs_warning.close();
    GlobalV::ofs_running.close();
    ifs.open("warning.log");
    getline(ifs, output);
    // test output in warning.log file
    EXPECT_THAT(output, testing::HasSubstr("warning"));
    ifs.close();
    ifs.open("running.log");
    getline(ifs, output);
    // test output in running.log file
    EXPECT_THAT(output, testing::HasSubstr("-------"));
    ifs.close();
}

// use EXPECT_EXIT to test exit codes
TEST_F(ToolQuitTest, warningquit_with_ret)
{
    testing::internal::CaptureStdout();
    EXPECT_EXIT(ModuleBase::WARNING_QUIT("INPUT", "bad input parameter", 3), ::testing::ExitedWithCode(3), "");
    output = testing::internal::GetCapturedStdout();
    // test output on screening
    EXPECT_THAT(output, testing::HasSubstr("TIME STATISTICS"));
    EXPECT_THAT(output, testing::HasSubstr("EXIT CODE : 3"));
    GlobalV::ofs_warning.close();
    GlobalV::ofs_running.close();
    ifs.open("warning.log");
    getline(ifs, output);
    // test output in warning.log file
    EXPECT_THAT(output, testing::HasSubstr("warning"));
    ifs.close();
    ifs.open("running.log");
    getline(ifs, output);
    // test output in running.log file
    EXPECT_THAT(output, testing::HasSubstr("-------"));
    ifs.close();
}

// The registered top-level hook observes the scope, message and exit code
// of the terminating WARNING_QUIT call; the hook writes them to a file so
// the parent of the death-test fork can verify the invocation.
TEST_F(ToolQuitTest, quit_hook_invoked)
{
    const std::string hook_file = testing::TempDir() + "quit_hook_invoked.log";
    remove(hook_file.c_str());
    std::string path = hook_file;
    ModuleBase::register_quit_hook(
        [&path](const std::string &file, const std::string &description, int ret)
        {
            std::ofstream out(path, std::ios::app);
            out << file << "|" << description << "|" << ret << std::endl;
        });

    EXPECT_EXIT(ModuleBase::WARNING_QUIT("HOOK_SCOPE", "hook fired", 4), ::testing::ExitedWithCode(4), "");

    ifs.open(hook_file);
    getline(ifs, output);
    EXPECT_THAT(output, testing::HasSubstr("HOOK_SCOPE"));
    EXPECT_THAT(output, testing::HasSubstr("hook fired"));
    EXPECT_THAT(output, testing::HasSubstr("|4"));
    ifs.close();
    remove(hook_file.c_str());
    ModuleBase::clear_quit_hook();
}

// A cleared hook is not invoked by later quits.
TEST_F(ToolQuitTest, quit_hook_cleared)
{
    const std::string hook_file = testing::TempDir() + "quit_hook_cleared.log";
    remove(hook_file.c_str());
    std::string path = hook_file;
    ModuleBase::register_quit_hook(
        [&path](const std::string &, const std::string &, int)
        {
            std::ofstream out(path, std::ios::app);
            out << "should not happen" << std::endl;
        });
    ModuleBase::clear_quit_hook();

    EXPECT_EXIT(ModuleBase::WARNING_QUIT("HOOK_SCOPE", "no hook", 5), ::testing::ExitedWithCode(5), "");

    ifs.open(hook_file);
    getline(ifs, output);
    // the file exists but stays empty: the hook never ran
    EXPECT_TRUE(output.empty());
    ifs.close();
    remove(hook_file.c_str());
}
// use __MPI to activate parallel environment
#ifdef __MPI
int main(int argc, char **argv)
{

    MPI_Init(&argc, &argv);

    testing::InitGoogleTest(&argc, argv);
    int result = RUN_ALL_TESTS();

    MPI_Finalize();

    return result;
}
#endif

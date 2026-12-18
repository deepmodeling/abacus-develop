#include "source_base/fs_compat.h"
#include "source_base/tool_quit.h"
#include "source_pw/module_dfpt/dfpt_run_session.h"
#include "gtest/gtest.h"
#include <cstdio>
#include <cstdlib>
#include <dirent.h>
#include <fstream>
#include <iostream>
#include <limits.h>
#include <sstream>
#include <sys/stat.h>
#include <unistd.h>

namespace
{
void write_text(const std::string &path, const std::string &text)
{
    std::ofstream out(path);
    out << text;
    out.close();
    ASSERT_FALSE(out.fail());
}

std::string read_text(const std::string &path)
{
    std::ifstream in(path);
    std::ostringstream text;
    text << in.rdbuf();
    return text.str();
}

void remove_scratch(const std::string &path)
{
    struct stat info;
    if (lstat(path.c_str(), &info) != 0)
    {
        return;
    }
    if (S_ISDIR(info.st_mode))
    {
        DIR *directory = opendir(path.c_str());
        if (directory == nullptr)
        {
            return;
        }
        for (dirent *entry = readdir(directory); entry != nullptr; entry = readdir(directory))
        {
            const std::string name = entry->d_name;
            if (name != "." && name != "..")
            {
                remove_scratch(path + "/" + name);
            }
        }
        closedir(directory);
    }
    std::remove(path.c_str());
}

class DFPTSessionTest : public ::testing::Test
{
  protected:
    std::string root;
    std::ostringstream log;
    std::string error;
    const std::string dyn = "Dynamical matrix file\nABACUS DFPT output\nowned test payload\n";
    void SetUp() override
    {
        const std::string pattern = ::testing::TempDir() + "/dfpt-session-XXXXXX";
        std::vector<char> name(pattern.begin(), pattern.end());
        name.push_back('\0');
        char *created = mkdtemp(name.data());
        ASSERT_NE(created, nullptr);
        root = created;
        char resolved[PATH_MAX];
        ASSERT_NE(realpath(root.c_str(), resolved), nullptr);
        root = resolved;
        // This target performs no OpenMP/FFT work. Fork preserves the same
        // scratch path so the parent can audit the failed child's outputs.
        ::testing::FLAGS_gtest_death_test_style = "fast";
    }
    void TearDown() override { remove_scratch(root); }
    std::string status() const { return read_text(root + "/dfpt.status"); }
};
} // namespace

TEST_F(DFPTSessionTest, ArchivesOnlyOwnedProductsBeforeComputation)
{
    write_text(root + "/dyn.q0", dyn);
    write_text(root + "/keep.txt", "user file");
    write_text(root + "/dyn.qnotes", "not a numbered product");
    ModuleDFPT::DFPT_RunSession session;
    ASSERT_TRUE(session.begin(root, 0, &log, error)) << error;
    EXPECT_NE(status().find("state Running"), std::string::npos);
    EXPECT_EQ(access((root + "/dyn.q0").c_str(), F_OK), -1);
    EXPECT_EQ(read_text(root + "/" + session.run_id() + "/previous/dyn.q0"), dyn);
    EXPECT_EQ(read_text(root + "/keep.txt"), "user file");
    EXPECT_EQ(read_text(root + "/dyn.qnotes"), "not a numbered product");
}

TEST_F(DFPTSessionTest, CompleteFollowsAllProductPublication)
{
    ModuleDFPT::DFPT_RunSession session;
    testing::internal::CaptureStdout();
    const bool started = session.begin(root, 0, &log, error);
    const std::string trace = testing::internal::GetCapturedStdout();
    ASSERT_TRUE(started) << error;
    const std::string id = session.run_id();
    ASSERT_FALSE(id.empty());
    const std::string start = "DFPT run_id=" + id + " state=Running";
    EXPECT_NE(trace.find(start), std::string::npos);
    write_text(session.staging_directory() + "/dyn.q0", dyn);
    write_text(session.staging_directory() + "/dyn.q1", dyn);
    ASSERT_TRUE(session.verify(error)) << error;
    EXPECT_NE(status().find("state Verified"), std::string::npos);
    std::ostringstream messages;
    std::streambuf *previous = std::cout.rdbuf(messages.rdbuf());
    const bool published = session.commit(2, true, error);
    std::cout.rdbuf(previous);
    ASSERT_TRUE(published) << error;
    EXPECT_NE(messages.str().find("DFPT_Write_Dyn: wrote " + root + "/dyn.q0"), std::string::npos);
    EXPECT_NE(messages.str().find("DFPT_Write_Dyn: wrote " + root + "/dyn.q1"), std::string::npos);
    const std::string manifest =
        "ABACUS DFPT session 1\nrun_id " + id + "\nstate Complete\nproduct_count 2\nproduct dyn.q0\nproduct dyn.q1\n";
    EXPECT_EQ(status(), manifest);
    EXPECT_EQ(read_text(root + "/dyn.q0"), dyn);
    EXPECT_EQ(read_text(root + "/dyn.q1"), dyn);
}

TEST_F(DFPTSessionTest, SuccessThenFailureCannotInheritComplete)
{
    ModuleDFPT::DFPT_RunSession first;
    ASSERT_TRUE(first.begin(root, 0, &log, error)) << error;
    write_text(first.staging_directory() + "/dyn.q0", dyn);
    ASSERT_TRUE(first.verify(error)) << error;
    ASSERT_TRUE(first.commit(1, true, error)) << error;
    ModuleDFPT::DFPT_RunSession second;
    ASSERT_TRUE(second.begin(root, 0, &log, error)) << error;
    EXPECT_NE(first.run_id(), second.run_id());
    second.mark_failed();
    const std::string diagnostic = root + "/" + second.run_id() + "/failure.txt";
    EXPECT_EQ(access(diagnostic.c_str(), F_OK), -1);
    EXPECT_NE(status().find("state Failed"), std::string::npos);
    EXPECT_EQ(status().find("state Complete"), std::string::npos);
    EXPECT_EQ(access((root + "/dyn.q0").c_str(), F_OK), -1);
    EXPECT_EQ(read_text(root + "/" + second.run_id() + "/previous/dyn.q0"), dyn);
}

TEST_F(DFPTSessionTest, UnknownProductIsPreservedAndRejected)
{
    write_text(root + "/dyn.q0", "user data");
    ModuleDFPT::DFPT_RunSession session;
    ASSERT_FALSE(session.begin(root, 0, &log, error));
    EXPECT_NE(error.find("ownership"), std::string::npos);
    session.mark_failed();
    EXPECT_EQ(read_text(root + "/dyn.q0"), "user data");
    EXPECT_NE(status().find("state Failed"), std::string::npos);
}

TEST_F(DFPTSessionTest, SymlinkProductIsNotFollowed)
{
    write_text(root + "/keep.txt", dyn);
    ASSERT_EQ(symlink("keep.txt", (root + "/dyn.q0").c_str()), 0);
    ModuleDFPT::DFPT_RunSession session;
    ASSERT_FALSE(session.begin(root, 0, &log, error));
    EXPECT_NE(error.find("ownership"), std::string::npos);
    session.mark_failed();
    EXPECT_EQ(read_text(root + "/keep.txt"), dyn);
    struct stat info;
    ASSERT_EQ(lstat((root + "/dyn.q0").c_str(), &info), 0);
    EXPECT_TRUE(S_ISLNK(info.st_mode));
}

TEST_F(DFPTSessionTest, MissingSecondProductPreventsCompleteAfterPartialPublication)
{
    ModuleDFPT::DFPT_RunSession session;
    ASSERT_TRUE(session.begin(root, 0, &log, error)) << error;
    write_text(session.staging_directory() + "/dyn.q0", dyn);
    ASSERT_TRUE(session.verify(error)) << error;
    ASSERT_FALSE(session.commit(2, true, error));
    EXPECT_NE(error.find("Missing or invalid staged"), std::string::npos);
    session.mark_failed();
    EXPECT_EQ(read_text(root + "/dyn.q0"), dyn);
    EXPECT_NE(status().find("state Failed"), std::string::npos);
    EXPECT_EQ(status().find("state Complete"), std::string::npos);
}

TEST_F(DFPTSessionTest, CannotPublishBeforeVerification)
{
    ModuleDFPT::DFPT_RunSession session;
    ASSERT_TRUE(session.begin(root, 0, &log, error)) << error;
    write_text(session.staging_directory() + "/dyn.q0", dyn);
    ASSERT_FALSE(session.commit(1, true, error));
    EXPECT_NE(error.find("requires verified"), std::string::npos);
    session.mark_failed();
    EXPECT_EQ(access((root + "/dyn.q0").c_str(), F_OK), -1);
    EXPECT_NE(status().find("state Failed"), std::string::npos);
}

TEST_F(DFPTSessionTest, PublicationDoesNotOverwriteANewForeignFile)
{
    ModuleDFPT::DFPT_RunSession session;
    ASSERT_TRUE(session.begin(root, 0, &log, error)) << error;
    write_text(session.staging_directory() + "/dyn.q0", dyn);
    write_text(root + "/dyn.q0", "new user file");
    ASSERT_TRUE(session.verify(error)) << error;
    ASSERT_FALSE(session.commit(1, true, error));
    EXPECT_NE(error.find("without overwriting"), std::string::npos);
    session.mark_failed();
    EXPECT_EQ(read_text(root + "/dyn.q0"), "new user file");
    EXPECT_EQ(status().find("state Complete"), std::string::npos);
}

TEST_F(DFPTSessionTest, InterruptedGenerationCannotBeReusedAsComplete)
{
    ModuleDFPT::DFPT_RunSession first;
    ASSERT_TRUE(first.begin(root, 0, &log, error)) << error;
    const std::string previous = status();
    ModuleDFPT::DFPT_RunSession second;
    ASSERT_FALSE(second.begin(root, 0, &log, error));
    EXPECT_NE(error.find("incomplete or active"), std::string::npos);
    second.mark_failed();
    EXPECT_EQ(status(), previous);
    EXPECT_NE(status().find("state Running"), std::string::npos);
    EXPECT_EQ(status().find("state Complete"), std::string::npos);
}

TEST_F(DFPTSessionTest, ExternalQuitLeavesAnIncompleteRun)
{
    ModuleDFPT::DFPT_RunSession session;
    ASSERT_TRUE(session.begin(root, 0, &log, error)) << error;
    ASSERT_TRUE(session.verify(error)) << error;
    EXPECT_EXIT(
        {
            std::cout.rdbuf(std::cerr.rdbuf());
            ModuleBase::WARNING_QUIT("other module", "external failure");
        },
        ::testing::ExitedWithCode(1), "external failure");
    EXPECT_NE(status().find("state Verified"), std::string::npos);
    EXPECT_EQ(status().find("state Complete"), std::string::npos);
}

TEST_F(DFPTSessionTest, UnwritableManifestCannotReportCompletion)
{
    ModuleDFPT::DFPT_RunSession session;
    ASSERT_TRUE(session.begin(root, 0, &log, error)) << error;
    ASSERT_TRUE(session.verify(error)) << error;
    const std::string directory = root + "/" + session.run_id();
    const std::string blocker = directory + "/state.next";
    ASSERT_EQ(ModuleBase::make_directory(blocker), 0);
    ASSERT_FALSE(session.commit(1, false, error));
    EXPECT_NE(error.find("Cannot commit"), std::string::npos);
    session.mark_failed();
    const std::string diagnostic = directory + "/failure.txt";
    EXPECT_EQ(access(diagnostic.c_str(), F_OK), -1);
    EXPECT_NE(status().find("state Verified"), std::string::npos);
    EXPECT_EQ(status().find("state Complete"), std::string::npos);
    ASSERT_EQ(rmdir(blocker.c_str()), 0);
    EXPECT_FALSE(session.commit(1, false, error));
}

TEST_F(DFPTSessionTest, NoDynOutputIsCompleteAndCannotBeInvalidated)
{
    ModuleDFPT::DFPT_RunSession session;
    ASSERT_TRUE(session.begin(root, 0, &log, error)) << error;
    ASSERT_TRUE(session.verify(error)) << error;
    ASSERT_TRUE(session.commit(1, false, error)) << error;
    const std::string published = status();
    EXPECT_NE(published.find("state Complete"), std::string::npos);
    EXPECT_NE(published.find("product_count 0"), std::string::npos);
    session.mark_failed();
    EXPECT_EQ(status(), published);
}

TEST_F(DFPTSessionTest, PriorForeignStatusSurvivesAnEarlyFailure)
{
    write_text(root + "/dfpt.status", "unrelated contents");
    ModuleDFPT::DFPT_RunSession session;
    ASSERT_FALSE(session.begin(root, 0, &log, error));
    EXPECT_NE(error.find("ownership"), std::string::npos);
    session.mark_failed();
    EXPECT_EQ(status(), "unrelated contents");
}

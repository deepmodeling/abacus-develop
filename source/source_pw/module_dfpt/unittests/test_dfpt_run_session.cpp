#include "dfpt_test_exit.h"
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
    session.begin(root, 0, &log);
    EXPECT_NE(status().find("state Running"), std::string::npos);
    EXPECT_EQ(access((root + "/dyn.q0").c_str(), F_OK), -1);
    EXPECT_EQ(read_text(root + "/" + session.run_id() + "/previous/dyn.q0"), dyn);
    EXPECT_EQ(read_text(root + "/keep.txt"), "user file");
    EXPECT_EQ(read_text(root + "/dyn.qnotes"), "not a numbered product");
}

TEST_F(DFPTSessionTest, CompleteFollowsAllProductPublication)
{
    ModuleDFPT::DFPT_RunSession session;
    session.begin(root, 0, &log);
    write_text(session.staging_directory() + "/dyn.q0", dyn);
    write_text(session.staging_directory() + "/dyn.q1", dyn);
    session.verify();
    EXPECT_NE(status().find("state Verified"), std::string::npos);
    std::ostringstream messages;
    std::streambuf *previous = std::cout.rdbuf(messages.rdbuf());
    session.commit(2, true);
    std::cout.rdbuf(previous);
    EXPECT_NE(messages.str().find("DFPT_Write_Dyn: wrote " + root + "/dyn.q0"), std::string::npos);
    EXPECT_NE(messages.str().find("DFPT_Write_Dyn: wrote " + root + "/dyn.q1"), std::string::npos);
    EXPECT_NE(status().find("state Complete"), std::string::npos);
    EXPECT_NE(status().find("product_count 2"), std::string::npos);
    EXPECT_EQ(read_text(root + "/dyn.q0"), dyn);
    EXPECT_EQ(read_text(root + "/dyn.q1"), dyn);
}

TEST_F(DFPTSessionTest, SuccessThenFailureCannotInheritComplete)
{
    ModuleDFPT::DFPT_RunSession first;
    first.begin(root, 0, &log);
    write_text(first.staging_directory() + "/dyn.q0", dyn);
    first.verify();
    first.commit(1, true);
    ModuleDFPT::DFPT_RunSession second;
    second.begin(root, 0, &log);
    EXPECT_NE(first.run_id(), second.run_id());
    // Guard sites call WARNING_QUIT directly; the hook registered by
    // begin() performs the failure bookkeeping.
    EXPECT_EXIT(
        {
            std::cout.rdbuf(std::cerr.rdbuf());
            ModuleBase::WARNING_QUIT("DFPT_RunSession", "test response failed");
        },
        ::testing::ExitedWithCode(1), "test response failed");
    EXPECT_NE(status().find("state Failed"), std::string::npos);
    EXPECT_EQ(status().find("state Complete"), std::string::npos);
    EXPECT_EQ(access((root + "/dyn.q0").c_str(), F_OK), -1);
    EXPECT_EQ(read_text(root + "/" + second.run_id() + "/previous/dyn.q0"), dyn);
}

TEST_F(DFPTSessionTest, UnknownProductIsPreservedAndRejected)
{
    write_text(root + "/dyn.q0", "user data");
    EXPECT_EXIT(
        {
            std::cout.rdbuf(std::cerr.rdbuf());
            ModuleDFPT::DFPT_RunSession session;
            session.begin(root, 0, &log);
        },
        ::testing::ExitedWithCode(1), "ownership");
    EXPECT_EQ(read_text(root + "/dyn.q0"), "user data");
    EXPECT_NE(status().find("state Failed"), std::string::npos);
}

TEST_F(DFPTSessionTest, SymlinkProductIsNotFollowed)
{
    write_text(root + "/keep.txt", dyn);
    ASSERT_EQ(symlink("keep.txt", (root + "/dyn.q0").c_str()), 0);
    EXPECT_EXIT(
        {
            std::cout.rdbuf(std::cerr.rdbuf());
            ModuleDFPT::DFPT_RunSession session;
            session.begin(root, 0, &log);
        },
        ::testing::ExitedWithCode(1), "ownership");
    EXPECT_EQ(read_text(root + "/keep.txt"), dyn);
    struct stat info;
    ASSERT_EQ(lstat((root + "/dyn.q0").c_str(), &info), 0);
    EXPECT_TRUE(S_ISLNK(info.st_mode));
}

TEST_F(DFPTSessionTest, MissingSecondProductPreventsCompleteAfterPartialPublication)
{
    ModuleDFPT::DFPT_RunSession session;
    session.begin(root, 0, &log);
    write_text(session.staging_directory() + "/dyn.q0", dyn);
    session.verify();
    EXPECT_EXIT(
        {
            std::cout.rdbuf(std::cerr.rdbuf());
            session.commit(2, true);
        },
        ModuleDFPT::exited_with_failure, "Missing or invalid staged");
    EXPECT_NE(status().find("state Failed"), std::string::npos);
    EXPECT_EQ(status().find("state Complete"), std::string::npos);
}

TEST_F(DFPTSessionTest, CannotPublishBeforeVerification)
{
    ModuleDFPT::DFPT_RunSession session;
    session.begin(root, 0, &log);
    write_text(session.staging_directory() + "/dyn.q0", dyn);
    EXPECT_EXIT(
        {
            std::cout.rdbuf(std::cerr.rdbuf());
            session.commit(1, true);
        },
        ::testing::ExitedWithCode(1), "requires verified");
    EXPECT_EQ(access((root + "/dyn.q0").c_str(), F_OK), -1);
    EXPECT_NE(status().find("state Failed"), std::string::npos);
}

TEST_F(DFPTSessionTest, PublicationDoesNotOverwriteANewForeignFile)
{
    ModuleDFPT::DFPT_RunSession session;
    session.begin(root, 0, &log);
    write_text(session.staging_directory() + "/dyn.q0", dyn);
    write_text(root + "/dyn.q0", "new user file");
    session.verify();
    EXPECT_EXIT(
        {
            std::cout.rdbuf(std::cerr.rdbuf());
            session.commit(1, true);
        },
        ModuleDFPT::exited_with_failure, "without overwriting");
    EXPECT_EQ(read_text(root + "/dyn.q0"), "new user file");
    EXPECT_EQ(status().find("state Complete"), std::string::npos);
}

TEST_F(DFPTSessionTest, InterruptedGenerationCannotBeReusedAsComplete)
{
    ModuleDFPT::DFPT_RunSession first;
    first.begin(root, 0, &log);
    EXPECT_EXIT(
        {
            std::cout.rdbuf(std::cerr.rdbuf());
            ModuleDFPT::DFPT_RunSession second;
            second.begin(root, 0, &log);
        },
        ::testing::ExitedWithCode(1), "incomplete or active");
    EXPECT_NE(status().find("state Running"), std::string::npos);
    EXPECT_EQ(status().find("state Complete"), std::string::npos);
}

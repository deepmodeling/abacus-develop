#include "deepks_test_runner.h"

#include <gtest/gtest.h>

#ifdef __MPI
#include <mpi.h>
#endif

#include <cerrno>
#include <complex>
#include <cstdlib>
#include <cstring>
#include <dirent.h>
#include <fcntl.h>
#include <fstream>
#include <limits.h>
#include <sstream>
#include <string>
#include <unistd.h>
#include <vector>

#ifndef DEEPKS_UT_CHECK_NAME
#error "DEEPKS_UT_CHECK_NAME must be defined by CMake."
#endif

#ifndef DEEPKS_UT_CASE_DIR
#error "DEEPKS_UT_CASE_DIR must be defined by CMake."
#endif

#ifndef DEEPKS_UT_RUNNER
#error "DEEPKS_UT_RUNNER must be defined by CMake."
#endif

#ifndef DEEPKS_UT_MODERN_ORBITAL_READER
#define DEEPKS_UT_MODERN_ORBITAL_READER 0
#endif

template <typename T>
void DEEPKS_UT_RUNNER(test_deepks<T> &test);

namespace
{
class DeePKSUnitTest : public testing::Test
{
  protected:
    void SetUp() override
    {
        const std::string fixture = std::string("support/") + DEEPKS_UT_CASE_DIR;
        char source[PATH_MAX];
        ASSERT_NE(realpath(fixture.c_str(), source), nullptr) << "Cannot locate " << fixture;
        original_directory_ = open(".", O_RDONLY);
        ASSERT_GE(original_directory_, 0);
        const std::string pattern = testing::TempDir() + "deepks_" + DEEPKS_UT_CHECK_NAME + "_XXXXXX";
        std::vector<char> path(pattern.begin(), pattern.end());
        path.push_back('\0');
        ASSERT_NE(mkdtemp(path.data()), nullptr) << std::strerror(errno);
        workdir_ = path.data();
        DIR *directory = opendir(source);
        ASSERT_NE(directory, nullptr) << "Cannot open " << source;
        struct dirent *entry = nullptr;
        while ((entry = readdir(directory)) != nullptr)
        {
            const std::string name = entry->d_name;
            if (name == "." || name == "..")
            {
                continue;
            }
            const std::string input = std::string(source) + "/" + name;
            const std::string target = workdir_ + "/" + name;
            const int result = symlink(input.c_str(), target.c_str());
            if (result != 0)
            {
                closedir(directory);
                FAIL() << "Cannot link " << input << ": " << std::strerror(errno);
            }
        }
        closedir(directory);
        ASSERT_EQ(chdir(workdir_.c_str()), 0) << std::strerror(errno);
    }

    void TearDown() override
    {
        if (original_directory_ >= 0)
        {
            EXPECT_EQ(fchdir(original_directory_), 0);
            close(original_directory_);
        }
        if (workdir_.empty())
        {
            return;
        }
        DIR *directory = opendir(workdir_.c_str());
        ASSERT_NE(directory, nullptr);
        struct dirent *entry = nullptr;
        while ((entry = readdir(directory)) != nullptr)
        {
            const std::string name = entry->d_name;
            if (name != "." && name != "..")
            {
                const std::string path = workdir_ + "/" + name;
                EXPECT_EQ(std::remove(path.c_str()), 0) << path;
            }
        }
        closedir(directory);
        EXPECT_EQ(rmdir(workdir_.c_str()), 0);
    }

  private:
    int original_directory_ = -1;
    std::string workdir_;
};

template <typename T>
void run_typed_check()
{
    test_deepks<T> test;
    test.preparation(DEEPKS_UT_MODERN_ORBITAL_READER != 0);
    if (testing::Test::HasFatalFailure())
    {
        return;
    }
    DEEPKS_UT_RUNNER(test);
}

void gamma_only_case(bool *gamma_only_local)
{
    std::ifstream ifs("INPUT");
    std::string key;
    ASSERT_TRUE(ifs.is_open()) << "Cannot open DeePKS unit-test INPUT";
    ASSERT_TRUE(ifs >> key) << "Cannot read gamma_only_local key from DeePKS unit-test INPUT";
    ASSERT_EQ(key, "gamma_only_local") << "Unexpected first entry in DeePKS unit-test INPUT";
    ASSERT_TRUE(ifs >> *gamma_only_local) << "Cannot read gamma_only_local value from DeePKS unit-test INPUT";
}
} // namespace

TEST_F(DeePKSUnitTest, ConfiguredCheck)
{
    bool gamma_only_local = false;
    ASSERT_NO_FATAL_FAILURE(gamma_only_case(&gamma_only_local));

    if (gamma_only_local)
    {
        run_typed_check<double>();
    }
    else
    {
        run_typed_check<std::complex<double>>();
    }
}

int main(int argc, char **argv)
{
#ifdef __MPI
    MPI_Init(&argc, &argv);
#endif
    testing::InitGoogleTest(&argc, argv);
    const int result = RUN_ALL_TESTS();
#ifdef __MPI
    MPI_Finalize();
#endif
    return result;
}

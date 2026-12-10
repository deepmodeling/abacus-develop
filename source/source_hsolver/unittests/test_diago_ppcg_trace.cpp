#include "diago_ppcg_test_problem.h"
#include "source_base/timer.h"
#include <gtest/gtest.h>

TEST(DiagoPPCG, TraceIsOptInAndAppendsSolveContext)
{
    struct TraceFile
    {
        std::string path;
        std::string saved;
        bool had_value;
        TraceFile()
        {
            const char *value = std::getenv("ABACUS_PPCG_RESIDUAL_TRACE");
            had_value = value != nullptr;
            if (value)
            {
                saved = value;
            }
            std::string pattern = testing::TempDir() + "ppcg_trace_XXXXXX";
            std::vector<char> name(pattern.begin(), pattern.end());
            name.push_back('\0');
            const int fd = ::mkstemp(name.data());
            if (fd < 0)
            {
                throw std::runtime_error("Cannot create trace test file");
            }
            ::close(fd);
            path = name.data();
        }
        ~TraceFile()
        {
            if (had_value)
            {
                ::setenv("ABACUS_PPCG_RESIDUAL_TRACE", saved.c_str(), 1);
            }
            else
            {
                ::unsetenv("ABACUS_PPCG_RESIDUAL_TRACE");
            }
            std::remove(path.c_str());
        }
    } file;
    const std::string choices[] = {"", testing::TempDir(), file.path, file.path};
    size_t calls[4] = {};
    std::string first;
    std::ostringstream log;
    for (int mode = 0; mode < 4; ++mode)
    {
        if (mode == 0)
        {
            ASSERT_EQ(::unsetenv("ABACUS_PPCG_RESIDUAL_TRACE"), 0);
        }
        else
        {
            ASSERT_EQ(::setenv("ABACUS_PPCG_RESIDUAL_TRACE", choices[mode].c_str(), 1), 0);
        }
        Problem p(12, 4, 0);
        p.dense_spectrum(false, false);
        Solver solver(1e-12, 300, 2, 4);
        const size_t before = ModuleBase::timer::timer_pool["DiagoPPCG"]["max_generalized_residual"].calls;
        p.solve(solver, log);
        calls[mode] = ModuleBase::timer::timer_pool["DiagoPPCG"]["max_generalized_residual"].calls - before;
        EXPECT_TRUE(solver.converged());
        if (mode < 2)
        {
            EXPECT_TRUE(log.str().empty());
        }
        else
        {
            std::ifstream stream(file.path);
            ASSERT_TRUE(stream.good());
            std::ostringstream contents;
            contents << stream.rdbuf();
            const std::string text = contents.str();
            if (mode == 2)
            {
                first = text;
            }
            else
            {
                EXPECT_EQ(text.substr(0, first.size()), first);
                const std::string appended = text.substr(first.size());
                EXPECT_EQ(appended.find("iteration,stage"), std::string::npos);
                const std::string context = ",2,3," + std::to_string(first.size()) + "\n";
                EXPECT_NE(appended.find(context), std::string::npos);
                EXPECT_NE(appended.find(",final,"), std::string::npos);
            }
        }
    }
    EXPECT_EQ(calls[0], calls[1]);
    EXPECT_GT(calls[2], calls[0]);
    EXPECT_NE(first.find("iteration,stage,max_residual"), std::string::npos);
    EXPECT_NE(first.find(",initial_rr,"), std::string::npos);
    EXPECT_NE(log.str().find("PPCG residual trace written:"), std::string::npos);
}

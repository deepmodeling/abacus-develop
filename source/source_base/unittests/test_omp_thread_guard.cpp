#include "source_base/omp_thread_guard.h"

#include <gtest/gtest.h>
#include <stdexcept>

namespace
{
int team_size()
{
    int count = 0;
#pragma omp parallel reduction(+ : count)
    {
        ++count;
    }
    return count;
}

void change_threads_and_return()
{
    const ModuleBase::OmpThreadGuard guard;
#ifdef _OPENMP
    omp_set_num_threads(1);
#endif
}
} // namespace

TEST(OmpThreadGuard, RestoresCallerAfterReturnAndException)
{
    const ModuleBase::OmpThreadGuard original;
#ifdef _OPENMP
    const int dynamic = omp_get_dynamic();
    omp_set_dynamic(0);
    omp_set_num_threads(2);
#endif
    const int expected = team_size();
    change_threads_and_return();
    EXPECT_EQ(team_size(), expected);
    try
    {
        const ModuleBase::OmpThreadGuard guard;
#ifdef _OPENMP
        omp_set_num_threads(1);
#endif
        throw std::runtime_error("library failure");
    }
    catch (const std::runtime_error &)
    {
    }
    EXPECT_EQ(team_size(), expected);
#ifdef _OPENMP
    EXPECT_EQ(omp_get_max_threads(), 2);
    EXPECT_EQ(expected, 2);
    omp_set_dynamic(dynamic);
#endif
}

TEST(OmpThreadGuard, NestedScopesRestoreTheirOwnCaller)
{
    const ModuleBase::OmpThreadGuard original;
#ifdef _OPENMP
    omp_set_num_threads(3);
    {
        const ModuleBase::OmpThreadGuard outer;
        omp_set_num_threads(2);
        change_threads_and_return();
        EXPECT_EQ(omp_get_max_threads(), 2);
    }
    EXPECT_EQ(omp_get_max_threads(), 3);
#else
    change_threads_and_return();
    EXPECT_EQ(team_size(), 1);
#endif
}

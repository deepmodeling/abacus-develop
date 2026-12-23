#include "source_lcao/module_ri/streaming/fit_policy.h"
#include <gtest/gtest.h>

TEST(FitPolicy, HonorsExplicitChoiceBeforeConsideringMemory)
{
    using namespace rirs;
    EXPECT_EQ(fit_policy(nullptr),FitPolicy::automatic);
    EXPECT_EQ(fit_policy("auto"),FitPolicy::automatic);
    EXPECT_EQ(fit_policy("0"),FitPolicy::replicated);
    EXPECT_EQ(fit_policy("1"),FitPolicy::distributed);
    EXPECT_THROW(fit_policy("sometimes"),std::invalid_argument);
    EXPECT_FALSE(distributed_fit(FitPolicy::replicated,true,100,200,0.));
    EXPECT_TRUE(distributed_fit(FitPolicy::distributed,true,100,200,1.e12));
    EXPECT_THROW(distributed_fit(FitPolicy::distributed,false,100,200,0.),std::invalid_argument);
}

TEST(FitPolicy, UsesTheLargerMatrixAndAvailableMemory)
{
    using namespace rirs;
    const double bytes=3.*sizeof(double)*200*200;
    EXPECT_FALSE(distributed_fit(FitPolicy::automatic,true,200,100,bytes));
    EXPECT_TRUE(distributed_fit(FitPolicy::automatic,true,100,200,bytes-1));
    EXPECT_TRUE(distributed_fit(FitPolicy::automatic,true,200,100,bytes-1));
    EXPECT_FALSE(distributed_fit(FitPolicy::automatic,false,200,100,bytes-1));
}

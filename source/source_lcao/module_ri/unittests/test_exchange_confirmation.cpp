#include "source_lcao/module_ri/streaming/exchange_confirmation.h"
#include <gtest/gtest.h>

TEST(ExchangeConfirmation, EnergyThresholdIsStrictAndCanBeDisabled)
{
    EXPECT_TRUE(rirs::exchange_converged(1, 5., -1.));
    EXPECT_FALSE(rirs::exchange_converged(2, 0., -1.));
    EXPECT_FALSE(rirs::exchange_converged(2, 0., 0.));
    EXPECT_FALSE(rirs::exchange_converged(3, 1e-6, 1e-6));
    EXPECT_TRUE(rirs::exchange_converged(3, 1e-7, 1e-6));
}

TEST(ExchangeConfirmation, OnePhysicalUpdateThenResumeMixing)
{
    rirs::ExchangeConfirmation state;
    state.extrapolated=true;
    EXPECT_TRUE(state.confirm_exchange(false,2,10));
    EXPECT_FALSE(state.consume());
    EXPECT_TRUE(state.confirm_exchange(true,3,10));
    EXPECT_TRUE(state.consume());
    EXPECT_FALSE(state.extrapolated);
    EXPECT_FALSE(state.consume());
    EXPECT_FALSE(state.confirm_exchange(false,4,10));
    state.extrapolated=true;
    EXPECT_TRUE(state.confirm_exchange(true,5,10));
    EXPECT_TRUE(state.consume());
    EXPECT_FALSE(state.confirm_exchange(true,6,10));
    EXPECT_FALSE(state.consume());
}

TEST(ExchangeConfirmation, FinalUpdateIsPhysical)
{
    rirs::ExchangeConfirmation state;
    EXPECT_FALSE(state.confirm_exchange(false,8,10));
    EXPECT_FALSE(state.consume());
    EXPECT_FALSE(state.confirm_exchange(false,9,10));
    EXPECT_TRUE(state.consume());
    EXPECT_FALSE(state.consume());
}

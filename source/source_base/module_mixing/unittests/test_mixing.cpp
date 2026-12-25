#include "../broyden_mixing.h"
#include "../plain_mixing.h"

#include <climits>
#include <gtest/gtest.h>

TEST(Mixing, PreservesLengthBeyondBlasLimit)
{
    Base_Mixing::Plain_Mixing mixing;
    // Zero columns let us check the length without allocating a large history.
    mixing.data_ndim = 0;
    Base_Mixing::Mixing_Data history;
    const size_t length = size_t{INT_MAX} + 1;
    mixing.init_mixing_data(history, length, sizeof(double));
    EXPECT_EQ(history.length, length);
    EXPECT_EQ(history.data, nullptr);
}

TEST(Mixing, SumsRealHistoryRows)
{
    const double history[] = {2.0, -1.0, 4.0, 6.0, 0.0, -2.0};
    const double weights[] = {0.25, 0.75};
    double mixed[3] = {};
    Base_Mixing::detail::sum_history_rows(3, 2, history, weights, mixed);
    EXPECT_DOUBLE_EQ(mixed[0], 5.0);
    EXPECT_DOUBLE_EQ(mixed[1], -0.25);
    EXPECT_DOUBLE_EQ(mixed[2], -0.5);
}

TEST(Mixing, SumsComplexHistoryRows)
{
    using Complex = std::complex<double>;
    const Complex history[] = {{1, 2}, {3, -4}, {5, 0}, {1, 2}, {-1, 4}, {2, 1}};
    const Complex weights[] = {1.5, -1.0, 0.5};
    Complex mixed[2] = {};
    Base_Mixing::detail::sum_history_rows(2, 3, history, weights, mixed);
    EXPECT_EQ(mixed[0], Complex(-4.0, 5.0));
    EXPECT_EQ(mixed[1], Complex(4.5, -7.5));
}

TEST(Mixing, CombinesComplexHistoryWithRealWeights)
{
    using Complex = std::complex<double>;
    Base_Mixing::Broyden_Mixing mixing(2, 0.5);
    Base_Mixing::Mixing_Data history(mixing.data_ndim, 2, sizeof(Complex));
    const Complex input[] = {{1.0, 2.0}, {3.0, -4.0}};
    const Complex output[] = {{5.0, 0.0}, {1.0, 2.0}};
    Complex mixed[2] = {};

    mixing.push_data(history, input, output, nullptr, false);
    mixing.mix_data(history, mixed);
    EXPECT_EQ(mixed[0], Complex(3.0, 1.0));
    EXPECT_EQ(mixed[1], Complex(2.0, -1.0));

    history.push(input);
    mixing.coef = {1.5, -0.5, 0.0};
    mixing.mix_data(history, mixed);
    EXPECT_EQ(mixed[0], Complex(4.0, 0.5));
    EXPECT_EQ(mixed[1], Complex(1.5, 0.5));
}

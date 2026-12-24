#include "../broyden_mixing.h"

#include <gtest/gtest.h>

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

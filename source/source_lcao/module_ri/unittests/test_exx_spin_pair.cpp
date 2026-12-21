#include "../exx_spin_pair.h"
#include <gtest/gtest.h>

TEST(ExxSpinPair, ReversePeriodicBlock)
{
    using Complex = std::complex<double>;
    ExxSpinPair::Blocks<Complex> input;
    RI::Tensor<Complex> block({1, 2});
    block(0, 1) = Complex(3, 4);
    input[7][{5, {-1, 1, 0}}] = block;
    const ExxSpinPair::Blocks<Complex> output = ExxSpinPair::adjoint(input, {2, 3, 1});
    const RI::Tensor<Complex>& reversed = output.at(5).at({7, {-1, -1, 0}});
    EXPECT_EQ(reversed(1, 0), Complex(3, -4));
    EXPECT_EQ(block(0, 1), Complex(3, 4));
}

TEST(ExxSpinPair, EmptyRank)
{
    EXPECT_TRUE(ExxSpinPair::adjoint<double>({}, {1, 1, 1}).empty());
}

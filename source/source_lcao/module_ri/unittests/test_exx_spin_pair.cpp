#include "../exx_spin_pair.h"
#include <complex>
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

TEST(ExxSpinPair, DoubleAdjointRestoresBlock)
{
    using Complex = std::complex<double>;
    const ExxSpinPair::Cell period = {4, 3, 1};
    ExxSpinPair::Blocks<Complex> input;
    RI::Tensor<Complex> block({2, 3});
    block(0, 2) = Complex(3, -5);
    block(1, 0) = Complex(-2, 7);
    input[3][{8, {-2, 1, 0}}] = block;

    const ExxSpinPair::Blocks<Complex> reversed = ExxSpinPair::adjoint(input, period);
    const ExxSpinPair::Blocks<Complex> restored = ExxSpinPair::adjoint(reversed, period);
    const RI::Tensor<Complex>& result = restored.at(3).at({8, {-2, 1, 0}});
    ASSERT_EQ(result.shape.size(), 2u);
    ASSERT_EQ(result.shape[0], 2u);
    ASSERT_EQ(result.shape[1], 3u);
    for (int i = 0; i < 2; ++i)
    {
        for (int j = 0; j < 3; ++j)
        {
            EXPECT_EQ(result(i, j), block(i, j));
        }
    }
}

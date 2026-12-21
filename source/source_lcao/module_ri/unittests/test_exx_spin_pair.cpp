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

TEST(ExxSpinPair, IndependentScreening)
{
    const double cutoff = 1e-4;
    ExxSpinPair::Blocks<double> left;
    ExxSpinPair::Blocks<double> right;
    RI::Tensor<double> a({1, 1});
    RI::Tensor<double> b({1, 1});
    a(0, 0) = cutoff;
    b(0, 0) = std::nextafter(cutoff, 1.0);
    left[1][{2, {0, 0, 0}}] = a;
    right[1][{2, {0, 0, 0}}] = b;
    EXPECT_FALSE(ExxSpinPair::compatible(left, right, cutoff));
    EXPECT_TRUE(ExxSpinPair::compatible(left, right, 0.0));
    right.clear();
    EXPECT_FALSE(ExxSpinPair::compatible(left, right, 0.0));
}

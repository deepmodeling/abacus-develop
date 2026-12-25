#include "../broyden_mixing.h"

#include <gtest/gtest.h>

TEST(BroydenMixing, CombinesTwoResiduals)
{
    Base_Mixing::Broyden_Mixing mixing(2, 0.5);
    Base_Mixing::Mixing_Data history(mixing.data_ndim, 2, sizeof(double));
    const double input[] = {1.0, 2.0};
    const double first[] = {3.0, 4.0};
    const double second[] = {1.0, 5.0};
    double mixed[2] = {};
    const std::function<double(double*, double*)> dot = [](double* x, double* y) {
        return x[0] * y[0] + x[1] * y[1];
    };

    mixing.push_data(history, input, first, nullptr, true);
    mixing.cal_coef(history, dot);
    mixing.mix_data(history, mixed);
    EXPECT_DOUBLE_EQ(mixed[0], 2.0);
    EXPECT_DOUBLE_EQ(mixed[1], 3.0);

    // F1 = (2, 2), F2 = (-1, 2), so gamma = (F1 - F2).F2 / |F1 - F2|^2 = -1/3.
    mixing.push_data(history, mixed, second, nullptr, true);
    mixing.cal_coef(history, dot);
    mixing.mix_data(history, mixed);
    EXPECT_DOUBLE_EQ(mixing.coef[0], 1.0 / 3.0);
    EXPECT_DOUBLE_EQ(mixing.coef[1], 2.0 / 3.0);
    EXPECT_DOUBLE_EQ(mixed[0], 5.0 / 3.0);
    EXPECT_DOUBLE_EQ(mixed[1], 11.0 / 3.0);
}

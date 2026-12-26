#include "../lri_cv_tools.h"
#include <RI/ri/RI_Tools.h>
#include <gtest/gtest.h>
#include <algorithm>

TEST(LriCvTools, WeightBeforePeriod)
{
    using namespace LRI_CV_Tools;
    using T = std::complex<double>;
    UnitCell cell;
    cell.iat2ia = {0};
    cell.iat2it = {0};
    cell.atoms = new Atom[1];
    cell.set_atom_flag = true;
    cell.atoms[0].tau.resize(1);
    cell.latvec.Identity();
    std::array<TLRI<T>, 3> gradients;
    std::array<std::array<TLRI<T>, 3>, 3> raw;
    for (int i = 0; i < 3; ++i)
    {
        for (int k = -12; k <= 12; ++k)
        {
            const TC image{k, k % 3, -k};
            RI::Tensor<T> block({1, 2});
            block(0, 0) = T(0.7 * k, i + 0.2);
            block(0, 1) = T(i - k, 0.3 * k);
            gradients[i][0][{0, image}] = block;
            for (int j = 0; j < 3; ++j)
            {
                raw[i][j][0][{0, image}] = block * T(image[j]);
            }
        }
    }
    double max_error = 0.0;
    for (const TC& period : {TC{1, 1, 1}, TC{2, 3, 4}, TC{29, 29, 29}})
    {
        const std::array<std::array<TLRI<T>, 3>, 3> folded = cal_dMRs(cell, gradients, period);
        for (int i = 0; i < 3; ++i)
        {
            for (int j = 0; j < 3; ++j)
            {
                const TLRI<T> expected = RI::RI_Tools::cal_period(raw[i][j], period);
                const TLRI<T> actual = RI::RI_Tools::cal_period(folded[i][j], period);
                ASSERT_EQ(expected.size(), actual.size());
                ASSERT_EQ(expected.at(0).size(), actual.at(0).size());
                for (const std::pair<const TAC, RI::Tensor<T>>& item : expected.at(0))
                {
                    const RI::Tensor<T>& value = actual.at(0).at(item.first);
                    EXPECT_EQ(value.data, folded[i][j].at(0).at(item.first).data);
                    ASSERT_EQ(value.shape.size(), item.second.shape.size());
                    for (std::size_t axis = 0; axis < value.shape.size(); ++axis)
                    {
                        ASSERT_EQ(value.shape[axis], item.second.shape[axis]);
                    }
                    ASSERT_EQ(value.data->size(), item.second.data->size());
                    for (std::size_t k = 0; k < value.data->size(); ++k)
                    {
                        const double error = std::abs((*value.data)[k] - (*item.second.data)[k]);
                        ASSERT_TRUE(std::isfinite(error));
                        max_error = std::max(max_error, error);
                    }
                }
            }
        }
    }
    EXPECT_EQ(0.0, max_error);
}

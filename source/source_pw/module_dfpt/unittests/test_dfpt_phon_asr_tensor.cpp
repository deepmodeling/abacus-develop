#include "source_base/matrix3.h"
#include "source_pw/module_dfpt/dfpt_phon.h"

#include "gtest/gtest.h"

#include <vector>

TEST(DFPTTensorSymmetrize, ThreeAtomCycleKeepsTheRotationAndImagePaired)
{
    // Three equivalent sites carry anisotropic tensors related by C3:
    // diag(2,5,11), diag(11,2,5), diag(5,11,2). A gather from the forward
    // image needs the inverse Cartesian rotation. C2/exchange tests
    // cannot distinguish these two conventions because g == inverse(g).
    const ModuleBase::Matrix3 forward(0, 0, 1, 1, 0, 0, 0, 1, 0);
    const ModuleBase::Matrix3 forward2 = forward * forward;
    const std::vector<ModuleBase::Matrix3> pullbacks = {
        ModuleBase::Matrix3(), forward.Transpose(), forward2.Transpose()};
    const std::vector<std::vector<int>> images = {{0, 1, 2}, {1, 2, 0}, {2, 0, 1}};
    const double diagonal[3][3] = {{2, 5, 11}, {11, 2, 5}, {5, 11, 2}};
    std::vector<ModuleBase::matrix> born(3, ModuleBase::matrix(3, 3, true));
    for (int atom = 0; atom < 3; ++atom)
    {
        for (int direction = 0; direction < 3; ++direction)
        {
            born[atom](direction, direction) = diagonal[atom][direction];
        }
        const int column = (atom + 1) % 3;
        born[atom](atom, column) = 0.5;
    }
    const std::vector<ModuleBase::matrix> reference = born;
    ModuleDFPT::symmetrize_born(pullbacks, images, born);
    for (int atom = 0; atom < 3; ++atom)
    {
        for (int row = 0; row < 3; ++row)
        {
            for (int column = 0; column < 3; ++column)
            {
                EXPECT_NEAR(born[atom](row, column), reference[atom](row, column), 1.0e-12);
            }
        }
    }
}

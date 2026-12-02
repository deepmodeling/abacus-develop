#include "source_pw/module_dfpt/dfpt_qstar.h"

#include "gtest/gtest.h"

namespace
{
ModuleDFPT::QStarGeometry geometry()
{
    ModuleDFPT::QStarGeometry result;
    result.lattice = ModuleBase::Matrix3();
    result.valence_response_cutoff = 2.0;
    result.positions = {{0, 0, 0}};
    result.fft_grid[0] = 12;
    result.fft_grid[1] = 12;
    result.fft_grid[2] = 12;
    for (int x = 0; x < 2; ++x)
    {
        for (int y = 0; y < 2; ++y)
        {
            for (int z = 0; z < 2; ++z)
            {
                const double qx = x * 0.5;
                const double qy = y * 0.5;
                const double qz = z * 0.5;
                const ModuleBase::Vector3<double> point(qx, qy, qz);
                result.qpoints.push_back(point);
                result.kpoints.push_back(point);
            }
        }
    }
    const ModuleBase::Matrix3 c3(0, 1, 0, 0, 0, 1, 1, 0, 0);
    ModuleBase::Matrix3 rotation;
    for (int member = 0; member < 3; ++member)
    {
        ModuleDFPT::ModeOpImage operation;
        operation.kg = rotation;
        operation.rot_cart = rotation.Transpose();
        operation.image_atom = {0};
        result.space_group.push_back(operation);
        rotation = rotation * c3;
    }
    return result;
}
} // namespace

TEST(DFPTQStar, CyclicStarsKeepAllSlotsAndEarlierSources)
{
    const ModuleDFPT::QStarGeometry input = geometry();
    const ModuleDFPT::QStarPlan plan = ModuleDFPT::make_q_star_plan(input, false);
    ASSERT_EQ(plan.images.size(), 8u);
    EXPECT_EQ(plan.representatives.size(), 4u);
    EXPECT_TRUE(plan.fallback_reason.empty());
    for (int target = 0; target < 8; ++target)
    {
        const int source = plan.images[target].source;
        EXPECT_GE(source, 0);
        EXPECT_LE(source, target);
        if (source != target)
        {
            const ModuleDFPT::QModeOp &operation = plan.images[target].operation;
            EXPECT_FALSE(operation.conjugate);
            const ModuleBase::Vector3<double> mapped = input.qpoints[source] * operation.spatial.kg;
            const ModuleBase::Vector3<double> difference = mapped - input.qpoints[target] - operation.q_shift;
            EXPECT_LT(difference.norm2(), 1e-20);
        }
    }
}

TEST(DFPTQStar, PureTimeReversalRetainsGammaAndConjugatesOnlyItsPartner)
{
    ModuleDFPT::QStarGeometry input = geometry();
    input.space_group.resize(1);
    input.qpoints = {{0, 0, 0}, {1.0 / 3.0, 0, 0}, {2.0 / 3.0, 0, 0}};
    const ModuleDFPT::QStarPlan spatial = ModuleDFPT::make_q_star_plan(input, false);
    EXPECT_EQ(spatial.representatives.size(), 3u);
    const ModuleDFPT::QStarPlan plan = ModuleDFPT::make_q_star_plan(input, true);
    ASSERT_EQ(plan.images.size(), 3u);
    EXPECT_EQ(plan.representatives.size(), 2u);
    EXPECT_EQ(plan.images[0].source, 0);
    EXPECT_EQ(plan.images[2].source, 1);
    EXPECT_TRUE(plan.images[2].operation.conjugate);
    ModuleBase::ComplexMatrix matrix(3, 3, true);
    matrix(0, 1) = std::complex<double>(2, 3);
    ModuleDFPT::reconstruct_q_star_matrix(plan.images[2], matrix);
    EXPECT_EQ(matrix(0, 1), std::complex<double>(2, -3));
}

TEST(DFPTQStar, InvalidDiscretizationOrAtomActionsReturnTheActualFullList)
{
    for (int failure = 0; failure < 6; ++failure)
    {
        ModuleDFPT::QStarGeometry input = geometry();
        if (failure == 0)
        {
            input.qpoints.pop_back();
            input.qpoints.pop_back(); // Remove part of a nontrivial orbit.
        }
        else if (failure == 1)
        {
            input.qpoints.push_back(input.qpoints[0]);
        }
        else if (failure == 2)
        {
            input.kpoints.pop_back();
            input.kpoints.pop_back();
        }
        else if (failure == 3)
        {
            input.fft_grid[0] = 10;
        }
        else if (failure == 4)
        {
            input.space_group[1].image_atom[0] = 1;
        }
        else
        {
            input.valence_response_cutoff = 1000.0;
        }
        const ModuleDFPT::QStarPlan plan = ModuleDFPT::make_q_star_plan(input, true);
        EXPECT_FALSE(plan.fallback_reason.empty()) << failure;
        EXPECT_EQ(plan.representatives.size(), input.qpoints.size()) << failure;
        ASSERT_EQ(plan.images.size(), input.qpoints.size());
        for (size_t point = 0; point < input.qpoints.size(); ++point)
        {
            EXPECT_EQ(plan.images[point].source, static_cast<int>(point));
        }
    }
}

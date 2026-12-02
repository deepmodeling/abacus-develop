#include "source_pw/module_dfpt/dfpt_response_mesh.h"

#include "gtest/gtest.h"

#include <complex>
#include <vector>

namespace
{
ModuleDFPT::QResponseGeometry geometry()
{
    ModuleDFPT::QResponseGeometry result;
    result.lattice = ModuleBase::Matrix3();
    result.q = ModuleBase::Vector3<double>(0, 0, 0.5);
    result.positions = {{0, 0, 0}};
    result.fft_grid[0] = 8;
    result.fft_grid[1] = 8;
    result.fft_grid[2] = 8;
    result.valence_response_cutoff = 4;
    const ModuleBase::Matrix3 quarter(0, -1, 0, 1, 0, 0, 0, 0, 1);
    ModuleBase::Matrix3 direct;
    for (int turn = 0; turn < 4; ++turn)
    {
        ModuleDFPT::ModeOpImage op;
        op.rot_cart = direct.Transpose();
        op.kg = direct.Inverse().Transpose();
        op.image_atom = {0};
        result.space_group.push_back(op);
        direct = direct * quarter;
    }
    for (int x = 0; x < 3; ++x)
    {
        for (int y = 0; y < 3; ++y)
        {
            for (int z = 0; z < 3; ++z)
            {
                result.full_mesh.push_back(ModuleBase::Vector3<double>(x / 3.0, y / 3.0, z / 3.0));
            }
        }
    }
    for (int x = -4; x <= 4; ++x)
    {
        for (int y = -4; y <= 4; ++y)
        {
            for (int z = -4; z <= 4; ++z)
            {
                result.rho_millers.push_back(ModuleBase::Vector3<int>(x, y, z));
            }
        }
    }
    return result;
}
} // namespace

TEST(DFPTResponseMesh, UsesTheSameLittleGroupForListAndProjection)
{
    const ModuleDFPT::QResponseGeometry input = geometry();
    const ModuleDFPT::QResponsePlan plan = ModuleDFPT::make_q_response_plan(input, false);
    EXPECT_TRUE(plan.fallback_reason.empty());
    EXPECT_EQ(plan.full_mesh_size, 27);
    EXPECT_EQ(plan.ops.size(), 4u);
    EXPECT_EQ(plan.pairs.size(), 9u);
    int total = 0;
    for (const ModuleDFPT::KQPair &pair : plan.pairs)
    {
        total += pair.orbit_size;
    }
    EXPECT_EQ(total, 27);
    ASSERT_FALSE(plan.active_rho_indices.empty());
    std::vector<std::vector<std::complex<double>>> values(
        3, std::vector<std::complex<double>>(input.rho_millers.size()));
    for (size_t ig = 0; ig < plan.active_rho_indices.size(); ++ig)
    {
        const int target = plan.active_rho_indices[ig];
        values[0][target] = std::complex<double>(ig + 0.5, ig - 0.25);
    }
    std::vector<std::vector<std::complex<double>>> once;
    std::vector<std::vector<std::complex<double>>> twice;
    ModuleDFPT::project_q_response(values, plan, once);
    ModuleDFPT::project_q_response(once, plan, twice);
    for (int mode = 0; mode < 3; ++mode)
    {
        for (size_t ig = 0; ig < input.rho_millers.size(); ++ig)
        {
            EXPECT_NEAR(std::abs(once[mode][ig] - twice[mode][ig]), 0, 1e-12);
        }
    }
}

TEST(DFPTResponseMesh, MissingRhoSupportChoosesActualFullList)
{
    ModuleDFPT::QResponseGeometry input = geometry();
    input.rho_millers.clear();
    const ModuleDFPT::QResponsePlan plan = ModuleDFPT::make_q_response_plan(input, false);
    EXPECT_FALSE(plan.fallback_reason.empty());
    EXPECT_TRUE(plan.ops.empty());
    EXPECT_TRUE(plan.active_rho_indices.empty());
    ASSERT_EQ(plan.pairs.size(), input.full_mesh.size());
    for (size_t k = 0; k < plan.pairs.size(); ++k)
    {
        EXPECT_EQ(plan.pairs[k].orbit_size, 1);
        EXPECT_DOUBLE_EQ(plan.pairs[k].k_frac.x, input.full_mesh[k].x);
        EXPECT_DOUBLE_EQ(plan.pairs[k].k_frac.y, input.full_mesh[k].y);
        EXPECT_DOUBLE_EQ(plan.pairs[k].k_frac.z, input.full_mesh[k].z);
    }
}

TEST(DFPTResponseMesh, IncompatibleFftOrKMeshChoosesFullList)
{
    ModuleDFPT::QResponseGeometry input = geometry();
    input.fft_grid[0] = 10;
    const ModuleDFPT::QResponsePlan fft = ModuleDFPT::make_q_response_plan(input, false);
    EXPECT_TRUE(fft.ops.empty());
    EXPECT_EQ(fft.pairs.size(), 27u);
    input = geometry();
    input.full_mesh.pop_back();
    const ModuleDFPT::QResponsePlan k = ModuleDFPT::make_q_response_plan(input, false);
    EXPECT_TRUE(k.ops.empty());
    EXPECT_EQ(k.pairs.size(), 26u);
}

TEST(DFPTResponseMesh, GenericQDoesNotImplicitlyReduceWithTimeReversal)
{
    ModuleDFPT::QResponseGeometry input = geometry();
    input.q = ModuleBase::Vector3<double>(0.173, 0.277, 0.311);
    const ModuleDFPT::QResponsePlan plan = ModuleDFPT::make_q_response_plan(input, false);
    EXPECT_EQ(plan.pairs.size(), 27u);
    EXPECT_TRUE(plan.ops.empty());
    const std::vector<std::vector<std::complex<double>>> values = {{{1, 2}}, {{3, 4}}, {{5, 6}}};
    std::vector<std::vector<std::complex<double>>> projected;
    ModuleDFPT::project_q_response(values, plan, projected);
    EXPECT_EQ(values, projected);
}

TEST(DFPTResponseMesh, PureTimeReversalUsesFourteenOfTwentySevenPairs)
{
    ModuleDFPT::QResponseGeometry input = geometry();
    input.space_group.resize(1); // C1: no spatial reduction is available.
    const ModuleDFPT::QResponsePlan disabled = ModuleDFPT::make_q_response_plan(input, false);
    const ModuleDFPT::QResponsePlan enabled = ModuleDFPT::make_q_response_plan(input, true);
    EXPECT_EQ(disabled.pairs.size(), 27u);
    EXPECT_TRUE(disabled.ops.empty());
    ASSERT_EQ(enabled.ops.size(), 2u);
    EXPECT_FALSE(enabled.ops[0].conjugate);
    EXPECT_TRUE(enabled.ops[1].conjugate);
    EXPECT_EQ(enabled.pairs.size(), 14u);
    int total = 0;
    int self_pairs = 0;
    for (const ModuleDFPT::KQPair &pair : enabled.pairs)
    {
        total += pair.orbit_size;
        self_pairs += pair.orbit_size == 1;
        EXPECT_LE(pair.orbit_size, 2);
    }
    EXPECT_EQ(total, 27);
    EXPECT_EQ(self_pairs, 1);
    input.q = ModuleBase::Vector3<double>(0.173, 0.117, 0.071);
    const ModuleDFPT::QResponsePlan generic = ModuleDFPT::make_q_response_plan(input, true);
    EXPECT_EQ(generic.pairs.size(), 27u);
    EXPECT_TRUE(generic.ops.empty()); // Pure TR cannot keep this q fixed.
}

TEST(DFPTResponseMesh, TimeReversalSelfPairsAreNotDoubled)
{
    ModuleDFPT::QResponseGeometry input = geometry();
    input.space_group.resize(1);
    input.full_mesh.clear();
    for (int x = 0; x < 2; ++x)
    {
        for (int y = 0; y < 2; ++y)
        {
            for (int z = 0; z < 2; ++z)
            {
                const double kx = 0.5 * x;
                const double ky = 0.5 * y;
                const double kz = 0.5 * z;
                const ModuleBase::Vector3<double> point(kx, ky, kz);
                input.full_mesh.push_back(point);
            }
        }
    }
    const ModuleDFPT::QResponsePlan plan = ModuleDFPT::make_q_response_plan(input, true);
    ASSERT_EQ(plan.ops.size(), 2u);
    ASSERT_EQ(plan.pairs.size(), 8u);
    for (const ModuleDFPT::KQPair &pair : plan.pairs)
    {
        EXPECT_EQ(pair.orbit_size, 1);
    }
}

TEST(DFPTResponseMesh, MissingAntiunitaryKImageChoosesTheCompleteList)
{
    ModuleDFPT::QResponseGeometry input = geometry();
    input.space_group.resize(1);
    input.full_mesh[1].z += 0.01;
    const ModuleDFPT::QResponsePlan plan = ModuleDFPT::make_q_response_plan(input, true);
    EXPECT_TRUE(plan.ops.empty());
    EXPECT_EQ(plan.pairs.size(), input.full_mesh.size());
    EXPECT_FALSE(plan.fallback_reason.empty());
}

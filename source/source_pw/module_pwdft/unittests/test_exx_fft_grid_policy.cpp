#include "source_pw/module_pwdft/exx_fft_grid_policy.h"

#include "source_base/matrix3.h"
#include "source_base/vector3.h"

#include <gtest/gtest.h>

namespace
{
hamilt::ExxSymmetryGridOperation make_op(
    const int symop,
    const ModuleBase::Matrix3& rot,
    const ModuleBase::Vector3<double>& trans)
{
    hamilt::ExxSymmetryGridOperation op;
    op.symop = symop;
    op.rotation = rot;
    op.translation = trans;
    return op;
}
} // namespace

TEST(ExxFftGridPolicyTest, AutoBatchSizeFitsSmallAndChunksLarge)
{
    // Si8 48^3 single precision (8 B/complex): 32 bands = 27 MiB <= 32 MiB -> keep all 32.
    EXPECT_EQ(hamilt::choose_auto_exx_batch_size(32, 48 * 48 * 48, 8u, true), 32);
    // GaAs 32^3 double precision (16 B/complex): 10 bands = 5 MiB <= 32 MiB -> keep all 10.
    EXPECT_EQ(hamilt::choose_auto_exx_batch_size(10, 32 * 32 * 32, 16u, true), 10);
    // MgO64 72^3 single precision (2.85 MiB/band): 32 MiB / 2.85 MiB = 11 -> power-of-2 chunk 8.
    EXPECT_EQ(hamilt::choose_auto_exx_batch_size(320, 72 * 72 * 72, 8u, true), 8);
    // MgO64 72^3 double precision (5.70 MiB/band): 32 MiB / 5.70 MiB = 5 -> power-of-2 chunk 4.
    EXPECT_EQ(hamilt::choose_auto_exx_batch_size(320, 72 * 72 * 72, 16u, true), 4);
    // CPU target is 64 MiB: MgO64 SP -> 64 / 2.85 = 22 -> power-of-2 chunk 16.
    EXPECT_EQ(hamilt::choose_auto_exx_batch_size(320, 72 * 72 * 72, 8u, false), 16);
    // Very large grid clamps safely to 1 without overflow.
    EXPECT_EQ(hamilt::choose_auto_exx_batch_size(64, 256 * 256 * 256, 16u, true), 1);
    EXPECT_EQ(hamilt::choose_auto_exx_batch_size(1, 72 * 72 * 72, 8u, true), 1);
}

TEST(ExxFftGridPolicyTest, HexagonalWurtziteEnlargesIncompatibleGrid)
{
    // Wurtzite 6-fold screw axis: basal rotation mixing x/y plus (1/3, 2/3, 1/2) translation.
    const ModuleBase::Matrix3 hex_rot(0.0, -1.0, 0.0, 1.0, -1.0, 0.0, 0.0, 0.0, 1.0);
    const ModuleBase::Vector3<double> wurtzite_trans(1.0 / 3.0, 2.0 / 3.0, 0.5);

    hamilt::ExxFftGridPolicyInput input;
    input.initial_grid = hamilt::ExxFftGrid(32, 32, 50);
    input.operations.push_back(make_op(6, hex_rot, wurtzite_trans));
    input.max_grid_points = hamilt::default_exx_fft_grid_max_points(input.initial_grid, 8u);

    const hamilt::ExxFftGridPolicyResult result = hamilt::choose_exx_fft_grid(input);
    EXPECT_TRUE(result.found);
    EXPECT_TRUE(result.adjusted);
    EXPECT_FALSE(result.requires_full_k_fallback);
    EXPECT_EQ(result.grid, hamilt::ExxFftGrid(36, 36, 50));
    EXPECT_TRUE(hamilt::is_exx_fft_friendly_dimension(result.grid.nx));
    EXPECT_TRUE(hamilt::is_exx_fft_friendly_dimension(result.grid.ny));
    EXPECT_TRUE(hamilt::is_exx_fft_friendly_dimension(result.grid.nz));
}

TEST(ExxFftGridPolicyTest, CompatibleGridIsUnchanged)
{
    const ModuleBase::Matrix3 hex_rot(0.0, -1.0, 0.0, 1.0, -1.0, 0.0, 0.0, 0.0, 1.0);
    const ModuleBase::Vector3<double> wurtzite_trans(1.0 / 3.0, 2.0 / 3.0, 0.5);

    hamilt::ExxFftGridPolicyInput input;
    input.initial_grid = hamilt::ExxFftGrid(24, 24, 36);
    input.operations.push_back(make_op(6, hex_rot, wurtzite_trans));
    input.max_grid_points = hamilt::default_exx_fft_grid_max_points(input.initial_grid, 8u);

    const hamilt::ExxFftGridPolicyResult result = hamilt::choose_exx_fft_grid(input);
    EXPECT_TRUE(result.found);
    EXPECT_FALSE(result.adjusted);
    EXPECT_EQ(result.grid, hamilt::ExxFftGrid(24, 24, 36));
}

TEST(ExxFftGridPolicyTest, IncompatiblePrimeTranslationTriggersFallback)
{
    // A 1/7 translation can never divide any 2/3/5-smooth FFT grid dimension.
    const ModuleBase::Matrix3 identity(1.0, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 1.0);
    const ModuleBase::Vector3<double> trans(1.0 / 7.0, 0.0, 0.0);

    hamilt::ExxFftGridPolicyInput input;
    input.initial_grid = hamilt::ExxFftGrid(12, 12, 12);
    input.operations.push_back(make_op(1, identity, trans));
    input.max_grid_points = 12u * 12u * 12u * 4u;

    const hamilt::ExxFftGridPolicyResult result = hamilt::choose_exx_fft_grid(input);
    EXPECT_FALSE(result.found);
    EXPECT_TRUE(result.requires_full_k_fallback);
    const std::string msg = hamilt::describe_exx_fft_grid_fallback(input, result);
    EXPECT_NE(msg.find("falling back to full-k"), std::string::npos);
}

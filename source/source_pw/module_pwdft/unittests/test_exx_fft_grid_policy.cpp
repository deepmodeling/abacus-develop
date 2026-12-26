#include "source_pw/module_pwdft/exx_fft_grid_policy.h"

#include "source_base/matrix3.h"
#include "source_base/vector3.h"

#include <gtest/gtest.h>

namespace
{
hamilt::ExxSymmGridOp make_op(
    const int symop,
    const ModuleBase::Matrix3& rot,
    const ModuleBase::Vector3<double>& trans)
{
    hamilt::ExxSymmGridOp op;
    op.symop = symop;
    op.rotation = rot;
    op.translation = trans;
    return op;
}
} // namespace

TEST(ExxFftGridPolicyTest, AutoBatchSizeFitsSmallAndChunksLarge)
{
    const std::size_t sp_bytes = 8u;
    const std::size_t dp_bytes = 16u;
    const bool on_gpu = true;
    const bool on_cpu = false;
    const int grid_32 = 32 * 32 * 32;
    const int grid_48 = 48 * 48 * 48;
    const int grid_72 = 72 * 72 * 72;
    const int grid_256 = 256 * 256 * 256;
    // Si8 48^3 single precision (8 B/complex): 32 bands = 27 MiB <= 32 MiB -> keep all 32.
    EXPECT_EQ(hamilt::exx_auto_batch(32, grid_48, sp_bytes, on_gpu), 32);
    // GaAs 32^3 double precision (16 B/complex): 10 bands = 5 MiB <= 32 MiB -> keep all 10.
    EXPECT_EQ(hamilt::exx_auto_batch(10, grid_32, dp_bytes, on_gpu), 10);
    // MgO64 72^3 single precision (2.85 MiB/band): 32 MiB / 2.85 MiB = 11 -> power-of-2 chunk 8.
    EXPECT_EQ(hamilt::exx_auto_batch(320, grid_72, sp_bytes, on_gpu), 8);
    // MgO64 72^3 double precision (5.70 MiB/band): 32 MiB / 5.70 MiB = 5 -> power-of-2 chunk 4.
    EXPECT_EQ(hamilt::exx_auto_batch(320, grid_72, dp_bytes, on_gpu), 4);
    // CPU target is 64 MiB: MgO64 SP -> 64 / 2.85 = 22 -> power-of-2 chunk 16.
    EXPECT_EQ(hamilt::exx_auto_batch(320, grid_72, sp_bytes, on_cpu), 16);
    // Very large grid clamps safely to 1 without overflow.
    EXPECT_EQ(hamilt::exx_auto_batch(64, grid_256, dp_bytes, on_gpu), 1);
    EXPECT_EQ(hamilt::exx_auto_batch(1, grid_72, sp_bytes, on_gpu), 1);
}

TEST(ExxFftGridPolicyTest, HexagonalWurtziteEnlargesIncompatibleGrid)
{
    // Wurtzite 6-fold screw axis: basal rotation mixing x/y plus (1/3, 2/3, 1/2) translation.
    const ModuleBase::Matrix3 hex_rot(0.0, -1.0, 0.0, 1.0, -1.0, 0.0, 0.0, 0.0, 1.0);
    const ModuleBase::Vector3<double> wurtzite_trans(1.0 / 3.0, 2.0 / 3.0, 0.5);
    const std::size_t sp_bytes = 8u;

    hamilt::ExxGridQuery query;
    query.init_grid = hamilt::ExxFftGrid(32, 32, 50);
    query.ops.push_back(make_op(6, hex_rot, wurtzite_trans));
    query.max_npts = hamilt::exx_grid_cap(query.init_grid, sp_bytes);

    const hamilt::ExxGridChoice choice = hamilt::choose_exx_grid(query);
    EXPECT_TRUE(choice.found);
    EXPECT_TRUE(choice.adjusted);
    EXPECT_FALSE(choice.need_full_k);
    EXPECT_EQ(choice.grid, hamilt::ExxFftGrid(36, 36, 50));
    EXPECT_TRUE(hamilt::is_fft_smooth(choice.grid.nx));
    EXPECT_TRUE(hamilt::is_fft_smooth(choice.grid.ny));
    EXPECT_TRUE(hamilt::is_fft_smooth(choice.grid.nz));
}

TEST(ExxFftGridPolicyTest, CompatibleGridIsUnchanged)
{
    const ModuleBase::Matrix3 hex_rot(0.0, -1.0, 0.0, 1.0, -1.0, 0.0, 0.0, 0.0, 1.0);
    const ModuleBase::Vector3<double> wurtzite_trans(1.0 / 3.0, 2.0 / 3.0, 0.5);
    const std::size_t sp_bytes = 8u;

    hamilt::ExxGridQuery query;
    query.init_grid = hamilt::ExxFftGrid(24, 24, 36);
    query.ops.push_back(make_op(6, hex_rot, wurtzite_trans));
    query.max_npts = hamilt::exx_grid_cap(query.init_grid, sp_bytes);

    const hamilt::ExxGridChoice choice = hamilt::choose_exx_grid(query);
    EXPECT_TRUE(choice.found);
    EXPECT_FALSE(choice.adjusted);
    EXPECT_EQ(choice.grid, hamilt::ExxFftGrid(24, 24, 36));
}

TEST(ExxFftGridPolicyTest, IncompatiblePrimeTranslationTriggersFallback)
{
    // A 1/7 translation can never divide any 2/3/5-smooth FFT grid dimension.
    const ModuleBase::Matrix3 eye(1.0, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 1.0);
    const ModuleBase::Vector3<double> trans(1.0 / 7.0, 0.0, 0.0);

    hamilt::ExxGridQuery query;
    query.init_grid = hamilt::ExxFftGrid(12, 12, 12);
    query.ops.push_back(make_op(1, eye, trans));
    query.max_npts = 12u * 12u * 12u * 4u;

    const hamilt::ExxGridChoice choice = hamilt::choose_exx_grid(query);
    EXPECT_FALSE(choice.found);
    EXPECT_TRUE(choice.need_full_k);
    const std::string msg = hamilt::exx_grid_msg(query, choice);
    EXPECT_NE(msg.find("symmetry=-1"), std::string::npos);
}

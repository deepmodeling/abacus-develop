#include "source_estate/module_pot/pot_local.h"
#include "source_base/parallel_cell.h"

#include <gtest/gtest.h>
#include <vector>

TEST(PotLocal, ZeroModeFollowsDensityPool)
{
    // Use the AlN cell with an artificial potential supported only at G=0.
    // The inverse transform must be constant on every real-space partition.
    ModuleBase::CommunicationDomain pool;
    ModulePW::PW_Basis basis("cpu", "double");
#ifdef __MPI
    pool.initialize(MPI_COMM_WORLD);
    const int size = pool.size();
    const int rank = pool.rank();
    basis.initmpi(size, rank, pool.communicator());
#endif
    const ModuleBase::Matrix3 cell(0, 2.19, 2.19, 2.19, 0, 2.19, 2.19, 2.19, 0);
    basis.initgrids(1.8897261255, cell, 8, 8, 8);
    basis.initparameters(false, 12.0);
    basis.setuptransform();
    basis.collect_uniqgg();

    ModuleBase::matrix vloc(1, basis.ngg);
    ModuleBase::ComplexMatrix sf(1, basis.npw);
    for (int ig = 0; ig < basis.npw; ++ig)
    {
        sf(0, ig) = 1.0;
    }
    const int zero = basis.ig_gge0;
    const int owner = zero >= 0 ? 1 : 0;
    EXPECT_EQ(pool.sum(owner), 1);
    if (owner)
    {
        EXPECT_GT(zero, 0);
    }
    double cached = -1;
    elecstate::PotLocal potential(&vloc, &sf, &basis, cached);
    std::vector<double> real_space(basis.nrxx);
    for (double value : {2.5, -0.75})
    {
        vloc.zero_out();
        if (owner)
        {
            vloc(0, basis.ig2igg[zero]) = value;
        }
        potential.cal_fixed_v(real_space.data());
        EXPECT_DOUBLE_EQ(cached, value);
        for (double point : real_space)
        {
            EXPECT_NEAR(point, value, 1.e-12);
        }
    }
}

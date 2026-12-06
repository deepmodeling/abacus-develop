#include "gint_test_cell.h"
#include "source_hamilt/module_gint/gint_interface.h"
#include <algorithm>
#include <cmath>

namespace
{
using GintFvl = gint_test::DensityMatrixTest;

TEST_F(GintFvl, BorrowedGridBlocksMatchSolverForceAndStress)
{
    const std::unique_ptr<ModuleGint::GintInfo> grid = make_grid(8, false);
    ModuleGint::Gint::set_gint_info(grid.get());
    const int ngrid = grid->get_local_mgrid_num();
    std::vector<double> potential(ngrid);
    for (int i = 0; i < ngrid; ++i)
    {
        potential[i] = 1.0 + 0.01 * i;
    }
    const std::vector<const double *> fields = {potential.data(), potential.data()};
    hamilt::HContainer<double> up(cell, layout);
    hamilt::HContainer<double> down(cell, layout);
    fill_dm(up, 0);
    fill_dm(down, 1);
    const std::vector<hamilt::HContainer<double> *> dm = {&up, &down};
    ModuleBase::matrix solver_force(2, 3);
    ModuleBase::matrix solver_stress(3, 3);
    ModuleGint::cal_gint_fvl(2, fields, dm, true, true, &solver_force, &solver_stress);
    ASSERT_GT(std::abs(solver_force(0, 0)), 1e-5);
    ASSERT_GT(std::abs(solver_stress(0, 0)), 1e-5);

    // The explicit call must keep using the fine grid after a different
    // solver grid is registered. Only the caller's buffers contain the DM.
    const std::unique_ptr<ModuleGint::GintInfo> coarse = make_grid(4, false);
    ModuleGint::Gint::set_gint_info(coarse.get());
    hamilt::HContainer<double> grid_layout = grid->get_hr<double>();
    const int nnr = grid_layout.get_nnr();
    ASSERT_EQ(nnr, 4);
    double *workspace = grid_layout.get_wrapper();
    fill_dm(grid_layout, 0);
    const std::vector<double> up_values(workspace, workspace + nnr);
    fill_dm(grid_layout, 1);
    const std::vector<double> down_values(workspace, workspace + nnr);
    std::fill_n(workspace, nnr, 0.0);
    const std::vector<const double *> values = {up_values.data(), down_values.data()};
    ModuleBase::matrix force(2, 3);
    ModuleBase::matrix stress(3, 3);
    force(0, 0) = 1.0;
    stress(0, 0) = 2.0;
    ModuleGint::cal_gint_fvl_local(*grid, grid_layout, fields, values, true, false, &force, nullptr);
    ModuleGint::cal_gint_fvl_local(*grid, grid_layout, fields, values, false, true, nullptr, &stress);
    solver_force(0, 0) += 1.0;
    solver_stress(0, 0) += 2.0;
    for (int i = 0; i < force.nr * force.nc; ++i)
    {
        EXPECT_NEAR(force.c[i], solver_force.c[i], 1e-12) << i;
    }
    for (int i = 0; i < stress.nr * stress.nc; ++i)
    {
        EXPECT_NEAR(stress.c[i], solver_stress.c[i], 1e-12) << i;
    }
    for (int i = 0; i < nnr; ++i)
    {
        EXPECT_DOUBLE_EQ(workspace[i], 0.0);
    }
}
} // namespace

#include "gint_test_cell.h"
#include "source_hamilt/module_gint/gint_interface.h"
#include <cmath>

namespace
{
using GintFvl = gint_test::DensityMatrixTest;

TEST_F(GintFvl, BorrowedGridBlocksMatchSolverForceAndStress)
{
#ifdef __CUDA
    const bool use_gpu = gint_test::gpu_available();
#else
    const bool use_gpu = false;
#endif
    const std::unique_ptr<ModuleGint::GintInfo> grid = make_grid(8, use_gpu);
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
    std::vector<double> solver_rho(ngrid);
    double *solver_density = solver_rho.data();
    const std::vector<hamilt::HContainer<double> *> dm_up{&up};
    ModuleGint::cal_gint_rho(dm_up, 1, &solver_density, true);

    // The explicit call must keep using the fine grid after a different
    // solver grid is registered. Only the caller's buffers contain the DM.
    const std::unique_ptr<ModuleGint::GintInfo> coarse = make_grid(4, false);
    ModuleGint::Gint::set_gint_info(coarse.get());
    const hamilt::HContainer<double> shape = grid->get_hr_shape<double>(1);
    // Four single-orbital pairs, each with a single R=0 block.
    const std::vector<std::size_t> offsets{0, 1, 2, 3, 4};
    ASSERT_EQ(shape.size_atom_pairs(), 4);
    ASSERT_EQ(shape.get_nnr(), offsets.back());
    const ModuleGint::GridDmLayout dm_layout(shape, offsets);
    std::vector<double> up_values;
    std::vector<double> down_values;
    for (int ip = 0; ip < shape.size_atom_pairs(); ++ip)
    {
        const hamilt::AtomPair<double> &pair = shape.get_atom_pair(ip);
        ASSERT_EQ(pair.get_pointer(0), nullptr);
        up_values.push_back(coefficients[0][pair.get_atom_i()][pair.get_atom_j()]);
        down_values.push_back(coefficients[1][pair.get_atom_i()][pair.get_atom_j()]);
    }
    const std::vector<const double *> dm_values = {up_values.data(), down_values.data()};
    std::vector<double> rho(ngrid);
    double *density = rho.data();
    const std::vector<const double *> packed_up{up_values.data()};
    ModuleGint::cal_gint_rho_local(*grid, dm_layout, packed_up, &density, true);
    for (int i = 0; i < ngrid; ++i)
    {
        EXPECT_NEAR(rho[i], solver_rho[i], 1e-12) << i;
    }
    ModuleBase::matrix force(2, 3);
    ModuleBase::matrix stress(3, 3);
    force(0, 0) = 1.0;
    stress(0, 0) = 2.0;
    ModuleGint::cal_gint_fvl_local(*grid, dm_layout, fields, dm_values, true, false, &force, nullptr);
    ModuleGint::cal_gint_fvl_local(*grid, dm_layout, fields, dm_values, false, true, nullptr, &stress);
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
    EXPECT_EQ(shape.get_wrapper(), nullptr);
}
} // namespace

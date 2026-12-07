#include "gint_test_cell.h"
#include "source_base/constants.h"
#include "source_hamilt/module_gint/gint_dvlocal.h"
#include "source_hamilt/module_gint/gint_interface.h"
#include <array>

namespace
{
using GintDvlocal = gint_test::GridTest;

void expect_gradient(
    const hamilt::HContainer<double> &hr_layout,
    const double *dx,
    const double *dy,
    const double *dz,
    double element,
    bool full)
{
    ASSERT_EQ(hr_layout.get_nnr(), 4u);
    for (int bra = 0; bra < 2; ++bra)
    {
        for (int ket = 0; ket < 2; ++ket)
        {
            const int index = hr_layout.find_matrix_offset(bra, ket, 0, 0, 0);
            ASSERT_GE(index, 0);
            ASSERT_LT(index, 4);
            const double signed_element = ket == 0 ? -element : element;
            const double expected = (full || bra <= ket) ? signed_element : 0.0;
            EXPECT_NEAR(dx[index], expected, 1e-10);
            EXPECT_NEAR(dy[index], 0.0, 1e-10);
            EXPECT_NEAR(dz[index], 0.0, 1e-10);
        }
    }
}

TEST_F(GintDvlocal, ScalarSpinChannelsAndDirectOutputsUseTheGridVolume)
{
    for (const int side : {4, 8})
    {
        SCOPED_TRACE(side);
        const std::unique_ptr<ModuleGint::GintInfo> grid = make_grid(side, false);
        ModuleGint::Gint::set_gint_info(grid.get());
        const int ngrid = side * side * side;
        const int center = side / 2;
        const int midpoint = (center * side + center) * side + center;
        std::vector<double> potential(ngrid, 0.0);
        potential[midpoint] = 1.0;
        // Only the midpoint contributes. Both AOs have R(1)=9/16,
        // and the ket x derivatives are -3/4 and +3/4 times Y00.
        const double element = (cell.omega / ngrid) * (9.0 / 16.0) * (3.0 / 4.0) / ModuleBase::FOUR_PI;
        const hamilt::HContainer<double> hr_layout = grid->get_hr<double>();
        ASSERT_EQ(hr_layout.get_nnr(), 4u);
        for (const bool full : {false, true})
        {
            SCOPED_TRACE(full);
            std::array<std::array<double, 4>, 3> packed;
            std::array<double *, 3> dhr_values;
            for (int axis = 0; axis < 3; ++axis)
            {
                packed[axis].fill(19.0);
                dhr_values[axis] = packed[axis].data();
            }
            ModuleGint::cal_gint_dvlocal_local(*grid, potential.data(), hr_layout, dhr_values, full);
            expect_gradient(hr_layout, dhr_values[0], dhr_values[1], dhr_values[2], element, full);
            for (const int nspin : {1, 2})
            {
                SCOPED_TRACE(nspin);
                ModuleGint::Gint_dvlocal solver(potential.data(), nspin, 1, full);
                solver.cal_dvlocal();
                const double *dx = solver.get_pvdpRx()->get_wrapper();
                const double *dy = solver.get_pvdpRy()->get_wrapper();
                const double *dz = solver.get_pvdpRz()->get_wrapper();
                expect_gradient(*solver.get_pvdpRx(), dx, dy, dz, element, full);
            }
        }
    }
}
} // namespace

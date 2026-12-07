#include "gint_test_cell.h"
#include "source_base/constants.h"
#include "source_hamilt/module_gint/gint_interface.h"

namespace
{
struct SpinFields
{
    double values[2][8 * 8 * 8]{};
    double *spin_ptrs[2] = {values[0], values[1]};
};

class GintRhoTau : public gint_test::DensityMatrixTest
{
  protected:
    void check_densities(bool use_gpu, ModuleGint::GintPrecision precision)
    {
        const std::unique_ptr<ModuleGint::GintInfo> grid = make_grid(8, use_gpu);
        grid->set_exec_precision(precision);
        ModuleGint::Gint::set_gint_info(grid.get());
        hamilt::HContainer<double> up(cell, layout);
        hamilt::HContainer<double> down(cell, layout);
        fill_dm(up, 0);
        fill_dm(down, 1);
        const std::vector<hamilt::HContainer<double> *> dm = {&up, &down};

        SpinFields rho;
        SpinFields tau;
        SpinFields separate_rho;
        SpinFields separate_tau;
        ModuleGint::cal_gint_rho(dm, 2, separate_rho.spin_ptrs, true);
        ModuleGint::cal_gint_tau(dm, 2, separate_tau.spin_ptrs);
        ModuleGint::cal_gint_rho_tau(dm, 2, rho.spin_ptrs, tau.spin_ptrs);

        // R(1) = 9/16 and R'(1) = -3/4. The off-diagonal DM term has
        // opposite signs in rho and tau at this point between the two atoms.
        const int midpoint = (4 * 8 + 4) * 8 + 4;
        const double phi_squared = (9.0 / 16.0) * (9.0 / 16.0) / ModuleBase::FOUR_PI;
        const double gradient_squared = (3.0 / 4.0) * (3.0 / 4.0) / ModuleBase::FOUR_PI;
        for (int spin = 0; spin < 2; ++spin)
        {
            SCOPED_TRACE(spin);
            const double diagonal = coefficients[spin][0][0] + coefficients[spin][1][1];
            const double cross = 2.0 * coefficients[spin][0][1];
            const double expected_rho = (diagonal + cross) * phi_squared;
            const double expected_tau = (diagonal - cross) * gradient_squared;
            EXPECT_NEAR(rho.values[spin][midpoint], expected_rho, 1e-8);
            EXPECT_NEAR(tau.values[spin][midpoint], expected_tau, 1e-10);
            for (int i = 0; i < grid->get_local_mgrid_num(); ++i)
            {
                EXPECT_NEAR(rho.values[spin][i], separate_rho.values[spin][i], 1e-12) << i;
                EXPECT_NEAR(tau.values[spin][i], separate_tau.values[spin][i], 1e-12) << i;
            }
        }
    }
};

TEST_F(GintRhoTau, Fp64MatchesSeparateCalls) { check_densities(false, ModuleGint::GintPrecision::fp64); }

TEST_F(GintRhoTau, Fp32RhoWithFp64TauMatchesSeparateCalls) { check_densities(false, ModuleGint::GintPrecision::fp32); }

#ifdef __CUDA
TEST_F(GintRhoTau, CudaMatchesSeparateCallsInBothPrecisions)
{
    if (!gint_test::gpu_available())
    {
        GTEST_SKIP() << "A CUDA device is required on each rank";
    }
    check_densities(true, ModuleGint::GintPrecision::fp64);
    check_densities(true, ModuleGint::GintPrecision::fp32);
}
#endif
} // namespace

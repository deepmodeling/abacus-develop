#include "gtest/gtest.h"

#include "source_basis/module_pw/pw_basis.h"
#include "source_estate/module_dm/dmr_mixing_driver.h"
#include "source_hamilt/module_xc/xc_functional.h"

#include <functional>

int XC_Functional::func_type = 1;
bool XC_Functional::ked_flag = false;

namespace
{
template <typename TK>
void check_mixing_driver()
{
    Parallel_Orbitals orbitals;
    orbitals.para_2d().set_serial(1, 1);
    module_dm::DensityMatrix<TK, double> dm(&orbitals, 2);
    const int atom_begin[] = {0, 1};
    for (int spin = 0; spin < 2; ++spin)
    {
        hamilt::HContainer<double> *container = new hamilt::HContainer<double>(1);
        const hamilt::AtomPair<double> pair(0, 0, atom_begin, atom_begin, 1);
        container->insert_pair(pair);
        container->allocate(nullptr, true);
        dm.get_dmr_vec().push_back(container);
    }
    ModulePW::PW_Basis grid;
    grid.nrxx = 1;
    grid.npw = 1;
    double omega = 1.0;
    double tpiba = 1.0;
    MixingConfig cfg{};
    cfg.mixing_mode = "plain";
    cfg.mixing_beta = 0.5;
    cfg.mixing_beta_mag = 0.25;
    cfg.mixing_ndim = 4;
    cfg.nspin = 2;
    cfg.scf_thr_type = 2;
    cfg.scf_nmax = 100;
    cfg.mixing_dmr = true;
    Charge_Mixing charge;
    charge.set_mixing(cfg, &grid, &grid, omega, tpiba);
    charge.init_mixing();
    module_dm::prepare_mixing_dmr(dm, charge, false, 0.01, true);
    EXPECT_EQ(charge.get_dmr_mdata().length, 0u);
    module_dm::prepare_mixing_dmr(dm, charge, true, 0.01, false);
    EXPECT_EQ(charge.get_dmr_mdata().length, 0u);
    module_dm::prepare_mixing_dmr(dm, charge, true, 0.01, true);
    EXPECT_EQ(charge.get_dmr_mdata().length, 2u);
    dm.get_dmr_ptr(1)->get_wrapper()[0] = 2.0;
    module_dm::prepare_mixing_dmr(dm, charge, false, 0.01, true);
    EXPECT_TRUE(dm.get_dmr_save().empty()); // Before the first restart.
    charge.mixing_restart_count = 1;
    module_dm::prepare_mixing_dmr(dm, charge, false, 0.01, false);
    module_dm::prepare_mixing_dmr(dm, charge, false, 0.0, true);
    EXPECT_TRUE(dm.get_dmr_save().empty());
    module_dm::prepare_mixing_dmr(dm, charge, false, 0.01, true);
    ASSERT_EQ(dm.get_dmr_save().size(), 2u);
    EXPECT_DOUBLE_EQ(dm.get_dmr_save()[0][0], 2.0);
    dm.get_dmr_ptr(1)->get_wrapper()[0] = 6.0;
    dm.get_dmr_ptr(2)->get_wrapper()[0] = 2.0;
    module_dm::finish_mixing_dmr(dm, charge, 0.01, true); // Equal history: skip.
    EXPECT_DOUBLE_EQ(dm.get_dmr_ptr(1)->get_wrapper()[0], 6.0);

    Base_Mixing::Mixing_Data &rho = charge.get_rho_mdata();
    const double input[] = {0.0, 0.0};
    double output[] = {1.0, 2.0};
    const std::function<double(double *, double *)> dot = [](double *a, double *b)
    { return a[0] * b[0] + a[1] * b[1]; };
    charge.get_mixing()->push_data(rho, input, output, nullptr, true);
    charge.get_mixing()->cal_coef(rho, dot);
    module_dm::finish_mixing_dmr(dm, charge, 0.0, true);
    module_dm::finish_mixing_dmr(dm, charge, 0.01, false);
    EXPECT_EQ(charge.get_dmr_mdata().ndim_history, 0);
    module_dm::finish_mixing_dmr(dm, charge, 0.01, true);
    EXPECT_DOUBLE_EQ(dm.get_dmr_ptr(1)->get_wrapper()[0], 3.75);
    EXPECT_DOUBLE_EQ(dm.get_dmr_ptr(2)->get_wrapper()[0], 1.25);
    EXPECT_DOUBLE_EQ(dm.get_dmr_save()[0][0], 2.0);
    EXPECT_TRUE(charge.has_equal_history(charge.get_dmr_mdata()));
    module_dm::finish_mixing_dmr(dm, charge, 0.01, true); // Do not consume coefficients twice.
    EXPECT_DOUBLE_EQ(dm.get_dmr_ptr(1)->get_wrapper()[0], 3.75);

    charge.get_mixing()->push_data(rho, input, output, nullptr, true);
    charge.get_mixing()->push_data(rho, input, output, nullptr, true);
    module_dm::finish_mixing_dmr(dm, charge, 0.01, true); // Invalid gap: warn and preserve buffers/history.
    EXPECT_DOUBLE_EQ(dm.get_dmr_ptr(1)->get_wrapper()[0], 3.75);
    EXPECT_EQ(charge.get_dmr_mdata().ndim_history, 1);
    charge.mix_reset();
    EXPECT_TRUE(charge.has_equal_history(charge.get_dmr_mdata()));
    EXPECT_EQ(rho.ndim_history, 0);
    EXPECT_EQ(charge.get_dmr_mdata().ndim_history, 0);
    module_dm::prepare_mixing_dmr(dm, charge, true, 0.01, true);
    EXPECT_EQ(charge.get_dmr_mdata().length, 2u);
    module_dm::finish_mixing_dmr(dm, charge, 0.01, true);
    EXPECT_DOUBLE_EQ(dm.get_dmr_ptr(1)->get_wrapper()[0], 3.75);
}
} // namespace

TEST(DmrMixingDriver, GammaHistoryAndRestartGates) { check_mixing_driver<double>(); }

TEST(DmrMixingDriver, MultiKHistoryAndRestartGates) { check_mixing_driver<std::complex<double>>(); }

#include "source_estate/mixing_driver.h"
#include "source_hamilt/module_xc/xc_functional.h"
#include "gtest/gtest.h"

#include <functional>
#include <sstream>
#include <vector>

int XC_Functional::func_type = 1;
bool XC_Functional::ked_flag = false;

class MixingDriverTest : public testing::Test
{
  protected:
    ModulePW::PW_Basis grid;
    Charge_Mixing chgmix;
    UnitCell cell;
    OccupationMatrix occupation;
    OccMatMixer mixer;
    const std::vector<int> channels = {0};
    const std::vector<int> offsets = {0};
    std::vector<double> current_u = {0.0};
    const std::vector<double> target_u = {0.005};
    Input_para inp;
    std::ostringstream notice;
    double omega = 1.0;
    double tpiba = 1.0;

    void SetUp() override
    {
        grid.nrxx = 2;
        grid.npw = 2;
        MixingConfig cfg{};
        cfg.mixing_mode = "pulay";
        cfg.mixing_beta = 0.5;
        cfg.mixing_beta_mag = 0.25;
        cfg.mixing_ndim = 4;
        cfg.nspin = 2;
        cfg.scf_thr_type = 2;
        cfg.scf_nmax = 20;
        chgmix.set_mixing(cfg, &grid, &grid, omega, tpiba);
        inp.dft_plus_u = 0;
        inp.mixing_restart = 0.01;
        inp.mixing_dmr = true;
        inp.scf_nmax = 20;

        cell.ntype = 1;
        cell.nat = 1;
        cell.atoms = new Atom[1];
        cell.set_atom_flag = true;
        cell.atoms[0].na = 1;
        cell.atoms[0].nwl = 0;
        cell.atoms[0].l_nchi = {1};
        cell.iat2it = {0};
        cell.itia2iat.create(1, 1);
        cell.itia2iat(0, 0) = 0;
        occupation.init(cell, channels, 2, 1);
        mixer.init(&cell, &channels, &offsets, 2);
    }

    void prepare_pw(const int iter, const bool allow_advance)
    {
        const occupation_mixing::State occ{0, channels, occupation, &mixer};
        const u_ramping::State ramp{current_u, target_u, 0.002, false};
        mixing_driver::prepare_mixing_pw(iter, 0, 20, cell, chgmix, occ, ramp, allow_advance, inp, notice);
    }
};

TEST_F(MixingDriverTest, PwChargeRestartsAndResetsScfHistoryWithoutDftu)
{
    prepare_pw(1, false);
    EXPECT_EQ(chgmix.mixing_restart_step, 21);
    EXPECT_EQ(chgmix.mixing_restart_count, 0);
    for (int iter = 2; iter < 5; ++iter)
    {
        chgmix.mixing_restart_step = iter;
        prepare_pw(iter, true);
        EXPECT_EQ(chgmix.mixing_restart_count, iter - 1);
    }
    prepare_pw(1, true);
    EXPECT_EQ(chgmix.mixing_restart_count, 0);
    EXPECT_EQ(chgmix.mixing_restart_step, 21);
    EXPECT_DOUBLE_EQ(current_u[0], 0.0);
    EXPECT_TRUE(notice.str().empty());
}

TEST_F(MixingDriverTest, PwPreparationInitializesOccupationHistoryAndSavesInput)
{
    inp.dft_plus_u = 1;
    prepare_pw(1, true);
    EXPECT_EQ(chgmix.get_uom_mdata().length, 2u);
    EXPECT_EQ(chgmix.get_uom_mdata().ndim_history, 0);
    occupation.mat(0, 0, 0).c[0] = 0.6;
    prepare_pw(2, true);
    EXPECT_DOUBLE_EQ(occupation.data_save()[0][0][0].c[0], 0.6);
    EXPECT_DOUBLE_EQ(mixer.uom_save()[0], 0.6);
    EXPECT_EQ(chgmix.get_uom_mdata().ndim_history, 0);
}

TEST_F(MixingDriverTest, PwDeltaSpinBlocksUAdvanceButRearmsRestartUntilTarget)
{
    inp.dft_plus_u = 1;
    prepare_pw(1, true);
    chgmix.mixing_restart_step = 2;
    prepare_pw(2, false);
    EXPECT_EQ(chgmix.mixing_restart_count, 1);
    EXPECT_EQ(chgmix.mixing_restart_step, 21);
    EXPECT_DOUBLE_EQ(current_u[0], 0.0);

    chgmix.mixing_restart_step = 3;
    prepare_pw(3, true);
    EXPECT_DOUBLE_EQ(current_u[0], 0.002);
    EXPECT_EQ(chgmix.mixing_restart_step, 21);
    chgmix.mixing_restart_step = 4;
    prepare_pw(4, true);
    EXPECT_DOUBLE_EQ(current_u[0], 0.004);
    EXPECT_EQ(chgmix.mixing_restart_step, 21);
    chgmix.mixing_restart_step = 5;
    prepare_pw(5, true);
    EXPECT_DOUBLE_EQ(current_u[0], 0.005);
    EXPECT_EQ(chgmix.mixing_restart_step, 5);
    EXPECT_EQ(chgmix.mixing_restart_count, 4);

    // An ionic rerun resets restart counters but retains the actual physical U.
    prepare_pw(1, true);
    EXPECT_EQ(chgmix.mixing_restart_count, 0);
    EXPECT_DOUBLE_EQ(current_u[0], 0.005);
}

#ifdef __LCAO
TEST_F(MixingDriverTest, LcaoFirstRestartSavesInputAndFinishHonorsIterationGates)
{
    Parallel_Orbitals orbitals;
    orbitals.para_2d().set_serial(1, 1);
    module_dm::DensityMatrix<double, double> dm(&orbitals, 2);
    const int atom_begin[] = {0, 1};
    for (int spin = 0; spin < 2; ++spin)
    {
        hamilt::HContainer<double> *container = new hamilt::HContainer<double>(1);
        const hamilt::AtomPair<double> pair(0, 0, atom_begin, atom_begin, 1);
        container->insert_pair(pair);
        container->allocate(nullptr, true);
        container->get_wrapper()[0] = spin + 2.0;
        dm.get_dmr_vec().push_back(container);
    }
    chgmix.init_mixing(); // LCAO normally allocates charge history before SCF.
    inp.dft_plus_u = 1;
    const u_ramping::State ramp{current_u, target_u, 0.002, false};
    mixing_driver::prepare_mixing_lcao(1, 20, chgmix, dm, ramp, inp, notice);
    EXPECT_EQ(chgmix.mixing_restart_count, 0);
    EXPECT_DOUBLE_EQ(current_u[0], 0.0);
    EXPECT_TRUE(dm.get_dmr_save().empty());
    chgmix.mixing_restart_step = 2;
    mixing_driver::prepare_mixing_lcao(2, 20, chgmix, dm, ramp, inp, notice);
    EXPECT_DOUBLE_EQ(current_u[0], 0.002);
    EXPECT_EQ(chgmix.mixing_restart_step, 21);
    ASSERT_EQ(chgmix.mixing_restart_count, 1);
    ASSERT_EQ(dm.get_dmr_save().size(), 2u);
    EXPECT_DOUBLE_EQ(dm.get_dmr_save()[0][0], 2.0);

    Base_Mixing::Mixing_Data &rho = chgmix.get_rho_mdata();
    const double input[] = {0.0, 0.0, 0.0, 0.0};
    double output[] = {1.0, 2.0, 3.0, 4.0};
    const std::function<double(double *, double *)> dot = [](double *a, double *b)
    { return a[0] * b[0] + a[1] * b[1] + a[2] * b[2] + a[3] * b[3]; };
    chgmix.get_mixing()->push_data(rho, input, output, nullptr, true);
    chgmix.get_mixing()->cal_coef(rho, dot);
    dm.get_dmr_ptr(1)->get_wrapper()[0] = 6.0;
    mixing_driver::finish_mixing_lcao(20, 20, false, chgmix, dm, inp);
    mixing_driver::finish_mixing_lcao(2, 20, true, chgmix, dm, inp);
    EXPECT_EQ(chgmix.get_dmr_mdata().ndim_history, 0);
    EXPECT_DOUBLE_EQ(dm.get_dmr_ptr(1)->get_wrapper()[0], 6.0);
    mixing_driver::finish_mixing_lcao(2, 20, false, chgmix, dm, inp);
    // Numeric mixing and once-only history consumption belong to the DMR driver tests.
    EXPECT_NE(dm.get_dmr_ptr(1)->get_wrapper()[0], 6.0);
}
#endif

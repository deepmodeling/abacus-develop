#include "source_estate/mixing_driver.h"
#include "source_estate/module_charge/chg_routine.h"
#include "source_hamilt/module_xc/xc_functional.h"
#include "gtest/gtest.h"

#include <functional>

int XC_Functional::func_type = 1;
bool XC_Functional::ked_flag = false;

class MixingDriverTest : public testing::Test
{
  protected:
    ModulePW::PW_Basis grid;
    Charge charge;
    Charge_Mixing chgmix;
    UnitCell cell;
    Plus_U_Base dftu;
    Input_para inp;
    double omega = 1.0;
    double tpiba = 1.0;

    void SetUp() override
    {
        grid.nrxx = 2;
        grid.npw = 2;
        charge.set_rhopw(&grid);
        charge.allocate(2, true, true, 0);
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
        for (int spin = 0; spin < 2; ++spin)
        {
            for (int i = 0; i < grid.nrxx; ++i)
            {
                charge.rho[spin][i] = 10 * spin + i + 1;
                charge.kin_r[spin][i] = 100 * spin + i + 1;
            }
        }
    }

    void check_charge_input()
    {
        for (int spin = 0; spin < 2; ++spin)
        {
            for (int i = 0; i < grid.nrxx; ++i)
            {
                EXPECT_DOUBLE_EQ(charge.rho_save[spin][i], charge.rho[spin][i]);
                EXPECT_DOUBLE_EQ(charge.kin_r_save[spin][i], charge.kin_r[spin][i]);
            }
        }
    }
};

TEST_F(MixingDriverTest, PwChargeSnapshotsRestartsAndDeltaSpinPolicy)
{
    EXPECT_FALSE(mixing_driver::MixingStatus().uramping_enabled);
    mixing_driver::MixingStatus status = mixing_driver::prepare_mixing_pw(
        1, 0, 20, cell, charge, chgmix, dftu, false, inp);
    EXPECT_FALSE(status.restarted);
    EXPECT_FALSE(status.allow_u_advance);
    EXPECT_TRUE(status.uramping_enabled);
    EXPECT_EQ(chgmix.mixing_restart_step, 21);
    EXPECT_EQ(chgmix.mixing_restart_count, 0);
    check_charge_input();

    // Match the original charge scheduler across several restarts and an SCF rerun.
    Charge_Mixing legacy;
    legacy.set_mixing(chgmix.get_mixing_config(), &grid, &grid, omega, tpiba);
    module_charge::chgmixing_ks_pw(1, 20, &legacy, inp);
    for (int iter = 2; iter < 5; ++iter)
    {
        chgmix.mixing_restart_step = iter;
        legacy.mixing_restart_step = iter;
        charge.rho[0][0] += 0.5;
        const bool old_restart = module_charge::chgmixing_ks_pw(iter, 20, &legacy, inp);
        status = mixing_driver::prepare_mixing_pw(iter, 0, 20, cell, charge, chgmix, dftu, true, inp);
        EXPECT_EQ(status.restarted, old_restart);
        EXPECT_EQ(chgmix.mixing_restart_count, legacy.mixing_restart_count);
        EXPECT_EQ(chgmix.get_rho_mdata().ndim_history, legacy.get_rho_mdata().ndim_history);
        EXPECT_EQ(chgmix.get_rho_mdata().length, legacy.get_rho_mdata().length);
        check_charge_input();
    }
    status = mixing_driver::prepare_mixing_pw(1, 0, 20, cell, charge, chgmix, dftu, true, inp);
    EXPECT_FALSE(status.restarted);
    EXPECT_EQ(chgmix.mixing_restart_count, 0);
    EXPECT_EQ(chgmix.mixing_restart_step, 21);
}

TEST_F(MixingDriverTest, PwPreparationInitializesOccupationHistoryAndSavesInput)
{
    cell.ntype = 1;
    cell.nat = 1;
    cell.atoms = new Atom[1];
    cell.atoms[0].na = 1;
    cell.atoms[0].nwl = 0;
    cell.atoms[0].l_nchi = {1};
    cell.iat2it = {0};
    cell.itia2iat.create(1, 1);
    cell.itia2iat(0, 0) = 0;
    const std::vector<int> channels = {0};
    const std::vector<double> hubbard_u = {4.0};
    dftu.init_base(cell, 1, 2, channels, false, 0.5, "", "", "none", "cpu",
                   hubbard_u, 0.0, 0, 1, DFTU_BASE::SOC_LAYOUT_PAULI);
    inp.dft_plus_u = 1;
    mixing_driver::prepare_mixing_pw(1, 0, 20, cell, charge, chgmix, dftu, true, inp);
    EXPECT_EQ(chgmix.get_uom_mdata().length, 2u);
    EXPECT_EQ(chgmix.get_uom_mdata().ndim_history, 0);
    dftu.occmat().mat(0, 0, 0).c[0] = 0.6;
    mixing_driver::prepare_mixing_pw(2, 0, 20, cell, charge, chgmix, dftu, true, inp);
    EXPECT_DOUBLE_EQ(dftu.occmat().data_save()[0][0][0].c[0], 0.6);
    EXPECT_DOUBLE_EQ(dftu.occ_mixer().uom_save()[0], 0.6);
    EXPECT_EQ(chgmix.get_uom_mdata().ndim_history, 0);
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
    mixing_driver::MixingStatus status =
        mixing_driver::prepare_mixing_lcao(1, 20, charge, chgmix, dm, inp);
    EXPECT_FALSE(status.restarted);
    EXPECT_TRUE(status.allow_u_advance);
    EXPECT_TRUE(dm.get_dmr_save().empty());
    check_charge_input();
    chgmix.mixing_restart_step = 2;
    status = mixing_driver::prepare_mixing_lcao(2, 20, charge, chgmix, dm, inp);
    ASSERT_TRUE(status.restarted);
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
    EXPECT_TRUE(chgmix.has_equal_history(chgmix.get_dmr_mdata()));
    const double mixed = dm.get_dmr_ptr(1)->get_wrapper()[0];
    mixing_driver::finish_mixing_lcao(2, 20, false, chgmix, dm, inp);
    EXPECT_DOUBLE_EQ(dm.get_dmr_ptr(1)->get_wrapper()[0], mixed);
}
#endif

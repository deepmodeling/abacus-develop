#include "chg_mix_test_fixture.h"

#include <functional>

namespace
{
void push_charge_update(Charge_Mixing &cm, const std::vector<double> &output)
{
    Base_Mixing::Mixing_Data &rho = cm.get_rho_mdata();
    const std::vector<double> input(rho.length, 0.0);
    cm.get_mixing()->push_data(rho, input.data(), output.data(), nullptr, true);
    const std::size_t length = rho.length;
    const std::function<double(double *, double *)> inner_product = [length](double *lhs, double *rhs)
    {
        double result = 0.0;
        for (std::size_t i = 0; i < length; ++i)
        {
            result += lhs[i] * rhs[i];
        }
        return result;
    };
    cm.get_mixing()->cal_coef(rho, inner_product);
}

} // namespace

// A model change (SCCS delayed start) raises drho; the oscillation check must
// not compare it with the drho of the old model.
TEST_F(ChargeMixingTest, ModelChangeRestartsTheOscillationWindow)
{
    const int scf_nmax = 20;
    cfg.scf_nmax = scf_nmax;
    Charge_Mixing plain;
    Charge_Mixing restarted;
    plain.set_mixing(make_cfg(), &pw_basis, &pw_basis, ucell.omega, ucell.tpiba);
    restarted.set_mixing(make_cfg(), &pw_basis, &pw_basis, ucell.omega, ucell.tpiba);
    plain.init_mixing();
    restarted.init_mixing();
    const int scf_os_ndim = 3;
    const double scf_os_thr = -0.05;
    const int model_change = 6;
    // Steady decrease, a jump when the new model starts, then a steady decrease.
    const double drho[9] = {1e-2, 3e-3, 9e-4, 2.7e-4, 8.1e-5, 2.43e-5, 1e-2, 5e-3, 2.5e-3};
    for (int iter = 1; iter <= 9; ++iter)
    {
        if (iter == model_change)
        {
            restarted.restart_for_new_model(iter);
        }
        const double residual = drho[iter - 1];
        const bool plain_oscillates = plain.if_scf_oscillate(iter, residual, scf_os_ndim, scf_os_thr);
        const bool restarted_oscillates = restarted.if_scf_oscillate(iter, residual, scf_os_ndim, scf_os_thr);
        EXPECT_FALSE(restarted_oscillates) << "iteration " << iter;
        if (iter == model_change + 1)
        {
            EXPECT_TRUE(plain_oscillates);
        }
    }
    EXPECT_EQ(restarted.mixing_restart_last, model_change);
}

TEST_F(ChargeMixingTest, RearmingRestartPreservesCountersAndResidualHistory)
{
    const int iter_limit = 12;
    cfg.scf_nmax = iter_limit;
    Charge_Mixing charge_mixing;
    charge_mixing.set_mixing(make_cfg(), &pw_basis, &pw_basis, ucell.omega, ucell.tpiba);
    charge_mixing.mixing_restart_count = 2;
    charge_mixing.mixing_restart_last = 1;
    charge_mixing.mixing_restart_step = 4;

    // Store a flat residual history. It must still detect stagnation after rearming.
    const int window = 3;
    const double threshold = -0.05;
    charge_mixing.if_scf_oscillate(2, 0.1, window, threshold);
    charge_mixing.if_scf_oscillate(3, 0.1, window, threshold);
    charge_mixing.rearm_mixing_restart(iter_limit);

    EXPECT_EQ(charge_mixing.mixing_restart_step, iter_limit + 1);
    EXPECT_EQ(charge_mixing.mixing_restart_count, 2);
    EXPECT_EQ(charge_mixing.mixing_restart_last, 1);
    EXPECT_TRUE(charge_mixing.if_scf_oscillate(4, 0.1, window, threshold));
}

TEST_F(ChargeMixingTest, SharedHistoriesFollowCoefficientsAndRestarts)
{
    cfg.mixing_mode = "pulay";
    cfg.scf_thr_type = 2;
    cfg.mixing_tau = true;
    Charge_Mixing cm;
    cm.set_mixing(cfg, &pw_basis, &pw_basis, ucell.omega, ucell.tpiba);
    cm.init_mixing();
    Base_Mixing::Mixing_Data &rho = cm.get_rho_mdata();
    Base_Mixing::Mixing_Data *auxiliary[] = {&cm.get_tau_mdata(), &cm.get_dmr_mdata(), &cm.get_uom_mdata()};
    cm.get_mixing()->init_mixing_data(cm.get_dmr_mdata(), 4, sizeof(double));
    cm.get_mixing()->init_mixing_data(cm.get_uom_mdata(), 4, sizeof(double));
    std::vector<double> rho_out(rho.length, 0.0);
    ASSERT_GE(rho_out.size(), 2);

    for (int cycle = 0; cycle < 4; ++cycle)
    {
        if (cycle == 1)
        {
            cm.mix_reset();
        }
        if (cycle == 2)
        {
            cm.init_mixing();
        }
        if (cycle == 3)
        {
            cm.restart_for_new_model(3);
        }
        ASSERT_EQ(rho.ndim_history, 0);
        ASSERT_EQ(rho.ndim_use, 0);
        EXPECT_EQ(rho.start, -1);
        for (Base_Mixing::Mixing_Data *history : auxiliary)
        {
            EXPECT_EQ(history->ndim_history, 0);
            EXPECT_EQ(history->ndim_use, 0);
            EXPECT_EQ(history->start, -1);
            EXPECT_TRUE(cm.has_equal_history(*history));
            EXPECT_FALSE(cm.has_fresh_coefficients(*history));
        }

        // Orthogonal, equal-norm charge residuals give Pulay weights 1/2, 1/2.
        // Each reset must first recover a single-vector step, then this blend.
        for (int step = 0; step < 2; ++step)
        {
            rho_out[0] = 1.0;
            rho_out[1] = 1.0 - 2.0 * step;
            push_charge_update(cm, rho_out);
            EXPECT_EQ(rho.ndim_use, step + 1);
            for (Base_Mixing::Mixing_Data *history : auxiliary)
            {
                ASSERT_TRUE(cm.has_fresh_coefficients(*history));
                EXPECT_FALSE(cm.has_equal_history(*history));
                const std::vector<double> input(history->length, 1.0);
                std::vector<double> output(history->length);
                for (std::size_t i = 0; i < output.size(); ++i)
                {
                    output[i] = 2.0 + 2.0 * step + i;
                }
                cm.get_mixing()->push_data(*history, input.data(), output.data(), nullptr, false);
                cm.get_mixing()->mix_data(*history, output.data());
                for (std::size_t i = 0; i < output.size(); ++i)
                {
                    EXPECT_NEAR(output[i], 1.0 + cfg.mixing_beta * (1.0 + step + i), 1e-12);
                }
                EXPECT_EQ(history->ndim_use, step + 1);
                EXPECT_FALSE(cm.has_fresh_coefficients(*history)); // Already consumed.
                EXPECT_TRUE(cm.has_equal_history(*history));
            }
        }

        // An invalid gap grants no permission; the next cycle resets it.
        rho.push(rho_out.data());
        rho.push(rho_out.data());
        for (Base_Mixing::Mixing_Data *history : auxiliary)
        {
            EXPECT_FALSE(cm.has_fresh_coefficients(*history));
            EXPECT_FALSE(cm.has_equal_history(*history));
        }
    }
    EXPECT_EQ(cm.mixing_restart_last, 3);
}

TEST_F(ChargeMixingTest, SCFOscillationTest)
{
    Charge_Mixing CMtest;
    int scf_nmax = 20;
    // if_scf_oscillate sizes _drho_history from cfg_.scf_nmax, so cfg_ must
    // be populated before the loop; a default-constructed cfg_ leaves it 0.
    cfg.scf_nmax = scf_nmax;
    CMtest.set_mixing(make_cfg(), &pw_basis, &pw_basis, ucell.omega, ucell.tpiba);
    int scf_os_ndim = 3;
    double scf_os_thr = -0.05;
    bool scf_oscillate = false;
    std::vector<double> drho(scf_nmax, 0.0);
    std::vector<bool> scf_oscillate_ref(scf_nmax, false);
    drho = {6.83639633652e-05, 4.93523029235e-05, 3.59230097735e-05, 2.68356403913e-05, 2.17490806464e-05,
        2.14231642508e-05, 1.67507494811e-05, 1.53575889539e-05, 1.26504511554e-05, 1.04762016224e-05,
        8.10000162918e-06, 7.66427917682e-06, 6.70112820094e-06, 5.68594436664e-06, 4.80120233733e-06,
        4.86519757184e-06, 4.37855804356e-06, 4.29922703412e-06, 4.36398486331e-06, 4.94224615955e-06};
    scf_oscillate_ref = {false, false, false, false, false, true, false, false, false, false, false, false, true, false,
        false, true, true, true, true, true};
    for (int i = 1; i <= scf_nmax; ++i)
    {
        scf_oscillate = CMtest.if_scf_oscillate(i, drho[i - 1], scf_os_ndim, scf_os_thr);
        EXPECT_EQ(scf_oscillate, scf_oscillate_ref[i - 1]);
    }
}

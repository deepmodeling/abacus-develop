#include "gtest/gtest.h"

#include "source_base/matrix3.h"
#include "source_basis/module_pw/pw_basis.h"
#include "source_base/module_mixing/mixing.h"
#include "source_base/module_mixing/plain_mixing.h"
#include "source_cell/magnetism.h"
#include "source_estate/module_charge/charge.h"
#include "source_estate/module_charge/chg_tau.h"

#include <complex>
#include <functional>
#include <utility>
#include <vector>

// charge.cpp references Magnetism; provide a lightweight stub.
Magnetism::Magnetism()
{
    this->tot_mag = 0.0;
    this->abs_mag = 0.0;
}
Magnetism::~Magnetism()
{
}

/************************************************
 *  unit test of module_charge/chg_tau.cpp
 ***********************************************/

/**
 * - Tested Functions:
 *   - mix_tau_recip: mixes the kinetic-energy density in reciprocal space.
 *     Covered:
 *       - null pointer abort paths (chr, rhopw, rhodpw, mixing).
 *       - nspin < 1 abort.
 *       - double_grid with null mixing_highf abort.
 *       - non-double-grid plain mixing value for nspin=1.
 */

class ChgTauTest : public ::testing::Test
{
  protected:
    ModulePW::PW_Basis pw_basis;
    Charge charge;
    MixingConfig cfg{};

    void SetUp() override
    {
        cfg.nspin = 1;
        cfg.mixing_beta = 0.5;
        cfg.mixing_beta_mag = 0.5;
        pw_basis.initgrids(4, ModuleBase::Matrix3(1, 0, 0, 0, 1, 0, 0, 0, 1), 20);
        pw_basis.initparameters(false, 20);
        pw_basis.setuptransform();
        pw_basis.collect_local_pw();
    }

    void setup_charge(int nspin)
    {
        charge.set_rhopw(&pw_basis);
        const bool kin_den = true;
        const bool meta_gga = false;
        charge.allocate(nspin, kin_den, meta_gga, 0);
    }
};

TEST_F(ChgTauTest, NullChrAborts)
{
    Base_Mixing::Plain_Mixing mixing;
    Base_Mixing::Mixing_Data mdata;
    EXPECT_DEATH(module_charge::detail::mix_tau_recip(
                     nullptr, cfg, &pw_basis, &pw_basis, &mixing, mdata, nullptr),
                 "");
}

TEST_F(ChgTauTest, NullGridAborts)
{
    setup_charge(1);
    Base_Mixing::Plain_Mixing mixing;
    Base_Mixing::Mixing_Data mdata;
    EXPECT_DEATH(module_charge::detail::mix_tau_recip(
                     &charge, cfg, nullptr, &pw_basis, &mixing, mdata, nullptr),
                 "");
}

TEST_F(ChgTauTest, NullMixingAborts)
{
    setup_charge(1);
    Base_Mixing::Mixing_Data mdata;
    EXPECT_DEATH(module_charge::detail::mix_tau_recip(
                     &charge, cfg, &pw_basis, &pw_basis, nullptr, mdata, nullptr),
                 "");
}

TEST_F(ChgTauTest, BadNspinAborts)
{
    setup_charge(1);
    cfg.nspin = 0;
    Base_Mixing::Plain_Mixing mixing;
    Base_Mixing::Mixing_Data mdata;
    EXPECT_DEATH(module_charge::detail::mix_tau_recip(
                     &charge, cfg, &pw_basis, &pw_basis, &mixing, mdata, nullptr),
                 "");
}

TEST_F(ChgTauTest, DoubleGridWithoutHighfAborts)
{
    cfg.double_grid = true;
    setup_charge(1);
    Base_Mixing::Plain_Mixing mixing;
    Base_Mixing::Mixing_Data mdata;
    EXPECT_DEATH(module_charge::detail::mix_tau_recip(
                     &charge, cfg, &pw_basis, &pw_basis, &mixing, mdata, nullptr),
                 "");
}

TEST_F(ChgTauTest, NonDoubleGridPlainMixingValue)
{
    const int nspin = 1;
    setup_charge(nspin);
    Base_Mixing::Plain_Mixing mixing(0.5);
    Base_Mixing::Mixing_Data mdata;
    mixing.init_mixing_data(mdata, pw_basis.npw, sizeof(std::complex<double>));

    // uniform kinetic densities
    for (int ir = 0; ir < pw_basis.nrxx; ++ir)
    {
        charge.kin_r_save[0][ir] = 2.0;
        charge.kin_r[0][ir] = 3.0;
    }

    module_charge::detail::mix_tau_recip(
        &charge, cfg, &pw_basis, &pw_basis, &mixing, mdata, nullptr);

    // after plain mixing: out = in + beta * (out - in) = 2 + 0.5*(3-2) = 2.5
    for (int ir = 0; ir < pw_basis.nrxx; ++ir)
    {
        EXPECT_NEAR(charge.kin_r[0][ir], 2.5, 1e-6);
    }
}

TEST(Tb09TauStep, SpinStepIsIdenticalInCollinearAndPauliRepresentations)
{
    double initial[2] = {3.0, 1.0};
    double residual[2] = {0.6, -0.2};
    double spin[2];
    std::function<void(double *, const double *, const double *)> step =
        module_charge::detail::tau_spin_step<double>(2, 1, 0.3, 0.05);
    step(spin, initial, residual);
    double initial_pauli[4] = {4.0, 0.0, 0.0, 2.0};
    double residual_pauli[4] = {0.4, 0.0, 0.0, 0.8};
    double pauli[4];
    std::function<void(double *, const double *, const double *)> vector_step =
        module_charge::detail::tau_spin_step<double>(4, 1, 0.3, 0.05);
    vector_step(pauli, initial_pauli, residual_pauli);
    EXPECT_NEAR(spin[0] + spin[1], pauli[0], 1.e-14);
    EXPECT_NEAR(spin[0] - spin[1], pauli[3], 1.e-14);
    EXPECT_NEAR(pauli[3], 2.04, 1.e-14);
}

TEST(Tb09TauStep, RotationPreservesMagneticDampingInReciprocalSpace)
{
    using Value = std::complex<double>;
    Value start[4] = {};
    Value residual[4] = {{1., -2.}, {0., 0.}, {0., 0.}, {-2., 1.}};
    Value mixed_pauli_tau[4];
    std::function<void(Value *, const Value *, const Value *)> step =
        module_charge::detail::tau_spin_step<Value>(4, 1, 0.3, 0.05);
    step(mixed_pauli_tau, start, residual);
    const Value axial = mixed_pauli_tau[3];
    std::swap(residual[1], residual[3]);
    step(mixed_pauli_tau, start, residual);
    EXPECT_EQ(mixed_pauli_tau[1], axial);
    EXPECT_EQ(mixed_pauli_tau[3], Value());
    EXPECT_EQ(mixed_pauli_tau[0], 0.3 * residual[0]);
}

TEST_F(ChgTauTest, MagneticMixingDoesNotRequireCoreTables)
{
    setup_charge(2);
    ASSERT_TRUE(charge.tb09_core_tau.empty());
    cfg.nspin = 2;
    cfg.mix_spin_tau = true;
    cfg.mixing_beta_mag = 0.125;
    Base_Mixing::Plain_Mixing mixing(cfg.mixing_beta);
    Base_Mixing::Mixing_Data mdata;
    const int count = 2 * pw_basis.npw;
    mixing.init_mixing_data(mdata, count, sizeof(std::complex<double>));
    for (int ir = 0; ir < pw_basis.nrxx; ++ir)
    {
        charge.kin_r_save[0][ir] = 2.0;
        charge.kin_r_save[1][ir] = 2.0;
        charge.kin_r[0][ir] = 3.0;
        charge.kin_r[1][ir] = 1.0;
    }
    module_charge::detail::mix_tau_recip(&charge, cfg, &pw_basis, &pw_basis, &mixing, mdata, nullptr);
    for (int ir = 0; ir < pw_basis.nrxx; ++ir)
    {
        EXPECT_NEAR(charge.kin_r[0][ir], 2.125, 1e-10);
        EXPECT_NEAR(charge.kin_r[1][ir], 1.875, 1e-10);
    }
}

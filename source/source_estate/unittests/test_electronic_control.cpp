#include "source_estate/elecstate.h"
#include "source_estate/electronic_control.h"
#include "source_estate/electronic_occupations.h"
#include "source_estate/module_pot/elpot.h"
#include "source_estate/param_update.h"
#include "source_hamilt/module_surchem/surchem.h"
#include "source_io/module_parameter/parameter.h"
#include "gtest/gtest.h"

#include <stdexcept>

namespace
{
int ref_axis = -1;
double ref_min_A = 0.0;
double ref_max_A = 0.0;
int ref_calls = 0;
constexpr double ref_ry = -0.375;
} // namespace

// Exercise the window handoff here. test_elpot.cpp covers the distributed grid.
surchem::surchem() {}
surchem::~surchem() {}

namespace elecstate
{
std::pair<int, int> potential_window_planes(
    const UnitCell &,
    const ModulePW::PW_Basis &,
    int,
    double minimum_A,
    double maximum_A)
{
    if (maximum_A <= minimum_A)
    {
        throw std::runtime_error("empty potential window");
    }
    return {0, 1};
}

double electrostatic_reference(
    const UnitCell &,
    ModulePW::PW_Basis &,
    const Charge &,
    const Potential &,
    const surchem &,
    const Input_para &,
    int axis,
    double minimum_A,
    double maximum_A)
{
    ++ref_calls;
    if (maximum_A <= minimum_A)
    {
        throw std::runtime_error("electrostatic reference unavailable");
    }
    ref_axis = axis;
    ref_min_A = minimum_A;
    ref_max_A = maximum_A;
    return ref_ry;
}
} // namespace elecstate

namespace
{
class ElectronicControlTest : public ::testing::Test
{
  protected:
    UnitCell cell;
    ModulePW::PW_Basis basis;
    Charge charge;
    surchem solvent;
    Input_para input;
    elecstate::ElecState electrons;
    const double &scf_nelect = PARAM.inp.nelec;
    const double saved_nelect = scf_nelect;
    const double neutral = 10.0;
    const bool converged = true;

    void SetUp() override
    {
        elecstate::ParamUpdater::update_nelect(neutral);
        ref_calls = 0;
        basis.poolnproc = 1;
        input.kpar = 1;
        input.bndpar = 1;
    }

    void TearDown() override { elecstate::ParamUpdater::update_nelect(saved_nelect); }

    void init_bands()
    {
        charge.rhopw = &basis;
        electrons.charge = &charge;
        electrons.pot = new elecstate::Potential;
        const int nk = 1;
        const int nbands = 2;
        electrons.wg.create(nk, nbands);
        electrons.wg(0, 0) = 4.125;
        electrons.wg(0, 1) = 4.125;
        electrons.eferm.ef = -0.125;
    }

    void collect(elecstate::ElectronicStep &step, bool scf_converged)
    {
        elecstate::complete_electronic_step(cell, &electrons, &basis, solvent, input, scf_converged, step);
    }
};

TEST_F(ElectronicControlTest, ElectronicRequestUsesExplicitSpinState)
{
    const int nspin = 2;
    const bool fixed_spin = true;
    const bool shared_fermi = false;
    const double no_imbalance = 0.0;
    elecstate::update_electron_count(electrons, 8.2, nspin, 0.2, fixed_spin);
    ASSERT_EQ(electrons.nelec_spin.size(), 2u);
    EXPECT_NEAR(electrons.nelec_spin[0], 4.2, 1e-14);
    EXPECT_NEAR(electrons.nelec_spin[1], 4.0, 1e-14);
    EXPECT_TRUE(electrons.eferm.two_efermi);

    elecstate::update_electron_count(electrons, 7.8, nspin, -0.2, shared_fermi);
    EXPECT_NEAR(electrons.nelec_spin[0], 3.8, 1e-14);
    EXPECT_NEAR(electrons.nelec_spin[1], 4.0, 1e-14);
    EXPECT_FALSE(electrons.eferm.two_efermi);

    elecstate::update_electron_count(electrons, 8.0, nspin, no_imbalance, fixed_spin);
    EXPECT_DOUBLE_EQ(electrons.nelec_spin[0], 4.0);
    EXPECT_DOUBLE_EQ(electrons.nelec_spin[1], 4.0);
    EXPECT_TRUE(electrons.eferm.two_efermi);

    // Updating spin populations alone must leave the native SCF electron count intact.
    EXPECT_DOUBLE_EQ(neutral, scf_nelect);
    electrons.init_nelec_spin(nspin, scf_nelect, no_imbalance);
    EXPECT_DOUBLE_EQ(electrons.nelec_spin[0], 5.0);
    EXPECT_DOUBLE_EQ(electrons.nelec_spin[1], 5.0);
}

TEST_F(ElectronicControlTest, ElectronicStepChecksInitializationBeforeUpdatingParameters)
{
    input.nspin = 2;
    input.nupdown = 0.5;
    elecstate::ElectronicStep step;
    step.requested_nelect = 8.25;
    step.two_fermi = true;
    EXPECT_THROW(elecstate::prepare_electronic_step(cell, &electrons, step, input), std::runtime_error);
    EXPECT_DOUBLE_EQ(neutral, scf_nelect);
    EXPECT_FALSE(step.request_applied);

    electrons.charge = &charge;
    electrons.pot = new elecstate::Potential;
    step.axis = 2;
    EXPECT_THROW(elecstate::prepare_electronic_step(cell, &electrons, step, input), std::runtime_error);
    charge.rhopw = &basis;
    EXPECT_THROW(elecstate::prepare_electronic_step(cell, &electrons, step, input), std::runtime_error);
    EXPECT_DOUBLE_EQ(neutral, scf_nelect);
    EXPECT_FALSE(step.request_applied);
    EXPECT_FALSE(step.result_ready);
    EXPECT_TRUE(electrons.nelec_spin.empty());
    step.axis = -1;
    elecstate::prepare_electronic_step(cell, &electrons, step, input);
    EXPECT_DOUBLE_EQ(8.25, scf_nelect);
    EXPECT_TRUE(step.request_applied);
    EXPECT_TRUE(electrons.eferm.two_efermi);
    ASSERT_EQ(2u, electrons.nelec_spin.size());
    EXPECT_DOUBLE_EQ(4.375, electrons.nelec_spin[0]);
    EXPECT_DOUBLE_EQ(3.875, electrons.nelec_spin[1]);
    step.requested_nelect = 7.75;
    EXPECT_THROW(elecstate::prepare_electronic_step(cell, &electrons, step, input), std::runtime_error);
    EXPECT_DOUBLE_EQ(8.25, scf_nelect);
}

TEST_F(ElectronicControlTest, ElectronicResultRequiresConvergenceAndMatchingOccupations)
{
    init_bands();
    elecstate::ElectronicStep step;
    step.requested_nelect = 8.25;
    EXPECT_THROW(collect(step, converged), std::runtime_error);
    step.request_applied = true;
    const bool unconverged = false;
    EXPECT_THROW(collect(step, unconverged), std::runtime_error);
    EXPECT_FALSE(step.result_ready);
    electrons.wg(0, 1) = 4.0;
    const std::string error = elecstate::check_occupations(
        electrons.wg, step.requested_nelect, input.kpar, basis.poolnproc, step.occupied_nelect);
    EXPECT_NE(std::string::npos, error.find("occupation electron count mismatch"));
    EXPECT_DOUBLE_EQ(8.125, step.occupied_nelect);
    electrons.wg(0, 1) = 4.125;
    step.axis = 2;
    EXPECT_THROW(collect(step, converged), std::runtime_error);
    EXPECT_FALSE(step.result_ready);
    EXPECT_EQ(1, ref_calls);
    step.axis = -1;
    collect(step, converged);
    EXPECT_TRUE(step.result_ready);
    EXPECT_DOUBLE_EQ(8.25, step.occupied_nelect);
    EXPECT_DOUBLE_EQ(-0.125, step.fermi_ry);
    EXPECT_DOUBLE_EQ(0.0, step.reference_ry);
    EXPECT_EQ(1, ref_calls);
    EXPECT_THROW(collect(step, converged), std::runtime_error);
}

TEST_F(ElectronicControlTest, ElectronicResultForwardsPotentialWindow)
{
    init_bands();

    for (int axis = 0; axis < 3; ++axis)
    {
        elecstate::ElectronicStep step;
        step.requested_nelect = 8.25;
        step.axis = axis;
        step.minimum_A = 3.5 + axis;
        step.maximum_A = 6.25 + axis;
        elecstate::prepare_electronic_step(cell, &electrons, step, input);
        EXPECT_EQ(axis, ref_calls);
        collect(step, converged);

        const int calls = axis + 1;
        EXPECT_EQ(calls, ref_calls);
        EXPECT_EQ(axis, ref_axis);
        EXPECT_DOUBLE_EQ(step.minimum_A, ref_min_A);
        EXPECT_DOUBLE_EQ(step.maximum_A, ref_max_A);
        EXPECT_TRUE(step.result_ready);
        EXPECT_DOUBLE_EQ(ref_ry, step.reference_ry);
        EXPECT_DOUBLE_EQ(8.25, step.occupied_nelect);
        EXPECT_DOUBLE_EQ(-0.125, step.fermi_ry);
        EXPECT_THROW(collect(step, converged), std::runtime_error);
        EXPECT_EQ(calls, ref_calls);
    }
}
} // namespace

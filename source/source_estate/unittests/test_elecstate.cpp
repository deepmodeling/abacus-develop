#include "gmock/gmock.h"
#include "gtest/gtest.h"
#include <string>
#ifdef __MPI
#include "source_base/parallel_comm.h"

#include <mpi.h>
#endif
#include "source_base/module_fft/fft_bundle.h"
#include "source_basis/module_pw/pw_basis_big.h" // use PW_Basis_Big
#include "source_estate/elecstate.h"
#include "source_estate/elecstate_tools.h"
#include "source_estate/electronic_control.h"
#include "source_estate/electronic_occupations.h"
#include "source_estate/module_pot/elpot.h"
#include "source_estate/occupy.h"
#include "source_io/module_parameter/parameter.h"

#include <stdexcept>

#ifdef __MPI
int main(int argc, char** argv)
{
    MPI_Init(&argc, &argv);
    testing::InitGoogleTest(&argc, argv);
    // These existing fixtures describe one process and one band group.
    int nproc = 0;
    MPI_Comm_size(MPI_COMM_WORLD, &nproc);
    if (nproc != 1)
    {
        MPI_Finalize();
        return 1;
    }
    BP_WORLD = MPI_COMM_SELF;
    POOL_WORLD = MPI_COMM_SELF;
    const int result = RUN_ALL_TESTS();
    MPI_Finalize();
    return result;
}
#endif

namespace
{
int reference_axis = -1;
double reference_minimum_A = 0.0;
double reference_maximum_A = 0.0;
int reference_calls = 0;
bool reference_available = false;
constexpr double reference_value = -0.375;
} // namespace

// Mock functions for testing elecstate.cpp
namespace elecstate
{
std::pair<int, int> potential_window_planes(
    const UnitCell &,
    const ModulePW::PW_Basis &,
    int,
    double,
    double)
{
    throw std::runtime_error("empty window in electron-state fixture");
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
    // Real grid/reference calculations have their own MPI unit and client tests.
    reference_axis = axis;
    reference_minimum_A = minimum_A;
    reference_maximum_A = maximum_A;
    ++reference_calls;
    if (!reference_available)
    {
        throw std::runtime_error("electrostatic reference unavailable in electron-state fixture");
    }
    return reference_value;
}

void Potential::init_pot(Charge const*)
{
}
void Potential::cal_v_eff(const Charge* chg, const UnitCell* ucell, ModuleBase::matrix& v_eff)
{
}
void Potential::cal_fixed_v(double* vl_pseudo)
{
}
Potential::~Potential()
{
}
} // namespace elecstate
surchem::surchem() {}
surchem::~surchem() {}
Charge::Charge()
{
}
Charge::~Charge()
{
}
UnitCell::UnitCell()
{
}
UnitCell::~UnitCell()
{
}
Magnetism::Magnetism()
{
}
Magnetism::~Magnetism()
{
}

SepPot::SepPot()
{
}
SepPot::~SepPot()
{
}
Sep_Cell::Sep_Cell() noexcept
{
}
Sep_Cell::~Sep_Cell() noexcept
{
}
#include "source_cell/klist.h"

ModulePW::PW_Basis::PW_Basis()
{
}
ModulePW::PW_Basis::~PW_Basis()
{
}
ModulePW::PW_Basis_Sup::~PW_Basis_Sup()
{
}
void ModulePW::PW_Basis::initgrids(double, ModuleBase::Matrix3, double)
{
}
void ModulePW::PW_Basis::initgrids(double, ModuleBase::Matrix3, int, int, int)
{
}
void ModulePW::PW_Basis::distribute_r()
{
}
void Charge::init_rho(const UnitCell&,
                      const Parallel_Grid&,
                      ModuleBase::ComplexMatrix const&,
                      ModuleSymmetry::Symmetry& symm,
                      const void*,
                      const void*,
                      const module_charge::InitRhoCfg&)
{
}
void Charge::set_rhopw(ModulePW::PW_Basis*)
{
}
void Charge::renormalize_rho(const double, const double)
{
}

/************************************************
 *  unit test of elecstate.cpp
 ***********************************************/

namespace
{
constexpr int GLOBAL_NBANDS = 6;
}

/**
 * - Tested Functions:
 *   - InitNelecSpin: elecstate::ElecState::init_nelec_spin()
 *      - determine the number of electrons for spin up and down
 *   - Constructor: elecstate::ElecState(charge, rhopw, bigpw)
 *      - constructor ElecState using existing charge, rhopw, bigpw
 *   - InitKS: elecstate::ElecState::init_ks()
 *      - initialize the elecstate for KS-DFT
 *   - GetRho: elecstate::ElecState::getRho()
 *      - get the pointer to this->charge->rho
 *   - VirtualBaseFuncs:
 *      - trivial calling to virtual functions including
 *         - elecstate::ElecState::psiToRho()
 *         - elecstate::ElecState::print_psi()
 *         - elecstate::ElecState::getNewRho()
 *    - FixedWeights: elecstate::ElecState::fixed_weights()
 *      - fix wg using external weights: ocp_kb
 *    - CalEBand: elecstate::ElecState::cal_eband()
 *      - calculate the electronic states energy contribution to total energy
 *    - CalculateWeights: elecstate::ElecState::calculate_weights()
 *     - calculate the weights for each electronic state
 */

// Parameter already grants this helper access for unit-test setup.
class TestParameters
{
  public:
    static Input_para &input(Parameter &parameters) { return parameters.input; }

    static void reset()
    {
        PARAM.input.nspin = 1;
        PARAM.input.nelec = 10.0;
        PARAM.input.nupdown = 0.0;
        PARAM.sys.two_fermi = false;
        PARAM.input.nbands = GLOBAL_NBANDS;
        PARAM.sys.nbands_l = 6;
        PARAM.sys.nlocal = 6;
        PARAM.input.esolver_type = "ksdft";
        PARAM.input.lspinorb = false;
        PARAM.input.basis_type = "pw";
        PARAM.input.kpar = 1;
    }

    static void set_nspin(const int nspin)
    {
        PARAM.input.nspin = nspin;
    }

    static void set_nelec(const double nelec)
    {
        PARAM.input.nelec = nelec;
    }

    static void set_two_fermi(const bool two_fermi)
    {
        PARAM.sys.two_fermi = two_fermi;
    }

    static void set_kpar(const int kpar)
    {
        PARAM.input.kpar = kpar;
    }
};

class ElecStateTest : public ::testing::Test
{
  protected:
    elecstate::ElecState* elecstate = nullptr;
    UnitCell ucell;
    Parallel_Grid pgrid;
    std::string output;
    void SetUp()
    {
        elecstate = new elecstate::ElecState;
        TestParameters::reset();
        reference_axis = -1;
        reference_minimum_A = 0.0;
        reference_maximum_A = 0.0;
        reference_calls = 0;
        reference_available = false;
        GlobalV::KPAR = 1;
        GlobalV::NPROC_IN_POOL = 1;
    }
    void TearDown()
    {
        delete elecstate;
    }
};

using ElecStateDeathTest = ElecStateTest;

TEST_F(ElecStateTest, InitNelecSpin)
{
    TestParameters::set_nspin(2);
    elecstate->init_nelec_spin();
    EXPECT_EQ(elecstate->nelec_spin[0], 5.0);
    EXPECT_EQ(elecstate->nelec_spin[1], 5.0);
}

TEST_F(ElecStateTest, ElectronicRequestUsesExplicitSpinState)
{
    // The fixture uses global N=10, nspin=1 and two_fermi=false.
    elecstate::update_electron_count(*elecstate, 8.2, 2, 0.2, true);
    ASSERT_EQ(elecstate->nelec_spin.size(), 2u);
    EXPECT_NEAR(elecstate->nelec_spin[0], 4.2, 1e-14);
    EXPECT_NEAR(elecstate->nelec_spin[1], 4.0, 1e-14);
    EXPECT_TRUE(elecstate->eferm.two_efermi);

    elecstate::update_electron_count(*elecstate, 7.8, 2, -0.2, false);
    EXPECT_NEAR(elecstate->nelec_spin[0], 3.8, 1e-14);
    EXPECT_NEAR(elecstate->nelec_spin[1], 4.0, 1e-14);
    EXPECT_FALSE(elecstate->eferm.two_efermi);

    elecstate::update_electron_count(*elecstate, 8.0, 2, 0.0, true);
    EXPECT_DOUBLE_EQ(elecstate->nelec_spin[0], 4.0);
    EXPECT_DOUBLE_EQ(elecstate->nelec_spin[1], 4.0);
    EXPECT_TRUE(elecstate->eferm.two_efermi);

    // The explicit path must leave the native parameter source unchanged.
    TestParameters::set_nspin(2);
    elecstate->init_nelec_spin();
    EXPECT_DOUBLE_EQ(elecstate->nelec_spin[0], 5.0);
    EXPECT_DOUBLE_EQ(elecstate->nelec_spin[1], 5.0);
}

TEST_F(ElecStateTest, ElectronicStepChecksInitializationBeforeUpdatingParameters)
{
    Parameter parameters;
    Input_para &input = TestParameters::input(parameters);
    input.nspin = 2;
    input.nupdown = 0.5;
    elecstate::ElectronicStep step;
    step.parameters = &parameters;
    step.requested_nelect = 8.25;
    step.two_fermi = true;
    EXPECT_THROW(elecstate::prepare_electronic_step(ucell, elecstate, step, input), std::runtime_error);
    EXPECT_DOUBLE_EQ(0.0, parameters.inp.nelec);
    EXPECT_FALSE(step.request_applied);

    Charge charge;
    elecstate->charge = &charge;
    elecstate->pot = new elecstate::Potential;
    step.axis = 2;
    EXPECT_THROW(elecstate::prepare_electronic_step(ucell, elecstate, step, input), std::runtime_error);
    ModulePW::PW_Basis basis;
    charge.rhopw = &basis;
    EXPECT_THROW(elecstate::prepare_electronic_step(ucell, elecstate, step, input), std::runtime_error);
    EXPECT_DOUBLE_EQ(0.0, parameters.inp.nelec);
    EXPECT_FALSE(step.request_applied);
    EXPECT_FALSE(step.result_ready);
    EXPECT_TRUE(elecstate->nelec_spin.empty());
    step.axis = -1;
    elecstate::prepare_electronic_step(ucell, elecstate, step, input);
    EXPECT_DOUBLE_EQ(8.25, parameters.inp.nelec);
    EXPECT_TRUE(step.request_applied);
    EXPECT_TRUE(elecstate->eferm.two_efermi);
    ASSERT_EQ(2u, elecstate->nelec_spin.size());
    EXPECT_DOUBLE_EQ(4.375, elecstate->nelec_spin[0]);
    EXPECT_DOUBLE_EQ(3.875, elecstate->nelec_spin[1]);
    step.requested_nelect = 7.75;
    EXPECT_THROW(elecstate::prepare_electronic_step(ucell, elecstate, step, input), std::runtime_error);
    EXPECT_DOUBLE_EQ(8.25, parameters.inp.nelec);
}

TEST_F(ElecStateTest, ElectronicResultRequiresConvergenceAndMatchingOccupations)
{
    Charge charge;
    elecstate->charge = &charge;
    elecstate->pot = new elecstate::Potential;
    elecstate->wg.create(1, 2);
    elecstate->wg(0, 0) = 4.125;
    elecstate->wg(0, 1) = 4.125;
    elecstate->eferm.ef = -0.125;
    ModulePW::PW_Basis basis;
    basis.poolnproc = 1;
    surchem solvent;
    Input_para input;
    input.kpar = 1;
    input.bndpar = 1;
    elecstate::ElectronicStep step;
    step.requested_nelect = 8.25;
    EXPECT_THROW(
        elecstate::complete_electronic_step(ucell, elecstate, &basis, solvent, input, true, step), std::runtime_error);
    step.request_applied = true;
    EXPECT_THROW(
        elecstate::complete_electronic_step(ucell, elecstate, &basis, solvent, input, false, step), std::runtime_error);
    EXPECT_FALSE(step.result_ready);
    elecstate->wg(0, 1) = 4.0;
    const std::string error =
        elecstate::check_occupations(elecstate->wg, step.requested_nelect, 1, 1, step.occupied_nelect);
    EXPECT_NE(std::string::npos, error.find("occupation electron count mismatch"));
    EXPECT_DOUBLE_EQ(8.125, step.occupied_nelect);
    elecstate->wg(0, 1) = 4.125;
    step.axis = 2;
    EXPECT_THROW(
        elecstate::complete_electronic_step(ucell, elecstate, &basis, solvent, input, true, step), std::runtime_error);
    EXPECT_FALSE(step.result_ready);
    EXPECT_EQ(1, reference_calls);
    step.axis = -1;
    elecstate::complete_electronic_step(ucell, elecstate, &basis, solvent, input, true, step);
    EXPECT_TRUE(step.result_ready);
    EXPECT_DOUBLE_EQ(8.25, step.occupied_nelect);
    EXPECT_DOUBLE_EQ(-0.125, step.fermi_ry);
    EXPECT_DOUBLE_EQ(0.0, step.reference_ry);
    EXPECT_EQ(1, reference_calls);
    EXPECT_THROW(
        elecstate::complete_electronic_step(ucell, elecstate, &basis, solvent, input, true, step), std::runtime_error);
}

TEST_F(ElecStateTest, ElectronicResultForwardsPotentialWindow)
{
    Charge charge;
    elecstate->charge = &charge;
    elecstate->pot = new elecstate::Potential;
    elecstate->wg.create(1, 1);
    elecstate->wg(0, 0) = 8.25;
    elecstate->eferm.ef = -0.125;
    ModulePW::PW_Basis basis;
    basis.poolnproc = 1;
    surchem solvent;
    Input_para input;
    input.kpar = 1;
    input.bndpar = 1;
    reference_available = true;

    for (int axis = 0; axis < 3; ++axis)
    {
        elecstate::ElectronicStep step;
        step.requested_nelect = 8.25;
        step.request_applied = true;
        step.axis = axis;
        step.minimum_A = 3.5 + axis;
        step.maximum_A = 6.25 + axis;
        elecstate::complete_electronic_step(ucell, elecstate, &basis, solvent, input, true, step);

        EXPECT_EQ(axis + 1, reference_calls);
        EXPECT_EQ(axis, reference_axis);
        EXPECT_DOUBLE_EQ(step.minimum_A, reference_minimum_A);
        EXPECT_DOUBLE_EQ(step.maximum_A, reference_maximum_A);
        EXPECT_TRUE(step.result_ready);
        EXPECT_DOUBLE_EQ(reference_value, step.reference_ry);
        EXPECT_DOUBLE_EQ(8.25, step.occupied_nelect);
        EXPECT_DOUBLE_EQ(-0.125, step.fermi_ry);
        EXPECT_THROW(
            elecstate::complete_electronic_step(ucell, elecstate, &basis, solvent, input, true, step),
            std::runtime_error);
        EXPECT_EQ(axis + 1, reference_calls);
    }
}

TEST_F(ElecStateTest, Constructor)
{
    Charge* charge = new Charge;
    ModulePW::PW_Basis* rhopw = new ModulePW::PW_Basis;
    ModulePW::PW_Basis_Big* bigpw = new ModulePW::PW_Basis_Big;
    elecstate::ElecState* elecstate_new = new elecstate::ElecState(charge, rhopw, bigpw);
    EXPECT_EQ(elecstate_new->charge, charge);
    EXPECT_EQ(elecstate_new->bigpw, bigpw);
    EXPECT_EQ(elecstate_new->eferm.two_efermi, PARAM.globalv.two_fermi);
    delete elecstate_new;
    delete bigpw;
    delete rhopw;
    delete charge;
}

TEST_F(ElecStateTest, InitKS)
{
    Charge* charge = new Charge;
    ModulePW::PW_Basis_Big* bigpw = new ModulePW::PW_Basis_Big;
    K_Vectors* klist = new K_Vectors;
    int nk = 1;
    EXPECT_NO_THROW(elecstate->init_ks(charge, klist, nk, bigpw));
    EXPECT_EQ(elecstate->charge, charge);
    EXPECT_EQ(elecstate->bigpw, bigpw);
    EXPECT_EQ(elecstate->klist, klist);
    EXPECT_EQ(elecstate->ekb.nr, nk);
    EXPECT_EQ(elecstate->ekb.nc, PARAM.inp.nbands);
    EXPECT_EQ(elecstate->wg.nr, nk);
    EXPECT_EQ(elecstate->wg.nc, PARAM.inp.nbands);
    delete klist;
    delete bigpw;
    delete charge;
}

TEST_F(ElecStateTest, GetRho)
{
    Charge* charge = new Charge;
    ModulePW::PW_Basis_Big* bigpw = new ModulePW::PW_Basis_Big;
    K_Vectors* klist = new K_Vectors;
    int nk = 1;
    int nrxx = 100;
    charge->rho = new double*[PARAM.inp.nspin];
    for (int i = 0; i < PARAM.inp.nspin; ++i)
    {
        charge->rho[i] = new double[nrxx];
        for (int j = 0; j < nrxx; ++j)
        {
            charge->rho[i][j] = 1.0;
        }
    }
    elecstate->init_ks(charge, klist, nk, bigpw);
    EXPECT_EQ(elecstate->getRho(0), &(charge->rho[0][0]));
    EXPECT_EQ(elecstate->getRho(0)[nrxx - 1], 1.0);
    for (int i = 0; i < PARAM.inp.nspin; ++i)
    {
        delete[] charge->rho[i];
    }
    delete[] charge->rho;
    delete klist;
    delete bigpw;
    delete charge;
}

TEST_F(ElecStateTest, VirtualBaseFuncs)
{
    psi::Psi<std::complex<double>> psi_complex;
    psi::Psi<double> psi_real;
    EXPECT_NO_THROW(elecstate->psiToRho(psi_complex));
    EXPECT_NO_THROW(elecstate->psiToRho(psi_real));
    EXPECT_NO_THROW(elecstate->print_psi(psi_complex));
    EXPECT_NO_THROW(elecstate->print_psi(psi_real));
    EXPECT_NO_THROW(elecstate->getNewRho());
}

TEST_F(ElecStateTest, FixedWeights)
{
    EXPECT_EQ(PARAM.inp.nbands, 6);
    TestParameters::set_nelec(30.0);
    K_Vectors* klist = new K_Vectors;
    klist->set_nks(5);
    klist->set_nkstot(5);
    klist->ik2iktot = {0, 1, 2, 3, 4};
    elecstate->klist = klist;
    elecstate->wg.create(klist->get_nks(), PARAM.inp.nbands);
    std::vector<double> ocp_kb;
    ocp_kb.resize(PARAM.inp.nbands * elecstate->klist->get_nks());
    for (int i = 0; i < ocp_kb.size(); ++i)
    {
        ocp_kb[i] = 1.0;
    }
    elecstate::fixed_weights(ocp_kb, PARAM.inp.nbands, PARAM.inp.nelec, klist, elecstate->wg, elecstate->skip_weights);
    EXPECT_EQ(elecstate->wg(0, 0), 1.0);
    EXPECT_EQ(elecstate->wg(klist->get_nks() - 1, PARAM.inp.nbands - 1), 1.0);
    EXPECT_TRUE(elecstate->skip_weights);
}

TEST_F(ElecStateDeathTest, FixedWeightsWarning1)
{
    EXPECT_EQ(PARAM.inp.nbands, 6);
    TestParameters::set_nelec(30.0);
    K_Vectors* klist = new K_Vectors;
    klist->set_nks(5);
    klist->set_nkstot(5);
    klist->ik2iktot = {0, 1, 2, 3, 4};
    elecstate->klist = klist;
    elecstate->wg.create(klist->get_nks(), PARAM.inp.nbands);
    std::vector<double> ocp_kb;
    ocp_kb.resize(PARAM.inp.nbands * elecstate->klist->get_nks() - 1);
    for (int i = 0; i < ocp_kb.size(); ++i)
    {
        ocp_kb[i] = 1.0;
    }
    testing::internal::CaptureStdout();
    EXPECT_EXIT(elecstate::fixed_weights(ocp_kb, PARAM.inp.nbands, PARAM.inp.nelec, klist, elecstate->wg, elecstate->skip_weights),
                ::testing::ExitedWithCode(1),
                "");
    output = testing::internal::GetCapturedStdout();
    EXPECT_THAT(output, testing::HasSubstr("size of occupation array is wrong , please check ocp_set"));
}

TEST_F(ElecStateDeathTest, FixedWeightsWarning2)
{
    EXPECT_EQ(PARAM.inp.nbands, 6);
    TestParameters::set_nelec(29.0);
    K_Vectors* klist = new K_Vectors;
    klist->set_nks(5);
    klist->set_nkstot(5);
    klist->ik2iktot = {0, 1, 2, 3, 4};
    elecstate->klist = klist;
    elecstate->wg.create(klist->get_nks(), PARAM.inp.nbands);
    std::vector<double> ocp_kb;
    ocp_kb.resize(PARAM.inp.nbands * elecstate->klist->get_nks());
    for (int i = 0; i < ocp_kb.size(); ++i)
    {
        ocp_kb[i] = 1.0;
    }
    testing::internal::CaptureStdout();
    EXPECT_EXIT(elecstate::fixed_weights(ocp_kb, PARAM.inp.nbands, PARAM.inp.nelec, klist, elecstate->wg, elecstate->skip_weights),
                ::testing::ExitedWithCode(1),
                "");
    output = testing::internal::GetCapturedStdout();
    EXPECT_THAT(output, testing::HasSubstr("total number of occupations is wrong , please check ocp_set"));
}

TEST_F(ElecStateTest, CalEBand)
{
    EXPECT_EQ(PARAM.inp.nbands, 6);
    int nks = 5;
    elecstate->wg.create(nks, PARAM.inp.nbands);
    elecstate->ekb.create(nks, PARAM.inp.nbands);
    for (int ik = 0; ik < nks; ++ik)
    {
        for (int ib = 0; ib < PARAM.inp.nbands; ++ib)
        {
            elecstate->ekb(ik, ib) = 1.0;
            elecstate->wg(ik, ib) = 2.0;
        }
    }
    TestParameters::set_kpar(2);
    elecstate::calEBand(elecstate->ekb, elecstate->wg, elecstate->f_en);
    EXPECT_DOUBLE_EQ(elecstate->f_en.eband, 60.0);
}

TEST_F(ElecStateTest, CalculateWeightsSkipWeights)
{
    EXPECT_FALSE(elecstate->skip_weights);
    elecstate->skip_weights = true;
    EXPECT_NO_THROW(elecstate::calculate_weights(elecstate->ekb,
                                                 elecstate->wg,
                                                 elecstate->klist,
                                                 elecstate->eferm,
                                                 elecstate->f_en,
                                                 elecstate->nelec_spin,
                                                 GLOBAL_NBANDS,
                                                 elecstate->skip_weights));
}

TEST_F(ElecStateDeathTest, CalculateWeightsFixedOccupations)
{
    Occupy::fixed_occupations = true;
    testing::internal::CaptureStdout();
    EXPECT_EXIT(elecstate::calculate_weights(elecstate->ekb,
                                             elecstate->wg,
                                             elecstate->klist,
                                             elecstate->eferm,
                                             elecstate->f_en,
                                             elecstate->nelec_spin,
                                             GLOBAL_NBANDS,
                                             elecstate->skip_weights),
                ::testing::ExitedWithCode(1),
                "");
    output = testing::internal::GetCapturedStdout();
    EXPECT_THAT(output, testing::HasSubstr("other occupations, not implemented"));
    Occupy::fixed_occupations = false;
}

TEST_F(ElecStateTest, CalculateWeightsIWeights)
{
    EXPECT_FALSE(elecstate->skip_weights);
    int nks = 5;
    K_Vectors* klist = new K_Vectors;
    klist->set_nks(nks);
    klist->wk.resize(nks);
    for (int ik = 0; ik < nks; ++ik)
    {
        klist->wk[ik] = 2.0;
    }
    klist->isk.resize(nks);
    for (int ik = 0; ik < nks; ++ik)
    {
        klist->isk[ik] = 0;
    }
    elecstate->eferm.ef = 0.0;
    elecstate->klist = klist;
    elecstate->ekb.create(nks, PARAM.inp.nbands);
    for (int ik = 0; ik < nks; ++ik)
    {
        for (int ib = 0; ib < PARAM.inp.nbands; ++ib)
        {
            elecstate->ekb(ik, ib) = 100.0;
        }
    }
    elecstate->wg.create(nks, PARAM.inp.nbands);
    elecstate::calculate_weights(elecstate->ekb,
                                 elecstate->wg,
                                 elecstate->klist,
                                 elecstate->eferm,
                                 elecstate->f_en,
                                 elecstate->nelec_spin,
                                 GLOBAL_NBANDS,
                                 elecstate->skip_weights);
    EXPECT_DOUBLE_EQ(elecstate->wg(0, 0), 2.0);
    EXPECT_DOUBLE_EQ(elecstate->wg(nks - 1, PARAM.inp.nelec / 2 - 1), 2.0);
    EXPECT_DOUBLE_EQ(elecstate->wg(nks - 1, PARAM.inp.nbands - 1), 0.0);
    EXPECT_DOUBLE_EQ(elecstate->eferm.ef, 100.0);
    delete klist;
}

TEST_F(ElecStateTest, CalculateWeightsIWeightsTwoFermi)
{
    // get nelec_spin
    TestParameters::set_two_fermi(true);
    TestParameters::set_nspin(2);
    elecstate->init_nelec_spin();
    EXPECT_EQ(elecstate->nelec_spin[0], 5.0);
    EXPECT_EQ(elecstate->nelec_spin[1], 5.0);
    //
    EXPECT_FALSE(elecstate->skip_weights);
    int nks = 5 * PARAM.inp.nspin;
    K_Vectors* klist = new K_Vectors;
    klist->set_nks(nks);
    klist->wk.resize(nks);
    for (int ik = 0; ik < nks; ++ik)
    {
        if (ik < 5)
        {
            klist->wk[ik] = 1.1;
        }
        else
        {
            klist->wk[ik] = 1.0;
        }
    }
    klist->isk.resize(nks);
    for (int ik = 0; ik < nks; ++ik)
    {
        if (ik < 5)
        {
            klist->isk[ik] = 0;
        }
        else
        {
            klist->isk[ik] = 1;
        }
    }
    elecstate->eferm.ef_up = 0.0;
    elecstate->eferm.ef_dw = 0.0;
    elecstate->klist = klist;
    elecstate->ekb.create(nks, PARAM.inp.nbands);
    for (int ik = 0; ik < nks; ++ik)
    {
        for (int ib = 0; ib < PARAM.inp.nbands; ++ib)
        {
            if (ik < 5)
            {
                elecstate->ekb(ik, ib) = 100.0;
            }
            else
            {
                elecstate->ekb(ik, ib) = 200.0;
            }
        }
    }
    elecstate->wg.create(nks, PARAM.inp.nbands);
    elecstate::calculate_weights(elecstate->ekb,
                                 elecstate->wg,
                                 elecstate->klist,
                                 elecstate->eferm,
                                 elecstate->f_en,
                                 elecstate->nelec_spin,
                                 GLOBAL_NBANDS,
                                 elecstate->skip_weights);
    EXPECT_DOUBLE_EQ(elecstate->wg(0, 0), 1.1);
    EXPECT_DOUBLE_EQ(elecstate->wg(nks - 1, PARAM.inp.nelec / 2 - 1), 1.0);
    EXPECT_DOUBLE_EQ(elecstate->wg(nks - 1, PARAM.inp.nbands - 1), 0.0);
    EXPECT_DOUBLE_EQ(elecstate->eferm.ef_up, 100.0);
    EXPECT_DOUBLE_EQ(elecstate->eferm.ef_dw, 200.0);
    delete klist;
}

TEST_F(ElecStateTest, CalculateWeightsGWeights)
{
    Occupy::use_gaussian_broadening = true;
    EXPECT_FALSE(elecstate->skip_weights);
    int nks = 5;
    K_Vectors* klist = new K_Vectors;
    klist->set_nks(nks);
    klist->wk.resize(nks);
    for (int ik = 0; ik < nks; ++ik)
    {
        klist->wk[ik] = 2.0;
    }
    klist->isk.resize(nks);
    for (int ik = 0; ik < nks; ++ik)
    {
        klist->isk[ik] = 0;
    }
    elecstate->eferm.ef = 0.0;
    elecstate->klist = klist;
    elecstate->ekb.create(nks, PARAM.inp.nbands);
    for (int ik = 0; ik < nks; ++ik)
    {
        for (int ib = 0; ib < PARAM.inp.nbands; ++ib)
        {
            elecstate->ekb(ik, ib) = 100.0;
        }
    }
    elecstate->wg.create(nks, PARAM.inp.nbands);
    elecstate::calculate_weights(elecstate->ekb,
                                 elecstate->wg,
                                 elecstate->klist,
                                 elecstate->eferm,
                                 elecstate->f_en,
                                 elecstate->nelec_spin,
                                 GLOBAL_NBANDS,
                                 elecstate->skip_weights);
    // nelec = 10;
    // nbands = 6;
    // nks = 5;
    // wg = 10/(5*6) = 0.33333333333
    EXPECT_NEAR(elecstate->wg(0, 0), 0.33333333333, 1e-10);
    EXPECT_NEAR(elecstate->wg(nks - 1, PARAM.inp.nelec / 2 - 1), 0.33333333333, 1e-10);
    EXPECT_NEAR(elecstate->wg(nks - 1, PARAM.inp.nbands - 1), 0.33333333333, 1e-10);
    EXPECT_NEAR(elecstate->eferm.ef, 99.993159296503, 1e-10);
    delete klist;
    Occupy::use_gaussian_broadening = false;
}

TEST_F(ElecStateTest, CalculateWeightsGWeightsTwoFermi)
{
    Occupy::use_gaussian_broadening = true;
    // get nelec_spin
    TestParameters::set_two_fermi(true);
    TestParameters::set_nspin(2);
    elecstate->init_nelec_spin();
    EXPECT_EQ(elecstate->nelec_spin[0], 5.0);
    EXPECT_EQ(elecstate->nelec_spin[1], 5.0);
    //
    EXPECT_FALSE(elecstate->skip_weights);
    int nks = 5 * PARAM.inp.nspin;
    K_Vectors* klist = new K_Vectors;
    klist->set_nks(nks);
    klist->wk.resize(nks);
    for (int ik = 0; ik < nks; ++ik)
    {
        if (ik < 5)
        {
            klist->wk[ik] = 1.1;
        }
        else
        {
            klist->wk[ik] = 1.0;
        }
    }
    klist->isk.resize(nks);
    for (int ik = 0; ik < nks; ++ik)
    {
        if (ik < 5)
        {
            klist->isk[ik] = 0;
        }
        else
        {
            klist->isk[ik] = 1;
        }
    }
    elecstate->eferm.ef_up = 0.0;
    elecstate->eferm.ef_dw = 0.0;
    elecstate->klist = klist;
    elecstate->ekb.create(nks, PARAM.inp.nbands);
    for (int ik = 0; ik < nks; ++ik)
    {
        for (int ib = 0; ib < PARAM.inp.nbands; ++ib)
        {
            if (ik < 5)
            {
                elecstate->ekb(ik, ib) = 100.0;
            }
            else
            {
                elecstate->ekb(ik, ib) = 200.0;
            }
        }
    }
    elecstate->wg.create(nks, PARAM.inp.nbands);
    elecstate::calculate_weights(elecstate->ekb,
                                 elecstate->wg,
                                 elecstate->klist,
                                 elecstate->eferm,
                                 elecstate->f_en,
                                 elecstate->nelec_spin,
                                 GLOBAL_NBANDS,
                                 elecstate->skip_weights);
    // nelec = 10;
    // nbands = 6;
    // nks = 10;
    // wg = 10/(10*6) = 0.16666666666
    EXPECT_NEAR(elecstate->wg(0, 0), 0.16666666666, 1e-10);
    EXPECT_NEAR(elecstate->wg(nks - 1, PARAM.inp.nelec / 2 - 1), 0.16666666666, 1e-10);
    EXPECT_NEAR(elecstate->wg(nks - 1, PARAM.inp.nbands - 1), 0.16666666666, 1e-10);
    EXPECT_NEAR(elecstate->eferm.ef_up, 99.992717105890961, 1e-10);
    EXPECT_NEAR(elecstate->eferm.ef_dw, 199.99315929650351, 1e-10);
    delete klist;
    Occupy::use_gaussian_broadening = false;
}

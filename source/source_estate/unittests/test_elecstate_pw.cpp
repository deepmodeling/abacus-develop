#include <string>
#include <vector>

#include "gmock/gmock.h"
#include "gtest/gtest.h"
#define protected public
#include "source_pw/module_pwdft/elecstate_pw.h"
#include "source_basis/module_pw/pw_basis_big.h" // use PW_Basis_Big
#include "source_hamilt/module_xc/xc_functional.h"
#include "source_pw/module_pwdft/vl_pw.h"
#include "source_pw/module_pwdft/vnl_pw.h"
#include "source_cell/soc.h"
#include "source_io/module_parameter/parameter.h"

/// @brief Friend helper to mutate PARAM private members in unit tests.
/// @details Parameter grants friend access to TestParameters so the test can
/// modify input/sys fields without `#define private public`. The class must
/// stay at global scope to match the friend declaration in parameter.h;
/// an anonymous-namespace class would not be the friend.
class TestParameters
{
  public:
    static Input_para& input() { return PARAM.input; }
    static System_para& sys() { return PARAM.sys; }
};
// mock functions for testing
int XC_Functional::func_type = 1;
bool XC_Functional::ked_flag = false;
namespace elecstate
{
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
SepPot::SepPot(){}
SepPot::~SepPot(){}
Sep_Cell::Sep_Cell() noexcept {}
Sep_Cell::~Sep_Cell() noexcept {}

pseudopot_cell_vl::pseudopot_cell_vl()
{
}
pseudopot_cell_vl::~pseudopot_cell_vl()
{
}
pseudopot_cell_vnl::pseudopot_cell_vnl()
{
}
pseudopot_cell_vnl::~pseudopot_cell_vnl()
{
}

#ifdef __LCAO
#include "source_basis/module_ao/orb_gaunt_table.h"
ORB_gaunt_table::ORB_gaunt_table() {}
ORB_gaunt_table::~ORB_gaunt_table() {}
#endif

template <>
void pseudopot_cell_vnl::radial_fft_q<float, base_device::DEVICE_CPU>(base_device::DEVICE_CPU* ctx,
                                                                      const int ng,
                                                                      const int ih,
                                                                      const int jh,
                                                                      const int itype,
                                                                      const float* qnorm,
                                                                      const float* ylm,
                                                                      std::complex<float>* qg) const
{
}
template <>
void pseudopot_cell_vnl::radial_fft_q<double, base_device::DEVICE_CPU>(base_device::DEVICE_CPU* ctx,
                                                                       const int ng,
                                                                       const int ih,
                                                                       const int jh,
                                                                       const int itype,
                                                                       const double* qnorm,
                                                                       const double* ylm,
                                                                       std::complex<double>* qg) const
{
}
template <>
std::complex<float>* pseudopot_cell_vnl::get_vkb_data<float>() const
{
    return nullptr;
}
template <>
std::complex<double>* pseudopot_cell_vnl::get_vkb_data<double>() const
{
    return nullptr;
}
template <>
void pseudopot_cell_vnl::getvnl<float, base_device::DEVICE_CPU>(base_device::DEVICE_CPU*,
                                                                const UnitCell&,
                                                                int const&,
                                                                const ModuleBase::Vector3<double>&,
                                                                const std::vector<ModuleBase::Vector3<double>>&,
                                                                std::complex<float>*,
                                                                int) const
{
}
template <>
void pseudopot_cell_vnl::getvnl<double, base_device::DEVICE_CPU>(base_device::DEVICE_CPU*,
                                                                 const UnitCell&,
                                                                 int const&,
                                                                 const ModuleBase::Vector3<double>&,
                                                                 const std::vector<ModuleBase::Vector3<double>>&,
                                                                 std::complex<double>*,
                                                                 int) const
{
}
Soc::~Soc()
{
}
Fcoef::~Fcoef()
{
}
#include "source_cell/klist.h"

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

void Set_GlobalV_Default()
{
    XC_Functional::set_func_type(1);
    XC_Functional::set_ked_flag(false);
    TestParameters::input().device = "cpu";
    TestParameters::input().precision = "double";
    TestParameters::sys().domag = false;
    TestParameters::sys().domag_z = false;
    // Base class dependent
    TestParameters::input().nspin = 1;
    TestParameters::input().nelec = 10.0;
    TestParameters::input().nupdown  = 0.0;
    TestParameters::sys().two_fermi = false;
    TestParameters::input().nbands = 6;
    TestParameters::sys().nlocal = 6;
    TestParameters::input().esolver_type = "ksdft";
    TestParameters::input().lspinorb = false;
    TestParameters::input().basis_type = "pw";
    GlobalV::KPAR = 1;
    GlobalV::NPROC_IN_POOL = 1;
    TestParameters::sys().use_uspp = false;
}

/************************************************
 *  unit test of elecstate_pw.cpp
 ***********************************************/

/**
 * - Tested Functions:
 *   - Constructor: elecstate::ElecStatePW constructor and destructor
 *      - including double and single precision versions
 *   - InitRhoData: elecstate::ElecStatePW::init_rho_data()
 *      - get rho and kin_r for ElecStatePW
 *   - ParallelK: elecstate::ElecStatePW::parallelK()
 *      - trivial call due to removing of __MPI
 *   - todo: psiToRho: elecstate::ElecStatePW::psiToRho()
 */

class ElecStatePWTest : public ::testing::Test
{
  protected:
    elecstate::ElecStatePW<std::complex<double>, base_device::DEVICE_CPU>* elecstate_pw_d = nullptr;
    elecstate::ElecStatePW<std::complex<float>, base_device::DEVICE_CPU>* elecstate_pw_s = nullptr;
    ModulePW::PW_Basis_K* wfcpw = nullptr;
    Charge* chg = nullptr;
    K_Vectors* klist = nullptr;
    UnitCell* ucell = nullptr;
    pseudopot_cell_vnl* ppcell = nullptr;
    ModulePW::PW_Basis* rhodpw = nullptr;
    ModulePW::PW_Basis* rhopw = nullptr;
    ModulePW::PW_Basis_Big* bigpw = nullptr;
    void SetUp() override
    {
        Set_GlobalV_Default();
        wfcpw = new ModulePW::PW_Basis_K;
        chg = new Charge;
        klist = new K_Vectors;
        klist->set_nks(5);
        ucell = new UnitCell;
        ucell->omega = 500.0;
        ucell->tpiba = 2.0;
        ppcell = new pseudopot_cell_vnl;
        rhodpw = new ModulePW::PW_Basis;
        rhopw = new ModulePW::PW_Basis;
        bigpw = new ModulePW::PW_Basis_Big;
    }

    void TearDown() override
    {
        delete wfcpw;
        delete chg;
        delete klist;
        delete ucell;
        delete ppcell;
        delete rhodpw;
        delete rhopw;
        if (elecstate_pw_d != nullptr)
        {
            delete elecstate_pw_d;
        }
        if (elecstate_pw_s != nullptr)
        {
            delete elecstate_pw_s;
        }
    }
};

TEST_F(ElecStatePWTest, ConstructorDouble)
{
    elecstate_pw_d = new elecstate::ElecStatePW<std::complex<double>, base_device::DEVICE_CPU>(wfcpw,
                                                                                               chg,
                                                                                               klist,
                                                                                               ucell,
                                                                                               ppcell,
                                                                                               rhopw,
                                                                                               bigpw);
    EXPECT_EQ(elecstate_pw_d->classname, "ElecStatePW");
    EXPECT_EQ(elecstate_pw_d->charge, chg);
    EXPECT_EQ(elecstate_pw_d->klist, klist);
    EXPECT_EQ(elecstate_pw_d->bigpw, bigpw);
    EXPECT_TRUE(elecstate_pw_d->get_becsum().empty());
}

TEST_F(ElecStatePWTest, ConstructorSingle)
{
    elecstate_pw_s = new elecstate::ElecStatePW<std::complex<float>, base_device::DEVICE_CPU>(wfcpw,
                                                                                              chg,
                                                                                              klist,
                                                                                              ucell,
                                                                                              ppcell,
                                                                                              rhopw,
                                                                                              bigpw);
    EXPECT_EQ(elecstate_pw_s->classname, "ElecStatePW");
    EXPECT_EQ(elecstate_pw_s->charge, chg);
    EXPECT_EQ(elecstate_pw_s->klist, klist);
    EXPECT_EQ(elecstate_pw_s->bigpw, bigpw);
    EXPECT_TRUE(elecstate_pw_s->get_becsum().empty());
}

TEST_F(ElecStatePWTest, InitRhoDataDouble)
{
    XC_Functional::set_func_type(3);
    XC_Functional::set_ked_flag(true);
    chg->nrxx = 1000;
    elecstate_pw_d = new elecstate::ElecStatePW<std::complex<double>, base_device::DEVICE_CPU>(wfcpw,
                                                                                               chg,
                                                                                               klist,
                                                                                               ucell,
                                                                                               ppcell,
                                                                                               rhopw,
                                                                                               bigpw);
    elecstate_pw_d->init_rho_data();
    EXPECT_EQ(elecstate_pw_d->init_rho, true);
    EXPECT_EQ(elecstate_pw_d->rho, chg->rho);
    EXPECT_EQ(elecstate_pw_d->kin_r, chg->kin_r);
}

TEST_F(ElecStatePWTest, InitRhoDataSingle)
{
    TestParameters::input().precision = "single";
    XC_Functional::set_func_type(3);
    XC_Functional::set_ked_flag(true);
    chg->nspin = TestParameters::input().nspin;
    chg->nrxx = 1000;
    elecstate_pw_s = new elecstate::ElecStatePW<std::complex<float>, base_device::DEVICE_CPU>(wfcpw,
                                                                                              chg,
                                                                                              klist,
                                                                                              ucell,
                                                                                              ppcell,
                                                                                              rhopw,
                                                                                              bigpw);
    elecstate_pw_s->init_rho_data();
    EXPECT_EQ(elecstate_pw_s->init_rho, true);
    EXPECT_NE(elecstate_pw_s->rho, nullptr);
    EXPECT_NE(elecstate_pw_s->kin_r, nullptr);
}

TEST_F(ElecStatePWTest, HybridMetaKineticDensityAllocation)
{
    TestParameters::input().precision = "single";
    XC_Functional::set_func_type(5);
    XC_Functional::set_ked_flag(true);
    chg->nspin = TestParameters::input().nspin;
    chg->nrxx = 12;
    elecstate_pw_s = new elecstate::ElecStatePW<std::complex<float>, base_device::DEVICE_CPU>(
        wfcpw, chg, klist, ucell, ppcell, rhopw, bigpw);
    elecstate_pw_s->init_rho_data();
    ASSERT_NE(elecstate_pw_s->kin_r, nullptr);
    ASSERT_NE(elecstate_pw_s->kin_r[0], nullptr);
    elecstate_pw_s->kin_r[0][11] = 2.5f;
    elecstate_pw_s->init_rho_data();
    EXPECT_FLOAT_EQ(elecstate_pw_s->kin_r[0][11], 2.5f);
}

TEST_F(ElecStatePWTest, ElfKineticDensityAllocationWithoutMetaGga)
{
    TestParameters::input().precision = "single";
    TestParameters::input().out_elf[0] = 1;
    chg->nspin = TestParameters::input().nspin;
    chg->nrxx = 12;
    elecstate_pw_s = new elecstate::ElecStatePW<std::complex<float>, base_device::DEVICE_CPU>(
        wfcpw, chg, klist, ucell, ppcell, rhopw, bigpw);
    elecstate_pw_s->init_rho_data();
    EXPECT_NE(elecstate_pw_s->kin_r, nullptr);
    delete elecstate_pw_s;
    elecstate_pw_s = nullptr;
    TestParameters::input().out_elf[0] = 0;
}

TEST_F(ElecStatePWTest, HybridMetaUpdatesKineticDensityFromWavefunctions)
{
    delete wfcpw;
    wfcpw = new ModulePW::PW_Basis_K("cpu", "double");
    const ModuleBase::Matrix3 lattice(1, 0, 0, 0, 1, 0, 0, 0, 1);
    const ModuleBase::Vector3<double> kpoint(0.2, 0.1, 0.0);
    wfcpw->initgrids(6.0, lattice, 6, 6, 6);
    wfcpw->initparameters(false, 3.0, 1, &kpoint, 1, true);
    wfcpw->setuptransform();
    wfcpw->collect_local_pw();
    klist->set_nks(1);
    ucell->tpiba = wfcpw->tpiba;
    chg->nspin = 1;
    chg->nrxx = wfcpw->nrxx;
    std::vector<double> density(chg->nrxx, 0.0);
    std::vector<double> tau(chg->nrxx, 37.0);
    double* density_channel = density.data();
    double* tau_channel = tau.data();
    chg->rho = &density_channel;
    chg->kin_r = &tau_channel;
    XC_Functional::set_func_type(5);
    XC_Functional::set_ked_flag(true);
    elecstate_pw_d = new elecstate::ElecStatePW<std::complex<double>, base_device::DEVICE_CPU>(
        wfcpw, chg, klist, ucell, ppcell, rhopw, bigpw);
    elecstate_pw_d->wg.create(1, 1);
    elecstate_pw_d->wg(0, 0) = 1.0;
    psi::Psi<std::complex<double>> wavefunction(1, 1, wfcpw->npwk_max, wfcpw->npwk[0], true);
    wavefunction.zero_out();
    wavefunction(0, 0) = 1.0;
    const double expected = wfcpw->gk2[0] * ucell->tpiba * ucell->tpiba / ucell->omega;
    ASSERT_GT(expected, 0.0);
    for (int type = 5; type >= 3; type -= 2)
    {
        XC_Functional::set_func_type(type);
        for (int amplitude = 1; amplitude <= 2; ++amplitude)
        {
            wavefunction(0, 0) = amplitude;
            elecstate_pw_d->psiToRho(wavefunction);
            const double expected_tau = amplitude * amplitude * expected;
            for (int ir = 0; ir < chg->nrxx; ++ir)
            {
                ASSERT_NEAR(tau[ir], expected_tau, 1.0e-12);
            }
        }
    }
}

TEST_F(ElecStatePWTest, ParallelKDouble)
{
    //this is a trivial call due to removing of __MPI
    elecstate_pw_d = new elecstate::ElecStatePW<std::complex<double>, base_device::DEVICE_CPU>(wfcpw,
                                                                                               chg,
                                                                                               klist,
                                                                                               ucell,
                                                                                               ppcell,
                                                                                               rhopw,
                                                                                               bigpw);
    EXPECT_NO_THROW(elecstate_pw_d->parallelK());
}

TEST_F(ElecStatePWTest, ParallelKSingle)
{
    //this is a trivial call due to removing of __MPI
    elecstate_pw_s = new elecstate::ElecStatePW<std::complex<float>, base_device::DEVICE_CPU>(wfcpw,
                                                                                              chg,
                                                                                              klist,
                                                                                              ucell,
                                                                                              ppcell,
                                                                                              rhopw,
                                                                                              bigpw);
    EXPECT_NO_THROW(elecstate_pw_s->parallelK());
}

#undef protected

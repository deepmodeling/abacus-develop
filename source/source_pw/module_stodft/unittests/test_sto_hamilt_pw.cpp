#include "../sto_hamilt_pw.h"
#include "source_hamilt/operator.h"
#include "source_pw/module_pwdft/dftu_base.h"

#include "gtest/gtest.h"
#include <vector>

elecstate::Potential::~Potential() {}
void elecstate::Potential::cal_v_eff(Charge const *, UnitCell const *, ModuleBase::matrix &) {}
void elecstate::Potential::cal_fixed_v(double *) {}

template <typename T, typename Device>
hamilt::HamiltPW<T, Device>::HamiltPW(
    elecstate::Potential *pot_in,
    ModulePW::PW_Basis_K *wfc_basis,
    K_Vectors *p_kv,
    pseudopot_cell_vnl *ppcell,
    Plus_U_Base *p_dftu,
    const UnitCell *ucell,
    const General_Exx_Info *exx_info,
    bool)
{
}

template <typename T, typename Device> hamilt::HamiltPW<T, Device>::~HamiltPW() { delete this->ops; };
template <typename T, typename Device> void hamilt::HamiltPW<T, Device>::updateHk(int) {}
template <typename T, typename Device>
void hamilt::HamiltPW<T, Device>::sPsi(
    T const *,
    T *,
    const int,
    const int,
    const int) const
{
}

template class hamilt::HamiltPW<std::complex<double>, base_device::DEVICE_CPU>;
template class hamilt::HamiltPW<std::complex<float>, base_device::DEVICE_CPU>;
template class hamilt::HamiltPW<std::complex<double>, base_device::DEVICE_GPU>;
template class hamilt::HamiltPW<std::complex<float>, base_device::DEVICE_GPU>;

template <typename FPTYPE, typename Device>
void pseudopot_cell_vnl::getvnl(Device*, const UnitCell&, const int&,
                              const ModuleBase::Vector3<double>&,
                              const std::vector<ModuleBase::Vector3<double>>&, std::complex<FPTYPE>*, int) const
{
    ADD_FAILURE() << "Hamiltonian application test must not request nonlocal projectors";
}
template void pseudopot_cell_vnl::getvnl<double, base_device::DEVICE_CPU>(
    base_device::DEVICE_CPU*, const UnitCell&, const int&,
    const ModuleBase::Vector3<double>&,
    const std::vector<ModuleBase::Vector3<double>>&, std::complex<double>*, int) const;
template void pseudopot_cell_vnl::getvnl<float, base_device::DEVICE_CPU>(
    base_device::DEVICE_CPU*, const UnitCell&, const int&,
    const ModuleBase::Vector3<double>&,
    const std::vector<ModuleBase::Vector3<double>>&, std::complex<float>*, int) const;

/************************************************
 *  unit test of hamilt_sto_pw.cpp
 * - Tested Functions:
 *  - void hPsi(const T* psi_in, T* hpsi, const int& nbands)
 *  - void hPsi_norm(const T* psi_in, T* hpsi, const int& nbands)
 ***********************************************/

template <typename T, typename Device> class TestOp : public hamilt::Operator<T, Device>
{
  public:
    virtual void act(
        const int nbands,
        const int nbasis,
        const int npol,
        const T *tmpsi_in,
        T *tmhpsi,
        const int ngk_ik = 0,
        const bool is_first_node = false) const override
    {
        for (int i = 0; i < nbands; i++)
        {
            for (int j = 0; j < nbasis; j++)
            {
                tmhpsi[i * nbasis + j] = tmpsi_in[i * nbasis + j];
            }
        }
    }
};

class TestHamiltSto : public ::testing::Test
{
  public:
    TestHamiltSto()
    {
        const int nbands = 1;
        const int nbasis = 2;
        const int npol = 1;
        // Initialize the hamilt_sto_pw
        pot = new elecstate::Potential();
        wfc_basis = new ModulePW::PW_Basis_K();
        wfc_basis->npwk_max = 2;
        p_kv = new K_Vectors();
        std::vector<int> ngk = {2};
        p_kv->ngk = ngk;
        hamilt_sto = new StoHamiltPW<std::complex<double>, base_device::DEVICE_CPU>(
            pot,
            wfc_basis,
            p_kv,
            nullptr,
            nullptr,
            npol,
            &emin,
            &emax);
        hamilt_sto->ops = new TestOp<std::complex<double>, base_device::DEVICE_CPU>();
    }

    ~TestHamiltSto()
    {
        delete pot;
        delete wfc_basis;
        delete p_kv;
        delete hamilt_sto;
    }

    elecstate::Potential *pot;
    ModulePW::PW_Basis_K *wfc_basis;
    K_Vectors *p_kv;
    StoHamiltPW<std::complex<double>, base_device::DEVICE_CPU> *hamilt_sto;
    double emin = -2.0;
    double emax = 2.0;
};

TEST_F(TestHamiltSto, hPsi)
{
    const int nbands = 1;
    const int nbasis = 2;
    // Prepare the input psi
    std::vector<std::complex<double>> psi_in(nbands * nbasis);
    std::vector<std::complex<double>> hpsi(nbands * nbasis);

    for (int i = 0; i < nbands; i++)
    {
        for (int j = 0; j < nbasis; j++)
        {
            psi_in[i * nbasis + j] = i + j;
        }
    }
    hamilt_sto->hPsi(psi_in.data(), hpsi.data(), nbands);
    // Check the result
    for (int i = 0; i < nbands; i++)
    {
        for (int j = 0; j < nbasis; j++)
        {
            EXPECT_EQ(hpsi[i * nbasis + j], psi_in[i * nbasis + j]);
        }
    }
}

TEST_F(TestHamiltSto, hPsi_norm)
{
    int nbands = 1;
    int nbasis = 2;
    std::vector<std::complex<double>> psi_in(nbands * nbasis);
    std::vector<std::complex<double>> hpsi(nbands * nbasis);

    for (int i = 0; i < nbands; i++)
    {
        for (int j = 0; j < nbasis; j++)
        {
            psi_in[i * nbasis + j] = i + j;
        }
    }

    hamilt_sto->hPsi_norm(psi_in.data(), hpsi.data(), nbands);

    // Check the result
    for (int i = 0; i < nbands; i++)
    {
        for (int j = 0; j < nbasis; j++)
        {
            EXPECT_EQ(hpsi[i * nbasis + j], psi_in[i * nbasis + j] * 0.5);
        }
    }
}

TEST_F(TestHamiltSto, SpectralBoundsRequiresNonlocalContext)
{
    // Call the production member from this translation unit: its explicit
    // instantiation must be emitted by sto_hamilt_pw.cpp, also on Clang/Intel.
    EXPECT_FALSE(hamilt_sto->spectral_bounds(0).ok);
    float lo = -2.0f;
    float hi = 2.0f;
    StoHamiltPW<std::complex<float>> single(pot, wfc_basis, p_kv, nullptr, nullptr, 1, &lo, &hi);
    EXPECT_FALSE(single.spectral_bounds(0).ok);
}

#include "../sto_tool.h"
#include "source_pw/module_pwdft/dftu_base.h"
#include <sstream>
#include "source_base/parallel_reduce.h"

#include <gtest/gtest.h>

// This target tests the serial checker, even in an MPI-enabled build whose
// shared base object library contains MPI reductions. A one-rank sum is a no-op.
template <>
void Parallel_Reduce::reduce_pool<double>(double&) {}

/************************************************
 *  unit test of sto_tool.cpp
 ***********************************************/

template <typename T, typename Device>
hamilt::HamiltPW<T, Device>::HamiltPW(
    elecstate::Potential *pot_in,
    ModulePW::PW_Basis_K *wfc_basis,
    K_Vectors *p_kv,
    pseudopot_cell_vnl *,
    Plus_U_Base *p_dftu,
    const UnitCell *,
    const General_Exx_Info *,
    bool)
{
}

template <typename T, typename Device> hamilt::HamiltPW<T, Device>::~HamiltPW() {};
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

template <typename T, typename Device>
StoHamiltPW<T, Device>::StoHamiltPW(
    elecstate::Potential *pot_in,
    ModulePW::PW_Basis_K *wfc_basis,
    K_Vectors *p_kv,
    pseudopot_cell_vnl *nlpp,
    const UnitCell *ucell,
    const int &npol,
    Real *emin_in,
    Real *emax_in)
    : hamilt::HamiltPW<T, Device>(
          pot_in,
          wfc_basis,
          p_kv,
          nlpp,
          nullptr,
          ucell,
          nullptr,
          true),
      ngk(p_kv->ngk)
{
    basis_context = wfc_basis;
    emin = emin_in;
    emax = emax_in;
}

template <typename T, typename Device>
void StoHamiltPW<T, Device>::hPsi_norm(const T *psi_in, T *hpsi, const int &nbands)
{
}

template <typename T, typename Device>
void StoHamiltPW<T, Device>::hPsi(const T* in, T* out, const int& bands)
{
    const int lda = basis_context->npwk_max;
    for (int band = 0; band < bands; ++band)
    {
        for (int i = 0; i < lda; ++i) { out[band * lda + i] = static_cast<Real>(basis_context->gk2[i]) * in[band * lda + i]; }
    }
}

template <typename T, typename Device>
ModuleIO::NonlocalBounds StoHamiltPW<T, Device>::spectral_bounds(const int) const
{
    ModuleIO::NonlocalBounds result;
    result.lo = basis_context->gk2[0];
    result.hi = basis_context->gk2[2];
    result.ok = true;
    return result;
}

template <typename T, typename Device>
Stochastic_WF<T, Device>::Stochastic_WF() {}
template <typename T, typename Device>
Stochastic_WF<T, Device>::~Stochastic_WF() { delete chi0; delete[] nchip; }

template class hamilt::HamiltPW<std::complex<double>, base_device::DEVICE_CPU>;
template class StoHamiltPW<std::complex<double>, base_device::DEVICE_CPU>;
template class hamilt::HamiltPW<std::complex<float>, base_device::DEVICE_CPU>;
template class StoHamiltPW<std::complex<float>, base_device::DEVICE_CPU>;

#if ((defined __CUDA) || (defined __ROCM))
template class hamilt::HamiltPW<std::complex<double>, base_device::DEVICE_GPU>;
template class StoHamiltPW<std::complex<double>, base_device::DEVICE_GPU>;
template class hamilt::HamiltPW<std::complex<float>, base_device::DEVICE_GPU>;
template class StoHamiltPW<std::complex<float>, base_device::DEVICE_GPU>;
#endif

/**
 * - Tested Functions:
 *   - struct parallel_distribution
 *   - void convert_psi(psi_in, psi_out)
 *   - psi::Psi<std::complex<float>>* gatherchi(chi, chi_all, npwx, nrecv_sto, displs_sto, perbands_sto)
 */
class TestStoTool : public ::testing::Test
{
};

TEST_F(TestStoTool, parallel_distribution)
{
    int num_all = 10;
    int np = 4;
    int myrank = 0;
    parallel_distribution pd(num_all, np, myrank);
    EXPECT_EQ(pd.start, 0);
    EXPECT_EQ(pd.num_per, 3);

    myrank = 1;
    parallel_distribution pd1(num_all, np, myrank);
    EXPECT_EQ(pd1.start, 3);
    EXPECT_EQ(pd1.num_per, 3);

    myrank = 2;
    parallel_distribution pd2(num_all, np, myrank);
    EXPECT_EQ(pd2.start, 6);
    EXPECT_EQ(pd2.num_per, 2);

    myrank = 3;
    parallel_distribution pd3(num_all, np, myrank);
    EXPECT_EQ(pd3.start, 8);
    EXPECT_EQ(pd3.num_per, 2);
}

TEST_F(TestStoTool, convert_psi)
{
    psi::Psi<std::complex<double>> psi_in(
        1,
        1,
        10,
        10,
        true);
    psi::Psi<std::complex<float>> psi_out(
        1,
        1,
        10,
        10,
        true);
    for (int i = 0; i < 10; ++i)
    {
        psi_in.get_pointer()[i] = std::complex<double>(i, i);
    }
    convert_psi_op<double, float, base_device::DEVICE_CPU>()(psi_in, psi_out);
    for (int i = 0; i < 10; ++i)
    {
        EXPECT_EQ(psi_out.get_pointer()[i], std::complex<float>(i, i));
    }
}

TEST_F(TestStoTool, gatherchi)
{
    psi::Psi<std::complex<float>> chi(
        1,
        1,
        10,
        10,
        true);
    psi::Psi<std::complex<float>> chi_all(
        1,
        1,
        10,
        10,
        true);
    int npwx = 10;
    int nrecv_sto[4] = {1,
        2,
        3,
        4};
    int displs_sto[4] = {0,
        1,
        3,
        6};
    int perbands_sto = 1;
    psi::Psi<std::complex<float>> *p_chi = gatherchi_op<float, base_device::DEVICE_CPU>()(
        chi,
        chi_all,
        npwx,
        nrecv_sto,
        displs_sto,
        perbands_sto);
    EXPECT_EQ(p_chi, &chi);
}

TEST_F(TestStoTool, PostprocessingCheckerSeesMissingDirectionAndPositiveShift)
{
    for (const double shift : {0.0, 10.0})
    {
        ModulePW::PW_Basis_K basis;
        basis.npwk_max = 4;
        basis.gk2 = new double[4]{0.5 + shift, 1.0 + shift, 4.0 + shift, 0.0};
        K_Vectors kv;
        kv.set_nks(1);
        kv.ngk = {3};
        Stochastic_WF<std::complex<double>> orbitals;
        orbitals.npwx = 4;
        orbitals.nchip = new int[1]{2};
        orbitals.chi0 = new psi::Psi<std::complex<double>>(1, 2, 4, kv.ngk, true);
        orbitals.chi0->zero_out();
        (*orbitals.chi0)(0, 0, 0) = 1.0;
        (*orbitals.chi0)(0, 1, 1) = 1.0;
        double lo = shift;
        double hi = shift + 2.0;
        StoHamiltPW<std::complex<double>> h(nullptr, &basis, &kv, nullptr, nullptr, 1, &lo, &hi);
        std::ostringstream log;
        // The first two complete-basis orbitals cannot see the eigenvalue 4+shift.
        check_che_op<double, base_device::DEVICE_CPU>()(40, lo, hi, &kv, &orbitals, &h, log);
        EXPECT_LE(lo, 0.5 + shift);
        EXPECT_GE(hi, 4.0 + shift);
        lo = 0.0;
        hi = 0.0;
        check_che_op<double, base_device::DEVICE_CPU>()(40, 0.0, 0.0, &kv, &orbitals, &h, log);
        EXPECT_GT(lo, shift);
        EXPECT_LE(lo, 0.5 + shift);
        EXPECT_GE(hi, 4.0 + shift);
    }
}

#ifdef __FLOAT_FFTW
TEST_F(TestStoTool, FloatCheckerUsesOperatorBracket)
{
    ModulePW::PW_Basis_K basis;
    basis.npwk_max = 4;
    basis.gk2 = new double[4]{-2.5, 1.0, 4.5, 0.0};
    K_Vectors kv;
    kv.set_nks(1);
    kv.ngk = {3};
    Stochastic_WF<std::complex<float>> orbitals;
    orbitals.npwx = 4;
    float lo = 0.0f;
    float hi = 0.0f;
    StoHamiltPW<std::complex<float>> h(nullptr, &basis, &kv, nullptr, nullptr, 1, &lo, &hi);
    std::ostringstream log;
    check_che_op<float, base_device::DEVICE_CPU>()(40, 0.0, 0.0, &kv, &orbitals, &h, log);
    EXPECT_FLOAT_EQ(lo, -2.5f);
    EXPECT_FLOAT_EQ(hi, 4.5f);
}
#endif

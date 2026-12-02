#include <gtest/gtest.h>
#include <iostream>
#include <vector>

#include "source_hsolver/unittests/hsolver_pw_sup.h"
#include "source_hsolver/unittests/hsolver_supplementary_mock.h"
#include "source_base/parallel_comm.h"
#include "source_estate/elecstate_pw.h"
#include "source_hsolver/hsolver_pw.h"
#include "source_pw/module_stodft/sto_hsolver_pw.h"
#include "source_pw/module_stodft/sto_wf.h"

// mock for module_sdft
template <typename REAL>
Sto_Func<REAL>::Sto_Func()
{
}
template class Sto_Func<double>;

// mock of Stochastic_WF
template <typename T, typename Device>
Stochastic_WF<T, Device>::Stochastic_WF()
{
    chiortho = nullptr;
    chi0 = nullptr;
    shchi = nullptr;
    nchip = nullptr;
}

template <typename T, typename Device>
Stochastic_WF<T, Device>::~Stochastic_WF()
{
    delete[] chi0;
    delete[] shchi;
    delete[] chiortho;
    delete[] nchip;
}

template <typename T, typename Device>
void Stochastic_WF<T, Device>::init(K_Vectors* p_kv, const int npwx_in)
{
}

// mock diago_hs_para
namespace hsolver {
template <typename T>
void diago_hs_para(T* h,
                   T* s,
                   const int lda,
                   const int nband,
                   typename GetTypeReal<T>::type* const ekb,
                   T* const wfc,
                   const MPI_Comm& comm,
                   const int diag_subspace,
                   const int block_size = 0)
{}
template void diago_hs_para<double>(double* h,
                                    double* s,
                                    const int lda,
                                    const int nband,
                                    typename GetTypeReal<double>::type* const ekb,
                                    double* const wfc,
                                    const MPI_Comm& comm,
                                    const int diag_subspace,
                                    const int block_size);
template void diago_hs_para<std::complex<double>>(std::complex<double>* h,
                                                  std::complex<double>* s,
                                                  const int lda,
                                                  const int nband,
                                                  typename GetTypeReal<std::complex<double>>::type* const ekb,
                                                  std::complex<double>* const wfc,
                                                  const MPI_Comm& comm,
                                                  const int diag_subspace,
                                                  const int block_size);
template void diago_hs_para<float>(float* h,
                                   float* s,
                                   const int lda,
                                   const int nband,
                                   typename GetTypeReal<float>::type* const ekb,
                                   float* const wfc,
                                   const MPI_Comm& comm,
                                   const int diag_subspace,
                                   const int block_size);
template void diago_hs_para<std::complex<float>>(std::complex<float>* h,
                                                 std::complex<float>* s,
                                                 const int lda,
                                                 const int nband,
                                                 typename GetTypeReal<std::complex<float>>::type* const ekb,
                                                 std::complex<float>* const wfc,
                                                 const MPI_Comm& comm,
                                                 const int diag_subspace,
                                                 const int block_size);

}


template<>
void elecstate::ElecStatePW<std::complex<double>, base_device::DEVICE_CPU>::init_rho_data()
{
}

template class StoChe<double>;

template <typename T, typename Device>
Stochastic_Iter<T, Device>::Stochastic_Iter()
{
    change = false;
    mu0 = 0;
    method = 2;
}

template <typename T, typename Device>
Stochastic_Iter<T, Device>::~Stochastic_Iter(){};

template <typename T, typename Device>
void Stochastic_Iter<T, Device>::init(K_Vectors* pkv_in,
                                      ModulePW::PW_Basis_K* wfc_basis,
                                      Stochastic_WF<T, Device>& stowf,
                                      StoChe<Real, Device>& stoche,
                                      StoHamiltPW<T, Device>* p_hamilt_sto)
{
    this->nchip = stowf.nchip;
    ;
    this->targetne = 1;
    this->method = stoche.method_sto;
}

template <typename T, typename Device>
void Stochastic_Iter<T, Device>::orthog(const int& ik, psi::Psi<T, Device>& psi, Stochastic_WF<T, Device>& stowf)
{
    // do something to verify this function has been called
    for (int i = 0; i < psi.size(); i++)
    {
        psi.get_pointer()[i] += 1.1;
    }
    return;
}

template <typename T, typename Device>
void Stochastic_Iter<T, Device>::checkemm(const int& ik,
                                          const int istep,
                                          const int iter,
                                          Stochastic_WF<T, Device>& stowf, const double smearing_sigma, std::ostream& log)
{
    // do something to verify this function has been called
    stowf.nchi++;
    return;
}

template <typename T, typename Device>
void Stochastic_Iter<T, Device>::calPn(const int& ik, Stochastic_WF<T, Device>& stowf)
{
    // do something to verify this function has been called
    stowf.nbands_diag++;
    return;
}

template <typename T, typename Device>
void Stochastic_Iter<T, Device>::itermu(int iter, elecstate::ElecState* pes)
{
    // do something to verify this function has been called
    pes->f_en.eband += 1.2;
    return;
}

template <typename T, typename Device>
void Stochastic_Iter<T, Device>::calHsqrtchi(Stochastic_WF<T, Device>& stowf)
{
    // do something to verify this function has been called
    stowf.nchip_max++;
    return;
}

template <typename T, typename Device>
void Stochastic_Iter<T, Device>::sum_stoeband(Stochastic_WF<T, Device>& stowf,
                                             elecstate::ElecStatePW<T, Device>* pes,
                                             hamilt::Hamilt<T, Device>* pHamilt,
                                             ModulePW::PW_Basis_K* wfc_basis)
{
    // do something to verify this function has been called
    stowf.nbands_total++;
    return;
}

template <typename T, typename Device>
void Stochastic_Iter<T, Device>::cal_storho(const UnitCell& ucell,
                                             Stochastic_WF<T, Device>& stowf,
                                             elecstate::ElecStatePW<T, Device>* pes,
                                             ModulePW::PW_Basis_K* wfc_basis)
{
}
template <typename T, typename Device>
double Stochastic_Iter<T, Device>::polynomial_growth() const { return 1.0; }

template <typename T, typename Device>
ModuleIO::NonlocalBounds StoHamiltPW<T, Device>::spectral_bounds(const int) const
{
    ModuleIO::NonlocalBounds result;
    result.lo = -1.0;
    result.hi = 1.0;
    result.ok = true;
    return result;
}
template ModuleIO::NonlocalBounds StoHamiltPW<std::complex<double>, base_device::DEVICE_CPU>::spectral_bounds(const int) const;

template class Stochastic_Iter<std::complex<double>, base_device::DEVICE_CPU>;

Charge::Charge(){};
Charge::~Charge(){};

// Mock implementations for the template functions causing linking errors
namespace ModulePW {
    // Mock implementation for recip_to_real
    template<typename FPTYPE, typename Device>
    void PW_Basis_K::recip_to_real(const Device* ctx,
                                  const std::complex<FPTYPE>* in,
                                  std::complex<FPTYPE>* out,
                                  const int ik,
                                  const bool add,
                                  const FPTYPE factor) const
    {
        // Simple mock implementation that does nothing
        // In a real test, you might want to implement behavior that simulates the actual function
    }

    // Mock implementation for real_to_recip
    template<typename FPTYPE, typename Device>
    void PW_Basis_K::real_to_recip(const Device* ctx,
                                  const std::complex<FPTYPE>* in,
                                  std::complex<FPTYPE>* out,
                                  const int ik,
                                  const bool add,
                                  const FPTYPE factor) const
    {
        // Simple mock implementation that does nothing
    }

    // Explicit template instantiations
    template void PW_Basis_K::recip_to_real<float, base_device::DEVICE_CPU>(
        const base_device::DEVICE_CPU* ctx,
        const std::complex<float>* in,
        std::complex<float>* out,
        const int ik,
        const bool add,
        const float factor) const;

    template void PW_Basis_K::recip_to_real<double, base_device::DEVICE_CPU>(
        const base_device::DEVICE_CPU* ctx,
        const std::complex<double>* in,
        std::complex<double>* out,
        const int ik,
        const bool add,
        const double factor) const;

    template void PW_Basis_K::real_to_recip<float, base_device::DEVICE_CPU>(
        const base_device::DEVICE_CPU* ctx,
        const std::complex<float>* in,
        std::complex<float>* out,
        const int ik,
        const bool add,
        const float factor) const;

    template void PW_Basis_K::real_to_recip<double, base_device::DEVICE_CPU>(
        const base_device::DEVICE_CPU* ctx,
        const std::complex<double>* in,
        std::complex<double>* out,
        const int ik,
        const bool add,
        const double factor) const;
}
/************************************************
 *  unit test of StoHSolverPW class
 ***********************************************/

/**
 * Tested function:
 *  - 1. solve()
 *      - with psi;
 *      - without psi;
 *      - skip charge;
 *  - 2. StoHSolverPW::diagethr (for cases below)
 * 		- set_diagethr, for setting diagethr;
 */
class TestStoHSolverPW : public ::testing::Test
{
  public:
    TestStoHSolverPW() : elecstate_test(nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr)
    {
        stoche.nche = 8;
        stoche.method_sto = 1;
    }
    ModulePW::PW_Basis_K pwbk;
    Stochastic_WF<std::complex<double>> stowf;
    K_Vectors kv;
    StoChe<double> stoche;
    StoHamiltPW<std::complex<double>>* p_hamilt_sto = nullptr;
    StoHSolverPW<std::complex<double>, base_device::DEVICE_CPU> hs_d
        = StoHSolverPW<std::complex<double>, base_device::DEVICE_CPU>(
            &kv,
            &pwbk,
            stowf,
            stoche,
            p_hamilt_sto,
            "scf",
            "pw",
            "cg",
            false,
            1,
            hsolver::DiagoIterAssist<std::complex<double>>::SCF_ITER,
            hsolver::DiagoIterAssist<std::complex<double>>::PW_DIAG_NMAX,
            hsolver::DiagoIterAssist<std::complex<double>>::PW_DIAG_THR,
            hsolver::DiagoIterAssist<std::complex<double>>::need_subspace,
            0,
            false,
            4,
            "hard",
            0,
            0,
            false,
            true,
            1);

    hamilt::Hamilt<std::complex<double>> hamilt_test_d;

    psi::Psi<std::complex<double>> psi_test_cd;
    psi::Psi<std::complex<double>> psi_test_no;

    elecstate::ElecStatePW<std::complex<double>> elecstate_test;

    std::string method_test = "cg";

    std::ofstream temp_ofs;
};

// TEST_F(TestStoHSolverPW, solve)
// {
//     // initial memory and data
//     elecstate_test.ekb.create(1, 2);
//     elecstate_test.pot = new elecstate::Potential;
//     elecstate_test.f_en.eband = 0.0;
//     stowf.nbands_diag = 0;
//     stowf.nbands_total = 0;
//     stowf.nchi = 0;
//     stowf.nchip_max = 0;
//     psi_test_cd.resize(1, 2, 3);
//     const double nelec = 1.0;
//     int istep = 0;
//     int iter = 0;

//     this->hs_d.solve(&hamilt_test_d, psi_test_cd, psi_test_cd, &elecstate_test, &pwbk, stowf, istep, iter, false);
//     EXPECT_DOUBLE_EQ(hsolver::DiagoIterAssist<std::complex<double>>::avg_iter, 0.0);
//     EXPECT_DOUBLE_EQ(elecstate_test.ekb.c[0], 4.0);
//     EXPECT_DOUBLE_EQ(elecstate_test.ekb.c[1], 7.0);
//     for (int i = 0; i < psi_test_cd.size(); i++)
//     {
//         // std::cout<<__FILE__<<__LINE__<<" "<<psi_test_cd.get_pointer()[i]<<std::endl;
//         EXPECT_DOUBLE_EQ(psi_test_cd.get_pointer()[i].real(), double(i) + 4.1);
//     }
//     EXPECT_EQ(stowf.nbands_diag, 1);
//     EXPECT_EQ(stowf.nbands_total, 1);
//     EXPECT_EQ(stowf.nchi, 1);
//     EXPECT_EQ(stowf.nchip_max, 1);
//     EXPECT_DOUBLE_EQ(elecstate_test.f_en.eband, 1.2);
//     /*std::cout<<__FILE__<<__LINE__<<" "<<stowf.nbands_diag<<std::endl;
//     std::cout<<__FILE__<<__LINE__<<" "<<stowf.nbands_total<<std::endl;
//     std::cout<<__FILE__<<__LINE__<<" "<<stowf.nchi<<std::endl;
//     std::cout<<__FILE__<<__LINE__<<" "<<stowf.nchip_max<<std::endl;
//     std::cout<<__FILE__<<__LINE__<<" "<<elecstate_test.f_en.eband<<std::endl;*/
// }

// TEST_F(TestStoHSolverPW, solve_noband_skipcharge)
// {
//     // initial memory and data
//     elecstate_test.ekb.create(1, 2);
//     elecstate_test.pot = new elecstate::Potential;
//     elecstate_test.f_en.eband = 0.0;
//     stowf.nbands_diag = 0;
//     stowf.nbands_total = 0;
//     stowf.nchi = 0;
//     stowf.nchip_max = 0;
//     psi_test_no.nk = 2;
//     psi_test_no.nbands = 0;
//     psi_test_no.nbasis = 0;
//     const double nelec = 1.0;
//     const int nspin = 1;
//     elecstate_test.charge = new Charge;
//     elecstate_test.charge->rho = new double*[1];
//     elecstate_test.charge->rho[0] = new double[10];
//     elecstate_test.charge->nrxx = 10;
//     elecstate_test.rho = new double*[1];
//     elecstate_test.rho[0] = new double[10];
//     int istep = 0;
//     int iter = 0;

//     this->hs_d.solve(&hamilt_test_d, psi_test_no, psi_test_no, &elecstate_test, &pwbk, stowf, istep, iter, false);
//     EXPECT_DOUBLE_EQ(hsolver::DiagoIterAssist<std::complex<double>>::avg_iter, 0.0);
//     EXPECT_EQ(stowf.nbands_diag, 2);
//     EXPECT_EQ(stowf.nbands_total, 1);
//     EXPECT_EQ(stowf.nchi, 2);
//     EXPECT_EQ(stowf.nchip_max, 1);
//     EXPECT_DOUBLE_EQ(elecstate_test.f_en.eband, 1.2);
//     /*std::cout<<__FILE__<<__LINE__<<" "<<stowf.nbands_diag<<std::endl;
//     std::cout<<__FILE__<<__LINE__<<" "<<stowf.nbands_total<<std::endl;
//     std::cout<<__FILE__<<__LINE__<<" "<<stowf.nchi<<std::endl;
//     std::cout<<__FILE__<<__LINE__<<" "<<stowf.nchip_max<<std::endl;
//     std::cout<<__FILE__<<__LINE__<<" "<<elecstate_test.f_en.eband<<std::endl;*/

//     // test for skip charge
//     this->hs_d.solve(&hamilt_test_d, psi_test_no, psi_test_no, &elecstate_test, &pwbk, stowf, istep, iter, true);
//     EXPECT_EQ(stowf.nbands_diag, 4);
//     EXPECT_EQ(stowf.nbands_total, 1);
//     EXPECT_EQ(stowf.nchi, 4);
//     EXPECT_EQ(stowf.nchip_max, 2);
//     EXPECT_DOUBLE_EQ(elecstate_test.f_en.eband, 2.4);

//     delete[] elecstate_test.charge->rho[0];
//     delete[] elecstate_test.charge->rho;
//     delete elecstate_test.charge;
// }

#ifdef __MPI
#include "source_base/parallel_comm.h"
#include "source_base/timer.h"
#include "source_base/parallel_global.h"
int main(int argc, char** argv)
{
    ModuleBase::timer::disable();
    int size = 1;
    int rank = 0;
    int threads = 1;
    int band_size = 1;
    int band_rank = 0;
    int band_group = 0;
    int pool_size = 1;
    int pool_rank = 0;
    int pool = 0;
    Parallel_Global::read_pal_param(argc, argv, size, threads, rank);
    Parallel_Global::init_pools(size, rank, 1, 1, band_size, band_rank, band_group,
                               pool_size, pool_rank, pool);
    int group_rank = 0;
    int group_size = 1;
    int group_color = 0;
    Parallel_Global::split_grid_world(1, size, rank, group_rank, group_size);
    Parallel_Global::split_diag_world(1, size, rank, group_rank, group_size, group_color);
    testing::InitGoogleTest(&argc, argv);
    int result = RUN_ALL_TESTS();
    Parallel_Global::finalize_mpi();

    return result;
}

#endif

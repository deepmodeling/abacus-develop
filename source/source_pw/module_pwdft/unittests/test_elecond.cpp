#include "source_base/matrix.h"
#include "source_base/parallel_global.h"
#include "source_basis/module_pw/pw_basis_k.h"
#include "source_cell/klist.h"
#include "source_estate/elecstate.h"
#include "source_estate/module_pot/potential_new.h"
#include "source_estate/occupy.h"
#include "source_hamilt/module_xc/xc_functional.h"
#include "source_io/module_parameter/parameter.h"
#include "source_psi/psi.h"
#include "source_pw/module_pwdft/elecond.h"

#include <cmath>
#include <complex>
#include <cstdio>
#include <gtest/gtest.h>
#include <vector>

bool XC_Functional::ked_flag = false;
double Occupy::gaussian_parameter = 0.01;
template <typename Real>
Real *elecstate::Potential::get_vofk_smooth_data()
{
    return nullptr;
}
template double *elecstate::Potential::get_vofk_smooth_data<double>();
template float *elecstate::Potential::get_vofk_smooth_data<float>();
const double *elecstate::ElecState::getRho(int) const
{
    return nullptr;
}

class TestParameters
{
  public:
    static void set_nspin(const int nspin) { PARAM.input.nspin = nspin; }
};

namespace elecond_test
{
using Complex = std::complex<double>;
using Device = base_device::DEVICE_CPU;

class EleCondProbe : public EleCond<double, Device>
{
  public:
    EleCondProbe(
        K_Vectors *kv_in,
        elecstate::ElecState *elec_in,
        ModulePW::PW_Basis_K *wfcpw_in,
        psi::Psi<Complex, Device> *psi_in)
        : EleCond<double, Device>(nullptr, kv_in, elec_in, wfcpw_in, psi_in, nullptr)
    {
    }

    void run_accumulate(
        const int ik,
        const int nt,
        const double dt,
        const double decut,
        ModuleBase::matrix &wg,
        const psi::Psi<Complex, Device> &v_psi,
        double *ct11,
        double *ct12,
        double *ct22)
    {
        this->accumulate_jjresponse(ik, nt, dt, decut, wg, v_psi, ct11, ct12, ct22);
    }
};

void check_accumulate(const int npol)
{
    TestParameters::set_nspin(npol == 2 ? 4 : 1);
    const int nbands = 2;
    const int npw = 3;
    const int npwk_max = 4;
    const int nbasis = npol * npwk_max;
    const int ndim = 3;
    const int nt = 3;
    const double dt = 0.25;
    const double decut = 10.0;

    K_Vectors kv;
    kv.set_nks(1);
    kv.set_nkstot(1);
    kv.ngk = {npw};
    kv.ik2iktot = {0};

    ModulePW::PW_Basis_K wfcpw("cpu", "double");
    wfcpw.npwk_max = npwk_max;

    elecstate::ElecState elec;
    elec.ekb.create(1, nbands);
    elec.ekb(0, 0) = 0.2;
    elec.ekb(0, 1) = 1.1;
    elec.eferm.ef = 0.5;

    ModuleBase::matrix wg(1, nbands);
    wg(0, 0) = 1.0;
    wg(0, 1) = 0.1;

    psi::Psi<Complex, Device> wave(1, nbands, nbasis, kv.ngk, true);
    wave.zero_out();
    psi::Psi<Complex, Device> v_psi(1, ndim * nbands, nbasis, kv.ngk, true);
    v_psi.zero_out();

    for (int ib = 0; ib < nbands; ++ib)
    {
        for (int s = 0; s < npol; ++s)
        {
            for (int ig = 0; ig < npw; ++ig)
            {
                const int col = s * npwk_max + ig;
                wave(0, ib, col) = Complex(0.3 + 0.1 * ib + 0.4 * s, -0.2 + 0.15 * ig - 0.1 * s);
                for (int dir = 0; dir < ndim; ++dir)
                {
                    const int vrow = dir * nbands + ib;
                    v_psi(0, vrow, col) =
                        Complex(0.2 + 0.25 * dir + 0.3 * s + 0.05 * ig, 0.1 * ib - 0.35 * s + 0.08 * dir);
                }
            }
        }
    }

    double pij2 = 0.0;
    for (int dir = 0; dir < ndim; ++dir)
    {
        Complex element(0.0, 0.0);
        for (int s = 0; s < npol; ++s)
        {
            for (int ig = 0; ig < npw; ++ig)
            {
                const int col = s * npwk_max + ig;
                element += std::conj(wave(0, 1, col)) * v_psi(0, dir * nbands + 0, col);
            }
        }
        pij2 += std::norm(element);
    }

    std::vector<double> ct11(nt, 0.0);
    std::vector<double> ct12(nt, 0.0);
    std::vector<double> ct22(nt, 0.0);
    EleCondProbe probe(&kv, &elec, &wfcpw, &wave);
    probe.run_accumulate(0, nt, dt, decut, wg, v_psi, ct11.data(), ct12.data(), ct22.data());
    std::remove("vmatrix1.dat");

    const double de = elec.ekb(0, 1) - elec.ekb(0, 0);
    const double df = wg(0, 0) - wg(0, 1);
    const double eavg = 0.5 * (elec.ekb(0, 0) + elec.ekb(0, 1)) - elec.eferm.ef;
    for (int it = 0; it < nt; ++it)
    {
        const double expected11 = 0.5 * std::sin(de * it * dt) * df * pij2;
        const double expected12 = -expected11 * eavg;
        const double expected22 = expected11 * eavg * eavg;
        EXPECT_NEAR(ct11[it], expected11, 1.0e-12) << "npol=" << npol << " it=" << it;
        EXPECT_NEAR(ct12[it], expected12, 1.0e-12) << "npol=" << npol << " it=" << it;
        EXPECT_NEAR(ct22[it], expected22, 1.0e-12) << "npol=" << npol << " it=" << it;
    }
}
} // namespace elecond_test

TEST(EleCondAccumulate, MatchesSpinorContraction)
{
    elecond_test::check_accumulate(1);
    elecond_test::check_accumulate(2);
    TestParameters::set_nspin(1);
}

int main(int argc, char **argv)
{
    int nproc = 1;
    int rank = 0;
    int threads = 1;
    Parallel_Global::read_pal_param(argc, argv, nproc, threads, rank);
#ifdef __MPI
    int bsize = 1;
    int brank = 0;
    int bgrp = 0;
    int psize = 1;
    int prank = 0;
    int pool = 0;
    Parallel_Global::init_pools(nproc, rank, 1, 1, bsize, brank, bgrp, psize, prank, pool);
    GRID_WORLD = MPI_COMM_NULL;
    DIAG_WORLD = MPI_COMM_NULL;
#endif
    testing::InitGoogleTest(&argc, argv);
    const int result = RUN_ALL_TESTS();
#ifdef __MPI
    Parallel_Global::finalize_mpi();
#endif
    return result;
}

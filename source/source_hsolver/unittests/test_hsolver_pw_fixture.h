#ifndef HSOLVER_PW_TEST_FIXTURE_H
#define HSOLVER_PW_TEST_FIXTURE_H

#include <gtest/gtest.h>
#include <iostream>
#include <sstream>
#include <vector>

#include "source_hsolver/diag_comm_info.h"
#include "source_hsolver/diago_params.h"
#include "source_hsolver/hs_operator.h"
#include "source_hsolver/hsolver_lcaopw.h"
#include "source_hsolver/hsolver_pw.h"
#ifdef __MPI
#include "source_basis/module_pw/test/test_tool.h"
#endif
#include "source_base/parallel_global.h"
#include "source_hsolver/diago_lobpcg.h"

#include <algorithm>
#include <cmath>
#include <complex>
#include <cstdlib>

#include "source_hsolver/diago_iter_assist.h"

/// H = S = identity: the simplest operator the solvers can be handed
template <typename T>
class IdentityHSOperator : public hsolver::HSOperator<T, base_device::DEVICE_CPU>
{
  public:
    void update_k(const int ik) override {}
    void hpsi(
        const T *x,
        T *hx,
        const int ld,
        const int nvec) const override
    {
        std::copy(x, x + static_cast<size_t>(ld) * nvec, hx);
    }
    void spsi(
        const T *x,
        T *sx,
        const int ld,
        const int nvec) const override
    {
        std::copy(x, x + static_cast<size_t>(ld) * nvec, sx);
    }
};

class DiagonalHSOperator : public hsolver::HSOperator<std::complex<double>, base_device::DEVICE_CPU>
{
  public:
    DiagonalHSOperator(const std::vector<double> &diagonal, const std::vector<double> &overlap)
        : diagonal_(diagonal), overlap_(overlap)
    {
    }

    void update_k(const int ik) override {}

    void hpsi(
        const std::complex<double> *x,
        std::complex<double> *hx,
        const int ld,
        const int nvec) const override
    {
        for (int column = 0; column < nvec; ++column)
        {
            for (int row = 0; row < ld; ++row)
            {
                hx[row + column * ld] = diagonal_[row] * overlap_[row] * x[row + column * ld];
            }
        }
    }

    void spsi(
        const std::complex<double> *x,
        std::complex<double> *sx,
        const int ld,
        const int nvec) const override
    {
        for (int column = 0; column < nvec; ++column)
        {
            for (int row = 0; row < ld; ++row)
            {
                sx[row + column * ld] = overlap_[row] * x[row + column * ld];
            }
        }
    }

  private:
    std::vector<double> diagonal_;
    std::vector<double> overlap_;
};

class TestHSolverPW : public ::testing::Test
{
  public:
    using DiagoAssist = hsolver::DiagoIterAssist<std::complex<double>, base_device::DEVICE_CPU>;

    void SetUp() override
    {
        ::testing::FLAGS_gtest_death_test_style = "threadsafe";
        saved_diag_iter_max = DiagoAssist::PW_DIAG_NMAX;
        saved_diag_thr = DiagoAssist::PW_DIAG_THR;
        saved_scf_iter = DiagoAssist::SCF_ITER;
        saved_need_subspace = DiagoAssist::need_subspace;
        saved_avg_iter = DiagoAssist::avg_iter;
    }

    void TearDown() override
    {
        DiagoAssist::PW_DIAG_NMAX = saved_diag_iter_max;
        DiagoAssist::PW_DIAG_THR = saved_diag_thr;
        DiagoAssist::SCF_ITER = saved_scf_iter;
        DiagoAssist::need_subspace = saved_need_subspace;
        DiagoAssist::avg_iter = saved_avg_iter;
    }

    // HSolverPW declares this fixture a friend, but a TEST_F body lives in a
    // class derived from it and friendship is not inherited, so the call into
    // the protected hamiltSolvePsiK() is routed through here.
    template <typename T, typename Device>
    static void hamiltSolvePsiK(
        hsolver::HSolverPW<T, Device> &hs,
        const hsolver::HSOperator<T, Device> &op,
        psi::Psi<T, Device> &ps,
        std::vector<typename GetTypeReal<T>::type> &pre,
        typename GetTypeReal<T>::type *eig,
        const int ntry)
    {
        hs.hamiltSolvePsiK(op, ps, pre, eig, ntry);
    }

    template <typename T, typename Device>
    static void set_ethr_band(hsolver::HSolverPW<T, Device> &hs, const int count, const double value)
    {
        hs.ethr_band.assign(count, value);
    }

    std::vector<double> run_ppcg_dispatch(
        const std::string &calculation,
        const bool exact_vectors,
        const int iteration_budget,
        const bool generalized)
    {
        Input_para inp;
        inp.calculation = calculation;
        inp.ks_solver = "ppcg";
        inp.pw_diag_nmax = iteration_budget;
        hsolver::setup_diago_params_pw<std::complex<double>, base_device::DEVICE_CPU>(0, 1, 1.0e-12, inp);
        hsolver::HSolverPW<std::complex<double>, base_device::DEVICE_CPU> hs(
            &pwbk, calculation, "pw", "ppcg", generalized, 1, DiagoAssist::SCF_ITER, DiagoAssist::PW_DIAG_NMAX,
            DiagoAssist::PW_DIAG_THR, DiagoAssist::need_subspace, 2, false, 1, 1, "hard", 0, 0);
        if (calculation != "nscf")
        {
            EXPECT_EQ(hs.diag_iter_max, iteration_budget);
        }
        const std::vector<double> diagonal = {1.0, 2.0, 4.0};
        const std::vector<double> overlap =
            generalized ? std::vector<double>{1.0, 2.0, 3.0} : std::vector<double>(3, 1.0);
        DiagonalHSOperator op(diagonal, overlap);
        psi::Psi<std::complex<double>> ps;
        ps.resize(1, 2, 3);
        std::complex<double> *vectors = ps.get_pointer();
        std::complex<double> *end = vectors + 6;
        const std::complex<double> zero(0.0, 0.0);
        std::fill(vectors, end, zero);
        vectors[0] = std::complex<double>(1.0, 0.0);
        vectors[4] = std::complex<double>(1.0, 0.0);
        if (!exact_vectors)
        {
            vectors[1] = std::complex<double>(1.0, 0.0);
            vectors[5] = std::complex<double>(1.0, 0.0);
        }
        std::vector<double> preconditioner(3, 1.0);
        std::vector<double> eigenvalues(2, 0.0);
        set_ethr_band(hs, 2, 1.0e-12);
        hamiltSolvePsiK(hs, op, ps, preconditioner, eigenvalues.data(), 1);
        // Check the returned pairs against the analytical H and S independently.
        for (int band = 0; band < 2; ++band)
        {
            double residual = 0.0;
            for (int row = 0; row < 3; ++row)
            {
                residual += std::norm((diagonal[row] - eigenvalues[band]) * overlap[row] * vectors[row + 3 * band]);
            }
            EXPECT_LT(std::sqrt(residual), 1.0e-10);
            for (int other = 0; other < 2; ++other)
            {
                std::complex<double> inner(0.0);
                for (int row = 0; row < 3; ++row)
                {
                    inner += std::conj(vectors[row + 3 * other]) * overlap[row] * vectors[row + 3 * band];
                }
                const double expected = band == other ? 1.0 : 0.0;
                EXPECT_NEAR(std::abs(inner - expected), 0.0, 1.0e-10);
            }
        }
        return eigenvalues;
    }

    void run_ppcg_failure(const std::string &calculation)
    {
        std::cout.rdbuf(std::cerr.rdbuf());
        run_ppcg_dispatch(calculation, false, 0, false);
        std::exit(0);
    }

    ModulePW::PW_Basis_K pwbk;
    using Assist = hsolver::DiagoIterAssist<std::complex<double>, base_device::DEVICE_CPU>;
    hsolver::HSolverPW<std::complex<float>, base_device::DEVICE_CPU> hs_f{&pwbk, "scf", "pw", "cg", false, 1,
        Assist::SCF_ITER, Assist::PW_DIAG_NMAX, Assist::PW_DIAG_THR, Assist::need_subspace, 0, false, 4, 1, "hard", 0,
        0};
    hsolver::HSolverPW<std::complex<double>, base_device::DEVICE_CPU> hs_d{&pwbk, "scf", "pw", "cg", false, 1,
        Assist::SCF_ITER, Assist::PW_DIAG_NMAX, Assist::PW_DIAG_THR, Assist::need_subspace, 0, false, 4, 1, "hard", 0,
        0};

    IdentityHSOperator<std::complex<double>> hamilt_test_d;
    IdentityHSOperator<std::complex<float>> hamilt_test_f;

    psi::Psi<std::complex<double>> psi_test_cd;
    psi::Psi<std::complex<float>> psi_test_cf;

    elecstate::ElecState elecstate_test;

    std::string method_test = "cg";

    std::vector<float> ekb_f;

    std::ofstream temp_ofs;

    void run_lobpcg_entry(const int dim, const int block, const int backend)
    {
        std::cout.rdbuf(std::cerr.rdbuf());
        const hsolver::diag_comm_info comm(MPI_COMM_SELF, 0, 1);
        const hsolver::LobpcgBasisLayout layout = {dim, 1};
        std::vector<double> prec(dim, 1);
        std::vector<double> values(4);
        std::vector<std::complex<double>> x(dim * 4, 0);
        for (int i = 0; i < 4; ++i)
        {
            x[i + i * dim] = 1;
        }
        hsolver::dense::ParallelDenseEigensolver parallel;
        hsolver::dense::GpuDenseEigensolver gpu;
        hsolver::DiagoLOBPCG<std::complex<double>> solver(
            prec.data(), 4, dim, block, layout, comm, backend, 0, false, hsolver::LobpcgLocking::Hard, parallel, gpu);
        solver.diag(hamilt_test_d, x.data(), dim, values.data(), 1e-8, 50, {});
    }

    void run_lobpcg_case(const std::string &calculation, const bool dependent)
    {
        std::cout.rdbuf(std::cerr.rdbuf());
#ifdef __MPI
        POOL_WORLD = MPI_COMM_SELF;
#endif
        using C = std::complex<double>;
        class DiagonalOperator : public IdentityHSOperator<C>
        {
          public:
            void hpsi(
                const C *x,
                C *hx,
                const int ld,
                const int count) const override
            {
                for (int j = 0; j < count; ++j)
                {
                    for (int i = 0; i < ld; ++i)
                    {
                        hx[i + j * ld] = double(i + 1) * x[i + j * ld];
                    }
                }
            }
        } diagonal;
        psi::Psi<C> ps;
        ps.resize(1, 4, 40);
        for (int j = 0; j < 4; ++j)
        {
            for (int i = 0; i < 40; ++i)
            {
                ps.get_pointer()[i + j * 40] = dependent ? C(.3, .1) : C(std::sin(.17 * (i + 1) * (j + 2)), .1);
            }
        }
        std::vector<double> prec(40, 1);
        std::vector<double> eig(4);
        const hsolver::HSOperator<C> &op = dependent ? hamilt_test_d : diagonal;
        hsolver::HSolverPW<C> solver(
            &pwbk, calculation, "pw", "lobpcg", false, 1, 1, 1, 1e-12, false, 4, false, 4, 1, "hard", 0, 0);
        hamiltSolvePsiK(solver, op, ps, prec, eig.data(), 1);
        std::exit(0);
    }

  private:
    int saved_diag_iter_max = 0;
    double saved_diag_thr = 0.0;
    int saved_scf_iter = 0;
    bool saved_need_subspace = false;
    double saved_avg_iter = 0.0;
};

#endif

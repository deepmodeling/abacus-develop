#ifdef __DDLA

#include "../evolve_psi.h"
#include "../evolve_psi_ddla.h"
#include "source_base/module_external/ddla_context.h"
#include "source_base/parallel_reduce.h"
#include "source_basis/module_ao/parallel_orbitals.h"
#include "source_io/module_parameter/parameter.h"

#include <ddla/ddla_config.h>
#include <gtest/gtest.h>
#include <mpi.h>

#include <algorithm>
#include <cmath>
#include <complex>
#include <cstddef>
#include <cstdint>
#include <fstream>
#include <tuple>
#include <vector>

/************************************************
 *  unit test of module_rt::evolve_psi with LibDDLA
 ***********************************************/

/**
 * - Tested function
 *   - evolve_psi with a LibDDLA context, td_propagator 0 (Crank-Nicolson),
 *     1 (Taylor), 2 (ETRS) and 3 (solve_propagation, also with the moving
 *     gauge P_k): one full step (half-step H and S, propagator, U*psi or the
 *     linear solve, normalization, band energies) runs in the handle's memory
 *     (ResidentPropagation::evolve) and gives the same psi and band energies
 *     as the ScaLAPACK path, on the CPU backend and, when LibDDLA has GPU
 *     support, on the GPU backend.
 *   - the host LibDDLA path kept for print_matrix gives the same result.
 *   - ResidentPropagation across steps: two k-points, several steps of two
 *     SCF iterations, the overlap changing (ion move, field-dependent phase),
 *     a saved H that differs from the last propagated one, and a boundary
 *     phase applied to the saved matrices: every step matches the ScaLAPACK
 *     path, and with a GPU handle the step uploads only H(t+dt), a changed
 *     S(t+dt), the normalization factors and invalid last-step matrices.
 */

namespace
{

using Complex = std::complex<double>;

// Grid-independent pseudo-random entry in [-0.5, 0.5) + i[-0.5, 0.5).
Complex test_entry(const int seed, const int irglb, const int icglb)
{
    const std::uint64_t seed64 = static_cast<std::uint64_t>(seed);
    const std::uint64_t row64 = static_cast<std::uint64_t>(irglb);
    const std::uint64_t col64 = static_cast<std::uint64_t>(icglb);
    std::uint64_t state = seed64 * 0x9E3779B97F4A7C15ULL + row64 * 0x100000001B3ULL + col64;
    double parts[2] = {0.0, 0.0};
    for (int k = 0; k < 2; ++k)
    {
        state += 0x9E3779B97F4A7C15ULL;
        std::uint64_t z = state;
        z = (z ^ (z >> 30)) * 0xBF58476D1CE4E5B9ULL;
        z = (z ^ (z >> 27)) * 0x94D049BB133111EBULL;
        z = z ^ (z >> 31);
        parts[k] = static_cast<double>(z >> 11) * (1.0 / 9007199254740992.0) - 0.5;
    }
    return Complex(parts[0], parts[1]);
}

// Local column-major block of the Hermitian matrix diag * I + scale * (R + R^H) / 2.
std::vector<Complex> hermitian_local(const Parallel_Blkcyclic& dist,
                                     const int seed,
                                     const double diag,
                                     const double scale)
{
    const std::size_t len = std::max<std::size_t>(dist.size(), 1);
    std::vector<Complex> local(len, Complex(0.0, 0.0));
    for (int jl = 0; jl < dist.ncloc(); ++jl)
    {
        for (int il = 0; il < dist.nrloc(); ++il)
        {
            const int irglb = dist.irglb(il);
            const int icglb = dist.icglb(jl);
            const Complex upper = test_entry(seed, irglb, icglb);
            const Complex lower = std::conj(test_entry(seed, icglb, irglb));
            const std::size_t idx = static_cast<std::size_t>(jl) * dist.nrloc() + il;
            local[idx] = 0.5 * scale * (upper + lower);
            if (irglb == icglb)
            {
                local[idx] += diag;
            }
        }
    }
    return local;
}

// Hamiltonian that hands evolve_psi the local blocks of H(t+dt) and S(t+dt).
class BlockHamiltonian : public hamilt::Hamilt<Complex>
{
  public:
    std::vector<Complex> h;
    std::vector<Complex> s;
    int nrow = 0;
    int ncol = 0;

    void matrix(hamilt::MatrixBlock<Complex>& hk, hamilt::MatrixBlock<Complex>& sk) override
    {
        hk.p = h.data();
        sk.p = s.data();
        hk.row = nrow;
        sk.row = nrow;
        hk.col = ncol;
        sk.col = ncol;
    }
};

// Distribution of the test layouts; every rank must own part of psi, as
// ABACUS requires in production runs.
void init_orbitals(Parallel_Orbitals& pv, const int nlocal, const int nband, const int nb, const bool swap_grid)
{
    pv.para_2d().init(nlocal, nlocal, nb, MPI_COMM_WORLD, swap_grid);
    const Parallel_Blkcyclic& dist = pv.para_2d();
    int ncol_bands = 0;
    for (int jl = 0; jl < dist.ncloc(); ++jl)
    {
        if (dist.icglb(jl) < nband)
        {
            ++ncol_bands;
        }
    }
    pv.ncol_bands = ncol_bands;
    pv.nrow_bands = dist.nrloc();
    pv.nloc_wfc = static_cast<long>(ncol_bands) * dist.nrloc();
    pv.set_wfc_and_mo_layouts(nlocal, nband);
}

std::vector<Complex> psi_local(const Parallel_Orbitals& pv, const int seed)
{
    const Parallel_Blkcyclic& dist = pv.para_2d();
    std::vector<Complex> psi(static_cast<std::size_t>(pv.nloc_wfc), Complex(0.0, 0.0));
    for (int jl = 0; jl < pv.ncol_bands; ++jl)
    {
        for (int il = 0; il < dist.nrloc(); ++il)
        {
            const std::size_t idx = static_cast<std::size_t>(jl) * dist.nrloc() + il;
            psi[idx] = test_entry(seed, dist.irglb(il), dist.icglb(jl));
        }
    }
    return psi;
}

double max_abs_diff(const std::vector<Complex>& a, const std::vector<Complex>& b)
{
    double diff = 0.0;
    for (std::size_t i = 0; i < a.size(); ++i)
    {
        diff = std::max(diff, std::abs(a[i] - b[i]));
    }
    Parallel_Reduce::reduce_max(diff);
    return diff;
}

double max_abs(const std::vector<Complex>& a)
{
    double norm = 0.0;
    for (std::size_t i = 0; i < a.size(); ++i)
    {
        norm = std::max(norm, std::abs(a[i]));
    }
    Parallel_Reduce::reduce_max(norm);
    return norm;
}

// A short step, so that the Taylor series stays accurate for |H| ~ 1.
void set_time_step()
{
    const_cast<Input_para&>(PARAM.inp).td_dt = 0.005;
}

// Run the backends LibDDLA was built with (false: CPU, true: GPU); the CPU
// backend is always built.
#if DDLA_HAS_GPU
const auto ddla_backends = testing::Values(false, true);
#else
const auto ddla_backends = testing::Values(false);
#endif

} // namespace

// Parameters: (nlocal, nband, block size, swap grid), propagator, GPU backend.
class EvolvePsiDdlaTest : public testing::TestWithParam<std::tuple<std::tuple<int, int, int, bool>, int, bool>>
{
  protected:
    std::ofstream log;
};

TEST_P(EvolvePsiDdlaTest, StepMatchesScalapack)
{
    const std::tuple<int, int, int, bool>& layout = std::get<0>(GetParam());
    const int propagator = std::get<1>(GetParam());
    const bool use_gpu = std::get<2>(GetParam());
    const int nlocal = std::get<0>(layout);
    const int nband = std::get<1>(layout);
    set_time_step();

    Parallel_Orbitals pv;
    init_orbitals(pv, nlocal, nband, std::get<2>(layout), std::get<3>(layout));
    const Parallel_Blkcyclic& dist = pv.para_2d();
    ASSERT_GT(pv.nloc_wfc, 0);

    BlockHamiltonian hamiltonian;
    hamiltonian.nrow = dist.nrloc();
    hamiltonian.ncol = dist.ncloc();
    const double s_scale = 0.2 / std::sqrt(static_cast<double>(nlocal));
    hamiltonian.h = hermitian_local(dist, 21, 0.0, 1.0);
    hamiltonian.s = hermitian_local(dist, 22, 1.0, s_scale);
    std::vector<Complex> h_last = hermitian_local(dist, 23, 0.0, 1.0);
    std::vector<Complex> s_last = hermitian_local(dist, 24, 1.0, s_scale);
    const std::vector<Complex> psi_last = psi_local(pv, 25);
    // propagator 3 also runs with the moving gauge P_k (Hermitian here).
    const std::vector<Complex> p_k = hermitian_local(dist, 26, 0.0, 0.1);

    const module_rt::EijOutputInfo output_info{-1.0, 0, 0, 0, 0, 0};
    const int print_matrix = 0;
    const int gauge_runs = propagator == 3 ? 2 : 1;
    for (int gauge_run = 0; gauge_run < gauge_runs; ++gauge_run)
    {
        const bool use_td_moving_gauge = gauge_run == 1;
        const std::size_t len_psi = psi_last.size();
        std::vector<Complex> psi_ref(len_psi, Complex(0.0, 0.0));
        std::vector<double> ekb_ref(nband, 0.0);
        const ModuleBase::DdlaContext* scalapack = nullptr;
        module_rt::evolve_psi(nband, nlocal, pv.para_2d(), pv.wfc_layout(), pv.mo_repr_layout(), &hamiltonian, psi_ref.data(), const_cast<Complex*>(psi_last.data()),
                              h_last.data(), s_last.data(), const_cast<Complex*>(p_k.data()), use_td_moving_gauge,
                              ekb_ref.data(), propagator, scalapack, log, print_matrix, output_info);

        ModuleBase::DdlaContext ddla;
        ddla.bind(dist, use_gpu);
        std::vector<Complex> psi_ddla(len_psi, Complex(0.0, 0.0));
        std::vector<double> ekb_ddla(nband, 0.0);
        module_rt::evolve_psi(nband, nlocal, pv.para_2d(), pv.wfc_layout(), pv.mo_repr_layout(), &hamiltonian, psi_ddla.data(), const_cast<Complex*>(psi_last.data()),
                              h_last.data(), s_last.data(), const_cast<Complex*>(p_k.data()), use_td_moving_gauge,
                              ekb_ddla.data(), propagator, &ddla, log, print_matrix, output_info);

        ASSERT_GT(max_abs(psi_ref), 1.0e-3);
        EXPECT_LT(max_abs_diff(psi_ref, psi_ddla), 1.0e-11 * nlocal)
            << "propagator=" << propagator << " gauge=" << use_td_moving_gauge << " gpu=" << use_gpu
            << " nlocal=" << nlocal << " nband=" << nband << " grid=" << dist.nrproc() << "x" << dist.ncproc();

        double ekb_scale = 0.0;
        for (int ib = 0; ib < nband; ++ib)
        {
            ekb_scale = std::max(ekb_scale, std::abs(ekb_ref[ib]));
        }
        ASSERT_GT(ekb_scale, 1.0e-3);
        for (int ib = 0; ib < nband; ++ib)
        {
            EXPECT_NEAR(ekb_ddla[ib], ekb_ref[ib], 1.0e-11 * nlocal)
                << "band " << ib << " propagator=" << propagator << " gpu=" << use_gpu;
        }
    }
}

INSTANTIATE_TEST_SUITE_P(Layouts,
                         EvolvePsiDdlaTest,
                         testing::Combine(testing::Values(std::make_tuple(40, 24, 4, false),
                                                          std::make_tuple(40, 24, 4, true),
                                                          std::make_tuple(37, 13, 4, false),
                                                          std::make_tuple(64, 48, 8, true)),
                                          testing::Values(0, 1, 2, 3),
                                          ddla_backends));

// The host LibDDLA path, kept for print_matrix, against ScaLAPACK.
// Parameters: propagator, GPU backend.
class EvolvePsiDdlaPrintTest : public testing::TestWithParam<std::tuple<int, bool>>
{
  protected:
    std::ofstream log; // not opened: the printed matrices are discarded
};

TEST_P(EvolvePsiDdlaPrintTest, HostPathMatchesScalapack)
{
    // The matrix printing indexes local blocks as if they were square.
    int nproc = 1;
    MPI_Comm_size(MPI_COMM_WORLD, &nproc);
    if (nproc != 1)
    {
        GTEST_SKIP() << "matrix printing needs one process";
    }
    const int propagator = std::get<0>(GetParam());
    const bool use_gpu = std::get<1>(GetParam());
    const int nlocal = 40;
    const int nband = 24;
    set_time_step();

    Parallel_Orbitals pv;
    init_orbitals(pv, nlocal, nband, 4, false);
    const Parallel_Blkcyclic& dist = pv.para_2d();
    ASSERT_GT(pv.nloc_wfc, 0);

    BlockHamiltonian hamiltonian;
    hamiltonian.nrow = dist.nrloc();
    hamiltonian.ncol = dist.ncloc();
    const double s_scale = 0.2 / std::sqrt(static_cast<double>(nlocal));
    hamiltonian.h = hermitian_local(dist, 31, 0.0, 1.0);
    hamiltonian.s = hermitian_local(dist, 32, 1.0, s_scale);
    std::vector<Complex> h_last = hermitian_local(dist, 33, 0.0, 1.0);
    std::vector<Complex> s_last = hermitian_local(dist, 34, 1.0, s_scale);
    std::vector<Complex> psi_last = psi_local(pv, 35);
    const module_rt::EijOutputInfo output_info{-1.0, 0, 0, 0, 0, 0};
    const bool use_td_moving_gauge = false;

    std::vector<Complex> psi_ref(psi_last.size(), Complex(0.0, 0.0));
    std::vector<double> ekb_ref(nband, 0.0);
    module_rt::evolve_psi(nband, nlocal, pv.para_2d(), pv.wfc_layout(), pv.mo_repr_layout(), &hamiltonian, psi_ref.data(), psi_last.data(), h_last.data(),
                          s_last.data(), nullptr, use_td_moving_gauge, ekb_ref.data(), propagator, nullptr, log, 1,
                          output_info);
    ModuleBase::DdlaContext ddla;
    ddla.bind(dist, use_gpu);
    std::vector<Complex> psi_ddla(psi_last.size(), Complex(0.0, 0.0));
    std::vector<double> ekb_ddla(nband, 0.0);
    module_rt::evolve_psi(nband, nlocal, pv.para_2d(), pv.wfc_layout(), pv.mo_repr_layout(), &hamiltonian, psi_ddla.data(), psi_last.data(), h_last.data(),
                          s_last.data(), nullptr, use_td_moving_gauge, ekb_ddla.data(), propagator, &ddla, log, 1,
                          output_info);
    ASSERT_GT(max_abs(psi_ref), 1.0e-3);
    EXPECT_LT(max_abs_diff(psi_ref, psi_ddla), 1.0e-11 * nlocal) << "propagator=" << propagator << " gpu=" << use_gpu;
    for (int ib = 0; ib < nband; ++ib)
    {
        EXPECT_NEAR(ekb_ddla[ib], ekb_ref[ib], 1.0e-11 * nlocal) << "band " << ib;
    }
}

INSTANTIATE_TEST_SUITE_P(Propagators,
                         EvolvePsiDdlaPrintTest,
                         testing::Combine(testing::Values(0, 1, 2, 3), ddla_backends));

// Several electronic steps with the matrices kept between steps, following
// the protocol of ESolver_KS_LCAO_TDDFT: per step, SCF iterations evolve
// every k-point from the same last-step matrices; store_h_s_psi then commits
// and overwrites the host last-step matrices; reset_matrix_boundary changes
// them outside a step and invalidates the copies.
// Parameters: propagator, GPU backend.
class ResidentPropagationTest : public testing::TestWithParam<std::tuple<int, bool>>
{
  protected:
    std::ofstream log;
};

TEST_P(ResidentPropagationTest, StepsMatchScalapack)
{
    const int propagator = std::get<0>(GetParam());
    const bool use_gpu = std::get<1>(GetParam());
    const int nlocal = 40;
    const int nband = 24;
    const int nks = 2;
    const int nsteps = 5;
    const int niter = 2;
    set_time_step();

    Parallel_Orbitals pv;
    init_orbitals(pv, nlocal, nband, 4, true);
    const Parallel_Blkcyclic& dist = pv.para_2d();
    ASSERT_GT(pv.nloc_wfc, 0);
    const double s_scale = 0.2 / std::sqrt(static_cast<double>(nlocal));
    const module_rt::EijOutputInfo output_info{-1.0, 0, 0, 0, 0, 0};
    const int print_matrix = 0;
    const bool use_td_moving_gauge = false;

    // S(step, k): the ions move before step 2; for k-point 1 S also changes
    // every step from step 3, like the field-dependent hybrid-gauge phase.
    auto overlap = [&](const int step, const int ik) -> std::vector<Complex> {
        int seed = 100 + ik;
        if (step >= 2)
        {
            seed = 200 + ik;
        }
        if (step >= 3 && ik == 1)
        {
            seed = 300 + step;
        }
        return hermitian_local(dist, seed, 1.0, s_scale);
    };
    auto hamilton = [&](const int step, const int iter, const int ik) -> std::vector<Complex> {
        return hermitian_local(dist, 1000 + 10 * step + iter + 100 * ik, 0.0, 1.0);
    };

    // Last-step matrices of the ScaLAPACK (ref) and LibDDLA (dd) runs.
    std::vector<std::vector<Complex>> h_ref(nks);
    std::vector<std::vector<Complex>> s_ref(nks);
    std::vector<std::vector<Complex>> psi_last_ref(nks);
    for (int ik = 0; ik < nks; ++ik)
    {
        h_ref[ik] = hermitian_local(dist, 50 + ik, 0.0, 1.0);
        s_ref[ik] = overlap(0, ik);
        psi_last_ref[ik] = psi_local(pv, 60 + ik);
    }
    std::vector<std::vector<Complex>> h_dd = h_ref;
    std::vector<std::vector<Complex>> s_dd = s_ref;
    std::vector<std::vector<Complex>> psi_last_dd = psi_last_ref;
    std::vector<std::vector<Complex>> psi_ref(nks, std::vector<Complex>(psi_last_ref[0].size()));
    std::vector<std::vector<Complex>> psi_dd = psi_ref;

    ModuleBase::DdlaContext ddla;
    ddla.bind(dist, use_gpu);
    module_rt::ResidentPropagation resident;
    BlockHamiltonian hamiltonian;
    hamiltonian.nrow = dist.nrloc();
    hamiltonian.ncol = dist.ncloc();
    const ModuleBase::DdlaContext* scalapack = nullptr;

    std::vector<std::size_t> step_uploads(nsteps, 0);
    std::vector<std::size_t> step_downloads(nsteps, 0);
    double max_psi_diff = 0.0;
    double max_ekb_diff = 0.0;
    for (int step = 0; step < nsteps; ++step)
    {
        if (step == 4)
        {
            // Rebinding or destroying the context first releases the copies.
            resident.release();
        }
        const std::size_t uploads_before = resident.uploads();
        const std::size_t downloads_before = resident.downloads();
        for (int iter = 0; iter < niter; ++iter)
        {
            for (int ik = 0; ik < nks; ++ik)
            {
                hamiltonian.h = hamilton(step, iter, ik);
                hamiltonian.s = overlap(step, ik);
                std::vector<double> ekb_ref(nband, 0.0);
                std::vector<double> ekb_dd(nband, 0.0);
                module_rt::evolve_psi(nband, nlocal, pv.para_2d(), pv.wfc_layout(), pv.mo_repr_layout(), &hamiltonian, psi_ref[ik].data(), psi_last_ref[ik].data(),
                                      h_ref[ik].data(), s_ref[ik].data(), nullptr, use_td_moving_gauge, ekb_ref.data(),
                                      propagator, scalapack, log, print_matrix, output_info);
                module_rt::evolve_psi(nband, nlocal, pv.para_2d(), pv.wfc_layout(), pv.mo_repr_layout(), &hamiltonian, psi_dd[ik].data(), psi_last_dd[ik].data(),
                                      h_dd[ik].data(), s_dd[ik].data(), nullptr, use_td_moving_gauge, ekb_dd.data(),
                                      propagator, &ddla, log, print_matrix, output_info, &resident, ik);
                const double psi_diff = max_abs_diff(psi_ref[ik], psi_dd[ik]);
                EXPECT_LT(psi_diff, 1.0e-10 * nlocal)
                    << "step " << step << " iter " << iter << " k " << ik << " propagator=" << propagator;
                max_psi_diff = std::max(max_psi_diff, psi_diff);
                for (int ib = 0; ib < nband; ++ib)
                {
                    max_ekb_diff = std::max(max_ekb_diff, std::abs(ekb_ref[ib] - ekb_dd[ib]));
                }
            }
        }
        // store_h_s_psi; at step 1 the saved H of k-point 0 differs from the
        // H of the last propagation (as EXX or DFT+U updates can make it).
        for (int ik = 0; ik < nks; ++ik)
        {
            std::vector<Complex> h_store = hamilton(step, niter - 1, ik);
            if (step == 1 && ik == 0)
            {
                const std::vector<Complex> change = hermitian_local(dist, 77, 0.0, 1.0e-3);
                for (std::size_t i = 0; i < h_store.size(); ++i)
                {
                    h_store[i] += change[i];
                }
            }
            const std::vector<Complex> s_store = overlap(step, ik);
            resident.commit(ik, module_rt::LaststepMatrix::wavefunction, psi_dd[ik].data(), psi_last_dd[ik].data());
            resident.commit(ik, module_rt::LaststepMatrix::hamiltonian, h_store.data(), h_dd[ik].data());
            resident.commit(ik, module_rt::LaststepMatrix::overlap, s_store.data(), s_dd[ik].data());
            psi_last_dd[ik] = psi_dd[ik];
            h_dd[ik] = h_store;
            s_dd[ik] = s_store;
            psi_last_ref[ik] = psi_ref[ik];
            h_ref[ik] = h_store;
            s_ref[ik] = s_store;
        }
        if (step == 2)
        {
            // reset_matrix_boundary: a phase on the rows of some orbitals of
            // k-point 1 in the saved H, S and psi.
            const Complex phase(std::cos(0.3), std::sin(0.3));
            for (int il = 0; il < dist.nrloc(); ++il)
            {
                if (dist.irglb(il) % 7 != 0)
                {
                    continue;
                }
                for (int jl = 0; jl < dist.ncloc(); ++jl)
                {
                    const std::size_t idx = static_cast<std::size_t>(jl) * dist.nrloc() + il;
                    h_ref[1][idx] *= phase;
                    s_ref[1][idx] *= phase;
                    h_dd[1][idx] *= phase;
                    s_dd[1][idx] *= phase;
                }
                for (int jl = 0; jl < pv.ncol_bands; ++jl)
                {
                    const std::size_t idx = static_cast<std::size_t>(jl) * dist.nrloc() + il;
                    psi_last_ref[1][idx] *= phase;
                    psi_last_dd[1][idx] *= phase;
                }
            }
            resident.invalidate_laststep();
        }
        step_uploads[step] = resident.uploads() - uploads_before;
        step_downloads[step] = resident.downloads() - downloads_before;
    }
    GTEST_LOG_(INFO) << "propagator " << propagator << " gpu " << use_gpu << ": max psi diff " << max_psi_diff
                     << ", max ekb diff " << max_ekb_diff;

    if (!use_gpu)
    {
        // A CPU handle borrows the host matrices.
        EXPECT_EQ(resident.uploads(), 0u);
        EXPECT_EQ(resident.downloads(), 0u);
        return;
    }
    // Uploads and downloads per k-point and SCF iteration: H(t+dt) and the
    // normalization factors; Eij twice and psi.
    const std::size_t per_iteration_up = static_cast<std::size_t>(nks * niter * 2);
    const std::size_t per_iteration_down = static_cast<std::size_t>(nks * niter * 3);
    for (int step = 0; step < nsteps; ++step)
    {
        EXPECT_EQ(step_downloads[step], per_iteration_down) << "step " << step;
    }
    // Step 1: H(t), S(t) and psi(t) are the promoted copies; S(t+dt) is S(t).
    EXPECT_EQ(step_uploads[1], per_iteration_up);
    // Step 2: the ions moved (one S(t+dt) per k-point) and H(t) of k-point 0
    // was saved with another value.
    EXPECT_EQ(step_uploads[2], per_iteration_up + nks + 1);
    // Step 3: every last-step copy was invalidated (H, psi and, except for
    // ETRS, S per k-point); S(t+dt) of k-point 1 changed; ETRS keeps no S(t)
    // copy, so S(t+dt) of k-point 0 is uploaded too.
    const std::size_t last_per_k = propagator == 2 ? 2 : 3;
    EXPECT_EQ(step_uploads[3], per_iteration_up + nks * last_per_k + 2 - (propagator == 2 ? 0 : 1));
}

INSTANTIATE_TEST_SUITE_P(Propagators,
                         ResidentPropagationTest,
                         testing::Combine(testing::Values(0, 1, 2, 3), ddla_backends));

int main(int argc, char** argv)
{
    MPI_Init(&argc, &argv);
    testing::InitGoogleTest(&argc, argv);
    const int result = RUN_ALL_TESTS();
    MPI_Finalize();
    return result;
}

#endif // __DDLA

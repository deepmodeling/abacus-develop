#ifdef __DDLA

#include "source_base/block_cyclic_distribution.h"
#include "source_base/matrix_block.h"
#include "source_base/module_external/ddla_context.h"
#include "source_base/parallel_reduce.h"
#include "source_hsolver/diago_ddla.h"
#include "source_hsolver/unittests/diago_elpa_utils.h"
#include "source_psi/psi.h"

#include <ddla/ddla.h>
#include <gtest/gtest.h>
#include <mpi.h>

#include <algorithm>
#include <cmath>
#include <complex>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <string>
#include <tuple>
#include <vector>

/************************************************
 *  unit test of hsolver::DiagoDdla
 ***********************************************/

/**
 * - Tested function
 *   - DiagoDdla::diag on the Si2 and Si64 H/S matrices, gamma-only (double)
 *     and k-point (complex), for the CPU and/or GPU LibDDLA backend:
 *     - the lowest nbands eigenvalues match LAPACK hegv;
 *     - the eigenvectors satisfy H C = S C diag(e) and C^H S C = I;
 *     - the caller's H and S are left unchanged.
 *   - DiagoDdla::diag with a DdlaResidency on the same matrices, two k points
 *     with different H and S:
 *     - repeated solves with new H reuse the kept factor of S: S is not read
 *       again (its buffer then holds NaN) and every solve matches LAPACK;
 *     - the kept eigenvectors equal those copied to psi;
 *     - a new S is ignored until release(), and used after it.
 */

namespace
{

double conj_value(const double x)
{
    return x;
}

std::complex<double> conj_value(const std::complex<double>& x)
{
    return std::conj(x);
}

struct DiagCase
{
    std::string hfile;
    std::string sfile;
    int nb;
};

// Reads a global H or S matrix (element (i, j) at i * n + j) and completes its
// lower triangle as the conjugate of the upper one.
template <typename T>
std::vector<T> read_hermitian(const std::string& fname, int& n)
{
    std::vector<T> matrix;
    const bool ok = LCAO_DIAGO_TEST::read_hs<std::vector<T>>(fname, matrix);
    EXPECT_TRUE(ok) << fname;
    n = static_cast<int>(std::lround(std::sqrt(static_cast<double>(matrix.size()))));
    for (int i = 0; i < n; ++i)
    {
        for (int j = i + 1; j < n; ++j)
        {
            matrix[j * n + i] = conj_value(matrix[i * n + j]);
        }
    }
    return matrix;
}

// Local column-major block (leading dimension lld) of a global matrix.
template <typename T>
std::vector<T> local_block(const BlockCyclicDistribution& dist, const std::vector<T>& global, const int n)
{
    const int lld = dist.desc()[8];
    std::vector<T> local(static_cast<std::size_t>(lld) * std::max(dist.ncloc(), 1), T(0.0));
    for (int jl = 0; jl < dist.ncloc(); ++jl)
    {
        for (int il = 0; il < dist.nrloc(); ++il)
        {
            local[static_cast<std::size_t>(jl) * lld + il] = global[dist.irglb(il) * n + dist.icglb(jl)];
        }
    }
    return local;
}

// Number of local columns of the leading nbands columns of the layout of dist.
int local_bands(const BlockCyclicDistribution& dist, const int nbands)
{
    int ncol_bands = 0;
    for (int jl = 0; jl < dist.ncloc(); ++jl)
    {
        if (dist.icglb(jl) < nbands)
        {
            ++ncol_bands;
        }
    }
    return ncol_bands;
}

// Checks the nbands eigenpairs (e, psi of the current k point) of the global
// H and S against LAPACK, and their residual and S-orthonormality.
template <typename T>
void check_eigenpairs(const std::vector<T>& h,
                      const std::vector<T>& s,
                      const int n,
                      const int nbands,
                      const BlockCyclicDistribution& dist,
                      const psi::Psi<T>& psi,
                      const std::vector<double>& e)
{
    int rank = 0;
    MPI_Comm_rank(MPI_COMM_WORLD, &rank);
    const int lld = dist.desc()[8];
    const int ncol_bands = local_bands(dist, nbands);
    // Global eigenvectors C(i, j) at i * nbands + j on every rank.
    std::vector<T> c(static_cast<std::size_t>(n) * nbands, T(0.0));
    for (int jl = 0; jl < ncol_bands; ++jl)
    {
        for (int il = 0; il < dist.nrloc(); ++il)
        {
            c[dist.irglb(il) * nbands + dist.icglb(jl)] = psi.get_pointer()[static_cast<std::size_t>(jl) * lld + il];
        }
    }
    const int c_size = static_cast<int>(c.size());
    Parallel_Reduce::reduce_all(c.data(), c_size);

    if (rank != 0)
    {
        return;
    }
    std::vector<double> e_ref(n, 0.0);
    std::vector<T> h_ref = h;
    std::vector<T> s_ref = s;
    int n_ref = n;
    LCAO_DIAGO_TEST::lapack_diago(h_ref.data(), s_ref.data(), e_ref.data(), n_ref);
    double eig_err = 0.0;
    for (int i = 0; i < nbands; ++i)
    {
        eig_err = std::max(eig_err, std::abs(e[i] - e_ref[i]));
    }
    EXPECT_LT(eig_err, 1e-9);

    // hc = H C, sc = S C; residual H C - S C diag(e) and overlap C^H S C - I.
    double h_norm = 0.0;
    for (const T& x: h)
    {
        h_norm = std::max(h_norm, std::abs(x));
    }
    std::vector<T> sc(static_cast<std::size_t>(n) * nbands, T(0.0));
    double residual = 0.0;
    for (int i = 0; i < n; ++i)
    {
        for (int j = 0; j < nbands; ++j)
        {
            T hc = T(0.0);
            T sc_ij = T(0.0);
            for (int k = 0; k < n; ++k)
            {
                hc += h[i * n + k] * c[k * nbands + j];
                sc_ij += s[i * n + k] * c[k * nbands + j];
            }
            sc[i * nbands + j] = sc_ij;
            residual = std::max(residual, std::abs(hc - sc_ij * e[j]));
        }
    }
    double overlap = 0.0;
    for (int a = 0; a < nbands; ++a)
    {
        for (int b = 0; b < nbands; ++b)
        {
            T csc = T(0.0);
            for (int k = 0; k < n; ++k)
            {
                csc += conj_value(c[k * nbands + a]) * sc[k * nbands + b];
            }
            const double target = (a == b) ? 1.0 : 0.0;
            overlap = std::max(overlap, std::abs(csc - T(target)));
        }
    }
    EXPECT_LT(residual / h_norm, 1e-8);
    EXPECT_LT(overlap, 1e-9);
}

template <typename T>
void run_case(const DiagCase& dc, const bool gpu)
{
    int n = 0;
    std::vector<T> h = read_hermitian<T>(dc.hfile, n);
    std::vector<T> s = read_hermitian<T>(dc.sfile, n);
    ASSERT_GT(n, 0);
    const int nbands = n / 2;

    BlockCyclicDistribution dist;
    dist.init(n, n, dc.nb, MPI_COMM_WORLD, false);
    const int lld = dist.desc()[8];
    const std::vector<T> h_local = local_block(dist, h, n);
    const std::vector<T> s_local = local_block(dist, s, n);
    std::vector<T> h_work = h_local;
    std::vector<T> s_work = s_local;
    ModuleBase::MatrixBlock<T> hk{h_work.data(),
                                  static_cast<std::size_t>(dist.nrloc()),
                                  static_cast<std::size_t>(dist.ncloc()),
                                  dist.desc()};
    ModuleBase::MatrixBlock<T> sk{s_work.data(),
                                  static_cast<std::size_t>(dist.nrloc()),
                                  static_cast<std::size_t>(dist.ncloc()),
                                  dist.desc()};

    psi::Psi<T> psi;
    psi.resize(1, std::max(local_bands(dist, nbands), 1), lld);

    ModuleBase::DdlaContext ddla;
    ddla.bind(dist, gpu);
    std::vector<double> e(nbands, 0.0);
    hsolver::DiagoDdla<T> solver(ddla, n, nbands);
    solver.diag(hk, sk, psi, e.data());

    EXPECT_EQ(h_work, h_local);
    EXPECT_EQ(s_work, s_local);
    check_eigenpairs(h, s, n, nbands, dist, psi, e);
}

// Uniform value in [-1, 1) from a 64-bit key (splitmix64).
double hashed_value(std::uint64_t key)
{
    key += 0x9e3779b97f4a7c15ULL;
    key = (key ^ (key >> 30)) * 0xbf58476d1ce4e5b9ULL;
    key = (key ^ (key >> 27)) * 0x94d049bb133111ebULL;
    key = key ^ (key >> 31);
    return static_cast<double>(key >> 11) / static_cast<double>(1ULL << 52) - 1.0;
}

double hashed_entry(const double*, const std::uint64_t key)
{
    return hashed_value(key);
}

std::complex<double> hashed_entry(const std::complex<double>*, const std::uint64_t key)
{
    return {hashed_value(2 * key), hashed_value(2 * key + 1)};
}

// a + scale * R for a hashed Hermitian R with seed seed (element (i, j) at i * n + j).
template <typename T>
std::vector<T> perturbed(const std::vector<T>& a, const int n, const double scale, const std::uint64_t seed)
{
    std::vector<T> b = a;
    for (int i = 0; i < n; ++i)
    {
        for (int j = i; j < n; ++j)
        {
            const std::uint64_t key = (seed * 1000003ULL + i) * 1000003ULL + j;
            T r = hashed_entry(static_cast<const T*>(nullptr), key);
            if (i == j)
            {
                r = T(std::real(r));
            }
            b[i * n + j] += scale * r;
            if (i != j)
            {
                b[j * n + i] += scale * conj_value(r);
            }
        }
    }
    return b;
}

// a + shift * I
template <typename T>
std::vector<T> shifted(const std::vector<T>& a, const int n, const double shift)
{
    std::vector<T> b = a;
    for (int i = 0; i < n; ++i)
    {
        b[i * n + i] += shift;
    }
    return b;
}

// Solves the k point ik of a kept DdlaResidency with the global H and S;
// S_local is what the solver gets as S(k).
template <typename T>
void resident_solve(hsolver::DiagoDdla<T>& solver,
                    hsolver::DdlaResidency<T>& resident,
                    const BlockCyclicDistribution& dist,
                    const std::vector<T>& h,
                    const int n,
                    std::vector<T>& s_local,
                    const int ik,
                    psi::Psi<T>& psi,
                    std::vector<double>& e)
{
    std::vector<T> h_local = local_block(dist, h, n);
    const std::vector<T> h_before = h_local;
    ModuleBase::MatrixBlock<T> hk{h_local.data(),
                                  static_cast<std::size_t>(dist.nrloc()),
                                  static_cast<std::size_t>(dist.ncloc()),
                                  dist.desc()};
    ModuleBase::MatrixBlock<T> sk{s_local.data(),
                                  static_cast<std::size_t>(dist.nrloc()),
                                  static_cast<std::size_t>(dist.ncloc()),
                                  dist.desc()};
    psi.fix_k(ik);
    solver.diag(hk, sk, ik, resident, psi, e.data());
    EXPECT_EQ(h_local, h_before);
}

template <typename T>
void run_resident_case(const DiagCase& dc, const bool gpu)
{
    int n = 0;
    const std::vector<T> h0 = read_hermitian<T>(dc.hfile, n);
    const std::vector<T> s0 = read_hermitian<T>(dc.sfile, n);
    ASSERT_GT(n, 0);
    const int nbands = n / 2;
    const int nks = 2;
    // Two k points with different H and S.
    const std::vector<std::vector<T>> h = {h0, perturbed(h0, n, 0.05, 11)};
    const std::vector<std::vector<T>> s = {s0, shifted(s0, n, 0.1)};

    BlockCyclicDistribution dist;
    dist.init(n, n, dc.nb, MPI_COMM_WORLD, false);
    const int lld = dist.desc()[8];
    const int ncol_bands = local_bands(dist, nbands);
    psi::Psi<T> psi;
    psi.resize(nks, std::max(ncol_bands, 1), lld);

    ModuleBase::DdlaContext ddla;
    ddla.bind(dist, gpu);
    hsolver::DiagoDdla<T> solver(ddla, n, nbands);
    std::vector<double> e(nbands, 0.0);
    {
        hsolver::DdlaResidency<T> resident;
        EXPECT_TRUE(resident.empty());
        const std::vector<T> nan_block(local_block(dist, s0, n).size(), T(std::numeric_limits<double>::quiet_NaN()));
        for (int step = 0; step < 3; ++step)
        {
            for (int ik = 0; ik < nks; ++ik)
            {
                // After the first solve of a k point S is not read again.
                std::vector<T> s_local = (step == 0) ? local_block(dist, s[ik], n) : nan_block;
                const std::vector<T> h_step = perturbed(h[ik], n, 0.02 * step, 100 + step);
                resident_solve(solver, resident, dist, h_step, n, s_local, ik, psi, e);
                check_eigenpairs(h_step, s[ik], n, nbands, dist, psi, e);
                // The kept eigenvectors are those copied to psi.
                ASSERT_EQ(resident.eigenvectors().size(), static_cast<std::size_t>(step == 0 ? ik + 1 : nks));
                std::vector<T> kept(static_cast<std::size_t>(lld) * std::max(ncol_bands, 1), T(0.0));
                if (dist.nrloc() > 0 && ncol_bands > 0)
                {
                    resident.eigenvectors()[ik].copy_to_host(kept.data());
                    const std::size_t count = static_cast<std::size_t>(lld) * ncol_bands;
                    EXPECT_TRUE(std::equal(kept.begin(), kept.begin() + count, psi.get_pointer()));
                }
            }
        }

        // A new S of k point 0 is ignored while its factor is kept ...
        const std::vector<T> s_new = shifted(s0, n, 0.05);
        std::vector<T> s_local = local_block(dist, s_new, n);
        resident_solve(solver, resident, dist, h[0], n, s_local, 0, psi, e);
        check_eigenpairs(h[0], s[0], n, nbands, dist, psi, e);
        // ... and used after release().
        resident.release();
        EXPECT_TRUE(resident.empty());
        for (int ik = 0; ik < nks; ++ik)
        {
            const std::vector<T>& s_k = (ik == 0) ? s_new : s[ik];
            s_local = local_block(dist, s_k, n);
            const std::vector<T> s_before = s_local;
            resident_solve(solver, resident, dist, h[ik], n, s_local, ik, psi, e);
            EXPECT_EQ(s_local, s_before);
            check_eigenpairs(h[ik], s_k, n, nbands, dist, psi, e);
        }
        // The kept matrices are released before the handle.
    }
}

std::vector<bool> ddla_backends()
{
    std::vector<bool> backends;
    backends.push_back(false);
#if DDLA_HAS_GPU
    backends.push_back(true);
#endif
    return backends;
}

const std::vector<DiagCase> gamma_cases = {{"H-GammaOnly-Si2.dat", "S-GammaOnly-Si2.dat", 1},
                                           {"H-GammaOnly-Si64.dat", "S-GammaOnly-Si64.dat", 32},
                                           {"H-GammaOnly-Si64.dat", "S-GammaOnly-Si64.dat", 7}};
const std::vector<DiagCase> kpoint_cases = {{"H-KPoints-Si2.dat", "S-KPoints-Si2.dat", 1},
                                            {"H-KPoints-Si2.dat", "S-KPoints-Si2.dat", 3},
                                            {"H-KPoints-Si64.dat", "S-KPoints-Si64.dat", 32}};

} // namespace

class DiagoDdlaTest : public ::testing::TestWithParam<std::tuple<int, bool>>
{
};

TEST_P(DiagoDdlaTest, GammaOnly)
{
    run_case<double>(gamma_cases[std::get<0>(GetParam())], std::get<1>(GetParam()));
}

TEST_P(DiagoDdlaTest, KPoints)
{
    run_case<std::complex<double>>(kpoint_cases[std::get<0>(GetParam())], std::get<1>(GetParam()));
}

TEST_P(DiagoDdlaTest, GammaOnlyResident)
{
    run_resident_case<double>(gamma_cases[std::get<0>(GetParam())], std::get<1>(GetParam()));
}

TEST_P(DiagoDdlaTest, KPointsResident)
{
    run_resident_case<std::complex<double>>(kpoint_cases[std::get<0>(GetParam())], std::get<1>(GetParam()));
}

INSTANTIATE_TEST_SUITE_P(Cases,
                         DiagoDdlaTest,
                         ::testing::Combine(::testing::Values(0, 1, 2), ::testing::ValuesIn(ddla_backends())));

int main(int argc, char** argv)
{
    MPI_Init(&argc, &argv);
    testing::InitGoogleTest(&argc, argv);
    int rank = 0;
    MPI_Comm_rank(MPI_COMM_WORLD, &rank);
    ::testing::TestEventListeners& listeners = ::testing::UnitTest::GetInstance()->listeners();
    if (rank != 0)
    {
        delete listeners.Release(listeners.default_result_printer());
    }
    const int result = RUN_ALL_TESTS();
    MPI_Finalize();
    return result;
}

#endif // __DDLA

#include <gtest/gtest.h>
#include "../zeq_solver.h"
#include "source_base/parallel_cell.h"
#include "source_base/parallel_reduce.h"
#include "../zeqlin_solv.h"

#include <algorithm>
#include <cmath>
#include <complex>
#include <stdexcept>
#include <vector>

#include "source_lcao/module_lr/utils/lr_util.h"
#ifdef __DDLA
#include "source_base/module_external/ddla_context.h"

#include <ddla/ddla_config.h>
#endif

// The distributed Z-vector solvers are checked against the replicated LAPACK solve
// (`LR_Util::lapack_linear_solver`) on matrices generated identically on every rank.
namespace
{
    /// Backend of a distributed solve: ScaLAPACK (no handle) or a LibDDLA CPU/GPU handle.
    enum class Backend
    {
        scalapack,
        ddla_cpu,
        ddla_gpu
    };

    /// Runs `solve` with the context of `backend` bound to the grid of `pa`.
    template <typename Solve>
    void with_backend(const Backend backend, const BlockCyclicDistribution& pa, Solve solve)
    {
#ifdef __DDLA
        ModuleBase::DdlaContext context;
        if (backend != Backend::scalapack)
        {
            context.bind(pa, backend == Backend::ddla_gpu);
            solve(&context);
            return;
        }
#else
        (void)pa;
        EXPECT_TRUE(backend == Backend::scalapack);
#endif
        solve(static_cast<const ModuleBase::DdlaContext*>(nullptr));
    }

    // deterministic pseudo-random entry in [-1, 1], identical on every rank
    double entry(const int i, const int j, const int salt)
    {
        return std::sin(0.7 * i + 1.3 * j + 0.37 * salt + 0.1 * i * j);
    }
    double conj_if_complex(const double v)
    {
        return v;
    }
    std::complex<double> conj_if_complex(const std::complex<double>& v)
    {
        return std::conj(v);
    }
    template <typename T> T make_value(const double re, const double im);
    template <>
    double make_value<double>(const double re, const double im)
    {
        return re;
    }
    template <> std::complex<double> make_value<std::complex<double>>(const double re, const double im)
    {
        return std::complex<double>(re, im);
    }

    /// column-major n x n Hermitian matrix; positive definite when `shift` > n
    template <typename T>
    std::vector<T> hermitian_matrix(const int n, const double shift)
    {
        std::vector<T> a(static_cast<std::size_t>(n) * n);
        for (int j = 0; j < n; ++j)
        {
            for (int i = 0; i <= j; ++i)
            {
                const T v = make_value<T>(entry(i, j, 0), entry(i, j, 1));
                a[j * n + i] = v;
                a[i * n + j] = conj_if_complex(v);
            }
            a[j * n + j] = T(entry(j, j, 2) + shift);
        }
        return a;
    }

    template <typename T>
    std::vector<T> rhs_matrix(const int n, const int nrhs)
    {
        std::vector<T> b(static_cast<std::size_t>(n) * nrhs);
        for (int j = 0; j < nrhs; ++j)
        {
            for (int i = 0; i < n; ++i)
            {
                b[j * n + i] = make_value<T>(entry(i, j, 3), entry(i, j, 4));
            }
        }
        return b;
    }

    template <typename T>
    std::vector<T> to_local(const std::vector<T>& full, const Parallel_Blkcyclic& pv)
    {
        const int nrow = pv.nrglb();
        std::vector<T> loc(pv.size());
        for (int lc = 0; lc < pv.ncloc(); ++lc)
        {
            for (int lr = 0; lr < pv.nrloc(); ++lr)
            {
                loc[lc * pv.nrloc() + lr] = full[pv.icglb(lc) * nrow + pv.irglb(lr)];
            }
        }
        return loc;
    }

    void expect_near(const double a, const double b)
    {
        EXPECT_NEAR(a, b, 1e-10);
    }
    void expect_near(const std::complex<double>& a, const std::complex<double>& b)
    {
        EXPECT_NEAR(a.real(), b.real(), 1e-10);
        EXPECT_NEAR(a.imag(), b.imag(), 1e-10);
    }

    /// solve the distributed system with `solver` and compare with LAPACK on `a_ref`
    template <typename T>
    void check_against_lapack(void (*solver)(const ModuleBase::DdlaContext*, T*, T*, const Parallel_Blkcyclic&, const Parallel_Blkcyclic&),
        const std::vector<T>& a_in, const std::vector<T>& a_ref, const int n, const int nrhs, const int nb,
        const Backend backend = Backend::scalapack)
    {
        const std::vector<T> b = rhs_matrix<T>(n, nrhs);
        std::vector<T> x_ref(b.size());
        LR_Util::lapack_linear_solver(a_ref.data(), x_ref.data(), b.data(), n, nrhs);

        Parallel_Blkcyclic pa;
        LR_Util::setup_2d_division(pa, nb, n, n);
        Parallel_Blkcyclic pb;
        LR_Util::setup_2d_division(pb, nb, n, nrhs, pa.ictxt());
        std::vector<T> a_loc = to_local(a_in, pa);
        std::vector<T> x_loc = to_local(b, pb);
        with_backend(backend, pa, [&](const ModuleBase::DdlaContext* ddla) {
            solver(ddla, a_loc.data(), x_loc.data(), pa, pb);
        });

        std::vector<T> x(b.size(), T(0));
        LR_Util::gather_2d_to_full(pb, x_loc.data(), x.data(), false, n, nrhs);
        for (std::size_t i = 0; i < x.size(); ++i)
        {
            expect_near(x[i], x_ref[i]);
        }
    }

    template <typename T>
    void check_cholesky_failure(const double pivot, const Backend backend = Backend::scalapack)
    {
        const int n = 20;
        const int nb = 3;
        const int failing_index = 10; // Put the failure beyond the first distributed block.
        std::vector<T> a(n * n, T(0));
        for (int i = 0; i < n; ++i)
        {
            a[i * n + i] = T(1);
        }
        a[failing_index * n + failing_index] = T(pivot);
        Parallel_Blkcyclic pa;
        LR_Util::setup_2d_division(pa, nb, n, n);
        Parallel_Blkcyclic pb;
        LR_Util::setup_2d_division(pb, nb, n, 1, pa.ictxt());
        std::vector<T> a_loc = to_local(a, pa);
        const std::vector<T> rhs = rhs_matrix<T>(n, 1);
        std::vector<T> b_loc = to_local(rhs, pb);
        std::string error;
        with_backend(backend, pa, [&](const ModuleBase::DdlaContext* ddla) {
        try
        {
                LR::scalapack_cholesky_linear_solver<T>(ddla, a_loc.data(), b_loc.data(), pa, pb);
        }
        catch (const std::runtime_error& failure)
        {
            error = failure.what();
        }
        });
        EXPECT_NE(error.find("info=11"), std::string::npos) << error;
        EXPECT_NE(error.find("lr_grad_solver=scalapack (LU)"), std::string::npos) << error;
        if (pivot < 0.)
        {
            // Indefiniteness invalidates Cholesky, but this nonsingular matrix is solvable by LU.
            check_against_lapack<T>(&LR::scalapack_linear_solver<T>, a, a, n, 1, nb, backend);
        }
    }

}

class ZeqLinearSolverTest : public testing::Test
{
  public:
    // (n, nrhs, nb): n not a multiple of nb, a single rhs, and nb = 1
    const std::vector<std::vector<int>> sizes{ {37, 3, 4}, {20, 1, 3}, {9, 2, 1} };
};

TEST_F(ZeqLinearSolverTest, ScalapackDouble)
{
    for (const std::vector<int>& s : sizes)
    {
        const std::vector<double> a = hermitian_matrix<double>(s[0], s[0] + 1.0);
        check_against_lapack<double>(&LR::scalapack_linear_solver<double>, a, a, s[0], s[1], s[2]);
    }
}

TEST_F(ZeqLinearSolverTest, ScalapackComplex)
{
    typedef std::complex<double> C;
    for (const std::vector<int>& s : sizes)
    {
        const std::vector<C> a = hermitian_matrix<C>(s[0], s[0] + 1.0);
        check_against_lapack<C>(&LR::scalapack_linear_solver<C>, a, a, s[0], s[1], s[2]);
    }
}

TEST_F(ZeqLinearSolverTest, ScalapackNonSymmetric)
{
    // LU must not assume symmetry: perturb with an antisymmetric part
    for (const std::vector<int>& s : sizes)
    {
        const int n = s[0];
        std::vector<double> a = hermitian_matrix<double>(n, n + 1.0);
        for (int j = 0; j < n; ++j)
        {
            for (int i = 0; i < j; ++i)
            {
                a[j * n + i] += 0.3 * entry(i, j, 5);
                a[i * n + j] -= 0.3 * entry(i, j, 5);
            }
        }
        check_against_lapack<double>(&LR::scalapack_linear_solver<double>, a, a, n, s[1], s[2]);
    }
}

TEST_F(ZeqLinearSolverTest, ScalapackCholDouble)
{
    for (const std::vector<int>& s : sizes)
    {
        const std::vector<double> a = hermitian_matrix<double>(s[0], s[0] + 1.0);
        check_against_lapack<double>(&LR::scalapack_cholesky_linear_solver<double>, a, a, s[0], s[1], s[2]);
    }
}

TEST_F(ZeqLinearSolverTest, ScalapackCholComplex)
{
    typedef std::complex<double> C;
    for (const std::vector<int>& s : sizes)
    {
        const std::vector<C> a = hermitian_matrix<C>(s[0], s[0] + 1.0);
        check_against_lapack<C>(&LR::scalapack_cholesky_linear_solver<C>, a, a, s[0], s[1], s[2]);
    }
}

TEST_F(ZeqLinearSolverTest, ScalapackCholSolvesHermitianPart)
{
    // A slightly non-symmetric input is solved as (A + A^T)/2
    for (const std::vector<int>& s : sizes)
    {
        const int n = s[0];
        const std::vector<double> a_sym = hermitian_matrix<double>(n, n + 1.0);
        std::vector<double> a = a_sym;
        for (int j = 0; j < n; ++j)
        {
            for (int i = 0; i < j; ++i)
            {
                a[j * n + i] += 1e-2 * entry(i, j, 5);
                a[i * n + j] -= 1e-2 * entry(i, j, 5);
            }
        }
        check_against_lapack<double>(&LR::scalapack_cholesky_linear_solver<double>, a, a_sym, n, s[1], s[2]);
    }
}

TEST_F(ZeqLinearSolverTest, ScalapackCholRejectsIndefinite)
{
    // p?potrf reports failure on every rank, including distributed runs.
    const int n = 20;
    const int nb = 3;
    const std::vector<double> a = hermitian_matrix<double>(n, -(n + 1.0));   // negative definite
    Parallel_Blkcyclic pa;
    LR_Util::setup_2d_division(pa, nb, n, n);
    Parallel_Blkcyclic pb;
    LR_Util::setup_2d_division(pb, nb, n, 1, pa.ictxt());
    std::vector<double> a_loc = to_local(a, pa);
    std::vector<double> b_loc = to_local(rhs_matrix<double>(n, 1), pb);
    EXPECT_THROW(LR::scalapack_cholesky_linear_solver<double>(nullptr, a_loc.data(), b_loc.data(), pa, pb),
                 std::runtime_error);
}




TEST_F(ZeqLinearSolverTest, IndefiniteDoubleFailsCollectivelyAndLuSolves)
{
    check_cholesky_failure<double>(-1.0);
}

TEST_F(ZeqLinearSolverTest, IndefiniteComplexFailsCollectivelyAndLuSolves)
{
    check_cholesky_failure<std::complex<double>>(-1.0);
}

TEST_F(ZeqLinearSolverTest, SingularDoubleFailsCollectively)
{
    check_cholesky_failure<double>(0.0);
}

TEST_F(ZeqLinearSolverTest, SingularComplexFailsCollectively)
{
    check_cholesky_failure<std::complex<double>>(0.0);
}

#ifdef __DDLA
// The LibDDLA handles of this build: CPU always, GPU when LibDDLA has one.
std::vector<Backend> ddla_backends()
{
    std::vector<Backend> backends{Backend::ddla_cpu};
#if DDLA_HAS_GPU
    backends.push_back(Backend::ddla_gpu);
#endif
    return backends;
}

TEST_F(ZeqLinearSolverTest, DdlaMatchesLapack)
{
    typedef std::complex<double> C;
    for (const Backend backend : ddla_backends())
    {
        for (const auto& s : sizes)
        {
            const std::vector<double> a_real = hermitian_matrix<double>(s[0], s[0] + 1.0);
            const std::vector<C> a_complex = hermitian_matrix<C>(s[0], s[0] + 1.0);
            check_against_lapack<double>(&LR::scalapack_linear_solver<double>, a_real, a_real, s[0], s[1], s[2], backend);
            check_against_lapack<C>(&LR::scalapack_linear_solver<C>, a_complex, a_complex, s[0], s[1], s[2], backend);
            check_against_lapack<double>(&LR::scalapack_cholesky_linear_solver<double>, a_real, a_real, s[0], s[1], s[2],
                                         backend);
            check_against_lapack<C>(&LR::scalapack_cholesky_linear_solver<C>, a_complex, a_complex, s[0], s[1], s[2],
                                    backend);
        }
    }
}

TEST_F(ZeqLinearSolverTest, DdlaCholSolvesHermitianPart)
{
    // The Hermitian average (A + A^H)/2 is formed in the handle's memory.
    typedef std::complex<double> C;
    for (const Backend backend : ddla_backends())
    {
        for (const auto& s : sizes)
        {
            const int n = s[0];
            const std::vector<double> real_sym = hermitian_matrix<double>(n, n + 1.0);
            const std::vector<C> complex_sym = hermitian_matrix<C>(n, n + 1.0);
            std::vector<double> real_a = real_sym;
            std::vector<C> complex_a = complex_sym;
            for (int j = 0; j < n; ++j)
            {
                for (int i = 0; i < j; ++i)
                {
                    const C skew(1e-2 * entry(i, j, 5), 1e-2 * entry(i, j, 6));
                    real_a[j * n + i] += skew.real();
                    real_a[i * n + j] -= skew.real();
                    complex_a[j * n + i] += skew;
                    complex_a[i * n + j] -= std::conj(skew);
                }
            }
            check_against_lapack<double>(&LR::scalapack_cholesky_linear_solver<double>, real_a, real_sym, n, s[1], s[2],
                                         backend);
            check_against_lapack<C>(&LR::scalapack_cholesky_linear_solver<C>, complex_a, complex_sym, n, s[1], s[2],
                                    backend);
        }
    }
}

TEST_F(ZeqLinearSolverTest, DdlaIndefiniteAndSingularFailCollectively)
{
    for (const Backend backend : ddla_backends())
    {
        check_cholesky_failure<double>(-1.0, backend);
        check_cholesky_failure<std::complex<double>>(-1.0, backend);
        check_cholesky_failure<double>(0.0, backend);
        check_cholesky_failure<std::complex<double>>(0.0, backend);
    }
}
#endif


TEST(ZeqCGReview, SolvesIdentityWithoutDumpingProductionVector)
{
    double rhs[] = {2.0, -3.0};
    double z[] = {0.0, 0.0};
    const std::function<void(const double*, double*)> identity = [](const double* x, double* y) {
        y[0] = x[0];
        y[1] = x[1];
    };
    testing::internal::CaptureStdout();
    LR::solve_Z_CG(z, rhs, 2, 1, identity, false);
    const std::string output = testing::internal::GetCapturedStdout();
    EXPECT_NEAR(z[0], rhs[0], 1e-12);
    EXPECT_NEAR(z[1], rhs[1], 1e-12);
    EXPECT_EQ(output.find("Final Z-vector:"), std::string::npos);
}

TEST(ZeqCGReview, ZeroRhsIsConverged)
{
    double rhs[] = {0.0, 0.0};
    double z[] = {9.0, -1.0};
    const std::function<void(const double*, double*)> identity = [](const double* x, double* y) {
        y[0] = x[0];
        y[1] = x[1];
    };
    LR::solve_Z_CG(z, rhs, 2, 1, identity, false);
    EXPECT_DOUBLE_EQ(z[0], 0.0);
    EXPECT_DOUBLE_EQ(z[1], 0.0);
}

TEST(ZeqCGReview, RejectsAnUnsolvableSystem)
{
    double rhs[] = {1.0, 2.0};
    double z[] = {0.0, 0.0};
    const std::function<void(const double*, double*)> zero = [](const double*, double* y) {
        y[0] = 0.0;
        y[1] = 0.0;
    };
    EXPECT_THROW(LR::solve_Z_CG(z, rhs, 2, 1, zero, false), std::runtime_error);
}


namespace
{
template <typename T>
struct SingularZResponse
{
    int nk = 1;
    std::vector<int> nocc;
    std::vector<int> nvirt;
    std::vector<Parallel_Blkcyclic> pX;

    SingularZResponse() : nocc(1, 2), nvirt(1, 2), pX(1)
    {
        pX[0].init(2, 2, 1, MPI_COMM_WORLD, false);
    }

    std::vector<T> matrix()
    {
        std::vector<T> values(16, T(0));
        values[0] = T(1);
        values[10] = T(1);
        values[15] = T(1);
        return values;
    }
};

template <typename T>
void check_failed_lapack_preserves_z()
{
    SingularZResponse<T> response;
    const int ld = response.pX[0].size();
    std::vector<T> rhs(ld, T(1));
    std::vector<T> z(ld, T(7));
    try
    {
        LR::solve_Z_lapack(z.data(), rhs.data(), ld, 1, response, 1, false);
        FAIL() << "Singular response Hessian was accepted";
    }
    catch (const std::runtime_error& error)
    {
        const std::string message = error.what();
        EXPECT_NE(message.find("LAPACK Z-vector solve failed (info=2)"), std::string::npos);
    }
    for (const T& value : z)
    {
        EXPECT_EQ(value, T(7));
    }
}
}

TEST(ZeqLapackReview, SingularRealResponseDoesNotOverwriteZ)
{
    check_failed_lapack_preserves_z<double>();
}

TEST(ZeqLapackReview, SingularComplexResponseDoesNotOverwriteZ)
{
    check_failed_lapack_preserves_z<std::complex<double>>();
}

TEST(ZeqCGReview, EmptyBlocksJoinOperatorCollectives)
{
    const int rank = ModuleBase::world_comm_domain().rank();
    const int local_size = rank == 0 ? 2 : 0;
    const int storage_size = std::max(local_size, 1);
    std::vector<double> rhs(storage_size, 0.0);
    std::vector<double> z(storage_size, 999.0);
    if (rank == 0)
    {
        rhs[0] = 1.0;
        rhs[1] = -2.0;
    }
    int calls = 0;
    const auto identity = [&calls, local_size](const double* x, double* hx)
    {
        ++calls;
        double sum = 0.0;
        for (int row = 0; row < local_size; ++row)
        {
            sum += x[row];
            hx[row] = x[row];
        }
        Parallel_Reduce::reduce_all(sum);
        EXPECT_TRUE(std::isfinite(sum));
    };
    LR::solve_Z_CG(z.data(), rhs.data(), local_size, 1, identity, false);
    EXPECT_GT(calls, 0);
    for (int row = 0; row < local_size; ++row)
    {
        EXPECT_NEAR(z[row], rhs[row], 1e-12);
    }
    if (local_size == 0)
    {
        EXPECT_EQ(z[0], 999.0);
    }
}

TEST(ZeqCGReview, RejectsFalseConvergenceOfScreenedOperator)
{
    const int rank = ModuleBase::world_comm_domain().rank();
    double rhs[] = {0.0};
    if (rank == 0)
    {
        rhs[0] = 1.0;
    }
    double z[] = {0.0};
    // A(1)=2 but A(1/2)=1/2: the recurrence can report zero residual
    // while the returned vector has ||A(Z)-R||=1/2.
    const std::function<void(const double*, double*)> screened = [](const double* x, double* y) {
        const double factor = std::abs(x[0]) > 0.75 ? 2.0 : 1.0;
        y[0] = factor * x[0];
    };
    EXPECT_THROW(LR::solve_Z_CG(z, rhs, 1, 1, screened, false), std::runtime_error);
}

TEST(ZeqCGReview, ChecksZeroRhsAgainstTheActualOperator)
{
    double rhs[] = {0.0};
    double z[] = {7.0};
    const std::function<void(const double*, double*)> inconsistent = [](const double*, double* y) {
        y[0] = 1.0;
    };
    EXPECT_THROW(LR::solve_Z_CG(z, rhs, 1, 1, inconsistent, false), std::runtime_error);
}

TEST(ZeqCGReview, SmallRhsDoesNotTakeAnUnnecessaryStep)
{
    const int rank = ModuleBase::world_comm_domain().rank();
    double rhs[] = {0.0, 0.0};
    if (rank == 0)
    {
        rhs[0] = 5e-7;
        rhs[1] = 5e-8;
    }
    double z[] = {7.0, 7.0};
    const std::function<void(const double*, double*)> diagonal = [](const double* x, double* y) {
        y[0] = x[0];
        y[1] = 100.0 * x[1];
    };
    LR::solve_Z_CG(z, rhs, 2, 1, diagonal, false);
    EXPECT_DOUBLE_EQ(z[0], 0.0);
    EXPECT_DOUBLE_EQ(z[1], 0.0);
}

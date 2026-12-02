#include "source_base/block_cyclic_distribution.h"
#include "source_base/module_external/blacs_connector.h"
#include "source_base/module_external/la/la_connector.h"
#include "source_base/module_external/scalapack_connector.h"

#if defined(__CUDA) || defined(__ROCM)
#include "source_base/module_device/device.h"
#endif

#ifdef __DDLA
#include "source_base/module_external/ddla_context.h"
#endif
#include <gtest/gtest.h>
#include <mpi.h>

#include <algorithm>
#include <cmath>
#include <complex>
#include <cstddef>
#include <cstdint>
#include <memory>
#include <stdexcept>
#include <string>
#include <tuple>
#include <vector>

/************************************************
 *  unit test of ModuleBase::LaConnector
 ***********************************************/

/**
 * Every operation runs on the kind under test (native, ddla_cpu, ddla_gpu,
 * gpu) and on native ScaLAPACK with the same descriptors, for double and
 * complex matrices on block sizes 2 and 4 (uneven blocks). Results are
 * gathered and compared with each other and with serial references:
 * - pgemm with N/T/C and one-based offsets on A, B and C; pgeadd N/T/C with
 *   offsets and beta 0; pdam; pdgmm left/right, in place; zero.
 * - ptrtrs left/right, upper/lower, N/C: op(A) X = B holds.
 * - pgetrf + pgetrs (N/T/C), pgesv: A X = B holds; a singular matrix gives
 *   the same info as ScaLAPACK.
 * - ppotrf (U/L) + ppotrs, pposv: the factor equals ScaLAPACK's; a matrix
 *   that is not positive definite gives the same info.
 * - phegst: the uplo triangle equals ScaLAPACK's.
 * - pheevd and phegvd with nev < n: the nev eigenvalues equal ScaLAPACK's,
 *   the eigenpairs satisfy A z = lambda (B) z and are (B-)orthonormal;
 *   phegvd with a B that is not positive definite returns n + i as
 *   ScaLAPACK.
 * - pgemr2d between the backend and host ScaLAPACK layouts.
 * - Large: phegst, the eigensolvers, LU and Cholesky at n = 300 on blocks of
 *   32 and 64 (several blocks of the gpu kind's blocked phegst).
 * - Layouts: leading dimensions larger than the local rows, and the level 3
 *   operations with the first block on process (1, 1).
 * - Guards: mixed backends, bad option letters, an output that is an input,
 *   rebinding or releasing a backend with live buffers; lower-case letters
 *   work; LaConnector::checked passes results through.
 * The kind gpu runs on a 1 x 1 grid of every process (MPI_COMM_SELF), the
 * other kinds on a grid of all processes.
 */

namespace
{

using Complex = std::complex<double>;
using ModuleBase::LaBackend;
using ModuleBase::LaDesc;
using ModuleBase::LaKind;
using ModuleBase::LaMatrix;
using ModuleBase::LaVector;
namespace LC = ModuleBase::LaConnector;

// ---- deterministic entries (splitmix64; full rank) ---------------------------

double unit_random(std::uint64_t& state)
{
    state += 0x9E3779B97F4A7C15ULL;
    std::uint64_t z = state;
    z = (z ^ (z >> 30)) * 0xBF58476D1CE4E5B9ULL;
    z = (z ^ (z >> 27)) * 0x94D049BB133111EBULL;
    z = z ^ (z >> 31);
    return static_cast<double>(z >> 11) * (1.0 / 9007199254740992.0) - 0.5;
}

template <typename T>
T make(double re, double im);
template <>
double make<double>(double re, double)
{
    return re;
}
template <>
Complex make<Complex>(double re, double im)
{
    return Complex(re, im);
}

double cj(const double v)
{
    return v;
}
Complex cj(const Complex& v)
{
    return std::conj(v);
}

// Column-major global matrix, known on every process.
template <typename T>
struct Global
{
    int m = 0;
    int n = 0;
    std::vector<T> a;
    Global(const int rows, const int cols) : m(rows), n(cols), a(static_cast<std::size_t>(rows) * cols, T(0.0))
    {
    }
    T& operator()(const int i, const int j)
    {
        return a[static_cast<std::size_t>(j) * m + i];
    }
    const T& operator()(const int i, const int j) const
    {
        return a[static_cast<std::size_t>(j) * m + i];
    }
};

template <typename T>
Global<T> general(const int m, const int n, const int seed)
{
    Global<T> g(m, n);
    std::uint64_t state = 0x1234567ULL * static_cast<std::uint64_t>(seed + 1);
    for (std::size_t i = 0; i < g.a.size(); ++i)
    {
        const double re = unit_random(state);
        const double im = unit_random(state);
        g.a[i] = make<T>(re, im);
    }
    return g;
}

// Hermitian with diagonal shift; positive definite for shift > n / 2.
template <typename T>
Global<T> hermitian(const int n, const int seed, const double shift)
{
    const Global<T> g = general<T>(n, n, seed);
    Global<T> h(n, n);
    for (int j = 0; j < n; ++j)
    {
        for (int i = 0; i < n; ++i)
        {
            h(i, j) = (g(i, j) + cj(g(j, i))) * 0.5;
        }
        h(j, j) = T(std::real(h(j, j)) + shift);
    }
    return h;
}

// op(X)(i, j)
template <typename T>
T op_at(const Global<T>& x, const char trans, const int i, const int j)
{
    if (trans == 'N')
    {
        return x(i, j);
    }
    return trans == 'T' ? x(j, i) : cj(x(j, i));
}

template <typename T>
Global<T> product(const char ta, const Global<T>& a, const char tb, const Global<T>& b)
{
    const int m = (ta == 'N') ? a.m : a.n;
    const int k = (ta == 'N') ? a.n : a.m;
    const int n = (tb == 'N') ? b.n : b.m;
    Global<T> c(m, n);
    for (int j = 0; j < n; ++j)
    {
        for (int i = 0; i < m; ++i)
        {
            T s(0.0);
            for (int l = 0; l < k; ++l)
            {
                s += op_at(a, ta, i, l) * op_at(b, tb, l, j);
            }
            c(i, j) = s;
        }
    }
    return c;
}

template <typename T>
double max_diff(const Global<T>& x, const Global<T>& y, const int rows, const int cols)
{
    double d = 0.0;
    for (int j = 0; j < cols; ++j)
    {
        for (int i = 0; i < rows; ++i)
        {
            d = std::max(d, std::abs(x(i, j) - y(i, j)));
        }
    }
    return d;
}

template <typename T>
double max_diff(const Global<T>& x, const Global<T>& y)
{
    return max_diff(x, y, x.m, x.n);
}

// Largest difference on the uplo triangle of the leading n x n block.
template <typename T>
double triangle_diff(const Global<T>& x, const Global<T>& y, const char uplo, const int n)
{
    double d = 0.0;
    for (int j = 0; j < n; ++j)
    {
        for (int i = 0; i < n; ++i)
        {
            if ((uplo == 'U') ? (i <= j) : (i >= j))
            {
                d = std::max(d, std::abs(x(i, j) - y(i, j)));
            }
        }
    }
    return d;
}

// ---- grids and local blocks -----------------------------------------------------

struct Grid
{
    BlockCyclicDistribution dist;
    MPI_Comm comm = MPI_COMM_NULL;
    int nb = 1;
    int ictxt = -1;
    int nprow = 1;
    int npcol = 1;
    int myrow = 0;
    int mycol = 0;

    Grid(const MPI_Comm c, const int block) : comm(c), nb(block)
    {
        dist.init(8, 8, nb, comm, false);
        ictxt = dist.ictxt();
        Cblacs_gridinfo(ictxt, &nprow, &npcol, &myrow, &mycol);
    }
};

struct Layout
{
    int desc[9];
    int nrloc = 0;
    int ncloc = 0;
};

// How layout() lays out new matrices: the process of the first block
// (taken modulo the grid) and extra leading-dimension rows. Set by the
// Layouts test through LayoutStyle.
struct Style
{
    int src = 0;
    int pad = 0;
};
Style style;

class LayoutStyle
{
  public:
    LayoutStyle(const int src, const int pad) : saved_(style)
    {
        style.src = src;
        style.pad = pad;
    }
    ~LayoutStyle()
    {
        style = saved_;
    }

  private:
    Style saved_;
};

Layout layout(const Grid& g, const int m, const int n, const int nb)
{
    Layout l;
    const int rsrc = style.src % g.nprow;
    const int csrc = style.src % g.npcol;
    l.nrloc = numroc_(&m, &nb, &g.myrow, &rsrc, &g.nprow);
    l.ncloc = numroc_(&n, &nb, &g.mycol, &csrc, &g.npcol);
    int info = 0;
    ScalapackConnector::descinit(l.desc, m, n, nb, nb, rsrc, csrc, g.ictxt, std::max(l.nrloc, 1) + style.pad, info);
    EXPECT_EQ(info, 0);
    return l;
}

int local_to_global(const int il, const int nb, const int iproc, const int src, const int nprocs)
{
    return ((il / nb) * nprocs + (iproc - src + nprocs) % nprocs) * nb + il % nb;
}

template <typename T>
std::vector<T> scatter(const Grid& g, const Layout& l, const Global<T>& x)
{
    const int lld = l.desc[8];
    const int nb = l.desc[4];
    std::vector<T> local(static_cast<std::size_t>(lld) * std::max(l.ncloc, 1), T(0.0));
    for (int jl = 0; jl < l.ncloc; ++jl)
    {
        for (int il = 0; il < l.nrloc; ++il)
        {
            local[static_cast<std::size_t>(jl) * lld + il]
                = x(local_to_global(il, nb, g.myrow, l.desc[6], g.nprow),
                    local_to_global(jl, nb, g.mycol, l.desc[7], g.npcol));
        }
    }
    return local;
}

template <typename T>
Global<T> gather(const Grid& g, const Layout& l, const std::vector<T>& local)
{
    Global<T> x(l.desc[2], l.desc[3]);
    const int lld = l.desc[8];
    const int nb = l.desc[4];
    for (int jl = 0; jl < l.ncloc; ++jl)
    {
        for (int il = 0; il < l.nrloc; ++il)
        {
            x(local_to_global(il, nb, g.myrow, l.desc[6], g.nprow), local_to_global(jl, nb, g.mycol, l.desc[7], g.npcol))
                = local[static_cast<std::size_t>(jl) * lld + il];
        }
    }
    const int count = static_cast<int>(x.a.size() * sizeof(T) / sizeof(double));
    MPI_Allreduce(MPI_IN_PLACE, reinterpret_cast<double*>(x.a.data()), count, MPI_DOUBLE, MPI_SUM, g.comm);
    return x;
}

// A matrix in the memory of one backend (null: native ScaLAPACK).
template <typename T>
struct Mat
{
    const Grid& grid;
    Layout lay;
    LaDesc desc;
    LaMatrix<T> mat;

    Mat(const Grid& g, const LaBackend* backend, const Global<T>& x, const int nb)
        : grid(g), lay(layout(g, x.m, x.n, nb)), desc(lay.desc, backend), mat(desc)
    {
        const std::vector<T> local = scatter(g, lay, x);
        mat.upload(local.data());
    }

    T* data()
    {
        return mat.data();
    }

    Global<T> fetch() const
    {
        std::vector<T> local(static_cast<std::size_t>(lay.desc[8]) * std::max(lay.ncloc, 1), T(0.0));
        mat.download(local.data());
        return gather(grid, lay, local);
    }
};

double tol = 1e-10;

// Raises the tolerance for the larger matrices of one test.
class Tolerance
{
  public:
    explicit Tolerance(const double value) : saved_(tol)
    {
        tol = value;
    }
    ~Tolerance()
    {
        tol = saved_;
    }

  private:
    double saved_;
};

// ---- fixture ----------------------------------------------------------------------

class LaConnectorTest : public testing::TestWithParam<std::tuple<LaKind, int>>
{
  protected:
    void SetUp() override
    {
        kind = std::get<0>(GetParam());
        nb = std::get<1>(GetParam());
        if (!ModuleBase::la_kind_built(kind))
        {
            GTEST_SKIP() << "kind " << ModuleBase::la_kind_name(kind) << " is not built";
        }
        grid.reset(new Grid(kind == LaKind::gpu ? MPI_COMM_SELF : MPI_COMM_WORLD, nb));
        try
        {
            backend.bind(grid->dist, kind);
        }
        catch (const std::invalid_argument& e)
        {
            GTEST_SKIP() << e.what();
        }
    }

    void TearDown() override
    {
        backend.release();
        grid.reset();
    }

    const LaBackend* kb() const
    {
        return &backend;
    }

    LaKind kind = LaKind::native;
    int nb = 1;
    std::unique_ptr<Grid> grid;
    LaBackend backend;
};

// ---- level 3 ------------------------------------------------------------------------

template <typename T>
void check_gemm(const Grid& g, const LaBackend* b, const int nb)
{
    const int m = 13;
    const int n = 11;
    const int k = 9;
    const T alpha = make<T>(1.5, -0.5);
    const T beta = make<T>(0.5, 0.25);
    const char transes[3] = {'N', 'T', 'C'};
    for (const char ta: transes)
    {
        for (const char tb: transes)
        {
            // Operands with offsets (3, 4), (2, 1), (2, 3) in larger matrices.
            const int ar = (ta == 'N') ? m : k;
            const int ac = (ta == 'N') ? k : m;
            const int br = (tb == 'N') ? k : n;
            const int bc = (tb == 'N') ? n : k;
            const Global<T> a = general<T>(ar + 3, ac + 4, 1);
            const Global<T> bm = general<T>(br + 2, bc + 1, 2);
            const Global<T> c0 = general<T>(m + 2, n + 3, 3);
            for (const bool offsets: {false, true})
            {
                const int ia = offsets ? 3 : 1;
                const int ja = offsets ? 4 : 1;
                const int ib = offsets ? 2 : 1;
                const int jb = offsets ? 1 : 1;
                const int ic = offsets ? 2 : 1;
                const int jc = offsets ? 3 : 1;
                Mat<T> A(g, b, a, nb);
                Mat<T> B(g, b, bm, nb);
                Mat<T> C(g, b, c0, nb);
                LC::pgemm<T>(ta, tb, m, n, k, alpha, A.data(), ia, ja, A.desc, B.data(), ib, jb, B.desc, beta,
                             C.data(), ic, jc, C.desc);
                const Global<T> got = C.fetch();
                // Serial reference.
                Global<T> sa(ar, ac);
                for (int j = 0; j < ac; ++j)
                {
                    for (int i = 0; i < ar; ++i)
                    {
                        sa(i, j) = a(i + ia - 1, j + ja - 1);
                    }
                }
                Global<T> sb(br, bc);
                for (int j = 0; j < bc; ++j)
                {
                    for (int i = 0; i < br; ++i)
                    {
                        sb(i, j) = bm(i + ib - 1, j + jb - 1);
                    }
                }
                const Global<T> ab = product(ta, sa, tb, sb);
                Global<T> want = c0;
                for (int j = 0; j < n; ++j)
                {
                    for (int i = 0; i < m; ++i)
                    {
                        T& w = want(i + ic - 1, j + jc - 1);
                        w = alpha * ab(i, j) + beta * w;
                    }
                }
                EXPECT_LT(max_diff(got, want), tol) << "pgemm " << ta << tb << " offsets " << offsets;
            }
        }
    }
}

template <typename T>
void check_geadd(const Grid& g, const LaBackend* b, const int nb)
{
    const int m = 10;
    const int n = 7;
    const T alpha = make<T>(0.75, 0.5);
    for (const char trans: {'N', 'T', 'C'})
    {
        const int ar = (trans == 'N') ? m : n;
        const int ac = (trans == 'N') ? n : m;
        const Global<T> a = general<T>(ar + 1, ac + 2, 4);
        const Global<T> c0 = general<T>(m + 3, n + 1, 5);
        for (const T beta: {T(0.0), make<T>(-0.5, 1.0)})
        {
            Mat<T> A(g, b, a, nb);
            Mat<T> C(g, b, c0, nb);
            LC::pgeadd<T>(trans, m, n, alpha, A.data(), 2, 3, A.desc, beta, C.data(), 4, 2, C.desc);
            Global<T> want = c0;
            for (int j = 0; j < n; ++j)
            {
                for (int i = 0; i < m; ++i)
                {
                    // op(A(2:, 3:))(i, j), zero-based.
                    T value = a(i + 1, j + 2);
                    if (trans == 'T')
                    {
                        value = a(j + 1, i + 2);
                    }
                    else if (trans == 'C')
                    {
                        value = cj(a(j + 1, i + 2));
                    }
                    T& w = want(i + 3, j + 1);
                    w = beta * w + alpha * value;
                }
            }
            EXPECT_LT(max_diff(C.fetch(), want), tol) << "pgeadd " << trans;
        }
    }
}

template <typename T>
void check_diagonal_ops(const Grid& g, const LaBackend* b, const int nb)
{
    const int n = 15;
    const Global<T> a = general<T>(n + 2, n + 1, 6);
    // pdam on the leading n x n block.
    {
        Mat<T> A(g, b, a, nb);
        const T alpha = make<T>(2.0, -1.0);
        LC::pdam<T>(n, alpha, A.data(), A.desc);
        Global<T> want = a;
        for (int i = 0; i < n; ++i)
        {
            want(i, i) += alpha;
        }
        EXPECT_LT(max_diff(A.fetch(), want), tol) << "pdam";
    }
    // pdgmm left and right, out of place and in place.
    using Real = typename GetTypeReal<T>::type;
    for (const char side: {'L', 'R'})
    {
        const int m = n - 2;
        const int cols = n - 4;
        std::vector<Real> x(static_cast<std::size_t>(side == 'L' ? m : cols));
        for (std::size_t i = 0; i < x.size(); ++i)
        {
            x[i] = 0.5 + static_cast<Real>(i);
        }
        Global<T> want = a;
        for (int j = 0; j < cols; ++j)
        {
            for (int i = 0; i < m; ++i)
            {
                want(i, j) = (side == 'L' ? x[i] : x[j]) * a(i, j);
            }
        }
        Mat<T> A(g, b, a, nb);
        Mat<T> C(g, b, a, nb);
        LC::pdgmm<T>(side, m, cols, A.data(), A.desc, x.data(), C.data(), C.desc);
        EXPECT_LT(max_diff(C.fetch(), want), tol) << "pdgmm " << side;
        LC::pdgmm<T>(side, m, cols, A.data(), A.desc, x.data(), A.data(), A.desc);
        EXPECT_LT(max_diff(A.fetch(), want), tol) << "pdgmm in place " << side;
    }
    // zero
    {
        Mat<T> A(g, b, a, nb);
        LC::zero<T>(A.data(), A.desc);
        EXPECT_EQ(max_diff(A.fetch(), Global<T>(a.m, a.n)), 0.0) << "zero";
    }
}

// ---- triangular, LU, Cholesky -------------------------------------------------------

template <typename T>
void check_trsm(const Grid& g, const LaBackend* b, const int nb)
{
    const int n = 14;
    const int nrhs = 5;
    Global<T> a = general<T>(n, n, 7);
    for (int i = 0; i < n; ++i)
    {
        a(i, i) += T(4.0);
    }
    for (const char side: {'L', 'R'})
    {
        for (const char uplo: {'U', 'L'})
        {
            for (const char trans: {'N', 'C'})
            {
                const int m = (side == 'L') ? n : nrhs;
                const int cols = (side == 'L') ? nrhs : n;
                const Global<T> rhs = general<T>(m, cols, 8);
                Mat<T> A(g, b, a, nb);
                Mat<T> X(g, b, rhs, nb);
                LC::ptrtrs<T>(side, uplo, trans, 'N', m, cols, A.data(), A.desc, X.data(), X.desc);
                const Global<T> x = X.fetch();
                // Triangle of A that the solve uses.
                Global<T> t(n, n);
                for (int j = 0; j < n; ++j)
                {
                    for (int i = 0; i < n; ++i)
                    {
                        if ((uplo == 'U') ? (i <= j) : (i >= j))
                        {
                            t(i, j) = a(i, j);
                        }
                    }
                }
                const Global<T> back = (side == 'L') ? product(trans, t, 'N', x) : product('N', x, trans, t);
                EXPECT_LT(max_diff(back, rhs), tol) << "ptrtrs " << side << uplo << trans;
            }
        }
    }
}

template <typename T>
void check_lu(const Grid& g, const LaBackend* b, const int nb, const int n = 17)
{
    const int nrhs = 4;
    const Global<T> a = general<T>(n, n, 9);
    const Global<T> rhs = general<T>(n, nrhs, 10);
    for (const char trans: {'N', 'T', 'C'})
    {
        Mat<T> A(g, b, a, nb);
        Mat<T> X(g, b, rhs, nb);
        LaVector<int> ipiv(b, A.desc.pivot_count());
        ASSERT_EQ(LC::pgetrf<T>(n, n, A.data(), A.desc, ipiv.data()), 0);
        LC::pgetrs<T>(trans, n, nrhs, A.data(), A.desc, ipiv.data(), X.data(), X.desc);
        // A second solve with the same factors and pivots.
        Mat<T> Y(g, b, rhs, nb);
        LC::pgetrs<T>(trans, n, nrhs, A.data(), A.desc, ipiv.data(), Y.data(), Y.desc);
        const Global<T> x = X.fetch();
        EXPECT_LT(max_diff(product(trans, a, 'N', x), rhs), tol) << "pgetrs " << trans;
        EXPECT_LT(max_diff(Y.fetch(), x), tol) << "pgetrs again " << trans;
    }
    {
        Mat<T> A(g, b, a, nb);
        Mat<T> X(g, b, rhs, nb);
        LaVector<int> ipiv(b, A.desc.pivot_count());
        ASSERT_EQ(LC::pgesv<T>(n, nrhs, A.data(), A.desc, ipiv.data(), X.data(), X.desc), 0);
        EXPECT_LT(max_diff(product('N', a, 'N', X.fetch()), rhs), tol) << "pgesv";
    }
    // A singular matrix: the same info as ScaLAPACK.
    Global<T> singular = a;
    for (int i = 0; i < n; ++i)
    {
        singular(i, 4) = T(0.0);
    }
    Mat<T> S(g, b, singular, nb);
    Mat<T> R(g, nullptr, singular, nb);
    LaVector<int> ipiv_s(b, S.desc.pivot_count());
    LaVector<int> ipiv_r(nullptr, R.desc.pivot_count());
    const int info = LC::pgetrf<T>(n, n, S.data(), S.desc, ipiv_s.data());
    const int info_ref = LC::pgetrf<T>(n, n, R.data(), R.desc, ipiv_r.data());
    EXPECT_GT(info_ref, 0);
    EXPECT_EQ(info, info_ref) << "pgetrf singular";
}

template <typename T>
void check_cholesky(const Grid& g, const LaBackend* b, const int nb, const int n = 16)
{
    const int nrhs = 3;
    const Global<T> a = hermitian<T>(n, 11, n);
    const Global<T> rhs = general<T>(n, nrhs, 12);
    for (const char uplo: {'U', 'L'})
    {
        Mat<T> A(g, b, a, nb);
        Mat<T> R(g, nullptr, a, nb);
        ASSERT_EQ(LC::ppotrf<T>(uplo, n, A.data(), A.desc), 0);
        ASSERT_EQ(LC::ppotrf<T>(uplo, n, R.data(), R.desc), 0);
        EXPECT_LT(triangle_diff(A.fetch(), R.fetch(), uplo, n), tol) << "ppotrf " << uplo;
        Mat<T> X(g, b, rhs, nb);
        LC::ppotrs<T>(uplo, n, nrhs, A.data(), A.desc, X.data(), X.desc);
        EXPECT_LT(max_diff(product('N', a, 'N', X.fetch()), rhs), tol) << "ppotrs " << uplo;

        Mat<T> A2(g, b, a, nb);
        Mat<T> X2(g, b, rhs, nb);
        ASSERT_EQ(LC::pposv<T>(uplo, n, nrhs, A2.data(), A2.desc, X2.data(), X2.desc), 0);
        EXPECT_LT(max_diff(product('N', a, 'N', X2.fetch()), rhs), tol) << "pposv " << uplo;
    }
    // Not positive definite: the same info as ScaLAPACK, B unchanged.
    Global<T> bad = a;
    bad(6, 6) = T(-100.0 * n);
    Mat<T> A(g, b, bad, nb);
    Mat<T> R(g, nullptr, bad, nb);
    Mat<T> X(g, b, rhs, nb);
    const int info = LC::pposv<T>('U', n, nrhs, A.data(), A.desc, X.data(), X.desc);
    const int info_ref = LC::ppotrf<T>('U', n, R.data(), R.desc);
    EXPECT_EQ(info_ref, 7);
    EXPECT_EQ(info, info_ref) << "pposv not positive definite";
    EXPECT_EQ(max_diff(X.fetch(), rhs), 0.0);
}

// ---- generalized reduction and eigensolvers ------------------------------------------

template <typename T>
void check_hegst(const Grid& g, const LaBackend* b, const int nb, const int n = 15)
{
    const Global<T> h = hermitian<T>(n, 13, 0.0);
    const Global<T> s = hermitian<T>(n, 14, n);
    for (const char uplo: {'U', 'L'})
    {
        Mat<T> H(g, b, h, nb);
        Mat<T> S(g, b, s, nb);
        Mat<T> HR(g, nullptr, h, nb);
        Mat<T> SR(g, nullptr, s, nb);
        ASSERT_EQ(LC::ppotrf<T>(uplo, n, S.data(), S.desc), 0);
        ASSERT_EQ(LC::ppotrf<T>(uplo, n, SR.data(), SR.desc), 0);
        LC::phegst<T>(uplo, n, H.data(), H.desc, S.data(), S.desc);
        LC::phegst<T>(uplo, n, HR.data(), HR.desc, SR.data(), SR.desc);
        EXPECT_LT(triangle_diff(H.fetch(), HR.fetch(), uplo, n), tol) << "phegst " << uplo;
    }
}

// Largest |A Z - B Z diag(w)| over the nev columns (B = identity when null)
// and largest |Z^H B Z - I|.
template <typename T>
void eigen_errors(const Global<T>& a,
                  const Global<T>* b,
                  const Global<T>& z,
                  const std::vector<double>& w,
                  const int nev,
                  double& residual,
                  double& orthonormality)
{
    const int n = a.m;
    Global<T> zn(n, nev);
    for (int j = 0; j < nev; ++j)
    {
        for (int i = 0; i < n; ++i)
        {
            zn(i, j) = z(i, j);
        }
    }
    const Global<T> az = product('N', a, 'N', zn);
    const Global<T> bz = (b != nullptr) ? product('N', *b, 'N', zn) : zn;
    residual = 0.0;
    for (int j = 0; j < nev; ++j)
    {
        for (int i = 0; i < n; ++i)
        {
            residual = std::max(residual, std::abs(az(i, j) - bz(i, j) * T(w[j])));
        }
    }
    const Global<T> zbz = product('C', zn, 'N', bz);
    orthonormality = 0.0;
    for (int j = 0; j < nev; ++j)
    {
        for (int i = 0; i < nev; ++i)
        {
            orthonormality = std::max(orthonormality, std::abs(zbz(i, j) - T(i == j ? 1.0 : 0.0)));
        }
    }
}

template <typename T>
void check_eigen(const Grid& g, const LaBackend* b, const int nb, const int n = 19, const int nev = 7)
{
    const Global<T> h = hermitian<T>(n, 15, 0.0);
    const Global<T> s = hermitian<T>(n, 16, n);
    for (const char uplo: {'U', 'L'})
    {
        // Standard problem.
        {
            Mat<T> H(g, b, h, nb);
            Mat<T> Z(g, b, Global<T>(n, nev), nb);
            Mat<T> HR(g, nullptr, h, nb);
            Mat<T> ZR(g, nullptr, Global<T>(n, nev), nb);
            std::vector<double> w(n);
            std::vector<double> w_ref(n);
            ASSERT_EQ(LC::pheevd<T>(uplo, n, nev, H.data(), H.desc, w.data(), Z.data(), Z.desc), 0);
            ASSERT_EQ(LC::pheevd<T>(uplo, n, nev, HR.data(), HR.desc, w_ref.data(), ZR.data(), ZR.desc), 0);
            for (int i = 0; i < nev; ++i)
            {
                EXPECT_NEAR(w[i], w_ref[i], tol) << "pheevd eigenvalue " << i << " " << uplo;
            }
            double residual = 0.0;
            double orthonormality = 0.0;
            eigen_errors<T>(h, nullptr, Z.fetch(), w, nev, residual, orthonormality);
            EXPECT_LT(residual, tol) << "pheevd " << uplo;
            EXPECT_LT(orthonormality, tol) << "pheevd " << uplo;
        }
        // Generalized problem.
        {
            Mat<T> H(g, b, h, nb);
            Mat<T> S(g, b, s, nb);
            Mat<T> Z(g, b, Global<T>(n, nev), nb);
            Mat<T> HR(g, nullptr, h, nb);
            Mat<T> SR(g, nullptr, s, nb);
            Mat<T> ZR(g, nullptr, Global<T>(n, nev), nb);
            std::vector<double> w(n);
            std::vector<double> w_ref(n);
            ASSERT_EQ(LC::phegvd<T>(uplo, n, nev, H.data(), H.desc, S.data(), S.desc, w.data(), Z.data(), Z.desc), 0);
            ASSERT_EQ(LC::phegvd<T>(uplo, n, nev, HR.data(), HR.desc, SR.data(), SR.desc, w_ref.data(), ZR.data(),
                                    ZR.desc),
                      0);
            for (int i = 0; i < nev; ++i)
            {
                EXPECT_NEAR(w[i], w_ref[i], tol) << "phegvd eigenvalue " << i << " " << uplo;
            }
            double residual = 0.0;
            double orthonormality = 0.0;
            eigen_errors<T>(h, &s, Z.fetch(), w, nev, residual, orthonormality);
            EXPECT_LT(residual, tol) << "phegvd " << uplo;
            EXPECT_LT(orthonormality, tol) << "phegvd " << uplo;
            // S became its Cholesky factor.
            EXPECT_LT(triangle_diff(S.fetch(), SR.fetch(), uplo, n), tol) << "phegvd factor " << uplo;
        }
    }
    // B not positive definite: info n + i.
    Global<T> bad = s;
    bad(4, 4) = T(-100.0 * n);
    Mat<T> H(g, b, h, nb);
    Mat<T> S(g, b, bad, nb);
    Mat<T> Z(g, b, Global<T>(n, nev), nb);
    std::vector<double> w(n);
    EXPECT_EQ(LC::phegvd<T>('U', n, nev, H.data(), H.desc, S.data(), S.desc, w.data(), Z.data(), Z.desc), n + 5);
}

// ---- redistribution and backend checks ------------------------------------------------

template <typename T>
void check_gemr2d(const Grid& g, const LaBackend* b, const int nb)
{
    const int m = 12;
    const int n = 9;
    const Global<T> a = general<T>(m, n, 17);
    // Backend with block nb -> host with block 3, and back into the backend
    // at an offset.
    Mat<T> A(g, b, a, nb);
    Mat<T> H(g, nullptr, Global<T>(m, n), 3);
    LC::pgemr2d<T>(m, n, A.data(), 1, 1, A.desc, H.data(), 1, 1, H.desc, g.ictxt);
    EXPECT_EQ(max_diff(H.fetch(), a), 0.0) << "pgemr2d to host";
    const Global<T> c0 = general<T>(m + 2, n + 1, 18);
    Mat<T> C(g, b, c0, nb);
    LC::pgemr2d<T>(m - 1, n - 2, H.data(), 2, 3, H.desc, C.data(), 3, 2, C.desc, g.ictxt);
    Global<T> want = c0;
    for (int j = 0; j < n - 2; ++j)
    {
        for (int i = 0; i < m - 1; ++i)
        {
            want(i + 2, j + 1) = a(i + 1, j + 2);
        }
    }
    EXPECT_EQ(max_diff(C.fetch(), want), 0.0) << "pgemr2d to backend";
}

TEST_P(LaConnectorTest, Level3)
{
    check_gemm<double>(*grid, kb(), nb);
    check_gemm<Complex>(*grid, kb(), nb);
    check_geadd<double>(*grid, kb(), nb);
    check_geadd<Complex>(*grid, kb(), nb);
    check_diagonal_ops<double>(*grid, kb(), nb);
    check_diagonal_ops<Complex>(*grid, kb(), nb);
}

TEST_P(LaConnectorTest, Solvers)
{
    check_trsm<double>(*grid, kb(), nb);
    check_trsm<Complex>(*grid, kb(), nb);
    check_lu<double>(*grid, kb(), nb);
    check_lu<Complex>(*grid, kb(), nb);
    check_cholesky<double>(*grid, kb(), nb);
    check_cholesky<Complex>(*grid, kb(), nb);
}

TEST_P(LaConnectorTest, Eigen)
{
    check_hegst<double>(*grid, kb(), nb);
    check_hegst<Complex>(*grid, kb(), nb);
    check_eigen<double>(*grid, kb(), nb);
    check_eigen<Complex>(*grid, kb(), nb);
}

TEST_P(LaConnectorTest, Redistribution)
{
    check_gemr2d<double>(*grid, kb(), nb);
    check_gemr2d<Complex>(*grid, kb(), nb);
}

TEST_P(LaConnectorTest, MixedBackendsThrow)
{
    if (kind == LaKind::native)
    {
        GTEST_SKIP() << "one backend only";
    }
    const Global<double> a = general<double>(6, 6, 19);
    Mat<double> A(*grid, kb(), a, nb);
    Mat<double> C(*grid, kb(), a, nb);
    Mat<double> H(*grid, nullptr, a, nb);
    EXPECT_THROW(LC::pgemm<double>('N', 'N', 6, 6, 6, 1.0, A.data(), A.desc, H.data(), H.desc, 0.0, C.data(), C.desc),
                 std::invalid_argument);
}

TEST_P(LaConnectorTest, Large)
{
    if (nb != 2)
    {
        GTEST_SKIP() << "runs once per kind";
    }
    const Tolerance loose(1e-8);
    for (const int block: {32, 64})
    {
        check_hegst<double>(*grid, kb(), block, 300);
        check_hegst<Complex>(*grid, kb(), block, 300);
        check_eigen<double>(*grid, kb(), block, 300, 40);
        check_eigen<Complex>(*grid, kb(), block, 300, 40);
        check_lu<Complex>(*grid, kb(), block, 300);
        check_cholesky<Complex>(*grid, kb(), block, 300);
    }
}

TEST_P(LaConnectorTest, Layouts)
{
    {
        // Leading dimensions three rows longer than the local blocks.
        const LayoutStyle padded(0, 3);
        check_gemm<Complex>(*grid, kb(), nb);
        check_geadd<Complex>(*grid, kb(), nb);
        check_diagonal_ops<Complex>(*grid, kb(), nb);
        check_trsm<Complex>(*grid, kb(), nb);
        check_lu<Complex>(*grid, kb(), nb);
        check_cholesky<Complex>(*grid, kb(), nb);
        check_hegst<Complex>(*grid, kb(), nb);
        check_eigen<Complex>(*grid, kb(), nb);
        check_gemr2d<Complex>(*grid, kb(), nb);
    }
    {
        // The first block on process (1, 1).
        const LayoutStyle shifted(1, 0);
        check_gemm<Complex>(*grid, kb(), nb);
        check_geadd<Complex>(*grid, kb(), nb);
        check_diagonal_ops<Complex>(*grid, kb(), nb);
        check_gemr2d<Complex>(*grid, kb(), nb);
    }
}

TEST_P(LaConnectorTest, Guards)
{
    const Global<Complex> a = general<Complex>(8, 8, 20);
    Mat<Complex> A(*grid, kb(), a, nb);
    Mat<Complex> B(*grid, kb(), a, nb);
    Mat<Complex> C(*grid, kb(), a, nb);
    const Complex one(1.0, 0.0);
    // Bad option letters.
    EXPECT_THROW(LC::pgemm<Complex>('X', 'N', 8, 8, 8, one, A.data(), A.desc, B.data(), B.desc, one, C.data(), C.desc),
                 std::invalid_argument);
    EXPECT_THROW(LC::ppotrf<Complex>('A', 8, A.data(), A.desc), std::invalid_argument);
    EXPECT_THROW(LC::ptrtrs<Complex>('L', 'U', 'N', 'Q', 8, 8, A.data(), A.desc, B.data(), B.desc),
                 std::invalid_argument);
    // An output that is an input.
    EXPECT_THROW(LC::pgemm<Complex>('N', 'N', 8, 8, 8, one, A.data(), A.desc, B.data(), B.desc, one, A.data(), A.desc),
                 std::invalid_argument);
    EXPECT_THROW(LC::pgeadd<Complex>('T', 8, 8, one, A.data(), A.desc, one, A.data(), A.desc), std::invalid_argument);
    // ... except pgeadd with trans 'N' at the same offsets: A = (alpha + beta) A.
    LC::pgeadd<Complex>('N', 8, 8, Complex(0.5, 0.0), A.data(), A.desc, Complex(1.5, 0.0), A.data(), A.desc);
    Global<Complex> doubled = a;
    for (Complex& v: doubled.a)
    {
        v *= 2.0;
    }
    EXPECT_LT(max_diff(A.fetch(), doubled), tol) << "pgeadd in place";
    // A process without a local block may pass null for every operand, as an
    // empty std::vector does; null pointers are not the same storage.
    {
        const Global<Complex> s = general<Complex>(1, 1, 22);
        Mat<Complex> S(*grid, kb(), s, nb);
        Mat<Complex> P(*grid, kb(), s, nb);
        Mat<Complex> Q(*grid, kb(), s, nb);
        const bool owner = S.desc.local_size() > 0;
        Complex* p = owner ? P.data() : nullptr;
        Complex* q = owner ? Q.data() : nullptr;
        LC::pgemm<Complex>('N', 'N', 1, 1, 1, one, owner ? S.data() : nullptr, S.desc, p, P.desc,
                           Complex(0.0, 0.0), q, Q.desc);
        LC::pgeadd<Complex>('T', 1, 1, one, p, P.desc, one, q, Q.desc);
        Global<Complex> want = s;
        want.a[0] = s.a[0] * s.a[0] + s.a[0];
        EXPECT_LT(max_diff(Q.fetch(), want), tol) << "null local blocks";
    }
    // Lower-case letters give the same result as upper case.
    Mat<Complex> C2(*grid, kb(), a, nb);
    LC::pgemm<Complex>('n', 'c', 8, 8, 8, one, A.data(), A.desc, B.data(), B.desc, one, C.data(), C.desc);
    LC::pgemm<Complex>('N', 'C', 8, 8, 8, one, A.data(), A.desc, B.data(), B.desc, one, C2.data(), C2.desc);
    EXPECT_EQ(max_diff(C.fetch(), C2.fetch()), 0.0) << "lower-case letters";
    // LaConnector::checked passes the result through.
    const int info = LC::checked("Guards", [&]() { return LC::ppotrf<Complex>('U', 8, B.data(), B.desc) * 0 + 7; });
    EXPECT_EQ(info, 7);
    // Live buffers keep the backend from being released or rebound.
    if (kind != LaKind::native)
    {
        EXPECT_THROW(backend.release(), std::logic_error);
        EXPECT_TRUE(backend.is_bound());
    }
}

TEST_P(LaConnectorTest, ReleaseAfterBuffers)
{
    {
        Mat<double> A(*grid, kb(), general<double>(5, 5, 21), nb);
        LaVector<int> v(kb(), 3);
    }
    // Every buffer is gone: release and bind again work.
    backend.release();
    EXPECT_FALSE(backend.is_bound());
    backend.bind(grid->dist, kind);
    EXPECT_EQ(backend.kind(), kind);
}

TEST_P(LaConnectorTest, MixedGridsThrow)
{
    const Global<double> a = general<double>(6, 6, 19);
    Mat<double> A(*grid, kb(), a, nb);
    LaDesc foreign = A.desc;
    foreign.desc[1] = -1;
    EXPECT_THROW(LC::pgemm<double>('N', 'N', 6, 6, 6, 1.0, A.data(), A.desc,
                                  A.data(), foreign, 0.0, A.data(), A.desc), std::invalid_argument);
    EXPECT_THROW(LC::pgeadd<double>('N', 6, 6, 1.0, A.data(), foreign,
                                   0.0, A.data(), A.desc), std::invalid_argument);
}

TEST(LaBufferBorrow, PreservesOwnerAndPinsBackend)
{
    LaBackend backend;
    int storage[2] = {1, 2};
    const int replacement[2] = {3, 4};
    {
        ModuleBase::LaBuffer borrowed(&backend, storage, sizeof(storage));
        EXPECT_EQ(borrowed.data(), storage);
        EXPECT_THROW(backend.release(), std::logic_error);
        borrowed.upload(replacement, sizeof(replacement));
    }
    EXPECT_EQ(storage[0], 3);
    EXPECT_EQ(storage[1], 4);
    EXPECT_NO_THROW(backend.release());
}

TEST(LaBackendBorrow, NullIsNative)
{
    LaBackend backend(nullptr);
    EXPECT_EQ(backend.kind(), LaKind::native);
    EXPECT_FALSE(backend.is_bound());
#ifdef __DDLA
    ModuleBase::DdlaContext unbound;
    LaBackend view(&unbound);
    EXPECT_EQ(view.kind(), LaKind::native);
    EXPECT_FALSE(view.is_bound());
#endif
}

TEST_P(LaConnectorTest, BorrowExistingDdla)
{
#ifdef __DDLA
    if (kind != LaKind::ddla_cpu && kind != LaKind::ddla_gpu)
    {
        GTEST_SKIP() << "DDLA handle borrowing only";
    }
    ModuleBase::DdlaContext owner;
    const bool gpu = kind == LaKind::ddla_gpu;
    owner.bind(grid->dist, gpu);
    const auto original_handle = owner.handle();
    {
        LaBackend borrowed(&owner);
        EXPECT_EQ(borrowed.kind(), kind);
        EXPECT_EQ(borrowed.ictxt(), owner.ictxt());
        check_gemm<double>(*grid, &borrowed, nb);
        check_gemm<Complex>(*grid, &borrowed, nb);
        check_lu<double>(*grid, &borrowed, nb);
        check_lu<Complex>(*grid, &borrowed, nb);
        borrowed.release();
        EXPECT_FALSE(borrowed.is_bound());
        EXPECT_TRUE(owner.is_bound());
        EXPECT_EQ(owner.handle(), original_handle);
    }
    {
        LaBackend reused(&owner);
        check_cholesky<Complex>(*grid, &reused, nb);
    }
    EXPECT_EQ(owner.handle(), original_handle);
#else
    GTEST_SKIP() << "ABACUS without DDLA";
#endif
}

std::string kind_label(const testing::TestParamInfo<std::tuple<LaKind, int>>& info)
{
    return std::string(ModuleBase::la_kind_name(std::get<0>(info.param))) + "_nb"
           + std::to_string(std::get<1>(info.param));
}

INSTANTIATE_TEST_SUITE_P(Kinds,
                         LaConnectorTest,
                         testing::Combine(testing::Values(LaKind::native, LaKind::ddla_cpu, LaKind::ddla_gpu,
                                                          LaKind::gpu),
                                          testing::Values(2, 4)),
                         kind_label);

} // namespace

int main(int argc, char** argv)
{
    MPI_Init(&argc, &argv);
#if defined(__CUDA) || defined(__ROCM)
    base_device::DeviceContext::instance().init();
#endif
    testing::InitGoogleTest(&argc, argv);
    const int result = RUN_ALL_TESTS();
    MPI_Finalize();
    return result;
}

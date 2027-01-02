#include "source_base/module_math/math_chebyshev.h"
#include "mpi.h"
#include "source_base/parallel_comm.h"
#include "source_base/parallel_reduce.h"
#include "gmock/gmock.h"
#include "gtest/gtest.h"
#include <vector>
#include <limits>
#include <cmath>
/************************************************
 *  unit test of class Chebyshev MPI part
 ***********************************************/

 /**
  * - Tested Functions:
  * - checkconverge
  */
class toolfunc
{
  public:
    double x7(double x)
    {
        return pow(x, 7);
    }
    double x6(double x)
    {
        return pow(x, 6);
    }
    double expr(double x)
    {
        return exp(x);
    }
    std::complex<double> expi(std::complex<double> x)
    {
        const std::complex<double> j(0.0, 1.0);
        return exp(j * x);
    }
    std::complex<double> expi2(std::complex<double> x)
    {
        const std::complex<double> j(0.0, 1.0);
        const double PI = 3.14159265358979323846;
        return exp(j * PI / 2.0 * x);
    }
    // Pauli matrix: [0,-i;i,0]
    int LDA = 2;
    double factor = 1;
    void sigma_y(std::complex<double>* spin_in, std::complex<double>* spin_out, const int m = 1)
    {
        const std::complex<double> j(0.0, 1.0);
        if (this->LDA < 2) {
            this->LDA = 2;
}
        for (int i = 0; i < m; ++i)
        {
            spin_out[LDA * i] = -factor * j * spin_in[LDA * i + 1];
            spin_out[LDA * i + 1] = factor * j * spin_in[LDA * i];
        }
    }
#ifdef __FLOAT_FFTW
    float x7(float x)
    {
        return pow(x, 7);
    }
    float x6(float x)
    {
        return pow(x, 6);
    }
    float expr(float x)
    {
        return exp(x);
    }
    std::complex<float> expi(std::complex<float> x)
    {
        const std::complex<float> j(0.0, 1.0);
        return exp(j * x);
    }
    std::complex<float> expi2(std::complex<float> x)
    {
        const std::complex<float> j(0.0, 1.0);
        const float PI = 3.14159265358979323846;
        return exp(j * PI / 2.0f * x);
    }
    // Pauli matrix: [0,-i;i,0]
    void sigma_y(std::complex<float>* spin_in, std::complex<float>* spin_out, const int m = 1)
    {
        const std::complex<float> j(0.0, 1.0);
        if (this->LDA < 2)
            this->LDA = 2;
        for (int i = 0; i < m; ++i)
        {
            spin_out[LDA * i] = -j * spin_in[LDA * i + 1];
            spin_out[LDA * i + 1] = j * spin_in[LDA * i];
        }
    }
#endif
};
class MathChebyshevTest : public testing::Test
{
  protected:
    ModuleBase::Chebyshev<double>* p_chetest;
    ModuleBase::Chebyshev<float>* p_fchetest;
    toolfunc fun;
    int dsize = 0;
    int my_rank = 0;
    void SetUp() override
    {
        int world_rank;
        MPI_Comm_rank(MPI_COMM_WORLD, &world_rank);
        int world_size;
        MPI_Comm_size(MPI_COMM_WORLD, &world_size);
    
        int color = (world_rank < world_size / 2) ? 0 : 1;
        int key = world_rank;
    
        MPI_Comm_split(MPI_COMM_WORLD, color, key, &POOL_WORLD);
    
        int pool_rank, pool_size;
        MPI_Comm_rank(POOL_WORLD, &pool_rank);
        MPI_Comm_size(POOL_WORLD, &pool_size);
    }
    void TearDown() override
    {
    }
};

TEST_F(MathChebyshevTest, checkconverge)
{
    const int norder = 100;
    p_chetest = new ModuleBase::Chebyshev<double>(norder);
    auto fun_sigma_y
        = [&](std::complex<double>* in, std::complex<double>* out, const int m = 1) { fun.sigma_y(in, out, m); };

    std::complex<double>* v = new std::complex<double>[4];
    v[0] = 1.0;
    v[1] = 0.0;
    v[2] = 0.0;
    v[3] = 1.0; //[1 0; 0 1]
    double tmin = -1.1;
    double tmax = 1.1;
    bool converge;
    converge = p_chetest->checkconverge(fun_sigma_y, v, 2, 2, tmax, tmin, 0.2);
    EXPECT_TRUE(converge);
    converge = p_chetest->checkconverge(fun_sigma_y, v + 2, 2, 2, tmax, tmin, 0.2);
    EXPECT_TRUE(converge);
    EXPECT_NEAR(tmin, -1.1, 1e-8);
    EXPECT_NEAR(tmax, 1.1, 1e-8);

    tmax = -1.1;
    converge = p_chetest->checkconverge(fun_sigma_y, v, 2, 2, tmax, tmin, 2.2);
    EXPECT_TRUE(converge);
    EXPECT_NEAR(tmin, -1.1, 1e-8);
    EXPECT_NEAR(tmax, 1.1, 1e-8);

    // not converge
    v[0] = std::complex<double>(0, 1), v[1] = 1;
    fun.factor = 1.5;
    tmin = -1.1, tmax = 1.1;
    converge = p_chetest->checkconverge(fun_sigma_y, v, 2, 2, tmax, tmin, 0.2);
    EXPECT_FALSE(converge);

    fun.factor = -1.5;
    tmin = -1.1, tmax = 1.1;
    converge = p_chetest->checkconverge(fun_sigma_y, v, 2, 2, tmax, tmin, 0.2);
    EXPECT_FALSE(converge);
    fun.factor = 1;

    delete[] v;
    delete p_chetest;
}

#ifdef __FLOAT_FFTW
TEST_F(MathChebyshevTest, checkconverge_float)
{
    const int norder = 100;
    p_fchetest = new ModuleBase::Chebyshev<float>(norder);

    std::complex<float>* v = new std::complex<float>[4];
    v[0] = 1.0;
    v[1] = 0.0;
    v[2] = 0.0;
    v[3] = 1.0; //[1 0; 0 1]
    float tmin = -1.1;
    float tmax = 1.1;
    bool converge;

    auto fun_sigma_yf
        = [&](std::complex<float>* in, std::complex<float>* out, const int m = 1) { fun.sigma_y(in, out, m); };
    converge = p_fchetest->checkconverge(fun_sigma_yf, v, 2, 2, tmax, tmin, 0.2);
    EXPECT_TRUE(converge);
    converge = p_fchetest->checkconverge(fun_sigma_yf, v + 2, 2, 2, tmax, tmin, 0.2);
    EXPECT_TRUE(converge);
    EXPECT_NEAR(tmin, -1.1, 1e-6);
    EXPECT_NEAR(tmax, 1.1, 1e-6);

    delete[] v;
    delete p_fchetest;
}
#endif


// Positive and negative outliers with equal weight have zero Rayleigh
// quotient at every order. The normalization must nevertheless expand.
TEST_F(MathChebyshevTest, BalancedOutliersAndShift)
{
    using Complex = std::complex<double>;
    ModuleBase::Chebyshev<double> che(100);
    const std::function<void(double)> check = [&che](const double offset) {
        double lower = offset - 1.0;
        double upper = offset + 1.0;
        const Complex phase(0.6, 0.8);
        Complex state[2] = {1.0, phase};
        const std::function<void(Complex*, Complex*, int)> op =
            [&lower, &upper, offset](Complex* in, Complex* out, int) {
                const double center = (lower + upper) / 2;
                const double radius = (upper - lower) / 2;
                out[0] = (offset - 1.5 - center) / radius * in[0];
                out[1] = (offset + 1.5 - center) / radius * in[1];
            };
        EXPECT_FALSE(che.checkconverge(op, state, 2, 2, upper, lower, 0.2));
        EXPECT_LE(lower, offset - 1.5);
        EXPECT_GE(upper, offset + 1.5);
        EXPECT_TRUE(che.checkconverge(op, state, 2, 2, upper, lower, 0.2));
        // Direct trace of two finite-temperature scalars under a common shift.
        struct Functions
        {
            double mu;
            double temp;
            double occ(double energy) const { return 1 / (1 + std::exp((energy - mu) / temp)); }
            double entropy(double energy) const
            {
                const double f = occ(energy);
                return -f * std::log(f) - (1 - f) * std::log1p(-f);
            }
        };
        const double temps[] = {0.2, 25.57754484};
        for (const double temp : temps)
        {
            const Functions functions = {offset + 0.1, temp};
            const double mid = (lower + upper) / 2;
            const double rad = (upper - lower) / 2;
            const std::function<double(double)> occup =
                [&functions, mid, rad](double x) { return functions.occ(mid + rad * x); };
            const std::function<double(double)> entropy =
                [&functions, mid, rad](double x) { return functions.entropy(mid + rad * x); };
            che.tracepolyA(op, state, 2, 2, 1);
            che.calcoef_real(occup);
            double ne = 0.0;
            for (int j = 0; j < che.norder; ++j) { ne += che.coef_real[j] * che.polytrace[j]; }
            che.calcoef_real(entropy);
            double ts = 0.0;
            for (int j = 0; j < che.norder; ++j) { ts += che.coef_real[j] * che.polytrace[j]; }
            EXPECT_NEAR(ne, functions.occ(offset - 1.5) + functions.occ(offset + 1.5), 1e-10);
            EXPECT_NEAR(ts, functions.entropy(offset - 1.5) + functions.entropy(offset + 1.5), 1e-10);

            // Method 2: independently sum the vector polynomial and take
            // its squared norm. It must give the same scalar reference.
            std::vector<Complex> polynomials(2 * che.norder);
            che.calpolyvec_complex(op, state, polynomials.data(), 2, 2, 1);
            const std::function<double(double)> root_entropy =
                [&entropy](double x) { return std::sqrt(entropy(x)); };
            che.calcoef_real(root_entropy);
            Complex projected[2] = {};
            for (int j = 0; j < che.norder; ++j)
            {
                projected[0] += che.coef_real[j] * polynomials[2 * j];
                projected[1] += che.coef_real[j] * polynomials[2 * j + 1];
            }
            const double method2_entropy = std::norm(projected[0]) + std::norm(projected[1]);
            EXPECT_NEAR(method2_entropy, functions.entropy(offset - 1.5) + functions.entropy(offset + 1.5), 1e-10);
            const std::function<double(double)> root_occup =
                [&occup](double x) { return std::sqrt(occup(x)); };
            che.calcoef_real(root_occup);
            projected[0] = 0;
            projected[1] = 0;
            for (int j = 0; j < che.norder; ++j)
            {
                projected[0] += che.coef_real[j] * polynomials[2 * j];
                projected[1] += che.coef_real[j] * polynomials[2 * j + 1];
            }
            const double method2_ne = std::norm(projected[0]) + std::norm(projected[1]);
            EXPECT_NEAR(method2_ne, functions.occ(offset - 1.5) + functions.occ(offset + 1.5), 1e-10);
        }
    };
    check(0.0);
    check(50.0);
}

TEST_F(MathChebyshevTest, ZeroIsAValidLowerTrial)
{
    using Complex = std::complex<double>;
    ModuleBase::Chebyshev<double> che(40);
    double lower = 0;
    double upper = 3;
    Complex state[2] = {1, 1};
    const std::function<void(Complex*, Complex*, int)> op =
        [&lower, &upper](Complex* in, Complex* out, int) {
            const double center = (lower + upper) / 2;
            const double radius = (upper - lower) / 2;
            out[0] = (0.25 - center) / radius * in[0];
            out[1] = (2.75 - center) / radius * in[1];
        };
    EXPECT_TRUE(che.checkconverge(op, state, 2, 2, upper, lower, 0.2));
    EXPECT_EQ(lower, 0.0);
    EXPECT_EQ(upper, 3.0);
}

// A legitimate second Rademacher probe occupies a missed spectral outlier.
// Test the real batched recurrence in both production representations, with
// distributed vectors and padded leading dimensions.
TEST_F(MathChebyshevTest, ActualRecurrenceFindsMissedOutlier)
{
    using Complex = std::complex<double>;
    int pool_size;
    MPI_Comm_size(POOL_WORLD, &pool_size);
    constexpr int N = 2, LDA = 3, m = 2;
    const double amplitude = 1 / std::sqrt(double(N * pool_size));
    const Complex u[N] = {amplitude, amplitude};
    const Complex v[N] = {amplitude, -amplitude};
    Complex chi[LDA * m] = {u[0], u[1], 0., v[0], v[1], 0.};
    for (int order : {40, 100})
    {
        ModuleBase::Chebyshev<double> che(order);
        double lower = -1, upper = 1;
        const std::function<void(Complex*, Complex*, int)> op = [&](Complex* in, Complex* out, int count) {
            const double center = (lower + upper) / 2;
            const double radius = (upper - lower) / 2;
            for (int i = 0; i < count; ++i)
            {
                Complex uv[2] = {};
                for (int j = 0; j < N; ++j)
                {
                    uv[0] += std::conj(u[j]) * in[i * LDA + j];
                    uv[1] += std::conj(v[j]) * in[i * LDA + j];
                }
                MPI_Allreduce(MPI_IN_PLACE, reinterpret_cast<double*>(uv), 4, MPI_DOUBLE, MPI_SUM, POOL_WORLD);
                for (int j = 0; j < N; ++j)
                {
                    out[i * LDA + j] = (0.5 * u[j] * uv[0] + 2.0 * v[j] * uv[1]
                                         - center * in[i * LDA + j]) / radius;
                }
            }
        };
        // The first vector cannot see eigenvalue 2, even with the previous
        // norm check. The second actual vector must force a retry.
        EXPECT_TRUE(che.checkconverge(op, chi, N, LDA, upper, lower, 0.2));
        EXPECT_EQ(lower, -1.0);
        EXPECT_EQ(upper, 1.0);
        std::vector<Complex> pol(order * LDA * m);
        che.calpolyvec_complex(op, chi, pol.data(), N, LDA, m);
        const double padding2 = che.polyvec_padding(pol.data(), N, LDA, m, 1.0, 0.2);
        const double padding1 = che.tracepolyA_checked(op, chi, N, LDA, m, 1.0, 0.2);
        EXPECT_GT(padding1, 1.0);
        EXPECT_NEAR(padding1, padding2, 1e-12);
        lower -= padding1;
        upper += padding1;
        const double radius = (upper - lower) / 2;
        che.calpolyvec_complex(op, chi, pol.data(), N, LDA, m);
        EXPECT_EQ(che.polyvec_padding(pol.data(), N, LDA, m, radius, 0.2), 0.0);
        EXPECT_EQ(che.tracepolyA_checked(op, chi, N, LDA, m, radius, 0.2), 0.0);
        double trace = che.polytrace[order - 1];
        MPI_Allreduce(MPI_IN_PLACE, &trace, 1, MPI_DOUBLE, MPI_SUM, POOL_WORLD);
        EXPECT_NEAR(trace, std::cos((order - 1) * std::acos(0.5 / radius))
                           + std::cos((order - 1) * std::acos(2.0 / radius)), 1e-12);
    }
}


// Float arrays use the same physical pool, not the world communicator.
TEST_F(MathChebyshevTest, PoolFloatArrayReduction)
{
    int world_rank, pool_rank, pool_size;
    MPI_Comm_rank(MPI_COMM_WORLD, &world_rank);
    MPI_Comm_rank(POOL_WORLD, &pool_rank);
    MPI_Comm_size(POOL_WORLD, &pool_size);
    float values[] = {1.f, float(pool_rank + 1), float(world_rank + 1)};
    Parallel_Reduce::reduce_pool(values, 3);
    const float rank_sum = float(pool_size * (pool_size + 1) / 2);
    EXPECT_FLOAT_EQ(values[0], float(pool_size));
    EXPECT_FLOAT_EQ(values[1], rank_sum);
    EXPECT_FLOAT_EQ(values[2], rank_sum + (world_rank - pool_rank) * float(pool_size));
}
#ifdef __FLOAT_FFTW
TEST_F(MathChebyshevTest, ActualSinglePrecisionRecurrenceUsesPoolNorms)
{
    using Complex = std::complex<float>;
    int rank, ranks;
    MPI_Comm_rank(POOL_WORLD, &rank);
    MPI_Comm_size(POOL_WORLD, &ranks);
    constexpr int N = 2, LDA = 3, m = 2, order = 3;
    constexpr float step = 0.2f, tol = 32 * std::numeric_limits<float>::epsilon();
    float radius = 1.f;
    // For multiple ranks, half the second probe's norm is on the outlier.
    Complex chi[LDA * m] = {1.f, 0.f, 0.f, 0.f, rank == 0 && ranks > 1 ? std::sqrt(float(ranks - 1)) : 1.f, 0.f};
    const std::function<void(Complex*, Complex*, int)> op = [&](Complex* in, Complex* out, int count) {
        for (int i = 0; i < count; ++i)
        {
            out[i * LDA] = in[i * LDA] * (0.5f / radius);
            out[i * LDA + 1] = in[i * LDA + 1] * ((rank == 0 ? 2.f : 0.5f) / radius);
        }
    };
    ModuleBase::Chebyshev<float> che(order);
    std::vector<Complex> pol(order * LDA * m);
    // T2(2)=7, T2(0.5)=-0.5; its exact norm growth gives the maximum padding.
    const double g = std::sqrt(ranks == 1 ? 49.0 : (49.0 + 0.25) / 2);
    const double expected = std::sqrt((g + 1) / 2) - 1 + step;
    che.calpolyvec_complex(op, chi, pol.data(), N, LDA, m);
    EXPECT_NEAR(che.polyvec_padding(pol.data(), N, LDA, m, radius, step), expected, tol);
    EXPECT_NEAR(che.tracepolyA_checked(op, chi, N, LDA, m, radius, step), expected, tol);
    radius = 3.f;
    che.calpolyvec_complex(op, chi, pol.data(), N, LDA, m);
    EXPECT_FLOAT_EQ(che.polyvec_padding(pol.data(), N, LDA, m, radius, step), 0.f);
    EXPECT_FLOAT_EQ(che.tracepolyA_checked(op, chi, N, LDA, m, radius, step), 0.f);
}
#endif

// Order one is a legal constant Chebyshev approximation. There is no T1
// storage or Hamiltonian action, and the ordinary vector/stride contract
// must still hold for both coefficient types.
TEST_F(MathChebyshevTest, ConstantOrderUsesOnlyT0)
{
    using Complex = std::complex<double>;
    constexpr int N = 2, lda = 4, count = 2, size = lda * count;
    const Complex untouched(101, -37);
    Complex input[size] = {{1, 2}, {-2, 3}, {71, 72}, {73, 74},
                           {3, -1}, {-4, -1}, {81, 82}, {83, 84}};
    ModuleBase::Chebyshev<double> che(1);
    int applications = 0;
    const std::function<void(Complex*, Complex*, int)> H =
        [&applications](Complex*, Complex*, int) { ++applications; };

    double t[2] = {-7, -8};
    che.getpolyval(0.25, t, 0);
    EXPECT_EQ(t[0], -7);
    che.getpolyval(0.25, t, 1);
    EXPECT_EQ(t[0], 1);
    EXPECT_EQ(t[1], -8);
    che.getpolyval(0.25, t, 2);
    EXPECT_EQ(t[0], 1);
    EXPECT_EQ(t[1], 0.25);

    std::vector<Complex> poly(size + 2, untouched);
    che.calpolyvec_complex(H, input, poly.data() + 1, N, lda, count);
    for (int i = 0; i < size; ++i)
    {
        EXPECT_EQ(poly[i + 1], i % lda < N ? input[i] : untouched);
    }
    EXPECT_EQ(poly.front(), untouched);
    EXPECT_EQ(poly.back(), untouched);
    EXPECT_EQ(che.polyvec_padding(poly.data() + 1, N, lda, count, 1., 0.2), 0.);
    che.tracepolyA(H, input, N, lda, count);
    EXPECT_DOUBLE_EQ(che.polytrace[0], 45.);
    EXPECT_DOUBLE_EQ(che.tracepolyA_checked(H, input, N, lda, count, 1., 0.2), 0.);
    EXPECT_DOUBLE_EQ(che.polytrace[0], 45.);
    che.tracepolyA(H, input, 0, lda, count);
    EXPECT_DOUBLE_EQ(che.polytrace[0], 0.);
    EXPECT_DOUBLE_EQ(che.tracepolyA_checked(H, input, 0, lda, count, 1., 0.2), 0.);
    EXPECT_DOUBLE_EQ(che.polytrace[0], 0.);

    che.calcoef_real([](double) { return 2.; });
    che.calcoef_complex([](Complex) { return Complex(1., -2.); });
    std::vector<Complex> out(size + 2, untouched);
    che.calfinalvec_real(H, input, out.data() + 1, N, lda, count);
    for (int i = 0; i < size; ++i)
    {
        EXPECT_NEAR(std::abs(out[i + 1] - 2. * input[i]), 0., 1e-12);
    }
    EXPECT_EQ(out.front(), untouched);
    EXPECT_EQ(out.back(), untouched);
    // Preserve the original in-place final-vector behavior.
    che.calfinalvec_complex(H, out.data() + 1, out.data() + 1, N, lda, count);
    for (int i = 0; i < size; ++i)
    {
        EXPECT_NEAR(std::abs(out[i + 1] - Complex(2., -4.) * input[i]), 0., 1e-12);
    }
    EXPECT_EQ(out.front(), untouched);
    EXPECT_EQ(out.back(), untouched);

    che.tracepolyA(H, input, N, lda, count);
    che.tracepolyA(H, input, N, lda, 0);
    EXPECT_DOUBLE_EQ(che.polytrace[0], 0.);
    EXPECT_DOUBLE_EQ(che.tracepolyA_checked(H, input, N, lda, 0, 1., 0.2), 0.);
    EXPECT_DOUBLE_EQ(che.polytrace[0], 0.);
    che.calpolyvec_complex(H, input, poly.data() + 1, N, lda, 0);
    che.calfinalvec_real(H, input, out.data() + 1, N, lda, 0);
    che.calfinalvec_complex(H, input, out.data() + 1, N, lda, 0);
    EXPECT_EQ(applications, 0);
}

int main(int argc, char** argv)
{
#ifdef __MPI
    MPI_Init(&argc, &argv);
#endif
    testing::InitGoogleTest(&argc, argv);
    int result = RUN_ALL_TESTS();
#ifdef __MPI
    MPI_Finalize();
#endif
    return result;
}

#include "source_estate/occupy.h"
#include "source_pw/module_stodft/sto_func.h"

#include <cmath>
#include <gtest/gtest.h>
#include <limits>
#include <type_traits>

// Supply only the external smearing setting consumed by the real constructor.
// All Sto_Func methods are linked from sto_func.cpp, without the SCF machinery.
double Occupy::gaussian_parameter = 0.125;

namespace
{
template <typename Real> void expect_relative(Real actual, long double expected)
{
    const long double magnitude = std::abs(expected);
    const long double tolerance = 32 * std::numeric_limits<Real>::epsilon() * magnitude;
    const long double observed = actual;
    // A relative tolerance is essential: returning zero must fail even for tails.
    EXPECT_NEAR(observed, expected, tolerance);
}

long double fermi_reference(long double x)
{
    const long double negative_x = -x;
    const long double boltzmann = std::exp(negative_x);
    return boltzmann / (1 + boltzmann);
}

template <typename Real> class StoFuncTest : public testing::Test
{
  protected:
    Sto_Func<Real> function;
    Real lower = -3;
    Real upper = 5;

    void SetUp() override
    {
        function.set_E_range(&lower, &upper);
        function.tem = 2;
        function.mu = 1;
        function.sigma = 2;
        function.targ_e = 1;
        function.t = 0;
    }

    void use_identity_range()
    {
        lower = -1;
        upper = 1;
        function.tem = 1;
        function.mu = 0;
        function.sigma = 1;
        function.targ_e = 0;
    }
};

#ifdef __FLOAT_FFTW
using Precisions = testing::Types<double, float>;
#else
using Precisions = testing::Types<double>;
#endif
TYPED_TEST_SUITE(StoFuncTest, Precisions);

TYPED_TEST(StoFuncTest, ConstructorUsesSmearingAndInitializesControls)
{
    const Sto_Func<TypeParam> fresh;
    const TypeParam smearing = Occupy::gaussian_parameter;
    EXPECT_EQ(fresh.tem, smearing);
    EXPECT_EQ(fresh.mu, 0);
    EXPECT_EQ(fresh.t, 0);
    EXPECT_EQ(fresh.sigma, 0);
    EXPECT_EQ(fresh.targ_e, 0);
    EXPECT_EQ(fresh.Emin, nullptr);
    EXPECT_EQ(fresh.Emax, nullptr);
}

TYPED_TEST(StoFuncTest, FermiValuesAndRootsMatchIndependentReference)
{
    const TypeParam scaled[] = {-1,
        -0.5,
        0,
        0.5,
        1};
    const TypeParam energies[] = {-3,
        -1,
        1,
        3,
        5};
    for (int i = 0; i < 5; ++i)
    {
        SCOPED_TRACE(i);
        const long double x = i - 2;
        const long double negative_x = -x;
        const long double occupation = fermi_reference(x);
        const long double hole = fermi_reference(negative_x);
        const long double root = std::sqrt(occupation);
        const long double root_hole = std::sqrt(hole);
        const long double weighted = energies[i] * occupation;
        const TypeParam direct = this->function.fd(energies[i]);
        const TypeParam normalized = this->function.nfd(scaled[i]);
        const TypeParam direct_root = this->function.root_fd(energies[i]);
        const TypeParam normalized_root = this->function.nroot_fd(scaled[i]);
        const TypeParam normalized_hole = this->function.nroot_mfd(scaled[i]);
        const TypeParam energy_weighted = this->function.nxfd(scaled[i]);
        expect_relative(direct, occupation);
        expect_relative(normalized, occupation);
        expect_relative(direct_root, root);
        expect_relative(normalized_root, root);
        expect_relative(normalized_hole, root_hole);
        expect_relative(energy_weighted, weighted);
    }
}

TYPED_TEST(StoFuncTest, FermiCutoffKeepsTheBoundaryAndRejectsItsNextNeighbor)
{
    this->use_identity_range();
    const TypeParam boundary = 36;
    const TypeParam infinity = std::numeric_limits<TypeParam>::infinity();
    const TypeParam below = std::nextafter(boundary, TypeParam(0));
    const TypeParam above = std::nextafter(boundary, infinity);
    const TypeParam inside[] = {below, boundary};
    for (const TypeParam energy : inside)
    {
        SCOPED_TRACE(energy);
        const long double expected = fermi_reference(energy);
        const long double weighted = energy * expected;
        const TypeParam direct = this->function.fd(energy);
        const TypeParam normalized = this->function.nfd(energy);
        const TypeParam energy_weighted = this->function.nxfd(energy);
        expect_relative(direct, expected);
        expect_relative(normalized, expected);
        expect_relative(energy_weighted, weighted);
    }
    const TypeParam direct = this->function.fd(above);
    const TypeParam normalized = this->function.nfd(above);
    const TypeParam weighted = this->function.nxfd(above);
    EXPECT_EQ(direct, 0);
    EXPECT_EQ(normalized, 0);
    EXPECT_EQ(weighted, 0);
}

TYPED_TEST(StoFuncTest, RootCutoffsKeepTheirBoundariesOnOppositeTails)
{
    this->use_identity_range();
    const TypeParam boundary = 72;
    const TypeParam infinity = std::numeric_limits<TypeParam>::infinity();
    const TypeParam below = std::nextafter(boundary, TypeParam(0));
    const TypeParam above = std::nextafter(boundary, infinity);
    const TypeParam inside[] = {below, boundary};
    for (const TypeParam energy : inside)
    {
        SCOPED_TRACE(energy);
        const long double occupation = fermi_reference(energy);
        const long double expected = std::sqrt(occupation);
        const TypeParam negative_energy = -energy;
        const TypeParam direct = this->function.root_fd(energy);
        const TypeParam normalized = this->function.nroot_fd(energy);
        const TypeParam hole = this->function.nroot_mfd(negative_energy);
        expect_relative(direct, expected);
        expect_relative(normalized, expected);
        expect_relative(hole, expected);
    }
    const TypeParam negative_above = -above;
    const TypeParam direct = this->function.root_fd(above);
    const TypeParam normalized = this->function.nroot_fd(above);
    const TypeParam hole = this->function.nroot_mfd(negative_above);
    EXPECT_EQ(direct, 0);
    EXPECT_EQ(normalized, 0);
    EXPECT_EQ(hole, 0);

    const TypeParam intermediate = 40;
    const long double occupation = fermi_reference(intermediate);
    const long double expected = std::sqrt(occupation);
    const TypeParam root = this->function.nroot_fd(intermediate);
    const TypeParam truncated = this->function.nfd(intermediate);
    expect_relative(root, expected);
    EXPECT_EQ(truncated, 0);
}

TYPED_TEST(StoFuncTest, EntropyMatchesHyperbolicReferenceAndHasCorrectSign)
{
    const TypeParam scaled[] = {-1,
        -0.5,
        0,
        0.5,
        1};
    const TypeParam energies[] = {-3,
        -1,
        1,
        3,
        5};
    for (int i = 0; i < 5; ++i)
    {
        SCOPED_TRACE(i);
        const long double half_x = (i - 2) / 2.0L;
        const long double twice_cosh = 2 * std::cosh(half_x);
        const long double expected = half_x * std::tanh(half_x) - std::log(twice_cosh);
        const long double positive_entropy = -expected;
        const long double root_expected = std::sqrt(positive_entropy);
        const TypeParam direct = this->function.fdlnfd(energies[i]);
        const TypeParam normalized = this->function.nfdlnfd(scaled[i]);
        const TypeParam root = this->function.n_root_fdlnfd(scaled[i]);
        expect_relative(direct, expected);
        expect_relative(normalized, expected);
        expect_relative(root, root_expected);
        EXPECT_LT(normalized, 0);
        EXPECT_GT(root, 0);
    }
}

TYPED_TEST(StoFuncTest, EntropyTailsRemainSmoothAndSymmetric)
{
    this->use_identity_range();
    const TypeParam energies[] = {35, 36, 37, 40, 60};
    for (const TypeParam energy : energies)
    {
        SCOPED_TRACE(energy);
        const long double y = std::exp(-static_cast<long double>(energy));
        const long double entropy = energy * y / (1 + y) + std::log1p(y);
        const long double negative_entropy = -entropy;
        const long double root_entropy = std::sqrt(entropy);
        const TypeParam direct = this->function.fdlnfd(energy);
        const TypeParam normalized = this->function.nfdlnfd(energy);
        const TypeParam root = this->function.n_root_fdlnfd(energy);
        const TypeParam negative_energy = -energy;
        const TypeParam opposite = this->function.fdlnfd(negative_energy);
        expect_relative(direct, negative_entropy);
        expect_relative(normalized, negative_entropy);
        expect_relative(opposite, negative_entropy);
        expect_relative(root, root_entropy);
        EXPECT_LT(direct, 0);
        EXPECT_GT(root, 0);
    }
}

TYPED_TEST(StoFuncTest, TrigonometricFunctionsUseMappedEnergyAndTime)
{
    const TypeParam scaled[] = {-1,
        -0.5,
        0,
        0.5,
        1};
    const TypeParam energies[] = {-3,
        -1,
        1,
        3,
        5};
    this->function.t = 0.25;
    for (int i = 0; i < 5; ++i)
    {
        SCOPED_TRACE(i);
        const long double phase = energies[i] * 0.25L;
        const long double cosine = std::cos(phase);
        const long double sine = std::sin(phase);
        const long double negative_sine = -sine;
        const TypeParam actual_cosine = this->function.ncos(scaled[i]);
        const TypeParam actual_sine = this->function.nsin(scaled[i]);
        const TypeParam actual_negative = this->function.n_sin(scaled[i]);
        expect_relative(actual_cosine, cosine);
        expect_relative(actual_sine, sine);
        expect_relative(actual_negative, negative_sine);
    }
    this->function.t = 0;
    const TypeParam cosine = this->function.ncos(1);
    const TypeParam sine = this->function.nsin(1);
    const TypeParam negative_sine = this->function.n_sin(1);
    EXPECT_EQ(cosine, 1);
    EXPECT_EQ(sine, 0);
    EXPECT_EQ(negative_sine, 0);
}

TYPED_TEST(StoFuncTest, GaussiansMatchNormalDistributionAndWidthScaling)
{
    const long double pi = std::acos(-1.0L);
    const long double two_pi = 2 * pi;
    const long double normalization = std::sqrt(two_pi);
    const TypeParam widths[] = {0.5, 2};
    const TypeParam offsets[] = {-2,
        -1,
        0,
        1,
        2};
    for (const TypeParam width : widths)
    {
        SCOPED_TRACE(width);
        this->function.sigma = width;
        for (const TypeParam offset : offsets)
        {
            SCOPED_TRACE(offset);
            const TypeParam energy = 1 + width * offset;
            const TypeParam scaled = (energy - 1) / 4;
            const long double exponent = -0.5L * offset * offset;
            const long double expected = std::exp(exponent) / (normalization * width);
            const long double root_expected = std::sqrt(expected);
            const TypeParam direct = this->function.gauss(energy);
            const TypeParam normalized = this->function.ngauss(scaled);
            const TypeParam root = this->function.nroot_gauss(scaled);
            expect_relative(direct, expected);
            expect_relative(normalized, expected);
            expect_relative(root, root_expected);
        }
    }
}

TYPED_TEST(StoFuncTest, GaussianCutoffKeepsExponentSeventyTwo)
{
    this->use_identity_range();
    const long double pi = std::acos(-1.0L);
    const long double two_pi = 2 * pi;
    const long double normalization = std::sqrt(two_pi);
    const TypeParam boundary = 12; // E^2 / (2 sigma^2) == 72 exactly.
    const TypeParam infinity = std::numeric_limits<TypeParam>::infinity();
    const TypeParam below = std::nextafter(boundary, TypeParam(0));
    const TypeParam above = std::nextafter(boundary, infinity);
    const TypeParam signs[] = {-1, 1};
    for (const TypeParam sign : signs)
    {
        const TypeParam inside[] = {sign * below, sign * boundary};
        for (const TypeParam energy : inside)
        {
            SCOPED_TRACE(energy);
            const long double exponent = -0.5L * energy * energy;
            const long double expected = std::exp(exponent) / normalization;
            const TypeParam direct = this->function.gauss(energy);
            const TypeParam normalized = this->function.ngauss(energy);
            // Rounding the stored REAL exponent is amplified by |exponent|
            // in exp(). Account for that conditioning near a = 72, while
            // keeping a relative tolerance that still rejects a zero tail.
            const long double exponent_magnitude = std::abs(exponent);
            const long double relative_error = (2 + exponent_magnitude) * std::numeric_limits<TypeParam>::epsilon();
            const long double tolerance = relative_error * expected;
            const long double direct_wide = direct;
            const long double normalized_wide = normalized;
            EXPECT_NEAR(direct_wide, expected, tolerance);
            EXPECT_NEAR(normalized_wide, expected, tolerance);
        }
        const TypeParam outside = sign * above;
        const TypeParam direct = this->function.gauss(outside);
        const TypeParam normalized = this->function.ngauss(outside);
        EXPECT_EQ(direct, 0);
        EXPECT_EQ(normalized, 0);
    }
}

TYPED_TEST(StoFuncTest, RootGaussianHasItsOwnWiderTailCutoff)
{
    this->use_identity_range();
    const long double pi = std::acos(-1.0L);
    const long double two_pi = 2 * pi;
    const long double normalization = std::sqrt(two_pi);
    const TypeParam inside[] = {-16,
        -14,
        14,
        16};
    for (const TypeParam energy : inside)
    {
        SCOPED_TRACE(energy);
        const long double exponent = -0.5L * energy * energy;
        const long double gaussian = std::exp(exponent) / normalization;
        const long double expected = std::sqrt(gaussian);
        const TypeParam root = this->function.nroot_gauss(energy);
        const TypeParam truncated = this->function.ngauss(energy);
        expect_relative(root, expected);
        EXPECT_EQ(truncated, 0);
    }
    const TypeParam outside[] = {-18, 18};
    for (const TypeParam energy : outside)
    {
        const TypeParam root = this->function.nroot_gauss(energy);
        EXPECT_EQ(root, 0);
    }
}

TYPED_TEST(StoFuncTest, EnergyRangeCanBeReboundAndUpdatedInPlace)
{
    TypeParam new_lower = -7;
    TypeParam new_upper = 1;
    this->function.set_E_range(&new_lower, &new_upper);
    // Mutating the old range must not affect the new binding.
    this->lower = 20;
    this->upper = 30;
    const TypeParam first = this->function.nfd(0);
    const long double expected_first = fermi_reference(-2);
    expect_relative(first, expected_first);

    new_lower = -3;
    new_upper = 5;
    const TypeParam second = this->function.nfd(0);
    EXPECT_EQ(second, TypeParam(0.5));
    const TypeParam last_energy = this->function.nxfd(1);
    const long double occupation = fermi_reference(2);
    const long double expected_last = 5 * occupation;
    expect_relative(last_energy, expected_last);
}
} // namespace

/************************************************
 *  unit test of sto_func.cpp  (occupation / entropy kernels of SDFT)
 *
 *  Goal: turn the "Ne vs TS Chebyshev precision asymmetry" failure into a
 *  self-checking regression test. Two known failure modes:
 *   (1) computing `1 - f` by subtraction loses accuracy when f -> 1 or f -> 0,
 *       which destroys the relative accuracy of the entropy density g;
 *   (2) an artificial cutoff such as `if (x > 36) return 0` introduces a
 *       discontinuity in the expanded function, which lifts the tail of the
 *       Chebyshev coefficients by several orders of magnitude and is then
 *       amplified by |x| > 1 into an O(1) spurious entropy.
 *
 *  Only mathematical/physical properties are asserted here (no implementation
 *  detail), so any correct implementation passes.
 *
 *  Sign convention of sto_func.cpp (must be respected, otherwise TS flips sign):
 *      fdlnfd(e)           =  f ln f + (1-f) ln(1-f)   <= 0   (i.e. -g)
 *      nfdlnfd(rawe)       =  the same negative value         (i.e. -g)
 *      n_root_fdlnfd(rawe) =  sqrt(g) >= 0                    (expanded by method 2)
 *  with g = -f ln f - (1-f) ln(1-f) >= 0 the true entropy density.
 *  The "n*" variants take the normalized Chebyshev coordinate rawe in [-1,1]
 *  and restore the energy through [Emin, Emax].
 ***********************************************/

namespace
{
const double kT = 25.57754484; // 348 eV, the production temperature [Ry]
const double mu = 0.3;         // arbitrary chemical potential inside the spectrum [Ry]

// Independent closed form (equivalent, but free of cancellation):
//   g(x) = ln(2cosh(x/2)) - (x/2)tanh(x/2) = |x|*y/(1+y) + ln(1+y), y = exp(-|x|)
// It follows a completely different path than "compute f, then take log" in
// ABACUS and agrees with a 50-digit mpmath reference to ~1e-16 relative
// for |x| <= 60.
double g_reference(double x)
{
    const double y = std::exp(-std::fabs(x));
    return std::fabs(x) * y / (1.0 + y) + std::log1p(y);
}
} // namespace

/**
 * - Tested Functions:
 *   - Sto_Func::fd / root_fd            (occupation f and sqrt(f), input = physical energy)
 *   - Sto_Func::nroot_fd                (sqrt(f), input = normalized coordinate)
 *   - Sto_Func::fdlnfd                  (f ln f + (1-f) ln(1-f) = -g, input = physical energy)
 *   - Sto_Func::n_root_fdlnfd           (sqrt(g), input = normalized coordinate)
 */
class TestStoFunc : public ::testing::Test
{
  protected:
    Sto_Func<double> sto;
    double emin = 0.0;
    double emax = 0.0;
    double xc = 0.0; // centre of [xmin,xmax] in units of x=(E-mu)/kT
    double xh = 1.0; // half width

    void SetUp() override
    {
        sto.tem = kT;
        sto.mu = mu;
        set_x_range(-10.0, 50.0);
    }

    // Chebyshev interval used by the "n*" variants: x in [xmin,xmax] <=> rawe in [-1,1]
    void set_x_range(double xmin, double xmax)
    {
        xc = 0.5 * (xmin + xmax);
        xh = 0.5 * (xmax - xmin);
        emin = mu + xmin * kT;
        emax = mu + xmax * kT;
        sto.set_E_range(&emin, &emax);
    }

    double to_rawe(double x) const
    {
        return (x - xc) / xh;
    }
};

// 1) identities and independent reference: f(x)+f(-x)=1, g symmetric, sqrt(g)^2=g, f(0)=1/2, g(0)=ln2
TEST_F(TestStoFunc, identities_and_independent_reference)
{
    EXPECT_NEAR(sto.fd(mu), 0.5, 1e-16);
    EXPECT_NEAR(-sto.fdlnfd(mu), std::log(2.0), 1e-14);
    EXPECT_NEAR(sto.n_root_fdlnfd(to_rawe(0.0)), std::sqrt(std::log(2.0)), 1e-13);

    set_x_range(-20.0, 20.0);
    for (double x = -20.0; x <= 20.0; x += 0.5)
    {
        const double e = mu + x * kT;
        const double e_neg = mu - x * kT;
        const double g = -sto.fdlnfd(e);

        EXPECT_NEAR(sto.fd(e) + sto.fd(e_neg), 1.0, 1e-14);          // particle-hole symmetry
        EXPECT_NEAR(g, -sto.fdlnfd(e_neg), 1e-13);                   // g is even in x
        EXPECT_GE(g, 0.0);                                           // entropy is non-negative
        EXPECT_LE(sto.fdlnfd(e), 0.0);                               // sign convention
        EXPECT_NEAR(g, g_reference(x), 1e-13 * (1.0 + std::fabs(g_reference(x))));
        EXPECT_NEAR(sto.n_root_fdlnfd(to_rawe(x)) * sto.n_root_fdlnfd(to_rawe(x)), g, 1e-13);
        EXPECT_GE(sto.fd(e), 0.0);
        EXPECT_LE(sto.fd(e), 1.0);
    }
}

// 2) key regression: the expanded function must not contain an artificial jump.
//    The true value is still 1e-13 ... 9e-8 for x in (36,45); `if (x>36) return 0`
//    flattens it, leaving a step of sqrt(g(36)) = 9.26e-8 whose Chebyshev
//    coefficient tail is ~2e-9, whereas a correct implementation stays ~1e-15.
TEST_F(TestStoFunc, no_artificial_cutoff_jump)
{
    // (a) for x in (36,45) g must still be positive and match the reference
    for (double x = 36.5; x <= 45.0; x += 0.5)
    {
        const double e = mu + x * kT;
        const double g = -sto.fdlnfd(e);
        const double g_ref = g_reference(x);
        EXPECT_GT(g, 0.0);                     // the original returns 0 here -> FAIL
        EXPECT_NEAR(g, g_ref, 1e-12 * g_ref + 1e-300);
        EXPECT_GT(sto.n_root_fdlnfd(to_rawe(x)), 0.0);   // same for sqrt(g)
    }

    // (b) sqrt(g) is continuous on [33,45]: with a 1e-2 step the difference
    //     between neighbours must stay far below the 9.3e-8 artificial step.
    //     The steepest legitimate slope in this range is at x=33,
    //     |d sqrt(g)/dx| ~ 0.5*sqrt(g(33)) ~ 2.5e-7, i.e. ~2.5e-9 per 1e-2 step.
    double max_step = 0.0;
    double prev = sto.n_root_fdlnfd(to_rawe(33.0));
    for (int i = 1; i <= 1200; ++i)
    {
        const double x = 33.0 + 0.01 * i;
        const double cur = sto.n_root_fdlnfd(to_rawe(x));
        max_step = std::max(max_step, std::fabs(cur - prev));
        EXPECT_LE(cur, prev + 1e-15);          // sqrt(g) is non-increasing for x>0
        prev = cur;
    }
    EXPECT_LE(max_step, 1e-8);                 // artificial step 9.3e-8 -> FAIL
}

// 3) tail asymptotics and extremes: no NaN/Inf, and no crude truncation of a meaningful tail
TEST_F(TestStoFunc, tail_asymptotics_and_extremes)
{
    set_x_range(-800.0, 800.0);
    for (double x: {50.0, 80.0, 120.0, 200.0})
    {
        const double g = -sto.fdlnfd(mu + x * kT);
        const double asym = std::exp(-x) * (x + 1.0);
        EXPECT_GT(g, 0.0);                     // the original is 0 for x>36 -> FAIL
        EXPECT_NEAR(g / asym, 1.0, 1e-9);
    }
    for (double x: {-50.0, -80.0, -120.0, -200.0})
    {
        const double g = -sto.fdlnfd(mu + x * kT);
        const double asym = std::exp(x) * (-x + 1.0);
        EXPECT_GT(g, 0.0);
        EXPECT_NEAR(g / asym, 1.0, 1e-9);
    }
    for (double x: {-700.0, 700.0, -745.0, 745.0, 1000.0, -1000.0})
    {
        const double e = mu + x * kT;
        EXPECT_TRUE(std::isfinite(sto.fd(e)));
        EXPECT_TRUE(std::isfinite(sto.fdlnfd(e)));
        EXPECT_TRUE(std::isfinite(sto.n_root_fdlnfd(to_rawe(x))));
        EXPECT_GE(sto.fd(e), 0.0);
        EXPECT_LE(sto.fd(e), 1.0);
        EXPECT_GE(-sto.fdlnfd(e), 0.0);
    }
}

// 4) monotonicity and sqrt(f) consistency (method 2 uses sqrt(f) for Ne)
TEST_F(TestStoFunc, monotonicity_and_sqrt_f)
{
    set_x_range(-50.0, 50.0);
    double prev = sto.fd(mu - 50.0 * kT);
    for (int i = -5000; i <= 5000; ++i)
    {
        const double x = 0.01 * i;
        const double e = mu + x * kT;
        const double cur = sto.fd(e);
        EXPECT_LE(cur, prev + 1e-16);          // f is non-increasing
        prev = cur;
        const double sf = sto.root_fd(e);
        EXPECT_GE(sf, 0.0);
        EXPECT_NEAR(sf * sf, cur, 1e-14);
        const double nsf = sto.nroot_fd(to_rawe(x));
        EXPECT_NEAR(nsf * nsf, cur, 1e-13);
    }
}

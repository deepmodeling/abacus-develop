#include <gtest/gtest.h>
#include <utility>
#include <functional>
#include "source_pw/module_stodft/sto_dos_lanczos.h"

#ifdef __MPI
#include <mpi.h>
#endif

namespace
{
using Complex = std::complex<double>;
using Sto_DOS_Lanczos::DOSMeasure;

double Gaussian(double energy, double center, double sigma)
{
    const double x = (energy - center) / sigma;
    return std::exp(-x * x / 2) / (std::sqrt(2 * std::acos(-1.)) * sigma);
}

DOSMeasure diagonal_measure(const std::vector<double>& energies, const std::vector<double>& weights, int order)
{
    int rank = 0, ranks = 1;
#ifdef __MPI
    MPI_Comm_rank(MPI_COMM_WORLD, &rank);
    MPI_Comm_size(MPI_COMM_WORLD, &ranks);
#endif
    std::vector<Complex> initial;
    std::vector<double> diagonal;
    for (size_t i = rank; i < energies.size(); i += ranks)
    {
        // Complex phases, independently partitioned physical components,
        // and a zero-padded stride contribute only their actual norm.
        initial.push_back(std::polar(std::sqrt(weights[i] / 2), 0.31 * (i + 1)));
        initial.push_back(Complex{});
        diagonal.push_back(energies[i] / ModuleBase::Ry_to_eV);
        diagonal.push_back(1234.0);
    }
    const std::function<void(const std::vector<Complex>&,std::vector<Complex>&)> apply = [&](const std::vector<Complex>& x, std::vector<Complex>& y)
    {
        for (size_t i = 0; i < x.size(); ++i) { y[i] = diagonal[i] * x[i]; }
    };
    const std::function<void(const std::vector<Complex>&,const std::vector<Complex>&,std::vector<double>&,bool)> dot
        = [](const std::vector<Complex>& x, const std::vector<Complex>& y,
             std::vector<double>& products, bool with_norm)
    {
        products.assign(with_norm ? 2 : 1, 0.);
        for (size_t i = 0; i < x.size(); ++i)
        {
            products[0] += std::real(std::conj(x[i]) * y[i]);
            if (with_norm) { products[1] += std::norm(x[i]); }
        }
#ifdef __MPI
        MPI_Allreduce(MPI_IN_PLACE, products.data(), static_cast<int>(products.size()), MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD);
#endif
    };
    const size_t stride = initial.size();
    return Sto_DOS_Lanczos::calculate_batch(std::move(initial), stride, 1, order, 2, apply, dot).front();
}

double moment(const Sto_DOS_Lanczos::Spectrum& s)
{
    double moment = 0;
    for (size_t i = 0; i < s.weights.size(); ++i) { moment += s.weights[i] * s.energies[i]; }
    return moment;
}
} // namespace

TEST(StoDosLanczos, EndpointSampleSumAndContinuousAreaAreDistinct)
{
    const DOSMeasure result = diagonal_measure({0.}, {1.}, 1);
    ASSERT_EQ(result.steps, 1);
    ASSERT_EQ(result.spectrum.energies.size(), 1u);
    EXPECT_NEAR(result.spectrum.total_weight(), 1., 8e-16);
    EXPECT_NEAR(result.spectrum.integral(0., 1.2, 0.07), .5, 8e-16);
    EXPECT_NEAR(result.spectrum.density(0., .07), 5.699175434306181, 1e-14);
    double sampled = 0;
    for (int i = 0; i < 25; ++i)
    {
        sampled += result.spectrum.density(i * .05, .07) * .05;
    }
    EXPECT_NEAR(sampled, .6424793858576547, 2e-15);
    EXPECT_EQ(result.error(0., .07, result.spectrum.density(0., .07)), 0.);
}

TEST(StoDosLanczos, UnequalWeightsAndPhysicalFirstMoment)
{
    const DOSMeasure result = diagonal_measure({-.21, .37}, {1.7, 3.2}, 2);
    ASSERT_EQ(result.steps, 2);
    ASSERT_EQ(result.spectrum.energies.size(), 2u);
    EXPECT_NEAR(result.spectrum.energies[0], -.21, 2e-15);
    EXPECT_NEAR(result.spectrum.energies[1], .37, 2e-15);
    EXPECT_NEAR(result.spectrum.weights[0], 1.7, 2e-14);
    EXPECT_NEAR(result.spectrum.weights[1], 3.2, 2e-14);
    EXPECT_NEAR(result.spectrum.total_weight(), 4.9, 2e-14);
    EXPECT_NEAR(moment(result.spectrum), .827, 2e-14);
    double sampled = 0, first = 0;
    for (int i = 0; i <= 40; ++i)
    {
        const double e = -1 + .05 * i;
        const double dos = result.spectrum.density(e, .07);
        EXPECT_NEAR(dos, 1.7 * Gaussian(e, -.21, .07) + 3.2 * Gaussian(e, .37, .07), 2e-12);
        EXPECT_GE(dos, 0);
        sampled += dos * .05;
        first += e * dos * .05;
    }
    EXPECT_NEAR(sampled, 4.9, 2e-13);
    EXPECT_NEAR(first, .827, 2e-13);
    EXPECT_NEAR(result.spectrum.integral(-1, .1, .07) + result.spectrum.integral(.1, 1, .07),
                result.spectrum.integral(-1, 1, .07), 3e-14);
}

TEST(StoDosLanczos, SingleOrderBoundAndTrueBreakdown)
{
    const DOSMeasure one = diagonal_measure({-.21, .37}, {1.7, 3.2}, 1);
    ASSERT_EQ(one.steps, 1);
    EXPECT_GT(one.first_residual, 0);
    EXPECT_NEAR(one.spectrum.total_weight(), 4.9, 2e-14);
    EXPECT_NEAR(moment(one.spectrum), .827, 2e-14);
    for (int i = 0; i <= 80; ++i)
    {
        const double e = -2. + i * .05;
        const double approx = one.spectrum.density(e, .07);
        const double truth = 1.7 * Gaussian(e, -.21, .07) + 3.2 * Gaussian(e, .37, .07);
        EXPECT_LE(std::abs(approx - truth), one.error(e, .07, approx));
    }
    const DOSMeasure equal = diagonal_measure({3.125, 3.125, 3.125, 3.125}, {1.7, 3.2, 1., .1}, 8);
    ASSERT_EQ(equal.steps, 1);
    EXPECT_NEAR(equal.spectrum.total_weight(), 6., 2e-14);
    EXPECT_NEAR(equal.spectrum.energies[0], 3.125, 1e-13);
    EXPECT_NEAR(equal.spectrum.density(3.125, .1), 6. * Gaussian(3.125, 3.125, .1), 2e-12);
    ASSERT_EQ(equal.previous.energies, equal.spectrum.energies);
    EXPECT_EQ(equal.error(3.125, .1, equal.spectrum.density(3.125, .1)), 0.);
}

TEST(StoDosLanczos, NearDegenerateAndPositiveEnergyShift)
{
    const std::vector<double> e{1000., 1000. + 1e-8, 1003.};
    const std::vector<double> w{1.25, .75, 3.};
    const DOSMeasure r = diagonal_measure(e, w, 3);
    EXPECT_NEAR(r.spectrum.total_weight(), 5., 1e-13);
    EXPECT_NEAR(moment(r.spectrum), 5009.0000000075, 2e-10);
    for (double x : {999.9, 1000., 1000.2, 1003., 1003.1})
    {
        double expected = 0;
        for (int j = 0; j < 3; ++j) { expected += w[j] * Gaussian(x, e[j], .07); }
        EXPECT_NEAR(r.spectrum.density(x, .07), expected, 1e-8);
    }
}

TEST(StoDosLanczos, EmptyAndZeroWeightWithLegalGaussianExtremes)
{
    const DOSMeasure empty = diagonal_measure({}, {}, 3);
    EXPECT_EQ(empty.steps, 0);
    EXPECT_EQ(empty.spectrum.total_weight(), 0.);
    EXPECT_EQ(empty.spectrum.density(0., 1e-200), 0.);
    EXPECT_EQ(empty.error(0., 1e-200, 0.), 0.);
    const DOSMeasure zero = diagonal_measure({2., 5.}, {0., 0.}, 3);
    EXPECT_EQ(zero.steps, 0);
    EXPECT_EQ(zero.spectrum.integral(-1., 1., .1), 0.);
    const DOSMeasure single = diagonal_measure({0., 100.}, {1., 0.}, 1);
    EXPECT_NEAR(single.spectrum.total_weight(), 1., 1e-15);
    EXPECT_NEAR(single.spectrum.density(0., 1e-200) * 1e-200, 1 / std::sqrt(2 * std::acos(-1.)), 1e-15);
    EXPECT_NEAR(single.spectrum.density(0., 1e200) * 1e200, 1 / std::sqrt(2 * std::acos(-1.)), 1e-15);
    EXPECT_NEAR(single.spectrum.integral(-1., 1., 1e-200), 1., 1e-15);
    EXPECT_NEAR(single.spectrum.integral(0., 1., 1e-200), .5, 1e-15);
    // A huge one-sided physical window must not lose its moderate endpoint
    // through a+width cancellation.
    EXPECT_NEAR(single.spectrum.integral(-1e300, 1., 1.), .8413447460685429, 1e-15);
    EXPECT_NEAR(single.spectrum.integral(-1., 1e300, 1.), .8413447460685429, 1e-15);
    for (const double sigma : {1e20, 1e100, 1e200, 1e300})
    {
        // These tiny continuous probabilities are representable and
        // should not disappear through subtraction of two near-one CDFs.
        EXPECT_NEAR(single.spectrum.integral(0., 1., sigma) * sigma,
                    1 / std::sqrt(2 * std::acos(-1.)), 2e-15);
    }
}
TEST(StoDosLanczos, TinyWeightVarianceAndDensityRemainRepresentable)
{
    Sto_DOS_Lanczos::Spectrum tiny;
    tiny.energies = {0.};
    tiny.weights = {1e-400L};
    const double density = tiny.density(0., 1e-300);
    EXPECT_NEAR(density * 1e100, 1. / std::sqrt(2 * std::acos(-1.)), 2e-15);
    const DOSMeasure r = diagonal_measure({-1e-100, 1e-100}, {.5e-300, .5e-300}, 1);
    ASSERT_EQ(r.steps, 1);
    EXPECT_GT(r.first_residual, 0.);
    EXPECT_NEAR(r.error(0., 1e-200, r.spectrum.density(0., 1e-200)),
                1. / std::sqrt(2. * std::acos(-1.) * std::exp(1.)), 1e-13);
}

TEST(StoDosLanczos, IndependentBatchPartitionAndSignedWeights)
{
    int rank = 0, ranks = 1;
#ifdef __MPI
    MPI_Comm_rank(MPI_COMM_WORLD, &rank);
    MPI_Comm_size(MPI_COMM_WORLD, &ranks);
#endif
    std::vector<double> diagonal;
    std::vector<Complex> first, second;
    const std::vector<double> nodes{-.21, .37, .83};
    for (int i = rank; i < static_cast<int>(nodes.size()); i += ranks)
    {
        diagonal.push_back(nodes[i] / ModuleBase::Ry_to_eV);
        diagonal.push_back(777.); // padding
        first.push_back(std::polar(std::sqrt(i + 1.), .31 * i));
        first.push_back(Complex{});
        second.push_back(std::polar(std::sqrt(4. - i), -.23 * i));
        second.push_back(Complex{});
    }
    const size_t stride = diagonal.size();
    const std::function<std::vector<DOSMeasure>(std::vector<Complex>,int,double)> run = [&](std::vector<Complex> q, int columns, double weight)
    {
        const std::function<void(const std::vector<Complex>&,std::vector<Complex>&)> apply = [&](const std::vector<Complex>& x, std::vector<Complex>& y)
        {
            for (int col = 0; col < columns; ++col)
            {
                const size_t offset = static_cast<size_t>(col) * stride;
                for (size_t i = 0; i < stride; ++i) { y[offset + i] = diagonal[i] * x[offset + i]; }
            }
        };
        const std::function<void(const std::vector<Complex>&,const std::vector<Complex>&,std::vector<double>&,bool)> dot
            = [&](const std::vector<Complex>& x, const std::vector<Complex>& y,
                  std::vector<double>& products, bool with_norm)
        {
            products.assign(with_norm ? 2 * columns : columns, 0.);
            for (int col = 0; col < columns; ++col)
            {
                const size_t offset = static_cast<size_t>(col) * stride;
                for (size_t i = offset; i < offset + stride; ++i)
                {
                    products[col] += std::real(std::conj(x[i]) * y[i]);
                    if (with_norm) { products[columns + col] += std::norm(x[i]); }
                }
            }
#ifdef __MPI
            MPI_Allreduce(MPI_IN_PLACE, products.data(), static_cast<int>(products.size()), MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD);
#endif
        };
        return Sto_DOS_Lanczos::calculate_batch(std::move(q), stride, columns, 3, weight, apply, dot);
    };
    std::vector<Complex> batch = first;
    batch.insert(batch.end(), second.begin(), second.end());
    const std::vector<DOSMeasure> joined = run(batch, 2, .75);
    const DOSMeasure a = run(first, 1, .75).front();
    const DOSMeasure b = run(second, 1, .75).front();
    ASSERT_EQ(joined.size(), 2u);
    for (double e : {-.21, .37, .83, .62})
    {
        EXPECT_DOUBLE_EQ(joined[0].spectrum.density(e, .07), a.spectrum.density(e, .07));
        EXPECT_DOUBLE_EQ(joined[1].spectrum.density(e, .07), b.spectrum.density(e, .07));
    }
    EXPECT_NEAR(a.spectrum.total_weight(), 4.5, 2e-14);
    EXPECT_NEAR(b.spectrum.total_weight(), 6.75, 2e-14);
    const DOSMeasure signed_measure = run(first, 1, -.25).front();
    EXPECT_NEAR(signed_measure.spectrum.total_weight(), -1.5, 2e-14);
    for (double e : {-.21, .37, .83, .62})
    {
        EXPECT_NEAR(signed_measure.spectrum.density(e, .07), -a.spectrum.density(e, .07) / 3, 2e-13);
    }
    const std::vector<DOSMeasure> zero = run(batch, 2, 0.);
    EXPECT_EQ(zero[0].steps, 0);
    EXPECT_EQ(zero[1].steps, 0);
    std::fill(second.begin(), second.end(), Complex{});
    std::vector<Complex> mixed = first;
    mixed.insert(mixed.end(), second.begin(), second.end());
    const std::vector<DOSMeasure> mixed_result = run(mixed, 2, .75);
    EXPECT_EQ(mixed_result[1].steps, 0);
    EXPECT_DOUBLE_EQ(mixed_result[0].spectrum.density(.37, .07), a.spectrum.density(.37, .07));
}

int main(int argc, char** argv)
{
#ifdef __MPI
    MPI_Init(&argc, &argv);
#endif
    testing::InitGoogleTest(&argc, argv);
    const int result = RUN_ALL_TESTS();
#ifdef __MPI
    MPI_Finalize();
#endif
    return result;
}

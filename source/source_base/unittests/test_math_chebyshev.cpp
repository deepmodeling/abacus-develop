#include "source_base/math_chebyshev.h"
#include <functional>
#include "gtest/gtest.h"

#include <cmath>
#include <complex>
#include <vector>

namespace
{
double exact_polynomial(const double x, const int order)
{
    if (x > 1.0) { return std::cosh(order * std::acosh(x)); }
    return std::cos(order * std::acos(x));
}

void check_final_vector(const int orders, const int bands, const double edge)
{
    const int n = 3;
    const int lda = 5;
    const double eigenvalues[n] = {-0.8, 0.3, edge};
    std::vector<std::complex<double>> initial(lda * bands, 0.0);
    for (int ib = 0; ib < bands; ++ib)
    {
        for (int ig = 0; ig < n; ++ig) { initial[ib * lda + ig] = {double(ib + 1), double(ig + 1)}; }
    }
    int applications = 0;
    std::function<void(std::complex<double>*, std::complex<double>*, int)> apply = [&](std::complex<double>* in, std::complex<double>* out, const int count) {
        ++applications;
        for (int ib = 0; ib < count; ++ib)
        {
            for (int ig = 0; ig < n; ++ig) { out[ib * lda + ig] = eigenvalues[ig] * in[ib * lda + ig]; }
        }
    };
    int observations = 0;
    std::function<void(const std::complex<double>*)> observe = [&](const std::complex<double>* last) {
        ++observations;
        for (int ib = 0; ib < bands; ++ib)
        {
            for (int ig = 0; ig < n; ++ig)
            {
                const std::complex<double> expected = exact_polynomial(eigenvalues[ig], orders - 1) * initial[ib * lda + ig];
                EXPECT_NEAR(std::abs(last[ib * lda + ig] - expected), 0.0, 1e-9 * std::max(1.0, std::abs(expected)));
            }
        }
    };
    ModuleBase::Chebyshev<double> che(orders);
    che.tracepolyA(apply, initial.data(), n, lda, bands, observe);
    EXPECT_EQ(observations, 1);
    EXPECT_EQ(applications, orders - 1);
    for (int order = 0; order < orders; ++order)
    {
        double expected = 0.0;
        for (int ib = 0; ib < bands; ++ib)
        {
            for (int ig = 0; ig < n; ++ig)
            {
                expected += std::norm(initial[ib * lda + ig]) * exact_polynomial(eigenvalues[ig], order);
            }
        }
        EXPECT_NEAR(che.polytrace[order], expected, 1e-9 * std::max(1.0, std::abs(expected)));
    }
    applications = 0;
    std::vector<std::complex<double>> all(orders * lda * bands, 0.0);
    che.calpolyvec_complex(apply, initial.data(), all.data(), n, lda, bands);
    const auto* last = all.data() + (orders - 1) * lda * bands;
    observe(last);
    EXPECT_EQ(applications, orders - 1);
}
}

TEST(ChebyshevFinalVector, ConstantAndLinearOrders)
{
    check_final_vector(1, 1, 0.9);
    check_final_vector(2, 1, 0.9);
}

TEST(ChebyshevFinalVector, PaddedMultipleVectors)
{
    check_final_vector(1, 3, 0.9);
    check_final_vector(2, 3, 0.9);
    check_final_vector(32, 3, 0.9);
}

TEST(ChebyshevFinalVector, OutsideSpectrumGrowthWithoutExtraApplications)
{
    check_final_vector(64, 1, 1.02);
    check_final_vector(64, 3, 1.02);
}

// Analytic Chebyshev coefficients check reuse after changing the target function.
TEST(ChebyshevCoefficients, CachedNodesDoNotCacheFunctionValues)
{
    ModuleBase::Chebyshev<double> che(16);
    for (int degree = 0; degree < 8; ++degree)
    {
        std::function<double(double)> real_fun = [=](double x) { return std::cos(degree * std::acos(x)); };
        std::function<double(double)> imag_fun = [=](double x) { return 2.0 * std::cos((degree + 1) * std::acos(x)); };
        che.calcoef_real(real_fun);
        for (int i = 0; i < 16; ++i)
        {
            const double expected = i == degree ? 1.0 : 0.0;
            EXPECT_NEAR(che.coef_real[i], expected, 2e-14);
        }
        che.calcoef_pair(real_fun, imag_fun);
        std::vector<std::complex<double>> paired(che.coef_complex, che.coef_complex + 16);
        che.calcoef_complex([=](std::complex<double> x) {
            return std::complex<double>(real_fun(x.real()), imag_fun(x.real()));
        });
        for (int i = 0; i < 16; ++i)
        {
            const double real_expected = i == degree ? 1.0 : 0.0;
            const double imag_expected = i == degree + 1 ? 2.0 : 0.0;
            EXPECT_NEAR(paired[i].real(), real_expected, 2e-14);
            EXPECT_NEAR(paired[i].imag(), imag_expected, 2e-14);
            EXPECT_NEAR(std::abs(che.coef_complex[i] - paired[i]), 0.0, 2e-14);
        }
    }
}

#include "source_pw/module_dfpt/dfpt_stern.h"

#include "gtest/gtest.h"
#include <bitset>
#include <cmath>
#include <complex>
#include <cstdint>
#include <iostream>
#include <limits>
#include <vector>

namespace
{

using ModuleDFPT::DFPT_Stern;

constexpr double no_shift = 0.0;
constexpr double cg_tol = 1e-10;
constexpr double tight_tol = 1e-12;
constexpr double loose_tol = 1e-8;
constexpr int one_step = 1;
constexpr int two_steps = 2;
constexpr double exact_zero = 0.0;
const std::vector<std::vector<std::complex<double>>> no_occ;

double sample_psi(std::uint32_t &seed)
{
    constexpr std::uint32_t multiplier = 1664525u;
    constexpr std::uint32_t increment = 1013904223u;
    constexpr int low_bits = 8;
    constexpr double sample_levels = 16777216.0;
    seed = seed * multiplier + increment;
    return (seed >> low_bits) / sample_levels * 2.0 - 1.0;
}

std::vector<std::complex<double>> random_state(int n, std::uint32_t &seed)
{
    std::vector<std::complex<double>> psi(n);
    for (std::complex<double> &psi_i : psi)
    {
        const double psi_im = sample_psi(seed);
        const double psi_re = sample_psi(seed);
        psi_i = std::complex<double>(psi_re, psi_im);
    }
    return psi;
}

std::vector<std::vector<std::complex<double>>> unit_basis(int count, int n)
{
    const std::vector<std::complex<double>> zero(n);
    std::vector<std::vector<std::complex<double>>> basis(count, zero);
    for (int i = 0; i < count; ++i)
    {
        basis[i][i] = 1.0;
    }
    return basis;
}

std::vector<double> levels(int n, double lowest, double spacing)
{
    std::vector<double> eigenvalues(n);
    for (int i = 0; i < n; ++i)
    {
        eigenvalues[i] = lowest + spacing * i;
    }
    return eigenvalues;
}

std::complex<double> overlap(const std::vector<std::complex<double>> &bra, const std::vector<std::complex<double>> &ket)
{
    std::complex<double> bra_ket = 0.0;
    for (size_t i = 0; i < bra.size(); ++i)
    {
        bra_ket += std::conj(bra[i]) * ket[i];
    }
    return bra_ket;
}

double norm2(const std::vector<std::complex<double>> &psi) { return overlap(psi, psi).real(); }

double relative_error(const std::vector<std::complex<double>> &psi, const std::vector<std::complex<double>> &ref_psi)
{
    double err2 = 0.0;
    for (size_t i = 0; i < psi.size(); ++i)
    {
        const std::complex<double> delta = psi[i] - ref_psi[i];
        err2 += std::norm(delta);
    }
    const double rel_err2 = err2 / norm2(ref_psi);
    return std::sqrt(rel_err2);
}

class DenseOperator : public DFPT_Stern::LinearOperator
{
  public:
    DenseOperator(const std::vector<double> &diag, double eps) : eps_(no_shift)
    {
        const int n = static_cast<int>(diag.size());
        h_ = unit_basis(n, n);
        for (int i = 0; i < n; ++i)
        {
            h_[i][i] = diag[i] - eps;
        }
    }

    // A diag(weights) A^dagger - eps I, each column of A stored as one state.
    DenseOperator(
        const std::vector<std::vector<std::complex<double>>> &basis, const std::vector<double> &weights, double eps)
        : eps_(eps)
    {
        const int n = static_cast<int>(weights.size());
        const std::vector<std::complex<double>> zero(n);
        h_.assign(n, zero);
        for (int j = 0; j < n; ++j)
        {
            for (int i = 0; i < n; ++i)
            {
                for (int k = 0; k < n; ++k)
                {
                    h_[i][k] += weights[j] * basis[j][i] * std::conj(basis[j][k]);
                }
            }
        }
    }
    int dimension() const override { return static_cast<int>(h_.size()); }
    void apply(const std::complex<double> *x, std::complex<double> *y) const override
    {
        const int n = static_cast<int>(h_.size());
        for (int i = 0; i < n; ++i)
        {
            std::complex<double> hx_i = 0.0;
            for (int k = 0; k < n; ++k)
            {
                hx_i += h_[i][k] * x[k];
            }
            y[i] = hx_i - eps_ * x[i];
        }
    }

  private:
    std::vector<std::vector<std::complex<double>>> h_;
    double eps_;
};

void expect_solution(
    const DFPT_Stern::LinearOperator &aop,
    const std::vector<std::vector<std::complex<double>>> &occ,
    const std::vector<std::complex<double>> &rhs,
    int max_iter,
    double conv_thr,
    const std::vector<std::complex<double>> &ref_dpsi,
    double dpsi_tol)
{
    const DFPT_Stern solver;
    std::vector<std::complex<double>> dpsi;
    double residual = 1.0;
    const int used = solver.solve(aop, occ, rhs, max_iter, conv_thr, dpsi, residual);
    if (dpsi_tol == exact_zero)
    {
        EXPECT_EQ(used, 0);
        EXPECT_EQ(residual, 0.0);
        EXPECT_EQ(dpsi, ref_dpsi);
        return;
    }
    EXPECT_GT(used, 0);
    EXPECT_LT(residual, cg_tol);
    ASSERT_EQ(dpsi.size(), ref_dpsi.size());
    EXPECT_LT(relative_error(dpsi, ref_dpsi), dpsi_tol);
}

TEST(DFPTSternTest, SolvesDiagonalSystemExactlyOnTheComplement)
{
    const int n = 40;
    const int nocc = 5;
    const std::vector<double> diag = levels(n, 1.0, 0.37);
    const double eps = 2.0; // Below every complement eigenvalue.
    const DenseOperator aop(diag, eps);
    const std::vector<std::vector<std::complex<double>>> occ = unit_basis(nocc, n);
    std::uint32_t rhs_seed = 20260814u;
    const std::vector<std::complex<double>> rhs = random_state(n, rhs_seed);
    std::vector<std::complex<double>> ref_dpsi(n);
    for (int i = nocc; i < n; ++i)
    {
        ref_dpsi[i] = rhs[i] / (diag[i] - eps);
    }
    expect_solution(aop, occ, rhs, 200, cg_tol, ref_dpsi, 1e-8);
}

TEST(DFPTSternTest, SolvesDenseHermitianSystemAgainstSpectralReference)
{
    const int n = 24;
    const int nocc = 4;
    // Start with phased coordinate vectors and rotate adjacent columns.
    std::vector<std::vector<std::complex<double>>> u = unit_basis(n, n);
    for (int j = 0; j < n; ++j)
    {
        const double angle = 0.31 * j + 0.11;
        u[j][j] = std::polar(1.0, angle);
    }
    for (int j = 0; j + 1 < n; ++j)
    {
        // Mix adjacent eigenvectors with a real Givens rotation.
        const double theta = 0.23 + 0.05 * j;
        const double c = std::cos(theta);
        const double s = std::sin(theta);
        for (int i = 0; i < n; ++i)
        {
            const std::complex<double> left = u[j][i];
            const std::complex<double> right = u[j + 1][i];
            u[j][i] = c * left - s * right;
            u[j + 1][i] = s * left + c * right;
        }
    }
    const std::vector<double> lambda = levels(n, 1.5, 0.4);
    const double eps = 1.7; // Only the occupied subspace contains a negative shifted eigenvalue.
    const DenseOperator aop(u, lambda, eps);

    std::vector<std::vector<std::complex<double>>> occ = u;
    occ.resize(nocc);
    std::uint32_t rhs_seed = 3638202078u;
    const std::vector<std::complex<double>> rhs = random_state(n, rhs_seed);
    // spectral reference: x = sum_{j >= nocc} u_j (u_j^dag b) / (lambda_j - eps)
    std::vector<std::complex<double>> ref_dpsi(n);
    for (int j = nocc; j < n; ++j)
    {
        const std::complex<double> projection = overlap(u[j], rhs);
        for (int i = 0; i < n; ++i)
        {
            ref_dpsi[i] += u[j][i] * projection / (lambda[j] - eps);
        }
    }
    expect_solution(aop, occ, rhs, 500, 1e-11, ref_dpsi, 1e-7);
}

TEST(DFPTSternTest, SolutionStaysOrthogonalToOccupiedStates)
{
    const int n = 32;
    const int nocc = 6;
    std::uint32_t state_seed = 4210415182u;
    std::vector<std::vector<std::complex<double>>> occ;
    for (int m = 0; m < nocc; ++m)
    {
        std::vector<std::complex<double>> psi = random_state(n, state_seed);
        for (const std::vector<std::complex<double>> &occupied : occ)
        {
            const std::complex<double> projection = overlap(occupied, psi);
            for (int i = 0; i < n; ++i)
            {
                psi[i] -= projection * occupied[i];
            }
        }
        const double psi_norm2 = norm2(psi);
        const double psi_norm = std::sqrt(psi_norm2);
        for (std::complex<double> &psi_i : psi)
        {
            psi_i /= psi_norm;
        }
        occ.push_back(psi);
    }
    // random Hermitian positive definite operator H = A A^dag / n + I
    std::vector<std::vector<std::complex<double>>> factors(n);
    for (int i = 0; i < n; ++i)
    {
        const std::vector<std::complex<double>> row = random_state(n, state_seed);
        for (int j = 0; j < n; ++j)
        {
            factors[j].push_back(row[j]);
        }
    }
    const double scale = 1.0 / n;
    const std::vector<double> weights(n, scale);
    const double shift = -1.0;
    const DenseOperator aop(factors, weights, shift);

    const std::vector<std::complex<double>> rhs = random_state(n, state_seed);
    const DFPT_Stern solver;
    std::vector<std::complex<double>> dpsi;
    double residual = 1.0;
    const int used = solver.solve(aop, occ, rhs, 500, cg_tol, dpsi, residual);
    EXPECT_GT(used, 0);
    EXPECT_LT(residual, 1.0e-9);
    ASSERT_EQ(dpsi.size(), rhs.size());
    for (const std::vector<std::complex<double>> &occupied : occ)
    {
        const std::complex<double> projection = overlap(occupied, dpsi);
        EXPECT_LT(std::abs(projection), 1.0e-9);
    }
}

TEST(DFPTSternTest, DegenerateRightHandSideInOccupiedSubspace)
{
    // b fully inside the occ subspace: dpsi must be exactly zero
    const int n = 16;
    std::vector<std::complex<double>> rhs{0.1, 0.4, 0.7};
    const int nocc = static_cast<int>(rhs.size());
    const std::vector<std::vector<std::complex<double>>> occ = unit_basis(nocc, n);
    const std::vector<double> diag = levels(n, 1.0, 1.0);
    const double shift = 2.5;
    const DenseOperator aop(diag, shift);
    rhs.resize(n);
    const std::vector<std::complex<double>> zero(n);
    expect_solution(aop, occ, rhs, 100, cg_tol, zero, exact_zero);
}

TEST(DFPTSternTest, CertifiesReturnedResidualOnAnIllConditionedSystem)
{
    // Hadamard eigenvectors and powers of two give an exact SPD matrix.
    // The recurrence can cross the threshold before the true residual.
    constexpr int n_bits = 4;
    constexpr int n = 1 << n_bits;
    const double hadamard_amp = 1.0 / std::sqrt(n);
    constexpr double phase_step = 19.0;
    const std::vector<std::complex<double>> zero(n);
    std::vector<std::vector<std::complex<double>>> basis(n, zero);
    std::vector<double> eigenvalues(n);
    std::vector<std::complex<double>> rhs(n);
    for (int i = 0; i < n; ++i)
    {
        eigenvalues[i] = std::ldexp(1.0, i);
        const double real_angle = (i + 1) * phase_step;
        const double imag_angle = (i + 2) * phase_step;
        const double rhs_re = std::sin(real_angle);
        const double rhs_im = std::cos(imag_angle);
        rhs[i] = std::complex<double>(rhs_re, rhs_im);
        for (int j = 0; j < n; ++j)
        {
            const unsigned mask = i & j;
            const std::bitset<n_bits> common_bits(mask);
            basis[i][j] = common_bits.count() % 2 == 0 ? hadamard_amp : -hadamard_amp;
        }
    }

    const DenseOperator aop(basis, eigenvalues, no_shift);
    const DFPT_Stern solver;
    const int max_iter = 100;
    std::vector<std::complex<double>> dpsi;
    const DFPT_Stern::Result cg = solver.solve_report(aop, no_occ, rhs, max_iter, tight_tol, dpsi);
    ASSERT_TRUE(DFPT_Stern::is_converged(cg));
    EXPECT_LE(cg.iterations, max_iter);
    ASSERT_EQ(dpsi.size(), rhs.size());
    std::vector<std::complex<double>> adpsi(n);
    const std::complex<double> *dpsi_ptr = dpsi.data();
    std::complex<double> *adpsi_ptr = adpsi.data();
    aop.apply(dpsi_ptr, adpsi_ptr);
    const double ref_rel_res = relative_error(adpsi, rhs);
    EXPECT_LT(ref_rel_res, tight_tol);
    EXPECT_NEAR(cg.residual, ref_rel_res, 1e-15);
}

class DFPTSternStatus : public ::testing::Test
{
  protected:
    const DFPT_Stern solver;
    const std::vector<std::complex<double>> rhs{1.0, 1.0};
    const DenseOperator diag14{{1.0, 4.0}, no_shift};
    const DenseOperator diag12{{1.0, 2.0}, no_shift};
    std::vector<std::complex<double>> dpsi;
};

TEST_F(DFPTSternStatus, ZeroRightHandSideReturnsImmediately)
{
    const std::vector<std::complex<double>> zero{0.0, 0.0};
    expect_solution(diag12, no_occ, zero, one_step, loose_tol, zero, exact_zero);
}

TEST_F(DFPTSternStatus, SuccessOnFinalAllowedIteration)
{
    const DenseOperator diag22({2.0, 2.0}, no_shift);
    const std::vector<std::complex<double>> drive{1.0, 2.0};
    const DFPT_Stern::Result cg = solver.solve_report(diag22, no_occ, drive, one_step, tight_tol, dpsi);
    EXPECT_EQ(cg.status, DFPT_Stern::Status::Converged);
    EXPECT_EQ(cg.iterations, one_step);
    EXPECT_DOUBLE_EQ(cg.residual, 0.0);
    const std::vector<std::complex<double>> exact_dpsi{0.5, 1.0};
    EXPECT_EQ(dpsi, exact_dpsi);
}

TEST_F(DFPTSternStatus, IterationLimitReportsTrueResidual)
{
    const DFPT_Stern::Result cg = solver.solve_report(diag14, no_occ, rhs, one_step, tight_tol, dpsi);
    EXPECT_EQ(cg.status, DFPT_Stern::Status::IterationLimit);
    EXPECT_EQ(cg.iterations, one_step);
    EXPECT_TRUE(cg.residual_available);
    EXPECT_NEAR(cg.residual, 0.6, 1e-14);
    // For diag(1, 4) and b = (1, 1), the first CG step gives x = (2/5, 2/5).
    const std::vector<std::complex<double>> exact_dpsi{0.4, 0.4};
    EXPECT_EQ(dpsi, exact_dpsi);
}

TEST_F(DFPTSternStatus, RejectsOverflowBeforeTheNextStep)
{
    // The first step has finite residual but 30 * alpha exceeds the range of double.
    const DenseOperator tiny_diag({1e-307, 2e-307}, no_shift);
    const std::vector<std::complex<double>> drive{30.0, 10.0};
    const DFPT_Stern::Result cg = solver.solve_report(tiny_diag, no_occ, drive, two_steps, tight_tol, dpsi);
    EXPECT_EQ(cg.status, DFPT_Stern::Status::NonFinite);
    EXPECT_EQ(cg.iterations, one_step);
}

TEST_F(DFPTSternStatus, HomogeneousProjectionIsLegitimateZeroStepSuccess)
{
    const std::vector<std::vector<std::complex<double>>> occupied{{1.0, 0.0}};
    const std::vector<std::complex<double>> occ_rhs{2.0, 0.0};
    const DFPT_Stern::Result cg = solver.solve_report(diag14, occupied, occ_rhs, one_step, tight_tol, dpsi);
    EXPECT_EQ(cg.status, DFPT_Stern::Status::Converged);
    EXPECT_EQ(cg.iterations, 0);
    EXPECT_TRUE(cg.residual_available);
    EXPECT_DOUBLE_EQ(cg.residual, 0.0);
}

TEST_F(DFPTSternStatus, RejectsDimensionsAndEffectiveParametersBeforeAllocation)
{
    struct InvalidDimension : DFPT_Stern::LinearOperator
    {
        explicit InvalidDimension(int n) : dim(n) {}
        int dimension() const override { return dim; }
        void apply(const std::complex<double> *, std::complex<double> *) const override { FAIL() << "Invalid apply"; }
        const int dim;
    };
    for (const int dimension : {-1, 0, 3})
    {
        dpsi = rhs;
        const InvalidDimension op(dimension);
        const DFPT_Stern::Result cg = solver.solve_report(op, no_occ, rhs, one_step, loose_tol, dpsi);
        EXPECT_EQ(cg.status, DFPT_Stern::Status::InvalidInput);
        EXPECT_FALSE(cg.residual_available);
        EXPECT_EQ(dpsi, std::vector<std::complex<double>>{});
    }
    constexpr int no_steps = 0;
    const DFPT_Stern::Result no_budget = solver.solve_report(diag12, no_occ, rhs, no_steps, loose_tol, dpsi);
    EXPECT_EQ(no_budget.status, DFPT_Stern::Status::InvalidInput);
    for (const double threshold : {0.0, -1.0, std::numeric_limits<double>::infinity()})
    {
        const DFPT_Stern::Result cg = solver.solve_report(diag12, no_occ, rhs, two_steps, threshold, dpsi);
        EXPECT_EQ(cg.status, DFPT_Stern::Status::InvalidInput);
    }
    const std::vector<std::vector<std::complex<double>>> short_occ{{1.0}};
    const DFPT_Stern::Result bad_basis = solver.solve_report(diag12, short_occ, rhs, two_steps, loose_tol, dpsi);
    EXPECT_EQ(bad_basis.status, DFPT_Stern::Status::InvalidInput);
}

TEST_F(DFPTSternStatus, DistinguishesBreakdownAndNonFinite)
{
    const DenseOperator negative({-1.0, -1.0}, no_shift);
    const DFPT_Stern::Result broken = solver.solve_report(negative, no_occ, rhs, two_steps, loose_tol, dpsi);
    EXPECT_EQ(broken.status, DFPT_Stern::Status::Breakdown);
    EXPECT_DOUBLE_EQ(broken.residual, 1.0);
    const double nan = std::numeric_limits<double>::quiet_NaN();
    const DenseOperator nan_diag({nan, 1.0}, no_shift);
    const DFPT_Stern::Result bad_op = solver.solve_report(nan_diag, no_occ, rhs, two_steps, loose_tol, dpsi);
    EXPECT_EQ(bad_op.status, DFPT_Stern::Status::NonFinite);
    const std::vector<std::complex<double>> nan_rhs{nan, 1.0};
    const DFPT_Stern::Result bad_rhs = solver.solve_report(diag12, no_occ, nan_rhs, two_steps, loose_tol, dpsi);
    EXPECT_EQ(bad_rhs.status, DFPT_Stern::Status::NonFinite);
}

TEST_F(DFPTSternStatus, AdapterCannotLoseFailureStatus)
{
    ::testing::FLAGS_gtest_death_test_style = "threadsafe";
    constexpr int exit_code = 1;
    const ::testing::ExitedWithCode failed(exit_code);
    EXPECT_EXIT(
        {
            std::streambuf *diagnostic = std::cerr.rdbuf();
            std::cout.rdbuf(diagnostic);
            double residual = 0.0;
            solver.solve(diag14, no_occ, rhs, one_step, tight_tol, dpsi, residual);
        },
        failed, "reason=IterationLimit");
}

TEST_F(DFPTSternStatus, SquaredNormUnderflowIsNotHomogeneousSuccess)
{
    const std::vector<std::complex<double>> tiny_rhs{1e-200, 0.0};
    const DFPT_Stern::Result projected = solver.solve_report(diag12, no_occ, tiny_rhs, one_step, loose_tol, dpsi);
    EXPECT_EQ(projected.status, DFPT_Stern::Status::Breakdown);
    EXPECT_DOUBLE_EQ(projected.residual, 1.0);
    // x=b after step one. The squared residual (scale*delta)^2 rounds to zero or one subnormal ulp.
    const double delta = std::ldexp(1.0, -32);
    const double tiny = std::ldexp(1.0, -508);
    const double subnorm_scale = std::ldexp(1.2, -505);
    const double tolerance = 2.1e-10;
    for (const double scale : {tiny, subnorm_scale})
    {
        const double tail = scale * delta;
        const std::vector<std::complex<double>> drive{scale, {0.0, tail}};
        const DFPT_Stern::Result cg = solver.solve_report(diag12, no_occ, drive, one_step, tolerance, dpsi);
        EXPECT_EQ(cg.status, DFPT_Stern::Status::IterationLimit);
        EXPECT_TRUE(cg.residual_available);
        EXPECT_DOUBLE_EQ(cg.residual, delta);
        EXPECT_EQ(dpsi, drive);
    }
    const double tail = tiny * delta;
    const std::vector<std::complex<double>> drive{tiny, tail};
    const DFPT_Stern::Result stalled = solver.solve_report(diag12, no_occ, drive, two_steps, tight_tol, dpsi);
    EXPECT_EQ(stalled.status, DFPT_Stern::Status::Breakdown);
    EXPECT_DOUBLE_EQ(stalled.residual, delta);
}
} // namespace

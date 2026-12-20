#include "source_pw/module_dfpt/dfpt_stern.h"

#include "gtest/gtest.h"
#include <bitset>
#include <cmath>
#include <complex>
#include <cstdlib>
#include <iostream>
#include <limits>
#include <vector>

namespace
{

using Complex = std::complex<double>;
using State = std::vector<Complex>;
using States = std::vector<State>;
using Stern = ModuleDFPT::DFPT_Stern;
using Status = Stern::Status;
using Report = Stern::Result;

constexpr double no_shift = 0.0;
constexpr double cg_tol = 1e-10;
constexpr double tight_tol = 1e-12;
constexpr double loose_tol = 1e-8;
constexpr int one_step = 1;
constexpr int two_steps = 2;
constexpr double exact_zero = 0.0;
const States no_occ;

unsigned g_seed = 20260814u;
double test_rand()
{
    g_seed = g_seed * 1664525u + 1013904223u;
    return ((g_seed >> 8) & 0xffffff) / 16777216.0 * 2.0 - 1.0;
}

State random_state(int n)
{
    State psi(n);
    for (Complex &psi_i : psi)
    {
        const double psi_im = test_rand();
        const double psi_re = test_rand();
        psi_i = Complex(psi_re, psi_im);
    }
    return psi;
}

States unit_basis(int count, int n)
{
    const State zero(n);
    States basis(count, zero);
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

Complex overlap(const State &bra, const State &ket)
{
    Complex bra_ket = 0.0;
    for (size_t i = 0; i < bra.size(); ++i)
    {
        bra_ket += std::conj(bra[i]) * ket[i];
    }
    return bra_ket;
}

double norm2(const State &psi) { return overlap(psi, psi).real(); }

// diagonal shifted operator: y_i = (d_i - eps) x_i
class DiagonalOperator : public Stern::LinearOperator
{
  public:
    DiagonalOperator(const std::vector<double> &diag, double eps) : diag_(diag), eps_(eps) {}
    int dimension() const override { return static_cast<int>(diag_.size()); }
    void apply(const Complex *x, Complex *y) const override
    {
        for (size_t i = 0; i < diag_.size(); ++i)
        {
            y[i] = (diag_[i] - eps_) * x[i];
        }
    }

  private:
    std::vector<double> diag_;
    double eps_;
};

// A diag(weights) A^dagger - eps I, with each column of A stored as one state.
class DenseOperator : public Stern::LinearOperator
{
  public:
    DenseOperator(const States &basis, const std::vector<double> &weights, double eps) : eps_(eps)
    {
        const int n = static_cast<int>(weights.size());
        const State zero(n);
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
    void apply(const Complex *x, Complex *y) const override
    {
        const int n = static_cast<int>(h_.size());
        for (int i = 0; i < n; ++i)
        {
            Complex hx_i = 0.0;
            for (int k = 0; k < n; ++k)
            {
                hx_i += h_[i][k] * x[k];
            }
            y[i] = hx_i - eps_ * x[i];
        }
    }

  private:
    States h_;
    double eps_;
};

void expect_solution(
    const Stern::LinearOperator &aop,
    const States &occ,
    const State &rhs,
    int max_iter,
    double conv_thr,
    const State &ref_dpsi,
    double dpsi_tol)
{
    const Stern solver;
    State dpsi;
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
    const bool same_size = dpsi.size() == ref_dpsi.size();
    ASSERT_TRUE(same_size);
    double err2 = 0.0;
    for (size_t i = 0; i < dpsi.size(); ++i)
    {
        const Complex delta = dpsi[i] - ref_dpsi[i];
        err2 += std::norm(delta);
    }
    const double rel_err2 = err2 / norm2(ref_dpsi);
    const double rel_dpsi_err = std::sqrt(rel_err2);
    EXPECT_LT(rel_dpsi_err, dpsi_tol);
}

TEST(DFPTSternTest, SolvesDiagonalSystemExactlyOnTheComplement)
{
    const int n = 40;
    const int nocc = 5;
    const std::vector<double> diag = levels(n, 1.0, 0.37);
    const double eps = 2.0; // Below every complement eigenvalue.
    const DiagonalOperator aop(diag, eps);
    const States occ = unit_basis(nocc, n);
    const State rhs = random_state(n);
    State ref_dpsi(n);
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
    States u = unit_basis(n, n);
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
            const Complex left = u[j][i];
            const Complex right = u[j + 1][i];
            u[j][i] = c * left - s * right;
            u[j + 1][i] = s * left + c * right;
        }
    }
    const std::vector<double> lambda = levels(n, 1.5, 0.4);
    const double eps = 1.7; // Only the occupied subspace contains a negative shifted eigenvalue.
    const DenseOperator aop(u, lambda, eps);

    const States::const_iterator first_occ = u.begin();
    const States::const_iterator first_empty = first_occ + nocc;
    const States occ(first_occ, first_empty);
    const State rhs = random_state(n);
    // spectral reference: x = sum_{j >= nocc} u_j (u_j^dag b) / (lambda_j - eps)
    State ref_dpsi(n);
    for (int j = nocc; j < n; ++j)
    {
        const Complex projection = overlap(u[j], rhs);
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
    States occ;
    for (int m = 0; m < nocc; ++m)
    {
        State psi = random_state(n);
        for (const State &occupied : occ)
        {
            const Complex projection = overlap(occupied, psi);
            for (int i = 0; i < n; ++i)
            {
                psi[i] -= projection * occupied[i];
            }
        }
        const double psi_norm2 = norm2(psi);
        const double psi_norm = std::sqrt(psi_norm2);
        for (Complex &psi_i : psi)
        {
            psi_i /= psi_norm;
        }
        occ.push_back(psi);
    }
    // random Hermitian positive definite operator H = A A^dag / n + I
    const State zero(n);
    States factors(n, zero);
    for (int i = 0; i < n; ++i)
    {
        const State row = random_state(n);
        for (int j = 0; j < n; ++j)
        {
            factors[j][i] = row[j];
        }
    }
    const double scale = 1.0 / n;
    const std::vector<double> weights(n, scale);
    const double shift = -1.0;
    const DenseOperator aop(factors, weights, shift);

    const State rhs = random_state(n);
    const Stern solver;
    State dpsi;
    double residual = 1.0;
    const int used = solver.solve(aop, occ, rhs, 500, cg_tol, dpsi, residual);
    EXPECT_GT(used, 0);
    EXPECT_LT(residual, 1.0e-9);
    const bool same_size = dpsi.size() == rhs.size();
    ASSERT_TRUE(same_size);
    for (const State &occupied : occ)
    {
        const Complex projection = overlap(occupied, dpsi);
        const double amplitude = std::abs(projection);
        EXPECT_LT(amplitude, 1.0e-9);
    }
}

TEST(DFPTSternTest, DegenerateRightHandSideInOccupiedSubspace)
{
    // b fully inside the occ subspace: dpsi must be exactly zero
    const int n = 16;
    const int nocc = 3;
    const States occ = unit_basis(nocc, n);
    const std::vector<double> diag = levels(n, 1.0, 1.0);
    const DiagonalOperator aop(diag, 2.5);
    State rhs(n);
    for (int m = 0; m < nocc; ++m)
    {
        rhs[m] = 0.3 * m + 0.1;
    }
    const State zero(n);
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
    const State zero(n);
    States basis(n, zero);
    std::vector<double> eigenvalues(n);
    State rhs(n);
    for (int i = 0; i < n; ++i)
    {
        eigenvalues[i] = std::ldexp(1.0, i);
        const double real_angle = (i + 1) * phase_step;
        const double imag_angle = (i + 2) * phase_step;
        const double rhs_re = std::sin(real_angle);
        const double rhs_im = std::cos(imag_angle);
        rhs[i] = Complex(rhs_re, rhs_im);
        for (int j = 0; j < n; ++j)
        {
            const unsigned mask = i & j;
            const std::bitset<n_bits> common_bits(mask);
            basis[i][j] = common_bits.count() % 2 == 0 ? hadamard_amp : -hadamard_amp;
        }
    }

    const DenseOperator aop(basis, eigenvalues, no_shift);
    const Stern solver;
    const int max_iter = 100;
    State dpsi;
    const Report cg = solver.solve_report(aop, no_occ, rhs, max_iter, tight_tol, dpsi);
    const bool converged = Stern::is_converged(cg);
    ASSERT_TRUE(converged);
    EXPECT_LE(cg.iterations, max_iter);
    const bool same_size = dpsi.size() == rhs.size();
    ASSERT_TRUE(same_size);
    State ax_minus_b(n);
    const Complex *dpsi_ptr = dpsi.data();
    Complex *adpsi_ptr = ax_minus_b.data();
    aop.apply(dpsi_ptr, adpsi_ptr);
    for (int i = 0; i < n; ++i)
    {
        ax_minus_b[i] -= rhs[i];
    }
    const double rel_res2 = norm2(ax_minus_b) / norm2(rhs);
    const double ref_rel_res = std::sqrt(rel_res2);
    EXPECT_LT(ref_rel_res, tight_tol);
    EXPECT_NEAR(cg.residual, ref_rel_res, 1e-15);
}

TEST(DFPTSternTest, ZeroRightHandSideReturnsImmediately)
{
    const int n = 8;
    const std::vector<double> diagonal(n, 1.0);
    const DiagonalOperator aop(diagonal, 0.5);
    const State zero(n);
    expect_solution(aop, no_occ, zero, 50, loose_tol, zero, exact_zero);
}

class DFPTSternStatus : public ::testing::Test
{
  protected:
    const Stern solver;
    const State rhs{1.0, 1.0};
    const DiagonalOperator diag14{{1.0, 4.0}, no_shift};
    const DiagonalOperator diag12{{1.0, 2.0}, no_shift};
    State dpsi;
};

TEST_F(DFPTSternStatus, SuccessOnFinalAllowedIteration)
{
    const DiagonalOperator diag22({2.0, 2.0}, no_shift);
    const State drive{1.0, 2.0};
    const Report cg = solver.solve_report(diag22, no_occ, drive, one_step, tight_tol, dpsi);
    EXPECT_EQ(cg.status, Status::Converged);
    EXPECT_EQ(cg.iterations, one_step);
    EXPECT_DOUBLE_EQ(cg.residual, 0.0);
    const size_t n = dpsi.size();
    ASSERT_EQ(n, 2u);
    const double dpsi0 = dpsi[0].real();
    const double dpsi1 = dpsi[1].real();
    EXPECT_DOUBLE_EQ(dpsi0, 0.5);
    EXPECT_DOUBLE_EQ(dpsi1, 1.0);
}

TEST_F(DFPTSternStatus, IterationLimitReportsTrueResidual)
{
    const Report cg = solver.solve_report(diag14, no_occ, rhs, one_step, tight_tol, dpsi);
    EXPECT_EQ(cg.status, Status::IterationLimit);
    EXPECT_EQ(cg.iterations, one_step);
    EXPECT_TRUE(cg.residual_available);
    EXPECT_NEAR(cg.residual, 0.6, 1e-14);
    // For diag(1, 4) and b = (1, 1), the first CG step gives x = (2/5, 2/5).
    const size_t n = dpsi.size();
    ASSERT_EQ(n, 2u);
    for (const Complex &dpsi_i : dpsi)
    {
        const Complex delta = dpsi_i - 0.4;
        const double abs_err = std::abs(delta);
        EXPECT_LT(abs_err, 1e-15);
    }
}

TEST_F(DFPTSternStatus, HomogeneousProjectionIsLegitimateZeroStepSuccess)
{
    const States occupied{{1.0, 0.0}};
    const State occ_rhs{2.0, 0.0};
    const Report cg = solver.solve_report(diag14, occupied, occ_rhs, one_step, tight_tol, dpsi);
    EXPECT_EQ(cg.status, Status::Converged);
    EXPECT_EQ(cg.iterations, 0);
    EXPECT_TRUE(cg.residual_available);
    EXPECT_DOUBLE_EQ(cg.residual, 0.0);
}

TEST_F(DFPTSternStatus, RejectsDimensionsAndEffectiveParametersBeforeAllocation)
{
    struct InvalidDimension : Stern::LinearOperator
    {
        explicit InvalidDimension(int n) : dim(n) {}
        int dimension() const override { return dim; }
        void apply(const Complex *, Complex *) const override { ADD_FAILURE() << "Invalid operator was applied"; }
        const int dim;
    };
    for (const int dimension : {-1, 0, 3})
    {
        dpsi = rhs;
        const InvalidDimension op(dimension);
        const Report cg = solver.solve_report(op, no_occ, rhs, one_step, loose_tol, dpsi);
        EXPECT_EQ(cg.status, Status::InvalidInput);
        EXPECT_FALSE(cg.residual_available);
        EXPECT_EQ(dpsi, State{});
    }
    constexpr int no_steps = 0;
    const Report no_budget = solver.solve_report(diag12, no_occ, rhs, no_steps, loose_tol, dpsi);
    EXPECT_EQ(no_budget.status, Status::InvalidInput);
    for (const double threshold : {0.0, -1.0, std::numeric_limits<double>::infinity()})
    {
        const Report cg = solver.solve_report(diag12, no_occ, rhs, two_steps, threshold, dpsi);
        EXPECT_EQ(cg.status, Status::InvalidInput);
    }
    const States short_occ{{1.0}};
    const Report bad_basis = solver.solve_report(diag12, short_occ, rhs, two_steps, loose_tol, dpsi);
    EXPECT_EQ(bad_basis.status, Status::InvalidInput);
}

TEST_F(DFPTSternStatus, DistinguishesBreakdownAndNonFinite)
{
    const DiagonalOperator negative({-1.0, -1.0}, no_shift);
    const Report broken = solver.solve_report(negative, no_occ, rhs, two_steps, loose_tol, dpsi);
    EXPECT_EQ(broken.status, Status::Breakdown);
    EXPECT_DOUBLE_EQ(broken.residual, 1.0);
    const double nan = std::numeric_limits<double>::quiet_NaN();
    const DiagonalOperator nan_diag({nan, 1.0}, no_shift);
    const Report bad_op = solver.solve_report(nan_diag, no_occ, rhs, two_steps, loose_tol, dpsi);
    EXPECT_EQ(bad_op.status, Status::NonFinite);
    const State nan_rhs{nan, 1.0};
    const Report bad_rhs = solver.solve_report(diag12, no_occ, nan_rhs, two_steps, loose_tol, dpsi);
    EXPECT_EQ(bad_rhs.status, Status::NonFinite);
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
    const DiagonalOperator identity({1.0, 1.0}, no_shift);
    const State tiny_rhs{1e-200, 0.0};
    const Report cg = solver.solve_report(identity, no_occ, tiny_rhs, one_step, loose_tol, dpsi);
    EXPECT_EQ(cg.status, Status::Breakdown);
    EXPECT_DOUBLE_EQ(cg.residual, 1.0);
}
} // namespace

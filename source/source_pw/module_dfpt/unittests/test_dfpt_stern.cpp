#include "source_pw/module_dfpt/dfpt_stern.h"

#include "gtest/gtest.h"
#include <bitset>
#include <cmath>
#include <complex>
#include <iostream>
#include <limits>
#include <numeric>
#include <vector>

// Projected Sternheimer CG on diagonal and dense Hermitian systems.
// Check analytic solutions, orthogonality, stopping criteria and failures.
namespace
{

using State = std::vector<std::complex<double>>;
using States = std::vector<State>;
using Status = ModuleDFPT::DFPT_Stern::Status;

unsigned g_seed = 20260814u;
double test_rand()
{
    g_seed = g_seed * 1664525u + 1013904223u;
    return ((g_seed >> 8) & 0xffffff) / 16777216.0 * 2.0 - 1.0;
}

State random_state(int n)
{
    State values(n);
    for (std::complex<double> &value : values)
    {
        const double imag = test_rand();
        const double real = test_rand();
        value = std::complex<double>(real, imag);
    }
    return values;
}

States coordinate_basis(int count, int n)
{
    const State zero(n);
    States basis(count, zero);
    for (int i = 0; i < count; ++i)
    {
        basis[i][i] = 1.0;
    }
    return basis;
}

std::complex<double> overlap(const State &a, const State &b)
{
    std::complex<double> sum(0.0, 0.0);
    for (size_t i = 0; i < a.size(); ++i)
    {
        sum += std::conj(a[i]) * b[i];
    }
    return sum;
}

double norm2(const State &a) { return overlap(a, a).real(); }

// diagonal shifted operator: y_i = (d_i - eps) x_i
class DiagonalOperator : public ModuleDFPT::DFPT_Stern::LinearOperator
{
  public:
    DiagonalOperator(const std::vector<double> &d, double eps) : d_(d), eps_(eps) {}
    int dimension() const override { return static_cast<int>(d_.size()); }
    void apply(const std::complex<double> *x, std::complex<double> *y) const override
    {
        for (size_t i = 0; i < d_.size(); ++i)
        {
            y[i] = (d_[i] - eps_) * x[i];
        }
    }

  private:
    std::vector<double> d_;
    double eps_;
};

// A diag(weights) A^dagger - eps I, including Gram matrices for nonunitary A.
class DenseOperator : public ModuleDFPT::DFPT_Stern::LinearOperator
{
  public:
    DenseOperator(const States &a, const std::vector<double> &weights, double eps) : eps_(eps)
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
                    h_[i][k] += weights[j] * a[i][j] * std::conj(a[k][j]);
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
            std::complex<double> s(0.0, 0.0);
            for (int k = 0; k < n; ++k)
            {
                s += h_[i][k] * x[k];
            }
            y[i] = s - eps_ * x[i];
        }
    }

  private:
    States h_;
    double eps_;
};

void expect_solution(const State &solution, const State &reference, double tolerance)
{
    ASSERT_EQ(solution.size(), reference.size());
    double err2 = 0.0;
    for (size_t i = 0; i < solution.size(); ++i)
    {
        err2 += std::norm(solution[i] - reference[i]);
    }
    const double relative_error2 = err2 / norm2(reference);
    const double error = std::sqrt(relative_error2);
    EXPECT_LT(error, tolerance);
}

} // namespace

TEST(DFPTSternTest, SolvesDiagonalSystemExactlyOnTheComplement)
{
    const int n = 40;
    const int nocc = 5;
    std::vector<double> d(n);
    for (int i = 0; i < n; ++i)
    {
        d[i] = 1.0 + 0.37 * i;
    }
    const double eps = 2.0; // below every complement eigenvalue d_i - eps > 0
    DiagonalOperator aop(d, eps);

    const States occ = coordinate_basis(nocc, n);
    const State b = random_state(n);
    State ref(n);
    for (int i = nocc; i < n; ++i)
    {
        ref[i] = b[i] / (d[i] - eps);
    }

    ModuleDFPT::DFPT_Stern stern;
    State dpsi;
    double residual = 1.0;
    const int used = stern.solve(aop, occ, b, 200, 1.0e-10, dpsi, residual);
    EXPECT_GT(used, 0);
    EXPECT_LT(residual, 1.0e-10);
    expect_solution(dpsi, ref, 1.0e-8);
}

TEST(DFPTSternTest, SolvesDenseHermitianSystemAgainstSpectralReference)
{
    const int n = 24;
    const int nocc = 4;
    // unitary U = (Givens rotations) * diag(phases)
    States u = coordinate_basis(n, n);
    for (int j = 0; j < n; ++j)
    {
        const double angle = 0.31 * j + 0.11;
        u[j][j] = std::polar(1.0, angle);
    }
    for (int j = 0; j + 1 < n; ++j)
    {
        // rotate the (j, j+1) plane of every column
        const double theta = 0.23 + 0.05 * j;
        const double c = std::cos(theta);
        const double s = std::sin(theta);
        for (int i = 0; i < n; ++i)
        {
            const std::complex<double> a = u[i][j];
            const std::complex<double> b = u[i][j + 1];
            u[i][j] = c * a - s * b;
            u[i][j + 1] = s * a + c * b;
        }
    }
    std::vector<double> lambda(n);
    for (int j = 0; j < n; ++j)
    {
        lambda[j] = 1.5 + 0.4 * j;
    }
    const double eps = 1.7; // inside the occ spectrum: indefinite/null directions
    DenseOperator aop(u, lambda, eps);

    // occupied set = first nocc eigen-columns (machine-orthonormal)
    const State zero(n);
    States occ(nocc, zero);
    for (int m = 0; m < nocc; ++m)
    {
        for (int i = 0; i < n; ++i)
        {
            occ[m][i] = u[i][m];
        }
    }
    const State b = random_state(n);
    // spectral reference: x = sum_{j >= nocc} u_j (u_j^dag b) / (lambda_j - eps)
    State ref(n);
    for (int j = nocc; j < n; ++j)
    {
        std::complex<double> c(0.0, 0.0);
        for (int i = 0; i < n; ++i)
        {
            c += std::conj(u[i][j]) * b[i];
        }
        for (int i = 0; i < n; ++i)
        {
            ref[i] += u[i][j] * c / (lambda[j] - eps);
        }
    }

    ModuleDFPT::DFPT_Stern stern;
    State dpsi;
    double residual = 1.0;
    const int used = stern.solve(aop, occ, b, 500, 1.0e-11, dpsi, residual);
    EXPECT_GT(used, 0);
    EXPECT_LT(residual, 1.0e-10);
    expect_solution(dpsi, ref, 1.0e-7);
}

TEST(DFPTSternTest, SolutionStaysOrthogonalToOccupiedStates)
{
    const int n = 32;
    const int nocc = 6;
    States occ;
    for (int m = 0; m < nocc; ++m)
    {
        State v = random_state(n);
        // orthonormalize against the previous ones
        for (size_t k = 0; k < occ.size(); ++k)
        {
            const std::complex<double> c = overlap(occ[k], v);
            for (int i = 0; i < n; ++i)
            {
                v[i] -= c * occ[k][i];
            }
        }
        const double squared_norm = norm2(v);
        const double nrm = std::sqrt(squared_norm);
        for (int i = 0; i < n; ++i)
        {
            v[i] /= nrm;
        }
        occ.push_back(v);
    }
    // random Hermitian positive definite operator H = A A^dag / n + I
    States a(n);
    for (State &row : a)
    {
        row = random_state(n);
    }
    const double scale = 1.0 / n;
    const std::vector<double> weights(n, scale);
    const DenseOperator aop(a, weights, -1.0);

    const State b = random_state(n);
    ModuleDFPT::DFPT_Stern stern;
    State dpsi;
    double residual = 1.0;
    const int used = stern.solve(aop, occ, b, 500, 1.0e-10, dpsi, residual);
    EXPECT_GT(used, 0);
    EXPECT_LT(residual, 1.0e-9);
    ASSERT_EQ(dpsi.size(), static_cast<size_t>(n));
    for (int m = 0; m < nocc; ++m)
    {
        const std::complex<double> projection = overlap(occ[m], dpsi);
        const double amplitude = std::abs(projection);
        EXPECT_LT(amplitude, 1.0e-9);
    }
}

TEST(DFPTSternTest, DegenerateRightHandSideInOccupiedSubspace)
{
    // b fully inside the occ subspace: dpsi must be exactly zero
    const int n = 16;
    const int nocc = 3;
    const States occ = coordinate_basis(nocc, n);
    std::vector<double> d(n);
    std::iota(d.begin(), d.end(), 1.0);
    DiagonalOperator aop(d, 2.5);
    State b(n);
    for (int m = 0; m < nocc; ++m)
    {
        b[m] = 0.3 * m + 0.1;
    }
    ModuleDFPT::DFPT_Stern stern;
    State dpsi;
    double residual = 1.0;
    const int used = stern.solve(aop, occ, b, 100, 1.0e-10, dpsi, residual);
    EXPECT_EQ(used, 0);
    EXPECT_EQ(residual, 0.0);
    const State zero(n);
    EXPECT_EQ(dpsi, zero);
}

TEST(DFPTSternTest, CertifiesReturnedResidualOnAnIllConditionedSystem)
{
    // Hadamard eigenvectors and powers of two give an exact SPD matrix.
    // The recurrence can cross the threshold before the true residual.
    const int n = 16;
    const State zero(n);
    States basis(n, zero);
    std::vector<double> eigenvalues(n);
    std::vector<std::complex<double>> rhs(n);
    for (int i = 0; i < n; ++i)
    {
        eigenvalues[i] = std::ldexp(1.0, i);
        const double real_angle = (i + 1) * 19;
        const double imag_angle = (i + 2) * 19;
        const double real = std::sin(real_angle);
        const double imag = std::cos(imag_angle);
        rhs[i] = std::complex<double>(real, imag);
        for (int j = 0; j < n; ++j)
        {
            const unsigned mask = i & j;
            const std::bitset<4> common_bits(mask);
            basis[i][j] = common_bits.count() % 2 == 0 ? 0.25 : -0.25;
        }
    }

    const DenseOperator aop(basis, eigenvalues, 0.0);
    ModuleDFPT::DFPT_Stern solver;
    const double threshold = 1e-12;
    const int budget = 100;
    std::vector<std::complex<double>> solution;
    const ModuleDFPT::DFPT_Stern::Result result = solver.solve_report(aop, {}, rhs, budget, threshold, solution);
    ASSERT_TRUE(ModuleDFPT::DFPT_Stern::is_converged(result));
    EXPECT_LE(result.iterations, budget);
    ASSERT_EQ(solution.size(), rhs.size());
    std::vector<std::complex<double>> error(rhs.size());
    aop.apply(solution.data(), error.data());
    for (int i = 0; i < n; ++i)
    {
        error[i] -= rhs[i];
    }
    const double relative_error2 = norm2(error) / norm2(rhs);
    const double actual = std::sqrt(relative_error2);
    EXPECT_LT(actual, threshold);
    EXPECT_NEAR(result.residual, actual, 1e-15);
}

TEST(DFPTSternTest, ZeroRightHandSideReturnsImmediately)
{
    const std::vector<double> diagonal(8, 1.0);
    const DiagonalOperator aop(diagonal, 0.5);
    const State zero(8);
    ModuleDFPT::DFPT_Stern stern;
    State dpsi;
    double residual = 1.0;
    const int used = stern.solve(aop, {}, zero, 50, 1.0e-8, dpsi, residual);
    EXPECT_EQ(used, 0);
    EXPECT_EQ(residual, 0.0);
    EXPECT_EQ(dpsi, zero);
}

TEST(DFPTSternStatus, SuccessOnFinalAllowedIteration)
{
    const DiagonalOperator op({2.0, 2.0}, 0.0);
    ModuleDFPT::DFPT_Stern solver;
    std::vector<std::complex<double>> solution;
    const std::vector<std::complex<double>> rhs{1.0, 2.0};
    const ModuleDFPT::DFPT_Stern::Result r = solver.solve_report(op, {}, rhs, 1, 1e-12, solution);
    EXPECT_EQ(r.status, Status::Converged);
    EXPECT_EQ(r.iterations, 1);
    EXPECT_DOUBLE_EQ(r.residual, 0.0);
    ASSERT_EQ(solution.size(), 2u);
    EXPECT_DOUBLE_EQ(solution[0].real(), 0.5);
    EXPECT_DOUBLE_EQ(solution[1].real(), 1.0);
}

TEST(DFPTSternStatus, IterationLimitReportsTrueResidual)
{
    const DiagonalOperator op({1.0, 4.0}, 0.0);
    ModuleDFPT::DFPT_Stern solver;
    std::vector<std::complex<double>> solution;
    const std::vector<std::complex<double>> rhs{1.0, 1.0};
    const ModuleDFPT::DFPT_Stern::Result r = solver.solve_report(op, {}, rhs, 1, 1e-12, solution);
    EXPECT_EQ(r.status, Status::IterationLimit);
    EXPECT_EQ(r.iterations, 1);
    EXPECT_TRUE(r.residual_available);
    EXPECT_NEAR(r.residual, 0.6, 1e-14);
    // For diag(1, 4) and b = (1, 1), the first CG step gives x = (2/5, 2/5).
    ASSERT_EQ(solution.size(), rhs.size());
    for (const std::complex<double> &value : solution)
    {
        const double error = std::abs(value - 0.4);
        EXPECT_LT(error, 1e-15);
    }
}

TEST(DFPTSternStatus, HomogeneousProjectionIsLegitimateZeroStepSuccess)
{
    const DiagonalOperator op({1.0, 4.0}, 0.0);
    ModuleDFPT::DFPT_Stern solver;
    std::vector<std::complex<double>> solution;
    const std::vector<std::vector<std::complex<double>>> occupied{{1.0, 0.0}};
    const std::vector<std::complex<double>> rhs{2.0, 0.0};
    const ModuleDFPT::DFPT_Stern::Result r = solver.solve_report(op, occupied, rhs, 1, 1e-12, solution);
    EXPECT_EQ(r.status, Status::Converged);
    EXPECT_EQ(r.iterations, 0);
    EXPECT_TRUE(r.residual_available);
    EXPECT_DOUBLE_EQ(r.residual, 0.0);
}

TEST(DFPTSternStatus, RejectsDimensionsAndEffectiveParametersBeforeAllocation)
{
    ModuleDFPT::DFPT_Stern solver;
    std::vector<std::complex<double>> solution{42.0};
    const std::vector<std::complex<double>> rhs{1.0, 1.0};
    class InvalidDimension : public ModuleDFPT::DFPT_Stern::LinearOperator
    {
      public:
        explicit InvalidDimension(int n) : n_(n) {}
        int dimension() const override { return n_; }
        void apply(const std::complex<double> *, std::complex<double> *) const override
        {
            ADD_FAILURE() << "An invalid system must be rejected before applying the operator";
        }

      private:
        int n_;
    };
    for (const int dimension : {-1, 0, 3})
    {
        const InvalidDimension op(dimension);
        const ModuleDFPT::DFPT_Stern::Result r = solver.solve_report(op, {}, rhs, 1, 1e-8, solution);
        EXPECT_EQ(r.status, Status::InvalidInput);
        EXPECT_FALSE(r.residual_available);
        EXPECT_TRUE(solution.empty());
    }
    const DiagonalOperator op({1.0, 2.0}, 0.0);
    EXPECT_EQ(solver.solve_report(op, {}, rhs, 0, 1e-8, solution).status, Status::InvalidInput);
    for (const double threshold : {0.0, -1.0, std::numeric_limits<double>::infinity()})
    {
        EXPECT_EQ(solver.solve_report(op, {}, rhs, 2, threshold, solution).status, Status::InvalidInput);
    }
    const std::vector<std::vector<std::complex<double>>> wrong{{1.0}};
    EXPECT_EQ(solver.solve_report(op, wrong, rhs, 2, 1e-8, solution).status, Status::InvalidInput);
}

TEST(DFPTSternStatus, DistinguishesBreakdownAndNonFinite)
{
    ModuleDFPT::DFPT_Stern solver;
    std::vector<std::complex<double>> solution;
    const std::vector<std::complex<double>> rhs{1.0, 1.0};
    const DiagonalOperator negative({-1.0, -1.0}, 0.0);
    const ModuleDFPT::DFPT_Stern::Result broken = solver.solve_report(negative, {}, rhs, 2, 1e-8, solution);
    EXPECT_EQ(broken.status, Status::Breakdown);
    EXPECT_DOUBLE_EQ(broken.residual, 1.0);
    const double nan = std::numeric_limits<double>::quiet_NaN();
    const DiagonalOperator invalid({nan, 1.0}, 0.0);
    EXPECT_EQ(solver.solve_report(invalid, {}, rhs, 2, 1e-8, solution).status, Status::NonFinite);
    const DiagonalOperator normal({1.0, 2.0}, 0.0);
    const std::vector<std::complex<double>> bad_rhs{nan, 1.0};
    EXPECT_EQ(solver.solve_report(normal, {}, bad_rhs, 2, 1e-8, solution).status, Status::NonFinite);
}

TEST(DFPTSternStatus, AdapterCannotLoseFailureStatus)
{
    ::testing::FLAGS_gtest_death_test_style = "threadsafe";
    EXPECT_EXIT(
        {
            std::cout.rdbuf(std::cerr.rdbuf());
            const DiagonalOperator op({1.0, 4.0}, 0.0);
            ModuleDFPT::DFPT_Stern solver;
            std::vector<std::complex<double>> solution;
            double residual = 0.0;
            const std::vector<std::complex<double>> rhs(2, 1.0);
            solver.solve(op, {}, rhs, 1, 1e-12, solution, residual);
        },
        ::testing::ExitedWithCode(1), "reason=IterationLimit");
}

TEST(DFPTSternStatus, SquaredNormUnderflowIsNotHomogeneousSuccess)
{
    const DiagonalOperator op({1.0, 1.0}, 0.0);
    ModuleDFPT::DFPT_Stern solver;
    std::vector<std::complex<double>> solution;
    const std::vector<std::complex<double>> rhs{1e-200, 0.0};
    const ModuleDFPT::DFPT_Stern::Result result = solver.solve_report(op, {}, rhs, 1, 1e-8, solution);
    EXPECT_EQ(result.status, Status::Breakdown);
    EXPECT_DOUBLE_EQ(result.residual, 1.0);
}

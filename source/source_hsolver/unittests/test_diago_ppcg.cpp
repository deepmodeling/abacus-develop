// Small analytical problems and regressions for the CPU PPCG solver.
#include "diago_ppcg_test_operator.h"
#include "source_base/timer.h"
#ifdef __MPI
#include "source_basis/module_pw/test/test_tool.h"
#endif

#include <algorithm>
#include <cmath>
#include <complex>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <gtest/gtest.h>
#include <limits>
#include <random>
#include <sstream>
#include <stdexcept>
#include <unistd.h>
#include <vector>

using T = std::complex<double>;
using Real = double;
using CPU = base_device::DEVICE_CPU;
using Solver = hsolver::DiagoPPCG<T, CPU>;

namespace ppcg_test
{
using T = std::complex<double>;
void dense_h_multiply(
    const T *matrix,
    int n,
    const T *in,
    T *out,
    int ld,
    int count)
{
    for (int band = 0; band < count; ++band)
    {
        for (int row = 0; row < n; ++row)
        {
            T sum(0);
            for (int col = 0; col < n; ++col)
            {
                sum += matrix[row + col * n] * in[col + band * ld];
            }
            out[row + band * ld] = sum;
        }
    }
}
} // namespace ppcg_test

namespace
{
// H = Q diag(lambda * weight) Q^H, S = Q diag(weight) Q^H,
// with Fourier Q: complex dense matrices with independently known eigenvalues.
class Problem : public hsolver::HSOperator<T, CPU>
{
  public:
    int n;
    int bands;
    int ld;
    std::vector<T> h;
    std::vector<T> s;
    std::vector<T> psi;
    std::vector<double> values;
    std::vector<double> exact;
    std::vector<double> thresholds;
    std::vector<double> prec;
    mutable int h_calls = 0;
    bool invalid_final = false;

    Problem(int dimension, int band_count, int padding) : n(dimension), bands(band_count)
    {
        ld = n + padding;
        const int matrix_size = n * n;
        const int vector_size = ld * bands;
        h.assign(matrix_size, T(0));
        s.assign(matrix_size, T(0));
        psi.assign(vector_size, T(0));
        values.resize(bands);
        exact.resize(n);
        thresholds.assign(bands, 1e-10);
        prec.assign(n, 1.0);
        std::mt19937 rng(42);
        std::uniform_real_distribution<double> random(-1.0, 1.0);
        for (int band = 0; band < bands; ++band)
        {
            for (int row = 0; row < n; ++row)
            {
                const double real_sample = random(rng);
                const double imaginary_sample = random(rng);
                psi[row + band * ld] = T(real_sample, imaginary_sample);
            }
        }
        for (int row = 0; row < n; ++row)
        {
            exact[row] = row + 1;
            h[row + row * n] = exact[row];
            s[row + row * n] = 1.0;
        }
    }

    void dense_spectrum(bool generalized, bool repeated)
    {
        std::vector<double> weights(n, 1.0);
        for (int k = 0; k < n; ++k)
        {
            exact[k] = repeated ? double(k / 2) - 2.0 : double(k) - 2.0;
            if (generalized)
            {
                weights[k] = 0.5 + 0.15 * k;
            }
        }
        rotate_spectrum(weights);
        for (int row = 0; row < n; ++row)
        {
            prec[row] = 1.0 + row;
        }
    }
    void rotate_spectrum(const std::vector<double> &weights)
    {
        const double pi = std::acos(-1.0);
        std::fill(h.begin(), h.end(), T(0));
        std::fill(s.begin(), s.end(), T(0));
        for (int k = 0; k < n; ++k)
        {
            const double weight = weights[k];
            for (int col = 0; col < n; ++col)
            {
                for (int row = 0; row < n; ++row)
                {
                    const double phase = 2.0 * pi * k * (row - col) / n;
                    const T product = T(std::cos(phase), std::sin(phase)) / double(n);
                    h[row + col * n] += exact[k] * weight * product;
                    s[row + col * n] += weight * product;
                }
            }
        }
    }

    void update_k(const int) override {}
    void hpsi(
        const T *in,
        T *out,
        int leading,
        int count) const override
    {
        ++h_calls;
        ppcg_test::dense_h_multiply(h.data(), n, in, out, leading, count);
        if (invalid_final && h_calls >= 2)
        {
            out[0] = std::numeric_limits<double>::quiet_NaN();
        }
    }
    void spsi(
        const T *in,
        T *out,
        int leading,
        int count) const override
    {
        ppcg_test::dense_h_multiply(s.data(), n, in, out, leading, count);
    }
    double solve(Solver &solver, std::ostream &log)
    {
        const hsolver::PPCGTraceContext context = {2, 3};
        return solver.diag(*this, ld, bands, n, psi.data(), values.data(), thresholds, prec.data(), log, context);
    }
    void check(double residual_tolerance, double overlap_tolerance) const
    {
        const int vector_size = ld * bands;
        std::vector<T> hx(vector_size, T(0));
        std::vector<T> sx(vector_size, T(0));
        ppcg_test::dense_h_multiply(h.data(), n, psi.data(), hx.data(), ld, bands);
        ppcg_test::dense_h_multiply(s.data(), n, psi.data(), sx.data(), ld, bands);
        for (int band = 0; band < bands; ++band)
        {
            EXPECT_NEAR(values[band], exact[band], 1e-8);
            double residual = 0.0;
            for (int row = 0; row < n; ++row)
            {
                const int index = row + band * ld;
                residual += std::norm(hx[index] - values[band] * sx[index]);
            }
            EXPECT_LT(std::sqrt(residual), residual_tolerance);
            for (int other = 0; other < bands; ++other)
            {
                T overlap(0);
                for (int row = 0; row < n; ++row)
                {
                    overlap += std::conj(psi[row + other * ld]) * sx[row + band * ld];
                }
                const T expected = other == band ? T(1) : T(0);
                EXPECT_LT(std::abs(overlap - expected), overlap_tolerance);
            }
            for (int row = n; row < ld; ++row)
            {
                EXPECT_EQ(psi[row + band * ld], T(0));
            }
        }
    }
};

struct MatrixCase
{
    bool overlap;
    bool repeated;
    int block;
    int ritz;
};
class DiagoPPCGMatrix : public ::testing::TestWithParam<MatrixCase>
{
};

TEST_P(DiagoPPCGMatrix, LowestEigenpairsResidualAndOrthogonality)
{
    const MatrixCase options = GetParam();
    Problem p(12, 4, 2);
    p.dense_spectrum(options.overlap, options.repeated);
    Solver solver(1e-12, 300, options.block, options.ritz);
    std::ostringstream log;
    p.solve(solver, log);
    ASSERT_TRUE(solver.converged());
    p.check(2e-10, 1e-10);
}

INSTANTIATE_TEST_SUITE_P(
    Analytical, DiagoPPCGMatrix,
    ::testing::Values(
        MatrixCase{false, false, 1, 1}, MatrixCase{false, true, 3, 4}, MatrixCase{true, false, 2, 1},
        MatrixCase{true, true, 3, 4}, MatrixCase{true, false, 10, 4}));

TEST(DiagoPPCG, HonorsRitzInterval)
{
    int solves[2] = {};
    for (int index = 0; index < 2; ++index)
    {
        Problem p(48, 8, 0);
        std::fill(p.h.begin(), p.h.end(), T(0));
        for (int row = 0; row < p.n; ++row)
        {
            p.h[row + row * p.n] = 2.0;
            if (row > 0)
            {
                p.h[row - 1 + row * p.n] = -1.0;
                p.h[row + (row - 1) * p.n] = -1.0;
            }
        }
        p.thresholds.assign(p.bands, 1e-14);
        const int interval = index == 0 ? 1 : 4;
        Solver solver(1e-14, 10, 2, interval);
        std::ostringstream log;
        p.solve(solver, log);
        EXPECT_TRUE(solver.iteration_limit_reached());
        solves[index] = solver.rayleigh_ritz_count();
    }
    EXPECT_LT(solves[1], solves[0]);
}

TEST(DiagoPPCG, LaterCorrectionsRecoverMultipleComplexGeneralizedRoots)
{
    for (int block : {1, 2, 3})
    {
        for (int ritz : {1, 4})
        {
            SCOPED_TRACE(block);
            SCOPED_TRACE(ritz);
            Problem p(6, 3, 0);
            p.exact = {1, 2, 3, 4, 5, 100};
            const std::vector<double> weights = {1, 2, 4, 7, 3, 5};
            p.rotate_spectrum(weights);
            std::fill(p.psi.begin(), p.psi.end(), T(0));
            p.thresholds.assign(p.bands, 1e-9);
            const double pi = std::acos(-1.0);
            for (int row = 0; row < p.n; ++row)
            {
                for (int k = 0; k < p.n; ++k)
                {
                    const double phase = 2.0 * pi * row * k / p.n;
                    const T vector = T(std::cos(phase), std::sin(phase)) / std::sqrt(p.n * weights[k]);
                    // Four components require recovery beyond the first [X,W] expansion;
                    // the other initial columns are exact, but undesired, high states.
                    if (k == 3 || k == 4)
                    {
                        p.psi[row + (k - 2) * p.ld] = vector;
                    }
                    else
                    {
                        p.psi[row] += 0.5 * vector;
                    }
                }
            }
            Solver solver(1e-9, 120, block, ritz);
            std::ostringstream log;
            p.solve(solver, log);
            EXPECT_TRUE(solver.converged());
            p.check(1e-9, 1e-11);
        }
    }
}

TEST(DiagoPPCG, ReportsUnconvergedAndInvalidFinalStates)
{
    for (int mode : {0, 1, 2})
    {
        SCOPED_TRACE(mode);
        Problem p(4, 2, 0);
        std::fill(p.psi.begin(), p.psi.end(), T(0));
        p.psi[0] = 1.0;
        p.psi[5] = p.psi[6] = 1.0 / std::sqrt(2.0);
        if (mode == 1)
        {
            // Exact starting pairs reach final certification without exhausting the budget.
            p.psi[5] = 1.0;
            p.psi[6] = 0.0;
            p.invalid_final = true;
        }
        if (mode == 2)
        {
            p.psi = {0, 0, 1, 0, 0, 0, 1, 0};
        }
        const int budget = mode == 1 ? 10 : 0;
        Solver solver(1e-12, budget, 2, 1);
        std::ostringstream log;
        p.solve(solver, log);
        EXPECT_FALSE(solver.converged());
        EXPECT_GT(solver.active_band_count(), 0);
        EXPECT_EQ(solver.iteration_limit_reached(), mode != 1);
        if (mode == 0)
        {
            EXPECT_EQ(solver.first_active_band(), 1);
        }
        if (mode == 1)
        {
            EXPECT_TRUE(std::isinf(solver.max_residual()));
        }
    }
}

TEST(DiagoPPCG, RejectsInvalidBuffersAndOversizedWorkspaces)
{
    Problem p(4, 2, 0);
    Solver solver(1e-12, 1, 1, 1);
    std::ostringstream log;
    const hsolver::PPCGTraceContext context = {0, 0};
    EXPECT_THROW(
        solver.diag(p, p.ld, p.bands, p.n, nullptr, p.values.data(), p.thresholds, p.prec.data(), log, context),
        std::invalid_argument);
    p.thresholds[0] = std::numeric_limits<double>::quiet_NaN();
    EXPECT_THROW(p.solve(solver, log), std::invalid_argument);
    p.thresholds[0] = 1e-10;
    p.prec[0] = std::numeric_limits<double>::infinity();
    EXPECT_THROW(p.solve(solver, log), std::invalid_argument);
    const int maximum = std::numeric_limits<int>::max();
    const int shapes[][2] = {{maximum / 2 + 1, 2}, {maximum / 3 + 1, 2}, {1, 32768}, {1, 20000}, {1, 12000}};
    const std::vector<double> empty_thresholds;
    for (const auto &shape : shapes)
    {
        try
        {
            solver.diag(
                p, shape[0], shape[1], 1, p.psi.data(), p.values.data(), empty_thresholds, p.prec.data(), log, context);
            FAIL() << "Oversized workspace accepted";
        }
        catch (const std::invalid_argument &error)
        {
            EXPECT_STREQ(error.what(), "PPCG: workspace dimensions exceed integer indexing or LAPACK limits.");
        }
    }
    EXPECT_EQ(p.h_calls, 0);
}

TEST(DiagoPPCG, RefinesOccupiedBandsWithUnequalThresholds)
{
    for (double overlap : {1.0, 2.0})
    {
        for (double tail_error : {1e-14, 1e-10})
        {
            Problem p(4, 2, 0);
            std::fill(p.psi.begin(), p.psi.end(), T(0));
            const double scale = 1.0 / std::sqrt(overlap);
            p.psi[0] = p.psi[5] = scale;
            p.psi[2] = 1e-14 * scale;
            p.psi[7] = tail_error * scale;
            for (T &value : p.h)
            {
                value *= overlap;
            }
            for (T &value : p.s)
            {
                value *= overlap;
            }
            p.thresholds = {1e-14, tail_error > 1e-14 ? 1e-8 : 1e-14};
            Solver solver(1e-14, 1, 2, 1);
            std::ostringstream log;
            p.solve(solver, log);
            EXPECT_TRUE(solver.converged());
            EXPECT_FALSE(solver.iteration_limit_reached());
            for (int band = 0; band < p.bands; ++band)
            {
                double residual = 0;
                for (int row = 0; row < p.n; ++row)
                {
                    const T r = overlap * (double(row + 1) - p.values[band]) * p.psi[row + band * p.ld];
                    residual += std::norm(r);
                }
                EXPECT_LT(std::sqrt(residual), p.thresholds[band]);
                EXPECT_NEAR(p.values[band], double(band + 1), 1e-14);
            }
            p.check(1e-8, 1e-14);
        }
    }
}

TEST(DiagoPPCG, TraceIsOptInAndAppendsSolveContext)
{
    struct TraceFile
    {
        std::string path;
        std::string saved;
        bool had_value;
        TraceFile()
        {
            const char *value = std::getenv("ABACUS_PPCG_RESIDUAL_TRACE");
            had_value = value != nullptr;
            if (value)
            {
                saved = value;
            }
            std::string pattern = testing::TempDir() + "ppcg_trace_XXXXXX";
            std::vector<char> name(pattern.begin(), pattern.end());
            name.push_back('\0');
            const int fd = ::mkstemp(name.data());
            if (fd < 0)
            {
                throw std::runtime_error("Cannot create trace test file");
            }
            ::close(fd);
            path = name.data();
        }
        ~TraceFile()
        {
            if (had_value)
            {
                ::setenv("ABACUS_PPCG_RESIDUAL_TRACE", saved.c_str(), 1);
            }
            else
            {
                ::unsetenv("ABACUS_PPCG_RESIDUAL_TRACE");
            }
            std::remove(path.c_str());
        }
    } file;
    const std::string choices[] = {"", testing::TempDir(), file.path, file.path};
    size_t calls[4] = {};
    std::string first;
    std::ostringstream log;
    for (int mode = 0; mode < 4; ++mode)
    {
        if (mode == 0)
        {
            ASSERT_EQ(::unsetenv("ABACUS_PPCG_RESIDUAL_TRACE"), 0);
        }
        else
        {
            ASSERT_EQ(::setenv("ABACUS_PPCG_RESIDUAL_TRACE", choices[mode].c_str(), 1), 0);
        }
        Problem p(12, 4, 0);
        p.dense_spectrum(false, false);
        Solver solver(1e-12, 300, 2, 4);
        const auto before = ModuleBase::timer::timer_pool["DiagoPPCG"]["max_generalized_residual"].calls;
        p.solve(solver, log);
        calls[mode] = ModuleBase::timer::timer_pool["DiagoPPCG"]["max_generalized_residual"].calls - before;
        EXPECT_TRUE(solver.converged());
        if (mode < 2)
        {
            EXPECT_TRUE(log.str().empty());
        }
        else
        {
            std::ifstream stream(file.path);
            ASSERT_TRUE(stream.good());
            std::ostringstream contents;
            contents << stream.rdbuf();
            const std::string text = contents.str();
            if (mode == 2)
            {
                first = text;
            }
            else
            {
                EXPECT_EQ(text.substr(0, first.size()), first);
                const std::string appended = text.substr(first.size());
                EXPECT_EQ(appended.find("iteration,stage"), std::string::npos);
                const std::string context = ",2,3," + std::to_string(first.size()) + "\n";
                EXPECT_NE(appended.find(context), std::string::npos);
                EXPECT_NE(appended.find(",final,"), std::string::npos);
            }
        }
    }
    EXPECT_EQ(calls[0], calls[1]);
    EXPECT_GT(calls[2], calls[0]);
    EXPECT_NE(first.find("iteration,stage,max_residual"), std::string::npos);
    EXPECT_NE(first.find(",initial_rr,"), std::string::npos);
    EXPECT_NE(log.str().find("PPCG residual trace written:"), std::string::npos);
}
} // namespace

// Deterministic regressions for cached images and bounded refinement.
namespace hsolver
{
using ppcg_test::dense_h_multiply;

class DiagoPPCGProjectionTest : public ::testing::Test
{
  protected:
    void check_update_cancellation(const bool generalized)
    {
        const int dimension = 3;
        const int ld = 4;
        const int bands = 1;
        const int blocks = 3;
        const double perturbation = 1.0e-10;
        const std::vector<T> h = {T(1), T(0), T(0), T(0), T(3), T(0.3, -0.2), T(0), T(0.3, 0.2), T(10)};
        std::vector<T> s(dimension * dimension, T(0));
        s[0] = T(1);
        s[4] = T(1);
        s[8] = T(1);
        if (generalized)
        {
            s[4] = T(2);
            s[8] = T(3);
            s[5] = T(0.1, -0.05);
            s[7] = T(0.1, 0.05);
        }
        DiagoPPCG<T, base_device::DEVICE_CPU> solver(1.0e-12, 20, bands, 1);
        solver.ld_psi_ = ld;
        solver.n_dim_ = dimension;
        solver.n_band_ = bands;
        solver.hpsi_.assign(ld, T(0));
        solver.spsi_.assign(ld, T(0));
        solver.p_.assign(ld, T(0));
        solver.hp_.assign(ld, T(0));
        solver.sp_.assign(ld, T(0));
        DiagoPPCG<T, base_device::DEVICE_CPU>::SmallSubspace subspace;
        subspace.psi_l.assign(ld, T(0));
        subspace.w_l.assign(ld, T(0));
        subspace.p_l.assign(ld, T(0));
        subspace.psi_l[0] = T(1);
        subspace.w_l[1] = T(1);
        subspace.w_l[2] = T(perturbation);
        subspace.p_l[1] = T(1);
        const auto h_op = [&](const T *in, T *out, int leading, int count)
        { dense_h_multiply(h.data(), dimension, in, out, leading, count); };
        const auto s_op = [&](const T *in, T *out, int leading, int count)
        { dense_h_multiply(s.data(), dimension, in, out, leading, count); };
        subspace.hpsi_l.assign(ld, T(0));
        subspace.spsi_l.assign(ld, T(0));
        subspace.hw_l.assign(ld, T(0));
        subspace.sw_l.assign(ld, T(0));
        subspace.hp_l.assign(ld, T(0));
        subspace.sp_l.assign(ld, T(0));
        h_op(subspace.psi_l.data(), subspace.hpsi_l.data(), ld, bands);
        s_op(subspace.psi_l.data(), subspace.spsi_l.data(), ld, bands);
        h_op(subspace.w_l.data(), subspace.hw_l.data(), ld, bands);
        s_op(subspace.w_l.data(), subspace.sw_l.data(), ld, bands);
        h_op(subspace.p_l.data(), subspace.hp_l.data(), ld, bands);
        s_op(subspace.p_l.data(), subspace.sp_l.data(), ld, bands);
        // W and P nearly cancel when forming the new direction. The result
        // is already transverse to X, so projection cancellation cannot detect it.
        subspace.k.assign(blocks * blocks, T(0));
        subspace.k[0] = T(1);
        subspace.k[1] = T(1);
        subspace.k[2] = T(-1);
        const std::vector<int> columns(1, 0);
        const ppcg_test::CallbackHSOperator<T> op(h_op, s_op);
        std::vector<T> x(ld, T(0));
        solver.update_one_block(op, x.data(), columns, bands, blocks, subspace);
        solver.project_search_directions(op, x.data(), columns, columns);
        std::vector<T> expected_h(ld, T(0));
        std::vector<T> expected_s(ld, T(0));
        h_op(solver.p_.data(), expected_h.data(), ld, bands);
        s_op(solver.p_.data(), expected_s.data(), ld, bands);
        double norm_squared = 0.0;
        double h_error_squared = 0.0;
        double s_error_squared = 0.0;
        for (int row = 0; row < dimension; ++row)
        {
            const T h_error = solver.hp_[row] - expected_h[row];
            const T s_error = solver.sp_[row] - expected_s[row];
            norm_squared += std::norm(solver.p_[row]);
            h_error_squared += std::norm(h_error);
            s_error_squared += std::norm(s_error);
        }
        ASSERT_GT(norm_squared, 0.0);
        const double relative_h_error_squared = h_error_squared / norm_squared;
        const double relative_s_error_squared = s_error_squared / norm_squared;
        const double relative_h_error = std::sqrt(relative_h_error_squared);
        const double relative_s_error = std::sqrt(relative_s_error_squared);
        EXPECT_LT(relative_h_error, 1.0e-12);
        EXPECT_LT(relative_s_error, 1.0e-12);
        EXPECT_EQ(solver.p_[dimension], T(0));
    }

    void check_projection_cancellation(const bool generalized)
    {
        SCOPED_TRACE(generalized);
        Problem p(2, 1, 1);
        p.h[3] = 1000.0;
        p.s[3] = generalized ? 3.1 : 1.0;
        const double overlap_norm = 1.0 + p.s[3].real();
        const double normalization = std::sqrt(overlap_norm);
        p.psi = {1.0 / normalization, 1.0 / normalization, T(0)};
        const std::vector<T> transverse = {p.s[3], T(-1), T(0)};
        Solver solver(1e-12, 1, 1, 1);
        solver.ld_psi_ = p.ld;
        solver.n_dim_ = p.n;
        solver.n_band_ = p.bands;
        solver.p_.assign(p.ld, T(0));
        solver.hp_.assign(p.ld, T(0));
        solver.sp_.assign(p.ld, T(0));
        solver.hpsi_.assign(p.ld, T(0));
        solver.spsi_.assign(p.ld, T(0));
        for (int row = 0; row < p.n; ++row)
        {
            solver.p_[row] = p.psi[row] + 1e-10 * transverse[row];
        }
        p.hpsi(p.psi.data(), solver.hpsi_.data(), p.ld, p.bands);
        p.spsi(p.psi.data(), solver.spsi_.data(), p.ld, p.bands);
        p.hpsi(solver.p_.data(), solver.hp_.data(), p.ld, p.bands);
        p.spsi(solver.p_.data(), solver.sp_.data(), p.ld, p.bands);
        const std::vector<int> columns(1, 0);
        solver.project_search_directions(p, p.psi.data(), columns, columns);
        std::vector<T> fresh_h(p.ld, T(0));
        std::vector<T> fresh_s(p.ld, T(0));
        p.hpsi(solver.p_.data(), fresh_h.data(), p.ld, p.bands);
        p.spsi(solver.p_.data(), fresh_s.data(), p.ld, p.bands);
        double direction_norm = 0.0;
        double h_error = 0.0;
        double s_error = 0.0;
        for (int row = 0; row < p.n; ++row)
        {
            const T h_difference = solver.hp_[row] - fresh_h[row];
            const T s_difference = solver.sp_[row] - fresh_s[row];
            direction_norm += std::norm(solver.p_[row]);
            h_error += std::norm(h_difference);
            s_error += std::norm(s_difference);
        }
        ASSERT_GT(direction_norm, 0.0);
        EXPECT_LT(direction_norm, 1e-18);
        const double relative_h_error_squared = h_error / direction_norm;
        const double relative_s_error_squared = s_error / direction_norm;
        const double relative_h_error = std::sqrt(relative_h_error_squared);
        const double relative_s_error = std::sqrt(relative_s_error_squared);
        EXPECT_LT(relative_h_error, 1e-12);
        EXPECT_LT(relative_s_error, 1e-12);
        EXPECT_EQ(solver.p_[p.n], T(0));
    }
};

TEST_F(DiagoPPCGProjectionTest, RefreshesImagesAfterDirectionCombinationCancellation)
{
    check_update_cancellation(false);
    check_update_cancellation(true);
}

TEST_F(DiagoPPCGProjectionTest, RefreshesImagesAfterNearParallelProjection)
{
    check_projection_cancellation(false);
    check_projection_cancellation(true);
}

class DiagoPPCGRefinementTest : public ::testing::Test
{
  protected:
    void check_refinement(
        const bool generalized,
        const bool exact,
        const int invalid_application,
        const double requested_threshold,
        const int band_hint)
    {
        using ppcg_test::T;
        const int dimension = 4;
        const int leading_dimension = 6;
        const int bands = 2;
        const int size = leading_dimension * bands;
        const std::vector<double> spectrum = {0.5, 2.0, 5.0, 8.0};
        std::vector<T> h(dimension * dimension, T(0));
        std::vector<T> s(dimension * dimension, T(0));
        std::vector<double> overlap(dimension, 1.0);
        for (int row = 0; row < dimension; ++row)
        {
            if (generalized)
            {
                overlap[row] = 0.5 + row;
            }
            h[row + row * dimension] = spectrum[row] * overlap[row];
            s[row + row * dimension] = overlap[row];
        }
        std::vector<T> vectors(size, T(0));
        vectors[0] = 1.0 / std::sqrt(overlap[0]);
        const double contamination = exact ? 0.0 : 0.1;
        vectors[leading_dimension + 1] = std::sqrt(1.0 - contamination * contamination) / std::sqrt(overlap[1]);
        vectors[leading_dimension + 2] = T(0, contamination / std::sqrt(overlap[2]));
        int applications_until_failure = 0;
        const auto hop = [&](const T *input, T *output, int ld, int count)
        {
            if (applications_until_failure > 0 && --applications_until_failure == 0)
            {
                const double invalid = std::numeric_limits<double>::quiet_NaN();
                std::fill(output, output + ld * count, T(invalid));
                return;
            }
            ppcg_test::dense_h_multiply(h.data(), dimension, input, output, ld, count);
        };
        const auto sop = [&](const T *input, T *output, int ld, int count)
        { ppcg_test::dense_h_multiply(s.data(), dimension, input, output, ld, count); };
        const ppcg_test::CallbackHSOperator<T> op(hop, sop);
        const std::vector<double> thresholds(bands, requested_threshold);
        const std::vector<double> preconditioner(dimension, 1.0);
        std::vector<double> values(bands);
        DiagoPPCG<T, base_device::DEVICE_CPU> solver(1e-14, 0, 2, 1);
        ppcg_test::diagonalize(
            solver, hop, sop, leading_dimension, bands, dimension, vectors.data(), values.data(), thresholds,
            preconditioner.data());
        const std::vector<T> original = vectors;
        const std::vector<double> original_values = values;
        const double original_residual = solver.max_residual();
        const std::vector<int> columns = {0, 1};
        applications_until_failure = invalid_application;
        const bool accepted =
            solver.refine_stalled_residual(op, vectors.data(), values.data(), thresholds, columns, band_hint);
        const bool expected_acceptance = !exact && invalid_application == 0;
        EXPECT_EQ(accepted, expected_acceptance);
        if (!expected_acceptance)
        {
            EXPECT_EQ(vectors, original);
            EXPECT_EQ(values, original_values);
        }
        for (int row = 0; row < leading_dimension; ++row)
        {
            EXPECT_EQ(vectors[row], original[row]);
        }
        double maximum_residual = 0.0;
        for (int band = 0; band < bands; ++band)
        {
            double residual_squared = 0.0;
            for (int row = 0; row < dimension; ++row)
            {
                const T x = vectors[row + band * leading_dimension];
                const T residual = (spectrum[row] - values[band]) * overlap[row] * x;
                residual_squared += std::norm(residual);
            }
            const double residual_norm = std::sqrt(residual_squared);
            maximum_residual = std::max(maximum_residual, residual_norm);
            for (int other = 0; other < bands; ++other)
            {
                T inner_product(0);
                for (int row = 0; row < dimension; ++row)
                {
                    inner_product += std::conj(vectors[row + band * leading_dimension]) * overlap[row] *
                                     vectors[row + other * leading_dimension];
                }
                const T expected = band == other ? T(1) : T(0);
                const double error = std::abs(inner_product - expected);
                EXPECT_LT(error, 2e-14);
            }
            for (int row = dimension; row < leading_dimension; ++row)
            {
                EXPECT_EQ(vectors[row + band * leading_dimension], T(0));
            }
        }
        if (accepted)
        {
            EXPECT_LT(maximum_residual, original_residual);
            EXPECT_LE(values[1], original_values[1]);
            EXPECT_GE(values[1], spectrum[1]);
        }
    }

    void check_eigenvalue_only_refinement(const bool generalized)
    {
        SCOPED_TRACE(generalized);
        Problem p(4, 2, 2);
        std::fill(p.psi.begin(), p.psi.end(), T(0));
        const double weight = generalized ? 4.0 : 1.0;
        p.s[5] = weight;
        p.h[5] = 2.0 * weight;
        p.psi[0] = 1.0;
        p.psi[p.ld + 1] = 1.0 / std::sqrt(weight);
        p.thresholds.assign(p.bands, 1e-18);
        Solver solver(1e-18, 0, 2, 1);
        std::ostringstream log;
        p.solve(solver, log);
        const std::vector<T> original_vectors = p.psi;
        const double neighboring_value = p.values[0];
        p.values[1] = p.exact[1];
        const double infinity = std::numeric_limits<double>::infinity();
        for (int ulp = 0; ulp < 4; ++ulp)
        {
            p.values[1] = std::nextafter(p.values[1], infinity);
        }
        const double perturbed_value = p.values[1];
        solver.compute_eigenpair_residual(p.values.data());
        const std::vector<int> columns = {0, 1};
        const bool accepted =
            solver.refine_stalled_residual(p, p.psi.data(), p.values.data(), p.thresholds, columns, 1);
        EXPECT_TRUE(accepted);
        EXPECT_EQ(p.psi, original_vectors);
        EXPECT_EQ(p.values[0], neighboring_value);
        EXPECT_LT(p.values[1], perturbed_value);
        EXPECT_EQ(p.values[1], p.exact[1]);
        p.check(1e-16, 1e-14);
    }
};

TEST_F(DiagoPPCGRefinementTest, CorrectsFourUlpEigenvalueErrorWithoutMovingExactState)
{
    check_eigenvalue_only_refinement(false);
    check_eigenvalue_only_refinement(true);
}

TEST_F(DiagoPPCGRefinementTest, PreservesGeometryAndConvergedNeighbors)
{
    check_refinement(false, false, 0, 1e-14, -1);
    check_refinement(true, false, 0, 1e-14, -1);
    check_refinement(true, true, 0, 1e-14, -1);
    check_refinement(true, false, 0, 0.5, 1);
}

TEST_F(DiagoPPCGRefinementTest, RestoresStateAfterNonfiniteApplications)
{
    for (const int application : {1, 2, 3})
    {
        SCOPED_TRACE(application);
        check_refinement(true, false, application, 1e-14, -1);
    }
}
} // namespace hsolver

int main(int argc, char **argv)
{
#ifdef __MPI
    int nproc = 1;
    int myrank = 0;
    setupmpi(argc, argv, nproc, myrank);
    int nproc_in_pool = 1;
    int kpar = nproc;
    int mypool = 0;
    int rank_in_pool = 0;
    divide_pools(nproc, myrank, nproc_in_pool, kpar, mypool, rank_in_pool);
#endif
    testing::InitGoogleTest(&argc, argv);
    const int result = RUN_ALL_TESTS();
#ifdef __MPI
    finishmpi();
#endif
    return result;
}

#include "../ri_rs/kernels.h"
#include "../ri_rs/local_fit.h"
#include "../ri_rs/linear_coefficients.h"
#include "linear_fixture.h"
#include "../ri_rs/distributed_matrix.h"
#include "source_base/module_external/blacs_connector.h"
#include <cmath>
#include <functional>
#include <gtest/gtest.h>
#include <limits>
#include <stdexcept>
#include <string>

namespace
{
using rirs::Row;
using rirs::linear::SparseBlocks;

TEST(LocalPreconditioner, StrongCouplingInBothEigenmodes)
{
    // Unit diagonal, near-coincident blocks. The two eigenvalues are
    // 1 +/- coupling. A single block-Jacobi step leaves 99% residual.
    struct Pair
    {
        double coupling = .99;
        void action(const Row& z, Row& az, MPI_Comm) const
        {
            az[0] = z[0] + coupling * z[1];
            az[1] = z[1] + coupling * z[0];
        }
        void precondition(const Row& r, Row& z) const { z = r; }
    };
    Pair pair;
    rirs::linear::CoupledPreconditioner polynomial;
    const double beta = pair.coupling * pair.coupling;
    const double alpha = 1. / (1. - beta);
    polynomial.observe(1., 0.);
    polynomial.observe(alpha, beta);
    for (double sign : {-1., 1.})
    {
        const Row r = {1., sign};
        Row z = r;
        Row az(2);
        polynomial.refine(pair, r, z, az, MPI_COMM_WORLD);
        pair.action(z, az, MPI_COMM_WORLD);
        EXPECT_GT(z[0], 0.);
        EXPECT_NEAR(z[1], sign * z[0], 1.e-12);
        EXPECT_NEAR(az[0], r[0], .27);
        EXPECT_NEAR(az[1], r[1], .27);
    }
}

struct PairCell
{
    struct Site
    {
        int nw = 1;
    };
    int nat = 2;
    double lat0 = 1.0;
    ModuleBase::Matrix3 latvec;
    int iat2it[2] = {0, 0};
    Site atoms[1];
};

struct Auxiliary
{
    int get_index_abfs_size(int) const { return 2; }
};

class LocalFit : public ::testing::Test
{
  protected:
    PairCell cell;
    Auxiliary auxiliary;
    rirs::Geometry geometry{cell, auxiliary};
    rirs::LinearConfig cfg{"atom:ridge=0.125:tol=1e-7:ftol=1e-12:it=16"};
    rirs::LinearLayout layout;
    rirs::linear::SparseX sx;
    rirs::linear::BlockPCGSolver solver;
    const rirs::linear::LocalBasis basis;
    const rirs::Points points;
    Row density = {1.0, 0.5, 0.5, 1.0};
    Row y = {1.0, 2.0, -0.5, 3.0};
    Row c;
    const Row diagonal = {4.0, 0.5, 0.5, 5.0};
    const Row cross = {0.2, 0.1, 0.1, 0.3};

    void SetUp() override
    {
        int rank = 0;
        int ranks = 1;
        BlacsConnector::pinfo(rank, ranks);
        int devices = 0;
        ASSERT_EQ(cudaGetDeviceCount(&devices), cudaSuccess);
        ASSERT_GT(devices, 0);
        const int device = rank % devices;
        ASSERT_EQ(cudaSetDevice(device), cudaSuccess);
        geometry.images = {{0, {0, 0, 0}}, {1, {0, 0, 0}}};
        geometry.centers = {{0.0, 0.0, 0.0}, {1.0, 0.0, 0.0}};
        layout = rirs::LinearLayout::build(geometry, 1, 1.0, cfg, rank, ranks);
        sx.atoms.resize(2);
        for (int b = 0; b < 2; ++b)
        {
            sx.atoms[b].nrows = 1;
            sx.atoms[b].ncols = 1;
            sx.atoms[b].nbr_atoms = {b};
            sx.atoms[b].col_off = {0, 1};
            sx.atoms[b].values = {1.0};
        }
    }

    void factor(const Row& coupling)
    {
        solver.v_blocks.clear();
        for (int b : layout.local_blocks)
        {
            std::vector<Row> blocks(2, coupling);
            blocks[b] = diagonal;
            solver.v_blocks.push_back(blocks);
        }
        solver.factor_v_diagonals(layout);
    }

    double run_fit(bool warm, double tolerance, Row* h, SparseBlocks* metric, Row* forces)
    {
        using namespace rirs::linear;
        const Row empty(4, 0.);
        const Row& contribution = layout.rank ? empty : density;
        const SpinBlocks spin = spin_blocks(geometry.ao, contribution);
        const AtomPairs all = density_pairs(spin, 2, MPI_COMM_WORLD);
        const DensityBlocks d(geometry.ao, spin, all, all, MPI_COMM_WORLD);
        const AtomPairs requested = fock_pairs(all, all);
        FockBlocks fock(geometry.ao, requested, all);
        NodeValues coeff;
        if (!c.empty())
            coeff.publish(c.size(), MPI_COMM_WORLD, [&](double* dst, int rank, int) {
                if (!rank) std::copy(c.begin(), c.end(), dst);
            });
        Row local;
        for (int b : layout.local_blocks)
            local.insert(local.end(), y.begin() + layout.c_offsets[b], y.begin() + layout.c_offsets[b + 1]);
        const std::function<void()> collect = [&]() {
            if (coeff.size()) c.assign(coeff.data(), coeff.data() + coeff.size());
            if (!h) return;
            SpinBlocks out;
            fock.finish(spin, MPI_COMM_WORLD, out);
            // The analytical adjoint in this two-site problem is symmetric.
            for (int a = 0; a < 2; ++a)
                for (int b = 0; b < 2; ++b)
                    (*h)[a + 2 * b] -= 0.5 * out.at(a).at({b, {0, 0, 0}})(0, 0);
        };
        FockBlocks* adjoint = h ? &fock : nullptr;
        double energy = 0.;
        try
        {
            energy = solver.solve_and_differentiate(geometry, basis, points, 1.0, layout, cfg, sx, d, local, coeff,
                                                      warm, tolerance, MPI_COMM_WORLD, adjoint, metric, forces);
        }
        catch (...)
        {
            collect();
            throw;
        }
        collect();
        return energy;
    }

    double solve(bool warm, double tolerance)
    {
        return run_fit(warm, tolerance, nullptr, nullptr, nullptr);
    }

    // With X = I the restricted system has diagonal block A = (1+ridge) V_00
    // and off-diagonal block B = D_01^2 V_01. Invert A+B and A-B independently.
    Row exact() const
    {
        Row answer(4, 0.0);
        for (double sign : {1.0, -1.0})
        {
            const double a = 1.125 * diagonal[0] + sign * 0.25 * cross[0];
            const double b = 1.125 * diagonal[1] + sign * 0.25 * cross[1];
            const double d = 1.125 * diagonal[3] + sign * 0.25 * cross[3];
            const double det = a * d - b * b;
            const double y0 = y[0] + sign * y[2];
            const double y1 = y[1] + sign * y[3];
            const double x0 = (d * y0 - b * y1) / det;
            const double x1 = (a * y1 - b * y0) / det;
            answer[0] += 0.5 * x0;
            answer[1] += 0.5 * x1;
            answer[2] += 0.5 * sign * x0;
            answer[3] += 0.5 * sign * x1;
        }
        return answer;
    }

    void check_fit(double energy) const
    {
        const Row expected = exact();
        ASSERT_EQ(c.size(), 4u);
        double norm = 0.0;
        double residual = 0.0;
        double reference = 0.0;
        for (int i = 0; i < 4; ++i)
        {
            double ac = 0.0;
            for (int j = 0; j < 4; ++j)
            {
                const int idx = i % 2 + 2 * (j % 2);
                const double a = i / 2 == j / 2 ? 1.125 * diagonal[idx] : 0.25 * cross[idx];
                ac += a * c[j];
            }
            residual += (ac - y[i]) * (ac - y[i]);
            norm += y[i] * y[i];
            reference += y[i] * expected[i];
            EXPECT_NEAR(c[i], expected[i], 1e-12);
        }
        EXPECT_LE(std::sqrt(residual / norm), cfg.force_tol);
        EXPECT_NEAR(energy, reference, 1e-11);
    }

    void check_failure(const char* reason)
    {
        const Row previous = c;
        Row h(4, 1.25);
        Row forces(6, 2.5);
        SparseBlocks metric(1, std::vector<Row>(1, Row(1, 3.75)));
        const SparseBlocks before = metric;
        const bool warm = !previous.empty();
        try
        {
            run_fit(warm, cfg.force_tol, &h, &metric, &forces);
            FAIL() << "unconverged local fit returned an energy";
        }
        catch (const std::runtime_error& ex)
        {
            const std::string diagnostic(ex.what());
            EXPECT_NE(diagnostic.find(reason), std::string::npos);
            EXPECT_NE(diagnostic.find("iterations="), std::string::npos);
            EXPECT_NE(diagnostic.find("relative residual="), std::string::npos);
        }
        EXPECT_EQ(c, previous);
        EXPECT_EQ(h, Row(4, 1.25));
        EXPECT_EQ(forces, Row(6, 2.5));
        EXPECT_EQ(metric, before);
    }
};

TEST_F(LocalFit, ReuseRequiresTheSameSpinGeometryAndBlockLayout)
{
    using namespace rirs::linear;
    const rirs::GridPlan grid(nullptr);
    LinearState state(cfg, grid);
    state.begin_exchange(2);
    const std::function<double(NodeValues&, bool)> cold = [&](NodeValues& values, bool warm) {
        EXPECT_FALSE(warm);
        values.publish(layout.c_total, MPI_COMM_WORLD, [&](double* dst, int rank, int) {
            if (!rank) std::fill_n(dst, layout.c_total, 1.);
        });
        return 1.;
    };
    const std::function<double(NodeValues&, bool)> reuse = [](NodeValues& values, bool warm) {
        EXPECT_TRUE(warm);
        return values.data()[0];
    };
    state.c_prev[0].update(layout, cold);
    state.c_prev[1].update(layout, cold);
    state.begin_exchange(2);
    EXPECT_DOUBLE_EQ(state.c_prev[0].update(layout, reuse), 1.);
    std::swap(layout.atom_block[0], layout.atom_block[1]);
    state.c_prev[0].update(layout, cold);
    ++layout.c_offsets[1];
    state.c_prev[0].update(layout, cold);
    ++layout.blocks[0].nrows;
    state.c_prev[0].update(layout, cold);
    layout.local_blocks.push_back(0);
    state.c_prev[0].update(layout, cold);
    state.begin_exchange(1);
    state.c_prev[0].update(layout, cold);
    state.reset_history();
    state.begin_exchange(1);
    state.c_prev[0].update(layout, cold);
    const std::function<double(NodeValues&, bool)> failed = [](NodeValues&, bool warm) -> double {
        EXPECT_TRUE(warm);
        throw std::runtime_error("iteration limit");
    };
    EXPECT_THROW(state.c_prev[0].update(layout, failed), std::runtime_error);
    EXPECT_EQ(state.c_prev[0].values().size(), 0u);
    state.c_prev[0].update(layout, cold);
}

TEST_F(LocalFit, CoupledBlocksMatchDirectSolutionWithColdAndWarmStarts)
{
    factor(cross);
    const double cold_energy = solve(false, cfg.force_tol);
    check_fit(cold_energy);
    c[0] += 0.125;
    c[2] -= 0.5;
    const double warm_energy = solve(true, cfg.force_tol);
    check_fit(warm_energy);
    const Row previous = c;
    const double stationary = solve(true, cfg.force_tol);
    check_fit(stationary);
    EXPECT_EQ(c, previous);
}

TEST_F(LocalFit, ForceToleranceRefinesAnAcceptedElectronicFit)
{
    factor(cross);
    c = exact();
    c[0] += 1e-8;
    const Row guess = c;
    solve(true, cfg.tol);
    EXPECT_EQ(c, guess);
    const double refined = solve(true, cfg.force_tol);
    check_fit(refined);
}

TEST_F(LocalFit, ZeroRhsReplacesWarmCoefficientsAndZerosMetricAdjoints)
{
    factor(cross);
    solve(false, cfg.force_tol);
    ASSERT_GT(std::abs(c[0]), 0.0);
    y.assign(4, 0.0);
    density.assign(4, 0.0);
    SparseBlocks metric;
    Row h(4, 0.0);
    const double energy = run_fit(true, cfg.force_tol, &h, &metric, nullptr);
    EXPECT_DOUBLE_EQ(energy, 0.0);
    EXPECT_EQ(c, Row(4, 0.0));
    EXPECT_EQ(h, Row(4, 0.0));
    ASSERT_EQ(metric.size(), layout.local_blocks.size());
    for (const std::vector<Row>& blocks : metric)
    {
        ASSERT_EQ(blocks.size(), 2u);
        for (const Row& block : blocks) EXPECT_EQ(block, Row(4, 0.0));
    }
}

TEST_F(LocalFit, RejectsOneStepWithoutOverwritingWarmCoefficients)
{
    factor(cross);
    c = {0.5, -0.25, 0.0, 0.5};
    cfg.max_iter = 1;
    check_failure("iteration limit");
    cfg.max_iter = 16;
    const double recovered = solve(true, cfg.force_tol);
    check_fit(recovered);
}

TEST_F(LocalFit, RejectsNonpositiveCurvature)
{
    const Row large_cross = {32, 0, 0, 32};
    factor(large_cross);
    y = {1.0, 0.0, -1.0, 0.0};
    check_failure("nonpositive curvature");
}

TEST_F(LocalFit, RejectsNonfiniteRhs)
{
    factor(cross);
    c = {0.5, 0.25, 0.0, -0.25};
    y[2] = std::numeric_limits<double>::quiet_NaN();
    check_failure("nonfinite");
}

TEST_F(LocalFit, ChecksPoolOffsetsBeforeAllocatingStorage)
{
    layout.local_blocks = {0, 1, 2};
    layout.blocks.resize(3);
    layout.q_nbrs.assign(3, layout.local_blocks);
    for (rirs::BlockInfo& block : layout.blocks) block.nrows = std::numeric_limits<int>::max();
    rirs::linear::BlockPool pool;
    EXPECT_THROW(pool.index(layout, false), std::overflow_error);
}

TEST_F(LocalFit, CoupledFitReturnsDensityAndMetricAdjoints)
{
    factor(cross);
    Row h(4);
    SparseBlocks metric;
    const double energy = run_fit(false, cfg.force_tol, &h, &metric, nullptr);
    check_fit(energy);
    const Row coeff = exact();
    ASSERT_EQ(metric.size(), layout.local_blocks.size());
    for (size_t i = 0; i < layout.local_blocks.size(); ++i)
    {
        const int g = layout.local_blocks[i];
        ASSERT_EQ(metric[i].size(), 2u);
        for (int b = 0; b < 2; ++b)
        {
            const double q = g == b ? 1.125 : 0.25;
            const double weight = g == b ? -1.125 : -0.5;
            const Row& v = g == b ? diagonal : cross;
            ASSERT_EQ(metric[i][b].size(), 4u);
            double expected = 0.0;
            for (int j = 0; j < 2; ++j)
            {
                for (int k = 0; k < 2; ++k)
                {
                    const int idx = k + 2 * j;
                    const double product = coeff[2 * g + k] * coeff[2 * b + j];
                    expected += weight * v[idx] * product;
                    EXPECT_NEAR(metric[i][b][idx], -q * product, 1e-12);
                }
            }
            EXPECT_NEAR(h[g + 2 * b], expected, 1e-12);
        }
    }
}

TEST_F(LocalFit, DiagonalCholeskyFactors)
{
    factor(cross);
    ASSERT_EQ(solver.lv_host.size(), layout.local_blocks.size());
    for (const Row& lower : solver.lv_host)
    {
        ASSERT_EQ(lower.size(), 4u);
        EXPECT_NEAR(lower[0], 2.0, 1e-12);
        EXPECT_NEAR(lower[1], 0.25, 1e-12);
        EXPECT_NEAR(lower[3], std::sqrt(5.0 - 0.25 * 0.25), 1e-12);
    }
}

TEST_F(LocalFit, SquaredGramAndRidgeAdjoint)
{
    const rirs::Row g_host = {2.0, 0.5, 0.5, 3.0};
    rirs::Buffer g_dev;
    rirs::Buffer q_dev;
    g_dev.load(g_host);
    q_dev.reserve(4);
    const double ridge = 1e-6;
    linear_square_gram(2, 2, true, ridge, g_dev.data, q_dev.data);
    rirs::Row q_host(4);
    rirs::distributed::download(q_host.data(), q_dev.data, 4);
    EXPECT_NEAR(q_host[0], 4.0 * (1.0 + ridge), 1e-12);
    EXPECT_NEAR(q_host[1], 0.25, 1e-12);
    EXPECT_NEAR(q_host[2], 0.25, 1e-12);
    EXPECT_NEAR(q_host[3], 9.0 * (1.0 + ridge), 1e-12);

    rirs::Row w_host = {1.0, 2.0, 3.0, 4.0};
    rirs::Buffer w_dev;
    w_dev.load(w_host);
    linear_gram_adjoint(2, 2, true, ridge, g_dev.data, w_dev.data);
    rirs::distributed::download(w_host.data(), w_dev.data, 4);
    EXPECT_NEAR(w_host[0], -2.0 * (1.0 + ridge), 1e-12);
    EXPECT_NEAR(w_host[1], -1.0, 1e-12);
    EXPECT_NEAR(w_host[2], -1.5, 1e-12);
    EXPECT_NEAR(w_host[3], -12.0 * (1.0 + ridge), 1e-12);

    const Row below_floor = {1e-16};
    g_dev.load(below_floor);
    linear_square_gram(1, 1, true, ridge, g_dev.data, q_dev.data);
    linear_gram_adjoint(1, 1, true, ridge, g_dev.data, w_dev.data);
    double q = 0.0;
    double w = 0.0;
    rirs::distributed::download(&q, q_dev.data, 1);
    rirs::distributed::download(&w, w_dev.data, 1);
    EXPECT_NEAR(q, 1e-32 + ridge * 1e-30, 1e-46);
    EXPECT_NEAR(w, -1e-16 * w_host[0], 1e-29);
}

TEST(LocalFitPanels, OwnerOnlyRhsAcrossCoefficientPanels)
{
    using namespace rirs::linear;
    const Parallel::ParaWorld world = Parallel::ParaWorld::make_mpi("test", MPI_COMM_WORLD);
    constexpr size_t panel = 1u << 20;
    rirs::LinearLayout layout;
    layout.c_offsets = {0, 3, panel + 2, panel + 5};
    layout.c_total = layout.c_offsets.back();
    for (int b = 0; b < 3; ++b)
        if (b % 2 % world.size() == world.rank()) layout.local_blocks.push_back(b);

    rirs::Row rhs;
    CoefficientPanels::reduce_y(layout, MPI_COMM_WORLD, [&](size_t start, size_t length, double* dst) {
        for (size_t i = 0; i < length; ++i) dst[i] = world.rank() == 0 ? double(start + i) : 0.;
    }, rhs);
    size_t expected = 0;
    for (int b : layout.local_blocks)
    {
        EXPECT_EQ(rhs.at(expected), layout.c_offsets[b]);
        expected += layout.c_offsets[b + 1] - layout.c_offsets[b];
        EXPECT_EQ(rhs.at(expected - 1), layout.c_offsets[b + 1] - 1);
    }
    EXPECT_EQ(rhs.size(), expected);
    NodeValues published;
    CoefficientPanels::publish(layout, MPI_COMM_WORLD, rhs, published);
    ASSERT_EQ(published.size(), layout.c_total);
    for (size_t i : {size_t(0), size_t(2), size_t(3), panel - 1, panel, panel + 1, panel + 2, panel + 4})
        EXPECT_DOUBLE_EQ(published.data()[i], i);
}

} // namespace

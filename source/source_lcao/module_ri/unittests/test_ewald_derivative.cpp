#include "../ewald_vq.hpp"
#include "source_base/parallel_global.h"
#include <algorithm>
#include <array>
#include <cmath>
#include <complex>
#include <gtest/gtest.h>
#include <iostream>
#include <map>
#include <string>
#include <vector>

int world_rank;
int world_size;

class EwaldDerivativeTest : public testing::Test
{
  protected:
    using Vec = ModuleBase::Vector3<double>;
    using Tensor = RI::Tensor<double>;
    using Complex = std::complex<double>;
    using Q = RI::Tensor<Complex>;
    template <class T>
    using Blocks = std::map<int, std::map<std::pair<int, std::array<int, 3>>, T>>;
    template <class T>
    using Waves = std::map<int, std::map<std::pair<int, std::array<int, 1>>, T>>;
    template <class T>
    using Gradient = std::array<T, 3>;

    UnitCell cell;
    Ewald_Vq<double> e;
    const double chi = 2.3;
    const double h = 1e-5;
    const Vec offset{0.21, -0.14, 0.17};

    void SetUp() override
    {
        cell.lat0 = 5;
        cell.tpiba = ModuleBase::TWO_PI / cell.lat0;
        cell.omega = 125;
        cell.latvec.Identity();
        cell.G.Identity();
        cell.ntype = 2;
        cell.nat = 2;
        cell.iat2it = {0, 1};
        cell.iat2ia = {0, 0};
        cell.atoms = new Atom[2];
        cell.set_atom_flag = true;
        e.kvec_c = {{0, 0, 0}, {1.0 / 3, 0, 0}, {-1.0 / 3, 0, 0}};
        e.nks0 = 3;
        e.gaussian_abfs.init(cell, 5, e.kvec_c, cell.G, 1.0);
        ORB_gaunt_table table;
        table.init_Gaunt_CH(2);
        table.init_Gaunt(2);
        e.gaunt.create(9, 9, 25);
        e.gaunt = table.Gaunt_Coefficients;
        e.coulomb_param[Conv_Coulomb_Pot_K::Coulomb_Type::Fock] = {{{"alpha", "1"}}};
        e.g_abfs.resize(2);
        for (int i = 0; i < 2; ++i)
        {
            cell.atoms[i].tau.resize(1);
            cell.atoms[i].na = 1;
            e.g_abfs[i].resize(i + 2);
            for (std::vector<Numerical_Orbital_Lm> &shell : e.g_abfs[i])
            {
                shell.resize(1);
            }
            for (int n = -1; n <= 1; ++n)
            {
                e.list_A1_pair_R.push_back({i, {n, 0, 0}});
                e.list_A1_pair_k.push_back({i, {n}});
            }
        }
        e.g_abfs_ccp = e.g_abfs;
        e.index_abfs = ModuleBase::Element_Basis_Index::construct_index(
            ModuleBase::Element_Basis_Index::construct_range(e.g_abfs));
        e.cv.index_abfs = e.index_abfs;
        e.multipole = {{{1}, {0.8}}, {{1.2}, {0.9}, {0.7}}};
        e.s_second_moment = {{1}, {1}};
        e.ccp_rmesh_times = 1;
        e.cv.abfs_ccp_rcut = e.cv.lcaos_rcut = e.cv.abfs_rcut = {5, 5};
        e.lcaos_rcut = e.g_lcaos_rcut = e.g_abfs_ccp_rcut = {5, 5};
        e.list_A0_pair_R = e.list_A0_pair_R_period = e.list_A0_pair_k = {0, 1};
        e.list_A1_pair_R_period = e.list_A1_pair_R;
        distribute(false);
    }

    void distribute(bool parallel)
    {
        e.mpi_comm = parallel ? MPI_COMM_WORLD : MPI_COMM_SELF;
        e.list_A0 = e.list_A0_k = {0, 1};
        e.list_A1.clear();
        e.list_A1_k.clear();
        for (int j = 0; j < 6; ++j)
        {
            if (!parallel || j % world_size == world_rank)
            {
                e.list_A1.push_back(e.list_A1_pair_R[j]);
                e.list_A1_k.push_back(e.list_A1_pair_k[j]);
            }
        }
    }

    Blocks<Tensor> v;
    Blocks<Gradient<Tensor>> dv;

    // Supply smooth radial integrals through the normal LRI cache. The two
    // different widths leave a nonzero short-range residual after subtraction.
    void prepare(Vec delta, Vec origin)
    {
        cell.atoms[0].tau[0] = origin;
        cell.atoms[1].tau[0] = origin + delta;
        v.clear();
        dv.clear();
        for (int i : e.list_A0)
        {
            for (const Blocks<Tensor>::mapped_type::key_type &key : e.list_A1)
            {
                const int j = key.first;
                const Vec r = cell.atoms[j].tau[0] - cell.atoms[i].tau[0] +
                              (RI_Util::array3_to_Vector3(key.second) * cell.latvec);
                for (double width : {0.1, 0.2})
                {
                    Tensor &value = width == 0.1 ? v[i][key] : e.cv.Vws[i][j][r];
                    Gradient<Tensor> &grad = width == 0.1 ? dv[i][key] : e.cv.dVws[i][j][r];
                    const size_t rows = e.index_abfs[i].count_size;
                    const size_t cols = e.index_abfs[j].count_size;
                    value = Tensor({rows, cols});
                    for (Tensor &g : grad)
                    {
                        g = Tensor({rows, cols});
                    }
                    for (size_t a = 0; a < rows; ++a)
                    {
                        for (size_t b = 0; b < cols; ++b)
                        {
                            value(a, b) = std::exp(-width * cell.lat0 * cell.lat0 * (r * r)) / (1 + a + b);
                            for (int d = 0; d < 3; ++d)
                            {
                                grad[d](a, b) = -2 * width * cell.lat0 * r[d] * value(a, b);
                            }
                        }
                    }
                }
            }
        }
    }

    struct Values
    {
        Blocks<Tensor> residual;
        Waves<Q> gaussian;
        Waves<Q> full;
        Blocks<Tensor> inverse;
    };

    Values evaluate(Vec delta, Vec origin)
    {
        prepare(delta, origin);
        return {e.cal_Vs_minus_gauss(cell, e.list_A0, e.list_A1, v),
            e.cal_Vq_gauss(cell, e.list_A0_k, e.list_A1_k, chi, 1), e.cal_Vq(cell, chi, v), e.cal_Vs(cell, chi, v)};
    }

    std::map<std::string, double> errors;

    void near(const std::string &name, Complex x, Complex y)
    {
        const double error = std::abs(x - y);
        ASSERT_TRUE(std::isfinite(error));
        errors[name] = std::max(errors[name], error);
    }

    template <class G, class V>
    void compare(
        const std::string &name,
        const G &gradient,
        const V &plus,
        const V &minus,
        int d)
    {
        for (int i = 0; i < 2; ++i)
        {
            ASSERT_EQ(gradient.at(i).size(), 6);
            for (const typename G::mapped_type::value_type &entry : gradient.at(i))
            {
                const typename G::mapped_type::key_type &key = entry.first;
                if (key.first == i)
                {
                    continue;
                }
                const typename V::mapped_type::mapped_type &g = entry.second[d];
                const typename V::mapped_type::mapped_type &p = plus.at(i).at(key);
                const typename V::mapped_type::mapped_type &m = minus.at(i).at(key);
                ASSERT_EQ(g.shape[0], i == 0 ? 4 : 9);
                ASSERT_EQ(g.shape[1], i == 0 ? 9 : 4);
                for (size_t a = 0; a < g.shape[0]; ++a)
                {
                    for (size_t b = 0; b < g.shape[1]; ++b)
                    {
                        // Moving atom 1 increases R01 and decreases R10.
                        near(name, g(a, b), (p(a, b) - m(a, b)) / (i == 0 ? 2 * h : -2 * h));
                    }
                }
            }
        }
    }

    void check();
};

TEST_F(EwaldDerivativeTest, OrderedBlocks) { check(); }

void EwaldDerivativeTest::check()
{
    prepare(offset, {});
    Blocks<Gradient<Tensor>> raw = dv;
    Blocks<Gradient<Tensor>> residual = e.cal_dVs_minus_gauss(cell, e.list_A0, e.list_A1, raw);
    Waves<Gradient<Q>> gaussian = e.cal_dVq_gauss(cell, e.list_A0_k, e.list_A1_k, chi, 1);
    raw = dv;
    Waves<Gradient<Q>> full = e.cal_dVq(cell, chi, raw);
    Blocks<Gradient<Tensor>> inverse = e.cal_dVs(cell, chi, dv);
    Values values = evaluate(offset, {});
    const Values translated = evaluate(offset, {0.15, 0.06, -0.13});
    for (int d = 0; d < 3; ++d)
    {
        Vec step{};
        step[d] = h / cell.lat0;
        const Values plus = evaluate(offset + step, {});
        const Values minus = evaluate(offset - step, {});
        compare("residual", residual, plus.residual, minus.residual, d);
        compare("gaussian", gaussian, plus.gaussian, minus.gaussian, d);
        compare("full", full, plus.full, minus.full, d);
        compare("inverse", inverse, plus.inverse, minus.inverse, d);
        for (int k = 0; k < 3; ++k)
        {
            const Gradient<Q> g = e.gaussian_abfs.get_dVq(1, 2, k, chi, -offset, e.gaunt);
            const Q p = e.gaussian_abfs.get_Vq(1, 2, k, chi, -offset + step, e.gaunt);
            const Q m = e.gaussian_abfs.get_Vq(1, 2, k, chi, -offset - step, e.gaunt);
            const Gradient<Q> zero = e.gaussian_abfs.get_dVq(2, 2, k, chi, {}, e.gaunt);
            for (int a = 0; a < 9; ++a)
            {
                for (int b = 0; b < 9; ++b)
                {
                    near("tau0", gaussian.at(1).at({1, {k - 1}})[d](a, b), zero[d](a, b));
                    if (a < 4)
                    {
                        near("direct", g[d](a, b), (p(a, b) - m(a, b)) / (2 * h));
                        near("sign", gaussian.at(0).at({1, {k - 1}})[d](a, b), -g[d](a, b));
                    }
                }
            }
        }
    }
    EXPECT_GT(std::abs(full.at(0).at({1, {1}})[0](0, 1).imag()), 1e-7);
    EXPECT_GT(std::abs(full.at(0).at({1, {0}})[1](2, 5).real()), 1e-7);
    distribute(true);
    prepare(offset, {});
    raw = dv;
    const Waves<Gradient<Q>> distributed = e.cal_dVq(cell, chi, raw);
    const Blocks<Gradient<Tensor>> real = e.cal_dVs(cell, chi, dv);
    const Values distributed_values = evaluate(offset, {});
    for (int k = 0; k < 3; ++k)
    {
        for (int i = 0; i < 2; ++i)
        {
            const int j = 1 - i;
            const Waves<Q>::mapped_type::key_type key = std::make_pair(j, std::array<int, 1>{k});
            const Waves<Q>::mapped_type::key_type reverse = std::make_pair(i, std::array<int, 1>{k});
            const Blocks<Tensor>::mapped_type::key_type r = std::make_pair(j, std::array<int, 3>{k - 1, 0, 0});
            const Q &block = values.full.at(i).at(key);
            const Gradient<Q> &grad = full.at(i).at(key);
            ASSERT_EQ(block.shape[0], i == 0 ? 4 : 9);
            ASSERT_EQ(block.shape[1], i == 0 ? 9 : 4);
            for (size_t a = 0; a < block.shape[0]; ++a)
            {
                for (size_t b = 0; b < block.shape[1]; ++b)
                {
                    near("translation", block(a, b), translated.full.at(i).at(key)(a, b));
                    near("mpi V", block(a, b), distributed_values.full.at(i).at(key)(a, b));
                    near("Hermitian", block(a, b), std::conj(values.full.at(j).at(reverse)(b, a)));
                    for (int d = 0; d < 3; ++d)
                    {
                        near("anti-Hermitian", grad[d](a, b), -std::conj(full.at(j).at(reverse)[d](b, a)));
                        near("mpi dVq", grad[d](a, b), distributed.at(i).at(key)[d](a, b));
                        near("mpi dVs", inverse.at(i).at(r)[d](a, b), real.at(i).at(r)[d](a, b));
                    }
                }
            }
        }
    }
    for (const std::map<std::string, double>::value_type &error : errors)
    {
        std::cout << error.first << " max error " << error.second << std::endl;
        EXPECT_LT(error.second, 1e-8) << error.first;
    }
}

int main(int argc, char **argv)
{
    int processes = 1;
    int threads = 1;
    int rank = 0;
    Parallel_Global::read_pal_param(argc, argv, processes, threads, rank);
    world_rank = rank;
    world_size = processes;
    POOL_WORLD = MPI_COMM_NULL;
    KP_WORLD = MPI_COMM_NULL;
    INT_BGROUP = MPI_COMM_NULL;
    BP_WORLD = MPI_COMM_NULL;
    GRID_WORLD = MPI_COMM_NULL;
    DIAG_WORLD = MPI_COMM_NULL;
    ::testing::InitGoogleTest(&argc, argv);
    const int result = RUN_ALL_TESTS();
    Parallel_Global::finalize_mpi();
    return result;
}

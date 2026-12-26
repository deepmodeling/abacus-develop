#include "../exx_lri.h"
#include "../exx_workspace.h"
#include "source_base/parallel_global.h"
#include <RI/physics/Exx.h>
#include <gtest/gtest.h>

#include <algorithm>
#include <array>
#include <complex>
#include <map>
#include <memory>
#include <stdexcept>
#include <string>
#include <unordered_map>
#include <utility>

#ifdef __GPU_RI
#include "source_cell/atom_spec.h"
#include "source_cell/klist.h"
#include "source_cell/unitcell.h"
#include <cuda_runtime_api.h>
#endif

namespace
{
using Cell = std::array<int, 3>;
using Pair = std::pair<int, Cell>;

template<typename T>
using TensorRow = std::map<Pair, RI::Tensor<T>>;

template<typename T>
using TensorMap = std::map<int, TensorRow<T>>;

template<typename T>
using TensorPacks = std::map<std::string, TensorMap<T>>;

template<typename T>
using DataPool = std::map<std::string, RI::Data_Pack<int, Cell, T>>;

using LabelBindings = std::unordered_map<RI::Label::ab, std::string>;

template<typename T>
TensorMap<T> copy_blocks(const TensorMap<T>& tensors)
{
    TensorMap<T> copy;
    for (const typename TensorMap<T>::value_type& atom : tensors)
    {
        for (const typename TensorRow<T>::value_type& block : atom.second)
        {
            copy[atom.first][block.first] = block.second.copy();
        }
    }
    return copy;
}

template<typename T>
TensorPacks<T> copy_packs(const RI::Exx<int, int, 3, T>& engine)
{
    TensorPacks<T> packs;
    for (const typename DataPool<T>::value_type& pack : engine.lri.data_pool)
    {
        packs.emplace(pack.first, copy_blocks(pack.second.Ds_ab));
    }
    return packs;
}

template<typename T>
void expect_blocks_near(const TensorMap<T>& actual, const TensorMap<T>& expected, const double tolerance)
{
    ASSERT_EQ(actual.size(), expected.size());
    for (const typename TensorMap<T>::value_type& atom : expected)
    {
        const typename TensorMap<T>::const_iterator actual_atom = actual.find(atom.first);
        ASSERT_NE(actual_atom, actual.end());
        ASSERT_EQ(actual_atom->second.size(), atom.second.size());
        for (const typename TensorRow<T>::value_type& block : atom.second)
        {
            const typename TensorRow<T>::const_iterator actual_block = actual_atom->second.find(block.first);
            ASSERT_NE(actual_block, actual_atom->second.end());
            const RI::Tensor<T>& observed = actual_block->second;
            const RI::Tensor<T>& reference = block.second;
            ASSERT_EQ(observed.shape.size(), reference.shape.size());
            const bool same_shape = std::equal(observed.shape.begin(), observed.shape.end(), reference.shape.begin());
            ASSERT_TRUE(same_shape);
            const std::size_t size = reference.shape.get_shape_all();
            for (std::size_t index = 0; index < size; ++index)
            {
                const double error = std::abs(observed.ptr()[index] - reference.ptr()[index]);
                EXPECT_NEAR(error, 0.0, tolerance) << "atom " << atom.first << " neighbor " << block.first.first
                                                   << " element " << index;
            }
        }
    }
}

template<typename T>
void expect_packs_unchanged(const RI::Exx<int, int, 3, T>& engine,
                            const TensorPacks<T>& snapshot)
{
    ASSERT_EQ(engine.lri.data_pool.size(), snapshot.size());
    for (const typename TensorPacks<T>::value_type& pack : snapshot)
    {
        SCOPED_TRACE(pack.first);
        const typename DataPool<T>::const_iterator current = engine.lri.data_pool.find(pack.first);
        ASSERT_NE(current, engine.lri.data_pool.end());
        expect_blocks_near(current->second.Ds_ab, pack.second, 0.0);
    }
}

template<typename T>
void check_workspace()
{
    using Engine = RI::Exx<int, int, 3, T>;
    Engine ks;
    Engine lr;
    const std::map<int, std::array<double, 3>> positions{{0, {0.0, 0.0, 0.0}}};
    const std::array<std::array<double, 3>, 3> lattice{{{1.0, 0.0, 0.0},
                                                     {0.0, 1.0, 0.0},
                                                     {0.0, 0.0, 1.0}}};
    const Cell period{1, 1, 1};
    ks.set_parallel(MPI_COMM_WORLD, positions, lattice, period);
    lr.set_parallel(MPI_COMM_WORLD, positions, lattice, period);
    RI::Tensor<T> c({1, 1, 1});
    RI::Tensor<T> v({1, 1});
    c.ptr()[0] = T(2.0);
    v.ptr()[0] = T(3.0);
    const Pair pair{0, {0, 0, 0}};
    const TensorMap<T> cs{{0, {{pair, c}}}};
    const TensorMap<T> vs{{0, {{pair, v}}}};
    ks.set_Cs(cs, 0.0);
    ks.set_Vs(vs, 0.0);
    const std::array<TensorMap<T>, 3> dcs{{cs, cs, cs}};
    const std::array<TensorMap<T>, 3> dvs{{vs, vs, vs}};
    ks.set_dCs(dcs, 0.0);
    ks.set_dVs(dvs, 0.0);
    const std::array<std::array<TensorMap<T>, 3>, 3> dcrs{{dcs, dcs, dcs}};
    const std::array<std::array<TensorMap<T>, 3>, 3> dvrs{{dvs, dvs, dvs}};
    ks.set_dCRs(dcrs, 0.0);
    ks.set_dVRs(dvrs, 0.0);
    ks.set_Ds(vs, 0.0, "0");
    ks.set_Ds(vs, 0.0, "1");
    const std::array<std::string, 3> gs_names{{"", "", "1"}};
    ks.cal_Hs(gs_names);
    const TensorMap<T> gs_hs = copy_blocks(ks.Hs);
    const TensorPacks<T> original_packs = copy_packs(ks);
    const LabelBindings gs_bindings = ks.lri.data_ab_name;
    const T gs_energy = ks.energy;
    share_exx_geometry(ks, lr);
    EXPECT_NE(ks.lri.parallel.get(), lr.lri.parallel.get());
    EXPECT_NE(ks.lri.filter_atom.get(), lr.lri.filter_atom.get());
    EXPECT_FALSE(lr.flag_finish.Ds);
    EXPECT_TRUE(lr.Hs.empty());
    EXPECT_EQ(lr.lri.data_pool.count("Ds_0"), 0);
    EXPECT_EQ(lr.lri.data_pool.count("Ds_1"), 0);
    EXPECT_EQ(lr.lri.data_pool.size(), 26);
    for (const std::pair<const std::string, RI::Data_Pack<int, Cell, T>>& pack : lr.lri.data_pool)
    {
        for (const auto& atom : pack.second.Ds_ab)
        {
            for (const auto& entry : atom.second)
            {
                const RI::Tensor<T>& original = ks.lri.data_pool.at(pack.first).Ds_ab.at(atom.first).at(entry.first);
                EXPECT_EQ(original.ptr(), entry.second.ptr());
            }
        }
    }
    // Exercise the operations that previously replaced the KS density and Hamiltonian.
    RI::Tensor<T> response({1, 1});
    response.ptr()[0] = T(0.5);
    const TensorMap<T> dx{{0, {{pair, response}}}};
    lr.set_Ds(dx, 0.0);
    lr.cal_Hs();
    lr.cal_force();
    EXPECT_EQ(ks.lri.data_ab_name, gs_bindings);
    EXPECT_EQ(ks.energy, gs_energy);
    expect_packs_unchanged(ks, original_packs);
    expect_blocks_near(ks.Hs, gs_hs, 0.0);
    EXPECT_EQ(c.ptr()[0], T(2.0));
    EXPECT_EQ(v.ptr()[0], T(3.0));
    // A new ionic-step workspace must see the newly prepared geometry, not old packs.
    RI::Tensor<T> next_c({1, 1, 1});
    next_c.ptr()[0] = T(4.0);
    const TensorMap<T> next_cs{{0, {{pair, next_c}}}};
    ks.set_Cs(next_cs, 0.0);
    Engine next_lr;
    next_lr.set_parallel(MPI_COMM_WORLD, positions, lattice, period);
    share_exx_geometry(ks, next_lr);
    for (const auto& atom : next_lr.lri.data_pool.at("Cs_").Ds_ab)
    {
        for (const auto& entry : atom.second)
        {
            const RI::Tensor<T>& updated = ks.lri.data_pool.at("Cs_").Ds_ab.at(atom.first).at(entry.first);
            const RI::Tensor<T>& previous = lr.lri.data_pool.at("Cs_").Ds_ab.at(atom.first).at(entry.first);
            EXPECT_EQ(entry.second.ptr()[0], updated.ptr()[0]);
            EXPECT_NE(entry.second.ptr()[0], previous.ptr()[0]);
        }
    }
}

#ifdef __GPU_RI
using ExxScalar = std::complex<double>;
constexpr int num_atoms = 2;
const Cell period{1, 1, 1};
using PositionMap = std::map<int, std::array<double, 3>>;
const PositionMap positions{{0, {0.0, 0.0, 0.0}}, {1, {0.3, 0.2, 0.1}}};
const std::array<std::array<double, 3>, 3> lattice{{{1.0, 0.0, 0.0}, {0.0, 1.0, 0.0}, {0.0, 0.0, 1.0}}};

TensorMap<ExxScalar> sample_blocks(const RI::Shape_Vector& shape, const double real_scale, const double imag_scale)
{
    TensorMap<ExxScalar> blocks;
    const std::size_t size = shape.get_shape_all();
    for (int atom = 0; atom < num_atoms; ++atom)
    {
        for (int neighbor = 0; neighbor < num_atoms; ++neighbor)
        {
            const Pair key{neighbor, {0, 0, 0}};
            RI::Tensor<ExxScalar> block(shape);
            for (std::size_t index = 0; index < size; ++index)
            {
                const double re = real_scale * (1.0 + atom + 2.0 * neighbor + index);
                const double im = imag_scale * (1.0 + 2.0 * atom - neighbor + index);
                block.ptr()[index] = ExxScalar(re, im);
            }
            blocks[atom].emplace(key, std::move(block));
        }
    }
    return blocks;
}
#endif
}

TEST(ExxLRWorkspace, RealGeometryAndElectronicIsolation)
{
    check_workspace<double>();
}
TEST(ExxLRWorkspace, ComplexGeometryAndElectronicIsolation)
{
    check_workspace<std::complex<double>>();
}

#ifdef __GPU_RI
class ExxLRWorkspaceTest : public ::testing::Test
{
  protected:
    static void init_ground_state(Exx_LRI<ExxScalar>& ground_state)
    {
        // Match the packed C blocks (one s auxiliary function and two AOs per atom)
        // so the LR workspace can reproduce the ground-state distribution.
        ground_state.abfs.resize(1);
        ground_state.abfs[0].resize(1);
        ground_state.abfs[0][0].resize(1);
        ground_state.mpi_comm = MPI_COMM_SELF;
        ground_state.get().set_parallel(MPI_COMM_SELF, positions, lattice, period);
    }
};

TEST_F(ExxLRWorkspaceTest, ComplexGpuHamiltonianAndForceMatchCpu)
{
    int device_count = 0;
    const cudaError_t status = cudaGetDeviceCount(&device_count);
    if (status == cudaErrorNoDevice || status == cudaErrorInsufficientDriver || (status == cudaSuccess && device_count == 0))
    {
        GTEST_SKIP() << "CUDA GPU unavailable";
    }
    ASSERT_EQ(status, cudaSuccess) << cudaGetErrorString(status);

    Atom species;
    species.na = num_atoms;
    species.nw = 2;
    for (const PositionMap::value_type& atom : positions)
    {
        const std::array<double, 3>& tau = atom.second;
        species.tau.emplace_back(tau[0], tau[1], tau[2]);
    }
    UnitCell ucell;
    ucell.nat = num_atoms;
    ucell.ntype = 1;
    ucell.atoms = &species;
    ucell.iat2it = {0, 0};
    ucell.iat2ia = {0, 1};
    ucell.a1 = {1.0, 0.0, 0.0};
    ucell.a2 = {0.0, 1.0, 0.0};
    ucell.a3 = {0.0, 0.0, 1.0};
    K_Vectors kv;
    std::copy(period.begin(), period.end(), kv.nmp);

    const Exx_Info_RI info{};
    Exx_LRI<ExxScalar> ground_state(info);
    init_ground_state(ground_state);
    RI::Exx<int, int, 3, ExxScalar>& ks = ground_state.get();
    const RI::Shape_Vector c_shape{1, 2, 2};
    const RI::Shape_Vector v_shape{1, 1};
    const RI::Shape_Vector density_shape{2, 2};
    const TensorMap<ExxScalar> cs = sample_blocks(c_shape, 0.13, 0.0);
    const TensorMap<ExxScalar> vs = sample_blocks(v_shape, 0.42, 0.0);
    const std::array<TensorMap<ExxScalar>, 3> dcs{{sample_blocks(c_shape, 0.02, 0.0),
                                                 sample_blocks(c_shape, -0.03, 0.0),
                                                 sample_blocks(c_shape, 0.06, 0.0)}};
    const std::array<TensorMap<ExxScalar>, 3> dvs{{sample_blocks(v_shape, 0.05, 0.0),
                                                 sample_blocks(v_shape, 0.08, 0.0),
                                                 sample_blocks(v_shape, -0.11, 0.0)}};
    const TensorMap<ExxScalar> ground_density = sample_blocks(density_shape, 0.09, 0.0);
    ks.set_Cs(cs, 0.0);
    ks.set_Vs(vs, 0.0);
    ks.set_dCs(dcs, 0.0);
    ks.set_dVs(dvs, 0.0);
    ks.set_Ds(ground_density, 0.0, "ks");
    const std::array<std::string, 3> hs_names{{"", "", "ks"}};
    const std::array<std::string, 5> force_names{{"", "", "ks", "", ""}};
    ks.cal_Hs(hs_names);
    ks.cal_force(force_names);
    const TensorPacks<ExxScalar> gs_packs = copy_packs(ks);
    const LabelBindings gs_bindings = ks.lri.data_ab_name;
    const TensorMap<ExxScalar> gs_density = copy_blocks(ks.post_2D.saves.at("Ds_ks"));
    const TensorMap<ExxScalar> gs_hs = copy_blocks(ks.Hs);
    const std::array<std::map<int, ExxScalar>, 3> gs_force = ks.force;
    const ExxScalar gs_energy = ks.energy;

    const bool use_cpu = false;
    const bool use_gpu = true;
    const std::shared_ptr<Exx_LRI<ExxScalar>> cpu_workspace = ground_state.make_lr_workspace(ucell, kv, use_cpu);
    const std::shared_ptr<Exx_LRI<ExxScalar>> gpu_workspace = ground_state.make_lr_workspace(ucell, kv, use_gpu);
    RI::Exx<int, int, 3, ExxScalar>& cpu = cpu_workspace->get();
    RI::Exx<int, int, 3, ExxScalar>& gpu = gpu_workspace->get();
    ASSERT_EQ(cpu.lri.cal_mode, RI::LRI_Cal_Mode::CPU);
    ASSERT_EQ(gpu.lri.cal_mode, RI::LRI_Cal_Mode::GPU);
    EXPECT_EQ(gpu.lri.data_pool.count("Ds_ks"), 0);
    EXPECT_TRUE(gpu.Hs.empty());

    // Unequal atom-pair blocks and imaginary entries distinguish D from its transpose and adjoint.
    const TensorMap<ExxScalar> response = sample_blocks(density_shape, -0.12, 0.07);
    cpu.set_Ds(response, 0.0);
    gpu.set_Ds(response, 0.0);
    cpu.cal_Hs();
    gpu.cal_Hs();
    cpu.cal_force();
    gpu.cal_force();

    const double tolerance = 1.0e-10;
    const Pair neighbor{1, {0, 0, 0}};
    const double imag_hs = std::abs(cpu.Hs.at(0).at(neighbor).ptr()[0].imag());
    EXPECT_GT(imag_hs, tolerance);
    expect_blocks_near(gpu.Hs, cpu.Hs, tolerance);
    double max_force = 0.0;
    for (std::size_t axis = 0; axis < cpu.force.size(); ++axis)
    {
        ASSERT_EQ(cpu.force[axis].size(), num_atoms);
        ASSERT_EQ(gpu.force[axis].size(), cpu.force[axis].size());
        for (const std::pair<const int, ExxScalar>& atom : cpu.force[axis])
        {
            const double error = std::abs(gpu.force[axis].at(atom.first) - atom.second);
            EXPECT_NEAR(error, 0.0, tolerance) << "axis " << axis << " atom " << atom.first;
            const double magnitude = std::abs(atom.second);
            max_force = std::max(max_force, magnitude);
        }
    }
    EXPECT_GT(max_force, tolerance);

    EXPECT_EQ(ks.lri.cal_mode, RI::LRI_Cal_Mode::CPU);
    EXPECT_EQ(ks.lri.data_ab_name, gs_bindings);
    EXPECT_EQ(ks.post_2D.saves.size(), 1);
    EXPECT_EQ(ks.force, gs_force);
    EXPECT_EQ(ks.energy, gs_energy);
    expect_packs_unchanged(ks, gs_packs);
    expect_blocks_near(ks.post_2D.saves.at("Ds_ks"), gs_density, 0.0);
    expect_blocks_near(ks.Hs, gs_hs, 0.0);
}
#else
TEST(ExxLRWorkspace, LrBackendRejectsGpuWithoutLibRiGpu)
{
    const Exx_Info_RI info{};
    Exx_LRI<double> workspace(info);
    const bool use_cpu = false;
    const bool use_gpu = true;
    EXPECT_NO_THROW(workspace.configure_lr_contractions(use_cpu));
    EXPECT_THROW(workspace.configure_lr_contractions(use_gpu), std::invalid_argument);
}
#endif

int main(int argc, char** argv)
{
    int processes = 1;
    int threads = 1;
    int rank = 0;
    Parallel_Global::read_pal_param(argc, argv, processes, threads, rank);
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

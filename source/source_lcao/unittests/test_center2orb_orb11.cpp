#include "shared_radial_tables_test.h"
#include "source_base/module_device/device.h"
#include "source_base/parallel_comm.h"
#include "source_base/parallel_global.h"
#include <algorithm>

namespace
{
void compare_orb11(const bool require_shared, const bool use_gpu)
{
#ifdef __CUDA
    if (use_gpu)
    {
        int available = base_device::information::probe_gpu_availability();
        Parallel_Reduce::reduce_min(available);
        ASSERT_EQ(available, 1) << "The CUDA shared-table test requires a GPU";
    }
#endif
#ifdef __MPI
    const Parallel_Common::SharedMemoryContext sharing(MPI_COMM_WORLD);
#else
    const Parallel_Common::SharedMemoryContext sharing;
#endif
    ORB_gaunt_table gaunt;
    gaunt.init_Gaunt_CH(4);
    gaunt.init_Gaunt(4);
    ModuleBase::Sph_Bessel_Recursive::D2 bessel;
    bessel.set_dx(0.001);
    bessel.cal_jlx(7, 405, 65);
    const ModuleBase::Vector3<double> origin(0.0, 0.0, 0.0);
    for (int cycle = 0; cycle < 2; ++cycle)
    {
        SCOPED_TRACE(cycle);
        const std::vector<Numerical_Orbital_Lm> basis = SharedRadialTablesTest::make_basis(cycle);
        std::vector<std::pair<int, int>> pairs{{0, 1}, {2, 3}, {4, 3}, {5, 5}};
        if (cycle == 1)
        {
            std::reverse(pairs.begin(), pairs.end());
        }
        std::vector<std::unique_ptr<Center2_Orb::Orb11>> scalar;
        std::vector<std::unique_ptr<Center2_Orb::Orb11>> private_tables;
        std::vector<std::unique_ptr<Center2_Orb::Orb11>> shared_tables;
        std::vector<Center2_Orb::Orb11 *> private_tasks;
        std::vector<Center2_Orb::Orb11 *> shared_tasks;
        for (const std::pair<int, int> &pair : pairs)
        {
            const Numerical_Orbital_Lm &left = basis[pair.first];
            const Numerical_Orbital_Lm &right = basis[pair.second];
            scalar.emplace_back(new Center2_Orb::Orb11(left, right, &bessel, gaunt));
            private_tables.emplace_back(new Center2_Orb::Orb11(left, right, &bessel, gaunt));
            shared_tables.emplace_back(new Center2_Orb::Orb11(left, right, &bessel, gaunt));
            scalar.back()->init_radial_table();
            private_tasks.push_back(private_tables.back().get());
            shared_tasks.push_back(shared_tables.back().get());
        }
        Center2_Orb::Orb11::init_radial_table(private_tasks, false);
        Center2_Orb::Orb11::init_radial_table(shared_tasks, use_gpu, sharing);
        const bool private_ok = SharedRadialTablesTest::storage_matches(private_tables, false);
        const bool shared_ok = SharedRadialTablesTest::storage_matches(shared_tables, require_shared);
        ASSERT_TRUE(private_ok);
        ASSERT_TRUE(shared_ok) << "Check actual orbital owners; fallback cannot satisfy a shared test";
        for (std::size_t i = 0; i < pairs.size(); ++i)
        {
            SCOPED_TRACE(i);
            const Numerical_Orbital_Lm &left = basis[pairs[i].first];
            const Numerical_Orbital_Lm &right = basis[pairs[i].second];
            const double cutoff = left.getRcut() + right.getRcut();
            const int ma_count = 2 * left.getL() + 1;
            const int mb_count = 2 * right.getL() + 1;
            const std::vector<ModuleBase::Vector3<double>> points = SharedRadialTablesTest::positions(cutoff);
            for (const ModuleBase::Vector3<double> &position : points)
            {
                const std::vector<double> shared_values = shared_tables[i]->cal_overlap(origin, position);
                const std::vector<double> private_values = private_tables[i]->cal_overlap(origin, position);
                const std::vector<ModuleBase::Vector3<double>> shared_gradients =
                    shared_tables[i]->cal_grad_overlap(origin, position);
                const std::vector<ModuleBase::Vector3<double>> private_gradients =
                    private_tables[i]->cal_grad_overlap(origin, position);
                for (int ma = 0; ma < ma_count; ++ma)
                {
                    for (int mb = 0; mb < mb_count; ++mb)
                    {
                        const int index = ma * mb_count + mb;
                        const double expected = scalar[i]->cal_overlap(origin, position, ma, mb);
                        const double shared_scalar = shared_tables[i]->cal_overlap(origin, position, ma, mb);
                        const ModuleBase::Vector3<double> gradient =
                            scalar[i]->cal_grad_overlap(origin, position, ma, mb);
                        const ModuleBase::Vector3<double> shared_gradient =
                            shared_tables[i]->cal_grad_overlap(origin, position, ma, mb);
                        SharedRadialTablesTest::compare(shared_values.at(index), expected);
                        SharedRadialTablesTest::compare(private_values.at(index), expected);
                        SharedRadialTablesTest::compare(shared_scalar, expected);
                        SharedRadialTablesTest::compare(shared_gradients.at(index), gradient);
                        SharedRadialTablesTest::compare(private_gradients.at(index), gradient);
                        SharedRadialTablesTest::compare(shared_gradient, gradient);
                    }
                }
            }
        }
        SharedRadialTablesTest::release(shared_tables);
    }
}
} // namespace

TEST_F(SharedRadialTablesTest, PrivateOrb11) { compare_orb11(false, false); }

#ifdef __MPI
TEST_F(SharedRadialTablesTest, RequiredSharedOrb11) { compare_orb11(true, false); }

#ifdef __CUDA
TEST_F(SharedRadialTablesTest, RequiredSharedGpuOrb11) { compare_orb11(true, true); }
#endif
#endif

int main(int argc, char **argv)
{
    int processes = 1;
    int rank = 0;
    int threads = 1;
    Parallel_Global::read_pal_param(argc, argv, processes, threads, rank);
#ifdef __MPI
    POOL_WORLD = MPI_COMM_NULL;
    KP_WORLD = MPI_COMM_NULL;
    INT_BGROUP = MPI_COMM_NULL;
    BP_WORLD = MPI_COMM_NULL;
    GRID_WORLD = MPI_COMM_NULL;
    DIAG_WORLD = MPI_COMM_NULL;
#endif
    testing::InitGoogleTest(&argc, argv);
    int result = RUN_ALL_TESTS();
    Parallel_Reduce::reduce_max(result);
#ifdef __MPI
    Parallel_Global::finalize_mpi();
#endif
    return result;
}

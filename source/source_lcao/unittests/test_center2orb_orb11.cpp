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
            const std::vector<ModuleBase::Vector3<double>> points = SharedRadialTablesTest::partition_positions(cutoff);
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


// The radial tables of an orbital pair are read from the table of the
// spherical Bessel functions up to Center2_Orb::get_rmesh points. The Bessel
// table that Matrix_Orbs11::init builds must be at least that long, also when
// the integer part of rmax / dr is odd.
TEST_F(SharedRadialTablesTest, BesselTableLengthCoversTheRadialTables)
{
    const double dr = 0.01;
    const int kmesh = 65;
    // An orbital with radial spacing dr. Its range is (nr - 1) * dr.
    const auto make = [dr, kmesh](const int l, const int nr) {
        std::vector<double> radial(nr);
        std::vector<double> rab(nr, dr);
        std::vector<double> values(nr);
        for (int ir = 0; ir < nr; ++ir)
        {
            const double r = ir * dr;
            const double tail = (nr - 1 - ir) * dr;
            radial[ir] = r;
            values[ir] = std::pow(r, l) * tail * tail * std::exp(-0.8 * r);
        }
        Numerical_Orbital_Lm orbital;
        orbital.set_orbital_info("X",
                                 0,
                                 l,
                                 0,
                                 nr,
                                 rab.data(),
                                 radial.data(),
                                 Numerical_Orbital_Lm::Psi_Type::Psi,
                                 values.data(),
                                 kmesh,
                                 0.1,
                                 dr,
                                 false,
                                 true,
                                 true);
        return orbital;
    };
    const Numerical_Orbital_Lm a = make(0, 152); // range 1.51
    const Numerical_Orbital_Lm b = make(1, 151); // range 1.50
    const double rmax = a.getRcut() + b.getRcut();
    // In this case the table used to be one point shorter than the radial tables.
    ASSERT_EQ(static_cast<int>(rmax / dr) % 2, 1) << "The test needs an odd number of radial steps in rmax";
    const int needed = Center2_Orb::get_rmesh(a.getRcut(), b.getRcut(), dr);
    int former_length = static_cast<int>(rmax / dr) + 4;
    former_length += 1 - former_length % 2;
    EXPECT_LT(former_length, needed);
    const int length = Center2_Orb::get_bessel_table_length(rmax, dr);
    EXPECT_GE(length, needed);

    // The radial tables are the same whether the Bessel table has exactly
    // this length or a few points more.
    ORB_gaunt_table gaunt;
    gaunt.init_Gaunt_CH(4);
    gaunt.init_Gaunt(4);
    ModuleBase::Sph_Bessel_Recursive::D2 bessel;
    bessel.set_dx(dr * a.getDk());
    bessel.cal_jlx(3, length, kmesh);
    ModuleBase::Sph_Bessel_Recursive::D2 longer;
    longer.set_dx(dr * a.getDk());
    longer.cal_jlx(3, length + 8, kmesh);
    const std::vector<std::pair<const Numerical_Orbital_Lm*, const Numerical_Orbital_Lm*>> pairs{
        {&a, &b}, {&b, &a}, {&a, &a}, {&b, &b}};
    // Each table is allocated separately, so that its address does not change.
    std::vector<std::unique_ptr<Center2_Orb::Orb11>> tables;
    std::vector<std::unique_ptr<Center2_Orb::Orb11>> reference;
    std::vector<Center2_Orb::Orb11*> tasks;
    std::vector<Center2_Orb::Orb11*> reference_tasks;
    for (const auto& pair : pairs)
    {
        tables.emplace_back(new Center2_Orb::Orb11(*pair.first, *pair.second, &bessel, gaunt));
        reference.emplace_back(new Center2_Orb::Orb11(*pair.first, *pair.second, &longer, gaunt));
        tasks.push_back(tables.back().get());
        reference_tasks.push_back(reference.back().get());
    }
    Center2_Orb::Orb11::init_radial_table(tasks, false);
    Center2_Orb::Orb11::init_radial_table(reference_tasks, false);
    const ModuleBase::Vector3<double> origin(0.0, 0.0, 0.0);
    for (std::size_t i = 0; i < pairs.size(); ++i)
    {
        SCOPED_TRACE(i);
        const double cutoff = pairs[i].first->getRcut() + pairs[i].second->getRcut();
        for (const ModuleBase::Vector3<double>& position : SharedRadialTablesTest::positions(cutoff))
        {
            const std::vector<double> values = tables[i]->cal_overlap(origin, position);
            const std::vector<double> expected = reference[i]->cal_overlap(origin, position);
            ASSERT_EQ(values.size(), expected.size());
            for (std::size_t j = 0; j < values.size(); ++j)
            {
                SharedRadialTablesTest::compare(values.at(j), expected.at(j));
            }
        }
    }
}

TEST_F(SharedRadialTablesTest, NonDefaultDistanceStep)
{
    ORB_gaunt_table gaunt;
    gaunt.init_Gaunt_CH(2);
    gaunt.init_Gaunt(2);
    const Numerical_Orbital_Lm s = make_orbital(0, 0, 81);
    const Numerical_Orbital_Lm p = make_orbital(1, 1, 101);
    const double cutoff = s.getRcut() + p.getRcut();
    const int nk = s.getNk();
    const double dk = s.getDk();
    const ModuleBase::Vector3<double> origin(0.0, 0.0, 0.0);
    // A distance sampled at all three step sizes, independent of the AO mesh.
    const ModuleBase::Vector3<double> point(0.0, 0.0, 1.0);
    const Center2_Orb::RadialBesselTable reference_table
        = Center2_Orb::init_Table_Spherical_Bessel(1, 0.01, dk, nk, cutoff);
    Center2_Orb::Orb11 reference(s, p, reference_table, gaunt);
    reference.init_radial_table();
    const double overlap = reference.cal_overlap(origin, point, 0, 0);
    const ModuleBase::Vector3<double> gradient = reference.cal_grad_overlap(origin, point, 0, 0);
    ASSERT_GT(std::abs(overlap), 1e-6);
    ASSERT_GT(gradient.norm(), 1e-6);

    for (const double dr : {0.02, 0.005})
    {
        SCOPED_TRACE(dr);
        const Center2_Orb::RadialBesselTable bessel_table
            = Center2_Orb::init_Table_Spherical_Bessel(1, dr, dk, nk, cutoff);
        Center2_Orb::Orb11 full(s, p, bessel_table, gaunt);
        std::vector<Center2_Orb::Orb11*> batch{&full};
        Center2_Orb::Orb11::init_radial_table(batch, false);
        compare(full.cal_overlap(origin, point, 0, 0), overlap);
        compare(full.cal_grad_overlap(origin, point, 0, 0), gradient);

        const std::size_t index = static_cast<std::size_t>(point.z / dr);
        const std::set<std::size_t> stencil{index, index + 1, index + 2, index + 3};
        Center2_Orb::Orb11 selective(s, p, bessel_table, gaunt);
        selective.init_radial_table(stencil);
        compare(selective.cal_overlap(origin, point, 0, 0), overlap);
        compare(selective.cal_grad_overlap(origin, point, 0, 0), gradient);
        // Adding another Bessel table must preserve earlier references.
        reference.init_radial_table();
        compare(reference.cal_overlap(origin, point, 0, 0), overlap);
    }
}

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

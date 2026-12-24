#include "shared_radial_tables_test.h"
#include "source_base/module_device/device.h"
#include <algorithm>
#include <array>
#include <stdexcept>

namespace
{
TEST(Center2Orb21, OriginRequiresPreparedProducts)
{
    const Numerical_Orbital_Lm orbital = SharedRadialTablesTest::make_orbital(0, 0, 81);
    ORB_gaunt_table gaunt;
    gaunt.init_Gaunt_CH(0);
    gaunt.init_Gaunt(0);
    const Center2_Orb::Orb21 pair(orbital, orbital, orbital, nullptr, gaunt);
    EXPECT_THROW(pair.overlap_at_origin(), std::logic_error);
}

TEST(Center2Orb21, OriginMatchesFullTable)
{
    constexpr int bessel_lmax = 9;
    constexpr double bessel_step = 0.001;
    constexpr int radial_points = 405;
    constexpr int k_points = 65;
    constexpr int product_points = 101;
    constexpr int right_points = 81;
    ModuleBase::Sph_Bessel_Recursive::D2 bessel;
    bessel.set_dx(bessel_step);
    bessel.cal_jlx(bessel_lmax, radial_points, k_points);
    const ModuleBase::Vector3<double> origin(0.0, 0.0, 0.0);
    struct Channel
    {
        int abf_l;
        int left_l;
        int right_l;
        bool coupled;
    };
    const Channel channels[] = {
        {2, 1, 0, false}, // Below the triangle bound
        {2, 1, 1, true},  // Lower bound
        {2, 1, 2, false}, // Odd parity
        {2, 1, 3, true},  // Upper bound, right LCAO sets lmax
        {1, 2, 1, true},  // Left LCAO sets lmax
    };
    for (const Channel& channel : channels)
    {
        SCOPED_TRACE(testing::Message() << channel.abf_l << ", " << channel.left_l << ", " << channel.right_l);
        const int lcao_lmax = std::max(channel.left_l, channel.right_l);
        const int origin_lmax = std::max(channel.abf_l, lcao_lmax);
        const int full_lmax = channel.abf_l + lcao_lmax;
        ORB_gaunt_table origin_gaunt;
        origin_gaunt.init_Gaunt_CH(origin_lmax);
        origin_gaunt.init_Gaunt(origin_lmax);
        ORB_gaunt_table full_gaunt;
        full_gaunt.init_Gaunt_CH(full_lmax);
        full_gaunt.init_Gaunt(full_lmax);
        ASSERT_LT(origin_gaunt.get_Lmax_Gaunt_Coefficients(), full_gaunt.get_Lmax_Gaunt_Coefficients());

        const Numerical_Orbital_Lm abf = SharedRadialTablesTest::make_orbital(channel.abf_l, 0, product_points);
        const Numerical_Orbital_Lm left = SharedRadialTablesTest::make_orbital(channel.left_l, 1, product_points);
        const Numerical_Orbital_Lm right = SharedRadialTablesTest::make_orbital(channel.right_l, 2, right_points);
        Center2_Orb::Orb21 direct(abf, left, right, nullptr, origin_gaunt);
        Center2_Orb::Orb21 full(abf, left, right, &bessel, full_gaunt);
        Center2_Orb::Orb21::prepare_origin({&direct});
        full.init_radial_table();
        const std::vector<double> values = direct.overlap_at_origin();
        const std::vector<double> expected = full.cal_overlap(origin, origin);
        ASSERT_EQ(values.size(), expected.size());
        bool has_nonzero = false;
        for (std::size_t i = 0; i < values.size(); ++i)
        {
            EXPECT_EQ(values[i], expected[i]) << "component " << i;
            has_nonzero = has_nonzero || values[i] != 0.0;
        }
        EXPECT_EQ(has_nonzero, channel.coupled);
    }
}

void compare_orb21(const bool require_shared, const bool use_gpu)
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
        std::vector<std::array<int, 3>> pairs{{{2, 3, 2}}, {{2, 3, 3}}, {{3, 2, 1}}};
        if (cycle == 1)
        {
            std::reverse(pairs.begin(), pairs.end());
        }
        std::vector<std::unique_ptr<Center2_Orb::Orb21>> scalar;
        std::vector<std::unique_ptr<Center2_Orb::Orb21>> private_tables;
        std::vector<std::unique_ptr<Center2_Orb::Orb21>> shared_tables;
        std::vector<Center2_Orb::Orb21 *> private_tasks;
        std::vector<Center2_Orb::Orb21 *> shared_tasks;
        for (const std::array<int, 3> &pair : pairs)
        {
            const Numerical_Orbital_Lm &left = basis[pair[0]];
            const Numerical_Orbital_Lm &middle = basis[pair[1]];
            const Numerical_Orbital_Lm &right = basis[pair[2]];
            scalar.emplace_back(new Center2_Orb::Orb21(left, middle, right, &bessel, gaunt));
            private_tables.emplace_back(new Center2_Orb::Orb21(left, middle, right, &bessel, gaunt));
            shared_tables.emplace_back(new Center2_Orb::Orb21(left, middle, right, &bessel, gaunt));
            scalar.back()->init_radial_table();
            private_tasks.push_back(private_tables.back().get());
            shared_tasks.push_back(shared_tables.back().get());
        }
        Center2_Orb::Orb21::init_radial_table(private_tasks, false);
        Center2_Orb::Orb21::init_radial_table(shared_tasks, use_gpu, sharing);
        const bool private_ok = SharedRadialTablesTest::storage_matches(private_tables, false);
        const bool shared_ok = SharedRadialTablesTest::storage_matches(shared_tables, require_shared);
        ASSERT_TRUE(private_ok);
        ASSERT_TRUE(shared_ok) << "Check actual orbital owners; fallback cannot satisfy a shared test";
        for (std::size_t i = 0; i < pairs.size(); ++i)
        {
            SCOPED_TRACE(i);
            const Numerical_Orbital_Lm &left = basis[pairs[i][0]];
            const Numerical_Orbital_Lm &middle = basis[pairs[i][1]];
            const Numerical_Orbital_Lm &right = basis[pairs[i][2]];
            const double left_cutoff = left.getRcut();
            const double middle_cutoff = middle.getRcut();
            const double cutoff = std::min(left_cutoff, middle_cutoff) + right.getRcut();
            const int ma_count = 2 * left.getL() + 1;
            const int mm_count = 2 * middle.getL() + 1;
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
                    for (int mm = 0; mm < mm_count; ++mm)
                    {
                        for (int mb = 0; mb < mb_count; ++mb)
                        {
                            const int index = (ma * mm_count + mm) * mb_count + mb;
                            const double expected = scalar[i]->cal_overlap(origin, position, ma, mm, mb);
                            const double shared_scalar = shared_tables[i]->cal_overlap(origin, position, ma, mm, mb);
                            const ModuleBase::Vector3<double> gradient =
                                scalar[i]->cal_grad_overlap(origin, position, ma, mm, mb);
                            const ModuleBase::Vector3<double> shared_gradient =
                                shared_tables[i]->cal_grad_overlap(origin, position, ma, mm, mb);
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
        }
        SharedRadialTablesTest::release(shared_tables);
    }
}
} // namespace

TEST_F(SharedRadialTablesTest, PrivateOrb21) { compare_orb21(false, false); }

#ifdef __MPI
TEST_F(SharedRadialTablesTest, RequiredSharedOrb21) { compare_orb21(true, false); }

#ifdef __CUDA
TEST_F(SharedRadialTablesTest, RequiredSharedGpuOrb21) { compare_orb21(true, true); }
#endif
#endif

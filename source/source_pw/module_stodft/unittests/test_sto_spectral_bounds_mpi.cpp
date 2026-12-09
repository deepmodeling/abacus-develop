#include "../sto_spectral_bounds.h"
#include <functional>
#include "source_base/module_device/types.h"
#include "source_base/parallel_global.h"
#include "source_base/parallel_reduce.h"

#include <gtest/gtest.h>
#include <complex>
#include <vector>

namespace
{
void check_rank_antisymmetric_mode(const bool symmetric_start, const int pool_size, const int pool_rank)
{
    ASSERT_TRUE(pool_size == 1 || pool_size == 2);
    const int total = 6;
    const int local = total / pool_size;
    const int offset = local * pool_rank;
    // Exact eigenvalues: {-3, 2, 2, 2, 2, 3}. Repeated rank-local
    // blocks miss (e2-e5)/sqrt(2), the eigenvector at -3.
    std::function<void(std::complex<double>*, std::complex<double>*, int)> apply = [=](std::complex<double>* in, std::complex<double>* out, const int bands) {
        for (int band = 0; band < bands; ++band)
        {
            std::complex<double> full[total] = {};
            for (int i = 0; i < local; ++i)
            {
                full[offset + i] = in[band * local + i];
            }
            Parallel_Reduce::reduce_pool(full, total);
            for (int i = 0; i < local; ++i)
            {
                const int g = offset + i;
                if (g == 2) { out[band * local + i] = 3.0 * full[5]; }
                else if (g == 5) { out[band * local + i] = 3.0 * full[2]; }
                else { out[band * local + i] = 2.0 * full[g]; }
            }
        }
    };
    const std::vector<std::complex<double>> ones(local, 1.0);
    const std::complex<double>* start = symmetric_start ? ones.data() : nullptr;
    for (int repeat = 0; repeat < 3; ++repeat)
    {
        const ModuleIO::RangeBounds bounds = ModuleIO::lanczos_spectral_bounds<base_device::DEVICE_CPU>(
            apply, local, 30, 1e-8, 0.0, pool_rank, static_cast<unsigned>(repeat), false, true, start, local);
        EXPECT_NEAR(bounds.emin, -3.0, 1e-10);
        EXPECT_NEAR(bounds.emax, 3.0, 1e-10);
    }
}
}

class SpectralMPITest : public ::testing::Test
{
  public:
    SpectralMPITest(const int size, const int rank, const bool restart)
        : size_(size), rank_(rank), restart_(restart) {}
    void TestBody() override { check_rank_antisymmetric_mode(restart_, size_, rank_); }
  private:
    const int size_;
    const int rank_;
    const bool restart_;
};

int main(int argc, char** argv)
{
    int size = 1;
    int rank = 0;
    int threads = 1;
    int band_size = 1;
    int band_rank = 0;
    int band_group = 0;
    int pool = 0;
    int pool_size = 1;
    int pool_rank = 0;
    Parallel_Global::read_pal_param(argc, argv, size, threads, rank);
    Parallel_Global::init_pools(size, rank, 1, 1, band_size, band_rank, band_group,
                               pool_size, pool_rank, pool);
    int group_rank = 0;
    int group_size = 1;
    int group_color = 0;
    Parallel_Global::split_grid_world(1, size, rank, group_rank, group_size);
    Parallel_Global::split_diag_world(1, size, rank, group_rank, group_size, group_color);
    ::testing::InitGoogleTest(&argc, argv);
    ::testing::RegisterTest("StoSpectralBoundsMPI", "IndependentInitialDirections", nullptr, nullptr,
                            __FILE__, __LINE__, [=]() { return new SpectralMPITest(pool_size, pool_rank, false); });
    ::testing::RegisterTest("StoSpectralBoundsMPI", "IndependentRestartDirections", nullptr, nullptr,
                            __FILE__, __LINE__, [=]() { return new SpectralMPITest(pool_size, pool_rank, true); });
    const int result = RUN_ALL_TESTS();
    Parallel_Global::finalize_mpi();
    return result;
}

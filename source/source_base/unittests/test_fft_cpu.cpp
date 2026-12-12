#include "source_base/module_fft/fft_cpu.h"

#include <gtest/gtest.h>

namespace
{
struct FftPlanningCase
{
    int nx;
    int nplane;
    int thread_budget;
    int fft_mode;
    bool gamma_only;
    bool expect_serial;
};

class CpuFftPlanning : public testing::TestWithParam<FftPlanningCase>
{
  protected:
    void TearDown() override { ModuleBase::finalize_fft_cpu_threads(); }
};

TEST_P(CpuFftPlanning, SelectsBudgetAndRestoresItAfterSetup)
{
    const FftPlanningCase config = GetParam();
    ModuleBase::initialize_fft_cpu_threads(config.thread_budget);

    // FFTW keys wisdom by the planner thread budget. Use a sentinel plan
    // to check budget restoration without relying on a particular solver.
    constexpr int sentinel_length = 37;
    fftw_complex sentinel_data[sentinel_length];
    fftw_plan sentinel = fftw_plan_dft_1d(sentinel_length, sentinel_data, sentinel_data, FFTW_FORWARD, FFTW_ESTIMATE);
    ASSERT_NE(sentinel, nullptr);
    fftw_destroy_plan(sentinel);

    constexpr int ny = 18;
    constexpr int nz = 20;
    constexpr int sticks = 63;
    const int left = config.nx / 4;
    const int right = config.nx - left;
    ModuleBase::FFT_CPU<double> fft(config.fft_mode);
    fft.initfft(config.nx, ny, nz, left, right, sticks, config.nplane, 2, config.gamma_only, true);
    fft.setupFFT();

    constexpr unsigned int wisdom_flags = FFTW_ESTIMATE | FFTW_WISDOM_ONLY;
    sentinel = fftw_plan_dft_1d(sentinel_length, sentinel_data, sentinel_data, FFTW_FORWARD, wisdom_flags);
    EXPECT_NE(sentinel, nullptr);
    if (sentinel != nullptr)
    {
        fftw_destroy_plan(sentinel);
    }

    const int actual_budget = config.expect_serial ? 1 : config.thread_budget;
    fftw_plan_with_nthreads(actual_budget);
    fftw_complex *z = reinterpret_cast<fftw_complex *>(fft.get_auxg_data());
    fftw_plan existing = fftw_plan_many_dft(1, &nz, sticks, z, &nz, 1, nz, z, &nz, 1, nz, FFTW_FORWARD, wisdom_flags);
    EXPECT_NE(existing, nullptr);
    if (existing != nullptr)
    {
        fftw_destroy_plan(existing);
    }

    const int other_budget = config.expect_serial ? config.thread_budget : 1;
    fftw_plan_with_nthreads(other_budget);
    fftw_plan missing = fftw_plan_many_dft(1, &nz, sticks, z, &nz, 1, nz, z, &nz, 1, nz, FFTW_FORWARD, wisdom_flags);
    EXPECT_EQ(missing, nullptr);
    if (missing != nullptr)
    {
        fftw_destroy_plan(missing);
    }
    fft.clear();
}

INSTANTIATE_TEST_SUITE_P(
    LocalWorkloads, CpuFftPlanning,
    testing::Values(
        FftPlanningCase{22, 15, 16, 0, false, true}, FftPlanningCase{22, 16, 16, 0, false, false},
        FftPlanningCase{24, 12, 16, 0, false, false}, FftPlanningCase{22, 15, 8, 0, false, false},
        FftPlanningCase{22, 15, 16, 0, true, false}, FftPlanningCase{22, 15, 16, 1, false, false}));
} // namespace

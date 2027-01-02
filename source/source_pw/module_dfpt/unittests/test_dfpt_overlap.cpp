#include "source_pw/module_dfpt/dfpt_overlap.h"

#include "source_base/module_parallel/para_tag.h"
#include "source_base/parallel_cell.h"
#include "source_base/parallel_comm.h"
#include "source_basis/module_pw/pw_basis.h"
#include <cstdlib>
#include <gtest/gtest.h>
#include <string>
#include <vector>

namespace
{
using ModuleDFPT::any_pw_failure;
using ModuleDFPT::pw_world;
using ModuleDFPT::sum_overlaps;

TEST(DFPTOverlap, AnalyticOperatorStaysLocal)
{
    const int channels = 1;
    const std::complex<double> local_dot(-0.75, 0.5);
    std::complex<double> overlap = local_dot;
    sum_overlaps(&overlap, channels, nullptr);
    EXPECT_EQ(overlap, local_dot);
    const bool failed = false;
    EXPECT_FALSE(any_pw_failure(failed, nullptr));
}

TEST(DFPTOverlap, UnequalAndEmptyShards)
{
    ModulePW::PW_Basis basis;
#ifdef __MPI
    const ModuleBase::CommunicationDomain ranks = ModuleBase::world_comm_domain();
    basis.initmpi(ranks.size(), ranks.rank(), ranks.communicator());
    const char *requested = std::getenv("DFPT_TEST_RANKS");
    if (requested != nullptr)
    {
        const std::string actual = std::to_string(basis.poolnproc);
        EXPECT_EQ(actual, requested);
    }
#endif
    const std::unique_ptr<Parallel::ParaWorld> pw = pw_world(basis);
    EXPECT_EQ(pw != nullptr, basis.poolnproc > 1);
    // Three G coefficients, 1-i, 2-2i and 3-3i. Empty shards still contribute.
    const int modes = 3;
    const int channels = 2;
    std::vector<std::complex<double>> overlaps(channels);
    for (int ig = basis.poolrank; ig < modes; ig += basis.poolnproc)
    {
        const double amplitude = ig + 1;
        const std::complex<double> psi_g(amplitude, -amplitude);
        overlaps[0] += psi_g;
        overlaps[1] += std::conj(psi_g) * amplitude;
    }
    sum_overlaps(overlaps.data(), overlaps.size(), pw.get());
    const std::complex<double> sum_psi(6.0, -6.0);
    const std::complex<double> weighted(14.0, 14.0);
    EXPECT_EQ(overlaps[0], sum_psi);
    EXPECT_EQ(overlaps[1], weighted);
    std::vector<std::complex<double>> empty;
    sum_overlaps(empty.data(), empty.size(), pw.get());
    EXPECT_TRUE(empty.empty());
    const bool failed = basis.poolrank == basis.poolnproc - 1;
    EXPECT_TRUE(any_pw_failure(failed, pw.get()));
}

#ifdef __MPI
TEST(DFPTOverlap, IndependentBasisGroups)
{
    const ModuleBase::CommunicationDomain ranks = ModuleBase::world_comm_domain();
    MPICommGroup groups(ranks.communicator());
    const int pool_count = ranks.size() > 1 ? 2 : 1;
    const bool require_even = false;
    groups.divide_group_comm(pool_count, require_even);
    ModulePW::PW_Basis basis;
    basis.initmpi(groups.nprocs_in_group, groups.rank_in_group, groups.group_comm);
    const std::unique_ptr<Parallel::ParaWorld> pw = pw_world(basis);
    if (pw)
    {
        EXPECT_EQ(pw->tag(), Parallel::ParaTag::pw);
        EXPECT_EQ(pw->comm(), basis.pool_world);
        EXPECT_EQ(pw->rank(), basis.poolrank);
        EXPECT_EQ(pw->size(), basis.poolnproc);
    }
    const double amplitude = groups.my_group + 1.0;
    std::complex<double> overlap(amplitude, -amplitude);
    const int channels = 1;
    sum_overlaps(&overlap, channels, pw.get());
    const double group_sum = basis.poolnproc * amplitude;
    const std::complex<double> expected(group_sum, -group_sum);
    EXPECT_EQ(overlap, expected);
    const bool failed = groups.my_group == 0 && basis.poolrank == 0;
    EXPECT_EQ(any_pw_failure(failed, pw.get()), groups.my_group == 0);
}
#endif
} // namespace

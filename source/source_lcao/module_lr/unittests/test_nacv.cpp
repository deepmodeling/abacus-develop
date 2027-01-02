/** @file test_nacv.cpp
 * @brief Check the eigenpair residuals used to resolve NAC gaps.
 */
#include "../nacv.h"
#include "source_base/parallel_cell.h"
#include <gtest/gtest.h>
#include <limits>
#include <sstream>

namespace
{
struct IdentityHamiltonian
{
    void hPsi(const double *input, double *output, int nloc, int nstates) const
    {
        std::copy_n(input, nloc * nstates, output);
    }
};
} // namespace

TEST(NacvEigenpairs, RejectsZeroAndNonfiniteNorms)
{
    const IdentityHamiltonian hamiltonian;
    const double energy = 1.0;
    std::ostringstream log;
    for (double amplitude : {0.0, std::numeric_limits<double>::infinity()})
    {
        EXPECT_EXIT(
            LR::collect_nac_eigenpairs(hamiltonian, &amplitude, &energy, 1, 1, true, 1, "singlet", 0, log),
            ::testing::ExitedWithCode(1), "");
    }
}

TEST(NacvEigenpairs, DistributedResidualsWithEmptyRanks)
{
    const int rank = ModuleBase::world_comm_domain().rank();
    const int nloc = rank == 0 ? 1 : 0;
    const IdentityHamiltonian hamiltonian;
    const double amplitudes[] = {2.0, -3.0};
    const double energies[] = {1.0, 1.25};
    std::ostringstream log;
    const std::vector<double> residuals = LR::collect_nac_eigenpairs(
        hamiltonian, amplitudes, energies, nloc, 2, true, 1, "singlet", rank, log);
    ASSERT_EQ(residuals.size(), 2u);
    EXPECT_DOUBLE_EQ(residuals[0], 0.0);
    EXPECT_DOUBLE_EQ(residuals[1], 0.25);
    EXPECT_EQ(log.str().empty(), rank != 0);
}

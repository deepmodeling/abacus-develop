#include "exx_distribution.h"
#include <RI/distribute/Distribute_Equally.h>

#if __has_include(<RI/parallel/Parallel_LRI_Equally_Weighted.h>)
// LibRI b0eff7a defines a non-inline owner assignment function in this header.
#include <RI/parallel/Parallel_LRI_Equally_Weighted.h>

template <class T>
void ExxDistribution::configure(RI::Exx<int, int, 3, T>& exx) const
{
    exx.lri.parallel = std::make_shared<RI::Parallel_LRI_Equally_Weighted<int, int, 3, T>>(weights);
}

template void ExxDistribution::configure(RI::Exx<int, int, 3, double>&) const;
template void ExxDistribution::configure(RI::Exx<int, int, 3, std::complex<double>>&) const;
#endif

ExxDistribution::Lists ExxDistribution::split(const MPI_Comm& comm, const std::array<int, 3>& period) const
{
#if __has_include(<RI/parallel/Parallel_LRI_Equally_Weighted.h>)
    // Keep periodic images together so equivalent pairs share the local CV cache.
    if (!weights.empty() && atoms.size() >= static_cast<std::size_t>(RI::MPI_Wrapper::mpi_get_size(comm)))
    {
        return RI::Distribute_Equally_Weighted::distribute_atoms(comm, atoms, period, 2, false, weights);
    }
#endif
    return RI::Distribute_Equally::distribute_atoms_periods(comm, atoms, period, 2, false);
}

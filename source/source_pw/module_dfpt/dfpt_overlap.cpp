#include "dfpt_overlap.h"

#include "source_base/module_parallel/para_mpi_func.h"
#include "source_base/module_parallel/para_tag.h"
#include "source_base/parallel_device.h"
#include "source_base/tool_quit.h"
#include "source_basis/module_pw/pw_basis.h"
#include <algorithm>
#include <limits>

namespace ModuleDFPT
{

std::unique_ptr<Parallel::ParaWorld> pw_world(const ModulePW::PW_Basis &basis)
{
#ifdef __MPI
    if (basis.pool_world == MPI_COMM_NULL)
    {
        ModuleBase::WARNING_QUIT("pw_world", "Missing PW pool communicator.");
    }
    std::unique_ptr<Parallel::ParaWorld> pw =
        Parallel::ParaWorld::make_mpi_ptr(Parallel::ParaTag::pw, basis.pool_world);
    if (pw->size() > 1)
    {
        return pw;
    }
#else
    (void)basis;
#endif
    return nullptr;
}

bool any_pw_failure(bool failed, const Parallel::ParaWorld *pw)
{
    int failure = failed ? 1 : 0;
    if (pw != nullptr)
    {
        Parallel::reduce_max(failure, *pw);
    }
    return failure != 0;
}

void sum_overlaps(std::complex<double> *overlaps, std::size_t count, const Parallel::ParaWorld *pw)
{
#ifdef __MPI
    if (pw == nullptr)
    {
        return;
    }
    // The base wrapper counts two doubles per complex entry in an int.
    const int complex_parts = 2;
    const std::size_t block_limit = std::numeric_limits<int>::max() / complex_parts;
    std::size_t offset = 0;
    while (offset < count)
    {
        const std::size_t remaining = count - offset;
        const std::size_t block = std::min(remaining, block_limit);
        const int entries = static_cast<int>(block);
        Parallel_Common::reduce_data(&overlaps[offset], entries, pw->comm());
        offset += block;
    }
#else
    (void)overlaps;
    (void)count;
    (void)pw;
#endif
}

} // namespace ModuleDFPT

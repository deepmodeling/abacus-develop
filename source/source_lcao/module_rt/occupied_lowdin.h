#ifndef MODULE_RT_OCCUPIED_LOWDIN_H
#define MODULE_RT_OCCUPIED_LOWDIN_H

#include "source_lcao/module_rt/fixed_occupied_set.h"

#include <complex>
#include <memory>

class Parallel_Blkcyclic;

namespace module_rt
{
class OccupiedLowdinWorkspace
{
  public:
#ifdef __MPI
    OccupiedLowdinWorkspace();
    ~OccupiedLowdinWorkspace();
    std::size_t eigensystem_workspace_queries() const;
    std::size_t svd_workspace_queries() const;

    // With compact propagation, indices still refer to the original bands.
    // With full output, extract and repair only the positive-weight columns.
    void correct(const Parallel_Blkcyclic& matrix,
                 const Parallel_Blkcyclic& wfc,
                 const OccupiedBands& bands,
                 const std::complex<double>* overlap,
                 std::complex<double>* coefficients);

  private:
    struct Storage;
    std::unique_ptr<Storage> storage_;
#endif
};
} // namespace module_rt
#endif

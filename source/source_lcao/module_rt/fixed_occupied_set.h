#ifndef MODULE_RT_FIXED_OCCUPIED_SET_H
#define MODULE_RT_FIXED_OCCUPIED_SET_H

#include "source_base/matrix.h"

#include <iosfwd>
#include <vector>

class Parallel_Blkcyclic;

namespace module_rt
{
struct OccupiedBands
{
    std::vector<int> indices;
    std::vector<double> weights;
};

// Capture once after the initial SCF or wavefunction read. The density and
// the orthogonalizer must use exactly the same frozen occupation weights.
class FixedOccupiedSet
{
  public:
    void prepare(ModuleBase::matrix& wg,
                 const std::vector<double>& wk,
                 double cutoff,
                 const Parallel_Blkcyclic& layout,
                 std::ostream& log);
    const OccupiedBands* at(int ik) const;

  private:
    int nbands_ = 0;
    std::vector<double> weights_;
    std::vector<OccupiedBands> bands_;
};
} // namespace module_rt
#endif

#ifndef EXX_SLAB_H
#define EXX_SLAB_H

#include "source_basis/module_pw/pw_basis.h"
#include "source_cell/parallel_kpoints.h"

#include <vector>

namespace hamilt
{
namespace exx_grid
{
//! Redistribute one real-space component between pools with different FFT partitions.
template <typename T, typename Device>
class SlabExchange
{
  private:
    const ModulePW::PW_Basis &basis_;
    const int my_pool_;
    std::vector<int> z_offset_;
    std::vector<int> z_count_;
    //! The local pool's row describes sends, the other rows describe receives.
    std::vector<std::vector<int>> counts_;
    std::vector<std::vector<int>> displs_;
    std::vector<int> zeros_;
    std::vector<T> local_;
    std::vector<T> send_;
    std::vector<T> recv_;

  public:
    SlabExchange(const ModulePW::PW_Basis &basis, const Parallel_Kpoints &pools);

    //! Keep the source pool's slab in place and fill each receiving pool's local z interval.
    void transfer(const int source_pool, T *slab);
};
} // namespace exx_grid
} // namespace hamilt

#endif // EXX_SLAB_H

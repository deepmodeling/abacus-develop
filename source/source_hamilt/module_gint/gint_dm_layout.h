#ifndef ABACUS_GINT_DM_LAYOUT_H
#define ABACUS_GINT_DM_LAYOUT_H

#include "gint_type.h"
#include <cassert>
#include <cstddef>
#include <vector>

namespace ModuleGint
{
// The container and optional offsets must outlive this view. Allocated solver
// DMs encode offsets in their pointers. An unallocated grid shape uses all
// R translations and one prefix per atom pair, followed by the packed size.
// The pair and R order is the same as in HContainer::allocate.
class GridDmLayout
{
  public:
    GridDmLayout(const HContainer<double> &blocks) : blocks_(blocks) {}
    GridDmLayout(const HContainer<double> &blocks, const std::vector<std::size_t> &pair_offsets)
        : blocks_(blocks), pair_offsets_(&pair_offsets)
    {
        assert(blocks.get_current_R() < 0);
        assert(pair_offsets.size() == blocks.size_atom_pairs() + 1 && pair_offsets.front() == 0);
    }

    std::size_t get_nnr() const { return pair_offsets_ ? pair_offsets_->back() : blocks_.get_nnr(); }

    std::ptrdiff_t find_matrix_offset(int i, int j, const Vec3i &r) const
    {
        if (!pair_offsets_)
        {
            const hamilt::BaseMatrix<double> *block = blocks_.find_matrix(i, j, r);
            assert(!block || (blocks_.get_wrapper() && block->get_pointer()));
            return block ? block->get_pointer() - blocks_.get_wrapper() : -1;
        }
        const hamilt::AtomPair<double> *pair = blocks_.find_pair(i, j);
        if (!pair)
        {
            return -1;
        }
        const int ir = blocks_.is_gamma_only() ? 0 : pair->find_R(r);
        if (ir < 0)
        {
            return -1;
        }
        const std::size_t ip = pair - &blocks_.get_atom_pair(0);
        const std::size_t block_size = static_cast<std::size_t>(pair->get_row_size()) * pair->get_col_size();
        return (*pair_offsets_)[ip] + ir * block_size;
    }

  private:
    const HContainer<double> &blocks_;
    const std::vector<std::size_t> *pair_offsets_ = nullptr;
};
} // namespace ModuleGint

#endif

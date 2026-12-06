#ifndef ABACUS_SOURCE_HAMILT_MODULE_GINT_BATCH_BIGGRID_H
#define ABACUS_SOURCE_HAMILT_MODULE_GINT_BATCH_BIGGRID_H

#include "big_grid.h"
#include <memory>
#include <vector>

namespace ModuleGint
{

class BatchBigGrid
{
  public:
    BatchBigGrid(std::vector<std::shared_ptr<BigGrid>> biggrids);

    const std::vector<std::shared_ptr<BigGrid>> &get_bgrids() { return biggrids_; }

    int get_batch_size() const { return biggrids_.size(); }
    int get_atoms_num() const { return atoms_num_; }
    int get_phi_len() const { return phi_len_; }
    int get_max_atoms_per_bgrid() const { return max_atoms_per_bgrid_; }
    bool empty() { return atoms_num_ == 0; }
    int get_atom_pairs_num() const { return atom_pairs_num_; }

  private:
    std::vector<std::shared_ptr<BigGrid>> biggrids_;

    int phi_len_ = 0;
    // number of atoms in the batch
    int atoms_num_ = 0;

    // the max number of atoms of a single biggrid
    int max_atoms_per_bgrid_ = 0;

    int atom_pairs_num_ = 0;
};

// Capacities of one stream's workspace, determined once from this cell's batches.
struct GridBatchDimensions
{
    int mgrids_per_bgrid = 0;
    int max_bgrids = 0;
    int max_mgrids = 0;
    int max_atoms = 0;
    int max_phi_len = 0;
    int max_atom_pairs = 0;

    void include_batch(const BatchBigGrid &batch);
};

} // namespace ModuleGint

#endif // ABACUS_SOURCE_HAMILT_MODULE_GINT_BATCH_BIGGRID_H

#include "batch_biggrid.h"
#include <algorithm>
#include <utility>

namespace ModuleGint
{

BatchBigGrid::BatchBigGrid(std::vector<std::shared_ptr<BigGrid>> biggrids)
{
    biggrids_ = std::move(biggrids);
    for (const std::shared_ptr<BigGrid>& biggrid : biggrids_)
    {
        const int natoms = biggrid->get_atoms_num();
        max_atoms_per_bgrid_ = std::max(max_atoms_per_bgrid_, natoms);
        atoms_num_ += natoms;
        atom_pairs_num_ += natoms * natoms;
        phi_len_ += biggrid->get_phi_len() * biggrid->get_mgrids_num();
    }
}

void GridBatchDimensions::include_batch(const BatchBigGrid &batch)
{
    max_bgrids = std::max(max_bgrids, batch.get_batch_size());
    max_mgrids = mgrids_per_bgrid * max_bgrids;
    max_atoms = std::max(max_atoms, batch.get_atoms_num());
    max_phi_len = std::max(max_phi_len, batch.get_phi_len());
    max_atom_pairs = std::max(max_atom_pairs, batch.get_atom_pairs_num());
}

} // namespace ModuleGint

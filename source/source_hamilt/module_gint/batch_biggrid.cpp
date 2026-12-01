#include "batch_biggrid.h"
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

} // namespace ModuleGint

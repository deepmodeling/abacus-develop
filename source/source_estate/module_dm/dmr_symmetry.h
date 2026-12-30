#ifndef MODULE_DM_DMR_SYMMETRY_H
#define MODULE_DM_DMR_SYMMETRY_H

#include "source_cell/klist.h"
#include "source_cell/module_symmetry/symm_rotation_k.h"
#include "source_cell/unitcell.h"
#include "source_estate/module_dm/density_matrix.h"

#include <memory>
#include <stdexcept>
#include <utility>
#include <vector>

namespace module_dm
{
/// Build the AO rotations for this geometry. Iterative callers can reuse them.
inline void init_dm_rotation(ModuleSymmetry::Symmetry_rotation_k& rotation,
                             const UnitCell& cell,
                             const K_Vectors& kv,
                             const Parallel_Orbitals& pv,
                             const int nspin)
{
    const ModuleSymmetry::TC period = {kv.nmp[0], kv.nmp[1], kv.nmp[2]};
    const std::vector<ModuleSymmetry::TC> cells = ModuleSymmetry::Symmetry_rotation_k::get_bvk_cells(period);
    rotation.find_irred_sector(cell.symm, cell.atoms, cell.nat, cell.ntype, cell.iat2it, cell.iat2ia,
                               cells, period, cell.lat);
    rotation.cal_Ms(kv, cell.symm, cell.atoms, cell.latvec, cell.lmax, cell.nat, cell.iat2it, cell.iat2ia,
                    pv.para_2d(), nspin);
}

/// Reconstruct DM(R) from this pool's stars without changing the source density.
/// The caller supplies initialized rotations and the spin multiplicity of the real AO blocks.
template <typename TK>
std::unique_ptr<DensityMatrix<TK, double>> restore_dmr(const DensityMatrix<TK, double>& dm,
                                                     const K_Vectors& kv,
                                                     const Parallel_Orbitals& pv,
                                                     const ModuleSymmetry::Symmetry_rotation_k& rotation,
                                                     const int spin_mult)
{
    // Match restore_dm's spin-major order. kstars is global, whereas DMK is pool-local.
    if (kv.kstars.empty() || (spin_mult != 1 && spin_mult != 2))
    {
        throw std::invalid_argument("restore_dmr requires k stars and one or two spin channels");
    }
    const int nk_local = kv.get_nks() / spin_mult;
    const int nk_ibz = static_cast<int>(kv.kstars.size());
    std::vector<ModuleBase::Vector3<double>> kvec_d_full;
    for (int ik = 0; ik < nk_local; ++ik)
    {
        const int ik_ibz = kv.ik2iktot[ik] % nk_ibz;
        for (const std::pair<const int, ModuleBase::Vector3<double>>& member : kv.kstars[ik_ibz])
        {
            kvec_d_full.push_back(member.second);
        }
    }

    std::vector<std::vector<TK>> blocks = rotation.restore_dm(kv, dm.get_dmk_vec(), pv.para_2d());
    std::unique_ptr<DensityMatrix<TK, double>> full(
        new DensityMatrix<TK, double>(&pv, spin_mult, kvec_d_full, std::move(blocks)));
    full->init_dmr(*dm.get_dmr_ptr(1));
    full->cal_dmr(-1);
    return full;
}

} // namespace module_dm

#endif

#ifndef TEST_OPERATOR_BASIS_H
#define TEST_OPERATOR_BASIS_H

#include "source_base/basis_flattened_indexing.h"
#include "source_basis/module_ao/parallel_orbitals.h"
#include "source_cell/unitcell.h"
#include "source_hamilt/module_hcontainer/hcontainer.h"

#include <cstddef>

namespace operator_test
{

// The operator fixtures use repeated pure-s shells with one radial function.
inline BasisFlattenedIndexing make_s_orbital_basis(const UnitCell& cell)
{
    const std::size_t norbital = static_cast<std::size_t>(cell.atoms[0].nw);
    ModuleBase::Element_Basis_Index::Range range(cell.ntype);
    for (int it = 0; it < cell.ntype; ++it)
    {
        range[it].resize(1);
        range[it][0].N = norbital;
        range[it][0].M = 1;
    }
    const ModuleBase::Element_Basis_Index::IndexLNM hierarchy =
        ModuleBase::Element_Basis_Index::construct_index(range);
    return BasisFlattenedIndexing(hierarchy, cell.iat2it, cell.get_npol());
}

inline hamilt::HContainer<double>* make_spatial_overlap(const UnitCell& cell,
                                                        const Parallel_Orbitals& spinor_layout,
                                                        Parallel_Orbitals& spatial_layout,
                                                        std::vector<int>& spatial_iat2iwt)
{
    const int npol = cell.get_npol();
    const int spatial_size = spinor_layout.para_2d().nrglb() / npol;
    const int spatial_block = spinor_layout.para_2d().nb() / npol;
#ifdef __MPI
    const int context = spinor_layout.para_2d().ictxt();
    spatial_layout.para_2d().set(spatial_size, spatial_size, spatial_block, context);
#else
    spatial_layout.para_2d().set_serial(spatial_size, spatial_size);
#endif
    spatial_iat2iwt.resize(cell.nat);
    for (int iat = 0; iat < cell.nat; ++iat)
    {
        spatial_iat2iwt[iat] = cell.get_iat2iwt()[iat] / npol;
    }
    spatial_layout.set_atomic_trace(spatial_iat2iwt.data(), cell.nat, spatial_size);
    return new hamilt::HContainer<double>(&spatial_layout);
}

} // namespace operator_test

#endif

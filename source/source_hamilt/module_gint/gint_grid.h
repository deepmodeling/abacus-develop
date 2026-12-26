#ifndef ABACUS_SOURCE_HAMILT_MODULE_GINT_GINT_GRID_H
#define ABACUS_SOURCE_HAMILT_MODULE_GINT_GINT_GRID_H

#include "gint_slab_layout.h"
#include "source_base/module_parallel/para_tag.h"
#include "source_basis/module_pw/pw_basis_big.h"

namespace ModuleGint
{

inline FFTGridView make_gint_grid(const ModulePW::PW_Basis_Big &grid)
{
#ifdef __MPI
    const Parallel::ParaWorld pool = Parallel::ParaWorld::make_mpi(Parallel::ParaTag::pw, grid.pool_world);
#else
    const Parallel::ParaWorld pool = Parallel::ParaWorld::serial(Parallel::ParaTag::pw);
#endif
    return {{grid.nx, grid.ny, grid.nz}, {grid.nbx, grid.nby, grid.nbz}, grid.startz, grid.numz, pool};
}

} // namespace ModuleGint
#endif

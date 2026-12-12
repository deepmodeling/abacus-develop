#ifndef ABACUS_SOURCE_ESOLVER_GINT_GRID_H
#define ABACUS_SOURCE_ESOLVER_GINT_GRID_H

#include "source_base/module_parallel/para_tag.h"
#include "source_basis/module_pw/pw_basis_big.h"
#include "source_hamilt/module_gint/gint_slab_layout.h"

namespace ModuleESolver
{

inline ModuleGint::FFTGridView make_gint_grid(const ModulePW::PW_Basis_Big &grid)
{
#ifdef __MPI
    const Parallel::ParaWorld pool = Parallel::ParaWorld::make_mpi(Parallel::ParaTag::pw, grid.pool_world);
#else
    const Parallel::ParaWorld pool = Parallel::ParaWorld::serial(Parallel::ParaTag::pw);
#endif
    return {{grid.nx, grid.ny, grid.nz}, {grid.nbx, grid.nby, grid.nbz}, grid.startz, grid.numz, pool};
}

} // namespace ModuleESolver
#endif

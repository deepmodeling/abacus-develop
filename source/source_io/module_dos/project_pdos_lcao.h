#ifndef PROJECT_PDOS_LCAO_H
#define PROJECT_PDOS_LCAO_H

#include "source_base/module_math/orbital_projection.h"
#include "source_base/parallel_blkcyc.h"

namespace ModuleIO
{
/// Distributed LCAO weights in the original block-cyclic layout.
/// S and C are column-major; only locally owned band coefficients are read.
/// Mulliken/Direct retain distributed matrices; Lowdin assembles S once per k.
template <typename T>
std::vector<double> project_pdos_lcao(const T* overlap, const std::vector<T>& coefficients,
    const Parallel_Blkcyclic& layout, int nbands, ModuleBase::PdosMethod method);
}
#endif

#ifndef ABACUS_TB09_SPIN_PROJECTORS_H
#define ABACUS_TB09_SPIN_PROJECTORS_H

#include "source_base/vector3.h"
#include "source_hamilt/module_hcontainer/hcontainer.h"

#include <complex>
#include <cstddef>
#include <vector>

namespace hamilt
{
namespace tb09
{
struct Neighbor
{
    int atom;
    ModuleBase::Vector3<int> cell;
    std::vector<double> row;
    std::vector<double> col;
    std::vector<int> row_spin;
    std::vector<int> col_spin;
};

struct PairEntry
{
    std::size_t col;
    std::ptrdiff_t offset;
};

void project_pauli(const HContainer<double>& density,
                   const std::vector<Neighbor>& neighbors,
                   int np,
                   const std::vector<std::vector<PairEntry>>& plan,
                   double* result,
                   std::vector<double>& work);

void add_spinor_matrix(const std::vector<Neighbor>& neighbors,
                       const double* hcenter,
                       int np,
                       HContainer<std::complex<double>>& hamiltonian);
} // namespace tb09
} // namespace hamilt

#endif // ABACUS_TB09_SPIN_PROJECTORS_H

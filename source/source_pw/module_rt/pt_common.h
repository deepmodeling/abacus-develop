#ifndef PW_RT_PT_COMMON_H
#define PW_RT_PT_COMMON_H

#include "source_base/matrix.h"
#include "source_hsolver/module_linalg/linear_algebra.h"
#include "source_hsolver/module_linalg/orb_buffer.h"

#include <vector>

namespace hsolver
{
namespace pt
{
using Groups = std::vector<std::vector<int>>;

//! Group bands by their initial weighted occupations at a local k point.
Groups group_bands(const ModuleBase::matrix &weights, int ik);

//! Extract and symmetrize a column-major block for a possibly noncontiguous group.
ct::Tensor group_block(const ct::Tensor &matrix, int ld, const std::vector<int> &group);

//! Diagonalize on the pool root and share the same eigenvectors on every rank.
void eigensystem(
    int n,
    const diag_comm_info &comm,
    ct::Tensor *block,
    double *values);
} // namespace pt

//! Replace H psi by the parallel-transport derivative factor H psi - psi E at either endpoint.
template <typename T, typename Device>
void pt_project(
    LinearAlgebra<T, Device> &algebra,
    const OrbLayout &layout,
    const pt::Groups &groups,
    const ct::Tensor &energy,
    const T *psi,
    T *hpsi);

//! Eigenvalue shifts and a shared device copy of the current Krylov column indices.
template <typename Device>
class PTShifts
{
  public:
    //! Allocate the host spectrum before the group eigensolves.
    double *resize(int bands);
    void upload();
    const double *host() const { return values_.data<double>(); }
    const double *device() const;
    //! The host mapping can change in place when a column converges.
    const int *indices(const int *initial_col_idx, int cols) const;

  private:
    int bands_ = 0;
    ct::Tensor values_;
    ct::Tensor device_values_;
    mutable ct::Tensor device_cols_;
    mutable std::vector<int> copied_cols_;
};

} // namespace hsolver
#endif

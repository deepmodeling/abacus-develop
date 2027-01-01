#ifndef HSOLVER_PT_PRECOND_H
#define HSOLVER_PT_PRECOND_H

#include "source_base/module_container/ATen/core/tensor.h"
#include "source_hsolver/diag_comm_info.h"
#include "source_hsolver/hs_operator.h"
#include "source_hsolver/module_linalg/linear_algebra.h"
#include "source_hsolver/module_linalg/linear_operator.h"
#include "source_pw/module_rt/pt_common.h"

#include <complex>
#include <vector>

namespace hsolver
{
//! Independent solution changes packed by occupation for one k point.
struct PTDirections
{
    std::vector<int> ranks;
    ct::Tensor z;
};

//! Galerkin or recycled space held fixed during each batch of shifted equations.
template <typename T, typename Device>
class PTSpace
{
  public:
    explicit PTSpace(const diag_comm_info &comm) : comm_(comm) {}

    //! Build the Galerkin basis from candidate orbitals and their current images.
    void prepare_subspace(
        LinearAlgebra<T, Device> &algebra,
        const OrbLayout &layout,
        const pt::Groups &groups,
        const T *psi,
        const T *hpsi,
        const ct::Tensor &energy,
        std::complex<double> coeff);

    //! Reapply H to the retained directions and factor one shifted system per group.
    void prepare_recycle(
        LinearAlgebra<T, Device> &algebra,
        const OrbLayout &layout,
        const pt::Groups &groups,
        const HSOperator<T, Device> &op,
        const PTDirections &history,
        const PTShifts<Device> &shifts,
        std::complex<double> coeff);

    //! Retain independent changes from the actual initial guess in rotated order.
    void save_changes(
        LinearAlgebra<T, Device> &algebra,
        const pt::Groups &groups,
        const T *solution,
        const T *seed,
        PTDirections *history);

    //! Compute u and v - L u for the active columns.
    void project(
        LinearAlgebra<T, Device> &algebra,
        const PTShifts<Device> &shifts,
        const T *v,
        int nvec,
        const int *initial_col_idx,
        T *u,
        T *residual) const;
    int rank() const { return rank_; }

  private:
    using Wide = std::complex<double>;
    enum class Projection
    {
        galerkin,
        least_squares
    };

    //! Shared Schur reduction of min ||v - (Z + i alpha (Y - shift Z)) eta|| for one occupation group.
    class ShiftedSchur
    {
      public:
        //! Use the double-precision Gram matrix of [Z,Y] with Y = HZ - mean(lambda) Z and alpha = dt/4 in Ry.
        void factor(
            int rank,
            const ct::Tensor &gram,
            double alpha,
            const diag_comm_info &comm);

        //! Transform the packed [Z,Y]^H v columns, solve at alpha * (lambda - mean(lambda)), and recover eta.
        void solve(
            int cols,
            const double *shifts,
            const Wide *dots,
            Wide *eta) const;

      private:
        int rank_ = 0;
        ct::Tensor factors_;
        mutable ct::Tensor work_;
    };

    const diag_comm_info comm_;
    OrbLayout layout_{0, 0, 1, 0};
    Wide coeff_{0.0, 0.0};
    Projection projection_ = Projection::galerkin;
    int rank_ = 0;
    PTShifts<Device> relative_;
    ct::Tensor basis_;
    ct::Tensor mu_;
    ct::Tensor transform_;
    ct::Tensor delta_;
    mutable ct::Tensor dots_;
    mutable ct::Tensor weights_;
    mutable ct::Tensor packed_;
    mutable ct::Tensor scaled_shifts_;
    std::vector<int> group_idx_;
    std::vector<int> starts_;
    std::vector<int> counts_;
    std::vector<ShiftedSchur> schur_;
    mutable std::vector<std::vector<int>> active_cols_;

    void set_groups(
        const OrbLayout &layout,
        const pt::Groups &groups,
        Wide coeff,
        Projection projection);
    void center_images(
        LinearAlgebra<T, Device> &algebra,
        const pt::Groups &groups,
        const double *shifts,
        const T *z,
        T *hz);
    void recycle_weights(
        const double *shifts,
        int nvec,
        const int *initial_col_idx,
        const T *dots,
        Wide *weights) const;
    const T *weights(
        LinearAlgebra<T, Device> &algebra,
        const double *shifts,
        const T *v,
        int nvec,
        const int *initial_col_idx) const;
};

//! Shifted kinetic inverse with an optional fixed low-rank correction.
template <typename T, typename Device>
class PTPrecond final : public LinearOperator<T, Device>
{
  public:
    PTPrecond(
        LinearAlgebra<T, Device> &algebra,
        const double *kinetic,
        int dim,
        const PTShifts<Device> &shifts,
        T coeff,
        const PTSpace<T, Device> *space,
        T *residual);
    bool is_identity() const override { return kinetic_ == nullptr; }
    void apply(
        const T *x,
        T *y,
        int ld,
        int nvec,
        const int *initial_col_idx) const override;

  private:
    LinearAlgebra<T, Device> &algebra_;
    const double *kinetic_;
    const int dim_;
    const PTShifts<Device> &shifts_;
    const T coeff_;
    const PTSpace<T, Device> *space_;
    T *residual_;
};
} // namespace hsolver
#endif

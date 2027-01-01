#ifndef NL_ORB_DATA_H
#define NL_ORB_DATA_H

#include "source_base/module_container/ATen/core/tensor.h"
#include "source_base/vector3.h"
#include "source_psi/psi.h"
#include "source_pw/module_pwdft/nl_proj_pw.h"
#include "source_pw/module_pwdft/proj_derivs_pw.h"
#include "source_pw/module_pwdft/velocity_workspace.h"

#include <algorithm>
#include <complex>
#include <vector>

namespace hamilt
{
//! Electromagnetic shifts of the nonlocal projectors, independent of the nuclear velocity phase.
class NLCoupling
{
  private:
    using Vec = ModuleBase::Vector3<double>;
    const bool shift_h_;
    const bool shift_force_;

  public:
    //! Mode 1 shifts only the Hamiltonian. Mode 2 also shifts the position force.
    explicit NLCoupling(int mode) : shift_h_(mode != 0), shift_force_(mode == 2) {}

    Vec hamilt_shift(const Vec &a) const { return shift_h_ ? a : Vec{0.0, 0.0, 0.0}; }
    Vec force_shift(const Vec &a) const { return shift_force_ ? a : Vec{0.0, 0.0, 0.0}; }
    Vec shift_rate(const Vec &efield) const { return hamilt_shift(efield) * -1.0; }

    //! Largest field contribution to the radial table range over a propagation interval.
    double max_shift(const Vec &left, const Vec &right, const Vec &prop) const
    {
        return shift_h_ ? std::max({left.norm(), right.norm(), prop.norm()}) : 0.0;
    }
};

//! Nonlocal operator and orbital overlaps at one endpoint. Ground-state forces use the unshifted default.
class NLOrbData
{
  public:
    using Vec = ModuleBase::Vector3<double>;

    //! Sample the electronic and force operators, including the independent nuclear velocity shift.
    static NLOrbData sample(const NLCoupling &coupling, const Vec &a, std::vector<Vec> velocities);

    const Vec &shift() const { return shift_; }
    const Vec &force_shift() const { return force_shift_; }
    const std::vector<Vec> &velocities() const { return velocities_; }
    bool has_overlaps() const { return !coeff_.empty(); }
    //! Charge and spin currents require momentum gradients in addition to ordinary overlaps.
    bool has_gradients() const { return ngrad_ != 0; }
    bool reuse_for_force() const;
    int ld() const { return ld_; }
    int cols() const { return cols_; }
    int nkb() const { return nkb_; }

    //! Projector columns with plane waves contiguous.
    template <typename T>
    const T *beta(int ik) const
    {
        return beta_.at(ik).data<T>();
    }

    //! B = beta-adjoint * psi, with projectors contiguous in each spin-component column.
    template <typename T>
    const T *proj(int ik) const
    {
        return coeff_.at(ik).data<T>();
    }

    //! Interleaved momentum-gradient projections.
    template <typename T>
    const T *grad(int ik) const
    {
        return proj<T>(ik) + block_size();
    }

    //! D * B on the pool root, in Hartree units.
    template <typename T>
    const T *dproj(int ik) const
    {
        return proj<T>(ik) + (1 + ngrad_) * block_size();
    }

    //! Three consecutive D-weighted gradient blocks on the pool root.
    template <typename T>
    const T *dgrad(int ik) const
    {
        return dproj<T>(ik) + block_size();
    }

  private:
    template <typename Real, typename Device>
    friend class NLOrbProjector;

    Vec shift_{0.0, 0.0, 0.0};
    Vec force_shift_{0.0, 0.0, 0.0};
    std::vector<Vec> velocities_;
    std::vector<ct::Tensor> beta_;
    std::vector<ct::Tensor> coeff_;
    int ld_ = 0;
    int cols_ = 0;
    int nkb_ = 0;
    int ngrad_ = 0;

    int64_t block_size() const { return static_cast<int64_t>(nkb_) * cols_; }
};

//! Reusable projection workspaces. The derivative buffer is consumed before advancing to the next k point.
template <typename Real, typename Device>
class NLOrbProjector
{
  private:
    using Complex = std::complex<Real>;
    const ModulePW::PW_Basis_K &basis_;
    pseudopot_cell_vnl &pp_;
    ProjectorDerivs<Real, Device> gradients_;
    VelocityWorkspace<Real, Device> work_;
    ct::Tensor deriv_;

  public:
    NLOrbProjector(const ModulePW::PW_Basis_K &basis, pseudopot_cell_vnl &pp) : basis_(basis), pp_(pp) {}

    //! Retain the current k-point overlaps and return the derivative workspace for nuclear derivatives.
    Complex *project_k(
        const UnitCell &cell,
        NLProjPW<Real, Device> &projectors,
        int spin,
        const psi::Psi<Complex, Device> &wave,
        const Complex *overlap,
        int order,
        NLOrbData *result);
};
} // namespace hamilt
#endif

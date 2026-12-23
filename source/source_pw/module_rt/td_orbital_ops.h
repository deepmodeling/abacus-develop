#ifndef HSOLVER_TD_ORBITAL_OPS_H
#define HSOLVER_TD_ORBITAL_OPS_H
#include "source_base/matrix.h"
#include "source_hsolver/hs_operator.h"
#include "source_hsolver/module_linalg/linear_algebra.h"
#include "source_hsolver/module_linalg/linear_workspace.h"
#include "source_hsolver/module_linalg/orb_buffer.h"
#include "source_hsolver/module_linalg/orthonormal.h"
#include "source_psi/psi.h"

#include <array>
#include <iosfwd>

namespace hsolver
{
//! Compute the energy matrix of clean orbitals and retain H psi for projections and rotations.
template <typename T, typename Device>
ct::Tensor orbital_hmat(
    const HSOperator<T, Device> &op,
    const OrbLayout &layout,
    LinearAlgebra<T, Device> &algebra,
    const T *psi,
    T *hpsi)
{
    op.hpsi(psi, hpsi, layout.ld, layout.bands);
    if (layout.npol == 2)
    {
        zero_pad<T, Device>(hpsi, layout);
    }
    const int dim = orb_dim(layout);
    return algebra.cross_tensor(layout.ld, dim, layout.bands, layout.bands, psi, hpsi);
}

/** @brief Independent orthogonality maxima over accepted trial iterations and local k points. */
struct TDOrthStats
{
    double before = 0.0;
    double after = 0.0;
};

template <typename T, typename Device>
class TDOrbOps
{
  private:
    const diag_comm_info comm_;
    const int npol_;
    const OrthMethod orth_method_;
    const bool out_stat_;
    const std::vector<int> global_k_;
    ct::Tensor clean_;
    ct::Tensor hpsi_;
    ct::Tensor deriv_dots_;
    LinearAlgebra<T, Device> algebra_;
    Orthonormal<T, Device> orthonormal_;
    TDOrthStats orth_stats_;
    std::vector<std::vector<double>> orth_norms_;
    std::ostream &log_;
    unsigned int warned_events_ = 0;
    LinearWorkspace<T, Device> band_products_;
    std::vector<T> band_dots_;

    void prepare_buffers(int nbands, int nbasis);

    void record_orth(
        const OrthResult &result,
        int ik,
        int istep,
        int iter);

    [[noreturn]] void report_orth_failure(
        const OrthResult &result,
        int ik,
        int istep,
        int iter) const;

    void report_orth_warning(
        const OrthResult &result,
        int ik,
        int istep,
        int iter);

  public:
    /** @brief Configure common orbital processing independently of a propagator. */
    TDOrbOps(
        int npol,
        OrthMethod orth_method,
        bool out_stat,
        const std::vector<int> &global_k,
        const diag_comm_info &comm,
        std::ostream &log);

    //! Whether orbitals may be modified by orthonormalization.
    bool orth_enabled() const { return orth_method_ != OrthMethod::none; }

    //! Clean padding and check all local k points. Return whether this pool changed any physical orbital.
    bool correct(
        psi::Psi<T, Device> *current,
        int step,
        int iter,
        bool detailed_output);

    //! Start a new interval attempt. Only accepted intervals contribute to the step statistics.
    void reset_orth_stats();

    //! Report each warning type once per pool across all retries of one electronic step.
    void reset_orth_warnings() { warned_events_ = 0; }

    /** @brief Clear spinor padding without changing physical coefficients or the k-point cursor; no communication. */
    void zero_padding(psi::Psi<T, Device> *current);

    /** @brief Check the converged initial state once; finite orthogonality errors are diagnostic only. */
    void check_initial(const psi::Psi<T, Device> &current, int iter);

    /** @brief Occupation-weighted electron count for the local k-point pool. */
    double wave_electrons(const ModuleBase::matrix &occupations) const;

    const TDOrthStats &orth_stats() const { return orth_stats_; }

    /** @brief Evaluate band expectations after the caller restores the endpoint Hamiltonian. */
    void cal_band_energy(HSOperator<T, Device> &op, const psi::Psi<T, Device> &current, ModuleBase::matrix *energies);

    /** @brief Apply H to one k point and optionally write its band energies.
     * The caller may consume the returned Ry workspace before the next orbital operation.
     */
    T *cal_band_k(
        HSOperator<T, Device> &op,
        const psi::Psi<T, Device> &current,
        int ik,
        ModuleBase::matrix *energies);

    /** @brief Accumulate local Schrödinger and parallel transport squared norms at the active k point.
     * The image from cal_band_k is overwritten with the projected residual.
     */
    void accum_deriv_k(
        const psi::Psi<T, Device> &current,
        const ModuleBase::matrix &wg,
        T *image,
        std::array<double, 2> *deriv);

    /** @brief Return the pool-reduced, column-major Psi-adjoint H Psi for one local k point. */
    std::vector<std::complex<double>> cal_eij(
        HSOperator<T, Device> &op, const psi::Psi<T, Device> &current, const int ik);
};
} // namespace hsolver
#endif

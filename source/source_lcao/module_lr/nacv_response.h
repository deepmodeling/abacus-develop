#ifndef ABACUS_LR_NACV_RESPONSE_H
#define ABACUS_LR_NACV_RESPONSE_H

#include <memory>
#include <string>
#include <vector>

class Parallel_Blkcyclic;

namespace LR
{
template <typename T>
struct GradientInputs;
/** @brief INPUT-validated CG controls, with an absolute residual tolerance in Ry. */
struct NacvResponseControls
{
    double tolerance;
    int max_iterations;
};
/**
 * @brief Fill local particle-hole gaps in the spin and k-point order of the response.
 * @param[in] layouts Virtual-by-occupied transition layouts per spin.
 * @param[in] energies Spin-major KS eigenvalues in Ry.
 * @param[in] nocc Occupied band counts.
 * @param[in] nbands Full orbital window per spin and k point.
 * @param[in] nk Number of k points per spin.
 * @param[in] spin_count Number of response spin channels.
 * @param[out] diagonal_gaps Preallocated local diagonal in Ry.
 */
void prepare_nac_diagonal(
    const std::vector<Parallel_Blkcyclic> &layouts,
    const double *energies,
    const std::vector<int> &nocc,
    int nbands,
    int nk,
    int spin_count,
    std::vector<double> &diagonal_gaps);

/**
 * @brief Solve both polarized rows for diagnostics or only their half-difference.
 * @param[in,out] rhs Two packed rows. The fast path replaces the first row.
 * @param[out] solution Two local response rows.
 * @param[in] ld Local row length.
 * @param[in] diagnostic Keep the two individual responses for force diagnostics.
 * @param[in] solve Linear response solve accepting the number of RHS rows.
 */
template <typename Solve>
void solve_polarized_rhs(double *rhs, double *solution, int ld, bool diagnostic, Solve solve)
{
    if (diagnostic)
    {
        solve(rhs, solution, 2);
        return;
    }
    // Only the force half-difference survives polarization. The Z contribution is linear.
    for (int i = 0; i < ld; ++i)
    {
        rhs[i] = 0.5 * (rhs[i] - rhs[ld + i]);
    }
    solve(rhs, solution, 1);
    for (int i = 0; i < ld; ++i)
    {
        solution[ld + i] = -solution[i];
    }
}

/**
 * @brief Reuse orbital-response operators and direct factors within one NAC geometry.
 * @details The object is owned by a single run_nac_requests call and borrows
 * its complete orbital window and kernels. GS response and LR RHS kernels keep
 * their distinct XC purposes; mutable operator density buffers are used sequentially.
 */
class NacvResponse
{
  public:
    /**
     * @param[in] lr_grad Borrowed converged reference; must outlive this object.
     * @param[in] channel Selected singlet/triplet or unrestricted channel.
     * @param[in] open_shell Whether amplitudes concatenate alpha and beta blocks.
     * @param[in] solver Existing NAC response solver name.
     * @param[in] controls Existing accuracy settings, unchanged.
     */
    NacvResponse(
        const GradientInputs<double> &lr_grad,
        int channel,
        bool open_shell,
        const std::string &solver,
        const NacvResponseControls &controls);
    ~NacvResponse();
    /**
     * @param[in,out] rhs Packed local RHS in Ry, preserved by the solver.
     * @param[out] solution Dimensionless local Z, with count rows of lr_grad.nloc.
     * @param[in] count Number of RHS rows.
     */
    void solve(double *rhs, double *solution, int count);
    /**
     * @param[in] pol_amp Local state-major polarized TDA vectors.
     * @param[out] solution Opposite half-difference Z rows. Force diagnostics retain
     * each individual Z row so the printed polarized forces keep their meaning.
     */
    void solve_polarized(const double *pol_amp, double *solution);

  private:
    struct Impl;
    std::unique_ptr<Impl> impl_;
};
} // namespace LR

#endif

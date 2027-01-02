#ifndef DFPT_STERN_H
#define DFPT_STERN_H

#include "source_base/module_parallel/para_world.h"
#include <complex>
#include <memory>
#include <string>
#include <vector>

namespace ModulePW
{
class PW_Basis;
}

namespace ModuleDFPT
{

/**
 * @brief Projected conjugate-gradient solver of the Sternheimer equation (C2).
 *
 * Solves the insulating valence response
 *   (H(k+q) - eps_n) P_c |dpsi_n> = -P_c |dV psi_n>,
 *   P_c = 1 - sum_{m occ} |u_m(k+q)><u_m(k+q)|,
 * entirely inside the complement of the occupied states at k+q (the metallic
 * occupation / dmu branch is reserved for C4).
 *
 * The shifted Hamiltonian action is injected through LinearOperator so the
 * solver core stays decoupled from the ground-state operator chain: the
 * production adapter (DFPT_HamiltShift, dfpt_hamilt_shift.h) builds the
 * (H(k+q) - eps) action itself on the k+q basis rather than reusing
 * hamilt::Hamilt::ops->hPsi (a potential future refactor to shrink the
 * reimplementation surface); unit tests supply analytic operators.
 */
class DFPT_Stern
{
  public:
    /// Local analytic operator with complete vectors.
    DFPT_Stern();
    /// Distributed operator with G shards in the wavefunction pool.
    explicit DFPT_Stern(const ModulePW::PW_Basis &wfc);
    ~DFPT_Stern();

    /// Hermitian linear action y = (H(k+q) - eps) x on the k+q basis; the
    /// eigenvalue shift is carried inside the implementation.
    class LinearOperator
    {
      public:
        virtual ~LinearOperator() = default;
        /// Local G count. Empty shards still participate in collective actions.
        virtual int dimension() const = 0;
        virtual void apply(const std::complex<double> *x, std::complex<double> *y) const = 0;
    };

    enum class Status
    {
        Converged,
        IterationLimit,
        InvalidInput,
        NonFinite,
        Breakdown
    };

    struct Result
    {
        Status status;
        int iterations;
        int limit;
        double threshold;
        bool residual_available;
        double residual;
    };

    /// Return facts about the final projected solution, including its true
    /// residual. Invalid input and legitimate homogeneous systems differ.
    Result solve_report(
        const LinearOperator &aop,
        const std::vector<std::vector<std::complex<double>>> &occ_kq,
        const std::vector<std::complex<double>> &b,
        int max_iter,
        double conv_thr,
        std::vector<std::complex<double>> &dpsi) const;

    /// The caller supplies task identity; failure never reaches a consumer.
    static bool is_converged(const Result &result);
    static std::string failure_message(const Result &result, const std::string &context);
    static void require_converged(const Result &result, const std::string &context);
    static const char *status_name(Status status);

    /**
     * @brief Solve one projected Sternheimer system with conjugate gradients.
     *
     * @param aop       shifted Hamiltonian (H(k+q) - eps_n), Hermitian
     * @param occ_kq    orthonormal occupied states at k+q (may be empty)
     * @param b         right-hand side -dV|psi_n>; projected internally
     * @param max_iter  linear-solver iteration cap (> 0)
     * @param conv_thr  relative residual threshold ||P_c r|| / ||P_c b||
     * @param dpsi      output P_c|dpsi_n> (zero inside the occ subspace)
     * @param residual  achieved relative residual
     * @return          number of iterations used; unsuccessful solves terminate
     *                  rather than losing their status through this adapter
     */
    int solve(
        const LinearOperator &aop,
        const std::vector<std::vector<std::complex<double>>> &occ_kq,
        const std::vector<std::complex<double>> &b,
        int max_iter,
        double conv_thr,
        std::vector<std::complex<double>> &dpsi,
        double &residual) const;

  private:
    std::unique_ptr<Parallel::ParaWorld> pw_;
    bool finite_step(
        const std::vector<std::complex<double>> &residual_g, const std::vector<std::complex<double>> &dpsi,
        double &rnorm2) const;
    double vector_norm(const std::vector<std::complex<double>> &field_g, double norm2) const;

    Result solve_impl(
        const LinearOperator &aop,
        const std::vector<std::vector<std::complex<double>>> &occ_kq,
        const std::vector<std::complex<double>> &b,
        int max_iter,
        double conv_thr,
        std::vector<std::complex<double>> &dpsi) const;
    /// P_c x by modified Gram-Schmidt against the occupied states; safe for
    /// px to alias x (projection coefficients are collected before subtracting)
    void apply_pv(
        const std::vector<std::vector<std::complex<double>>> &occ_kq, const std::vector<std::complex<double>> &x,
        std::vector<std::complex<double>> &px) const;
};

} // namespace ModuleDFPT

#endif // DFPT_STERN_H

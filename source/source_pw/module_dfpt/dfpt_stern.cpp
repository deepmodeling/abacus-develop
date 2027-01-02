#include "dfpt_stern.h"

#include "dfpt_overlap.h"

#include "source_base/module_external/blas_connector.h"
#include "source_base/module_parallel/para_mpi_func.h"
#include "source_base/timer.h"
#include "source_base/tool_quit.h"
#include "source_base/tool_title.h"
#include <cmath>
#include <iomanip>
#include <limits>
#include <sstream>

namespace ModuleDFPT
{

DFPT_Stern::DFPT_Stern() {}

DFPT_Stern::DFPT_Stern(const ModulePW::PW_Basis &wfc) { pw_ = pw_world(wfc); }

DFPT_Stern::~DFPT_Stern() {}

namespace
{

bool local_finite(const std::vector<std::complex<double>> &psi_g)
{
    for (const std::complex<double> &psi : psi_g)
    {
        const double psi_re = psi.real();
        const double psi_im = psi.imag();
        if (!std::isfinite(psi_re) || !std::isfinite(psi_im))
        {
            return false;
        }
    }
    return true;
}

// Local contribution to the real inner product used by Hermitian CG.
double real_vdot(const std::vector<std::complex<double>> &bra_g, const std::vector<std::complex<double>> &ket_g)
{
    ModuleBase::TITLE("DFPT_Stern", "real_vdot");
    ModuleBase::timer::start("DFPT_Stern", "real_vdot");
    double dot = 0.0;
    for (size_t ig = 0; ig < bra_g.size(); ++ig)
    {
        dot += bra_g[ig].real() * ket_g[ig].real() + bra_g[ig].imag() * ket_g[ig].imag();
    }
    ModuleBase::timer::end("DFPT_Stern", "real_vdot");
    return dot;
}

} // namespace

bool DFPT_Stern::finite_step(
    const std::vector<std::complex<double>> &residual_g, const std::vector<std::complex<double>> &dpsi,
    double &rnorm2) const
{
    // An overflowing solution can still have a finite recursive residual.
    // Check both in one reduction before deciding whether to iterate.
    const double local_r2 = real_vdot(residual_g, residual_g);
    const double bad_dpsi = local_finite(dpsi) ? 0.0 : 1.0;
    const int pair_size = 2;
    double r2_and_fail[] = {local_r2, bad_dpsi};
    if (pw_)
    {
        Parallel::reduce_all(r2_and_fail, pair_size, *pw_);
    }
    rnorm2 = r2_and_fail[0];
    return std::isfinite(rnorm2) && r2_and_fail[1] == 0.0;
}

// The squared norm is already pool-wide. Every rank takes the same
// path, including empty shards when the dot product lost its scale.
double DFPT_Stern::vector_norm(const std::vector<std::complex<double>> &field_g, double norm2) const
{
    if (!(norm2 < std::numeric_limits<double>::min()))
    {
        return std::sqrt(norm2);
    }
    const int npw_local = static_cast<int>(field_g.size());
    const int unit_stride = 1;
    const double local_norm = npw_local == 0 ? 0.0 : BlasConnector::nrm2(npw_local, field_g.data(), unit_stride);
    double scale = local_norm;
    if (pw_)
    {
        Parallel::reduce_max(scale, *pw_);
    }
    if (scale == 0.0)
    {
        return scale;
    }
    const double ratio = local_norm / scale;
    double scaled_sq = ratio * ratio;
    if (pw_)
    {
        Parallel::reduce_all(scaled_sq, *pw_);
    }
    return scale * std::sqrt(scaled_sq);
}

void DFPT_Stern::apply_pv(
    const std::vector<std::vector<std::complex<double>>> &occ_kq, const std::vector<std::complex<double>> &x,
    std::vector<std::complex<double>> &px) const
{
    ModuleBase::TITLE("DFPT_Stern", "apply_pv");
    ModuleBase::timer::start("DFPT_Stern", "apply_pv");
    px = x;
    // two modified Gram-Schmidt sweeps keep the complement exact enough for
    // long CG chains even when the occupied set is only machine-orthonormal;
    // each projection collects its coefficient before subtracting, so px may
    // alias x
    for (int sweep = 0; sweep < 2; ++sweep)
    {
        for (size_t m = 0; m < occ_kq.size(); ++m)
        {
            const std::vector<std::complex<double>> &u = occ_kq[m];
            std::complex<double> overlap{};
            for (size_t i = 0; i < u.size(); ++i)
            {
                overlap += std::conj(u[i]) * px[i];
            }
            const int coefficient = 1;
            sum_overlaps(&overlap, coefficient, pw_.get());
            for (size_t i = 0; i < u.size(); ++i)
            {
                px[i] -= overlap * u[i];
            }
        }
    }
    ModuleBase::timer::end("DFPT_Stern", "apply_pv");
}

const char *DFPT_Stern::status_name(Status status)
{
    switch (status)
    {
    case Status::Converged:
        return "Converged";
    case Status::IterationLimit:
        return "IterationLimit";
    case Status::InvalidInput:
        return "InvalidInput";
    case Status::NonFinite:
        return "NonFinite";
    case Status::Breakdown:
        return "Breakdown";
    }
    return "InvalidInput";
}

bool DFPT_Stern::is_converged(const Result &result)
{
    return result.status == Status::Converged && result.residual_available && std::isfinite(result.residual) &&
           result.residual >= 0.0 && std::isfinite(result.threshold) && result.threshold > 0.0 &&
           result.residual < result.threshold;
}

std::string DFPT_Stern::failure_message(const Result &result, const std::string &context)
{
    Status reason = result.status;
    if (reason == Status::Converged)
    {
        reason = Status::InvalidInput;
    }
    std::ostringstream message;
    message << "DFPT response failure: " << context << " reason=" << status_name(reason)
            << " iterations=" << result.iterations << " limit=" << result.limit << " residual=";
    if (result.residual_available && std::isfinite(result.residual))
    {
        message << std::scientific << std::setprecision(6) << result.residual;
    }
    else
    {
        message << "unavailable";
    }
    message << " threshold=";
    if (std::isfinite(result.threshold))
    {
        message << result.threshold;
    }
    else
    {
        message << "unavailable";
    }
    message << ". Stopping before response consumption.";
    return message.str();
}

void DFPT_Stern::require_converged(const Result &result, const std::string &context)
{
    if (!is_converged(result))
    {
        const std::string message = failure_message(result, context);
        ModuleBase::WARNING_QUIT("DFPT_Stern", message);
    }
}

int DFPT_Stern::solve(
    const LinearOperator &aop,
    const std::vector<std::vector<std::complex<double>>> &occ_kq,
    const std::vector<std::complex<double>> &b,
    int max_iter,
    double conv_thr,
    std::vector<std::complex<double>> &dpsi,
    double &residual) const
{
    const Result result = solve_report(aop, occ_kq, b, max_iter, conv_thr, dpsi);
    require_converged(result, "stage=linear");
    residual = result.residual;
    return result.iterations;
}

DFPT_Stern::Result DFPT_Stern::solve_report(
    const LinearOperator &aop,
    const std::vector<std::vector<std::complex<double>>> &occ_kq,
    const std::vector<std::complex<double>> &b,
    int max_iter,
    double conv_thr,
    std::vector<std::complex<double>> &dpsi) const
{
    ModuleBase::TITLE("DFPT_Stern", "solve_report");
    ModuleBase::timer::start("DFPT_Stern", "solve_report");
    const Result result = solve_impl(aop, occ_kq, b, max_iter, conv_thr, dpsi);
    ModuleBase::timer::end("DFPT_Stern", "solve_report");
    return result;
}

DFPT_Stern::Result DFPT_Stern::solve_impl(
    const LinearOperator &aop,
    const std::vector<std::vector<std::complex<double>>> &occ_kq,
    const std::vector<std::complex<double>> &b,
    int max_iter,
    double conv_thr,
    std::vector<std::complex<double>> &dpsi) const
{
    Result result{Status::InvalidInput, 0, max_iter, conv_thr, false, std::numeric_limits<double>::infinity()};
    dpsi.clear();
    const int n = aop.dimension();
    // Different G counts are expected. Occupied state counts and stopping
    // controls must agree before the first projection on every shard.
    const bool occ_fits = occ_kq.size() <= std::numeric_limits<int>::max();
    const int nocc = occ_fits ? static_cast<int>(occ_kq.size()) : -1;
    const double tol = std::isfinite(conv_thr) ? conv_thr : 0.0;
    int max_npw = n;
    int max_occ = nocc;
    int cg_limit = max_iter;
    double cg_tol = tol;
    if (pw_)
    {
        Parallel::reduce_max(max_npw, *pw_);
        Parallel::reduce_max(max_occ, *pw_);
        Parallel::reduce_max(cg_limit, *pw_);
        Parallel::reduce_max(cg_tol, *pw_);
    }
    const bool rhs_ok = n >= 0 && b.size() == static_cast<size_t>(n);
    const bool limit_ok = max_iter > 0 && max_iter == cg_limit;
    const bool tol_ok = tol > 0.0 && tol == cg_tol;
    const bool occ_ok = occ_fits && nocc == max_occ;
    bool basis_ok = max_npw > 0 && occ_ok;
    bool nonfinite = !local_finite(b);
    for (const std::vector<std::complex<double>> &occ_g : occ_kq)
    {
        basis_ok = basis_ok && occ_g.size() == b.size();
        nonfinite = nonfinite || !local_finite(occ_g);
    }
    const bool bad_shape = !basis_ok || !rhs_ok;
    const bool cg_ok = limit_ok && tol_ok;
    const bool invalid = bad_shape || !cg_ok;
    if (any_pw_failure(invalid, pw_.get()))
    {
        return result;
    }
    result.status = Status::NonFinite;
    if (any_pw_failure(nonfinite, pw_.get()))
    {
        return result;
    }
    dpsi.resize(n);
    std::vector<std::complex<double>> pb(n);
    apply_pv(occ_kq, b, pb);
    double rnorm2 = real_vdot(pb, pb);
    if (pw_)
    {
        Parallel::reduce_all(rnorm2, *pw_);
    }
    const double bnorm = vector_norm(pb, rnorm2);
    if (!std::isfinite(bnorm))
    {
        return result;
    }
    if (rnorm2 == 0.0)
    {
        // Preserve the homogeneous cutoff. Above it a vanishing CG numerator
        // cannot support a step even though the projected RHS is nonzero.
        const double rhs_floor = 1.0e-300;
        const bool homogeneous = bnorm < rhs_floor;
        result.status = homogeneous ? Status::Converged : Status::Breakdown;
        result.residual_available = true;
        result.residual = homogeneous ? 0.0 : 1.0;
        return result;
    }
    std::vector<std::complex<double>> r = pb;
    std::vector<std::complex<double>> p = pb;
    std::vector<std::complex<double>> ap(n);
    std::vector<std::complex<double>> pap(n);
    std::vector<std::complex<double>> proj_dpsi(n);
    for (int iter = 0; iter < max_iter; ++iter)
    {
        result.iterations = iter + 1;
        const bool has_steps = result.iterations < max_iter;
        const std::complex<double> *p_ptr = p.data();
        std::complex<double> *ap_ptr = ap.data();
        aop.apply(p_ptr, ap_ptr);
        apply_pv(occ_kq, ap, pap);
        double pAp = real_vdot(p, pap);
        if (pw_)
        {
            Parallel::reduce_all(pAp, *pw_);
        }
        if (!std::isfinite(pAp))
        {
            return result;
        }
        if (pAp <= 0.0)
        {
            p = r;
            p_ptr = p.data();
            aop.apply(p_ptr, ap_ptr);
            apply_pv(occ_kq, ap, pap);
            pAp = real_vdot(p, pap);
            if (pw_)
            {
                Parallel::reduce_all(pAp, *pw_);
            }
            if (!std::isfinite(pAp))
            {
                return result;
            }
        }
        const bool breakdown = pAp <= 0.0;
        if (!breakdown)
        {
            const double alpha = rnorm2 / pAp;
            if (!std::isfinite(alpha))
            {
                return result;
            }
            for (int i = 0; i < n; ++i)
            {
                dpsi[i] += alpha * p[i];
                r[i] -= alpha * pap[i];
            }
            double rnew2 = 0.0;
            if (!finite_step(r, dpsi, rnew2))
            {
                return result;
            }
            const double rel_rec_res = std::sqrt(rnew2) / bnorm;
            const bool keep_cg = has_steps && rel_rec_res >= conv_thr;
            if (keep_cg)
            {
                const double beta = rnew2 / rnorm2;
                if (!std::isfinite(beta))
                {
                    return result;
                }
                for (int i = 0; i < n; ++i)
                {
                    p[i] = r[i] + beta * p[i];
                }
                apply_pv(occ_kq, p, p);
                rnorm2 = rnew2;
                continue;
            }
        }

        // Certify a candidate, including the final step and a curvature
        // breakdown, with the residual of the projected solution.
        apply_pv(occ_kq, dpsi, proj_dpsi);
        dpsi.swap(proj_dpsi);
        const std::complex<double> *dpsi_ptr = dpsi.data();
        std::complex<double> *adpsi_ptr = ap.data();
        aop.apply(dpsi_ptr, adpsi_ptr);
        apply_pv(occ_kq, ap, pap);
        for (int i = 0; i < n; ++i)
        {
            r[i] = pb[i] - pap[i];
        }
        if (!finite_step(r, dpsi, rnorm2))
        {
            return result;
        }
        const double true_norm = vector_norm(r, rnorm2);
        const double rel_true_res = true_norm / bnorm;
        if (!std::isfinite(rel_true_res))
        {
            return result;
        }
        const bool converged = rel_true_res < conv_thr;
        // A zero squared residual cannot seed the next CG step. Keep the
        // certified error and respect the limit if this was the last step.
        const bool lost_scale = has_steps && rnorm2 == 0.0;
        const bool stalled = breakdown || lost_scale;
        const bool can_restart = has_steps && !stalled;
        if (!converged && can_restart)
        {
            // Roundoff made the recurrence optimistic. Restart from the
            // true residual without resetting the iteration budget.
            p = r;
            continue;
        }
        result.residual = rel_true_res;
        result.residual_available = true;
        result.status = stalled ? Status::Breakdown : Status::IterationLimit;
        if (converged)
        {
            result.status = Status::Converged;
        }
        break;
    }
    return result;
}

} // namespace ModuleDFPT

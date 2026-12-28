#include "dfpt_stern.h"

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

DFPT_Stern::~DFPT_Stern() {}

namespace
{

double real_vdot(const std::vector<std::complex<double>> &a, const std::vector<std::complex<double>> &b)
{
    ModuleBase::TITLE("DFPT_Stern", "real_vdot");
    ModuleBase::timer::start("DFPT_Stern", "real_vdot");
    // Re <a|b> = Re sum_i conj(a_i) b_i (the CG scalar products of a
    // Hermitian operator are real up to roundoff)
    double s = 0.0;
    for (size_t i = 0; i < a.size(); ++i)
    {
        s += a[i].real() * b[i].real() + a[i].imag() * b[i].imag();
    }
    ModuleBase::timer::end("DFPT_Stern", "real_vdot");
    return s;
}

bool finite_vector(const std::vector<std::complex<double>> &values)
{
    for (const std::complex<double> &value : values)
    {
        if (!std::isfinite(value.real()) || !std::isfinite(value.imag()))
        {
            return false;
        }
    }
    return true;
}

} // namespace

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
            std::complex<double> c(0.0, 0.0);
            for (size_t i = 0; i < u.size(); ++i)
            {
                c += std::conj(u[i]) * px[i];
            }
            for (size_t i = 0; i < u.size(); ++i)
            {
                px[i] -= c * u[i];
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
    if (n <= 0 || b.size() != static_cast<size_t>(n) || max_iter <= 0 || !std::isfinite(conv_thr) || conv_thr <= 0.0)
    {
        return result;
    }
    for (const std::vector<std::complex<double>> &u : occ_kq)
    {
        if (u.size() != b.size())
        {
            return result;
        }
        if (!finite_vector(u))
        {
            result.status = Status::NonFinite;
            return result;
        }
    }
    result.status = Status::NonFinite;
    if (!finite_vector(b))
    {
        return result;
    }
    dpsi.assign(n, std::complex<double>(0.0, 0.0));
    std::vector<std::complex<double>> pb(n);
    apply_pv(occ_kq, b, pb);
    const double bnorm = std::sqrt(real_vdot(pb, pb));
    if (!std::isfinite(bnorm))
    {
        return result;
    }
    const double homog_bnorm_floor = 1.0e-300;
    if (bnorm < homog_bnorm_floor)
    {
        double scaled_norm = 0.0;
        for (const std::complex<double> &value : pb)
        {
            scaled_norm = std::hypot(scaled_norm, value.real());
            scaled_norm = std::hypot(scaled_norm, value.imag());
        }
        if (scaled_norm >= homog_bnorm_floor)
        {
            // Squaring underflowed: a nonzero projected RHS is not a zero
            // solution. Refuse unsupported precision instead of false success.
            result.status = Status::Breakdown;
            result.residual_available = true;
            result.residual = 1.0;
            return result;
        }
        result.status = Status::Converged;
        result.residual_available = true;
        result.residual = 0.0;
        return result;
    }
    std::vector<std::complex<double>> r = pb;
    std::vector<std::complex<double>> p = pb;
    std::vector<std::complex<double>> ap(n);
    std::vector<std::complex<double>> pap(n);
    std::vector<std::complex<double>> proj_dpsi(n);
    double rnorm2 = real_vdot(r, r);
    for (int iter = 0; iter < max_iter; ++iter)
    {
        result.iterations = iter + 1;
        const bool has_steps = result.iterations < max_iter;
        const std::complex<double> *p_ptr = p.data();
        std::complex<double> *ap_ptr = ap.data();
        aop.apply(p_ptr, ap_ptr);
        apply_pv(occ_kq, ap, pap);
        double pAp = real_vdot(p, pap);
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
            const double rnew2 = real_vdot(r, r);
            if (!std::isfinite(rnew2))
            {
                return result;
            }
            if (!finite_vector(dpsi))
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
        rnorm2 = real_vdot(r, r);
        const double rel_true_res = std::sqrt(rnorm2) / bnorm;
        if (!std::isfinite(rel_true_res))
        {
            return result;
        }
        if (!finite_vector(dpsi))
        {
            return result;
        }
        const bool converged = rel_true_res < conv_thr;
        const bool can_restart = has_steps && !breakdown;
        if (!converged && can_restart)
        {
            // Roundoff made the recurrence optimistic. Restart from the
            // true residual without resetting the iteration budget.
            p = r;
            continue;
        }
        result.residual = rel_true_res;
        result.residual_available = true;
        result.status = breakdown ? Status::Breakdown : Status::IterationLimit;
        if (converged)
        {
            result.status = Status::Converged;
        }
        break;
    }
    return result;
}

} // namespace ModuleDFPT

#include "opt_dcsrch.h"

#include <algorithm>
#include <cmath>

// Clean-room implementation of the safeguarded strong-Wolfe line search from:
// J. J. More and D. J. Thuente, "Line Search Algorithms with Guaranteed
// Sufficient Decrease", ACM Transactions on Mathematical Software 20(3),
// 286-307 (1994).

namespace ModuleBase
{
namespace
{

constexpr double kBracketShrinkFactor = 0.66;
constexpr double kExtrapMinFactor = 1.1;
constexpr double kExtrapMaxFactor = 4.0;

struct TrialPoint
{
    double step;
    double value;
    double slope;
};

struct StepBounds
{
    double lower;
    double upper;
};

struct SearchConfig
{
    double ftol;
    double gtol;
    double xtol;
    double stpmin;
    double stpmax;
};

enum class EndpointUpdate
{
    ReplaceOtherWithTrial,
    PromoteTrialSwapBestToOther,
    PromoteTrialKeepOther
};

struct TrialStepSelection
{
    double next_step = 0.0;
    EndpointUpdate endpoint_update = EndpointUpdate::PromoteTrialKeepOther;
    bool bracketed = false;
};

double compute_scaled_gamma(const TrialPoint& first, const TrialPoint& second, double& theta_out)
{
    const double delta = second.step - first.step;
    if (delta == 0.0)
    {
        theta_out = 0.0;
        return 0.0;
    }
    const double secant_slope = (first.value - second.value) / delta;
    const double theta = 3.0 * secant_slope + first.slope + second.slope;
    theta_out = theta;

    const double abs_theta = std::abs(theta);
    const double abs_g1 = std::abs(first.slope);
    const double abs_g2 = std::abs(second.slope);
    const double max_slope = std::max(abs_g1, abs_g2);
    const double scale = std::max(abs_theta, max_slope);
    if (scale == 0.0)
    {
        return 0.0;
    }

    const double theta_scaled = theta / scale;
    const double g1_scaled = first.slope / scale;
    const double g2_scaled = second.slope / scale;
    const double raw_disc = theta_scaled * theta_scaled - g1_scaled * g2_scaled;
    const double clamped_disc = std::max(0.0, raw_disc);
    const double root_disc = std::sqrt(clamped_disc);
    return scale * root_disc;
}

double interpolate_cubic_minimizer(const TrialPoint& first, const TrialPoint& second)
{
    const double delta = second.step - first.step;
    if (delta == 0.0)
    {
        return first.step;
    }

    double theta = 0.0;
    double gamma = compute_scaled_gamma(first, second, theta);
    if (second.step < first.step)
    {
        gamma = -gamma;
    }

    const double numer = (gamma - first.slope) + theta;
    const double denom = ((gamma - first.slope) + gamma) + second.slope;
    if (denom == 0.0)
    {
        return first.step + 0.5 * delta;
    }
    const double ratio = numer / denom;
    return first.step + ratio * delta;
}

double interpolate_quadratic_value_slope(const TrialPoint& base, const TrialPoint& trial)
{
    const double delta = trial.step - base.step;
    if (delta == 0.0)
    {
        return base.step;
    }
    const double secant_slope = (base.value - trial.value) / delta;
    const double denom = 2.0 * (secant_slope + base.slope);
    if (denom == 0.0)
    {
        return base.step + 0.5 * delta;
    }
    const double ratio = base.slope / denom;
    return base.step + ratio * delta;
}

double interpolate_secant_step(const TrialPoint& base, const TrialPoint& trial)
{
    const double slope_diff = trial.slope - base.slope;
    if (slope_diff == 0.0)
    {
        return trial.step;
    }
    const double ratio = trial.slope / slope_diff;
    const double delta = base.step - trial.step;
    return trial.step + ratio * delta;
}

double compute_extrapolated_cubic(const TrialPoint& best, const TrialPoint& trial, const StepBounds& bounds)
{
    double theta = 0.0;
    double gamma = compute_scaled_gamma(best, trial, theta);
    if (trial.step > best.step)
    {
        gamma = -gamma;
    }

    const double numer = (gamma - trial.slope) + theta;
    const double slope_gap = best.slope - trial.slope;
    const double denom = (gamma + slope_gap) + gamma;
    const double fallback_step = (trial.step > best.step) ? bounds.upper : bounds.lower;
    if (denom == 0.0 || gamma == 0.0)
    {
        return fallback_step;
    }

    const double ratio = numer / denom;
    if (ratio >= 0.0)
    {
        return fallback_step;
    }

    const double delta_back = best.step - trial.step;
    const double candidate = trial.step + ratio * delta_back;
    const double capped_upper = std::min(bounds.upper, candidate);
    const double capped_lower = std::max(bounds.lower, candidate);
    return (trial.step > best.step) ? capped_upper : capped_lower;
}

double extrapolate_decreasing_slope(const TrialPoint& best,
                                    const TrialPoint& other,
                                    const TrialPoint& trial,
                                    const bool bracketed,
                                    const StepBounds& bounds)
{
    const double cubic_step = compute_extrapolated_cubic(best, trial, bounds);
    const double secant_step = interpolate_secant_step(best, trial);
    const double cubic_offset = cubic_step - trial.step;
    const double secant_offset = secant_step - trial.step;
    const double dist_cubic = std::abs(cubic_offset);
    const double dist_secant = std::abs(secant_offset);

    if (bracketed)
    {
        const double chosen = (dist_cubic < dist_secant) ? cubic_step : secant_step;
        const double safeguard_limit = trial.step + kBracketShrinkFactor * (other.step - trial.step);
        const double min_guarded = std::min(safeguard_limit, chosen);
        const double max_guarded = std::max(safeguard_limit, chosen);
        return (trial.step > best.step) ? min_guarded : max_guarded;
    }

    const double chosen = (dist_cubic > dist_secant) ? cubic_step : secant_step;
    const double clamped_low = std::max(bounds.lower, chosen);
    return std::min(bounds.upper, clamped_low);
}

TrialStepSelection select_safeguarded_step(const TrialPoint& best,
                                           const TrialPoint& other,
                                           const TrialPoint& trial,
                                           const bool bracketed,
                                           const StepBounds& bounds)
{
    TrialStepSelection result;
    if (trial.value > best.value)
    {
        const double cubic_step = interpolate_cubic_minimizer(best, trial);
        const double quad_step = interpolate_quadratic_value_slope(best, trial);
        const double cubic_offset = cubic_step - best.step;
        const double quad_offset = quad_step - best.step;
        const double dist_cubic = std::abs(cubic_offset);
        const double dist_quad = std::abs(quad_offset);

        result.next_step = (dist_cubic < dist_quad) ? cubic_step : (cubic_step + 0.5 * (quad_step - cubic_step));
        result.endpoint_update = EndpointUpdate::ReplaceOtherWithTrial;
        result.bracketed = true;
        return result;
    }

    const double sign_best_slope = (best.slope >= 0.0) ? 1.0 : -1.0;
    if (trial.slope * sign_best_slope < 0.0)
    {
        const double cubic_step = interpolate_cubic_minimizer(best, trial);
        const double secant_step = interpolate_secant_step(best, trial);
        const double cubic_offset = cubic_step - trial.step;
        const double secant_offset = secant_step - trial.step;
        const double dist_cubic = std::abs(cubic_offset);
        const double dist_secant = std::abs(secant_offset);

        result.next_step = (dist_cubic > dist_secant) ? cubic_step : secant_step;
        result.endpoint_update = EndpointUpdate::PromoteTrialSwapBestToOther;
        result.bracketed = true;
        return result;
    }

    const double abs_trial_slope = std::abs(trial.slope);
    const double abs_best_slope = std::abs(best.slope);
    if (abs_trial_slope < abs_best_slope)
    {
        result.next_step = extrapolate_decreasing_slope(best, other, trial, bracketed, bounds);
        result.endpoint_update = EndpointUpdate::PromoteTrialKeepOther;
        result.bracketed = bracketed;
        return result;
    }

    const double boundary_step = (trial.step > best.step) ? bounds.upper : bounds.lower;
    result.next_step = bracketed ? interpolate_cubic_minimizer(trial, other) : boundary_step;
    result.endpoint_update = EndpointUpdate::PromoteTrialKeepOther;
    result.bracketed = bracketed;
    return result;
}

TrialPoint make_modified_point(const TrialPoint& raw, const double f_init, const double g_test)
{
    const TrialPoint modified = {raw.step, (raw.value - f_init) - raw.step * g_test, raw.slope - g_test};
    return modified;
}

bool validate_start_parameters(const double step, const double slope, const SearchConfig& cfg, std::string& rtask)
{
    if (step < cfg.stpmin)
    {
        rtask = "ERROR: STP .LT. STPMIN";
    }
    if (step > cfg.stpmax)
    {
        rtask = "ERROR: STP .GT. STPMAX";
    }
    if (slope >= 0.0)
    {
        rtask = "ERROR: INITIAL G .GE. ZERO";
    }
    if (cfg.ftol < 0.0)
    {
        rtask = "ERROR: FTOL .LT. ZERO";
    }
    if (cfg.gtol < 0.0)
    {
        rtask = "ERROR: GTOL .LT. ZERO";
    }
    if (cfg.xtol < 0.0)
    {
        rtask = "ERROR: XTOL .LT. ZERO";
    }
    if (cfg.stpmin < 0.0)
    {
        rtask = "ERROR: STPMIN .LT. ZERO";
    }
    if (cfg.stpmax < cfg.stpmin)
    {
        rtask = "ERROR: STPMAX .LT. STPMIN";
    }
    return rtask.compare(0, 5, "ERROR") != 0;
}

void update_boundary_warnings(const double step,
                              const double slope,
                              const bool armijo_satisfied,
                              const double g_test,
                              const SearchConfig& cfg,
                              std::string& rtask)
{
    if (step == cfg.stpmax && armijo_satisfied && slope <= g_test)
    {
        rtask = "WARNING: STP = STPMAX";
    }
    if (step == cfg.stpmin && (!armijo_satisfied || slope >= g_test))
    {
        rtask = "WARNING: STP = STPMIN";
    }
}

bool evaluate_termination(const bool bracketed,
                          const TrialPoint& trial,
                          const StepBounds& bounds,
                          const bool armijo_satisfied,
                          const double g_init,
                          const SearchConfig& cfg,
                          std::string& rtask)
{
    const double g_test = cfg.ftol * g_init;
    const double abs_g = std::abs(trial.slope);
    if (bracketed && (trial.step <= bounds.lower || trial.step >= bounds.upper))
    {
        rtask = "WARNING: ROUNDING ERRORS PREVENT PROGRESS";
    }
    if (bracketed && (bounds.upper - bounds.lower <= cfg.xtol * bounds.upper))
    {
        rtask = "WARNING: XTOL TEST SATISFIED";
    }
    update_boundary_warnings(trial.step, trial.slope, armijo_satisfied, g_test, cfg, rtask);
    if (armijo_satisfied && abs_g <= cfg.gtol * (-g_init))
    {
        rtask = "CONVERGENCE";
    }
    return rtask.compare(0, 4, "WARN") == 0 || rtask.compare(0, 4, "CONV") == 0;
}

void apply_endpoint_selection(const EndpointUpdate action,
                              const TrialPoint& trial,
                              TrialPoint& best,
                              TrialPoint& other)
{
    if (action == EndpointUpdate::ReplaceOtherWithTrial)
    {
        other = trial;
    }
    else if (action == EndpointUpdate::PromoteTrialSwapBestToOther)
    {
        other = best;
        best = trial;
    }
    else
    {
        best = trial;
    }
}

} // namespace

void Opt_DCsrch::dcSrch(double& f, double& g, double& rstp, std::string& rtask)
{
    const SearchConfig cfg = {this->ftol_, this->gtol_, this->xtol_, this->stpmin_, this->stpmax_};

    if (rtask.compare(0, 5, "START") == 0)
    {
        if (!validate_start_parameters(rstp, g, cfg, rtask))
        {
            return;
        }
        this->bracketed_ = false;
        this->stage_one_ = true;
        this->f_init_ = f;
        this->g_init_ = g;
        this->best_.step = 0.0;
        this->best_.value = f;
        this->best_.slope = g;
        this->other_.step = 0.0;
        this->other_.value = f;
        this->other_.slope = g;
        this->width_ = this->stpmax_ - this->stpmin_;
        this->prev_width_ = 2.0 * this->width_;
        this->lower_bound_ = 0.0;
        this->upper_bound_ = rstp + kExtrapMaxFactor * rstp;
        rtask = "FG";
        return;
    }

    const double g_test = this->ftol_ * this->g_init_;
    const bool armijo_satisfied = ((f - this->f_init_) <= rstp * g_test);
    const StepBounds active_bounds = {this->lower_bound_, this->upper_bound_};
    const TrialPoint raw_trial = {rstp, f, g};

    if (evaluate_termination(this->bracketed_, raw_trial, active_bounds, armijo_satisfied, this->g_init_, cfg, rtask))
    {
        return;
    }

    if (this->stage_one_ && armijo_satisfied && g >= 0.0)
    {
        this->stage_one_ = false;
    }

    TrialPoint raw_best = {this->best_.step, this->best_.value, this->best_.slope};
    TrialPoint raw_other = {this->other_.step, this->other_.value, this->other_.slope};

    TrialStepSelection selection;
    if (this->stage_one_ && f <= this->best_.value && !armijo_satisfied)
    {
        const TrialPoint mod_best = make_modified_point(raw_best, this->f_init_, g_test);
        const TrialPoint mod_other = make_modified_point(raw_other, this->f_init_, g_test);
        const TrialPoint mod_trial = make_modified_point(raw_trial, this->f_init_, g_test);
        selection = select_safeguarded_step(mod_best, mod_other, mod_trial, this->bracketed_, active_bounds);
    }
    else
    {
        selection = select_safeguarded_step(raw_best, raw_other, raw_trial, this->bracketed_, active_bounds);
    }

    this->bracketed_ = selection.bracketed;
    rstp = selection.next_step;
    apply_endpoint_selection(selection.endpoint_update, raw_trial, raw_best, raw_other);
    this->best_.step = raw_best.step;
    this->best_.value = raw_best.value;
    this->best_.slope = raw_best.slope;
    this->other_.step = raw_other.step;
    this->other_.value = raw_other.value;
    this->other_.slope = raw_other.slope;

    if (this->bracketed_)
    {
        const double span = this->other_.step - this->best_.step;
        const double current_width = std::abs(span);
        if (current_width >= kBracketShrinkFactor * this->prev_width_)
        {
            rstp = this->best_.step + 0.5 * span;
        }
        this->prev_width_ = this->width_;
        this->width_ = current_width;
        this->lower_bound_ = std::min(this->best_.step, this->other_.step);
        this->upper_bound_ = std::max(this->best_.step, this->other_.step);
    }
    else
    {
        const double advance = rstp - this->best_.step;
        this->lower_bound_ = rstp + kExtrapMinFactor * advance;
        this->upper_bound_ = rstp + kExtrapMaxFactor * advance;
    }

    rstp = std::max(rstp, this->stpmin_);
    rstp = std::min(rstp, this->stpmax_);
    if (this->bracketed_)
    {
        const bool collapsed = (rstp <= this->lower_bound_ || rstp >= this->upper_bound_);
        const bool narrow = (this->upper_bound_ - this->lower_bound_ <= this->xtol_ * this->upper_bound_);
        if (collapsed || narrow)
        {
            rstp = this->best_.step;
        }
    }
    rtask = "FG";
}

} // namespace ModuleBase

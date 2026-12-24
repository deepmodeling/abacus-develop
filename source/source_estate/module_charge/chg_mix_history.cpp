#include "chg_mix.h"

#include "source_base/tool_quit.h"
#include "source_base/tool_title.h"

#include <cmath>
#include <limits>

void Charge_Mixing::mix_reset()
{
    this->mixing->reset();
    this->rho_mdata.reset();
    // DMR and occupation mixing reuse the coefficients of the rho history, so
    // the density-matrix and DFT+U occupation histories must restart with it.
    this->dmr_mdata.reset();
    this->uom_mdata.reset();
    // initailize tau_mdata
    if (cfg_.mixing_tau)
    {
        this->tau_mdata.reset();
    }
}

void Charge_Mixing::reset_scf_history(int iter_limit)
{
    this->_drho_history.assign(iter_limit, std::numeric_limits<double>::quiet_NaN());
    this->mixing_restart_step = iter_limit + 1;
    this->mixing_restart_last = 0;
    this->mixing_restart_count = 0;
}

void Charge_Mixing::rearm_mixing_restart(const int iter_limit) { this->mixing_restart_step = iter_limit + 1; }

void Charge_Mixing::restart_for_new_model(const int iter)
{
    this->mix_reset();
    this->mixing_restart_last = iter;
}

bool Charge_Mixing::if_scf_oscillate(
    const int iteration,
    const double drho,
    const int iternum_used,
    const double threshold)
{
    ModuleBase::TITLE("Charge_Mixing", "if_scf_oscillate");

    /// Fail fast when set_mixing was skipped: cfg_.scf_nmax is otherwise an
    /// indeterminate value, which would resize the history to zero and then
    /// write out of bounds (heap corruption instead of a clear error).
    if (this->cfg_.scf_nmax <= 0)
    {
        ModuleBase::WARNING_QUIT("Charge_Mixing", "set_mixing must be called before if_scf_oscillate");
    }
    if (this->_drho_history.size() == 0)
    {
        this->_drho_history.resize(this->cfg_.scf_nmax);
    }
    if (iteration < 1 || static_cast<std::size_t>(iteration) > this->_drho_history.size())
    {
        ModuleBase::WARNING_QUIT("Charge_Mixing", "iteration must be within the active SCF history limit");
    }

    // add drho into history
    this->_drho_history[iteration - 1] = drho;

    if (threshold >= 0) // close the function
    {
        return false;
    }

    // check if the history is long enough
    if (iteration < iternum_used + this->mixing_restart_last)
    {
        return false;
    }

    // calculate the slope of the last iternum_used iterations' drho
    double slope = 0.0;

    // Least Squares Method
    // this part is too short, so I do not design it as a free function in principle
    double sumX = 0;
    double sumY = 0;
    double sumXY = 0;
    double sumXX = 0;
    for (int i = iteration - iternum_used; i < iteration; i++)
    {
        // A predictor does not enter mixing. Wait until the whole fitting
        // window contains residuals from correctors in this trial.
        if (std::isnan(this->_drho_history[i]))
        {
            return false;
        }
        sumX += i;
        sumY += std::log10(this->_drho_history[i]);
        sumXY += i * std::log10(this->_drho_history[i]);
        sumXX += i * i;
    }
    double numerator = iternum_used * sumXY - sumX * sumY;
    double denominator = iternum_used * sumXX - sumX * sumX;
    if (denominator == 0)
    {
        return false;
    }
    slope = numerator / denominator;

    // if the slope is less than the threshold, return true
    if (slope > threshold)
    {
        return true;
    }

    return false;
}
